#include <algorithm>
#include <vector>
#include "add_indels.h"
#include "fasta_sampler.h"
#include "NGSNGS_misc.h"
#include <htslib/kstring.h>

const char *bas = "ACGTN";
// inserted bases; not N, as a read with an N is discarded by Sampling_threads
static const char *ins_bases = "ACGT";
const char *bas2 = "QWERY"; //bases used for testing to see alterations

void indel_dump_free(indel_dump_t *d){
  free(d->info.s);
  free(d->ins.s);
  free(d->del.s);
  memset(d,0,sizeof(*d));
}

// make room for need bytes in s, zeroing the new bytes so that the bytes after the string stay zero
static void grow_zeroed(kstring_t *s,size_t need){
  if(need <= s->m)
    return;
  size_t newcap = s->m ? s->m : 1024;
  while(newcap < need)
    newcap *= 2;
  char *tmp = (char*) realloc(s->s,newcap);
  if(tmp == NULL)
    die("Could not allocate %zu bytes for a sequence with insertions",newcap);
  memset(tmp+s->m,0,newcap-s->m);
  s->s = tmp;
  s->m = newcap;
}

// the index in cols of the column of base number base of the sequence (the columns that are not 'D'),
// searching from column *col_start, before which there are *bases_before bases; both are moved to the
// column found, so a search for a later base goes on from there. Changes to cols at or after that
// column leave them right.
static size_t column_of_base(const kstring_t *cols,int base,size_t *col_start,int *bases_before){
  int seen = *bases_before-1;
  for(size_t c=*col_start;c<cols->l;c++)
    if(cols->s[c] != 'D' && ++seen == base){
      *col_start = c;
      *bases_before = base;
      return c;
    }
  die("Internal error: base %d is not in the indel columns",base);
  return 0;
}

void apply_indels(mrand_t *mr,kstring_t *seq,kstring_t *qual,int qual_offset,const double *pars,int readlength,
                  kstring_t *cols,indel_dump_t *dump,int *ops){
  /*
  apply_indels - adds random insertions and deletions to a sequence: before each base an insertion with
  probability pars[0], else a deletion from it with probability pars[1], of geometric lengths (pars[2],
  pars[3]). The last base gets neither.

  @param seq: the sequence, changed in place; it grows as needed, and the bytes after it stay zero.
  @param qual: its quality string (amplicon), changed along with it, or NULL; an inserted base gets a
    random quality from 1 to 39, plus qual_offset.
  @param readlength: with readlength > 0 (ngsngs, a fragment), only the bases that can end up in a read
    of that length, at either end, get indels; with 0 (amplicon, a read) every base can.
  @param cols: if not NULL, set to the alignment of the result against the input, one column per
    character: 'M' a base of the input, 'I' an inserted base, 'D' a deleted base of the input.
  @param dump: if not NULL, dump->info is set to the -DumpIndel record of the indels.
  @param ops: ops[0] and ops[1] are increased by the number of insertions and deletions.
  */
  int beg = 0;
  int end = seq->l;
  int lenbefore = seq->l;

  if(cols){
    cols->l = 0;
    for(int i=0;i<end;i++)
      kputc('M',cols);
  }

  // the lists of insertions and deletions for the dump, "[a,b:len]," per operation
  indel_dump_t scratch = {};
  indel_dump_t *d = dump ? dump : &scratch;
  d->ins.l = d->del.l = 0;
  kputs("",&d->ins); // makes ->s a valid empty string
  kputs("",&d->del);

  // the position of the base at beg in the input: beg minus the bases inserted before it, plus those
  // deleted before it. The dump has [position in the input,position in the result:length] for both
  // kinds (0-based); the deletions used to be the other way round, and the positions were off after a
  // deletion, as deleted bases were counted as inserted
  int inserted = 0, deleted = 0;
  size_t col_start = 0; // where column_of_base goes on: beg never decreases
  int bases_before = 0;
  while(beg<end-1){
    if(readlength > 0 && end>2*readlength && beg > readlength && ((end-beg)>readlength)){
      // a base in the middle of a fragment longer than two reads is never read, in SE nor PE
      beg++;
      continue;
    }
    if(mrand_pop(mr)<pars[0]){
      ops[0]++;
      int len = Random_geometric_k(pars[2],mr)+1;
      ksprintf(&d->ins,"[%d,%d:%d],",beg-inserted+deleted,beg,len);
      inserted += len;

      grow_zeroed(seq,end+len+1);
      memmove(seq->s+beg+len,seq->s+beg,end-beg);
      if(qual){
        grow_zeroed(qual,end+len+1);
        memmove(qual->s+beg+len,qual->s+beg,end-beg);
      }
      for(int i=0;i<len;i++){
        seq->s[beg+i] = ins_bases[(int)(mrand_pop(mr) * 4)];
        if(qual)
          qual->s[beg+i] = (char)((int)(mrand_pop(mr) * 39 + 1) + qual_offset);
      }
      if(cols){
        size_t c = column_of_base(cols,beg,&col_start,&bases_before);
        grow_zeroed(cols,cols->l+len+1);
        memmove(cols->s+c+len,cols->s+c,cols->l-c);
        memset(cols->s+c,'I',len);
        cols->l += len;
        cols->s[cols->l] = '\0';
      }
      // on past the inserted bases and the base they were put before: each base gets at most one
      // insertion, so InsProb is a rate per base. The base used to be drawn again, which gave
      // InsProb/(1-InsProb) insertions per base, and never ended with InsProb 1
      beg += len+1;
      end += len;
      seq->s[end] = '\0';
      if(qual) qual->s[end] = '\0';
      continue;
    }
    if(mrand_pop(mr)<pars[1]){
      ops[1]++;
      int len = Random_geometric_k(pars[3],mr)+1;
      // a deletion that runs past the end deletes the bases from beg to the end; it never deletes
      // the whole sequence (beg < end-1, so at least one base is left)
      if(len > end-beg)
        len = end-beg;
      if(len > end-1)
        len = end-1;
      ksprintf(&d->del,"[%d,%d:%d],",beg-inserted+deleted,beg,len);
      deleted += len;
      if(cols){
        for(int i=0;i<len;i++){
          size_t c = column_of_base(cols,beg,&col_start,&bases_before);
          if(cols->s[c] == 'M')
            cols->s[c] = 'D';
          else{ // an inserted base that is deleted again is no column at all
            memmove(cols->s+c,cols->s+c+1,cols->l-c-1);
            cols->s[--cols->l] = '\0';
          }
        }
      }
      memmove(seq->s+beg,seq->s+beg+len,end-(beg+len));
      if(qual) memmove(qual->s+beg,qual->s+beg+len,end-(beg+len));
      end -= len;
      seq->s[end] = '\0';
      if(qual) qual->s[end] = '\0';
      // the base after the deletion is now at beg, and gets its own draw: DelProb is a rate per base.
      // It used to be skipped, which gave DelProb/(1+DelProb) deletions per base
      continue;
    }
    beg++;
  }
  seq->l = end;
  if(qual) qual->l = end;

  if(dump){
    kstring_t *info = &dump->info;
    info->l = 0;
    // as it always was: NA for no insertions, else NA for no deletions
    if(ops[0] == 0)
      ksprintf(info,"%d\tNA\t%d\t%s\t%d\t%d",ops[0],ops[1],d->del.s,lenbefore,end);
    else if(ops[1] == 0)
      ksprintf(info,"%d\t%s\t%d\tNA\t%d\t%d",ops[0],d->ins.s,ops[1],lenbefore,end);
    else
      ksprintf(info,"%d\t%s\t%d\t%s\t%d\t%d",ops[0],d->ins.s,ops[1],d->del.s,lenbefore,end);
  }
  else{
    free(scratch.ins.s);
    free(scratch.del.s);
  }
}

static void push_op(std::vector<uint32_t> &cigar,int op,int len){
  if(len <= 0)
    return;
  if(!cigar.empty() && bam_cigar_op(cigar.back()) == (uint32_t) op)
    cigar.back() = bam_cigar_gen(bam_cigar_oplen(cigar.back())+len,op);
  else
    cigar.push_back(bam_cigar_gen(len,op));
}

void clip_cigar_ends(std::vector<uint32_t> &cigar,hts_pos_t *ref_offset){
  /*
  clip_cigar_ends - makes a CIGAR valid at its ends: an insertion before the first or after the last
  aligned base becomes a soft clip, and a deletion there is left out (*ref_offset is increased by the
  reference bases left out at the start). Hard clips stay outermost.
  */
  std::vector<uint32_t> out;
  size_t n = cigar.size();
  size_t first = n, last = n;
  for(size_t i=0;i<n;i++){
    int op = bam_cigar_op(cigar[i]);
    if(op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF){
      if(first == n) first = i;
      last = i;
    }
  }
  for(size_t i=0;i<n;i++){
    int op = bam_cigar_op(cigar[i]);
    int len = bam_cigar_oplen(cigar[i]);
    bool outside = first == n || i < first || i > last;
    if(outside && (op == BAM_CINS || op == BAM_CSOFT_CLIP))
      push_op(out,BAM_CSOFT_CLIP,len);
    else if(outside && (op == BAM_CDEL || op == BAM_CREF_SKIP)){
      if(first == n || i < first)
        *ref_offset += len;
    }
    else
      push_op(out,op,len);
  }
  cigar.swap(out);
}

void cigar_from_columns(const char *cols,size_t ncols,int first,int n,std::vector<uint32_t> &cigar,hts_pos_t *ref_offset){
  /*
  cigar_from_columns - the CIGAR of the bases first .. first+n-1 of a sequence with the columns cols (as
  apply_indels sets them), against the sequence before the indels: the columns from that of base first
  to that of base first+n-1. *ref_offset is set to the number of bases of the sequence before the indels
  that come before the first aligned base. Inserted bases at either end become soft clips.
  */
  cigar.clear();
  *ref_offset = 0;
  kstring_t k = {ncols,ncols,(char*)cols};
  size_t col_start = 0;
  int bases_before = 0;
  size_t c0 = column_of_base(&k,first,&col_start,&bases_before);
  size_t c1 = column_of_base(&k,first+n-1,&col_start,&bases_before);
  for(size_t c=0;c<c0;c++)
    if(cols[c] != 'I')
      ++*ref_offset;
  for(size_t c=c0;c<=c1;c++)
    push_op(cigar,cols[c] == 'M' ? BAM_CMATCH : cols[c] == 'I' ? BAM_CINS : BAM_CDEL,1);
  clip_cigar_ends(cigar,ref_offset);
}

void merge_indels_into_cigar(const uint32_t *cigar,size_t n_cigar,const char *cols,size_t ncols,
                             std::vector<uint32_t> &out,hts_pos_t *ref_offset){
  /*
  merge_indels_into_cigar - the CIGAR of a read after apply_indels, from its CIGAR before: cols are the
  columns from apply_indels, in the orientation of the CIGAR. An inserted base is an insertion (a soft
  clip at either end of the read); a deleted base that was aligned is a deletion, one that was inserted
  or soft clipped is gone. *ref_offset is set to the number of reference bases the read now starts later.
  */
  out.clear();
  *ref_offset = 0;
  size_t c = 0;
  for(size_t i=0;i<n_cigar;i++){
    int op = bam_cigar_op(cigar[i]);
    int len = bam_cigar_oplen(cigar[i]);
    if(!(bam_cigar_type(op) & 1)){ // D, N, H, P: no bases of the read
      push_op(out,op,len);
      continue;
    }
    for(int k=0;k<len;k++){
      while(c < ncols && cols[c] == 'I'){
        push_op(out,BAM_CINS,1);
        c++;
      }
      if(c >= ncols)
        die("Internal error: the CIGAR has more bases than the read before the indels");
      if(cols[c++] == 'M')
        push_op(out,op,1);
      else if(bam_cigar_type(op) & 2) // a deleted base that was aligned (M, =, X)
        push_op(out,BAM_CDEL,1);
    }
  }
  while(c < ncols && cols[c] == 'I'){
    push_op(out,BAM_CINS,1);
    c++;
  }
  if(c != ncols)
    die("Internal error: the read before the indels has more bases than its CIGAR");
  clip_cigar_ends(out,ref_offset);
}

#ifdef __WITH_MAIN__
int main(int argc,char **argv){
  indel_dump_t dump = {};
  int readlength = 100;
  mrand_t *mr = mrand_alloc(2,777);
  kstring_t fragment = {0,0,NULL};
  kstring_t cols = {0,0,NULL};
  double pars[4] = {0.05,0.0,0.9,0.0};
  int ops[2] = {0,0};
  while(1){
    fragment.l = 0;
    int flen = 100;
    for(int i=0;i<flen;i++)
      kputc(bas[(int)(mrand_pop(mr) * 5)],&fragment);
    fprintf(stderr,"1) %s len: %zu\n",fragment.s,fragment.l);
    apply_indels(mr,&fragment,NULL,0,pars,readlength,&cols,&dump,ops);
    fprintf(stderr,"2) %s len: %zu\n   %s\n",fragment.s,fragment.l,cols.s);
    break;
  }
  return 0;
}


#endif
