#include <algorithm>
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

void add_indel(mrand_t *mr,char **fragp,size_t *cap,int readlength,double *pars,indel_dump_t *dump,int* ops){
  /*
  add_indel - creates random indels (insertions and deletions) into a DNA fragment representing an original molecule based on specified probabilities and lengths.
  
  @param mr: A pointer to an mrand_t struct, which is used for generating random numbers to determine the positions and lengths of indels.
  @param fragp: Pointer to a malloc'ed, NUL-terminated DNA fragment that will be modified by adding insertions or deletions.
    Insertions make it longer: it is realloc'ed when it is too small, so *fragp can change.
  @param cap: The size of the buffer *fragp, updated when it grows. Bytes after the fragment stay zero.
  @param readlength: An integer specifying the length of reads. Ensures that modifications do not shorten the fragment excessively such that it doesn't have a negative influence when generating sequence reads, particularly PE (both ends).
  @param pars: A double array of parameters. Expected to be in the following order:
      - pars[0]: Probability of an insertion occurring.
      - pars[1]: Probability of a deletion occurring.
      - pars[2]: Parameter for the exponential distribution governing insertion length.
      - pars[3]: Parameter for the exponential distribution governing deletion length.
  @param dump: dump->info is set to the information about the indels (insertions and deletions) performed on the fragment,
    which is written to the file from the provided prefix of option -DumpIndel; dump->ins and dump->del are scratch space.
  @param ops: An integer array with two elements. It tracks the existance of insertions (ops[0]) and deletions (ops[1]) performed on the fragment.
  */

  char *frag = *fragp;
  int beg = 0;
  int end = strlen(frag);
  int fragbefore = strlen(frag);
  
  // the lists of insertions and deletions, "[a,b:len]," per operation
  kstring_t *InsOps = &dump->ins;
  kstring_t *DelOps = &dump->del;
  InsOps->l = DelOps->l = 0;
  kputs("",InsOps); // makes ->s a valid empty string
  kputs("",DelOps);

  int i=0;
  int cumlen = 0;
  int offset = 0;
  while(beg<end-1){
    if(end>2*readlength && beg > readlength && ((end-beg)>readlength)){
      //ensures the molecule is longer than twice read lengths to ensure enough space for alterations in case of PE, extracting reads from both ends 
      beg++;
      continue;
    }
    if(mrand_pop(mr)<pars[0]){
      // pars[0] Creates insertions based on insertion rate (prob) and alters the fragment
      ops[0]++;
      int len = Random_geometric_k(pars[2],mr)+1; //insertion length parameter pars[2]
      ksprintf(InsOps,"[%d,%d:%d],",beg-cumlen,beg,len);
      cumlen = cumlen+len;
      //alters the original DNA molecule

      // make room for the inserted bases and the terminator
      if((size_t)(end+len+1) > *cap){
        size_t newcap = *cap ? *cap : 1024;
        while(newcap < (size_t)(end+len+1))
          newcap *= 2;
        char *tmp = (char*) realloc(frag,newcap);
        if(tmp == NULL)
          die("Could not allocate %zu bytes for a fragment with insertions",newcap);
        memset(tmp+*cap,0,newcap-*cap);
        frag = *fragp = tmp;
        *cap = newcap;
      }

      // Shift the fragment to the right to make space for the insertion
      for(int i=end-1;i>=beg;i--){
        frag[i+len] = frag[i];
      }
      // Insert random bases into the fragment at the current position
      for(int i=0;i<len;i++){
        frag[beg+i] =  ins_bases[(int)(mrand_pop(mr) * 4)];
      }
      beg += len; // Move the start position forward by the length of the insertion
      end += len; // Increase the end position to account for the new bases
      frag[end] = '\0';
      continue;
    }
    if(mrand_pop(mr)<pars[1]){
      // pars[1] Creates deletions based on insertion rate (prob) and alters the fragment
      ops[1]++;
      int len = Random_geometric_k(pars[3],mr)+1; //deletion length parameter pars[3]
      ksprintf(DelOps,"[%d,%d:%d],",beg+offset,beg-cumlen+offset,len);
      cumlen = cumlen+len;
        /*
        Handle two deletion cases:
         1) Deletion occurs in the middle of the fragment, and we shift the remaining nucleotides to the left.
         2) Deletion covers the rest of the fragment, truncating it.
        */
        if(len+beg>end){
          //case 2: truncate
          frag[beg+1] = '\0';
          end = beg+1;
        }else{
          //Case 1: Shift the fragment to the left to remove the deleted section
          memmove(frag + beg, frag+(beg+len), end-(beg+len));
          end -= len;
          frag[end] = '\0';
        }
      i++;      
      beg++;
      offset++;
      continue;
    }
    beg++;
  }
  //store the information into our file
  kstring_t *info = &dump->info;
  info->l = 0;
  if (ops[0] == 0){
    ksprintf(info,"%d\tNA\t%d\t%s\t%d\t%ld",ops[0],ops[1],DelOps->s,fragbefore,strlen(frag));
  }
  else if (ops[1] == 0){
    ksprintf(info,"%d\t%s\t%d\tNA\t%d\t%ld",ops[0],InsOps->s,ops[1],fragbefore,strlen(frag));
  }
  else
  {
    ksprintf(info,"%d\t%s\t%d\t%s\t%d\t%ld",ops[0],InsOps->s,ops[1],DelOps->s,fragbefore,strlen(frag));
  }
}

void add_indel_amplicon_fa(mrand_t *mr,kstring_t* seq,double *pars,int* ops){
  /*
  adds indels in an similar approach to the function add_indel
  however it alters already established sequences in a input fasta file in the NGSNGS amplicon mode
  */
  int beg = 0;
  int end = seq->l;
  //int ops[2] ={0,0};
  int fragbefore = seq->l;

  int i=0;

  while(beg<end-1){
    if(end>2*fragbefore && beg > fragbefore && ((end-beg)>fragbefore)){
      beg++;
      continue;
    }

    //insertions
    if(mrand_pop(mr)<pars[0]){
      ops[0]++;
      int len = Random_geometric_k(pars[2],mr)+1;

      // Ensure there is enough capacity for the insertion
      if (seq->l + len > seq->m) {
        size_t new_capacity = seq->l + len;
        char *new_seq = (char *)realloc(seq->s, new_capacity + 1);
        if (!new_seq) {
          fprintf(stderr, "Memory reallocation failed\n");
          free(seq->s);
          return;
        }
        seq->s = new_seq;
        seq->m = new_capacity;
      }
      
      // Shift the existing characters to the right
      memmove(seq->s + beg + len, seq->s + beg, seq->l - beg + 1);

      // Insert new characters
      for (int i = 0; i < len; i++) {
        seq->s[beg + i] = ins_bases[(int)(mrand_pop(mr) * 4)];
      }

      //memset(seq->s + beg, 'Q', len);
      //memset(qual->s + beg, 'B', len);

      // Update the lengths
      seq->l += len;
      beg += len;
      end += len;
      continue;
    }

    // Handle deletion
    if(mrand_pop(mr)<pars[1]){
      ops[1]++;
      int len = Random_geometric_k(pars[3],mr)+1;
      //two cases: 1) is that deletion is in the middle of the fragment and we should shift all data to the left
      //2) Deletion will cover the rest of the read. 
      if(len+beg>=end){
        //case 2)
        seq->s[beg] = '\0';
        seq->l = beg;
        end = beg+1;
      }
      else{
        //case 1) we dont need to check for running of the data
        memmove(seq->s + beg, seq->s + beg + len, seq->l - beg - len + 1);
        end -= len;
        seq->l -= len;
      }
      continue;
    }
    beg++;
  }

  // Null-terminate the sequences
  seq->s[seq->l] = '\0';
}

void add_indel_amplicon_fqbam(mrand_t *mr,kstring_t* seq,kstring_t* qual,double *pars,int* ops,int ErrProbTypeOffset){
  /*
  adds indels in an similar approach to the function add_indel
  however it alters already established sequences in a input Sequence Alignment Map format (SAM/BAM) file in the NGSNGS amplicon mode
  */
  int beg = 0;
  int end = seq->l;
  //int ops[2] ={0,0};
  int fragbefore = seq->l;

  int i=0;
  int qscoresval;

  while(beg<end-1){
    if(end>2*fragbefore && beg > fragbefore && ((end-beg)>fragbefore)){
      beg++;
      continue;
    }

    //insertions
    if(mrand_pop(mr)<pars[0]){
      ops[0]++;
      int len = Random_geometric_k(pars[2],mr)+1;

      // Ensure there is enough capacity for the insertion
      if (seq->l + len > seq->m) {
        size_t new_capacity = seq->l + len;
        char *new_seq = (char *)realloc(seq->s, new_capacity + 1);
        char *new_qual = (char *)realloc(qual->s, new_capacity + 1);
        if (!new_seq || !new_qual) {
          fprintf(stderr, "Memory reallocation failed\n");
          free(seq->s);
          free(qual->s);
          return;
        }
        seq->s = new_seq;
        qual->s = new_qual;
        seq->m = qual->m = new_capacity;
      }
      
      // Shift the existing characters to the right
      memmove(seq->s + beg + len, seq->s + beg, seq->l - beg + 1);
      memmove(qual->s + beg + len, qual->s + beg, qual->l - beg + 1);

      // Insert new characters
      for (int i = 0; i < len; i++) {
        seq->s[beg + i] = ins_bases[(int)(mrand_pop(mr) * 4)];
        int quality_val = (int)(mrand_pop(mr) * 39 + 1);
        qual->s[beg + i] = (char)(quality_val + ErrProbTypeOffset);
      }

      //memset(seq->s + beg, 'Q', len);
      //memset(qual->s + beg, 'B', len);

      // Update the lengths
      seq->l += len;
      qual->l += len;
      beg += len;
      end += len;
      continue;
    }

    // Handle deletion
    if(mrand_pop(mr)<pars[1]){
      ops[1]++;
      int len = Random_geometric_k(pars[3],mr)+1;
      //two cases: 1) is that deletion is in the middle of the fragment and we should shift all data to the left
      //2) Deletion will cover the rest of the read. 
      if(len+beg>=end){
        //case 2)
        seq->s[beg] = '\0';
        qual->s[beg] = '\0';
        seq->l = beg;
        qual->l = beg;
        end = beg+1;
      }
      else{
        //case 1) we dont need to check for running of the data
        memmove(seq->s + beg, seq->s + beg + len, seq->l - beg - len + 1);
        memmove(qual->s + beg, qual->s + beg + len, qual->l - beg - len + 1);
        end -= len;
        seq->l -= len;
        qual->l -= len;
      }
      continue;
    }
    beg++;
  }

  // Null-terminate the sequences
  seq->s[seq->l] = '\0';
  qual->s[qual->l] = '\0';
}

#ifdef __WITH_MAIN__
int main(int argc,char **argv){
  indel_dump_t dump = {};
  int readlength = 100;
  mrand_t *mr = mrand_alloc(2,777);
  size_t cap = 1024;
  char *fragment = (char*) calloc(cap,1);
  double pars[4] = {0.05,0.0,0.9,0.0};
  int ops[2] = {0,0};
  while(1){
    memset(fragment,'\0',cap);
    int flen = 100; //mrand_pop_long(mr) % 32;
    for(int i=0;i<flen;i++)
      fragment[i] = bas[(int)(mrand_pop(mr) * 5)];
    fprintf(stderr,"1) %s len: %lu\n",fragment,strlen(fragment));
    add_indel(mr,&fragment,&cap,100,pars,&dump,ops);
    fprintf(stderr,"2) %s len: %lu\n",fragment,strlen(fragment));
    break;
  }
  return 0;
}


#endif
