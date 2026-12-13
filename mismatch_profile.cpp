#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <zlib.h>
#include <htslib/bgzf.h>

#include "mismatch_profile.h"
#include "mrand.h"
#include "NGSNGS_misc.h"

#define LINE_MAX_LEN 4096
// the most positions per end of a -m3 file; metaDMG writes 15
#define M3_MAX_CYCLES 1000

// the bases in the order of the blocks of the profile and of the columns of a row
static const char mf_bases[4] = {'A','T','G','C'};

static int mf_base_index(char c){
  switch(c){
  case 'A': case 'a': return 0;
  case 'T': case 't': return 1;
  case 'G': case 'g': return 2;
  case 'C': case 'c': return 3;
  }
  return -1;
}

/*
  read_mf_file - Reads a -mf file: 8 blocks of the same number of lines (see mismatch_profile.h),
  each line four tab-separated cumulative frequencies. Empty lines are skipped.
*/
static void read_mf_file(mismatch_profile_t *p,const char *filename){
  gzFile gz = gzopen(filename,"r");
  if(gz == Z_NULL)
    die("Could not open the nucleotide substitution file (-mf) '%s'",filename);

  std::vector<double> freq;
  char buf[LINE_MAX_LEN];
  int lineno = 0;
  while(gzgets(gz,buf,LINE_MAX_LEN)){
    lineno++;
    if(strspn(buf," \t\r\n") == strlen(buf))
      continue;
    double v[4];
    if(sscanf(buf,"%lf\t%lf\t%lf\t%lf",&v[0],&v[1],&v[2],&v[3]) != 4)
      die("Line %d of the nucleotide substitution file (-mf) '%s' needs four frequencies",lineno,filename);
    freq.insert(freq.end(),v,v+4);
  }
  gzclose(gz);

  int rows = (int) (freq.size()/4);
  if(rows == 0 || rows % 8 != 0)
    die("The nucleotide substitution file (-mf) '%s' has %d lines, not 8 blocks of the same number of lines (5' A T G C, 3' A T G C)",filename,rows);
  p->cycles = rows/8;
  p->freq = new double[freq.size()];
  memcpy(p->freq,freq.data(),freq.size()*sizeof(double));
}

/*
  m3_to_freq - Converts the counts of one mismatch matrix of a -m3 file into the rows of the profile.
  fw and bw have cycles rows of 16 counts, from-base times to-base, both in the order A, C, G, T;
  fw is the 5' end and bw the 3' end.
*/
static void m3_to_freq(double *freq,int cycles,const double *fw,const double *bw){
  // the index of A, T, G, C in the order A, C, G, T of the counts
  static const int acgt[4] = {0,3,2,1};
  for(int end=0;end<2;end++){
    const double *counts = end == 0 ? fw : bw;
    for(int from=0;from<4;from++){
      for(int pos=0;pos<cycles;pos++){
        const double *c = counts + pos*16 + acgt[from]*4;
        double total = c[0]+c[1]+c[2]+c[3];
        double *row = freq + ((end*4+from)*cycles+pos)*4;
        double cum = 0;
        for(int to=0;to<4;to++){
          cum = to == 0 ? c[acgt[to]]/total : cum + c[acgt[to]]/total;
          row[to] = cum;
        }
      }
    }
  }
}

static void read_counts(BGZF *fp,double *out,int n,const char *filename){
  float tmp[16];
  for(int i=0;i<n;i++){
    if(bgzf_read(fp,tmp,sizeof(tmp)) != (ssize_t) sizeof(tmp))
      die("Unexpected end of file or read error in the mismatch matrix (-m3) '%s'",filename);
    for(int j=0;j<16;j++)
      out[i*16+j] = tmp[j];
  }
}

/*
  read_m3_file - Reads a metaDMG-cpp mismatch matrix (.bdamage.gz): the number of positions per end,
  then for each reference its id, its number of reads and the 5' and 3' counts. The profile is that of
  the last reference with reads.
*/
static void read_m3_file(mismatch_profile_t *p,const char *filename){
  BGZF *fp = bgzf_open(filename,"r");
  if(fp == NULL)
    die("Could not open the mismatch matrix (-m3) '%s'",filename);

  int cycles = 0;
  if(bgzf_read(fp,&cycles,sizeof(int)) != (ssize_t) sizeof(int))
    die("Could not read the header of the mismatch matrix (-m3) '%s'",filename);
  if(cycles <= 0 || cycles > M3_MAX_CYCLES)
    die("The mismatch matrix (-m3) '%s' has %d positions per end, not 1 to %d",filename,cycles,M3_MAX_CYCLES);

  std::vector<double> fw(16*cycles),bw(16*cycles);
  p->cycles = cycles;
  p->freq = new double[32*cycles];
  size_t nmatrices = 0;
  int found = 0;
  int ref_nreads[2];
  while(1){
    ssize_t nread = bgzf_read(fp,ref_nreads,sizeof(ref_nreads));
    if(nread == 0)
      break;
    if(nread != (ssize_t) sizeof(ref_nreads))
      die("Unexpected end of file or read error in the mismatch matrix (-m3) '%s'",filename);
    read_counts(fp,fw.data(),cycles,filename);
    read_counts(fp,bw.data(),cycles,filename);
    nmatrices++;
    if(ref_nreads[1] == 0)
      continue;
    m3_to_freq(p->freq,cycles,fw.data(),bw.data());
    found = 1;
  }
  bgzf_close(fp);
  fprintf(stderr,"\t-> Done loading binary bdamage.gz file. It contains: %zu\n",nmatrices);
  fprintf(stderr,"\t-> %zu mismatch matrices read for %d base pairs\n",nmatrices,cycles);
  if(!found)
    die("The mismatch matrix (-m3) '%s' has no reference with reads",filename);
}

static void write_mf_file(const mismatch_profile_t *p,const char *filename){
  FILE *fp = fopen(filename,"w");
  if(fp == NULL)
    die("Could not open '%s' for writing the converted mismatch matrix (-Dumpm3)",filename);
  for(int r=0;r<8*p->cycles;r++){
    const double *row = p->freq + r*4;
    fprintf(fp,"%f\t%f\t%f\t%f\n",row[0],row[1],row[2],row[3]);
  }
  fclose(fp);
}

mismatch_profile_t *mismatch_profile_load(const char *mf_file,const char *m3_file,const char *m3_dump){
  if((mf_file == NULL) == (m3_file == NULL))
    die("A substitution profile is either a -mf file or a -m3 file");
  mismatch_profile_t *p = new mismatch_profile_t;
  p->freq = NULL;
  p->cycles = 0;
  if(mf_file != NULL)
    read_mf_file(p,mf_file);
  else{
    read_m3_file(p,m3_file);
    if(m3_dump != NULL)
      write_mf_file(p,m3_dump);
  }
  return p;
}

void mismatch_profile_free(mismatch_profile_t *p){
  if(p == NULL)
    return;
  delete[] p->freq;
  delete p;
}

// the base *b becomes the first of A, T, G, C whose cumulative frequency in cum reaches u;
// returns 1 if that is another base. Other characters (N) stay.
static int mf_substitute(char *b,double u,const double *cum){
  int old = mf_base_index(*b);
  if(old < 0)
    return 0;
  for(int k=0;k<4;k++)
    if(u <= cum[k]){
      *b = mf_bases[k];
      return k != old;
    }
  return 0;
}

int mismatch_profile_apply(char *seq,int seqlen,mrand_t *mr,const mismatch_profile_t *p){
  /*
  mismatch_profile_apply - One random number is drawn per position, for the 5' end and then the
  3' end; a position in both ends (seqlen < 2*cycles) gets both, the 3' one last. A sequence
  shorter than cycles only gets the rows of its own positions.

  @return: 0 no substitution, 1 at the 5' end, 2 at the 3' end, 3 at both
  */
  const int LEN = p->cycles;
  const double *freqval = p->freq;
  int mis5 = 0;
  int mis3 = 0;
  int n = LEN < seqlen ? LEN : seqlen;

  // 5': row r is position r
  for(int r=0;r<n;r++){
    double u = mrand_pop(mr);
    int b = mf_base_index(seq[r]);
    if(b >= 0 && mf_substitute(&seq[r],u,freqval+b*LEN*4+r*4))
      mis5 = 1;
  }
  // 3': row d is the position d bases from the last one, from the leftmost position to the last
  for(int p3=seqlen-n;p3<seqlen;p3++){
    double u = mrand_pop(mr);
    int d = seqlen-1-p3;
    int b = mf_base_index(seq[p3]);
    if(b >= 0 && mf_substitute(&seq[p3],u,freqval+LEN*16+b*LEN*4+d*4))
      mis3 = 2;
  }
  return mis5+mis3;
}
