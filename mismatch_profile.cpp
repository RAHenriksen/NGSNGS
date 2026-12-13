#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <zlib.h>

#include "mismatch_profile.h"
#include "mrand.h"
#include "NGSNGS_misc.h"

#define LINE_MAX_LEN 4096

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
  each line four tab-separated cumulative frequencies (from 0 to 1, ending with 1). Empty lines are skipped.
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
    // the four frequencies are cumulative (A, C, G, T): from 0 to 1, never decreasing, and the last 1.
    // Anything else used to be accepted, e.g. 1.5, -1, 0, 0
    for(int i=0;i<4;i++){
      if(!(v[i] >= 0 && v[i] <= 1.000001))
        die("Line %d of the nucleotide substitution file (-mf) '%s': the frequencies must be from 0 to 1, not %g",lineno,filename,v[i]);
      if(i > 0 && v[i] < v[i-1] - 1e-9)
        die("Line %d of the nucleotide substitution file (-mf) '%s' decreases (%g after %g); the frequencies must be cumulative",lineno,filename,v[i],v[i-1]);
    }
    if(v[3] < 0.999)
      die("Line %d of the nucleotide substitution file (-mf) '%s' ends with %g, but the cumulative frequencies must end with 1",lineno,filename,v[3]);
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

mismatch_profile_t *mismatch_profile_load(const char *filename){
  mismatch_profile_t *p = new mismatch_profile_t;
  p->freq = NULL;
  p->cycles = 0;
  read_mf_file(p,filename);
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
