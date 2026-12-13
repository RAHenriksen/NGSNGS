#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <climits>
#include <zlib.h>

#include "fraglen.h"
#include "mrand.h"

#define LENS 4096

static int fraglen_bin(const double* SearchArray,int low,int high,double key){
  /*
  fraglen_bin - Finds the bin a uniform draw falls into in a cumulative frequency array.

  @param SearchArray: Cumulative frequencies, sorted ascending, SearchArray[low] = 0.
  @param low: The starting index of the range to search.
  @param high: The ending index of the range to search.
  @param key: The value to search for.
  @return: One past the index of the last element strictly below key, at most high.
  */
  int bin_idx = 0;
  int top = high;
  while (low <= high) {
    int mid = low + (high - low + 1) / 2;
    if (SearchArray[mid] < key){
      bin_idx = mid;
      low = mid + 1;
    }
    else
      high = mid - 1;
  }
  return bin_idx < top ? bin_idx + 1 : top;
}

void fraglen_read_file(int& number,int*& Length,double*& Frequency,const char* filename){
  /*
  fraglen_read_file - Reads a length distribution file (length and cumulative frequency per line)
    into Length and Frequency, which must hold LENS entries. Entry 0 is set to (0,0).

  @param number: Set to the number of entries filled, including entry 0.
  @param Length: Array receiving the fragment lengths.
  @param Frequency: Array receiving the cumulative frequencies.
  @param filename: The path to the (optionally gzipped) length file.
  */
  gzFile gz = gzopen(filename,"r");
  if(gz == Z_NULL){
    fprintf(stderr,"\t-> Could not open the fragment length file '%s'\n",filename);
    exit(1);
  }

  char buf[LENS];
  int n = 1;
  int lineno = 0;
  Length[0] = 0;
  Frequency[0] = 0;
  while(gzgets(gz,buf,LENS)){
    lineno++;
    char *len = strtok(buf,"\r\n\t ");
    if(len == NULL)
      continue; // empty line
    char *freq = strtok(NULL,"\r\n\t ");
    if(freq == NULL){
      fprintf(stderr,"\t-> Line %d of the fragment length file '%s' needs a length and a cumulative frequency\n",lineno,filename);
      exit(1);
    }
    if(n >= LENS){
      fprintf(stderr,"\t-> The fragment length file '%s' has more than %d entries\n",filename,LENS-1);
      exit(1);
    }
    char *end_len = NULL, *end_freq = NULL;
    long l = strtol(len,&end_len,10);
    Frequency[n] = strtod(freq,&end_freq);
    if(*end_len != '\0' || l < 1 || l > INT_MAX){
      fprintf(stderr,"\t-> Line %d of the fragment length file '%s': the length must be a positive integer, not '%s'\n",lineno,filename,len);
      exit(1);
    }
    if(*end_freq != '\0' || !(Frequency[n] >= 0 && Frequency[n] <= 1)){
      fprintf(stderr,"\t-> Line %d of the fragment length file '%s': the cumulative frequency must be a number from 0 to 1, not '%s'\n",lineno,filename,freq);
      exit(1);
    }
    Length[n] = (int) l;
    if(Frequency[n] < Frequency[n-1]){
      fprintf(stderr,"\t-> Line %d of the fragment length file '%s': frequencies must be cumulative (non-decreasing)\n",lineno,filename);
      exit(1);
    }
    n++;
  }
  gzclose(gz);
  // Coverage and sampling must use the same complete CDF. Allow rounding
  // in the last entry, but reject a missing tail rather than guessing it.
  if(n > 1){
    if(Frequency[n-1] < 1.0 - 1e-6){
      fprintf(stderr,"\t-> The cumulative frequencies in the fragment length file (-lf) '%s' must end at 1; the last value is %.10g\n",filename,Frequency[n-1]);
      exit(1);
    }
    Frequency[n-1] = 1.0;
  }
  number = n;
}

static int fraglen_draw_once(fraglen_t *sf){
  switch(sf->type){
  case 0: return sf->FixLength;
  case 1: return sf->Frag_len[fraglen_bin(sf->Frequency,0,sf->noRow-1,mrand_pop(sf->mr))];
  case 2: return mrand_uniform_int(sf->mr,(int)sf->par1,(int)sf->par2);
  // the continuous distributions are rounded to the nearest length: cutting the decimals off made the
  // lengths 0.5 nt shorter on average than the distribution
  case 3: return (int) lround(mrand_normal(sf->mr,sf->par1,sf->par2));
  case 4: return (int) lround(mrand_lognormal(sf->mr,sf->par1,sf->par2));
  case 5: return mrand_poisson(sf->mr,sf->par1);
  case 6: return (int) lround(mrand_exponential(sf->mr,sf->par1));
  case 7: return (int) lround(mrand_gamma(sf->mr,sf->par1,sf->par2));
  }
  fprintf(stderr,"\t-> Unknown fragment length type %d\n",sf->type);
  exit(1);
}

int fraglen_draw(fraglen_t *sf){
  /*
  fraglen_draw - Draws a fragment length; negative draws are redrawn.

  @param sf: The sampler from fraglen_alloc.
  @return: The fragment length.
  */
  // a distribution of (nearly) only negative lengths, e.g. -ld Norm,-100,1, used to loop for ever
  const int max_redraws = 100000;
  int res;
  int redraws = 0;
  do{
    res = fraglen_draw_once(sf);
    if(res < 0 && sf->type != 0 && ++redraws >= max_redraws){
      fprintf(stderr,"Error: No fragment length of 0 or more in %d draws from the length distribution (-ld): it gives (nearly) only negative lengths\n",max_redraws);
      exit(1);
    }
  }while(res < 0 && sf->type != 0);
  return res;
}

fraglen_t *fraglen_alloc(int type,double par1,double par2,int no_row,double* FreqArray,int* FragArray,
                          int RandType,int64_t Thread_Seed){
  /*
  fraglen_alloc - Allocates a fragment length sampler.

  @param type: 0 fixed, 1 length file, 2 Uni, 3 Norm, 4 LogNorm, 5 Pois, 6 Exp, 7 Gam.
  @param par1: Fixed length (0), lower bound (2), mean (3), log-mean (4), lambda (5), rate (6) or shape (7).
  @param par2: Upper bound (2), standard deviation (3), log-standard deviation (4) or scale (7).
  @param no_row: Number of entries in FreqArray/FragArray (type 1).
  @param FreqArray: Cumulative frequencies (type 1), not copied.
  @param FragArray: Fragment lengths (type 1), not copied.
  @param RandType: mrand type.
  @param Thread_Seed: The thread's seed.
  @return: The sampler; free with fraglen_destroy.
  */
  if(type < 0 || type > 7){
    fprintf(stderr,"\t-> Unknown fragment length type %d\n",type);
    exit(1);
  }
  fraglen_t *fp = new fraglen_t;
  fp->type = type;
  fp->par1 = par1;
  fp->par2 = par2;
  fp->FixLength = type == 0 ? (int) par1 : 0;
  fp->noRow = type == 1 ? no_row : 0;
  fp->Frag_len = type == 1 ? FragArray : NULL;
  fp->Frequency = type == 1 ? FreqArray : NULL;
  // Both -lf and -ld draw lengths independently of the fragment start.
  // Set bit 32 for small nonnegative thread seeds; mix the others as for -ld.
  int64_t seed = Thread_Seed;
  if(type != 0){
    if(Thread_Seed >= 0 && Thread_Seed < ((int64_t)1 << 32))
      seed = ((int64_t)1 << 32) | Thread_Seed;
    else
      seed = (int64_t) (((uint64_t) Thread_Seed ^ 0x5851f42d4c957f2dULL) * 0x9e3779b97f4a7c15ULL);
  }
  fp->mr = mrand_alloc(RandType,seed);
  return fp;
}

void fraglen_destroy(fraglen_t *sf){
  mrand_destroy(sf->mr);
  delete sf;
}

#ifdef __WITH_MAIN__

int main(int argc,char **argv){
  if(argc < 5){
    fprintf(stderr,"usage: %s type par1 par2 nrep [lengthfile]\n",argv[0]);
    return 1;
  }
  int type = atoi(argv[1]);
  double par1 = atof(argv[2]);
  double par2 = atof(argv[3]);
  int nrep = atoi(argv[4]);

  int no_elem = 0;
  int *Frag_len = NULL;
  double *Frag_freq = NULL;
  if(type == 1){
    if(argc < 6){
      fprintf(stderr,"type 1 needs a length file\n");
      return 1;
    }
    Frag_len = new int[LENS];
    Frag_freq = new double[LENS];
    fraglen_read_file(no_elem,Frag_len,Frag_freq,argv[5]);
  }

  fraglen_t *sf = fraglen_alloc(type,par1,par2,no_elem,Frag_freq,Frag_len,0,2);
  for(int i=0;i<nrep;i++)
    fprintf(stdout,"%d\n",fraglen_draw(sf));

  fraglen_destroy(sf);
  delete[] Frag_len;
  delete[] Frag_freq;
  return 0;
}
#endif

//g++ fraglen.cpp mrand.o -std=c++11 -lm -lz -D__WITH_MAIN__ -O3 -o fraglen
