#include <cstdio>
#include <cstdlib>
#include <cstring>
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
  // a key above the last cumulative frequency (file not summing to 1) maps to the last bin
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
    char *len = strtok(buf,"\n\t ");
    if(len == NULL)
      continue; // empty line
    char *freq = strtok(NULL,"\n\t ");
    if(freq == NULL){
      fprintf(stderr,"\t-> Line %d of the fragment length file '%s' needs a length and a cumulative frequency\n",lineno,filename);
      exit(1);
    }
    if(n >= LENS){
      fprintf(stderr,"\t-> The fragment length file '%s' has more than %d entries\n",filename,LENS-1);
      exit(1);
    }
    Length[n] = atoi(len);
    Frequency[n] = atof(freq);
    if(Frequency[n] < Frequency[n-1]){
      fprintf(stderr,"\t-> Line %d of the fragment length file '%s': frequencies must be cumulative (non-decreasing)\n",lineno,filename);
      exit(1);
    }
    n++;
  }
  gzclose(gz);
  number = n;
}

static int fraglen_draw_once(fraglen_t *sf){
  switch(sf->type){
  case 0:
    return sf->FixLength;
  case 1:{
    double rand_val = mrand_pop(sf->rand_alloc);
    return sf->Frag_len[fraglen_bin(sf->Frequency,0,sf->noRow-1,rand_val)];
  }
  case 2: return sf->UniDist(sf->Gen);
  case 3: return (int) sf->NormDist(sf->Gen);
  case 4: return (int) sf->LogNormDist(sf->Gen);
  case 5: return sf->PoisDist(sf->Gen);
  case 6: return (int) sf->ExpDist(sf->Gen);
  case 7: return (int) sf->GammaDist(sf->Gen);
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
  int res;
  do{
    res = fraglen_draw_once(sf);
  }while(res < 0 && sf->type != 0);
  return res;
}

fraglen_t *fraglen_alloc(int type,double par1,double par2,int no_row,double* FreqArray,int* FragArray,
                          int RandType,unsigned int Thread_Seed){
  /*
  fraglen_alloc - Allocates a fragment length sampler.

  @param type: 0 fixed, 1 length file, 2 Uni, 3 Norm, 4 LogNorm, 5 Pois, 6 Exp, 7 Gam.
  @param par1: Fixed length (0), lower bound (2), mean (3), log-mean (4), lambda (5), rate (6) or shape (7).
  @param par2: Upper bound (2), standard deviation (3), log-standard deviation (4) or scale (7).
  @param no_row: Number of entries in FreqArray/FragArray (type 1).
  @param FreqArray: Cumulative frequencies (type 1), not copied.
  @param FragArray: Fragment lengths (type 1), not copied.
  @param RandType: mrand type for type 1.
  @param Thread_Seed: Seed for the random number generators.
  @return: The sampler; free with fraglen_destroy.
  */
  fraglen_t *fp = new fraglen_t;
  fp->type = type;
  fp->FixLength = 0;
  fp->noRow = 0;
  fp->Frag_len = NULL;
  fp->Frequency = NULL;
  fp->rand_alloc = mrand_alloc(RandType,Thread_Seed);
  fp->Gen = std::default_random_engine(Thread_Seed);

  switch(type){
  case 0:
    fp->FixLength = par1;
    break;
  case 1:
    fp->Frequency = FreqArray;
    fp->Frag_len = FragArray;
    fp->noRow = no_row;
    break;
  case 2: fp->UniDist = std::uniform_int_distribution<int>(par1,par2); break;
  case 3: fp->NormDist = std::normal_distribution<double>(par1,par2); break;
  case 4: fp->LogNormDist = std::lognormal_distribution<double>(par1,par2); break;
  case 5: fp->PoisDist = std::poisson_distribution<int>(par1); break;
  case 6: fp->ExpDist = std::exponential_distribution<double>(par1); break;
  case 7: fp->GammaDist = std::gamma_distribution<double>(par1,par2); break;
  default:
    fprintf(stderr,"\t-> Unknown fragment length type %d\n",type);
    exit(1);
  }
  return fp;
}

void fraglen_destroy(fraglen_t *sf){
  mrand_destroy(sf->rand_alloc);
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
