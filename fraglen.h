#ifndef FRAGLEN_H
#define FRAGLEN_H

#include <random>
#include "mrand.h"

// Fragment length sampler.
// type: 0 fixed (-l), 1 length file (-lf), 2 Uni, 3 Norm, 4 LogNorm, 5 Pois, 6 Exp, 7 Gam (-ld)
typedef struct{
  int type;
  int FixLength;        // type 0
  int noRow;            // type 1: number of entries in Frag_len/Frequency, including the leading 0
  int* Frag_len;        // type 1: lengths, not owned
  double* Frequency;    // type 1: cumulative frequencies, not owned
  mrand_t *rand_alloc;  // type 1
  std::default_random_engine Gen; // types 2-7
  std::uniform_int_distribution<int> UniDist;
  std::normal_distribution<double> NormDist;
  std::lognormal_distribution<double> LogNormDist;
  std::poisson_distribution<int> PoisDist;
  std::exponential_distribution<double> ExpDist;
  std::gamma_distribution<double> GammaDist;
}fraglen_t;

fraglen_t *fraglen_alloc(int type,double par1,double par2,int no_row,double* FreqArray,int* FragArray,
                          int RandType,unsigned int Thread_Seed);
void fraglen_destroy(fraglen_t *sf);
void fraglen_read_file(int& number,int*& Length,double*& Frequency,const char* filename);
int fraglen_draw(fraglen_t *sf);

#endif
