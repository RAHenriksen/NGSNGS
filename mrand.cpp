#include <stdlib.h>
#include <random>
#include <iostream>
#include <climits>
#include "mrand.h"
#include <cassert>
#include <cstdint>
#include <cmath>

/*
  splitmix64 - Bijective 64-bit mixing function used to turn the user/thread seed into
  the initial generator state. Neighbouring seeds (e.g. seed*1000 + threadno) are
  otherwise loaded almost unchanged into the generator states, which makes the first
  draws of different threads strongly correlated. After mixing, seeds that differ in a
  single bit give unrelated starting states.

  References:
    Steele, G. L., Lea, D., & Flood, C. H. (2014). Fast splittable pseudorandom number
    generators. Proceedings of the 2014 ACM International Conference on Object Oriented
    Programming Systems Languages & Applications (OOPSLA '14), 453-472.
    https://doi.org/10.1145/2660193.2660195
  The mixing constants are Stafford's "Mix13" variant, as used in Vigna's reference
  implementation: https://prng.di.unimi.it/splitmix64.c
*/
static inline uint64_t splitmix64(uint64_t x){
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

void mrand_destroy(mrand_t *mr){
  /*
  mrand_destroy - Releases a generator allocated with mrand_alloc.
  */
  delete mr;
}

mrand_t *mrand_alloc(int type_a,long int seedval){
  /*
  mrand_alloc - Allocates and initializes a random number generator structure (mrand_t) based on a specified type.
  
  @param type_a: The type of random number generator to use. 
                 0 - drand48 (or erand48 if on Apple systems)
                 1 - std::default_random_engine with uniform distribution
                 2 - rand_r with a custom seed
                 3 - erand48 with a custom seed
                 4 - Custom 64-bit integer random generator
                 5 - xoshiro256+
  @param seedval: A seed value for initializing the random number generator.
                  It is mixed with splitmix64 before being loaded into the state.

  The returned generator must be released with mrand_destroy (not free), since the
  struct holds C++ objects that need their constructors/destructors to run.
  */
  mrand_t *ret = new mrand_t();
  ret->type = type_a;

  // mixed 64-bit seed; each generator type takes the bits it needs from it
  uint64_t s = splitmix64((uint64_t) seedval);

#ifdef __APPLE__
  if(ret->type==0){
    fprintf(stderr,"\t-> Problem with drand48 reentrant, will default to erand48\n");
    ret->type = 3;
  }
#else
  if(ret->type==0){
    // seed all 48 bits of the drand48 state (srand48_r would only use 32 bits)
    unsigned short seed16v[3];
    seed16v[0] = (unsigned short) (s & 0xffff);
    seed16v[1] = (unsigned short) ((s >> 16) & 0xffff);
    seed16v[2] = (unsigned short) ((s >> 32) & 0xffff);
    seed48_r(seed16v,(struct drand48_data *) &ret->buf0);
  }
#endif
  if(ret->type==1){
    ret->eng = std::default_random_engine((std::default_random_engine::result_type) (s >> 32));
    ret->distr = std::uniform_real_distribution<double>(0, 1);
    ret->distrInt = std::uniform_int_distribution<>(0,INT_MAX);
  }
  if(ret->type==2)
    ret->rand_r_seed = (unsigned int) (s >> 32);
  if(ret->type==3){
    // seed all 48 bits of the erand48 state
    ret->rand_r_seed = (unsigned int) (s >> 32);
    ret->xsubi[0] = (unsigned short) (s & 0xffff);
    ret->xsubi[1] = (unsigned short) ((s >> 16) & 0xffff);
    ret->xsubi[2] = (unsigned short) ((s >> 32) & 0xffff);
  }
  if(ret->type==4){
    // custom 64-bit integer random generator
    unsigned long long tmp = -1;
    ret->nr_inv_rec = 1/((double) tmp);//(2^64-1)^-1
    ret->nr_uvw[1] = 4101842887655102017LL;
    ret->nr_uvw[2] = 1LL;
    ret->nr_uvw[0] = s ^ ret->nr_uvw[1];ret->nr_int64();
    ret->nr_uvw[1] =     ret->nr_uvw[0];ret->nr_int64();
    ret->nr_uvw[2] =     ret->nr_uvw[1];ret->nr_int64();

  }
  if(ret->type==5){
    // fill the 256-bit state with splitmix64 outputs, as recommended by the authors
    for(int i=0;i<4;i++)
      ret->xo[i] = splitmix64((uint64_t) seedval + i*0x9e3779b97f4a7c15ULL);
  }
  return ret;
}

double mrand_pop_other(mrand_t *mr){
  /*
  mrand_pop - Generates a random double value between 0 and 1 from the specified random number generator type.
  
  @param mr: A pointer to an mrand_t structure representing the random number generator.
  
  */
  double res;
  if(mr->type==0){
    #if defined(__linux__) || defined(__unix__)
    drand48_r((struct drand48_data*)&mr->buf0,&res);
    #endif
  }
  else if(mr->type==1){
    // Generate random number using C++11 engine and distribution
    res =  mr->distr(mr->eng);
  }
  else if(mr->type==2){
    int randr = rand_r(&mr->rand_r_seed);
    if (randr == RAND_MAX)
      res = (double) (randr-1)/RAND_MAX;     
    else
      res = (double) randr/RAND_MAX;
  }
  else if(mr->type==3){
    res = erand48(mr->xsubi);
  }
  else if(mr->type==4){
    // Use custom 64-bit integer random generator if type is 4
    res = mr->nr_inv_rec * mr->nr_int64();
  }
  else{
    fprintf(stderr,"Random parameter %d is not supported\n",mr->type);
    exit(1);
  }
  assert(res!=0.0);
  assert(res!=1.0);
  return res;
}
long mrand_pop_long(mrand_t *mr){
  /*
  mrand_pop_long - Generates a random long integer value from the specified random number generator type.
  
  @param mr: A pointer to an mrand_t structure representing the random number generator.

  Returns a non-negative value in [0, 2^31) for all generator types. For drawing an
  index in [0,n) prefer (long)(mrand_pop(mr)*n), which uses the high-quality upper bits.
  */
  long res;
  if(mr->type==0){
    #if defined(__linux__) || defined(__unix__)
    lrand48_r((struct drand48_data*)&mr->buf0,&res); // [0, 2^31)
    #endif
  }
  else if(mr->type==1){
    res =  mr->distrInt(mr->eng);
  }
  else if(mr->type==2){
    res = rand_r(&mr->rand_r_seed) ;
  }
  else if(mr->type==3){
    res = abs(jrand48(mr->xsubi));
  }
  else if(mr->type==5){
    res = (long) (mrand_xoshiro_next(mr) >> 33); // [0, 2^31)
  }
  else if(mr->type==4){
    // Use custom 64-bit integer random generator if type is 4
    // keep the top 31 bits so the range matches the other types, [0, 2^31), and is never negative
    res = (long) (mr->nr_int64() >> 33);
  }
  else{
    fprintf(stderr,"Random parameter %d is not supported\n",mr->type);
    exit(1);
  }
  return res;
}


int Random_geometric_k(const double p,mrand_t *mr){
  /*
  Random_geometric_k - Generates a random integer value following a geometric distribution on {0,1,2,...},
                       i.e. the number of failures before the first success: P(k) = (1-p)^k * p.
  
  @param p: The probability parameter of the geometric distribution (0 ≤ p ≤ 1).
  @param mr: A pointer to an mrand_t structure representing the random number generator.  
  */
  double u = mrand_pop(mr);
  int k;

  if (p == 1){k = 0;} // first trial always succeeds -> zero failures
  else if(p == 0){k=0;}
  else{k = log (u) / log (1 - p);}

  return floor(k);
}


/*
  Distributions. They only use mrand_pop, so for a given generator type and seed they give
  the same values on every platform (unlike std::*_distribution, which are implementation
  defined). Each call is independent of earlier calls: no values are cached between calls.
  mrand_pop is in [0,1); 1-mrand_pop is used where a value in (0,1] is needed for log.
*/
static inline double mrand_pop_pos(mrand_t *mr){
  return 1.0 - mrand_pop(mr);
}

int mrand_uniform_int(mrand_t *mr,int lo,int hi){
  // uniform integer in [lo,hi]
  int res = lo + (int)(mrand_pop(mr)*((double)hi-lo+1));
  return res > hi ? hi : res;
}

static double mrand_std_normal(mrand_t *mr){
  // Marsaglia polar method; the second value of the pair is discarded
  double v1,v2,s;
  do{
    v1 = 2.0*mrand_pop(mr)-1.0;
    v2 = 2.0*mrand_pop(mr)-1.0;
    s = v1*v1+v2*v2;
  }while(s >= 1.0 || s == 0.0);
  return v1*sqrt(-2.0*log(s)/s);
}

double mrand_normal(mrand_t *mr,double mu,double sd){
  return mu+sd*mrand_std_normal(mr);
}

double mrand_lognormal(mrand_t *mr,double mu,double sd){
  // mu and sd are the mean and standard deviation of the log
  return exp(mrand_normal(mr,mu,sd));
}

double mrand_exponential(mrand_t *mr,double rate){
  return -log(mrand_pop_pos(mr))/rate;
}

static double mrand_std_gamma(mrand_t *mr,double shape){
  // Marsaglia and Tsang (2000) for shape >= 1; shape < 1 via Gamma(shape+1)*U^(1/shape)
  if(shape < 1.0)
    return mrand_std_gamma(mr,shape+1.0)*pow(mrand_pop_pos(mr),1.0/shape);
  double d = shape-1.0/3.0;
  double c = 1.0/sqrt(9.0*d);
  while(1){
    double x,v;
    do{
      x = mrand_std_normal(mr);
      v = 1.0+c*x;
    }while(v <= 0.0);
    v = v*v*v;
    double u = mrand_pop_pos(mr);
    if(u < 1.0-0.0331*x*x*x*x)
      return d*v;
    if(log(u) < 0.5*x*x+d*(1.0-v+log(v)))
      return d*v;
  }
}

double mrand_gamma(mrand_t *mr,double shape,double scale){
  return scale*mrand_std_gamma(mr,shape);
}

int mrand_poisson(mrand_t *mr,double lambda){
  if(lambda < 10.0){
    // Knuth: multiply uniforms until the product drops below exp(-lambda)
    double L = exp(-lambda);
    double p = 1.0;
    int k = 0;
    do{
      k++;
      p *= mrand_pop_pos(mr);
    }while(p > L);
    return k-1;
  }
  // PTRS, transformed rejection with squeeze (Hormann 1993)
  double slam = sqrt(lambda);
  double loglam = log(lambda);
  double b = 0.931+2.53*slam;
  double a = -0.059+0.02483*b;
  double invalpha = 1.1239+1.1328/(b-3.4);
  double vr = 0.9277-3.6224/(b-2.0);
  while(1){
    double U = mrand_pop(mr)-0.5;
    double V = mrand_pop_pos(mr);
    double us = 0.5-fabs(U);
    double k = floor((2.0*a/us+b)*U+lambda+0.43);
    if(us >= 0.07 && V <= vr)
      return (int) k;
    if(k < 0.0 || (us < 0.013 && V > us))
      continue;
    if(log(V)+log(invalpha)-log(a/(us*us)+b) <= -lambda+k*loglam-lgamma(k+1.0))
      return (int) k;
  }
}

#ifdef __WITH_MAIN__

int main(int argc,char **argv){
  mrand_t *myrand;
  int type =0;
  int seed =1;
  long long nitems =10;
  double dogeom = 0.0;
  if(argc>3){
    type = atoi(argv[1]);
    seed = atoi(argv[2]);
    nitems = atoll(argv[3]);
  }
  if(argc>4)
    dogeom = atof(argv[4]);
  fprintf(stderr,"type: %d seed: %d nitems: %lld dogeom: %f\n",type,seed,nitems,dogeom);
  myrand = mrand_alloc(type,seed);

  if(dogeom==0){
    double sum = 0;
    for(long long i=0;i<nitems;i++){
      sum += mrand_pop(myrand);
    }
    fprintf(stdout,"type %d\tseed: %d\tsum:%f\tnitems in mio:%f mean: %f\n",type,seed,sum,nitems/1e6,sum/((double)nitems));
  }else{
    for(long long i=0;i<nitems;i++)
      fprintf(stdout,"%d\n",Random_geometric_k(dogeom,myrand));
  }
  
  return 0;
}

#endif

//g++ mrand.cpp -std=c++11 -lm -lz -D__WITH_MAIN__ -o Rand
