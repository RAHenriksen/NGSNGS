#ifndef MRAND_H
#define MRAND_H

#include <random>
#include <iostream>
#include <cstdlib>
#include <climits>
#include <cstdint>

/*
struct Ran {
	Ullong u,v,w;
	Ran(Ullong j) : v(4101842887655102017LL), w(1) {
		u = j ^ v; int64();
		v = u; int64();
		w = v; int64();
	}
	inline Ullong int64() {
		u = u * 2862933555777941757LL + 7046029254386353087LL;
		v ^= v >> 17; v ^= v << 31; v ^= v >> 8;
		w = 4294957665U*(w & 0xffffffff) + (w >> 32);
		Ullong x = u ^ (u << 21); x ^= x >> 35; x ^= x << 4;
		return (x + v) ^ w;
	}
	inline Doub doub() { return 5.42101086242752217E-20 * int64(); }
	inline Uint int32() { return (Uint)int64(); }
};
*/
typedef struct mrand_t{
  int type;
  #if defined(__linux__) || defined(__unix__)
    struct drand48_data buf0;
  #endif
  std::default_random_engine eng;
  std::uniform_real_distribution<double> distr;
  std::uniform_int_distribution<> distrInt;
  unsigned int rand_r_seed;
  unsigned short xsubi[3];
  //below are states for nr. After comparing it should be removed.
  unsigned long long nr_uvw[3];
  uint64_t xo[4]; // xoshiro256+ state (type 5)
  double nr_inv_rec;
  unsigned long long nr_int64(){
    unsigned long long u,v,w;
    u= nr_uvw[0];v=nr_uvw[1];w=nr_uvw[2];
    u = u * 2862933555777941757LL + 7046029254386353087LL;
    v ^= v >> 17; v ^= v << 31; v ^= v >> 8;
    w = 4294957665U*(w & 0xffffffff) + (w >> 32);
    unsigned long long x = u ^ (u << 21); x ^= x >> 35; x ^= x << 4;
    nr_uvw[0] = u ;nr_uvw[1]=v;nr_uvw[2]=w;
    return (x + v) ^ w;
  }
}mrand_t;

//type=0 is drand48 style
//type=1 is osx compatible
//type=2 is rand_r
//type=3 is erand, the most recent member of the family.
//type=4 is ran from nr
//type=5 is xoshiro256+ (Blackman & Vigna 2021), inlined below
mrand_t *mrand_alloc(int type_a, long int seedval);
void mrand_destroy(mrand_t *mr);
double mrand_pop_other(mrand_t *mr);

/*
  xoshiro256+ - https://prng.di.unimi.it/xoshiro256plus.c
  Blackman, D., & Vigna, S. (2021). Scrambled linear pseudorandom number generators.
  ACM Transactions on Mathematical Software, 47(4), 1-32. https://doi.org/10.1145/3460772
  The upper 53 bits are used for doubles; the weak low bits are never used.
*/
static inline uint64_t mrand_rotl(const uint64_t x, int k){
  return (x << k) | (x >> (64 - k));
}
static inline uint64_t mrand_xoshiro_next(mrand_t *mr){
  uint64_t *s = mr->xo;
  const uint64_t result = s[0] + s[3];
  const uint64_t t = s[1] << 17;
  s[2] ^= s[0];
  s[3] ^= s[1];
  s[1] ^= s[2];
  s[0] ^= s[3];
  s[2] ^= t;
  s[3] = mrand_rotl(s[3], 45);
  return result;
}
// value in (0,1): the 53 upper bits plus a half step, so it is never 0.0 or 1.0
static inline double mrand_pop(mrand_t *mr){
  if(mr->type==5)
    return ((double)(mrand_xoshiro_next(mr) >> 11) + 0.5) * (1.0/9007199254740992.0);
  return mrand_pop_other(mr);
}
long mrand_pop_long(mrand_t *mr);
int Random_geometric_k(const double p,mrand_t *mr);

// distributions, all driven by mrand_pop
int    mrand_uniform_int(mrand_t *mr,int lo,int hi);         // [lo,hi]
double mrand_normal(mrand_t *mr,double mu,double sd);
double mrand_lognormal(mrand_t *mr,double mu,double sd);    // mu, sd of the log
double mrand_exponential(mrand_t *mr,double rate);
int    mrand_poisson(mrand_t *mr,double lambda);
double mrand_gamma(mrand_t *mr,double shape,double scale);
#endif
