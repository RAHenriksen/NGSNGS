#include "alias_sampler.h"
#include "NGSNGS_misc.h"

alias_sampler_t *alias_sampler_alloc(const double *w,int n){
  /*
  alias_sampler_alloc - Builds the alias table of the weights w: each of the n columns holds the
  probability n*w[i]/sum(w) that is below 1 (a "small" outcome), topped up by a "large" outcome,
  its alias.
  */
  if(n <= 0)
    die("A sampler needs at least one outcome, not %d",n);
  double sum = 0;
  for(int i=0;i<n;i++){
    if(w[i] < 0)
      die("A sampler got the negative weight %f (outcome %d)",w[i],i);
    sum += w[i];
  }
  if(sum <= 0)
    die("A sampler got only weights of 0");

  alias_sampler_t *s = new alias_sampler_t;
  s->n = n;
  s->alias = new int[n];
  s->prob = new double[n];

  // the weights scaled to a mean of 1, and the outcomes below 1 (small) and at least 1 (large),
  // both stacks with the lowest index on top
  double *p = new double[n];
  int *small = new int[n];
  int *large = new int[n];
  int nsmall = 0,nlarge = 0;
  for(int i=0;i<n;i++)
    p[i] = w[i] * n / sum;
  for(int i=n-1;i>=0;i--){
    if(p[i] < 1)
      small[nsmall++] = i;
    else
      large[nlarge++] = i;
  }

  // each small outcome fills the rest of its column with a large one, which then has that less
  while(nsmall && nlarge){
    int a = small[--nsmall];
    int g = large[--nlarge];
    s->prob[a] = p[a];
    s->alias[a] = g;
    p[g] = p[g] + p[a] - 1;
    if(p[g] < 1)
      small[nsmall++] = g;
    else
      large[nlarge++] = g;
  }
  // the columns left keep their own outcome; for small ones that can only come of rounding
  while(nlarge){
    int g = large[--nlarge];
    s->prob[g] = 1;
    s->alias[g] = g;
  }
  while(nsmall){
    int a = small[--nsmall];
    s->prob[a] = 1;
    s->alias[a] = a;
  }

  delete[] p;
  delete[] small;
  delete[] large;
  return s;
}

void alias_sampler_free(alias_sampler_t *s){
  if(s == NULL)
    return;
  delete[] s->alias;
  delete[] s->prob;
  delete s;
}
