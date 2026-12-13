#ifndef ALIAS_SAMPLER_H
#define ALIAS_SAMPLER_H

// Draws one of n outcomes with given weights in constant time, with Walker's alias method
// (after ransampl by Joachim Wuttke). The sampler holds no random number generator: the two
// uniform numbers come from the caller, so one sampler can be shared by threads.
typedef struct{
  int n;
  int *alias;    // the outcome a column passes to
  double *prob;  // the probability that a column keeps its own outcome
}alias_sampler_t;

// A sampler for the weights w[0..n-1]: not negative, not all 0, and they need not sum to 1
alias_sampler_t *alias_sampler_alloc(const double *w,int n);

// s may be NULL
void alias_sampler_free(alias_sampler_t *s);

// An outcome in [0,n), from two uniform numbers in [0,1): r1 picks the column, r2 the column's
// own outcome or its alias
static inline int alias_sampler_draw(const alias_sampler_t *s,double r1,double r2){
  int i = (int) (s->n * r1);
  if(i >= s->n)   // r1 rounded up to 1
    i = s->n-1;
  return r2 < s->prob[i] ? i : s->alias[i];
}

#endif
