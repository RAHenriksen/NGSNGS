#ifndef SAMPLE_QSCORES_H
#define SAMPLE_QSCORES_H
#include "mrand.h"
#include "alias_sampler.h"
#include <htslib/kstring.h>

#define QUALITY_PROFILE_MAXBINS 100

// A nucleotide quality profile (-q, -q1, -q2): line 1 has the qualities, line 2 their error probabilities,
// then 5 blocks (A, T, G, C, N) with one cumulative line per cycle.
struct quality_profile_t{
  alias_sampler_t ***dist;                   // the sampler of each base (refToInt: A C G T N) and cycle
  int cycles;                            // the number of cycles
  int offset;                            // added to the qualities (33 for fastq, 0 for sam/bam/cram)
  char nt_qual[QUALITY_PROFILE_MAXBINS]; // the quality of each column, with offset added
  double err[QUALITY_PROFILE_MAXBINS];   // the error probability of each column (line 2)
};

quality_profile_t *quality_profile_load(const char *file,int offset);
void quality_profile_free(quality_profile_t *q); // q may be NULL

// Qualities from a quality profile and, with sim_error, sequencing errors; returns 1 if a sequencing
// error was made. A read longer than the profile is an error.
int sample_qualities(char *bases,char *quals,int len,const quality_profile_t *q,mrand_t *mr,int sim_error);

// The fixed quality qual (phred) for every base (quals may be NULL) and, with sim_error, sequencing errors.
int sample_fixed_quality(char *bases,char *quals,int qual,int len,mrand_t *mr,int sim_error,int offset);

#endif
