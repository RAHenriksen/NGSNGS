#ifndef SAMPLE_QSCORES_H
#define SAMPLE_QSCORES_H
#include "mrand.h"
#include "RandSampling.h"
#include <htslib/kstring.h>

ransampl_ws ***ReadQuality(char *ntqual, double *ErrProb, int ntcharoffset,const char *freqfile,int &inferredreadcycle);
// Qualities from a quality profile (ws from ReadQuality, ncycles positions) and, with sim_error, sequencing
// errors; returns 1 if a sequencing error was made. A read longer than the profile is an error.
int sample_qualities(char *bases,char *quals,int len,ransampl_ws ***ws,int ncycles,const char *nt_quals,
                     mrand_t *mr,int sim_error,int offset);

// The fixed quality qual (phred) for every base (quals may be NULL) and, with sim_error, sequencing errors.
int sample_fixed_quality(char *bases,char *quals,int qual,int len,mrand_t *mr,int sim_error,int offset);

#endif
