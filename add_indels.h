#ifndef ADD_INDEL_H
#define ADD_INDEL_H
#include <cstring>//for strcmp
#include <cstdio>//for stderr
#include <cassert>//for assert
#include "mrand.h"
#include "fasta_sampler.h"
#include <htslib/kstring.h>
#include "RandSampling.h"

// The -DumpIndel record of a fragment: info is the line written after the read id, ins and del
// are scratch space for the lists of insertions and deletions. All three grow as needed, so a long
// fragment with many indels is never cut off. Start zeroed ({}) and free with indel_dump_free.
typedef struct{
  kstring_t info;
  kstring_t ins;
  kstring_t del;
}indel_dump_t;
void indel_dump_free(indel_dump_t *d);

//pars is a general placeholder used for representing general parameters. Currently it is , insertion rate (prob), deletion rate (prob), insertion length(expontial lambda),deletion length(expontial lambda),
void add_indel(mrand_t *mr,char **fragp,size_t *cap,int readlength,double *pars,indel_dump_t *dump,int *ops);

//void add_indel_kstring(mrand_t *mr,kstring_t* seq,double *pars,char *INDEL_INFO,int* ops); As of 27-08-2024 it is to be added 

void add_indel_amplicon_fa(mrand_t *mr,kstring_t* seq,double *pars,int* ops);

void add_indel_amplicon_fqbam(mrand_t *mr,kstring_t* seq,kstring_t* qual,double *pars,int* ops,int ErrProbTypeOffset);

#endif
