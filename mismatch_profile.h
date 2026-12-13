#ifndef MISMATCH_PROFILE_H
#define MISMATCH_PROFILE_H

#include "mrand.h"

// A position specific substitution profile for the ends of the molecules: a -mf file, or a
// metaDMG mismatch matrix (-m3, .bdamage.gz) converted to one.
//
// freq has 8 blocks of cycles rows: 5' A, T, G, C and then 3' A, T, G, C, the 3' rows counted from
// the last base. Each row is the cumulative frequencies of A, T, G, C for that base at that position.
typedef struct{
  double *freq;
  int cycles;   // positions per end
}mismatch_profile_t;

// Loads the -mf file mf_file or the -m3 file m3_file (exactly one of them). With m3_file and
// m3_dump, the converted profile is also written to the file m3_dump, as a -mf file.
mismatch_profile_t *mismatch_profile_load(const char *mf_file,const char *m3_file,const char *m3_dump);

// p may be NULL
void mismatch_profile_free(mismatch_profile_t *p);

// Substitutes the bases at the ends of seq (the molecule from its 5' to its 3' end) with the profile.
// Returns 0 no substitution, 1 at the 5' end, 2 at the 3' end, 3 at both.
int mismatch_profile_apply(char *seq,int seqlen,mrand_t *mr,const mismatch_profile_t *p);

#endif
