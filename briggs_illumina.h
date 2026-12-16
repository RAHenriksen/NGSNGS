/*
  part of NGSNGS
  the Briggs et al. 2007 damage model for libraries where both strands of the molecule are sequenced,
  -m Illumina; the model for -m Roche454 is briggs_roche in briggs_roche.h
*/

#ifndef BRIGGS_ILLUMINA_H
#define BRIGGS_ILLUMINA_H
#include "mrand.h"
#include "methylation.h"

// Damages the double-stranded molecule ori (L bases, 5' to 3', not changed) and writes its four products to res[0..3]: the strand of ori, the other strand,
// and their reverse complements. Each res[i] must hold L+1 bytes, zero from position L on; with res[2]
// and res[3] NULL only res[0] is made (res[1] is used while damaging).
// With meth (-meth/-udg) the methylated C of mask deaminate with its rates and UDG removes the C>T of the
// others; NULL for neither. Returns 1 if any base was deaminated, else 0.
int briggs_illumina(const char *ori,int L,double nv,double lambda,double delta_s,double delta,mrand_t *mr,char **res,
                    const methylation_t *meth = NULL,const unsigned char *mask = NULL);

#endif /* BRIGGS_ILLUMINA_H */
