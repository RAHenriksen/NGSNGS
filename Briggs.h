/*
  part of NGSNGS
  the Briggs et al. 2007 damage model for Roche 454 libraries, -m Roche454, where the strands are
  separated with biotin and only one strand of each molecule is sequenced; the model for -m Illumina,
  where both strands and their copies are sequenced, is SimBriggsModel2 in Briggs2.h
*/

#ifndef BRIGGS_H
#define BRIGGS_H
#include "mrand.h"

// Deaminates seq (5' to 3', length L) in place; returns 1 if any base was deaminated, else 0.
int briggs_biotin(char *seq,int L,double nv,double lambda,double delta_s,double delta_d,mrand_t *mr);

#endif /* BRIGGS_H */
