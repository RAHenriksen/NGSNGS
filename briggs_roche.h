/*
  part of NGSNGS
  the Briggs et al. 2007 damage model for Roche 454 libraries, -m Roche454, where the strands are
  separated with biotin and only one strand of each molecule is sequenced; the model for -m Illumina,
  where both strands and their copies are sequenced, is briggs_illumina in briggs_illumina.h
*/

#ifndef BRIGGS_ROCHE_H
#define BRIGGS_ROCHE_H
#include "mrand.h"
#include "methylation.h"

// Deaminates seq (5' to 3', length L) in place; returns 1 if any base was deaminated, else 0. With meth
// (-meth/-udg) the methylated C of mask deaminate with its rates and UDG removes the C>T of the others.
int briggs_roche(char *seq,int L,double nv,double lambda,double delta_s,double delta_d,mrand_t *mr,
                 const methylation_t *meth = NULL,const unsigned char *mask = NULL);

#endif /* BRIGGS_ROCHE_H */
