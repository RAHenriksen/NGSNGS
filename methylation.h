/*
  part of NGSNGS
  CpG methylation and UDG treatment for the deamination models (-meth, -udg with -m).

  A methylated C (5mC) deaminates to T, an unmethylated C to U. Without UDG both are read as T. UDG
  removes U but not T, so after UDG treatment only the C>T of methylated C are left: -udg full removes
  every C>T of an unmethylated C, -udg half keeps those at the first and last base of each strand (as
  partial UDG treatment leaves them). The strand breaks of the removed U are not simulated.

  Each CpG of a molecule is methylated with probability fraction, on both strands together; C outside
  CpG are unmethylated. A methylated C deaminates with its own rates (delta_s in the single-stranded
  overhangs, delta_d in the double-stranded part).
*/

#ifndef METHYLATION_H
#define METHYLATION_H
#include <cctype>
#include "mrand.h"

enum udg_e {udg_none = 0, udg_full = 1, udg_half = 2};

typedef struct{
  double fraction; // the fraction of CpG that is methylated (-meth)
  double delta_s;  // deamination rate of 5mC in single-stranded parts
  double delta_d;  // deamination rate of 5mC in double-stranded parts
  int udg;         // udg_e (-udg)
}methylation_t;

// the bits of a methylation mask: the C at this position on the strand of the sequence (top), or on
// the complementary strand (bottom, where the sequence has the G of a CpG)
#define METH_TOP 1
#define METH_BOTTOM 2

/*
  methylation_mask - marks the methylated C of seq (L bases, 5' to 3') in mask (L bytes). before and
  after are the bases next to the sequence in the genome ('N' if not known), so a C at the last base or
  a G at the first base can be part of a CpG. One random number is drawn for each CpG, unless every
  CpG or none is methylated.
*/
static inline void methylation_mask(const char *seq,int L,char before,char after,double fraction,
                                    mrand_t *mr,unsigned char *mask){
  for(int i=0;i<L;i++)
    mask[i] = 0;
  // the CpG at j,j+1, with j from -1 (before) to L-1 (after)
  for(int j=-1;j<L;j++){
    char c = j < 0 ? before : seq[j];
    char g = j+1 < L ? seq[j+1] : after;
    if(toupper((unsigned char)c) != 'C' || toupper((unsigned char)g) != 'G')
      continue;
    int methylated = fraction >= 1.0 ? 1 : fraction <= 0.0 ? 0 : mrand_pop(mr) < fraction;
    if(!methylated)
      continue;
    if(j >= 0)
      mask[j] |= METH_TOP;
    if(j+1 < L)
      mask[j+1] |= METH_BOTTOM;
  }
}

// the deamination rate of the C at position i of a strand (bit METH_TOP or METH_BOTTOM)
static inline double meth_rate(const methylation_t *m,const unsigned char *mask,int i,int bit,
                               double rate,int single_stranded){
  if(m == NULL || !(mask[i] & bit))
    return rate;
  return single_stranded ? m->delta_s : m->delta_d;
}

// 1 if the deamination of the C at position i of a strand of L bases is left after UDG treatment
static inline int meth_kept(const methylation_t *m,const unsigned char *mask,int i,int bit,int L){
  if(m == NULL || m->udg == udg_none || (mask[i] & bit))
    return 1;
  return m->udg == udg_half && (i == 0 || i == L-1);
}

#endif /* METHYLATION_H */
