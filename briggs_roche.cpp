#include "briggs_roche.h"
#include "mrand.h"

int briggs_roche(char *seq,int L,double nv,double lambda,double delta_s,double delta_d,mrand_t *mr){
  /*
  briggs_roche - the Briggs et al. 2007 damage model for Roche 454 libraries, -m Roche454, where the
  strands are separated with biotin and only one strand of each molecule is sequenced: deaminates seq
  in place and returns 1 if any base was deaminated, else 0.

  Each end has a single-stranded overhang with probability 1/2, of geometric length (lambda). In the
  overhangs C becomes T at the 5' end and G becomes A at the 3' end with probability delta_s. In the
  double-stranded part, C becomes T up to a nick and G becomes A after it, with probability delta_d;
  the nick is at each position with probability nv.

  @param seq  the molecule, 5' to 3'; changed in place
  @param L    its length; sequences shorter than 2 are left as they are
  */
  if (L < 2)
    return 0;
  int IsDeam = 0;

  // overhang lengths; the first two random numbers are drawn before the loop and each pass draws two
  // for the next one, as the model always did
  double dtemp1 = mrand_pop(mr);
  double dtemp2 = mrand_pop(mr);
  int left_overhang = 0;
  int right_overhang = L-1;
  while (left_overhang+right_overhang > L-2){
    left_overhang = 0;
    right_overhang = 0;
    double u_left = dtemp1;
    double u_right = dtemp2;
    dtemp1 = mrand_pop(mr);
    dtemp2 = mrand_pop(mr);
    if (u_left > 0.5)
      left_overhang = (int) Random_geometric_k(lambda,mr);
    if (u_right > 0.5)
      right_overhang = (int) Random_geometric_k(lambda,mr);
  }

  // every position is looked at once, before it is changed, so no copy of the sequence is needed
  for (int i = 0; i < left_overhang; i++){
    if ((seq[i] == 'C' || seq[i] == 'c') && mrand_pop(mr) < delta_s){
      seq[i] = 'T';
      IsDeam = 1;
    }
  }
  for (int i = 0; i < right_overhang; i++){
    if ((seq[L-i-1] == 'G' || seq[L-i-1] == 'g') && mrand_pop(mr) < delta_s){
      seq[L-i-1] = 'A';
      IsDeam = 1;
    }
  }

  // the nick in the double-stranded part
  double u_nick = mrand_pop(mr);
  double prob_place_nick = nv/((L-left_overhang-right_overhang-1)*nv+1-nv);
  int pos_nick = left_overhang;
  double cumd = prob_place_nick;
  while ((u_nick > cumd) && (pos_nick < L-right_overhang-1)){
    cumd += prob_place_nick;
    pos_nick +=1;
  }

  for (int i = left_overhang; i < L-right_overhang; i++){
    if ((seq[i] == 'C' || seq[i] == 'c') && i<=pos_nick){
      if (mrand_pop(mr) < delta_d){
        seq[i] = 'T';
        IsDeam = 1;
      }
    }
    else if ((seq[i] == 'G' || seq[i] == 'g') && i>pos_nick){
      if (mrand_pop(mr) < delta_d){
        seq[i] = 'A';
        IsDeam = 1;
      }
    }
  }
  return IsDeam;
}
