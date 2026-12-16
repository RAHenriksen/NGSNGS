#include "briggs_illumina.h"
#include "mrand.h"
#include "NGSNGS_misc.h"
#include "methylation.h"

#include <cstring>
#include <cmath>

int briggs_illumina(const char *ori,int L,double nv,double lambda,double delta_s,double delta,mrand_t *mr,char **res,
                    const methylation_t *meth,const unsigned char *mask){
  /*
  briggs_illumina - the Briggs et al. 2007 damage model for libraries where both strands of the molecule
  are sequenced, -m Illumina. Returns 1 if any base was deaminated, else 0.

  The molecule is double-stranded: rasmus is the strand of ori and thorfinn the complementary strand,
  in the same orientation. Each end has a single-stranded 5' overhang with probability 1/2, of
  geometric length (lambda), where C becomes T with probability delta_s; the other strand is filled in
  from it by blunt-end repair, so a C>T on one strand is a G>A on the other. In the double-stranded part
  a C becomes T with probability delta: with a nick on each strand (m on rasmus, n on thorfinn, each at
  a position with probability nv), a strand is copied from the other one beyond the other's nick, and
  the strands are damaged independently between the nicks.

  @param ori       the molecule, 5' to 3' on either strand (the caller turns it to its strand); not changed.
                   It used to be reverse complemented here for the - strand too, after the caller had done
                   so, which put every molecule back on the + strand while the read name said -
  @param res       four buffers of L+1 bytes each, zero from position L on, for the four products:
                   rasmus, thorfinn (reversed to 5' to 3'), and the reverse complements of thorfinn and
                   rasmus. With res[2] and res[3] NULL only rasmus is made (res[1] is still used for
                   thorfinn while damaging, but is not reversed)
  @param meth      -meth/-udg, or NULL: the methylated C (mask, METH_TOP for rasmus and METH_BOTTOM for
                   thorfinn) deaminate with their own rates, and UDG removes the C>T of the others.
                   The random numbers drawn are the same with and without it
  */

  // overhang lengths
  int l = 0;
  int r = L-1;
  while (l+r > L-2){
    l = 0;
    r = 0;
    double u_l = mrand_pop(mr);
    double u_r = mrand_pop(mr);
    if (u_l > 0.5)
      l = (int) Random_geometric_k(lambda,mr);
    if (u_r > 0.5)
      r = (int) Random_geometric_k(lambda,mr);
  }

  char *rasmus = res[0];
  char *thorfinn = res[1];
  char *thorfinn_rev_comp = res[2];
  char *rasmus_rev_comp = res[3];

  strncpy(rasmus,ori,L);
  strncpy(thorfinn,ori,L);
  Complement(thorfinn);

  int IsDeam = 0;

  // left 5' overhang, on rasmus; thorfinn is filled in from it
  /*
    5' CGTATACATAGGCACTATATCGACCACACT 3' rasmus
    3'        TATCCGTGATATAGCTGGTGTGA 5' thorfinn
  */
  for (int i = 0; i<l; i++){
    if ((rasmus[i] == 'C' || rasmus[i] == 'c') && mrand_pop(mr) < meth_rate(meth,mask,i,METH_TOP,delta_s,1)
        && meth_kept(meth,mask,i,METH_TOP,L)){
      rasmus[i] = 'T';
      thorfinn[i] = 'A';
      IsDeam = 1;
    }
  }

  // right 5' overhang, on thorfinn; rasmus is filled in from it
  /*
    5' CGTATACATAGGCACTATATCGACC       3' rasmus
    3' GCATATGTATCCGTGATATAGCTGGTGTGAC 5' thorfinn
  */
  for (int j = 0; j < r; j++){
    if ((thorfinn[L-j-1] == 'C' || thorfinn[L-j-1] == 'c') && mrand_pop(mr) < meth_rate(meth,mask,L-j-1,METH_BOTTOM,delta_s,1)
        && meth_kept(meth,mask,L-j-1,METH_BOTTOM,L)){
      rasmus[L-j-1] = 'A';
      thorfinn[L-j-1] = 'T';
      IsDeam = 1;
    }
  }

  if (nv > 0){
    // the nick on rasmus, m
    double u_nick_m = mrand_pop(mr);
    double P_m = nv/((L-l-r-1)*nv+1-nv);
    int p_nick_m = l;
    double CumPm = P_m;
    while ((u_nick_m > CumPm) && (p_nick_m < L-r-1)){
      CumPm += P_m;
      p_nick_m +=1;
    }

    // the nick on thorfinn, n, given m; counted from the other end
    int p_nick_n = r; // only left unset when the overhangs cover the fragment, and then it is never read
    double u_nick_n = mrand_pop(mr);
    double CumPn;
    if (p_nick_m < L-r-1){
      p_nick_n = L-p_nick_m-2;
      CumPn = nv;
      double q = 1; // (1-nv)^(p_nick_m+p_nick_n-L+2), kept up to date instead of pow on every step
      while((u_nick_n > CumPn) && (p_nick_n < L-l-1)){
        p_nick_n +=1;
        q *= 1-nv;
        CumPn += nv*q;
      }
    }
    else if(p_nick_m == L-r-1){
      p_nick_n = r;
      CumPn = nv;
      double q = 1; // (1-nv)^(p_nick_n-r)
      while((u_nick_n > CumPn) && (p_nick_n < L-l-1)){
        p_nick_n +=1;
        q *= 1-nv;
        CumPn += nv*q;
      }
    }

    for (int i = l; i < L-r; i++){
      if (i<L-p_nick_n-1 && (rasmus[i] == 'C' || rasmus[i] == 'c')){
        // before the nick on thorfinn: thorfinn is copied from rasmus
        if (mrand_pop(mr) < meth_rate(meth,mask,i,METH_TOP,delta,0) && meth_kept(meth,mask,i,METH_TOP,L)){
          rasmus[i] = 'T';
          thorfinn[i] = 'A';
          IsDeam = 1;
        }
      }
      else if (i>p_nick_m && (thorfinn[i] == 'C' || thorfinn[i] == 'c')){
        // after the nick on rasmus: rasmus is copied from thorfinn
        if (mrand_pop(mr) < meth_rate(meth,mask,i,METH_BOTTOM,delta,0) && meth_kept(meth,mask,i,METH_BOTTOM,L)){
          rasmus[i] = 'A';
          thorfinn[i] = 'T';
          IsDeam = 1;
        }
      }
      else if(i>=L-p_nick_n-1 && i<=p_nick_m && (rasmus[i] == 'C' || rasmus[i] == 'c')){
        // between the nicks the strands are damaged independently
        if (mrand_pop(mr) < meth_rate(meth,mask,i,METH_TOP,delta,0) && meth_kept(meth,mask,i,METH_TOP,L)){
          rasmus[i] = 'T';
          IsDeam = 1;
        }
      }
      else if(i>=L-p_nick_n-1 && i<=p_nick_m && (thorfinn[i] == 'C' || thorfinn[i] == 'c')){
        if (mrand_pop(mr) < meth_rate(meth,mask,i,METH_BOTTOM,delta,0) && meth_kept(meth,mask,i,METH_BOTTOM,L)){
          thorfinn[i] = 'T';
          IsDeam = 1;
        }
      }
    }
  }

  // only the first product is wanted (amplicon): the others are not made
  if(res[2] == NULL && res[3] == NULL)
    return IsDeam;

  // thorfinn 5' to 3', and the reverse complements of both strands
  reverseChar(thorfinn,strlen(thorfinn));
  strcpy(rasmus_rev_comp,rasmus);
  ReversComplement(rasmus_rev_comp);
  strcpy(thorfinn_rev_comp,thorfinn);
  ReversComplement(thorfinn_rev_comp);

  return IsDeam;
}
