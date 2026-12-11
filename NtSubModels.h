#ifndef NTSUBMODELS_H
#define NTSUBMODELS_H
#include "mrand.h"
#include <htslib/kstring.h>
#include <map>
#include "htslib/bgzf.h"
#include <zlib.h>

void ErrorSub(double randval,char seqchar[], int pos);

void MisMatchFileArray(double* freqval,const char* filename,int &mismatchcyclelength,int &elements);

// Substitutes the bases at the ends of seq with the frequencies of a -mf/-m3 file (see NtSubModels.cpp).
// Returns 0 no substitution, 1 at the 5' end, 2 at the 3' end, 3 at both.
int apply_mismatch_profile(char *seq,int seqlen,mrand_t *mr,const double *freqval,int LEN);

typedef struct{
  int nreads;//this is nalignements
  double *fwD;
  double *bwD;
}mydataD;

std::map<int, mydataD> load_mismatch(const char* fname,int &printlength);

void parse_mismatch_Data(mydataD &md,double **dat,int howmany);

void MisMatchMetaFileArray(double* freqval,const char* filename,int &mismatchcyclelength,int &num_elem,const char* fileoutname);


#endif
