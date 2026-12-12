#ifndef ADD_INDEL_H
#define ADD_INDEL_H
#include <cstring>//for strcmp
#include <cstdio>//for stderr
#include <cassert>//for assert
#include "mrand.h"
#include "fasta_sampler.h"
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <vector>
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

// Adds random insertions and deletions to seq (and qual, if not NULL); see add_indels.cpp.
// pars: insertion rate, deletion rate (per base), insertion and deletion length (geometric parameters).
// readlength > 0 leaves the middle of a fragment longer than two reads alone (ngsngs); 0 lets every base change (amplicon).
// cols, if not NULL, gets the alignment of the result against the input: 'M', 'I' or 'D' per column.
void apply_indels(mrand_t *mr,kstring_t *seq,kstring_t *qual,int qual_offset,const double *pars,int readlength,
                  kstring_t *cols,indel_dump_t *dump,int *ops);

// The CIGAR of bases first .. first+n-1 of a sequence with the columns cols from apply_indels, against the
// sequence before the indels; *ref_offset is the number of its bases before the first aligned base.
void cigar_from_columns(const char *cols,size_t ncols,int first,int n,std::vector<uint32_t> &cigar,hts_pos_t *ref_offset);

// The CIGAR of a read after apply_indels, from its CIGAR before and the columns (in the CIGAR's orientation);
// *ref_offset is the number of reference bases the read now starts later.
void merge_indels_into_cigar(const uint32_t *cigar,size_t n_cigar,const char *cols,size_t ncols,
                             std::vector<uint32_t> &out,hts_pos_t *ref_offset);

// Makes the ends of a CIGAR valid: insertions there become soft clips, deletions there are left out
// (*ref_offset grows by those at the start).
void clip_cigar_ends(std::vector<uint32_t> &cigar,hts_pos_t *ref_offset);

#endif
