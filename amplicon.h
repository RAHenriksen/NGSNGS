#ifndef AMPLICON_H
#define AMPLICON_H
#include <cstring>//for strcmp
#include <cstdio>//for stderr
#include <cassert>//for assert
#include "briggs_roche.h"
#include "briggs_illumina.h"
#include "mrand.h"
#include "fasta_sampler.h"
#include "mismatch_profile.h"
#include "add_indels.h"
#include "amplicon_cli.h"
#include "NGSNGS_misc.h"
#include "sample_qscores.h"
#include <htslib/kstring.h>
#include <htslib/sam.h>

struct struct_for_amplicon_threads{
  BGZF* amplicon_in_fp;
  BGZF* amplicon_out_fp;  // Include the output file in the thread struct
  samFile* amplicon_in_sam;
  samFile* amplicon_out_sam; 
  bam_hdr_t *hdr;
  const hts_pos_t *circular_lengths; // indexed by tid, zero for linear references
  int filetype;
  int threadid;
  char* Briggs;
  int BriggsIllumina; // -m Illumina (briggs_illumina) rather than -m Roche454 (briggs_roche)
  char* Indel;
  int rng_type;
  int64_t Seed;
  
  int fixqual;
  int DoSeqErr;
  int DoSeqErrDist;
  const quality_profile_t *QualProfile; // -q, loaded for fasta input only

  const mismatch_profile_t *mismatch; // -mf; NULL without

  size_t moduloread;
  size_t totalLines;
  size_t linesPerThread;

  ampliconformat_e OutFormat;

  end_damage_t EndDamage; // the deamination at the ends of the reads this thread altered (-m)
};

void* ProcessFAFQ(void* args);

void* ProcessBAM(void* args);

void* AmpliconThreadInitialize(ampliconformat_e OutFormat,const char* Amplicon_in_fp,int filetype,const char* Amplicon_out_fp,const char* Subprofile,int threads,char *Briggs,int BriggsIllumina,char *Indel,int64_t seed,int rng_type,const char *command,int fixqual,int DoSeqErr,const char* QualProfile,int DoSeqErrDist,size_t moduloread,size_t totalLines,size_t linesPerThread);

#endif
