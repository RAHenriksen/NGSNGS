#ifndef SAMPLING_H
#define SAMPLING_H
#define LENS 10000
// reads shorter than this are discarded
#define MIN_READ_LENGTH 20
#include "NGSNGS_cli.h"
#include "fasta_sampler.h"
#include "NGSNGS_misc.h"
#include "sample_qscores.h"
#include "mismatch_profile.h"
#include "methylation.h"

struct Parsarg_for_Sampling_thread{
  fasta_sampler *reffasta;
  int simmode;
  int threadno;
  int totalThreads; //<- this contains the total number of threads. This is shared among all threads

  int* FragLen;
  double* FragFreq;
  int No_Len_Val;
  double distparam1;
  double distparam2;
  int LengthType;

  const quality_profile_t *qual_r1; // the quality profiles (-q1, -q2); NULL with -qs
  const quality_profile_t *qual_r2;
  int FixedQual_r1r2;
  int qsreadcycle;
  
  const mismatch_profile_t *mismatch; // -mf; NULL without

  int64_t threadseed;
  size_t reads;
  size_t BufferLength;
  
  BGZF **bgzf_fp;

  samFile *SAMout;
  sam_hdr_t *SAMHeader;
  bam1_t **list_of_reads;
  int LengthData;
  int MaximumLength;

  int AddAdapt;
  const char* Adapter_1;
  const char* Adapter_2;

  int DoNonBiotin;
  int DoBiotin;
  float *BriggsParam;
  int Duplicates;
  const methylation_t *Meth; // -meth/-udg; NULL without
  
  const char* SizeFile;
  const char* SizeFileFlag;
  int FixedSize;

  int lowerlimit;
  int maxreadlength;
  
  outputformat_e OutputFormat;
  seqtype_e SeqType;

  int DoSeqErr;
  int Align;
  char PolyNt;

  int rng_type;
  float *IndelFuncParam;
  int DoIndel;
  const char* IndelDumpFile;

  int bedfilesample;

  end_damage_t EndDamage; // the deamination at the ends of the molecules this thread made (-m)
};

void* Sampling_threads(void *arg);


#endif
