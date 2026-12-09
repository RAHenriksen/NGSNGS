#ifndef NGSNGSCLI_H
#define NGSNGSCLI_H
#include <cstdlib>
#include <ctime>
#include <cstring>
#include <cstdio>
enum outputformat_e {unknownT, faT, fagzT, fqT, fqgzT, samT, bamT,cramT };
enum seqtype_e {unknownTT, SE,PE};
enum dist_e {unknownDist,Uni,Norm,LogNorm,Pois,Exp,Gam};
enum poly_nt {unknownNt,A,G,C,T,N};

typedef struct{
  int simmode;              //simulation mode
  int SamplThreads;           //sampling threads, used internally by pthread_create
  int CompressThreads;        //compression threads, used external by bgzf_mt and set_hts_options
  size_t nreads;              //Number of reads to simulate
  double coverage;            //Depth of coverage across the entire genome, estimated from rlen, flen, genomsize
  int Glob_seed;              //Local seeds are computed from the global. Only one seed needs to be supplied
  int Glob_seed_binary;       //Local seeds are computed from the global. Only one seed needs to be supplied
  outputformat_e OutFormat;  //fq, fq.gz, fa, fa.gz, sam, bam, cram
  char *OutName;              //prefix for output name
  char *VCFDumpFile;          //prefix for internal file recording potential variations to reference genome
  char *IndelDumpFile;        //prefix for internal file recording of sequencing errors specific for indels
  char *VariantDumpFile;      //prefix for internal file recording the stochastic variations added to reference genome
  char *Reference;            //full filename for reference fasta
  seqtype_e seq_type;         //singleend or paired end.
  char *Adapter1;             //actual adapter sequence, R1, not flipped, reversed or completemented
  char *Adapter2;             //actual adapter sequence, R2, not flipped, reversed or completemented
  char *QualProfile1;         //filename for quality prof, for R1 or SE
  char *QualProfile2;         //filename for quality prof, for R2 used only in PE
  int FixedQual;
  char *SubProfile;           //filename for misincorperation, typespecific and position specific
  char *MisMatchMatrix_bdam;
  char *M3outname;
  int DoSeqErr;               //adding potential sequencing errors
  char *PMD_NonBiotin;               //the four briggs parameters for the none biotin model
  char *PMD_Biotin;         //the four briggs parameters in relation to Biotin
  float PMDParam[4];          //-m parsed: nv,Lambda,Delta_s,Delta_d
  int Duplicates;             //for the none biotin model, four potential fragments with independent deamination pattern are possible to generate, default PCR=1
  int CycleLength;            //cycle length with the maximum number of nucleotides to be generated, independent of the fragment length
  int LowerLimit;             //lower limit of fragment lengths, with some distributions perhaps having values in the pdf below 0, default of 30 due to the deamination
  int Length;                 //fragment length when fixed
  char *LengthFile;           //filename for distribution of frag lengths
  char *LengthDist;           //name of pdf used for simulating fraglengths (incl parameters)
  char *Poly;                 //poly-X tail, added after the adapter sequence if output reade are lower than inferred cycle length, e.g. -p G or -p A
  char *Chromosomes;          //subsetting chromosome of interested, -chr chrX
  char *BedFile;
  long flankingregion;
  int rng_type;               //pseudo-random number generator type, drand48 or rand or drand48_r etc
  char *vcffile;              //filename for bcf
  char *CommandRun;           //actual command run in same order
  int HeaderIndiv;            //samplename from VCF/BCF file
  char *NameIndiv;            //samplename from VCF/BCF file
  int Align;                  //Storing sequence reads with- or without alignment information in the sequence alignment map/format
  size_t KstrBuf;             //buffer size for kstring length
  char *Indel;                //adding stochastic indels
  float IndelParam[4];        //-indel parsed: InsProb,DelProb,InsParam,DelParam
  double mutationrate;        //fixated mutation rate to alter reference genome
  int generations;           //mutation rate for a certain number of generations which alters the reference genome
  size_t referencevariations; //adding a fixed number of variations to the reference genome
  int MaskBed;

  // set by main from the options above, before simulate_reads
  int ReadCycle;              //maximum read length: -cl, the cycles of -q1, or the mean fragment length
  int LengthType;             //0 for -l, 1 for -lf, 2-7 for the distributions of -ld
  double LengthPar1;          //the parameters of -ld
  double LengthPar2;
  int AddAdapt;               //-a1 is given
  int QualOffset;             //added to the quality scores: 33 for fastq, 0 for sam/bam/cram
  int DoNonBiotin;            //-m Illumina
  int DoBiotin;               //-m Roche454
  int DoIndel;                //-indel is given
  int DoMisMatch;             //1 for -mf, 2 for -m3
}argStruct;
// -h or -v
int help_page(FILE *fp);
argStruct *getpars(int argc,char ** argv);
void argStruct_destroy(argStruct *mypars);
#endif
