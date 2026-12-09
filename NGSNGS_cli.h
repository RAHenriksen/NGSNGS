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
  int sim_mode;               //simulation mode
  int threads;                //sampling threads, used internally by pthread_create
  int compress_threads;       //compression threads, used external by bgzf_mt and set_hts_options
  size_t nreads;              //Number of reads to simulate
  double coverage;            //Depth of coverage across the entire genome, estimated from rlen, flen, genomsize
  int seed;                   //Local seeds are computed from the global. Only one seed needs to be supplied
  int seed_given;             //1 if the seed was given with -s, 0 if it is the time
  outputformat_e out_format;  //fq, fq.gz, fa, fa.gz, sam, bam, cram
  char *out_name;             //prefix for output name
  char *vcf_dump;             //prefix for internal file recording potential variations to reference genome
  char *indel_dump;           //prefix for internal file recording of sequencing errors specific for indels
  char *variant_dump;         //prefix for internal file recording the stochastic variations added to reference genome
  char *reference;            //full filename for reference fasta
  seqtype_e seq_type;         //singleend or paired end.
  char *adapter1;             //actual adapter sequence, R1, not flipped, reversed or completemented
  char *adapter2;             //actual adapter sequence, R2, not flipped, reversed or completemented
  char *qual_profile1;        //filename for quality prof, for R1 or SE
  char *qual_profile2;        //filename for quality prof, for R2 used only in PE
  int fixed_qual;
  char *sub_profile;          //filename for misincorperation, typespecific and position specific
  char *mismatch_matrix;
  char *m3_dump;
  int do_seq_err;             //adding potential sequencing errors
  char *pmd_illumina;         //the four briggs parameters for the none biotin model
  char *pmd_roche454;         //the four briggs parameters in relation to Biotin
  float pmd_param[4];         //-m parsed: nv,Lambda,Delta_s,Delta_d
  int duplicates;             //for the none biotin model, four potential fragments with independent deamination pattern are possible to generate, default PCR=1
  int cycle_length;           //cycle length with the maximum number of nucleotides to be generated, independent of the fragment length
  int lower_limit;            //lower limit of fragment lengths, with some distributions perhaps having values in the pdf below 0, default of 30 due to the deamination
  int frag_length;            //fragment length when fixed
  char *length_file;          //filename for distribution of frag lengths
  char *length_dist;          //name of pdf used for simulating fraglengths (incl parameters)
  char *poly;                 //poly-X tail, added after the adapter sequence if output reade are lower than inferred cycle length, e.g. -p G or -p A
  char *chromosomes;          //subsetting chromosome of interested, -chr chrX
  char *bed_file;
  long flanking_region;
  int rng_type;               //pseudo-random number generator type, drand48 or rand or drand48_r etc
  char *vcf_file;             //filename for bcf
  char *command;              //actual command run in same order
  int indiv_idx;              //samplename from VCF/BCF file
  char *indiv_name;           //samplename from VCF/BCF file
  int align;                  //Storing sequence reads with- or without alignment information in the sequence alignment map/format
  size_t buffer_length;       //buffer size for kstring length
  char *indel;                //adding stochastic indels
  float indel_param[4];       //-indel parsed: InsProb,DelProb,InsParam,DelParam
  double mutation_rate;       //fixated mutation rate to alter reference genome
  int generations;            //mutation rate for a certain number of generations which alters the reference genome
  size_t ref_variations;      //adding a fixed number of variations to the reference genome
  int mask_bed;

  // set by main from the options above, before simulate_reads
  int read_cycle;             //maximum read length: -cl, the cycles of -q1, or the mean fragment length
  int length_type;            //0 for -l, 1 for -lf, 2-7 for the distributions of -ld
  double length_par1;         //the parameters of -ld
  double length_par2;
  int add_adapter;            //-a1 is given
  int qual_offset;            //added to the quality scores: 33 for fastq, 0 for sam/bam/cram
  int do_illumina;            //-m Illumina
  int do_roche454;            //-m Roche454
  int do_indel;               //-indel is given
  int do_mismatch;            //1 for -mf, 2 for -m3
}arg_struct;
// -h or -v
int help_page(FILE *fp);
arg_struct *getpars(int argc,char ** argv);
void arg_struct_destroy(arg_struct *mypars);
#endif
