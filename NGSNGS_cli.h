#ifndef NGSNGSCLI_H
#define NGSNGSCLI_H
#include <cstdlib>
#include <ctime>
#include <cstring>
#include <cstdio>
#include <cstdint>
enum outputformat_e {unknownT, faT, fagzT, fqT, fqgzT, samT, bamT,cramT };
enum seqtype_e {unknownTT, SE,PE};
enum dist_e {unknownDist,Uni,Norm,LogNorm,Pois,Exp,Gam};
enum poly_nt {unknownNt,A,G,C,T,N};

typedef struct{
  int sim_mode;               //1 for -circ (reads may run over the chromosome end), 0 otherwise
  int threads;                //sampling threads (-t)
  int compress_threads;       //compression threads for the output (-t2)
  size_t nreads;              //number of reads (-r), or computed from -c
  double coverage;            //depth of coverage (-c)
  int64_t seed;               //the seed of -s (seed_arg) times 1000; the thread seeds are seed+threadno
  int64_t seed_arg;           //the value of -s, or the one drawn from the time and the PID if -s is not given
  int seed_given;             //1 if the seed was given with -s, 0 if it was drawn
  outputformat_e out_format;  //-f: fa, fa.gz, fq, fq.gz, sam, bam, cram
  char *out_name;             //prefix of the output files (-o)
  char *vcf_dump;             //prefix of the file with the variants added from -vcf (-DumpVCF)
  char *indel_dump;           //prefix of the file with the indels added to the reads (-DumpIndel)
  char *variant_dump;         //prefix of the file with the variants of -mr/-v (-DumpVar)
  char *reference;            //reference fasta (-i)
  seqtype_e seq_type;         //single-end or paired-end (-seq)
  char *adapter1;             //adapter sequence added after read 1 (-a1)
  char *adapter2;             //adapter sequence added after read 2 (-a2)
  char *qual_profile1;        //quality profile for read 1 or single-end reads (-q1)
  char *qual_profile2;        //quality profile for read 2 (-q2)
  int fixed_qual;             //fixed quality score (-qs), 0 if not given
  char *sub_profile;          //position specific misincorporation file (-mf)
  int do_seq_err;             //add sequencing errors from the quality scores, 0 with -ne
  char *pmd_illumina;         //parameters of -m Illumina (nv,Lambda,Delta_s,Delta_d)
  char *pmd_roche454;         //parameters of -m Roche454 (nv,Lambda,Delta_s,Delta_d)
  float pmd_param[4];         //-m parsed: nv,Lambda,Delta_s,Delta_d
  int duplicates;             //-dup: reads per molecule with -m Illumina, 1, 2 or 4 of its four products; 0 if not given
  int meth_given;             //-meth is given
  double meth_param[3];       //-meth parsed: fraction of CpG methylated, and the rates of 5mC (-1 if not given)
  int udg;                    //-udg: udg_e, 0 if not given
  int cycle_length;           //read cycle length (-cl), 0 if not given
  int lower_limit;            //shortest fragment length (-ll), default 30
  int frag_length;            //fixed fragment length (-l)
  char *length_file;          //fragment length file (-lf)
  char *length_dist;          //fragment length distribution and parameters (-ld)
  char *poly;                 //poly-X tail added after the adapter (-p)
  char *chromosomes;          //chromosomes to simulate from (-chr)
  char *bed_file;             //regions to simulate from, or to leave out with -bed-complement (-bed)
  long flanking_region;       //with -vcf only this many nt on each side of the variants (-flanking), -1 for all
  int rng_type;               //random number generator (-rng), -1 for the default of the platform
  char *vcf_file;             //variants added to the reference (-vcf)
  char *command;              //the command line, for the sam header
  int indiv_idx;              //individual in the vcf file by index (-id), -1 if not given
  char *indiv_name;           //individual in the vcf file by name (-name)
  int align;                  //write the alignment in sam/bam/cram, 0 with -na
  size_t buffer_length;       //size of the output buffer of each thread (-bl)
  char *indel;                //indel parameters (-indel)
  float indel_param[4];       //-indel parsed: InsProb,DelProb,InsParam,DelParam
  double mutation_rate;       //mutation rate for random variants in the reference (-mr)
  int generations;            //generations for -mr (-g)
  size_t ref_variations;      //number of random variants in the reference (-v)
  int mask_bed;               //1 for -bed-complement: simulate from everything but the regions

  // set by main from the options above, before simulate_reads
  int read_cycle;             //maximum read length: -cl, the cycles of -q1, or the mean fragment length
  double mean_length;         //mean sequenced length of a fragment, for the number of reads of -c
  int length_type;            //0 for -l, 1 for -lf, 2-7 for the distributions of -ld
  double length_par1;         //the parameters of -ld
  double length_par2;
  int add_adapter;            //-a1 is given
  int qual_offset;            //added to the quality scores: 33 for fastq, 0 for sam/bam/cram
  int do_illumina;            //-m Illumina
  int do_roche454;            //-m Roche454
  int do_indel;               //-indel is given
}arg_struct;
// -h or -v
int help_page(FILE *fp);
arg_struct *getpars(int argc,char ** argv);
void arg_struct_destroy(arg_struct *mypars);
#endif
