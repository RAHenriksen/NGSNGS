#ifndef NGSNGS_MISC_H
#define NGSNGS_MISC_H
#include "fasta_sampler.h"
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <cstdint>
#include <set>
#include <vector>
#include <atomic>
#include <string>

extern std::atomic<int> caught_signal;
void check_file_paths(const std::vector<const char*> &inputs,const std::vector<std::string> &outputs);

void ReversComplement(char* seq);

// The deamination (-m) at the ends of the molecules: C>T at the first base and G>A at the last, from
// the molecules before and after the damage. Each thread counts its own; they are added up when the
// threads are done, and printed once.
typedef struct{
  size_t c5,ct5; // molecules with a C at the first base, and those of them where it became T
  size_t g3,ga3; // molecules with a G at the last base, and those of them where it became A
  size_t c5cpg,ct5cpg,g3cpg,ga3cpg; // the same for a C or G of a CpG (-meth, -udg)
}end_damage_t;
// first and last are the first and last base of the molecule before the damage, seq the molecule after
void count_end_damage(end_damage_t *d,char first,char last,const char *seq,size_t len);
// with -meth/-udg: second is the second base of the molecule and second_last the base before the last,
// before the damage, so the first and last base can be told to be part of a CpG
void count_end_damage_cpg(end_damage_t *d,char first,char second,char second_last,char last,const char *seq,size_t len);
void add_end_damage(end_damage_t *sum,const end_damage_t *d);
// with cpg, also the deamination of the C and G of CpG, and of the other C and G
void print_end_damage(const end_damage_t *d,int cpg = 0);

void Complement(char* seq);

void reverseChar(char* str,int length);

void Complement_k(kstring_t* seq);

void ReversComplement_k(kstring_t* seq);

void CreateSeqQualKString(bam1_t *aln, kstring_t *Sequence, kstring_t *Quality,int offset);


BedEntry* readBedFile(const char* filename, int* entryCount); // Function to read BED file and store entries in an array of BedEntry

int compareBedEntries(const void* a, const void* b); // compare the entries

void sortBedEntries(BedEntry* entries, int entryCount); // sort the entries according to chromosome and coordinates

BedEntry* mergeOverlappingRegions(BedEntry* entries, int entryCount, int* mergedCount); //create the overlapping entries

BedEntry* checkbedentriesfasta(fasta_sampler *fs,BedEntry* entries,int entryCount,int* ReferenceCount);

BedEntry* maskbedentriesfasta(fasta_sampler *fs,BedEntry* entries,int entryCount,int* ReferenceCount);

void write_bgzf_or_die(BGZF *fp, const char *data, size_t length);

void write_sam_or_die(samFile *fp, const sam_hdr_t *hdr, const bam1_t *rec);

// parse exactly four comma separated numbers into out, e.g. "0.024,0.36,0.68,0.0097";
// anything else is an error: die("<opt> expects four numbers <what>, got: <str>")
void parse_four_numbers(const char *opt,const char *what,const char *str,float out[4]);
// -m: nv, Delta_s and Delta_d are probabilities and Lambda the parameter of a geometric distribution
void check_briggs_params(const float p[4]);
// -indel: InsProb, DelProb, InsParam and DelParam in [0,1]
void check_indel_params(const float p[4]);
// the value of an option as an integer or a finite number; anything else is an error
long long parse_integer(const char *opt,const char *val);
double parse_number(const char *opt,const char *val);

// out = prefix + suffix, e.g. the output name "Sim" + ".fq"; an error if it does not fit in size
void file_name(char *out,size_t size,const char *prefix,const char *suffix);

// largest |value| of -s: the seed is stored times 1000 in 64 bits
#define NGSNGS_SEED_MAX 9223372036854775LL
// the seed used when -s is not given, drawn from the time and the process ID, in [0,NGSNGS_SEED_MAX]
int64_t draw_seed();
// the value of -s; an error if it is not an integer in [-NGSNGS_SEED_MAX,NGSNGS_SEED_MAX]
int64_t parse_seed(const char *val);
// the value of -rng: an integer from 0 to 5, or -1 (the default, 5) with a warning if it is anything else
int parse_rng(const char *val);
// the value of -qs: an error if it is not an integer from 1 to 93, the highest quality fastq and sam can hold
int parse_fixed_quality(const char *val);

// print "Error: <message>" and exit(1); printf-style
[[noreturn]] void die(const char *fmt,...) __attribute__((format(printf,1,2)));

// One per parser invocation. Both spellings share the first name as their key.
class cli_options {
  std::set<std::string> seen;
public:
  bool match(const char *arg,const char *name,const char *alias = nullptr);
};

// The value of the command line option *argv: steps argv on to it, or stops with an error if the
// command line ends at the option
char *option_value(char **&argv);

// print "Warning: <message>" and continue; printf-style
void warn(const char *fmt,...) __attribute__((format(printf,1,2)));

#endif
