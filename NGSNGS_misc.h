#ifndef NGSNGS_MISC_H
#define NGSNGS_MISC_H
#include "fasta_sampler.h"
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/bgzf.h>

void ReversComplement(char* seq);

void Complement(char* seq);

void reverseChar(char* str,int length);

void Complement_k(kstring_t* seq);

void ReversComplement_k(kstring_t* seq);

void CreateSeqQualKString(bam1_t *aln, kstring_t *Sequence, kstring_t *Quality,int offset);

char* PrintCigarBamSet1(size_t n_cigar,const uint32_t *cigar);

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

// out = prefix + suffix, e.g. the output name "Sim" + ".fq"; an error if it does not fit in size
void file_name(char *out,size_t size,const char *prefix,const char *suffix);

// print "Error: <message>" and exit(1); printf-style
[[noreturn]] void die(const char *fmt,...) __attribute__((format(printf,1,2)));

// print "Warning: <message>" and continue; printf-style
void warn(const char *fmt,...) __attribute__((format(printf,1,2)));

#endif
