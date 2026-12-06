#ifndef VCF_CIRKUS_H
#define VCF_CIRKUS_H
// everything that reads a VCF/BCF file: -vcf, --capture and -linkage
#include <map>
#include <htslib/vcf.h>
#include "fasta_sampler.h"

// Reads a VCF/BCF file one record at a time, for one chosen sample. Used by -vcf and --capture.
typedef struct{
  htsFile *fp;
  bcf_hdr_t *hdr;
  bcf1_t *rec;              // the current record, unpacked
  int nsamples;
  int sample;               // index of the chosen sample
  const char *sample_name;
  int32_t *gt_arr;          // genotypes of all samples for the current record
  int32_t ngt_arr;
  int ploidy;               // ploidy of the current record (5 before the first record)
  int32_t *gt;              // the chosen sample's genotype for the current record, ploidy entries
}vcf_reader;

// opens the file and picks the sample: by index id, or by name if id is negative; exits on errors
vcf_reader *vcf_reader_open(const char *filename,int id,const char *name);
// reads the next record with a genotype for the sample into rec, ploidy and gt; returns 0 at the end
int vcf_reader_next(vcf_reader *vr);
void vcf_reader_close(vcf_reader *vr);


int *fabcflookup(bcf_hdr_t *bcf_hdr,char2int &fai2idx,int &maxIndex);

// -vcf: adds the sample's variants, one copy of each chromosome with variants per allele
int add_vcf_variants(fasta_sampler *fs,const char *bcffilename,int HeaderIndiv,const char* Name);

// -vcf: internal copies of the chromosomes per allele
int extend_fasta_sampler(fasta_sampler *fs,int fs_chr_idx,int ploidy,const char* Name);

// --capture and -linkage: regions around the variants
fasta_sampler *fasta_sampler_alloc_vcf(const char *fa, const char *bcffilename,int id,const char* Name,size_t flanking);
fasta_sampler *fasta_sampler_alloc_vcf_LD(const char *fa, const char *bcffilename,int id,const char* Name,size_t flanking);
void fasta_sampler_destroy_captureLD(fasta_sampler *fs);

BedEntry* vcftobedentries(const char* bcffilename, int id,const char* Name,size_t flanking, int* entryCount,int* ploidy);
void addVariant(BedEntry* entry, const char* variant,int position);
BedEntry* VCFLinkageDisequilibrium(BedEntry* entries, int entryCount, int* mergedCount,int ploidy,size_t flanking);

#endif
