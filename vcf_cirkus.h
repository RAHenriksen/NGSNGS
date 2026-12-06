#ifndef VCF_CIRKUS_H
#define VCF_CIRKUS_H
// everything that reads a VCF/BCF file: -vcf, --capture and -linkage
#include <map>
#include <htslib/vcf.h>
#include "fasta_sampler.h"


typedef struct{
  int rid;
  int pos;
  int *gt;
}bcfkey;

struct bcfkey_cmp
{
  bool operator()(bcfkey s1,bcfkey s2) const
  {
    if(s1.rid==s2.rid)
      return s1.pos<s2.pos;
    return s1.rid<s2.rid;
  }
};

//NB notice that proper rid is NOT bcf1_t->rid but bcfkey->rid which has been shifted relative to fs
typedef std::map<bcfkey,bcf1_t*,bcfkey_cmp> bcfmap;

int *fabcflookup(bcf_hdr_t *bcf_hdr,char2int &fai2idx,int &maxIndex);

void add_snp(fasta_sampler *fs, int fs_chr_idx,int pos,char **alleles, int32_t *gts, int ploidy,const char* Name);

int add_vcf_variants(fasta_sampler *fs,const char *bcffilename,int HeaderIndiv,const char* Name);

void add_indels_simple(fasta_sampler *fs,bcfmap &mybcfmap,bcf_hdr_t *hdr,int ploidy);

void add_ins_complex(fasta_sampler *fs,bcfmap &mybcfmap,bcf_hdr_t *hdr,int ploidy);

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
