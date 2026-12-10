#ifndef VCF_CIRKUS_H
#define VCF_CIRKUS_H
// everything that reads a VCF/BCF file: -vcf (with -flanking)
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
// reads the next record where the sample has a genotype (not ./.) into rec, ploidy and gt; returns 0 at the end
int vcf_reader_next(vcf_reader *vr);
void vcf_reader_close(vcf_reader *vr);


// -vcf: adds the sample's variants, one copy of each chromosome with variants per allele;
// with flanking >= 0 also sets fs->BedReferenceEntries to the regions around the variants,
// with keep (-bed, -bed-complement) to those regions on every copy
int add_vcf_variants(fasta_sampler *fs,const char *bcffilename,int HeaderIndiv,const char* Name,long flanking,size_t *flanking_ref_length=NULL,
                     const BedEntry *keep=NULL,int nkeep=0);

// internal copies of the chromosomes per allele
int extend_fasta_sampler(fasta_sampler *fs,int fs_chr_idx,int ploidy,const char* Name);

// replaces the sequences by the regions in fs->BedReferenceEntries
void fasta_sampler_keep_regions(fasta_sampler *fs);

#endif
