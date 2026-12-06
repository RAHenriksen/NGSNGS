#include <map>
#include <vector>
#include <string>
#include <algorithm>
#include <htslib/vcf.h>
#include "fasta_sampler.h"
#include "vcf_cirkus.h"
#include "NGSNGS_misc.h"
#include <cstdlib>

#define INITIAL_BED_CAPACITY 100
#define MAX_PLOIDY 5 // the size of the copy table in fasta_sampler.pldmap

vcf_reader *vcf_reader_open(const char *filename,int id,const char *name){
  vcf_reader *vr = new vcf_reader;
  vr->fp = bcf_open(filename, "r");
  if(!vr->fp){
    fprintf(stderr, "Error: Unable to open BCF file: %s\n", filename);
    exit(1);
  }
  vr->hdr = bcf_hdr_read(vr->fp);
  if(!vr->hdr){
    fprintf(stderr, "Error: Unable to read BCF header\n");
    exit(1);
  }
  vr->rec = bcf_init();
  vr->nsamples = bcf_hdr_nsamples(vr->hdr);
  vr->gt_arr = NULL;
  vr->ngt_arr = 0;
  vr->ploidy = 5; //assume max ploidy is five, this will be adjusted when parsing data
  vr->gt = NULL;

  // the sample: by index (-id), or by name (-name) if the index is negative
  vr->sample = -1;
  if(id < 0){
    for(int i = 0; i < vr->nsamples; i++){
      if(strcasecmp(bcf_hdr_int2id(vr->hdr, BCF_DT_SAMPLE, i),name)==0){
        vr->sample = i;
        break;
      }
    }
  }
  else
    vr->sample = id;

  if(vr->sample < 0){
    fprintf(stderr, "Error: Sample index out of range\n");
    exit(1);
  }
  vr->sample_name = bcf_hdr_int2id(vr->hdr, BCF_DT_SAMPLE, vr->sample);
  return vr;
}

int vcf_reader_next(vcf_reader *vr){
  while(bcf_read(vr->fp,vr->hdr,vr->rec)==0){
    bcf_unpack(vr->rec, BCF_UN_ALL);

    int ngt = bcf_get_genotypes(vr->hdr, vr->rec, &vr->gt_arr, &vr->ngt_arr);
    assert(ngt>0);
    assert((ngt % vr->nsamples)==0);
    vr->ploidy = ngt/vr->nsamples;
    vr->gt = vr->gt_arr + vr->ploidy*vr->sample;

    if(bcf_gt_is_missing(vr->gt[0])){
      fprintf(stderr,"\t-> Genotype is missing for pos: %ld will skip\n",vr->rec->pos+1);
      continue;
    }
    return 1;
  }
  return 0;
}

void vcf_reader_close(vcf_reader *vr){
  free(vr->gt_arr);
  bcf_destroy(vr->rec);
  bcf_hdr_destroy(vr->hdr);
  bcf_close(vr->fp);
  delete vr;
}

int ChromCounterErrMsg = 0;
int *fabcflookup(bcf_hdr_t *bcf_hdr,char2int &fai2idx,int &maxIndex){
  /*
    fabcflookup - Creates a lookup table for chromosome indices between a BCF header and a FASTA index, and compares if chromosome names in the BCF header with those in the FASTA index
  
    @param bcf_hdr: A pointer to the BCF header containing chromosome information.
    @param fai2idx: A reference to a map that associates chromosome names (from the FASTA index) with their corresponding indices.
    @param maxIndex: An integer reference that may be used to track additional information outside the scope of this function.
  
    @return: A pointer to an integer array that serves as a lookup. If no matching chromosomes are found, returns NULL.
  */

  // extract chromosome names from bcf header
  int seqnames_l;
  const char **bcf_chrom_names = bcf_hdr_seqnames(bcf_hdr,&seqnames_l);
  fprintf(stderr,"\t-> Raw number of contigs from bcf: %d\n",seqnames_l);

  std::map<int,int> res; //map storing matching indeces between bcf header and fasta index
  int max_l = -1;
  for (int i=0; i<seqnames_l;i++){
    // Check if the current chromosome name exists in the FASTA index map
    char2int::iterator it = fai2idx.find(bcf_chrom_names[i]);

    if(it==fai2idx.end()){
      // if not found move onto next
      if(ChromCounterErrMsg++<5)
	      fprintf(stderr,"\t-> Chromesome id from bcf: %s does not exists in fastafile this message is printed out %d more\n", bcf_chrom_names[i],5-ChromCounterErrMsg);
      continue;
    }else{
      // else map the bcf index to fasta index
      res[i] = it->second;
      if(i>max_l)
	    max_l = i;
    }
  }
  free(bcf_chrom_names); // free memory
  max_l = max_l +1;
  fprintf(stderr,"\t-> From header in bcf we observe %lu different scaffolds/chromosomes we will allocate lookup table with dim: %d\n",res.size(),max_l);
  if(res.size()==0)
    return NULL; // for no matches

  // max_l is maximum index so initialize lookup table according to highest number, and set all values to -1  
  int *lookup = new int[max_l];
  for(int i=0;i<max_l;i++)
    lookup[i] = -1;

  // insert mapped indeces
  for(std::map<int,int>::iterator it=res.begin();it!=res.end();it++)
    lookup[it->first] = it->second;
  
  maxIndex = max_l;
  return lookup;
}

/*
  Assumption, input map is sorted according to chr and position.
  reset is set to one when change of chromosome is detected. This will flush remainder of chrosomes.
  Everytime a new indel is found, program will write all bp from previous event until (including) the current position.
  event is then updated by incrementing reference bp for indel. 
*/

// one VCF record for the chosen sample: what each copy of the chromosome gets at pos
typedef struct{
  long pos;                       // 0-based
  char *ref;
  char *alt[MAX_PLOIDY];          // the allele of copy k; NULL = the reference (nothing to do)
}vcf_variant;

static bool variant_before(const vcf_variant &a,const vcf_variant &b){
  return a.pos < b.pos;
}

// Builds every copy of chromosome chr_idx from the unchanged reference: for each variant in
// position order, the reference bases up to it are copied, then the allele instead of REF.
// A variant that starts inside one already applied on that copy is skipped with a warning.
static void apply_variants(fasta_sampler *fs,int chr_idx,int ploidy,std::vector<vcf_variant> &vars){
  std::stable_sort(vars.begin(),vars.end(),variant_before);
  const char *ref = fs->seqs[chr_idx];
  long ref_l = fs->seqs_l[chr_idx];
  int *copies = fs->pldmap[chr_idx];
  char *newseq[MAX_PLOIDY];

  for(int k=0;k<ploidy;k++){
    std::string seq;
    seq.reserve(ref_l);
    long last = 0; // next reference position not yet copied
    for(size_t v=0;v<vars.size();v++){
      const char *allele = vars[v].alt[k];
      if(allele==NULL)
        continue;
      long pos = vars[v].pos;
      long len = strlen(vars[v].ref);
      if(pos < last){
        fprintf(stderr,"\t-> Variant at %s:%ld overlaps an earlier variant on allele %d, will skip\n",fs->seqs_names[chr_idx],pos+1,k);
        continue;
      }
      if(pos + len > ref_l){
        fprintf(stderr,"\t-> Variant at %s:%ld extends past the end of the chromosome, will skip\n",fs->seqs_names[chr_idx],pos+1);
        continue;
      }
      seq.append(ref+last,pos-last);
      seq.append(allele);
      last = pos + len;
    }
    seq.append(ref+last,ref_l-last);
    newseq[k] = strdup(seq.c_str());
  }

  // replace the copies only now, as they were all built from ref (which is copy 0)
  for(int k=0;k<ploidy;k++){
    free(fs->seqs[copies[k]]);
    fs->seqs[copies[k]] = newseq[k];
    fs->seqs_l[copies[k]] = strlen(newseq[k]);
  }
}

int add_vcf_variants(fasta_sampler *fs,const char *bcffilename,int id,const char* Name){
  /*
    add_vcf_variants - Adds the variants of one sample from a VCF/BCF file to the reference: every chromosome
    with variants gets one copy per allele (ploidy), and in copy k each variant's REF is replaced by the
    allele of the k-th genotype entry. This covers SNPs, MNPs, insertions, deletions and complex variants.

    @param fs: A pointer to the `fasta_sampler` structure containing the chromosome sequences.
    @param bcffilename: The path to the VCF file containing variant information.
    @param id: The index of the sample in the VCF file. If negative, the sample will be identified by name.
    @param Name: The name of the sample to be used if `id` is negative.

    #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	HG00096	HG00097	HG00099

    -id  | --indiv 0 = HG00096
    -name  | --headername HG00099 = id 2

    A genotype entry that is missing (.) or absent (a haploid call in a diploid file) leaves that copy as
    the reference. Symbolic alleles (<DEL>, *) are skipped.
  */

  if(bcffilename==NULL)
    return 0;

  // store the original fasta file entries, as the number is altered during sequence alteration and duplication
  int OrigFastaEntry = fs->nref;

  // Open VCF file, read the header and pick the sample
  vcf_reader *vr = vcf_reader_open(bcffilename,id,Name);
  const char *sample_name = vr->sample_name;

  int max_l; //maximum index of matched chromosomes - as of 27-08-2024 it remains unused but has during testing been useful.
  int *bcf_idx_2_fasta_idx = fabcflookup(vr->hdr,fs->char2idx,max_l);

  std::map<int,std::vector<vcf_variant> > variants; // per chromosome (index in fs)
  std::map<int,int> chr_ploidy;

  // read the variants of the sample
  while(vcf_reader_next(vr)){
    bcf1_t *brec = vr->rec;
    int ploidy = vr->ploidy;
    int fai_chr = bcf_idx_2_fasta_idx[brec->rid];

    if (fai_chr == -1) {
      fprintf(stderr, "Error: Chromosome name not found in the reference\n");
      vcf_reader_close(vr);
      exit(1);
    }
    if(ploidy > MAX_PLOIDY){
      fprintf(stderr, "Error: Ploidy %d at %s:%ld is above the maximum of %d\n",ploidy,bcf_hdr_id2name(vr->hdr,brec->rid),(long)brec->pos+1,MAX_PLOIDY);
      exit(1);
    }

    //check if internal copy of chromosomes with alternative alleles exists otherwise extend the fasta_sampler structure them
    extend_fasta_sampler(fs,fai_chr,ploidy,sample_name);
    if(ploidy > chr_ploidy[fai_chr])
      chr_ploidy[fai_chr] = ploidy;

    vcf_variant var;
    var.pos = brec->pos;
    var.ref = strdup(brec->d.allele[0]);
    int any = 0;
    for(int k=0;k<MAX_PLOIDY;k++){
      var.alt[k] = NULL;
      if(k >= ploidy || vr->gt[k]==bcf_int32_vector_end || bcf_gt_is_missing(vr->gt[k]))
        continue;
      int a = bcf_gt_allele(vr->gt[k]);
      if(a==0)
        continue;
      if(a >= brec->n_allele){
        fprintf(stderr,"\t-> Genotype allele %d at %s:%ld is not in ALT, will skip\n",a,bcf_hdr_id2name(vr->hdr,brec->rid),(long)brec->pos+1);
        continue;
      }
      const char *allele = brec->d.allele[a];
      if(allele[0]=='<' || allele[0]=='*'){
        fprintf(stderr,"\t-> Symbolic allele %s at %s:%ld is not supported, will skip\n",allele,bcf_hdr_id2name(vr->hdr,brec->rid),(long)brec->pos+1);
        continue;
      }
      var.alt[k] = strdup(allele);
      any = 1;
    }
    if(any)
      variants[fai_chr].push_back(var);
    else
      free(var.ref);
  }
  fprintf(stderr,"\t-> Done reading the provided variants from the -vcf\n");

  // build the copies of each chromosome with variants
  for(std::map<int,std::vector<vcf_variant> >::iterator it=variants.begin();it!=variants.end();it++){
    apply_variants(fs,it->first,chr_ploidy[it->first],it->second);
    for(size_t v=0;v<it->second.size();v++){
      free(it->second[v].ref);
      for(int k=0;k<MAX_PLOIDY;k++)
        free(it->second[v].alt[k]);
    }
  }

  // Update sequence names with sample information: <chr>_<sample>_allele_0
  for(int i = 0; i < OrigFastaEntry;i++){
    int new_length = snprintf(NULL, 0, "%s_%s_allele_0",fs->seqs_names[i],sample_name);
    char *new_name = (char*) malloc(new_length + 1);
    snprintf(new_name, new_length + 1, "%s_%s_allele_0",fs->seqs_names[i],sample_name);
    // the old name is the key in char2idx, so remove it before freeing it
    fs->char2idx.erase(fs->seqs_names[i]);
    free(fs->seqs_names[i]);
    fs->seqs_names[i] = new_name;
    fs->char2idx[new_name] = i;
  }

  delete[] bcf_idx_2_fasta_idx;
  fasta_sampler_setprobs(fs);
  vcf_reader_close(vr); // sample_name points into the header, so close only now
  return 0;
}

fasta_sampler *fasta_sampler_alloc_vcf(const char *fa, const char *bcffilename,int id,const char* Name,size_t flanking){
   /*
  fasta_sampler_alloc_vcf - Allocates and initializes a `fasta_sampler` object from an input reference FASTA file (-i) based on capture simulations 
    extracting regions of interest in close proximity to the variant positions from a provided vcf
  
  @param fa: A string representing the path to the FASTA file from which sequences will be loaded.
  @param bcffilename: A string representing the path to the VCF file containing the variant information.
  @param id: An integer representing the identifier of an individual defined in the VCF header.
  @param Name: A string representing the name of an individual defined in the VCF header.
  @param flanking: A size_t value specifying the number of bases to include as flanking regions around the position in each VCF entry.
 
  similar to fasta_sampler_alloc_bedentry function
  */
  
  // Allocate memory for the fasta_sampler object and load index
  fasta_sampler *fs = new fasta_sampler;
  fs->ws = NULL;
  fs->fai = NULL;
  fs->fai = load_fasta_index(fa);
  fs->BedReferenceEntries = NULL;
  fs->BedReferenceCount = 0;
  int ploidy = 5;
  
  //Convert positions of vcf entries into a bed format with the provided flanking regions
  fs->BedReferenceEntries = vcftobedentries(bcffilename,id,Name,flanking, &fs->BedReferenceCount,&ploidy);

  // Initialize the number of references and allocate memory for sequence data,
  fs->nref = fs->BedReferenceCount*ploidy; 
  fs->seqs = new char* [fs->nref];
  fs->seqs_l = new int[fs->nref];
  fs->seqs_names = new char *[fs->nref];
  fs->realnameidx = new int[fs->nref];

  int nref_entry=0;

  //create the names to extract the region obtained from variant positions using fai_fetch by also creating internal copies of the contigs depending on the ploidy
  for(int i = 0; i < fs->BedReferenceCount; i++) {
    for(int j = 0; j < ploidy; j++) {
      int length = snprintf(NULL, 0, "%s:%d-%d", fs->BedReferenceEntries[i].chromosome, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);
      fs->seqs_names[nref_entry] = (char*) malloc((length + 1) * sizeof(char));
      if (fs->seqs_names[nref_entry] == NULL) {
        fprintf(stderr, "Error allocating memory for seqs_names\n");
        exit(1);
      }
      memset(fs->seqs_names[nref_entry], 0, (length + 1) * sizeof(char));
      
      //sprintf(fs->seqs_names[nref_entry], "%s:%d-%d", fs->BedReferenceEntries[i].chromosome, tmp_start, fs->BedReferenceEntries[i].end);

      char chr_reg_tmp[128];
      snprintf(chr_reg_tmp,sizeof(chr_reg_tmp),"%s:%d-%d", fs->BedReferenceEntries[i].chromosome, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);      

      fs->seqs[nref_entry] = fai_fetch(fs->fai,chr_reg_tmp,fs->seqs_l+nref_entry);

      if (fs->seqs[nref_entry] == NULL) {
          fprintf(stderr, "Error fetching sequence from fai\n");
          exit(1);
      }

      // Modify the fasta_sampler contig sequence to include variant
      fs->seqs[nref_entry][fs->BedReferenceEntries[i].overlappositions[0]-fs->BedReferenceEntries[i].start] = *fs->BedReferenceEntries[i].variants[j];

      // Update sequence name to reflect the allele and region
      int new_length = snprintf(NULL, 0, "%sallele%d:%d-%d", fs->BedReferenceEntries[i].chromosome, j+1, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);
      fs->seqs_names[nref_entry] = (char*) realloc(fs->seqs_names[nref_entry], (new_length + 1) * sizeof(char));
      fs->char2idx[fs->seqs_names[nref_entry]] = nref_entry;

      snprintf(fs->seqs_names[nref_entry], new_length + 1, "%sallele%d:%d-%d", fs->BedReferenceEntries[i].chromosome, j+1, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);

      nref_entry++;
    }
  }

  for(int i=0;i<fs->nref;i++){
    fs->realnameidx[i] = i;
  }
  if(fs->nref==0){
    exit(1);
  }
  fasta_sampler_setprobs(fs);

  // the initialized fasta_sampler object with regions solely overlapping the desired variant entries within a vcf file, each contig contains only one vcf entry

  return fs;
}

fasta_sampler *fasta_sampler_alloc_vcf_LD(const char *fa, const char *bcffilename,int id,const char* Name,size_t flanking){
  /*
  fasta_sampler_alloc_vcf_LD - Allocates and initializes a `fasta_sampler` object from an input reference FASTA file (-i) based on capture simulations 
    extracting regions of interest in close proximity to the variant positions from a provided vcf, assuming those regions with variants which overlap is in Linkage Disequilibrium
    such that the copies of the contigs can contain numerous variants
  
  @param fa: A string representing the path to the FASTA file from which sequences will be loaded.
  @param bcffilename: A string representing the path to the VCF file containing the variant information.
  @param id: An integer representing the identifier of an individual defined in the VCF header.
  @param Name: A string representing the name of an individual defined in the VCF header.
  @param flanking: A size_t value specifying the number of bases to include as flanking regions around the position in each VCF entry.
 
  similar to fasta_sampler_alloc_vcf function
  */

  // Allocate memory for the fasta_sampler object and load index
  fasta_sampler *fs = new fasta_sampler;
  fs->ws = NULL;
  fs->fai = NULL;
  fs->fai = load_fasta_index(fa);
  fs->BedReferenceEntries = NULL;
  fs->BedReferenceCount = 0;
  int ploidy = 5;

  int BedEntryCount = 0;
  BedEntry* BedEntries = NULL;

  //Convert positions of vcf entries into a bed format with the provided flanking regions
  BedEntries = vcftobedentries(bcffilename,id,Name,flanking,&BedEntryCount,&ploidy);

  //merge those regions after flanking nucleotides has been added to variant position - assuming variants in LD
  int mergedCount = 0;
  fs->BedReferenceEntries = VCFLinkageDisequilibrium(BedEntries,BedEntryCount, &fs->BedReferenceCount,ploidy,flanking);
  
  // Free memory created from the vcf file
  for(int i = 0; i<BedEntryCount;i++){
    for(int j = 0; j < BedEntries[i].ploidy; j++){
      free(BedEntries[i].variants[j]);
    }
    free(BedEntries[i].overlappositions);
    free(BedEntries[i].variants);
  }
  free(BedEntries);

  // Initialize the number of references and allocate memory for sequence data,
  fs->nref = fs->BedReferenceCount*ploidy; 
  //fprintf(stderr,"total entries %d\n",fs->nref);
  fs->seqs = new char* [fs->nref];
  fs->seqs_l = new int[fs->nref];
  fs->seqs_names = new char *[fs->nref];
  fs->realnameidx = new int[fs->nref];

  int nref_entry=0;

  //create the names to extract the region obtained from variant positions using fai_fetch by also creating internal copies of the contigs depending on the ploidy
  for(int i = 0; i < fs->BedReferenceCount; i++) {
    for(int j = 0; j < ploidy; j++) {

      int length = snprintf(NULL, 0, "%s:%d-%d", fs->BedReferenceEntries[i].chromosome,fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);
      fs->seqs_names[nref_entry] = (char*) malloc((length + 1) * sizeof(char));
      if (fs->seqs_names[nref_entry] == NULL) {
        fprintf(stderr, "Error allocating memory for seqs_names\n");
        exit(1);
      }
      memset(fs->seqs_names[nref_entry], 0, (length + 1) * sizeof(char));
      //sprintf(fs->seqs_names[nref_entry], "%s:%d-%d", fs->BedReferenceEntries[i].chromosome, tmp_start, fs->BedReferenceEntries[i].end);
      char chr_reg_tmp[128];
      snprintf(chr_reg_tmp,sizeof(chr_reg_tmp),"%s:%d-%d", fs->BedReferenceEntries[i].chromosome,fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);

      fs->seqs[nref_entry] = fai_fetch(fs->fai,chr_reg_tmp,fs->seqs_l+nref_entry);
      
      if (fs->seqs[nref_entry] == NULL) {
        fprintf(stderr, "Error fetching sequence from fai\n");
        exit(1);
      }
      //fprintf(stderr,"fs->seqs_names[i] %d \t %s\n",i,chr_reg_tmp);
      
      for (int v=0;v<(fs->BedReferenceEntries[i].variantCount/ploidy);v++){
        // adding the variations stored within each merged bed entry
        int var_tmp_idx = v*ploidy+j;
        int var_pos_tmp = fs->BedReferenceEntries[i].overlappositions[var_tmp_idx] - fs->BedReferenceEntries[i].start+1;
        
        // Modify the fasta_sampler contig sequence to include variant
        if (var_pos_tmp >= 0 && var_pos_tmp < fs->seqs_l[nref_entry]) {
          fs->seqs[nref_entry][var_pos_tmp] = *fs->BedReferenceEntries[i].variants[var_tmp_idx];
        }
        else {
          fprintf(stderr, "Error: var_pos_tmp out of bounds.\n");
        }

        fs->seqs[nref_entry][var_pos_tmp] = *fs->BedReferenceEntries[i].variants[var_tmp_idx];
      }
      fs->seqs[nref_entry][fs->BedReferenceEntries[i].overlappositions[0]-1] = *fs->BedReferenceEntries[i].variants[j];
      
      // Update sequence name to reflect the allele and region
      int new_length = snprintf(NULL, 0, "%sallele%d:%d-%d", fs->BedReferenceEntries[i].chromosome, j+1, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);
      fs->seqs_names[nref_entry] = (char*) realloc(fs->seqs_names[nref_entry], (new_length + 1) * sizeof(char));
      fs->char2idx[fs->seqs_names[nref_entry]] = nref_entry;

      snprintf(fs->seqs_names[nref_entry], new_length + 1, "%sallele%d:%d-%d", fs->BedReferenceEntries[i].chromosome, j+1, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);   
      nref_entry++;
    }
  }
  
  // Initialize the realnameidx with indices
  for(int i=0;i<fs->nref;i++){
    fs->realnameidx[i] = i;
  }
  if(fs->nref==0){
    fprintf(stderr,"\t-> Possible error, no sequences loaded\n");
    exit(1);
  }
  fasta_sampler_setprobs(fs);
  
  // the initialized fasta_sampler object with regions solely overlapping the desired variant entries within a vcf file, assuming variants in LD are present within the same contig 

  return fs;
}

void fasta_sampler_destroy_captureLD(fasta_sampler *fs){
    /*
  fasta_sampler_destroy_captureLD - cleans up allocated memory for the fasta_sampler object created when assuming variants are in LD
  
  @param fs: A pointer to the `fasta_sampler` struct containing the sequences.
  */

  if (fs == NULL) return;

  fai_destroy(fs->fai);
  
  for(int i=0;i<fs->nref;i++){
    free(fs->seqs[i]);
    free(fs->seqs_names[i]);
  }
  delete [] fs->seqs_names;
  delete [] fs->seqs_l;
  delete [] fs->seqs;
  delete [] fs->realnameidx;

  for(ploidymap::iterator it=fs->pldmap.begin();it!=fs->pldmap.end();it++){
    delete [] it->second;
  }
  ransampl_free(fs->ws);

  //handle the capture memory leak
  if(fs->BedReferenceEntries[0].variantCount == 0){
    for(int i = 0; i < (fs->nref/fs->BedReferenceEntries[0].ploidy); i++){
      for(int j = 0; j < fs->BedReferenceEntries[i].ploidy; j++){
        free(fs->BedReferenceEntries[i].variants[j]);
      }
      free(fs->BedReferenceEntries[i].overlappositions);
      free(fs->BedReferenceEntries[i].variants);
    }
  }
  else{
    //fprintf(stderr,"entry count %d \t nref %d \t ploidy %d\n",fs->BedReferenceCount,fs->nref,fs->BedReferenceEntries[0].ploidy);
    for(int i = 0; i < fs->BedReferenceCount; i++){
      if (fs->BedReferenceEntries[i].variants){
        for(int j = 0; j < fs->BedReferenceEntries[i].variantCount; j++){ //variantCount
          free(fs->BedReferenceEntries[i].variants[j]);
        }
        free(fs->BedReferenceEntries[i].variants);
      }
      if (fs->BedReferenceEntries[i].overlappositions) {
        free(fs->BedReferenceEntries[i].overlappositions); // Free the positions array
      }
      //fprintf(stderr,"TEST %d \n",fs->BedReferenceEntries[i].variantCount);
    }
  }

  free(fs->BedReferenceEntries);

  //bedentries[variant_number].overlappositions = (int*) malloc(sizeof(int));

  //fs->BedReferenceCount;

  delete fs;
}

int extend_fasta_sampler(fasta_sampler *fs,int fs_chr_idx,int ploidy,const char* sample_name){
  /*
  extend_fasta_sampler - Extends the `fasta_sampler` instance to accommodate additional ploidy levels for a given chromosome. 
    By modifying the object in place, creating internal copies of the chromosome containing the alleles from a provided vcf file 

  @param fs: A pointer to the `fasta_sampler` struct that will be extended.
  @param fs_chr_idx: The index of the chromosome to be extended in the `fasta_sampler`.
  @param ploidy: The desired ploidy level for the chromosome.

 */

  if(ploidy ==1){
    // Ploidy is haploid; check if chromosome is already in the map
    ploidymap::iterator it = fs->pldmap.find(fs_chr_idx);
    if(it!=fs->pldmap.end()){
      // Chromosome is already present, no extension needed
      return 0;
    }

    // Create a new ploidy map entry for haploid chromosomes
    int *pldmap = new int[5];
    pldmap[0]=fs_chr_idx;
    pldmap[1]=pldmap[2]=pldmap[3]=pldmap[4]=-1;
    fs->pldmap[fs_chr_idx] = pldmap;
    return 0;
  }

  // Check if all required ploidy levels are already present
  int isThere  = 1;
  char buf[1024];
  for(int i=1;i<ploidy;i++){
    snprintf(buf,1024,"%s_%s_allele_%d",fs->seqs_names[fs_chr_idx],sample_name,i);
    char2int::iterator it= fs->char2idx.find(buf);
    if(it==fs->char2idx.end())
      isThere  = 0;
  }
  if(isThere == 0){
    // Will duplicate chromosomes to emulate parental chromosomes
    int nref = fs->nref+ploidy-1;
    char **seqs = (char**) new char*[nref];
    char **seqs_names = (char**) new char*[nref];
    int *seqs_l = new int[nref];
    int *realnameidx = new int[nref];
    int *pldmap = new int[5];

    // Copy existing sequences and metadata
    for(int i=0;i<fs->nref;i++){
      seqs[i] = fs->seqs[i];
      seqs_names[i] = fs->seqs_names[i];
      seqs_l[i] =fs->seqs_l[i];
      realnameidx[i] = fs->realnameidx[i];
    }
  
    // Free original fasta_sampler object
    delete [] fs->seqs;
    delete [] fs->seqs_names;
    delete [] fs->seqs_l;
    delete [] fs->realnameidx;

    // Update `fasta_sampler` with new arrays
    fs->seqs = seqs;
    fs->seqs_names = seqs_names;
    fs->seqs_l = seqs_l;
    fs->realnameidx = realnameidx;

    // Create and extend the fasta_sampler object with the new ploidy levels
    ploidymap::iterator it = fs->pldmap.find(fs_chr_idx);
    assert(it==fs->pldmap.end());
    pldmap[0] = fs_chr_idx;
    for(int i=1;i<ploidy;i++) {
      snprintf(buf,1024,"%s_%s_allele_%d",fs->seqs_names[fs_chr_idx],sample_name,i);
      fs->seqs[fs->nref+i-1] = strdup(seqs[fs_chr_idx]);
      fs->seqs_names[fs->nref+i-1] = strdup(buf);
      fs->seqs_l[fs->nref+i-1] = fs->seqs_l[fs_chr_idx];
      fs->char2idx[fs->seqs_names[fs->nref+i-1]] =fs->nref+i-1;
      fs->realnameidx[fs->nref+i-1] = fs_chr_idx;
      pldmap[i] = fs->nref+i-1;
    }
    fs->pldmap[fs_chr_idx]  = pldmap;
    fs->nref = nref;
    
  }
  return 0;
}

BedEntry* vcftobedentries(const char* bcffilename, int id,const char* Name,size_t flanking, int* entryCount,int* ploidy){
  /*
  vcftobedentries - Reads a BCF/VCF file and extracts variant information to create BED entries with flanking regions in each end, to create pseudo-contigs from which we can sample.

  @param bcffilename: The name of the BCF/VCF file to read.
  @param id: The index of the sample; if negative, the sample name is used instead. (-id 0)
  @param Name: The name of the sample to extract; used if id is negative. (-name HG00096)
  @param flanking: The size of the flanking region to add around each variant position.
  @param entryCount: A pointer to an integer updated with the count of BED entries created.
  @param ploidy: A pointer to an integer with the inferred ploidy of the sample.
  */

  // initialize bed entries
  int region_capacity = INITIAL_BED_CAPACITY;
  BedEntry* bedentries = (BedEntry*) malloc(region_capacity * sizeof(BedEntry));
  if (!bedentries) {
    fprintf(stderr,"Error allocating memory");
    exit(1);
  }

  //open the vcf file, read the header and pick the sample
  vcf_reader *vr = vcf_reader_open(bcffilename,id,Name);
  bcf_hdr_t *bcf_head = vr->hdr;
  int inferred_ploidy = vr->ploidy;
  int variant_number = 0;
  bcf_idpair_t *chr_info = bcf_head->id[BCF_DT_CTG];

  // Iterate through each record in the BCF file to create BedEntry struct
  while (vcf_reader_next(vr)) {
    bcf1_t *brec = vr->rec;
    int32_t *mygt = vr->gt;
    inferred_ploidy = vr->ploidy;

    // create the coordinate information in our internal bed struct from which we sample data
    int fai_chr = brec->rid;
    if (fai_chr == -1) {
      fprintf(stderr, "Error: Chromosome name not found in the reference\n");
      vcf_reader_close(vr);
      free(bedentries);
      exit(1);
    }
    int chr_end = chr_info[fai_chr].val->info[0];

    // Ensure enough memory for BedEntry depending on variants
    if (variant_number >= region_capacity) {
      region_capacity *= 2;
      BedEntry* temp = (BedEntry*) realloc(bedentries, region_capacity * sizeof(BedEntry));

      if (!temp) {
        fprintf(stderr,"Error reallocating memory for bed entries\n");
        free(bedentries);
        vcf_reader_close(vr);
        exit(1);
      }
      bedentries = temp;
      //free(temp);
    }
    
    //initialize the variables for the struct despite remaining unused for the vcf capture
    bedentries[variant_number].variantCount = 0; 
    bedentries[variant_number].variants = (char**) malloc(inferred_ploidy * sizeof(char*));
    
    if (!bedentries[variant_number].variants){
      fprintf(stderr, "Error allocating memory for variants\n");
      free(bedentries[variant_number].overlappositions);
      free(bedentries);
      vcf_reader_close(vr);
      exit(1);
    }

    int n = 1;
    bedentries[variant_number].overlappositions = (int*) malloc(n * sizeof(int));
      
    if (!bedentries[variant_number].overlappositions) {
      fprintf(stderr, "Error allocating memory for overlappositions\n");
      free(bedentries);
      vcf_reader_close(vr);
      exit(1);
    }

    bedentries[variant_number].chromosome[0] = '\0'; // Ensure it's empty initially

    //Assign initial values to struct
    bedentries[variant_number].overlappositions[0] = (int)(brec->pos +1);
    strcpy(bedentries[variant_number].chromosome,bcf_hdr_id2name(bcf_head, brec->rid));

    //sscanf(line, "%s %d %d", bedentries[*entryCount].chromosome, &bedentries[*entryCount].start, &bedentries[*entryCount].end);  
    int tmp_start = (size_t) brec->pos - (size_t) flanking; //size_t is unsigned integer thus non-negative values
    size_t tmp_end = (size_t) brec->pos + (size_t) flanking; //size_t is unsigned integer thus non-negative values

    if(tmp_start < 1){
      // if flanking extend beyond chromosome start coordinate 
      bedentries[variant_number].start = 1;
      bedentries[variant_number].end = brec->pos + flanking;
    }
    else if(tmp_end > chr_end){
      // if flanking extend beyond chromosome end coordinate  
      bedentries[variant_number].start = brec->pos - flanking;
      bedentries[variant_number].end = chr_end;
    }
    else{
      bedentries[variant_number].start = brec->pos - flanking;
      bedentries[variant_number].end = brec->pos + flanking;
    }

    /*
    fprintf(stderr,"flanking start %d \t flanking end %d \t variation %d \n",bedentries[variant_number].start,bedentries[variant_number].end,bedentries[variant_number].overlappositions[0]);
    fprintf(stderr,"postition %d \t allele 1 is %s \t allele 2 is %s \n",brec->pos+1,brec->d.allele[bcf_gt_allele(mygt[0])],brec->d.allele[bcf_gt_allele(mygt[1])]);
    */

    //bedentries[variant_number].variants = new char *[inferred_ploidy];

    // Iterate through alleles from the inferred ploidy
    for (int v = 0; v < inferred_ploidy; v++){
      bedentries[variant_number].variants[v] = NULL;

      const char* allele_str = brec->d.allele[bcf_gt_allele(mygt[v])];

      if (allele_str != NULL) {
        bedentries[variant_number].variants[v] = strdup(allele_str); // Duplicate the variant
        if (bedentries[variant_number].variants[v] == NULL) {
          fprintf(stderr, "Error duplicating allele string\n");
          free(bedentries[variant_number].overlappositions);
          free(bedentries[variant_number].variants);
          free(bedentries);
          vcf_reader_close(vr);
          exit(1);
        }
      }

      //fprintf(stderr,"NGSNGS_misc.cpp \t bed entry allele is %d \t %d \t %d \t %d \t %s \n",variant_number,v,bedentries[variant_number].start,bedentries[variant_number].end,bedentries[variant_number].variants[v]);
      //brec->d.allele[bcf_gt_allele(mygt[v])]
    }
    //fprintf(stderr,"postition %d \t allele 1 is %s \t allele 2 is %s \n",brec->pos+1,brec->d.allele[bcf_gt_allele(mygt[0])],brec->d.allele[bcf_gt_allele(mygt[1])]);
    bedentries[variant_number].ploidy = inferred_ploidy;
    variant_number++;
  }

  inferred_ploidy = vr->ploidy;
  *ploidy = inferred_ploidy;
  *entryCount = variant_number;

  vcf_reader_close(vr);

  return bedentries;
}

void addVariant(BedEntry* entry, const char* variant,int position) {
  /*
  addVariant - Adds a new variant to its position in the BedEntry struct.

  @param entry: Pointer to the BedEntry to which the variant will be added.
  @param variant: The allele to be added.
  @param position: The genomic position extracted from the bcf file for the variant.
  */
  
  // Reallocate memory for the list of variants
  char** newVariants = (char**) realloc(entry->variants, (entry->variantCount + 1) * sizeof(char*));
  int* newPositions = (int*) realloc(entry->overlappositions, (entry->variantCount + 1) * sizeof(int));

  if (!newVariants || !newPositions) {
    fprintf(stderr, "Error reallocating memory for variants or positions\n");
    
    // If either allocation failed, avoid memory leaks by ensuring consistent state
    if (newVariants) {
      entry->variants = newVariants; // Ensure old memory is not lost
    }
    if (newPositions) {
      entry->overlappositions = newPositions; // Ensure old memory is not lost
    }
    return;
  }

  // Update entries after reallocation
  entry->variants = newVariants;
  entry->overlappositions = newPositions;

  // Add the new variant to the array
  entry->variants[entry->variantCount] = strdup(variant);
  if (!entry->variants[entry->variantCount]) {
    fprintf(stderr, "Error allocating memory for variant string\n");
    return;
  }
  
  // Store the position in the overlap positions array
  entry->overlappositions[entry->variantCount] = position; // Store the position

  // Update the variant count
  entry->variantCount++;
}

BedEntry* VCFLinkageDisequilibrium(BedEntry* entries, int entryCount, int* mergedCount,int ploidy,size_t flanking) {
  /*
  VCFLinkageDisequilibrium - Merges overlapping BedEntry regions with inserted variants to mimic variants in LD inherited together.

  @param entries: Pointer to an array of BedEntry structures representing VCF regions.
  @param entryCount: The number of entries in the input array.
  @param mergedCount: Pointer to an integer to store the count of merged entries.
  @param ploidy: The ploidy level of the variants.
  @param flanking: The flanking size added to positions when adding variants.
  */
  
  // Check for empty input
  if (entryCount == 0) {
    *mergedCount = 0;
    return NULL;
  }

  // Allocate memory for the merged entries array
  BedEntry* mergedEntries = (BedEntry*) malloc(entryCount * sizeof(BedEntry));
  if (!mergedEntries) {
    fprintf(stderr,"Error allocating memory for merged entries");
    return NULL;
  }
  
  // Initialize the first entry in the merged Entries
  int j = 0;
  mergedEntries[j] = entries[0];
  mergedEntries[j].variantCount = 0;
  mergedEntries[j].variants = NULL;
  mergedEntries[j].overlappositions = NULL;

  // Add initial variants from the first entry
  for (int k = 0; k < ploidy; k++) {
    addVariant(&mergedEntries[j], entries[0].variants[k],entries[0].start+flanking);
  }

  // Iterate through the entries and merge where applicable
  for (int i = 1; i < entryCount; i++) {

    // Check if the current merged entry overlaps with previous
    if (strcmp(mergedEntries[j].chromosome, entries[i].chromosome) == 0 && mergedEntries[j].end >= entries[i].start) {
      // Merge regions which overlaps and extend end coordinate to accomodate both regions
      if (entries[i].end > mergedEntries[j].end) {
        mergedEntries[j].end = entries[i].end;
      }
      // Add variants
      for (int k = 0; k < ploidy; k++) {
        addVariant(&mergedEntries[j], entries[i].variants[k],entries[i].start+flanking);
      }
    }
    else {
      // No overlap, move to the next entry
      j++;
      mergedEntries[j] = entries[i];
      mergedEntries[j].variantCount = 0;
      mergedEntries[j].variants = NULL;
      mergedEntries[j].overlappositions = NULL;

      // Add variants for the new non-overlapping entry
      for (int k = 0; k < ploidy; k++) {
        addVariant(&mergedEntries[j], entries[i].variants[k], entries[i].start+flanking);
      }
    }
  }

  *mergedCount = j + 1;
  return mergedEntries;
}

#ifdef __WITH_MAIN__

int main(int argc,char **argv){
  const char* subsetchr = "14"; //"NZ_CP029543.1";
  
  int seed = 101;
  mrand_t *mr = mrand_alloc(3,seed);
  char *ref = "chr14.fa";
  char *vcf = "Chr14_indiv4.vcf";//"DiploidTest.vcf"; //"DiploidTest.vcf";//"sub3.vcf";
  fasta_sampler *fs = fasta_sampler_alloc(ref,subsetchr);
  fprintf(stderr,"Done adding fasta, will now add variants\n");
  fasta_sampler_print(stderr,fs);

  add_vcf_variants(fs,vcf,1);
  fasta_sampler_print(stderr,fs);
  char *chr; //this is an unallocated pointer to a chromosome name, eg chr1, chrMT etc
  int chr_idx;
  char *seq;//actual sequence, this is unallocated
  int fraglength = 100;

  size_t nit =0;
  size_t ngen = 30e6;
  char seq_r1[1024] = {0};
  /*seq = sample(fs,mr,&chr,chr_idx,posB,posE,fraglength);
  strncpy(seq_r1,seq+34999998,30);
  fprintf(stderr,"sequence %s\n",seq_r1);*/
  while(nit++<1){
    int posB,posE;
    //this is the first and last position of our fragment
    //fraglength = abs(mrand_pop_long(mr)) % 1000;
    seq = sample(fs,mr,&chr,chr_idx,posB,posE,fraglength);
    strncpy(seq_r1,seq+(35000000-2),30);
    fprintf(stdout,"nit:%lu\tchromo:%s\tposB:%d\tposE:%d\tfraglength:%d\texample:%s\n",nit,chr,posB,posE,fraglength,seq_r1);
  }
  fprintf(stderr,"after\n");

  return 0;
  // g++ vcf_cirkus.cpp -D__WITH_MAIN__ mrand.o  fasta_sampler.o RandSampling.o htslib/libhts.a -std=c++11 -lz -lm -lbz2 -llzma -lpthread -lcurl -lcrypto -ggdb
}

#endif