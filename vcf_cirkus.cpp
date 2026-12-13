#include <map>
#include <vector>
#include <string>
#include <algorithm>
#include <htslib/vcf.h>
#include "fasta_sampler.h"
#include "vcf_cirkus.h"
#include <cstdlib>
#include <cstring>
#include <strings.h>
#include "NGSNGS_misc.h"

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
  if(vr->nsamples == 0){
    fprintf(stderr, "Error: %s has no samples (genotype columns)\n", filename);
    exit(1);
  }
  vr->gt_arr = NULL;
  vr->ngt_arr = 0;
  vr->ploidy = 5; //assume max ploidy is five, this will be adjusted when parsing data
  vr->gt = NULL;

  // the sample: by index (-id), or by name (-name) if the index is negative
  vr->sample = -1;
  if(id >= 0){
    if(id >= vr->nsamples){
      fprintf(stderr, "Error: -id %d is out of range, %s has %d sample(s) (-id 0 to %d)\n", id, filename, vr->nsamples, vr->nsamples-1);
      exit(1);
    }
    vr->sample = id;
  }
  else if(name != NULL){
    for(int i = 0; i < vr->nsamples; i++){
      if(strcasecmp(bcf_hdr_int2id(vr->hdr, BCF_DT_SAMPLE, i),name)==0){
        vr->sample = i;
        break;
      }
    }
    if(vr->sample < 0){
      fprintf(stderr, "Error: -name %s is not a sample in %s\n", name, filename);
      exit(1);
    }
  }
  else{
    fprintf(stderr, "Error: give the sample to simulate from %s with -id <index> or -name <name>\n", filename);
    exit(1);
  }
  vr->sample_name = bcf_hdr_int2id(vr->hdr, BCF_DT_SAMPLE, vr->sample);
  return vr;
}

int vcf_reader_next(vcf_reader *vr){
  while(bcf_read(vr->fp,vr->hdr,vr->rec)==0){
    bcf_unpack(vr->rec, BCF_UN_ALL);

    // a record without genotypes (no GT in FORMAT) is skipped; it used to fail an assertion
    int ngt = bcf_get_genotypes(vr->hdr, vr->rec, &vr->gt_arr, &vr->ngt_arr);
    if(ngt <= 0 || (ngt % vr->nsamples) != 0){
      fprintf(stderr,"\t-> No genotype (GT) for pos: %ld will skip\n",(long)vr->rec->pos+1);
      continue;
    }
    vr->ploidy = ngt/vr->nsamples;
    vr->gt = vr->gt_arr + vr->ploidy*vr->sample;

    // skip the record only if the sample has no genotype at all (./.); in 1|. or ./1 the missing
    // copy is left as the reference by add_vcf_variants
    int called = 0;
    for(int k=0;k<vr->ploidy;k++)
      if(vr->gt[k]!=bcf_int32_vector_end && !bcf_gt_is_missing(vr->gt[k]))
        called = 1;
    if(!called){
      fprintf(stderr,"\t-> Genotype is missing for pos: %ld will skip\n",(long)vr->rec->pos+1);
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
// a variant as applied to one copy: reference position, REF length and the change in length
typedef struct{
  long pos;
  long ref_len;
  long delta;
}applied_variant;

static void apply_variants(fasta_sampler *fs,int chr_idx,int ploidy,std::vector<vcf_variant> &vars,
                           std::vector<applied_variant> *applied){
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
      // Compare against the original reference, before earlier indels shifted the copy.
      if(strncasecmp(ref+pos,vars[v].ref,len)!=0)
        die("VCF REF mismatch at %s:%ld: VCF has %s, reference has %.*s",
            fs->seqs_names[chr_idx],pos+1,vars[v].ref,(int)len,ref+pos);
      seq.append(ref+last,pos-last);
      seq.append(allele);
      last = pos + len;
      applied_variant av = {pos, len, (long) strlen(allele) - len};
      applied[k].push_back(av);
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

// -flanking, -bed or -bed-complement: the regions of one chromosome to simulate from
typedef struct{
  int chr_idx;                                     // the chromosome (copy 0) in fs
  int ploidy;
  std::vector<applied_variant> applied[MAX_PLOIDY]; // per copy
  std::vector<std::pair<long,long> > ref_regions;  // half-open, reference coordinates
}region_set;

// [pos - flanking, pos + len(REF) + flanking) around every variant, clamped to the chromosome,
// with overlapping or adjacent regions merged; vars are sorted by position
static std::vector<std::pair<long,long> > flank_and_merge(const std::vector<vcf_variant> &vars,long ref_l,long flanking){
  std::vector<std::pair<long,long> > out;
  for(size_t v=0;v<vars.size();v++){
    long b = vars[v].pos - flanking;
    long e = vars[v].pos + (long) strlen(vars[v].ref) + flanking;
    if(b < 0) b = 0;
    if(e > ref_l) e = ref_l;
    if(!out.empty() && b <= out.back().second){
      if(e > out.back().second)
        out.back().second = e;
    }
    else
      out.push_back(std::make_pair(b,e));
  }
  return out;
}

// a reference position in the coordinates of a copy: shifted by the length changes of the variants
// applied to that copy that end at or before it. A -flanking boundary is never inside a variant, a
// -bed boundary can be: it is then the same distance into the allele, at most its end.
static long ref_to_copy(const std::vector<applied_variant> &applied,long p){
  long shift = 0;
  for(size_t i=0;i<applied.size() && applied[i].pos < p;i++){
    if(applied[i].pos + applied[i].ref_len <= p)
      shift += applied[i].delta;
    else{
      long into = p - applied[i].pos;
      long allele_len = applied[i].ref_len + applied[i].delta;
      return applied[i].pos + shift + (into < allele_len ? into : allele_len);
    }
  }
  return p + shift;
}

// sets fs->BedReferenceEntries to the regions of every copy, in the coordinates of that copy
// (1-based, inclusive, like -bed), named after the copy
static void vcf_set_regions(fasta_sampler *fs,std::vector<region_set> &regions){
  std::vector<BedEntry> entries;
  for(size_t r=0;r<regions.size();r++){
    // a chromosome without records in the VCF has no copies, only itself
    int self[1] = {regions[r].chr_idx};
    ploidymap::iterator pl = fs->pldmap.find(regions[r].chr_idx);
    int *copies = pl == fs->pldmap.end() ? self : pl->second;
    for(int k=0;k<regions[r].ploidy;k++){
      const char *name = fs->seqs_names[copies[k]];
      if(strlen(name) >= MAX_CHROM_NAME_LEN){
        fprintf(stderr,"Error: the name %s is longer than %d characters\n",name,MAX_CHROM_NAME_LEN-1);
        exit(1);
      }
      for(size_t i=0;i<regions[r].ref_regions.size();i++){
        BedEntry be;
        memset(&be,0,sizeof(be));
        strcpy(be.chromosome,name);
        be.start = ref_to_copy(regions[r].applied[k],regions[r].ref_regions[i].first) + 1;
        be.end = ref_to_copy(regions[r].applied[k],regions[r].ref_regions[i].second);
        if(be.end >= be.start) // a -bed region inside a deletion is empty on that copy
          entries.push_back(be);
      }
    }
  }
  if(entries.empty()){
    fprintf(stderr,"Error: there is nothing left to simulate from: -flanking with a sample without variants, or -bed regions deleted by the variants\n");
    exit(1);
  }
  free(fs->BedReferenceEntries);
  fs->BedReferenceEntries = (BedEntry*) malloc(entries.size()*sizeof(BedEntry));
  memcpy(fs->BedReferenceEntries,&entries[0],entries.size()*sizeof(BedEntry));
  fs->BedReferenceCount = entries.size();
}

static bool region_set_before(const region_set &a,const region_set &b){
  return a.chr_idx < b.chr_idx;
}

int add_vcf_variants(fasta_sampler *fs,const char *bcffilename,int id,const char* Name,long flanking,size_t *flanking_ref_length,
                     const BedEntry *keep,int nkeep){
  /*
    add_vcf_variants - Adds the variants of one sample from a VCF/BCF file to the reference: every chromosome
    with variants gets one copy per allele (ploidy), and in copy k each variant's REF is replaced by the
    allele of the k-th genotype entry. This covers SNPs, MNPs, insertions, deletions and complex variants.

    @param fs: A pointer to the `fasta_sampler` structure containing the chromosome sequences.
    @param bcffilename: The path to the VCF file containing variant information.
    @param id: The index of the sample in the VCF file. If negative, the sample will be identified by name.
    @param Name: The name of the sample to be used if `id` is negative.
    @param flanking: -1 to keep the whole chromosomes; N >= 0 to set fs->BedReferenceEntries to the regions
                     N nucleotides on each side of the variants (see vcf_set_regions), for fasta_sampler_keep_regions
    @param flanking_ref_length: if not NULL and flanking >= 0, set to the number of reference nucleotides in
                     those regions, counted once whatever the ploidy (for the number of reads of -c)
    @param keep, nkeep: for -bed and -bed-complement (with flanking -1): the regions to simulate from, in the
                     coordinates of the reference (name, 1-based inclusive start and end). fs->BedReferenceEntries
                     is set to these regions on every copy, in the coordinates of that copy, as for -flanking.
                     fs must hold the whole chromosomes, so the variants are found by their chromosome.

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

  // VCF chromosome (rid) -> index in fs, found by name; -1 for one that is not in the reference
  std::map<int,int> rid2fs;

  std::map<int,std::vector<vcf_variant> > variants; // per chromosome (index in fs)
  std::map<int,int> chr_ploidy;

  // read the variants of the sample
  while(vcf_reader_next(vr)){
    bcf1_t *brec = vr->rec;
    int ploidy = vr->ploidy;
    std::map<int,int>::iterator found = rid2fs.find(brec->rid);
    if(found == rid2fs.end()){
      const char *chr = bcf_hdr_id2name(vr->hdr,brec->rid);
      char2int::iterator it = fs->char2idx.find(chr);
      int idx = (it == fs->char2idx.end() || it->second >= OrigFastaEntry) ? -1 : it->second;
      if(idx == -1)
        fprintf(stderr,"\t-> Chromosome %s from the VCF is not in the reference (or not selected with -chr or -bed), its variants are skipped\n",chr);
      found = rid2fs.insert(std::make_pair(brec->rid,idx)).first;
    }
    int fai_chr = found->second;
    if(fai_chr == -1)
      continue;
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
      // Breakends and symbolic alleles are not literal nucleotide sequences.
      if(!allele[0] || strspn(allele,"ACGTNacgtn") != strlen(allele)){
        warn("Unsupported allele %s at %s:%ld, will skip",allele,bcf_hdr_id2name(vr->hdr,brec->rid),(long)brec->pos+1);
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

  // build the copies of each chromosome with variants, and with -flanking the regions around the variants
  std::vector<region_set> regions;
  size_t ref_length_in_regions = 0;
  for(std::map<int,std::vector<vcf_variant> >::iterator it=variants.begin();it!=variants.end();it++){
    region_set rs;
    rs.chr_idx = it->first;
    rs.ploidy = chr_ploidy[it->first];
    long ref_l = fs->seqs_l[it->first];
    apply_variants(fs,it->first,rs.ploidy,it->second,rs.applied);
    if(flanking >= 0){
      rs.ref_regions = flank_and_merge(it->second,ref_l,flanking);
      for(size_t i=0;i<rs.ref_regions.size();i++)
        ref_length_in_regions += rs.ref_regions[i].second - rs.ref_regions[i].first;
    }
    regions.push_back(rs);
    for(size_t v=0;v<it->second.size();v++){
      free(it->second[v].ref);
      for(int k=0;k<MAX_PLOIDY;k++)
        free(it->second[v].alt[k]);
    }
  }

  // -bed, -bed-complement: the given regions on every chromosome, also those without variants
  if(nkeep > 0){
    std::map<int,std::vector<std::pair<long,long> > > keep_chr; // half-open, reference coordinates
    for(int i=0;i<nkeep;i++){
      char2int::iterator it = fs->char2idx.find(keep[i].chromosome);
      if(it == fs->char2idx.end() || it->second >= OrigFastaEntry){
        fprintf(stderr,"Error: the region %s:%d-%d is not in the reference\n",keep[i].chromosome,keep[i].start,keep[i].end);
        exit(1);
      }
      keep_chr[it->second].push_back(std::make_pair((long) keep[i].start - 1,(long) keep[i].end));
    }
    std::vector<region_set> with_variants;
    with_variants.swap(regions);
    for(size_t r=0;r<with_variants.size();r++){
      if(keep_chr.count(with_variants[r].chr_idx)){
        with_variants[r].ref_regions = keep_chr[with_variants[r].chr_idx];
        regions.push_back(with_variants[r]);
      }
    }
    for(std::map<int,std::vector<std::pair<long,long> > >::iterator it=keep_chr.begin();it!=keep_chr.end();it++){
      if(variants.count(it->first))
        continue;
      region_set rs;
      rs.chr_idx = it->first;
      // a chromosome with records but no variants for the sample has copies too, as without -bed
      rs.ploidy = chr_ploidy.count(it->first) ? chr_ploidy[it->first] : 1;
      rs.ref_regions = it->second;
      regions.push_back(rs);
    }
    std::stable_sort(regions.begin(),regions.end(),region_set_before);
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

  if(flanking >= 0 || nkeep > 0)
    vcf_set_regions(fs,regions);
  if(flanking >= 0 && flanking_ref_length != NULL)
    *flanking_ref_length = ref_length_in_regions;

  fasta_sampler_setprobs(fs);
  vcf_reader_close(vr); // sample_name points into the header, so close only now
  return 0;
}

int extend_fasta_sampler(fasta_sampler *fs,int fs_chr_idx,int ploidy,const char* sample_name){
  /*
  extend_fasta_sampler - Extends the `fasta_sampler` instance to accommodate additional ploidy levels for a given chromosome. 
    By modifying the object in place, creating internal copies of the chromosome containing the alleles from a provided vcf file 

  @param fs: A pointer to the `fasta_sampler` struct that will be extended.
  @param fs_chr_idx: The index of the chromosome to be extended in the `fasta_sampler`.
  @param ploidy: The desired ploidy level for the chromosome.

  The copies are made as the chromosome has more copies in a record than before, so the ploidy may go up
  along a chromosome (a haploid chrX with diploid PAR records): the copies are added then. This used to
  fail an assertion. The copies are of the unchanged reference; the variants are applied to them later.
 */

  // the copies so far: pldmap[k] is the index in fs of copy k, -1 for none
  ploidymap::iterator it = fs->pldmap.find(fs_chr_idx);
  int *pldmap;
  int have = 0;
  if(it == fs->pldmap.end()){
    pldmap = new int[MAX_PLOIDY];
    pldmap[0] = fs_chr_idx;
    for(int k=1;k<MAX_PLOIDY;k++)
      pldmap[k] = -1;
    fs->pldmap[fs_chr_idx] = pldmap;
    have = 1;
  }
  else{
    pldmap = it->second;
    while(have < MAX_PLOIDY && pldmap[have] != -1)
      have++;
  }
  if(ploidy <= have)
    return 0;

  // room for the new copies
  int nref = fs->nref+ploidy-have;
  char **seqs = new char*[nref];
  char **seqs_names = new char*[nref];
  int *seqs_l = new int[nref];
  int *realnameidx = new int[nref];
  for(int i=0;i<fs->nref;i++){
    seqs[i] = fs->seqs[i];
    seqs_names[i] = fs->seqs_names[i];
    seqs_l[i] = fs->seqs_l[i];
    realnameidx[i] = fs->realnameidx[i];
  }
  delete [] fs->seqs;
  delete [] fs->seqs_names;
  delete [] fs->seqs_l;
  delete [] fs->realnameidx;
  fs->seqs = seqs;
  fs->seqs_names = seqs_names;
  fs->seqs_l = seqs_l;
  fs->realnameidx = realnameidx;

  char buf[1024];
  for(int k=have;k<ploidy;k++){
    int at = fs->nref+k-have;
    snprintf(buf,1024,"%s_%s_allele_%d",fs->seqs_names[fs_chr_idx],sample_name,k);
    fs->seqs[at] = strdup(fs->seqs[fs_chr_idx]);
    fs->seqs_names[at] = strdup(buf);
    fs->seqs_l[at] = fs->seqs_l[fs_chr_idx];
    fs->char2idx[fs->seqs_names[at]] = at;
    // the copy is its own @SQ line (the header lists every sequence of fs): its reads used to get the
    // RNAME of the first copy, at the coordinates of their own
    fs->realnameidx[at] = at;
    pldmap[k] = at;
  }
  fs->nref = nref;
  return 0;
}

void fasta_sampler_keep_regions(fasta_sampler *fs){
  /*
  fasta_sampler_keep_regions - Replaces the sequences of a `fasta_sampler` by the regions in fs->BedReferenceEntries
  (sequence name, 1-based inclusive start and end), named <sequence>:<start>-<end>. Used for -vcf with -flanking.
  */
  int nref = fs->BedReferenceCount;
  char **seqs = new char*[nref];
  char **seqs_names = new char*[nref];
  int *seqs_l = new int[nref];
  int *realnameidx = new int[nref];

  for(int i=0;i<nref;i++){
    BedEntry *be = fs->BedReferenceEntries+i;
    char2int::iterator it = fs->char2idx.find(be->chromosome);
    assert(it!=fs->char2idx.end());
    // the region as far as the sequence goes: a region past its end would give a length (LN) longer
    // than the sequence, and reads sampled past its end
    int chr_len = fs->seqs_l[it->second];
    if(be->end > chr_len)
      be->end = chr_len;
    assert(be->start >= 1 && be->start <= be->end);
    seqs_l[i] = be->end - be->start + 1;
    seqs[i] = strndup(fs->seqs[it->second] + be->start - 1, seqs_l[i]);
    int len = snprintf(NULL,0,"%s:%d-%d",be->chromosome,be->start,be->end);
    seqs_names[i] = (char*) malloc(len+1);
    snprintf(seqs_names[i],len+1,"%s:%d-%d",be->chromosome,be->start,be->end);
    realnameidx[i] = i;
  }

  for(int i=0;i<fs->nref;i++){
    free(fs->seqs[i]);
    free(fs->seqs_names[i]);
  }
  delete [] fs->seqs;
  delete [] fs->seqs_names;
  delete [] fs->seqs_l;
  delete [] fs->realnameidx;
  for(ploidymap::iterator it=fs->pldmap.begin();it!=fs->pldmap.end();it++)
    delete [] it->second;
  fs->pldmap.clear();

  fs->nref = nref;
  fs->seqs = seqs;
  fs->seqs_names = seqs_names;
  fs->seqs_l = seqs_l;
  fs->realnameidx = realnameidx;
  fs->char2idx.clear();
  for(int i=0;i<nref;i++)
    fs->char2idx[fs->seqs_names[i]] = i;
  fasta_sampler_setprobs(fs);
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
  // g++ vcf_cirkus.cpp -D__WITH_MAIN__ mrand.o  fasta_sampler.o alias_sampler.o htslib/libhts.a -std=c++11 -lz -lm -lbz2 -llzma -lpthread -lcurl -lcrypto -ggdb
}

#endif