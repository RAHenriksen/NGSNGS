
#include "fasta_sampler.h"
#include "NGSNGS_misc.h"
#include "mrand.h"
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <htslib/bgzf.h>

#define MAXBINS 100

void fasta_sampler_setprobs(fasta_sampler *fs){
  /*
  fasta_sampler_setprobs - calculates the total length of all sequences, computes the probability of selecting each sequence based on its length, 
  and updates the sampling weights.
  
  @param fs: A pointer to a `fasta_sampler` struct. The function replaces the `chr_sampler` of the sequences.
  */

  alias_sampler_free(fs->chr_sampler);

  double *p = new double[fs->nref]; // Create an array to store probabilities

  // Calculate the total length of all sequences
  fs->seq_l_total =0;
  for(int i=0;i<fs->nref;i++){
    fs->seq_l_total += fs->seqs_l[i];
  }

  // Compute the probability for each sequence based on its length
  for(int i=0;i<fs->nref;i++)
    p[i] = ((double) fs->seqs_l[i])/fs->seq_l_total;
  
  fs->chr_sampler = alias_sampler_alloc(p,fs->nref);
  delete [] p;
}

int fasta_sampler_draw_chr(const fasta_sampler *fs,mrand_t *mr){
  if(fs->nref <= 1)
    return 0;
  // Draw the two numbers in a fixed order: the evaluation order of function arguments is
  // unspecified, so gcc and clang would otherwise pick different chromosomes
  double r2 = mrand_pop(mr);
  double r1 = mrand_pop(mr);
  return alias_sampler_draw(fs->chr_sampler,r1,r2);
}

void fasta_sampler_print(FILE *fp,fasta_sampler *fs){
  /*
  fasta_sampler_print - Prints information about the `fasta_sampler` object
  
  @param fp: A file pointer where the information will be printed.
  @param fs: A pointer to a `fasta_sampler` struct. The function retrieves and prints its internal details.
  */
  
  fprintf(fp,"--------------\n[%s]\tfai: %p nref: %d\n",__FUNCTION__,fs->fai,fs->nref);
  for(int i=0;i<fs->nref;i++)
    fprintf(fp,"[%s]\tidx:%d) name:%s example:%.15s length: %d realidx: %d\n",__FUNCTION__,i,fs->seqs_names[i],fs->seqs[i],fs->seqs_l[i],fs->realnameidx[i]);

  for(char2int::iterator it=fs->char2idx.begin();it!=fs->char2idx.end();it++)
    fprintf(fp,"[%s]\tkey: %s val:%d\n",__FUNCTION__,it->first,it->second);
  fprintf(fp,"------------\n");
}

void fasta_sampler_print2(fasta_sampler *fs){
  /*
  fasta_sampler_print2 - Prints detailed information about the `fasta_sampler` object to the standard error stream.
  
  This function outputs information including the file index, number of references, sequence details, and character-to-integer mappings, 
  similar to `fasta_sampler_print`, but prints to the standard error stream instead.
  
  @param fs: A pointer to a `fasta_sampler` struct. The function retrieves and prints its internal details.
  */

  fprintf(stderr,"--------------\n[%s]\tfai: %p nref: %d\n",__FUNCTION__,fs->fai,fs->nref);
  for(int i=0;i<fs->nref;i++)
    fprintf(stderr,"[%s]\tidx:%d) name:%s example:%.15s length: %d realidx: %d\n",__FUNCTION__,i,fs->seqs_names[i],fs->seqs[i],fs->seqs_l[i],fs->realnameidx[i]);

  for(char2int::iterator it=fs->char2idx.begin();it!=fs->char2idx.end();it++)
    fprintf(stderr,"[%s]\tkey: %s val:%d\n",__FUNCTION__,it->first,it->second);
  fprintf(stderr,"------------\n");
}

faidx_t *load_fasta_index(const char *fa){
  /*
  load_fasta_index - Loads (or builds) the .fai index of a FASTA file and exits with an
  error message if that fails.

  @param fa: Path to the FASTA file.
  @return: The loaded index; never NULL.
  */
  faidx_t *fai = fai_load(fa);
  if(fai == NULL){
    fprintf(stderr,"\t-> Could not load or build the FASTA index (.fai) for '%s'\n",fa);
    exit(1);
  }
  return fai;
}

fasta_sampler *fasta_sampler_alloc_full(const char *fa){
  /*
  fasta_sampler_alloc_full - Allocates and initializes a `fasta_sampler` object based on the entire input reference FASTA file (-i).
    This function creates a new `fasta_sampler` instance, loads sequence data from a FASTA file, and initializes internal fields such as sequence names,
    lengths, and sampling weights. It also verifies that sequences are successfully loaded and sets up initial probabilities for sampling.
  
  @param fa: A string representing the path to the FASTA file from which sequences will be loaded.
  @return: A pointer to a newly allocated `fasta_sampler` struct with initialized fields and loaded sequences. Returns NULL on failure.
  */

  // Allocate memory for the fasta_sampler object and load index
  fasta_sampler *fs = new fasta_sampler;
  fs->chr_sampler = NULL;
  fs->fai = NULL;
  fs->fai = load_fasta_index(fa);

  // Initialize the number of references and allocate memory for sequence data,
  fs->BedReferenceEntries = NULL; // the bedreference is part of the struct but remains unused in this function
  fs->BedReferenceCount = 0;
  
  fs->nref = faidx_nseq(fs->fai);
  fs->seqs = new char* [fs->nref];
  fs->seqs_l = new int[fs->nref];
  fs->seqs_names = new char *[fs->nref];
  fs->realnameidx = new int[fs->nref];

  // Fetch and store sequence names, lengths, and actual sequences
  for(int i=0;i<fs->nref;i++){
    fs->seqs_names[i] = strdup(faidx_iseq(fs->fai,i));
    fs->char2idx[fs->seqs_names[i]] = i;
    fs->seqs[i] = fai_fetch(fs->fai,fs->seqs_names[i],fs->seqs_l+i);
    /*
    abstract    Fetch the sequence in a region.
    param  fai  Pointer to the faidx_t struct
    param  reg  Region in the format "chr2:20,000-30,000"
    param  len  Length of the region; -2 if seq not present, -1 general error
    return      Pointer to the sequence; null on failure

    @discussion The returned sequence is allocated by malloc family
    and should be destroyed by end users by calling free() on it.
    char *fai_fetch(const faidx_t *fai, const char *reg, int *len);
     */
  }

  // initialize names with indices
  for(int i=0;i<fs->nref;i++)
    fs->realnameidx[i] = i;

  fprintf(stderr,"\t-> Number of nref %d in file: \'%s\'\n",fs->nref,fa);
  if(fs->nref==0){
    fprintf(stderr,"\t-> Possible error, no sequences loaded\n");
    exit(1);
  }

  // Set initial probabilities for sampling
  fasta_sampler_setprobs(fs);

  // the initialized fasta_sampler object from which our sequence read is sampled
  return fs;
}

fasta_sampler *fasta_sampler_alloc_subset(const char *fa,const char *SpecificChr){
  /*
  fasta_sampler_alloc_subset - Allocates and initializes a `fasta_sampler` object based on a desired subset of the contigs present within the input reference FASTA file (-i).
  
  @param fa: A string representing the path to the FASTA file from which sequences will be loaded.
  @param SpecificChr: A comma-separated string of chromosome or contig names to be included in the subset.
  
  similar to fasta_sampler_alloc_full function
  */

  // initialize vector to store subset which is extracted from comma seperated list by tokenizing the string
  std::vector<char *> SubsetChr;
  SubsetChr.push_back(strtok(strdup(SpecificChr),"\", \t"));
  char *chrtok = NULL;
  while(((chrtok=strtok(NULL,"\", \t"))))
    SubsetChr.push_back(strdup(chrtok));
  fprintf(stderr,"\t-> Number of entries in chromosome list: %lu\n",SubsetChr.size());

  // Allocate memory for the fasta_sampler object and load index similar to fasta_sampler_alloc_full function
  fasta_sampler *fs = new fasta_sampler;
  fs->chr_sampler = NULL;
  fs->fai = NULL;
  fs->fai = load_fasta_index(fa);

  fs->BedReferenceEntries = NULL;
  fs->BedReferenceCount = 0;
  
  fs->nref = SubsetChr.size();

  fs->seqs = new char* [fs->nref];
  fs->seqs_l = new int[fs->nref];
  fs->seqs_names = new char *[fs->nref];
  fs->realnameidx = new int[fs->nref];
  
  int at = 0;
  // Fetch and store sequence names, lengths, and actual sequences for the desired subset defined in the vector
  // a name not in the reference is skipped with a warning, and a name given twice is used once. The
  // names used to be looked up at the index in the list instead of the index of the kept ones, which
  // crashed after a name that is not in the reference, and a name given twice was sampled twice as often
  for(int i=0;i<(int)SubsetChr.size();i++){
    if(!faidx_has_seq(fs->fai, SubsetChr[i])){
      fprintf(stderr,"\t-> Warning: %s of -chr is not in the reference, it is skipped\n",SubsetChr[i]);
      continue;
    }
    if(fs->char2idx.find(SubsetChr[i]) != fs->char2idx.end()){
      fprintf(stderr,"\t-> Warning: %s is given more than once with -chr, it is used once\n",SubsetChr[i]);
      continue;
    }
    fs->seqs_names[at] = strdup(SubsetChr[i]);
    fs->seqs[at] = fai_fetch(fs->fai,fs->seqs_names[at],fs->seqs_l+at);
    fs->char2idx[fs->seqs_names[at]] = at;
    at++;
  }
  fs->nref = at;
  
  for(int i=0;i<fs->nref;i++)
    fs->realnameidx[i] = i;

  fprintf(stderr,"\t-> Number of nref %d in file: \'%s\' and selected %d chromosomes/contigs/scaffolds \n",faidx_nseq(fs->fai),fa,fs->nref);
  if(fs->nref==0){
    fprintf(stderr,"\t-> Possible error, no sequences loaded\n");
    exit(1);
  }

  // Set initial probabilities for sampling
  fasta_sampler_setprobs(fs);

  // the fasta_sampler object is succesfully created so free memory for the names of subset contigs in the vector
  for(int i=0;i<(int)SubsetChr.size();i++)
    free(SubsetChr[i]);
  
  // the initialized fasta_sampler object with desired subset from which our sequence read is sampled
  return fs;
}

fasta_sampler *fasta_sampler_alloc_bedentry(const char *fa,const char *bedfilename){
  /*
  fasta_sampler_alloc_bedentry - Allocates and initializes a `fasta_sampler` object based on capture simulations extracting regions of interest from provided bed files from an input reference FASTA file (-i).
  
  @param fa: A string representing the path to the FASTA file from which sequences will be loaded.
  @param bedfilename: A string representing the path to the BED file containing the regions of interest

  similar to fasta_sampler_alloc_full function
  */

  // Allocate memory for the fasta_sampler object and load index
  fasta_sampler *fs = new fasta_sampler;
  fs->chr_sampler = NULL;
  fs->fai = NULL;
  fs->fai = load_fasta_index(fa);
  fs->BedReferenceEntries = NULL;
  fs->BedReferenceCount = 0;
  int BedEntryCount = 0;
  BedEntry* BedEntries = NULL;

  //read in the bed entries
  BedEntries = readBedFile(bedfilename,&BedEntryCount);

  //sort the coordinates of the bed entries
  sortBedEntries(BedEntries, BedEntryCount);

  //merge the bed entries with overlapping regions of interest
  int mergedCount = 0;
  BedEntry* mergedEntries = mergeOverlappingRegions(BedEntries, BedEntryCount, &mergedCount);
  free(BedEntries);

  //Check if merged regions of interest is present within provided reference file
  fs->BedReferenceEntries = checkbedentriesfasta(fs,mergedEntries,mergedCount,&fs->BedReferenceCount);

  //for (int i = 0; i < fs->BedReferenceCount; i++){fprintf(stderr,"merge bed file information bed entry \t%s\t%d\t%d\n", fs->BedReferenceEntries[i].chromosome, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);}

  free(mergedEntries);

  // Initialize the number of references and allocate memory for sequence data,
  fs->nref = fs->BedReferenceCount; 
  fs->seqs = new char* [fs->nref];
  fs->seqs_l = new int[fs->nref];
  fs->seqs_names = new char *[fs->nref];
  fs->realnameidx = new int[fs->nref];
     
  //create the names to extract the region defined in the bed entry when using fai_fetch
  for(int i=0;i<fs->nref;i++){
    //ReferenceEntries[i].chromosome should still be in accordance with the reference genome
    size_t refchr_length = faidx_seq_len(fs->fai, fs->BedReferenceEntries[i].chromosome);
    if ((size_t) fs->BedReferenceEntries[i].start >= refchr_length)
      die("The bed region %s:%d-%d (-bed) starts after the end of %s, which is %zu bp long",
          fs->BedReferenceEntries[i].chromosome,fs->BedReferenceEntries[i].start,fs->BedReferenceEntries[i].end,
          fs->BedReferenceEntries[i].chromosome,refchr_length);
    // BED is 0-based half-open, the fetched region is 1-based inclusive: BED start+1 .. BED end,
    // clamped to the chromosome
    long bedflankstart = (long) fs->BedReferenceEntries[i].start + 1;
    long bedflankend = (long) fs->BedReferenceEntries[i].end;
    if(bedflankstart < 1)
      bedflankstart = 1;
    if(bedflankend > (long) refchr_length)
      bedflankend = (long) refchr_length;

    // adjust the merged bed entries to the clamped coordinates
    fs->BedReferenceEntries[i].start = bedflankstart;
    fs->BedReferenceEntries[i].end = bedflankend;

    // Create a string representation of the sequence region for fetching to match string when using samtools faidx chr1:10000-100100
    int length = snprintf(NULL, 0, "%s:%ld-%ld", fs->BedReferenceEntries[i].chromosome, bedflankstart, bedflankend);
    fs->seqs_names[i] = (char*) malloc((length + 1) * sizeof(char));
    snprintf(fs->seqs_names[i], length + 1, "%s:%ld-%ld", fs->BedReferenceEntries[i].chromosome, bedflankstart, bedflankend);
  }

  // Fetch and store sequence names, lengths, and actual sequences for regions of interest
  for(int i=0;i<fs->nref;i++){
    fs->char2idx[fs->seqs_names[i]] = i;
    fs->seqs[i] = fai_fetch(fs->fai,fs->seqs_names[i],fs->seqs_l+i);
  }

  for(int i=0;i<fs->nref;i++)
    fs->realnameidx[i] = i;

  fprintf(stderr,"\t-> Number of nref %d in file: \'%s\'\n",fs->nref,fa);
  if(fs->nref==0){
    fprintf(stderr,"\t-> Possible error, no sequences loaded\n");
    exit(1);
  }
  fasta_sampler_setprobs(fs);

  // the initialized fasta_sampler object with regions of interest from which our sequence read is sampled
  return fs;
}

fasta_sampler *fasta_sampler_alloc_maskbedentry(const char *fa,const char *bedfilename){
  /*
  fasta_sampler_alloc_maskbedentry - Allocates and initializes a `fasta_sampler` object based on capture simulations excluding genomic regions from a provided bed files from an input reference FASTA file (-i).
  
  @param fa: A string representing the path to the FASTA file from which sequences will be loaded.
  @param bedfilename: A string representing the path to the BED file containing the regions to be excluded

  similar to fasta_sampler_alloc_bedentry function
  */

  // Allocate memory for the fasta_sampler object and load index
  fasta_sampler *fs = new fasta_sampler;
  fs->chr_sampler = NULL;
  fs->fai = NULL;
  fs->fai = load_fasta_index(fa);
  fs->BedReferenceEntries = NULL;
  fs->BedReferenceCount = 0;
  int BedEntryCount = 0;
  BedEntry* BedEntries = NULL;

  //read in the bed entries
  BedEntries = readBedFile(bedfilename,&BedEntryCount);
  //for (int i = 0; i < BedEntryCount; i++){fprintf(stderr,"read bed file information bed entry \t%s\t%d\t%d\n", BedEntries[i].chromosome, BedEntries[i].start, BedEntries[i].end);}

  //sort the coordinates
  sortBedEntries(BedEntries, BedEntryCount);
  //for (int i = 0; i < BedEntryCount; i++){fprintf(stderr,"sort bed file information bed entry \t%s\t%d\t%d\n", BedEntries[i].chromosome, BedEntries[i].start, BedEntries[i].end);}
  
  //merge the bed entries with overlapping regions of interest
  int mergedCount = 0;
  BedEntry* mergedEntries = mergeOverlappingRegions(BedEntries, BedEntryCount, &mergedCount);
  //for (int i = 0; i < mergedCount; i++){fprintf(stderr,"merge bed file information bed entry \t%s\t%d\t%d\n", mergedEntries[i].chromosome, mergedEntries[i].start, mergedEntries[i].end);}
  free(BedEntries);

  //Exclude (mask) merged genomic regions from the provided reference file
  fs->BedReferenceEntries = maskbedentriesfasta(fs,mergedEntries,mergedCount,&fs->BedReferenceCount);
  
  //fprintf(stderr,"\t-> Input bed file had %d regions, after merging the overlapping regions there is %d and post-filtering there is %d\n",BedEntryCount,mergedCount,fs->BedReferenceCount);
  //for (int i = 0; i < fs->BedReferenceCount; i++){fprintf(stderr,"merge bed file information mask bed entry \t%s\t%d\t%d\n", fs->BedReferenceEntries[i].chromosome, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);}

  free(mergedEntries);

  // Initialize the number of references and allocate memory for sequence data,
  fs->nref = fs->BedReferenceCount; 
  fs->seqs = new char* [fs->nref];
  fs->seqs_l = new int[fs->nref];
  fs->seqs_names = new char *[fs->nref];
  fs->realnameidx = new int[fs->nref];

  //create the names to extract the region outside of the coordinates defined in the bed entry
  for(int i=0;i<fs->nref;i++){
    int length = snprintf(NULL, 0, "%s:%d-%d", fs->BedReferenceEntries[i].chromosome,  fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);
    fs->seqs_names[i] = (char*) malloc((length + 1) * sizeof(char));
    snprintf(fs->seqs_names[i], length + 1, "%s:%d-%d", fs->BedReferenceEntries[i].chromosome, fs->BedReferenceEntries[i].start, fs->BedReferenceEntries[i].end);
  }

  // Fetch and store sequence names, lengths, and actual sequences for regions of interest
  for(int i=0;i<fs->nref;i++){
    fs->char2idx[fs->seqs_names[i]] = i;
    fs->seqs[i] = fai_fetch(fs->fai,fs->seqs_names[i],fs->seqs_l+i);
  }

  for(int i=0;i<fs->nref;i++)
    fs->realnameidx[i] = i;

  fprintf(stderr,"\t-> Number of nref %d in file: \'%s\'\n",fs->nref,fa);
  if(fs->nref==0){
    fprintf(stderr,"\t-> Possible error, no sequences loaded\n");
    exit(1);
  }
  fasta_sampler_setprobs(fs);

  // the initialized fasta_sampler object without the provided genomic regions from which our sequence read is sampled
  return fs;
}

//functions returns head of chromosome, with posB, posE, chr_idx and fraglength set accordingly
char *sample(fasta_sampler *fs,mrand_t *mr,char **chromoname,int &chr_idx,int &posB,int &posE,int &fraglength, size_t &chr_end, int simmode){
  /*
  sample - Samples a chromosome randomly within a FASTA sampler and extract a fragment from a random region wiht a specified length.
 
  @param fs: A pointer to the `fasta_sampler` struct containing the sequence data.
  @param mr: A pointer to the random number generator.
  @param chromoname: A pointer to a string where the name of the selected chromosome will be stored.
  @param chr_idx: An integer reference where the index of the selected chromosome will be stored.
  @param posB: An integer reference where the starting position of the fragment will be stored.
  @param posE: An integer reference where the ending position of the fragment will be stored.
  @param fraglength: An integer representing the length of the fragment to sample.
  @param chr_end: A size_t reference where the length of the selected chromosome will be stored.
  @param simmode: An integer indicating the simulation mode (0 for linear simulations and 1 for circular simulations).
   
  @return: A pointer to the sequence of the selected chromosome, or NULL if the selected
    chromosome/region is shorter than fraglength.
  */

  chr_idx = fasta_sampler_draw_chr(fs,mr);

  // A region shorter than the fragment cannot hold it, neither linear nor circular (posB would be
  // negative, or the wrap-around would read past the end). The caller draws again.
  if(fs->seqs_l[chr_idx] < fraglength)
    return NULL;

  // Set the chromosome name, its length and the regional positions
  *chromoname = fs->seqs_names[chr_idx];
  chr_end = fs->seqs_l[chr_idx];
  // Linear fragments must fit entirely inside the region. Circular fragments
  // can start anywhere and wrap around the end.
  const int contig_length = fs->seqs_l[chr_idx];
  const int start_count = (simmode == 0) ? contig_length - fraglength + 1 : contig_length;
  posB = mrand_pop(mr) * start_count;
  // The RNG can round up to 1.0, which would give a start outside the interval.
  if(posB == start_count)
    --posB;
  posE = posB + fraglength;
  
  // extract and return the sequence of the selected chromosome
  char *ret =fs->seqs[chr_idx]; 
  chr_idx = fs->realnameidx[chr_idx];
  return ret;
}

void dump_internal(fasta_sampler *fs,const char* filename){
  /*
  dump_internal - Saves the sequences from a `fasta_sampler` to a BGZF-compressed file.
  
  @param fs: A pointer to the `fasta_sampler` struct containing the sequences.
  @param filename: A string representing the path to the output file where the sequences will be saved.
 */

  kstring_t *fa_s[1];
  fa_s[0] =(kstring_t*) calloc(1,sizeof(kstring_t));
  fa_s[0]->s = NULL;
  fa_s[0]->l = fa_s[0]->m = 0;

  BGZF **bgzf_fp = (BGZF **) calloc(1,sizeof(BGZF *));

  int mt_cores = 1;
  int bgzf_buf = 256;
  const char* mode = "wu";

  bgzf_fp[0] = bgzf_open(filename,mode);
  if(bgzf_fp[0] == NULL){
    fprintf(stderr,"\t-> Could not open output file '%s' for writing\n",filename);
    exit(1);
  }
  bgzf_mt(bgzf_fp[0],mt_cores,bgzf_buf);
  
  for(int i=0;i<fs->nref;i++){
    ksprintf(fa_s[0],">%s\n%s\n",fs->seqs_names[i],fs->seqs[i]);
  }
  
  write_bgzf_or_die(bgzf_fp[0],fa_s[0]->s,fa_s[0]->l);

  free(fa_s[0]->s);
  free(fa_s[0]);

  bgzf_close(bgzf_fp[0]);
  free(bgzf_fp);
}

void fasta_sampler_destroy(fasta_sampler *fs){
  /*
  fasta_sampler_destroy - cleans up allocated memory for the fasta_sampler object
  
  @param fs: A pointer to the `fasta_sampler` struct containing the sequences.
  */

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
  alias_sampler_free(fs->chr_sampler);

  free(fs->BedReferenceEntries);

  delete fs;
}

#ifdef __WITH_MAIN__
int main(int argc,char**argv){

  const char* SubsetChr = NULL;

  int seed = 101;
  mrand_t *mr = mrand_alloc(3,seed);
  char ref[] = "data/reference/mycobacterium_leprae.fa.gz";
  fasta_sampler *fs = fasta_sampler_alloc(ref,SubsetChr);
  
  char *chr; //this is an unallocated pointer to a chromosome name, eg chr1, chrMT etc
  int chr_idx;
  int posB,posE;//this is the first and last position of our fragment
  char *seq;//actual sequence, this is unallocated
  int fraglength = 100;

  size_t nit =0;
  size_t ngen = 30e6;
  char seq_r1[1024] = {0};
  while(nit++<100){
    //fraglength = abs(mrand_pop_long(mr)) % 1000;
    seq = sample(fs,mr,&chr,chr_idx,posB,posE,fraglength);
    strncpy(seq_r1,seq,fraglength);
    fprintf(stdout,"nit:%lu\tchromo:%s\tposB:%d\tposE:%d\tfraglength:%d\texample:%s\n",nit,chr,posB,posE,fraglength,seq_r1);
  }
  return 0;
}
#endif
//g++ fasta_sampler.cpp mrand.o alias_sampler.o htslib/libhts.a -std=c++11 -lz -lm -lbz2 -llzma -lpthread -lcurl -lcrypto -D__WITH_MAIN__ -o fasta
