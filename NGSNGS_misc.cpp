#include <cctype>
#include <algorithm>
#include <cstring>
#include <strings.h>
#include <cstdio>
#include <cstdarg>
#include <cstdlib>
#include <cassert>
#include <zlib.h>
#include <iostream>

#include "NGSNGS_misc.h"
#include <htslib/kstring.h>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include "fasta_sampler.h"
#include <cerrno>
#include <cmath>
#include <unistd.h>
#include <sys/stat.h>

std::atomic<int> caught_signal{0};

static int failure_status(){
  int sig = caught_signal.load();
  return sig ? 128 + sig : 1;
}

/*
  draw_seed - The seed used when -s is not given: the time in nanoseconds and the PID, mixed with
  splitmix64 so that runs started in the same second (e.g. the jobs of an array) get different seeds.
  It is printed and put in the @PG line, so the run can be repeated with -s.
*/
int64_t draw_seed(){
  struct timespec ts;
  clock_gettime(CLOCK_REALTIME,&ts);
  uint64_t x = ((uint64_t) ts.tv_sec * 1000000000ULL + (uint64_t) ts.tv_nsec) ^ ((uint64_t) getpid() << 40);
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  x ^= x >> 31;
  return (int64_t) (x % (uint64_t) (NGSNGS_SEED_MAX + 1));
}

int64_t parse_seed(const char *val){
  char *endp = NULL;
  errno = 0;
  long long s = strtoll(val,&endp,10);
  if(endp == val || *endp != '\0' || errno == ERANGE || s > NGSNGS_SEED_MAX || s < -NGSNGS_SEED_MAX)
    die("The seed (-s) must be an integer between -%lld and %lld, not '%s'",(long long) NGSNGS_SEED_MAX,(long long) NGSNGS_SEED_MAX,val);
  return (int64_t) s;
}

int parse_rng(const char *val){
  char *endp = NULL;
  errno = 0;
  long r = strtol(val,&endp,10);
  if(endp == val || *endp != '\0' || errno == ERANGE || r < 0 || r > 5){
    fprintf(stderr,"\t-> Warning: the random number generator (-rng) must be an integer from 0 to 5, not '%s'; using the default, 5 (xoshiro256+)\n",val);
    return -1;
  }
  return (int) r;
}

long long parse_integer(const char *opt,const char *val){
  /*
    parse_integer - the integer value of an option; anything else (atoi and atol read "abc" as 0 and
    "-1" into a size_t as 18446744073709551615) is an error. The range is checked by the caller.
  */
  char *endp = NULL;
  errno = 0;
  long long v = strtoll(val,&endp,10);
  if(endp == val || *endp != '\0' || errno == ERANGE)
    die("%s must be an integer, not '%s'",opt,val);
  return v;
}

double parse_number(const char *opt,const char *val){
  // parse_number - as parse_integer, for a (finite) number
  char *endp = NULL;
  errno = 0;
  double v = strtod(val,&endp);
  if(endp == val || *endp != '\0' || errno == ERANGE || !std::isfinite(v))
    die("%s must be a number, not '%s'",opt,val);
  return v;
}

int parse_fixed_quality(const char *val){
  char *endp = NULL;
  errno = 0;
  long q = strtol(val,&endp,10);
  // a quality is written as the character 33+q, and '~' (126, q 93) is the last one fastq and sam allow
  if(endp == val || *endp != '\0' || errno == ERANGE || q < 1 || q > 93)
    die("The fixed quality score (-qs) must be an integer from 1 to 93, the highest that fastq and sam can hold, not '%s'",val);
  return (int) q;
}

#define INITIAL_BED_CAPACITY 100

/*
refToInt - A lookup table mapping ASCII values to integer codes for nucleotides.
  The table maps A, C, G, T to 0, 1, 2, 3, respectively, and other characters to 4.
*/
int refToInt[256] = {
  0,1,2,3,4,4,4,4,4,4,4,4,4,4,4,4,//15
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//31
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//47
  0,1,2,3,4,4,4,4,4,4,4,4,4,4,4,4,//63
  4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4,//79
  4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,//95
  4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4,//111
  4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4,//127
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//143
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//159
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//175
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//191
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//207
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//223
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,//239
  4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4//255
};

/*
  intToRef - A lookup table mapping integer codes to nucleotide characters.
             Maps 0, 1, 2, 3 to 'A', 'C', 'G', 'T'.
*/
char intToRef[4] = {'A','C','G','T'};

/*
  intToRef - A lookup table mapping integer codes to nucleotide characters.
             Maps 0, 1, 2, 3 to 'A', 'C', 'G', 'T', respectively.
*/

char NtComp[5] = {'T', 'G', 'C', 'A','N'};

const char *bass = "ACGTN";

// the complement of every IUPAC code, in the case of the base; anything else becomes N. The complement
// used to go through refToInt (A C G T N), which turned the other IUPAC codes into N and lower case into
// upper case, so a soft-masked or ambiguous base changed when a read was reverse complemented
static struct nt_complement_table{
  char c[256];
  nt_complement_table(){
    for(int i=0;i<256;i++)
      c[i] = 'N';
    const char *from = "ACGTRYKMSWBVDHN", *to = "TGCAYRMKSWVBHDN";
    for(int i=0;from[i];i++){
      c[(unsigned char)from[i]] = to[i];
      c[(unsigned char)tolower((unsigned char)from[i])] = tolower((unsigned char)to[i]);
    }
  }
} nt_complement;

void Complement(char* seq) {
  // Complement input sequence in place
  for (; *seq; ++seq) {
    *seq = nt_complement.c[(unsigned char)*seq];
  }
}

bool cli_options::match(const char *arg,const char *name,const char *alias){
  if(strcasecmp(arg,name) != 0 && (!alias || strcasecmp(arg,alias) != 0))
    return false;
  if(!seen.insert(name).second)
    die("%s%s%s is given more than once",name,alias ? "/" : "",alias ? alias : "");
  return true;
}

char *option_value(char **&argv){
  if(argv[1] == NULL)
    die("%s needs a value; see the help page (-h)",argv[0]);
  return *(++argv);
}

void count_end_damage(end_damage_t *d,char first,char last,const char *seq,size_t len){
  if(len == 0)
    return;
  if(toupper((unsigned char)first) == 'C'){
    d->c5++;
    d->ct5 += toupper((unsigned char)seq[0]) == 'T';
  }
  if(toupper((unsigned char)last) == 'G'){
    d->g3++;
    d->ga3 += toupper((unsigned char)seq[len-1]) == 'A';
  }
}

void count_end_damage_cpg(end_damage_t *d,char first,char second,char second_last,char last,const char *seq,size_t len){
  if(len < 2)
    return;
  if(toupper((unsigned char)first) == 'C' && toupper((unsigned char)second) == 'G'){
    d->c5cpg++;
    d->ct5cpg += toupper((unsigned char)seq[0]) == 'T';
  }
  if(toupper((unsigned char)last) == 'G' && toupper((unsigned char)second_last) == 'C'){
    d->g3cpg++;
    d->ga3cpg += toupper((unsigned char)seq[len-1]) == 'A';
  }
}

void add_end_damage(end_damage_t *sum,const end_damage_t *d){
  sum->c5 += d->c5;
  sum->ct5 += d->ct5;
  sum->g3 += d->g3;
  sum->ga3 += d->ga3;
  sum->c5cpg += d->c5cpg;
  sum->ct5cpg += d->ct5cpg;
  sum->g3cpg += d->g3cpg;
  sum->ga3cpg += d->ga3cpg;
}

static double percent(size_t n,size_t of){
  return of ? 100.0*n/of : 0.0;
}

void print_end_damage(const end_damage_t *d,int cpg){
  fprintf(stderr,"\t-> Deamination at the first base (5'): C>T %.2f%% of %zu C; at the last base (3'): G>A %.2f%% of %zu G\n",
          percent(d->ct5,d->c5),d->c5,percent(d->ga3,d->g3),d->g3);
  if(cpg)
    fprintf(stderr,"\t-> Of those in CpG: C>T %.2f%% of %zu C and G>A %.2f%% of %zu G; outside CpG: C>T %.2f%% of %zu C and G>A %.2f%% of %zu G\n",
            percent(d->ct5cpg,d->c5cpg),d->c5cpg,percent(d->ga3cpg,d->g3cpg),d->g3cpg,
            percent(d->ct5-d->ct5cpg,d->c5-d->c5cpg),d->c5-d->c5cpg,percent(d->ga3-d->ga3cpg,d->g3-d->g3cpg),d->g3-d->g3cpg);
}

void reverseChar(char* str,int length) {
  // Reverse the input sequence in place
  std::reverse(str, str + length);
}

void ReversComplement(char* seq) {
  // Reverse and complement input sequence in place
  reverseChar(seq, strlen(seq));
  Complement(seq);
}

void Complement_k(kstring_t* seq) {
  // Complement input sequence in place with kstring_t structure
  char *s = seq->s;
  for (; *s; ++s) {
    *s = nt_complement.c[(unsigned char)*s];
  }
}

void ReversComplement_k(kstring_t* seq) {
  // Reverse and complement input sequence in place with kstring_t structure
  reverseChar(seq->s, seq->l);
  Complement_k(seq);
}

void CreateSeqQualKString(bam1_t *aln, kstring_t *Sequence, kstring_t *Quality, int offset){
  /*
  CreateSeqQualKString - Extracts sequence and quality strings from a BAM alignment and stores them in kstring_t structures.

  @param aln: A pointer to a BAM alignment structure (`bam1_t`) containing sequence and quality data.
  @param Sequence: A pointer to a kstring_t structure where the extracted sequence string will be stored.
  @param Quality: A pointer to a kstring_t structure where the extracted quality string will be stored.
  @param offset: An integer value to adjust the quality scores by adding the offset to each quality score,  33 only for fastq it should be 0 for bam.
  */

  //sequence length
  int len = aln->core.l_qseq;

  // Allocate memory for sequence and quality string +1 for null terminator
  Sequence->s = (char *) realloc(Sequence->s, len + 1); 
  Sequence->l = len;
  Sequence->m = len + 1;

  Quality->s = (char *) realloc(Quality->s, len + 1); 
  Quality->l = len;
  Quality->m = len + 1;

  // Extract raw sequence and quality data from the BAM alignment
  uint8_t *seq_data = bam_get_seq(aln);
  uint8_t *qual_data = bam_get_qual(aln);

  // Convert sequence and quality data to their respective string representations
  for (int i = 0; i < len; i++) {
    Sequence->s[i] = seq_nt16_str[bam_seqi(seq_data, i)]; // convert nucleotide id to IUPAC id
    Quality->s[i] = qual_data[i]+offset;
  }
  
  Sequence->s[len] = '\0'; // null-terminate the string
  Quality->s[len] = '\0';
}

BedEntry* readBedFile(const char* filename, int* entryCount){
  /*
  readBedFile - Reads a BED file and stores each entry in an dynamically allocated array of BedEntry structures containing the BED entries with chromosome, start, and end fields populated. 
  The other fields (variants, overlappositions, variantCount, ploidy) are uninitialized when reading in the BED file and populated later one

  @param filename: The name of the BED file to be read.
  @param entryCount: A pointer to an integer where the function will store the number of entries read from the file.

  */

  // open bed file (plain or gzip/bgzip compressed)
  gzFile file = gzopen(filename, "r");
  if (!file)
    die("Could not open the bed file '%s'",filename);

  // Initilize the capacity for the BED entries array
  int region_capacity = INITIAL_BED_CAPACITY;
  BedEntry* bedentries = (BedEntry*) malloc(region_capacity * sizeof(BedEntry));
  if (!bedentries) {
    // Check if memory allocation was successful
    fprintf(stderr,"Error allocating memory");
    gzclose(file);
    return NULL;
  }

  char line[1024]; // Buffer to store each line from the BED file
  int tmpcount = 0; // Counter to track the number of BED entries read
  int lineno = 0;
  
  // Read Bed entries from the file
  while (gzgets(file, line, sizeof(line))) {
    lineno++;
    line[strcspn(line,"\r\n")] = '\0';
    if (line[0] == '\0' || line[0] == '#')
      continue;

    // dynamically reallocate the entry capacity
    if (tmpcount >= region_capacity) {
      region_capacity *= 2; // Double the capacity
      BedEntry* temp = (BedEntry*) realloc(bedentries, region_capacity * sizeof(BedEntry));
      if (!temp) {
        fprintf(stderr, "Error reallocating memory for bedentries");
        free(bedentries);
        gzclose(file);
        return NULL;
      }
      bedentries = temp; //update pointer to the new allocated memory for the entry
    }

    // Parse the line: chromosome, start and end, 0-based and half-open
    BedEntry *e = &bedentries[tmpcount];
    char fmt[32];
    snprintf(fmt,sizeof(fmt),"%%%ds %%d %%d",MAX_CHROM_NAME_LEN-1);
    int fields = sscanf(line, fmt, e->chromosome, &e->start, &e->end);
    if (fields != 3){
      // A BED interval takes precedence even on a contig named track or browser.
      if(fields >= 1 && (!strcmp(e->chromosome,"track") || !strcmp(e->chromosome,"browser")))
        continue;
      die("Line %d of the bed file '%s' is not <chromosome> <start> <end>: '%.60s'",lineno,filename,line);
    }
    if (e->start < 0 || e->end <= e->start)
      die("Line %d of the bed file '%s' has start %d and end %d; the start must be 0 or more and below the end",lineno,filename,e->start,e->end);
    
    // Initialize unparsed fields to default values (consider if this is necessary)
    bedentries[tmpcount].variants = NULL;
    bedentries[tmpcount].overlappositions = NULL;
    bedentries[tmpcount].variantCount = 0;
    bedentries[tmpcount].ploidy = 0;
    
    tmpcount++;
  }

  *entryCount = tmpcount;
  gzclose(file);
  return bedentries;
}

int compareBedEntries(const void* a, const void* b) {
  /*
  compareBedEntries - Function used by qsort to compare two BedEntry structures.

  @param a: Pointer to the first BedEntry structure.
  @param b: Pointer to the second BedEntry structure.
  */

  BedEntry* entryA = (BedEntry*)a;
  BedEntry* entryB = (BedEntry*)b;

  int chromCompare = strcmp(entryA->chromosome, entryB->chromosome);
  if (chromCompare == 0) {
    return (entryA->start - entryB->start);
  }
  else {
    return chromCompare;
  }
}

void sortBedEntries(BedEntry* entries, int entryCount) {
  /*
  sortBedEntries - Sorts (in place) an array of BedEntry structures based on chromosome names and start positions.

  @param entries: A pointer to an array of BedEntry structures to be sorted.
  @param entryCount: The number of entries in the array.
  */
  qsort(entries, entryCount, sizeof(BedEntry), compareBedEntries);
}

BedEntry* mergeOverlappingRegions(BedEntry* entries, int entryCount, int* mergedCount){
  /*
  mergeOverlappingRegions - Merges overlapping BED regions in a sorted array of BedEntry structures.

  @param entries: A pointer to an array of BedEntry structures, assumed to be sorted by chromosome and start position.
  @param entryCount: The number of entries in the array.
  @param mergedCount: A pointer to an integer where the function will store the number of merged entries.
  */
  
  //check empty input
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

  int j = 0;
  mergedEntries[j] = entries[0];

  // Iterate through the entries and merge overlapping regions
  for (int i = 1; i < entryCount; i++) {
    // Check for overlap: same chromosome and overlapping regions
    if (strcmp(mergedEntries[j].chromosome, entries[i].chromosome) == 0 && mergedEntries[j].end >= entries[i].start) {
      // Merge overlapping regions by extending the end position if necessary
      if (entries[i].end > mergedEntries[j].end) {
        mergedEntries[j].end = entries[i].end;
      }
    }
    else {
      // No overlap, move to the next entry in the merged array
      j++;
      mergedEntries[j] = entries[i];
    }
  }

  *mergedCount = j + 1;
  return mergedEntries;
}

BedEntry* checkbedentriesfasta(fasta_sampler *fs,BedEntry* entries,int entryCount,int* ReferenceCount) {
  /*
  checkbedentriesfasta - dynamically allocated array of BedEntry structures that match sequences in the reference FASTA.

  @param fs: A pointer to the fasta_sampler structure, which contains the reference genome information (-i)
  @param entries: A pointer to an array of BedEntry structures representing the BED file entries.
  @param entryCount: The number of BED entries to be checked.
  @param ReferenceCount: A pointer to integer that will be updated with the count of BED entries found in the reference genome.
  */
  
  //If no BED entries
  if (entryCount == 0) {
    *ReferenceCount = 0;
    return NULL;
  }
    
  
  /*for(int i=0;i<n_seqs;i++){
    const char *chrname = faidx_iseq(fs->fai,i);
    fprintf(stderr,"nref val %d \t and name %s\n",i,chrname);
  }*/


  // Allocate memory to store the BED entries that are present in the reference genome
  BedEntry* ReferenceEntries = (BedEntry*) malloc(entryCount * sizeof(BedEntry));

  if (!ReferenceEntries) {
    fprintf(stderr, "Error allocating memory for ReferenceEntries");
    *ReferenceCount = 0;
    return NULL;
  }

  int n_seqs = faidx_nseq(fs->fai);
  int reference_int = 0;

  // Iterate over each sequence in the reference FASTA index
  for(int i=0;i<n_seqs;i++){
    const char *chrname = faidx_iseq(fs->fai,i); //chromosome name

    //fprintf(stderr,"nref val %d \t and name %s\n",i,chrname);

    // Iterate through all BED entries to identify potential matches with reference genome
    for (int j = 0; j < entryCount; j++) {
      if (strcmp(chrname, entries[j].chromosome) == 0) {
        //fprintf(stderr,"ref seq %d \t entry val %d \n",i,j);
        //fprintf(stderr,"Bed entry %s \t and name %s \t %d \t %d\n",entries[j].chromosome,chrname,entries[j].start,entries[j].end);

        //Copy matching bed entries to new BedEntry struct - ReferenceEntries
        strcpy(ReferenceEntries[reference_int].chromosome,entries[j].chromosome);
        ReferenceEntries[reference_int].start = entries[j].start;
        ReferenceEntries[reference_int].end = entries[j].end;
        reference_int++; 
      }
    }
  }

  // reference chromosomes without regions are simply not simulated from; only regions on
  // chromosomes that are not in the reference are worth a warning, once per chromosome
  for (int j = 0; j < entryCount; j++) {
    if (faidx_has_seq(fs->fai,entries[j].chromosome))
      continue;
    int seen = 0;
    for (int k = 0; k < j && !seen; k++)
      seen = strcmp(entries[k].chromosome,entries[j].chromosome) == 0;
    if (!seen)
      fprintf(stderr,"\t-> Chromosome %s from the bed file is not in the reference (-i), its regions are skipped\n",entries[j].chromosome);
  }

   // Set the count of valid BED entries found in the reference genome
  *ReferenceCount = reference_int;

  return ReferenceEntries;
}

BedEntry* maskbedentriesfasta(fasta_sampler *fs,BedEntry* entries,int entryCount,int* ReferenceCount) {
  /*
  maskbedentriesfasta - A dynamically allocated array of BedEntry structures representing regions in the reference genome not covered by BED entries.

  @param fs: A pointer to the fasta_sampler structure, which contains the reference genome information (-i)
  @param entries: An array of BedEntry structures representing regions in the BED file.
  @param entryCount: The number of BED entries.
  @param ReferenceCount: A pointer to an integer updated with the count of masked regions found.
  */

  // no bed entries
  if (entryCount == 0) {
    *ReferenceCount = 0;
    return NULL;
  }
  
  // Initial capacity for the array of masked regions
  int region_capacity = INITIAL_BED_CAPACITY;

  int n_seqs = faidx_nseq(fs->fai);
  int reference_int = 0;

  // Allocate memory for masked regions
  BedEntry* ReferenceEntries = (BedEntry*) malloc(region_capacity * sizeof(BedEntry)); //think about how many i actually need for allocation
  if (!ReferenceEntries) {
    fprintf(stderr, "Error allocating memory for ReferenceEntries\n");
    *ReferenceCount = 0;
    return NULL;
  }

  // Iterate over each sequence in the reference FASTA index
  for(int i=0;i<n_seqs;i++){
    const char *chrname = faidx_iseq(fs->fai,i); // Get chromosome name
    size_t seq_len = faidx_seq_len(fs->fai, chrname); // Get length of the sequence

    // initialize potentially masekd region
    int tmp_start = 1;
    int chr_not_present = 0;
    int capture_present_chr_end = 0;

    // Iterate through each BED entry to find regions within the current reference sequence
    for (int j = 0; j < entryCount; j++){
      //fprintf(stderr,"reference %d \t entrycount %d\n",i,j);

      // Check for matches
      if((strcmp(chrname, entries[j].chromosome) == 0)){
        capture_present_chr_end = 1;
        chr_not_present = 1;

        // Check if there is an uncovered region before the current BED entry
        // (BED is 0-based half-open, pieces are 1-based inclusive: the piece before ends at BED start,
        // the piece after starts at BED end+1)
        // A BED entry starting past the end of the chromosome leaves the rest of it: the piece ends at
        // the end of the chromosome (it used to end at the BED start, past the sequence)
        if(entries[j].start >= tmp_start && (size_t) tmp_start <= seq_len){
          //fprintf(stderr,"Bed entry %s \t and name %s \t %d \t %d\n",entries[j].chromosome,chrname,tmp_start,entries[j].start);

          //ensure enough capacity to create regions from which not to sample
          if (reference_int >= region_capacity) {
            region_capacity *= 2;
            BedEntry* temp =  (BedEntry*) realloc(ReferenceEntries, region_capacity * sizeof(BedEntry));
            if (!temp) {
              fprintf(stderr, "Error reallocating memory for ReferenceEntries\n");
              free(ReferenceEntries);
              *ReferenceCount = 0;
              return NULL;
            }
            ReferenceEntries = temp;
          }

          // Store the coordinates of uncovered region
          strcpy(ReferenceEntries[reference_int].chromosome,entries[j].chromosome);
          ReferenceEntries[reference_int].start = tmp_start;
          ReferenceEntries[reference_int].end = (size_t) entries[j].start < seq_len ? entries[j].start : (int) seq_len;
          reference_int++;
        }
        if(entries[j].end + 1 > tmp_start)
          tmp_start = entries[j].end + 1;
      }
    }

    // Capture the end of the chromosome if no further entries cover it
    if ((capture_present_chr_end || !chr_not_present) && (size_t) tmp_start <= seq_len) {
      //fprintf(stderr,"%s\t%d\t%d\n",chrname,tmp_start, seq_len);
      if (reference_int >= region_capacity) {
        region_capacity *= 2;
        BedEntry* temp =  (BedEntry*)realloc(ReferenceEntries, region_capacity * sizeof(BedEntry));
        if (!temp) {
          fprintf(stderr, "Error reallocating memory for ReferenceEntries\n");
          free(ReferenceEntries);
          *ReferenceCount = 0;
          return NULL;
        }
        ReferenceEntries = temp;
      }

      // Store the uncovered region at the end of the chromosome
      strcpy(ReferenceEntries[reference_int].chromosome,chrname);
      ReferenceEntries[reference_int].start = tmp_start;
      ReferenceEntries[reference_int].end = seq_len;
      
      reference_int++;
    }

  }
  
  *ReferenceCount = reference_int;

  return ReferenceEntries;
}

void write_bgzf_or_die(BGZF *fp, const char *data, size_t length){
  /*
  write_bgzf_or_die - Writes a buffer with bgzf_write and exits with an error message if the write fails.

  @param fp: Output BGZF handle.
  @param data: Bytes to write.
  @param length: Number of bytes to write (0 is allowed and writes nothing).
  */
  if(bgzf_write(fp,data,length) < 0){
    fprintf(stderr,"\t-> Error writing output file\n");
    exit(failure_status());
  }
}

void write_sam_or_die(samFile *fp, const sam_hdr_t *hdr, const bam1_t *rec){
  /*
  write_sam_or_die - Writes one alignment record with sam_write1 and exits with an error message if the write fails.

  @param fp: Output SAM/BAM/CRAM handle.
  @param hdr: Header of the output file.
  @param rec: Alignment record to write.
  */
  if(sam_write1(fp,hdr,rec) < 0){
    fprintf(stderr,"\t-> Error writing alignment output file\n");
    exit(failure_status());
  }
}

// parse exactly four comma separated numbers, e.g. 0.024,0.36,0.68,0.0097 for -m;
// anything else (too few or too many numbers, or text) is an error
void parse_four_numbers(const char *opt,const char *what,const char *str,float out[4]){
  char *copy = strdup(str);
  int n = 0;
  int ok = 1;
  for(char *tok = strtok(copy,"\", \t"); tok != NULL; tok = strtok(NULL,"\", \t")){
    char *end;
    double v = strtod(tok,&end);
    if(end == tok || *end != '\0' || n == 4){ ok = 0; break; }
    out[n++] = v;
  }
  free(copy);
  if(!ok || n != 4)
    die("%s expects four numbers <%s>, got: %s",opt,what,str);
}

void check_briggs_params(const float p[4]){
  /*
    check_briggs_params - rejects -m parameters outside their range. nv, Delta_s and Delta_d are
    probabilities in [0,1]. Lambda is the parameter of the geometric distribution of the overhang
    lengths, in (0,1]: above 1 the overhang lengths are undefined (log of a negative number), so
    there were silently no single-stranded overhangs.
  */
  const char *names[4] = {"nv","Lambda","Delta_s","Delta_d"};
  for(int i=0;i<4;i++){
    int ok = i==1 ? (p[i] > 0 && p[i] <= 1) : (p[i] >= 0 && p[i] <= 1);
    if(!ok)
      die("-m/--model %s must be %s, got %g (the order is <model>,nv,Lambda,Delta_s,Delta_d)",names[i],i==1 ? "above 0 and at most 1" : "between 0 and 1",p[i]);
  }
}

void check_indel_params(const float p[4]){
  /*
    check_indel_params - rejects -indel parameters outside their range. InsProb and DelProb are
    probabilities per base, and InsParam and DelParam the parameters of the geometric distributions of
    the lengths, all in [0,1] (InsParam and DelParam 0 and 1 both give length 1).
  */
  const char *names[4] = {"InsProb","DelProb","InsParam","DelParam"};
  for(int i=0;i<4;i++){
    if(!(p[i] >= 0 && p[i] <= 1))
      die("-indel %s must be between 0 and 1, got %g (the order is InsProb,DelProb,InsParam,DelParam)",names[i],p[i]);
  }
}

static bool same_inode(const char *a,const char *b){
  struct stat x, y;
  return stat(a,&x)==0 && stat(b,&y)==0 && x.st_dev==y.st_dev && x.st_ino==y.st_ino;
}

// New files have no inode yet. Compare the directory and basename too, so that
// e.g. out/x and out/./x (or a symlink to the directory) cannot be opened twice.
static bool same_file(const std::string &a,const std::string &b){
  if(a==b || same_inode(a.c_str(),b.c_str()))
    return true;
  size_t i = a.find_last_of('/') + 1, j = b.find_last_of('/') + 1;
  return a.substr(i)==b.substr(j) &&
         same_inode(i ? a.substr(0,i).c_str() : ".",j ? b.substr(0,j).c_str() : ".");
}

void check_file_paths(const std::vector<const char*> &inputs,const std::vector<std::string> &outputs){
  for(size_t i=0;i<outputs.size();i++){
    const std::string &out = outputs[i];
    if(out.empty())
      continue;
    struct stat st;
    if(lstat(out.c_str(),&st)==0 && S_ISLNK(st.st_mode) && stat(out.c_str(),&st)!=0)
      die("Cannot resolve output symlink '%s'",out.c_str());
    for(const char *in : inputs)
      if(in && same_file(out,in))
        die("The output file '%s' is the input file '%s': choose another prefix",out.c_str(),in);
    for(size_t j=0;j<i;j++)
      if(!outputs[j].empty() && same_file(out,outputs[j]))
        die("Two outputs refer to the same file: '%s' and '%s'",outputs[j].c_str(),out.c_str());
  }
}

void file_name(char *out,size_t size,const char *prefix,const char *suffix){
  int n = snprintf(out,size,"%s%s",prefix,suffix);
  if(n < 0 || (size_t)n >= size)
    die("The output file name starting with %.40s... is too long (%zu characters, at most %zu)",prefix,strlen(prefix)+strlen(suffix),size-1);
}

void die(const char *fmt,...){
  va_list ap;
  va_start(ap,fmt);
  fprintf(stderr,"\nError: ");
  vfprintf(stderr,fmt,ap);
  fprintf(stderr,"\nsee helppage (-h)\n");
  va_end(ap);
  exit(failure_status());
}

void warn(const char *fmt,...){
  va_list ap;
  va_start(ap,fmt);
  fprintf(stderr,"\nWarning: ");
  vfprintf(stderr,fmt,ap);
  fprintf(stderr,"\n");
  va_end(ap);
}
