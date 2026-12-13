#include "briggs_roche.h"
#include "mrand.h"
#include "fasta_sampler.h"
#include "mismatch_profile.h"
#include "add_indels.h"
#include <vector>
#include "amplicon_cli.h"
#include "amplicon.h"
#include "NGSNGS_misc.h"
#include "version.h"
#include "sample_qscores.h"

#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <cassert>
#include <cstdint>
#include <cmath>
#include <string>
#include <unordered_map>
#include <unistd.h>
#include <htslib/hfile.h>
#include <iostream>

#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <htslib/kseq.h>

#define LENS 4096

pthread_mutex_t amplicon_write_mutex = PTHREAD_MUTEX_INITIALIZER;

KSEQ_INIT(BGZF*, bgzf_read);

// The threads share one reader of the input file: each takes the next read under this lock, so every read
// is read once (each thread used to read the shared file with a reader of its own, and reads were lost).
// The reads are numbered in the order of the file, and the random numbers of a read come from a generator
// seeded with the seed and that number: a seed gives the same reads for any number of threads (-t), only
// the order of the output differs.
static pthread_mutex_t amplicon_read_mutex = PTHREAD_MUTEX_INITIALIZER;

// -indel on paired sam/bam input: the indels can move a read (POS) and change the reference it covers
// (CIGAR), but the mate fields of its mate (PNEXT, TLEN, MC) were left as in the input. The reads are
// changed one by one (a mate may be in another thread), so each primary paired read is kept here, and
// fix_mate_fields sets the mate fields from it once all reads are written
struct amplicon_mate_t{ int32_t tid; hts_pos_t pos, template_pos; int reverse, unmapped; std::string cigar; };
static std::unordered_map<std::string,amplicon_mate_t> amplicon_mates;
static pthread_mutex_t amplicon_mates_mutex = PTHREAD_MUTEX_INITIALIZER;
static int amplicon_fix_mates = 0;

static std::string amplicon_mate_key(const bam1_t *b,int mate){
  // the read (mate 0) or its mate (mate 1): the name and which read of the pair it is
  int read1 = (b->core.flag & BAM_FREAD1) != 0;
  return std::string(bam_get_qname(b)) + ((read1 != mate) ? "/1" : "/2");
}

static void amplicon_keep_mate(const bam1_t *b,hts_pos_t template_pos){
  if(!(b->core.flag & BAM_FPAIRED) || (b->core.flag & (BAM_FSECONDARY|BAM_FSUPPLEMENTARY)))
    return;
  amplicon_mate_t m;
  m.tid = b->core.tid;
  m.pos = b->core.pos;
  m.template_pos = template_pos;
  m.reverse = (b->core.flag & BAM_FREVERSE) != 0;
  m.unmapped = (b->core.flag & BAM_FUNMAP) != 0;
  kstring_t c = {0,0,NULL};
  for(uint32_t i=0;i<b->core.n_cigar;i++)
    ksprintf(&c,"%u%c",bam_cigar_oplen(bam_get_cigar(b)[i]),bam_cigar_opchr(bam_get_cigar(b)[i]));
  m.cigar = c.s ? c.s : "";
  free(c.s);
  pthread_mutex_lock(&amplicon_mates_mutex);
  amplicon_mates[amplicon_mate_key(b,0)] = m;
  pthread_mutex_unlock(&amplicon_mates_mutex);
}

// Keep the temporary file open across both passes. Unlink it immediately
// so errors and interrupts cannot leave a named file behind.
static samFile *mate_stream(int fd,const char *name,const char *mode){
  hFILE *stream = hdopen(fd,mode[0]=='w' ? "wS" : "r");
  samFile *fp = stream ? hts_hopen(stream,name,mode) : NULL;
  if(!fp)
    die("Could not open temporary mate data for %s",name);
  return fp;
}

/*
  fix_mate_fields - copies temporary records to out_name with the mate fields of every paired read set from its
  mate as amplicon wrote it: RNEXT, PNEXT, the mate strand and unmapped flags, MC, and TLEN (from the
  leftmost to the rightmost aligned base of the pair, positive for the leftmost read, 0 unless both
  are mapped to the same sequence). An unmapped read placed with its mapped mate moves with it.
*/
static void fix_mate_fields(int fd,const char *out_name,const char *mode,const std::vector<hts_pos_t> &circular_lengths){
  if(lseek(fd,0,SEEK_SET)<0)
    die("Could not rewind temporary mate data for %s",out_name);
  samFile *in = mate_stream(fd,out_name,"r");
  sam_hdr_t *hdr = sam_hdr_read(in);
  samFile *out = sam_open(out_name,mode);
  if(hdr == NULL || out == NULL || sam_hdr_write(out,hdr) < 0)
    die("Could not write the header of %s",out_name);
  bam1_t *b = bam_init1();
  int ret;
  while((ret = sam_read1(in,hdr,b)) >= 0){
    if(b->core.flag & BAM_FPAIRED){
      auto it = amplicon_mates.find(amplicon_mate_key(b,1));
      if(it != amplicon_mates.end()){
        const amplicon_mate_t &m = it->second;
        int unmapped = (b->core.flag & BAM_FUNMAP) != 0;
        if(unmapped && !m.unmapped){
          b->core.tid = m.tid;
          b->core.pos = m.pos;
        }
        b->core.mtid = m.tid;
        b->core.mpos = m.pos;
        if(m.unmapped && !unmapped){ // an unmapped mate is placed with this read
          b->core.mtid = b->core.tid;
          b->core.mpos = b->core.pos;
        }
        b->core.flag = (b->core.flag & ~(BAM_FMREVERSE|BAM_FMUNMAP)) | (m.reverse ? BAM_FMREVERSE : 0) | (m.unmapped ? BAM_FMUNMAP : 0);
        hts_pos_t input_tlen = b->core.isize;
        b->core.isize = 0;
        if(!unmapped && !m.unmapped && b->core.tid == m.tid){
          uint32_t *mc = NULL; size_t mc_m = 0;
          ssize_t n_mc = sam_parse_cigar(m.cigar.c_str(),NULL,&mc,&mc_m);
          hts_pos_t mend = m.template_pos + (n_mc > 0 ? bam_cigar2rlen(n_mc,mc) : 1);
          free(mc);
          // POS and PNEXT are wrapped, but both ends of the template must be
          // measured on the same continuous interval, even for long inserts.
          bool circular = circular_lengths[b->core.tid] > 0;
          hts_pos_t start = circular ? amplicon_mates.at(amplicon_mate_key(b,0)).template_pos : b->core.pos;
          hts_pos_t end = start + (bam_endpos(b)-b->core.pos);
          hts_pos_t left = std::min(start,m.template_pos), right = std::max(end,mend);
          bool first = circular && input_tlen != 0 ? input_tlen > 0 : (b->core.flag & BAM_FREAD1);
          bool leftmost = start < m.template_pos || (start == m.template_pos && first);
          b->core.isize = leftmost ? right-left : -(right-left);
        }
        uint8_t *tag = bam_aux_get(b,"MC");
        if(tag != NULL) bam_aux_del(b,tag);
        if(!m.unmapped && !m.cigar.empty() && bam_aux_append(b,"MC",'Z',(int)m.cigar.size()+1,(const uint8_t*)m.cigar.c_str()) < 0)
          die("Could not add the tag MC to read %s",bam_get_qname(b));
      }
    }
    write_sam_or_die(out,hdr,b);
  }
  if(ret < -1)
    die("Could not read temporary mate data for %s",out_name);
  bam_destroy1(b);
  sam_hdr_destroy(hdr);
  sam_close(in);
  if(sam_close(out) < 0)
    die("Could not finish writing the output file: the disk may be full, or a file size limit reached");
}
static kseq_t *amplicon_kseq = NULL; // fasta and fastq input
static size_t amplicon_next_read = 0;
// sam/bam input: the secondary and supplementary records, and those without a sequence for fasta and
// fastq output, are left out (counted under amplicon_write_mutex)
static size_t amplicon_skipped_secondary = 0;
static size_t amplicon_skipped_noseq = 0;

// the CIGAR with = and X as M: they say which bases match the reference, which a changed read no longer
// shows (NM and MD go for the same reason)
static void cigar_eq_to_match(const uint32_t *cigar,size_t n,std::vector<uint32_t> &out){
  out.clear();
  for(size_t i=0;i<n;i++){
    uint32_t op = bam_cigar_op(cigar[i]), len = bam_cigar_oplen(cigar[i]);
    if(op == BAM_CEQUAL || op == BAM_CDIFF)
      op = BAM_CMATCH;
    if(!out.empty() && bam_cigar_op(out.back()) == op)
      out.back() = bam_cigar_gen(bam_cigar_oplen(out.back())+len,op);
    else
      out.push_back(bam_cigar_gen(len,op));
  }
}

static int64_t amplicon_read_seed(int64_t seed,size_t readno){
  // splitmix64 of the seed and the number of the read, made a positive 31-bit number for every generator
  uint64_t z = (uint64_t) seed * 0x9e3779b97f4a7c15ULL + (uint64_t) readno * 0xbf58476d1ce4e5b9ULL + 0x94d049bb133111ebULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  z = z ^ (z >> 31);
  return (int64_t) (z >> 33);
}

static void amplicon_progress(size_t readno,size_t moduloread){
  if (moduloread > 0 && (readno+1) % moduloread == 0)
    fprintf(stderr,"\t-> Processed %zu reads\n",readno+1);
}


void* AmpliconThreadInitialize(ampliconformat_e OutFormat,const char* Amplicon_in_fp,
  int filetype,const char* Amplicon_out_fp,
  const char* Subprofile,int threads,
  char *Briggs,int BriggsIllumina,char *Indel,
  int64_t seed,int rng_type,const char *command,
  int fixqual,int DoSeqErr,const char* QualProfile,int DoSeqErrDist,
  size_t moduloread,size_t totalLines,size_t linesPerThread) {
  
  /*
  AmpliconThreadInitialize - Initializes the amplicon processing of empirical data based on input and output formats, quality profiles, and other alteration models.

  @param OutFormat: An enumeration value specifying the output format for the amplicon data. Possible values include:
      - faT: FASTA format.
      - fagzT: Compressed FASTA format (GZIP).
      - fqT: FASTQ format.
      - fqgzT: Compressed FASTQ format (GZIP).
      - samT: SAM format.
      - bamT: BAM format.
  @param Amplicon_in_fp: A constant character pointer to the input file path containing amplicon sequences or alignments.
  @param filetype: An integer indicating the type of input file. Values include:
      - 0: FASTA file. 
      - 1: FASTQ file.
      - 2: SAM/BAM file.
  @param Amplicon_out_fp: A constant character pointer to the output file path where processed amplicon sequences or alignments will be written.
  @param Subprofile: A constant character pointer to a file or profile name used for mismatch error rates.
  @param threads: The number of threads (-t); they share one reader of the input file, see amplicon_read_mutex.
  @param Briggs: A character pointer used to specify Briggs-related parameters.
  @param Indel: A character pointer specifying the indel (insertion/deletion) parameters or profile.
  @param seed: The seed of -s times 1000, used to seed the random number generator for reproducibility.
  @param rng_type: An integer indicating the type of random number generator to use.
  @param command: The command line, with -s and -rng, for the @PG line of sam/bam output.
  @param fixqual: An integer indicating whether quality scores should be fixed (non-variable).
  @param DoSeqErr: An integer flag to enable or disable sequencing error simulation.
  @param QualProfile: A constant character pointer to the file or profile containing quality scores or profiles.
  @param DoSeqErrDist: An integer indicating whether to use a quality distribution for sequencing errors.
  @param moduloread: A size_t value representing the number of reads to be processed in modulo operations.
  @param totalLines: A size_t value specifying the total number of lines or sequences to process.
  @param linesPerThread: A size_t value specifying the number of lines or sequences each thread should process.
*/

  // initialize file type for output file with prefix and suffix
  const char* suffix = NULL;
  const char* mode = NULL;

  switch(OutFormat){
    case faT:
      mode = "wu";
      suffix = ".fa";
      break;
    case fagzT:
      mode = "wb";
      suffix = ".fa.gz";
      break;
    case fqT:
      mode = "wu";
      suffix = ".fq";
      break;
    case fqgzT:
      mode = "w";
      suffix = ".fq.gz";
      break;
    case samT:
      mode = "ws";
      suffix = ".sam";
      break;
    case bamT:
      mode = "wb";
      suffix = ".bam";
      break;
    default:
      die("Unknown output format for amplicon");
  }
  std::string fileout = std::string(Amplicon_out_fp) + suffix;
  // -indel on sam/bam input to sam/bam: the reads are first written to a temporary file, and then
  // copied to the output with the mate fields set (fix_mate_fields)
  amplicon_fix_mates = Indel != NULL && filetype >= 2 && (OutFormat == samT || OutFormat == bamT);
  amplicon_mates.clear();
  int mate_fd = -1;
  check_file_paths({Amplicon_in_fp,Subprofile,QualProfile},{fileout});
  const char* filename_out = fileout.c_str();

  // the quality profile (-q), for fasta input only: fastq and sam/bam input have qualities
  quality_profile_t *QualProfileLoaded = NULL;

  
  // the substitution profile (-mf)
  mismatch_profile_t *mismatch = Subprofile != NULL ? mismatch_profile_load(Subprofile) : NULL;

  // define input and output file, depending on parameters
  BGZF* amplicon_in = NULL;
  BGZF* amplicon_out = NULL;
  samFile *amplicon_in_sam = NULL;
  samFile *amplicon_out_sam = NULL;
  bam_hdr_t *hdr = NULL;
  
  if(filetype<2){
    // input fa or fastq
    amplicon_in = bgzf_open(Amplicon_in_fp, "r");  

    if(filetype < 1){//sample quality scores for fa input
      if(DoSeqErrDist > 0){
        QualProfileLoaded = quality_profile_load(QualProfile,33);
      }
    }
  }
  else{
    //input sequence alignment/map format
    amplicon_in_sam = hts_open(Amplicon_in_fp, "r");

    // Read the header
    hdr = sam_hdr_read(amplicon_in_sam);
    //bam_header_t *sam_header_read(
    if (hdr == NULL) {
      fprintf(stderr, "Error reading header from %s\n", Amplicon_in_fp);
      sam_close(amplicon_in_sam);
      exit(1);
    }
  }

  if(amplicon_in == NULL && amplicon_in_sam == NULL){
    fprintf(stderr, "Error reading header from %s\n", Amplicon_in_fp);
    exit(1);
  }

  if(OutFormat == samT || OutFormat == bamT){
    if(amplicon_fix_mates){
      std::string tmp = fileout + ".tmp.XXXXXX";
      mate_fd = mkstemp(&tmp[0]);
      if(mate_fd<0 || unlink(tmp.c_str())!=0)
        die("Could not create private temporary file for %s",filename_out);
      amplicon_out_sam = mate_stream(mate_fd,filename_out,mode);
    }else
      amplicon_out_sam = sam_open(filename_out,mode);
    if(amplicon_out_sam == NULL)
      die("Could not open the output file %s",filename_out);

    // fasta and fastq input have no reference: the reads are written unmapped, under a header of only
    // @HD and @PG (this used to fail with "Error writing header")
    if(hdr == NULL){
      hdr = sam_hdr_init();
      if(hdr == NULL || sam_hdr_add_line(hdr,"HD","VN","1.6","SO","unsorted",NULL) < 0)
        die("Could not make the header of %s",filename_out);
    }

    //the header of the input with a @PG line for this run, which has the seed and the generator
    // the order of the output is that of the input only with one thread and without -indel (which moves
    // the reads): else a sorted input gives unsorted output, and SO says so (samtools index used to fail)
    if (hdr != NULL && (threads > 1 || Indel != NULL)){
      kstring_t so = {0,0,NULL};
      if(sam_hdr_find_tag_hd(hdr,"SO",&so) == 0 && strcmp(so.s,"unsorted") != 0 && sam_hdr_update_hd(hdr,"SO","unsorted") < 0)
        die("Could not set SO:unsorted in the header of %s",filename_out);
      free(so.s);
    }
    if (hdr != NULL && sam_hdr_add_pg(hdr,"NGSNGS","VN",NGSNGS_VERSION,"CL",command,NULL) < 0) {
      fprintf(stderr, "Error adding the @PG line to the header of %s\n", filename_out);
      exit(1);
    }
    //Write header information to sam output file
    if (sam_hdr_write(amplicon_out_sam, hdr) < 0)
      die("Could not write the header of %s",filename_out);
  }
  else{
    // if not sam/bam
    amplicon_out = bgzf_open(filename_out, mode);
    if (amplicon_out == NULL) {
      fprintf(stderr, "Error opening output file.\n");
      exit(1);
    }
  }

  // Read the topology once before the workers share the header.
  std::vector<hts_pos_t> circular_lengths;
  if(amplicon_fix_mates){
    circular_lengths.resize(sam_hdr_nref(hdr),0);
    kstring_t tp = {0,0,NULL};
    for(int tid=0;tid<sam_hdr_nref(hdr);tid++)
      if(sam_hdr_find_tag_pos(hdr,"SQ",tid,"TP",&tp) == 0 && !strcmp(tp.s,"circular"))
        circular_lengths[tid] = sam_hdr_tid2len(hdr,tid);
    free(tp.s);
  }
  amplicon_next_read = 0;
  if(filetype<2)
    amplicon_kseq = kseq_init(amplicon_in);

  // Create an array to hold thread IDs dynamically
  pthread_t* mythreads = new pthread_t[threads];

  // Create an array to hold thread arguments dynamically
  struct_for_amplicon_threads* amp_thread_struct = new struct_for_amplicon_threads[threads];

  // Create threads dynamically
  for (int i = 0; i < threads; ++i) {
    amp_thread_struct[i].OutFormat = OutFormat;
    amp_thread_struct[i].filetype = filetype;
    amp_thread_struct[i].moduloread = moduloread;
    amp_thread_struct[i].totalLines = totalLines;
    amp_thread_struct[i].linesPerThread = linesPerThread;

    // input and output files
    amp_thread_struct[i].amplicon_in_fp = amplicon_in;
    amp_thread_struct[i].amplicon_out_fp = amplicon_out;

    amp_thread_struct[i].amplicon_in_sam = amplicon_in_sam;
    amp_thread_struct[i].amplicon_out_sam = amplicon_out_sam;
    amp_thread_struct[i].hdr = hdr;
    amp_thread_struct[i].circular_lengths = circular_lengths.data();

    amp_thread_struct[i].threadid = i;
    amp_thread_struct[i].Seed = seed; 
    amp_thread_struct[i].rng_type = rng_type;
   
    // PMD for amplicon mode
    amp_thread_struct[i].Briggs = Briggs;
    amp_thread_struct[i].BriggsIllumina = BriggsIllumina;
    amp_thread_struct[i].EndDamage = end_damage_t();
    
    // Quality scores
    amp_thread_struct[i].fixqual = fixqual;
    amp_thread_struct[i].DoSeqErr = DoSeqErr;
    amp_thread_struct[i].DoSeqErrDist = DoSeqErrDist;
    amp_thread_struct[i].QualProfile = QualProfileLoaded;
      
    // 3) misincorporation matrix
    amp_thread_struct[i].mismatch = mismatch;

    // Random indels
    amp_thread_struct[i].Indel = Indel;

    // Create each thread
     
    if(filetype<2){
      pthread_create(&mythreads[i], NULL, ProcessFAFQ, &amp_thread_struct[i]);
    }
    else{
      pthread_create(&mythreads[i], NULL, ProcessBAM, &amp_thread_struct[i]);
    }
    
  }
  
  // Wait for all threads to finish
  for (int i = 0; i < threads; ++i) {
    pthread_join(mythreads[i], NULL);
    //fprintf(stderr, "Thread %d finished\n", i+1);
  }
  if(amplicon_skipped_secondary > 0)
    fprintf(stderr,"\t-> Left out %zu secondary and supplementary records: each read is altered once, as its primary record\n",amplicon_skipped_secondary);
  if(amplicon_skipped_noseq > 0)
    fprintf(stderr,"\t-> Left out %zu records without a sequence (SEQ *), which fasta and fastq cannot hold\n",amplicon_skipped_noseq);

  // the deamination at the ends of the reads, from all threads
  if(Briggs != NULL){
    end_damage_t sum = end_damage_t();
    for (int i = 0; i < threads; ++i)
      add_end_damage(&sum,&amp_thread_struct[i].EndDamage);
    print_end_damage(&sum);
  }

  if(amplicon_kseq != NULL){
    kseq_destroy(amplicon_kseq);
    amplicon_kseq = NULL;
  }

  // Delete allocated memory
  delete[] mythreads;
  delete[] amp_thread_struct;
  mismatch_profile_free(mismatch);

  // Delete the quality profile; it is only loaded for fasta input
  quality_profile_free(QualProfileLoaded);

  // Clouse output files
  // a write error of the last, buffered data is only seen here (e.g. a full disk)
  int close_failed;
  if(OutFormat == samT || OutFormat == bamT){
    close_failed = sam_close(amplicon_out_sam) < 0;
  }
  else{
    close_failed = bgzf_close(amplicon_out) < 0;
  }
  if(close_failed)
    die("Could not finish writing the output file: the disk may be full, or a file size limit reached");
  if(amplicon_fix_mates){
    fix_mate_fields(mate_fd,filename_out,mode,circular_lengths);
    amplicon_mates.clear();
  }
  // close input files
  if(filetype<2){
    // input fa or fastq
    bgzf_close(amplicon_in);  
  }
  else{
    sam_close(amplicon_in_sam);
  }
  if(hdr != NULL)
    sam_hdr_destroy(hdr);
  return NULL;
}


// the damage model of -m on one read
static int amplicon_damage_model(char *seq,int len,int illumina,const float *Param,mrand_t *mr,std::vector<char> &buf){
  if(!illumina)
    return briggs_roche(seq,len,Param[0],Param[1],Param[2],Param[3],mr);
  if(len < 2)
    return 0;
  // only the first product is used: the other strand (res[1]) is needed while damaging, and the
  // reverse complements (res[2], res[3]) are not made
  buf.assign(2*((size_t)len+1),'\0'); // each strand holds len bases and the terminator after them
  char *res[4] = {buf.data(),buf.data()+(size_t)len+1,NULL,NULL};
  int deam = briggs_illumina(seq,len,Param[0],Param[1],Param[2],Param[3],mr,res);
  memcpy(seq,res[0],len);
  return deam;
}

// Deamination of one read (-m) with the model of ngsngs. The read is taken to be the whole molecule,
// 5' to 3'. -m Illumina gives the strand of the molecule itself, which is how ngsngs' first product
// (F0) looks; buf holds the two strands of briggs_illumina. The ends of the read before and after
// are counted in end_damage. Returns 1 if a base was deaminated.
static int amplicon_damage(char *seq,int len,int illumina,const float *Param,mrand_t *mr,std::vector<char> &buf,
                           end_damage_t *end_damage){
  if(len < 1)
    return 0;
  char first = seq[0], last = seq[len-1];
  int deam = amplicon_damage_model(seq,len,illumina,Param,mr,buf);
  count_end_damage(end_damage,first,last,seq,len);
  return deam;
}

void* ProcessFAFQ(void* args){
  /*
  ProcessFAFQ - Processes input sequence data from a FASTA/FASTQ file, applies various nucleotide alteration mdoels and store the altered sequenced reads to desired output format
  */

  // The input paramter struct
  struct_for_amplicon_threads* amp_thread_struct = (struct_for_amplicon_threads*)args;

  BGZF* amplicon_out_fp = amp_thread_struct->amplicon_out_fp;

  int filetype = amp_thread_struct->filetype;
  int64_t Seed = amp_thread_struct->Seed;

  
  // Initialize briggs parameters
  float Param[4] = {0,0,0,0};
  if (amp_thread_struct->Briggs != NULL){
    char* BriggsParam;
    BriggsParam = strdup(amp_thread_struct->Briggs);
    char *tokpos = NULL; // strtok_r: strtok keeps its position in a global, and the threads parse at the same time
    Param[0] = atof(strtok_r(BriggsParam,"\", \t",&tokpos));
    Param[1] = atof(strtok_r(NULL,"\", \t",&tokpos));
    Param[2] = atof(strtok_r(NULL,"\", \t",&tokpos));
    Param[3] = atof(strtok_r(NULL,"\", \t",&tokpos));
      
    free(BriggsParam);
  }

  // initialize indel parameters
  float IndelFuncParam[4] = {0,0,0,0};
  if (amp_thread_struct->Indel != NULL){
    char* IndelInputParam = strdup(amp_thread_struct->Indel);
    char *tokpos = NULL; // strtok_r: strtok keeps its position in a global, and the threads parse at the same time
    IndelFuncParam[0] = atof(strtok_r(IndelInputParam,"\", \t",&tokpos));
    IndelFuncParam[1] = atof(strtok_r(NULL,"\", \t",&tokpos));
    IndelFuncParam[2] = atof(strtok_r(NULL,"\", \t",&tokpos));
    IndelFuncParam[3] = atof(strtok_r(NULL,"\", \t",&tokpos));
    
    free(IndelInputParam); 
  }

  size_t moduloread = amp_thread_struct->moduloread;
  mrand_t *mr = NULL;
  std::vector<char> briggs_buf; // the products of -m Illumina

  int ErrProbTypeOffset=33; //quality score offset, 33 only for fastq it should be 0 for bam

  // this thread's copy of the read it works on
  struct { kstring_t name, seq, qual; } rec = {{0,0,NULL},{0,0,NULL},{0,0,NULL}};

  while (1){
    // take the next read of the shared reader
    pthread_mutex_lock(&amplicon_read_mutex);
    int ret = kseq_read(amplicon_kseq);
    size_t readno = amplicon_next_read;
    if (ret >= 0){
      amplicon_next_read++;
      rec.name.l = rec.seq.l = rec.qual.l = 0;
      kputsn(amplicon_kseq->name.s,amplicon_kseq->name.l,&rec.name);
      kputsn(amplicon_kseq->seq.s,amplicon_kseq->seq.l,&rec.seq);
      kputsn(amplicon_kseq->qual.s ? amplicon_kseq->qual.s : "",amplicon_kseq->qual.l,&rec.qual);
    }
    pthread_mutex_unlock(&amplicon_read_mutex);
    if (ret == -1)
      break; // end of the file
    if (ret < -1)
      die("Could not read the amplicon input file: a sequence or quality string is truncated or malformed");

    amplicon_progress(readno,moduloread);
    if (mr != NULL)
      mrand_destroy(mr);
    mr = mrand_alloc(amp_thread_struct->rng_type,amplicon_read_seed(Seed,readno));

    // Flags to indicate which sequence alteration has been performed for each specific read
    int FragMisMatch = 0;
    int has_indels = 0;
    int ReadDeam=0;
    int seq_err = 0;

    // deamination
    if (amp_thread_struct->Briggs != NULL){
      mrand_pop(mr); // a strand used to be drawn here; kept so the random stream is unchanged
      ReadDeam = amplicon_damage(rec.seq.s,rec.seq.l,amp_thread_struct->BriggsIllumina,Param,mr,briggs_buf,&amp_thread_struct->EndDamage);
    }

    // Mismatch matrix input file
    if(amp_thread_struct->mismatch != NULL){
      FragMisMatch = mismatch_profile_apply(rec.seq.s,rec.seq.l,mr,amp_thread_struct->mismatch);
      //fprintf(stderr,"FragMisMatch val %d \n",FragMisMatch);
    }

    // Stochastic structural variation model    
    if(amp_thread_struct->Indel != NULL){
      // the rates are per base, as in ngsngs, and every read is kept: the read used to be dropped
      // when a first draw for the whole read failed with only one of the two rates above 0
      double pars[4] = {IndelFuncParam[0],IndelFuncParam[1],IndelFuncParam[2],IndelFuncParam[3]};
      int ops[2] ={0,0};
      // fasta input has no qualities yet: they are made after this
      kstring_t *qual = rec.qual.l == rec.seq.l ? &rec.qual : NULL;
      apply_indels(mr,&rec.seq,qual,ErrProbTypeOffset,pars,0,NULL,NULL,ops);
      has_indels = (ops[0] > 0) + 2*(ops[1] > 0); // 1 insertions, 2 deletions, 3 both
    }

    //kseq_read(seq);
    kstring_t thread_out = {0, 0, NULL};  // Initialize kstring_t for the formatted output
    
    if (amp_thread_struct->OutFormat==faT || amp_thread_struct->OutFormat==fagzT){
      ksprintf(&thread_out, ">%s_mod%d%d%d%d\n%s\n",rec.name.s,ReadDeam,FragMisMatch,has_indels,seq_err,rec.seq.s);
    }
    else if (amp_thread_struct->OutFormat==fqT || amp_thread_struct->OutFormat==fqgzT){
      if(filetype == 0){
        //Simulate qualityscores to convert input fasta file to output fastq file
        kstring_t qual;
        qual.s = NULL; qual.l=qual.m=0;
        qual.s = (char*)malloc(( rec.seq.l + 1) * sizeof(char));
        qual.m = rec.seq.m + 1;  // Set the maximum allocated length
        qual.l = rec.seq.l;
          
        if(amp_thread_struct->fixqual > 0 && amp_thread_struct->DoSeqErrDist == 0){
          //simulates a fixed quality score

          seq_err = sample_fixed_quality(rec.seq.s,qual.s,amp_thread_struct->fixqual,rec.seq.l,mr,amp_thread_struct->DoSeqErr,ErrProbTypeOffset);
        }
        else if(amp_thread_struct->DoSeqErrDist > 0 && amp_thread_struct->fixqual == 0){
          //simulate quality scores from quality score distribution
          seq_err = sample_qualities(rec.seq.s,qual.s,rec.seq.l,amp_thread_struct->QualProfile,mr,amp_thread_struct->DoSeqErr);
        }
        else{
          fprintf(stderr,"\t-> Conflicting parameters with both a quality profile (-q) and fixed quality score (-qs)\n");
          exit(1);
        }

        qual.s[rec.seq.l] = '\0'; //create the null termination in the end*/

        ksprintf(&thread_out, "@%s_mod%d%d%d%d\n%s\n+\n%s\n",rec.name.s,ReadDeam,FragMisMatch,has_indels,seq_err,rec.seq.s,qual.s);
        free(qual.s);
        qual.s = NULL;
        qual.l = qual.m = 0;
      }
      else{
        //Store altered sequence reads from input fastq to output fastq
        ksprintf(&thread_out, "@%s_mod%d%d%d%d\n%s\n+\n%s\n",rec.name.s,ReadDeam,FragMisMatch,has_indels,seq_err,rec.seq.s, rec.qual.s);
      }
    }
    else if (amp_thread_struct->OutFormat==samT || amp_thread_struct->OutFormat==bamT){
      // no reference: an unmapped record (flag 4) named as in fastq, with the qualities of fastq input,
      // those made with -q or -qs for fasta input, or none ('*') for fasta input without them
      std::vector<char> quals; // without the offset of 33
      const char *qual = NULL;
      if(filetype == 1 && rec.qual.l == rec.seq.l){
        quals.resize(rec.seq.l);
        for(size_t i=0;i<rec.seq.l;i++)
          quals[i] = rec.qual.s[i]-33;
        qual = quals.data();
      }
      else if(filetype == 0 && (amp_thread_struct->fixqual > 0 || amp_thread_struct->DoSeqErrDist > 0)){
        quals.resize(rec.seq.l+1);
        if(amp_thread_struct->fixqual > 0)
          seq_err = sample_fixed_quality(rec.seq.s,quals.data(),amp_thread_struct->fixqual,rec.seq.l,mr,amp_thread_struct->DoSeqErr,0);
        else{
          seq_err = sample_qualities(rec.seq.s,quals.data(),rec.seq.l,amp_thread_struct->QualProfile,mr,amp_thread_struct->DoSeqErr);
          for(size_t i=0;i<rec.seq.l;i++)
            quals[i] -= 33; // the profile was loaded with the offset of fastq
        }
        qual = quals.data();
      }
      kstring_t name = {0,0,NULL};
      ksprintf(&name,"%s_mod%d%d%d%d",rec.name.s,ReadDeam,FragMisMatch,has_indels,seq_err);
      bam1_t *b = bam_init1();
      if(bam_set1(b,name.l,name.s,BAM_FUNMAP,-1,-1,0,0,NULL,-1,-1,0,rec.seq.l,rec.seq.s,qual,0) < 0)
        die("Could not make the output record of read %s",rec.name.s);
      pthread_mutex_lock(&amplicon_write_mutex);
      write_sam_or_die(amp_thread_struct->amplicon_out_sam,amp_thread_struct->hdr,b);
      pthread_mutex_unlock(&amplicon_write_mutex);
      bam_destroy1(b);
      free(name.s);
    }
    
    //save altered sequence reads
    if(thread_out.l > 0){
      pthread_mutex_lock(&amplicon_write_mutex);
      write_bgzf_or_die(amplicon_out_fp, thread_out.s, thread_out.l);
      pthread_mutex_unlock(&amplicon_write_mutex);
    }

    free(thread_out.s);
  }

  free(rec.name.s); free(rec.seq.s); free(rec.qual.s);
  if (mr != NULL)
    mrand_destroy(mr);

  return NULL;
}

void* ProcessBAM(void* args){
  /*
  ProcessBAM - Processes input sequence data from a Sequence Alignment Map Format file (SAM/BAM), applies various nucleotide alteration mdoels and store the altered sequenced reads to desired output format
  */

  // The input paramter struct
  struct_for_amplicon_threads* amp_thread_struct = (struct_for_amplicon_threads*)args;

  BGZF* amplicon_out_fp = amp_thread_struct->amplicon_out_fp;
  samFile* amplicon_in_sam = amp_thread_struct->amplicon_in_sam;
  samFile* amplicon_out_sam = amp_thread_struct->amplicon_out_sam; 
  bam_hdr_t *hdr = amp_thread_struct->hdr;


  int64_t Seed = amp_thread_struct->Seed;
  
  // Initialize briggs parameters
  float Param[4] = {0,0,0,0};
  if (amp_thread_struct->Briggs != NULL){
    char* BriggsParam;
    BriggsParam = strdup(amp_thread_struct->Briggs);
    char *tokpos = NULL; // strtok_r: strtok keeps its position in a global, and the threads parse at the same time
    Param[0] = atof(strtok_r(BriggsParam,"\", \t",&tokpos));
    Param[1] = atof(strtok_r(NULL,"\", \t",&tokpos));
    Param[2] = atof(strtok_r(NULL,"\", \t",&tokpos));
    Param[3] = atof(strtok_r(NULL,"\", \t",&tokpos));
      
    free(BriggsParam);
  }

  // initialize indel parameters
  float IndelFuncParam[4] = {0,0,0,0};
  if (amp_thread_struct->Indel != NULL){
    char* IndelInputParam = strdup(amp_thread_struct->Indel);
    char *tokpos = NULL; // strtok_r: strtok keeps its position in a global, and the threads parse at the same time
    IndelFuncParam[0] = atof(strtok_r(IndelInputParam,"\", \t",&tokpos));
    IndelFuncParam[1] = atof(strtok_r(NULL,"\", \t",&tokpos));
    IndelFuncParam[2] = atof(strtok_r(NULL,"\", \t",&tokpos));
    IndelFuncParam[3] = atof(strtok_r(NULL,"\", \t",&tokpos));
    
    free(IndelInputParam); 
  }

  size_t moduloread = amp_thread_struct->moduloread;
  mrand_t *mr = NULL;
  std::vector<char> briggs_buf; // the products of -m Illumina

  int ErrProbTypeOffset = 0;
  if (amp_thread_struct->OutFormat==fqT || amp_thread_struct->OutFormat==fqgzT){
    ErrProbTypeOffset=33; //quality score offset, 33 only for fastq it should be 0 for bam
  }

  // Initialize an alignment
  bam1_t *aln = bam_init1();

  /*size_t l_qname, const char *qname,
  uint16_t flag, int32_t tid, hts_pos_t pos, uint8_t mapq,
  size_t n_cigar, const uint32_t *cigar,
  int32_t mtid, hts_pos_t mpos, hts_pos_t isize,
  size_t l_seq, const char *seq, const char *qual,
  size_t l_aux*/

  kstring_t Sequence;
  Sequence.s=NULL;
  Sequence.l=Sequence.m=0; // Initialize a kstring_t structure
  kstring_t Quality;
  Quality.s=NULL;
  Quality.l=Quality.m=0; // Initialize a kstring_t structure
  kstring_t IndelCols = {0,0,NULL}; // the indels of the read, for its CIGAR
  std::vector<uint32_t> NewCigar;

  // read each alignment and store information provided in the input bam file
  while (1) {
    // take the next record of the shared reader
    pthread_mutex_lock(&amplicon_read_mutex);
    int ret = sam_read1(amplicon_in_sam, hdr, aln);
    size_t readno = amplicon_next_read;
    if (ret >= 0)
      amplicon_next_read++;
    pthread_mutex_unlock(&amplicon_read_mutex);
    if (ret == -1)
      break; // end of the file
    if (ret < -1)
      die("Could not read the amplicon input file: a record is truncated or malformed");
    // a read is altered once, as its primary record: its secondary and supplementary records used to be
    // altered on their own, each with other damage, and were extra reads in fasta and fastq
    if (aln->core.flag & (BAM_FSECONDARY|BAM_FSUPPLEMENTARY)){
      pthread_mutex_lock(&amplicon_write_mutex);
      amplicon_skipped_secondary++;
      pthread_mutex_unlock(&amplicon_write_mutex);
      continue;
    }
    int to_fastx = !(amp_thread_struct->OutFormat==samT || amp_thread_struct->OutFormat==bamT);
    if (aln->core.l_qseq == 0 && to_fastx){
      pthread_mutex_lock(&amplicon_write_mutex);
      amplicon_skipped_noseq++;
      pthread_mutex_unlock(&amplicon_write_mutex);
      continue;
    }
    if (mr != NULL)
      mrand_destroy(mr);
    mr = mrand_alloc(amp_thread_struct->rng_type,amplicon_read_seed(Seed,readno));

    const char* qname = bam_get_qname(aln);
    uint32_t flag = aln->core.flag;
    int32_t tid = aln->core.tid; 
    hts_pos_t pos = aln->core.pos;
 		uint8_t mapQ = aln->core.qual ;
    size_t n_cigar = aln->core.n_cigar;
    const uint32_t *cigar = bam_get_cigar(aln);
    int32_t mtid = aln->core.mtid;
    hts_pos_t mpos = aln->core.mpos;
    hts_pos_t isize = aln->core.isize;
    size_t l_aux = bam_get_l_aux(aln);

    //Create sequence and quality strings
    CreateSeqQualKString(aln, &Sequence, &Quality,ErrProbTypeOffset);
    // a record without qualities (QUAL *): sam/bam output keeps it so, fastq output gets the quality of
    // -qs. The missing qualities (0xff) used to be written with 33 added, which is no valid fastq
    int has_qual = aln->core.l_qseq > 0 && bam_get_qual(aln)[0] != 0xff;
    if(!has_qual && (amp_thread_struct->OutFormat==fqT || amp_thread_struct->OutFormat==fqgzT)){
      if(amp_thread_struct->fixqual <= 0)
        die("Read %s has no qualities (QUAL *): give the quality for fastq output with -qs",bam_get_qname(aln));
      memset(Quality.s,amp_thread_struct->fixqual+ErrProbTypeOffset,Quality.l);
      has_qual = 1;
    }

    //Reads aligning to reverse strand is in the orientation of the reference genome, therefore they need to be reverse complemented before altering them
    if((aln->core.flag&BAM_FREVERSE) != 0){
      //fprintf(stderr,"qname is %s\tflag is %d\n",qname,flag);
      //fprintf(stderr,"sequence before \t %s \n",Sequence.s);
      ReversComplement_k(&Sequence);
      reverseChar(Quality.s,Quality.l); // the qualities go with their bases
    }
    IndelCols.l = 0;

    amplicon_progress(readno,moduloread);

    // Flags to indicate which sequence alteration has been performed for each specific read
    int FragMisMatch = 0;
    int has_indels = 0;
    int ReadDeam=0;
    int seq_err = 0;

    // deamination
    if (amp_thread_struct->Briggs != NULL){
      mrand_pop(mr); // a strand used to be drawn here; kept so the random stream is unchanged
      ReadDeam = amplicon_damage(Sequence.s,Sequence.l,amp_thread_struct->BriggsIllumina,Param,mr,briggs_buf,&amp_thread_struct->EndDamage);
    }

    // Mismatch matrix input file
    if(amp_thread_struct->mismatch != NULL){
      FragMisMatch = mismatch_profile_apply(Sequence.s,Sequence.l,mr,amp_thread_struct->mismatch);
      //fprintf(stderr,"FragMisMatch val %d \n",FragMisMatch);
    }

    // Stochastic structural variation model    
    if(amp_thread_struct->Indel != NULL){
      // the rates are per base, as in ngsngs, and every read is kept (see ProcessFq)
      double pars[4] = {IndelFuncParam[0],IndelFuncParam[1],IndelFuncParam[2],IndelFuncParam[3]};
      int ops[2] ={0,0};
      apply_indels(mr,&Sequence,has_qual ? &Quality : NULL,ErrProbTypeOffset,pars,0,&IndelCols,NULL,ops);
      has_indels = (ops[0] > 0) + 2*(ops[1] > 0); // 1 insertions, 2 deletions, 3 both
    }


    if (amp_thread_struct->OutFormat==samT || amp_thread_struct->OutFormat==bamT){
      // Initialize sequence alignment map format for output files
      bam1_t *aln_out = bam_init1();

      // the name: _mod and the four flags of what was changed. The two reads of a pair must keep the
      // same name, and each read is changed on its own (its mate may be in another thread), so a read
      // of a pair keeps its name and has the flags in the tag mo instead (mo:Z:1000)
      char mod_flags[5];
      snprintf(mod_flags,sizeof mod_flags,"%d%d%d%d",ReadDeam,FragMisMatch,has_indels,seq_err);
      int paired = (aln->core.flag & BAM_FPAIRED) != 0;
      size_t qnamelen = paired ? strlen(qname) : snprintf(NULL, 0, "%s_mod%s", qname, mod_flags);
      char* formatted_qname = (char*)malloc(qnamelen + 1);
      if(paired)
        memcpy(formatted_qname,qname,qnamelen+1);
      else
        snprintf(formatted_qname, qnamelen + 1, "%s_mod%s", qname, mod_flags);

      //Reads aligning to reverse strand is in the orientation of the reference genome, before modifications they were reverse complemented, so now with bam output we change the orienation back to the reference genome
      if((aln->core.flag&BAM_FREVERSE) != 0){
        ReversComplement_k(&Sequence);
        reverseChar(Quality.s,Quality.l);
      }

      // the CIGAR and the position with the indels, for a read with a CIGAR
      hts_pos_t out_pos = pos;
      if(IndelCols.l > 0 && n_cigar > 0){
        if((aln->core.flag&BAM_FREVERSE) != 0)
          reverseChar(IndelCols.s,IndelCols.l); // the columns in the orientation of the reference
        hts_pos_t ref_offset = 0;
        merge_indels_into_cigar(cigar,n_cigar,IndelCols.s,IndelCols.l,NewCigar,&ref_offset);
        out_pos = pos+ref_offset;
        cigar = NewCigar.data();
        n_cigar = NewCigar.size();
      }
      hts_pos_t template_pos = out_pos;
      if(amplicon_fix_mates && tid >= 0 && !(flag & BAM_FUNMAP)){
        hts_pos_t len = amp_thread_struct->circular_lengths[tid];
        if(len > 0){
          // Negative TLEN identifies the trailing read. Use the original
          // coordinates to detect a wrap before a leading deletion moves POS.
          if(paired && tid == mtid && isize < 0 && pos < mpos)
            template_pos += len;
          out_pos %= len;
        }
      }
      std::vector<uint32_t> MatchCigar;
      if((ReadDeam || FragMisMatch || has_indels || seq_err) && n_cigar > 0){
        cigar_eq_to_match(cigar,n_cigar,MatchCigar);
        cigar = MatchCigar.data();
        n_cigar = MatchCigar.size();
      }

      // create a BAM record storing our altered sequence read, while keeping some of the information from the original input file
      // (bam_set1 only makes room for the tags; they are copied after it)
      if(bam_set1(aln_out,qnamelen,formatted_qname,flag,tid,out_pos,mapQ,n_cigar,cigar,mtid,mpos,isize,Sequence.l,Sequence.s,has_qual ? Quality.s : NULL,l_aux) < 0)
        die("Could not make the output record of read %s",qname);
      free(formatted_qname);

      // the tags of the input record. NM and MD describe the read against the reference as it was, so
      // they go if the read was changed (samtools calmd makes them again); MC, the CIGAR of the mate,
      // goes with -indel, as the indels may have changed it, and fix_mate_fields sets it again
      memcpy(aln_out->data+aln_out->l_data,bam_get_aux(aln),l_aux);
      aln_out->l_data += l_aux;
      if(ReadDeam || FragMisMatch || has_indels || seq_err){
        uint8_t *tag;
        if((tag = bam_aux_get(aln_out,"NM")) != NULL) bam_aux_del(aln_out,tag);
        if((tag = bam_aux_get(aln_out,"MD")) != NULL) bam_aux_del(aln_out,tag);
      }
      if(amp_thread_struct->Indel != NULL){
        uint8_t *tag = bam_aux_get(aln_out,"MC");
        if(tag != NULL) bam_aux_del(aln_out,tag);
      }
      {
        // the supplementary records SA lists are left out
        uint8_t *tag = bam_aux_get(aln_out,"SA");
        if(tag != NULL) bam_aux_del(aln_out,tag);
      }
      if(paired){
        uint8_t *tag = bam_aux_get(aln_out,"mo"); // from an earlier run of amplicon
        if(tag != NULL) bam_aux_del(aln_out,tag);
        if(bam_aux_append(aln_out,"mo",'Z',(int)sizeof mod_flags,(const uint8_t*)mod_flags) < 0)
          die("Could not add the tag mo to read %s",qname);
      }

      if(amplicon_fix_mates)
        amplicon_keep_mate(aln_out,template_pos);
      pthread_mutex_lock(&amplicon_write_mutex);
      write_sam_or_die(amplicon_out_sam, hdr, aln_out);
      pthread_mutex_unlock(&amplicon_write_mutex);

      bam_destroy1(aln_out);
    }
    else{
      kstring_t thread_out = {0, 0, NULL};  // Initialize kstring_t for the formatted output
      
      // keep the sequence and quality to store the sequences in more simple fasta or fastq formats
      // the reads of a pair keep their name, with what was changed as a comment after it (as the tag mo
      // in sam/bam): each mate is changed on its own, so the name with _mod used to differ between them
      int paired = (aln->core.flag & BAM_FPAIRED) != 0;
      const char *sep = paired ? " mo:" : "_mod";
      if (amp_thread_struct->OutFormat==faT || amp_thread_struct->OutFormat==fagzT){
        ksprintf(&thread_out, ">%s%s%d%d%d%d\n%s\n",qname,sep,ReadDeam,FragMisMatch,has_indels,seq_err,Sequence.s);
      }
      else if (amp_thread_struct->OutFormat==fqT || amp_thread_struct->OutFormat==fqgzT){
        ksprintf(&thread_out, "@%s%s%d%d%d%d\n%s\n+\n%s\n",qname,sep,ReadDeam,FragMisMatch,has_indels,seq_err,Sequence.s, Quality.s);
      }
      //fprintf(stderr,"TID%d_line%d_%s\t%s\t+\t%s\n", threadid, startLine,seq->name.s, seq->seq.s, seq->qual.s);
      pthread_mutex_lock(&amplicon_write_mutex);
      write_bgzf_or_die(amplicon_out_fp, thread_out.s, thread_out.l); // a write error used to be only a message
      pthread_mutex_unlock(&amplicon_write_mutex);

      free(thread_out.s);
    }

    /*
    fprintf(stderr,"queryname %s\n",bam_get_qname(aln));
    fprintf(stderr,"qualitystring %s\n",Quality.s);
    fprintf(stderr,"Sequence %s\n",Sequence.s);
    fprintf(stderr,"Print mapping quality score %d \n",mapQ);
    fprintf(stderr,"chromosome %s\n",chr);
    fprintf(stderr,"Position %d\n",pos);
    fprintf(stderr,"CIGAR %s\n",cigar_str);
    free(cigar_str);
    */
  }

  // Free allocated memory outside the loop
  free(Sequence.s);
  free(Quality.s);
  free(IndelCols.s);

  // Clean up
  bam_destroy1(aln);
  if (mr != NULL)
    mrand_destroy(mr);

  return NULL;
}


#ifdef __WITH_MAIN_AMPLICON__

int main(int argc,char **argv){
  argStruct *mypars = NULL;
  if(argc==1||(argc==2&&(strcasecmp(argv[1],"--help")==0||strcasecmp(argv[1],"-h")==0))){
    amplicon_help_page(stderr);
    return argc==1 ? 1 : 0; // no arguments is an error, asking for help is not
  }
  else if(argc==1||(argc==2&&(strcasecmp(argv[1],"--version")==0||strcasecmp(argv[1],"-v")==0))){
    fprintf(stderr,"\t-> ngsngs version %s: %s (htslib: %s) build(%s %s)\n",NGSNGS_RELEASE,NGSNGS_VERSION,hts_version(),__DATE__,__TIME__); 
    return 0;
  }
  else{
    mypars = amplicongetpars(argc,argv);
    if(mypars==NULL)
      return 1;
    
    fprintf(stderr,"\n\t-> ngsngs version %s: %s (htslib: %s) build(%s %s)\n",NGSNGS_RELEASE,NGSNGS_VERSION,hts_version(),__DATE__,__TIME__); 
    fprintf(stderr,"\t-> My commmand: %s\n",mypars->CommandRun);

    clock_t t = clock();
    time_t t2 = time(NULL);
    //Initate seed
    int rng_given = mypars->rng_type != -1;
    // the default generator is xoshiro256+ (5): the same on every platform, and the fastest
    if (mypars->rng_type == -1)
      mypars->rng_type = 5;
    fprintf(stderr,"\t-> Seed and random number generator: -s %lld -rng %d (%s; repeat the run with these options)\n",
            (long long) mypars->SeedArg,mypars->rng_type,mypars->SeedGiven ? "seed given with -s" : "seed drawn from the time and the process ID");
    {
      // the command of the @PG line gets the seed and the generator if they were not given
      kstring_t cmd = {0,0,NULL};
      kputs(mypars->CommandRun,&cmd);
      if(!mypars->SeedGiven)
        ksprintf(&cmd,"-s %lld ",(long long) mypars->SeedArg);
      if(!rng_given)
        ksprintf(&cmd,"-rng %d ",mypars->rng_type);
      free(mypars->CommandRun);
      mypars->CommandRun = cmd.s;
    }

    if(mypars->Amplicon_in_pars == NULL)
      die("Give the input file of reads with -a | --amplicon");
    if(mypars->Amplicon_out_pars == NULL)
      die("Give the prefix of the output file with -o | --output");

    // the input format from the content of the file, as htslib detects it (fasta, fastq, sam or bam,
    // plain or compressed), not from its name: a name without an extension crashed, a file that is not
    // there crashed for sam/bam, and gzipped sam was read as fastq because it starts with '@'
    const char* Amplicon_in = mypars->Amplicon_in_pars;
    int filetype = -1;
    int compressed = 0;
    {
      htsFile *probe = hts_open(Amplicon_in,"r");
      if(probe == NULL)
        die("Could not open the amplicon input file (-a) '%s'",Amplicon_in);
      const htsFormat *fmt = hts_get_format(probe);
      compressed = fmt->compression != no_compression;
      if(fmt->format == fasta_format)
        filetype = 0;
      else if(fmt->format == fastq_format)
        filetype = 1;
      else if(fmt->format == sam || fmt->format == bam)
        filetype = 2;
      int is_bam = fmt->format == bam;
      hts_close(probe);
      if(filetype < 0)
        die("The amplicon input file (-a) '%s' is not fasta, fastq, sam or bam (also gzipped)",Amplicon_in);
      const char *names[3] = {"fasta","fastq","Sequence Alignment/Map format"};
      fprintf(stderr,"\t-> Amplicon mode is chosen with a %s%s input file\n",compressed && filetype < 2 ? "compressed " : "",names[filetype]);
      if(mypars->OutFormat == unknownT){
        if(filetype == 0) mypars->OutFormat = compressed ? fagzT : faT;
        else if(filetype == 1) mypars->OutFormat = compressed ? fqgzT : fqT;
        else mypars->OutFormat = is_bam ? bamT : samT;
        fprintf(stderr,"\t-> Without the parameter -f the output fileformat is set to the input (-a) file format\n");
      }
    }

    if(mypars->OutFormat == faT){fprintf(stderr,"\t-> Amplicon mode is chosen with a fasta output file\n");}
    else if(mypars->OutFormat == fagzT){fprintf(stderr,"\t-> Amplicon mode is chosen with a compressed fasta output file\n");}
    else if(mypars->OutFormat == fqT){fprintf(stderr,"\t-> Amplicon mode is chosen with a fastq output file\n");}
    else if(mypars->OutFormat == fqgzT){fprintf(stderr,"\t-> Amplicon mode is chosen with a compressed fastq output file\n");}
    else if(mypars->OutFormat == samT || mypars->OutFormat == bamT){fprintf(stderr,"\t-> Amplicon mode is chosen with a Sequence Alignment/Map format output file\n");}
    //exit(1);
    int DoSeqErrDist = 0;

    // the qualities: a profile (-q) or a fixed quality (-qs), and fastq output of fasta input needs one.
    // Fasta to fastq without either used to stop with "Conflicting parameters with both ..."
    if(mypars->QualProfile != NULL && mypars->fixqual > 0)
      die("Give either a quality profile (-q) or a fixed quality score (-qs), not both");
    if(filetype == 0 && (mypars->OutFormat == fqT || mypars->OutFormat == fqgzT) && mypars->QualProfile == NULL && mypars->fixqual == 0)
      die("Fasta input has no qualities: fastq output needs a quality profile (-q) or a fixed quality score (-qs)");

    if (filetype < 2){
      // fasta or fastq
      if(mypars->QualProfile != NULL){
        fprintf(stderr,"\t-> Simulating quality scores from provided profile (-q) %s\n",mypars->QualProfile);  
        DoSeqErrDist = 1;
      }

      // Count the total number of lines in the file
      size_t totalLines = 0;

      BGZF* fp_tmp = bgzf_open(mypars->Amplicon_in_pars, "r");
      if (fp_tmp == NULL) {
          fprintf(stderr, "Error: Could not open file %s for reading.\n", mypars->Amplicon_in_pars);
          exit(1); // Exit if file could not be opened
      }
      kstring_t linecounttmp;linecounttmp.s=NULL;linecounttmp.l=linecounttmp.m=0; // Initialize a kstring_t structure
      while (bgzf_getline(fp_tmp, '\n', &linecounttmp) != -1){totalLines++;}
      free(linecounttmp.s);
      bgzf_close(fp_tmp);
      
      int readlinestructure;
      if(filetype < 1){//fasta
        readlinestructure = 2;
      }
      else{ //fastq
        readlinestructure = 4;
      }
      // Calculate the number of lines per thread
      size_t no_reads = totalLines/readlinestructure;
      size_t linesPerThread = totalLines / mypars->Threads;

      int modulovalue;
      if (no_reads > 1000000){
        modulovalue = 10;
      }
      else{ 
        modulovalue = 1;
      }
      size_t moduloread = no_reads/modulovalue;

      fprintf(stderr,"\t-> Total number of reads in input file %zu\n",no_reads);  
      //fprintf(stderr,"filetype < 2 fix qual %d\n",mypars->fixqual);
      AmpliconThreadInitialize(mypars->OutFormat,mypars->Amplicon_in_pars,filetype,mypars->Amplicon_out_pars,mypars->SubProfile,
        mypars->Threads,mypars->BriggsBiotin,mypars->BriggsIllumina,mypars->Indel,mypars->Seed,mypars->rng_type,mypars->CommandRun,
        mypars->fixqual,mypars->DoSeqErr,mypars->QualProfile,DoSeqErrDist,
        moduloread,totalLines,linesPerThread);
    }
    else if (filetype == 2){
      // Count the total number of lines in the file
      size_t totalLines = 0;
      
      samFile *AmpliconBam = hts_open(mypars->Amplicon_in_pars, "r");
      bam_hdr_t *hdr = sam_hdr_read(AmpliconBam);  // Read the header
      bam1_t *aln = bam_init1();   // Initialize an alignment
      while(sam_read1(AmpliconBam, hdr, aln) >= 0){totalLines++;}
      // Clean up
      bam_destroy1(aln);
      sam_hdr_destroy(hdr);
      sam_close(AmpliconBam);
      //fprintf(stderr,"total lines in bam file %d\n",totalLines);
      size_t linesPerThread = totalLines / mypars->Threads;

      int modulovalue;
      if (totalLines > 1000000){
        modulovalue = 10;
      }
      else{ 
        modulovalue = 1;
      }
      size_t moduloread = totalLines/modulovalue;

      fprintf(stderr,"\t-> Total number of reads in input file %zu\n",totalLines);  

      //insert thread initialization for bam with different read in function
      AmpliconThreadInitialize(mypars->OutFormat,mypars->Amplicon_in_pars,filetype,mypars->Amplicon_out_pars,mypars->SubProfile,
        mypars->Threads,mypars->BriggsBiotin,mypars->BriggsIllumina,mypars->Indel,mypars->Seed,mypars->rng_type,mypars->CommandRun,
        mypars->fixqual,mypars->DoSeqErr,mypars->QualProfile,DoSeqErrDist,
        moduloread,totalLines,linesPerThread);
      /*ProcessBAM(mypars->Amplicon_in_pars);
      exit(1);*/
    }

    fprintf(stderr, "\t[ALL done] cpu-time used =  %.2f sec\n", (float)(clock() - t) / CLOCKS_PER_SEC);
    fprintf(stderr, "\t[ALL done] walltime used =  %.2f sec\n", (float)(time(NULL) - t2));
  }

  amplicongetpars_destroy(mypars);
  return 0;
}
#endif

/*
g++ Amplicon.cpp -lz -lm -lbz2 -llzma -lpthread -lcurl -lcrypto ../mrand.o ../briggs_roche.o ../mismatch_profile.o ../add_indels.o ../../htslib/libhts.a -D __WITH_MAIN__ -o Amplicon

./Amplicon --amplicon Amplicon_in.fq -m b,0.024,0.36,0.68,0.0097 -mf ../data/damage/misincorporation.txt.gz --output Amplicon_out.fq

Deletions
./Amplicon --amplicon Amplicon_in.fq -indel 0.0,0.5,0.0,0.9 --output Amplicon_out.fq -t 1

Insertions
./Amplicon --amplicon Amplicon_in.fq -indel 0.05,0.0,0.1,0.0 --output Amplicon_out.fq -t 1

./Amplicon --amplicon Amplicon_in.fq --output Amplicon_out.fq --threads 2


*/
