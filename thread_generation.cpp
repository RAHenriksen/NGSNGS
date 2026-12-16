#include <cctype>
#include <htslib/sam.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <htslib/thread_pool.h>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <climits>
#include <ctime>
#include <set>
#include <string>

#include <pthread.h>

#include "mrand.h"
#include "mismatch_profile.h"
#include "fraglen.h"
#include "sampling.h"
#include "sample_qscores.h"
#include "NGSNGS_cli.h"
#include "fasta_sampler.h"
#include "vcf_cirkus.h"
#include "NGSNGS_misc.h"
#include "thread_generation.h"
#include "version.h"

// room for an output name given with -o, -DumpVCF, -DumpVar or -DumpIndel plus its suffix
#define FILE_NAME_MAX 4096

// reads each sampling thread collects before writing them to a sam/bam/cram file
#define SAM_READS_PER_WRITE 20

// the output files: fp[0] and fp[1] for R1 and R2 in fasta/fastq, fp[2] for -DumpIndel,
// or sam/header for sam/bam/cram
struct output_files{
  BGZF *fp[3];
  samFile *sam;
  sam_hdr_t *header;
  htsFormat *fmt;
  htsThreadPool pool;
};

/*
  The reference to simulate from: the whole genome, the chromosomes of -chr, the regions of -bed
  or everything but the regions of -bed-complement. bedfilesample is set if the sequences are
  regions, so the read names get the coordinates of the region.
*/
static fasta_sampler *load_reference(const char *ref_file,const char *chromosomes,const char *bed_file,int mask_bed,int *bedfilesample){
  time_t t_ref = time(NULL);
  fasta_sampler *reffasta;
  if(chromosomes != NULL && bed_file != NULL)
    die("-chr cannot be combined with -bed or -bed-complement"); // also rejected by getpars

  if(bed_file == NULL && chromosomes == NULL){
    reffasta = fasta_sampler_alloc_full(ref_file);
    fprintf(stderr,"\t-> Allocated memory for full genome with %d chromosomes/contigs/scaffolds from input reference genome (-i) with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  else if(bed_file == NULL){
    reffasta = fasta_sampler_alloc_subset(ref_file,chromosomes);
    fprintf(stderr,"\t-> Allocated memory for subset (-chr) of the input reference genome (-i) with %d chromosomes/contigs/scaffolds with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  else if(mask_bed == 0){
    reffasta = fasta_sampler_alloc_bedentry(ref_file,bed_file);
    *bedfilesample = 1;
    fprintf(stderr,"\t-> Allocated memory for regions of interest (-bed) from the input reference genome (-i) with %d chromosomes/contigs/scaffolds with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  else{
    reffasta = fasta_sampler_alloc_maskbedentry(ref_file,bed_file);
    *bedfilesample = 1;
    fprintf(stderr,"\t-> Allocated memory masking regions (-bed-complement) within the genome from the input reference genome (-i) with a total of %d chromosomes/contigs/scaffolds with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  fprintf(stderr, "\t-> Done reading in the reference file, walltime used =  %.2f sec\n", (float)(time(NULL) - t_ref));
  return reffasta;
}

/*
  -vcf with -bed or -bed-complement: the variants are in the coordinates of the whole chromosomes,
  so the regions are replaced by the whole chromosomes they are on. The regions are returned in
  *keep (reference coordinates, 1-based inclusive), for add_variants_from_vcf to cut out again.
*/
static fasta_sampler *whole_chromosomes_of_regions(fasta_sampler *regions,const char *ref_file,BedEntry **keep,int *nkeep){
  *nkeep = regions->BedReferenceCount;
  *keep = (BedEntry*) malloc(*nkeep*sizeof(BedEntry));
  memcpy(*keep,regions->BedReferenceEntries,*nkeep*sizeof(BedEntry));
  std::string chromosomes;
  std::set<std::string> seen;
  for(int i=0;i<*nkeep;i++){
    if(seen.insert((*keep)[i].chromosome).second){
      if(!chromosomes.empty())
        chromosomes += ",";
      chromosomes += (*keep)[i].chromosome;
    }
  }
  fasta_sampler_destroy(regions);
  return fasta_sampler_alloc_subset(ref_file,chromosomes.c_str());
}

/*
  The alleles of an individual in a vcf/bcf file (-vcf). -DumpVCF writes the whole chromosomes
  of each allele; with -flanking N only the regions N nt around the variants are kept, and
  ref_length is set to the reference nucleotides in those regions. With keep (-bed,
  -bed-complement) only those regions are kept, on every allele.
*/
static void add_variants_from_vcf(fasta_sampler *reffasta,const char *vcf_file,int indiv_idx,const char *indiv_name,
                                  const char *vcf_dump,long flankingregion,int *bedfilesample,size_t *ref_length,
                                  const BedEntry *keep,int nkeep){
  time_t t_vcf = time(NULL);
  add_vcf_variants(reffasta,vcf_file,indiv_idx,indiv_name,flankingregion,ref_length,keep,nkeep);
  if(vcf_dump)
    dump_internal(reffasta,vcf_dump);
  if(flankingregion >= 0){
    // read names in the coordinates of each allele, as for -bed
    fasta_sampler_keep_regions(reffasta);
    *bedfilesample = 1;
    fprintf(stderr,"\t-> Kept %d regions of %ld nt on each side of the variants (-flanking) with the full length %zu nt\n",reffasta->nref,flankingregion,reffasta->seq_l_total);
  }
  else if(nkeep > 0){
    // read names in the coordinates of each allele, as for -flanking
    fasta_sampler_keep_regions(reffasta);
    *bedfilesample = 1;
    fprintf(stderr,"\t-> Kept the %d regions (-bed or -bed-complement) on every allele: %d sequences with the full length %zu nt\n",nkeep,reffasta->nref,reffasta->seq_l_total);
  }
  fprintf(stderr, "\t-> Done adding variants from variant calling format, walltime used =  %.2f sec\n", (float)(time(NULL) - t_vcf));
}

/*
  Random substitutions in the reference: a mutation rate per generation (-mr, -g) or a fixed
  number (-v). Positions that are N are skipped. -DumpVar writes them to <prefix>.txt.
*/
static void add_stochastic_variants(fasta_sampler *reffasta,double mutationrate,size_t referencevariations,int generations,
                                    int64_t seed,int rng_type,const char *variant_dump){
  time_t t_mutation = time(NULL);
  const char *bases = "ACGTN";

  size_t num_variations;
  if (mutationrate > 0.0)
    num_variations = (size_t) reffasta->seq_l_total*mutationrate*generations;
  else
    num_variations = referencevariations;

  int has_bases = 0;
  for(int c=0; c<reffasta->nref && !has_bases; c++)
    for(int p=0; p<reffasta->seqs_l[c]; p++)
      if(reffasta->seqs[c][p] != 'N' && reffasta->seqs[c][p] != 'n'){ has_bases = 1; break; }
  if(num_variations > 0 && !has_bases)
    die("Cannot add stochastic variations (-mr/-v): the reference has only N");

  kstring_t dump = {0,0,NULL};
  BGZF *dump_fp = NULL;
  if(variant_dump!=NULL){
    dump_fp = bgzf_open(variant_dump,"wu");
    if (!dump_fp)
      die("Could not open output file '%s' for writing",variant_dump);
    bgzf_mt(dump_fp,2,256);
  }

  // Separate mutations from thread 0's fragment starts before mrand_alloc
  // mixes the seed. Length sampling uses bit 32 for small seeds.
  mrand_t *mutation_rand = mrand_alloc(rng_type,seed ^ (1LL << 33));
  for (size_t i = 0; i < num_variations;){
    int chr_idx = fasta_sampler_draw_chr(reffasta,mutation_rand);

    // uniform position in [0, seqs_l); uses the upper bits of the generator and avoids
    // the modulo bias of (rand % len). min() guards against u*len rounding up to len.
    size_t chr_len = (size_t) reffasta->seqs_l[chr_idx];
    size_t pos = std::min((size_t)(mrand_pop(mutation_rand) * chr_len), chr_len-1);

    char previous = reffasta->seqs[chr_idx][pos];
    if (previous == 'N' || previous == 'n')
      continue;
    // another base, compared without case, and in the case of the reference (soft-masked bases stay
    // lower case): a lower case base used to be "changed" into the same base in upper case
    char altered = bases[(int)(mrand_pop(mutation_rand)*4)];
    while(toupper((unsigned char)previous) == altered)
      altered = bases[(int)(mrand_pop(mutation_rand)*4)];
    if(islower((unsigned char)previous))
      altered = tolower((unsigned char)altered);
    reffasta->seqs[chr_idx][pos] = altered;
    i++;
    if(dump_fp != NULL)
      ksprintf(&dump,"%s\t%zu\t%c\t%c\n",reffasta->seqs_names[chr_idx],pos,previous,altered);
  }
  mrand_destroy(mutation_rand);

  if(dump_fp != NULL){
    if (dump.l > 0)
      write_bgzf_or_die(dump_fp,dump.s,dump.l);
    if(bgzf_close(dump_fp) < 0)
      die("Could not finish writing the variants of -DumpVar: the disk may be full, or a file size limit reached");
  }
  free(dump.s);
  fprintf(stderr, "\t-> Done adding %zu stochastic variants to reference genome, walltime used =  %.2f sec\n", num_variations,(float)(time(NULL) - t_mutation));
}

// file name extension and htslib open mode of an output format; aligned is set for sam/bam/cram
static void output_format(outputformat_e out_format,const char **ext,const char **mode,int *aligned){
  *aligned = 0;
  switch(out_format){
    case faT:   *ext = ".fa";    *mode = "wu"; break;
    case fagzT: *ext = ".fa.gz"; *mode = "wb"; break;
    case fqT:   *ext = ".fq";    *mode = "wu"; break;
    case fqgzT: *ext = ".fq.gz"; *mode = "w";  break;
    case samT:  *ext = ".sam";   *mode = "ws"; *aligned = 1; break;
    case bamT:  *ext = ".bam";   *mode = "wb"; *aligned = 1; break;
    case cramT: *ext = ".cram";  *mode = "wc"; *aligned = 1; break;
    default:
      die("The output format is not supported");
  }
}

/*
  check_read_name_length - sam, bam and cram allow read names (QNAME) of at most 254 characters, and
  the read names have the name of the sequence in them: with a long one the records used to be lost
  with only "[E::bam_set1] Query name too long". This stops before any output is opened, with the
  longest name the reads can get (large numbers for the counters, positions and lengths).
*/
static void check_read_name_length(const fasta_sampler *fs,int bedfilesample,int threads){
  const int max_qname = 254;
  int n = bedfilesample ? fs->BedReferenceCount : fs->nref;
  for(int i=0;i<n;i++){
    const char *name = bedfilesample ? fs->BedReferenceEntries[i].chromosome : fs->seqs_names[i];
    int len = snprintf(NULL,0,"T%d_RID%zu_S%d_%s:%d-%d_length:%d_mod%d%d%d%d_F%d",
                       threads-1,(size_t)999999999999ULL,1,name,INT_MAX,INT_MAX,INT_MAX,1,1,3,1,3);
    if(len > max_qname)
      die("The read names would be up to %d characters with the reference sequence '%.40s...' (%zu characters), but sam, bam and cram allow %d: give the sequences shorter names, or use fasta or fastq",
          len,name,strlen(name),max_qname);
  }
}

static BGZF *open_bgzf(const char *filename,const char *mode,int threads){
  BGZF *fp = bgzf_open(filename,mode);
  if(fp == NULL)
    die("Could not open output file '%s' for writing",filename);
  bgzf_mt(fp,threads,256);
  return fp;
}

static void write_sam_header(const char *outfile_nam,samFile *outfile,sam_hdr_t *header,fasta_sampler *fs,char command[LENS],const char* version,int circular){
  // Creates a header for the bamfile. The header is initialized before the function is called //
  
  char genome_len_buf[1024];
  sam_hdr_add_line(header, "HD", "VN", "1.6", "SO", "unsorted", NULL);
  for(int i=0;i<fs->nref;i++){
    snprintf(genome_len_buf,1024,"%d", fs->seqs_l[i]);
    
    // reference part of the header, int r variable ensures the header is added
    // -circ: TP:circular (SAM 1.6), so a read across the end may have POS + its length past LN
    int r = circular ? sam_hdr_add_line(header, "SQ", "SN", fs->seqs_names[i], "LN", genome_len_buf, "TP", "circular", NULL)
                     : sam_hdr_add_line(header, "SQ", "SN", fs->seqs_names[i], "LN", genome_len_buf, NULL);
    if (r < 0)
      die("Could not add %s to the header of %s",fs->seqs_names[i],outfile_nam);
  }
  // Adding PG tag specifying the command used for simulations
  if (sam_hdr_add_pg(header,"NGSNGS","VN",version,"CL",command,NULL) < 0)
    die("Could not add the @PG line to the header of %s",outfile_nam);
  // saving the header to the file
  if (sam_hdr_write(outfile, header) < 0)
    die("Could not write the header to %s",outfile_nam);
}

// Resolve every name before the first variant dump can truncate a file.
struct output_paths {
  char first[FILE_NAME_MAX], second[FILE_NAME_MAX];
  char vcf[FILE_NAME_MAX], variants[FILE_NAME_MAX], indels[FILE_NAME_MAX];
  const char *mode;
  int aligned;
};

static output_paths plan_outputs(const arg_struct *p){
  output_paths paths = {};
  const char *ext;
  output_format(p->out_format,&ext,&paths.mode,&paths.aligned);
  if(p->seq_type==PE && !paths.aligned){
    file_name(paths.first,sizeof(paths.first),p->out_name,("_R1"+std::string(ext)).c_str());
    file_name(paths.second,sizeof(paths.second),p->out_name,("_R2"+std::string(ext)).c_str());
  }else
    file_name(paths.first,sizeof(paths.first),p->out_name,ext);
  if(p->vcf_file && p->vcf_dump)
    file_name(paths.vcf,sizeof(paths.vcf),p->vcf_dump,".fa");
  if((p->mutation_rate>0 || p->ref_variations>0) && p->variant_dump)
    file_name(paths.variants,sizeof(paths.variants),p->variant_dump,".txt");
  if(p->indel_dump)
    file_name(paths.indels,sizeof(paths.indels),p->indel_dump,".txt");
  check_file_paths({p->reference,p->vcf_file,p->bed_file,p->length_file,p->qual_profile1,p->qual_profile2,p->sub_profile},
                   {paths.first,paths.second,paths.vcf,paths.variants,paths.indels});
  return paths;
}

static void open_outputs(output_files *out,const output_paths &paths,int threadwriteno,
                         const char *ref_file,fasta_sampler *reffasta,char command[LENS],const char *version,int circular){
  memset(out,0,sizeof(*out));
  const char *file1 = paths.first, *mode = paths.mode;
  fprintf(stderr,"\t-> File output name is %s\n",file1);

  if(!paths.aligned){
    out->fp[0] = open_bgzf(file1,mode,threadwriteno);
    if(paths.second[0])
      out->fp[1] = open_bgzf(paths.second,mode,threadwriteno);
    return;
  }

  out->fmt = (htsFormat*) calloc(1,sizeof(htsFormat));
  out->sam = sam_open_format(file1, mode, out->fmt);
  if(out->sam == NULL)
    die("Could not open output file '%s' for writing",file1);
  out->header = sam_hdr_init();
  if(threadwriteno>0){
    if (!(out->pool.pool = hts_tpool_init(threadwriteno)))
      die("Could not create a thread pool for writing %s",file1);
    hts_set_opt(out->sam, HTS_OPT_THREAD_POOL, &out->pool);
  }
  hts_set_opt(out->sam, CRAM_OPT_REFERENCE, ref_file);
  write_sam_header(file1,out->sam,out->header,reffasta,command,version,circular);
}

static void close_outputs(output_files *out){
  // a write error of the last, buffered data is only seen here (e.g. a full disk): it used to be
  // ignored, so the run ended with exit status 0 and a cut output file
  int failed = 0;
  for(int i=0;i<3;i++)
    if(out->fp[i] != NULL && bgzf_close(out->fp[i]) < 0)
      failed = 1;
  if(out->header)
    sam_hdr_destroy(out->header);
  if(out->sam && sam_close(out->sam) < 0)
    failed = 1;
  if(out->pool.pool)
    hts_tpool_destroy(out->pool.pool);
  free(out->fmt);
  if(failed)
    die("Could not finish writing the output files: the disk may be full, or a file size limit reached");
}

// the deamination at the ends of the molecules (-m), added up over the threads
static void print_threads_end_damage(Parsarg_for_Sampling_thread *args,int nthreads){
  if(!args[0].DoNonBiotin && !args[0].DoBiotin)
    return;
  end_damage_t sum = end_damage_t();
  for (int i = 0; i < nthreads; i++)
    add_end_damage(&sum,&args[i].EndDamage);
  print_end_damage(&sum,args[0].Meth != NULL);
}

// run the sampling threads; one thread runs in this thread
static void run_threads(Parsarg_for_Sampling_thread *args,int nthreads){
  if(nthreads==1){
    Sampling_threads(args);
    print_threads_end_damage(args,nthreads);
    return;
  }
  pthread_t *threads = new pthread_t[nthreads];
  for (int i = 0; i < nthreads; i++){
    int ret = pthread_create(&threads[i],NULL,Sampling_threads,&args[i]);
    if (ret != 0)
      die("Could not create sampling thread %d: %s",i,strerror(ret));
  }
  for (int i = 0; i < nthreads; i++)
    pthread_join(threads[i],NULL);
  delete[] threads;
  print_threads_end_damage(args,nthreads);
}

/*
  -c: the number of reads (pairs for paired-end) that gives a mean depth of coverage over the
  ref_length nucleotides simulated from, each read covering mean_length of them.
*/
static void set_reads_from_coverage(arg_struct *mypars,size_t ref_length){
  double reads = mypars->coverage*(double)ref_length/mypars->mean_length;
  if(mypars->seq_type == PE)
    reads /= 2;
  mypars->nreads = (size_t) reads;
  if(mypars->nreads == 0)
    die("A depth of coverage (-c) of %f over %zu nt gives no reads; use a larger -c, or -r",mypars->coverage,ref_length);
  fprintf(stderr,"\t-> Number of reads to be simulated %zu, based on the desired coverage (-c): %f over %zu nt\n",mypars->nreads,mypars->coverage,ref_length);
}

void simulate_reads(arg_struct *mypars){
  const output_paths paths = plan_outputs(mypars);
  // 1) the reference, with the variants of -vcf and the random ones of -mr/-v
  int bedfilesample = 0;
  fasta_sampler *reffasta = load_reference(mypars->reference,mypars->chromosomes,mypars->bed_file,mypars->mask_bed,&bedfilesample);
  // the reference nucleotides simulated from, for -c: counted before -vcf adds a copy of each
  // chromosome per allele, so -c is the depth summed over the alleles, as for the reference alone
  size_t ref_length = reffasta->seq_l_total;
  if(mypars->vcf_file){
    BedEntry *keep = NULL;
    int nkeep = 0;
    if(mypars->bed_file)
      reffasta = whole_chromosomes_of_regions(reffasta,mypars->reference,&keep,&nkeep);
    add_variants_from_vcf(reffasta,mypars->vcf_file,mypars->indiv_idx,mypars->indiv_name,paths.vcf[0] ? paths.vcf : NULL,mypars->flanking_region,&bedfilesample,&ref_length,keep,nkeep);
    free(keep);
  }
  if(mypars->coverage > 0.0)
    set_reads_from_coverage(mypars,ref_length);
  if(mypars->mutation_rate > 0.0 || mypars->ref_variations > 0)
    add_stochastic_variants(reffasta,mypars->mutation_rate,mypars->ref_variations,mypars->generations,mypars->seed,mypars->rng_type,paths.variants[0] ? paths.variants : NULL);
  if (reffasta->seqs == NULL){
    fasta_sampler_destroy(reffasta);
    return;
  }

  // the quality profiles -q1 (and -q2 for paired-end), not used with a fixed quality score (-qs), and the
  // substitution profile; before the output files are opened, so a profile that is not valid leaves no files
  mismatch_profile_t *mismatch = mypars->sub_profile != NULL ? mismatch_profile_load(mypars->sub_profile) : NULL;
  quality_profile_t *qual[2] = {NULL,NULL};
  if(mypars->qual_profile1 != NULL && mypars->fixed_qual == 0){
    qual[0] = quality_profile_load(mypars->qual_profile1,mypars->qual_offset);
    if(PE==mypars->seq_type)
      qual[1] = quality_profile_load(mypars->qual_profile2,mypars->qual_offset);
  }

  // -circ joins the end of a chromosome to its start. The regions of -bed, -bed-complement and
  // -flanking are pieces of a chromosome: joining the end of one to its own start made reads that
  // are not in the genome, so they are simulated from as linear sequences
  int sim_mode = mypars->sim_mode;
  if(sim_mode == 1 && bedfilesample){
    warn("-circ is for whole chromosomes: the regions of -bed, -bed-complement or -flanking are simulated from as linear sequences, and no read runs past the end of a region");
    sim_mode = 0;
  }

  // 2) the output files and what the sampling threads read
  if(mypars->out_format==samT || mypars->out_format==bamT || mypars->out_format==cramT)
    check_read_name_length(reffasta,bedfilesample,mypars->threads);
  output_files out;
  open_outputs(&out,paths,mypars->compress_threads,mypars->reference,reffasta,mypars->command,NGSNGS_VERSION,sim_mode);

  int no_elem = -1;
  double *frag_freq = NULL;
  int *frag_len = NULL;
  if(mypars->length_type==1){
    frag_len = new int[LENS];
    frag_freq = new double[LENS];
    fraglen_read_file(no_elem,frag_len,frag_freq,mypars->length_file);
  }

  // a poly-X tail (-p) is one nucleotide; 'F' means none
  char polynucleotide = (mypars->poly != NULL && strlen(mypars->poly) == 1) ? mypars->poly[0] : 'F';


  if(paths.indels[0])
    out.fp[2] = open_bgzf(paths.indels,"wu",mypars->compress_threads);

  // 3) the sampling threads; the reads are split evenly, the last thread takes the rest
  int nthreads = mypars->threads;
  // -meth and -udg, the same for every thread
  methylation_t meth;
  meth.fraction = mypars->meth_param[0];
  meth.delta_s = mypars->meth_param[1];
  meth.delta_d = mypars->meth_param[2];
  meth.udg = mypars->udg;
  const methylation_t *meth_ptr = (mypars->meth_given || mypars->udg) ? &meth : NULL;
  Parsarg_for_Sampling_thread *args = new Parsarg_for_Sampling_thread[nthreads];
  size_t thread_reads = (size_t) floor( mypars->nreads / (double) nthreads);
  for (int i = 0; i < nthreads; i++){
    Parsarg_for_Sampling_thread *a = &args[i];
    a->reffasta = reffasta;
    a->reads = (i < nthreads-1) ? thread_reads : mypars->nreads - thread_reads*(nthreads-1);

    // output
    a->OutputFormat = mypars->out_format;
    a->SeqType = mypars->seq_type;
    a->bgzf_fp = out.fp;
    a->SAMout = out.sam;
    a->SAMHeader = out.header;
    a->LengthData = 0;
    a->MaximumLength = SAM_READS_PER_WRITE;
    a->list_of_reads = (bam1_t**) malloc(sizeof(bam1_t*)*SAM_READS_PER_WRITE); // the bam1_t are destroyed by Sampling_threads
    for(int j=0; j<SAM_READS_PER_WRITE;j++)
      a->list_of_reads[j] = bam_init1();
    a->BufferLength = mypars->buffer_length;
    a->Align = mypars->align;

    // sampling
    a->threadno = i;
    a->totalThreads = nthreads;
    a->threadseed = mypars->seed;
    a->rng_type = mypars->rng_type;
    a->simmode = sim_mode;
    a->bedfilesample = bedfilesample;

    // quality scores and sequencing errors
    a->DoSeqErr = mypars->do_seq_err;
    a->qual_r1 = qual[0];
    a->qual_r2 = qual[1];
    a->FixedQual_r1r2 = mypars->fixed_qual;
    a->qsreadcycle = mypars->cycle_length;
    a->maxreadlength = mypars->read_cycle;

    // stochastic indels
    a->IndelFuncParam = mypars->indel_param;
    a->DoIndel = mypars->do_indel;
    a->IndelDumpFile = mypars->indel_dump;

    // deamination
    a->DoNonBiotin = mypars->do_illumina;
    a->DoBiotin = mypars->do_roche454;
    a->BriggsParam = mypars->pmd_param;
    a->Duplicates = mypars->duplicates;
    a->Meth = meth_ptr;
    a->mismatch = mismatch;

    // fragment lengths
    a->FragLen = frag_len;
    a->FragFreq = frag_freq;
    a->No_Len_Val = no_elem;
    a->FixedSize = mypars->frag_length;
    a->distparam1 = mypars->length_par1;
    a->distparam2 = mypars->length_par2;
    a->LengthType = mypars->length_type;
    a->lowerlimit = mypars->lower_limit;

    // adapters and poly-X tail
    a->AddAdapt = mypars->add_adapter;
    a->Adapter_1 = mypars->adapter1;
    a->Adapter_2 = mypars->adapter2;
    a->PolyNt = polynucleotide;
  }
  run_threads(args,nthreads);

  // 4) clean up
  close_outputs(&out);
  fasta_sampler_destroy(reffasta);
  for(int i=0;i<nthreads;i++)
    free(args[i].list_of_reads);
  delete[] args;
  quality_profile_free(qual[0]);
  quality_profile_free(qual[1]);
  delete[] frag_freq;
  delete[] frag_len;
  mismatch_profile_free(mismatch);
  fflush(stderr);
}
