#include <htslib/sam.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <htslib/thread_pool.h>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <ctime>

#include <pthread.h>

#include "mrand.h"
#include "NtSubModels.h"
#include "RandSampling.h"
#include "fraglen.h"
#include "sampling.h"
#include "sample_qscores.h"
#include "NGSNGS_cli.h"
#include "fasta_sampler.h"
#include "vcf_cirkus.h"
#include "NGSNGS_misc.h"
#include "thread_generation.h"

// room for an output name given with -o, -DumpVCF, -DumpVar, -Dumpm3 or -DumpIndel plus its suffix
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

// the nucleotide quality profiles (-q1/-q2) for read 1 and read 2
struct quality_profiles{
  ransampl_ws ***dist[2];  // NULL if not used
  int cycles[2];           // number of cycles in each profile, to free dist
  char nt_qual[2][1024];
  double err[2][1024];
};

/*
  The reference to simulate from: the whole genome, the chromosomes of -chr, the regions of -bed
  or everything but the regions of -bed-complement. bedfilesample is set if the sequences are
  regions, so the read names get the coordinates of the region.
*/
static fasta_sampler *load_reference(const char *refSseq,const char *Specific_Chr,const char *BedFile,int MaskBed,int *bedfilesample){
  time_t t_ref = time(NULL);
  fasta_sampler *reffasta;
  if(Specific_Chr != NULL && BedFile != NULL)
    die("-chr cannot be combined with -bed or -bed-complement"); // also rejected by getpars

  if(BedFile == NULL && Specific_Chr == NULL){
    reffasta = fasta_sampler_alloc_full(refSseq);
    fprintf(stderr,"\t-> Allocated memory for full genome with %d chromosomes/contigs/scaffolds from input reference genome (-i) with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  else if(BedFile == NULL){
    reffasta = fasta_sampler_alloc_subset(refSseq,Specific_Chr);
    fprintf(stderr,"\t-> Allocated memory for subset (-chr) of the input reference genome (-i) with %d chromosomes/contigs/scaffolds with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  else if(MaskBed == 0){
    reffasta = fasta_sampler_alloc_bedentry(refSseq,BedFile);
    *bedfilesample = 1;
    fprintf(stderr,"\t-> Allocated memory for regions of interest (-bed) from the input reference genome (-i) with %d chromosomes/contigs/scaffolds with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  else{
    reffasta = fasta_sampler_alloc_maskbedentry(refSseq,BedFile);
    *bedfilesample = 1;
    fprintf(stderr,"\t-> Allocated memory masking regions (-bed-complement) within the genome from the input reference genome (-i) with a total of %d chromosomes/contigs/scaffolds with the full length %zu nt\n",reffasta->nref,reffasta->seq_l_total);
  }
  fprintf(stderr, "\t-> Done reading in the reference file, walltime used =  %.2f sec\n", (float)(time(NULL) - t_ref));
  return reffasta;
}

/*
  The alleles of an individual in a vcf/bcf file (-vcf). -DumpVCF writes the whole chromosomes
  of each allele; with -flanking N only the regions N nt around the variants are kept.
*/
static void add_variants_from_vcf(fasta_sampler *reffasta,const char *VariantFile,int HeaderIndivIdx,const char *NameIndiv,
                                  const char *VCFfileDump,long flankingregion,int *bedfilesample){
  time_t t_vcf = time(NULL);
  add_vcf_variants(reffasta,VariantFile,HeaderIndivIdx,NameIndiv,flankingregion);
  if(VCFfileDump!=NULL){
    char dumpfile[FILE_NAME_MAX];
    file_name(dumpfile,sizeof(dumpfile),VCFfileDump,".fa");
    dump_internal(reffasta,dumpfile);
  }
  if(flankingregion >= 0){
    // read names in the coordinates of each allele, as for -bed
    fasta_sampler_keep_regions(reffasta);
    *bedfilesample = 1;
    fprintf(stderr,"\t-> Kept %d regions of %ld nt on each side of the variants (-flanking) with the full length %zu nt\n",reffasta->nref,flankingregion,reffasta->seq_l_total);
  }
  fprintf(stderr, "\t-> Done adding variants from variant calling format, walltime used =  %.2f sec\n", (float)(time(NULL) - t_vcf));
}

/*
  Random substitutions in the reference: a mutation rate per generation (-mr, -g) or a fixed
  number (-v). Positions that are N are skipped. -DumpVar writes them to <prefix>.txt.
*/
static void add_stochastic_variants(fasta_sampler *reffasta,double mutationrate,size_t referencevariations,int generations,
                                    int seed,int RandMacro,const char *VariationfileDump){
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
  if(VariationfileDump!=NULL){
    char vardumpfile[FILE_NAME_MAX];
    file_name(vardumpfile,sizeof(vardumpfile),VariationfileDump,".txt");
    dump_fp = bgzf_open(vardumpfile,"wu");
    if (!dump_fp)
      die("Could not open output file '%s' for writing",vardumpfile);
    bgzf_mt(dump_fp,2,256);
  }

  mrand_t *mutation_rand = mrand_alloc(RandMacro,seed);
  for (size_t i = 0; i < num_variations;){
    int chr_idx = 0;
    if(reffasta->nref>1){
      // fixed draw order, see sample() in fasta_sampler.cpp
      double r2 = mrand_pop(mutation_rand);
      double r1 = mrand_pop(mutation_rand);
      chr_idx = ransampl_draw2(reffasta->ws,r1,r2);
    }

    // uniform position in [0, seqs_l); uses the upper bits of the generator and avoids
    // the modulo bias of (rand % len). min() guards against u*len rounding up to len.
    size_t chr_len = (size_t) reffasta->seqs_l[chr_idx];
    size_t pos = std::min((size_t)(mrand_pop(mutation_rand) * chr_len), chr_len-1);

    char previous = reffasta->seqs[chr_idx][pos];
    if (previous == 'N' || previous == 'n')
      continue;
    char altered = bases[(int)(mrand_pop(mutation_rand)*4)];
    while(previous == altered)
      altered = bases[(int)(mrand_pop(mutation_rand)*4)];
    reffasta->seqs[chr_idx][pos] = altered;
    i++;
    if(dump_fp != NULL)
      ksprintf(&dump,"%s\t%zu\t%c\t%c\n",reffasta->seqs_names[chr_idx],pos,previous,altered);
  }
  mrand_destroy(mutation_rand);

  if(dump_fp != NULL){
    if (dump.l > 0)
      write_bgzf_or_die(dump_fp,dump.s,dump.l);
    bgzf_close(dump_fp);
  }
  free(dump.s);
  fprintf(stderr, "\t-> Done adding %zu stochastic variants to reference genome, walltime used =  %.2f sec\n", num_variations,(float)(time(NULL) - t_mutation));
}

// file name extension and htslib open mode of an output format; aligned is set for sam/bam/cram
static void output_format(outputformat_e OutputFormat,const char **ext,const char **mode,int *aligned){
  *aligned = 0;
  switch(OutputFormat){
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

static BGZF *open_bgzf(const char *filename,const char *mode,int threads){
  BGZF *fp = bgzf_open(filename,mode);
  if(fp == NULL)
    die("Could not open output file '%s' for writing",filename);
  bgzf_mt(fp,threads,256);
  return fp;
}

static void write_sam_header(const char *outfile_nam,samFile *outfile,sam_hdr_t *header,fasta_sampler *fs,char CommandArray[LENS],const char* version){
  // Creates a header for the bamfile. The header is initialized before the function is called //
  
  char genome_len_buf[1024];
  sam_hdr_add_line(header, "HD", "VN",version, "SO", "unsorted", NULL);
  for(int i=0;i<fs->nref;i++){
    snprintf(genome_len_buf,1024,"%d", fs->seqs_l[i]);
    
    // reference part of the header, int r variable ensures the header is added
    if (sam_hdr_add_line(header, "SQ", "SN", fs->seqs_names[i], "LN", genome_len_buf, NULL) < 0)
      die("Could not add %s to the header of %s",fs->seqs_names[i],outfile_nam);
  }
  // Adding PG tag specifying the command used for simulations
  if (sam_hdr_add_pg(header,"NGSNGS","VN",version,"CL",CommandArray,NULL) < 0)
    die("Could not add the @PG line to the header of %s",outfile_nam);
  // saving the header to the file
  if (sam_hdr_write(outfile, header) < 0)
    die("Could not write the header to %s",outfile_nam);
}

/*
  Open the output files: <prefix>.<ext> for single-end and sam/bam/cram, <prefix>_R1.<ext> and
  <prefix>_R2.<ext> for paired-end fasta/fastq, and <IndelDumpFile>.txt for -DumpIndel.
*/
static void open_outputs(output_files *out,const char *OutputName,outputformat_e OutputFormat,seqtype_e SeqType,int threadwriteno,
                         const char *refSseq,fasta_sampler *reffasta,char CommandArray[LENS],const char *version){
  memset(out,0,sizeof(*out));
  const char *ext, *mode;
  int aligned;
  output_format(OutputFormat,&ext,&mode,&aligned);

  char suffix[32];
  snprintf(suffix,sizeof(suffix),"%s%s",(SeqType==PE && !aligned) ? "_R1" : "",ext);
  char file1[FILE_NAME_MAX];
  file_name(file1,sizeof(file1),OutputName,suffix);
  fprintf(stderr,"\t-> File output name is %s\n",file1);

  if(!aligned){
    out->fp[0] = open_bgzf(file1,mode,threadwriteno);
    if(PE==SeqType){
      char file2[FILE_NAME_MAX];
      snprintf(suffix,sizeof(suffix),"_R2%s",ext);
      file_name(file2,sizeof(file2),OutputName,suffix);
      out->fp[1] = open_bgzf(file2,mode,threadwriteno);
    }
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
  hts_set_opt(out->sam, CRAM_OPT_REFERENCE, refSseq);
  write_sam_header(file1,out->sam,out->header,reffasta,CommandArray,version);
}

static void close_outputs(output_files *out){
  for(int i=0;i<3;i++)
    if(out->fp[i] != NULL)
      bgzf_close(out->fp[i]);
  if(out->header)
    sam_hdr_destroy(out->header);
  if(out->sam)
    sam_close(out->sam);
  if(out->pool.pool)
    hts_tpool_destroy(out->pool.pool);
  free(out->fmt);
}

// the quality profiles -q1 (and -q2 for paired-end); not used with a fixed quality score (-qs)
static void load_quality(quality_profiles *q,const char *QualStringFlag,const char *QualProfile1,const char *QualProfile2,
                         int FixedQual,seqtype_e SeqType,int qualstringoffset){
  q->dist[0] = q->dist[1] = NULL;
  q->cycles[0] = q->cycles[1] = 0;
  if(strcasecmp("true",QualStringFlag)!=0 || QualProfile1 == NULL || FixedQual != 0)
    return;
  q->dist[0] = ReadQuality(q->nt_qual[0],q->err[0],qualstringoffset,QualProfile1,q->cycles[0]);
  if(PE==SeqType)
    q->dist[1] = ReadQuality(q->nt_qual[1],q->err[1],qualstringoffset,QualProfile2,q->cycles[1]);
}

static void free_quality(quality_profiles *q){
  for(int r=0;r<2;r++){
    if(q->dist[r] == NULL)
      continue;
    for(int base=0;base<5;base++){
      for(int pos=0;pos<q->cycles[r];pos++)
        ransampl_free(q->dist[r][base][pos]);
      delete[] q->dist[r][base];
    }
    delete[] q->dist[r];
  }
}

// the misincorporation frequencies of -mf or -m3 (a metaDMG bdamage.gz file); -Dumpm3 writes -m3 converted
static double *load_mismatch(const char *SubProfile,const char *MisMatchMatrix,const char *M3outname,int *cyclelength){
  double *freq = new double[LENS];
  int numElements = 0;
  *cyclelength = 0;
  if (SubProfile != NULL)
    MisMatchFileArray(freq,SubProfile,*cyclelength,numElements);
  if (MisMatchMatrix != NULL){
    char dumpM3[FILE_NAME_MAX];
    const char *dumpM3full = NULL;
    if(M3outname!=NULL){
      file_name(dumpM3,sizeof(dumpM3),M3outname,".txt");
      dumpM3full = dumpM3;
    }
    MisMatchMetaFileArray(freq,MisMatchMatrix,*cyclelength,numElements,dumpM3full);
  }
  return freq;
}

// run the sampling threads; one thread runs in this thread
static void run_threads(Parsarg_for_Sampling_thread *args,int nthreads){
  if(nthreads==1){
    Sampling_threads(args);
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
}

void simulate_reads(const char* version,char CommandArray[LENS],int thread_no,int threadwriteno,size_t BufferLength,
                        const char* refSseq,const char* Specific_Chr,int seed,int RandMacro,
                        const char* OutputName,outputformat_e OutputFormat,int Align,seqtype_e SeqType,int simmode,size_t reads,long flankingregion, const char* BedFile, int MaskBed,
                        const char* Sizefile,int FixedSize,int SizeDistType, double val1, double val2,int Lowerlimit,
                        int AddAdapt,const char* Adapter_1,const char* Adapter_2,const char* Polynt,
                        int DoSeqErr,const char* QualStringFlag,int qualstringoffset,const char* QualProfile1,const char* QualProfile2,int FixedQual,int readcycle,int readcycle_fix,
                        int doMisMatchErr,const char* SubProfile,const char* MisMatchMatrix,const char* M3outname,
                        float BriggsParam[4],int DoNonBiotin,int DoBiotin,int Duplicates,
                        double mutationrate, size_t referencevariations, int generations,char* VariationfileDump,
                        const char *VariantFile,int HeaderIndivIdx,const char* NameIndiv,const char* VCFfileDump,
                        float IndelFuncParam[4],int DoIndel,const char* IndelDumpFile){
  // 1) the reference, with the variants of -vcf and the random ones of -mr/-v
  int bedfilesample = 0;
  fasta_sampler *reffasta = load_reference(refSseq,Specific_Chr,BedFile,MaskBed,&bedfilesample);
  if(VariantFile)
    add_variants_from_vcf(reffasta,VariantFile,HeaderIndivIdx,NameIndiv,VCFfileDump,flankingregion,&bedfilesample);
  if(mutationrate > 0.0 || referencevariations > 0)
    add_stochastic_variants(reffasta,mutationrate,referencevariations,generations,seed,RandMacro,VariationfileDump);
  if (reffasta->seqs == NULL){
    fasta_sampler_destroy(reffasta);
    return;
  }

  // 2) the output files and what the sampling threads read
  output_files out;
  open_outputs(&out,OutputName,OutputFormat,SeqType,threadwriteno,refSseq,reffasta,CommandArray,version);

  int no_elem = -1;
  double *Frag_freq = NULL;
  int *Frag_len = NULL;
  if(SizeDistType==1){
    Frag_len = new int[LENS];
    Frag_freq = new double[LENS];
    fraglen_read_file(no_elem,Frag_len,Frag_freq,Sizefile);
  }

  quality_profiles qual;
  load_quality(&qual,QualStringFlag,QualProfile1,QualProfile2,FixedQual,SeqType,qualstringoffset);

  // a poly-X tail (-p) is one nucleotide; 'F' means none
  char polynucleotide = (Polynt != NULL && strlen(Polynt) == 1) ? Polynt[0] : 'F';

  int mismatchcyclelength;
  double *MisMatchFreqArray = load_mismatch(SubProfile,MisMatchMatrix,M3outname,&mismatchcyclelength);

  if(IndelDumpFile!=NULL){
    char IndelFile[FILE_NAME_MAX];
    file_name(IndelFile,sizeof(IndelFile),IndelDumpFile,".txt");
    out.fp[2] = open_bgzf(IndelFile,"wu",threadwriteno);
  }

  // 3) the sampling threads; the reads are split evenly, the last thread takes the rest
  int nthreads = thread_no;
  Parsarg_for_Sampling_thread *args = new Parsarg_for_Sampling_thread[nthreads];
  size_t ThreadReads = (size_t) floor( reads / (double) nthreads);
  for (int i = 0; i < nthreads; i++){
    Parsarg_for_Sampling_thread *a = &args[i];
    a->reffasta = reffasta;
    a->reads = (i < nthreads-1) ? ThreadReads : reads - ThreadReads*(nthreads-1);

    // output
    a->OutputFormat = OutputFormat;
    a->SeqType = SeqType;
    a->bgzf_fp = out.fp;
    a->SAMout = out.sam;
    a->SAMHeader = out.header;
    a->LengthData = 0;
    a->MaximumLength = SAM_READS_PER_WRITE;
    a->list_of_reads = (bam1_t**) malloc(sizeof(bam1_t*)*SAM_READS_PER_WRITE); // the bam1_t are destroyed by Sampling_threads
    for(int j=0; j<SAM_READS_PER_WRITE;j++)
      a->list_of_reads[j] = bam_init1();
    a->BufferLength = BufferLength;
    a->Align = Align;

    // sampling
    a->threadno = i;
    a->totalThreads = nthreads;
    a->threadseed = seed;
    a->rng_type = RandMacro;
    a->simmode = simmode;
    a->bedfilesample = bedfilesample;

    // quality scores and sequencing errors
    a->QualFlag = QualStringFlag;
    a->DoSeqErr = DoSeqErr;
    a->NtQual_r1 = qual.nt_qual[0];
    a->NtQual_r2 = qual.nt_qual[1];
    a->QualDist_r1 = qual.dist[0];
    a->QualDist_r2 = qual.dist[1];
    a->NtErr_r1 = qual.err[0];
    a->NtErr_r2 = qual.err[1];
    a->FixedQual_r1r2 = FixedQual;
    a->qsreadcycle = readcycle_fix;
    a->maxreadlength = readcycle;

    // stochastic indels
    a->IndelFuncParam = IndelFuncParam;
    a->DoIndel = DoIndel;
    a->IndelDumpFile = IndelDumpFile;

    // deamination
    a->DoNonBiotin = DoNonBiotin;
    a->DoBiotin = DoBiotin;
    a->BriggsParam = BriggsParam;
    a->Duplicates = Duplicates;
    a->MisMatch = MisMatchFreqArray;
    a->doMisMatchErr = doMisMatchErr;
    a->MisLength = mismatchcyclelength;

    // fragment lengths
    a->FragLen = Frag_len;
    a->FragFreq = Frag_freq;
    a->No_Len_Val = no_elem;
    a->FixedSize = FixedSize;
    a->distparam1 = val1;
    a->distparam2 = val2;
    a->LengthType = SizeDistType;
    a->lowerlimit = Lowerlimit;

    // adapters and poly-X tail
    a->AddAdapt = AddAdapt;
    a->Adapter_1 = Adapter_1;
    a->Adapter_2 = Adapter_2;
    a->PolyNt = polynucleotide;
  }
  run_threads(args,nthreads);

  // 4) clean up
  close_outputs(&out);
  fasta_sampler_destroy(reffasta);
  for(int i=0;i<nthreads;i++)
    free(args[i].list_of_reads);
  delete[] args;
  free_quality(&qual);
  delete[] Frag_freq;
  delete[] Frag_len;
  delete[] MisMatchFreqArray;
  fflush(stderr);
}
