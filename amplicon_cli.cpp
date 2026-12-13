#include <htslib/kstring.h>
#include "amplicon_cli.h"
#include <cstdio>
#include "NGSNGS_misc.h"
#include <cstring>
#include <cstdlib>
#include <iostream>
#include <cassert>

argStruct *amplicongetpars(int argc,char ** argv){
  argStruct *mypars = new argStruct;

  mypars->Amplicon_in_pars = NULL;
  mypars->Amplicon_out_pars = NULL;
  mypars->BriggsBiotin = NULL;
  mypars->BriggsIllumina = 0;
  mypars->Threads = 1;
  mypars->SeedArg = draw_seed();
  mypars->Seed = mypars->SeedArg*1000;
  mypars->SeedGiven = 0;
  mypars->rng_type = -1;
  // 3) misincorporation matrix
  mypars->SubProfile = NULL;
  mypars->Indel = NULL;

  //quality
  mypars->fixqual = 0;
  mypars->DoSeqErr = 1;
  mypars->QualProfile = NULL;
  
  mypars->OutFormat = unknownT;
  
  mypars->CommandRun = NULL;
  kstring_t kstr;kstr.s=NULL;kstr.l=kstr.m=0;
  for(int i=0;i<argc;i++)
    ksprintf(&kstr,"%s ",argv[i]);
  mypars->CommandRun = kstr.s;

  ++argv;
  while(*argv){
    if(strcasecmp("-f",*argv)==0 || strcasecmp("--format",*argv)==0){
      char *tok = option_value(argv);
      if(strcasecmp("fa",tok)==0 || strcasecmp("fasta",tok)==0)
	      mypars->OutFormat = faT;
      if(strcasecmp("fa.gz",tok)==0 || strcasecmp("fasta.gz",tok)==0)
	      mypars->OutFormat = fagzT;
      if(strcasecmp("fq",tok)==0 || strcasecmp("fastq",tok)==0)
	      mypars->OutFormat = fqT;
      if(strcasecmp("fq.gz",tok)==0 || strcasecmp("fastq.gz",tok)==0)
	      mypars->OutFormat = fqgzT;
      if(strcasecmp("sam",tok)==0)
	      mypars->OutFormat = samT;
      if(strcasecmp("bam",tok)==0)
	      mypars->OutFormat = bamT;
      if(mypars->OutFormat==unknownT){
        die("Output format not recognized, provide -f | --format : <fa, fa.gz, fq, fq.gz, sam, bam, cram>.");
      }
    }
    else if(strcasecmp("-a",*argv)==0 || strcasecmp("--amplicon",*argv)==0){
      mypars->Amplicon_in_pars = strdup(option_value(argv));
    }
    else if(strcasecmp("-o",*argv)==0 || strcasecmp("--output",*argv)==0){
      mypars->Amplicon_out_pars = strdup(option_value(argv));
    }
    else if(strcasecmp("-m",*argv)==0 || strcasecmp("--model",*argv)==0){
      char *tok = option_value(argv);
      char* ModelString = strdup(tok);
      char* BriggsModel = strtok(ModelString,",");
      char* Params = strtok(NULL,"");
      if(BriggsModel == NULL || Params == NULL)
        die("-m/--model expects <model>,nv,Lambda,Delta_s,Delta_d, e.g. -m Illumina,0.024,0.36,0.68,0.0097; got: %s",tok);
      // the model names of ngsngs; b/briggs and b7/briggs07 are those used up to v0.9.2.2
      if(strcasecmp("Illumina",BriggsModel)==0 || strcasecmp("nonbiotin",BriggsModel)==0 ||
         strcasecmp("b",BriggsModel)==0 || strcasecmp("briggs",BriggsModel)==0)
        mypars->BriggsIllumina = 1;
      else if(strcasecmp("Roche454",BriggsModel)==0 || strcasecmp("biotin",BriggsModel)==0 ||
              strcasecmp("b7",BriggsModel)==0 || strcasecmp("briggs07",BriggsModel)==0)
        mypars->BriggsIllumina = 0;
      else
        die("Unknown model for -m/--model: %s (use Illumina/nonbiotin or Roche454/biotin)",BriggsModel);
      float checked[4];
      parse_four_numbers("-m/--model","nv,Lambda,Delta_s,Delta_d after the model name",Params,checked);
      check_briggs_params(checked);
      free(mypars->BriggsBiotin);
      mypars->BriggsBiotin = strdup(Params);
      free(ModelString);
    }
    else if(strcasecmp("-t",*argv)==0 || strcasecmp("--threads",*argv)==0){
      const char *val = option_value(argv);
      char *end = NULL;
      long t = strtol(val,&end,10);
      if(end == val || *end != '\0' || t < 1 || t > 1000)
        die("-t/--threads must be a number of threads from 1 to 1000, not '%s'",val);
      mypars->Threads = (int) t;
    }
    else if(strcasecmp("-s",*argv)==0 || strcasecmp("--seed",*argv)==0){
      mypars->SeedArg = parse_seed(option_value(argv));
      mypars->Seed = mypars->SeedArg*1000;
      mypars->SeedGiven = 1;
    }
    else if(strcasecmp("-mf",*argv)==0 || strcasecmp("--mismatch",*argv)==0){
      mypars->SubProfile = strdup(option_value(argv));
    }
    else if(strcasecmp("-indel",*argv)==0){
      mypars->Indel = strdup(option_value(argv));
      float checked[4];
      parse_four_numbers("-indel","InsProb,DelProb,InsParam,DelParam",mypars->Indel,checked);
      check_indel_params(checked);
    }
    else if(strcasecmp("-rng",*argv)==0 || strcasecmp("--rand",*argv)==0){
      mypars->rng_type = parse_rng(option_value(argv));
    }
    else if(strcasecmp("-qs",*argv)==0 || strcasecmp("--qualityscore",*argv)==0){
      mypars->fixqual = parse_fixed_quality(option_value(argv));
    }
    else if(strcasecmp("-ne",*argv)==0 || strcasecmp("--noerror",*argv)==0){
      mypars->DoSeqErr = 0;//"F";
    }
    else if(strcasecmp("-q",*argv)==0 || strcasecmp("--quality",*argv)==0){
      mypars->QualProfile = strdup(option_value(argv));
    }
    else{
      fprintf(stderr,"unrecognized input option %s, see help page\n\n",*(argv));
      exit(1);
    }
    ++argv;
  }
  return mypars;
}

void amplicongetpars_destroy(argStruct *mypars){
  free(mypars->CommandRun);
  free(mypars->BriggsBiotin);
  free(mypars->SubProfile);
  free(mypars->Indel);
  free(mypars->QualProfile);
  delete mypars;
}

int amplicon_help_page(FILE *fp){
  fprintf(fp,"Next Generation Simulator for Next Generation Sequencing Data Amplicon simulation - adding nucleotide alterations to existing empirical data\n\n");
  fprintf(fp,"Usage\n./amplicon [options] --amplicon <InputSequenceFile> --output <AmpliconOutput>\n");
  fprintf(fp,"-h | --help: \t Print help page.\n");
  fprintf(fp,"\nRequired: \n");
  fprintf(fp,"-a | --amplicon: \t Input file of reads: fasta or fastq (also gzipped), sam or bam.\n");
  fprintf(fp,"-o | --output: \t\t Prefix for the output sequence file with nucleotide alterations.\n");
  fprintf(fp,"\nOptional: \n");
  fprintf(fp,"-f   | --format: \t File format of the simulated amplicon file which can be used for file conversion, default = the format of the input file\n");
  fprintf(fp,"\t Nucleotide sequence w. different compression levels. \n\t\t <fa||fasta> \n\t\t <fa.gz||fasta.gz>\t\n"); 
  fprintf(fp,"\t Nucleotide sequence with corresponding quality score w. different compression levels. \n\t\t <fq||fastq> \n\t\t <fq.gz||fastq.gz>\t\n"); 
  fprintf(fp,"\t Sequence Alignment Map w. different compression levels. \n\t\t <sam||bam>\n"); 
  fprintf(fp,"-t   | --threads: \t Number of threads, default = 1. The reads are the same for any number of threads; with more than one they can come out in another order.\n");
  fprintf(fp,"-s   | --seed: \t\t Random seed, default = drawn from the time and the process ID; it is printed and put in the @PG line of sam/bam output.\n");
  fprintf(fp,"-rng | --rand: \t\t Pseudo-random number generator, default = 5 (xoshiro256+).\n");
  fprintf(fp,"\t <0,1,2,3,4,5> \n"); 
  fprintf(fp,"\t 0 :  \t drand48_r, default for linux or unix, not available for MacOS.\n"); 
  fprintf(fp,"\t 1 :  \t std::default_random_engine, depends on the C++ library.\n"); 
  fprintf(fp,"\t 2 :  \t rand_r\n"); 
  fprintf(fp,"\t 3 :  \t erand48, default for MacOS.\n"); 
  fprintf(fp,"\t 4 :  \t Ran from Numerical Recipes.\n"); 
  fprintf(fp,"\t 5 :  \t xoshiro256+, the fastest, and the same on every platform.\n"); 
  fprintf(fp,"\nSequencing errors: \n\n");
  fprintf(fp,"\t-q  | --quality: \t\t Read Quality profile to simulate nucleotide quality scores for fasta input file to generate fastq output.\n");
  fprintf(fp,"\t-qs | --qualityscore: \t\t Simulate a fixed nucleotide quality score for fasta input file to generate fastq output, from 1 to 93; also the quality of sam/bam reads without qualities (QUAL *) in fastq output.\n");
  fprintf(fp,"\t-ne  | --noerror: \t\t Disabling the sequencing error substitutions based on nucleotide qualities from the provided quality profile -q or fixed score -qs.\n");
  fprintf(fp,"\nPostmortem damage (PMD) - Deamination: \n\n");
  fprintf(fp,"-m   | --model: \t Deamination model.\n");
  fprintf(fp,"\t <Illumina,nv,Lambda,Delta_s,Delta_d> || <Roche454,nv,Lambda,Delta_s,Delta_d> \t Parameters for the damage patterns using the Briggs model.\n");
  fprintf(fp,"\t The names nonbiotin, biotin, b|briggs and b7|briggs07 are also accepted.\n");
  fprintf(fp,"\t The models are those of ngsngs; each read is taken to be a whole molecule.\n");
  fprintf(fp,"\t nv: Nick rate per site. \n \t Lambda: Geometric distribution parameter for overhang length.\n \t Delta_s: PMD rate in single-strand regions.\n \t Delta_d: PMD rate in double-strand regions.\n");
  fprintf(fp,"\t e.g -m Illumina,0.024,0.36,0.68,0.0097\n\n");  
  fprintf(fp,"\nStochastic Variations: \n\n");
  fprintf(fp,"-indel: \t\t Input probabilities and lambda values for a geometric distribution randomly generating insertions and deletions of a random length.\n");
  fprintf(fp,"\t <InsProb,DelProb,InsParam,DelParam> \t \n");
  fprintf(fp,"\t InsProb and DelProb are rates per base; the lengths are geometric with InsParam and DelParam. All four are from 0 to 1. sam/bam output has the indels in the CIGAR.\n");
  fprintf(fp,"\t Indels \t-indel 0.05,0.1,0.1,0.2 \n");
  fprintf(fp,"\t Insertions \t-indel 0.05,0.0,0.1,0.0 \n");
  fprintf(fp,"\t Deletions \t-indel 0.0,0.5,0.0,0.9 \n");
  fprintf(fp,"\nNucleotide Alterations: \n\n");
  fprintf(fp,"-mf  | --mismatch: \t Nucleotide substitution frequency file.\n");

  fprintf(fp,"\nExample\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -m Illumina,0.024,0.36,0.68,0.0097 --format fq.gz --output Amplicon_deamination\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -indel 0.05,0.1,0.1,0.2 --output Amplicon_indel\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.fa.gz --format fq -q data/quality/acc_freq_l150_r1.txt.gz --output Amplicon_seqerr\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.bam -mf data/damage/misincorporation.txt.gz --format fa.gz --output Amplicon_mismatch\n");
  return 0;
}
