#include <htslib/kstring.h>
#include "NGSNGS_cli.h"
#include <cstdio>
#include "NGSNGS_misc.h"
#include <cstring>
#include <cstdlib>
#include <iostream>
#include "version.h"
#include <cassert>

// parse exactly four comma separated numbers, e.g. 0.024,0.36,0.68,0.0097 for -m;
// anything else (too few or too many numbers, or text) is an error
static void parse_four_numbers(const char *opt,const char *what,const char *str,float out[4]){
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

argStruct *getpars(int argc,char ** argv){
  argStruct *mypars = new argStruct;
  mypars->SamplThreads = 1;
  mypars->CompressThreads = 1;
  int compress_t_y_n = 0; // set to no pr default
  int flanking_given = 0; // -flanking seen on the command line

  // Simulation mode
  mypars->simmode = 0;

  // generating strings for which the simulated reads will be contained
  mypars->nreads = 0;
  mypars->coverage = 0.0;
  mypars->KstrBuf=30000000;

  // The output format, output files, and structural elements for SAM outputs
  mypars->OutFormat = unknownT;
  mypars->OutName = NULL;
  mypars->VCFDumpFile = NULL;
  mypars->IndelDumpFile = NULL;
  mypars->HeaderIndiv=-1;
  mypars->NameIndiv = NULL;
  mypars->Align=1;

  // Thread generation and sampling specific information
  mypars->Chromosomes = NULL;
  mypars->Reference = NULL;
  mypars->seq_type = unknownTT;
  mypars->Glob_seed = (int) time(NULL);
  mypars->Glob_seed_binary = 0;
  mypars->rng_type = -1;
  mypars->BedFile = NULL;
  mypars->flankingregion = -1; // -1: the whole genome; N >= 0 with -vcf: only N nt on each side of the variants
  mypars->MaskBed = 0;

  // Sequence alteration models
  // 1) nucleotide quality score and sequencing errors,  
  mypars->QualProfile1 = NULL;
  mypars->QualProfile2 = NULL;
  mypars->FixedQual = 0;
  mypars->DoSeqErr = 1;

  // 2) briggs model
  mypars->PMD_NonBiotin = NULL;
  mypars->PMD_Biotin = NULL;
  for(int i=0;i<4;i++){ mypars->PMDParam[i] = 0; mypars->IndelParam[i] = 0; }
  mypars->Duplicates = 1;
  
  // 3) misincorporation matrix
  mypars->SubProfile = NULL;
  mypars->MisMatchMatrix_bdam = NULL;
  mypars->M3outname = NULL;
  // 4) Bcf file and variation incorporation
  mypars->vcffile = NULL;

  // 5) random variations to the reference genome
  mypars->mutationrate = 0.0;
  mypars->generations = 1;
  mypars->referencevariations = 0;
  mypars->VariantDumpFile = NULL;
  
  // Fragment lengths
  mypars->CycleLength = 0; 
  mypars->LowerLimit=30;
  mypars->Length = 0;
  mypars->LengthFile = NULL;
  mypars->LengthDist = NULL;

  // Additional information for sequence reads
  mypars->Adapter1 = NULL;
  mypars->Adapter2 = NULL;
  mypars->Poly = NULL;

  mypars->Indel = NULL;

  mypars->CommandRun = NULL;
  kstring_t kstr;kstr.s=NULL;kstr.l=kstr.m=0;
  for(int i=0;i<argc;i++)
    ksprintf(&kstr,"%s ",argv[i]);
  mypars->CommandRun = kstr.s;

  ++argv;
  while(*argv){
    if(strcasecmp("-f",*argv)==0 || strcasecmp("--format",*argv)==0){
      ++argv;
      char *tok = *argv;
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
      if(strcasecmp("cram",tok)==0)
	      mypars->OutFormat = cramT;
      if(mypars->OutFormat==unknownT){
        die("Output format not recognized, provide -f | --format : <fa, fa.gz, fq, fq.gz, sam, bam, cram>.");
      }
    }
    else if(strcasecmp("-i",*argv)==0 || strcasecmp("--input",*argv)==0){
      mypars->Reference = strdup(*(++argv));
    }
    else if(strcasecmp("-vcf",*argv)==0 || strcasecmp("-bcf",*argv)==0){
      mypars->vcffile = strdup(*(++argv));
    }
    else if(strcasecmp("-t",*argv)==0 || strcasecmp("--threads",*argv)==0){
      mypars->SamplThreads = atoi(*(++argv));
      if (mypars->SamplThreads < 1){die("Unable to utilize the provided number of threads, use integers above 0.");}
    }
    else if(strcasecmp("-t2",*argv)==0 || strcasecmp("--threads2",*argv)==0){
      compress_t_y_n = 1; //yes the compression are using the threads
      mypars->CompressThreads = atoi(*(++argv));
      if (mypars->CompressThreads < 0){die("Unable to utilize the provided number of threads, use integers above 0.");}
    }
    else if(strcasecmp("-r",*argv)==0 || strcasecmp("--reads",*argv)==0){
      mypars->nreads = atol(*(++argv));
      if (mypars->nreads <= 0){die("Unable to utilize the desired number of reads to simulate (-r), use integers above 0.");}
    }
    else if(strcasecmp("-bl",*argv)==0 || strcasecmp("--bufferlength",*argv)==0){
      mypars->KstrBuf = atol(*(++argv));
    }
    else if(strcasecmp("-c",*argv)==0 || strcasecmp("--coverage",*argv)==0){
      mypars->coverage = atof(*(++argv));
      if (mypars->coverage <= 0.0){die("Unable to utilize the desired number for depth of coverage (-c), use values above 0.");}
    }
    else if(strcasecmp("-o",*argv)==0 || strcasecmp("--output",*argv)==0){
      mypars->OutName = strdup(*(++argv));
    }
    else if(strcasecmp("-s",*argv)==0 || strcasecmp("--seed",*argv)==0){
      mypars->Glob_seed = atoi(*(++argv))*1000;
      mypars->Glob_seed_binary = 1;
    }
    else if(strcasecmp("-seq",*argv)==0 || strcasecmp("--sequencing",*argv)==0){
      char * tok = *(++argv);
      
      if(strcasecmp("SE",tok)==0 || strcasecmp("se",tok)==0 || strcasecmp("single",tok)==0 || strcasecmp("single-end",tok)==0)
	      mypars->seq_type = SE;
      else if(strcasecmp("PE",tok)==0 || strcasecmp("pe",tok)==0 || strcasecmp("paired",tok)==0 || strcasecmp("paired-end",tok)==0)
	      mypars->seq_type = PE;
      else if(mypars->seq_type==unknownTT)
	      die("Sequence type not recognized. provide either SE (single-end) or PE (paired-end).");
    }
    else if(strcasecmp("-a1",*argv)==0 || strcasecmp("--adapter1",*argv)==0){
      mypars->Adapter1 = strdup(*(++argv));
    }
    else if(strcasecmp("-a2",*argv)==0 || strcasecmp("--adapter2",*argv)==0){
      mypars->Adapter2 = strdup(*(++argv));
    }
    else if(strcasecmp("-q1",*argv)==0 || strcasecmp("--quality1",*argv)==0){
      mypars->QualProfile1 = strdup(*(++argv));
    }
    else if(strcasecmp("-q2",*argv)==0 || strcasecmp("--quality2",*argv)==0){
      mypars->QualProfile2 = strdup(*(++argv));
    }
    else if(strcasecmp("-qs",*argv)==0 || strcasecmp("--qualityscore",*argv)==0){
      mypars->FixedQual = atoi(*(++argv));
    }
    else if(strcasecmp("-mf",*argv)==0 || strcasecmp("--mismatch",*argv)==0){
      mypars->SubProfile = strdup(*(++argv));
    }
    else if(strcasecmp("-m3",*argv)==0 || strcasecmp("--mismatchmatrix",*argv)==0){
      mypars->MisMatchMatrix_bdam = strdup(*(++argv));
    }
    else if(strcasecmp("-Dumpm3",*argv)==0){
      mypars->M3outname = strdup(*(++argv));
    }
    else if(strcasecmp("-ne",*argv)==0 || strcasecmp("--noerror",*argv)==0){
      mypars->DoSeqErr = 0;//"F";
    }
    else if(strcasecmp("-na",*argv)==0 || strcasecmp("--noalign",*argv)==0){
      mypars->Align = 0;
    }
    else if(strcasecmp("-m",*argv)==0 || strcasecmp("--model",*argv)==0){
      ++argv;
      char *tok = *argv;
      char* ModelString = strdup(tok);
      char* PMD_Model;
      PMD_Model = strtok(ModelString,",");
      char* Params = strtok(NULL, "");
      if(PMD_Model == NULL || Params == NULL)
	die("-m/--model expects <model>,nv,Lambda,Delta_s,Delta_d, e.g. -m Illumina,0.024,0.36,0.68,0.0097; got: %s",tok);
      parse_four_numbers("-m/--model","nv,Lambda,Delta_s,Delta_d after the model name",Params,mypars->PMDParam);
      char* ModelParam = strdup(Params);
      // b/briggs and b7/briggs07 are the model names used up to v0.9.2.2
      if(strcasecmp("Illumina",PMD_Model)==0 || strcasecmp("nonbiotin",PMD_Model)==0 ||
         strcasecmp("b",PMD_Model)==0 || strcasecmp("briggs",PMD_Model)==0){
	      mypars->PMD_NonBiotin = ModelParam;
      }
      else if(strcasecmp("Roche454",PMD_Model)==0 || strcasecmp("biotin",PMD_Model)==0 ||
              strcasecmp("b7",PMD_Model)==0 || strcasecmp("briggs07",PMD_Model)==0)
	mypars->PMD_Biotin = ModelParam;
      else{
	fprintf(stderr,"\t-> Unknown model for -m/--model: %s (use Illumina/nonbiotin or Roche454/biotin)\n",PMD_Model);
	exit(1);
      }
      free(ModelString);
    }
    else if(strcasecmp("-dup",*argv)==0 || strcasecmp("--duplicates",*argv)==0){
      mypars->Duplicates = atoi(*(++argv));
    }
    else if(strcasecmp("-cl",*argv)==0 || strcasecmp("--cycle",*argv)==0){
      mypars->CycleLength = atoi(*(++argv));
      if (mypars->CycleLength < 0.0){die("Unable to simulate reads of the desired cycle length (-cl), use integers above 0.");}
    }
    else if(strcasecmp("-l",*argv)==0 || strcasecmp("--length",*argv)==0){
      mypars->Length = atoi(*(++argv));
      if (mypars->Length < 0.0){die("Unable to simulate reads of the desired fixed length (-l), use integers above 0.");}
    }
    else if(strcasecmp("-lf",*argv)==0 || strcasecmp("--lengthfile",*argv)==0){
      mypars->LengthFile = strdup(*(++argv));
    }
    else if(strcasecmp("-ld",*argv)==0 || strcasecmp("--lengthdist",*argv)==0){
      mypars->LengthDist = strdup(*(++argv));
    }
    else if(strcasecmp("-ll",*argv)==0 || strcasecmp("--lowerlimit",*argv)==0){
      mypars->LowerLimit = atoi(*(++argv));
      if (mypars->LowerLimit < 30.0){die("Unable to simulate reads of the desired lower limit length (-ll), use integers above 30, default = 30.");}
    }
    else if(strcasecmp("-chr",*argv)==0 || strcasecmp("--chromosomes",*argv)==0){
      mypars->Chromosomes = strdup(*(++argv));
    }
    else if(strcasecmp("-p",*argv)==0 || strcasecmp("--poly",*argv)==0){
      mypars->Poly = strdup(*(++argv));
      if(strcasecmp("A",mypars->Poly)!=0 && 
      strcasecmp("G",mypars->Poly)!=0 &&
      strcasecmp("C",mypars->Poly)!=0 &&
      strcasecmp("T",mypars->Poly)!=0 &&
      strcasecmp("N",mypars->Poly)!=0){die("Nucleotide for poly(x) homopolymers not recognized, provide -p : <A,G,C,T,N>.");}
    }
    else if(strcasecmp("-id",*argv)==0 || strcasecmp("--indiv",*argv)==0){
      mypars->HeaderIndiv = atoi(*(++argv));
    }
    else if(strcasecmp("-name",*argv)==0 || strcasecmp("--headername",*argv)==0){
      mypars->NameIndiv = strdup(*(++argv));;
    }
    else if(strcasecmp("-rng",*argv)==0 || strcasecmp("--rand",*argv)==0){
      mypars->rng_type = atoi(*(++argv));
    }
    else if(strcasecmp("-indel",*argv)==0){
      mypars->Indel = strdup(*(++argv));
      parse_four_numbers("-indel","InsProb,DelProb,InsParam,DelParam",mypars->Indel,mypars->IndelParam);
    }
    else if(strcasecmp("-DumpVCF",*argv)==0){
      mypars->VCFDumpFile = strdup(*(++argv));
    }
    else if(strcasecmp("-DumpIndel",*argv)==0){
      mypars->IndelDumpFile = strdup(*(++argv));
    }
    else if(strcasecmp("-mr",*argv)==0 || strcasecmp("--mutationrate",*argv)==0){
      mypars->mutationrate = atof(*(++argv));
    }
    else if(strcasecmp("-g",*argv)==0 || strcasecmp("--generations",*argv)==0){
      mypars->generations = atoi(*(++argv));
    }
    else if(strcasecmp("-v",*argv)==0 || strcasecmp("--variations",*argv)==0){
      mypars->referencevariations = atol(*(++argv));
    }
    else if(strcasecmp("-DumpVar",*argv)==0){
      mypars->VariantDumpFile = strdup(*(++argv));
    }
    else if(strcasecmp("-circ",*argv)==0 || strcasecmp("--circular",*argv)==0){
      mypars->simmode = 1;
    }
    else if(strcasecmp("-flanking",*argv)==0 || strcasecmp("--flanking",*argv)==0){
      mypars->flankingregion = atol(*(++argv));
      flanking_given = 1;
    }
    else if(strcasecmp("-bed",*argv)==0 || strcasecmp("--bed",*argv)==0){
      mypars->BedFile = strdup(*(++argv));
    }
    else if(strcasecmp("-bed-complement",*argv)==0 || strcasecmp("--bed-complement",*argv)==0){
      mypars->BedFile = strdup(*(++argv));
      mypars->MaskBed = 1;
    }
    else{
      fprintf(stderr,"Unrecognized input option %s, see NGSNGS help page\n\n",*(argv));
      return NULL;
    }
     
    ++argv;
  }

  // adjust the compression threads following the input parameters depending on the sampling threads and output file format
  if (mypars->OutFormat == fagzT || mypars->OutFormat == fqgzT || mypars->OutFormat == bamT || mypars->OutFormat == cramT){
    if (mypars->SamplThreads <= 12 && compress_t_y_n == 0){
        mypars->CompressThreads = mypars->SamplThreads;
    }
    else if (mypars->SamplThreads > 12 && compress_t_y_n == 0){
      //putting an upper limit on the number of compression threads
      mypars->CompressThreads = 12;
    }
  }

  if(flanking_given && mypars->BedFile){
    fprintf(stderr,"-flanking does not apply to -bed or -bed-complement, which use the BED regions as they are; widen the regions in the BED file instead (e.g. bedtools slop)\n");
    exit(1);
  }
  if(flanking_given && mypars->vcffile == NULL){
    fprintf(stderr,"-flanking only applies to -vcf\n");
    exit(1);
  }
  if(mypars->flankingregion < -1){
    fprintf(stderr,"-flanking must be -1 (the whole genome) or a number of nucleotides >= 0, not %ld\n",mypars->flankingregion);
    exit(1);
  }

  // Ensure the required argument are parsed after all arguments have been provided

  // Input
  if(mypars->Reference == NULL){
    die("Input reference file not recognized, provide -i | --input");
  }
  // read numbers
  if(mypars->nreads == 0 && mypars->coverage == 0.0){
    die("Number of reads or coverage not provided, provide either number of reads (-r) or depth of coverage (-c).");
  }
  // read lengths
  if(mypars->Length == 0 && mypars->LengthFile == NULL && mypars->LengthDist == NULL){
    die("Could not parse the length parameters, provide either fixed length size (-l) or parse length distribution file (-lf) or parse length distribution (-ld).");
  }
  if((mypars->Length != 0) + (mypars->LengthFile != NULL) + (mypars->LengthDist != NULL) > 1){
    die("Conflicting length parameters, provide only one of fixed length (-l), length distribution file (-lf) or length distribution (-ld).");
  }
  // Format
  if(mypars->OutFormat == unknownT){
    die("Output format not recognized, provide -f | --format : <fa, fa.gz, fq, fq.gz, sam, bam, cram>.");
  }
  if(mypars->seq_type == unknownTT){
    die("Sequence type not provided. provide -seq || --sequence : SE (single-end) or PE (paired-end).");
  }
  // quality profiles
  if(mypars->OutFormat==fqT|| mypars->OutFormat== fqgzT ||mypars->OutFormat==samT ||mypars->OutFormat==bamT|| mypars->OutFormat== cramT){
    if (mypars->QualProfile1 == NULL && mypars->FixedQual == 0){
      die("Could not parse the Nucleotide Quality profile(s), for format <fq, fq.gz, sam, bam, cram> provide -q1 for SE and -q1, -q2 for PE.");
    }
  }
  // Output
  if(mypars->OutName == NULL){
    die("Output filename not provided, provide -o.");
  }
  //reference variations
  if(mypars->mutationrate>0.0 && mypars->referencevariations>0){
    die("Reference variation error: provide either a mutation rate (-mr) or a number of variations (-v), not both.");
  }

  //vcf
  if(mypars->HeaderIndiv>=0 && mypars->NameIndiv!=NULL){
    die("Conflicting parameters: cannot parse both individual index (-id) and name (-name) of the individual in vcf header to extract GT");
  }
  
  return mypars;
}

void argStruct_destroy(argStruct *mypars){
  free(mypars->Reference);
  free(mypars->OutName);
  free(mypars->VCFDumpFile);
  free(mypars->IndelDumpFile);
  free(mypars->LengthFile);
  free(mypars->LengthDist);
  free(mypars->Indel);
  
  free(mypars->CommandRun);
  if(mypars->Chromosomes)
    free(mypars->Chromosomes);
  if(mypars->BedFile)
    free(mypars->BedFile);
  free(mypars->vcffile);
  free(mypars->Adapter1);
  free(mypars->Adapter2);
  free(mypars->QualProfile1);
  free(mypars->QualProfile2);
  free(mypars->SubProfile);
  free(mypars->MisMatchMatrix_bdam);
  free(mypars->M3outname);
  free(mypars->PMD_NonBiotin);
  free(mypars->PMD_Biotin);
  free(mypars->Poly);
  delete mypars;
}

int help_page(FILE *fp){
  fprintf(fp,"Next Generation Simulator for Next Generation Sequencing Data version %s: %s\n\n",NGSNGS_RELEASE,NGSNGS_VERSION);
  fprintf(fp,"Usage\n./ngsngs [options] -i <input_reference.fa> -r/-c <Number of reads or depth of coverage> -l/-lf/-ld <fixed length, length file or length distribution> -seq <SE/PE> -f <output format> -o <output name prefix>\n");
  fprintf(fp,"\nExample \n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 2 -s 1 -lf data/length/size_dist.txt.gz -seq SE -m Illumina,0.024,0.36,0.68,0.0097 -q1 data/quality/acc_freq_l150_r1.txt.gz -f bam -o MycoBactBamSEOut\n");
  fprintf(fp,"\n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -c 3 -t 2 -s 1 -l 100 -seq PE -ne -a1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG -a2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -f fq -o MycoBactFqPEOut\n");  
  fprintf(fp,"\n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -ld Pois,78 -seq SE -mf data/damage/misincorporation.txt.gz -f fa -o MycoBactFaSEOut\n");  
  fprintf(fp,"\n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -lf data/length/size_dist.txt.gz -ll 50 -seq SE -qs 40 -f fq -o MycoBactFqQsLlSEOut\n");  
  fprintf(fp,"\n./ngsngs -i data/reference/hg19_mt_sub.fa.gz -r 1000 -t 1 -s 100 -l 150 -seq SE -ne -vcf data/variants/mt_deletion_diploid.vcf.gz -id 0 -q1 data/quality/acc_freq_l150_r1.txt.gz -chr MT -DumpVCF DeletionInfo -f fq -o MtDeletionOut \n");  
  fprintf(fp,"\n-h   | --help: \t\t\t Print help page.\n");
  fprintf(fp,"\n-v   | --version: \t\t\t Print NGSNGS version, git commit and htslib library.\n");
  fprintf(fp,"\n----- Required ----- \n\n");
  fprintf(fp,"\t-i   | --input: \t\t Reference file in fasta format (.fa,.fasta) to sample reads.\n");
  fprintf(fp,"\nSequence reads: \n\n");
  fprintf(fp,"\t-r   | --reads: \t\t Number of reads to simulate, conflicts with -c option.\n");
  fprintf(fp,"\t-c   | --coverage: \t\t Depth of Coverage to simulate, conflicts with -r option.\n");
  fprintf(fp,"\nFragment Length: \n\n");
  fprintf(fp,"\t-l   | --length: \t\t Fixed length of simulated fragments, conflicts with -lf & -ld option.\n");
  fprintf(fp,"\t-lf  | --lengthfile: \t\t CDF of a length distribution, conflicts with -l & -ld option.\n");
  fprintf(fp,"\t-ld  | --lengthdist: \t\t Discrete or continuous probability distributions, given their Probability density function, conflicts with -l & -lf option.\n");
  fprintf(fp,"\t\t<Uni,Min,Max> \t\t Uniform distribution from a closed interval given a minimum and maximum positive integer, e.g. Uni,40,180.\n");
  fprintf(fp,"\t\t<Norm,Mean,SD> \t\t Normal distribution, given a mean and standard deviation, e.g. Norm,80,30.\n");
  fprintf(fp,"\t\t<LogNorm,LogMean,LogSD>  Log-normal distribution, given the mean and standard deviation of the log of the length, e.g. LogNorm,4,1.\n");
  fprintf(fp,"\t\t<Pois,Rate> \t\t Poisson distribution, given a rate, e.g. Pois,165.\n");
  fprintf(fp,"\t\t<Exp,Rate> \t\t Exponential distribution, given a rate, e.g. Exp,0.025.\n");
  fprintf(fp,"\t\t<Gam,Shape,Scale> \t Gamma distribution, given a shape and scale, e.g. Gam,20,2.\n");
  fprintf(fp,"\nOutput characteristics: \n\n");
  fprintf(fp,"\t-seq | --sequencing: \t\t Simulate single-end or paired-end reads.\n");
  fprintf(fp,"\t\t <SE>\t single-end \n \t\t <PE>\t paired-end.\n");
  fprintf(fp,"\t-f   | --format: \t\t File format of the simulated output reads.\n");
  fprintf(fp,"\t\t Nucleotide sequence w. different compression levels. \n\t\t <fa||fasta> \n\t\t <fa.gz||fasta.gz>\t\n"); 
  fprintf(fp,"\t\t Nucleotide sequence with corresponding quality score w. different compression levels. \n\t\t <fq||fastq> \n\t\t <fq.gz||fastq.gz>\t\n"); 
  fprintf(fp,"\t\t Sequence Alignment Map w. different compression levels. \n\t\t <sam||bam||cram>\n"); 
  fprintf(fp,"\t-o   | --output: \t\t Prefix of output file name.\n");
  fprintf(fp,"\nFormat specific: \n\n");
  fprintf(fp,"\t-q1  | --quality1: \t\t Read Quality profile for single-end reads (SE) or first read pair (PE) for fastq or sequence alignment map formats.\n");
  fprintf(fp,"\t-q2  | --quality2: \t\t Read Quality profile for for second read pair (PE) for fastq or sequence alignment map formats.\n");
  fprintf(fp,"\t-qs  | --qualityscore: \t\t Fixed quality score, for both read pairs in fastq or sequence alignment map formats. It overwrites the quality profiles.\n");
  fprintf(fp,"\n----- Optional ----- \n");
  fprintf(fp,"\nSimulation mode: \n\n");
  fprintf(fp,"\t-circ  | --circular: \t\t Circular simulations - Creating breakpoint reads crossing end coordinate of the reference genome for bacterial or mitochondrial simulation.\n");
  fprintf(fp,"\t-chr | --chromosomes: \t\t Specific chromosomes from input reference file to simulate from.\n\n");
  fprintf(fp,"\t-bed | --bed: \t\t\t Simulate sequencing reads solely from the regions in the input bed file.\n\n");
  fprintf(fp,"\t-bed-complement | --bed-complement: Simulate sequencing reads from everything except the regions in the input bed file.\n");
  fprintf(fp,"\t\t\t\t\t The bed regions are used as they are; to add flanks, widen them first (e.g. bedtools slop).\n\n");
  fprintf(fp,"\nReference Variations: \n\n");
  fprintf(fp,"\t-mr | --mutationrate: \t\t\t Adding stochastic variations to the reference genome (-i) from a fixed mutation rate, conflicts with number of variations (-v), default = 0.0\n");
  fprintf(fp,"\t-g | --generations: \t\t\t Adding stochastic variations to the reference genome (-i) according to the fixed mutation rate (-mr) across numerous generations, default = 1\n");
  fprintf(fp,"\t-v | --variations: \t\t\t Adding a fixed number of stochastic variations to the reference genome (-i), conflicts with mutation rate (-mr), default = 0\n");
  fprintf(fp,"\t-DumpVar: \t\t\t The prefix of an internally generated txt file (<prefix>.txt), containing the stochastic variations added to the reference genome with -mr or -v.\n");
  fprintf(fp,"\nGenetic Variations: \n\n");
  fprintf(fp,"\t-bcf | -vcf: \t\t\t Variant Calling Format (.vcf) or binary format (.bcf)\n");
  fprintf(fp,"\t-id  | --indiv: \t\t Integer value (0 - index) for the number of a specific individual defined in bcf header from -vcf/-bcf input file; -vcf needs either -id or -name.\n");
  fprintf(fp,"\t\t e.g -id 0\t\t First individual in the provided vcf file.\n");
  fprintf(fp,"\t-name  | --headername: \t\t The name of an individual defined in bcf header from -vcf/-bcf input file, conflicts with -id.\n");
  fprintf(fp,"\t\t e.g -name HG00096\t\t Individual from the provided vcf file as defined in the header.\n");
  fprintf(fp,"\t-DumpVCF:	\t\t The prefix of an internally generated fasta file, containing the sequences representing the haplotypes with the variations from the provided vcf file (-vcf|-bcf), one copy of each chromosome per allele of the individual's genotype (e.g. two for a diploid individual).\n");
  fprintf(fp,"\t-flanking | --flanking: \t Simulate sequencing reads solely from the regions this many nucleotides on each side of the sample's variants (-vcf);\n");
  fprintf(fp,"\t\t\t\t\t regions that overlap are merged, so nearby variants stay on the same read in phase. Read names use the coordinates\n");
  fprintf(fp,"\t\t\t\t\t of each allele, as in the -DumpVCF file. Default = -1, the whole genome.\n");
  fprintf(fp,"\nStochastic Variations: \n\n");
  fprintf(fp,"\t-indel: \t\t\t Input probabilities and lambda values for a geometric distribution randomly generating insertions and deletions of a random length.\n");
  fprintf(fp,"\t\t <InsProb,DelProb,InsParam,DelParam> \t \n");
  fprintf(fp,"\t\t Insertions and deletions \t-indel 0.05,0.1,0.1,0.2 \n");
  fprintf(fp,"\t\t Only Insertions \t\t-indel 0.05,0.0,0.1,0.0 \n");
  fprintf(fp,"\t\t Only Deletions \t\t-indel 0.0,0.5,0.0,0.9 \n");
  fprintf(fp,"\t-DumpIndel: \t\t The prefix of an internally generated txt file, containing the read id, number of indels, the number of indel operations saving the position before and after and length of the indel, simulated read length before and after, see supplementary material for detailed example and description.\n");
  fprintf(fp,"\nPostmortem damage (PMD) - Deamination: \n\n");
  fprintf(fp,"\t-m   | --model: \t\t Choice of deamination model.\n");
  fprintf(fp,"\t\t <Illumina,nv,Lambda,Delta_s,Delta_d> || <nonbiotin,nv,Lambda,Delta_s,Delta_d> \t Parameters for the damage patterns using the Briggs model altered to suit modern day library preparation.\n");
  fprintf(fp,"\t\t <Roche454,nv,Lambda,Delta_s,Delta_d> || <biotin,nv,Lambda,Delta_s,Delta_d> \t Parameters for the damage patterns using the Briggs model 2007.\n");
  fprintf(fp,"\t\t The names b|briggs and b7|briggs07 of earlier versions are still accepted.\n");
  fprintf(fp,"\t\t nv: Nick rate per site. \n \t\t Lambda: Geometric distribution parameter for overhang length.\n \t\t Delta_s: PMD rate in single-strand regions.\n \t\t Delta_d: PMD rate in double-strand regions.\n");
  fprintf(fp,"\t\t e.g -m Illumina,0.024,0.36,0.68,0.0097\n\n");
  fprintf(fp,"\t-dup | --duplicates: \t\t Number of PCR duplicates, used in conjunction with the modern library prep -m <Illumina,nv,Lambda,Delta_s,Delta_d>\n");
  fprintf(fp,"\t\t <1,2,4> \t\t Default = 1\n"); 
  fprintf(fp,"\nNucleotide Alterations: \n\n");
  fprintf(fp,"\t-mf  | --mismatch: \t\t Nucleotide substitution frequency file.\n");
  fprintf(fp,"\t-ne  | --noerror: \t\t Disabling the sequencing error substitutions based on nucleotide qualities from the provided quality profiles -q1 and -q2.\n");
  fprintf(fp,"\t-m3  | --mismatchmatrix: \t\t Nucleotide mismatch matrix from metagenomic datasets.\n");
  fprintf(fp,"\t-Dumpm3: \t\t The prefix of an internally converted mismatch matrix from -m3 into a NGSNGS format which can be used for -mf input\n");
  fprintf(fp,"\nRead Specific: \n\n");
  fprintf(fp,"\t-na  | --noalign: \t\t Using the SAM output as a sequence container without alignment information.\n");
  fprintf(fp,"\t-cl  | --cycle: \t\t Read cycle length, the maximum length of sequence reads, if not provided the cycle length will be inferred from quality profiles (q1,q2).\n");
  fprintf(fp,"\t-ll  | --lowerlimit: \t\t Lower fragment length limit, default = 30. The minimum fragment length for deamination is 30, so simulated fragments below will be fixed at 30.\n");
  fprintf(fp,"\t-bl  | --bufferlength: \t\t Buffer length for generated sequence reads stored in the output files, default = 30000000.\n");
  fprintf(fp,"\t-a1  | --adapter1: \t\t Adapter sequence to add for simulated reads (SE) or first read pair (PE).\n");
  fprintf(fp,"\t\t e.g. Illumina TruSeq Adapter 1: AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG \n\n");
  fprintf(fp,"\t-a2  | --adapter2: \t\t Adapter sequence to add for second read pair (PE). \n");
  fprintf(fp,"\t\t e.g. Illumina TruSeq Adapter 2: AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT \n\n");
  fprintf(fp,"\t-p   | --poly: \t\t\t Create Poly(X) tails for reads, containing adapters with lengths below the inferred readcycle length. \n \t\t e.g -p G or -p A \n");
  fprintf(fp,"\nSimulation Specific: \n\n");
  fprintf(fp,"\t-t   | --threads: \t\t Number of sampling threads, default = 1.\n");
  fprintf(fp,"\t-t2  | --threads2: \t\t Number of compression threads, default = 0.\n");
  fprintf(fp,"\t-s   | --seed: \t\t\t Random seed, default = current calendar time (s).\n");
  fprintf(fp,"\t-rng | --rand: \t\t\t Pseudo-random number generator, OS specific\n");
  fprintf(fp,"\t\t <0,1,2,3> \n"); 
  fprintf(fp,"\t\t 0 :  \t\t\t drand48_r, default for linux or unix, not available for MacOS.\n"); 
  fprintf(fp,"\t\t 1 :  \t\t\t std::uniform_int_distribution\n"); 
  fprintf(fp,"\t\t 2 :  \t\t\t rand_r\n"); 
  fprintf(fp,"\t\t 3 :  \t\t\t erand48, default for MacOS.\n"); 
  return 0;
}
