#include <htslib/kstring.h>
#include "NGSNGS_cli.h"
#include <cstdio>
#include "NGSNGS_misc.h"
#include <cstring>
#include <climits>
#include <cstdlib>
#include <iostream>
#include "version.h"
#include <cassert>

arg_struct *getpars(int argc,char ** argv){
  arg_struct *mypars = new arg_struct;
  mypars->threads = 1;
  mypars->compress_threads = 1;
  int compress_t_y_n = 0; // set to no pr default
  int flanking_given = 0; // -flanking seen on the command line

  // Simulation mode
  mypars->sim_mode = 0;

  // generating strings for which the simulated reads will be contained
  mypars->nreads = 0;
  mypars->mean_length = 0;
  mypars->coverage = 0.0;
  mypars->buffer_length=30000000;

  // The output format, output files, and structural elements for SAM outputs
  mypars->out_format = unknownT;
  mypars->out_name = NULL;
  mypars->vcf_dump = NULL;
  mypars->indel_dump = NULL;
  mypars->indiv_idx=-1;
  mypars->indiv_name = NULL;
  mypars->align=1;

  // Thread generation and sampling specific information
  mypars->chromosomes = NULL;
  mypars->reference = NULL;
  mypars->seq_type = unknownTT;
  mypars->seed_arg = draw_seed();
  mypars->seed = mypars->seed_arg*1000;
  mypars->seed_given = 0;
  mypars->rng_type = -1;
  mypars->bed_file = NULL;
  mypars->flanking_region = -1; // -1: the whole genome; N >= 0 with -vcf: only N nt on each side of the variants
  mypars->mask_bed = 0;

  // Sequence modification models
  // 1) nucleotide quality score and sequencing errors,  
  mypars->qual_profile1 = NULL;
  mypars->qual_profile2 = NULL;
  mypars->fixed_qual = 0;
  mypars->do_seq_err = 1;

  // 2) briggs model
  mypars->pmd_illumina = NULL;
  mypars->pmd_roche454 = NULL;
  for(int i=0;i<4;i++){ mypars->pmd_param[i] = 0; mypars->indel_param[i] = 0; }
  mypars->duplicates = 0; // not given; 1 with -m Illumina
  mypars->meth_given = 0;
  mypars->meth_param[0] = 0; mypars->meth_param[1] = mypars->meth_param[2] = -1; // -1: the rates of -m
  mypars->udg = 0;
  
  // 3) misincorporation matrix
  mypars->sub_profile = NULL;
  // 4) Bcf file and variation incorporation
  mypars->vcf_file = NULL;

  // 5) random variations to the reference genome
  mypars->mutation_rate = 0.0;
  mypars->generations = 1;
  mypars->ref_variations = 0;
  mypars->variant_dump = NULL;
  
  // Fragment lengths
  mypars->cycle_length = 0; 
  mypars->lower_limit=30;
  mypars->frag_length = 0;
  mypars->length_file = NULL;
  mypars->length_dist = NULL;

  // Additional information for sequence reads
  mypars->adapter1 = NULL;
  mypars->adapter2 = NULL;
  mypars->poly = NULL;

  mypars->indel = NULL;

  mypars->command = NULL;
  kstring_t kstr;kstr.s=NULL;kstr.l=kstr.m=0;
  for(int i=0;i<argc;i++)
    ksprintf(&kstr,"%s ",argv[i]);
  mypars->command = kstr.s;

  cli_options options;
  ++argv;
  while(*argv){
    if(options.match(*argv,"-f","--format")){
      char *tok = option_value(argv);
      // every value is checked: an unknown one after a known one used to be ignored
      if(strcasecmp("fa",tok)==0 || strcasecmp("fasta",tok)==0)
	      mypars->out_format = faT;
      else if(strcasecmp("fa.gz",tok)==0 || strcasecmp("fasta.gz",tok)==0)
	      mypars->out_format = fagzT;
      else if(strcasecmp("fq",tok)==0 || strcasecmp("fastq",tok)==0)
	      mypars->out_format = fqT;
      else if(strcasecmp("fq.gz",tok)==0 || strcasecmp("fastq.gz",tok)==0)
	      mypars->out_format = fqgzT;
      else if(strcasecmp("sam",tok)==0)
	      mypars->out_format = samT;
      else if(strcasecmp("bam",tok)==0)
	      mypars->out_format = bamT;
      else if(strcasecmp("cram",tok)==0)
	      mypars->out_format = cramT;
      else{
        die("Output format not recognized, provide -f | --format : <fa, fa.gz, fq, fq.gz, sam, bam, cram>.");
      }
    }
    else if(options.match(*argv,"-i","--input")){
      mypars->reference = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-vcf","-bcf")){
      mypars->vcf_file = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-t","--threads")){
      long long t = parse_integer("-t",option_value(argv));
      if (t < 1 || t > 1000){die("-t/--threads must be a number of threads from 1 to 1000, not %lld",t);}
      mypars->threads = (int) t;
    }
    else if(options.match(*argv,"-t2","--threads2")){
      compress_t_y_n = 1; //yes the compression are using the threads
      long long t = parse_integer("-t2",option_value(argv));
      if (t < 0 || t > 1000){die("-t2/--threads2 must be a number of threads from 0 to 1000, not %lld",t);}
      mypars->compress_threads = (int) t;
    }
    else if(options.match(*argv,"-r","--reads")){
      long long r = parse_integer("-r",option_value(argv));
      if (r <= 0){die("Unable to utilize the desired number of reads to simulate (-r), use integers above 0.");}
      mypars->nreads = (size_t) r;
    }
    else if(options.match(*argv,"-bl","--bufferlength")){
      long long b = parse_integer("-bl",option_value(argv));
      if (b < 1){die("-bl/--bufferlength must be above 0, not %lld",b);}
      mypars->buffer_length = b;
    }
    else if(options.match(*argv,"-c","--coverage")){
      mypars->coverage = parse_number("-c",option_value(argv));
      if (mypars->coverage <= 0.0){die("Unable to utilize the desired number for depth of coverage (-c), use values above 0.");}
    }
    else if(options.match(*argv,"-o","--output")){
      mypars->out_name = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-s","--seed")){
      mypars->seed_arg = parse_seed(option_value(argv));
      mypars->seed = mypars->seed_arg*1000;
      mypars->seed_given = 1;
    }
    else if(options.match(*argv,"-seq","--sequencing")){
      char * tok = option_value(argv);
      
      if(strcasecmp("SE",tok)==0 || strcasecmp("se",tok)==0 || strcasecmp("single",tok)==0 || strcasecmp("single-end",tok)==0)
	      mypars->seq_type = SE;
      else if(strcasecmp("PE",tok)==0 || strcasecmp("pe",tok)==0 || strcasecmp("paired",tok)==0 || strcasecmp("paired-end",tok)==0)
	      mypars->seq_type = PE;
      else
	      die("Sequence type not recognized. provide either SE (single-end) or PE (paired-end).");
    }
    else if(options.match(*argv,"-a1","--adapter1")){
      mypars->adapter1 = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-a2","--adapter2")){
      mypars->adapter2 = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-q1","--quality1")){
      mypars->qual_profile1 = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-q2","--quality2")){
      mypars->qual_profile2 = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-qs","--qualityscore")){
      mypars->fixed_qual = parse_fixed_quality(option_value(argv));
    }
    else if(options.match(*argv,"-mf","--mismatch")){
      mypars->sub_profile = strdup(option_value(argv));
    }
    else if(strcasecmp("-m3",*argv)==0 || strcasecmp("--mismatchmatrix",*argv)==0 || strcasecmp("-Dumpm3",*argv)==0){
      die("%s has been removed: convert the metaDMG mismatch matrix with 'metaDMG-cpp print' and misc/MetaMisConvert, and give the result with -mf",*argv);
    }
    else if(options.match(*argv,"-ne","--noerror")){
      mypars->do_seq_err = 0;//"F";
    }
    else if(options.match(*argv,"-na","--noalign")){
      mypars->align = 0;
    }
    else if(options.match(*argv,"-m","--model")){
      char *tok = option_value(argv);
      char* model_string = strdup(tok);
      char* model = strtok(model_string,",");
      char* params = strtok(NULL, "");
      if(model == NULL || params == NULL)
	die("-m/--model expects <model>,nv,Lambda,Delta_s,Delta_d, e.g. -m Illumina,0.024,0.36,0.68,0.0097; got: %s",tok);
      parse_four_numbers("-m/--model","nv,Lambda,Delta_s,Delta_d after the model name",params,mypars->pmd_param);
      check_briggs_params(mypars->pmd_param);
      char* model_params = strdup(params);
      // b/briggs and b7/briggs07 are the model names used up to v0.9.2.2
      if(strcasecmp("Illumina",model)==0 || strcasecmp("nonbiotin",model)==0 ||
         strcasecmp("b",model)==0 || strcasecmp("briggs",model)==0){
	      mypars->pmd_illumina = model_params;
      }
      else if(strcasecmp("Roche454",model)==0 || strcasecmp("biotin",model)==0 ||
              strcasecmp("b7",model)==0 || strcasecmp("briggs07",model)==0)
	mypars->pmd_roche454 = model_params;
      else{
	fprintf(stderr,"\t-> Unknown model for -m/--model: %s (use Illumina/nonbiotin or Roche454/biotin)\n",model);
	exit(1);
      }
      free(model_string);
    }
    else if(options.match(*argv,"-meth","--methylation")){
      // <fraction> or <fraction>,<Delta_s>,<Delta_d>
      char *val = strdup(option_value(argv));
      char *fields[4] = {NULL,NULL,NULL,NULL};
      int n = 0;
      for(char *p = val;n < 4;n++){
        fields[n] = p;
        char *comma = strchr(p,',');
        if(comma == NULL){ n++; break; }
        *comma = '\0';
        p = comma+1;
      }
      if(n != 1 && n != 3)
        die("-meth expects <fraction> or <fraction>,<Delta_s>,<Delta_d>, e.g. -meth 0.7 or -meth 0.7,0.68,0.0097");
      for(int i=0;i<n;i++){
        double v = parse_number("-meth",fields[i]);
        if(v < 0 || v > 1)
          die("The values of -meth are from 0 to 1, not %s",fields[i]);
        mypars->meth_param[i] = v;
      }
      mypars->meth_given = 1;
      free(val);
    }
    else if(options.match(*argv,"-udg","--udg")){
      const char *val = option_value(argv);
      if(strcasecmp(val,"full") == 0)
        mypars->udg = 1;
      else if(strcasecmp(val,"half") == 0)
        mypars->udg = 2;
      else
        die("-udg must be full or half, not '%s'",val);
    }
    else if(options.match(*argv,"-dup","--duplicates")){
      const char *val = option_value(argv);
      if(strcmp(val,"1")==0 || strcmp(val,"2")==0 || strcmp(val,"4")==0)
        mypars->duplicates = atoi(val);
      else
        die("-dup/--duplicates must be 1, 2 or 4 (reads per molecule with -m Illumina), not '%s'",val);
    }
    else if(options.match(*argv,"-cl","--cycle")){
      long long v = parse_integer("-cl",option_value(argv));
      if (v < 1 || v > INT_MAX){die("Unable to simulate reads of the desired cycle length (-cl), use integers above 0.");}
      mypars->cycle_length = (int) v;
    }
    else if(options.match(*argv,"-l","--length")){
      long long v = parse_integer("-l",option_value(argv));
      if (v < 1 || v > INT_MAX){die("Unable to simulate reads of the desired fixed length (-l), use integers above 0.");}
      mypars->frag_length = (int) v;
    }
    else if(options.match(*argv,"-lf","--lengthfile")){
      mypars->length_file = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-ld","--lengthdist")){
      mypars->length_dist = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-ll","--lowerlimit")){
      long long v = parse_integer("-ll",option_value(argv));
      if (v < 30 || v > INT_MAX){die("Unable to simulate reads of the desired lower limit length (-ll), use an integer of 30 or more, default = 30.");}
      mypars->lower_limit = (int) v;
    }
    else if(options.match(*argv,"-chr","--chromosomes")){
      mypars->chromosomes = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-p","--poly")){
      mypars->poly = strdup(option_value(argv));
      if(strcasecmp("A",mypars->poly)!=0 && 
      strcasecmp("G",mypars->poly)!=0 &&
      strcasecmp("C",mypars->poly)!=0 &&
      strcasecmp("T",mypars->poly)!=0 &&
      strcasecmp("N",mypars->poly)!=0){die("Nucleotide for poly(x) homopolymers not recognized, provide -p : <A,G,C,T,N>.");}
    }
    else if(options.match(*argv,"-id","--indiv")){
      long long v = parse_integer("-id",option_value(argv));
      if (v < 0 || v > INT_MAX){die("-id/--indiv must be the index of an individual of the vcf file, from 0, not %lld",v);}
      mypars->indiv_idx = (int) v;
    }
    else if(options.match(*argv,"-name","--headername")){
      mypars->indiv_name = strdup(option_value(argv));;
    }
    else if(options.match(*argv,"-rng","--rand")){
      mypars->rng_type = parse_rng(option_value(argv));
    }
    else if(options.match(*argv,"-indel")){
      mypars->indel = strdup(option_value(argv));
      parse_four_numbers("-indel","InsProb,DelProb,InsParam,DelParam",mypars->indel,mypars->indel_param);
      check_indel_params(mypars->indel_param);
    }
    else if(options.match(*argv,"-DumpVCF")){
      mypars->vcf_dump = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-DumpIndel")){
      mypars->indel_dump = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-mr","--mutationrate")){
      mypars->mutation_rate = parse_number("-mr",option_value(argv));
      if (mypars->mutation_rate < 0 || mypars->mutation_rate > 1){die("-mr/--mutationrate must be a rate per nucleotide from 0 to 1, not %g",mypars->mutation_rate);}
    }
    else if(options.match(*argv,"-g","--generations")){
      long long v = parse_integer("-g",option_value(argv));
      if (v < 1 || v > INT_MAX){die("-g/--generations must be a number of generations from 1, not %lld",v);}
      mypars->generations = (int) v;
    }
    else if(options.match(*argv,"-v","--variations")){
      long long v = parse_integer("-v",option_value(argv));
      if (v < 1){die("-v/--variations must be a number of variations from 1, not %lld",v);}
      mypars->ref_variations = (size_t) v;
    }
    else if(options.match(*argv,"-DumpVar")){
      mypars->variant_dump = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-circ","--circular")){
      mypars->sim_mode = 1;
    }
    else if(options.match(*argv,"-flanking","--flanking")){
      long long v = parse_integer("-flanking",option_value(argv));
      if (v < -1 || v > LONG_MAX){die("-flanking must be -1 (the whole genome) or a number of nucleotides >= 0, not %lld",v);}
      mypars->flanking_region = (long) v;
      flanking_given = 1;
    }
    else if(options.match(*argv,"-bed","--bed")){
      if(mypars->bed_file)
        die("-bed and -bed-complement cannot be combined");
      mypars->bed_file = strdup(option_value(argv));
    }
    else if(options.match(*argv,"-bed-complement","--bed-complement")){
      if(mypars->bed_file)
        die("-bed and -bed-complement cannot be combined");
      mypars->bed_file = strdup(option_value(argv));
      mypars->mask_bed = 1;
    }
    else{
      fprintf(stderr,"Unrecognized input option %s, see NGSNGS help page\n\n",*(argv));
      return NULL;
    }
     
    ++argv;
  }

  // adjust the compression threads following the input parameters depending on the sampling threads and output file format
  if (mypars->out_format == fagzT || mypars->out_format == fqgzT || mypars->out_format == bamT || mypars->out_format == cramT){
    if (mypars->threads <= 12 && compress_t_y_n == 0){
        mypars->compress_threads = mypars->threads;
    }
    else if (mypars->threads > 12 && compress_t_y_n == 0){
      //putting an upper limit on the number of compression threads
      mypars->compress_threads = 12;
    }
  }

  if(flanking_given && mypars->bed_file){
    fprintf(stderr,"-flanking does not apply to -bed or -bed-complement, which use the BED regions as they are; widen the regions in the BED file instead (e.g. bedtools slop)\n");
    exit(1);
  }
  if(mypars->chromosomes && mypars->bed_file)
    die("-chr cannot be combined with -bed or -bed-complement; give only the regions of the wanted chromosomes in the BED file instead");
  if(flanking_given && mypars->vcf_file == NULL){
    fprintf(stderr,"-flanking only applies to -vcf\n");
    exit(1);
  }
  if(mypars->flanking_region < -1){
    fprintf(stderr,"-flanking must be -1 (the whole genome) or a number of nucleotides >= 0, not %ld\n",mypars->flanking_region);
    exit(1);
  }

  // Ensure the required argument are parsed after all arguments have been provided

  // Input
  if(mypars->reference == NULL){
    die("Input reference file not recognized, provide -i | --input");
  }
  // read numbers
  if(mypars->nreads == 0 && mypars->coverage == 0.0){
    die("Number of reads or coverage not provided, provide either number of reads (-r) or depth of coverage (-c).");
  }
  // read lengths
  if(mypars->frag_length == 0 && mypars->length_file == NULL && mypars->length_dist == NULL){
    die("Could not parse the length parameters, provide either fixed length size (-l) or parse length distribution file (-lf) or parse length distribution (-ld).");
  }
  if((mypars->frag_length != 0) + (mypars->length_file != NULL) + (mypars->length_dist != NULL) > 1){
    die("Conflicting length parameters, provide only one of fixed length (-l), length distribution file (-lf) or length distribution (-ld).");
  }
  // Format
  if(mypars->out_format == unknownT){
    die("Output format not recognized, provide -f | --format : <fa, fa.gz, fq, fq.gz, sam, bam, cram>.");
  }
  if(mypars->seq_type == unknownTT){
    die("Sequence type not provided. provide -seq || --sequence : SE (single-end) or PE (paired-end).");
  }
  // quality profiles
  if(mypars->out_format==fqT|| mypars->out_format== fqgzT ||mypars->out_format==samT ||mypars->out_format==bamT|| mypars->out_format== cramT){
    if (mypars->qual_profile1 == NULL && mypars->fixed_qual == 0){
      die("Could not parse the Nucleotide Quality profile(s), for format <fq, fq.gz, sam, bam, cram> provide -q1 for SE and -q1, -q2 for PE.");
    }
  }
  // Output
  if(mypars->out_name == NULL){
    die("Output filename not provided, provide -o.");
  }
  //reference variations
  if(mypars->mutation_rate>0.0 && mypars->ref_variations>0){
    die("Reference variation error: provide either a mutation rate (-mr) or a number of variations (-v), not both.");
  }

  //vcf
  if(mypars->indiv_idx>=0 && mypars->indiv_name!=NULL){
    die("Conflicting parameters: cannot parse both individual index (-id) and name (-name) of the individual in vcf header to extract GT");
  }
  
  return mypars;
}

void arg_struct_destroy(arg_struct *mypars){
  free(mypars->reference);
  free(mypars->out_name);
  free(mypars->vcf_dump);
  free(mypars->indel_dump);
  free(mypars->length_file);
  free(mypars->length_dist);
  free(mypars->indel);
  
  free(mypars->command);
  if(mypars->chromosomes)
    free(mypars->chromosomes);
  if(mypars->bed_file)
    free(mypars->bed_file);
  free(mypars->vcf_file);
  free(mypars->adapter1);
  free(mypars->adapter2);
  free(mypars->qual_profile1);
  free(mypars->qual_profile2);
  free(mypars->sub_profile);
  free(mypars->pmd_illumina);
  free(mypars->pmd_roche454);
  free(mypars->poly);
  delete mypars;
}

int help_page(FILE *fp){
  fprintf(fp,"Next Generation Simulator for Next Generation Sequencing Data version %s: %s\n\n",NGSNGS_RELEASE,NGSNGS_VERSION);
  fprintf(fp,"Usage\n./ngsngs [options] -i <input_reference.fa> -r/-c <SE reads, PE pairs or mean depth> -l/-lf/-ld <fixed length, length file or length distribution> -seq <SE/PE> -f <output format> -o <output name prefix>\n");
  fprintf(fp,"\nExample \n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 2 -s 1 -lf data/length/size_dist.txt.gz -seq SE -m Illumina,0.024,0.36,0.68,0.0097 -q1 data/quality/acc_freq_l150_r1.txt.gz -f bam -o MycoBactBamSEOut\n");
  fprintf(fp,"\n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -c 3 -t 2 -s 1 -l 100 -seq PE -ne -a1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG -a2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -f fq -o MycoBactFqPEOut\n");  
  fprintf(fp,"\n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -ld Pois,78 -seq SE -mf data/damage/misincorporation.txt.gz -f fa -o MycoBactFaSEOut\n");  
  fprintf(fp,"\n./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -lf data/length/size_dist.txt.gz -ll 50 -seq SE -qs 40 -f fq -o MycoBactFqQsLlSEOut\n");  
  fprintf(fp,"\n./ngsngs -i data/reference/hg19_mt_sub.fa.gz -r 1000 -t 1 -s 100 -l 150 -seq SE -ne -vcf data/variants/mt_deletion_diploid.vcf.gz -id 0 -q1 data/quality/acc_freq_l150_r1.txt.gz -chr MT -DumpVCF DeletionInfo -f fq -o MtDeletionOut \n");  
  fprintf(fp,"\n-h   | --help: \t\t\t Print help page.\n");
  fprintf(fp,"\n-v   | --version: \t\t\t Print NGSNGS version, git commit and htslib library.\n");
  fprintf(fp,"\n----- Required ----- \n\n");
  fprintf(fp,"\t-i   | --input: \t\t FASTA reference. Linear fragments must fit within the selected contig or region.\n");
  fprintf(fp,"\nSequence reads: \n\n");
  fprintf(fp,"\t-r   | --reads: \t\t Number of single-end reads or paired-end pairs. Use either -r or -c.\n");
  fprintf(fp,"\t-c   | --coverage: \t\t Target mean depth over the selected reference. Overlapping mates count twice.\n");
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
  fprintf(fp,"\t\t <SE||single||single-end>\t single-end.\n \t\t <PE||paired||paired-end>\t paired-end.\n");
  fprintf(fp,"\t-f   | --format: \t\t File format of the simulated output reads.\n");
  fprintf(fp,"\t\t Nucleotide sequence w. different compression levels. \n\t\t <fa||fasta> \n\t\t <fa.gz||fasta.gz>\t\n"); 
  fprintf(fp,"\t\t Nucleotide sequence with corresponding quality score w. different compression levels. \n\t\t <fq||fastq> \n\t\t <fq.gz||fastq.gz>\t\n"); 
  fprintf(fp,"\t\t Sequence Alignment Map w. different compression levels. \n\t\t <sam||bam||cram>\n"); 
  fprintf(fp,"\t-o   | --output: \t\t Output prefix. Read files and dumps must be distinct from each other and all inputs.\n");
  fprintf(fp,"\nFormat specific: \n\n");
  fprintf(fp,"\t-q1  | --quality1: \t\t Quality profile for single-end reads or read 1 of a pair in FASTQ, SAM, BAM or CRAM.\n");
  fprintf(fp,"\t-q2  | --quality2: \t\t Quality profile for the second read of a pair in FASTQ, SAM, BAM or CRAM.\n");
  fprintf(fp,"\t-qs  | --qualityscore: \t\t Fixed quality score (1 to 93) for all reads. Use instead of -q1 and -q2.\n");
  fprintf(fp,"\n----- Optional ----- \n");
  fprintf(fp,"\nSimulation mode: \n\n");
  fprintf(fp,"\t-circ  | --circular: \t\t Allow fragments to wrap around whole chromosomes. Mapped POS and mate positions stay within 1..LN. Regions from -bed, -bed-complement and -flanking stay linear.\n");
  fprintf(fp,"\t-chr | --chromosomes: \t\t Specific chromosomes from input reference file to simulate from.\n\n");
  fprintf(fp,"\t-bed | --bed: \t\t\t Simulate sequencing reads solely from the regions in the input bed file.\n\n");
  fprintf(fp,"\t-bed-complement | --bed-complement: Simulate sequencing reads from everything except the regions in the input bed file.\n");
  fprintf(fp,"\t\t\t\t\t The bed regions are used as they are; to add flanks, widen them first (e.g. bedtools slop).\n\n");
  fprintf(fp,"\nRandom reference mutations:\n\n");
  fprintf(fp,"\t-mr | --mutationrate: \t\t\t Mutation rate for random reference mutations (default 0.0). Cannot be combined with -v.\n");
  fprintf(fp,"\t-g | --generations: \t\t\t Number of generations to simulate with -mr (default 1).\n");
  fprintf(fp,"\t-v | --variations: \t\t\t Number of random reference mutations (default 0). Cannot be combined with -mr.\n");
  fprintf(fp,"\t-DumpVar: \t\t\t Write the reference mutations introduced by -mr or -v to <prefix>.txt.\n");
  fprintf(fp,"\nVariants from VCF or BCF:\n\n");
  fprintf(fp,"\t-bcf | -vcf: \t\t\t VCF or BCF input. Skip unsupported ALT alleles with a warning. A REF mismatch stops the run.\n");
  fprintf(fp,"\t-id  | --indiv: \t\t Integer value (0 - index) for the number of a specific individual defined in bcf header from -vcf/-bcf input file; -vcf needs either -id or -name.\n");
  fprintf(fp,"\t\t e.g -id 0\t\t First individual in the provided vcf file.\n");
  fprintf(fp,"\t-name  | --headername: \t\t The name of an individual defined in bcf header from -vcf/-bcf input file, conflicts with -id.\n");
  fprintf(fp,"\t\t e.g -name HG00096\t\t Individual from the provided vcf file as defined in the header.\n");
  fprintf(fp,"\t-DumpVCF:	\t\t The prefix of an internally generated fasta file, containing the sequences representing the haplotypes with the variations from the provided vcf file (-vcf|-bcf), one copy of each chromosome per allele of the individual's genotype (e.g. two for a diploid individual).\n");
  fprintf(fp,"\t-flanking | --flanking: \t Simulate sequencing reads solely from the regions this many nucleotides on each side of the sample's variants (-vcf);\n");
  fprintf(fp,"\t\t\t\t\t regions that overlap are merged, so nearby variants stay on the same read in phase. Read names use the coordinates\n");
  fprintf(fp,"\t\t\t\t\t of each allele, as in the -DumpVCF file. Default = -1, the whole genome.\n");
  fprintf(fp,"\nInsertions and deletions:\n\n");
  fprintf(fp,"\t-indel: \t\t\t Input probabilities and lambda values for a geometric distribution randomly generating insertions and deletions of a random length.\n");
  fprintf(fp,"\t\t <InsProb,DelProb,InsParam,DelParam> \t \n");
  fprintf(fp,"\t\t InsProb and DelProb are rates per base; the lengths are geometric with InsParam and DelParam. All four are from 0 to 1. SAM/BAM/CRAM records with no aligned bases are marked unmapped. Other reads include indels in the CIGAR.\n");
  fprintf(fp,"\t\t Insertions and deletions \t-indel 0.05,0.1,0.1,0.2 \n");
  fprintf(fp,"\t\t Only Insertions \t\t-indel 0.05,0.0,0.1,0.0 \n");
  fprintf(fp,"\t\t Only Deletions \t\t-indel 0.0,0.5,0.0,0.9 \n");
  fprintf(fp,"\t-DumpIndel: \t\t Write <prefix>.txt with one row per SE read or PE pair. Fields are ID, insertion count and list, deletion count and list, fragment lengths before and after indels. Lists use 0-based [original position,modified position:length] or NA.\n");
  fprintf(fp,"\nPostmortem damage (PMD) - Deamination: \n\n");
  fprintf(fp,"\t-m   | --model: \t\t Choice of deamination model.\n");
  fprintf(fp,"\t\t <Illumina,nv,Lambda,Delta_s,Delta_d> || <nonbiotin,nv,Lambda,Delta_s,Delta_d> \t Parameters for the damage patterns using the Briggs model altered to suit modern day library preparation.\n");
  fprintf(fp,"\t\t <Roche454,nv,Lambda,Delta_s,Delta_d> || <biotin,nv,Lambda,Delta_s,Delta_d> \t Parameters for the damage patterns using the Briggs model 2007.\n");
  fprintf(fp,"\t\t The names of earlier versions are still accepted: b|briggs for Illumina, b7|briggs07 for Roche454.\n");
  fprintf(fp,"\t\t nv: Nick rate per site. \n \t\t Lambda: Geometric distribution parameter for overhang length.\n \t\t Delta_s: PMD rate in single-strand regions.\n \t\t Delta_d: PMD rate in double-strand regions.\n");
  fprintf(fp,"\t\t e.g -m Illumina,0.024,0.36,0.68,0.0097\n\n");
  fprintf(fp,"\t-meth | --methylation: \t\t With -m, the fraction of CpG that is methylated (5mC), from 0 to 1. A 5mC deaminates to T, other C to U.\n");
  fprintf(fp,"\t\t <fraction> || <fraction,Delta_s,Delta_d> \t Optionally with the deamination rates of 5mC (default those of -m), e.g. -meth 0.7\n");
  fprintf(fp,"\t-udg | --udg: \t\t With -m, UDG treatment, which removes U but not T: only 5mC keep their C>T.\n");
  fprintf(fp,"\t\t <full> \t\t The C>T of unmethylated C are removed.\n");
  fprintf(fp,"\t\t <half> \t\t As full, but the C>T at the first and last base of each strand are kept (partial UDG).\n");
  fprintf(fp,"\t-dup | --duplicates: \t\t Reads per molecule with -m Illumina, from its four products (F0-F3):\n");
  fprintf(fp,"\t\t <1,2,4> \t\t 1 (default) one of them, 2 the two of one strand, 4 all four.\n");
  fprintf(fp,"\nSequence modifications:\n\n");
  fprintf(fp,"\t-mf  | --mismatch: \t\t Nucleotide substitution frequency file.\n");
  fprintf(fp,"\t-ne  | --noerror: \t\t Disable sequencing errors from -q1/-q2 or -qs while retaining quality scores.\n");
  fprintf(fp,"\nRead Specific: \n\n");
  fprintf(fp,"\t-na  | --noalign: \t\t Using the SAM output as a sequence container without alignment information.\n");
  fprintf(fp,"\t-cl  | --cycle: \t\t Read cycle limit. Defaults to the length of -q1 or the full fragment with -qs. FASTA always uses the full fragment.\n");
  fprintf(fp,"\t-ll  | --lowerlimit: \t\t Lower fragment length limit, 30 or more, default = 30. A shorter fragment is drawn again with -ld, and set to the limit with -l or -lf.\n");
  fprintf(fp,"\t-bl  | --bufferlength: \t\t Buffer length for generated sequence reads stored in the output files, default = 30000000.\n");
  fprintf(fp,"\t-a1  | --adapter1: \t\t Adapter sequence to add for simulated reads (SE) or first read pair (PE), up to the read cycle length.\n");
  fprintf(fp,"\t\t -a1, -a2 and -p need a read cycle length: fastq, sam, bam or cram output, with -cl or -q1.\n");
  fprintf(fp,"\t\t e.g. Illumina TruSeq Adapter 1: AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG \n\n");
  fprintf(fp,"\t-a2  | --adapter2: \t\t Adapter sequence to add for second read pair (PE). \n");
  fprintf(fp,"\t\t e.g. Illumina TruSeq Adapter 2: AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT \n\n");
  fprintf(fp,"\t-p   | --poly: \t\t\t Create Poly(X) tails for reads, containing adapters with lengths below the inferred readcycle length. \n \t\t e.g -p G or -p A \n");
  fprintf(fp,"\nSimulation Specific: \n\n");
  fprintf(fp,"\t-t   | --threads: \t\t Sampling threads (default 1). Keep -t fixed to reproduce the same reads.\n");
  fprintf(fp,"\t-t2  | --threads2: \t\t Number of compression threads, default = the number of sampling threads (-t), at most 12.\n");
  fprintf(fp,"\t-s   | --seed: \t\t\t Random seed, default = drawn from the time and the process ID; it is printed and put in the @PG line.\n");
  fprintf(fp,"\t-rng | --rand: \t\t\t Pseudo-random number generator, default = 5 (xoshiro256+).\n");
  fprintf(fp,"\t\t <0,1,2,3,4,5> \n"); 
  fprintf(fp,"\t\t 0 :  \t\t\t drand48_r (falls back to erand48 on macOS).\n");
  fprintf(fp,"\t\t 1 :  \t\t\t std::default_random_engine, depends on the C++ library.\n"); 
  fprintf(fp,"\t\t 2 :  \t\t\t rand_r\n"); 
  fprintf(fp,"\t\t 3 :  \t\t\t erand48.\n");
  fprintf(fp,"\t\t 4 :  \t\t\t Ran from Numerical Recipes.\n"); 
  fprintf(fp,"\t\t 5 :  \t\t\t xoshiro256+ (default on all platforms).\n");
  return 0;
}
