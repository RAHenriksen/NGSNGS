#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <cmath>
#include <algorithm>

#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <zlib.h>

#include <pthread.h>

#include "sampling.h"
#include "mrand.h"
#include "briggs_roche.h"
#include "version.h"
#include "thread_generation.h"
#include "NGSNGS_misc.h"
#include "NGSNGS.h"
#include "NGSNGS_cli.h"
#include "fasta_sampler.h"
#include "fraglen.h"

#include <signal.h>
#define LENS 10000
#define MAXBINS 100

int VERBOSE = 1;
int SIG_COND = 1;

int really_kill =3;

void handler(int /*s*/) {
  if(VERBOSE)
    fprintf(stderr,"\n\t-> Caught SIGNAL: Will try to exit nicely (no more threads are created.\n\t\t\t  We will wait for the current threads to finish)\n");
  
  if(--really_kill!=3)
    fprintf(stderr,"\n\t-> If you really want ngsngs to exit uncleanly ctrl+c: %d more times\n",really_kill+1);
  fflush(stderr);
  if(!really_kill)
    exit(1);
  VERBOSE=0;
  SIG_COND=0;
}

void catchkill(){
  struct sigaction sa;
  sigemptyset (&sa.sa_mask);
  sa.sa_flags = 0;
  sa.sa_handler = handler;
  sigaction(SIGPIPE, &sa, 0);
  sigaction(SIGINT, &sa, 0);  
}

// number of sequencing cycles in a nucleotide quality profile (-q1/-q2): two header lines,
// then five lines (A,C,G,T,N) per cycle
static int quality_profile_cycles(const char *file,const char *opt){
  gzFile gz = gzopen(file,"rb");
  if(gz == Z_NULL)
    die("Could not open the nucleotide quality profile (%s) '%s'. Check the structure of the provided nucleotide quality profile, see README on https://github.com/RAHenriksen/NGSNGS",opt,file);
  int nlines = 0;
  char buf[LENS];
  while(gzgets(gz,buf,LENS))
    nlines++;
  gzclose(gz);
  if(nlines < 7 || (nlines-2) % 5)
    die("The nucleotide quality profile (%s) '%s' has %d lines; it must have 2 + 5 x (number of cycles) lines",opt,file,nlines);
  return (nlines-2)/5;
}

int main(int argc,char **argv){
  // NEXT GENERATION SIMULATOR FOR NEXT GENERATION SEQUENCING DATA - Rasmus Amund Henriksen, Lei Zhao, Thorfinn Sand Korneliussen 
  
  arg_struct *mypars = NULL;
  if(argc==1||(argc==2&&(strcasecmp(argv[1],"--help")==0||strcasecmp(argv[1],"-h")==0))){
    help_page(stderr);
    return argc==1 ? 1 : 0; // no arguments is an error, asking for help is not
  }
  else if(argc==1||(argc==2&&(strcasecmp(argv[1],"--version")==0||strcasecmp(argv[1],"-v")==0))){
    fprintf(stderr,"\t-> ngsngs version %s: %s (htslib: %s) build(%s %s)\n",NGSNGS_RELEASE,NGSNGS_VERSION,hts_version(),__DATE__,__TIME__); 
    return 0;
  }
  else{
    catchkill();
    mypars = getpars(argc,argv);
    if(mypars==NULL)
      return 1;
    
    fprintf(stderr,"\n\t-> ngsngs version %s: %s (htslib: %s) build(%s %s)\n",NGSNGS_RELEASE,NGSNGS_VERSION,hts_version(),__DATE__,__TIME__); 
    fprintf(stderr,"\t-> My commmand: %s\n",mypars->command);

    clock_t t = clock();
    time_t t2 = time(NULL);

    outputformat_e out_format = mypars->out_format;
    double readcov = mypars->coverage;

    // OS specific random number generator
    int rng_given = mypars->rng_type != -1;
    // the default generator is xoshiro256+ (5): the same on every platform, and the fastest
    if (mypars->rng_type == -1)
      mypars->rng_type = 5;
    {
      // the command of the @PG line gets the seed and the generator if they were not given,
      // so that the output file is enough to repeat the run
      kstring_t cmd = {0,0,NULL};
      kputs(mypars->command,&cmd);
      if(!mypars->seed_given)
        ksprintf(&cmd,"-s %lld ",(long long) mypars->seed_arg);
      if(!rng_given)
        ksprintf(&cmd,"-rng %d ",mypars->rng_type);
      free(mypars->command);
      mypars->command = cmd.s;
    }

    if (mypars->reference == NULL){die("Input reference file not recognized, provide -i | --input");}
    if (mypars->out_name == NULL){die("Output filename not provided, provide -o.");}
    
    int readcycle = 0;
    const char* size_dist = mypars->length_dist;
    double mean_length = 0;
    int length_type=-1;double dist_par1 = 0; double dist_par2  = 0;
    
    // quality profile and cycle length relevant for specific formats (fastq and sequence alignment map format)
    if(out_format==fqT|| out_format== fqgzT ||out_format==samT ||out_format==bamT|| out_format== cramT){
      if (mypars->cycle_length != 0){
        readcycle = mypars->cycle_length;
        if (mypars->qual_profile1 == NULL && mypars->fixed_qual == 0){
          die("Could not parse the Nucleotide Quality profile(s), for format <fq, fq.gz, sam, bam, cram> provide -q1 for SE and -q1, -q2 for PE.");
        }

        // the quality profile has a distribution for each cycle, so the reads cannot be longer
        if(mypars->qual_profile1 != NULL){
          int cycles = quality_profile_cycles(mypars->qual_profile1,"-q1");
          if(mypars->cycle_length > cycles)
            die("The read cycle length (-cl %d) is longer than the %d cycles of the quality profile (-q1)",mypars->cycle_length,cycles);
        }
        if(mypars->qual_profile2 != NULL && mypars->fixed_qual == 0){
          int cycles = quality_profile_cycles(mypars->qual_profile2,"-q2");
          if(mypars->cycle_length > cycles)
            die("The read cycle length (-cl %d) is longer than the %d cycles of the quality profile (-q2)",mypars->cycle_length,cycles);
        }
      }
      else{
        if (mypars->qual_profile1 == NULL && mypars->fixed_qual == 0){
          die("Could not parse the Nucleotide Quality profile(s), for format <fq, fq.gz, sam, bam, cram> provide -q1 for SE and -q1, -q2 for PE.");
        }
        else if (mypars->qual_profile1 != NULL){
          readcycle = quality_profile_cycles(mypars->qual_profile1,"-q1");
          // -q1 sets the length of both reads, so -q2 needs as many cycles
          if(mypars->seq_type == PE && mypars->qual_profile2 != NULL && mypars->fixed_qual == 0){
            int cycles2 = quality_profile_cycles(mypars->qual_profile2,"-q2");
            if(cycles2 < readcycle)
              die("The quality profile -q2 has %d cycles, fewer than the %d of -q1, which sets the read length of both reads; give -cl %d or less",cycles2,readcycle,cycles2);
          }
        }
      }
      // shorter reads are discarded, so no read could ever be written
      if(readcycle > 0 && readcycle < MIN_READ_LENGTH)
        die("The reads would be at most %d nt (%s), but reads shorter than %d nt are discarded",readcycle,mypars->cycle_length ? "-cl" : "cycles of the quality profile -q1",MIN_READ_LENGTH);
    }

    // Fragment length (-l, -lf, -ld)
    if (mypars->frag_length != 0){
      if (mypars->frag_length < 0){die("Unable to simulate reads of the desired fixed length (-l), use integers above 0.");}
      else{
        mean_length = mypars->frag_length;
        length_type=0;
        fprintf(stderr,"\t-> Mean fragment length equals the fixed length (-l) of %f nt\n",mean_length);
      } 
    }
    else if (mypars->length_file != NULL){
      // read the (optionally gzipped) length file; entry 0 is (0,0)
      int n_len = 0;
      int *lens = new int[LENS];
      double *freqs = new double[LENS];
      fraglen_read_file(n_len,lens,freqs,mypars->length_file);
      if(n_len < 2)
        die("The fragment length file (-lf) '%s' has no entries",mypars->length_file);
      // the frequencies used to be read as float; keep that so the mean (and -c read counts) is unchanged
      auto cum_freq = [&](int i){ return (double)(float)freqs[i]; };

      if (out_format==faT|| out_format== fagzT) {
        // Calculate mean length for all lines, i.e. the fragment length determines the number of reads, given a specific coverage
        for(int i=1;i<n_len;i++)
          mean_length += lens[i] * (cum_freq(i)-cum_freq(i-1));
      }
      else{
        // Calculate mean length up to a certain readcycle limit, i.e. the read length determines the number of reads, given a specific coverage
        if(mypars->fixed_qual > 0 && mypars->cycle_length == 0)
          readcycle = lens[n_len-1];

        int prev = 1;
        mean_length += lens[prev] * cum_freq(prev);
        for(int cur=2;cur<n_len;cur++){
          if (lens[prev] < readcycle && lens[cur] > readcycle) {
            // If the next line exceeds the limit, only consider the fraction of the current line up to the limit
            double fraction = (cum_freq(prev) + (cum_freq(cur)-cum_freq(prev)) *
                              ((double)(readcycle-lens[prev])/(lens[cur]-lens[prev])));
            mean_length += readcycle * fraction;
            break;
          }
          else if (lens[cur] <= readcycle){
            // If the current line does not exceed the limit, add its full length to the mean
            mean_length += lens[cur] * (cum_freq(cur)-cum_freq(prev));
            prev = cur;
          }
        }
      }
      delete[] lens;
      delete[] freqs;
      fprintf(stderr,"\t-> Mean fragment length of the provided length file (-lf) is %f nt\n",mean_length);
      length_type=1;
    }
    else if (size_dist != NULL){
      // -ld <Name,par1[,par2]>
      char* dist_param = strdup(size_dist);
      char* dist = strtok(dist_param,",");
      char* tok1 = strtok(NULL,",");
      char* tok2 = strtok(NULL,",");
      char* tok3 = strtok(NULL,",");
      int npar = (tok1 != NULL) + (tok2 != NULL);
      dist_par1 = tok1 ? atof(tok1) : 0;
      dist_par2 = tok2 ? atof(tok2) : 0;

      int needpar = 0;
      int valid = 0;
      if (dist == NULL){}
      else if (strcasecmp(dist,"Uni")==0){length_type=2;needpar=2;valid=dist_par1>=0 && dist_par1<=dist_par2;mean_length=(double)(0.5*(dist_par1+dist_par2));}
      else if (strcasecmp(dist,"Norm")==0){length_type=3;needpar=2;valid=dist_par2>0;mean_length= (double)dist_par1;}
      else if (strcasecmp(dist,"LogNorm")==0){length_type=4;needpar=2;valid=dist_par2>0;mean_length= (double)exp((dist_par1+((dist_par2*dist_par2)/2)));}
      else if (strcasecmp(dist,"Pois")==0){length_type=5;needpar=1;valid=dist_par1>0;mean_length= (double)dist_par1;}
      else if (strcasecmp(dist,"Exp")==0){length_type=6;needpar=1;valid=dist_par1>0;mean_length= (double)(1/dist_par1);}
      else if (strcasecmp(dist,"Gam")==0){length_type=7;needpar=2;valid=dist_par1>0 && dist_par2>0;mean_length= (double)(dist_par1*dist_par2);}

      if (needpar == 0){
        die("Unknown length distribution (-ld) '%s', use Uni, Norm, LogNorm, Pois, Exp or Gam.",size_dist);
      }
      if (npar != needpar || tok3 != NULL){
        die("The length distribution (-ld) '%s' takes %d parameter%s.",size_dist,needpar,needpar==1?"":"s");
      }
      if (!valid){
        die("Invalid parameters for the length distribution (-ld) '%s'.",size_dist);
      }
      if (length_type == 2 && (int) dist_par2 < mypars->lower_limit){
        die("The length distribution (-ld) '%s' gives no fragment of at least %d bases, the lower limit (-ll): raise the upper bound, or lower -ll (not below 30).",size_dist,mypars->lower_limit);
      }
      free(dist_param);
      fprintf(stderr,"\t-> Mean fragment length calculated from the provided length distribution (-ld) and parameters is %f nt\n",mean_length);
    }

    if (mypars->cycle_length == 0 && mypars->qual_profile1 == NULL){
      readcycle = (int) mean_length;
      fprintf(stderr,"\t-> The read cycle length is equal to the mean length from the length distribution (-ld) or fixed length (-l): %d\n",readcycle);
    }
    else{
      fprintf(stderr,"\t-> The read cycle length is either provided (-cl): %d or inferred from the quality profile dimension (-q1): %d\n",mypars->cycle_length,readcycle);
    }

    // read in reference genome to calculate the number of reads or coverage depending on genome length
    faidx_t *seq_ref = load_fasta_index(mypars->reference);
    
    int chr_total = faidx_nseq(seq_ref);

    //first capture the cases where no reads or cov has been defined or both defined
    if(mypars->nreads == 0 && readcov == 0.0){
      fprintf(stderr,"must suply number of reads (-r) or desired coverage (-c)");exit(1);
    }
    if(mypars->nreads > 0 &&readcov > 0.0){
      fprintf(stderr,"must not suply number of reads (-r) and desired coverage (-c)");exit(1);
    }
    
    // with -c the number of reads is computed by simulate_reads from the length of the sequence
    // simulated from (after -chr, -bed, -bed-complement and -flanking), which needs the mean
    // length of the part of each fragment that is sequenced
    if (readcov > 0.0){
      if(out_format==fqT|| out_format== fqgzT ||out_format==samT ||out_format==bamT|| out_format== cramT){
        if (mean_length >= readcycle){mean_length = (double)readcycle;}
      }
      mypars->mean_length = mean_length;
    }

    fprintf(stderr,"\t-> Number of contigs/scaffolds/chromosomes in input file (-i): \'%s\': %d\n",mypars->reference,chr_total);
    fprintf(stderr,"\t-> Seed and random number generator: -s %lld -rng %d (%s; repeat the run with these options)\n",
            (long long) mypars->seed_arg,mypars->rng_type,mypars->seed_given ? "seed given with -s" : "seed drawn from the time and the process ID");
    fprintf(stderr,"\t-> Number of sampling threads used (-t): %d and number of compression threads (-t2): %d\n",mypars->threads,mypars->compress_threads);

    if (readcov == 0.0){fprintf(stderr,"\t-> Number of reads to be simulated (-r): %zu\n",mypars->nreads);}

    // additional nucleotides for sequencing reads; the poly-X tail (-p) is added after the adapter
    int add_adapter = mypars->adapter1 != NULL;
    if (!add_adapter && mypars->poly != NULL)
      die("Poly tail error: Missing adapter sequence, provide adapter sequence (-a1,-a2) as well");
    // read 2 of a pair gets -a2: without it ngsngs used to crash
    if (mypars->seq_type == PE && (mypars->adapter1 == NULL) != (mypars->adapter2 == NULL))
      die("Paired-end reads need both adapters, -a1 for read 1 and -a2 for read 2, or neither");
    
    // quality scores from a profile (-q1/-q2) or a fixed score (-qs)
    int has_quality = mypars->qual_profile1 != NULL || mypars->fixed_qual != 0;
    
    if (has_quality){
      if(out_format==fqT|| out_format== fqgzT ||out_format==samT ||out_format==bamT|| out_format== cramT){
        if (mypars->seq_type == PE && mypars->qual_profile2 == NULL && mypars->fixed_qual == 0){
          die("Could not parse the Nucleotide Quality profile(s), for format <fq, fq.gz, sam, bam, cram> provide -q1 for SE and -q1, -q2 for PE.");
        }
      }
    }
    else{
      if(out_format== fqT ||out_format==fqgzT){
        die("Could not parse the Nucleotide Quality profile(s), for format <fq, fq.gz, sam, bam, cram> provide -q1 for SE and -q1, -q2 for PE.");
      }
    }

    if((out_format==faT || out_format==fagzT) && (mypars->qual_profile1 != NULL || mypars->qual_profile2 != NULL || mypars->fixed_qual != 0))
      warn("The quality options (-q1, -q2, -qs) are not used for the output format <fa, fa.gz>; no sequencing errors are added.");

    int qualstringoffset = 0;
    if(fqT==out_format|| fqgzT==out_format)
      qualstringoffset = 33;
    
    // PMD
    int do_illumina = 0;
    int do_roche454 = 0;
    if (mypars->pmd_illumina != NULL)
      do_illumina = 1;
    else if (mypars->pmd_roche454 != NULL)
      do_roche454 = 1;
    
    // Stochastic indels
    int do_indel = 0;
    if (mypars->indel != NULL)
      do_indel = 1;

    // -m (either model) and -mf each add deamination; only one of them
    if((do_illumina || do_roche454) && mypars->sub_profile != NULL)
      die("Conflicting deamination parameters, provide only one of Briggs parameters (-m) or a mismatch file (-mf).");


    // -dup picks among the four products of -m Illumina; without it there is nothing to pick from
    if(mypars->duplicates != 0 && !do_illumina)
      die("-dup/--duplicates is for -m Illumina, whose molecules have four products to take reads from");
    if(mypars->duplicates == 0)
      mypars->duplicates = 1;
    if(do_illumina)
      fprintf(stderr,"\t-> Reads per molecule for the Illumina deamination model (-m Illumina, -dup): %d\n",mypars->duplicates);

    // the values derived above, used by simulate_reads
    mypars->read_cycle = readcycle;
    mypars->length_type = length_type;
    mypars->length_par1 = dist_par1;
    mypars->length_par2 = dist_par2;
    mypars->add_adapter = add_adapter;
    mypars->qual_offset = qualstringoffset;
    mypars->do_illumina = do_illumina;
    mypars->do_roche454 = do_roche454;
    mypars->do_indel = do_indel;

    simulate_reads(mypars);

    fai_destroy(seq_ref);
    fprintf(stderr, "\t[ALL done] cpu-time used =  %.2f sec\n", (float)(clock() - t) / CLOCKS_PER_SEC);
    fprintf(stderr, "\t[ALL done] walltime used =  %.2f sec\n", (float)(time(NULL) - t2));
  }

  arg_struct_destroy(mypars);
}

