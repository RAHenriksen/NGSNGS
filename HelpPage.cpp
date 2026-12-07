#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <math.h>
#include "HelpPage.h"
#include "version.h"

int HelpPage(FILE *fp){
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

float myatof(char *str){
  if (str==NULL)
    fprintf(stderr,"Could not parse Briggs parameters, provide <nv,Lambda,Delta_s,Delta_d>");
  
  return atof(str);
}

void Sizebreak(char *str){
  if (str==NULL)
    fprintf(stderr,"Could not parse the length parameters, provide either fixed length size (-l) \n or parse length distribution file (-lf)");
}

void die(const char *fmt,...){
  va_list ap;
  va_start(ap,fmt);
  fprintf(stderr,"\nError: ");
  vfprintf(stderr,fmt,ap);
  fprintf(stderr,"\nsee helppage (-h)\n");
  va_end(ap);
  exit(1);
}

void warn(const char *fmt,...){
  va_list ap;
  va_start(ap,fmt);
  fprintf(stderr,"\nWarning: ");
  vfprintf(stderr,fmt,ap);
  fprintf(stderr,"\n");
  va_end(ap);
}

int AmpliconHelpPage(FILE *fp){
  fprintf(fp,"Next Generation Simulator for Next Generator Sequencing Data Amplicon simulation - adding nucleotide alterations to existing empirical data\n\n");
  fprintf(fp,"Usage\n./Amplicon [options] --amplicon <InputSequenceFile> --output <AmpliconOutput>\n");
  fprintf(fp,"-h | --help: \t Print help page.\n");
  fprintf(fp,"\nRequired: \n");
  fprintf(fp,"-a | --amplicon: \t Input sequence file in .fq format.\n");
  fprintf(fp,"-o | --output: \t\t Prefix for the output sequence file with nucleotide alterations.\n");
  fprintf(fp,"\nOptional: \n");
  fprintf(fp,"-f   | --format: \t File format of the simulated amplicon file which can be used for file conversion\n");
  fprintf(fp,"\t Nucleotide sequence w. different compression levels. \n\t\t <fa||fasta> \n\t\t <fa.gz||fasta.gz>\t\n"); 
  fprintf(fp,"\t Nucleotide sequence with corresponding quality score w. different compression levels. \n\t\t <fq||fastq> \n\t\t <fq.gz||fastq.gz>\t\n"); 
  fprintf(fp,"\t Sequence Alignment Map w. different compression levels. \n\t\t <sam||bam>\n"); 
  fprintf(fp,"-s   | --seed: \t\t Random seed, default = current calendar time (s).\n");
  fprintf(fp,"-rng | --rand: \t\t Pseudo-random number generator, OS specific\n");
  fprintf(fp,"\t <0,1,2,3> \n"); 
  fprintf(fp,"\t 0 :  \t drand48_r, default for linux or unix, not available for MacOS.\n"); 
  fprintf(fp,"\t 1 :  \t std::uniform_int_distribution\n"); 
  fprintf(fp,"\t 2 :  \t rand_r\n"); 
  fprintf(fp,"\t 3 :  \t erand48, default for MacOS.\n"); 
  fprintf(fp,"\nSequencing errors: \n\n");
  fprintf(fp,"\t-q  | --quality: \t\t Read Quality profile to simulate nucleotide quality scores for fasta input file to generate fastq output.\n");
  fprintf(fp,"\t-qs | --qualityscore: \t\t Simulate a fixed nucleotide quality score for fasta input file to generate fastq output.\n");
  fprintf(fp,"\t-ne  | --noerror: \t\t Disabling the sequencing error substitutions based on nucleotide qualities from the provided quality profile -q or fixed score -qs.\n");
  fprintf(fp,"\nPostmortem damage (PMD) - Deamination: \n\n");
  fprintf(fp,"-m   | --model: \t Deamination model.\n");
  fprintf(fp,"\t <b,nv,Lambda,Delta_s,Delta_d>  || <briggs,nv,Lambda,Delta_s,Delta_d> \t Parameters for the damage patterns using the Briggs model.\n");
  fprintf(fp,"\t nv: Nick rate per site. \n \t Lambda: Geometric distribution parameter for overhang length.\n \t Delta_s: PMD rate in single-strand regions.\n \t Delta_d: PMD rate in double-strand regions.\n");
  fprintf(fp,"\t e.g -m Illumina,0.024,0.36,0.68,0.0097\n\n");  
  fprintf(fp,"\nStochastic Variations: \n\n");
  fprintf(fp,"-indel: \t\t Input probabilities and lambda values for a geometric distribution randomly generating insertions and deletions of a random length.\n");
  fprintf(fp,"\t <InsProb,DelProb,InsParam,DelParam> \t \n");
  fprintf(fp,"\t Indels \t-indel 0.05,0.1,0.1,0.2 \n");
  fprintf(fp,"\t Insertions \t-indel 0.05,0.0,0.1,0.0 \n");
  fprintf(fp,"\t Deletions \t-indel 0.0,0.5,0.0,0.9 \n");
  fprintf(fp,"\nNucleotide Alterations: \n\n");
  fprintf(fp,"-mf  | --mismatch: \t Nucleotide substitution frequency file.\n");

  fprintf(fp,"\nExample\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -m Illumina,0.024,0.36,0.68,0.0097 --format fq.gz --output Amplicon_deamination\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -indel 0.05,0.1,0.1,0.2 --output Amplicon_indel\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.fa.gz --format fq -q data/quality/acc_freq_l150_r1.txt.gz --output Amplicon_seqerr\n");
  fprintf(fp,"./amplicon --amplicon data/amplicon/amplicon_in.bam -mf data/damage/misincorporation.txt.gz --format fa.gz --output Amplicon_deamination\n");
  //./Amplicon --amplicon Amplicon_in.fq -mf ../data/damage/misincorporation.txt.gz --output Amplicon_mismatch.fq\n");
  return 0;
}
