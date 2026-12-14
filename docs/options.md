# NGSNGS command-line options

[NGSNGS](../README.md) · [Documentation index](../README.md#documentation)

Run `./ngsngs -h` for the help text for your build. For the other program,
see [Amplicon simulation](amplicon.md). Run examples from the repository root.

[Required options](#required-options) · [Regions](#regions) · [Mutations and variants](#mutations-and-variants) · [Read modifications](#read-modifications) · [Read settings](#read-settings) · [Threads and seed](#threads-and-seed) · [Examples](#examples)

~~~~text
Next Generation Simulator for Next Generation Sequencing Data version v0.9.4

Usage
./ngsngs [options] -i <input_reference.fa> -r/-c <SE reads, PE pairs or mean depth> -l/-lf/-ld <fixed length, length file or length distribution> -seq <SE/PE> -f <output format> -o <output name prefix>
~~~~

~~~~text
-h   | --help: 			 Print help page.

-v   | --version: 			 Print NGSNGS version, git commit and htslib library.
~~~~

## Required options

~~~~text
----- Required -----

	-i   | --input: 		 FASTA reference. Linear fragments must fit within the selected contig or region.

Sequence reads:

	-r   | --reads: 		 Number of single-end reads or paired-end pairs. Use either -r or -c.
	-c   | --coverage: 		 Target mean depth over the selected reference. Overlapping mates count twice.

Fragment Length:

	-l   | --length: 		 Fixed length of simulated fragments, conflicts with -lf & -ld option.
	-lf  | --lengthfile: 		 CDF of a length distribution, conflicts with -l & -ld option.
	-ld  | --lengthdist: 		 Discrete or continuous probability distributions, given their Probability density function, conflicts with -l & -lf option.
		<Uni,Min,Max> 		 Uniform distribution from a closed interval given a minimum and maximum positive integer, e.g. Uni,40,180.
		<Norm,Mean,SD> 		 Normal distribution, given a mean and standard deviation, e.g. Norm,80,30.
		<LogNorm,LogMean,LogSD>  Log-normal distribution, given the mean and standard deviation of the log of the length, e.g. LogNorm,4,1.
		<Pois,Rate> 		 Poisson distribution, given a rate, e.g. Pois,165.
		<Exp,Rate> 		 Exponential distribution, given a rate, e.g. Exp,0.025.
		<Gam,Shape,Scale> 	 Gamma distribution, given a shape and scale, e.g. Gam,20,2.

Output characteristics:

	-seq | --sequencing: 		 Simulate single-end or paired-end reads.
		 <SE||single||single-end>	 single-end.
		 <PE||paired||paired-end>	 paired-end.
	-f   | --format: 		 File format of the simulated output reads.
		 Nucleotide sequence w. different compression levels.
		 <fa||fasta>
		 <fa.gz||fasta.gz>
		 Nucleotide sequence with corresponding quality score w. different compression levels.
		 <fq||fastq>
		 <fq.gz||fastq.gz>
		 Sequence Alignment Map w. different compression levels.
		 <sam||bam||cram>
	-o   | --output: 		 Output prefix. Read files and dumps must be distinct from each other and all inputs.

Format specific:

	-q1  | --quality1: 		 Quality profile for single-end reads or read 1 of a pair in FASTQ, SAM, BAM or CRAM.
	-q2  | --quality2: 		 Quality profile for the second read of a pair in FASTQ, SAM, BAM or CRAM.
	-qs  | --qualityscore: 		 Fixed quality score (1 to 93) for all reads. Use instead of -q1 and -q2.
~~~~

## Regions

~~~~text
----- Optional -----

Simulation mode:

	-circ  | --circular: 		 Allow fragments to wrap around whole chromosomes. Mapped POS and mate positions stay within 1..LN. Regions from -bed, -bed-complement and -flanking stay linear.
	-chr | --chromosomes: 		 Specific chromosomes from input reference file to simulate from.

	-bed | --bed: 			 Simulate sequencing reads solely from the regions in the input bed file.

	-bed-complement | --bed-complement: Simulate sequencing reads from everything except the regions in the input bed file.
					 The bed regions are used as they are; to add flanks, widen them first (e.g. bedtools slop).
~~~~

## Mutations and variants

~~~~text
Random reference mutations:

	-mr | --mutationrate: 			 Mutation rate for random reference mutations (default 0.0). Cannot be combined with -v.
	-g | --generations: 			 Number of generations to simulate with -mr (default 1).
	-v | --variations: 			 Number of random reference mutations (default 0). Cannot be combined with -mr.
	-DumpVar: 			 Write the reference mutations introduced by -mr or -v to <prefix>.txt.

Variants from VCF or BCF:

	-bcf | -vcf: 			 VCF or BCF input. Skip unsupported ALT alleles with a warning. A REF mismatch stops the run.
	-id  | --indiv: 		 Integer value (0 - index) for the number of a specific individual defined in bcf header from -vcf/-bcf input file; -vcf needs either -id or -name.
		 e.g -id 0		 First individual in the provided vcf file.
	-name  | --headername: 		 The name of an individual defined in bcf header from -vcf/-bcf input file, conflicts with -id.
		 e.g -name HG00096		 Individual from the provided vcf file as defined in the header.
	-DumpVCF:			 The prefix of an internally generated fasta file, containing the sequences representing the haplotypes with the variations from the provided vcf file (-vcf|-bcf), one copy of each chromosome per allele of the individual's genotype (e.g. two for a diploid individual).
	-flanking | --flanking: 	 Simulate sequencing reads solely from the regions this many nucleotides on each side of the sample's variants (-vcf);
					 regions that overlap are merged, so nearby variants stay on the same read in phase. Read names use the coordinates
					 of each allele, as in the -DumpVCF file. Default = -1, the whole genome.
~~~~

## Read modifications

~~~~text
Insertions and deletions:

	-indel: 			 Input probabilities and lambda values for a geometric distribution randomly generating insertions and deletions of a random length.
		 <InsProb,DelProb,InsParam,DelParam>
		 InsProb and DelProb are rates per base; the lengths are geometric with InsParam and DelParam. All four are from 0 to 1. SAM/BAM/CRAM records with no aligned bases are marked unmapped. Other reads include indels in the CIGAR.
		 Insertions and deletions 	-indel 0.05,0.1,0.1,0.2
		 Only Insertions 		-indel 0.05,0.0,0.1,0.0
		 Only Deletions 		-indel 0.0,0.5,0.0,0.9
	-DumpIndel: 		 Write <prefix>.txt with one row per SE read or PE pair. Fields are ID, insertion count and list, deletion count and list, fragment lengths before and after indels. Lists use 0-based [original position,modified position:length] or NA.

Postmortem damage (PMD) - Deamination:

	-m   | --model: 		 Choice of deamination model.
		 <Illumina,nv,Lambda,Delta_s,Delta_d> || <nonbiotin,nv,Lambda,Delta_s,Delta_d> 	 Parameters for the damage patterns using the Briggs model altered to suit modern day library preparation.
		 <Roche454,nv,Lambda,Delta_s,Delta_d> || <biotin,nv,Lambda,Delta_s,Delta_d> 	 Parameters for the damage patterns using the Briggs model 2007.
		 The names of earlier versions are still accepted: b|briggs for Illumina, b7|briggs07 for Roche454.
		 nv: Nick rate per site.
		 Lambda: Geometric distribution parameter for overhang length.
		 Delta_s: PMD rate in single-strand regions.
		 Delta_d: PMD rate in double-strand regions.
		 e.g -m Illumina,0.024,0.36,0.68,0.0097

	-meth | --methylation: 		 With -m, the fraction of CpG that is methylated (5mC), from 0 to 1. A 5mC deaminates to T, other C to U.
		 <fraction> || <fraction,Delta_s,Delta_d> 	 Optionally with the deamination rates of 5mC (default those of -m), e.g. -meth 0.7
	-udg | --udg: 		 With -m, UDG treatment, which removes U but not T: only 5mC keep their C>T.
		 <full> 		 The C>T of unmethylated C are removed.
		 <half> 		 As full, but the C>T at the first and last base of each strand are kept (partial UDG).
	-dup | --duplicates: 		 Reads per molecule with -m Illumina, from its four products (F0-F3):
		 <1,2,4> 		 1 (default) one of them, 2 the two of one strand, 4 all four.

Sequence modifications:

	-mf  | --mismatch: 		 Nucleotide substitution frequency file.
	-ne  | --noerror: 		 Disable sequencing errors from -q1/-q2 or -qs while retaining quality scores.
~~~~

## Read settings

~~~~text
Read Specific:

	-na  | --noalign: 		 Using the SAM output as a sequence container without alignment information.
	-cl  | --cycle: 		 Read cycle limit. Defaults to the length of -q1 or the full fragment with -qs. FASTA always uses the full fragment.
	-ll  | --lowerlimit: 		 Lower fragment length limit, 30 or more, default = 30. A shorter fragment is drawn again with -ld, and set to the limit with -l or -lf.
	-bl  | --bufferlength: 		 Buffer length for generated sequence reads stored in the output files, default = 30000000.
	-a1  | --adapter1: 		 Adapter sequence to add for simulated reads (SE) or first read pair (PE), up to the read cycle length.
		 -a1, -a2 and -p need a read cycle length: fastq, sam, bam or cram output, with -cl or -q1.
		 e.g. Illumina TruSeq Adapter 1: AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG

	-a2  | --adapter2: 		 Adapter sequence to add for second read pair (PE).
		 e.g. Illumina TruSeq Adapter 2: AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT

	-p   | --poly: 			 Create Poly(X) tails for reads, containing adapters with lengths below the inferred readcycle length.
		 e.g -p G or -p A
~~~~

## Threads and seed

~~~~text
Simulation Specific:

	-t   | --threads: 		 Sampling threads (default 1). Keep -t fixed to reproduce the same reads.
	-t2  | --threads2: 		 Number of compression threads, default = the number of sampling threads (-t), at most 12.
	-s   | --seed: 			 Random seed, default = drawn from the time and the process ID; it is printed and put in the @PG line.
	-rng | --rand: 			 Pseudo-random number generator, default = 5 (xoshiro256+).
		 <0,1,2,3,4,5>
		 0 :  			 drand48_r (falls back to erand48 on macOS).
		 1 :  			 std::default_random_engine, depends on the C++ library.
		 2 :  			 rand_r
		 3 :  			 erand48.
		 4 :  			 Ran from Numerical Recipes.
		 5 :  			 xoshiro256+ (default on all platforms).
~~~~

## Examples

~~~~bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 2 -s 1 -lf data/length/size_dist.txt.gz -seq SE -m Illumina,0.024,0.36,0.68,0.0097 -q1 data/quality/acc_freq_l150_r1.txt.gz -f bam -o MycoBactBamSEOut

./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -c 3 -t 2 -s 1 -l 100 -seq PE -ne -a1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG -a2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -f fq -o MycoBactFqPEOut

./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -ld Pois,78 -seq SE -mf data/damage/misincorporation.txt.gz -f fa -o MycoBactFaSEOut

./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -lf data/length/size_dist.txt.gz -ll 50 -seq SE -qs 40 -f fq -o MycoBactFqQsLlSEOut

./ngsngs -i data/reference/hg19_mt_sub.fa.gz -r 1000 -t 1 -s 100 -l 150 -seq SE -ne -vcf data/variants/mt_deletion_diploid.vcf.gz -id 0 -q1 data/quality/acc_freq_l150_r1.txt.gz -chr MT -DumpVCF DeletionInfo -f fq -o MtDeletionOut
~~~~

See [more examples](examples.md), [input formats](input-formats.md) and
[coverage and output conventions](simulation.md).
