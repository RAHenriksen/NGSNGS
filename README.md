 # [![make](https://github.com/RAHenriksen/NGSNGS/actions/workflows/make.yml/badge.svg)](https://github.com/RAHenriksen/NGSNGS/actions/workflows/make.yml) [![DOI:<10.1093/bioinformatics/btad041>](http://img.shields.io/badge/DOI-<10.1093/bioinformatics/btad041>-B31B1B.svg)](https://doi.org/10.1093/bioinformatics/btad041)

# NEXT GENERATION SIMULATOR FOR NEXT GENERATION SEQUENCING DATA
Rasmus Amund Henriksen, Lei Zhao, Thorfinn Sand Korneliussen \
Contact: rasmus.henriksen@sund.ku.dk

This article was [published](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btad041/6994180) in Oxford Academics as an application note the 20th of January 2023.

NGSNGS is a new program, therefore we are very interested in feedback to solve potential problems, as well as ideas for improvements or additions to specific and relevant features.

# Table of Contents
[Installation](#installation-requirements)
- [Running the tests](#Running-the-tests)

[Additions, Improvements, Alterations](#additions-improvements-alterations)

[Help page](#GENERAL)
- [NGSNGS - reference based simulation](#NGSNGS)
- [NGSNGS - amplicon alteration](#AMPLICON)

[Tutorial](#QUICK-TUTORIAL)

[Fragment sampling and coverage](#fragment-sampling-and-coverage)
- [Variants and alignments](#variants-and-alignments)
- [Indel dump](#indel-dump)
- [Options, output files and interruptions](#options-output-files-and-interruptions)

[Reproducibility](#seed-and-random-number-generator)

[Read ID](#read-id)

[Example data](#Example-data)

[Input file structure](#Input-file-structure)
- [Nucleotide quality scores](#Nucleotide-quality-scores)
- [Misincorporation file](#Misincorporation-file)
- [Fragment length distribution file](#Fragment-length-distribution-file)

[Citation](#CITATION)


## INSTALLATION REQUIREMENTS
### Dependencies
`NGSNGS` requires `HTSlib`, a library used for handling high-throughput sequencing data.

### Install NGSNGS with local HTSlib:
```
git clone https://github.com/samtools/htslib.git

git clone https://github.com/RAHenriksen/NGSNGS.git

cd htslib
git submodule update --init --recursive
make

cd ../NGSNGS; make HTSSRC=../htslib
```

NGSNGS links the libraries HTSlib was built with. A plain `make` in htslib uses libcurl, libbz2 and liblzma, so their development files must be installed. If one of them is missing (e.g. libcurl, which NGSNGS does not need), build HTSlib with `./configure` and leave it out:
```
cd htslib
git submodule update --init --recursive
autoreconf -i
./configure --disable-libcurl
make

cd ../NGSNGS; make HTSSRC=../htslib
```

### Install NGSNGS with conda
A prebuilt NGSNGS is available from bioconda:
```
conda install -c bioconda ngsngs
```

### Install NGSNGS with systemwide installation of htslib
To install NGSNGS do:
```
git clone https://github.com/RAHenriksen/NGSNGS.git
cd NGSNGS; make
```

### What make builds
`make` builds three things:
* `ngsngs`, the simulator
* `amplicon`, the amplicon simulation tool, see [NGSNGS - amplicon alteration](#AMPLICON)
* the helper tools in `misc/` (e.g. `misc/QualConvert` to convert quality profiles)

To build only one of them, use `make ngsngs`, `make amplicon` or `make misc` (with `HTSSRC=../htslib` when using a local HTSlib). `make clean` removes everything that was built.

**NOTE:** Newer version of htslib which includes bam_set1 is required

### Running the tests
```
make test
```
runs the test scripts in `test/` (`samtools` and `md5sum` must be installed). Everything the tests write goes to `test/out/`. `make cleantest` removes `test/out/` and the index files the tests create next to the references in `data/reference/`.

## ADDITIONS, IMPROVEMENTS, ALTERATIONS
The following features has been added since its publication in January 2023. See helppage for usage [Help page](#GENERAL)

* Fixed quality score (-qs): creating one fixed quality score with identical sequencing error for each nucleotide.
* Circular simulation mode (-circ): enable the possibility of simulating sequencing reads crossing the reference genome end coordinate - to simulate bacterial or mitochondria amongst others
* Stochastic mutation rate (-mr) : adding stochastic variation to the input reference genome (-i)
* Fixed number of stochastic SNP's (-v): adds a fixed number of random mutations to the input reference genome (-i)
* Simulate reads solely from regions of interest across the genome (-bed): the regions are given in a bed file. This can be used for CAPTURE sequencing simulation. (Called -incl in earlier versions, which also added 30 flanking nucleotides by default; widen the regions in the bed file instead, e.g. `bedtools slop -b 30`.)
* Simulate reads from everything except the regions in a bed file (-bed-complement). (Called -excl in earlier versions.)
* -bed and -bed-complement can be combined with -vcf: the sample's variants are added to the whole chromosomes, and the regions are then cut out of every allele, so a region that overlaps an indel follows it. The read names hold the allele and the coordinates on it, e.g. `MT_HG00096_allele_1:282-311`, as with -flanking.
* Capture simulation of the regions around the variants of a vcf or bcf file (-vcf -flanking N): only N nucleotides on each side of the sample's variants, with overlapping regions merged so nearby variants are simulated together in phase. (Replaces -cap|--capture and -linkage of earlier versions.)
* Added -name | --headername option to provide an individuals name when simulating variants from vcf files, with the name defined in vcf header
* There is no upper limit on the fragment length, also with deamination (earlier versions had 10000, and deaminated no 3' end above 1024). Fragments are at least -ll long, 30 by default.
* Added an amplicon simulation mode: simulate sequencing errors, mutations or deamination on your empirical data, while allowing for file conversion, see [NGSNGS - amplicon alteration](#AMPLICON)
* ngsngs and amplicon share the code of their alterations (-indel, -mf, -m, qualities and sequencing errors), so the same option does the same in both. amplicon's -m Illumina is now the model of ngsngs (it used the Roche454 model).
* In SAM, BAM and CRAM, mapped reads include indels in the CIGAR. NGSNGS marks reads with no aligned bases as unmapped.
* With -m, ngsngs and amplicon print the deamination at the ends of the molecules, e.g. `-> Deamination at the first base (5'): C>T 22.43% of 57959 C; at the last base (3'): G>A 22.02% of 57856 G`.
* amplicon with sam or bam input keeps the tags of the records (NM and MD only of the reads it does not change), and the reads of a pair keep their name, with what was changed in the tag mo.
* amplicon with -indel on sam or bam input sets the mate fields of pairs (RNEXT, PNEXT, TLEN, MC) as samtools fixmate does, and fasta or fastq input can be written to sam or bam as unmapped records.
* `-indel` uses per-base insertion and deletion probabilities. See [Indel dump](#indel-dump) for the event coordinates and fragment lengths written by `-DumpIndel`.
* amplicon reads the input format from the content of the file (fasta, fastq, sam or bam, also gzipped), not from its name, and will not write over its input. With sam or bam input it leaves out secondary and supplementary records (each read is altered once, as its primary record), keeps IUPAC codes of reverse reads, makes = and X in the CIGAR of a changed read M, sets SO:unsorted when the order changes (-t above 1, -indel), and keeps QUAL * in sam/bam (fastq output takes -qs). The reads of a pair keep one name in fasta and fastq, with what was changed as a comment (mo:0000).
* The continuous length distributions of -ld (Norm, LogNorm, Exp, Gam) are rounded to the nearest length (earlier versions cut the decimals, 0.5 nt shorter on average), and the parameters of -ld must be numbers (integers for Uni).
* The sequencing errors of a quality profile (-q1, -q2) have the error probabilities of its line 2.
* With -m Illumina, S0/S1 in the read name is the strand of the molecule: F0 and F2 are on it, F1 and F3 on the other strand (earlier versions put the molecules of S1 back on the + strand).
* -circ marks the chromosomes TP:circular in the sam, bam and cram header, and a read across the end of a chromosome is named with an end below its start, e.g. chrM:16500-100.
## GENERAL
Next Generation Simulator for Next Generation Sequencing Data version v0.9.3

### NGSNGS
~~~~bash
Next Generation Simulator for Next Generation Sequencing Data version v0.9.3

Usage
./ngsngs [options] -i <input_reference.fa> -r/-c <SE reads, PE pairs or mean depth> -l/-lf/-ld <fixed length, length file or length distribution> -seq <SE/PE> -f <output format> -o <output name prefix>

Example 
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 2 -s 1 -lf data/length/size_dist.txt.gz -seq SE -m Illumina,0.024,0.36,0.68,0.0097 -q1 data/quality/acc_freq_l150_r1.txt.gz -f bam -o MycoBactBamSEOut

./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -c 3 -t 2 -s 1 -l 100 -seq PE -ne -a1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG -a2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -f fq -o MycoBactFqPEOut

./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -ld Pois,78 -seq SE -mf data/damage/misincorporation.txt.gz -f fa -o MycoBactFaSEOut

./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 100000 -t 1 -s 1 -lf data/length/size_dist.txt.gz -ll 50 -seq SE -qs 40 -f fq -o MycoBactFqQsLlSEOut

./ngsngs -i data/reference/hg19_mt_sub.fa.gz -r 1000 -t 1 -s 100 -l 150 -seq SE -ne -vcf data/variants/mt_deletion_diploid.vcf.gz -id 0 -q1 data/quality/acc_freq_l150_r1.txt.gz -chr MT -DumpVCF DeletionInfo -f fq -o MtDeletionOut 

-h   | --help: 			 Print help page.

-v   | --version: 			 Print NGSNGS version, git commit and htslib library.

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

----- Optional ----- 

Simulation mode: 

	-circ  | --circular: 		 Allow fragments to wrap around whole chromosomes. Mapped POS and mate positions stay within 1..LN. Regions from -bed, -bed-complement and -flanking stay linear.
	-chr | --chromosomes: 		 Specific chromosomes from input reference file to simulate from.

	-bed | --bed: 			 Simulate sequencing reads solely from the regions in the input bed file.

	-bed-complement | --bed-complement: Simulate sequencing reads from everything except the regions in the input bed file.
					 The bed regions are used as they are; to add flanks, widen them first (e.g. bedtools slop).


Reference Variations: 

	-mr | --mutationrate: 			 Adding stochastic variations to the reference genome (-i) from a fixed mutation rate, conflicts with number of variations (-v), default = 0.0
	-g | --generations: 			 Adding stochastic variations to the reference genome (-i) according to the fixed mutation rate (-mr) across numerous generations, default = 1
	-v | --variations: 			 Adding a fixed number of stochastic variations to the reference genome (-i), conflicts with mutation rate (-mr), default = 0
	-DumpVar: 			 The prefix of an internally generated txt file (<prefix>.txt), containing the stochastic variations added to the reference genome with -mr or -v.

Genetic Variations: 

	-bcf | -vcf: 			 VCF or BCF input. Skip unsupported ALT alleles with a warning. A REF mismatch stops the run.
	-id  | --indiv: 		 Integer value (0 - index) for the number of a specific individual defined in bcf header from -vcf/-bcf input file; -vcf needs either -id or -name.
		 e.g -id 0		 First individual in the provided vcf file.
	-name  | --headername: 		 The name of an individual defined in bcf header from -vcf/-bcf input file, conflicts with -id.
		 e.g -name HG00096		 Individual from the provided vcf file as defined in the header.
	-DumpVCF:			 The prefix of an internally generated fasta file, containing the sequences representing the haplotypes with the variations from the provided vcf file (-vcf|-bcf), one copy of each chromosome per allele of the individual's genotype (e.g. two for a diploid individual).
	-flanking | --flanking: 	 Simulate sequencing reads solely from the regions this many nucleotides on each side of the sample's variants (-vcf);
					 regions that overlap are merged, so nearby variants stay on the same read in phase. Read names use the coordinates
					 of each allele, as in the -DumpVCF file. Default = -1, the whole genome.

Stochastic Variations: 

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

	-dup | --duplicates: 		 Reads per molecule with -m Illumina, from its four products (F0-F3):
		 <1,2,4> 		 1 (default) one of them, 2 the two of one strand, 4 all four.

Nucleotide Alterations: 

	-mf  | --mismatch: 		 Nucleotide substitution frequency file.
	-ne  | --noerror: 		 Disable sequencing errors from -q1/-q2 or -qs while retaining quality scores.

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
### AMPLICON
~~~~bash
Next Generation Simulator for Next Generation Sequencing Data Amplicon simulation - adding nucleotide alterations to existing empirical data

Usage
./amplicon [options] --amplicon <InputSequenceFile> --output <AmpliconOutput>
-h | --help: 	 Print help page.

Required: 
-a | --amplicon: 	 Input file of reads: fasta or fastq (also gzipped), sam or bam.
-o | --output: 		 Output prefix. The output must be distinct from all inputs.

Optional: 
-f   | --format: 	 File format of the simulated amplicon file which can be used for file conversion, default = the format of the input file
	 Nucleotide sequence w. different compression levels. 
		 <fa||fasta> 
		 <fa.gz||fasta.gz>	
	 Nucleotide sequence with corresponding quality score w. different compression levels. 
		 <fq||fastq> 
		 <fq.gz||fastq.gz>	
	 Sequence Alignment Map w. different compression levels. 
		 <sam||bam>
-t   | --threads: 	 Number of threads, default = 1. The reads are the same for any number of threads; with more than one they can come out in another order.
-s   | --seed: 		 Random seed, default = drawn from the time and the process ID; it is printed and put in the @PG line of sam/bam output.
-rng | --rand: 		 Pseudo-random number generator, default = 5 (xoshiro256+).
	 <0,1,2,3,4,5> 
	 0 :  	 drand48_r (falls back to erand48 on macOS).
	 1 :  	 std::default_random_engine, depends on the C++ library.
	 2 :  	 rand_r
	 3 :  	 erand48.
	 4 :  	 Ran from Numerical Recipes.
	 5 :  	 xoshiro256+ (default on all platforms).

Sequencing errors: 

	-q  | --quality: 		 Read Quality profile to simulate nucleotide quality scores for fasta input file to generate fastq output.
	-qs | --qualityscore: 		 Simulate a fixed nucleotide quality score for fasta input file to generate fastq output, from 1 to 93; also the quality of sam/bam reads without qualities (QUAL *) in fastq output.
	-ne  | --noerror: 		 Disabling the sequencing error substitutions based on nucleotide qualities from the provided quality profile -q or fixed score -qs.

Postmortem damage (PMD) - Deamination: 

-m   | --model: 	 Deamination model.
	 <Illumina,nv,Lambda,Delta_s,Delta_d> || <Roche454,nv,Lambda,Delta_s,Delta_d> 	 Parameters for the damage patterns using the Briggs model.
	 Also accepted: nonbiotin, b|briggs for Illumina, and biotin, b7|briggs07 for Roche454.
	 The models are those of ngsngs; each read is taken to be a whole molecule.
	 nv: Nick rate per site. 
 	 Lambda: Geometric distribution parameter for overhang length.
 	 Delta_s: PMD rate in single-strand regions.
 	 Delta_d: PMD rate in double-strand regions.
	 e.g -m Illumina,0.024,0.36,0.68,0.0097


Stochastic Variations: 

-indel: 		 Input probabilities and lambda values for a geometric distribution randomly generating insertions and deletions of a random length.
	 <InsProb,DelProb,InsParam,DelParam> 	 
	 InsProb and DelProb are rates per base; the lengths are geometric with InsParam and DelParam. All four are from 0 to 1. sam/bam output has the indels in the CIGAR.
	 Indels 	-indel 0.05,0.1,0.1,0.2 
	 Insertions 	-indel 0.05,0.0,0.1,0.0 
	 Deletions 	-indel 0.0,0.5,0.0,0.9 

Nucleotide Alterations: 

-mf  | --mismatch: 	 Nucleotide substitution frequency file.

Example
./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -m Illumina,0.024,0.36,0.68,0.0097 --format fq.gz --output Amplicon_deamination
./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -indel 0.05,0.1,0.1,0.2 --output Amplicon_indel
./amplicon --amplicon data/amplicon/amplicon_in.fa.gz --format fq -q data/quality/acc_freq_l150_r1.txt.gz --output Amplicon_seqerr
./amplicon --amplicon data/amplicon/amplicon_in.bam -mf data/damage/misincorporation.txt.gz --format fa.gz --output Amplicon_mismatch
~~~~

amplicon adds _mod and four flags to the name of each read for what it changed: deamination (-m),
the mismatch file (-mf), indels (-indel: 1 insertions, 2 deletions, 3 both) and sequencing errors,
e.g. _mod1000 for a deaminated read. The two reads of a pair keep the name they had, as they must
share it: in sam and bam output the flags are in the tag mo (mo:Z:1000), in fasta and fastq output
they are a comment after the name (@read mo:1000).

## QUICK TUTORIAL
The first six examples assume you have a reference named `hg19.fa`. They
reuse the output prefix `HgSim`. Choose different prefixes to keep all outputs.
### Generate 1,000 single-end reads in compressed FASTQ with one sampling thread
~~~~bash
./ngsngs -i hg19.fa -r 1000 -f fq.gz -l 100 -seq SE -t 1 -q1 data/quality/acc_freq_l150_r1.txt.gz -o HgSim
~~~~
### Use a fixed quality score and a minimum fragment length of 50 bases
~~~~bash
./ngsngs -i hg19.fa -r 1000 -f fq -lf data/length/size_dist.txt.gz -ll 50 -seq SE -t 1 -qs 40 -o HgSim
~~~~
### generate bam (-f), paired end (-seq), fragment length from a normal distribution mean:350,sd:20 (-ld) but fixed cycle length (-cl) with two independent quality profiles (-q1,-q2)
~~~~bash
./ngsngs -i hg19.fa -r 1000 -f bam -ld norm,350,20 -cl 100 -seq PE -t 1 -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -o HgSim
~~~~
### Disable platform specific errors (-ne), adding deamination pattern with Briggs 2007 model (-m Roche454,...), with ancient fragment length distribution (-lf), using seed 4 (-s)
~~~~bash
./ngsngs -i hg19.fa -r 1000 -f fq -s 4 -ne -lf data/length/size_dist.txt.gz -seq SE -m Roche454,0.024,0.36,0.68,0.0097 -q1 data/quality/acc_freq_l150_r1.txt.gz -o HgSim
~~~~
### Paired-end reads with adapters
The profiles specify 150 cycles. Each mate reads the entire 120-base fragment
and then the first 30 bases of its adapter. Use `-ne` to see the adapter sequences
without sequencing errors.
~~~~bash
./ngsngs -i hg19.fa -r 1000 -f fq -l 120 -seq PE -ne -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -a1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG -a2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT -o HgSim
~~~~
### Single end reads, adapter sequence (-a1) and poly-G tail (-p)
~~~~bash
./ngsngs -i hg19.fa -r 1000 -f fq -l 80 -seq SE -q1 data/quality/acc_freq_l150_r1.txt.gz -a1 AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG -p G -o HgSim
~~~~
The 80-base fragment and 65-base adapter leave five cycles for the poly-G tail.
Adapters fill unused cycles only when the fragment is shorter than the cycle
limit. Set the limit with `-cl` or use the length of `-q1`. With `-qs`, adapters
and poly-X tails require an explicit `-cl`.

### Examples with the files in data/ (run from the NGSNGS directory)
Deaminated ancient DNA, single-end reads in a sam file storing the genomic origin of each read
~~~~bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 1000 -t 1 -s 1 -lf data/length/size_dist.txt.gz -seq SE -m Illumina,0.024,0.36,0.68,0.0097 -q1 data/quality/acc_freq_l150_r1.txt.gz -f sam -o MycoBactSamDeaminSE
~~~~
Long-read simulation in a fasta file (no cycle length limitation)
~~~~bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 1000 -t 1 -s 1 -ld Norm,2300,52 -seq SE -f fa -o MycoBactFASE
~~~~
Modern paired-end data with an insert size of 500, cycle length of 100 (inner distance 300), fixed quality score of 40 and read specific nucleotide substitutions (-mf)
~~~~bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 1000 -t 1 -s 1 -l 500 -cl 100 -qs 40 -mf data/damage/misincorporation.txt.gz -seq PE -f fq -o ModernPEmismatch
~~~~
Modern paired-end data with overlapping reads and stochastic indels (-indel), without sequencing errors
~~~~bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -indel 0.005,0.001,0.1,0.2 -c 0.5 -ne -ld Uni,180,250 -seq PE -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -f fq -o PEreadOverlapIndel
~~~~

## Fragment sampling and coverage

### Choosing a start position

For a linear contig or region of length `L` and a fragment of length `F`,
NGSNGS samples uniformly from the zero-based starts `0` through `L - F`,
inclusive. A 40-base fragment on a 100-base contig has 61 possible starts.
Only one covers the first base, while 40 cover the middle base. Even with
uniform starts, expected fragment coverage is lower near the ends.

With `-circ`, a whole chromosome has `L` possible starts and fragments can wrap
around its end. Regions selected with `-bed`, `-bed-complement` or `-flanking`
stay linear. In both modes, if the selected sequence is shorter than the
fragment, NGSNGS draws again.

NGSNGS rejects fragments with N at both ends and reads with **more than 5% N**.
Both `N` and `n` count. In paired-end mode, either mate failing the read filter
discards the pair.

### Read count and mean depth

Use `-r` for an exact number of single-end reads or paired-end pairs.
For example, `-r 1000 -seq PE` produces 1,000 pairs (2,000 reads).
Use `-c` instead to request a target mean depth. Given depth `C`, selected
reference length `G` and expected reference bases per read `E`, NGSNGS uses

| Mode | Output count |
|---|---|
| Single-end | `floor(C * G / E)` reads |
| Paired-end | `floor(C * G / (2 * E))` pairs |

For example, at 10× depth over 30,000 bases with 150 bases per read,
NGSNGS generates 2,000 single-end reads or 1,000 pairs. Overlapping mates
count twice in their overlap. A count that rounds down to zero is an error.

* **Reference length.** `G` counts the reference bases selected by `-chr`,
  `-bed` or `-bed-complement`. With `-flanking`, it counts the merged regions
  around variants in reference coordinates. With `-vcf`, the target depth
  is summed over alleles. A diploid sample at 10× targets 10× in total.
* **Read length.** For each fragment, count the smaller of its length and
  the cycle limit (`-cl`, otherwise the length of `-q1`). FASTA and `-qs`
  without `-cl` use the whole fragment. Adapters and tails contribute no
  reference bases. NGSNGS computes the mean exactly for `-l` and `-lf`.
  For `-ld` it estimates the mean from one million draws with a separate
  seed. The same lower limit (`-ll`) applies as in the simulation.
* **Observed depth.** The count is set before sampling. Length variation,
  rejected fragments, indels and unmapped reads can change the observed
  depth. Individual positions can differ from the mean.

### Variants and alignments

For `-vcf` or `-bcf`, NGSNGS accepts literal ALT sequences made of A, C, G,
T and N in either case. It warns and skips unsupported alleles, including
breakends, `<DEL>` and `*`. Other supported alleles in the same record can
still be used. Before applying a variant, NGSNGS compares its entire REF
allele with the original FASTA sequence, ignoring case. A mismatch stops the
run and reports the chromosome, 1-based position and both sequences.

In SAM, BAM and CRAM, `-circ` marks whole chromosomes with `TP:circular`.
Mapped starts and mapped mate positions (POS and PNEXT) stay within
`1..LN` even when the alignment extends across the origin.

If an insertion fills a read and leaves no aligned bases, NGSNGS retains
the read as unmapped with CIGAR `*` and MAPQ 0. If its mate maps, the
unmapped read is placed at that mate's position. Both records have TLEN 0
and the proper-pair flag cleared. Explicit `-na` output uses MAPQ 255.

### Indel dump

With `-indel`, `-DumpIndel events` writes `events.txt` with one tab-separated
row per single-end read or paired-end pair. The seven columns are

1. Read ID shared by the mates
2. Insertion count
3. Insertion list
4. Deletion count
5. Deletion list
6. Fragment length before indels
7. Fragment length after indels

Each event is `[original position,modified position:length]`. Positions are
zero-based offsets on the fragment before and after the edits, in reference
orientation, before clipping to the cycle limit. Each empty list is `NA`.
For a 100-base fragment without indels, the last six fields are
`0  NA  0  NA  100  100`, even when each mate reads only 40 bases.

### Options, output files and interruptions

Give each option once, including its aliases. For example, `-r` and `--reads`
are the same option. NGSNGS rejects conflicting choices such as `-r` with
`-c` or multiple length sources (`-l`, `-lf`, `-ld`).

Both programs check output paths against inputs, including hard links and
symbolic links. NGSNGS also checks its read files and dumps against each
other before writing. For example, `-DumpVar x` and `-DumpIndel x` would both
write `x.txt`. Existing unrelated output files can still be overwritten.

An interrupted `ngsngs` run can leave partial files. Check the exit status
before using them. SIGINT (Ctrl-C) returns 130, SIGPIPE 141 and SIGTERM 143.
A second signal forces immediate exit.

## Seed and random number generator

To reproduce a run, keep the same program version, input files, options,
seed (`-s`) and generator (`-rng`). For `ngsngs`, also keep the **same number
of sampling threads** (`-t`). Each thread has its own random stream, so changing
`-t` can change which reads are generated. With multiple threads, output order
can vary between runs. In `amplicon`, random draws are tied to the input read,
so changing the thread count can change the order while preserving the reads.

Both programs default to `-rng 5` (xoshiro256+) on all platforms. Earlier
versions used `-rng 0` on Linux and `-rng 3` on macOS. Selecting an older
generator alone cannot reproduce a run if the simulation algorithm has
changed. On macOS, `-rng 0` falls back to `-rng 3`.

In earlier project benchmarks, generator 5 was about twice as fast as the
previous defaults with quality profiles and performed similarly for FASTA.
Timing depends on the workload and platform.

Without `-s`, the program derives a seed from the time and process ID.
The log and the command in the SAM/BAM/CRAM `@PG` header record the seed
and generator. Save the command and version with the results. For example,

~~~~bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -c 1 -ld Norm,300,20 -cl 150 -seq PE -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -s 1 -rng 5 -t 1 -f fq -o Repeatable
~~~~

## Read ID
All NGSNGS formats share a similar read ID structure.
~~~~bash
T<ThreadNumber>_RID<FragmentID>_S<Read1StrandInfo>_<Chromosome>:<Start>-<End>
_length:<Fragmentlength>_<modVal1Val2Val3Val4>_F<FragmentNumber> R<PairNumber>
~~~~
e.g.
@T0_RID49_S0_NZ_CP029543.1:2236795-2236942_length:148_mod1000_F0 R1

RID49 is the 50th fragment simulated by thread T0 (RID counts from 0 in each thread), so T<ThreadNumber>_RID<FragmentID> is unique for each fragment; the PCR duplicates of a fragment (-dup) share it and differ in F<FragmentNumber>, so the name before the space is unique for each read (pair). S0 is the forward strand and S1 is the reverse strand, mod1000 equals read with deamination, F0 to F3 are the four products of a molecule with -m Illumina (its two strands and their copies; -dup sets how many of them are read, see the help page), R1 indicate the sequence is read 1 (See supplementary material for detailed description). In sam, bam and cram output the QNAME is the name without " R1"/" R2", as the SAM format allows no spaces in it and both reads of a pair must have the same QNAME; the FLAG says which is read 1 and read 2.

### Modification vector modVal1Val2Val3Val4
* Val1 signifies deamination of the simulated fragment, 0 = no deamination, 1 = deamination.
* Val2 signifies mismatches from file (-mf) of the simulated fragment, 0 = no mismatch, 1 = 5' mismatch, 2 = 3' mismatch, 3 = mismatch in both ends.
* Val3 signifies stochastic structural variations in the sequenced reads, 0 = no variation, 1 = insertions, 2 = deletions, 3 = insertions and deletions. 
* Val4 signifies sequencing error (dependent on -q1,-q2 or -qs) in the sequenced reads, 0 = no sequencing error, 1 = sequencing error (in either read of a pair).

## Example data
The folder `data/` holds the example input files used in this README, in the help pages and by the tests. All files are compressed with bgzip; NGSNGS reads them directly, and `gzip -dc <file> | less` shows their content (on Linux also `zcat`; the macOS `zcat` does not read .gz files).

| Folder | Content | Used with |
|---|---|---|
| `data/reference/` | `mycobacterium_leprae.fa.gz`, `hg19_mt_sub.fa.gz` (two small chromosomes, MT and MT_2) | `-i` |
| `data/quality/` | `acc_freq_l150_r1.txt.gz`, `acc_freq_l150_r2.txt.gz` (quality profiles); `hiseq2500_l150_r1_counts.txt.gz`, `hiseq2500_l150_r2_counts.txt.gz` (ART profiles, input for `misc/QualConvert`) | `-q1`, `-q2` |
| `data/length/` | `size_dist.txt.gz` (fragment length distribution) | `-lf` |
| `data/damage/` | `misincorporation.txt.gz` (misincorporation file); `global_m3_print.txt` (a metaDMG mismatch matrix from `metaDMG-cpp print`, input for `misc/MetaMisConvert`) and `global_m3_misincorporation.txt.gz` (the misincorporation file it gives) | `-mf` |
| `data/variants/` | `mt_{snp,insertion,deletion}_{haploid,diploid}.vcf.gz`, `mt_str.vcf.gz` (short tandem repeat); `mt_capture.bed.gz` (regions) | `-vcf`, `-bed`, `-bed-complement` |
| `data/amplicon/` | `amplicon_in.fq.gz`, `amplicon_in.fa.gz`, `amplicon_in.bam` (the same 1000 reads in three formats) | `amplicon --amplicon` |

## Input file structure
### Nucleotide quality scores
For FASTQ, SAM, BAM or CRAM, choose a fixed score (`-qs`) or quality profiles
(`-q1` for single-end, both `-q1` and `-q2` for paired-end). Omit quality
options for FASTA. The example below uses `data/quality/acc_freq_l150_r1.txt.gz`.
~~~~bash
Line1: 3		7		16		23		28		34		38		41
Line2: 0.501187		0.199526	0.025119	0.005012	0.001585	0.000398	0.000158	0.000079
Line3: 5.848056e-07 	5.853904e-04 	2.188810e-02 	2.653555e-02 	1.208910e-01 	1.000000e+00 	0.000000e+00 	0.000000 	
Line4: 3.960783e-07 	4.626195e-04 	1.261628e-02 	1.813564e-02 	7.776444e-02 	1.000000e+00 	0.000000e+00 	0.000000 
Line5: 3.450651e-07 	8.071072e-04 	5.794989e-02 	8.024696e-02 	1.755377e-01 	1.000000e+00 	0.000000e+00 	0.000000 	
.
.
.
Line750: 1.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	
Line751: 1.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	
Line752: 1.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00 	0.000000e+00
~~~~
* The first two lines signify the possible quality scores to be simulated and their corresponding error probability.
* The remaining lines are separated into 5 equal regions, i.e 750/5 -> 150. Signifying the number of positions for which a read can have simulated nucleotide quality scores. The first 150 lines -> A, next T, then G, then C, and finally N. The line used for a base is chosen by the base in the read and its position.
* Each of these lines is cumulative: the value in a column is the probability that the quality score is at most that column's score, so the values increase to 1. The probability of one score is the difference to the previous column. Line 3 (A, position 1) gives Q7 0.06%, Q16 2.1%, Q23 0.5%, Q28 9.4% and Q34 87.9%. Once a line reaches 1, the remaining columns may be written as 0 (or 1): those scores are never simulated. NGSNGS stops with an error if a line never reaches 1.
* Each position of a read is drawn independently from its line; qualities of neighbouring positions or of the same read are not correlated.
* Unless you set `-cl`, the cycle limit for both mates comes from `-q1`. A 752-line profile gives (752 − 2) / 5 = 150 cycles. Each profile must cover the requested cycles.
* `-ne` keeps quality scores and disables sequencing errors for both profiles and fixed scores. Other requested changes such as indels and deamination still apply.
### Misincorporation file 
The misincorporation file (-mf) gives, for each of the first and last N positions of a fragment and each reference nucleotide, the probability that the nucleotide becomes A, T, G or C (staying the same included). N is inferred from the number of lines, 8 x N; the example data/damage/misincorporation.txt.gz has N = 15 and 120 lines.

Each line has four tab-separated numbers: the cumulative probabilities of becoming **A, T, G and C, in that order**, so the last column is always 1. A line for C at 5' position 1 of `0.011 0.137 0.151 1.0` means C>A 1.1%, C>T 12.6%, C>G 1.5% and C stays C 84.9%.

The lines are in 8 blocks of N lines, one block per end and reference nucleotide (not one line per nucleotide at each position):
~~~~bash
Lines 1-15     5' end, reference A, positions 1 to 15 from the 5' end
Lines 16-30    5' end, reference T, positions 1 to 15
Lines 31-45    5' end, reference G, positions 1 to 15
Lines 46-60    5' end, reference C, positions 1 to 15
Lines 61-75    3' end, reference A, positions 1 to 15 from the 3' end (line 61 is the last nucleotide)
Lines 76-90    3' end, reference T
Lines 91-105   3' end, reference G
Lines 106-120  3' end, reference C
~~~~
~~~~bash
	A 	 	T 	 	G  		C
Line1: 0.865434 	0.888339 	0.953086 	1.000000
Line2: 0.882001 	0.894563 	0.979380 	1.000000
.
.
Line46: 0.011151 	0.136731 	0.151450 	1.000000
.
.
Line120: 0.003241 	0.015273 	0.019467 	1.000000
~~~~
A mapDamage 2 misincorporation.txt can be converted to this format with `misc/MisConvert -i misincorporation.txt -o NGSNGS_mis.txt` (build it with `make` in misc/); it sums the counts over chromosomes and strands and keeps the number of positions of the mapDamage table (25 by default). A metaDMG mismatch matrix (.bdamage.gz) is converted from the text output of `metaDMG-cpp print` for a single reference/taxid (`-r <id>`):
~~~~bash
metaDMG-cpp print -r <id> matrix.bdamage.gz > print.txt
misc/MetaMisConvert -i print.txt -o NGSNGS_mis.txt
./ngsngs ... -mf NGSNGS_mis.txt
~~~~

### Fragment length distribution file
Each row of a `-lf` file gives a fragment length and its cumulative probability.
Probabilities must be non-decreasing and end at 1. To allow for rounding,
NGSNGS treats a final value between 0.999999 and 1 (inclusive) as 1.
~~~~bash
35	0.00540914
36	0.01326621
37	0.02248544
38	0.03442894
39	0.04907704
.
.
.
187	0.9997630062
188	0.9998814542
189	0.999920937
190	0.9999406784
191	1
~~~~
* Given the above nucleotide quality profile, those reads with a fragment length above the inferred the cycle length (150 bp), will have an discrepancy between the read id "length:&lt;Fragmentlength&gt;" and the simulated output sequence length. 

## CITATION
Bibtex citation
~~~~bash
@article{10.1093/bioinformatics/btad041,
    author = {Henriksen, Rasmus Amund and Zhao, Lei and Korneliussen, Thorfinn Sand},
    title = "{NGSNGS: Next generation simulator for next generation sequencing data}",
    journal = {Bioinformatics},
    year = {2023},
    month = {01},
    issn = {1367-4811},
    doi = {10.1093/bioinformatics/btad041},
    url = {https://doi.org/10.1093/bioinformatics/btad041},
    note = {btad041},
    eprint = {https://academic.oup.com/bioinformatics/advance-article-pdf/doi/10.1093/bioinformatics/btad041/48800233/btad041.pdf},
}
~~~~

 
