# Amplicon simulation

[NGSNGS](../README.md) · [Documentation index](../README.md#documentation)

Use `amplicon` to modify existing reads or convert between formats.
Run `./amplicon -h` for the options in your build. The examples use
[files included in the repository](input-formats.md#example-data).

~~~~text
NGSNGS amplicon simulation - apply sequence modifications to existing reads

Usage
./amplicon [options] --amplicon <InputSequenceFile> --output <AmpliconOutput>
-h | --help: 	 Print help page.

Required:
-a | --amplicon: 	 Input file of reads: fasta or fastq (also gzipped), sam or bam.
-o | --output: 		 Output prefix. The output must be distinct from all inputs.
~~~~

## Output, threads and seed

~~~~text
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
~~~~

## Sequencing errors and modifications

~~~~text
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


Insertions and deletions:

-indel: 		 Input probabilities and lambda values for a geometric distribution randomly generating insertions and deletions of a random length.
	 <InsProb,DelProb,InsParam,DelParam>
	 InsProb and DelProb are rates per base; the lengths are geometric with InsParam and DelParam. All four are from 0 to 1. sam/bam output has the indels in the CIGAR.
	 Indels 	-indel 0.05,0.1,0.1,0.2
	 Insertions 	-indel 0.05,0.0,0.1,0.0
	 Deletions 	-indel 0.0,0.5,0.0,0.9

Sequence modifications:

-mf  | --mismatch: 	 Nucleotide substitution frequency file.
~~~~

## Examples

~~~~bash
./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -m Illumina,0.024,0.36,0.68,0.0097 --format fq.gz --output Amplicon_deamination
./amplicon --amplicon data/amplicon/amplicon_in.fq.gz -indel 0.05,0.1,0.1,0.2 --output Amplicon_indel
./amplicon --amplicon data/amplicon/amplicon_in.fa.gz --format fq -q data/quality/acc_freq_l150_r1.txt.gz --output Amplicon_seqerr
./amplicon --amplicon data/amplicon/amplicon_in.bam -mf data/damage/misincorporation.txt.gz --format fa.gz --output Amplicon_mismatch
~~~~

## Read names and tags

`amplicon` adds `_mod` and four flags to the name of each read for what it changed: deamination (-m),
the mismatch file (-mf), indels (-indel: 1 insertions, 2 deletions, 3 both) and sequencing errors,
e.g. `_mod1000` for a deaminated read. The two reads of a pair keep the name they had, as they must
share it: in sam and bam output the flags are in the tag `mo` (`mo:Z:1000`), in fasta and fastq output
they are a comment after the name (`@read mo:1000`).
