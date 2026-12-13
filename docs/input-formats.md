# Input formats and example data

[NGSNGS](../README.md) · [Documentation index](../README.md#documentation)

[Reference, BED and VCF](#reference-bed-and-vcf) · [Quality profiles](#nucleotide-quality-scores) · [Misincorporation](#misincorporation-file) · [Fragment lengths](#fragment-length-distribution-file) · [Example data](#example-data)

## Reference, BED and VCF

Supply a FASTA reference with `-i`. Use the same chromosome names in the
reference, BED and VCF files. BED intervals use zero-based starts and
exclusive ends. For example, `MT 0 100` selects the first 100 bases of MT.
Use `-bed` to include intervals or `-bed-complement` to exclude them.

VCF positions are 1-based. With `-vcf` or `-bcf`, select one sample by its
zero-based index (`-id 0` for the first sample) or its name (`-name`).
See [variant handling](simulation.md#variants-and-alignments) for REF checks
and supported alleles.

## Nucleotide quality scores
For FASTQ, SAM, BAM or CRAM, choose a fixed score (`-qs`) or quality profiles
(`-q1` for single-end, both `-q1` and `-q2` for paired-end). Omit quality
options for FASTA. The example below uses `data/quality/acc_freq_l150_r1.txt.gz`.
~~~~text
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

## Misincorporation file
The misincorporation file (-mf) gives, for each of the first and last N positions of a fragment and each reference nucleotide, the probability that the nucleotide becomes A, T, G or C (staying the same included). N is inferred from the number of lines, 8 x N; the example data/damage/misincorporation.txt.gz has N = 15 and 120 lines.

Each line has four tab-separated numbers: the cumulative probabilities of becoming **A, T, G and C, in that order**, so the last column is always 1. A line for C at 5' position 1 of `0.011 0.137 0.151 1.0` means C>A 1.1%, C>T 12.6%, C>G 1.5% and C stays C 84.9%.

The lines are in 8 blocks of N lines, one block per end and reference nucleotide (not one line per nucleotide at each position):
~~~~text
Lines 1-15     5' end, reference A, positions 1 to 15 from the 5' end
Lines 16-30    5' end, reference T, positions 1 to 15
Lines 31-45    5' end, reference G, positions 1 to 15
Lines 46-60    5' end, reference C, positions 1 to 15
Lines 61-75    3' end, reference A, positions 1 to 15 from the 3' end (line 61 is the last nucleotide)
Lines 76-90    3' end, reference T
Lines 91-105   3' end, reference G
Lines 106-120  3' end, reference C
~~~~
~~~~text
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


## Fragment length distribution file
Each row of a `-lf` file gives a fragment length and its cumulative probability.
Probabilities must be non-decreasing and end at 1. To allow for rounding,
NGSNGS treats a final value between 0.999999 and 1 (inclusive) as 1.
~~~~text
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

## Example data
The [data directory](../data/) holds the example input files used in the documentation, in the help pages and by the tests. NGSNGS reads the compressed files directly. For gzipped text, `gzip -dc <file> | less` shows their content (on Linux also `zcat`; the macOS `zcat` does not read .gz files).

| Folder | Content | Used with |
|---|---|---|
| `data/reference/` | `mycobacterium_leprae.fa.gz`, `hg19_mt_sub.fa.gz` (two small chromosomes, MT and MT_2) | `-i` |
| `data/quality/` | `acc_freq_l150_r1.txt.gz`, `acc_freq_l150_r2.txt.gz` (quality profiles); `hiseq2500_l150_r1_counts.txt.gz`, `hiseq2500_l150_r2_counts.txt.gz` (ART profiles, input for `misc/QualConvert`) | `-q1`, `-q2` |
| `data/length/` | `size_dist.txt.gz` (fragment length distribution) | `-lf` |
| `data/damage/` | `misincorporation.txt.gz` (misincorporation file); `global_m3_print.txt` (a metaDMG mismatch matrix from `metaDMG-cpp print`, input for `misc/MetaMisConvert`) and `global_m3_misincorporation.txt.gz` (the misincorporation file it gives) | `-mf` |
| `data/variants/` | `mt_{snp,insertion,deletion}_{haploid,diploid}.vcf.gz`, `mt_str.vcf.gz` (short tandem repeat); `mt_capture.bed.gz` (regions) | `-vcf`, `-bed`, `-bed-complement` |
| `data/amplicon/` | `amplicon_in.fq.gz`, `amplicon_in.fa.gz`, `amplicon_in.bam` (the same 1000 reads in three formats) | `amplicon --amplicon` |
