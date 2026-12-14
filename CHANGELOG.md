# Changelog

## Unreleased

* **Methylation and UDG treatment** (#26). With `-m`, `-meth F[,Ds,Dd]` methylates a fraction of the CpG, optionally with their own deamination rates, and `-udg full|half` removes the C>T of unmethylated C as UDG treatment does. The log splits the deamination at the ends into CpG and other C. Without the options the reads are unchanged. See [Methylation and UDG treatment](docs/simulation.md#methylation-and-udg-treatment).

## v0.9.4 (2026-12-14)

Runs of v0.9.3 cannot be repeated exactly: with the same seed, v0.9.4 gives other reads (same distributions).

* **Random numbers.** The default generator is xoshiro256+ (`-rng 5`) on all platforms. Without `-s` the seed comes from the time and the process ID; it is printed and written to the `@PG` line. Mutations and fragment lengths have their own random streams, independent of the fragment starts.
* **Options.** Unknown, duplicate, conflicting or out-of-range options stop with an error and exit status 1. `-incl`/`-excl` are now `-bed`/`-bed-complement` (without flanks), and `--capture`/`-linkage` are replaced by `-vcf -flanking N`. `-m3` and `-Dumpm3` are removed.
* **Sequence modifications.** ngsngs and amplicon share one implementation of `-indel`, `-mf`, `-m`, qualities and sequencing errors. `-indel` InsProb and DelProb are rates per base. Quality profiles are read as cumulative, and their error probabilities (line 2) are used.
* **Fragments and reads.** No upper limit on the fragment length. Uniform fragment starts near linear contig ends. `-ld` lengths are rounded, and `-lf` files must end at 1. Reads with up to 5% N (`N` or `n`) are kept.
* **SAM/BAM/CRAM.** Indels are in the CIGAR, reads with no aligned bases are unmapped, pairs are flagged as proper pairs, `-circ` chromosomes are marked `TP:circular` with POS and PNEXT within 1..LN, and `-na` writes valid unmapped records.
* **VCF.** Variants are added with `-bed` and `-bed-complement`, unsupported ALT alleles are skipped, and a REF that does not match the reference stops the run.
* **amplicon.** Reads the format from the file content, keeps the tags and names of sam/bam records, sets the mate fields after `-indel`, and writes fasta/fastq input to sam/bam as unmapped records.
* **Safety.** Outputs may not overwrite inputs or each other. An interrupted run exits 128 + the signal number and reports that the output may be incomplete.
* **Build.** `make` builds ngsngs, amplicon and the misc tools; htslib's optional libraries (e.g. libcurl) are no longer required. `misc/VCFtoBED` is removed.
* **Documentation.** The README is short, with guides in `docs/`.

## Changes since publication

This section summarizes changes to NGSNGS since the original publication in January 2023 (up to v0.9.4). See the [option reference](docs/options.md) for usage.

* Fixed quality score (-qs): creating one fixed quality score with identical sequencing error for each nucleotide.
* Circular simulation mode (-circ): enable the possibility of simulating sequencing reads crossing the reference genome end coordinate - to simulate bacterial or mitochondria amongst others
* Random reference mutations can be specified by rate (`-mr`) or count (`-v`).
* Simulate reads solely from regions of interest across the genome (-bed): the regions are given in a bed file. This can be used for CAPTURE sequencing simulation. (Called -incl in earlier versions, which also added 30 flanking nucleotides by default; widen the regions in the bed file instead, e.g. `bedtools slop -b 30`.)
* Simulate reads from everything except the regions in a bed file (-bed-complement). (Called -excl in earlier versions.)
* -bed and -bed-complement can be combined with -vcf: the sample's variants are added to the whole chromosomes, and the regions are then cut out of every allele, so a region that overlaps an indel follows it. The read names hold the allele and the coordinates on it, e.g. `MT_HG00096_allele_1:282-311`, as with -flanking.
* Capture simulation of the regions around the variants of a vcf or bcf file (-vcf -flanking N): only N nucleotides on each side of the sample's variants, with overlapping regions merged so nearby variants are simulated together in phase. (Replaces -cap|--capture and -linkage of earlier versions.)
* Added -name | --headername option to provide an individuals name when simulating variants from vcf files, with the name defined in vcf header
* There is no upper limit on the fragment length, also with deamination (earlier versions had 10000, and deaminated no 3' end above 1024). Fragments are at least -ll long, 30 by default.
* Added an amplicon simulation mode: simulate sequencing errors, mutations or deamination on your empirical data, while allowing for file conversion, see [Amplicon simulation](docs/amplicon.md)
* ngsngs and amplicon share the code for sequence modifications (-indel, -mf, -m, qualities and sequencing errors), so the same option does the same in both. amplicon's -m Illumina is now the model of ngsngs (it used the Roche454 model).
* In SAM, BAM and CRAM, mapped reads include indels in the CIGAR. NGSNGS marks reads with no aligned bases as unmapped.
* With -m, ngsngs and amplicon print the deamination at the ends of the molecules, e.g. `-> Deamination at the first base (5'): C>T 22.43% of 57959 C; at the last base (3'): G>A 22.02% of 57856 G`.
* amplicon with sam or bam input keeps the tags of the records (NM and MD only of the reads it does not change), and the reads of a pair keep their name, with what was changed in the tag mo.
* amplicon with -indel on sam or bam input sets the mate fields of pairs (RNEXT, PNEXT, TLEN, MC) as samtools fixmate does, and fasta or fastq input can be written to sam or bam as unmapped records.
* `-indel` uses per-base insertion and deletion probabilities. See [Indel dump](docs/simulation.md#indel-dump) for the event coordinates and fragment lengths written by `-DumpIndel`.
* amplicon reads the input format from the content of the file (fasta, fastq, sam or bam, also gzipped), not from its name, and will not write over its input. With sam or bam input it leaves out secondary and supplementary records (each read is altered once, as its primary record), keeps IUPAC codes of reverse reads, makes = and X in the CIGAR of a changed read M, sets SO:unsorted when the order changes (-t above 1, -indel), and keeps QUAL * in sam/bam (fastq output takes -qs). The reads of a pair keep one name in fasta and fastq, with what was changed as a comment (mo:0000).
* The continuous length distributions of -ld (Norm, LogNorm, Exp, Gam) are rounded to the nearest length (earlier versions cut the decimals, 0.5 nt shorter on average), and the parameters of -ld must be numbers (integers for Uni).
* The sequencing errors of a quality profile (-q1, -q2) have the error probabilities of its line 2.
* With -m Illumina, S0/S1 in the read name is the strand of the molecule: F0 and F2 are on it, F1 and F3 on the other strand (earlier versions put the molecules of S1 back on the + strand).
* -circ marks the chromosomes TP:circular in the sam, bam and cram header, and a read across the end of a chromosome is named with an end below its start, e.g. chrM:16500-100.
