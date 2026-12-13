# Changes since publication

This section summarizes changes to NGSNGS since the original publication in January 2023. See the [option reference](docs/options.md) for usage.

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
