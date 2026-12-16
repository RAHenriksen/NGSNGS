# Fragment sampling and coverage

[NGSNGS](../README.md) · [Documentation index](../README.md#documentation)

[Read count and mean depth](#read-count-and-mean-depth) · [Variants and alignments](#variants-and-alignments) · [Methylation and UDG](#methylation-and-udg-treatment) · [Indel dump](#indel-dump) · [Output files](#options-output-files-and-interruptions) · [Read ID](#read-id)

## Choosing a start position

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

## Read count and mean depth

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

## Variants and alignments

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

## Methylation and UDG treatment

> **In development.** `-meth` and `-udg` are only in a build from the GitHub
> source, not in the conda package. Please report problems or results that look
> wrong in the [issues](https://github.com/RAHenriksen/NGSNGS/issues).

With `-m`, every C deaminates with the rates of the damage model. In ancient
DNA a methylated C (5mC, nearly always in CpG) deaminates to T and an
unmethylated C to U. Without UDG treatment both are read as T. UDG removes U
but not T, so after UDG treatment only the C>T of methylated CpG are left.

* `-meth F` methylates each CpG of a molecule with probability `F`, on both
  strands together. C outside CpG are unmethylated. `-meth F,Ds,Dd` gives 5mC
  its own deamination rates in single- and double-stranded parts. Otherwise
  5mC uses the `Delta_s` and `Delta_d` of `-m`.
* `-udg full` removes the C>T of every unmethylated C. `-udg half` keeps those
  at the first and last base of each strand, as partial UDG treatment does.
  Strand breaks at the removed U are not simulated. `-udg` without `-meth`
  treats every C as unmethylated.
* NGSNGS decides whether a C or G at a fragment end is part of a CpG from the
  neighbouring reference base. At the ends of a linear contig or of a `-bed`
  region the neighbour is unknown and the base counts as outside CpG.
  The CpG are found on the molecule as it is damaged, after `-vcf`, `-mr`,
  `-v`, `-indel` and `-mf`.
* The log reports the C>T at the first base and G>A at the last base in and
  outside CpG, e.g. `-> Of those in CpG: C>T 10.73% of 23942 C ...`.
* Without `-meth` and `-udg` the reads are the same as before. `-meth 1` with
  the rates of `-m` also gives the same reads as no `-meth`.
* amplicon does not have `-meth` and `-udg`, as its reads have no reference
  context.

For example, a partially UDG-treated library from a sample with 70% of CpG
methylated:

```bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -r 10000 -l 60 -seq SE -f fa \
    -m Illumina,0.024,0.36,0.68,0.0097 -meth 0.7 -udg half -o methylated
```

## Indel dump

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

## Options, output files and interruptions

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

## Read ID
All NGSNGS formats share a similar read ID structure.
~~~~text
T<ThreadNumber>_RID<FragmentID>_S<Read1StrandInfo>_<Chromosome>:<Start>-<End>
_length:<Fragmentlength>_<modVal1Val2Val3Val4>_F<FragmentNumber> R<PairNumber>
~~~~
e.g.
@T0_RID49_S0_NZ_CP029543.1:2236795-2236942_length:148_mod1000_F0 R1

RID49 is the 50th fragment simulated by thread T0 (RID counts from 0 in each thread), so `T<ThreadNumber>_RID<FragmentID>` is unique for each fragment; the PCR duplicates of a fragment (-dup) share it and differ in `F<FragmentNumber>`, so the name before the space is unique for each read (pair). S0 is the forward strand and S1 is the reverse strand, mod1000 equals read with deamination, F0 to F3 are the four products of a molecule with -m Illumina (its two strands and their copies; -dup sets how many of them are read, see the [option reference](options.md#read-modifications)), R1 indicate the sequence is read 1 (See supplementary material for detailed description). In sam, bam and cram output the QNAME is the name without " R1"/" R2", as the SAM format allows no spaces in it and both reads of a pair must have the same QNAME; the FLAG says which is read 1 and read 2.

### Modification vector modVal1Val2Val3Val4
* Val1 signifies deamination of the simulated fragment, 0 = no deamination, 1 = deamination.
* Val2 signifies mismatches from file (-mf) of the simulated fragment, 0 = no mismatch, 1 = 5' mismatch, 2 = 3' mismatch, 3 = mismatch in both ends.
* Val3 records indels in the fragment. 0 = none, 1 = insertions, 2 = deletions, 3 = both.
* Val4 signifies sequencing error (dependent on -q1,-q2 or -qs) in the sequenced reads, 0 = no sequencing error, 1 = sequencing error (in either read of a pair).
