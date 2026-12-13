# Simulation examples

[NGSNGS](../README.md) · [Documentation index](../README.md#documentation)

Run these commands from the repository root. To try the examples without
your own FASTA file, jump to [examples with bundled data](#examples-with-bundled-data).
See also [options](options.md) and [amplicon examples](amplicon.md#examples).

## Examples with your own reference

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

### Paired-end BAM with two quality profiles

Draw fragment lengths from a normal distribution with mean 350 and standard
deviation 20. Limit each read to 100 cycles using `-cl`.
~~~~bash
./ngsngs -i hg19.fa -r 1000 -f bam -ld norm,350,20 -cl 100 -seq PE -t 1 -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -o HgSim
~~~~

### Deamination without sequencing errors

Use the Roche454 model (Briggs 2007), the ancient fragment length distribution
and seed 4. The `-ne` flag disables sequencing errors.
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

## Examples with bundled data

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

For more commands, see [VCF and other examples](options.md#examples) and
[reproducing a run](reproducibility.md).
