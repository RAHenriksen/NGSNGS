# Seed and random number generator

[NGSNGS](../README.md) · [Documentation index](../README.md#documentation)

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
and generator. Save the command and version with the results. Run this example from the repository root.

~~~~bash
./ngsngs -i data/reference/mycobacterium_leprae.fa.gz -c 1 -ld Norm,300,20 -cl 150 -seq PE -q1 data/quality/acc_freq_l150_r1.txt.gz -q2 data/quality/acc_freq_l150_r2.txt.gz -s 1 -rng 5 -t 1 -f fq -o Repeatable
~~~~
