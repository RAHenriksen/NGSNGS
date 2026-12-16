# NGSNGS

[![make](https://github.com/RAHenriksen/NGSNGS/actions/workflows/make.yml/badge.svg)](https://github.com/RAHenriksen/NGSNGS/actions/workflows/make.yml) [![DOI: 10.1093/bioinformatics/btad041](https://img.shields.io/badge/DOI-10.1093%2Fbioinformatics%2Fbtad041-B31B1B)](https://doi.org/10.1093/bioinformatics/btad041)

NGSNGS simulates single-end and paired-end sequencing reads from a FASTA
reference. Choose the read count or coverage and write FASTA, FASTQ, SAM,
BAM or CRAM. To modify reads you already have, use [amplicon](docs/amplicon.md).

[Installation](#installation) · [Quick start](#quick-start) · [Documentation](#documentation) · [Citation](#citation)

## Installation

NGSNGS uses HTSlib to read and write sequencing data.
**Install a prebuilt package with Bioconda**

```bash
conda install -c bioconda ngsngs
```

**Build from source** with a system installation of HTSlib that includes `bam_set1`.

```bash
git clone https://github.com/RAHenriksen/NGSNGS.git
cd NGSNGS
make
```

<details>
<summary>Build with a local copy of HTSlib</summary>

```
git clone https://github.com/samtools/htslib.git
git clone https://github.com/RAHenriksen/NGSNGS.git

cd htslib
git submodule update --init --recursive
make
cd ../NGSNGS
make HTSSRC=../htslib
```

NGSNGS links the libraries HTSlib was built with. A plain `make` in htslib uses libcurl, libbz2 and liblzma, so their development files must be installed. If one of them is missing (e.g. libcurl, which NGSNGS does not need), build HTSlib with `./configure` and leave it out. From the parent directory of both repositories, run the following commands.
```
cd htslib
git submodule update --init --recursive
autoreconf -i
./configure --disable-libcurl
make
cd ../NGSNGS
make HTSSRC=../htslib
```

</details>

<details>
<summary>Build individual tools and run the tests</summary>

`make` builds the following tools.
* `ngsngs`, the simulator
* `amplicon` for [amplicon simulation](docs/amplicon.md)
* the helper tools in `misc/` (e.g. `misc/QualConvert` to convert quality profiles)

To build only one of them, use `make ngsngs`, `make amplicon` or `make misc` (with `HTSSRC=../htslib` when using a local HTSlib). `make clean` removes everything that was built.

After building, run `make test` with `samtools` and `md5sum` installed.
The scripts in `test/` write results to `test/out/`. Use `make cleantest` to
remove the results and the reference indexes created in `data/reference/`.

</details>

## Quick start

Run these examples from the repository root after building. With Bioconda,
use `ngsngs` instead of `./ngsngs` and supply your own reference FASTA.

**Try the bundled reference.** Generate 1,000 single-end reads of 100 bases
each with a fixed quality score of 30. The output is `example.fq`.

```bash
./ngsngs -i data/reference/hg19_mt_sub.fa.gz -r 1000 -l 100 -seq SE -f fq -qs 30 -o example
```

**Use your own reference.** Replace `reference.fa` with your FASTA file.

```bash
# Generate 1,000 pairs of 150-base reads from 350-base fragments
./ngsngs -i reference.fa -r 1000 -l 350 -cl 150 -seq PE -f fq -qs 30 -o pairs

# Target 10× mean depth and save alignments in depth.bam
./ngsngs -i reference.fa -c 10 -l 100 -seq SE -f bam -qs 30 -o depth

# Generate whole fragments in FASTA with a fixed seed
./ngsngs -i reference.fa -r 1000 -l 100 -seq SE -f fa -s 5 -t 1 -o fragments
```

The paired-end example writes `pairs_R1.fq` and `pairs_R2.fq`.
Use a different output prefix for each run to keep earlier results.

**Simulate ancient DNA.** Add `-m` to model postmortem deamination and
replace `-l 100` with `-lf data/length/size_dist.txt.gz` to sample shorter
fragments (median 64 bases).

```bash
./ngsngs -i data/reference/hg19_mt_sub.fa.gz -r 1000 -seq SE -f fq -qs 30 \
    -lf data/length/size_dist.txt.gz -m Illumina,0.024,0.36,0.68,0.0097 -o ancient
```

Add `-meth 0.7` to methylate 70% of CpG, and `-udg full` or `-udg half` for
UDG-treated libraries, where only methylated C keep their C>T; see
[Methylation and UDG treatment](docs/simulation.md#methylation-and-udg-treatment).
These options are in development: they are only in a build from the GitHub
source, not in the conda package. Please report problems or results that look
wrong in the [issues](https://github.com/RAHenriksen/NGSNGS/issues).

## Common options

| Option | What to choose |
|---|---|
| `-i` | Input FASTA reference |
| `-r` or `-c` | Number of reads (pairs for PE) or target mean depth |
| `-l` | Fragment length in bases |
| `-cl` | Maximum read length in cycles for FASTQ or alignment output |
| `-seq` | `SE` for single-end or `PE` for paired-end |
| `-f` | Output format, e.g. `fa`, `fq.gz` or `bam` |
| `-qs` | Fixed quality score for FASTQ or alignment output |
| `-o` | Output filename prefix |

Run `./ngsngs -h` or `./amplicon -h` for the full list of options.

## Documentation

| I want to… | Guide |
|---|---|
| Try more simulations | [Examples](docs/examples.md) |
| Look up a command-line option | [NGSNGS options](docs/options.md) |
| Understand coverage, coordinates and read names | [How simulation works](docs/simulation.md) |
| Prepare input files or find sample data | [Input formats](docs/input-formats.md) |
| Modify existing reads | [Amplicon simulation](docs/amplicon.md) |
| Repeat a run with the same seed | [Reproducibility](docs/reproducibility.md) |
| See what has changed | [Changes since publication](CHANGELOG.md) |

## Citation

Rasmus Amund Henriksen, Lei Zhao and Thorfinn Sand Korneliussen.
[NGSNGS: Next generation simulator for next generation sequencing data](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btad041/6994180).
*Bioinformatics*, application note, 20 January 2023.
[doi:10.1093/bioinformatics/btad041](https://doi.org/10.1093/bioinformatics/btad041)

<details>
<summary>BibTeX</summary>

~~~~bibtex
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

</details>

Feedback, bug reports and feature requests are welcome.
Contact [tskorneliussen@sund.ku.dk](mailto:tskorneliussen@sund.ku.dk).
