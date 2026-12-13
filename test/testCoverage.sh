#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1
# The number of reads of -c is computed from the sequence simulated from: the regions of -bed,
# the chromosomes of -chr, everything but the regions of -bed-complement and the regions of
# -flanking; and -bed warns only about chromosomes that are not in the reference.

PRG=${PRG:-../../ngsngs}
MT=../../data/reference/hg19_mt_sub.fa.gz   # MT (500 nt) and MT_2 (420 nt)
VCF=../../data/variants/mt_snp_diploid.vcf.gz
OUT=CovTest

echo "--------------------------------------------------------------------------------------------------------------"
echo "----------------------------------- Testing the number of reads of -c ----------------------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

fails=0
expect_reads(){
    # expect_reads <description> <expected reads> <ngsngs arguments...>
    name=$1; want=$2; shift 2
    rm -f ${OUT}.* ${OUT}_*
    ${PRG} "$@" -s 1 -t 1 -f fa -o ${OUT} > /dev/null 2> ${OUT}.log.txt
    e=$?
    got=$(cat ${OUT}*.fa 2> /dev/null | grep -c '>')
    if [ $e -ne 0 ]; then
        echo "FAILED  $name: exit $e"; fails=$((fails+1))
    elif [ "$got" != "$want" ]; then
        echo "FAILED  $name: $got reads, expected $want"; fails=$((fails+1))
    else
        echo "OK      $name"
    fi
}

# 10x of 50 nt reads: one read per 5 nt; paired-end: one pair per 10 nt
printf 'MT\t100\t400\n' > CovRegions.bed
printf 'MT\t100\t400\nchrNotThere\t1\t100\nchrNotThere\t200\t300\n' > CovRegions_Missing.bed

expect_reads "-c with -bed"                 60    -i ${MT} -c 10 -l 50 -seq SE -bed CovRegions.bed
expect_reads "-c with -bed, paired-end"     60    -i ${MT} -c 10 -l 50 -seq PE -bed CovRegions.bed
expect_reads "-c with -chr"                 100   -i ${MT} -c 10 -l 50 -seq SE -chr MT
printf '30\t0.5\n70\t0.999999\n' > CovLenRounded.txt
expect_reads "-lf rounded CDF endpoint"     100   -i ${MT} -c 10 -lf CovLenRounded.txt -seq SE -chr MT
expect_reads "-c with -bed-complement"      124   -i ${MT} -c 10 -l 50 -seq SE -bed-complement CovRegions.bed
expect_reads "-c with the whole reference"  184   -i ${MT} -c 10 -l 50 -seq SE
# -vcf counts each reference nucleotide once, not once per allele
expect_reads "-c with -vcf"                 100   -i ${MT} -c 10 -l 50 -seq SE -chr MT -vcf ${VCF} -id 0

# the depth of -c follows -ll and what a read is: fragments under -ll (30) are raised to it with -l
# and -lf and drawn again with -ld, -lf draws only its lengths, and with -qs and no -cl a read is the
# whole fragment. These were 15x, 13.4x and 8.3x for 10x. The fragments are short next to MT: on a
# short reference long fragments fit less often, which lowers the depth.
printf '30\t0.5\n90\t1.0\n' > CovLen_30_90.txt
expect_depth(){
    # At 10x the 30/50 nt mixture gives just 125 draws (2.24% relative
    # standard deviation). Use 1000x to keep sampling noise below the 2% tolerance.
    name=$1; shift
    rm -f ${OUT}.* ${OUT}_*
    ${PRG} -i ${MT} -chr MT -c 1000 "$@" -s 1 -t 1 -o ${OUT} > /dev/null 2> ${OUT}.log.txt
    e=$?
    depth=$(cat ${OUT}*.f* 2> /dev/null | awk '/^[>@]/{getline; n+=length($0)} END{printf "%.2f", n/500}')
    if [ $e -ne 0 ] || ! awk -v d=$depth 'BEGIN{exit !(d > 980 && d < 1020)}'; then
        echo "FAILED  $name: depth $depth, exit $e"; fails=$((fails+1))
    else
        echo "OK      $name: depth $depth"
    fi
}
expect_depth "-c with -l below -ll"           -l 20 -seq SE -qs 30 -f fq
expect_depth "-c with -ld below -ll"          -ld Uni,10,50 -seq SE -qs 30 -f fq
expect_depth "-c with -ld, fasta"             -ld LogNorm,3.7,0.3 -seq SE -f fa
expect_depth "-c with -lf and -cl"            -lf CovLen_30_90.txt -cl 50 -seq SE -qs 30 -f fq
expect_depth "-c with -lf, fasta"             -lf CovLen_30_90.txt -seq SE -f fa
expect_depth "-c with -ld and -cl, paired-end" -ld Norm,60,15 -cl 50 -seq PE -qs 30 -f fq

# a reference chromosome without regions is no reason to warn; a bed chromosome not in the reference is, once
${PRG} -i ${MT} -r 10 -l 50 -seq SE -s 1 -bed CovRegions.bed -f fa -o ${OUT} > /dev/null 2> ${OUT}.log.txt
if grep -qi "discrepancy\|not in the reference" ${OUT}.log.txt; then
    echo "FAILED  -bed warns although every bed chromosome is in the reference"; fails=$((fails+1))
else
    echo "OK      -bed without a warning"
fi
${PRG} -i ${MT} -r 10 -l 50 -seq SE -s 1 -bed CovRegions_Missing.bed -f fa -o ${OUT} > /dev/null 2> ${OUT}.log.txt
if [ "$(grep -c 'Chromosome chrNotThere from the bed file is not in the reference' ${OUT}.log.txt)" != 1 ]; then
    echo "FAILED  -bed does not warn once about chrNotThere"; fails=$((fails+1))
else
    echo "OK      -bed warns once about a chromosome not in the reference"
fi

# UCSC directives are not intervals, but their names and prefixes can be contigs.
{
    for chrom in track1 browser2 track browser; do
        printf '>%s\n' "$chrom"
        printf 'ACGT%.0s' {1..25}; echo
    done
} > CovBedNames.fa
printf 'track name=example\nbrowser position track1:1-100\n' > CovRegionsNames.bed
for chrom in track1 browser2 track browser; do
    printf '%s\t0\t100\n' "$chrom" >> CovRegionsNames.bed
done
expect_reads "BED contigs named like UCSC directives" 80 -i CovBedNames.fa -bed CovRegionsNames.bed -c 10 -l 50 -seq SE

rm -f ${OUT}.* ${OUT}_* CovRegions*.bed

if [ $fails -ne 0 ]; then
    echo "$fails coverage test(s) failed"
    exit 1
fi
