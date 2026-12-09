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
expect_reads "-c with -bed-complement"      124   -i ${MT} -c 10 -l 50 -seq SE -bed-complement CovRegions.bed
expect_reads "-c with the whole reference"  184   -i ${MT} -c 10 -l 50 -seq SE
# -vcf counts each reference nucleotide once, not once per allele
expect_reads "-c with -vcf"                 100   -i ${MT} -c 10 -l 50 -seq SE -chr MT -vcf ${VCF} -id 0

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

rm -f ${OUT}.* ${OUT}_* CovRegions*.bed

if [ $fails -ne 0 ]; then
    echo "$fails coverage test(s) failed"
    exit 1
fi
