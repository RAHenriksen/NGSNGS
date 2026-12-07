#!/bin/bash

# Checks -vcf against an independent computation instead of md5 sums:
#  - the alleles in the -DumpVCF file must equal what vcf_expected.awk computes from the reference and the VCF
#  - every read must be the part of its allele that its name says (check_reads.awk), with and without -flanking
# data/variants/mt_test.vcf.gz has one case per line (see its ID column) for four samples.
# All checks run, also after a failure; the exit status is 1 if any failed.

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

PRG=${PRG:-../../ngsngs}
REF=../../data/reference/hg19_mt_sub.fa.gz
VCF=../../data/variants/mt_test.vcf.gz
EXPECTED=../vcf_expected.awk
CHECKREADS=../check_reads.awk
SAMPLES="s0_phased s1_unphased s2_missing s3_ref"
SIM="-r 300 -t 1 -s 1 -l 30 -seq SE -ne -f fa"

echo "--------------------------------------------------------------------------------------------------------------"
echo "------------------------------------- Testing -vcf against vcf_expected.awk ------------------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

# the awk scripts read plain text
gzip -dc ${REF} > VcfRef.fa
gzip -dc ${VCF} > VcfTest.vcf

fails=0
ok(){ echo "OK      $1"; }
fail(){ echo "FAILED  $1"; fails=$((fails+1)); }

# one record per line, sorted, upper case, so files with different line breaks and order compare equal
records(){ awk '/^>/{if (s != "") print s; print; s = ""; next} {s = s toupper($0)} END{if (s != "") print s}' "$1" | paste - - | sort; }

# run <name> <ngsngs arguments...>: run ngsngs, fail if it does not exit 0
run(){
    local log=$1; shift
    ${PRG} "$@" > ${log}.log 2>&1
    local e=$?
    if [ $e -ne 0 ]; then fail "${log}: ngsngs exit $e (see test/out/${log}.log)"; return 1; fi
}

# same_alleles <name> <dump.fa> <expected.fa>
same_alleles(){
    if [ "$(records $2)" == "$(records $3)" ]; then ok "$1: alleles as vcf_expected.awk"
    else fail "$1: alleles differ from vcf_expected.awk (compare $2 and $3 in test/out)"; fi
}

# reads_ok <name> <dump.fa> <reads.fa>
reads_ok(){
    local res
    res=$(awk -f ${CHECKREADS} $2 $3 2>&1)
    if [ $? -eq 0 ]; then ok "$1: $(echo "$res" | tail -1)"
    else fail "$1: $(echo "$res" | tail -1)"; echo "$res" | head -5; fi
}

id=0
for name in ${SAMPLES}; do
    awk -v sample=${id} -f ${EXPECTED} VcfRef.fa VcfTest.vcf > VcfExpected_${id}.fa

    # the whole genome
    if run VcfWhole_${id} -i ${REF} ${SIM} -vcf ${VCF} -id ${id} -DumpVCF VcfDump_${id} -o VcfWhole_${id}; then
        same_alleles "-id ${id} (${name})" VcfDump_${id}.fa VcfExpected_${id}.fa
        reads_ok "-id ${id} (${name}) reads" VcfDump_${id}.fa VcfWhole_${id}.fa
    fi

    # the sample by name gives the same alleles
    if run VcfName_${id} -i ${REF} ${SIM} -vcf ${VCF} -name ${name} -DumpVCF VcfDumpName_${id} -o VcfName_${id}; then
        same_alleles "-name ${name}" VcfDumpName_${id}.fa VcfExpected_${id}.fa
    fi

    # only the regions around the variants; s3_ref has none, which is an error
    if [ ${name} == s3_ref ]; then
        ${PRG} -i ${REF} ${SIM} -vcf ${VCF} -id ${id} -flanking 20 -o VcfFlank_${id} > VcfFlank_${id}.log 2>&1
        e=$?
        if [ $e -ne 0 ] && [ $e -lt 128 ]; then ok "-id ${id} (${name}) -flanking 20: rejected, no variants"
        else fail "-id ${id} (${name}) -flanking 20: exit $e, expected an error"; fi
    else
        # reads are at least 30 nt, so the smallest flank is 15 (a SNP region is then 31 nt)
        for fl in 15 20 1000; do
            if run VcfFlank_${id}_${fl} -i ${REF} ${SIM} -vcf ${VCF} -id ${id} -flanking ${fl} -DumpVCF VcfFlankDump_${id}_${fl} -o VcfFlank_${id}_${fl}; then
                reads_ok "-id ${id} (${name}) -flanking ${fl} reads" VcfFlankDump_${id}_${fl}.fa VcfFlank_${id}_${fl}.fa
            fi
        done
    fi
    id=$((id+1))
done

# -chr MT: MT_2 (and chrX) are skipped; MT as without -chr
if run VcfChr -i ${REF} ${SIM} -chr MT -vcf ${VCF} -id 0 -DumpVCF VcfChrDump -o VcfChr; then
    grep -A1 '^>MT_s0_phased_allele_' VcfExpected_0.fa | grep -v -- '^--$' > VcfChrExpected.fa
    same_alleles "-chr MT" VcfChrDump.fa VcfChrExpected.fa
    reads_ok "-chr MT reads" VcfChrDump.fa VcfChr.fa
fi

echo ""
if [ ${fails} -ne 0 ]; then
    echo "${fails} vcf checks failed"
    exit 1
fi
echo "All vcf checks passed"
