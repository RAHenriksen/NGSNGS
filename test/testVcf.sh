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

# Only literal ALT sequences can be copied into a chromosome. A skipped
# breakend must not suppress a supported ALT in the same record.
tailseq=$(printf 'ACGT%.0s' {1..10})
printf '>x\naCgT%s\n' "$tailseq" > VcfCheck.fa
printf '##fileformat=VCFv4.2\n##contig=<ID=x,length=44>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n' > VcfCheck.header
check_args=(-i VcfCheck.fa -vcf VcfCheck.vcf -id 0)
{
    cat VcfCheck.header
    printf 'x\t1\t.\tA\tA]x:40],att\t.\t.\t.\tGT\t1|2\n'
    printf 'x\t2\t.\tC\t[x:40[C\t.\t.\t.\tGT\t1|0\n'
    printf 'x\t3\t.\tG\tG.\t.\t.\t.\tGT\t1|0\n'
} > VcfCheck.vcf
if run VcfBreakend "${check_args[@]}" ${SIM} -DumpVCF VcfBreakendDump -o VcfBreakend; then
    printf '>x_s_allele_0\nACGT%s\n>x_s_allele_1\nATTCGT%s\n' "$tailseq" "$tailseq" > VcfBreakendExpected.fa
    if [ "$(records VcfBreakendDump.fa)" = "$(records VcfBreakendExpected.fa)" ] &&
       [ "$(grep -c 'Unsupported allele' VcfBreakend.log)" = 3 ]; then
        ok "VCF breakends skipped with warnings, valid ALT retained"
    else fail "VCF breakends or valid ALT (see VcfBreakend.log and VcfBreakendDump.fa)"; fi
fi

# REF uses original coordinates even after an insertion. Check all bases,
# ignoring case, including a deletion whose anchor alone matches.
for ref in CGT CAA T; do
    {
        cat VcfCheck.header
        printf 'x\t1\t.\tA\tATT\t.\t.\t.\tGT\t0|1\n'
        printf 'x\t2\t.\t%s\tC\t.\t.\t.\tGT\t0|1\n' "$ref"
    } > VcfCheck.vcf
    name=VcfRefCheck_$ref
    if [ "$ref" = CGT ]; then
        if run "$name" "${check_args[@]}" ${SIM} -DumpVCF "${name}Dump" -o "$name"; then
            printf '>x_s_allele_0\nACGT%s\n>x_s_allele_1\nATTC%s\n' "$tailseq" "$tailseq" > VcfCheckExpected.fa
            if [ "$(records ${name}Dump.fa)" = "$(records VcfCheckExpected.fa)" ]; then
                ok "VCF REF matches mixed case after insertion"
            else fail "VCF REF after insertion"; fi
        fi
    else
        ${PRG} "${check_args[@]}" ${SIM} -o "$name" > "$name.log" 2>&1
        e=$?
        if [ "$e" = 1 ] && grep -Fq "VCF REF mismatch at x:2" "$name.log"; then
            ok "VCF REF mismatch rejected ($ref)"
        else fail "VCF REF mismatch ($ref), exit $e (see $name.log)"; fi
    fi
done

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

# -bed and -bed-complement: the variants are added (issue #50: with -bed they were skipped), and
# the reads are the regions of every allele. The second MT region starts inside the 9 nt deletion
# at 300; MT_2 has variants outside its region only.
printf 'MT\t35\t80\nMT\t303\t360\nMT_2\t100\t200\n' > VcfBed.bed
# in_bed <name> <bed> <reads.fa>: the reads of a sample without variants are in the bed regions
in_bed(){
    local res
    res=$(awk 'FNR == 1 { f++ }
               f == 1 { n++; c[n] = $1; b[n] = $2; e[n] = $3; next }
               /^>/ { if (!match($0, /_S[01]_.*:[0-9]+-[0-9]+_length:/)) { bad++; next }
                      r = substr($0, RSTART + 4, RLENGTH - 12); m = match(r, /:[0-9]+-[0-9]+$/)
                      chr = substr(r, 1, m - 1); sub(/_s3_ref_allele_[0-9]+$/, "", chr); split(substr(r, m + 1), se, "-")
                      ok = 0; for (i = 1; i <= n; i++) if (chr == c[i] && se[1] > b[i] && se[2] <= e[i]) ok = 1
                      nr++; if (!ok) { bad++; print "outside the bed regions: " $0 } }
               END { printf "%d reads, %d outside the bed regions\n", nr, bad; exit (bad > 0 || nr == 0) }' $2 $3 2>&1)
    if [ $? -eq 0 ]; then ok "$1: $(echo "$res" | tail -1)"
    else fail "$1: $(echo "$res" | tail -1)"; echo "$res" | head -5; fi
}
id=0
for name in ${SAMPLES}; do
    if run VcfBed_${id} -i ${REF} ${SIM} -vcf ${VCF} -id ${id} -bed VcfBed.bed -DumpVCF VcfBedDump_${id} -o VcfBed_${id}; then
        if grep -q "Chromosome MT from the VCF is not" VcfBed_${id}.log; then fail "-bed -id ${id} (${name}): the variants of MT are skipped"
        else ok "-bed -id ${id} (${name}): the variants of MT are added"; fi
        same_alleles "-bed -id ${id} (${name})" VcfBedDump_${id}.fa VcfExpected_${id}.fa
        reads_ok "-bed -id ${id} (${name}) reads" VcfBedDump_${id}.fa VcfBed_${id}.fa
        if [ ${name} == s3_ref ]; then in_bed "-bed -id ${id} (${name}) reads" VcfBed.bed VcfBed_${id}.fa; fi
    fi
    id=$((id+1))
done
if run VcfBedCompl -i ${REF} ${SIM} -vcf ${VCF} -id 0 -bed-complement VcfBed.bed -DumpVCF VcfBedComplDump -o VcfBedCompl; then
    reads_ok "-bed-complement -id 0 reads" VcfBedComplDump.fa VcfBedCompl.fa
fi
# sam: every read is on its own allele (RNAME), at the position of its name, and is that allele there
# (-DumpVCF). The reads of allele 1 used to get the RNAME of allele 0, at the coordinates of allele 1
printf 'MT\t35\t80\nMT\t303\t360\nMT_2\t100\t200\n' > VcfSamBed.bed
for m in "" "-bed VcfSamBed.bed" "-flanking 20"; do
    rm -f VcfSam.sam VcfSamDump.fa*
    ${PRG} -i ${REF} -r 1000 -t 1 -s 1 -l 30 -seq PE -ne -qs 30 -f sam -vcf ${VCF} -id 0 ${m} -DumpVCF VcfSamDump -o VcfSam > VcfSam.log 2>&1
    res=$(gzip -dcf VcfSamDump.fa* | awk -F '\t' '
        FNR == NR { if (/^>/) { name = substr($1, 2); sub(/[ \t].*/, "", name) } else seq[name] = seq[name] $0; next }
        /^@/ { next }
        {
            nr++
            # T0_RID0_S0_<allele>:<start>-<end>_length:...
            id = $1; sub(/^T[0-9]+_RID[0-9]+_S[01]_/, "", id); sub(/_length:.*/, "", id)
            c = id; sub(/:[0-9]+-[0-9]+$/, "", c); st = id; sub(/^.*:/, "", st); sub(/-.*/, "", st)
            rname = $3; off = 0
            if (rname ~ /:[0-9]+-[0-9]+$/) { off = rname; sub(/^.*:/, "", off); sub(/-.*/, "", off); off -= 1; sub(/:[0-9]+-[0-9]+$/, "", rname) }
            if (rname != c || off + $4 < st || substr(seq[c], off + $4, length($10)) != $10) { bad++; if (bad <= 3) print "wrong: " $1 " " $3 " " $4 }
        }
        END { printf "%d records, %d not on their allele\n", nr, bad; exit (bad > 0 || nr != 2000) }' - VcfSam.sam 2>&1)
    if [ $? -eq 0 ]; then ok "-vcf sam ${m:-whole genome}: $(echo "$res" | tail -1)"
    else fail "-vcf sam ${m:-whole genome}: $(echo "$res" | tail -1)"; echo "$res" | head -3; fi
done

# -bed-complement with a BED entry past the end of MT_2 (420 bp): the piece before it ends at the end
# of the chromosome. It used to end at the BED start, so LN was longer than the sequence (and with -vcf
# reads were cut short at its end)
printf 'MT_2\t450\t500\n' > VcfBedPast.bed
for v in "" "-vcf ${VCF} -id 0"; do
    rm -f VcfBedPast.sam
    ${PRG} -i ${REF} -r 300 -t 1 -s 1 -l 30 -seq SE -ne -qs 30 -f sam ${v} -bed-complement VcfBedPast.bed -o VcfBedPast > VcfBedPast.log 2>&1
    res=$(awk -F '\t' '
        /^@SQ/ { sub(/^SN:/, "", $2); sub(/^LN:/, "", $3); n = split($2, a, ":"); split(a[n], se, "-")
                 if ($3 != se[2] - se[1] + 1 || ($2 ~ /^MT_2/ && se[2] > 420)) { bad++; print "wrong @SQ: " $2 " LN:" $3 } ; next }
        /^@/ { next }
        { nr++; if ($6 != "30M") { bad++; print "cut short: " $1 " " $6 } }
        END { printf "%d reads, %d wrong\n", nr, bad; exit (bad > 0 || nr != 300) }' VcfBedPast.sam 2>&1)
    if [ $? -eq 0 ]; then ok "-bed-complement past the end ${v:+with -vcf}: $(echo "$res" | tail -1)"
    else fail "-bed-complement past the end ${v:+with -vcf}: $(echo "$res" | tail -1)"; echo "$res" | head -5; fi
done

# a region that the variants delete on every allele leaves nothing to simulate from
printf 'MT\t301\t305\n' > VcfBedDeleted.bed
${PRG} -i ${REF} ${SIM} -vcf ${VCF} -id 2 -bed VcfBedDeleted.bed -o VcfBedDeleted > VcfBedDeleted.log 2>&1
e=$?
if [ $e -ne 0 ] && [ $e -lt 128 ] && grep -q "nothing left to simulate from" VcfBedDeleted.log; then ok "-bed region deleted on every allele: rejected"
else fail "-bed region deleted on every allele: exit $e, expected an error"; fi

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
