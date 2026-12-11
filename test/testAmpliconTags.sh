#!/bin/bash
# amplicon with sam/bam input and output keeps the tags of the input records (they used to be lost):
#  - every tag is kept, except NM and MD of the reads amplicon changes, and MC with -indel
#  - the NM and MD it keeps still agree with the reference

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

PRG=${PRG:-../../ngsngs}
AMP=${AMP:-../../amplicon}
IN=../../data/reference/mycobacterium_leprae.fa.gz
REF=TagsRef.fa

fail(){ echo "FAILED  $1"; exit 1; }

echo "--------------------------------------------------------------------------------------------------------------"
echo "------------------------------------ Testing the tags of amplicon bam output ---------------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

gzip -dc ${IN} > ${REF} && samtools faidx ${REF} || fail "could not make ${REF}"

# read pairs with the tags MQ, MC and ms (fixmate), NM and MD (calmd) and RG
${PRG} -i ${IN} -r 200 -l 120 -cl 100 -seq PE -qs 40 -ne -s 3 -t 1 -f bam -o TagsIn > /dev/null 2>&1 || fail "ngsngs"
samtools sort -n TagsIn.bam 2>/dev/null | samtools fixmate -m - - 2>/dev/null | samtools sort - 2>/dev/null \
    | samtools calmd -b - ${REF} 2>/dev/null | samtools addreplacerg -r 'ID:grp1\tSM:s1' -o TagsTagged.bam - 2>/dev/null \
    || fail "could not make the input with tags"

# check_tags <name> <amplicon options>: the tags of every output record
check_tags(){
    name=$1; shift
    ${AMP} -a TagsTagged.bam -f bam -s 1 -t 1 "$@" -o TagsOut > /dev/null 2>&1 || fail "amplicon $name"
    samtools view TagsOut.bam | awk -F '\t' -v name="$name" -v indel="$(echo "$@" | grep -c indel)" '
    {
        changed = ($1 !~ /_mod0000$/)
        delete has
        for (i = 12; i <= NF; i++) has[substr($i, 1, 2)] = 1
        n++
        wrong = !has["RG"] || !has["MQ"] || !has["ms"]
        wrong = wrong || has["MC"] == indel                          # MC goes with -indel only
        wrong = wrong || has["NM"] == changed || has["MD"] == changed  # NM and MD go with the changed reads
        bad += wrong
        nchanged += changed
    }
    END {
        if (n != 400 || bad) { printf "FAILED  amplicon %s: %d of %d records with the wrong tags\n", name, bad, n; exit 1 }
        printf "OK      amplicon %s: the tags of all %d records (%d changed)\n", name, n, nchanged
    }' || exit 1
    # the NM and MD it keeps agree with the reference
    samtools sort TagsOut.bam -o TagsOutSorted.bam 2>/dev/null
    d=$(samtools calmd TagsOutSorted.bam ${REF} 2>&1 >/dev/null | grep -c "different")
    [ "$d" -eq 0 ] || fail "amplicon $name: $d records whose NM or MD do not agree with the reference"
}

check_tags "without changes"
check_tags "-m Illumina" -m Illumina,0.024,0.36,0.68,0.0097
check_tags "-indel" -indel 0.01,0.01,0.1,0.1
