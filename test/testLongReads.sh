#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1
# Long fragments (issue #27): the sequence buffers grow with the fragment, so there is no upper
# limit on the length; every read must have the length of its fragment, also with deamination,
# indels and fastq output. Lengths around the old buffer size of 10000 used to give reads that
# were too long (10000) or a crash (above), and deamination stopped at 1024.

PRG=${PRG:-../../ngsngs}
REF=../../data/reference/mycobacterium_leprae.fa.gz
LF=../../data/length/size_dist.txt.gz
OUT=LongTest

echo "--------------------------------------------------------------------------------------------------------------"
echo "------------------------------ Testing long fragments, no upper limit on the length --------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

fails=0
fail(){ echo "FAILED  $1"; fails=$((fails+1)); }

run(){
    # run <description> <ngsngs arguments...>; returns 1 (and counts a failure) if ngsngs fails
    name=$1; shift
    rm -f ${OUT}*
    ${PRG} "$@" -s ${SEED:-1} -t 1 -o ${OUT} > /dev/null 2> ${OUT}.log.txt
    e=$?
    if [ $e -ne 0 ]; then fail "$name: exit $e"; return 1; fi
}

# every read (fasta: all lines that are not names) has the fragment length in its name, _length:<n>_
reads_have_fragment_length(){
    # <description> <file>...
    name=$1; shift
    awk -v name="$name" '
        /^>/ { split($0,a,"_length:"); split(a[2],b,"_"); want=b[1]; next }
        { n++; if(length($0)!=want) bad++ }
        END{ if(n==0 || bad>0){ printf "FAILED  %s: %d of %d reads do not have the length of their fragment\n",name,bad,n; exit 1 }
             printf "OK      %s: %d reads\n",name,n }' "$@" || fails=$((fails+1))
}

# fixed lengths around and far above the old buffer size of 10000
for L in 9999 10000 10001 20000 100000; do
    run "-l $L SE" -i ${REF} -r 5 -l $L -seq SE -f fa && reads_have_fragment_length "-l $L SE" ${OUT}.fa
done
run "-l 20000 PE" -i ${REF} -r 5 -l 20000 -seq PE -f fa && reads_have_fragment_length "-l 20000 PE" ${OUT}_R1.fa ${OUT}_R2.fa

# a length distribution with a long tail: the buffers grow while reads are simulated
run "-ld LogNorm,8.5,0.6" -i ${REF} -r 200 -ld LogNorm,8.5,0.6 -seq SE -f fa && {
    reads_have_fragment_length "-ld LogNorm,8.5,0.6" ${OUT}.fa
    max=$(awk '!/^>/{if(length($0)>m)m=length($0)}END{print m+0}' ${OUT}.fa)
    if [ "$max" -le 10000 ]; then fail "-ld LogNorm,8.5,0.6: longest read $max, the test needs one above 10000"; fi
}

# deamination, which stopped at fragments of 1024
for M in Illumina Roche454; do
    for L in 2000 20000; do
        run "-m $M -l $L" -i ${REF} -r 20 -l $L -seq SE -m $M,0.024,0.36,0.68,0.0097 -f fa \
            && reads_have_fragment_length "-m $M -l $L" ${OUT}.fa
    done
done

# fastq: the quality string has the length of the read
run "-l 20000 fq" -i ${REF} -r 5 -l 20000 -seq SE -qs 30 -f fq && {
    awk 'NR%4==2{s=length($0)} NR%4==0{n++; if(length($0)!=s || s!=20000) bad++}
         END{ if(n==0 || bad>0){ printf "FAILED  -l 20000 fq: %d of %d reads with a wrong length of sequence or quality\n",bad,n; exit 1 }
              printf "OK      -l 20000 fq: %d reads\n",n }' ${OUT}.fq || fails=$((fails+1))
}

# indels: the read is the fragment after the indels (last column of -DumpIndel), and the fragment
# before them has the drawn length (second last column); insertions grow the fragment buffer, and a
# fragment shortened by deletions must not leave bases behind for the next fragment. fastq with a
# cycle length (-cl) above every fragment, as with indels a read is cut to the cycle length. The
# -DumpIndel line must be complete however many indels a long fragment gets.
indel_lengths(){
    # <description> <fastq> <dump>
    # also: every dump line is complete (7 columns), and its listed indels add up to the length change
    paste <(awk 'NR%4==2' $2) <(awk -F'\t' '{split($1,a,"_length:"); split(a[2],b,"_")
        ins=0; del=0
        n=split($3,o,"],"); for(k=1;k<n;k++){split(o[k],x,":"); ins+=x[2]}
        n=split($5,o,"],"); for(k=1;k<n;k++){split(o[k],x,":"); del+=x[2]}
        print b[1]"\t"$(NF-1)"\t"$NF"\t"NF"\t"($6+ins-del)}' $3) |
    awk -v name="$1" '{ n++; if(length($1)!=$4 || $2!=$3 || $5!=7 || $6!=$4) bad++ }
        END{ if(n==0 || bad>0){ printf "FAILED  %s: %d of %d fragments with a wrong length or an incomplete -DumpIndel line\n",name,bad,n; exit 1 }
             printf "OK      %s: %d fragments\n",name,n }' || fails=$((fails+1))
}
run "insertions -l 20000" -i ${REF} -r 20 -l 20000 -seq SE -indel 0.05,0.0,0.9,0.0 -qs 30 -cl 30000 -DumpIndel ${OUT}_dump -f fq \
    && indel_lengths "insertions -l 20000" ${OUT}.fq ${OUT}_dump.txt
run "insertions and deletions -l 100000" -i ${REF} -r 5 -l 100000 -seq SE -indel 0.05,0.05,0.9,0.9 -qs 30 -cl 200000 -DumpIndel ${OUT}_dump -f fq \
    && indel_lengths "insertions and deletions -l 100000" ${OUT}.fq ${OUT}_dump.txt
# deletions that run past the end of a fragment: several seeds, as a single seed may not have one
for SEED in 1 2 3 4 5 6 7 8 9 10; do
    run "deletions -lf -s ${SEED}" -i ${REF} -r 1000 -lf ${LF} -seq SE -indel 0.0,0.05,0.0,0.9 -qs 30 -cl 30000 -DumpIndel ${OUT}_dump -f fq \
        && indel_lengths "deletions -lf -s ${SEED}" ${OUT}.fq ${OUT}_dump.txt
done
unset SEED

if [ $fails -gt 0 ]; then
    echo "$fails long fragment check(s) failed"
    exit 1
fi
echo "All long fragment checks passed"
