#!/bin/bash
set -euo pipefail

# Test sequence and coordinates independently of the circular SAM encoding.
cd "$(dirname "$0")"
PRG=${PRG:-../ngsngs}
out=out/circular_sampling
mkdir -p "$out"

fragment_length=40
reads=10000
reference=CTCCGTACATCCTCTAACCCGATGGTCCCTTGGACTTACCCTAATACCCGCTGCGATCGAAAATCTATCTGTCGATCGCACCGTTCCAAGTATGTAAGCG
printf '>synthetic\n%s\n' "$reference" > "$out/reference.fa"

"$PRG" -i "$out/reference.fa" -r "$reads" -l "$fragment_length" \
    -seq SE -s 5 -t 1 -f fa --circular -o "$out/reads" \
    > "$out/ngsngs.log" 2>&1

awk -v ref="$reference" -v len="$fragment_length" -v reads="$reads" '
function abs(x) { return x < 0 ? -x : x }
function revcomp(seq,    i, base, result) {
    for (i = length(seq); i > 0; i--) {
        base = index("ACGT", substr(seq, i, 1))
        result = result substr("TGCA", base, 1)
    }
    return result
}
BEGIN {
    n = length(ref)
    p = 1 / n
    expected_count = reads * p
    tolerance = 6 * sqrt(reads * p * (1 - p)) + 1
}
{
    header = $0
    if (header !~ /^>.*_S[01]_synthetic:[0-9]+-[0-9]+_length:/ || getline <= 0) {
        print "FAILED: malformed FASTA record: " header
        malformed = 1
        exit 1
    }
    reverse = header ~ /_S1_synthetic:/
    sub(/^.*_synthetic:/, "", header)
    split(header, coordinates, /[-_]/)
    start = coordinates[1] + 0
    end = coordinates[2] + 0
    # across the end, the end is a position from the start of the chromosome (start + len - 1 - n)
    if (start < 1 || start > n || end != (start + len - 2) % n + 1) {
        printf "FAILED: invalid circular interval %d-%d\n", start, end
        malformed = 1
        exit 1
    }

    expected = substr(ref ref, start, len)
    if (reverse) expected = revcomp(expected)
    if ($0 != expected) {
        printf "FAILED: sequence mismatch at circular interval %d-%d (reverse=%d)\n", start, end, reverse
        malformed = 1
        exit 1
    }
    records++
    starts[start]++
    if (end < start) wrapped[reverse]++
}
END {
    if (malformed) exit 1
    for (i = 1; i <= n; i++)
        if (starts[i] == 0 || abs(starts[i] - expected_count) > tolerance) bad_starts++
    if (records != reads || bad_starts || !wrapped[0] || !wrapped[1]) {
        printf "FAILED: %d / %d reads, %d start positions outside tolerance, %d forward / %d reverse wrapping reads\n",
            records, reads, bad_starts, wrapped[0], wrapped[1]
        exit 1
    }
    printf "OK: all %d circular starts within tolerance; %d forward and %d reverse reads wrap correctly\n",
        n, wrapped[0], wrapped[1]
}' "$out/reads.fa"

# -circ with -bed: a region is a piece of the chromosome, so no read runs past its end (the end of a
# region used to be joined to its own start, which made reads that are not in the genome)
printf 'synthetic\t30\t70\n' > "$out/region.bed"
"$PRG" -i "$out/reference.fa" -r 2000 -l 20 -seq SE -s 5 -t 1 -f fa --circular -bed "$out/region.bed" \
    -o "$out/region_reads" > "$out/ngsngs_region.log" 2>&1
awk -v ref="$reference" '
function rc(s,  i, r, c) { r = ""; for (i = length(s); i > 0; i--) { c = substr(s, i, 1); r = r (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : "A") } return r }
/^>/ { match($0, /_S[01]_/); strand = substr($0, RSTART + 2, 1); match($0, /:[0-9]+-[0-9]+_/); split(substr($0, RSTART + 1, RLENGTH - 2), p, "-"); next }
{
    n++
    s = strand == "1" ? rc($0) : $0
    if (p[1] < 31 || p[2] > 70 || s != substr(ref, p[1], p[2] - p[1] + 1)) bad++
}
END {
    if (n != 2000 || bad) { printf "FAILED: -circ with -bed: %d of %d reads outside the region or not in the reference\n", bad, n; exit 1 }
    printf "OK: -circ with -bed: all %d reads inside the region and in the reference\n", n
}' "$out/region_reads.fa"

# sam/bam/cram: -circ marks the chromosomes TP:circular (SAM 1.6), as the reads across the end have
# POS plus their length past LN; without -circ, and for the linear regions of -bed, there is no TP
"$PRG" -i "$out/reference.fa" -r 10 -l 40 -seq SE -s 5 -t 1 -qs 30 -f sam --circular -o "$out/circ_header" > /dev/null 2>&1
"$PRG" -i "$out/reference.fa" -r 10 -l 40 -seq SE -s 5 -t 1 -qs 30 -f sam -o "$out/linear_header" > /dev/null 2>&1
"$PRG" -i "$out/reference.fa" -r 10 -l 20 -seq SE -s 5 -t 1 -qs 30 -f sam --circular -bed "$out/region.bed" -o "$out/region_header" > /dev/null 2>&1
if grep -q $'^@SQ\tSN:synthetic\tLN:100\tTP:circular$' "$out/circ_header.sam" \
   && ! grep -q 'TP:' "$out/linear_header.sam" && ! grep -q 'TP:' "$out/region_header.sam"; then
    echo "OK: TP:circular in the @SQ lines of -circ only"
else
    echo "FAILED: TP:circular in the @SQ lines:"; grep -H '^@SQ' "$out"/*_header.sam; exit 1
fi

# sam: POS and PNEXT are from 1 to LN, also of the reads after the end; a read across the end keeps its
# POS and runs past LN, and every read is the reference from its POS on (around the end). Reads that
# started past the end used to have POS and PNEXT above LN
"$PRG" -i "$out/reference.fa" -r 2000 -l 40 -cl 25 -seq PE -s 1 -t 1 -qs 35 -ne -f sam --circular -o "$out/circ_pos" > /dev/null 2>&1
awk -F '\t' -v ref="$reference$reference" '
/^@/ { next }
{
    n++
    if ($4 < 1 || $4 > 100 || $8 < 1 || $8 > 100 || ($9 != 40 && $9 != -40) || substr(ref, $4, length($10)) != $10) bad++
    if ($4 + length($10) - 1 > 100) across++
}
END {
    if (n != 4000 || bad || !across) { printf "FAILED: -circ sam: %d of %d records with POS, PNEXT or TLEN wrong or not in the reference (%d across the end)\n", bad, n, across; exit 1 }
    printf "OK: -circ sam: POS and PNEXT within 1..LN, %d of %d reads across the end\n", across, n
}' "$out/circ_pos.sam"

# Measure both mates relative to the original fragment start, independent of
# output order. Deletions can move POS across the origin and shorten TLEN.
AMP=${AMP:-../amplicon}
for rate in 0 0.2; do
    "$AMP" -a "$out/circ_pos.sam" -f bam -t 2 -s 5 -indel "0,$rate,0,1" \
        -o "$out/mates" > "$out/mates.log" 2>&1
    samtools view "$out/mates.bam" > "$out/mates.sam"
    awk -v rate="$rate" '
    /^@/ {next}
    NR==FNR {
        if ($9>0) origin[$1]=$4
        old[$1,$2]=$4
        next
    }
    {
        n++
        if (!($1 in origin) || $4<1 || $4>100 || $8<1 || $8>100) bad++
        if ($4 < old[$1,$2]) wrapped++
        if (!rate && ($4!=old[$1,$2] || ($9!=40 && $9!=-40))) bad++
        start=($4-origin[$1]+100)%100
        span=0; cigar=$6
        while (match(cigar,/^[0-9]+[MD]/)) {
            span+=substr(cigar,1,RLENGTH-1)
            cigar=substr(cigar,RLENGTH+1)
        }
        if (cigar!="") bad++
        if ($9>0) {
            left[$1]=start; pos[$1]=$4; mate[$1]=$8; tlen[$1]=$9
        } else {
            right[$1]=start+span; revpos[$1]=$4; revmate[$1]=$8; revlen[$1]=$9
        }
    }
    END {
        for (id in origin)
            if (tlen[id]!=right[id]-left[id] || tlen[id]!=-revlen[id] ||
                mate[id]!=revpos[id] || revmate[id]!=pos[id]) bad++
        if (n!=4000 || bad || (rate && !wrapped)) {
            printf "FAILED: circular mate fields: %d records, %d errors, %d shifted past end\n",n,bad,wrapped
            exit 1
        }
        printf "OK: circular mate fields: %d records, deletion rate %s, %d shifted past end\n",n,rate,wrapped
    }' "$out/circ_pos.sam" "$out/mates.sam"
done
