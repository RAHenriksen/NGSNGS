#!/bin/bash
set -euo pipefail

# Use full-length single-end reads so SAM depth is also fragment coverage.
cd "$(dirname "$0")"
PRG=${PRG:-../ngsngs}
out=out/linear_sampling
mkdir -p "$out"

contig_length=100
fragment_length=40
reads=10000
awk -v n="$contig_length" 'BEGIN {
    print ">synthetic"
    for (i = 0; i < n; i++) printf "%s", substr("ACGT", i % 4 + 1, 1)
    print ""
}' > "$out/reference.fa"

"$PRG" -i "$out/reference.fa" -r "$reads" -l "$fragment_length" \
    -seq SE -qs 40 -ne -s 5 -t 1 -f sam -o "$out/reads" \
    > "$out/ngsngs.log" 2>&1

awk -F '\t' -v n="$contig_length" -v len="$fragment_length" -v reads="$reads" \
    -v starts_file="$out/starts.txt" -v depth_file="$out/coverage.txt" '
function abs(x) { return x < 0 ? -x : x }
function min(a, b) { return a < b ? a : b }
function max(a, b) { return a > b ? a : b }
function tolerance(p) { return 6 * sqrt(reads * p * (1 - p)) + 1 }
BEGIN { last = n - len + 1 }
/^@/ { next }
{
    start = $4 + 0
    records++
    if ($3 != "synthetic" || start < 1 || start > last || $6 != (len "M")) {
        invalid++
        next
    }
    starts[start]++
    for (base = start; base < start + len; base++) depth[base]++
}
END {
    if (records != reads || invalid) {
        printf "FAILED: expected %d valid records, got %d records (%d invalid)\n", reads, records, invalid
        exit 1
    }

    p = 1 / last
    print "position\tobserved_starts\texpected_starts" > starts_file
    for (i = 1; i <= last; i++) {
        printf "%d\t%d\t%.2f\n", i, starts[i], reads * p > starts_file
        if (starts[i] == 0 || abs(starts[i] - reads * p) > tolerance(p)) bad_starts++
    }
    printf "Last valid start (%d): %d observed, %.1f expected\n", last, starts[last], reads * p

    print "position\tobserved_depth\texpected_depth" > depth_file
    for (i = 1; i <= n; i++) {
        # Count start positions in [i-len+1, i] that are also in [1, last].
        p = (min(i, last) - max(1, i - len + 1) + 1) / last
        printf "%d\t%d\t%.2f\n", i, depth[i], reads * p > depth_file
        if (abs(depth[i] - reads * p) > tolerance(p)) bad_depth++
    }
    printf "Start positions outside tolerance: %d / %d\n", bad_starts, last
    printf "Bases outside depth tolerance: %d / %d\n", bad_depth, n
    printf "Detailed results: %s and %s\n", starts_file, depth_file
    exit (bad_starts || bad_depth)
}' "$out/reads.sam"

# A fragment as long as the contig has exactly one valid start.
"$PRG" -i "$out/reference.fa" -r 10 -l "$contig_length" \
    -seq SE -qs 40 -ne -s 5 -t 1 -f sam -o "$out/full_length" \
    > "$out/full_length.log" 2>&1
awk -F '\t' -v len="$contig_length" '
/^@/ { next }
{ if ($4 != 1 || $6 != (len "M")) invalid++; records++ }
END {
    if (records != 10 || invalid) {
        print "FAILED: full-length fragments must all start at base 1"
        exit 1
    }
    print "OK: all 10 full-length fragments start at base 1"
}' "$out/full_length.sam"
