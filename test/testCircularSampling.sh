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
    if (start < 1 || start > n || end != start + len - 1) {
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
    if (end > n) wrapped[reverse]++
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
