#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
PRG=${PRG:-../ngsngs}
out=out/random_streams
mkdir -p "$out"
printf '>x\n%s\n' "$(printf 'ACGT%.0s' {1..25})" > "$out/ref.fa"
# 31 and 61 bases give 70 and 40 possible starts, both divisible by two.
printf '31\t0.5\n61\t1\n' > "$out/lengths.txt"

# The generators consume different numbers of draws after the first fragment.
# Test the first draw on one contig for each of a fixed set of seeds.
common=(-i "$out/ref.fa" -r 1 -t 1 -seq SE -f fa -rng 5)
: > "$out/draws"
for seed in {1..128}; do
    "$PRG" "${common[@]}" -s "$seed" -l 40 -v 1 -DumpVar "$out/var" -o "$out/fixed" 2> "$out/fixed.log"
    "$PRG" "${common[@]}" -s "$seed" -lf "$out/lengths.txt" -o "$out/file" 2> "$out/file.log"
    cat "$out/var.txt" "$out/fixed.fa" "$out/file.fa" >> "$out/draws"
done

# DumpVar is zero-based, FASTA names one-based. With shared seeds both
# fractions were 1. Allow wide margins around the independent expectations.
awk '
NR%5==1 { if ($1!="x" || NF!=4) bad++; mutation=$2+1 }
NR%5==2 || NR%5==4 {
    if (!match($1, /_x:[0-9]+-[0-9]+_/)) {bad++; next}
    split(substr($1,RSTART+3,RLENGTH-4),p,"-")
    start=p[1]+0; len=p[2]-start+1
}
NR%5==3 {
    if (len!=40 || length($0)!=40) bad++
    if (mutation>=start && mutation<start+len) hits++
}
NR%5==0 {
    if ((len!=31 && len!=61) || length($0)!=len) bad++
    if ((len==31)==(start<=(101-len)/2)) same++
    n++
}
END {
    printf "First read covers first mutation: %d/%d (expected 40%%)\n", hits,n
    printf "Short/early or long/late fragment: %d/%d (expected 50%%)\n", same,n
    exit (bad || NR!=640 || hits<0.2*n || hits>0.6*n || same<0.3*n || same>0.7*n)
}' "$out/draws"
