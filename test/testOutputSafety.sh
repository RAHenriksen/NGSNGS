#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
prg=${PRG:-../ngsngs}
amp=${AMP:-../amplicon}
mkdir -p out
d=$(mktemp -d out/safety.XXXXXX)
trap 'rm -rf "$d"' EXIT

reject() {
    local msg=$1 status=0
    shift
    "$@" >"$d/log" 2>&1 || status=$?
    if [[ $status != 1 ]] || ! grep -Fq "$msg" "$d/log"; then
        echo "Expected '$msg' and status 1 from $*, got $status" >&2
        cat "$d/log" >&2
        exit 1
    fi
}

ref=$d/ref.fa
printf '>x\n%s\n' "$(printf 'ACGT%.0s' {1..25})" > "$ref"
cp "$ref" "$d/original"
common=(-s 5 -t 1 -l 40 -f fa)
sim=("$prg" "${common[@]}" -i "$ref" -seq SE -r 4)

# N26. Refuse aliases of inputs, even for the second output of a pair.
ln -s ref.fa "$d/link.fa"
ln "$ref" "$d/pair_R2.fa"
for name in ref link; do
    reject 'is the input file' "${sim[@]}" -o "$d/$name"
done
reject 'is the input file' "$prg" "${common[@]}" -i "$ref" -seq PE -r 4 -o "$d/pair"
[[ ! -e $d/pair_R1.fa ]]
cmp "$d/original" "$ref"
printf 'x\t0\t90\n' > "$d/bed.txt"
reject 'is the input file' "${sim[@]}" -bed "$d/bed.txt" -v 1 -DumpVar "$d/bed" -o "$d/ok"
[[ $(cat "$d/bed.txt") == $'x\t0\t90' ]]
echo old > "$d/ok.fa"
"${sim[@]}" -o "$d/ok" >"$d/log" 2>&1
[[ $(grep -c '^>' "$d/ok.fa") == 4 ]]

# N27. The two-pass mate repair must never touch a pre-existing .tmp file.
printf '@HD\tVN:1.6\n@SQ\tSN:x\tLN:100\n' > "$d/in.sam"
printf 'p\t99\tx\t1\t60\t10M\t=\t31\t40\tAAAAAAAAAA\tIIIIIIIIII\n' >> "$d/in.sam"
printf 'p\t147\tx\t31\t60\t10M\t=\t1\t-40\tAAAAAAAAAA\tIIIIIIIIII\n' >> "$d/in.sam"
for fmt in sam bam; do
    echo sentinel > "$d/out.$fmt.tmp"
    "$amp" -a "$d/in.sam" -o "$d/out" -f "$fmt" -s 5 -t 1 -indel 0,0,0,0 >"$d/log" 2>&1
    [[ $(cat "$d/out.$fmt.tmp") == sentinel ]]
    [[ $(samtools view -c "$d/out.$fmt") == 2 ]]
done

# N28. Reject collisions before writing either dump or opening the read file.
for other in shared ./shared; do
    reject 'Two outputs' "${sim[@]}" -o "$d/unused" -v 3 -DumpVar "$d/shared" \
        -indel 0.05,0,1,1 -DumpIndel "$d/$other"
    [[ ! -e $d/shared.txt && ! -e $d/unused.fa ]]
done
printf '##fileformat=VCFv4.2\n##contig=<ID=x,length=100>\n' > "$d/in.vcf"
printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' >> "$d/in.vcf"
reject 'Two outputs' "${sim[@]}" -o "$d/shared" -vcf "$d/in.vcf" -DumpVCF "$d/shared"
[[ ! -e $d/shared.fa ]]

# N29. Signal only after sampling has produced output.
interrupt() {
    local sig=$1 expected=$2 status=0 prefix=$d/run$1
    "$prg" "${common[@]}" -i "$ref" -seq SE -r 1000000 -o "$prefix" >"$d/log" 2>&1 &
    local pid=$!
    for ((i=0;i<500;i++)); do
        [[ -s $prefix.fa ]] && break
        sleep 0.01
    done
    kill -"$sig" "$pid"
    wait "$pid" || status=$?
    [[ -s $prefix.fa && $status == "$expected" ]]
    if grep -Fq '[ALL done]' "$d/log"; then exit 1; fi
}
interrupt INT 130
interrupt TERM 143
interrupt PIPE 141

# N30. Exactly 2/40 is allowed unless both ends are N. Use a single possible start.
for pattern in lower ends over limit; do
    case $pattern in
        lower) seq=$(printf 'n%.0s' {1..40}) ;;
        ends) seq=n$(printf 'A%.0s' {1..38})N ;;
        over) seq=AnNn$(printf 'A%.0s' {1..36}) ;;
        limit) seq=AnN$(printf 'A%.0s' {1..37}) ;;
    esac
    printf '>x\n%s\n' "$seq" > "$d/$pattern.fa"
    cmd=("$prg" "${common[@]}" -seq SE -r 4 -i "$d/$pattern.fa" -o "$d/reads")
    if [[ $pattern == limit ]]; then
        "${cmd[@]}" >"$d/log" 2>&1
        [[ $(grep -c '^>' "$d/reads.fa") == 4 ]]
    else
        reject 'No read in' "${cmd[@]}"
    fi
done
echo 'Output safety, interruption and N filtering passed'
