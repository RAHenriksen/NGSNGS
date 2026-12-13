#!/bin/bash
# Indels (-indel) in ngsngs and amplicon:
#  - sam/bam output: the CIGAR has the indels, so every read lines up with the reference: samtools calmd
#    finds no mismatch in reads without damage and sequencing errors, and the CIGAR has as many bases as
#    the read, with no insertion or deletion at either end
#  - amplicon keeps every read, with either rate 0 too
#  - amplicon keeps the qualities with their bases

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

PRG=${PRG:-../../ngsngs}
AMP=${AMP:-../../amplicon}
IN=../../data/reference/mycobacterium_leprae.fa.gz
AIN=../../data/amplicon/amplicon_in
A1=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
A2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
REF=IndelRef.fa
gzip -dc ${IN} > ${REF} && samtools faidx ${REF} || { echo "FAILED  could not make ${REF}"; exit 1; }

fail(){ echo "FAILED  $1"; exit 1; }

# A deletion may leave a single base. Bound CPU time in case overhang sampling hangs again.
(ulimit -t 15; "${PRG}" -i "${IN}" -r 500 -t 1 -s 5 -l 40 -seq SE -f fa \
    -indel 0,0.05,0,0.02 -m Illumina,0.024,0.36,0.68,0.0097 -o IndelShort) \
    > /dev/null 2> IndelShort.log || fail "Illumina after deletions"
awk '!/^>/{n++; if(length($0)<20) bad++} END{exit (n!=500 || bad)}' IndelShort.fa || fail "short reads after deletions"
echo "OK      Illumina after deletions: 500 reads of at least 20 bases"

# check_aligned <name> <sam/bam> <expected records>: the mapped records line up with the reference
check_aligned(){
    samtools calmd -u "$2" ${REF} 2>/dev/null | samtools view -F 4 - | awk -F '\t' -v name="$1" -v want="$3" '
    {
        n++
        c = $6; q = 0
        while (match(c, /[0-9]+[MIS=X]/)) { q += substr(c, RSTART, RLENGTH - 1); c = substr(c, RSTART + RLENGTH) }
        if (q != length($10)) badlen++
        if ($6 ~ /^[0-9]+[ID]/ || $6 ~ /[ID]$/ || $6 ~ /S[0-9]+[ID]/ || $6 ~ /[ID][0-9]+S/) badend++
        if ($6 ~ /[ID]/) withindel++
        for (i = 12; i <= NF; i++)
            if ($i ~ /^MD:Z:/) { md = substr($i, 6); gsub(/\^[A-Z]+/, "", md); if (gsub(/[A-Z]/, "", md) > 0) mism++ }
    }
    END {
        if (n != want || badlen || badend || mism || withindel < n / 2) {
            printf "FAILED  %s: %d of %d records; CIGAR length not the read length %d, indel at an end %d, with mismatches %d, with indels %d\n",
                name, n, want, badlen, badend, mism, withindel
            exit 1
        }
        printf "OK      %s: %d records line up with the reference (%d with indels)\n", name, n, withindel
    }' || exit 1
}

echo "1) ngsngs: the CIGAR of sam/bam output has the indels"
for seq in SE PE; do
    [ ${seq} = PE ] && n=4000 || n=2000
    for ind in 0.05,0.0,0.3,0.0 0.0,0.05,0.0,0.3 0.05,0.05,0.3,0.3; do
        ${PRG} -i ${IN} -r 2000 -l 120 -seq ${seq} -ne -qs 40 -indel ${ind} -s 3 -t 2 -f sam -o IndelSam >/dev/null 2>&1 \
            || fail "ngsngs -seq ${seq} -indel ${ind}"
        check_aligned "ngsngs -seq ${seq} -indel ${ind}" IndelSam.sam ${n}
    done
done
# A long insertion can fill the entire read. With this profile, compare
# non-constant qualities as well as bases to the same simulation with -na.
printf '>x\n%s\n' "$(printf 'ACGT%.0s' {1..25})" > ClipRef.fa
for seq in SE PE; do
    args=(-i ClipRef.fa -r 1000 -l 40 -seq "$seq" -cl 25 -s 5 -t 1 -f sam
          -indel 0.1,0,0.05,0 -q1 ../../data/quality/acc_freq_l150_r1.txt.gz)
    [ "$seq" = PE ] && args+=(-q2 ../../data/quality/acc_freq_l150_r2.txt.gz)
    for mode in aligned raw; do
        extra=()
        [ "$mode" = raw ] && extra=(-na)
        out=Clip${seq}_$mode
        "$PRG" "${args[@]}" "${extra[@]}" -o "$out" > "$out.log" 2>&1 || fail "$out"
        samtools fastq -n "$out.sam" > "$out.fq" 2>> "$out.log" || fail "$out fastq"
    done
    cmp "Clip${seq}_aligned.fq" "Clip${seq}_raw.fq" || fail "$seq changed reads or qualities"
    awk -v seq="$seq" '
        /^@/ { next }
        {
            n++
            if ($6 != "*" && $6 !~ /[M=X]/) bad++
            if ($6 == "*" && ($5 != 0 || $9 != 0)) bad++
            if (seq == "SE") {
                if ($6 == "*") {
                    single++
                    if ($2 != 4 || $3 != "*" || $4 != 0 || $7 != "*" || $8 != 0) bad++
                }
                next
            }
            if (n % 2) { name=$1; f=$2; pos=$4; cigar=$6; r=$3; mate=$7; pnext=$8; tlen=$9; q=$5; next }
            if (cigar != "*" && $6 != "*") next
            # The insertion is at the forward end. Its reverse mate stays mapped.
            if (cigar == "*") { first++; if (f != 101 || $2 != 153 || $5 != 60) bad++ }
            else { second++; if (f != 89 || $2 != 165 || q != 60) bad++ }
            if (name != $1 || r != "x" || $3 != r || mate != "=" || $7 != "=" ||
                pos < 1 || pos > 100 || pos != $4 || pnext != $4 || $8 != pos || tlen || $9) bad++
        }
        END {
            if (bad || (seq == "SE" ? n != 1000 || !single : n != 2000 || !first || !second)) exit 1
            printf "OK      %s: %d insertion-only reads unmapped, bases and qualities preserved\n", seq, single+first+second
        }' "Clip${seq}_aligned.sam" || fail "$seq insertion-only reads"
done

# short fragments: the adapters are soft clipped, at the start of the record for a reverse read
${PRG} -i ${IN} -r 2000 -ld Norm,90,30 -seq PE -ne -qs 40 -cl 100 -a1 ${A1} -a2 ${A2} -indel 0.03,0.03,0.4,0.4 -s 8 -t 1 -f bam -o IndelAdapt >/dev/null 2>&1 \
    || fail "ngsngs -indel with adapters"
check_aligned "ngsngs -indel with adapters" IndelAdapt.bam 4000

echo "2) amplicon: every read is kept, whatever the rates"
for ind in 0.05,0.0,0.3,0.0 0.0,0.05,0.0,0.3 0.05,0.05,0.3,0.3; do
    ${AMP} -a ${AIN}.fq.gz -indel ${ind} -f fq -s 1 -o AmpIndelFq >/dev/null 2>&1 || fail "amplicon fq -indel ${ind}"
    n=$(( $(wc -l < AmpIndelFq.fq) / 4 ))
    [ ${n} -eq 1000 ] || fail "amplicon fq -indel ${ind}: ${n} of 1000 reads"
    echo "OK      amplicon fq -indel ${ind}: 1000 of 1000 reads"
done

echo "3) amplicon: the CIGAR of sam/bam output has the indels"
for ind in 0.05,0.0,0.3,0.0 0.0,0.05,0.0,0.3 0.05,0.05,0.3,0.3; do
    ${AMP} -a ${AIN}.bam -indel ${ind} -f bam -s 1 -o AmpIndelBam >/dev/null 2>&1 || fail "amplicon bam -indel ${ind}"
    [ -z "$(samtools view AmpIndelBam.bam 2>&1 >/dev/null)" ] || fail "amplicon bam -indel ${ind}: samtools cannot read it"
    # the input has reads with sequencing errors: the output must not have more mismatches than they
    # reads with a mismatch: a base in MD, once the deleted bases (^...) are left out
    inmm=$(samtools calmd ${AIN}.bam ${REF} 2>/dev/null | grep -v '^@' | sed 's/\^[A-Z]*//g' | grep -c 'MD:Z:[0-9ACGTN]*[ACGTN]')
    outmm=$(samtools calmd AmpIndelBam.bam ${REF} 2>/dev/null | grep -v '^@' | sed 's/\^[A-Z]*//g' | grep -c 'MD:Z:[0-9ACGTN]*[ACGTN]')
    n=$(samtools view -c AmpIndelBam.bam)
    [ ${n} -eq 1000 ] && [ ${outmm} -le ${inmm} ] || fail "amplicon bam -indel ${ind}: ${n} of 1000 records, ${outmm} with mismatches (input ${inmm})"
    echo "OK      amplicon bam -indel ${ind}: 1000 records, ${outmm} with mismatches (input ${inmm})"
done
# input with indels, soft clips and reverse reads, and no mismatches
${AMP} -a IndelAdapt.bam -indel 0.05,0.05,0.3,0.3 -f bam -s 2 -o AmpIndelAdapt >/dev/null 2>&1 || fail "amplicon on ngsngs bam"
check_aligned "amplicon -indel on reads with indels and soft clips" AmpIndelAdapt.bam 4000

echo "4) amplicon: the qualities stay with their bases"
# all bases of the input have Q40 ('I'); only the bases amplicon inserts get other qualities, so every
# aligned (M) base must still have Q40, also for reverse reads
samtools view AmpIndelAdapt.bam | awk -F '\t' '
{
    c = $6; i = 1
    while (match(c, /[0-9]+[MIDNSHP=X]/)) {
        len = substr(c, RSTART, RLENGTH - 1); op = substr(c, RSTART + RLENGTH - 1, 1); c = substr(c, RSTART + RLENGTH)
        if (op == "M") { tot += len; q = substr($11, i, len); gsub(/I/, "", q); bad += length(q) }
        if (op ~ /[MIS=X]/) i += len
    }
}
END {
    if (bad || tot == 0) { printf "FAILED  amplicon qualities: %d of %d aligned bases lost Q40\n", bad, tot; exit 1 }
    printf "OK      amplicon qualities: all %d aligned bases kept Q40\n", tot
}' || exit 1

# a read of the whole fragment (fasta, -qs without -cl) stays the whole fragment with -indel: the reads
# used to be cut to the mean fragment length, so -indel 0,0,0,0 turned the 90 nt reads into 60 nt ones
printf '30\t0.5\n90\t1.0\n' > IndelLen_30_90.txt
for fmt in "-f fa" "-qs 30 -f fq"; do
    for ind in "" "-indel 0,0,0,0"; do
        rm -f IndelWhole.*
        ${PRG} -i ${IN} -r 200 -t 1 -s 1 -lf IndelLen_30_90.txt -seq SE ${fmt} ${ind} -o IndelWhole > /dev/null 2>&1 || fail "whole fragment ${fmt} ${ind}: exit $?"
        cat IndelWhole.f* | awk '/^[>@]/{getline; print length($0)}' | sort -n | uniq -c > IndelWhole_lens${ind:+_0}.txt
    done
    cmp -s IndelWhole_lens.txt IndelWhole_lens_0.txt || fail "whole fragment ${fmt}: -indel 0,0,0,0 changed the read lengths"
    echo "OK      whole fragment ${fmt}: -indel 0,0,0,0 keeps the read lengths"
done

# amplicon -indel on pairs: the indels move reads and change the reference they cover, and the mate
# fields (RNEXT, PNEXT, TLEN, the mate flags, MC) used to be left as in the input. They must now be as
# samtools fixmate makes them
${PRG} -i ${IN} -r 2000 -t 1 -s 3 -l 200 -cl 80 -seq PE -qs 30 -f bam -o IndelPairs > /dev/null 2>&1 || fail "IndelPairs: exit $?"
samtools sort -n -o IndelPairs_n.bam IndelPairs.bam && samtools fixmate IndelPairs_n.bam IndelPairs_in.bam || fail "IndelPairs: samtools"
for t in 1 4; do
    ${AMP} -a IndelPairs_in.bam -indel 0.02,0.02,0.3,0.3 -s 1 -t $t -f bam -o AmpPairs > /dev/null 2>&1 || fail "amplicon pairs -t $t: exit $?"
    [ ! -e AmpPairs.bam.tmp ] || fail "amplicon pairs -t $t: the temporary file is left"
    samtools sort -n -o AmpPairs_n.bam AmpPairs.bam && samtools fixmate AmpPairs_n.bam AmpPairs_fm.bam || fail "amplicon pairs: samtools"
    moved=$(samtools view AmpPairs_n.bam | cut -f6 | grep -c '[ID]')
    d=$(paste <(samtools view AmpPairs_n.bam | cut -f1,2,7-9) <(samtools view AmpPairs_fm.bam | cut -f1,2,7-9) | awk -F '\t' '$1!=$6||$2!=$7||$3!=$8||$4!=$9||$5!=$10' | wc -l)
    [ "$d" -eq 0 ] && [ "$moved" -gt 0 ] || fail "amplicon pairs -t $t: $d records with mate fields other than samtools fixmate's ($moved with indels)"
    echo "OK      amplicon pairs -t $t: the mate fields of all records are as samtools fixmate makes them ($moved with indels)"
done

# InsProb is a rate per base: each base but the last gets an insertion (length 1 with InsParam 0) with
# probability InsProb. It used to be InsProb/(1-InsProb) per base, and InsProb 1 never ended
for ins in 1 0.5; do
    rm -f IndelRate.*
    ${PRG} -i ${IN} -r 20000 -t 1 -s 1 -l 100 -seq SE -f fa -indel ${ins},0,0,0 -o IndelRate > /dev/null 2>&1 || fail "-indel ${ins},0,0,0: exit $?"
    awk -v ins=$ins '!/^>/{s+=length($0);n++} END{m=s/n; want=100+99*ins; if(m < want-0.5 || m > want+0.5){printf "FAILED  -indel %s,0,0,0: mean read length %.2f, expected %.1f\n", ins, m, want; exit 1} printf "OK      -indel %s,0,0,0: mean read length %.2f (%.1f expected)\n", ins, m, want}' IndelRate.fa || exit 1
done

# DelProb is a rate per base too: with lengths of 1 (DelParam 0), DelProb of the 499 bases that can
# get one are deleted. The base after a deletion used to be skipped: DelProb/(1+DelProb) per base
rm -f IndelRate.*
${PRG} -i ${IN} -r 5000 -t 1 -s 1 -l 500 -seq SE -f fa -indel 0,0.3,0,0 -o IndelRate > /dev/null 2>&1 || fail "-indel 0,0.3,0,0: exit $?"
awk '!/^>/{s+=length($0);n++} END{r=(500-s/n)/499; if(r < 0.295 || r > 0.305){printf "FAILED  -indel 0,0.3,0,0: %.4f of the bases deleted, expected 0.3\n", r; exit 1} printf "OK      -indel 0,0.3,0,0: %.4f of the bases deleted (0.3 expected)\n", r}' IndelRate.fa || exit 1

# One dump row per pair, with fragment lengths before cycle clipping.
# Both event lists must contain NA when neither type occurred.
"${PRG}" -i "${IN}" -r 12 -t 1 -s 5 -l 100 -cl 40 -seq PE -qs 30 -f sam \
    -indel 0,0,0,0 -DumpIndel NoEvents -o NoEvents > NoEvents.log 2>&1 || fail "NoEvents"
awk -F '\t' '
    NR==FNR {
        if (NF!=7 || $2!=0 || $3!="NA" || $4!=0 || $5!="NA" || $6!=100 || $7!=100 || seen[$1]++) bad++
        rows++
        next
    }
    !/^@/ { if (!($1 in seen) || length($10)!=40) bad++; mates[$1]++ }
    END {
        for (id in seen) if (mates[id]!=2) bad++
        exit (bad || rows!=12)
    }' NoEvents.txt NoEvents.sam || fail "-DumpIndel: empty lists or paired-end fragment lengths"
echo "OK      -DumpIndel: one row per pair and NA for both empty lists"

# -DumpIndel: [position in the fragment,position in the read:length] (0-based) of every insertion and
# deletion. Every base of the read that is not inserted must be the base of the fragment at the
# position the dump gives it, and every position in the dump must follow from those before it. The
# positions used to be wrong after a deletion, and the deletions had the two positions the other way
rm -f IndelDump.* IndelDumpD.*
${PRG} -i ${IN} -r 2000 -t 1 -s 1 -l 100 -seq SE -f fa -indel 0.05,0.05,0.5,0.5 -DumpIndel IndelDumpD -o IndelDump > /dev/null 2>&1 || fail "-DumpIndel: exit $?"
gzip -dcf IndelDumpD.txt* | awk -F '\t' -v ref=${REF} '
function rc(s,  i, r, c) { r = ""; for (i = length(s); i > 0; i--) { c = substr(s, i, 1); r = r (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : c == "T" ? "A" : c) } return r }
function events(list, kind,  n, a, i, f) { if (list == "NA") return; n = split(list, a, "],"); for (i = 1; i <= n; i++) { if (a[i] == "") continue; gsub(/\[/, "", a[i]); gsub(/\]/, "", a[i]); split(a[i], f, /[,:]/); ne++; eo[ne] = f[1]; en[ne] = f[2]; el[ne] = f[3]; ek[ne] = kind } }
BEGIN { while ((getline line < ref) > 0) { if (line ~ /^>/) { name = substr(line, 2); sub(/[ \t].*/, "", name) } else seq[name] = seq[name] line } }
FNR == NR { dump[$1] = $0; next }
/^>/ { id = substr($0, 2); sub(/ .*/, "", id); next }
{
    nr++; if (!(id in dump)) { bad++; print "not in the dump: " id; next }
    split(dump[id], d, "\t")
    c = id; sub(/^T[0-9]+_RID[0-9]+_S[01]_/, "", c); s = c; sub(/:[0-9]+-[0-9]+_length:.*/, "", c)
    sub(/_length:.*/, "", s); sub(/^.*:/, "", s); split(s, se, "-")
    frag = substr(seq[c], se[1], se[2] - se[1] + 1)
    if (id ~ /_S1_/) read = rc($0); else read = $0
    ne = 0; events(d[3], "I"); events(d[5], "D")
    # by position in the read; a deletion before an insertion at the same position (it is drawn first)
    for (i = 1; i <= ne; i++) for (j = i + 1; j <= ne; j++)
        if (en[j] < en[i] || (en[j] == en[i] && ek[j] == "D" && ek[i] == "I")) { t = eo[i]; eo[i] = eo[j]; eo[j] = t; t = en[i]; en[i] = en[j]; en[j] = t; t = el[i]; el[i] = el[j]; el[j] = t; t = ek[i]; ek[i] = ek[j]; ek[j] = t }
    # walk fragment (o) and read (n) together: the bases between two events are equal
    err = ""; o = 0; n = 0
    for (i = 1; i <= ne + 1; i++) {
        if (i <= ne) { to = eo[i]; tn = en[i] } else { to = length(frag); tn = length(read) }
        if (to - o != tn - n) { err = err sprintf(" %s[%d,%d:%d] should be at %d in the fragment", ek[i], eo[i], en[i], el[i], o + tn - n); break }
        if (substr(read, n + 1, tn - n) != substr(frag, o + 1, to - o)) { err = err sprintf(" bases %d-%d", n, tn - 1); break }
        if (i > ne) break
        if (ek[i] == "I") { o = to; n = tn + el[i] } else { o = to + el[i]; n = tn }
    }
    if (length(read) != d[7] || length(frag) != d[6]) err = err " lengths"
    if (err != "") { bad++; if (bad <= 3) print id ":" err }
}
END { if (bad || nr != 2000) { printf "FAILED  -DumpIndel: %d of %d reads do not match their dump\n", bad, nr; exit 1 }
      printf "OK      -DumpIndel: the positions of all %d reads match the reads\n", nr }' - IndelDump.fa || exit 1
