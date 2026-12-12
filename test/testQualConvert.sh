#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1
# misc/QualConvert turns an ART quality profile into a -q1/-q2 profile. A line of ART has only the
# qualities seen at that base and position, so the columns must be matched by quality: a quality that
# is missing from a line used to shift every column after it (cycle 150 of the HiSeq 2500 profiles has
# no Q7). And the profiles in data/quality must be what QualConvert makes of the ART profiles there.

QUALCONVERT=../../misc/QualConvert
fail(){ echo "FAILED  $1"; exit 1; }

echo "--------------------------------------------------------------------------------------------------------------"
echo "---------------------------- Testing misc/QualConvert (ART to -q1/-q2) ---------------------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

make -s -C ../../misc QualConvert > /dev/null 2>&1 || fail "could not build misc/QualConvert"

# one position; A has the qualities 3 10 20 30, T lacks 10, G lacks 3 and 30, C has only 30
{
    printf '.\t0\t3\t10\t20\t30\n.\t0\t1\t2\t3\t4\n'
    printf 'A\t0\t3\t10\t20\t30\nA\t0\t1\t2\t3\t4\n'
    printf 'T\t0\t3\t20\t30\nT\t0\t2\t6\t8\n'
    printf 'G\t0\t10\t20\nG\t0\t5\t10\n'
    printf 'C\t0\t30\nC\t0\t7\n'
    printf 'N\t0\t3\nN\t0\t1\n'
} > QualConvertArt.txt
${QUALCONVERT} -i QualConvertArt.txt -o QualConvertOut.txt > /dev/null 2>&1 || fail "QualConvert exit $?"

# P(quality <= 3, 10, 20, 30) for A T G C, then N; once a line is 1 the rest are 0
printf '3 10 20 30\n0.25 0.5 0.75 1\n0.25 0.25 0.75 1\n0 0.5 1 0\n0 0 0 1\n1 0 0 0\n' > QualConvertWant.txt
awk 'NR != 2 { line = ""; for (i = 1; i <= NF; i++) line = line (i > 1 ? " " : "") sprintf("%g", $i); print line }' QualConvertOut.txt > QualConvertGot.txt
if cmp -s QualConvertGot.txt QualConvertWant.txt; then
    echo "OK      QualConvert matches the columns by quality"
else
    echo "FAILED  QualConvert: got"; cat QualConvertGot.txt; echo "        want"; cat QualConvertWant.txt; exit 1
fi

# the profiles in data/quality are those QualConvert makes of the ART profiles (the numbers; the spacing may differ)
for r in 1 2; do
    ${QUALCONVERT} -i ../../data/quality/hiseq2500_l150_r${r}_counts.txt.gz -o QualConvertR${r}.txt > /dev/null 2>&1 || fail "QualConvert r${r}"
    gzip -dc ../../data/quality/acc_freq_l150_r${r}.txt.gz | awk -v made=QualConvertR${r}.txt '
        { getline m < made; n = split($0, a); k = split(m, b)
          if (n != k) { bad++; next }
          for (i = 1; i <= n; i++) { d = a[i] - b[i]; if (d < -1e-9 || d > 1e-9) { bad++; next } } }
        END { if (bad) { printf "FAILED  data/quality/acc_freq_l150_r%s.txt.gz differs from QualConvert on %d lines\n", r, bad; exit 1 }
              printf "OK      data/quality/acc_freq_l150_r%s.txt.gz is what QualConvert makes\n", r }' r=${r} || exit 1
done
rm -f QualConvert*.txt
