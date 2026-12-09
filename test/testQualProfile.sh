#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

# A quality profile (-q1/-q2) has the scores on line 1, their error probabilities on line 2, and
# then 5 blocks (A, T, G, C, N) with one line per read position. Each line is cumulative: column i
# is P(quality <= score i); after the line reaches 1 the remaining columns are written as 0.
#
# The test profile has two scores, Q10 and Q40, and gives each base its own line:
#   A  "0.5 1.0"  Q10 and Q40 equally likely (used as weights it would give Q10 1/3)
#   T  "1.0 0.0"  always Q10
#   G  "0.2 1.0"  Q10 20% (used as weights: 1/6)
#   C  "0.0 1.0"  always Q40
# Simulated without sequencing errors, so every read base is the base the quality was drawn for.

PRG=${PRG:-../../ngsngs}
IN=../../data/reference/mycobacterium_leprae.fa.gz
OUT=QualProfileTest
CYCLES=30   # reads are cut to the 30 cycles of the profile (fewer than 30 hangs, a separate bug)

echo "--------------------------------------------------------------------------------------------------------------"
echo "------------------------- Testing that quality profiles are read as cumulative, per base ---------------------"
echo "--------------------------------------------------------------------------------------------------------------"

{
    printf '10\t40\n'
    printf '0.1\t0.0001\n'
    for line in '0.5\t1.0' '1.0\t0.0' '0.2\t1.0' '0.0\t1.0' '1.0\t0.0'; do
        for i in $(seq 1 ${CYCLES}); do printf "${line}\n"; done
    done
} > ${OUT}_profile.txt

${PRG} -i ${IN} -r 20000 -t 1 -s 1 -l 50 -seq SE -ne -q1 ${OUT}_profile.txt -f fq -o ${OUT} > /dev/null 2> ${OUT}.log.txt
e=$?
if [ $e -ne 0 ]; then echo "FAILED  ngsngs exit $e (see test/out/${OUT}.log.txt)"; exit 1; fi

# Q10 is '+' (10+33). Share of Q10 per read base.
awk 'NR%4==2{ seq = $0 }
     NR%4==0{ for(i=1;i<=length($0);i++){ b = substr(seq,i,1); n[b]++; if(substr($0,i,1)=="+") q[b]++ } }
     END{ want["A"]=0.5; want["T"]=1; want["G"]=0.2; want["C"]=0
          bad = 0
          for(b in want){
            f = q[b]/n[b]
            ok = (f > want[b]-0.01 && f < want[b]+0.01)
            printf "%s  %s Q10 in %5.1f%% of the qualities (profile: %g%%)\n", ok ? "OK    " : "FAILED", b, 100*f, 100*want[b]
            if(!ok) bad = 1
          }
          exit bad }' ${OUT}.fq
r=$?
rm -f ${OUT}.fq ${OUT}.log.txt ${OUT}_profile.txt
exit $r
