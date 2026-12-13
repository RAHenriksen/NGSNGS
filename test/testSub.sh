#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

PRG=../../ngsngs
IN=../../data/reference/mycobacterium_leprae.fa.gz
LF=../../data/length/size_dist.txt.gz
Q1=../../data/quality/acc_freq_l150_r1.txt.gz
Q2=../../data/quality/acc_freq_l150_r2.txt.gz
MF=../../data/damage/misincorporation.txt.gz
M3MF=../../data/damage/global_m3_misincorporation.txt.gz
# Function to handle errors
handle_error() {
    if [ $? -ne 0 ]; then
        echo "Error: A segmentation fault or other error occurred. Exiting."
        exit 1
    fi
}

echo "--------------------------------------------------------------------------------------------------------------"
echo "----------------------------- I) Testing different nucleotide substiution models -----------------------------"
echo "--------------------------------------------------------------------------------------------------------------"
echo " "
echo " "


echo " "
echo "-----------------------------------------------------------------------------------------------------------------------"
echo "1) Testing different Post-Mortem-Damage models representing different library preparation methods"
echo "-----------------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 100 -seq SE -qs 40 -ne -m Illumina,0.024,0.36,0.68,0.0097 -f fq -o IlluminaPMD
#md5sum IlluminaPMD.fq
handle_error

${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 100 -seq SE -qs 40 -ne -m Roche454,0.024,0.36,0.68,0.0097 -f fq -o RochePMD
#md5sum RochePMD.fq
handle_error

# amplicon has the same two models; one thread, so the reads come out in the order of the input
AMP=${AMP:-../../amplicon}
${AMP} -a ../../data/amplicon/amplicon_in.fq.gz -m Illumina,0.024,0.36,0.68,0.0097 -f fq -s 1 -t 1 -o AmpliconIlluminaPMD
handle_error
${AMP} -a ../../data/amplicon/amplicon_in.fq.gz -m Roche454,0.024,0.36,0.68,0.0097 -f fq -s 1 -t 1 -o AmpliconRochePMD
handle_error
${AMP} -a ../../data/amplicon/amplicon_in.bam -m Illumina,0.024,0.36,0.68,0.0097 -f fq -s 1 -t 1 -o AmpliconBamIlluminaPMD
handle_error

# -dup 1, 2 and 4 reads per molecule of -m Illumina (testErrors.sh checks the reads per molecule)
for d in 1 2 4; do
    ${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 80 -cl 80 -seq SE -qs 40 -f fq -m Illumina,0.024,0.36,0.68,0.0097 -dup $d -o IlluminaDup${d}
    handle_error
done

# amplicon with -mf, and the qualities of -q and -qs for fasta input
${AMP} -a ../../data/amplicon/amplicon_in.fq.gz -mf ${MF} -f fq -s 1 -t 1 -o AmpliconMF
handle_error
${AMP} -a ../../data/amplicon/amplicon_in.fa.gz -q ${Q1} -f fq -s 1 -t 1 -o AmpliconQualProfile
handle_error
${AMP} -a ../../data/amplicon/amplicon_in.fa.gz -qs 30 -f fq -s 1 -t 1 -o AmpliconFixedQual
handle_error
# -q is used for fasta input only; with fastq or bam input amplicon used to crash at the end, before
# the output was closed
for input in fq.gz bam; do
    ${AMP} -a ../../data/amplicon/amplicon_in.${input} -q ../../data/quality/acc_freq_l150_r1.txt.gz -f fq -s 1 -t 1 -o AmpliconQualInput
    handle_error
    n=$(($(wc -l < AmpliconQualInput.fq)/4))
    if [ "$n" -ne 1000 ]; then echo "amplicon -q with ${input} input wrote $n reads, not 1000"; exit 1; fi
done
rm -f AmpliconQualInput.fq

#${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 100 -seq SE -qs 40 -ne -m Illumina,0.024,0.36,0.68,0.0097 -f fq -o L1000PEDeamin
#handle_error


echo "---------------------------------------------------------------------------------------------------------------"
echo "2) Testing Single-end misincorporation file, fa"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 100 -seq SE -ne -mf ${MF} -f fa -o MycoBactMFSE
#md5sum MycoBactMFSE.fa
handle_error

# The rows of -mf are for the 5' and 3' ends of the molecule, on both strands. A profile with only
# C>T (50%) at the first 5' base: the reads of both strands (S0 and S1) must have C>T at their first
# base and no other change; with the profile on the wrong end, S1 reads had G>A at their last base.
awk 'BEGIN{ for(end=0;end<2;end++) for(b=0;b<4;b++) for(p=1;p<=5;p++){
        r = (b==0) ? "1\t1\t1\t1" : (b==1) ? "0\t1\t1\t1" : (b==2) ? "0\t0\t1\t1" : "0\t0\t0\t1"
        if(end==0 && b==3 && p==1) r = "0\t0.5\t0.5\t1"
        print r } }' > AsymMF.txt
${PRG} -i ${IN} -r 2000 -t 1 -s 1 -l 100 -seq SE -ne -mf AsymMF.txt -f fa -o MycoBactAsymMF
handle_error
gzip -dc ${IN} | awk '
    FNR==NR { if ($0 !~ /^>/) ref = ref toupper($0); next }
    /^>/ { name = substr($1, 2); next }
    {
        split(name, a, ":"); split(a[2], b, "-"); split(b[2], c, "_"); s = substr(name, index(name, "_S") + 2, 1)
        frag = substr(ref, b[1], c[1] - b[1] + 1)
        if (s == 1) { r = ""; for (i = length(frag); i >= 1; i--) r = r comp[substr(frag, i, 1)]; frag = r }
        if (substr(frag, 1, 1) == "C") { nC[s]++; if (substr($0, 1, 1) == "T") ct[s]++ }
        else if (substr($0, 1, 1) != substr(frag, 1, 1)) other[s]++
        for (i = 2; i <= length($0); i++) if (substr($0, i, 1) != substr(frag, i, 1)) other[s]++
    }
    BEGIN { comp["A"] = "T"; comp["T"] = "A"; comp["G"] = "C"; comp["C"] = "G"; comp["N"] = "N" }
    END {
        bad = 0
        for (s = 0; s <= 1; s++) {
            f = nC[s] ? ct[s] / nC[s] : 0
            printf "S%d: C>T at the 5%s base %d of %d (%.2f), other changes %d\n", s, "'"'"'", ct[s], nC[s], f, other[s]
            if (nC[s] < 100 || f < 0.4 || f > 0.6 || other[s] > 0) bad = 1
        }
        exit bad
    }' - MycoBactAsymMF.fa
if [ $? -ne 0 ]; then
    echo "The -mf profile is not on the 5' end of the molecules of both strands"; exit 1;
fi

echo "---------------------------------------------------------------------------------------------------------------"
echo "2) Testing Single-end with a metaDMG mismatch matrix, converted to -mf by misc/MetaMisConvert"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 10000 -t 1 -s 1 -l 100 -seq SE -ne -mf ${M3MF} -qs 35 -f fq -o MycoBactM3SE
handle_error

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "------------------------- III) Testing Stochastic-, genetic- and reference variations -------------------------"
echo "---------------------------------------------------------------------------------------------------------------"

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "4) Testing Single-end, simulating fixed quality score of 30, with fragment lower-limit"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 1 -lf ${LF} -seq SE -ll 50 -qs 30 -f fq -o MycoBactQSLLSEOUT
#md5sum MycoBactQSLLSEOUT.fq

handle_error

# With quality 30 every base is an error with probability 0.001, so a read of length L has an error
# with probability 1-0.999^L; the number of reads with an error (mod...1) must be within 4 standard
# deviations of the sum of those probabilities (about 71 +- 8 here), for any seed and generator
awk 'NR % 4 == 1 { err += ($0 ~ /mod[0-9][0-9][0-9]1/) }
     NR % 4 == 2 { p = 1 - 0.999 ^ length($0); e += p; v += p * (1 - p) }
     END {
         printf "Reads with a sequencing error: %d, expected %.1f +- %.1f\n", err, e, sqrt(v)
         exit ((err - e) ^ 2 > 16 * v)
     }' MycoBactQSLLSEOUT.fq
if [ $? -ne 0 ]; then
    echo "Warning the number of reads containing sequencing error with a fixed quality score of 30 is not as expected"; exit 1;
fi

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "5) Testing mutation rate (reference genome 1.9%), sampling with replacement when below lower limit (30), 
        adapters and poly G for fixed sequencing error "
echo "---------------------------------------------------------------------------------------------------------------"

${PRG} -i ${IN} -r 1000 -f fq.gz -seq PE -s 34532 -t 1 -ld Gam,20,2 -mr 0.019 -cl 100 -qs 30 -o MutationRateSeqErr
handle_error
# compare the content: the gz bytes differ between zlib and libdeflate builds of htslib
gzip -dc MutationRateSeqErr_R1.fq.gz > MutationRateSeqErr_R1.fq
gzip -dc MutationRateSeqErr_R2.fq.gz > MutationRateSeqErr_R2.fq

echo "---------------------------------------------------------------------------------------------------------------"
echo "6) Testing amplicon with threads: every read once, and the same reads for any number of threads"
echo "---------------------------------------------------------------------------------------------------------------"
# the threads used to read the input file at the same time, each with a reader of its own, and lost most reads
AMP=${AMP:-../../amplicon}
for input in ../../data/amplicon/amplicon_in.fq.gz ../../data/amplicon/amplicon_in.bam; do
    for t in 1 4; do
        ${AMP} -a ${input} -m Illumina,0.024,0.36,0.68,0.0097 -mf ${MF} -f fq -s 5 -t ${t} -o AmpliconThreads${t}
        handle_error
        paste - - - - < AmpliconThreads${t}.fq | sort > AmpliconThreads${t}.txt
    done
    n=$(wc -l < AmpliconThreads1.txt | tr -d " ")
    if [ "$n" -ne 1000 ] || ! cmp -s AmpliconThreads1.txt AmpliconThreads4.txt; then
        echo "amplicon -t 4 does not give the 1000 reads of -t 1 for ${input} (-t 1: $n reads, -t 4: $(wc -l < AmpliconThreads4.txt | tr -d " "))"; exit 1;
    fi
done

# -m Illumina: S in the read name is the strand of the molecule, F0 and F2 are on it and F1 and F3 on the
# other strand. The molecule used to be turned back to + by briggs_illumina, so the reads of S1 were
# on the strand opposite to their name. Without damage every read is the reference of its strand
gzip -dc ${IN} > IlluminaStrandRef.fa
${PRG} -i IlluminaStrandRef.fa -r 2000 -t 1 -s 3 -l 80 -seq SE -f fa -m Illumina,0,0.36,0,0 -dup 4 -o IlluminaStrand
handle_error
awk -v ref=IlluminaStrandRef.fa '
function rc(s,  i, r, c) { r = ""; for (i = length(s); i > 0; i--) { c = substr(s, i, 1); r = r (c == "A" ? "T" : c == "C" ? "G" : c == "G" ? "C" : c == "T" ? "A" : c) } return r }
BEGIN { while ((getline l < ref) > 0) { if (l ~ /^>/) { n = substr(l, 2); sub(/ .*/, "", n) } else s[n] = s[n] l } }
/^>/ { h = $1; next }
{
    st = h; sub(/^>T[0-9]+_RID[0-9]+_S/, "", st); st = substr(st, 1, 1); f = substr(h, length(h), 1)
    c = h; sub(/^>T[0-9]+_RID[0-9]+_S[01]_/, "", c); p = c; sub(/_length:.*/, "", p); sub(/:[0-9]+-[0-9]+_length:.*/, "", c)
    sub(/^.*:/, "", p); split(p, se, "-"); r = substr(s[c], se[1], se[2] - se[1] + 1)
    plus = ((f == 0 || f == 2) == (st == 0))
    nr++; if ((plus ? r : rc(r)) != $0) bad++
}
END { if (bad || nr != 2000) { printf "-m Illumina: %d of %d reads not on the strand of their name\n", bad, nr; exit 1 }
      printf "-m Illumina: all %d reads on the strand of their name (S, F)\n", nr }' IlluminaStrand.fa || exit 1

md5sum -c ../TestSub.md5 || exit 2;
