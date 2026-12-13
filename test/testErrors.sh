#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1
# Invalid input must be rejected: exit status != 0, no crash, no output written.

PRG=${PRG:-../../ngsngs}
IN=../../data/reference/mycobacterium_leprae.fa.gz
LF=../../data/length/size_dist.txt.gz
OUT=ErrTest

echo "--------------------------------------------------------------------------------------------------------------"
echo "------------------------------------- Testing rejection of invalid input -------------------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

fails=0
expect_fail(){
    # expect_fail <description> <ngsngs arguments...>
    name=$1; shift
    rm -f ${OUT}.* ${OUT}_*
    ${PRG} "$@" -o ${OUT} > /dev/null 2> ${OUT}.log.txt
    e=$?
    if [ $e -eq 0 ]; then
        echo "FAILED  $name: accepted (exit 0)"; fails=$((fails+1))
    elif [ $e -ge 128 ]; then
        echo "FAILED  $name: crashed (exit $e)"; fails=$((fails+1))
    elif ls ${OUT}.f* ${OUT}_* ${OUT}.*am > /dev/null 2>&1; then
        echo "FAILED  $name: wrote output"; fails=$((fails+1))
    elif [ -n "$MSG" ] && ! grep -qF "$MSG" ${OUT}.log.txt; then
        # MSG=<text> expect_fail ...: the error message must contain the text
        echo "FAILED  $name: no message '$MSG'"; fails=$((fails+1))
    else
        echo "OK      $name"
    fi
}

# length files that must be rejected
printf '50\t0.2\n80\n' > ErrLF_MissingColumn.txt
printf '50\t0.6\n80\t0.2\n' > ErrLF_Decreasing.txt
awk 'BEGIN{for(i=1;i<=4100;i++) print i"\t"i/4100}' > ErrLF_TooLong.txt
# quality profiles (30 positions) whose lines are not cumulative / do not reach 1
awk 'BEGIN{print "10\t40"; print "0.1\t0.0001"; for(i=1;i<=150;i++) print (i==40 ? "0.6\t0.3" : "0.5\t1.0")}' > ErrQ_Decreasing.txt
awk 'BEGIN{print "10\t40"; print "0.1\t0.0001"; for(i=1;i<=150;i++) print (i==40 ? "0.2\t0.5" : "0.5\t1.0")}' > ErrQ_NotOne.txt
# a quality profile with 10 cycles (reads under 20 nt are discarded), and one with a line too many
awk 'BEGIN{print "10\t40"; print "0.1\t0.0001"; for(i=1;i<=50;i++) print "0.5\t1.0"}' > ErrQ_TenCycles.txt
awk 'BEGIN{print "10\t40"; print "0.1\t0.0001"; for(i=1;i<=151;i++) print "0.5\t1.0"}' > ErrQ_LineCount.txt
# an empty line used to crash (strtok gave NULL to atof), a quality of 94 was written as character 127
awk 'BEGIN{print "10\t40"; print "0.1\t0.0001"; for(i=1;i<=150;i++) print (i==7 ? "" : "0.5\t1.0")}' > ErrQ_EmptyLine.txt
awk 'BEGIN{print "10\t94"; print "0.1\t0.0001"; for(i=1;i<=150;i++) print "0.5\t1.0"}' > ErrQ_Q94.txt

B="-r 10 -t 1 -s 1 -seq SE -qs 30 -f fq"

expect_fail "no reference"                 -l 100 $B
expect_fail "missing reference file"       -i nofile.fa -l 100 $B
expect_fail "no -r or -c"                  -i ${IN} -l 100 -t 1 -s 1 -seq SE -qs 30 -f fq
expect_fail "no length option"             -i ${IN} $B
expect_fail "negative -l"                  -i ${IN} -l -5 $B
expect_fail "-l and -lf"                   -i ${IN} -l 100 -lf ${LF} $B
expect_fail "-l and -ld"                   -i ${IN} -l 100 -ld Norm,80,20 $B
expect_fail "-lf and -ld"                  -i ${IN} -lf ${LF} -ld Norm,80,20 $B
expect_fail "unknown -ld"                  -i ${IN} -ld Foo,1,2 $B
expect_fail "-ld missing parameters"       -i ${IN} -ld Norm $B
expect_fail "-ld too many parameters"      -i ${IN} -ld Pois,60,3 $B
expect_fail "-ld negative SD"              -i ${IN} -ld Norm,80,-5 $B
expect_fail "-ld Uni min above max"        -i ${IN} -ld Uni,180,40 $B
MSG="gives no fragment of at least 30" expect_fail "-ld Uni all below -ll" -i ${IN} -ld Uni,20,29 $B
expect_fail "-lf file missing"             -i ${IN} -lf nofile.txt $B
expect_fail "-lf missing column"           -i ${IN} -lf ErrLF_MissingColumn.txt $B
expect_fail "-lf not cumulative"           -i ${IN} -lf ErrLF_Decreasing.txt $B
expect_fail "-lf too many lines"           -i ${IN} -lf ErrLF_TooLong.txt $B
# negative lengths used to loop for ever, and atoi/atol read "-1" and "abc" as numbers
printf '%s\t1\n' -40 > ErrLF_Negative.txt
printf '40\tabc\n80\t1\n' > ErrLF_BadFreq.txt
MSG="only negative lengths" expect_fail "-ld of negative lengths" -i ${IN} -ld Norm,-100,1 $B
MSG="must be a positive integer" expect_fail "-lf negative length" -i ${IN} -lf ErrLF_Negative.txt $B
MSG="must be a number from 0 to 1" expect_fail "-lf frequency not a number" -i ${IN} -lf ErrLF_BadFreq.txt $B
MSG="use integers above 0" expect_fail "-r -1"            -i ${IN} -l 100 -r -1 -t 1 -s 1 -seq SE -qs 30 -f fq
MSG="must be an integer" expect_fail "-r abc"             -i ${IN} -l 100 -r abc -t 1 -s 1 -seq SE -qs 30 -f fq
MSG="must be an integer" expect_fail "-r 10x"             -i ${IN} -l 100 -r 10x -t 1 -s 1 -seq SE -qs 30 -f fq
MSG="must be a number" expect_fail "-c abc"               -i ${IN} -l 100 -c abc -t 1 -s 1 -seq SE -qs 30 -f fq
MSG="from 1 to 1000" expect_fail "-t 0"                   -i ${IN} -l 100 -r 10 -t 0 -s 1 -seq SE -qs 30 -f fq
MSG="must be an integer" expect_fail "-l 50.5"            -i ${IN} -l 50.5 $B
MSG="use integers above 0" expect_fail "-cl 0"            -i ${IN} -l 100 -cl 0 $B
MSG="must be above 0" expect_fail "-bl 0"                 -i ${IN} -l 100 -bl 0 $B
# adapters and poly-X fill the reads up to the read cycle length, which whole fragments do not have
# (fasta output, or -qs without -cl); they used to be added to some fragments, and -p crashed
MSG="fasta output has the whole fragments" expect_fail "-a1 with fasta output"    -i ${IN} -ld Uni,30,150 -seq SE -r 50 -f fa -a1 AAAAAAAAAACCCCC -o ${OUT}
MSG="give the read cycle length with -cl" expect_fail "-p with -qs and no -cl"    -i ${IN} -ld Uni,30,150 -seq SE -r 50 -f fq -qs 30 -p G -o ${OUT}
MSG="give the read cycle length with -cl" expect_fail "-a2 with -qs and no -cl"   -i ${IN} -l 100 -seq PE -r 50 -f fq -qs 30 -a1 AAAA -a2 CCCC -o ${OUT}
MSG="must be an integer" expect_fail "-v snp"            -i ${IN} -l 100 -v snp $B
MSG="from 0 to 1" expect_fail "-mr 2"                     -i ${IN} -l 100 -mr 2 $B
MSG="from 1" expect_fail "-g 0"                           -i ${IN} -l 100 -mr 0.001 -g 0 $B
MSG="must be an integer" expect_fail "-id a"              -i ${IN} -l 100 -vcf ../../data/variants/mt_snp_diploid.vcf.gz -id a $B
MSG="decreases (0.3 after 0.6)" expect_fail "-q1 not cumulative" -i ${IN} -l 50 -r 10 -t 1 -s 1 -seq SE -f fq -q1 ErrQ_Decreasing.txt
MSG="shorter than 20 nt are discarded" expect_fail "-q1 with 10 cycles" -i ${IN} -l 50 -r 10 -t 1 -s 1 -seq SE -f fq -q1 ErrQ_TenCycles.txt
MSG="shorter than 20 nt are discarded" expect_fail "-cl below 20" -i ${IN} -l 100 -cl 15 $B
MSG="it must have 2 + 5 x" expect_fail "-q1 wrong number of lines" -i ${IN} -l 50 -r 10 -t 1 -s 1 -seq SE -f fq -q1 ErrQ_LineCount.txt
MSG="does not reach 1" expect_fail "-q1 line not reaching 1" -i ${IN} -l 50 -r 10 -t 1 -s 1 -seq SE -f fq -q1 ErrQ_NotOne.txt
MSG="Line 9 of the quality profile 'ErrQ_EmptyLine.txt' is empty" expect_fail "-q1 with an empty line" -i ${IN} -l 50 -r 10 -t 1 -s 1 -seq SE -f fq -q1 ErrQ_EmptyLine.txt
MSG="integers from 0 to 93" expect_fail "-q1 with quality 94" -i ${IN} -l 50 -r 10 -t 1 -s 1 -seq SE -f fq -q1 ErrQ_Q94.txt
expect_fail "unknown -m"                   -i ${IN} -l 100 -m Foo,1 $B
expect_fail "-m too few numbers"            -i ${IN} -l 100 -m Illumina,0.024,0.36 $B
expect_fail "-m too many numbers"           -i ${IN} -l 100 -m Illumina,0.024,0.36,0.68,0.0097,5 $B
expect_fail "-m not a number"               -i ${IN} -l 100 -m Illumina,0.024,abc,0.68,0.0097 $B
MSG="Lambda must be above 0 and at most 1" expect_fail "-m Lambda above 1" -i ${IN} -l 100 -m Illumina,0.04,2.2475,0.0432,0.0194 $B
MSG="Lambda must be above 0 and at most 1" expect_fail "-m Lambda of 0" -i ${IN} -l 100 -m Roche454,0.04,0,0.68,0.0097 $B
MSG="nv must be between 0 and 1" expect_fail "-m negative nv" -i ${IN} -l 100 -m Illumina,-0.1,0.36,0.68,0.0097 $B
MSG="Delta_s must be between 0 and 1" expect_fail "-m Delta_s above 1" -i ${IN} -l 100 -m Illumina,0.024,0.36,1.5,0.0097 $B
expect_fail "-indel too few numbers"        -i ${IN} -l 100 -indel 0.05,0.1 $B
expect_fail "-indel not a number"           -i ${IN} -l 100 -indel 0.05,0.1,0.1,0.2x $B
# InsProb 1 used to insert for ever; the rates and length parameters are probabilities
MSG="InsProb must be between 0 and 1" expect_fail "-indel InsProb above 1" -i ${IN} -l 100 -indel 1.5,0,0.5,0 $B
MSG="DelProb must be between 0 and 1" expect_fail "-indel DelProb above 1" -i ${IN} -l 100 -indel 0,1.5,0,0.5 $B
MSG="InsParam must be between 0 and 1" expect_fail "-indel InsParam above 1" -i ${IN} -l 100 -indel 0.05,0,1.5,0 $B
MSG="DelParam must be between 0 and 1" expect_fail "-indel DelParam negative" -i ${IN} -l 100 -indel 0,0.1,0,-1 $B
expect_fail "-m Roche454 and -mf"           -i ${IN} -l 100 -m Roche454,0.024,0.36,0.68,0.0097 -mf ../../data/damage/misincorporation.txt.gz $B
# a -mf file is 8 blocks of the same number of lines of four frequencies; others used to be read
# out of order, or past the end of the array
# (gzip -dc, not zcat, which on macOS reads only .Z files; awk, as BSD sed has no \t)
gzip -dc ../../data/damage/misincorporation.txt.gz | head -n 119 > ErrMF_Lines.txt
gzip -dc ../../data/damage/misincorporation.txt.gz | awk 'NR==5{print "0.9\tx"; next} {print}' > ErrMF_Line.txt
MSG="not 8 blocks" expect_fail "-mf not 8 blocks of lines"   -i ${IN} -l 100 -mf ErrMF_Lines.txt $B
MSG="needs four frequencies" expect_fail "-mf line without four numbers" -i ${IN} -l 100 -mf ErrMF_Line.txt $B
# the frequencies are cumulative, from 0 to 1 and ending with 1; 1.5, -1, 0, 0 used to be accepted
gzip -dc ../../data/damage/misincorporation.txt.gz | awk 'NR==5{print "1.5\t-1\t0\t0"; next} {print}' > ErrMF_Range.txt
gzip -dc ../../data/damage/misincorporation.txt.gz | awk 'NR==5{print "0.8\t0.3\t0.9\t1"; next} {print}' > ErrMF_Decreasing.txt
MSG="must be from 0 to 1, not 1.5" expect_fail "-mf frequency above 1" -i ${IN} -l 100 -mf ErrMF_Range.txt $B
MSG="decreases (0.3 after 0.8)" expect_fail "-mf decreasing frequencies" -i ${IN} -l 100 -mf ErrMF_Decreasing.txt $B
PRG=${AMP:-../../amplicon} MSG="must be from 0 to 1, not 1.5" expect_fail "amplicon -mf frequency above 1" -a ../../data/amplicon/amplicon_in.fq.gz -f fq -mf ErrMF_Range.txt
# -m3 and -Dumpm3 have been removed; they say how to convert a metaDMG matrix instead
MSG="MetaMisConvert" expect_fail "-m3 removed"     -i ${IN} -l 100 -m3 matrix.bdamage.gz $B
MSG="MetaMisConvert" expect_fail "-Dumpm3 removed" -i ${IN} -l 100 -Dumpm3 dump $B
expect_fail "-chr with -bed"                -i ${IN} -l 100 -chr MT -bed ErrNo.bed $B
expect_fail "output name too long"         -i ${IN} -l 100 -v 1 -DumpVar $(printf 'a%.0s' $(seq 1 4200)) $B
printf '>allN\n%s\n' $(printf 'N%.0s' $(seq 1 200)) > ErrAllN.fa
expect_fail "-v on a reference of only N"   -i ErrAllN.fa -l 50 -v 5 $B
# a reference of only N gives no read; the threads used to draw fragments for ever. They stop now
# (the output files are already open then, so they are left, empty).
${PRG} -i ErrAllN.fa -l 50 -o ${OUT} $B > /dev/null 2> ${OUT}.log.txt
e=$?
if [ $e -ne 1 ] || ! grep -qF "No read in" ${OUT}.log.txt; then
    echo "FAILED  reference of only N: exit $e"; fails=$((fails+1))
else
    echo "OK      reference of only N"
fi
# a distribution that (almost) never reaches -ll: stops instead of drawing for ever
for LD in Exp,1 Norm,10,1; do
    ${PRG} -i ${IN} -ld $LD -o ${OUT} $B > /dev/null 2> ${OUT}.log.txt
    e=$?
    if [ $e -ne 1 ] || ! grep -qF "No fragment of at least 30" ${OUT}.log.txt; then
        echo "FAILED  -ld $LD below -ll: exit $e"; fails=$((fails+1))
    else
        echo "OK      -ld $LD below -ll"
    fi
done
expect_fail "-cl longer than -q1 profile"   -i ${IN} -l 100 -r 10 -t 1 -s 1 -seq SE -q1 ../../data/quality/acc_freq_l150_r1.txt.gz -cl 300 -f fq
expect_fail "unknown -seq"                 -i ${IN} -l 100 -r 10 -t 1 -s 1 -seq XX -qs 30 -f fq
expect_fail "unknown -f"                   -i ${IN} -l 100 -r 10 -t 1 -s 1 -seq SE -qs 30 -f xyz
expect_fail "fq without quality profile"   -i ${IN} -l 100 -r 10 -t 1 -s 1 -seq SE -f fq
expect_fail "unknown option"               -i ${IN} -l 100 --nosuchoption $B
# bed regions; the chromosome of ${IN} is 3187112 bp long
CHR=NZ_CP029543.1
printf '%s\t3187200\t3187300\n' $CHR > ErrBed_PastEnd.bed
printf '%s\t300\t200\n' $CHR > ErrBed_Inverted.bed
printf '%s\tabc\t200\n' $CHR > ErrBed_NotNumber.bed
MSG="starts after the end" expect_fail "-bed region past the chromosome end" -i ${IN} -l 100 -bed ErrBed_PastEnd.bed $B
MSG="must be 0 or more and below the end" expect_fail "-bed region with start after end" -i ${IN} -l 100 -bed ErrBed_Inverted.bed $B
MSG="is not <chromosome> <start> <end>" expect_fail "-bed line without numbers" -i ${IN} -l 100 -bed ErrBed_NotNumber.bed $B
MSG="is not <chromosome> <start> <end>" expect_fail "-bed-complement line without numbers" -i ${IN} -l 100 -bed-complement ErrBed_NotNumber.bed $B
BED=../../data/variants/mt_capture.bed.gz
VCF=../../data/variants/mt_snp_diploid.vcf.gz
expect_fail "-flanking with -bed"           -i ${IN} -l 100 -bed ${BED} -flanking 30 $B
expect_fail "-flanking with -bed-complement" -i ${IN} -l 100 -bed-complement ${BED} -flanking 30 $B
expect_fail "-flanking without -vcf"        -i ${IN} -l 100 -flanking 30 $B
expect_fail "-flanking below -1"            -i ${IN} -l 100 -vcf ${VCF} -id 0 -flanking -2 $B
expect_fail "old option -fl"                -i ${IN} -l 100 -vcf ${VCF} -id 0 -fl 30 $B
expect_fail "old option --capture"          -i ${IN} -l 100 -vcf ${VCF} -id 0 --capture $B
expect_fail "old option -linkage"           -i ${IN} -l 100 -vcf ${VCF} -id 0 -linkage $B
MTREF=../../data/reference/hg19_mt_sub.fa.gz
expect_fail "-vcf -id past the samples"     -i ${MTREF} -l 40 -vcf ${VCF} -id 7 $B
expect_fail "-vcf -id -1"                   -i ${MTREF} -l 40 -vcf ${VCF} -id -1 $B
expect_fail "-vcf without -id or -name"     -i ${MTREF} -l 40 -vcf ${VCF} $B
expect_fail "-vcf -name not in the file"    -i ${MTREF} -l 40 -vcf ${VCF} -name nobody $B
expect_fail "old option -incl"              -i ${IN} -l 100 -incl ${BED} $B
expect_fail "old option -excl"              -i ${IN} -l 100 -excl ${BED} $B

# no arguments prints the help page and is an error; asking for help is not
${PRG} > /dev/null 2>&1
e=$?
if [ $e -ne 0 ] && [ $e -lt 128 ]; then
    echo "OK      no arguments exits $e"
else
    echo "FAILED  no arguments: exit $e"; fails=$((fails+1))
fi
for opt in -h --help; do
    if ${PRG} $opt > /dev/null 2>&1; then
        echo "OK      $opt exits 0"
    else
        echo "FAILED  $opt: exit $?"; fails=$((fails+1))
    fi
done

# paired-end reads need both adapters or neither; -a1 alone used to crash ngsngs
MSG="need both adapters" expect_fail "-seq PE with -a1 only" -i ${IN} -r 10 -l 80 -seq PE -qs 40 -cl 100 -a1 AGATCGGAAG -f fq
MSG="need both adapters" expect_fail "-seq PE with -a2 only" -i ${IN} -r 10 -l 80 -seq PE -qs 40 -cl 100 -a2 AGATCGGAAG -f fq

# -dup is 1, 2 or 4 reads per molecule of -m Illumina; other values and -dup without -m Illumina used
# to be accepted without a word
MI="-m Illumina,0.024,0.36,0.68,0.0097"
MSG="must be 1, 2 or 4" expect_fail "-dup 3"                 -i ${IN} -r 10 -l 80 -seq SE -qs 40 -f fq ${MI} -dup 3
MSG="must be 1, 2 or 4" expect_fail "-dup 0"                 -i ${IN} -r 10 -l 80 -seq SE -qs 40 -f fq ${MI} -dup 0
MSG="must be 1, 2 or 4" expect_fail "-dup not a number"      -i ${IN} -r 10 -l 80 -seq SE -qs 40 -f fq ${MI} -dup abc
MSG="is for -m Illumina" expect_fail "-dup without -m"       -i ${IN} -r 10 -l 80 -seq SE -qs 40 -f fq -dup 2
MSG="is for -m Illumina" expect_fail "-dup with -m Roche454" -i ${IN} -r 10 -l 80 -seq SE -qs 40 -f fq -m Roche454,0.024,0.36,0.68,0.0097 -dup 2

# and with -m Illumina, -dup 1, 2 and 4 give that many reads per molecule
for d in 1 2 4; do
    rm -f ${OUT}.*
    ${PRG} -i ${IN} -r 1000 -l 80 -cl 80 -seq SE -qs 40 -f fq ${MI} -dup $d -s 1 -o ${OUT} > /dev/null 2>&1
    n=$(awk 'NR % 4 == 1' ${OUT}.fq | sed 's/_mod.*//' | sort | uniq -c | awk -v d=$d '$1 != d' | wc -l)
    if [ $? -ne 0 ] || [ ! -s ${OUT}.fq ] || [ "$n" -ne 0 ]; then
        echo "FAILED  -dup $d: $n molecules without $d reads"; fails=$((fails+1))
    else
        echo "OK      -dup $d: $d reads per molecule"
    fi
done

# -r is exact with -dup: the duplicates of the last molecule used to go past it (-r 1 -dup 4 gave 4 reads)
for r in 1 5; do for seq in SE PE; do
    rm -f ${OUT}.* ${OUT}_*
    ${PRG} -i ${IN} -r $r -l 80 -cl 80 -seq $seq -qs 40 -f fq ${MI} -dup 4 -s 1 -o ${OUT} > /dev/null 2>&1
    f=${OUT}.fq; [ $seq = PE ] && f=${OUT}_R1.fq
    n=$(awk 'NR % 4 == 1' $f 2>/dev/null | wc -l)
    if [ "$n" -ne $r ]; then
        echo "FAILED  -r $r -dup 4 $seq: $n reads"; fails=$((fails+1))
    else
        echo "OK      -r $r -dup 4 $seq: $r reads"
    fi
done; done

# a sequence name too long for the read names of sam/bam/cram (254 characters) used to lose the
# records with only "[E::bam_set1] Query name too long"; now it stops before any output
awk 'BEGIN{n=""; for(i=0;i<230;i++) n=n"c"; print ">"n; for(i=0;i<40;i++) print "ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGT"}' > ErrLongName.fa
MSG="but sam, bam and cram allow 254" expect_fail "sequence name too long for sam" -i ErrLongName.fa -r 2 -l 100 -t 1 -s 1 -seq SE -qs 30 -f bam

# a write error seen only when the output is closed (here a file size limit) used to give exit status 0
for f in bam fq.gz; do
    rm -f ${OUT}.*
    e=$( (trap '' XFSZ; ulimit -f 1; ${PRG} -i ${IN} -r 200 -l 100 -t 1 -s 1 -seq SE -qs 30 -f $f -o ${OUT} > /dev/null 2>&1; echo $?) )
    if [ "$e" != 1 ]; then
        echo "FAILED  write error with -f $f: exit $e"; fails=$((fails+1))
    else
        echo "OK      write error with -f $f: exit 1"
    fi
done

# an option at the end of the command line without its value used to crash both programs
for cmd in "${PRG} -i ${IN} -seq SE -r" "${PRG} -i ${IN} -seq SE -r 10 -o" "${AMP:-../../amplicon} -a ../../data/amplicon/amplicon_in.fq.gz -f"; do
    ${cmd} > /dev/null 2> ${OUT}.log.txt
    e=$?
    if [ $e -eq 0 ] || [ $e -ge 128 ] || ! grep -qF "needs a value" ${OUT}.log.txt; then
        echo "FAILED  option without a value ($cmd): exit $e"; fails=$((fails+1))
    else
        echo "OK      option without a value: ${cmd##* }"
    fi
done

# amplicon takes the same -m and -indel as ngsngs
AMP=${AMP:-../../amplicon}
AIN=../../data/amplicon/amplicon_in.fq.gz
PRG=${AMP} expect_fail "amplicon -m without numbers"     -a ${AIN} -f fq -m Illumina
PRG=${AMP} expect_fail "amplicon unknown -m"             -a ${AIN} -f fq -m Foo,0.024,0.36,0.68,0.0097
PRG=${AMP} expect_fail "amplicon -m too few numbers"     -a ${AIN} -f fq -m Illumina,0.024,0.36
PRG=${AMP} MSG="Lambda must be above 0 and at most 1" expect_fail "amplicon -m Lambda above 1" -a ${AIN} -f fq -m Illumina,0.04,2.2475,0.0432,0.0194
PRG=${AMP} expect_fail "amplicon -indel too few numbers" -a ${AIN} -f fq -indel 0.05,0.1
PRG=${AMP} MSG="InsProb must be between 0 and 1" expect_fail "amplicon -indel InsProb above 1" -a ${AIN} -f fq -indel 1.5,0,0.5,0
# -t 0, a negative number or no number used to crash amplicon (division by zero, abort)
for t in 0 -2 abc; do
    PRG=${AMP} MSG="must be a number of threads" expect_fail "amplicon -t $t" -a ${AIN} -f fq -t $t
done

# a read longer than the quality profile (-q) used to crash amplicon; it is an error now. The error
# comes at that read, so the output file is there: only the exit status and the message are checked
Q1=../../data/quality/acc_freq_l150_r1.txt.gz
awk 'BEGIN{print ">long"; s=""; for(i=0;i<200;i++) s=s substr("ACGT",i%4+1,1); print s}' > ErrLongRead.fa
${AMP} -a ErrLongRead.fa -q ${Q1} -f fq -o ${OUT} > /dev/null 2> ${OUT}.log.txt
e=$?
if [ $e -eq 0 ] || [ $e -ge 128 ] || ! grep -qF "longer than the 150 cycles of the quality profile" ${OUT}.log.txt; then
    echo "FAILED  amplicon read longer than the quality profile: exit $e"; fails=$((fails+1))
else
    echo "OK      amplicon read longer than the quality profile"
fi

# a quality profile must have a quality on line 1 for each column of the lines of the cycles
{
    printf '10\t20\t40\n0.1\t0.01\t0.0001\n'
    for b in 1 2 3 4 5; do for i in $(seq 1 30); do printf '0.5\t1.0\n'; done; done
} > ErrQualColumns.txt
MSG="qualities on line 1" expect_fail "quality profile with more qualities than columns" -i ${IN} -r 10 -l 50 -seq SE -q1 ErrQualColumns.txt -f fq
rm -f ErrQualColumns.txt

# -qs is written as the character 33+q: above 93 it was not a fastq or sam quality (94 gave DEL, 127),
# and a negative -qs crashed ngsngs
for q in 0 94 -5 abc; do
    MSG="from 1 to 93" expect_fail "-qs $q" -i ${IN} -r 10 -l 50 -t 1 -s 1 -seq SE -qs $q -f fq
done
# fasta to fastq needs -q or -qs (it used to stop with "Conflicting parameters with both")
PRG=${AMP:-../../amplicon} MSG="Fasta input has no qualities" expect_fail "amplicon fasta to fastq without qualities" -a ../../data/amplicon/amplicon_in.fa.gz -f fq
# fasta and fastq to sam/bam: unmapped records (it used to fail with "Error writing header")
for in in fa fq; do
    rm -f ${OUT}.*
    ${AMP:-../../amplicon} -a ../../data/amplicon/amplicon_in.${in}.gz -f bam -s 1 $( [ $in = fa ] && echo "-qs 30" ) -o ${OUT} > /dev/null 2>&1
    e=$?
    n=$(samtools view -c -f 4 ${OUT}.bam 2>/dev/null)
    q=$(samtools view ${OUT}.bam 2>/dev/null | awk -F '\t' '$11 !~ /^[?I]+$/' | wc -l)
    if [ $e -ne 0 ] || [ "$n" != 1000 ] || [ "$q" -ne 0 ]; then
        echo "FAILED  amplicon ${in} to bam: exit $e, $n unmapped records, $q with other qualities"; fails=$((fails+1))
    else
        echo "OK      amplicon ${in} to bam: 1000 unmapped records"
    fi
done
PRG=${AMP:-../../amplicon} MSG="from 1 to 93" expect_fail "amplicon -qs 94" -a ../../data/amplicon/amplicon_in.fa.gz -f fq -qs 94

# without -cl, -q1 sets the read length of both reads; a -q2 with fewer cycles used to crash (or stop
# in the middle of the run, with empty output files)
for r in 1 2; do
    gzip -dc ../../data/quality/acc_freq_l150_r${r}.txt.gz | awk -v n=$((r==1 ? 50 : 30)) 'NR<=2{print; next} {if((NR-3)%150 < n) print}' > ErrQ_Cycles${r}.txt
done
MSG="give -cl 30 or less" expect_fail "-q2 with fewer cycles than -q1" -i ${IN} -r 10 -l 100 -t 1 -s 1 -seq PE -q1 ErrQ_Cycles1.txt -q2 ErrQ_Cycles2.txt -f fq
rm -f ErrQ_Cycles1.txt ErrQ_Cycles2.txt

rm -f ${OUT}.* ${OUT}_*

if [ $fails -ne 0 ]; then
    echo "$fails invalid input(s) not rejected"
    exit 1
fi
