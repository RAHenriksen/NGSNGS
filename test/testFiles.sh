#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

PRG=../../ngsngs
IN=../../data/reference/mycobacterium_leprae.fa.gz
LF=../../data/length/size_dist.txt.gz
Q1=../../data/quality/acc_freq_l150_r1.txt.gz
Q2=../../data/quality/acc_freq_l150_r2.txt.gz
A1=AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG
A2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT
MF=../../data/damage/misincorporation.txt.gz
VCFDIR=../../data/variants
VCFIN=../../data/reference/hg19_mt_sub.fa.gz
BEDIN=../../data/variants/mt_capture.bed.gz
VCFFILE=../../data/variants/mt_snp_diploid.vcf.gz 

# Function to handle errors
handle_error() {
    if [ $? -ne 0 ]; then
        echo "Error: A segmentation fault or other error occurred. Exiting."
        exit 1
    fi
}

echo "---------------------------------------------------------------------------------------------------------------"
echo "------------------------------------------- Testing NGSNGS examples -------------------------------------------"
echo "---------------------------------------------------------------------------------------------------------------"
echo " "

echo "---------------------------------------------------------------------------------------------------------------"
echo "--------------------------------- I) Testing file format (-f) and compression----------------------------------"
echo "---------------------------------------------------------------------------------------------------------------"
echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "1) Testing Single-end, length file, reads, sampling threads, sequencing error, sam,bam,cram"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 5643 -lf ${LF} -seq SE -q1 ${Q1} -f sam -o MycoBactSamSEOut
handle_error
${PRG} -i ${IN} -r 1000 -t 1 -s 5643 -lf ${LF} -seq SE -q1 ${Q1} -f bam -o MycoBactBamSEOut
handle_error
${PRG} -i ${IN} -r 1000 -t 1 -s 5643 -lf ${LF} -seq SE -q1 ${Q1} -f cram -o MycoBactCramSEOut
handle_error

# Check file sizes and ordering
sam_size=$(wc -c < MycoBactSamSEOut.sam | tr -d " ")
bam_size=$(wc -c < MycoBactBamSEOut.bam | tr -d " ")
cram_size=$(wc -c < MycoBactCramSEOut.cram | tr -d " ")
echo " "
if [ "$sam_size" -gt "$bam_size" ] && [ "$bam_size" -gt "$cram_size" ]; then
    echo "File sizes are in correct order: sam ("${sam_size}") > bam ("${bam_size}") > cram ("${cram_size}")"
else
    echo "File sizes are in incorrect order: sam ("${sam_size}") & bam ("${bam_size}") & cram ("${cram_size}")"; exit 1;
fi

samtools view MycoBactSamSEOut.sam > SamSE.txt
handle_error
samtools view MycoBactBamSEOut.bam > BamSE.txt
handle_error

SamMD5=$(md5sum SamSE.txt|cut -f1 -d ' ')
BamMD5=$(md5sum BamSE.txt|cut -f1 -d ' ')

if [ "$SamMD5" != "$BamMD5" ]; then
    echo "The decompression, or mate information differs from sam to bam"; exit 1;
fi


echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "2) Testing sequence alignment map format specific information for paired-end information"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 81 -lf ${LF} -seq PE -qs 40 -f bam -o MycoBactBamPEOut
handle_error
${PRG} -i ${IN} -r 1000 -t 1 -s 314 -lf ${LF} -seq PE -qs 40 -na -f bam -o MycoBactBamPEOutNa
handle_error

samtools view MycoBactBamPEOut.bam > BamPE.txt
handle_error
samtools view MycoBactBamPEOutNa.bam > BamPEna.txt
handle_error

# -na writes unmapped pairs: flags 77 and 141, POS and PNEXT 0, CIGAR '*'. The records must be valid
# SAM text (htslib refuses a negative POS there), and samtools fastq must find read 1 and 2 of each pair
samtools view -h MycoBactBamPEOutNa.bam | samtools view -c - > NaCount.txt
handle_error
awk -F'\t' '!(($2 == 77 || $2 == 141) && $4 == 0 && $6 == "*" && $8 == 0 && $9 == 0) { bad++ } END { exit bad > 0 }' BamPEna.txt
if [ $? -ne 0 ] || [ "$(cat NaCount.txt)" -ne 2000 ]; then
    echo "The -na records are not unmapped pairs with POS and PNEXT 0"; exit 1;
fi
samtools fastq -1 NaR1.fq -2 NaR2.fq -0 NaOther.fq -s NaSingle.fq MycoBactBamPEOutNa.bam 2>/dev/null
if [ $(wc -l < NaR1.fq) -ne 4000 ] || [ $(wc -l < NaR2.fq) -ne 4000 ] || [ -s NaOther.fq ] || [ -s NaSingle.fq ]; then
    echo "samtools fastq does not find the 1000 pairs of the -na output"; exit 1;
fi

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "3) Testing fastq compression"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 22 -l 100 -seq SE -qs 20 -f fq -o MycoBactFqout
handle_error
${PRG} -i ${IN} -r 1000 -t 1 -s 22 -l 100 -seq SE -qs 20 -f fq.gz -o MycoBactFqGzout
handle_error
# Check file sizes and ordering
fq_size=$(wc -c < MycoBactFqout.fq | tr -d " ")
fqgz_size=$(wc -c < MycoBactFqGzout.fq.gz | tr -d " ")

echo " "
if [ "$fq_size" -gt "$fqgz_size" ]; then
    echo "Fastq file sizes are in correct order: fq ("${fq_size}") > fq.gz ("${fqgz_size}")"
else
    echo "Fastq file sizes are in incorrect order: fq ("${fq_size}") < fq.gz ("${fqgz_size}")"; exit 1;
fi
# same seed, so the unpacked fq.gz must equal the fq (the gz bytes depend on zlib/libdeflate)
if ! gzip -dc MycoBactFqGzout.fq.gz | cmp -s - MycoBactFqout.fq; then
    echo "The content of MycoBactFqGzout.fq.gz differs from MycoBactFqout.fq"; exit 1;
fi

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "--------------------------------------- II) Testing simulation options ----------------------------------------"
echo "---------------------------------------------------------------------------------------------------------------"

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "1) Testing Paired-end, fixed length, coverage, no sequencing error, adapters, sampling threads, fq"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -c 1 -t 1 -s 1 -l 100 -seq PE -ne -a1 ${A1} -a2 ${A2} -q1 ${Q1} -q2 ${Q2} -f fq -o MycoBactFqPEOut
handle_error

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "3) Testing Single-end, fixed length, reads, sequencing error, adapters, poly-G tail"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 70 -seq SE -q1 ${Q1} -a1 ${A1} -p G -f fq -o MycoBactFqSEPolyOut
handle_error

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "4) Testing Single-end, fixed length greater than error profile, reads, cycle length"
echo "---------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 200 -seq SE -q1 ${Q1} -cl 90 -f fq -o MycoBactFqSEClOut
handle_error

Mean_read_length=$(awk '{if(NR%4==2) {count++; bases += length} } END{print bases/count}' MycoBactFqSEClOut.fq)
if [ $Mean_read_length -ne 90 ]; then 
echo "Warning the mean read length isn't in accorandance with the cycle length"; exit 1;
fi

echo "---------------------------------------------------------------------------------------------------------------"
echo "------------ IV) Testing MD tags to ensure accurate flags and position with- or without deamination -----------"
echo "---------------------------------------------------------------------------------------------------------------"

echo " "
echo "-----------------------------------------------------------------------------------------------------------------------"
echo "1) Testing single-end alignments with cycle length below fragment length with deamination and position in terms of MD:Z"
echo "-----------------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 1000 -seq SE -q1 ${Q1} -m Illumina,0.024,0.36,0.68,0.0097 -f bam -o L1000SEDeamin
handle_error

samtools sort -n L1000SEDeamin.bam -o L1000SEDeaminSort.bam;samtools calmd -@ 10 -r -b L1000SEDeaminSort.bam ${IN} > L1000SEDeaminSortMD.bam
handle_error

MDcheck1=$(samtools view L1000SEDeaminSortMD.bam |cut -f14|awk '{ md_index = index($0, "MD:Z:"); md_substr = substr($0, md_index + 5); md_length = length(md_substr); if (md_length > 60) print 0; else print 1}'|awk '{sum += $1} END {print sum}')

if [ $MDcheck1 -ne 1000 ]; then 
    echo "Warning issue with MD tag above 60 characters for some reads, suggesting wrong positions stored within bam with MD tag sum value " $MDcheck1; exit 1;
fi

samtools view L1000SEDeamin.bam > L1000SEDeamin.txt
handle_error

echo " "
echo "-----------------------------------------------------------------------------------------------------------------------"
echo "2) Testing paired-end alignments with cycle length above fragment length with deamination and position in terms of MD:Z"
echo "-----------------------------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 1 -l 1000 -seq PE -q1 ${Q1} -q2 ${Q2} -m Illumina,0.024,0.36,0.68,0.0097 -f bam -o L1000PEDeamin
handle_error

samtools sort -n L1000PEDeamin.bam -o L1000PEDeaminSort.bam;samtools calmd -@ 10 -r -b L1000PEDeaminSort.bam ${IN} > L1000PEDeaminSortMD.bam
handle_error

MDcheck2=$(samtools view L1000PEDeaminSortMD.bam |cut -f14|awk '{ md_index = index($0, "MD:Z:"); md_substr = substr($0, md_index + 5); md_length = length(md_substr); if (md_length > 60) print 0; else print 1}'|awk '{sum += $1} END {print sum}')

if [ $MDcheck2 -ne 2000 ]; then 
    echo "Warning issue with MD tag above 60 characters for some reads, suggesting wrong positions stored within bam with MD tag sum value " $MDcheck2; exit 1;
fi

samtools view L1000PEDeamin.bam > L1000PEDeamin.txt
handle_error
echo " "
echo "------------------------------------------------------------------------------------------------"
echo "3) Testing MD:Z for single- and paired-end alignments without deamination and sequencing errors "
echo "------------------------------------------------------------------------------------------------"
${PRG} -i ${IN} -r 1000 -t 1 -s 200 -l 1000 -ne -seq SE -q1 ${Q1} -f bam -o L1000SE
handle_error

samtools sort -n L1000SE.bam -o L1000SESort.bam;samtools calmd -@ 10 -r -b L1000SESort.bam ${IN} > L1000SESortMD.bam
handle_error

#should only have one md tag equal to cycle length if positions are correct as we're not altering any nucleotides
MDcheck3=$(samtools view L1000SESortMD.bam |cut -f14|sort|uniq -c|wc -l)
if [ $MDcheck3 -ne 1 ]; then 
    echo "Warning issue with too many MD tags, suggesting wrong positions stored within bam with no nucleotide alterations" $MDcheck3; exit 1;
fi

samtools view L1000SESortMD.bam > L1000SESortMD.txt
handle_error

${PRG} -i ${IN} -r 1000 -t 1 -s 300 -l 1000 -ne -seq PE -q1 ${Q1} -q2 ${Q2} -f bam -o L1000PE
handle_error

samtools sort -n L1000PE.bam -o L1000PESort.bam;samtools calmd -@ 10 -r -b L1000PESort.bam ${IN} > L1000PESortMD.bam
handle_error

MDcheck4=$(samtools view L1000PESortMD.bam |cut -f14|sort|uniq -c|wc -l)
if [ $MDcheck4 -ne 1 ]; then 
    echo "Warning issue with too many MD tags, suggesting wrong positions stored within bam with no nucleotide alterations" $MDcheck4; exit 1;
fi

samtools view L1000PESortMD.bam > L1000PESortMD.txt
handle_error

# The fragments (1000) are longer than the reads (150): every read starts at the 5' end of its molecule,
# so forward reads start where the fragment starts and reverse reads end where it ends, on both strands,
# the reads of a pair face each other (FR) and are flagged as a proper pair, and TLEN is the fragment
# length, positive for the forward read
for f in L1000SE.bam L1000PE.bam; do
    samtools view $f | awk -F'\t' '
        {
            match($1, /:[0-9]+-[0-9]+_length:/); split(substr($1, RSTART + 1, RLENGTH - 9), b, "-"); beg = b[1]; end = b[2]
            rev = int($2 / 16) % 2; paired = $2 % 2   # FLAG bits 16 and 1, without and(): not in the MacOS awk
            if (rev) { if ($4 + length($10) - 1 != end) bad++ } else if ($4 != beg) bad++
            if (paired && $9 != (rev ? -(end - beg + 1) : end - beg + 1)) bad++
            if (paired && int($2 / 2) % 2 == 0) bad++   # the simulated pairs are proper pairs (FLAG bit 2)
            strand[substr($1, index($1, "_S") + 2, 1)]++
        }
        END { exit (bad > 0 || strand[0] < 100 || strand[1] < 100) }'
    if [ $? -ne 0 ]; then
        echo "The reads of $f are not at the 5' ends of their molecules on both strands"; exit 1;
    fi
done

echo "---------------------------------------------------------------------------------------------------------------"
echo "----------------------- V) Testing different simulation types, circular and capture ----------------------"
echo "---------------------------------------------------------------------------------------------------------------"

echo " "
echo "------------------------------------------------------------------------"
echo "1) Testing single-end capture simulations from provided bed file regions"
echo "------------------------------------------------------------------------"
${PRG} -i ${VCFIN} -r 1000 -t 1 -s 1 -l 100 -seq SE --circular -qs 35 -f fq -o TestMSubCircular
handle_error

# count the reads whose end coordinate passes the end of MT (500 bp), i.e. crossing the breakpoint
# (plain POSIX awk, so it also works with mawk and the macOS awk)
awk '/@.*MT:[0-9]+-[0-9]+_length:[0-9]+/ {
    if (match($0, /MT:[0-9]+-[0-9]+_length:/)) {
        end = substr($0, RSTART, RLENGTH)
        sub(/^MT:[0-9]+-/, "", end)
        sub(/_length:$/, "", end)
        if (end + 0 > 500)
            count++
    }
}
END {print count}' TestMSubCircular.fq > BreakPointReadsMT.txt

echo " "
echo "------------------------------------------------------------------------"
echo "2) Testing single-end capture simulations from provided bed file regions"
echo "------------------------------------------------------------------------"
# -bed uses the regions as they are; widen them by 30 nt on each side (like bedtools slop -b 30),
# which is what the old -incl did by default
gzip -dc ${BEDIN} | awk -v OFS="\t" '{s = $2 - 30; if (s < 0) s = 0; print $1, s, $3 + 30}' > mt_capture_slop30.bed
${PRG} -i ${VCFIN} -r 1000 -t 1 -s 1 -l 100 -seq SE -bed mt_capture_slop30.bed -f fa -o TestMSubCapture
handle_error

ranges=$(grep '>' TestMSubCapture.fa | cut -f4 -d_ | cut -f2 -d: | tr '\n' ' ')

awk -v ranges="$ranges" '
BEGIN {
    # Split the input ranges into an array
    split(ranges, arr, " ");
    for (i in arr) {
        split(arr[i], range, "-");
        start[i] = range[1];
        end[i] = range[2];
    }
    total_overlap_count = 0;
    total_non_overlap_count = 0;
    overlaps = "";
    non_overlaps = "";
    seen_non_overlap_reads = "";
}
{
    # Read start and end positions from the BED file
    bed_start = $2;
    bed_end = $3;
    overlap_found = 0;
    overlap_not_found = 0;

    # Check for overlap with each range
    for (i in start) {
        if (start[i] < bed_end && end[i] > bed_start) {
            overlap_found++;
        }
        else{
            overlap_not_found++;
        }
    }
    
    # If overlap is found
    if (overlap_found > 0) {
        total_overlap_count += overlap_found;
        overlaps = overlaps $1 "\t" bed_start "\t" bed_end "\n";
    } else {
        # If no overlap is found
        total_non_overlap_count += overlap_not_found;
        non_overlaps = non_overlaps $1 "\t" bed_start "\t" bed_end "\n";
    }
}
END {
    # Print the total number of overlaps and non-overlapping reads
    print "Total overlapping reads found for capture:" total_overlap_count > "overlaps.txt";
    print "Total non-overlapping reads found for capture:" total_non_overlap_count > "nonoverlaps.txt";
}' <(gzip -dc ${BEDIN})

echo " "
echo "---------------------------------------------------------------------------"
echo "3) Testing single-end capture simulations masking provided bed file regions"
echo "---------------------------------------------------------------------------"
${PRG} -i ${VCFIN} -r 1000 -t 1 -s 1 -l 100 -seq SE -bed-complement ${BEDIN} -f fa -o TestMSubMaskCapture
handle_error

ranges=$(grep '>' TestMSubMaskCapture.fa | cut -f4 -d_ | cut -f2 -d: | tr '\n' ' ')

awk -v ranges="$ranges" '
BEGIN {
    # Split the input ranges into an array
    split(ranges, arr, " ");
    for (i in arr) {
        split(arr[i], range, "-");
        start[i] = range[1];
        end[i] = range[2];
    }
    total_overlap_count = 0;
    total_non_overlap_count = 0;
    overlaps = "";
    non_overlaps = "";
    seen_non_overlap_reads = "";
}
{
    # Read start and end positions from the BED file
    bed_start = $2;
    bed_end = $3;
    overlap_found = 0;
    overlap_not_found = 0;

    # Check for overlap with each range
    for (i in start) {
        if (start[i] < bed_end && end[i] > bed_start) {
            overlap_found++;
        }
        else{
            overlap_not_found++;
        }
    }
    
    # If overlap is found
    if (overlap_found > 0) {
        total_overlap_count += overlap_found;
        overlaps = overlaps $1 "\t" bed_start "\t" bed_end "\n";
    } else {
        # If no overlap is found
        total_non_overlap_count += overlap_not_found;
        non_overlaps = non_overlaps $1 "\t" bed_start "\t" bed_end "\n";
    }
}
END {
    # Print the total number of overlaps and non-overlapping reads
    print "Total overlapping reads found for masked capture:" total_overlap_count >> "overlaps.txt";
    print "Total non-overlapping reads found for masked capture:" total_non_overlap_count >> "nonoverlaps.txt";
}' <(gzip -dc ${BEDIN})

echo " "
echo "---------------------------------------------------------------------"
echo "4) Testing single-end capture simulations of the regions around the variants of a vcf file"
echo "---------------------------------------------------------------------"
${PRG} -i ${VCFIN} -r 1000 -s 1 -l 100 -seq SE -vcf ${VCFFILE} -id 0 -f fq -qs 40 -ne -flanking 200 -o DiploidFlanking
handle_error
echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "--------------------------------------------------- MD5SUM ----------------------------------------------------"
echo "---------------------------------------------------------------------------------------------------------------"
echo " "
md5sum -c ../TestFiles.md5 || exit 2;
