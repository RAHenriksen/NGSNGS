#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

PRG=../../ngsngs
LF=../../data/length/size_dist.txt.gz
Q1=../../data/quality/acc_freq_l150_r1.txt.gz
Q2=../../data/quality/acc_freq_l150_r2.txt.gz
VCFDIR=../../data/variants
MTREF=../../data/reference/hg19_mt_sub.fa.gz
MYCOREF=../../data/reference/mycobacterium_leprae.fa.gz
# Function to handle errors
# mt_<type>_<ploidy>.vcf.gz -> SNP, Insertion or Deletion (used in the output file names)
vcf_type(){
    case $(basename "$1" "_$2.vcf.gz") in
        mt_snp) echo SNP ;;
        mt_insertion) echo Insertion ;;
        mt_deletion) echo Deletion ;;
        *) echo "unknown VCF $1" >&2; echo unknown ;;
    esac
}

handle_error() {
    if [ $? -ne 0 ]; then
        echo "Error: A segmentation fault or other error occurred. Exiting."
        exit 1
    fi
}

echo "---------------------------------------------------------------------------------------------------------------"
echo "-------------------------------- Testing NGSNGS examples simulating variations --------------------------------"
echo "---------------------------------------------------------------------------------------------------------------"
echo " "

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "-------------------------------- I) Testing genetic- and reference variations ---------------------------------"
echo "---------------------------------------------------------------------------------------------------------------"

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "1) Testing Single-end, simulating genetic variations, SNP, Insertion and deletions from Haploid vcf files, 
         for three indivdiuals with different genotype (represented as 0 1 or 2), homozygous for reference 
         and alternative and heterozygous. The alterede reference genome containing the variants are saved in 
         the HaploidRef*fa file and the simulated data are stored in the HaploidRes*fq."
echo "---------------------------------------------------------------------------------------------------------------"
echo " "
for file in $(ls ${VCFDIR}/mt_*_haploid.vcf.gz); do 
    for indiv in 0 1 2; do 
        Type=$(vcf_type ${file} haploid);
        echo " ";
        echo ${file} Type ${Type} indiv ${indiv}; 
        ../../ngsngs -i ${MTREF} -r 100 -s 1 -l 80 -seq SE -ne -vcf ${file} -id ${indiv} -DumpVCF HaploidRef_${Type}_${indiv} -q1 ${Q1} -chr MT -f fq -o HaploidRes_${Type}_${indiv}    
        handle_error
        #md5sum HaploidRef_${Type}_${indiv}.fa
        #md5sum HaploidRes_${Type}_${indiv}.fq
    done; 
done

echo "---------------------------------------------------------------------------------------------------------------"
echo "2) Testing Single-end, simulating genetic variations, SNP, Insertion and deletions from Diploid vcf files, 
         for three indivdiuals with different genotype (represented as 0 1 or 2), homozygous for reference 
         and alternative and heterozygous The alterede reference genome containing the variants are saved in 
         the DiploidRef*fa file and the simulated data are stored in the DiploidRes*fq."
echo "---------------------------------------------------------------------------------------------------------------"

for file in $(ls ${VCFDIR}/mt_*_diploid.vcf.gz); do 
    for indiv in 0 1 2; do 
        Type=$(vcf_type ${file} diploid);
        echo " ";
        echo ${file} Type ${Type} indiv ${indiv}; 
        ../../ngsngs -i ${MTREF} -r 100 -s 1 -l 80 -seq SE -ne -vcf ${file} -id ${indiv} -DumpVCF DiploidRef_${Type}_${indiv} -q1 ${Q1} -chr MT -f fq -o DiploidRes_${Type}_${indiv}   
        handle_error
        #md5sum DiploidRef_${Type}_${indiv}.fa
        #md5sum DiploidRes_${Type}_${indiv}.fq
    done;
done;

echo "----------------------------------------------------------------------------------------------------------------------------"
echo "3) Testing Single-end, simulating STR insertions, with reference allele larger than 1 and alternative larger than reference."
echo "----------------------------------------------------------------------------------------------------------------------------"

for indiv in 0 1 2; do 
    echo " ";
    ../../ngsngs -i ${MTREF} -r 1000 -t 1 -s 100 -l 150 -ne -chr MT -vcf ${VCFDIR}/mt_str.vcf.gz -qs 30 -seq SE -f fq -o STR_${indiv} -id ${indiv} -DumpVCF STR_internal_${indiv}
    handle_error
    #md5sum STR_internal_${indiv}.fa
    #md5sum STR_${indiv}.fq
done;

for indiv in 0 1 2; do 
    awk '/^>/ {print; next} {print substr($0, 1, 40)}' STR_internal_${indiv}.fa >> GAT_matches.txt 2>&1;
done

awk -v OFS="\t" '{count=gsub(/GAT/, ""); print count}' GAT_matches.txt |  paste GAT_matches.txt - > STR_GAT_Count.txt
rm GAT_matches.txt


echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "4) Testing Single-end, simulating stochastic variations, insertion or deletions, no error, length file "
echo "---------------------------------------------------------------------------------------------------------------"

${PRG} -i ${MYCOREF} -r 1000 -t 1 -s 1 -lf ${LF} -seq SE -ne -indel 0.0,0.05,0.0,0.9 -q1 ${Q1} -DumpIndel DelTmp -f fq -o DelOut
handle_error
${PRG} -i ${MYCOREF} -r 1000 -t 1 -s 1 -lf ${LF} -seq SE -ne -indel 0.05,0.0,0.9,0.0 -q1 ${Q1} -DumpIndel InsTmp -f fq -o InsOut
handle_error

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "5) Testing paired-end with indels: read 1 and read 2 must come from the two ends of the same fragment "
echo "---------------------------------------------------------------------------------------------------------------"

# check_pairs <prefix>: with -ne and no adapters, read 1 and the reverse complement of read 2 are
# the first and last bases of the fragment after the indels, whose length is the last column of
# the -DumpIndel file; where they overlap they must be equal, and both have length min(fragment, -cl)
check_pairs(){
    paste <(awk 'NR%4==2' $1_R1.fq) <(awk 'NR%4==2' $1_R2.fq) <(awk -F'\t' '{print $NF}' $1_dump.txt) | awk -v cl=$2 -v name=$1 '
    function rc(s,  r,i,c){r="";for(i=length(s);i>0;i--){c=substr(s,i,1);r=r (c=="A"?"T":c=="C"?"G":c=="G"?"C":c=="T"?"A":"N")}return r}
    function fits(a,b,L,  k){k=L-length(b); return substr(a,k+1)==substr(b,1,length(a)-k)}
    { a=$1; b=rc($2); L=$3; n=(L<cl)?L:cl
      if(length(a)!=n || length(b)!=n || !(fits(a,b,L) || fits(b,a,L))) bad++ }
    END{ if(NR==0 || bad>0){printf "FAILED  %s: %d of %d pairs do not fit one fragment\n",name,bad,NR; exit 1}
         printf "OK      %s: %d pairs fit one fragment\n",name,NR }'
}
# fragments shorter than the reads (the reads are the whole fragment) and longer (the reads overlap)
${PRG} -i ${MYCOREF} -r 500 -t 1 -s 1 -l 100 -seq PE -ne -qs 30 -cl 150 -indel 0.05,0.05,0.1,0.1 -DumpIndel PairShort_dump -f fq -o PairShort
handle_error
check_pairs PairShort 150 || exit 1
${PRG} -i ${MYCOREF} -r 500 -t 1 -s 1 -l 200 -seq PE -ne -qs 30 -cl 150 -indel 0.05,0.05,0.1,0.1 -DumpIndel PairLong_dump -f fq -o PairLong
handle_error
check_pairs PairLong 150 || exit 1

echo " "
echo "---------------------------------------------------------------------------------------------------------------"
echo "6) Testing a reference with N: reads with more than 5% N are discarded, the others are kept "
echo "---------------------------------------------------------------------------------------------------------------"

# 300 kb of M. leprae with a gap of 300 N every 15 kb and a single N every 997 bp, and the same with A for N
gzip -dc ${MYCOREF} | grep -v '>' | tr -d '\n' | head -c 300000 | awk '{
    print ">gaps"; line=""
    for(i=1;i<=length($0);i++){
        c=substr($0,i,1); p=(i-1)%15000; if((p>=5000 && p<5300) || i%997==0) c="N"
        line=line c; if(length(line)==60){ print line; line="" } }
    if(line!="") print line }' > NRef.fa
awk '/^>/{print; next}{gsub(/N/,"A"); print}' NRef.fa > NoNRef.fa
${PRG} -i NRef.fa -r 20000 -t 1 -s 1 -lf ${LF} -seq SE -ne -qs 30 -f fq -o NRefOut
handle_error
${PRG} -i NoNRef.fa -r 20000 -t 1 -s 1 -lf ${LF} -seq SE -ne -qs 30 -f fq -o NoNRefOut
handle_error
mean_frag(){ awk 'NR%4==1' $1 | sed 's/.*_length:\([0-9]*\)_.*/\1/' | awk '{s+=$1}END{printf "%.2f",s/NR}'; }
awk 'NR%4==2' NRefOut.fq | awk -v m1=$(mean_frag NRefOut.fq) -v m2=$(mean_frag NoNRefOut.fq) '
    { n=gsub(/N/,""); if(n>0) withN++; if(n > 0.05*(length($0)+n)) tooMany++ }
    END{ d=m1-m2; if(d<0) d=-d
         printf "reads with N: %d, with more than 5%% N: %d, mean fragment %s (without N %s)\n",withN,tooMany+0,m1,m2
         if(withN==0 || tooMany>0 || d>0.3){ print "FAILED  reference with N"; exit 1 }
         print "OK      reference with N" }' || exit 1

md5sum -c ../TestVar.md5 || exit 2;
