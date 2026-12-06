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

# Function to handle errors
#for i in {0..2}; do ./ngsngs -i data/reference/hg19_mt_sub.fa.gz -r 1000 -t 1 -s 100 -l 150 -ne -chr MT -vcf ChrMT.vcf -qs 30 -seq SE -f fq -o sample${i} -id ${i} -DumpVCF Abby${i}Test;done
#for i in {0..2}; do awk '/^>/ {print; next} {print substr($0, 1, 40)}' Abby${i}Test.fa;done
md5sum -c ../TestVar.md5 || exit 2;
