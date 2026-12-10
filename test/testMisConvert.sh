#!/bin/bash

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1
# misc/MisConvert must write a mapDamage misincorporation table in the order -mf reads:
# a table made from the rates of data/damage/misincorporation.txt.gz must convert back to that file.

MF=../../data/damage/misincorporation.txt.gz
MISCONVERT=../../misc/MisConvert

echo "--------------------------------------------------------------------------------------------------------------"
echo "---------------------------- Testing misc/MisConvert (mapDamage to -mf) --------------------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

make -s -C ../../misc MisConvert > /dev/null 2>&1 || { echo "FAILED  could not build misc/MisConvert"; exit 1; }

# the -mf file: 8 blocks of N lines (5' A T G C, then 3' A T G C), cumulative probabilities of A T G C.
# mapDamage: per end, strand and position the reference counts A C G T and the counts X>Y; here
# 10^7 of each nucleotide, split over the two strands.
gzip -dc ${MF} | awk -v OFS='\t' '
  { for(i=1;i<=4;i++) cum[NR,i]=$i }
  END{
    N=NR/8; split("A T G C",nt," "); M=10000000
    split("G>A C>T A>G T>C A>C A>T C>G C>A T>G T>A G>C G>T",sub_cols," ")
    print "# synthetic mapDamage table"
    print "Chr","End","Std","Pos","A","C","G","T","Total","G>A","C>T","A>G","T>C","A>C","A>T","C>G","C>A","T>G","T>A","G>C","G>T","A>-","T>-","C>-","G>-","->A","->T","->C","->G","S"
    for(e=0;e<2;e++) for(s=0;s<2;s++) for(pos=1;pos<=N;pos++){
      for(b=1;b<=4;b++){
        row=e*4*N+(b-1)*N+pos
        for(t=1;t<=4;t++) cnt[nt[b]">"nt[t]] = int((cum[row,t]-(t>1?cum[row,t-1]:0))*M/2+0.5)
      }
      line=sprintf("chr1\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d",e?"3p":"5p",s?"-":"+",pos,M/2,M/2,M/2,M/2,2*M)
      for(c=1;c<=12;c++) line=line "\t" cnt[sub_cols[c]]
      print line "\t0\t0\t0\t0\t0\t0\t0\t0\t0"
    }
  }' > MisConvert_mapdamage.txt

${MISCONVERT} -i MisConvert_mapdamage.txt -o MisConvert_out.txt 2> /dev/null || { echo "FAILED  MisConvert exited with an error"; exit 1; }
paste <(gzip -dc ${MF}) MisConvert_out.txt | awk '
  { for(i=1;i<=4;i++){ d=$i-$(i+4); if(d<0) d=-d; if(d>m) m=d } }
  END{ if(NR!=120 || m>1e-5){ printf "FAILED  MisConvert: %d lines, largest difference %g\n",NR,m; exit 1 }
       print "OK      MisConvert writes the order of -mf" }' || exit 1

rm -f MisConvert_mapdamage.txt MisConvert_out.txt

# misc/MetaMisConvert converts the output of metaDMG-cpp print; global_m3_print.txt is
# 'metaDMG-cpp print global_m3.bdamage.gz'. It must give the same -mf file as ngsngs -m3 -Dumpm3.
M3=../../data/damage/global_m3.bdamage.gz
M3PRINT=../../data/damage/global_m3_print.txt
make -s -C ../../misc MetaMisConvert > /dev/null 2>&1 || { echo "FAILED  could not build misc/MetaMisConvert"; exit 1; }
../../misc/MetaMisConvert -i ${M3PRINT} -o MetaMisConvert_out.txt 2> /dev/null || { echo "FAILED  MetaMisConvert exited with an error"; exit 1; }
../../ngsngs -i ../../data/reference/mycobacterium_leprae.fa.gz -r 10 -t 1 -s 1 -l 100 -seq SE -qs 30 -f fq \
    -m3 ${M3} -Dumpm3 MetaMisConvert_dump -o MetaMisConvert_reads > /dev/null 2>&1 || { echo "FAILED  ngsngs -m3 -Dumpm3 exited with an error"; exit 1; }
paste MetaMisConvert_dump.txt MetaMisConvert_out.txt | awk '
  { for(i=1;i<=4;i++){ d=$i-$(i+4); if(d<0) d=-d; if(d>m) m=d } }
  END{ if(NR!=120 || m>1e-5){ printf "FAILED  MetaMisConvert: %d lines, largest difference to -Dumpm3 %g\n",NR,m; exit 1 }
       print "OK      MetaMisConvert gives the same -mf file as -m3 -Dumpm3" }' || exit 1

rm -f MetaMisConvert_out.txt MetaMisConvert_dump.txt MetaMisConvert_reads.fq
