#!/bin/bash
# -meth and -udg: CpG methylation and UDG treatment of the deamination of -m.
# The reads are compared with the reference (from their names), independently of NGSNGS.

# everything the test writes goes to test/out
cd "$(dirname "$0")" && mkdir -p out && cd out || exit 1

PRG=${PRG:-../../ngsngs}

echo "--------------------------------------------------------------------------------------------------------------"
echo "-------------------------------- Testing CpG methylation and UDG (-meth, -udg) --------------------------------"
echo "--------------------------------------------------------------------------------------------------------------"

fails=0
ok(){ echo "OK      $1"; }
fail(){ echo "FAILED  $1"; fails=$((fails+1)); }

# a CpG-rich reference: random bases with a CG added after 8% of them
awk 'BEGIN{srand(1); b="ACGT"; while(length(s) < 100000){ s = s substr(b,int(rand()*4)+1,1); if(rand() < 0.08) s = s "CG" } print ">chrC"; print substr(s,1,100000)}' > MethRef.fa

ROCHE="-m Roche454,0.024,0.36,0.68,0.0097"
ILLUMINA="-m Illumina,0.024,0.36,0.68,0.0097 -dup 4"
sim(){
    # sim <name> <options...>: fasta reads of 60 bases, whole fragments, no sequencing errors
    name=$1; shift
    rm -f ${name}.fa
    ${PRG} -i MethRef.fa -r 50000 -l 60 -seq SE -f fa -s 3 -t 1 "$@" -o ${name} > ${name}.log 2>&1 || fail "${name}: exit $?"
}

# measure <reads.fa>: one line per position from the 5' end (0 and 3) and context (CpG, other):
# "pos ctx changed total", for the C of the molecule (C>T), and a count of changes that are not
# C>T or G>A, or are away from the first and last base ("inner")
measure(){
    awk '
    function rc(s,  i,r,c){ r=""; for(i=length(s);i>0;i--){ c=substr(s,i,1); r = r (c=="A"?"T":c=="C"?"G":c=="G"?"C":c=="T"?"A":"N") } return r }
    NR==FNR { if(!/^>/) ref = ref toupper($0); next }
    /^>/ { if(!match($0,/_S[01]_chrC:[0-9]+-[0-9]+_/)){ bad++; next }
           split(substr($0,RSTART+2,RLENGTH-3),a,/[_:-]/); s=a[1]; b=a[3]; e=a[4]
           f = 0; if(match($0,/_F[0-9]/)) f = substr($0,RSTART+2,1)
           next }
    {
        read = toupper($0); mol = substr(ref,b,e-b+1)
        left = (b>1 ? substr(ref,b-1,1) : "N"); right = (e<length(ref) ? substr(ref,e+1,1) : "N")
        if((s==1) != (f==1 || f==3)){ mol = rc(mol); t = left; left = rc(right); right = rc(t) }
        if(length(read) != length(mol)){ bad++; next }
        ext = left mol right; L = length(mol)
        for(i=1;i<=L;i++){
            m = substr(mol,i,1); r = substr(read,i,1)
            if(m == r) continue
            if(!((m=="C" && r=="T") || (m=="G" && r=="A"))) other++
            else if(i > 1 && i < L) inner++
        }
        for(p=0;p<=3;p+=3){
            if(substr(mol,p+1,1) == "C"){ k = p " " (substr(ext,p+3,1)=="G" ? "CpG" : "other"); n[k]++; h[k] += substr(read,p+1,1)=="T" }
        }
    }
    END {
        for(k in n) printf "%s %d %d\n", k, h[k], n[k]
        printf "inner %d\nwrong %d\nbad %d\n", inner+0, other+0, bad+0
    }' MethRef.fa "$1"
}
rate(){ awk -v k="$2 $3" '$1" "$2==k{printf "%.4f", $3/$4}' "$1"; }
count(){ awk -v k="$2" '$1==k{print $2}' "$1"; }

# 1) Every CpG methylated with the rates of -m is the damage without -meth, read for read
sim MethNone ${ROCHE}
sim MethAll ${ROCHE} -meth 1
if cmp -s MethNone.fa MethAll.fa; then ok "-meth 1 with the rates of -m gives the reads without -meth"
else fail "-meth 1 with the rates of -m changed the reads"; fi
measure MethNone.fa > MethNone.txt
none_cpg=$(rate MethNone.txt 0 CpG); none_other=$(rate MethNone.txt 0 other)

# 2) Other rates for 5mC: CpG at the first base scales with Delta_s (0.2/0.68), the other C are as without
sim MethLow ${ROCHE} -meth 1,0.2,0.0097
measure MethLow.fa > MethLow.txt
low_cpg=$(rate MethLow.txt 0 CpG); low_other=$(rate MethLow.txt 0 other)
if awk -v l=$low_cpg -v n=$none_cpg -v o=$low_other -v no=$none_other 'BEGIN{e=n*0.2/0.68; exit !(l > e*0.85 && l < e*1.15 && o == no)}'; then
    ok "-meth 1,0.2,0.0097: C>T at the first base in CpG $low_cpg ($none_cpg without), other C $low_other"
else fail "-meth 1,0.2,0.0097: C>T in CpG $low_cpg, expected about $none_cpg*0.2/0.68; other C $low_other ($none_other)"; fi

# 3) -udg full: no C>T of unmethylated C; with -meth 0 the reads are the molecules
for model in ROCHE ILLUMINA; do
    sim MethUdg0_${model} ${!model} -meth 0 -udg full
    measure MethUdg0_${model}.fa > MethUdg0_${model}.txt
    changed=$(awk '$1 ~ /^[03]$/{s+=$3} $1=="inner"||$1=="wrong"||$1=="bad"{s+=$2} END{print s+0}' MethUdg0_${model}.txt)
    if [ "$changed" = 0 ]; then ok "-udg full -meth 0 (${model}): no base changed"
    else fail "-udg full -meth 0 (${model}): $changed changes"; fi
done

# 4) -udg full -meth 1: CpG keep the C>T of no UDG, the other C none
sim MethUdg1 ${ROCHE} -meth 1 -udg full
measure MethUdg1.fa > MethUdg1.txt
u_cpg=$(rate MethUdg1.txt 0 CpG); u_other=$(rate MethUdg1.txt 0 other); u3_other=$(rate MethUdg1.txt 3 other)
if [ "$u_cpg" = "$none_cpg" ] && [ "$u_other" = "0.0000" ] && [ "$u3_other" = "0.0000" ]; then
    ok "-udg full -meth 1: C>T at the first base in CpG $u_cpg (as without UDG), other C none"
else fail "-udg full -meth 1: CpG $u_cpg (expected $none_cpg), other C $u_other and $u3_other (expected 0)"; fi

# 5) -udg full -meth 0.5: half the CpG keep their C>T
sim MethUdgHalfMeth ${ROCHE} -meth 0.5 -udg full
measure MethUdgHalfMeth.fa > MethUdgHalfMeth.txt
h_cpg=$(rate MethUdgHalfMeth.txt 0 CpG)
if awk -v h=$h_cpg -v n=$none_cpg 'BEGIN{exit !(h > n*0.5*0.85 && h < n*0.5*1.15)}'; then
    ok "-udg full -meth 0.5: C>T at the first base in CpG $h_cpg (half of $none_cpg)"
else fail "-udg full -meth 0.5: C>T in CpG $h_cpg, expected about half of $none_cpg"; fi

# 6) -udg half -meth 0: only the first and last base keep their C>T and G>A
for model in ROCHE ILLUMINA; do
    sim MethUdgPartial_${model} ${!model} -meth 0 -udg half
    measure MethUdgPartial_${model}.fa > MethUdgPartial_${model}.txt
    inner=$(count MethUdgPartial_${model}.txt inner); wrong=$(count MethUdgPartial_${model}.txt wrong)
    p_other=$(rate MethUdgPartial_${model}.txt 0 other)
    if [ "$inner" = 0 ] && [ "$wrong" = 0 ] && awk -v p=$p_other 'BEGIN{exit !(p > 0.1)}'; then
        ok "-udg half -meth 0 (${model}): C>T only at the ends ($p_other at the first base)"
    else fail "-udg half -meth 0 (${model}): $inner changes inside the reads, $wrong others, $p_other at the first base"; fi
done

# 7) -meth and -udg need -m, and their values are checked
for bad in "-meth 0.5" "-udg full" "${ROCHE} -meth 1.5" "${ROCHE} -meth 0.5,0.1" "${ROCHE} -udg x"; do
    ${PRG} -i MethRef.fa -r 10 -l 60 -seq SE -f fa -s 1 ${bad} -o MethErr > MethErr.log 2>&1
    e=$?
    if [ $e -eq 1 ] && [ ! -e MethErr.fa ]; then ok "rejected: ${bad}"
    else fail "not rejected (exit $e): ${bad}"; fi
    rm -f MethErr.fa
done

if [ $fails -ne 0 ]; then
    echo "$fails methylation checks failed"
    exit 1
fi
