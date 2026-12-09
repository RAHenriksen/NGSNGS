#!/bin/bash
# Compare the qualities in a FASTQ with an NGSNGS quality profile (-q1/-q2), per base and position.
#
# usage: qualprofile_compare.sh <profile.txt[.gz]> <reads.fq[.gz]> [phred offset, default 33]
#
# Writes one line per base, position and score:  base  pos  score  profile  fastq  diff  reads
#   profile  probability of the score in the profile (the difference between cumulative columns)
#   fastq    share of the read bases of that base and position with the score
#   reads    number of read bases the fastq share is computed from
# and a summary per base to stderr: the largest |diff| and where it is.
#
# Simulate with -ne, so a read base is the base its quality was drawn for; otherwise sequencing
# errors move some qualities to another base. Shares from few reads are noisy (see the reads column).

if [ $# -lt 2 ]; then
    sed -n '2,12p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi
PROFILE=$1
FQ=$2
OFFSET=${3:-33}
for f in "$PROFILE" "$FQ"; do
    [ -r "$f" ] || { echo "Cannot read '$f'" >&2; exit 1; }
done

awk -v off="$OFFSET" '
BEGIN{
    for(i=33;i<127;i++) ord[sprintf("%c",i)] = i
    split("A T G C N", B, " ")                     # block order of the profile
    OFS = "\t"
}
FNR==NR{                                          # the profile
    if(FNR==1){ ns = NF; for(i=1;i<=NF;i++) score[i] = $i }
    else if(FNR>2) line[++nl] = $0
    next
}
FNR%4==2{ seq = $0 }                              # the fastq
FNR%4==0{
    for(i=1;i<=length($0);i++){
        b = substr(seq,i,1)
        q = ord[substr($0,i,1)] - off
        n[b,i]++; c[b,i,q]++
    }
}
END{
    if(nl % 5){ print "The profile has " nl " lines after the first two, not a multiple of 5" > "/dev/stderr"; exit 1 }
    cyc = nl/5
    print "base","pos","score","profile","fastq","diff","reads"
    for(bi=1;bi<=5;bi++){
        b = B[bi]; worst[b] = 0
        for(pos=1;pos<=cyc;pos++){
            split(line[(bi-1)*cyc+pos], w)
            prev = 0
            for(s=1;s<=ns;s++){
                x = w[s] + 0; cum = (x > prev) ? x : prev
                p = cum - prev; prev = cum
                o = n[b,pos] ? c[b,pos,score[s]]/n[b,pos] : 0
                if(p > 0 || o > 0)
                    printf "%s\t%d\tQ%s\t%.4f\t%.4f\t%+.4f\t%d\n", b, pos, score[s], p, o, o-p, n[b,pos]
                d = o - p; if(d < 0) d = -d
                if(n[b,pos] >= 1000 && d > worst[b]){ worst[b] = d; wpos[b] = pos; wsc[b] = score[s] }
            }
        }
    }
    print "summary (positions with at least 1000 read bases):" > "/dev/stderr"
    for(bi=1;bi<=4;bi++){
        b = B[bi]
        if(wpos[b]) printf "  %s  largest |diff| %.4f at position %d, Q%s\n", b, worst[b], wpos[b], wsc[b] > "/dev/stderr"
        else        printf "  %s  no position with 1000 read bases\n", b > "/dev/stderr"
    }
}' <(gzip -dcf "$PROFILE") <(gzip -dcf "$FQ")
