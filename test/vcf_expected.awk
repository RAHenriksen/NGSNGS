# Computes the expected allele sequences of one sample from a reference and a VCF, independently
# of NGSNGS, so the -DumpVCF output can be checked.
#
#   awk -v sample=<0-based sample index> -f vcf_expected.awk ref.fa vcf > expected.fa
#
# Both files plain text (decompress first). Output: one record per chromosome and allele,
# named <chromosome>_<sample name>_allele_<k> like the NGSNGS dump, one line of sequence each.
# Rules:
#   - the k-th entry of GT is allele k (phased and unphased alike); a missing entry ('.') is the reference
#   - variants are applied from left to right; a variant that starts inside one already applied
#     on the same allele is skipped
#   - symbolic alleles (<DEL>, *) are left as the reference
#   - FILTER is ignored
#   - only chromosomes in the reference with at least one variant line are written

FNR == 1 { fileno++ }

# reference
fileno == 1 && /^>/ { split(substr($0, 2), hdr, /[ \t]/); chr = hdr[1]; next }
fileno == 1 { seq[chr] = seq[chr] toupper($0); next }

# vcf
fileno == 2 && /^##/ { next }
fileno == 2 && /^#CHROM/ { sname = $(10 + sample); next }
fileno == 2 {
  c = $1
  if (!(c in seq)) next          # not in the reference: skipped
  if (!(c in nvar)) { order[++nchr] = c; nvar[c] = 0 }
  n = ++nvar[c]
  pos[c, n] = $2; ref[c, n] = $4; alt[c, n] = $5
  gt = $(10 + sample); sub(/:.*/, "", gt)
  k = split(gt, a, /[\/|]/)
  if (k > ploidy[c]) ploidy[c] = k
  for (i = 1; i <= k; i++) allele[c, n, i - 1] = a[i]
}

END {
  for (o = 1; o <= nchr; o++) {
    c = order[o]
    for (h = 0; h < ploidy[c]; h++) {
      out = ""; next_ref = 1        # next reference position not yet copied
      for (n = 1; n <= nvar[c]; n++) {
        g = allele[c, n, h]
        if (g == "" || g == "." || g == 0) continue
        p = pos[c, n]
        if (p < next_ref) continue     # overlaps a variant already applied
        split(alt[c, n], alts, ",")
        if (alts[g] ~ /^[<*]/) continue   # symbolic allele: skipped
        out = out substr(seq[c], next_ref, p - next_ref) alts[g]
        next_ref = p + length(ref[c, n])
      }
      out = out substr(seq[c], next_ref)
      printf ">%s_%s_allele_%d\n%s\n", c, sname, h, out
    }
  }
}
