# Checks that every read in a fasta file from ngsngs (-f fa, -ne, no damage) is the sequence its
# name says it comes from: the read name holds <contig>:<start>-<end> (1-based, inclusive), and
# the read must equal that part of the contig, or its reverse complement.
#
#   awk -f check_reads.awk contigs.fa reads.fa
#
# contigs.fa: the reference, or the -DumpVCF output for reads simulated with -vcf (plain text).
# Prints one line per bad read and a summary; exits 1 if any read is bad or there are no reads.

FNR == 1 { fileno++ }

fileno == 1 && /^>/ { split(substr($0, 2), hdr, /[ \t]/); c = hdr[1]; next }
fileno == 1 { seq[c] = seq[c] toupper($0); next }

fileno == 2 && /^>/ { if (name != "") check(); name = substr($0, 2); read = ""; next }
fileno == 2 { read = read toupper($0) }

function revcomp(s,    i, r, b) {
  r = ""
  for (i = length(s); i > 0; i--) {
    b = substr(s, i, 1)
    r = r (b == "A" ? "T" : b == "C" ? "G" : b == "G" ? "C" : b == "T" ? "A" : b)
  }
  return r
}

function check(    m, region, contig, se, from, to, want) {
  nread++
  # <contig>:<start>-<end>_length:  (the contig is what follows the strand field _S0_/_S1_)
  if (!match(name, /_S[01]_.*:[0-9]+-[0-9]+_length:/)) { bad++; print "unparsable read name: " name; return }
  region = substr(name, RSTART + 4, RLENGTH - 4 - 8)
  m = match(region, /:[0-9]+-[0-9]+$/)
  contig = substr(region, 1, m - 1)
  split(substr(region, m + 1), se, "-")
  from = se[1] + 0; to = se[2] + 0
  if (!(contig in seq)) { bad++; print "unknown contig " contig ": " name; return }
  if (from < 1 || to > length(seq[contig]) || to - from + 1 != length(read)) {
    bad++; print "coordinates do not fit (contig length " length(seq[contig]) ", read length " length(read) "): " name; return
  }
  want = substr(seq[contig], from, to - from + 1)
  if (read != want && read != revcomp(want)) { bad++; print "sequence differs from " region ": " name }
}

END {
  if (name != "") check()
  printf "%d reads checked, %d bad\n", nread, bad
  exit (bad > 0 || nread == 0)
}
