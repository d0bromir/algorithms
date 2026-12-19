#!/bin/bash
# pair_dis.sh CERTA.sam MINIBWA.sam OUT: mates of pairs the pair certificate places with S - XS >= 10 on a
# haplotype (both mates PR, equal XS), and where minibwa, mapping to the same haplotype, puts each mate
# (disagreeing: another contig or strand, or more than 20 bp away). One line per such mate.
set -euo pipefail
c=$1 m=$2 out=$3
awk -F'\t' 'BEGIN{OFS="\t"}
  FNR == 1 { f++ }
  /^@/ || and($2, 2304) { next }
  f == 1 {
    if ($0 !~ /\tXT:Z:PR/) next
    match($0, /\tAS:i:-?[0-9]+/); as = substr($0, RSTART + 6, RLENGTH - 6)
    match($0, /\tXS:i:-?[0-9]+/); xs = substr($0, RSTART + 6, RLENGTH - 6)
    k = $1 "/" (and($2, 64) ? 1 : 2)
    C[k] = $3 OFS $4 OFS (and($2, 16) ? "-" : "+") OFS $5 OFS $6 OFS as OFS xs
    A[$1] += as; X[$1, ++n[$1]] = xs; next }
  { k = $1 "/" (and($2, 64) ? 1 : 2); M[k] = $3 OFS $4 OFS (and($2, 16) ? "-" : "+") OFS $5 OFS $6 OFS and($2, 2) }
  END { for (k in C) { q = k; sub(/\/[12]$/, "", q)
      if (n[q] != 2 || X[q, 1] != X[q, 2] || A[q] - X[q, 1] < 10) continue
      split(C[k], a, OFS); split(M[k] ? M[k] : "*\t0\t*\t0\t*\t0", b, OFS)
      d = a[2] - b[2]; if (d < 0) d = -d
      print k, A[q] - X[q, 1], (a[1] == b[1] && a[3] == b[3] && d <= 20) ? "agree" : "DIS", C[k], M[k] } }' "$c" "$m" > "$out"
