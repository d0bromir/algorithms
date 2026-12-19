#!/bin/bash
# PR pairs of a slice SAM: S - XS, both mates' MAPQ, and whether the base before
# each mate's leftmost aligned base repeats its first base (ref[p-1] == ref[p]).
set -euo pipefail
sam=$1 fa=$2 out=$3
awk -F'\t' '!and($2,2308) && /\tXT:Z:PR/ {
  match($0,/\tAS:i:-?[0-9]+/); as=substr($0,RSTART+6,RLENGTH-6)
  match($0,/\tXS:i:-?[0-9]+/); xs=substr($0,RSTART+6,RLENGTH-6)
  m = and($2,64) ? 1 : 2
  print $1"\t"m"\t"$3"\t"$4"\t"$5"\t"as"\t"xs"\t"$6 }' "$sam" > "$out.mates"
awk -F'\t' '$4 > 1 {print $3":"$4-1"-"$4}' "$out.mates" | sort -u > "$out.regions"
samtools faidx "$fa" -r "$out.regions" | paste - - | sed 's/^>//' > "$out.bases"
