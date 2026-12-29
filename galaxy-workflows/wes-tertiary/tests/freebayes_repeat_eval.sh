#!/bin/bash
# ROADMAP item 57: does FreeBayes give the same calls for the same alignment file? One BAM is called twice under one name
# and once under each of two other names (links, so the bytes are the same); differing records are counted per pair.
#   freebayes_repeat_eval.sh BAM FASTA OUTDIR [JOBS]     (freebayes and samtools on the PATH, FASTA with .fai)
set -euo pipefail
bam=$(readlink -f "$1"); fa=$(readlink -f "$2"); out=$3; jobs=${4:-24}
mkdir -p "$out"; out=$(readlink -f "$out"); cd "$out"
ln -sf "$fa" ref.fa; ln -sf "$(readlink -f "$2.fai" 2>/dev/null || echo "$fa.fai")" ref.fa.fai
samtools index -@ 8 -o input.bai "$bam"
: > commands
for x in first:b_0 again:b_0 renamed:sample longer:a_much_longer_name_of_the_very_same_file; do
  d=${x%%:*}; n=${x#*:}; rm -rf "$d"; mkdir "$d"; ln -s "$bam" "$d/$n.bam"; ln -s ../input.bai "$d/$n.bam.bai"
  for c in $(seq 1 22) X Y; do
    echo "cd $d && freebayes --region $c --bam $n.bam --fasta-reference ../ref.fa --vcf $c.vcf --standard-filters" >> commands
  done
done
xargs -P "$jobs" -d '\n' -n 1 bash -c < commands
for d in first again renamed longer; do cat "$d"/*.vcf | grep -v '^#' | LC_ALL=C sort > "$d.txt"; done
echo "records: $(wc -l < first.txt)"
for p in "first again" "first renamed" "first longer" "renamed longer"; do
  set -- $p; echo "$1 / $2: $(LC_ALL=C comm -23 "$1.txt" "$2.txt" | wc -l) records differ"
done
