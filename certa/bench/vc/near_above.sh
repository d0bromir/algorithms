#!/bin/bash
# a2: near_above.sh OUT_DIR. HG002's records whose nearby alignment (XK) scores above their own (AS) in
# ~/vc/HG002/S_near.cram (--near-copies cap, without --t2t), every record of those reads in S_near,
# minibwa and bwa-mem2, and the GRCh38 windows near_above.py realigns them in
# (results/truth_2026-12_near_above).
set -euo pipefail
O=$1
S=~/micromamba/envs/certa-bench/bin/samtools
REF=~/certa-bench/idx/ref.fa
V=~/vc/HG002
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$O"
cd "$O"
echo "$(date -u '+%F %T') UTC start; samtools $($S --version | head -n 1)"
$S view -@4 -T $REF $V/S_near.cram | awk -F'\t' '{
  a = 0; k = 0
  for (i = 12; i <= NF; i++) {
    t = substr($i, 1, 5)
    if (t == "AS:i:") { as = substr($i, 6) + 0; a = 1 }
    else if (t == "XK:i:") { xk = substr($i, 6) + 0; k = 1 }
  }
  if (a && k && xk > as) print
}' > above.sam
cut -f1 above.sam | sort -u > names.txt
echo "$(date -u '+%F %T') UTC above: $(wc -l < above.sam) records, $(wc -l < names.txt) reads"
for r in S_near minibwa bwa-mem2; do
  $S view -@4 -T $REF -N names.txt $V/$r.cram > $r.sam
  echo "$(date -u '+%F %T') UTC $r: $(wc -l < $r.sam) records"
done
python3 "$HERE/near_above.py" regions . > regions.txt
$S faidx -r regions.txt $REF > windows.fa
echo "$(date -u '+%F %T') UTC windows: $(wc -l < regions.txt)"
md5sum $V/S_near.cram $V/minibwa.cram $V/bwa-mem2.cram > inputs.md5
echo "$(date -u '+%F %T') UTC done"
