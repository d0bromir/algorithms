#!/bin/bash
# galaxy: near_repeat.sh R: the off/cap pairs of results/truth_2026-12_near that
# overlapped another session's jobs (HG005 with --t2t; HG001 without and with
# it), mapped again by dv_final.sh with the same build and options as S_*2.
# Their CPU and memory replace the first pairs' in the rule; their records
# must equal the first runs' (decoded, md5).
set -euo pipefail
R=$1; V=$R/src/certa/bench/vc
ST=~/micromamba/envs/certa-bench/bin/samtools; REF=~/certa-bench/idx/ref.fa
B="--iv-rescue local --mapq pair"
T="--t2t $HOME/certa-t2t/hs1.cidx --t2t-chain $HOME/vc/hs1ToHg38.over.chain"
GENOMES=HG005 KEEP_SUBSETS=1 PINC=0-63 AUXC=64-95 bash $V/dv_final.sh $R/build \
  "t2tnearoff2=$B $T" "t2tnear2=$B $T --near-copies cap"
GENOMES=HG001 PINC=0-63 AUXC=64-95 bash $V/dv_final.sh $R/build \
  "nearoff2=$B" "near2=$B --near-copies cap" "t2tnearoff2=$B $T" "t2tnear2=$B $T --near-copies cap"
echo "== $(date -u '+%F %T') UTC the repeats' records against the first runs'"
for f in HG005/S_t2tnearoff HG005/S_t2tnear HG001/S_nearoff HG001/S_near HG001/S_t2tnearoff HG001/S_t2tnear; do
  a=$(taskset -c 64-95 $ST view -T $REF ~/vc/$f.cram | md5sum | cut -c1-32)
  b=$(taskset -c 64-95 $ST view -T $REF ~/vc/${f}2.cram | md5sum | cut -c1-32)
  echo "$f: $a, repeat $b: $([ "$a" = "$b" ] && echo same || echo DIFFERENT)"
done
echo "== $(date -u '+%F %T') UTC done"
