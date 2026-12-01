#!/bin/bash
# B8: generate the deployable missing-copy annotation on HG002 test B and
# validate it against the Q100 truth. Python companion (no C++ change;
# certificate-safe — placements untouched). RAM-restricted catalog lift.
set -uo pipefail
mkdir -p /dev/shm/a2/tmp
export TMPDIR=/dev/shm/a2/tmp
cd /dev/shm/a2/src
git fetch --depth 1 origin claude/b8-annotate > /dev/shm/b8_pull.log 2>&1 \
  && git reset --hard FETCH_HEAD >> /dev/shm/b8_pull.log 2>&1 \
  || { echo PULL_FAIL; cat /dev/shm/b8_pull.log; exit 1; }
T=/dev/shm/a2/src/certa/bench
B=~/certa-bench; W=~/certa-truth/B
cd /dev/shm/a2
mkdir -p b8
[ -f segdups.bed ] || zcat ~/certa-data/truth/strat/SegmentalDuplications/GRCh38_segdups.bed.gz > segdups.bed
echo "== $(date +%T) unit test"
python3 "$T/test_b8_annotate.py" 2>&1 | tee -a b8_out.txt
echo "== $(date +%T) annotate HG002 (offset -2.0, per-read, truth validation)"
python3 "$T/b8_annotate.py" "$B/idx/ref.fa" ~/_paper_work/hs1.fa segdups.bed \
  /dev/shm/a2/chm13_sd.bed ~/headroom/hs1ToHg38.over.chain.gz /dev/shm/a2/b2/base.sam \
  b8/hg002 --truth "$W/truth.npz" --per-read --phantom-offset -2.0 2>&1 | tee -a b8_out.txt
echo DONE
echo "== loci BED (head)"; head -5 b8/hg002.loci.bed
echo "== summary (head)"; head -5 b8/hg002.summary.tsv
echo "== counts"; wc -l b8/hg002.loci.bed b8/hg002.summary.tsv b8/hg002.reads.tsv
