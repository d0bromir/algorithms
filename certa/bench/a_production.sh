#!/bin/bash
# Pillar A production consolidation: validate the --bio-calibrated preset on the
# HELD-OUT HG005 sample (params were fit on HG002). Confirms the ~61% confident-
# error reduction transfers. Disk-safe: RAM, streamed SAM, no BAM.
set -uo pipefail
mkdir -p /dev/shm/a2/tmp
export TMPDIR=/dev/shm/a2/tmp
cd /dev/shm/a2/src
git fetch --depth 1 origin claude/a-production > /dev/shm/ap_pull.log 2>&1 \
  && git reset --hard FETCH_HEAD >> /dev/shm/ap_pull.log 2>&1 \
  || { echo PULL_FAIL; cat /dev/shm/ap_pull.log; exit 1; }
cd certa
cmake --build build -j 32 --target certa test_certa > /dev/shm/ap_build.log 2>&1 \
  || { echo BUILD_FAIL; tail -40 /dev/shm/ap_build.log; exit 1; }
echo BUILD_OK
./build/test_certa 11 > /dev/shm/ap_test.log 2>&1; echo CERTA_EXIT=$?
echo "FAIL count: $(grep -c FAIL /dev/shm/ap_test.log)"
C=/dev/shm/a2/src/certa/build/certa
B=~/certa-bench; H=~/certa-truth/H; T=/dev/shm/a2/src/certa/bench
IDX=$B/idx/grch38.s1v3.cidx; FAI=$B/idx/ref.fa.fai
cd /dev/shm/a2
[ -f segdups.bed ] || zcat ~/certa-data/truth/strat/SegmentalDuplications/GRCh38_segdups.bed.gz > segdups.bed
[ -f hsub_1.fq ] || head -n 16000000 "$H/H_1.fq" > hsub_1.fq
[ -f hsub_2.fq ] || head -n 16000000 "$H/H_2.fq" > hsub_2.fq
echo "== $(date +%T) HG005 baseline --bio (4M pairs)"
taskset -c 0-63 "$C" map "$IDX" hsub_1.fq hsub_2.fq --bio -t 64 -o /dev/stdout -u /dev/null -U /dev/null 2>h0.log \
  | python3 "$T/truth_eval.py" score "$H/truth.npz" "$FAI" h0.npz 2>h0.eval.log
echo "== $(date +%T) HG005 --bio-calibrated (4M pairs)"
taskset -c 0-63 "$C" map "$IDX" hsub_1.fq hsub_2.fq --bio --bio-calibrated --bio-phantom-bed segdups.bed \
  -t 64 -o /dev/stdout -u /dev/null -U /dev/null 2>h1.log \
  | python3 "$T/truth_eval.py" score "$H/truth.npz" "$FAI" h1.npz 2>h1.eval.log
echo "== $(date +%T) report"
python3 "$T/truth_eval.py" report "$H/truth.npz" hg005-bio=h0.npz hg005-calibrated=h1.npz > a_production_report.md
echo DONE
sed -n '1,18p' a_production_report.md
