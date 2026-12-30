#!/bin/bash
# galaxy: near_run.sh R (results/truth_2026-12_near): builds R/src (main plus
# --near-copies) into R/build, then maps the vc subsets of HG002, HG005 and
# HG001 by dv_final.sh, the option off and cap in turn (each cap run has a
# baseline from the same host state), without and with --t2t; then checks
# the off records against S_refit's and S_t2trefit's (same_records.py: MAPQ
# must not differ either) and compares cap with off (near_records.py).
# certa on cores 0-63, samtools and the checks on 64-95.
set -euo pipefail
R=$1; V=$R/src/certa/bench/vc
ST=~/micromamba/envs/certa-bench/bin/samtools; REF=~/certa-bench/idx/ref.fa
step() { echo "== $(date -u '+%F %T') UTC $*"; }
if [ ! -x $R/build/certa ]; then
  step build
  taskset -c 0-63 cmake -S $R/src/certa -B $R/build -DCERTA_CUDA=OFF > $R/build.cmake.log 2>&1
  taskset -c 0-63 cmake --build $R/build -j32 --target certa > $R/build.log 2>&1
fi
md5sum $R/build/certa
B="--iv-rescue local --mapq pair"
T="--t2t $HOME/certa-t2t/hs1.cidx --t2t-chain $HOME/vc/hs1ToHg38.over.chain"
GENOMES="${GENOMES:-HG002 HG005 HG001}" PINC=0-63 AUXC=64-95 bash $V/dv_final.sh $R/build \
  "nearoff=$B" "near=$B --near-copies cap" "t2tnearoff=$B $T" "t2tnear=$B $T --near-copies cap"
step checks
view() { taskset -c 64-95 $ST view -T $REF "$1"; }
for G in ${GENOMES:-HG002 HG005 HG001}; do
  O=~/vc/$G
  for p in "refit nearoff near" "t2trefit t2tnearoff t2tnear"; do
    set -- $p
    taskset -c 64-95 /usr/bin/python3 $V/same_records.py <(view $O/S_$1.cram) <(view $O/S_$2.cram) \
      > $R/$G.$2.same 2>&1 || true
    echo "$G S_$2 against S_$1: $(tail -n 1 $R/$G.$2.same | cut -c1-300)"
    taskset -c 64-95 /usr/bin/python3 $V/near_records.py <(view $O/S_$2.cram) <(view $O/S_$3.cram) \
      > $R/$G.$3.near 2>&1 || true
    echo "$G S_$3 against S_$2: $(head -n 1 $R/$G.$3.near | cut -c1-300)"
  done
done
step done
