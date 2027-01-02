#!/bin/bash
# nopar_run.sh R: tests H (HG005, held out) and B (HG002) scored with and without the labels in chrX's PARs
# (truth_nopar.py: results/truth_2027-01_nopar/). CERTA's records are those of the far-copy check's off runs
# (results/truth_2027-01_far/), the default build's output: --intervals --iv-pair all --iv-rescue local
# --mapq pair, with and without --t2t (test H only). The other aligners' are their runs of November. Nothing is
# mapped or timed: the scores run on cores 64-127 at nice 10, and CPU and memory come from the runs' time files.
# R/src holds the commit with the scripts. inputs.md5: the inputs' checksums, to compare with the far-copy and
# tie-label checks' (results/truth_2027-01_ties/inputs.md5).
set -euo pipefail
R=$1; S=$R/src/certa/bench
F=/data/mybook/scratch/certa/far_2027-01; REF=~/certa-bench/idx/ref.fa
PY=/usr/bin/python3; W=~/certa-truth; TD=~/certa-trace/runs/t2t; HP=~/certa-trace/runs/hg005/place
HT=/data/mybook/scratch/certa/labels6/H_fix40/truth.npz; BT=/data/mybook/scratch/certa/labels6/B_fix40/truth.npz
export OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8
step() { echo "== $(date -u '+%F %T') UTC $*"; }
OTHERS="minibwa bwa-mem2 strobealign minimap2"
step checksums
# shellcheck disable=SC2086  # the names are words
nice -n 10 taskset -c 64-127 md5sum $HT $BT $F/H_off.npz $F/H_t2toff.npz $F/B_off.npz \
  $(for n in $OTHERS; do echo $HP/$n.npz $TD/B/$n.npz; done) | sed "s#$HOME#~#" > $R/inputs.md5
step scores
sc() { nice -n 10 taskset -c 64-127 $PY $S/truth_nopar.py "$@"; }
# The runs first, then their time files: the runs are one positional list.
h=(certa=$F/H_off.npz certa_t2t=$F/H_t2toff.npz); ht=(--time certa=$F/H_off.time --time certa_t2t=$F/H_t2toff.time)
b=(certa=$F/B_off.npz); bt=(--time certa=$F/B_off.time)
for n in $OTHERS; do
  h+=("$n=$HP/$n.npz"); ht+=(--time "$n=$HP/$n.time")
  b+=("$n=$TD/B/$n.npz"); bt+=(--time "$n=$W/B/$n.time")
done
sc $HT $REF.fai "${h[@]}" "${ht[@]}" --label "test H (HG005, held out)" --tsv $R/H.tsv > $R/H.md 2> $R/H.log & p1=$!
sc $BT $REF.fai "${b[@]}" "${bt[@]}" --label "test B (HG002)" --tsv $R/B.tsv > $R/B.md 2> $R/B.log & p2=$!
e1=0; wait $p1 || e1=$?
e2=0; wait $p2 || e2=$?
echo "score exits: H $e1, B $e2"
[ "$e1" = 0 ] && [ "$e2" = 0 ] || { echo "a score failed"; exit 1; }
step done
