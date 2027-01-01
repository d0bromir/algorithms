#!/bin/bash
# galaxy: ties_run.sh R (results/truth_2027-01_ties/PLAN.txt). Maps test A twice with truth_2027-01_far's build
# (--far-copies off and cap) into BAMs and parses them (truth_far.py parse). Scores tests H, A and B
# (truth_tie_labels.py score: H.md, A.md, B.md and their TSVs), then applies the plan's rule (rule.out). certa on
# cores 0-63, samtools on 64-79, the parses and scores on 64-127. The source (R/src) is the commit that holds the
# plan.
set -uo pipefail
R=$1; S=$R/src/certa/bench
F=/data/mybook/scratch/certa/far_2027-01; C=$F/build/certa
ST=~/micromamba/envs/certa-bench/bin/samtools; REF=~/certa-bench/idx/ref.fa; IDX=~/certa-bench/idx/grch38.s1v3.cidx
PY=/usr/bin/python3; W=~/certa-truth; TD=~/certa-trace/runs/t2t; HP=~/certa-trace/runs/hg005/place
HT=/data/mybook/scratch/certa/labels6/H_fix40/truth.npz; BT=/data/mybook/scratch/certa/labels6/B_fix40/truth.npz
AT=$W/A/truth.npz
TV="/usr/bin/time -f %e\t%U\t%S\t%M"
export OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8
step() { echo "== $(date -u '+%F %T') UTC $*"; }
cd "$R" || exit 1
step "load $(cut -d' ' -f1-3 /proc/loadavg); MemAvailable $(awk '/^MemAvailable/ {print int($2/1048576)}' /proc/meminfo) GiB"
[ "$(md5sum < $C | cut -d' ' -f1)" = f2807e21a020641d01686a2d52ec20ab ] || { echo "not the far build"; exit 1; }
md5sum $C $S/results/truth_2027-01_ties/PLAN.txt $S/truth_tie_labels.py $S/truth_far.py $S/vc/ties_run.sh \
  "$(readlink -f $HT)" "$(readlink -f $BT)" $AT $F/H_off.npz $F/H_cap.npz $F/B_off.npz $F/B_cap.npz \
  $HP/bwa-mem2.npz $HP/minibwa.npz $TD/A/bwa-mem2.npz $TD/A/minibwa.npz $TD/B/bwa-mem2.npz $TD/B/minibwa.npz \
  | sed "s#$HOME#~#g" > $R/inputs.md5
cat $R/inputs.md5
B="--iv-rescue local --mapq pair"
for c in "A_off" "A_cap --far-copies cap"; do
  # shellcheck disable=SC2086  # the options are words
  set -- $c; name=$1; shift
  step "map $name: $B $*"
  # shellcheck disable=SC2086
  taskset -c 0-63 $TV -o $R/$name.time $C map $IDX $W/A/A_1.fq $W/A/A_2.fq --intervals --iv-pair all -t 64 \
    -o /dev/stdout $B "$@" 2> $R/$name.log | taskset -c 64-79 $ST view -@ 16 -b -o $R/$name.bam -
  echo "$name.time: $(cat $R/$name.time)"
done
step parse
pids=()
for name in A_off A_cap; do
  (taskset -c 64-127 $ST view -@ 2 -F 0x900 $R/$name.bam | taskset -c 64-127 $PY $S/truth_far.py parse 10000000 \
    $REF.fai $R/$name.npz) 2> $R/$name.parse.log &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "a parse failed"; exit 1; }; done
step score
sc() { taskset -c 64-127 $PY $S/truth_tie_labels.py score "$@"; }
sc $HT $F/H_off.npz $F/H_cap.npz $REF.fai --other bwa-mem2=$HP/bwa-mem2.npz --other minibwa=$HP/minibwa.npz \
  --label "test H (HG005, held out)" --time certa=$F/H_off.time --time bwa-mem2=$HP/bwa-mem2.time \
  --time minibwa=$HP/minibwa.time --tsv $R/H.tsv > $R/H.md 2> $R/H.score.log &
p1=$!
sc $AT $R/A_off.npz $R/A_cap.npz $REF.fai --other bwa-mem2=$TD/A/bwa-mem2.npz --other minibwa=$TD/A/minibwa.npz \
  --label "test A (simulated from HG002; the control)" --time certa=$R/A_off.time \
  --time bwa-mem2=$W/A/bwa-mem2.time --time minibwa=$W/A/minibwa.time --tsv $R/A.tsv > $R/A.md 2> $R/A.score.log &
p2=$!
sc $BT $F/B_off.npz $F/B_cap.npz $REF.fai --other bwa-mem2=$TD/B/bwa-mem2.npz --other minibwa=$TD/B/minibwa.npz \
  --label "test B (HG002)" --time certa=$F/B_off.time --time bwa-mem2=$W/B/bwa-mem2.time \
  --time minibwa=$W/B/minibwa.time --tsv $R/B.tsv > $R/B.md 2> $R/B.score.log &
p3=$!
wait $p1; e1=$?; wait $p2; e2=$?; wait $p3; e3=$?
echo "score exits: H $e1, A $e2, B $e3"
[ "$e1" = 0 ] && [ "$e2" = 0 ] || { echo "a score failed"; exit 1; }
$PY $S/truth_tie_labels.py rule $R/H.tsv $R/A.tsv | tee $R/rule.out
step done
