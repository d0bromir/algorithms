#!/bin/bash
# galaxy: far_run.sh R (results/truth_2027-01_far/PLAN.txt). Builds R/src (main plus --far-copies) into R/build.
# Maps the vc subsets of HG002, HG005 and HG001 by dv_final.sh, --far-copies off and cap in turn (each cap run right
# after its off run), without and with --t2t, while busy_sampler.py logs the CPU used outside this session
# (busy.tsv); then the subsets' md5 (subsets.md5), the costs (costs.tsv: genome, name, CPU s, peak KiB, start and end
# epoch s), the off runs' records against truth_2026-12_near_fast's CRAMs (near_md5.sh, GENOME.TAG.md5) and cap
# against off (far_records.py, GENOME.TAG.far). Then test H (HG005, held out) off and cap, without and with --t2t,
# and test B (HG002) off and cap, into BAMs, parsed and scored by truth_far.py (H.md, H_t2t.md, B.md; H.tsv,
# H_t2t.tsv), and far_rule.py's verdict so far (rule.out). certa on cores 0-63, samtools and the checks on 64-95, the
# sampler on 96-127; the parses and scores on 64-127 once every mapping is done.
set -uo pipefail
R=$1; S=$R/src/certa/bench; V=$S/vc
ST=~/micromamba/envs/certa-bench/bin/samtools; REF=~/certa-bench/idx/ref.fa; IDX=~/certa-bench/idx/grch38.s1v3.cidx
PY=/usr/bin/python3; GS="HG002 HG005 HG001"; W=~/certa-truth
HT=/data/mybook/scratch/certa/labels6/H_fix40/truth.npz; BT=/data/mybook/scratch/certa/labels6/B_fix40/truth.npz
HP=~/certa-trace/runs/hg005/place; MB=~/certa-trace/runs/t2t/B/minibwa.npz
TV="/usr/bin/time -f %e\t%U\t%S\t%M"
export OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8
step() { echo "== $(date -u '+%F %T') UTC $*"; }
cd $R || exit 1
step "load $(cut -d' ' -f1-3 /proc/loadavg); MemAvailable $(awk '/^MemAvailable/ {print int($2/1048576)}' /proc/meminfo) GiB"
if [ ! -x $R/build/certa ]; then
  step build
  taskset -c 0-63 cmake -S $R/src/certa -B $R/build -DCERTA_CUDA=OFF > $R/build.cmake.log 2>&1 \
    && taskset -c 0-63 cmake --build $R/build -j32 --target certa > $R/build.log 2>&1 || { echo "build failed"; exit 1; }
fi
C=$R/build/certa
md5sum $C PLAN.txt $S/truth_far.py $V/far_records.py $V/far_rule.py $V/far_run.sh "$(readlink -f $HT)" \
  "$(readlink -f $BT)" $MB $HP/minibwa.npz $HP/bwa-mem2.npz | sed "s#$HOME#~#g"
taskset -c 96-127 $PY $V/busy_sampler.py 30 > $R/busy.tsv 2>&1 &
BP=$!
trap 'kill $BP 2>/dev/null || true' EXIT
B="--iv-rescue local --mapq pair"
T="--t2t $HOME/certa-t2t/hs1.cidx --t2t-chain $HOME/vc/hs1ToHg38.over.chain"
GENOMES="$GS" PINC=0-63 AUXC=64-95 KEEP_SUBSETS=1 bash $V/dv_final.sh $R/build \
  "faroff=$B" "far=$B --far-copies cap" "t2tfaroff=$B $T" "t2tfar=$B $T --far-copies cap" || { echo "dv_final failed"; exit 1; }
step "test H and test B: map"
for c in "H_off H" "H_cap H --far-copies cap" "H_t2toff H $T" "H_t2tcap H $T --far-copies cap" "B_off B" \
         "B_cap B --far-copies cap"; do
  # shellcheck disable=SC2086  # the options are words
  set -- $c; name=$1; x=$2; shift 2
  step "map $name: $B $*"
  # shellcheck disable=SC2086
  taskset -c 0-63 $TV -o $R/$name.time $C map $IDX $W/$x/${x}_1.fq $W/$x/${x}_2.fq --intervals --iv-pair all -t 64 \
    -o /dev/stdout $B "$@" 2> $R/$name.log | taskset -c 64-79 $ST view -@ 16 -b -o $R/$name.bam -
  echo "$name.time: $(cat $R/$name.time)"
done
kill $BP 2>/dev/null || true
step subsets
for G in $GS; do md5sum ~/vc/subset_$G/R1.fq ~/vc/subset_$G/R2.fq; done | sed "s#$HOME#~#g" > $R/subsets.md5
cat $R/subsets.md5
for G in $GS; do rm -f ~/vc/subset_$G/R1.fq ~/vc/subset_$G/R2.fq ~/vc/subset_$G/single.fq; done
step costs
for G in $GS; do
  for n in faroff far t2tfaroff t2tfar; do
    f=~/vc/$G/S_$n.time
    awk -F'\t' -v g=$G -v n=S_$n -v e=$(stat -c %Y $f) 'END { printf "%s %s %.2f %d %d %d\n", g, n, $2 + $3, $4, e - $1, e }' $f
  done
done > $R/costs.tsv
cat $R/costs.tsv
step "test H and test B: parse"
pids=()
for name in H_off H_cap H_t2toff H_t2tcap B_off B_cap; do
  n=19984082; [ ${name%%_*} = B ] && n=19943583
  (taskset -c 64-127 $ST view -@ 2 -F 0x900 $R/$name.bam | taskset -c 64-127 $PY $S/truth_far.py parse $n $REF.fai \
    $R/$name.npz) 2> $R/$name.parse.log &
  pids+=($!)
done
view() { taskset -c 64-95 $ST view -T $REF "$1"; }
step "records: the off runs against truth_2026-12_near_fast's (near_md5.sh), cap against off (far_records.py)"
for G in $GS; do
  for p in "fast faroff far" "t2tfast t2tfaroff t2tfar"; do
    set -- $p
    taskset -c 64-95 bash $V/near_md5.sh $ST ~/vc/$G/S_$1.cram ~/vc/$G/S_$2.cram > $R/$G.$2.md5
    taskset -c 64-95 $PY $V/far_records.py <(view ~/vc/$G/S_$2.cram) <(view ~/vc/$G/S_$3.cram) > $R/$G.$3.far 2>&1 || true
    echo "$G S_$2 against S_$1:"; cat $R/$G.$2.md5
    echo "$G S_$3 against S_$2: $(head -n 1 $R/$G.$3.far | cut -c1-300)"
  done
done
for p in "${pids[@]}"; do wait $p; done
tail -q -n 1 $R/*.parse.log
step "test H and test B: score"
taskset -c 64-127 $PY $S/truth_far.py score $HT $R/H_off.npz $R/H_cap.npz --label "test H (HG005, held out), without --t2t" \
  --other minibwa=$HP/minibwa.npz --other bwa-mem2=$HP/bwa-mem2.npz --time off=$R/H_off.time --time cap=$R/H_cap.time \
  --time minibwa=$HP/minibwa.time --time bwa-mem2=$HP/bwa-mem2.time --tsv $R/H.tsv > $R/H.md 2> $R/H.score.log &
p1=$!
taskset -c 64-127 $PY $S/truth_far.py score $HT $R/H_t2toff.npz $R/H_t2tcap.npz --label "test H (HG005, held out), with --t2t" \
  --other minibwa=$HP/minibwa.npz --other bwa-mem2=$HP/bwa-mem2.npz --time off=$R/H_t2toff.time --time cap=$R/H_t2tcap.time \
  --time minibwa=$HP/minibwa.time --time bwa-mem2=$HP/bwa-mem2.time --tsv $R/H_t2t.tsv > $R/H_t2t.md 2> $R/H_t2t.score.log &
p2=$!
taskset -c 64-127 $PY $S/truth_far.py score $BT $R/B_off.npz $R/B_cap.npz --label "test B (HG002, in-sample), without --t2t" \
  --minibwa $MB --other minibwa=$MB --time off=$R/B_off.time --time cap=$R/B_cap.time --time minibwa=$W/B/minibwa.time \
  > $R/B.md 2> $R/B.score.log &
p3=$!
wait $p1; wait $p2; wait $p3
grep -h "Rule (1)\|Check" $R/H.md $R/H_t2t.md $R/B.md
$PY $V/far_rule.py verdict $R | tee $R/rule.out
step done
