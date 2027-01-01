#!/bin/bash
# galaxy driver for bench/truth_confident.py on test B (2027-01-01; PLAN.txt). Reads PR 183's test B run
# (M: its BAM, its parse, its binary), writes every file under R, on cores 64-127. The only mapping is of the
# selected pairs, again, with --feature-tags; nothing is timed beyond the runs' own /usr/bin/time logs.
set -uo pipefail
R=/data/mybook/scratch/certa/confident_2027-01; S=$R/src/certa/bench; PM=$R/src/certa/include/certa/pair_model.h
M=/data/mybook/scratch/certa/miss_2026-12
W=~/certa-truth/B; IDX=~/certa-bench/idx/grch38.s1v3.cidx; REF=~/certa-bench/idx/ref.fa
TRUTH=/data/mybook/scratch/certa/labels6/B_fix40/truth.npz; MB=~/certa-trace/runs/t2t/B/minibwa.npz
ST=~/micromamba/envs/certa-bench/bin/samtools; PY=/usr/bin/python3
TV="/usr/bin/time -f %e\t%U\t%S\t%M"; AUX="taskset -c 64-127"
export OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8
step() { echo "== $(date -u '+%F %T') UTC $*"; }
cd $R || exit 1
{
  step "load $(cut -d' ' -f1-3 /proc/loadavg); MemAvailable $(awk '/^MemAvailable/ {print int($2/1048576)}' /proc/meminfo) GiB"
  md5sum PLAN.txt $S/truth_confident.py $S/truth_search_miss.py $S/truth_lift.py $S/vc/near_above.py $PM \
    "$(readlink -f $TRUTH)" $MB $W/minibwa.time $M/B.bam $M/run.npz $M/B.time $M/build/certa | sed "s#$HOME#~#g"
  echo "B.time: $(cat $M/B.time); minibwa.time: $(cat $W/minibwa.time)"
  step context
  $AUX $PY $S/truth_confident.py context $TRUTH $MB $M/run.npz $PM --time certa=$M/B.time \
    --time minibwa=$W/minibwa.time > context.md
  step select
  $AUX $PY $S/truth_confident.py select $TRUTH $MB $M/run.npz $REF.fai > names.txt
  echo "$(wc -l < names.txt) pairs selected"
  step extract
  $AUX $ST view -F 0x900 -N names.txt $M/B.bam > sel.sam
  echo "$(grep -vc '^@' sel.sam) records"
  $AUX $PY $S/truth_confident.py fastq names.txt $W/B_1.fq $W/B_2.fq sub_1.fq sub_2.fq
  step "map the selected pairs again, with --feature-tags"
  $AUX $TV -o sub.time $M/build/certa map $IDX sub_1.fq sub_2.fq --intervals --iv-pair all --iv-rescue local \
    --mapq pair --feature-tags -t 16 -o sub.sam 2> sub.log
  echo "sub.time: $(cat sub.time); $(grep -vc '^@' sub.sam) records"
  step score
  $AUX $PY $S/truth_confident.py score $TRUTH $MB $M/run.npz $REF sel.sam sub.sam $PM --workers 16 \
    --tsv records.tsv > report.md
  echo "score rc=$?"
  step done
} > run.out 2>&1
touch DONE
