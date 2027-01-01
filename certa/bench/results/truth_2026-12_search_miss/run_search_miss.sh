#!/bin/bash
# galaxy driver for bench/truth_search_miss.py on test B (2026-12-31; PLAN.txt). Builds R/src/certa (main
# a1567ea plus this study's bench files) into R/build, maps test B with the variant-calling runs' options on
# cores 0-63 (BAM by samtools on 64-79), then parses, selects, extracts and scores on cores 64-127. Every
# file is under R; nothing is timed beyond the runs' own /usr/bin/time logs.
set -uo pipefail
R=/data/mybook/scratch/certa/miss_2026-12; S=$R/src/certa/bench
W=~/certa-truth/B; IDX=~/certa-bench/idx/grch38.s1v3.cidx; REF=~/certa-bench/idx/ref.fa
TRUTH=/data/mybook/scratch/certa/labels6/B_fix40/truth.npz; MB=~/certa-trace/runs/t2t/B/minibwa.npz
ST=~/micromamba/envs/certa-bench/bin/samtools; PY=/usr/bin/python3; N=19943583
TV="/usr/bin/time -f %e\t%U\t%S\t%M"; AUX="taskset -c 64-127"
export OPENBLAS_NUM_THREADS=1
step() { echo "== $(date -u '+%F %T') UTC $*"; }
cd $R || exit 1
{
  step "load $(cut -d' ' -f1-3 /proc/loadavg); MemAvailable $(awk '/^MemAvailable/ {print int($2/1048576)}' /proc/meminfo) GiB"
  md5sum PLAN.txt $S/truth_search_miss.py $S/truth_lift.py $S/vc/near_above.py "$(readlink -f $TRUTH)" $MB \
    $W/minibwa.time $W/B_1.fq $W/B_2.fq | sed "s#$HOME#~#g"
  echo "minibwa.time: $(cat $W/minibwa.time)"
  if [ ! -x build/certa ]; then
    step build
    taskset -c 0-63 cmake -S src/certa -B build -DCERTA_CUDA=OFF > build.cmake.log 2>&1 \
      && taskset -c 0-63 cmake --build build -j32 --target certa > build.log 2>&1 || { echo "build failed"; exit 1; }
  fi
  md5sum build/certa
  step "map test B"
  taskset -c 0-63 $TV -o B.time build/certa map $IDX $W/B_1.fq $W/B_2.fq --intervals --iv-pair all \
    --iv-rescue local --mapq pair -t 64 -o /dev/stdout 2> B.log | taskset -c 64-79 $ST view -@ 16 -b -o B.bam -
  echo "B.time: $(cat B.time)"
  step parse
  $AUX $ST view -@ 4 -F 0x900 B.bam | $AUX $PY $S/truth_search_miss.py parse $N $REF.fai run.npz
  step select
  $AUX $PY $S/truth_search_miss.py select $TRUTH $MB run.npz $REF.fai > names.txt
  echo "$(wc -l < names.txt) pairs selected"
  step extract
  $AUX $ST view -F 0x900 -N names.txt B.bam > sel.sam
  echo "$(grep -vc '^@' sel.sam) records"
  step score
  $AUX $PY $S/truth_search_miss.py score $TRUTH $MB run.npz $REF --workers 32 --tsv records.tsv \
    --time certa=B.time --time minibwa=$W/minibwa.time < sel.sam > report.md
  echo "score rc=$?"
  step done
} > run.out 2>&1
touch DONE
