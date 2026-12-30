#!/bin/bash
# galaxy driver for bench/truth_left_out.py on test B (2026-12-30): 8 cores (56-63) at nice 10, under
# 30 GiB, files under /data/mybook/scratch/certa/leftout; nothing timed.
set -uo pipefail
export OPENBLAS_NUM_THREADS=1
L=/data/mybook/scratch/certa/leftout; S=$L/scripts; W=~/certa-truth/B
O=/data/mybook/scratch/certa/refit_2026-12/out_lg0; PT=/data/mybook/scratch/certa/refit_2026-12/truth/B/truth.npz
FAI=~/certa-bench/idx/ref.fa.fai; D=~/certa-data/truth
# minibwa's test B placements with their positions (truth_t2t.py place, 2026-11-04): the same placements and MAPQ
# as $W/minibwa.npz (truth_eval.py score, 2026-10-31), which has no positions.
MB=~/certa-trace/runs/t2t/B/minibwa.npz
PY=/usr/bin/python3; RUN="nice -n 10 taskset -c 56-63"; TV="/usr/bin/time -f %e\t%U\t%S\t%M"
cd $L
{
  echo "== $(date -u '+%F %T') UTC; load $(cut -d' ' -f1-3 /proc/loadavg); MemAvailable $(awk '/^MemAvailable/ {print int($2/1048576)}' /proc/meminfo) GiB"
  md5sum $S/*.py PLAN.txt "$(readlink -f $PT)"
  ls -la --time-style=+%F_%T $W/hap_*.certa.bam $W/minibwa.npz $MB $W/minibwa.time $O/B.check_*.tsv $O/B.check_*.time $O/B.edit.npz | awk '{print $5, $6, $7}'
  N=$($PY -c "import numpy as np; print(np.load('$PT')['cls'].shape[0])")
  echo "N = $N pairs"
  for h in mat_Y_EBV_MT pat_X_EBV_MT; do
    [ -s hap_$h.npz ] || $RUN $TV -o hap_$h.time bash -c "samtools view -@ 1 -F 0x900 $W/hap_$h.certa.bam | $PY $S/truth_left_out.py hap $N hap_$h.npz" 2> hap_$h.log &
  done
  for m in t2t pair; do
    [ -s run_$m.npz ] || $RUN $TV -o run_$m.time $PY $S/truth_left_out.py run $N $FAI run_$m.npz < $O/B.check_$m.tsv 2> run_$m.log &
  done
  wait
  echo "== $(date -u '+%F %T') UTC parsed"; cat hap_*.log run_*.log
  rc=1
  if [ -s hap_mat_Y_EBV_MT.npz ] && [ -s hap_pat_X_EBV_MT.npz ] && [ -s run_t2t.npz ] && [ -s run_pair.npz ]; then
    $RUN $TV -o report.time $PY $S/truth_left_out.py report $FAI $D/strat $D/giab/HG002_GRCh38_v5.0q_smvar.benchmark.bed \
      $PT hap_mat_Y_EBV_MT.npz hap_pat_X_EBV_MT.npz $O/B.edit.npz t2t=run_t2t.npz pair=run_pair.npz minibwa=$MB \
      --time t2t=$O/B.check_t2t.time --time pair=$O/B.check_pair.time --time minibwa=$W/minibwa.time > report.md 2> report.log
    rc=$?
  fi
  echo "== $(date -u '+%F %T') UTC rc=$rc"
  for f in *.time; do printf "%s\t%s\n" "$f" "$(cat $f)"; done
} > run.out 2>&1
touch DONE
