#!/bin/bash
# Peak memory of CERTA's fallback pipelines (CERTA + minibwa) as a whole, which
# final_bench.sh cannot give: /usr/bin/time's %M is the peak of the largest
# single process, CERTA's, while the two run at the same time. This runs the
# five fallback configurations of Table 2 with final_bench.sh's commands, three
# rounds, each under pipeline_rss.py, which sums the resident memory of every
# process in the pipeline every 0.1 s. %M is kept for comparison.
# Memory only: these runs do not wait for idle cores, and their wall times are
# not Table 2's.
#   fallback_rss.sh HOST CERTA_BIN OUT_DIR   (HOST: galaxy or a2)
set -u
if [ $# -ne 3 ]; then
  echo "usage: fallback_rss.sh HOST CERTA_BIN OUT_DIR  (HOST: galaxy or a2)" >&2; exit 2
fi
host=$1; C=$2; O=$3
HERE=$(cd "$(dirname "$0")" && pwd)
cd ~/certa-bench
BIN=$HOME/micromamba/envs/certa-bench/bin
AWK=$(dirname "$C")/../bench/drop_certified_mates.awk
IDX=idx/grch38.s1v3.cidx
R1=reads/hg002_20M.fq
# The sampler runs on a core the pipelines do not use (galaxy: 127).
if [ "$host" = a2 ]; then R2=/data/certa-bench/reads/hg002_20M_2.fq; PIN="numactl --interleave=all"; SPIN=; GPU=0
else R2=reads/hg002_20M_2.fq; PIN="taskset -c 0-63"; SPIN="taskset -c 127"; GPU=1; fi
if [ "$(hostname -s)" != "$host" ]; then
  echo "fallback_rss.sh: this host is $(hostname -s), not $host" >&2; exit 2
fi
for f in "$C" "$AWK" $IDX $R1 $R2 "$BIN/minibwa" "$HERE/pipeline_rss.py"; do
  [ -e "$f" ] || { echo "fallback_rss.sh: $f not found" >&2; exit 2; }
done
GPUARG="--gpu --device 1"
warm() { cat "$@" > /dev/null; }
F_CERTA="$IDX"
F_MINI="idx/minibwa.mbw idx/minibwa.l2b"
mkdir -p "$O"
TSV=$O/rss.tsv
[ -f "$TSV" ] || printf "host\tmode\tpipeline\tconfig\trep\tstart\tmem_free_gib\twall_s\tpeak_sum_kb\tpeak_at_s\tsum_of_peaks_kb\tsamples\tmax_rss_kb\tprocesses\n" > "$TSV"
run() {  # mode pipeline config rep command (WARM: the files to cache first)
  local mode=$1 name=$2 cfg=$3 rep=$4 t free wall peak at hwm n procs; shift 4
  warm $WARM
  t=$(date +%T)
  free=$(awk '/^MemFree:/ { printf "%.0f", $2 / 1048576 }' /proc/meminfo)
  if ! /usr/bin/time -f "%M" -o "$O/time.txt" $SPIN python3 "$HERE/pipeline_rss.py" 0.1 -- $PIN bash -c "$*" > "$O/rss.txt"; then
    echo "fallback_rss.sh: $mode $name $cfg $rep failed" >&2; return 1
  fi
  IFS=$'\t' read -r wall peak at hwm n procs < "$O/rss.txt"
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$host" "$mode" "$name" "$cfg" "$rep" "$t" "$free" \
    "$wall" "$peak" "$at" "$hwm" "$n" "$(tail -1 "$O/time.txt")" "$procs" | tee -a "$TSV"
}
se_pipe() {  # name config certa-args certa-threads minibwa-threads rep (final_bench.sh's)
  run single-end "$1" "$2" "$6" "set -o pipefail; '$C' map $IDX $R1 -t $4 $3 -o /dev/null -u /dev/stdout 2>/dev/null | '$BIN/minibwa' map -t $5 -K 10m idx/minibwa /dev/stdin > /dev/null 2>&1"
}
pe_pipe() {  # name config certa-args certa-threads minibwa-threads minibwa-K rep (final_bench.sh's)
  rm -f "$O/u1" "$O/u2"; mkfifo "$O/u1" "$O/u2"
  run paired "$1" "$2" "$7" "'$C' map $IDX $R1 $R2 -t $4 $3 -o /dev/null -u '$O/u1' -U '$O/u2' 2>/dev/null & '$BIN/minibwa' map -t $5 $6 idx/minibwa '$O/u1' '$O/u2' 2>/dev/null | awk -f '$AWK' > /dev/null; wait"
}
cat $R1 $R2 > /dev/null
for rep in 1 2 3; do
  WARM="$F_CERTA $F_MINI $R1" se_pipe certa-cpu 64+64 "" 64 64 $rep
  [ $GPU = 1 ] && WARM="$F_CERTA $F_MINI $R1" se_pipe certa-gpu 64+64 "$GPUARG" 64 64 $rep
  WARM="$F_CERTA $F_MINI $R1 $R2" pe_pipe certa-cpu "64+64 Kdefault" "" 64 64 "" $rep
  WARM="$F_CERTA $F_MINI $R1 $R2" pe_pipe certa-cpu "64+64 K10m" "" 64 64 "-K 10m" $rep
  [ $GPU = 1 ] && WARM="$F_CERTA $F_MINI $R1 $R2" pe_pipe certa-gpu "64+64 K10m" "$GPUARG" 64 64 "-K 10m" $rep
done
rm -f "$O/u1" "$O/u2" "$O/time.txt" "$O/rss.txt"
