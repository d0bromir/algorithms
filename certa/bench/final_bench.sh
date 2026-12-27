#!/bin/bash
# Final timing protocol, one session per host: every competitor, CERTA on the
# CPU and (with a GPU) CERTA on the GPU, on 20,001,073 HG002 reads (single-end,
# R1) and the same reads' pairs. Every pipeline gets 64 cores: on galaxy
# (128 cores) everything runs under taskset -c 0-63; a2 has 64 cores in four
# NUMA nodes, and everything there runs under numactl --interleave=all (with
# the kernel's NUMA balancing, about half of the fallback + minibwa runs took
# 1.5x longer, with more page migrations and kernel time). CERTA
# and its fallback (minibwa) run concurrently; "64+64" starts 64 threads in
# each on those 64 cores. SAM goes to /dev/null. Three rounds, the tools in
# turn (paired BWA-MEM2, at over four minutes a run, and the paired fallback
# with minibwa's default batch: one run each).
# Each timed run starts with its own index and reads in the page cache
# (warm()). In December 2026, with much of galaxy's memory in use, minibwa's
# and BWA-MEM2's runs there took up to 23 % more wall time than in October at
# the same CPU time, with warm() as without it. On 2026-12-27, with its memory
# free and nothing else running, minibwa's still took 16 % more, for a reason
# not known (results/rerun_2026-12/README.md). Time on a host whose memory is
# free.
# Other work on galaxy shows on cores 64-127, which no run uses. Before each
# timed run the session waits until they are idle (under QUIET cores busy, in
# 5-s samples), and a run during which they averaged QUIET_RUN cores or more
# is repeated, up to three tries. QUIET_RUN is higher because a run makes
# some kernel work on those cores itself (minibwa about 1.1-1.5 cores).
# runs.log: every try's start and end, those cores' busy average and
# MemAvailable (GiB) at its start. On a2, whose 64 cores all run the
# pipelines, runs.log records the tries without a check.
#   final_bench.sh HOST CERTA_BIN OUT_DIR
# CERTA_ONLY=1 times only CERTA's rows (to re-time a new build against the
# other aligners' rows of an earlier session on the same host).
set -u
if [ $# -ne 3 ]; then
  echo "usage: [CERTA_ONLY=1] final_bench.sh HOST CERTA_BIN OUT_DIR  (HOST: galaxy or a2)" >&2; exit 2
fi
host=$1; C=$2; O=$3
cd ~/certa-bench
BIN=$HOME/micromamba/envs/certa-bench/bin
AWK=$(dirname "$C")/../bench/drop_certified_mates.awk
IDX=idx/grch38.s1v3.cidx
R1=reads/hg002_20M.fq
if [ "$host" = a2 ]; then R2=/data/certa-bench/reads/hg002_20M_2.fq; PIN="numactl --interleave=all"; GPU=0
else R2=reads/hg002_20M_2.fq; PIN="taskset -c 0-63"; GPU=1; fi
# On another host, or without an input, the timings would mean nothing.
if [ "$(hostname -s)" != "$host" ]; then
  echo "final_bench.sh: this host is $(hostname -s), not $host" >&2; exit 2
fi
for f in "$C" "$AWK" $IDX $R1 $R2 "$BIN/minibwa"; do
  [ -e "$f" ] || { echo "final_bench.sh: $f not found" >&2; exit 2; }
done
mkdir -p "$O"
TSV=$O/timings.tsv
[ -f "$TSV" ] || printf "host\tmode\tpipeline\tconfig\trep\twall_s\tuser_s\tsys_s\tmax_rss_kb\n" > "$TSV"
QUIET=${QUIET:-1.0}
QUIET_RUN=${QUIET_RUN:-2.0}
TCK=$(getconf CLK_TCK)
if [ "$host" = galaxy ]; then SPARE_LO=64; SPARE_HI=127; else SPARE_LO=; SPARE_HI=; fi
spare() {  # ticks the spare cores have spent busy (user, nice, system, steal)
  if [ -z "$SPARE_LO" ]; then echo 0; return; fi
  awk -v lo=$SPARE_LO -v hi=$SPARE_HI '$1 ~ /^cpu[0-9]+$/ { n = substr($1, 4) + 0
    if (n >= lo && n <= hi) s += $2 + $3 + $4 + $9 } END { printf "%.0f\n", s }' /proc/stat
}
cores() {  # spare-core ticks over seconds, as the cores busy on average
  awk -v d=$1 -v s=$2 -v t=$TCK 'BEGIN { printf "%.2f", (s > 0 ? d / t / s : 0) }'
}
below() { awk -v c=$1 -v q=${2:-$QUIET} 'BEGIN { exit !(c < q) }'; }
quiet() {  # wait until the spare cores are idle
  local b0 c waited=0
  [ -z "$SPARE_LO" ] && return
  while :; do
    b0=$(spare); sleep 5; c=$(cores $(($(spare) - b0)) 5)
    below $c && return
    [ $((waited % 600)) -eq 0 ] && printf "%s\twaiting: %s cores busy\n" "$(date +%T)" "$c" >> "$O/runs.log"
    waited=$((waited + 5))
  done
}
[ -f "$O/runs.log" ] || printf "start\tend\tmode\tpipeline\tconfig\trep\ttry\tspare_cores_busy\tmem_avail_gib\n" > "$O/runs.log"
run() {  # mode pipeline config rep command (WARM: the files to cache first)
  local mode=$1 name=$2 cfg=$3 rep=$4; shift 4
  local try t0 s0 c mem
  for try in 1 2 3; do
    quiet
    [ -n "${WARM:-}" ] && warm $WARM
    mem=$(awk '/^MemAvailable:/ { printf "%.0f", $2 / 1048576 }' /proc/meminfo)
    t0=$(date +%s); s0=$(spare)
    /usr/bin/time -f "%e\t%U\t%S\t%M" -o "$O/time.txt" $PIN bash -c "$*"
    c=$(cores $(($(spare) - s0)) $(($(date +%s) - t0)))
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$(date -d @$t0 +%T)" "$(date +%T)" "$mode" "$name" "$cfg" "$rep" $try $c $mem >> "$O/runs.log"
    below $c $QUIET_RUN && break
  done
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$host" "$mode" "$name" "$cfg" "$rep" "$(tail -1 "$O/time.txt")" | tee -a "$TSV"
}
se_pipe() {  # name config certa-args certa-threads minibwa-threads rep
  run single-end "$1" "$2" "$6" "set -o pipefail; '$C' map $IDX $R1 -t $4 $3 -o /dev/null -u /dev/stdout 2>/dev/null | '$BIN/minibwa' map -t $5 -K 10m idx/minibwa /dev/stdin > /dev/null 2>&1"
}
pe_pipe() {  # name config certa-args certa-threads minibwa-threads minibwa-K rep
  rm -f "$O/u1" "$O/u2"; mkfifo "$O/u1" "$O/u2"
  run paired "$1" "$2" "$7" "'$C' map $IDX $R1 $R2 -t $4 $3 -o /dev/null -u '$O/u1' -U '$O/u2' 2>/dev/null & '$BIN/minibwa' map -t $5 $6 idx/minibwa '$O/u1' '$O/u2' 2>/dev/null | awk -f '$AWK' > /dev/null; wait"
}
other() {  # run, unless CERTA_ONLY: the other aligners' rows
  [ -n "${CERTA_ONLY:-}" ] || run "$@"
}
GPUARG="--gpu --device 1"
# Reads its arguments once, into the page cache; F_*: each aligner's files.
warm() { cat "$@" > /dev/null; }
F_CERTA="$IDX"
F_MINI="idx/minibwa.mbw idx/minibwa.l2b"
F_BWA="idx/bwa-mem2.0123 idx/bwa-mem2.bwt.2bit.64 idx/bwa-mem2.pac idx/bwa-mem2.ann idx/bwa-mem2.amb"
F_STROBE="idx/ref.fa idx/ref.fa.r150.sti"
F_MM2="idx/minimap2.sr.mmi"
F_BT2="idx/bowtie2.1.bt2 idx/bowtie2.2.bt2 idx/bowtie2.3.bt2 idx/bowtie2.4.bt2 idx/bowtie2.rev.1.bt2 idx/bowtie2.rev.2.bt2"
# Warm-up: indexes and reads into the page cache.
cat $R1 $R2 > /dev/null
for f in reads/hg002_2M.fq; do
  "$C" map $IDX $f -t 64 -o /dev/null -u /dev/null 2>/dev/null
  "$BIN/minibwa" map -t 64 idx/minibwa $f > /dev/null 2>&1
  [ -n "${CERTA_ONLY:-}" ] && continue
  "$BIN/bwa-mem2" mem -t 64 idx/bwa-mem2 $f > /dev/null 2>&1
  "$BIN/strobealign" -t 64 --use-index idx/ref.fa $f > /dev/null 2>&1
  "$BIN/minimap2" -ax sr -t 64 idx/minimap2.sr.mmi $f > /dev/null 2>&1
  "$BIN/bowtie2" -p 64 -x idx/bowtie2 -U $f > /dev/null 2>&1
done
for rep in 1 2 3; do
  WARM="$F_BWA $R1" other single-end bwa-mem2 - $rep "'$BIN/bwa-mem2' mem -t 64 idx/bwa-mem2 $R1 > /dev/null 2>&1"
  WARM="$F_MINI $R1" other single-end minibwa - $rep "'$BIN/minibwa' map -t 64 idx/minibwa $R1 > /dev/null 2>&1"
  WARM="$F_STROBE $R1" other single-end strobealign - $rep "'$BIN/strobealign' -t 64 --use-index idx/ref.fa $R1 > /dev/null 2>&1"
  WARM="$F_MM2 $R1" other single-end minimap2 - $rep "'$BIN/minimap2' -ax sr -t 64 idx/minimap2.sr.mmi $R1 > /dev/null 2>&1"
  WARM="$F_BT2 $R1" other single-end bowtie2 - $rep "'$BIN/bowtie2' -p 64 -x idx/bowtie2 -U $R1 > /dev/null 2>&1"
  WARM="$F_CERTA $F_MINI $R1" se_pipe certa-cpu 64+64 "" 64 64 $rep
  WARM="$F_CERTA $R1" run single-end certa-cpu-iv 64 $rep "'$C' map $IDX $R1 -t 64 --intervals -o /dev/null 2>/dev/null"
  if [ $GPU = 1 ]; then
    WARM="$F_CERTA $F_MINI $R1" se_pipe certa-gpu 16+48 "$GPUARG" 16 48 $rep
    WARM="$F_CERTA $F_MINI $R1" se_pipe certa-gpu 64+64 "$GPUARG" 64 64 $rep
    WARM="$F_CERTA $R1" run single-end certa-gpu-iv 64 $rep "'$C' map $IDX $R1 -t 64 $GPUARG --intervals -o /dev/null 2>/dev/null"
  fi
done
WARM="$F_CERTA $R1" run single-end certa-cpu-tier 64 1 "'$C' map $IDX $R1 -t 64 -o /dev/null -u /dev/null 2>/dev/null"
[ $GPU = 1 ] && WARM="$F_CERTA $R1" run single-end certa-gpu-tier 16 1 "'$C' map $IDX $R1 -t 16 $GPUARG -o /dev/null -u /dev/null 2>/dev/null"
WARM="$F_BWA $R1 $R2" other paired bwa-mem2 - 1 "'$BIN/bwa-mem2' mem -t 64 idx/bwa-mem2 $R1 $R2 > /dev/null 2>&1"
WARM="$F_CERTA $F_MINI $R1 $R2" pe_pipe certa-cpu "64+64 Kdefault" "" 64 64 "" 1
for rep in 1 2 3; do
  WARM="$F_MINI $R1 $R2" other paired minibwa - $rep "'$BIN/minibwa' map -t 64 idx/minibwa $R1 $R2 > /dev/null 2>&1"
  WARM="$F_CERTA $F_MINI $R1 $R2" pe_pipe certa-cpu "64+64 K10m" "" 64 64 "-K 10m" $rep
  WARM="$F_CERTA $R1 $R2" run paired certa-cpu-iv 64 $rep "'$C' map $IDX $R1 $R2 -t 64 --intervals -o /dev/null 2>/dev/null"
  if [ $GPU = 1 ]; then
    WARM="$F_CERTA $R1 $R2" run paired certa-gpu-iv 64 $rep "'$C' map $IDX $R1 $R2 -t 64 $GPUARG --intervals -o /dev/null 2>/dev/null"
    WARM="$F_CERTA $F_MINI $R1 $R2" pe_pipe certa-gpu "20+44 K10m" "$GPUARG" 20 44 "-K 10m" $rep
    WARM="$F_CERTA $F_MINI $R1 $R2" pe_pipe certa-gpu "64+64 K10m" "$GPUARG" 64 64 "-K 10m" $rep
  fi
done
echo done > "$O/done"
