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
# (warm()). Every run writes its output to /dev/null, so the session stops if
# a process watches /dev/null with inotify (DEVNULL_OK=1: time anyway): every
# write to /dev/null wakes such a process. From 2026-12-11 to 12-27 a
# forgotten `tail -f /dev/null` on galaxy (Ubuntu's Rust coreutils follow a
# file with inotify) was woken thousands of times a second during the runs,
# on their cores, and minibwa took 16 % more wall time than in October at the
# same CPU time (results/rerun_2026-12/README.md). The session also stops if
# less than MEMFREE_MIN GiB (40) of memory is free (MEMFREE_OK=1: time
# anyway): with galaxy's memory full of page cache, minibwa's index missed
# huge pages and stalled on compaction.
# Other work on galaxy shows on cores 64-127, which no run uses. Before each
# timed run the session waits until they are idle (under QUIET cores busy, in
# 5-s samples), and a run during which they averaged QUIET_RUN cores or more
# is repeated, up to three tries. QUIET_RUN is higher because a run makes
# some kernel work on those cores itself (minibwa about 1.1-1.5 cores). A run
# is also repeated if, during it, the kernel fell back from huge pages,
# stalled to compact memory or reclaimed it directly (counted host-wide).
# runs.log: every try's start and end, those cores' busy average, MemAvailable
# and MemFree (GiB) at its start, and those three counts. On a2, whose 64
# cores all run the pipelines, runs.log records the tries and the counts
# without either check (its December runs needed neither).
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
devnull_watchers() {  # processes with an inotify watch on /dev/null (every one's, given sudo)
  local ino sdev s=
  ino=$(printf %x "$(stat -c %i /dev/null)"); sdev=$(printf %x "$(stat -c %d /dev/null)")
  sudo -n true 2>/dev/null && s="sudo -n"
  $s grep -l "^inotify wd:[0-9a-f]* ino:$ino sdev:$sdev " /proc/[0-9]*/fdinfo/* 2>/dev/null | cut -d/ -f3 | sort -u
}
W=$(devnull_watchers)
if [ -n "$W" ] && [ "${DEVNULL_OK:-0}" != 1 ]; then
  echo "final_bench.sh: these processes watch /dev/null, and every run's output would wake them:" >&2
  for p in $W; do echo "  $p: $(tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null)" >&2; done
  exit 2
fi
F=$(awk '/^MemFree:/ { printf "%.0f", $2 / 1048576 }' /proc/meminfo)
if [ "$F" -lt "${MEMFREE_MIN:-40}" ] && [ "${MEMFREE_OK:-0}" != 1 ]; then
  echo "final_bench.sh: $F GiB of memory free, under ${MEMFREE_MIN:-40}" >&2; exit 2
fi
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
[ -f "$O/runs.log" ] || printf "start\tend\tmode\tpipeline\tconfig\trep\ttry\tspare_cores_busy\tmem_avail_gib\tmem_free_gib\tthp_fallbacks\tcompact_stalls\tdirect_scans\n" > "$O/runs.log"
vmc() {  # the kernel's counts of THP fallbacks, compaction stalls and direct-reclaim scans
  awk '$1 == "thp_fault_fallback" { f = $2 } $1 == "compact_stall" { c = $2 } $1 == "pgscan_direct" { d = $2 }
    END { print f + 0, c + 0, d + 0 }' /proc/vmstat
}
run() {  # mode pipeline config rep command (WARM: the files to cache first)
  local mode=$1 name=$2 cfg=$3 rep=$4; shift 4
  local try t0 s0 c mem free v0 dv
  for try in 1 2 3; do
    quiet
    [ -n "${WARM:-}" ] && warm $WARM
    mem=$(awk '/^MemAvailable:/ { printf "%.0f", $2 / 1048576 }' /proc/meminfo)
    free=$(awk '/^MemFree:/ { printf "%.0f", $2 / 1048576 }' /proc/meminfo)
    t0=$(date +%s); s0=$(spare); v0=$(vmc)
    /usr/bin/time -f "%e\t%U\t%S\t%M" -o "$O/time.txt" $PIN bash -c "$*"
    c=$(cores $(($(spare) - s0)) $(($(date +%s) - t0)))
    dv=$(echo "$v0 $(vmc)" | awk '{ printf "%d\t%d\t%d", $4 - $1, $5 - $2, $6 - $3 }')
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$(date -d @$t0 +%T)" "$(date +%T)" "$mode" "$name" "$cfg" "$rep" $try $c $mem $free "$dv" >> "$O/runs.log"
    below $c $QUIET_RUN && { [ -z "$SPARE_LO" ] || [ "$dv" = "$(printf '0\t0\t0')" ]; } && break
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
