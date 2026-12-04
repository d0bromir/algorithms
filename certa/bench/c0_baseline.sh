#!/bin/bash
# Pillar C step C0: fresh speed baseline + perf profile on a current main build.
# Grounds the first optimization. 4M HG002 reads (single-end) and 4M pairs,
# 64 cores (taskset 0-63), grch38.s1v3.cidx, SAM to /dev/null, 3 reps. Disk-safe:
# everything in /dev/shm, no BAM. Measures CERTA interval mode (the production
# fast path) vs minibwa / bwa-mem2 / strobealign, plus one --bio reference run,
# and a perf profile of paired interval mode to confirm the hotspot breakdown.
set -uo pipefail
export TMPDIR=/dev/shm/a2/tmp; mkdir -p "$TMPDIR"
cd /dev/shm/a2/src
git fetch --depth 1 origin main > /dev/shm/c0_pull.log 2>&1 \
  && git reset --hard FETCH_HEAD >> /dev/shm/c0_pull.log 2>&1 \
  || { echo PULL_FAIL; cat /dev/shm/c0_pull.log; exit 1; }
cd certa
cmake --build build -j 32 --target certa > /dev/shm/c0_build.log 2>&1 \
  || { echo BUILD_FAIL; tail -30 /dev/shm/c0_build.log; exit 1; }
echo BUILD_OK
C=/dev/shm/a2/src/certa/build/certa
B=~/certa-bench; BIN=~/micromamba/envs/certa-bench/bin
IDX=$B/idx/grch38.s1v3.cidx
O=/dev/shm/a2/c0; mkdir -p "$O"
cd /dev/shm/a2
[ -f sub_1.fq ] || head -n 16000000 ~/certa-truth/B/B_1.fq > sub_1.fq
[ -f sub_2.fq ] || head -n 16000000 ~/certa-truth/B/B_2.fq > sub_2.fq
head -n 400000 sub_1.fq > "$O/warmup.fq"
PIN="taskset -c 0-63"
TSV=$O/timings.tsv
printf "mode\ttool\trep\twall_s\tuser_s\tsys_s\tmax_rss_kb\n" > "$TSV"
run() {  # mode tool rep command...
  local mode=$1 tool=$2 rep=$3; shift 3
  /usr/bin/time -f "%e\t%U\t%S\t%M" -o "$O/t.txt" $PIN bash -c "$*" > /dev/null 2>&1
  printf "%s\t%s\t%s\t%s\n" "$mode" "$tool" "$rep" "$(cat "$O/t.txt")" | tee -a "$TSV"
}
# warm the page cache
cat sub_1.fq sub_2.fq > /dev/null
$C map "$IDX" "$O/warmup.fq" -t 64 --intervals -o /dev/null -u /dev/null 2>/dev/null
$BIN/minibwa map -t 64 "$B/idx/minibwa" "$O/warmup.fq" > /dev/null 2>&1
$BIN/bwa-mem2 mem -t 64 "$B/idx/bwa-mem2" "$O/warmup.fq" > /dev/null 2>&1

echo "== $(date +%T) single-end"
for rep in 1 2 3; do
  run single-end certa-iv $rep "'$C' map '$IDX' sub_1.fq -t 64 --intervals -o /dev/null -u /dev/null 2>/dev/null"
  run single-end minibwa $rep "'$BIN/minibwa' map -t 64 '$B/idx/minibwa' sub_1.fq > /dev/null 2>&1"
  run single-end bwa-mem2 $rep "'$BIN/bwa-mem2' mem -t 64 '$B/idx/bwa-mem2' sub_1.fq > /dev/null 2>&1"
  run single-end strobealign $rep "'$BIN/strobealign' -t 64 --use-index '$B/idx/ref.fa' sub_1.fq > /dev/null 2>&1"
done
echo "== $(date +%T) paired"
for rep in 1 2 3; do
  run paired certa-iv $rep "'$C' map '$IDX' sub_1.fq sub_2.fq -t 64 --intervals -o /dev/null -u /dev/null -U /dev/null 2>/dev/null"
  run paired minibwa $rep "'$BIN/minibwa' map -t 64 '$B/idx/minibwa' sub_1.fq sub_2.fq > /dev/null 2>&1"
  run paired bwa-mem2 $rep "'$BIN/bwa-mem2' mem -t 64 '$B/idx/bwa-mem2' sub_1.fq sub_2.fq > /dev/null 2>&1"
done
echo "== $(date +%T) --bio reference (single-end, 1 rep)"
run single-end certa-bio 1 "'$C' map '$IDX' sub_1.fq -t 64 --bio -o /dev/null -u /dev/null 2>/dev/null"

echo "== $(date +%T) perf profile (paired interval)"
$PIN perf record -g -o "$O/perf.data" -- "$C" map "$IDX" sub_1.fq sub_2.fq -t 64 --intervals -o /dev/null -u /dev/null -U /dev/null > /dev/null 2>"$O/perf.log" \
  && perf report -i "$O/perf.data" --stdio --no-children 2>/dev/null | head -60 > "$O/profile.txt" \
  || echo "perf unavailable: $(cat "$O/perf.log" | head -3)"
rm -f "$O/warmup.fq" "$O/t.txt"
echo DONE
echo "===== timings ====="; cat "$TSV"
echo "===== profile (top) ====="; head -40 "$O/profile.txt" 2>/dev/null
