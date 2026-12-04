#!/bin/bash
# Pillar C C1: differential test + timing of the window_search memoisation.
# Builds a baseline (main) and the memo branch, runs the certificate test,
# verifies BYTE-IDENTICAL SAM (sha256 of the streamed output) on 4M HG002 reads
# and pairs in --intervals mode, and times both (3 reps, 64 cores). Disk-safe:
# SAM streamed to sha256sum (never stored), everything in /dev/shm.
set -uo pipefail
export TMPDIR=/dev/shm/a2/tmp; mkdir -p "$TMPDIR"
W=/dev/shm/a2/c1; mkdir -p "$W"
cd /dev/shm/a2/src
git fetch --depth 1 origin main > "$W/pull_base.log" 2>&1 && git reset --hard FETCH_HEAD >> "$W/pull_base.log" 2>&1 \
  || { echo BASE_PULL_FAIL; cat "$W/pull_base.log"; exit 1; }
cd certa && cmake --build build -j 32 --target certa test_certa > "$W/build_base.log" 2>&1 \
  || { echo BASE_BUILD_FAIL; tail -30 "$W/build_base.log"; exit 1; }
cp build/certa "$W/certa_base"
cd /dev/shm/a2/src
git fetch --depth 1 origin claude/c1-window-memo > "$W/pull_memo.log" 2>&1 && git reset --hard FETCH_HEAD >> "$W/pull_memo.log" 2>&1 \
  || { echo MEMO_PULL_FAIL; cat "$W/pull_memo.log"; exit 1; }
cd certa && cmake --build build -j 32 --target certa test_certa > "$W/build_memo.log" 2>&1 \
  || { echo MEMO_BUILD_FAIL; tail -30 "$W/build_memo.log"; exit 1; }
cp build/certa "$W/certa_memo"
echo BUILD_OK
./build/test_certa 11 > "$W/test_memo.log" 2>&1; echo CERTA_EXIT=$?
echo "FAIL count: $(grep -c FAIL "$W/test_memo.log")"

cd /dev/shm/a2
[ -f sub_1.fq ] || head -n 16000000 ~/certa-truth/B/B_1.fq > sub_1.fq
[ -f sub_2.fq ] || head -n 16000000 ~/certa-truth/B/B_2.fq > sub_2.fq
IDX=~/certa-bench/idx/grch38.s1v3.cidx
PIN="taskset -c 0-63"
echo "== $(date +%T) differential (byte-identical SAM, sha256)"
for mode in se pe; do
  if [ "$mode" = se ]; then R="sub_1.fq"; else R="sub_1.fq sub_2.fq"; fi
  hb=$($PIN "$W/certa_base" map "$IDX" $R -t 64 --intervals -o /dev/stdout 2>/dev/null | sha256sum | cut -d' ' -f1)
  hm=$($PIN "$W/certa_memo" map "$IDX" $R -t 64 --intervals -o /dev/stdout 2>/dev/null | sha256sum | cut -d' ' -f1)
  echo "$mode base=$hb"
  echo "$mode memo=$hm"
  echo "$mode identical=$([ "$hb" = "$hm" ] && echo YES || echo NO)"
done
echo "== $(date +%T) timing (wall s, 3 reps)"
printf "mode\tbin\trep\twall_s\tuser_s\tsys_s\n" > "$W/timings.tsv"
for mode in se pe; do
  if [ "$mode" = se ]; then R="sub_1.fq"; else R="sub_1.fq sub_2.fq"; fi
  for rep in 1 2 3; do
    for bin in base memo; do
      /usr/bin/time -f "%e\t%U\t%S" -o "$W/t.txt" $PIN "$W/certa_$bin" map "$IDX" $R -t 64 --intervals -o /dev/null 2>/dev/null
      printf "%s\t%s\t%s\t%s\n" "$mode" "$bin" "$rep" "$(cat "$W/t.txt")" | tee -a "$W/timings.tsv"
    done
  done
done
rm -f "$W/t.txt"
echo DONE
cat "$W/timings.tsv"
