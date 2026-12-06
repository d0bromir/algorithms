#!/bin/bash
# Pillar C C4: differential + timing of the pinned/async GPU transfer optimization.
# Baseline GPU = the existing main CUDA build (c3/build_gpu); optimized GPU = this
# branch. Verify byte-identical SAM (opt vs base full sha256; opt vs CPU on the
# alignment records, stripping @PG headers), then time both (SE+PE, 3 reps, 64
# cores). Disk-safe: /dev/shm, SAM to /dev/null or sha256sum, no BAM.
set -uo pipefail
export TMPDIR=/dev/shm/a2/tmp; mkdir -p "$TMPDIR"
W=/dev/shm/a2/c4; mkdir -p "$W"
export PATH=/usr/local/cuda/bin:$PATH
BASE_GPU=/dev/shm/a2/c3/build_gpu/certa
CPU=/dev/shm/a2/c2/certa_base
cd /dev/shm/a2/src
git fetch --depth 1 origin claude/c4-gpu-async > "$W/pull.log" 2>&1 && git reset --hard FETCH_HEAD >> "$W/pull.log" 2>&1 \
  || { echo PULL_FAIL; cat "$W/pull.log"; exit 1; }
cd certa
cmake -S . -B "$W/build_opt" -DCERTA_CUDA=ON -DCERTA_CUDA_ARCHS="80;86" > "$W/cmake.log" 2>&1 \
  || { echo CMAKE_FAIL; tail -30 "$W/cmake.log"; exit 1; }
cmake --build "$W/build_opt" -j 32 --target certa > "$W/build.log" 2>&1 \
  || { echo BUILD_FAIL; tail -40 "$W/build.log"; exit 1; }
OPT_GPU="$W/build_opt/certa"
echo BUILD_OK

cd /dev/shm/a2
[ -f sub_1.fq ] || head -n 16000000 ~/certa-truth/B/B_1.fq > sub_1.fq
[ -f sub_2.fq ] || head -n 16000000 ~/certa-truth/B/B_2.fq > sub_2.fq
IDX=~/certa-bench/idx/grch38.s1v3.cidx
PIN="taskset -c 0-63"
$PIN "$OPT_GPU" map "$IDX" sub_1.fq -t 64 --intervals --gpu --device 0 -o /dev/null 2>/dev/null  # warm

echo "== $(date +%T) differential"
for mode in se pe; do
  if [ "$mode" = se ]; then R="sub_1.fq"; else R="sub_1.fq sub_2.fq"; fi
  hb=$($PIN "$BASE_GPU" map "$IDX" $R -t 64 --intervals --gpu --device 0 -o /dev/stdout 2>/dev/null | sha256sum | cut -d' ' -f1)
  ho=$($PIN "$OPT_GPU" map "$IDX" $R -t 64 --intervals --gpu --device 0 -o /dev/stdout 2>/dev/null | sha256sum | cut -d' ' -f1)
  hc=$($PIN "$CPU" map "$IDX" $R -t 64 --intervals -o /dev/stdout 2>/dev/null | grep -v '^@' | sha256sum | cut -d' ' -f1)
  hog=$($PIN "$OPT_GPU" map "$IDX" $R -t 64 --intervals --gpu --device 0 -o /dev/stdout 2>/dev/null | grep -v '^@' | sha256sum | cut -d' ' -f1)
  echo "$mode opt_vs_base=$([ "$hb" = "$ho" ] && echo YES || echo NO) opt_vs_cpu_records=$([ "$hc" = "$hog" ] && echo YES || echo NO)"
done

echo "== $(date +%T) timing (wall s, 3 reps)"
printf "mode\tbin\trep\twall_s\tuser_s\tsys_s\n" > "$W/timings.tsv"
for mode in se pe; do
  if [ "$mode" = se ]; then R="sub_1.fq"; else R="sub_1.fq sub_2.fq"; fi
  for rep in 1 2 3; do
    for bin in base opt; do
      if [ "$bin" = base ]; then B="$BASE_GPU"; else B="$OPT_GPU"; fi
      /usr/bin/time -f "%e\t%U\t%S" -o "$W/t.txt" $PIN "$B" map "$IDX" $R -t 64 --intervals --gpu --device 0 -o /dev/null 2>/dev/null
      printf "%s\t%s\t%s\t%s\n" "$mode" "$bin" "$rep" "$(cat "$W/t.txt")" | tee -a "$W/timings.tsv"
    done
  done
done
rm -f "$W/t.txt"
echo DONE
cat "$W/timings.tsv"
