#!/bin/bash
# Pillar C C3 (GPU pair pass) — scoping step: build CUDA CERTA on galaxy (A100),
# measure GPU vs CPU interval mode (4M reads/pairs, 64 cores, 3 reps), verify
# byte-identical output (the determinism moat), and perf-profile the CPU side of a
# GPU run to quantify the pass-3 (pair pass) cost that a GPU port would target.
# Disk-safe: everything in /dev/shm, SAM to /dev/null or sha256sum, no BAM.
set -uo pipefail
export TMPDIR=/dev/shm/a2/tmp; mkdir -p "$TMPDIR"
W=/dev/shm/a2/c3; mkdir -p "$W"
cd /dev/shm/a2/src
git fetch --depth 1 origin main > "$W/pull.log" 2>&1 && git reset --hard FETCH_HEAD >> "$W/pull.log" 2>&1 \
  || { echo PULL_FAIL; cat "$W/pull.log"; exit 1; }
cd certa
export PATH=/usr/local/cuda/bin:$PATH
cmake -S . -B "$W/build_gpu" -DCERTA_CUDA=ON -DCERTA_CUDA_ARCHS="80;86" > "$W/cmake.log" 2>&1 \
  || { echo CMAKE_FAIL; tail -30 "$W/cmake.log"; exit 1; }
cmake --build "$W/build_gpu" -j 32 --target certa > "$W/build.log" 2>&1 \
  || { echo BUILD_FAIL; tail -40 "$W/build.log"; exit 1; }
echo GPU_BUILD_OK
GPU="$W/build_gpu/certa"
CPU=/dev/shm/a2/c2/certa_base
"$GPU" --version 2>&1 | grep -i "GPU support" || true

cd /dev/shm/a2
[ -f sub_1.fq ] || head -n 16000000 ~/certa-truth/B/B_1.fq > sub_1.fq
[ -f sub_2.fq ] || head -n 16000000 ~/certa-truth/B/B_2.fq > sub_2.fq
IDX=~/certa-bench/idx/grch38.s1v3.cidx
PIN="taskset -c 0-63"
# warm the GPU (index upload) + page cache
cat sub_1.fq sub_2.fq > /dev/null
$PIN "$GPU" map "$IDX" sub_1.fq -t 64 --intervals --gpu --device 0 -o /dev/null 2>/dev/null

echo "== $(date +%T) byte-identical GPU vs CPU (sha256)"
for mode in se pe; do
  if [ "$mode" = se ]; then R="sub_1.fq"; else R="sub_1.fq sub_2.fq"; fi
  hc=$($PIN "$CPU" map "$IDX" $R -t 64 --intervals -o /dev/stdout 2>/dev/null | sha256sum | cut -d' ' -f1)
  hg=$($PIN "$GPU" map "$IDX" $R -t 64 --intervals --gpu --device 0 -o /dev/stdout 2>/dev/null | sha256sum | cut -d' ' -f1)
  echo "$mode cpu=$hc"
  echo "$mode gpu=$hg"
  echo "$mode identical=$([ "$hc" = "$hg" ] && echo YES || echo NO)"
done

echo "== $(date +%T) timing (wall s, 3 reps)"
printf "mode\tbin\trep\twall_s\tuser_s\tsys_s\n" > "$W/timings.tsv"
for mode in se pe; do
  if [ "$mode" = se ]; then R="sub_1.fq"; else R="sub_1.fq sub_2.fq"; fi
  for rep in 1 2 3; do
    for bin in cpu gpu; do
      if [ "$bin" = cpu ]; then B="$CPU"; EX=""; else B="$GPU"; EX="--gpu --device 0"; fi
      /usr/bin/time -f "%e\t%U\t%S" -o "$W/t.txt" $PIN "$B" map "$IDX" $R -t 64 --intervals $EX -o /dev/null 2>"$W/err.txt"
      printf "%s\t%s\t%s\t%s\n" "$mode" "$bin" "$rep" "$(cat "$W/t.txt")" | tee -a "$W/timings.tsv"
    done
  done
done

echo "== $(date +%T) perf profile of GPU run (CPU side, paired)"
$PIN perf record -g -o "$W/perf.data" -- "$GPU" map "$IDX" sub_1.fq sub_2.fq -t 64 --intervals --gpu --device 0 -o /dev/null > /dev/null 2>"$W/perf.log" \
  && perf report -i "$W/perf.data" --stdio --no-children -g none 2>/dev/null | grep -E '^\s+[0-9]+\.[0-9]+%' | head -25 > "$W/profile_flat.txt" \
  || echo "perf unavailable: $(head -3 "$W/perf.log")"
rm -f "$W/t.txt"
echo DONE
echo "===== timings ====="; cat "$W/timings.tsv"
echo "===== GPU-run CPU profile (top) ====="; head -25 "$W/profile_flat.txt" 2>/dev/null
