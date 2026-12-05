#!/bin/bash
# Pillar C C3 — GPU overhead diagnosis: nsys-profile a GPU single-end run to split
# kernel / memcpy / synchronize time, and sweep --batch to see overhead scaling.
# Uses the existing CUDA build (c3/build_gpu). Disk-safe: /dev/shm, SAM /dev/null.
set -uo pipefail
W=/dev/shm/a2/c3
GPU="$W/build_gpu/certa"
IDX=~/certa-bench/idx/grch38.s1v3.cidx
PIN="taskset -c 0-63"
export PATH=/usr/local/cuda/bin:$PATH
cd /dev/shm/a2
[ -f sub_1.fq ] || head -n 16000000 ~/certa-truth/B/B_1.fq > sub_1.fq
head -4000000 sub_1.fq > "$W/se1m.fq"   # 1M reads

echo "== $(date +%T) nsys profile GPU SE 1M reads"
$PIN nsys profile --stats=true -o "$W/nsys_se" -f true \
  "$GPU" map "$IDX" "$W/se1m.fq" -t 64 --intervals --gpu --device 0 -o /dev/null > "$W/nsys_se.txt" 2>&1
echo "--- CUDA API summary (time%) ---"
sed -n '/cuda_api_sum/,/^$/p' "$W/nsys_se.txt" | head -20
echo "--- GPU kernel summary ---"
sed -n '/cuda_gpu_kern_sum/,/^$/p' "$W/nsys_se.txt" | head -12
echo "--- GPU memory ops ---"
sed -n '/cuda_gpu_mem_time_sum/,/^$/p' "$W/nsys_se.txt" | head -12
sed -n '/cuda_gpu_mem_size_sum/,/^$/p' "$W/nsys_se.txt" | head -12

echo "== $(date +%T) batch sweep GPU SE 4M reads (wall s)"
for b in 100000 500000 1000000 2000000 4000000; do
  /usr/bin/time -f "%e wall %U user %S sys" -o "$W/bt.txt" \
    $PIN "$GPU" map "$IDX" sub_1.fq -t 64 --intervals --gpu --device 0 --batch "$b" -o /dev/null 2>/dev/null
  echo "batch=$b $(cat "$W/bt.txt")"
done
echo "== $(date +%T) CPU SE 4M reference"
/usr/bin/time -f "%e wall %U user %S sys" -o "$W/bt.txt" \
  $PIN /dev/shm/a2/c2/certa_base map "$IDX" sub_1.fq -t 64 --intervals -o /dev/null 2>/dev/null
echo "cpu $(cat "$W/bt.txt")"
rm -f "$W/bt.txt" "$W/se1m.fq"
echo DONE
