#!/bin/bash
# The headroom of the slow mappers' patterns (headroom.py) on 2 M HG002 reads
# (single-end), galaxy: the reads CERTA leaves uncertified (fallback mode,
# --unc-tags) with its default, --full-cert and --full-cert --index2 (q = 15);
# Yara -e 4 -y full (<= 6 edits) on every read; and Yara -e 8 -y full (<= 12
# edits), timed, on the reads still uncertified with --full-cert --index2.
#   headroom_bench.sh CERTA_BIN OUT_DIR     (writes OUT_DIR/headroom.txt)
set -u
C=$1; O=$2
cd ~/certa-bench
E=$HOME/micromamba/envs/certa-slow/bin
S=idx/slow
IDX=idx/grch38.s1v3.cidx
IDX2=idx/grch38.s1q15.cidx
R1=reads/hg002_2M.fq
PIN="taskset -c 0-63"
HR=$(dirname "$C")/../bench/headroom.py
N=$(( $(wc -l < $R1) / 4 ))
mkdir -p "$O"
$PIN "$C" map $IDX $R1 -t 64 --unc-tags -o /dev/null -u "$O/unc_default.fq" 2> "$O/certa_default.log"
$PIN "$C" map $IDX $R1 -t 64 --full-cert --unc-tags -o /dev/null -u "$O/unc_fullcert.fq" 2> "$O/certa_fullcert.log"
$PIN "$C" map $IDX $R1 -t 64 --full-cert --index2 $IDX2 --unc-tags -o /dev/null -u "$O/unc_index2.fq" 2> "$O/certa_index2.log"
$PIN "$E/yara_mapper" -e 4 -y full -t 64 -o "$O/yara_e4.sam" $S/yara_grch38 $R1 > "$O/yara_e4.log" 2>&1
/usr/bin/time -f "%e %U %S %M" -o "$O/yara_e8.time" $PIN "$E/yara_mapper" -e 8 -y full -t 64 -o "$O/yara_e8.sam" \
  $S/yara_grch38 "$O/unc_index2.fq" > "$O/yara_e8.log" 2>&1
{
  python3 "$HR" "$O/yara_e4.sam" $N "default=$O/unc_default.fq" "full-cert=$O/unc_fullcert.fq" \
    "full-cert --index2=$O/unc_index2.fq"
  python3 - "$O/yara_e8.sam" "$O/yara_e8.time" "$O/unc_index2.fq" $N "$("$E/yara_mapper" --version 2>&1 | grep -m1 -oE '[0-9]+\.[0-9]+\.[0-9]+')" <<'PY'
import sys
sam, tm, unc, n, ver = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
names = [l[1:].split()[0] for i, l in enumerate(open(unc)) if i % 4 == 0]
best = {}
for line in open(sam):
    if line[0] == '@': continue
    t = line.split('\t'); flag = int(t[1])
    if flag & 0x904: continue
    nm = next(int(x[5:]) for x in t[11:] if x.startswith('NM:i:'))
    best[t[0]] = min(nm, best.get(t[0], 99))
wall, user = (float(x) for x in open(tm).read().split()[:2])
hist = [sum(1 for r in names if best.get(r) == d) for d in range(13)]
none = sum(1 for r in names if r not in best or best[r] > 12)
print(f'\n== beyond 6 edits: Yara {ver} -e 8 -y full (every alignment with <= 8 % errors, 12 edits at 150 bp) on the '
      f'{len(names):,} reads still uncertified with --full-cert --index2; {wall:.1f} s wall, {user:,.1f} s user on 64 cores')
print('best edit count: ' + ', '.join(f'{d}: {c}' for d, c in enumerate(hist)) + f'; none within 12 edits: {none}')
p = lambda x: f'{100 * x / n:.2f}'
print(f'as shares of all 2 M reads: <= 6 edits {p(sum(hist[:7]))} %, 7-11 edits {p(sum(hist[7:12]))} %, '
      f'12 edits {p(hist[12])} %, none within 12 edits {p(none)} %')
PY
} > "$O/headroom.txt"
rm -f "$O"/*.sam "$O"/unc_*.fq
echo done > "$O/done"
