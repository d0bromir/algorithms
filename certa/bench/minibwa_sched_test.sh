#!/bin/bash
# Why minibwa ran slower on galaxy in December 2026 than in October at the
# same CPU time (results/rerun_2026-12/minibwa_test.txt). Single-end, Table 2's
# 20 M HG002 reads, SAM to /dev/null, the index and reads first read into the
# page cache (as final_bench.sh's warm()). Four variants, interleaved, three
# rounds, the order rotating:
#   base  taskset -c 0-63, -t 64     (Table 2's setting)
#   t63   taskset -c 0-63, -t 63     (a core left for minibwa's input thread)
#   hi    taskset -c 64-127, -t 64   (the other half of the cores)
#   free  no taskset (128 cores), -t 64
# Then one base run traced with perf (scheduler events on cores 0-63; perf on
# cores 120-126). Each run records /usr/bin/time (with context switches),
# minibwa's own log (index load, batches), the process's and each thread's
# counters every second (a reader on a core the run does not use: 127, or 63
# for hi), and snapshots before and after: /proc stat, schedstat, vmstat,
# interrupts, meminfo, buddyinfo, pressure, and the cpu.stat of system.slice
# (the Galaxy services) and user.slice. page_cache_folios.py, run before and
# after, gives the folio sizes of the index's and the reads' page cache.
# Before each run the whole machine must be idle (under 1 busy core in 10 s);
# the test stops (ABORTED) if it is not idle within 25 minutes of its start.
# Files go to /dev/shm while the runs go, then to OUT_DIR. TIMED_DONE: the
# last timed run has ended; DONE: everything has. Needs passwordless sudo
# (perf, page frame numbers) and galaxy's 128 cores.
# The 2026-12-27 run's last two steps failed (perf sched timehist needs
# --no-call-graph; perf 6.17 prints sched_switch without field names) and were
# redone afterwards with the commands below.
#   minibwa_sched_test.sh OUT_DIR
set -u
[ $# -eq 1 ] || { echo "usage: minibwa_sched_test.sh OUT_DIR" >&2; exit 2; }
DEADLINE=$(( $(date +%s) + 1500 ))
H=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1"; D=$(cd "$1" && pwd)
cd ~/certa-bench
T=/dev/shm/certa_mtest
mkdir -p $T/snap
B=$HOME/micromamba/envs/certa-bench/bin/minibwa
R=reads/hg002_20M.fq
F_MINI="idx/minibwa.mbw idx/minibwa.l2b"
TCK=$(getconf CLK_TCK)
busy() {  # ticks cores $1-$2 have spent busy (user, nice, system, steal)
  awk -v lo=$1 -v hi=$2 '$1 ~ /^cpu[0-9]+$/ { n = substr($1, 4) + 0
    if (n >= lo && n <= hi) s += $2 + $3 + $4 + $9 } END { printf "%.0f\n", s }' /proc/stat
}
procs() {  # every process's CPU time so far
  ps -eo pid=,user=,cputimes=,nlwp=,comm= 2>/dev/null || ps -eo pid=,user=,time=,nlwp=,comm=
}
finish() { mv $T/* "$D"/ 2>/dev/null; rmdir $T/snap $T 2>/dev/null; touch "$D"/DONE; }
quiet() {
  local b0 c
  while :; do
    b0=$(busy 0 127); sleep 10
    c=$(awk -v d=$(($(busy 0 127) - b0)) -v t=$TCK 'BEGIN { printf "%.2f", d / t / 10 }')
    awk -v c=$c 'BEGIN { exit !(c < 1.0) }' && return
    printf "%s\twaiting: %s cores busy\n" "$(date +%T)" "$c" >> $T/runs.tsv
    if [ $(date +%s) -gt $DEADLINE ]; then
      echo "== $(date +%T) galaxy not idle in time: stopped" >> $T/runs.tsv
      touch $T/ABORTED "$D"/TIMED_DONE; procs > $T/procs_end.txt; finish; exit 1
    fi
  done
}
snap() {  # name: copies of the kernel's counters
  local f
  for f in stat schedstat vmstat interrupts meminfo buddyinfo pressure/cpu pressure/memory; do
    cat /proc/$f > $T/snap/$1.${f//\//_}
  done
  cat /sys/fs/cgroup/system.slice/cpu.stat > $T/snap/$1.system_slice_cpu.stat
  cat /sys/fs/cgroup/user.slice/cpu.stat > $T/snap/$1.user_slice_cpu.stat
}
reader() {  # pid file: the process's and each thread's counters, every second, until it ends
  local P=$1 O=$2
  while [ -d /proc/$P ]; do
    { echo "P $(cut -d')' -f2- /proc/$P/stat 2>/dev/null)"
      grep -sH "" /proc/$P/task/*/schedstat
      grep -sH "ctxt_switches" /proc/$P/task/*/status
    } | awk -v ts=$(date +%s.%N) '
      $1 == "P" { if (NF > 20) print ts, "P", $13, $14, $9, $11, $19; next }
      { split($0, a, "/"); t = a[5]; split(a[6], b, ":") }
      b[1] == "schedstat" { split(b[2], s, " "); r[t] = s[1]; w[t] = s[2]; n[t] = s[3] }
      b[2] == "voluntary_ctxt_switches" { v[t] = b[3] + 0 }
      b[2] == "nonvoluntary_ctxt_switches" { iv[t] = b[3] + 0 }
      END { for (t in r) print ts, t, r[t], w[t], n[t], v[t] + 0, iv[t] + 0 }' >> $O
    sleep 1
  done
}
run() {  # variant rep [perf]
  local v=$1 rep=$2 pin threads lo hi rc id t0 t1 s0 c TP P i PP=
  case $v in
    base) pin="taskset -c 0-63"; threads=64; lo=64; hi=127; rc=127 ;;
    t63)  pin="taskset -c 0-63"; threads=63; lo=64; hi=127; rc=127 ;;
    hi)   pin="taskset -c 64-127"; threads=64; lo=0; hi=63; rc=63 ;;
    free) pin=""; threads=64; lo=; hi=; rc=127 ;;
  esac
  id=$v.$rep${3:+.$3}
  quiet
  cat $F_MINI $R > /dev/null
  if [ "${3:-}" = perf ]; then
    sudo -n taskset -c 120-126 perf record -q -e sched:sched_switch -e sched:sched_wakeup \
      -C 0-63 -m 8M -o $T/sched.data -- sleep 50 > $T/perf_record.log 2>&1 &
    PP=$!
    sleep 3
  fi
  snap $id.a
  s0=0; [ -n "$lo" ] && s0=$(busy $lo $hi)
  t0=$(date +%s.%N)
  /usr/bin/time -f "%e\t%U\t%S\t%M\t%w\t%c" -o $T/time.txt $pin $B map -t $threads idx/minibwa $R > /dev/null 2> $T/err.$id.txt &
  TP=$!
  P=; for i in $(seq 1 50); do P=$(pgrep -P $TP | head -1); [ -n "$P" ] && break; sleep 0.1; done
  [ -n "$P" ] && { taskset -c $rc bash -c "$(declare -f reader); reader $P $T/sched.$id.txt" & }
  wait $TP
  t1=$(date +%s.%N)
  snap $id.b
  c=-; [ -n "$lo" ] && c=$(awk -v d=$(($(busy $lo $hi) - s0)) -v t=$TCK -v s=$(awk -v a=$t0 -v b=$t1 'BEGIN { print b - a }') 'BEGIN { printf "%.2f", d / t / s }')
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$(date -d @${t0%.*} +%T)" "$v" "$rep${3:+ $3}" "$P" "$c" "$(tail -1 $T/time.txt)" | tee -a $T/runs.tsv
  [ -n "$PP" ] && wait $PP
  wait
}
printf "start\tvariant\trep\tpid\tspare_cores_busy\twall_s\tuser_s\tsys_s\tmax_rss_kb\tvol_cs\tinvol_cs\n" > $T/runs.tsv
{ echo "== $(date '+%F %T') start"; uptime
  echo "THP enabled: $(cat /sys/kernel/mm/transparent_hugepage/enabled); defrag: $(cat /sys/kernel/mm/transparent_hugepage/defrag)"
  echo "cgroup of this script: $(cat /proc/self/cgroup)"
  grep -E "^(MemFree|MemAvailable|Cached|Shmem):" /proc/meminfo; cat /proc/buddyinfo
} > $T/state_start.txt
procs > $T/procs_start.txt
taskset -c 0-63 "$B" map -t 64 idx/minibwa reads/hg002_2M.fq > /dev/null 2>&1   # warm-up, as Table 2's sessions
cat $F_MINI $R > /dev/null
for f in idx/minibwa.mbw $R; do sudo -n nice -n 10 python3 "$H/page_cache_folios.py" $f 300; done > $T/folios_start.txt 2>&1
for rep in 1 2 3; do
  case $rep in 1) order="base t63 hi free" ;; 2) order="t63 hi free base" ;; 3) order="hi free base t63" ;; esac
  for v in $order; do run $v $rep; done
done
run base 4 perf
touch "$D"/TIMED_DONE
procs > $T/procs_end.txt
echo "== $(date +%T) timed runs done" >> $T/state_start.txt
sudo -n chown "$(id -un):" $T/sched.data $T/perf_record.log 2>/dev/null
nice -n 10 taskset -c 120-127 perf sched timehist --no-call-graph -i $T/sched.data -s > $T/timehist_summary.txt 2> $T/timehist.err
# sched_switch, as perf 6.17 prints it: "PREV_COMM:PID [PRIO] STATE ==> NEXT_COMM:PID [PRIO]".
# Names are counted with their digits collapsed (kworker/12:1 as kworker/N:N).
nice -n 10 taskset -c 120-127 perf script -i $T/sched.data 2> $T/script.err | awk '
  /sched:sched_switch:/ { s = $0; sub(/.*sched:sched_switch: /, "", s)
    k = index(s, " ==> "); if (!k) next
    l = substr(s, 1, k - 1); r = substr(s, k + 5)
    st = l; sub(/.* /, "", st)
    sub(/ \[[0-9]+\] [^ ]*$/, "", l); sub(/:[0-9]+$/, "", l)
    sub(/ \[[0-9]+\]$/, "", r); sub(/:[0-9]+$/, "", r)
    g = r; gsub(/[0-9]+/, "N", g)
    sw++
    if (l == "minibwa" && st ~ /^R/) { pre[g]++; np++ }
    if (r != "minibwa" && r !~ /^swapper/) oth[g]++ }
  END { print "sched_switch events on cores 0-63:", sw
    print "minibwa threads switched out while runnable (" np "), by the task that ran next:"
    for (k in pre) printf "  %8d %5.1f %%  %s\n", pre[k], 100 * pre[k] / np, k
    print "other tasks switched in on cores 0-63 (not idle, not minibwa):"
    for (k in oth) printf "  %8d %s\n", oth[k], k }' > $T/preemptions.txt
for f in idx/minibwa.mbw $R; do sudo -n nice -n 10 python3 "$H/page_cache_folios.py" $f 300; done > $T/folios_end.txt 2>&1
echo "== $(date +%T) end" >> $T/state_start.txt
finish
