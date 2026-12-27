#!/bin/bash
# The cost of the defaults added after the October build (tier R votes, the
# wide band, pair votes, two-piece long gaps): interval mode with all four off
# against the default, interleaved, three rounds, the final protocol's pinning.
#   feature_cost_bench.sh HOST CERTA_BIN OUT_DIR  (HOST: galaxy or a2)
set -u
host=$1; C=$2; O=$3
cd ~/certa-bench
IDX=idx/grch38.s1v3.cidx
R1=reads/hg002_20M.fq
if [ "$host" = a2 ]; then R2=/data/certa-bench/reads/hg002_20M_2.fq; PIN="numactl --interleave=all"
else R2=reads/hg002_20M_2.fq; PIN="taskset -c 0-63"; fi
[ "$(hostname -s)" = "$host" ] || { echo "not $host" >&2; exit 2; }
mkdir -p $O
TSV=$O/timings.tsv
[ -f $TSV ] || printf "host\tmode\tpipeline\tconfig\trep\twall_s\tuser_s\tsys_s\tmax_rss_kb\n" > $TSV
OFF="--iv-vote-top 0 --iv-wide 0 --iv-pair-votes 0 --long-gaps 0"
run() {  # mode config rep certa-args...
  local mode=$1 cfg=$2 rep=$3; shift 3
  /usr/bin/time -f "%e\t%U\t%S\t%M" -o $O/time.txt $PIN $C map $IDX "$@" -t 64 --intervals -o /dev/null 2> $O/log
  printf "%s\t%s\tcerta-cpu-iv\t%s\t%s\t%s\n" $host $mode "$cfg" $rep "$(cat $O/time.txt)" | tee -a $TSV
  [ $rep = 1 ] && { echo "== $mode $cfg"; grep -E "reads: certified|pairs .*both mates" $O/log; } >> $O/certified.txt
}
cat $R1 $R2 > /dev/null
$PIN $C map $IDX reads/hg002_2M.fq -t 64 --intervals -o /dev/null 2>/dev/null
for rep in 1 2 3; do
  run single-end default $rep $R1
  run single-end "new defaults off" $rep $R1 $OFF
  run paired default $rep $R1 $R2
  run paired "new defaults off" $rep $R1 $R2 $OFF
done
rm -f $O/time.txt $O/log
echo ALL_DONE; touch $O/ALL_DONE
