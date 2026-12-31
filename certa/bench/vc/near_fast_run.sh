#!/bin/bash
# galaxy: near_fast_run.sh R (results/truth_2026-12_near_fast): builds R/src (main plus the cheaper near search)
# into R/build, then maps the vc subsets of HG002, HG005 and HG001 by dv_final.sh, --near-copies off and cap in
# turn (each cap run right after its off run), without and with --t2t, while busy_sampler.py logs the CPU used
# outside this session (busy.tsv). Then: the subsets' md5 (subsets.md5), each CRAM's records against
# truth_2026-12_near's (near_md5.sh, GENOME.TAG.md5), the costs (costs.tsv: genome, name, CPU s, peak KiB, start
# and end epoch s) and near_fast_rule.py's verdict (rule.out). certa on cores 0-63, samtools and checks on 64-95.
set -euo pipefail
R=$1; V=$R/src/certa/bench/vc
ST=~/micromamba/envs/certa-bench/bin/samtools
GS="${GENOMES:-HG002 HG005 HG001}"
step() { echo "== $(date -u '+%F %T') UTC $*"; }
if [ ! -x $R/build/certa ]; then
  step build
  taskset -c 0-63 cmake -S $R/src/certa -B $R/build -DCERTA_CUDA=OFF > $R/build.cmake.log 2>&1
  taskset -c 0-63 cmake --build $R/build -j32 --target certa > $R/build.log 2>&1
fi
md5sum $R/build/certa | sed "s#$HOME#~#"
taskset -c 96-127 /usr/bin/python3 $V/busy_sampler.py 30 > $R/busy.tsv 2>&1 &
BP=$!
trap 'kill $BP 2>/dev/null || true' EXIT
B="--iv-rescue local --mapq pair"
T="--t2t $HOME/certa-t2t/hs1.cidx --t2t-chain $HOME/vc/hs1ToHg38.over.chain"
GENOMES="$GS" PINC=0-63 AUXC=64-95 KEEP_SUBSETS=1 bash $V/dv_final.sh $R/build \
  "fastoff=$B" "fast=$B --near-copies cap" "t2tfastoff=$B $T" "t2tfast=$B $T --near-copies cap"
step subsets
for G in $GS; do md5sum ~/vc/subset_$G/R1.fq ~/vc/subset_$G/R2.fq; done | sed "s#$HOME#~#g" > $R/subsets.md5
cat $R/subsets.md5
for G in $GS; do rm -f ~/vc/subset_$G/R1.fq ~/vc/subset_$G/R2.fq ~/vc/subset_$G/single.fq; done
step "records (near_md5.sh: truth_2026-12_near's CRAM, then this build's)"
for G in $GS; do
  for p in "nearoff fastoff" "near fast" "t2tnearoff t2tfastoff" "t2tnear t2tfast"; do
    set -- $p
    taskset -c 64-95 bash $V/near_md5.sh $ST ~/vc/$G/S_$1.cram ~/vc/$G/S_$2.cram > $R/$G.$2.md5
  done
done
step costs
for G in $GS; do
  for n in fastoff fast t2tfastoff t2tfast; do
    f=~/vc/$G/S_$n.time
    awk -F'\t' -v g=$G -v n=S_$n -v e=$(stat -c %Y $f) 'END { printf "%s %s %.2f %d %d %d\n", g, n, $2 + $3, $4, e - $1, e }' $f
  done
done > $R/costs.tsv
cat $R/costs.tsv
kill $BP 2>/dev/null || true
/usr/bin/python3 $V/near_fast_rule.py $R | tee $R/rule.out
step done
