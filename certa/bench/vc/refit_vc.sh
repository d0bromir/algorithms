#!/bin/bash
# a2: refit_vc.sh NAME=BUILD_DIR... -- GENOME...: the variant-calling subsets
# mapped by each BUILD_DIR/certa as S_lg1 was (long_gaps_vc.sh: --intervals
# --iv-pair all --iv-rescue local --mapq pair -t 64, --long-gaps 1, the
# default), the records overlapping the targets sorted into
# ~/vc/GENOME/NAME.cram, then called and scored by call.sh. The reads are
# vc_subset.sh's, from ~/vc/subset_GENOME or else $SUBSETS/subset_GENOME
# (default /dev/shm/certa_gap2). Then each mapping again, back to back, to
# /dev/null for its cost (~/vc/GENOME/NAME.cost{1,2}.time; COST=0: none). A
# mapping whose CRAM or cost exists is not repeated. SCRATCH (default
# /dev/shm/certa_refit) takes the sort's and DeepVariant's temporary files.
set -euo pipefail
names=(); builds=()
while [ $# -gt 0 ] && [ "$1" != -- ]; do names+=("${1%%=*}"); builds+=("${1#*=}"); shift; done
[ $# -gt 0 ] && shift
V=~/vc; SC=${SCRATCH:-/dev/shm/certa_refit}; SUB=${SUBSETS:-/dev/shm/certa_gap2}
ST=$V/mamba/envs/happy/bin/samtools; REF=~/certa-bench/idx/ref.fa
IDX=~/certa-bench/idx/grch38.s1v3.cidx; T=$V/targets.bed
TV="/usr/bin/time -f %e\t%U\t%S\t%M"
OPTS="--intervals --iv-pair all --iv-rescue local --mapq pair -t 64"
step() { echo "== $(date +%T) $*"; }
reads() { local R=$V/subset_$1; [ -s $R/R2.fq ] || R=$SUB/subset_$1; echo "$R/R1.fq $R/R2.fq"; }
for G in "$@"; do
  O=$V/$G; S=$SC/$G; mkdir -p $S/tmp
  for i in "${!names[@]}"; do
    n=${names[$i]}; C=${builds[$i]}/certa
    if [ ! -s $O/$n.cram.crai ]; then
      step "$G map $n (certa $(md5sum < $C | cut -c1-32))"
      $TV -o $O/$n.map.time $C map $IDX $(reads $G) $OPTS -o /dev/stdout 2> $O/$n.log \
        | $ST view -@ 8 -u -L $T - \
        | $ST sort -@ 16 -m 1G -T $S/tmp/$n.sort -O cram --reference $REF -o $O/$n.cram.tmp -
      mv $O/$n.cram.tmp $O/$n.cram
      $ST index $O/$n.cram
    fi
  done
  SCRATCH=$S $V/scripts/call.sh $G "${names[@]}"
done
[ "${COST:-1}" = 1 ] || { step "done (no cost runs)"; exit 0; }
for G in "$@"; do  # the cost, back to back: each name in turn, twice
  for k in 1 2; do
    for i in "${!names[@]}"; do
      n=${names[$i]}
      [ -s $V/$G/$n.cost$k.time ] && continue
      step "$G cost run $k, $n"
      $TV -o $V/$G/$n.cost$k.time ${builds[$i]}/certa map $IDX $(reads $G) $OPTS -o /dev/null 2> /dev/null
    done
  done
done
step "done"
