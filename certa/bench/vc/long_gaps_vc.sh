#!/bin/bash
# a2: long_gaps_vc.sh BUILD_DIR GENOME...: the variant-calling subsets mapped
# by BUILD_DIR/certa as S_wpair was (--intervals --iv-pair all --iv-rescue
# local --mapq pair -t 64), with --long-gaps 0 (S_lg0) and 1 (S_lg1); the
# records overlapping the targets sorted into $SCRATCH/GENOME/NAME.cram,
# linked from ~/vc/GENOME, called and scored by call.sh. The reads are
# vc_subset.sh's (the union of the five target CRAMs' primary records), from
# ~/vc/subset_GENOME, or extracted into $SCRATCH/subset_GENOME when that has
# none. Then each mapping again, back to back, to /dev/null for its cost
# ($SCRATCH/GENOME/S_lg*.cost*.time). SCRATCH: default /dev/shm/certa_gap2
# (a2's disk is full).
set -euo pipefail
C=$1/certa; shift
V=~/vc; SC=${SCRATCH:-/dev/shm/certa_gap2}
ST=$V/mamba/envs/happy/bin/samtools; REF=~/certa-bench/idx/ref.fa
IDX=~/certa-bench/idx/grch38.s1v3.cidx; T=$V/targets.bed
TV="/usr/bin/time -f %e\t%U\t%S\t%M"
OPTS="--intervals --iv-pair all --iv-rescue local --mapq pair -t 64"
step() { echo "== $(date +%T) $*"; }
for G in "$@"; do
  O=$V/$G; S=$SC/$G; mkdir -p $S/tmp
  R=$V/subset_$G
  if [ ! -s $R/R2.fq ]; then
    R=$SC/subset_$G; mkdir -p $R
    if [ ! -s $R/R2.fq ]; then
      step "$G reads"
      { $ST view -H -T $REF $O/minibwa.cram
        for m in ivcal pair pairt2t minibwa bwa-mem2; do $ST view -T $REF -F 0x900 $O/$m.cram; done \
          | awk 'BEGIN{FS=OFS="\t"} { k = $1 "\t" int($2 / 64) % 4; if (!(k in s)) { s[k] = 1; print } }'
      } | $ST collate -u -O - $R/col | $ST fastq -n -1 $R/R1.fq -2 $R/R2.fq -s $R/single.fq -0 /dev/null - \
          2> $R/fastq.log
    fi
  fi
  for lg in 0 1; do
    n=S_lg$lg
    if [ ! -s $S/$n.cram.crai ]; then
      step "$G map $n"
      $TV -o $S/$n.map.time $C map $IDX $R/R1.fq $R/R2.fq $OPTS --long-gaps $lg -o /dev/stdout 2> $S/$n.log \
        | $ST view -@ 8 -u -L $T - \
        | $ST sort -@ 16 -m 1G -T $S/tmp/$n.sort -O cram --reference $REF -o $S/$n.cram.tmp -
      mv $S/$n.cram.tmp $S/$n.cram
      $ST index $S/$n.cram
    fi
    ln -sf $S/$n.cram $O/$n.cram
    ln -sf $S/$n.cram.crai $O/$n.cram.crai
  done
  SCRATCH=$S $V/scripts/call.sh $G S_lg0 S_lg1
done
for G in "$@"; do  # the cost, back to back: 0, 1, 0, 1
  S=$SC/$G; R=$V/subset_$G; [ -s $R/R2.fq ] || R=$SC/subset_$G
  for k in 1 2; do
    for lg in 0 1; do
      [ -s $S/S_lg$lg.cost$k.time ] && continue
      step "$G cost run $k, --long-gaps $lg"
      $TV -o $S/S_lg$lg.cost$k.time $C map $IDX $R/R1.fq $R/R2.fq $OPTS --long-gaps $lg -o /dev/null 2> /dev/null
    done
  done
done
step "done"
