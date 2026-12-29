#!/bin/bash
# galaxy: dv_final.sh BUILD_DIR TAG=OPTIONS...: the vc subsets of HG002 and
# HG005, or of GENOMES (dv_map.sh's extraction from vc_map.sh's target
# records, CRAM or BAM; done once for every TAG) mapped by
# BUILD_DIR/certa with --intervals --iv-pair all -t 64 and each TAG's
# OPTIONS; the records overlapping the targets, sorted, as
# ~/vc/G/S_TAG.cram (+ .crai, .md5; timed into .time) for dv_relay_cram.sh.
# CRAM is about a third of the BAM, which the relay through a third machine
# (3 MB/s) needs. PINC and AUXC: the cores of certa and of samtools (default
# 0-63 and 64-127; on a shared host, fewer for samtools). KEEP_SUBSETS=1
# keeps the reads for another build's run.
set -euo pipefail
C=$1/certa; shift
V=~/vc; ST=~/micromamba/envs/certa-bench/bin/samtools; REF=~/certa-bench/idx/ref.fa
IDX=~/certa-bench/idx/grch38.s1v3.cidx; T=$V/targets.bed
TV="/usr/bin/time -f %e\t%U\t%S\t%M"
PINC=${PINC:-0-63}; AUXC=${AUXC:-64-127}; NA=$(taskset -c "$AUXC" nproc)
step() { echo "== $(date +%T) $*"; }
for G in ${GENOMES:-HG002 HG005}; do
  O=$V/$G; S=$V/subset_$G; mkdir -p $S
  if [ ! -s $S/R2.fq ]; then
    step "$G reads"
    src=()
    for m in ivcal pair pairt2t minibwa bwa-mem2; do
      if [ -s $O/$m.cram ]; then src+=($O/$m.cram); elif [ -s $O/$m.bam ]; then src+=($O/$m.bam); fi
    done
    hdr=$O/minibwa.cram; [ -s $hdr ] || hdr=$O/minibwa.bam
    { $ST view -H $hdr
      for f in "${src[@]}"; do taskset -c $AUXC $ST view -T $REF -F 0x900 $f; done \
        | awk 'BEGIN{FS=OFS="\t"} { k = $1 "\t" int($2 / 64) % 4; if (!(k in s)) { s[k] = 1; print } }'
    } | taskset -c $AUXC $ST collate -u -O - $S/col | taskset -c $AUXC $ST fastq -n -1 $S/R1.fq -2 $S/R2.fq \
        -s $S/single.fq -0 /dev/null - 2> $S/fastq.log
  fi
  for spec in "$@"; do
    tag=${spec%%=*}; opts=${spec#*=}; n=S_$tag
    [ -s $O/$n.cram.md5 ] && continue
    step "$G map $n: $opts"
    # shellcheck disable=SC2086  # the options are words
    taskset -c $PINC $TV -o $O/$n.time $C map $IDX $S/R1.fq $S/R2.fq --intervals --iv-pair all -t 64 -o /dev/stdout \
        $opts 2> $O/$n.log | taskset -c $AUXC $ST view -@ $(( NA < 8 ? NA : 8 )) -u -L $T - \
      | taskset -c $AUXC $ST sort -@ $(( NA < 16 ? NA : 16 )) -m 2G -T $S/sort.$n -O cram --reference $REF -o $O/$n.cram -
    taskset -c $AUXC $ST index $O/$n.cram
    md5sum < $O/$n.cram > $O/$n.cram.md5
    cat $O/$n.time
  done
done
[ "${KEEP_SUBSETS:-0}" = 1 ] || rm -f $V/subset_HG00?/R1.fq $V/subset_HG00?/R2.fq $V/subset_HG00?/single.fq
step "done"
