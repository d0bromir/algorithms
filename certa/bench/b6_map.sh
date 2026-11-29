#!/bin/bash
# B6 copy-specific resolution: extract B5 phantom reads, map to CHM13 + GRCh38,
# lift CHM13 placements to GRCh38, compare loci, validate missing-copy enrichment.
# Disk-safe: all outputs in /dev/shm (RAM).
set -uo pipefail
cd /dev/shm/a2
echo "== $(date +%T) extract phantom reads"
python3 b6_copyresolve.py ~/certa-bench/idx/ref.fa \
  ~/certa-data/truth/strat/SegmentalDuplications/GRCh38_segdups.bed.gz \
  /dev/shm/a2/b2/base.sam /dev/shm/a2/phantom.fa
echo "== $(date +%T) map phantom to CHM13"
minimap2 -x sr -t 32 --secondary=no ~/_paper_work/hs1.fa /dev/shm/a2/phantom.fa \
  > /dev/shm/a2/phantom_hs1.sam 2>/dev/shm/a2/phantom_hs1.log
echo "== $(date +%T) map phantom to GRCh38"
minimap2 -x sr -t 32 --secondary=no ~/certa-bench/idx/ref.fa /dev/shm/a2/phantom.fa \
  > /dev/shm/a2/phantom_grch38.sam 2>/dev/shm/a2/phantom_grch38.log
echo "== $(date +%T) analyze"
python3 b6_analyze.py /dev/shm/a2/phantom_hs1.sam /dev/shm/a2/phantom_grch38.sam \
  ~/headroom/hs1ToHg38.over.chain.gz ~/certa-truth/B/truth.npz
echo DONE
