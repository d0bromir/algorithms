#!/bin/bash
# a2: gap2_emulate.sh [--find | --clean] GENOME NAME...: the records of
# ~/vc/GENOME/NAME.cram with the two-piece realignment of include/certa/gap2.h
# applied by tools/gap2_realign.cpp (a soft clip of >= 10 bases triggers it),
# called and scored by call.sh as NAME_g2; with LONG=1, only the replacements
# whose new CIGAR has a gap of 12 or more bases (the ones the two-piece cost
# makes; shorter gaps score exactly twice BWA-MEM's), as NAME_g2L.
#   --find   only find the replacements ($SCRATCH/GENOME/NAME.changes)
#   --clean  remove the realigned CRAMs and their links
# The CRAM, DeepVariant's examples and temporary files go to $SCRATCH/GENOME
# (default /dev/shm/certa_gap2; a2's disk is full), linked from ~/vc/GENOME.
# REALIGN: the gap2_realign binary (default ~/vc/diag/indel/gap2_realign).
set -euo pipefail
mode=run
case "${1:-}" in --find) mode=find; shift ;; --clean) mode=clean; shift ;; esac
G=$1; shift
V=~/vc; O=$V/$G; S=${SCRATCH:-/dev/shm/certa_gap2}/$G
ST=$V/mamba/envs/happy/bin/samtools; REF=~/certa-bench/idx/ref.fa; R=${REALIGN:-$V/diag/indel/gap2_realign}
sfx=_g2; [ "${LONG:-0}" = 1 ] && sfx=_g2L
mkdir -p $S/tmp
export TMPDIR=$S/tmp
for n in "$@"; do
  m=$n$sfx
  if [ $mode = clean ]; then
    rm -f $S/$m.cram $S/$m.cram.crai $O/$m.cram $O/$m.cram.crai
    continue
  fi
  ch=$S/$n.changes
  if [ ! -s $ch ]; then
    echo "== $(date +%T) $G $n: finding replacements"
    $ST view -T $REF $O/$n.cram | /usr/bin/time -f "%e\t%U\t%S\t%M" -o $S/$n.find.time $R find $REF \
      > $ch.tmp 2> $S/$n.find.log
    mv $ch.tmp $ch
  fi
  [ $mode = find ] && continue
  use=$ch
  if [ "${LONG:-0}" = 1 ]; then
    use=$S/$n.changes_long
    awk -F'\t' '{s = $6; k = 0
      while (match(s, /[0-9]+[ID]/)) { l = substr(s, RSTART, RLENGTH - 1) + 0; if (l > k) k = l; s = substr(s, RSTART + RLENGTH) }
      if (k >= 12) print}' $ch > $use
  fi
  echo "== $(date +%T) $G $n -> $m ($(wc -l < $use) replacements)"
  if [ ! -s $S/$m.cram ]; then
    $ST view -h -T $REF $O/$n.cram | $R apply $use 2> $S/$m.apply.log \
      | $ST sort -@ 16 -m 1G -T $S/tmp/$m.sort -O cram --reference $REF -o $S/$m.cram.tmp -
    mv $S/$m.cram.tmp $S/$m.cram
    $ST index $S/$m.cram
  fi
  ln -sf $S/$m.cram $O/$m.cram
  ln -sf $S/$m.cram.crai $O/$m.cram.crai
  SCRATCH=$S $V/scripts/call.sh $G $m
done
echo "== $(date +%T) done"
