#!/bin/bash
# near_md5.sh SAMTOOLS CRAM...: for each CRAM, the md5 of its decoded records (the SAM body) with TLEN as its
# absolute value, then as decoded. Decoders regenerate TLEN and differ in its sign for mates that start at the
# same position (samtools 1.24 on galaxy, 1.18 on a2), so records compared across hosts use the first
# (results/truth_2026-12_near: the off runs against S_refit, which only a2 holds).
set -u
ST=$1; shift; REF=~/certa-bench/idx/ref.fa
for F in "$@"; do
  [ -s "$F" ] || { echo "missing $F"; continue; }
  d=$(mktemp -d); mkfifo "$d/p"
  md5sum < "$d/p" > "$d/plain" &
  $ST view -T $REF "$F" | tee "$d/p" | awk -F'\t' -v OFS='\t' '{ if ($9 < 0) $9 = -$9; print }' | md5sum > "$d/abs"
  wait
  p=$F; case $p in "$HOME"/*) p="~/${p#"$HOME"/}" ;; esac
  echo "$(cut -c1-32 "$d/abs") |TLEN|, $(cut -c1-32 "$d/plain") as decoded: $p ($($ST --version | head -n 1))"
  rm -rf "$d"
done
