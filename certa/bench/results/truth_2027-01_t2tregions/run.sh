#!/bin/bash
# Test H's estimate (truth_t2t_regions.py), then the post hoc check (posthoc.py, written after PLAN.txt's rule
# was read).
set -e
R=/data/mybook/scratch/certa/t2tregions_2027-01; S=$R/src/certa/bench; F=/data/mybook/scratch/certa/far_2027-01
export OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8
A=(/data/mybook/scratch/certa/labels6/H_fix40/truth.npz "$HOME/certa-bench/idx/ref.fa.fai"
   "$HOME/vc/hs1ToHg38.over.chain" "$HOME/certa-data/truth/strat" $F/H_off.npz $F/H_t2toff.npz
   "$HOME/certa-trace/runs/hg005/place/t2t.npz" --index "$HOME/certa-t2t/hs1.cidx"
   --time default=$F/H_off.time --time t2t=$F/H_t2toff.time)
echo "== $(date -u '+%F %T') UTC start"
md5sum /data/mybook/scratch/certa/labels6/H_fix40/truth.npz $F/H_off.npz $F/H_t2toff.npz \
  ~/certa-trace/runs/hg005/place/t2t.npz ~/vc/hs1ToHg38.over.chain \
  ~/certa-data/truth/strat/Union/GRCh38_alllowmapandsegdupregions.bed.gz \
  ~/certa-data/truth/strat/Union/GRCh38_alldifficultregions.bed.gz | sed "s#$HOME#~#" > $R/inputs.md5
nice -n 10 taskset -c 64-71 /usr/bin/time -f '%e %U %S %M' -o $R/H.time /usr/bin/python3 $S/truth_t2t_regions.py \
  "${A[@]}" --label 'test H (HG005, held out)' --tsv $R/H.tsv > $R/H.md 2> $R/H.log
echo "== $(date -u '+%F %T') UTC estimate done"
nice -n 10 taskset -c 64-71 /usr/bin/time -f '%e %U %S %M' -o $R/posthoc.time /usr/bin/python3 \
  $S/results/truth_2027-01_t2tregions/posthoc.py "${A[@]}" > $R/posthoc.md 2> $R/posthoc.log
echo "== $(date -u '+%F %T') UTC done"
