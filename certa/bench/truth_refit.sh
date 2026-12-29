#!/bin/bash
# truth_refit.sh: both --mapq pair models fitted again on the records of the
# current build with the labels from the pair certificate (truth_label.py's
# src 2, mostly segmental duplications; bench/VALIDATION_RESULTS.md, "Labels
# from the pair certificate"), against the same fits on the labels from the
# mates' own edit certificates alone, on the same records.
#   truth_refit.sh features BUILD_DIR HS1_CIDX CHAIN OUT_DIR PAIR_TRUTH_DIR
#   truth_refit.sh fit OUT_DIR PAIR_TRUTH_DIR
#   truth_refit.sh holdout OUT_DIR PAIR_TRUTH_DIR H_PLACE_DIR
#   truth_refit.sh check BUILD_DIR HS1_CIDX CHAIN OUT_DIR
#   truth_refit.sh segdup OUT_DIR PAIR_TRUTH_DIR H_PLACE_DIR B_PLACE_DIR
# PAIR_TRUTH_DIR holds B/truth.npz and H/truth.npz: truth_label.py's truths of
# tests B and H with the pair labels. Test A has none, so its edit labels
# serve both fits. HS1_CIDX, CHAIN and H_PLACE_DIR are those of truth_pair.sh.
# - features: tests A, B and H with --t2t --feature-tags --long-gaps 0,
#   labelled with the edit labels (X.edit.npz) and, by `relabel`, with the
#   pair labels (X.pair.npz). --mapq pair reads each mate's certified
#   alignment (its NM, clips and score, and the pair's TLEN); --long-gaps 1
#   shows some records aligned again at the same locus, so their SAM fields
#   are not the model's inputs. Fitted on such features, the trees' replay
#   differed from CERTA's MAPQ on 0.04 % of test A's mates (2026-12-28);
# - fit: the pair model and the T2T model, each fitted on both labels and
#   cross-validated on HG002 (fitted on the even pairs, scored on the odd
#   pairs at matched N with both truths and by label source: cv_*.md); then
#   the final fits on every pair, on both labels (refit_{pair,t2t}_{pair,
#   edit}labels.h; the one the rules pick is copied to include/certa/ as
#   mapq_model.h or mapq_model_t2t.h);
# - holdout (run once): HG005, the committed models against the refits,
#   ranked by the model's Phred, with both truths and by label source
#   (holdout_H_*.md), and the other aligners' placements.
# - check (a build with the headers the rules picked, in
#   BUILD_DIR/../include/certa): --mapq pair, without and with --t2t, on tests
#   A and B: CERTA's MAPQ in a default run (--long-gaps 1) against this
#   script's replay of the trees on the features (--long-gaps 0) of the same
#   placements (X.check_{pair,t2t}.replay). The mapping and the replay run one
#   after the other, each alone: memory.
# - segdup (2026-12-29, after the rules had picked): the mates in GIAB's
#   segmental duplications, where minibwa's MAPQ had ranked the pair-labelled
#   mates 5-10 % better than the committed models (VALIDATION_RESULTS.md,
#   "Labels from the pair certificate"). HG005 with the committed models and
#   the refits (segdup_H_*.md); test B's odd pairs with the cross-validation
#   fits (segdup_B_*.md: the refits were fitted on all of B, the committed
#   models on all of B's edit labels). Those pair-labelled (src2) and all
#   labelled (all), at the shares of N and at minibwa's count of mates with
#   MAPQ >= 40 there, that section's N. B_PLACE_DIR: test B's placements by
#   the other aligners (truth_t2t.py place files, X.npz).
# The rules, fixed before the runs (2026-12-28):
# - labels: for each model, the fit on the pair labels replaces the fit on the
#   edit labels if, on test B's odd pairs scored with the pair labels, it
#   misplaces fewer mates per million at two of the three N and more by over
#   5 % at none, there or on the edit labels alone;
# - holdout: the refit on the labels the first rule picks replaces the
#   committed model unless, on HG005 scored with the pair labels, it misplaces
#   more than 5 % more mates at two or more of the four N (the rule of
#   2026-11-20).
# PIN and AUX (taskset prefixes) can be set; on a shared host both may name
# the same cores. MEM_GIB: the available memory (MemAvailable, GiB) to wait
# for before each mapping, at most an hour.
set -euo pipefail
step=$1; shift
T=$(cd "$(dirname "$0")" && pwd)
W=~/certa-truth; FAI=~/certa-bench/idx/ref.fa.fai; IDX=~/certa-bench/idx/grch38.s1v3.cidx
PIN=${PIN:-taskset -c 0-63}; AUX=${AUX:-taskset -c 64-127}; MEM_GIB=${MEM_GIB:-0}
TV="/usr/bin/time -f %e\t%U\t%S\t%M"
IV="--intervals --iv-mapq cert --iv-pair all --iv-rescue local -t 64 -o /dev/stdout"
P="$AUX python3 $T/truth_mapq_pair.py"
INC=$T/../include/certa  # the committed models
reads() { echo "$W/$1/${1}_1.fq $W/$1/${1}_2.fq"; }
memwait() {
  for _ in $(seq 360); do
    [ "$(awk '/^MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo)" -ge "$MEM_GIB" ] && return 0
    sleep 10
  done
  echo "less than $MEM_GIB GiB available for an hour" >&2; exit 1
}
waitall() { for p in "$@"; do wait "$p"; done; }  # fails if any of them failed
case $step in
features)
  C=$1/certa; T2T="--t2t $2 --t2t-chain $3"; O=$(mkdir -p "$4" && cd "$4" && pwd); PT=$(cd "$5" && pwd)
  for X in A B H; do
    if [ ! -s $O/$X.edit.npz ]; then
      memwait
      echo "== $(date +%T) $X: --t2t --feature-tags --long-gaps 0"
      $PIN $TV -o $O/$X.time $C map $IDX $(reads $X) $IV --mapq-limit 10 --feature-tags --long-gaps 0 $T2T \
        2> $O/$X.log \
        | $P feat $W/$X/truth.npz $FAI $O/$X.edit.npz
    fi
    if [ $X != A ] && [ ! -s $O/$X.pair.npz ]; then
      echo "== $(date +%T) $X: the pair labels"
      $P relabel $O/$X.edit.npz $PT/$X/truth.npz $O/$X.pair.npz
    fi
  done ;;
fit)
  O=$(cd "$1" && pwd); PT=$(cd "$2" && pwd)
  D6="--depth 6 --rounds 400"  # the T2T model's depth and rounds, as committed
  F="$PIN python3 $T/truth_mapq_pair.py fit --workers 15"
  cp $INC/mapq_model.h $O/committed_pair.h; cp $INC/mapq_model_t2t.h $O/committed_t2t.h
  # Three fits at a time (16 processes each); two evaluations at a time (memory), each scoring in 16 processes.
  echo "== $(date +%T) fits"
  $F --cv $O/A.edit.npz $O/B.edit.npz > $O/cv_pair_editlabels.h 2> $O/cv_pair_editlabels.log & p1=$!
  $F --cv $O/A.edit.npz $O/B.pair.npz > $O/cv_pair_pairlabels.h 2> $O/cv_pair_pairlabels.log & p2=$!
  $F --cv --t2t $D6 $O/A.edit.npz $O/B.edit.npz > $O/cv_t2t_editlabels.h 2> $O/cv_t2t_editlabels.log & p3=$!
  waitall $p1 $p2 $p3
  $F --cv --t2t $D6 $O/A.edit.npz $O/B.pair.npz > $O/cv_t2t_pairlabels.h 2> $O/cv_t2t_pairlabels.log & p1=$!
  $F $O/A.edit.npz $O/B.pair.npz > $O/refit_pair_pairlabels.h 2> $O/refit_pair_pairlabels.log & p2=$!
  $F --t2t $D6 $O/A.edit.npz $O/B.pair.npz > $O/refit_t2t_pairlabels.h 2> $O/refit_t2t_pairlabels.log & p3=$!
  waitall $p1 $p2 $p3
  $F $O/A.edit.npz $O/B.edit.npz > $O/refit_pair_editlabels.h 2> $O/refit_pair_editlabels.log & p1=$!
  $F --t2t $D6 $O/A.edit.npz $O/B.edit.npz > $O/refit_t2t_editlabels.h 2> $O/refit_t2t_editlabels.log & p2=$!
  echo "== $(date +%T) cross-validation"
  M="--model $O/cv_pair_editlabels.h --model $O/cv_pair_pairlabels.h --model $O/cv_t2t_editlabels.h"
  M="$M --model $O/cv_t2t_pairlabels.h --model $O/committed_pair.h --model $O/committed_t2t.h"
  S="--shares 0.9975,0.9944,0.9558"
  $P eval --workers 16 --half $S $M $PT/B/truth.npz $O/B.pair.npz > $O/cv_B_pairlabels.md & p3=$!
  waitall $p1 $p2 $p3
  $P eval --workers 16 --half $S $M $W/B/truth.npz $O/B.edit.npz > $O/cv_B_editlabels.md & p1=$!
  $P eval --workers 16 --half --src 1 $S $M $PT/B/truth.npz $O/B.pair.npz > $O/cv_B_src1.md & p2=$!
  waitall $p1 $p2
  $P eval --workers 16 --half --src 2 $S $M $PT/B/truth.npz $O/B.pair.npz > $O/cv_B_src2.md & p1=$!
  $P eval --workers 16 --half --shares 0.9413,0.8310 $M $W/A/truth.npz $O/A.edit.npz > $O/cv_A.md & p2=$!
  waitall $p1 $p2 ;;
holdout)
  O=$(cd "$1" && pwd); PT=$(cd "$2" && pwd); HP=$(cd "$3" && pwd)
  M="--model $O/committed_pair.h --model $O/refit_pair_editlabels.h --model $O/refit_pair_pairlabels.h"
  M="$M --model $O/committed_t2t.h --model $O/refit_t2t_editlabels.h --model $O/refit_t2t_pairlabels.h"
  R=(minibwa=$HP/minibwa.npz bwa-mem2=$HP/bwa-mem2.npz strobealign=$HP/strobealign.npz minimap2=$HP/minimap2.npz)
  S="--shares 0.9975,0.9929,0.98,0.95"
  # Two evaluations at a time (about 19 GB each), each scoring in 16 processes: the same MAPQ as one, where
  # one took 70 minutes per evaluation of test B's odd pairs (2026-12-28).
  echo "== $(date +%T) HG005"
  $P eval --workers 16 $S $M $PT/H/truth.npz $O/H.pair.npz "${R[@]}" > $O/holdout_H_pairlabels.md & p1=$!
  $P eval --workers 16 $S $M $W/H/truth.npz $O/H.edit.npz "${R[@]}" > $O/holdout_H_editlabels.md & p2=$!
  waitall $p1 $p2
  $P eval --workers 16 --src 1 $S $M $PT/H/truth.npz $O/H.pair.npz "${R[@]}" > $O/holdout_H_src1.md & p1=$!
  $P eval --workers 16 --src 2 $S $M $PT/H/truth.npz $O/H.pair.npz "${R[@]}" > $O/holdout_H_src2.md & p2=$!
  waitall $p1 $p2 ;;
segdup)
  O=$(cd "$1" && pwd); PT=$(cd "$2" && pwd); HP=$(cd "$3" && pwd); BP=$(cd "$4" && pwd)
  E="$P eval --workers 16 --stratum segdup --ref minibwa"
  M="--model $O/committed_pair.h --model $O/refit_pair_editlabels.h --model $O/refit_pair_pairlabels.h"
  M="$M --model $O/committed_t2t.h --model $O/refit_t2t_editlabels.h --model $O/refit_t2t_pairlabels.h"
  R=(minibwa=$HP/minibwa.npz bwa-mem2=$HP/bwa-mem2.npz strobealign=$HP/strobealign.npz minimap2=$HP/minimap2.npz)
  S="--shares 0.9975,0.9929,0.98,0.95"
  echo "== $(date +%T) HG005"
  $E --src 2 $S $M $PT/H/truth.npz $O/H.pair.npz "${R[@]}" > $O/segdup_H_src2.md & p1=$!
  $E $S $M $PT/H/truth.npz $O/H.pair.npz "${R[@]}" > $O/segdup_H_all.md & p2=$!
  waitall $p1 $p2
  echo "== $(date +%T) test B, odd pairs"
  M="--model $O/cv_pair_editlabels.h --model $O/cv_pair_pairlabels.h --model $O/cv_t2t_editlabels.h"
  M="$M --model $O/cv_t2t_pairlabels.h --model $O/committed_pair.h --model $O/committed_t2t.h"
  R=(minibwa=$BP/minibwa.npz bwa-mem2=$BP/bwa-mem2.npz strobealign=$BP/strobealign.npz minimap2=$BP/minimap2.npz)
  S="--half --shares 0.9975,0.9944,0.9558"
  $E --src 2 $S $M $PT/B/truth.npz $O/B.pair.npz "${R[@]}" > $O/segdup_B_src2.md & p1=$!
  $E $S $M $PT/B/truth.npz $O/B.pair.npz "${R[@]}" > $O/segdup_B_all.md & p2=$!
  waitall $p1 $p2 ;;
check)
  C=$1/certa; HI=$(cd "$1/../include/certa" && pwd); T2T="--t2t $2 --t2t-chain $3"; O=$(cd "$4" && pwd)
  for X in A B; do
    for m in pair t2t; do
      opt=""; h=mapq_model.h
      [ $m = t2t ] && { opt=$T2T; h=mapq_model_t2t.h; }
      memwait
      echo "== $(date +%T) $X: --mapq pair $opt"
      # The fields replay reads (the name, the flag and the MAPQ, fifth).
      $PIN $TV -o $O/$X.check_$m.time $C map $IDX $(reads $X) $IV --mapq pair $opt 2> $O/$X.check_$m.log \
        | cut -f1-5 > $O/$X.check_$m.tsv
      $P replay --workers 16 --bwa $HI/pair_model.h $HI/$h $O/$X.edit.npz < $O/$X.check_$m.tsv \
        | tee $O/$X.check_$m.replay
    done
  done ;;
*) echo "unknown step $step" >&2; exit 2 ;;
esac
echo "== $(date +%T) $step finished"
