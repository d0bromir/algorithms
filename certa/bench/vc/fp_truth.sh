#!/bin/bash
# galaxy: fp_truth.sh BUILD_DIR DIR [STEP...]: the read pairs at false SNV sites (DIR/names.txt from
# fp_site_reads.py, HG002) against the sample's own genome. Steps (default: all, in this order):
#   subset ~/vc/subset_HG002/R1.fq, R2.fq rebuilt from the five target CRAMs as dv_final.sh builds them,
#          if missing (dv_final.sh deletes them after its runs)
#   feat   the whole vc subset mapped by BUILD/certa as S_t2trefit was, with --feature-tags; every target
#          record's name, flag, contig, position, MAPQ and CIGAR must equal ~/vc/HG002/S_t2trefit.cram's;
#          the site pairs' primary records -> DIR/feat.tsv
#   hap    the CERTA and minibwa indexes of both HG002 Q100 haplotype genomes (~/certa-truth/hap/*.fa),
#          built into HAP as truth_prep.sh builds them, if missing; certa index peaks at about 84 GiB and
#          minibwa index at about 56 GiB, so each build first waits (up to 30 min) for MINAVAIL GiB
#          available (default 100)
#   truth  the site pairs, renamed b<i> (DIR/names_b.tsv), mapped to both haplotype genomes with CERTA's
#          default mode and minibwa, labelled by truth_label.py as test B is (--margin 2, pair labels,
#          --check minibwa) -> DIR/truth.npz, DIR/truth.tsv
# TB: the bench scripts (truth_label.py, truth_lift.py, fp_truth_tsv.py), default this script's folder's parent.
# HAP: the haplotype indexes, default DIR/hap. PY: a python3 with numpy, default python3.
set -euo pipefail
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}  # numpy's OpenBLAS would start a thread per core
C=$1/certa; D=$2; shift 2
STEPS="${*:-subset feat hap truth}"
has() { case " $STEPS " in *" $1 "*) return 0;; esac; return 1; }
need() { for f in "$@"; do [ -e "$f" ] || { echo "missing: $f" >&2; exit 1; }; done; }
V=~/vc; BIN=~/micromamba/envs/certa-bench/bin; ST=$BIN/samtools
REF=~/certa-bench/idx/ref.fa; FAI=$REF.fai; IDX=~/certa-bench/idx/grch38.s1v3.cidx
HS1=~/certa-t2t/hs1.cidx; CHAIN=$V/hs1ToHg38.over.chain; T=$V/targets.bed
W=~/certa-truth; STRAT=~/certa-data/truth/strat; BENCH=~/certa-data/truth/giab/HG002_GRCh38_v5.0q_smvar.benchmark.bed
PY=${PY:-python3}
TB=${TB:-$(cd "$(dirname "$0")/.." && pwd)}
S=$V/subset_HG002; O=$V/HG002
PIN="taskset -c 0-63"; AUX="taskset -c 64-127"
TV="/usr/bin/time -f %e\t%U\t%S\t%M"
HAPS="mat_Y_EBV_MT pat_X_EBV_MT"
step() { echo "== $(date -u +%T) $*"; }
avail() { awk '/^MemAvailable:/ {print int($2 / 1048576)}' /proc/meminfo; }
memok() {  # MINAVAIL GiB available, waiting up to 30 min
  local i
  for i in $(seq 1 60); do
    if [ "$(avail)" -ge "${MINAVAIL:-100}" ]; then echo "available: $(avail) GiB"; return 0; fi
    [ "$i" = 1 ] && echo "available: $(avail) GiB; waiting for ${MINAVAIL:-100}"
    sleep 30
  done
  echo "less than ${MINAVAIL:-100} GiB available after 30 min" >&2; return 1
}
cd "$D"
HAP=${HAP:-$PWD/hap}
need "$C" $REF names.txt
if has feat; then need $IDX $HS1 $CHAIN $T $O/S_t2trefit.cram; fi
if has truth; then
  need $FAI $W/lift/blocks.npz $STRAT $BENCH $TB/truth_label.py $TB/vc/fp_truth_tsv.py
  command -v "$PY" > /dev/null || { echo "missing: $PY" >&2; exit 1; }
fi

if has subset; then
  if [ ! -s $S/R2.fq ]; then
    step "subset: HG002's vc subset from the target CRAMs, as dv_final.sh"
    mkdir -p $S
    src=()
    for m in ivcal pair pairt2t minibwa bwa-mem2; do
      if [ -s $O/$m.cram ]; then src+=($O/$m.cram); elif [ -s $O/$m.bam ]; then src+=($O/$m.bam); fi
    done
    hdr=$O/minibwa.cram; [ -s $hdr ] || hdr=$O/minibwa.bam
    { $ST view -H $hdr
      for f in "${src[@]}"; do $AUX $ST view -T $REF -F 0x900 $f; done \
        | awk 'BEGIN{FS=OFS="\t"} { k = $1 "\t" int($2 / 64) % 4; if (!(k in s)) { s[k] = 1; print } }'
    } | $AUX $ST collate -u -O - $S/col | $AUX $ST fastq -n -1 $S/R1.fq -2 $S/R2.fq \
        -s $S/single.fq -0 /dev/null - 2> $S/fastq.log
    cat $S/fastq.log
  fi
  echo "subset: $(( $(wc -l < $S/R1.fq) / 2 )) reads in pairs; S_t2trefit.log:" \
       "$(grep -o '[0-9]* reads: certified' $O/S_t2trefit.log | cut -d' ' -f1) reads"
fi

if has feat; then
  need $S/R1.fq $S/R2.fq
  step "feat: the subset with --t2t --feature-tags"
  $PIN $TV -o feat.time "$C" map $IDX $S/R1.fq $S/R2.fq --intervals --iv-pair all -t 64 -o /dev/stdout \
      --iv-rescue local --mapq pair --t2t $HS1 --t2t-chain $CHAIN --feature-tags 2> feat.log \
    | $AUX $ST view -@ 8 -b --output-fmt-option level=1 -o feat.bam -
  cat feat.time
  step "feat: target records against S_t2trefit.cram"
  $AUX $ST view -@ 8 -F 0x900 -L $T feat.bam | cut -f1-6 | LC_ALL=C sort -S 8G --parallel 8 > feat_targets.txt
  $AUX $ST view -@ 8 -T $REF -F 0x900 $O/S_t2trefit.cram | cut -f1-6 | LC_ALL=C sort -S 8G --parallel 8 > s_targets.txt
  echo "feat $(wc -l < feat_targets.txt) target records, S_t2trefit $(wc -l < s_targets.txt);" \
       "differing lines: $(LC_ALL=C comm -3 feat_targets.txt s_targets.txt | wc -l)"
  step "feat: the site pairs' primary records"
  $AUX $ST view -F 0x900 -N names.txt feat.bam \
    | awk 'BEGIN{FS=OFS="\t"} {t = ""; for (i = 12; i <= NF; i++) if ($i ~ /^(XT|XB|XC|XS|AS|NM|XP|XQ):/) t = t " " $i
                                print $1, (int($2 / 64) % 4 == 1 ? 1 : 2), $2, $3, $4, $5, $6, substr(t, 2)}' > feat.tsv
  echo "feat.tsv: $(wc -l < feat.tsv) records of $(cut -f1 feat.tsv | sort -u | wc -l) pairs"
fi

if has hap; then
  mkdir -p $HAP
  for h in $HAPS; do
    need $W/hap/$h.fa
    if [ ! -s $HAP/$h.cidx ]; then
      step "hap: certa index $h"
      memok
      $PIN $TV -o $HAP/$h.cidx.time "$C" index $W/hap/$h.fa -o $HAP/$h.cidx -q 22 -s 1 -t 32 > $HAP/$h.cidx.log 2>&1
      tail -n 2 $HAP/$h.cidx.log; cat $HAP/$h.cidx.time
    fi
    if [ ! -s $HAP/$h.mbw ]; then
      step "hap: minibwa index $h"
      memok
      $PIN $TV -o $HAP/$h.mbw.time $BIN/minibwa index -t 32 $W/hap/$h.fa $HAP/$h > $HAP/$h.mbw.log 2>&1
      tail -n 1 $HAP/$h.mbw.log; cat $HAP/$h.mbw.time
    fi
  done
fi

if has truth; then
  need $S/R1.fq $S/R2.fq
  for h in $HAPS; do need $HAP/$h.cidx $HAP/$h.mbw; done
  step "truth: the site pairs from the subset"
  awk 'NR == FNR {want[$1] = 1; next} FNR % 4 == 1 {n = substr($1, 2); keep = (n in want)} keep' names.txt $S/R1.fq > p_1.fq
  awk 'NR == FNR {want[$1] = 1; next} FNR % 4 == 1 {n = substr($1, 2); keep = (n in want)} keep' names.txt $S/R2.fq > p_2.fq
  cmp <(awk 'NR % 4 == 1 {print substr($1, 2)}' p_1.fq) <(awk 'NR % 4 == 1 {print substr($1, 2)}' p_2.fq)
  awk 'NR % 4 == 1 {printf "b%d\t%s\n", (NR - 1) / 4, substr($1, 2)}' p_1.fq > names_b.tsv
  awk 'NR % 4 == 1 {printf "@b%d\n", (NR - 1) / 4; next} {print}' p_1.fq > B_1.fq
  awk 'NR % 4 == 1 {printf "@b%d\n", (NR - 1) / 4; next} {print}' p_2.fq > B_2.fq
  NB=$(wc -l < names_b.tsv)
  echo "$NB of $(wc -l < names.txt) names are pairs in the subset"
  for h in $HAPS; do
    step "truth: CERTA default and minibwa on $h"
    $PIN $TV -o hap_$h.certa.time "$C" map $HAP/$h.cidx B_1.fq B_2.fq -t 64 -o /dev/stdout -u /dev/null -U /dev/null \
      --stats hap_$h.certa.json 2> hap_$h.certa.log | $AUX $ST view -b -o hap_$h.certa.bam -
    $PIN $TV -o hap_$h.minibwa.time $BIN/minibwa map -t 64 $HAP/$h B_1.fq B_2.fq 2> hap_$h.minibwa.log \
      | $AUX $ST view -b -o hap_$h.minibwa.bam -
    cat hap_$h.certa.time hap_$h.minibwa.time
  done
  step "truth: labels ($NB pairs)"
  $AUX $PY $TB/truth_label.py <($ST view hap_mat_Y_EBV_MT.certa.bam) <($ST view hap_pat_X_EBV_MT.certa.bam) \
    $NB $FAI $W/lift/blocks.npz $STRAT $BENCH truth.npz --margin 2 \
    --check <($ST view hap_mat_Y_EBV_MT.minibwa.bam) <($ST view hap_pat_X_EBV_MT.minibwa.bam) 2>&1 | tee truth.txt
  $AUX $PY $TB/vc/fp_truth_tsv.py truth.npz names_b.tsv > truth.tsv
  echo "truth.tsv: $(wc -l < truth.tsv) mates"
fi
step done
