#!/bin/bash
# B7: integrate the B5 EM-calibrated copy-deficit track into CERTA's phantom
# posterior (--bio-calibrated --bio-phantom-bed). Compare the FOCUSED EM track
# (b5_track.py phantom loci) against the BROAD production segdup track and the
# no-phantom --bio baseline, on HG002 test B (fit) and held-out HG005 (4M pairs
# each). Metric: confident misplaced reads (MAPQ >= 40 / >= 60). No C++ change
# (RegionTrack is intervals-only); certificate-safe. Disk-safe: RAM, streamed
# SAM, no BAM.
set -uo pipefail
mkdir -p /dev/shm/a2/tmp
export TMPDIR=/dev/shm/a2/tmp
cd /dev/shm/a2/src
git fetch --depth 1 origin claude/b5-track > /dev/shm/b7_pull.log 2>&1 \
  && git reset --hard FETCH_HEAD >> /dev/shm/b7_pull.log 2>&1 \
  || { echo PULL_FAIL; cat /dev/shm/b7_pull.log; exit 1; }
cd certa
cmake --build build -j 32 --target certa test_certa > /dev/shm/b7_build.log 2>&1 \
  || { echo BUILD_FAIL; tail -40 /dev/shm/b7_build.log; exit 1; }
echo BUILD_OK
./build/test_certa 11 > /dev/shm/b7_test.log 2>&1; echo CERTA_EXIT=$?
echo "FAIL count: $(grep -c FAIL /dev/shm/b7_test.log)"
C=/dev/shm/a2/src/certa/build/certa
B=~/certa-bench; W=~/certa-truth/B; H=~/certa-truth/H; T=/dev/shm/a2/src/certa/bench
IDX=$B/idx/grch38.s1v3.cidx; FAI=$B/idx/ref.fa.fai
cd /dev/shm/a2
[ -f segdups.bed ] || zcat ~/certa-data/truth/strat/SegmentalDuplications/GRCh38_segdups.bed.gz > segdups.bed
[ -f sub_1.fq ] || head -n 16000000 "$W/B_1.fq" > sub_1.fq
[ -f sub_2.fq ] || head -n 16000000 "$W/B_2.fq" > sub_2.fq
[ -f hsub_1.fq ] || head -n 16000000 "$H/H_1.fq" > hsub_1.fq
[ -f hsub_2.fq ] || head -n 16000000 "$H/H_2.fq" > hsub_2.fq

echo "== $(date +%T) EM copy-deficit track"
python3 "$T/b5_track.py" "$B/idx/ref.fa" segdups.bed /dev/shm/a2/b2/base.sam em_track.bed --pad 150 \
  2>&1 | tee /dev/shm/a2/b7_track.log

run() {  # sample fq1 fq2 truth outprefix trackflag...
  local tag=$1 f1=$2 f2=$3 truth=$4; shift 4
  taskset -c 0-63 "$C" map "$IDX" "$f1" "$f2" --bio "$@" -t 64 -o /dev/stdout -u /dev/null -U /dev/null 2>"${tag}.log" \
    | python3 "$T/truth_eval.py" score "$truth" "$FAI" "${tag}.npz" 2>"${tag}.eval.log"
}

echo "== $(date +%T) HG002 baseline --bio"
run b0 sub_1.fq sub_2.fq "$W/truth.npz"
echo "== $(date +%T) HG002 segdup track (production)"
run b1 sub_1.fq sub_2.fq "$W/truth.npz" --bio-calibrated --bio-phantom-bed segdups.bed
echo "== $(date +%T) HG002 EM track"
run b2 sub_1.fq sub_2.fq "$W/truth.npz" --bio-calibrated --bio-phantom-bed em_track.bed
python3 "$T/truth_eval.py" report "$W/truth.npz" hg002-bio=b0.npz hg002-segdups=b1.npz hg002-em=b2.npz > b7_hg002.md

echo "== $(date +%T) HG005 baseline --bio"
run h0 hsub_1.fq hsub_2.fq "$H/truth.npz"
echo "== $(date +%T) HG005 segdup track (production)"
run h1 hsub_1.fq hsub_2.fq "$H/truth.npz" --bio-calibrated --bio-phantom-bed segdups.bed
echo "== $(date +%T) HG005 EM track"
run h2 hsub_1.fq hsub_2.fq "$H/truth.npz" --bio-calibrated --bio-phantom-bed em_track.bed
python3 "$T/truth_eval.py" report "$H/truth.npz" hg005-bio=h0.npz hg005-segdups=h1.npz hg005-em=h2.npz > b7_hg005.md

echo DONE
echo "===== HG002 ====="; sed -n '1,18p' b7_hg002.md
echo "===== HG005 ====="; sed -n '1,18p' b7_hg005.md
