#!/bin/bash
# mosaic_pon_scan.sh: wes_mosaic 0.2.0 --all (no panel of normals) on the 12 laboratory DRAGEN BAMs, 4 at a time
set -uo pipefail
E=/data/galaxy/tool-deps/_conda/envs/mulled-v1-94e26942d864c6eb2d19cbb8a0264c4b0931e10fa4754cbdb5f2f3ca768b6db4/bin
export PATH=$E:$PATH
R=/data/galaxy/wes-ref/release-2026-11-28/GRCh38.ensembl115.primary_assembly.fa
D=/data/seqruns/261008_VH02488_2_222LL57NX/Analysis/1/Data
cd ~/mos && mkdir -p scan
one() {
  i=$1
  g=$(python3 -c "import json;print(json.load(open('jobs.json'))['$i']['files']['germline'])")
  [ -s scan/L$i.tsv ] && return
  /usr/bin/time -f "L$i %e s %M KB" python3 wes_mosaic.py --bam $D/$i/enrich_seq/$i.bam --reference $R \
    --regions /data/galaxy/tmp/000/dataset_301.dat --germline $g --gnomad /data/galaxy/tmp/000/dataset_590.dat \
    --segdups /data/galaxy/tmp/002/dataset_2305.dat --threads 16 --all --tsv scan/L$i.tsv --json scan/L$i.json 2>&1 | tail -2
}
export -f one
seq 1 12 | xargs -P 4 -I{} bash -c 'one {}'
echo scan-done
