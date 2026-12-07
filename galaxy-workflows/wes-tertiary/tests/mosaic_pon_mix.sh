#!/bin/bash
# mosaic_pon_mix.sh MAJOR MINOR: coding-exon reads (CDS +/- 50 bp) of two laboratory exomes mixed so the minor exome is 20 % and
# 40 % of the reads, each mixture scanned with wes_mosaic --all (no panel); slices deleted after
set -euo pipefail
E=/data/galaxy/tool-deps/_conda/envs/mulled-v1-94e26942d864c6eb2d19cbb8a0264c4b0931e10fa4754cbdb5f2f3ca768b6db4/bin
export PATH=$E:$PATH OPENBLAS_NUM_THREADS=1
R=/data/galaxy/wes-ref/release-2026-11-28/GRCh38.ensembl115.primary_assembly.fa
D=/data/seqruns/261008_VH02488_2_222LL57NX/Analysis/1/Data
MA=$1; MI=$2
cd ~/mos && mkdir -p mix && cd mix
# chromosomes 1-6 only (about a third of the exome; the root disk cannot hold whole-exome slices)
[ -s cds16.bed ] || awk '$1>=1 && $1<=6' /data/galaxy/tmp/000/dataset_301.dat > cds16.bed
[ -s cds50.chr.bed ] || awk 'BEGIN{OFS="\t"}{s=$2-50; if(s<0)s=0; print "chr"$1,s,$3+50}' cds16.bed \
    | sort -k1,1 -k2,2n > cds50.chr.bed
for i in $MA $MI; do
  [ -s L$i.cds.bam ] || samtools view -@8 -b -F 0x904 -L cds50.chr.bed -o L$i.cds.bam $D/$i/enrich_seq/$i.bam
done
na=$(samtools view -c -@8 L$MA.cds.bam); nb=$(samtools view -c -@8 L$MI.cds.bam)
echo "L$MA $na reads, L$MI $nb reads"
for f in 0.20 0.40; do
  # minor share f of the total: keep the major whole, subsample the minor to na*f/(1-f) reads
  s=$(python3 -c "na,nb,f=$na,$nb,$f; x=na*f/(1-f)/nb; print(min(x,0.999))")
  t=$(python3 -c "na,nb,f=$na,$nb,$f; x=na*f/(1-f)/nb; print(int(x>=1))")
  m=M${MA}_${MI}_$f
  if [ "$t" = 1 ]; then
    # the minor has too few reads: subsample the major instead
    s=$(python3 -c "na,nb,f=$na,$nb,$f; print(round(nb*(1-f)/f/na,4))")
    samtools view -@8 -b --subsample $s --subsample-seed 7 L$MA.cds.bam -o maj.bam; cp L$MI.cds.bam min.bam
  else
    cp L$MA.cds.bam maj.bam; samtools view -@8 -b --subsample $s --subsample-seed 7 L$MI.cds.bam -o min.bam
  fi
  samtools merge -f -@8 -o $m.bam maj.bam min.bam && samtools index $m.bam && rm maj.bam min.bam
  python3 ../wes_mosaic.py --bam $m.bam --reference $R --regions cds16.bed \
    --germline $(python3 -c "import json;print(json.load(open('../jobs.json'))['$MA']['files']['germline'])") \
    --gnomad /data/galaxy/tmp/000/dataset_590.dat --segdups /data/galaxy/tmp/002/dataset_2305.dat --threads 16 \
    --all --tsv $m.tsv --json $m.json 2>&1 | tail -1
  rm -f $m.bam $m.bam.bai
done
rm -f L$MA.cds.bam L$MI.cds.bam
echo mix-done $MA $MI
