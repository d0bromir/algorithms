#!/bin/bash
# mei_testdata.sh: wes_mei test data: HG002 IDT exome reads of 11:47,783,500-47,787,000 (a heterozygous Alu insertion next to an
# NUP160 coding exon, GIAB v5.0q) with their mates wherever they map; targets and coding exons of that window
set -euo pipefail
ST=/data/galaxy/tool-deps/_conda/envs/mulled-v1-46efc740b4762fb2b7895d7537deda288f80e46f651ae68c37812a089c532af9/bin/samtools
mkdir -p ~/mei/td && cd ~/mei/td
W=11:47783500-47787000
$ST view ../bam/HG002.bam $W | cut -f1 | sort -u > names.txt
$ST view ../bam/HG002.bam $W | awk '$7!="=" || ($8<47783000 || $8>47787500) {c=($7=="=")?$3:$7; print c"\t"($8>1?$8-1:0)"\t"$8}' | sort -u > mates.bed
$ST view -b -M -L mates.bed ../bam/HG002.bam -o mates.bam
$ST view -b ../bam/HG002.bam $W -o win.bam
$ST merge -f -o - win.bam mates.bam | $ST view -b -N names.txt - | $ST sort -o mei_reads.bam -
$ST index mei_reads.bam
awk '$1==11 && $3>47783500 && $2<47787000' /data/galaxy/tmp/000/dataset_491.dat > mei_targets.bed
awk '$1==11 && $3>47700000 && $2<47900000' /data/galaxy/wes-ref/release-2026-11-28/canonical_cds.GRCh38.115.bed > mei_cds.bed
rm -f win.bam mates.bam names.txt mates.bed
ls -la; $ST view -c mei_reads.bam; cat mei_targets.bed; wc -l mei_cds.bed
python3 ../tool/wes_mei.py --bam mei_reads.bam --targets mei_targets.bed --exons mei_cds.bed --samtools $ST --tsv t.tsv --json t.json
cat t.tsv
