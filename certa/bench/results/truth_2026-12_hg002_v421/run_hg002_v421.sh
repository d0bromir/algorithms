#!/bin/bash
# a2: HG002 against GIAB v4.2.1 (PLAN.txt). Run from ~/vc with the new scripts in ~/vc/scripts.
set -euo pipefail
cd ~/vc
echo "$(date -u '+%F %T') UTC start"
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38
H=HG002_GRCh38_1_22_v4.2.1_benchmark
cd dl/truth
for f in $H.vcf.gz $H.vcf.gz.tbi ${H}_noinconsistent.bed; do
  [ -s $f ] || curl -fsS --retry 3 -O $G/$f
done
printf '%s %s\n' 156252944 $H.vcf.gz 1657747 $H.vcf.gz.tbi 11494021 ${H}_noinconsistent.bed | while read s f; do
  a=$(stat -c %s $f); [ "$a" = "$s" ] || { echo "size mismatch $f: $a != $s"; exit 1; }; echo "size ok $f $a"
done
md5sum $H.vcf.gz $H.vcf.gz.tbi ${H}_noinconsistent.bed
cd ~/vc
bash scripts/truth.sh > truth_hg002v421.log 2>&1
tail -n 12 truth_hg002v421.log
echo "$(date -u '+%F %T') UTC truth ready; scoring"
ONLY=v421 bash scripts/call.sh HG002 S_t2trefit S_t2tpre S_refit S_main minibwa bwa-mem2 > HG002.v421.call.log 2>&1
cat HG002.v421.call.log
echo "$(date -u '+%F %T') UTC scored"
