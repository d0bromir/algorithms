#!/bin/bash
# galaxy, 2026-12-30: HG002 false-SNV reads, steps subset and feat (within the 43 GiB grant)
cd /data/mybook/scratch/certa/fpreads
B=/data/mybook/scratch/certa/refit_2026-12/src/certa/build
S=~/vc/subset_HG002
[ -e $S/fastq.log.2026-12-29 ] || cp -p $S/fastq.log $S/fastq.log.2026-12-29
echo "certa md5 $(md5sum < $B/certa | cut -c1-12)" > run/feat.out
bash scripts/bench/vc/fp_truth.sh $B run subset feat >> run/feat.out 2>&1
echo "exit $?" >> run/feat.out
