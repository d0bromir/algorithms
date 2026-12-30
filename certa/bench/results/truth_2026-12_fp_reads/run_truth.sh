#!/bin/bash
# galaxy, 2026-12-30: HG002 false-SNV reads, steps hap and truth (index builds up to 84 GiB, as WES granted)
cd /data/mybook/scratch/certa/fpreads
B=/data/mybook/scratch/certa/refit_2026-12/src/certa/build
export HAP=/data/mybook/scratch/certa/fpreads/hap MINAVAIL=100 OPENBLAS_NUM_THREADS=1
{ echo "certa md5 $(md5sum < $B/certa | cut -c1-12); fp_truth.sh md5 $(md5sum < scripts/bench/vc/fp_truth.sh | cut -c1-12)"
  echo "python3: $(command -v python3), numpy $(python3 -c 'import numpy; print(numpy.__version__)')"; } > run/truth.out
bash scripts/bench/vc/fp_truth.sh $B run hap truth >> run/truth.out 2>&1
echo "exit $?" >> run/truth.out
