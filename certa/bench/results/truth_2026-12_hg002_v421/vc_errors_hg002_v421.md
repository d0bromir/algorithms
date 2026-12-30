# DeepVariant errors on HG002 against GIAB v4.2.1

HG002's six DeepVariant 1.10.0 call sets on the targets (chr20 and the CMRG genes, 1 kb padding), the calls of
[../truth_2026-12_refit/vc_errors_t2t.md](../truth_2026-12_refit/vc_errors_t2t.md) (not called again), scored by
hap.py 0.3.15 (vcfeval) against GIAB HG002 v4.2.1 with the BED that leaves out the trio's inconsistent sites;
PASS errors per run from `vc/errors_table.py` (2026-12-30). Their errors against v5.0q and CMRG are in that file.
On the targets v4.2.1 has 85,122 SNVs and 13,511 indels, v5.0q 94,222 and 23,144.

GIAB v4.2.1, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 308 | 112 | 86 | 42 | 548 |
| CERTA --mapq pair --t2t, refit | 299 | 93 | 87 | 44 | 523 |
| CERTA --mapq pair, main (8001bbe) | 470 | 102 | 94 | 40 | 706 |
| CERTA --mapq pair, refit | 474 | 98 | 94 | 41 | 707 |
| minibwa | 513 | 60 | 100 | 44 | 717 |
| BWA-MEM2 | 483 | 75 | 101 | 44 | 703 |

GIAB v4.2.1, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 83 | 67 | 5 | 2 | 157 |
| CERTA --mapq pair --t2t, refit | 78 | 45 | 6 | 5 | 134 |
| CERTA --mapq pair, main (8001bbe) | 153 | 49 | 7 | 1 | 210 |
| CERTA --mapq pair, refit | 152 | 47 | 7 | 2 | 208 |
| minibwa | 206 | 39 | 12 | 6 | 263 |
| BWA-MEM2 | 200 | 47 | 11 | 7 | 265 |

GIAB v4.2.1, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 291 | 110 | 84 | 41 | 526 |
| CERTA --mapq pair --t2t, refit | 283 | 91 | 85 | 43 | 502 |
| CERTA --mapq pair, main (8001bbe) | 448 | 100 | 92 | 39 | 679 |
| CERTA --mapq pair, refit | 449 | 96 | 92 | 40 | 677 |
| minibwa | 495 | 58 | 98 | 43 | 694 |
| BWA-MEM2 | 467 | 73 | 99 | 43 | 682 |

GIAB v4.2.1, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 17 | 2 | 3 | 1 | 23 |
| CERTA --mapq pair --t2t, refit | 16 | 2 | 3 | 1 | 22 |
| CERTA --mapq pair, main (8001bbe) | 22 | 2 | 3 | 1 | 28 |
| CERTA --mapq pair, refit | 25 | 2 | 3 | 1 | 31 |
| minibwa | 18 | 2 | 3 | 1 | 24 |
| BWA-MEM2 | 16 | 2 | 3 | 1 | 22 |

## False SNV calls under the other truth

`vc/fp_cross_truth.sh HG002 v421 v5q ...`: each run's false SNV calls against one truth (hap.py PASS, BD = FP),
looked up in its scoring against the other truth: a real variant there (TP), false there too (FP), or outside
that truth's regions. The calls are the same VCF scored twice.

| run | false SNV calls against | region | calls | TP against the other | FP against it too | outside its regions |
|---|---|---|---:|---:|---:|---:|
| CERTA --mapq pair --t2t, refit | v4.2.1 | all | 93 | 0 | 70 | 23 |
| CERTA --mapq pair --t2t, refit | v4.2.1 | segdups | 45 | 0 | 23 | 22 |
| CERTA --mapq pair --t2t, refit | v5.0q | all | 351 | 2 | 70 | 279 |
| CERTA --mapq pair --t2t, refit | v5.0q | segdups | 73 | 0 | 23 | 50 |
| CERTA --mapq pair --t2t, before the refit | v4.2.1 | all | 112 | 0 | 74 | 38 |
| CERTA --mapq pair --t2t, before the refit | v4.2.1 | segdups | 67 | 0 | 30 | 37 |
| CERTA --mapq pair --t2t, before the refit | v5.0q | all | 361 | 3 | 74 | 284 |
| CERTA --mapq pair --t2t, before the refit | v5.0q | segdups | 86 | 1 | 30 | 55 |
| CERTA --mapq pair, refit | v4.2.1 | all | 98 | 0 | 86 | 12 |
| CERTA --mapq pair, refit | v4.2.1 | segdups | 47 | 0 | 36 | 11 |
| CERTA --mapq pair, refit | v5.0q | all | 369 | 4 | 86 | 279 |
| CERTA --mapq pair, refit | v5.0q | segdups | 101 | 2 | 36 | 63 |
| CERTA --mapq pair, main (8001bbe) | v4.2.1 | all | 102 | 0 | 81 | 21 |
| CERTA --mapq pair, main (8001bbe) | v4.2.1 | segdups | 49 | 0 | 29 | 20 |
| CERTA --mapq pair, main (8001bbe) | v5.0q | all | 374 | 4 | 81 | 289 |
| CERTA --mapq pair, main (8001bbe) | v5.0q | segdups | 99 | 2 | 29 | 68 |
| minibwa | v4.2.1 | all | 60 | 0 | 41 | 19 |
| minibwa | v4.2.1 | segdups | 39 | 0 | 21 | 18 |
| minibwa | v5.0q | all | 309 | 4 | 41 | 264 |
| minibwa | v5.0q | segdups | 71 | 2 | 21 | 48 |
| BWA-MEM2 | v4.2.1 | all | 75 | 0 | 49 | 26 |
| BWA-MEM2 | v4.2.1 | segdups | 47 | 0 | 22 | 25 |
| BWA-MEM2 | v5.0q | all | 342 | 4 | 49 | 289 |
| BWA-MEM2 | v5.0q | segdups | 82 | 2 | 22 | 58 |
