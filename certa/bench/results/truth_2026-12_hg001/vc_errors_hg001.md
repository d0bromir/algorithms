# DeepVariant errors on HG001, a second held-out genome

DeepVariant 1.10.0 (WGS model) on HG001's variant-calling subset, scored by hap.py 0.3.15 (vcfeval) on the targets
(chr20 and the CMRG genes, 1 kb padding) against GIAB HG001 v4.2.1 and Platinum Pedigree's NA12878 small variants
v1.2.1; PASS errors per run from `vc/errors_table.py` (2026-12-29). The CERTA runs: `--intervals --iv-pair all
--iv-rescue local --mapq pair`, without and with `--t2t hs1.cidx --t2t-chain hs1ToHg38.over.chain`, mapped on
galaxy by `vc/dv_final.sh` with the build of 9f2e0c2 (main's C++ with the trees before the refit; certa md5
`eb7c9019…`) and with main's (the refit; `8e7ca851…`). All four give every record the same name, flag, contig,
position, CIGAR and mate fields; the refit's MAPQ differs on 10.75 % of the records without `--t2t` and 9.13 % with
it. minibwa's and BWA-MEM2's rows come from their 30x target records. Costs in the README.

no call.sh running
0

GIAB v4.2.1, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 368 | 189 | 72 | 29 | 658 |
| CERTA --mapq pair --t2t, refit | 373 | 160 | 70 | 31 | 634 |
| CERTA --mapq pair, before the refit | 457 | 138 | 76 | 28 | 699 |
| CERTA --mapq pair, refit | 457 | 140 | 74 | 28 | 699 |
| minibwa | 452 | 95 | 77 | 29 | 653 |
| BWA-MEM2 | 427 | 116 | 74 | 28 | 645 |

GIAB v4.2.1, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 98 | 134 | 14 | 4 | 250 |
| CERTA --mapq pair --t2t, refit | 100 | 103 | 12 | 6 | 221 |
| CERTA --mapq pair, before the refit | 115 | 54 | 13 | 3 | 185 |
| CERTA --mapq pair, refit | 115 | 56 | 13 | 3 | 187 |
| minibwa | 116 | 46 | 15 | 5 | 182 |
| BWA-MEM2 | 115 | 61 | 16 | 6 | 198 |

GIAB v4.2.1, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 310 | 160 | 72 | 29 | 571 |
| CERTA --mapq pair --t2t, refit | 316 | 131 | 70 | 31 | 548 |
| CERTA --mapq pair, before the refit | 396 | 108 | 76 | 28 | 608 |
| CERTA --mapq pair, refit | 398 | 112 | 74 | 28 | 612 |
| minibwa | 397 | 66 | 77 | 29 | 569 |
| BWA-MEM2 | 382 | 87 | 74 | 28 | 571 |

GIAB v4.2.1, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 58 | 29 | 0 | 0 | 87 |
| CERTA --mapq pair --t2t, refit | 57 | 29 | 0 | 0 | 86 |
| CERTA --mapq pair, before the refit | 61 | 30 | 0 | 0 | 91 |
| CERTA --mapq pair, refit | 59 | 28 | 0 | 0 | 87 |
| minibwa | 55 | 29 | 0 | 0 | 84 |
| BWA-MEM2 | 45 | 29 | 0 | 0 | 74 |

Platinum Pedigree v1.2.1, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 1,213 | 506 | 706 | 340 | 2,765 |
| CERTA --mapq pair --t2t, refit | 1,231 | 465 | 705 | 335 | 2,736 |
| CERTA --mapq pair, before the refit | 1,409 | 465 | 726 | 324 | 2,924 |
| CERTA --mapq pair, refit | 1,412 | 454 | 734 | 325 | 2,925 |
| minibwa | 1,522 | 434 | 732 | 328 | 3,016 |
| BWA-MEM2 | 1,466 | 491 | 744 | 316 | 3,017 |

Platinum Pedigree v1.2.1, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 500 | 212 | 93 | 30 | 835 |
| CERTA --mapq pair --t2t, refit | 508 | 163 | 90 | 24 | 785 |
| CERTA --mapq pair, before the refit | 581 | 134 | 94 | 20 | 829 |
| CERTA --mapq pair, refit | 581 | 121 | 100 | 19 | 821 |
| minibwa | 654 | 154 | 100 | 25 | 933 |
| BWA-MEM2 | 646 | 186 | 100 | 23 | 955 |

Platinum Pedigree v1.2.1, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 1,166 | 440 | 693 | 336 | 2,635 |
| CERTA --mapq pair --t2t, refit | 1,185 | 399 | 692 | 331 | 2,607 |
| CERTA --mapq pair, before the refit | 1,355 | 399 | 713 | 320 | 2,787 |
| CERTA --mapq pair, refit | 1,357 | 389 | 721 | 321 | 2,788 |
| minibwa | 1,476 | 367 | 719 | 324 | 2,886 |
| BWA-MEM2 | 1,425 | 424 | 730 | 312 | 2,891 |

Platinum Pedigree v1.2.1, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 47 | 66 | 14 | 4 | 131 |
| CERTA --mapq pair --t2t, refit | 46 | 66 | 14 | 4 | 130 |
| CERTA --mapq pair, before the refit | 54 | 66 | 14 | 4 | 138 |
| CERTA --mapq pair, refit | 55 | 65 | 14 | 4 | 138 |
| minibwa | 46 | 67 | 14 | 4 | 131 |
| BWA-MEM2 | 41 | 67 | 15 | 4 | 127 |

## False SNV calls under the other truth

Added after the tables above (`vc/fp_cross_truth.sh HG001 v421 pp ...`). Each run's false SNV calls against one
truth (hap.py PASS, BD = FP), looked up in its scoring against the other truth: a real variant there (TP), false
there too (FP), or outside that truth's regions. The calls are the same VCF scored twice.

| run | false SNV calls against | region | calls | TP against the other | FP against it too | outside its regions |
|---|---|---|---:|---:|---:|---:|
| CERTA --mapq pair --t2t, refit | v4.2.1 | all | 160 | 2 | 133 | 25 |
| CERTA --mapq pair --t2t, refit | v4.2.1 | segdups | 103 | 1 | 78 | 24 |
| CERTA --mapq pair --t2t, refit | Platinum Pedigree | all | 465 | 0 | 133 | 332 |
| CERTA --mapq pair --t2t, refit | Platinum Pedigree | segdups | 163 | 0 | 78 | 85 |
| CERTA --mapq pair --t2t, before the refit | v4.2.1 | all | 189 | 2 | 163 | 24 |
| CERTA --mapq pair --t2t, before the refit | v4.2.1 | segdups | 134 | 1 | 110 | 23 |
| CERTA --mapq pair --t2t, before the refit | Platinum Pedigree | all | 506 | 0 | 163 | 343 |
| CERTA --mapq pair --t2t, before the refit | Platinum Pedigree | segdups | 212 | 0 | 110 | 102 |
| CERTA --mapq pair, refit | v4.2.1 | all | 140 | 2 | 127 | 11 |
| CERTA --mapq pair, refit | v4.2.1 | segdups | 56 | 1 | 45 | 10 |
| CERTA --mapq pair, refit | Platinum Pedigree | all | 454 | 0 | 127 | 327 |
| CERTA --mapq pair, refit | Platinum Pedigree | segdups | 121 | 0 | 45 | 76 |
| CERTA --mapq pair, before the refit | v4.2.1 | all | 138 | 2 | 125 | 11 |
| CERTA --mapq pair, before the refit | v4.2.1 | segdups | 54 | 1 | 43 | 10 |
| CERTA --mapq pair, before the refit | Platinum Pedigree | all | 465 | 0 | 125 | 340 |
| CERTA --mapq pair, before the refit | Platinum Pedigree | segdups | 134 | 0 | 43 | 91 |
| minibwa | v4.2.1 | all | 95 | 3 | 79 | 13 |
| minibwa | v4.2.1 | segdups | 46 | 2 | 32 | 12 |
| minibwa | Platinum Pedigree | all | 434 | 0 | 79 | 355 |
| minibwa | Platinum Pedigree | segdups | 154 | 0 | 32 | 122 |
| BWA-MEM2 | v4.2.1 | all | 116 | 4 | 95 | 17 |
| BWA-MEM2 | v4.2.1 | segdups | 61 | 3 | 42 | 16 |
| BWA-MEM2 | Platinum Pedigree | all | 491 | 0 | 95 | 396 |
| BWA-MEM2 | Platinum Pedigree | segdups | 186 | 0 | 42 | 144 |
