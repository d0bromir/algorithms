# DeepVariant errors with and without `--near-copies cap`

DeepVariant 1.10.0 (WGS model) on the variant-calling subsets, scored by hap.py 0.3.15 (vcfeval) on the targets
(chr20 and the CMRG genes, 1 kb padding): HG002 against GIAB v5.0q and CMRG, HG005 against v4.2.1, HG001 against
v4.2.1 and Platinum Pedigree v1.2.1. PASS errors per run from `vc/errors_table.py` (2026-12-30). The CERTA runs:
`--intervals --iv-pair all --iv-rescue local --mapq pair`, without and with `--t2t hs1.cidx --t2t-chain
hs1ToHg38.over.chain`. The rows with `--near-copies cap` are this test's (galaxy, `vc/dv_final.sh`, the build of
1fb5326, certa md5 `b46b5cd5…`). The rows without it are S_refit and S_t2trefit
([truth_2026-12_refit](../truth_2026-12_refit/README.md), [truth_2026-12_hg001](../truth_2026-12_hg001/README.md));
the new build with `--near-copies off` writes their records unchanged. minibwa's and BWA-MEM2's rows come from their
30x target records. CPU and memory in the [README](README.md).

## HG002, GIAB v5.0q (the calibration genome)

All:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,379 | 369 | 1,274 | 490 | 3,512 |
| CERTA --mapq pair --near-copies cap | 1,373 | 364 | 1,271 | 488 | 3,496 |
| CERTA --mapq pair --t2t | 1,188 | 351 | 1,250 | 501 | 3,290 |
| CERTA --mapq pair --t2t --near-copies cap | 1,184 | 339 | 1,248 | 498 | 3,269 |
| minibwa | 1,436 | 309 | 1,281 | 494 | 3,520 |
| BWA-MEM2 | 1,419 | 342 | 1,329 | 519 | 3,609 |

Segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 463 | 101 | 126 | 36 | 726 |
| CERTA --mapq pair --near-copies cap | 463 | 101 | 126 | 36 | 726 |
| CERTA --mapq pair --t2t | 394 | 73 | 111 | 35 | 613 |
| CERTA --mapq pair --t2t --near-copies cap | 394 | 73 | 111 | 35 | 613 |
| minibwa | 556 | 71 | 127 | 30 | 784 |
| BWA-MEM2 | 548 | 82 | 130 | 29 | 789 |

All difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,293 | 357 | 1,262 | 489 | 3,401 |
| CERTA --mapq pair --near-copies cap | 1,287 | 352 | 1,260 | 487 | 3,386 |
| CERTA --mapq pair --t2t | 1,116 | 339 | 1,238 | 498 | 3,191 |
| CERTA --mapq pair --t2t --near-copies cap | 1,112 | 327 | 1,237 | 495 | 3,171 |
| minibwa | 1,388 | 290 | 1,271 | 490 | 3,439 |
| BWA-MEM2 | 1,367 | 322 | 1,318 | 514 | 3,521 |

Not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 86 | 12 | 15 | 1 | 114 |
| CERTA --mapq pair --near-copies cap | 86 | 12 | 14 | 1 | 113 |
| CERTA --mapq pair --t2t | 72 | 12 | 15 | 3 | 102 |
| CERTA --mapq pair --t2t --near-copies cap | 72 | 12 | 14 | 3 | 101 |
| minibwa | 48 | 19 | 13 | 3 | 83 |
| BWA-MEM2 | 52 | 20 | 13 | 4 | 89 |
## HG002, CMRG

All:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 592 | 160 | 217 | 65 | 1,034 |
| CERTA --mapq pair --near-copies cap | 586 | 158 | 217 | 66 | 1,027 |
| CERTA --mapq pair --t2t | 519 | 134 | 202 | 62 | 917 |
| CERTA --mapq pair --t2t --near-copies cap | 513 | 130 | 203 | 63 | 909 |
| minibwa | 687 | 113 | 223 | 55 | 1,078 |
| BWA-MEM2 | 676 | 129 | 232 | 59 | 1,096 |

Segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 378 | 94 | 62 | 17 | 551 |
| CERTA --mapq pair --near-copies cap | 378 | 94 | 62 | 17 | 551 |
| CERTA --mapq pair --t2t | 329 | 72 | 53 | 15 | 469 |
| CERTA --mapq pair --t2t --near-copies cap | 329 | 72 | 53 | 15 | 469 |
| minibwa | 483 | 60 | 67 | 12 | 622 |
| BWA-MEM2 | 478 | 67 | 68 | 12 | 625 |

All difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 584 | 158 | 215 | 65 | 1,022 |
| CERTA --mapq pair --near-copies cap | 578 | 156 | 216 | 66 | 1,016 |
| CERTA --mapq pair --t2t | 514 | 132 | 200 | 62 | 908 |
| CERTA --mapq pair --t2t --near-copies cap | 508 | 128 | 202 | 63 | 901 |
| minibwa | 683 | 106 | 221 | 55 | 1,065 |
| BWA-MEM2 | 673 | 125 | 230 | 58 | 1,086 |

Not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 8 | 2 | 2 | 0 | 12 |
| CERTA --mapq pair --near-copies cap | 8 | 2 | 1 | 0 | 11 |
| CERTA --mapq pair --t2t | 5 | 2 | 2 | 0 | 9 |
| CERTA --mapq pair --t2t --near-copies cap | 5 | 2 | 1 | 0 | 8 |
| minibwa | 4 | 7 | 2 | 0 | 13 |
| BWA-MEM2 | 3 | 4 | 2 | 1 | 10 |
## HG005, GIAB v4.2.1 (held out)

All:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 452 | 130 | 58 | 7 | 647 |
| CERTA --mapq pair --near-copies cap | 453 | 129 | 58 | 7 | 647 |
| CERTA --mapq pair --t2t | 345 | 146 | 57 | 13 | 561 |
| CERTA --mapq pair --t2t --near-copies cap | 345 | 145 | 57 | 13 | 560 |
| minibwa | 472 | 71 | 55 | 8 | 606 |
| BWA-MEM2 | 457 | 96 | 64 | 9 | 626 |

Segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 210 | 80 | 14 | 0 | 304 |
| CERTA --mapq pair --near-copies cap | 210 | 80 | 14 | 0 | 304 |
| CERTA --mapq pair --t2t | 178 | 98 | 16 | 4 | 296 |
| CERTA --mapq pair --t2t --near-copies cap | 178 | 98 | 16 | 4 | 296 |
| minibwa | 243 | 48 | 15 | 2 | 308 |
| BWA-MEM2 | 243 | 69 | 14 | 0 | 326 |

All difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 438 | 126 | 56 | 7 | 627 |
| CERTA --mapq pair --near-copies cap | 439 | 125 | 56 | 7 | 627 |
| CERTA --mapq pair --t2t | 332 | 142 | 55 | 13 | 542 |
| CERTA --mapq pair --t2t --near-copies cap | 332 | 141 | 55 | 13 | 541 |
| minibwa | 460 | 68 | 53 | 8 | 589 |
| BWA-MEM2 | 443 | 92 | 62 | 9 | 606 |

Not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 14 | 4 | 2 | 0 | 20 |
| CERTA --mapq pair --near-copies cap | 14 | 4 | 2 | 0 | 20 |
| CERTA --mapq pair --t2t | 13 | 4 | 2 | 0 | 19 |
| CERTA --mapq pair --t2t --near-copies cap | 13 | 4 | 2 | 0 | 19 |
| minibwa | 12 | 3 | 2 | 0 | 17 |
| BWA-MEM2 | 14 | 4 | 2 | 0 | 20 |
## HG001, GIAB v4.2.1 (held out)

All:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 457 | 140 | 74 | 28 | 699 |
| CERTA --mapq pair --near-copies cap | 456 | 139 | 74 | 28 | 697 |
| CERTA --mapq pair --t2t | 373 | 160 | 70 | 31 | 634 |
| CERTA --mapq pair --t2t --near-copies cap | 373 | 160 | 70 | 31 | 634 |
| minibwa | 452 | 95 | 77 | 29 | 653 |
| BWA-MEM2 | 427 | 116 | 74 | 28 | 645 |

Segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 115 | 56 | 13 | 3 | 187 |
| CERTA --mapq pair --near-copies cap | 115 | 56 | 13 | 3 | 187 |
| CERTA --mapq pair --t2t | 100 | 103 | 12 | 6 | 221 |
| CERTA --mapq pair --t2t --near-copies cap | 100 | 103 | 12 | 6 | 221 |
| minibwa | 116 | 46 | 15 | 5 | 182 |
| BWA-MEM2 | 115 | 61 | 16 | 6 | 198 |

All difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 398 | 112 | 74 | 28 | 612 |
| CERTA --mapq pair --near-copies cap | 397 | 111 | 74 | 28 | 610 |
| CERTA --mapq pair --t2t | 316 | 131 | 70 | 31 | 548 |
| CERTA --mapq pair --t2t --near-copies cap | 316 | 131 | 70 | 31 | 548 |
| minibwa | 397 | 66 | 77 | 29 | 569 |
| BWA-MEM2 | 382 | 87 | 74 | 28 | 571 |

Not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 59 | 28 | 0 | 0 | 87 |
| CERTA --mapq pair --near-copies cap | 59 | 28 | 0 | 0 | 87 |
| CERTA --mapq pair --t2t | 57 | 29 | 0 | 0 | 86 |
| CERTA --mapq pair --t2t --near-copies cap | 57 | 29 | 0 | 0 | 86 |
| minibwa | 55 | 29 | 0 | 0 | 84 |
| BWA-MEM2 | 45 | 29 | 0 | 0 | 74 |
## HG001, Platinum Pedigree v1.2.1 (held out)

All:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,412 | 454 | 734 | 325 | 2,925 |
| CERTA --mapq pair --near-copies cap | 1,413 | 432 | 736 | 323 | 2,904 |
| CERTA --mapq pair --t2t | 1,231 | 465 | 705 | 335 | 2,736 |
| CERTA --mapq pair --t2t --near-copies cap | 1,226 | 448 | 705 | 330 | 2,709 |
| minibwa | 1,522 | 434 | 732 | 328 | 3,016 |
| BWA-MEM2 | 1,466 | 491 | 744 | 316 | 3,017 |

Segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 581 | 121 | 100 | 19 | 821 |
| CERTA --mapq pair --near-copies cap | 581 | 121 | 100 | 19 | 821 |
| CERTA --mapq pair --t2t | 508 | 163 | 90 | 24 | 785 |
| CERTA --mapq pair --t2t --near-copies cap | 507 | 163 | 90 | 24 | 784 |
| minibwa | 654 | 154 | 100 | 25 | 933 |
| BWA-MEM2 | 646 | 186 | 100 | 23 | 955 |

All difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,357 | 389 | 721 | 321 | 2,788 |
| CERTA --mapq pair --near-copies cap | 1,358 | 367 | 723 | 319 | 2,767 |
| CERTA --mapq pair --t2t | 1,185 | 399 | 692 | 331 | 2,607 |
| CERTA --mapq pair --t2t --near-copies cap | 1,180 | 382 | 692 | 326 | 2,580 |
| minibwa | 1,476 | 367 | 719 | 324 | 2,886 |
| BWA-MEM2 | 1,425 | 424 | 730 | 312 | 2,891 |

Not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 55 | 65 | 14 | 4 | 138 |
| CERTA --mapq pair --near-copies cap | 55 | 65 | 14 | 4 | 138 |
| CERTA --mapq pair --t2t | 46 | 66 | 14 | 4 | 130 |
| CERTA --mapq pair --t2t --near-copies cap | 46 | 66 | 14 | 4 | 130 |
| minibwa | 46 | 67 | 14 | 4 | 131 |
| BWA-MEM2 | 41 | 67 | 15 | 4 | 127 |
