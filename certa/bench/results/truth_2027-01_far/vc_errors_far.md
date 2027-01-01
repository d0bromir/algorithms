# DeepVariant errors with and without `--far-copies cap`

DeepVariant 1.10.0 (WGS model) on the variant-calling subsets, scored by hap.py 0.3.15 (vcfeval) on the targets
(chr20 and the CMRG genes, 1 kb padding): HG002 against GIAB v5.0q, CMRG and v4.2.1, HG005 against v4.2.1, HG001
against v4.2.1 and Platinum Pedigree v1.2.1. PASS errors per run from `vc/errors_table.py` (2027-01-01). The CERTA
runs: `--intervals --iv-pair all --iv-rescue local --mapq pair`, without and with `--t2t hs1.cidx --t2t-chain
hs1ToHg38.over.chain`. The rows with `--far-copies cap` are this test's (galaxy, `vc/dv_final.sh`, the build of
ed30a28, certa md5 `f2807e21…`). The rows without it are S_near and S_t2tnear
([truth_2026-12_near](../truth_2026-12_near/README.md)); this build with `--far-copies off` writes their records
unchanged. minibwa's and BWA-MEM2's rows come from their 30x target records. CPU and memory in the
[README](README.md).

## HG002

v5q, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,373 | 364 | 1,271 | 488 | 3,496 |
| + --far-copies cap | 1,454 | 319 | 1,276 | 478 | 3,527 |
| CERTA --mapq pair --t2t | 1,184 | 339 | 1,248 | 498 | 3,269 |
| + --far-copies cap | 1,336 | 303 | 1,269 | 490 | 3,398 |
| minibwa | 1,436 | 309 | 1,281 | 494 | 3,520 |
| BWA-MEM2 | 1,419 | 342 | 1,329 | 519 | 3,609 |

v5q, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 463 | 101 | 126 | 36 | 726 |
| + --far-copies cap | 561 | 71 | 131 | 26 | 789 |
| CERTA --mapq pair --t2t | 394 | 73 | 111 | 35 | 613 |
| + --far-copies cap | 550 | 51 | 130 | 27 | 758 |
| minibwa | 556 | 71 | 127 | 30 | 784 |
| BWA-MEM2 | 548 | 82 | 130 | 29 | 789 |

v5q, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,287 | 352 | 1,260 | 487 | 3,386 |
| + --far-copies cap | 1,368 | 307 | 1,265 | 477 | 3,417 |
| CERTA --mapq pair --t2t | 1,112 | 327 | 1,237 | 495 | 3,171 |
| + --far-copies cap | 1,261 | 291 | 1,258 | 487 | 3,297 |
| minibwa | 1,388 | 290 | 1,271 | 490 | 3,439 |
| BWA-MEM2 | 1,367 | 322 | 1,318 | 514 | 3,521 |

v5q, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 86 | 12 | 14 | 1 | 113 |
| + --far-copies cap | 86 | 12 | 14 | 1 | 113 |
| CERTA --mapq pair --t2t | 72 | 12 | 14 | 3 | 101 |
| + --far-copies cap | 75 | 12 | 14 | 3 | 104 |
| minibwa | 48 | 19 | 13 | 3 | 83 |
| BWA-MEM2 | 52 | 20 | 13 | 4 | 89 |

## HG002

cmrg, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 586 | 158 | 217 | 66 | 1,027 |
| + --far-copies cap | 690 | 119 | 226 | 59 | 1,094 |
| CERTA --mapq pair --t2t | 513 | 130 | 203 | 63 | 909 |
| + --far-copies cap | 665 | 101 | 217 | 56 | 1,039 |
| minibwa | 687 | 113 | 223 | 55 | 1,078 |
| BWA-MEM2 | 676 | 129 | 232 | 59 | 1,096 |

cmrg, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 378 | 94 | 62 | 17 | 551 |
| + --far-copies cap | 488 | 63 | 70 | 9 | 630 |
| CERTA --mapq pair --t2t | 329 | 72 | 53 | 15 | 469 |
| + --far-copies cap | 483 | 46 | 68 | 9 | 606 |
| minibwa | 483 | 60 | 67 | 12 | 622 |
| BWA-MEM2 | 478 | 67 | 68 | 12 | 625 |

cmrg, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 578 | 156 | 216 | 66 | 1,016 |
| + --far-copies cap | 682 | 117 | 225 | 59 | 1,083 |
| CERTA --mapq pair --t2t | 508 | 128 | 202 | 63 | 901 |
| + --far-copies cap | 660 | 99 | 216 | 56 | 1,031 |
| minibwa | 683 | 106 | 221 | 55 | 1,065 |
| BWA-MEM2 | 673 | 125 | 230 | 58 | 1,086 |

cmrg, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 8 | 2 | 1 | 0 | 11 |
| + --far-copies cap | 8 | 2 | 1 | 0 | 11 |
| CERTA --mapq pair --t2t | 5 | 2 | 1 | 0 | 8 |
| + --far-copies cap | 5 | 2 | 1 | 0 | 8 |
| minibwa | 4 | 7 | 2 | 0 | 13 |
| BWA-MEM2 | 3 | 4 | 2 | 1 | 10 |

## HG002

v421, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 471 | 94 | 94 | 41 | 700 |
| + --far-copies cap | 522 | 64 | 98 | 41 | 725 |
| CERTA --mapq pair --t2t | 297 | 91 | 86 | 43 | 517 |
| + --far-copies cap | 419 | 80 | 92 | 43 | 634 |
| minibwa | 513 | 60 | 100 | 44 | 717 |
| BWA-MEM2 | 483 | 75 | 101 | 44 | 703 |

v421, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 152 | 47 | 7 | 2 | 208 |
| + --far-copies cap | 211 | 28 | 11 | 2 | 252 |
| CERTA --mapq pair --t2t | 78 | 45 | 6 | 5 | 134 |
| + --far-copies cap | 200 | 44 | 10 | 4 | 258 |
| minibwa | 206 | 39 | 12 | 6 | 263 |
| BWA-MEM2 | 200 | 47 | 11 | 7 | 265 |

v421, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 446 | 92 | 92 | 40 | 670 |
| + --far-copies cap | 497 | 62 | 96 | 40 | 695 |
| CERTA --mapq pair --t2t | 281 | 89 | 84 | 42 | 496 |
| + --far-copies cap | 403 | 78 | 90 | 42 | 613 |
| minibwa | 495 | 58 | 98 | 43 | 694 |
| BWA-MEM2 | 467 | 73 | 99 | 43 | 682 |

v421, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 25 | 2 | 3 | 1 | 31 |
| + --far-copies cap | 25 | 2 | 3 | 1 | 31 |
| CERTA --mapq pair --t2t | 16 | 2 | 3 | 1 | 22 |
| + --far-copies cap | 16 | 2 | 3 | 1 | 22 |
| minibwa | 18 | 2 | 3 | 1 | 24 |
| BWA-MEM2 | 16 | 2 | 3 | 1 | 22 |

## HG005

v421, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 453 | 129 | 58 | 7 | 647 |
| + --far-copies cap | 501 | 95 | 59 | 7 | 662 |
| CERTA --mapq pair --t2t | 345 | 145 | 57 | 13 | 560 |
| + --far-copies cap | 424 | 97 | 56 | 10 | 587 |
| minibwa | 472 | 71 | 55 | 8 | 606 |
| BWA-MEM2 | 457 | 96 | 64 | 9 | 626 |

v421, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 210 | 80 | 14 | 0 | 304 |
| + --far-copies cap | 251 | 59 | 15 | 0 | 325 |
| CERTA --mapq pair --t2t | 178 | 98 | 16 | 4 | 296 |
| + --far-copies cap | 247 | 64 | 15 | 1 | 327 |
| minibwa | 243 | 48 | 15 | 2 | 308 |
| BWA-MEM2 | 243 | 69 | 14 | 0 | 326 |

v421, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 439 | 125 | 56 | 7 | 627 |
| + --far-copies cap | 487 | 91 | 57 | 7 | 642 |
| CERTA --mapq pair --t2t | 332 | 141 | 55 | 13 | 541 |
| + --far-copies cap | 411 | 93 | 54 | 10 | 568 |
| minibwa | 460 | 68 | 53 | 8 | 589 |
| BWA-MEM2 | 443 | 92 | 62 | 9 | 606 |

v421, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 14 | 4 | 2 | 0 | 20 |
| + --far-copies cap | 14 | 4 | 2 | 0 | 20 |
| CERTA --mapq pair --t2t | 13 | 4 | 2 | 0 | 19 |
| + --far-copies cap | 13 | 4 | 2 | 0 | 19 |
| minibwa | 12 | 3 | 2 | 0 | 17 |
| BWA-MEM2 | 14 | 4 | 2 | 0 | 20 |

## HG001

v421, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 456 | 139 | 74 | 28 | 697 |
| + --far-copies cap | 460 | 96 | 76 | 30 | 662 |
| CERTA --mapq pair --t2t | 373 | 160 | 70 | 31 | 634 |
| + --far-copies cap | 381 | 96 | 72 | 30 | 579 |
| minibwa | 452 | 95 | 77 | 29 | 653 |
| BWA-MEM2 | 427 | 116 | 74 | 28 | 645 |

v421, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 115 | 56 | 13 | 3 | 187 |
| + --far-copies cap | 121 | 28 | 15 | 5 | 169 |
| CERTA --mapq pair --t2t | 100 | 103 | 12 | 6 | 221 |
| + --far-copies cap | 109 | 49 | 13 | 5 | 176 |
| minibwa | 116 | 46 | 15 | 5 | 182 |
| BWA-MEM2 | 115 | 61 | 16 | 6 | 198 |

v421, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 397 | 111 | 74 | 28 | 610 |
| + --far-copies cap | 401 | 68 | 76 | 30 | 575 |
| CERTA --mapq pair --t2t | 316 | 131 | 70 | 31 | 548 |
| + --far-copies cap | 326 | 67 | 72 | 30 | 495 |
| minibwa | 397 | 66 | 77 | 29 | 569 |
| BWA-MEM2 | 382 | 87 | 74 | 28 | 571 |

v421, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 59 | 28 | 0 | 0 | 87 |
| + --far-copies cap | 59 | 28 | 0 | 0 | 87 |
| CERTA --mapq pair --t2t | 57 | 29 | 0 | 0 | 86 |
| + --far-copies cap | 55 | 29 | 0 | 0 | 84 |
| minibwa | 55 | 29 | 0 | 0 | 84 |
| BWA-MEM2 | 45 | 29 | 0 | 0 | 74 |

## HG001

pp, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,413 | 432 | 736 | 323 | 2,904 |
| + --far-copies cap | 1,501 | 396 | 740 | 317 | 2,954 |
| CERTA --mapq pair --t2t | 1,226 | 448 | 705 | 330 | 2,709 |
| + --far-copies cap | 1,386 | 394 | 720 | 319 | 2,819 |
| minibwa | 1,522 | 434 | 732 | 328 | 3,016 |
| BWA-MEM2 | 1,466 | 491 | 744 | 316 | 3,017 |

pp, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 581 | 121 | 100 | 19 | 821 |
| + --far-copies cap | 646 | 83 | 104 | 18 | 851 |
| CERTA --mapq pair --t2t | 507 | 163 | 90 | 24 | 784 |
| + --far-copies cap | 627 | 109 | 99 | 15 | 850 |
| minibwa | 654 | 154 | 100 | 25 | 933 |
| BWA-MEM2 | 646 | 186 | 100 | 23 | 955 |

pp, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 1,358 | 367 | 723 | 319 | 2,767 |
| + --far-copies cap | 1,446 | 331 | 727 | 313 | 2,817 |
| CERTA --mapq pair --t2t | 1,180 | 382 | 692 | 326 | 2,580 |
| + --far-copies cap | 1,340 | 328 | 707 | 315 | 2,690 |
| minibwa | 1,476 | 367 | 719 | 324 | 2,886 |
| BWA-MEM2 | 1,425 | 424 | 730 | 312 | 2,891 |

pp, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair | 55 | 65 | 14 | 4 | 138 |
| + --far-copies cap | 55 | 65 | 14 | 4 | 138 |
| CERTA --mapq pair --t2t | 46 | 66 | 14 | 4 | 130 |
| + --far-copies cap | 46 | 66 | 14 | 4 | 130 |
| minibwa | 46 | 67 | 14 | 4 | 131 |
| BWA-MEM2 | 41 | 67 | 15 | 4 | 127 |
