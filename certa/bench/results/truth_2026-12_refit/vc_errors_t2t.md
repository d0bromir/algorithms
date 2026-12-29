# DeepVariant errors of the T2T model's refit, by region

DeepVariant 1.10.0 on the variant-calling subsets (HG002 against v5.0q and CMRG, HG005 against v4.2.1); hap.py PASS
errors per run from `vc/errors_table.py` (2026-12-29). The `--t2t` runs: `--intervals --iv-pair all --iv-rescue
local --mapq pair --t2t hs1.cidx --t2t-chain hs1ToHg38.over.chain` (`--long-gaps 1`, the default), mapped on galaxy
by `vc/dv_final.sh` with the build of 9f2e0c2 (main's C++ before the refit, with the committed trees) and with the
same source and the refit headers (certa md5 `8e7ca851…`). Their reads were built again on galaxy and are
md5-identical to a2's. Every record has the same name, flag, contig, position, CIGAR and mate fields in both runs;
MAPQ differs on 9.6 % of HG002's records and 9.1 % of HG005's. The rows without `--t2t`, minibwa's and BWA-MEM2's
are those of [vc_errors.md](vc_errors.md). Costs in the README.

v5q, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 1,207 | 361 | 1,246 | 504 | 3,318 |
| CERTA --mapq pair --t2t, refit | 1,188 | 351 | 1,250 | 501 | 3,290 |
| CERTA --mapq pair, main (8001bbe) | 1,375 | 374 | 1,274 | 489 | 3,512 |
| CERTA --mapq pair, refit | 1,379 | 369 | 1,274 | 490 | 3,512 |
| minibwa | 1,436 | 309 | 1,281 | 494 | 3,520 |
| BWA-MEM2 | 1,419 | 342 | 1,329 | 519 | 3,609 |

v5q, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 410 | 86 | 107 | 33 | 636 |
| CERTA --mapq pair --t2t, refit | 394 | 73 | 111 | 35 | 613 |
| CERTA --mapq pair, main (8001bbe) | 459 | 99 | 122 | 33 | 713 |
| CERTA --mapq pair, refit | 463 | 101 | 126 | 36 | 726 |
| minibwa | 556 | 71 | 127 | 30 | 784 |
| BWA-MEM2 | 548 | 82 | 130 | 29 | 789 |

v5q, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 1,137 | 348 | 1,235 | 502 | 3,222 |
| CERTA --mapq pair --t2t, refit | 1,116 | 339 | 1,238 | 498 | 3,191 |
| CERTA --mapq pair, main (8001bbe) | 1,287 | 362 | 1,262 | 488 | 3,399 |
| CERTA --mapq pair, refit | 1,293 | 357 | 1,262 | 489 | 3,401 |
| minibwa | 1,388 | 290 | 1,271 | 490 | 3,439 |
| BWA-MEM2 | 1,367 | 322 | 1,318 | 514 | 3,521 |

v5q, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 70 | 13 | 14 | 2 | 99 |
| CERTA --mapq pair --t2t, refit | 72 | 12 | 15 | 3 | 102 |
| CERTA --mapq pair, main (8001bbe) | 88 | 12 | 15 | 1 | 116 |
| CERTA --mapq pair, refit | 86 | 12 | 15 | 1 | 114 |
| minibwa | 48 | 19 | 13 | 3 | 83 |
| BWA-MEM2 | 52 | 20 | 13 | 4 | 89 |

cmrg, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 529 | 145 | 201 | 62 | 937 |
| CERTA --mapq pair --t2t, refit | 519 | 134 | 202 | 62 | 917 |
| CERTA --mapq pair, main (8001bbe) | 598 | 166 | 212 | 58 | 1,034 |
| CERTA --mapq pair, refit | 592 | 160 | 217 | 65 | 1,034 |
| minibwa | 687 | 113 | 223 | 55 | 1,078 |
| BWA-MEM2 | 676 | 129 | 232 | 59 | 1,096 |

cmrg, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 339 | 85 | 51 | 13 | 488 |
| CERTA --mapq pair --t2t, refit | 329 | 72 | 53 | 15 | 469 |
| CERTA --mapq pair, main (8001bbe) | 376 | 95 | 58 | 12 | 541 |
| CERTA --mapq pair, refit | 378 | 94 | 62 | 17 | 551 |
| minibwa | 483 | 60 | 67 | 12 | 622 |
| BWA-MEM2 | 478 | 67 | 68 | 12 | 625 |

cmrg, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 523 | 143 | 199 | 62 | 927 |
| CERTA --mapq pair --t2t, refit | 514 | 132 | 200 | 62 | 908 |
| CERTA --mapq pair, main (8001bbe) | 586 | 163 | 210 | 58 | 1,017 |
| CERTA --mapq pair, refit | 584 | 158 | 215 | 65 | 1,022 |
| minibwa | 683 | 106 | 221 | 55 | 1,065 |
| BWA-MEM2 | 673 | 125 | 230 | 58 | 1,086 |

cmrg, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 6 | 2 | 2 | 0 | 10 |
| CERTA --mapq pair --t2t, refit | 5 | 2 | 2 | 0 | 9 |
| CERTA --mapq pair, main (8001bbe) | 12 | 3 | 2 | 0 | 17 |
| CERTA --mapq pair, refit | 8 | 2 | 2 | 0 | 12 |
| minibwa | 4 | 7 | 2 | 0 | 13 |
| BWA-MEM2 | 3 | 4 | 2 | 1 | 10 |

v421, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 351 | 154 | 56 | 12 | 573 |
| CERTA --mapq pair --t2t, refit | 345 | 146 | 57 | 13 | 561 |
| CERTA --mapq pair, main (8001bbe) | 448 | 127 | 58 | 10 | 643 |
| CERTA --mapq pair, refit | 452 | 130 | 58 | 7 | 647 |
| minibwa | 472 | 71 | 55 | 8 | 606 |
| BWA-MEM2 | 457 | 96 | 64 | 9 | 626 |

v421, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 177 | 107 | 16 | 4 | 304 |
| CERTA --mapq pair --t2t, refit | 178 | 98 | 16 | 4 | 296 |
| CERTA --mapq pair, main (8001bbe) | 212 | 78 | 14 | 2 | 306 |
| CERTA --mapq pair, refit | 210 | 80 | 14 | 0 | 304 |
| minibwa | 243 | 48 | 15 | 2 | 308 |
| BWA-MEM2 | 243 | 69 | 14 | 0 | 326 |

v421, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 337 | 150 | 54 | 12 | 553 |
| CERTA --mapq pair --t2t, refit | 332 | 142 | 55 | 13 | 542 |
| CERTA --mapq pair, main (8001bbe) | 434 | 122 | 56 | 10 | 622 |
| CERTA --mapq pair, refit | 438 | 126 | 56 | 7 | 627 |
| minibwa | 460 | 68 | 53 | 8 | 589 |
| BWA-MEM2 | 443 | 92 | 62 | 9 | 606 |

v421, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair --t2t, before the refit | 14 | 4 | 2 | 0 | 20 |
| CERTA --mapq pair --t2t, refit | 13 | 4 | 2 | 0 | 19 |
| CERTA --mapq pair, main (8001bbe) | 14 | 5 | 2 | 0 | 21 |
| CERTA --mapq pair, refit | 14 | 4 | 2 | 0 | 20 |
| minibwa | 12 | 3 | 2 | 0 | 17 |
| BWA-MEM2 | 14 | 4 | 2 | 0 | 20 |
