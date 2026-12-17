# DeepVariant errors with --long-gaps, by region

DeepVariant 1.10.0 on the variant-calling subsets (HG002 against v5.0q and CMRG, HG005 against v4.2.1); hap.py PASS
errors per run from `vc/errors_table.py` (2026-12-17). CERTA's runs, all with `--intervals --iv-pair all
--iv-rescue local --mapq pair`: the 2026-11-20 build (S_wpair, mapped on galaxy, from `truth_2026-11_refit`),
and this branch's build with `--long-gaps 0` (S_lg0, byte-identical to main f601dc6) and `1` (S_lg1), mapped
on a2 by `vc/long_gaps_vc.sh`. Costs in VALIDATION_RESULTS.md, "Long indels".

v5q, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 1,458 | 364 | 1,321 | 497 | 3,640 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 1,379 | 375 | 1,306 | 491 | 3,551 |
| CERTA --mapq pair, --long-gaps 1 | 1,373 | 373 | 1,278 | 487 | 3,511 |
| minibwa | 1,436 | 309 | 1,281 | 494 | 3,520 |
| BWA-MEM2 | 1,419 | 342 | 1,329 | 519 | 3,609 |

v5q, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 534 | 86 | 135 | 37 | 792 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 458 | 101 | 123 | 32 | 714 |
| CERTA --mapq pair, --long-gaps 1 | 459 | 101 | 122 | 31 | 713 |
| minibwa | 556 | 71 | 127 | 30 | 784 |
| BWA-MEM2 | 548 | 82 | 130 | 29 | 789 |

v5q, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 1,371 | 352 | 1,307 | 495 | 3,525 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 1,291 | 363 | 1,292 | 489 | 3,435 |
| CERTA --mapq pair, --long-gaps 1 | 1,285 | 361 | 1,265 | 485 | 3,396 |
| minibwa | 1,388 | 290 | 1,271 | 490 | 3,439 |
| BWA-MEM2 | 1,367 | 322 | 1,318 | 514 | 3,521 |

v5q, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 87 | 12 | 17 | 2 | 118 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 88 | 12 | 17 | 2 | 119 |
| CERTA --mapq pair, --long-gaps 1 | 88 | 12 | 16 | 2 | 118 |
| minibwa | 48 | 19 | 13 | 3 | 83 |
| BWA-MEM2 | 52 | 20 | 13 | 4 | 89 |

cmrg, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 687 | 151 | 230 | 62 | 1,130 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 597 | 171 | 217 | 59 | 1,044 |
| CERTA --mapq pair, --long-gaps 1 | 598 | 168 | 212 | 58 | 1,036 |
| minibwa | 687 | 113 | 223 | 55 | 1,078 |
| BWA-MEM2 | 676 | 129 | 232 | 59 | 1,096 |

cmrg, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 464 | 79 | 70 | 14 | 627 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 375 | 97 | 58 | 12 | 542 |
| CERTA --mapq pair, --long-gaps 1 | 376 | 97 | 58 | 12 | 543 |
| minibwa | 483 | 60 | 67 | 12 | 622 |
| BWA-MEM2 | 478 | 67 | 68 | 12 | 625 |

cmrg, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 675 | 148 | 228 | 62 | 1,113 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 585 | 168 | 215 | 59 | 1,027 |
| CERTA --mapq pair, --long-gaps 1 | 586 | 165 | 210 | 58 | 1,019 |
| minibwa | 683 | 106 | 221 | 55 | 1,065 |
| BWA-MEM2 | 673 | 125 | 230 | 58 | 1,086 |

cmrg, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 12 | 3 | 2 | 0 | 17 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 12 | 3 | 2 | 0 | 17 |
| CERTA --mapq pair, --long-gaps 1 | 12 | 3 | 2 | 0 | 17 |
| minibwa | 4 | 7 | 2 | 0 | 13 |
| BWA-MEM2 | 3 | 4 | 2 | 1 | 10 |

v421, all:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 484 | 113 | 63 | 9 | 669 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 451 | 125 | 65 | 9 | 650 |
| CERTA --mapq pair, --long-gaps 1 | 450 | 125 | 60 | 9 | 644 |
| minibwa | 472 | 71 | 55 | 8 | 606 |
| BWA-MEM2 | 457 | 96 | 64 | 9 | 626 |

v421, segdups:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 243 | 57 | 14 | 1 | 315 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 214 | 77 | 16 | 1 | 308 |
| CERTA --mapq pair, --long-gaps 1 | 214 | 77 | 15 | 1 | 307 |
| minibwa | 243 | 48 | 15 | 2 | 308 |
| BWA-MEM2 | 243 | 69 | 14 | 0 | 326 |

v421, all difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 469 | 108 | 61 | 9 | 647 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 436 | 120 | 63 | 9 | 628 |
| CERTA --mapq pair, --long-gaps 1 | 436 | 120 | 58 | 9 | 623 |
| minibwa | 460 | 68 | 53 | 8 | 589 |
| BWA-MEM2 | 443 | 92 | 62 | 9 | 606 |

v421, not difficult:

| run | SNV FN | SNV FP | indel FN | indel FP | errors |
|---|---|---|---|---|---|
| CERTA --mapq pair, 2026-11-20 build (wide band) | 15 | 5 | 2 | 0 | 22 |
| CERTA --mapq pair, --long-gaps 0 (main f601dc6) | 15 | 5 | 2 | 0 | 22 |
| CERTA --mapq pair, --long-gaps 1 | 14 | 5 | 2 | 0 | 21 |
| minibwa | 12 | 3 | 2 | 0 | 17 |
| BWA-MEM2 | 14 | 4 | 2 | 0 | 20 |
