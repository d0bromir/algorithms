# --far-copies cap against off: test B (HG002, in-sample), without --t2t

Produced by `truth_far.py score` (bench/truth_far.py); the plan is results/truth_2027-01_far/PLAN.txt.

**Check:** the cap changed MAPQ alone: placements, tiers, AS and proper flags are the same; MAPQ is never higher and is lower only with XJ; OFF has no XJ.

Labelled mates: 32,571,657. Misplaced among each run's N most confident placed labelled mates (the boundary MAPQ pro rata), at N = each share of the labelled mates; confident: MAPQ >= 20.

| run | 99.75 % (N = 32,490,228) | 99.29 % (N = 32,340,398) | 98.00 % (N = 31,920,224) | 95.00 % (N = 30,943,074) | sum | confident mates | confident errors | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| off | 14,254.8 | 4,767.1 | 1,589.4 | 646.1 | 21,257.4 | 32,505,000 | 18,063 | 3,699 s | 21.48 GiB |
| cap | 14,016.2 | 4,717.1 | 1,583.1 | 646.1 | 20,962.4 | 32,503,099 | 17,242 | 3,714 s | 21.49 GiB |
| minibwa | 14,848.3 | 6,499.2 | 1,952.7 | 1,893.0 | 25,193.2 | 32,502,993 | 18,860 | 3,367 s | 9.66 GiB |

CPU: user + system; memory: peak resident. Other aligners' runs are earlier ones, on another host state.

**Rule (1):** misplaced summed over the four N 21,257.4 -> 20,962.4 (-294.9); largest rise at one N +0.00 % (at most +1 %): **holds**.

At the off run's own MAPQ levels (N = its placed labelled mates at or above the level):

| level | N | off | cap |
|---|---:|---:|---:|
| MAPQ >= 20 | 32,505,000 | 18,063.0 | 17,893.9 |
| MAPQ >= 40 | 32,468,645 | 10,313.0 | 9,996.3 |
| MAPQ >= 60 | 29,498,709 | 487.0 | 487.0 |

Mates with XJ: 1,940,650; MAPQ lowered: 1,066,410, of them labelled 43,434: misplaced 20,066, at the locus 23,368.

| tier | mapped | XJ | MAPQ lowered | lowered, misplaced | lowered, at the locus | off MAPQ >= 20 -> below |
|---|---:|---:|---:|---:|---:|---:|
| S0 | 27,715,482 | 21,662 | 13,759 | 296 | 591 | 3,663 |
| S1 | 6,973,554 | 43,217 | 13,648 | 373 | 498 | 2,097 |
| SR | 191,980 | 77,091 | 1,882 | 3 | 3 | 77 |
| PR | 2,868,570 | 1,166,356 | 766,223 | 17,169 | 20,958 | 10,392 |
| R | 209,325 | 60,541 | 14,184 | 81 | 69 | 4,583 |
| IV | 838,462 | 61,256 | 35,796 | 429 | 225 | 5,904 |
| MR | 870,431 | 510,527 | 220,918 | 1,715 | 1,024 | 7,030 |

S - XJ (S: the pair's two AS), mates with XJ: -42: 2, -41: 2, -40: 2, -38: 2, -37: 22, -35: 4, -33: 10, -32: 10, -31: 7, -30: 9, -29: 10, -28: 12, -27: 8, -26: 4, -25: 11, -24: 13, -23: 11, -22: 20, -21: 14, -20: 16, -19: 18, -18: 7, -17: 23, -16: 10, -15: 16, -14: 33, -13: 25, -12: 22, -11: 32, -10: 38, -9: 34, -8: 40, -7: 54, -6: 46, -5: 71, -4: 96, -3: 131, -2: 159, -1: 269, 0: 1,172,511, 1: 16,167, 2: 25,923, 3: 25,040, 4: 14,563, 5: 610,651, 6: 10,145, 7: 26,363, 8: 27,736, 9: 9,916, 10: 67, 11: 40, 12: 39, 13: 40, 14: 12, 15: 29, 16: 19, 17: 13, 18: 8, 19: 12, 20: 9, 22: 7, 23: 8, 24: 3, 25: 5, 29: 2, 30: 7, 38: 2
S - XJ (S: the pair's two AS), mates whose MAPQ fell: -42: 2, -41: 1, -40: 2, -38: 2, -37: 21, -35: 4, -33: 8, -32: 7, -31: 5, -30: 5, -29: 8, -28: 8, -27: 8, -26: 4, -25: 4, -24: 7, -23: 4, -22: 13, -21: 6, -20: 14, -19: 8, -18: 5, -17: 15, -16: 10, -15: 12, -14: 19, -13: 15, -12: 9, -11: 20, -10: 19, -9: 13, -8: 25, -7: 30, -6: 23, -5: 37, -4: 49, -3: 55, -2: 92, -1: 149, 0: 1,017,950, 1: 5,491, 2: 5,768, 3: 2,749, 4: 1,807, 5: 28,322, 6: 1,342, 7: 1,510, 8: 575, 9: 115, 10: 10, 11: 5, 12: 4, 13: 3, 14: 2, 15: 2, 16: 4, 17: 4, 18: 2, 22: 1, 23: 2, 30: 2, 38: 2

MAPQ lowered, decade before -> after: 50->50: 106, 50->40: 442, 50->30: 694, 50->20: 5,533, 50->10: 529, 50->0: 1,629, 40->40: 128, 40->30: 1,853, 40->20: 10,771, 40->10: 1,144, 40->0: 5,284, 30->30: 326, 30->20: 13,431, 30->10: 1,243, 30->0: 4,941, 20->20: 411, 20->10: 3,296, 20->0: 15,680, 10->10: 2,307, 10->0: 383,641, 0->0: 613,021

PR 184's W (from the off run): 374 mates; the cap brings 201 below MAPQ 20 (MAPQ 0: 144); with XJ 267.
| tier | W | with XJ | below MAPQ 20 |
|---|---:|---:|---:|
| S0 | 40 | 22 | 21 |
| S1 | 78 | 37 | 34 |
| PR | 170 | 142 | 89 |
| R | 12 | 9 | 7 |
| IV | 10 | 4 | 1 |
| MR | 64 | 53 | 49 |
