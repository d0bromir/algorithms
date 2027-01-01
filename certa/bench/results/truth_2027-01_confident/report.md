# Test B's mates that CERTA places with MAPQ >= 20 away from their truth while minibwa is at it

Produced by `truth_confident.py score` (bench/truth_confident.py); the plan is PLAN.txt.

## Checks

- W: 374 mates in 288 pairs; scored 374; records missing or unmapped: 0.
- a. Window (s_c >= the record's own CIGAR's score): 0 of 559 records fail.
- a. DP (e_c = XE at S0 and S1 records): 0 of 171 records fail.
- b, c, d (XU, the edit certificate, XS): 0 W mates fail.
- e. Mapped again: 576 records of 288 pairs; 0 missing there, 0 differ in a field or tag other than XO, XN, XM.
- CERTA's pairs: the proper-pair rule on the realigned starts agrees with flag 0x2 for 357 of 357 W mates with a mapped partner.

## W

| | S0 | S1 | SR | S2 | SL | PR | R | IV | MR | BM | none | all |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| W mates by CERTA's tier | 40 | 78 | 0 | 0 | 0 | 170 | 12 | 10 | 64 | 0 | 0 | 374 |

| MAPQ at W | 0 | 1-4 | 5-19 | 20-29 | 30-39 | 40-49 | 50-59 | 60 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA's (wrong) | 0 | 0 | 0 | 195 | 78 | 74 | 27 | 0 |
| minibwa's (at the locus) | 212 | 46 | 66 | 9 | 14 | 17 | 3 | 7 |
| CERTA's partner | 20 | 32 | 88 | 78 | 51 | 73 | 32 | 0 |

- Partners: CERTA's tier PR 170, MR 60, S0 46, S1 45, IV 31, UN 17, R 5; in the truth's pair aligned at its truth 290, the window 84.
- Proper: CERTA's pair 338, the truth's 372.

## W under CERTA's objective

| class | S0 | S1 | SR | S2 | SL | PR | R | IV | MR | BM | none | all | F (capped below 20) | seen | not seen | seen unknown |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a check fails | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | **0** | 0 | 0 | 0 | 0 |
| search miss | 11 | 8 | 0 | 0 | 0 | 7 | 1 | 3 | 3 | 0 | 0 | **33** | 31 | 19 | 0 | 14 |
| tie | 23 | 25 | 0 | 0 | 0 | 64 | 9 | 1 | 31 | 0 | 0 | **153** | 153 | 39 | 9 | 105 |
| close (1-9) | 5 | 34 | 0 | 0 | 0 | 73 | 1 | 4 | 24 | 0 | 0 | **141** | 54 | 18 | 21 | 102 |
| clear (10+) | 1 | 11 | 0 | 0 | 0 | 26 | 1 | 2 | 6 | 0 | 0 | **47** | 1 | 6 | 6 | 35 |
| all | 40 | 78 | 0 | 0 | 0 | 170 | 12 | 10 | 64 | 0 | 0 | **374** | 239 | 82 | 36 | 256 |

V_certa - V_truth: <= -10 18, -9..-5 3, -4..-1 4, 0 155, 1-3 66, 4-9 80, 10-19 36, 20+ 12.

- Search misses: single-end (s_t > XL or no XL) 12; pair only 21.
- The far-copy cap's MAPQ at W: 0 179, 1-4 21, 5-19 39, 20-29 66, 30-39 25, 40-49 25, 50-59 19, 60 0.
- XK (--near-copies cap's copy) at W mates: 0.

GIAB strata of W (a mate counts in each stratum it is in):

| class | bench | easy | difficult | lowmap_segdup | segdup | lowmap | tandem | mhc | cmrg_falsedup | par |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a check fails | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| search miss | 21 | 0 | 32 | 32 | 25 | 32 | 11 | 0 | 1 | 0 |
| tie | 53 | 0 | 147 | 147 | 117 | 143 | 54 | 0 | 2 | 0 |
| close (1-9) | 65 | 2 | 137 | 137 | 118 | 123 | 72 | 0 | 0 | 0 |
| clear (10+) | 15 | 0 | 47 | 47 | 46 | 42 | 26 | 0 | 0 | 0 |
| all | 154 | 2 | 363 | 363 | 306 | 340 | 163 | 0 | 3 | 0 |

## W'

- W' (minibwa MAPQ >= 20 away from the truth, CERTA at it, more than 1 kb apart): 81.
- CERTA's MAPQ there (it is at the locus): 0 1, 1-4 29, 5-19 17, 20-29 7, 30-39 11, 40-49 8, 50-59 8, 60 0.
- minibwa's (wrong): 0 0, 1-4 0, 5-19 0, 20-29 33, 30-39 32, 40-49 9, 50-59 3, 60 4.

## The plan's rule

- n = 374 W mates (11.5 per million labelled mates).
- Search misses 33 (8.824 %); F 239 (63.904 %); clear 47 (12.567 %); the marks are n/2.
- **Outcome 2: plan a far-copy cap next.**
