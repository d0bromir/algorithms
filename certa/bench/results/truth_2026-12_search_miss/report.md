# Test B's mates that minibwa places with MAPQ >= 20 and CERTA elsewhere, against the truth

Produced by `truth_search_miss.py score` (bench/truth_search_miss.py); the plan is PLAN.txt.

## Checks

- Pairs: 19,943,583; mates CERTA wrote a primary record for: 39,887,166 of 39,887,166.
- Records of the selected pairs missing from the SAM: 0.
- Window check (s_certa >= the record's own CIGAR's score): 0 records fail.
- Bound check (s_truth <= XU): 0 M mates fail.
- The proper-pair rule against CERTA's flag 0x2, on the first 200,000 pairs with both mates placed: 199,968 agree (99.984 %).

## Each run on test B's labelled mates

| run | at the locus | away from the locus (misplaced or unplaced) | CPU | memory |
|---|---:|---:|---:|---:|
| CERTA | 32,520,979 (99.844 %) | 50,678 | 3,704 s | 21.47 GiB |
| minibwa | 32,518,347 (99.836 %) | 53,310 | 3,367 s | 9.66 GiB |

Labelled mates: 32,571,657. At the locus: the truth's contig and strand, within 150 bp.

## The lost and the reverse sets

| set | mates | labelled | no linear truth | excluded | unlabelled | labelled: minibwa at the locus | CERTA at the locus | neither |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| lost (minibwa MAPQ >= 20, CERTA elsewhere) | 63,544 | 388 | 765 | 5 | 62,386 | 198 | 81 | 109 |
| reverse (CERTA MAPQ >= 20, minibwa elsewhere) | 64,639 | 1,512 | 389 | 4 | 62,734 | 374 | 824 | 314 |

CERTA's tier at the labelled lost mates:

| | S0 | S1 | SR | S2 | SL | PR | R | IV | MR | BM | none |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M: minibwa at the locus | 4 | 42 | 0 | 0 | 0 | 35 | 5 | 46 | 56 | 0 | 10 |
| C: CERTA at the locus | 5 | 7 | 0 | 0 | 0 | 19 | 0 | 22 | 28 | 0 | 0 |
| N: neither | 1 | 9 | 0 | 0 | 0 | 16 | 0 | 43 | 32 | 0 | 8 |

MAPQ at the labelled mates of each set:

| set | whose MAPQ | 0 | 1-4 | 5-19 | 20-59 | 60 |
|---|---|---:|---:|---:|---:|---:|
| lost, M | CERTA's (wrong) | 29 | 69 | 50 | 50 | 0 |
| lost, C | minibwa's (wrong) | 0 | 0 | 0 | 77 | 4 |
| lost, N | CERTA's | 30 | 64 | 10 | 5 | 0 |
| reverse, M | CERTA's (wrong) | 0 | 0 | 0 | 374 | 0 |
| reverse, C | minibwa's (wrong) | 536 | 122 | 132 | 33 | 1 |

## The M mates under CERTA's objective

| class | S0 | S1 | SR | S2 | SL | PR | R | IV | MR | BM | none | all |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| unplaced | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | **10** |
| single-end miss | 0 | 4 | 0 | 0 | 0 | 2 | 0 | 13 | 2 | 0 | 0 | **21** |
| partner without a truth | 1 | 9 | 0 | 0 | 0 | 9 | 1 | 8 | 24 | 0 | 0 | **52** |
| pair miss | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 5 | 0 | 0 | **7** |
| CERTA's pair scores as well | 3 | 29 | 0 | 0 | 0 | 24 | 4 | 23 | 25 | 0 | 0 | **108** |

Scored M mates: 198 (M: 198).

- Single-end misses, s_truth - XL: 1-4 7, 5 3, 6-9 2, 10+ 9; no XL: 0.
- Pair misses, V_truth - V_certa: 1-4 2, 5 0, 6-9 0, 10+ 5.
- CERTA's pair scores as well, V_certa - V_truth: tie 17, 1-4 49, 5-9 26, 10+ 16.
- M mates whose partner CERTA places at its locus: 47; whose partner has no truth: 60.
- s_truth against CERTA's own record's AS: above 86, equal 18, below 84.

GIAB strata of the M mates (a mate counts in each stratum it is in):

| class | bench | easy | difficult | lowmap_segdup | segdup | lowmap | tandem | mhc | cmrg_falsedup | par |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| unplaced | 0 | 3 | 7 | 2 | 1 | 1 | 5 | 4 | 0 | 0 |
| single-end miss | 9 | 1 | 20 | 18 | 13 | 12 | 13 | 2 | 0 | 0 |
| partner without a truth | 29 | 0 | 52 | 50 | 33 | 45 | 24 | 0 | 0 | 0 |
| pair miss | 4 | 0 | 7 | 6 | 3 | 6 | 3 | 1 | 0 | 0 |
| CERTA's pair scores as well | 54 | 9 | 98 | 97 | 77 | 82 | 51 | 0 | 0 | 0 |
| all | 96 | 13 | 184 | 173 | 127 | 146 | 96 | 7 | 0 | 0 |

## The plan's rule

- Labelled lost mates: 388; M: 198 (51.031 %; the rule's mark is 2/3).
- Fixable (unplaced, single-end and pair misses): 38 (19.192 % of M; the marks are 1,000 and 1/2 of M).
- **Outcome 3: by the truth, the lost mates are not mostly CERTA's errors; the lead closes.**
