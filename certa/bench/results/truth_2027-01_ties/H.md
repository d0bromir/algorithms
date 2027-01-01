## test H (HG005, held out)

**Check:** the cap run changed MAPQ alone (placements, tiers, AS and proper flags the same, MAPQ never higher, lower only with XJ, no XJ in the off run).

Pairs 19,984,082; labelled mates 30,792,296; mates at an exact tie (E) 1,315,411, of them labelled 59,261, CERTA at the truth for 41,511 (70.0 %).

### D: labelled mates at exact ties that CERTA and the comparator put on different chromosome copies

The comparator gives them MAPQ 0, so both choices are coin tosses between copies. q: CERTA's share of the mates that exactly one of the two places at the truth; 95 % interval by resampling the truth's 100-kb bins (2,000 times, seed 1).

| comparator | D | CERTA only at the truth | comparator only | both | neither | q (95 % interval) | truth bins (top 10's share of D) | CERTA CPU / peak memory | comparator CPU / peak memory |
|---|---:|---:|---:|---:|---:|---|---|---|---|
| bwa-mem2 | 13,693 | 5,775 | 5,588 | 2 | 2,328 | 0.508 (0.496–0.521) | 1,174 (27.7 %) | 4,254 s / 24.78 GiB | 17,300 s / 32.94 GiB |
| minibwa | 13,635 | 5,784 | 5,582 | 1 | 2,268 | 0.509 (0.496–0.523) | 1,132 (28.1 %) | 4,254 s / 24.78 GiB | 3,741 s / 10.09 GiB |

bwa-mem2's D by label: the mate's own edit certificate: D 8,834, q 0.507; the pair certificate: D 4,859, q 0.510.
minibwa's D by label: the mate's own edit certificate: D 8,796, q 0.506; the pair certificate: D 4,839, q 0.517.

### Labelled mates at exact ties, by bwa-mem2's MAPQ: each aligner's share at the truth

| set | mates | CERTA | bwa-mem2 | minibwa |
|---|---:|---:|---:|---:|
| bwa-mem2 MAPQ 0 | 57,371 | 71.2 % | 68.0 % | 68.1 % |
| bwa-mem2 MAPQ above 0 | 1,890 | 36.2 % | 36.8 % | 36.1 % |
| bwa-mem2 unmapped | 0 | – | – | – |
| all | 59,261 | 70.0 % | 67.0 % | 67.1 % |

### Labelled mates at exact ties, by where CERTA and the truth are

| CERTA's placement | truth | mates | CERTA at the truth |
|---|---|---:|---:|
| chromosome | chromosome | 56,748 | 72.0 % |
| chromosome | unplaced contig | 771 | 0.0 % |
| unplaced contig | chromosome | 332 | 0.0 % |
| unplaced contig | unplaced contig | 1,410 | 44.5 % |

### Ties between a chromosome copy and an unplaced one (CERTA and bwa-mem2 apart, bwa-mem2 MAPQ 0)

| CERTA | bwa-mem2 | mates | the chromosome copy at the truth | the unplaced copy at the truth | neither |
|---|---|---:|---:|---:|---:|
| chromosome | unplaced contig | 2,322 | 1,758 | 126 | 438 |
| unplaced contig | chromosome | 135 | 50 | 14 | 71 |

### The cap's lowered labelled mates (truth_2027-01_far): 61,652, CERTA at the truth for 43,554 (70.6 %)

| S - XJ | mates | CERTA at the truth |
|---|---:|---:|
| 0 | 58,332 | 70.8 % |
| 1-4 | 1,202 | 57.4 % |
| 5-9 | 2,073 | 72.7 % |
| 10 or more | 3 | 100.0 % |
| other (no XJ, or a mate without AS) | 42 | 73.8 % |

Their MAPQ before the cap, by decade: 0: 15,311, 10: 42,047, 20: 1,223, 30: 1,452, 40: 1,284, 50: 335.
