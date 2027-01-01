## test B (HG002)

**Check:** the cap run changed MAPQ alone (placements, tiers, AS and proper flags the same, MAPQ never higher, lower only with XJ, no XJ in the off run).

Pairs 19,943,583; labelled mates 32,571,657; mates at an exact tie (E) 1,172,511, of them labelled 40,485, CERTA at the truth for 20,976 (51.8 %).

### D: labelled mates at exact ties that CERTA and the comparator put on different chromosome copies

The comparator gives them MAPQ 0, so both choices are coin tosses between copies. q: CERTA's share of the mates that exactly one of the two places at the truth; 95 % interval by resampling the truth's 100-kb bins (2,000 times, seed 1).

| comparator | D | CERTA only at the truth | comparator only | both | neither | q (95 % interval) | truth bins (top 10's share of D) | CERTA CPU / peak memory | comparator CPU / peak memory |
|---|---:|---:|---:|---:|---:|---|---|---|---|
| bwa-mem2 | 14,508 | 5,911 | 5,917 | 2 | 2,678 | 0.500 (0.487–0.511) | 1,115 (25.4 %) | 3,699 s / 21.48 GiB | 16,111 s / 31.47 GiB |
| minibwa | 14,505 | 5,879 | 6,014 | 0 | 2,612 | 0.494 (0.481–0.507) | 1,028 (25.6 %) | 3,699 s / 21.48 GiB | 3,367 s / 9.66 GiB |

bwa-mem2's D by label: the mate's own edit certificate: D 8,703, q 0.507; the pair certificate: D 5,805, q 0.485.
minibwa's D by label: the mate's own edit certificate: D 8,695, q 0.491; the pair certificate: D 5,810, q 0.502.

### Labelled mates at exact ties, by bwa-mem2's MAPQ: each aligner's share at the truth

| set | mates | CERTA | bwa-mem2 | minibwa |
|---|---:|---:|---:|---:|
| bwa-mem2 MAPQ 0 | 38,438 | 52.8 % | 47.2 % | 47.4 % |
| bwa-mem2 MAPQ above 0 | 2,047 | 34.0 % | 36.8 % | 37.1 % |
| bwa-mem2 unmapped | 0 | – | – | – |
| all | 40,485 | 51.8 % | 46.7 % | 46.9 % |

### Labelled mates at exact ties, by where CERTA and the truth are

| CERTA's placement | truth | mates | CERTA at the truth |
|---|---|---:|---:|
| chromosome | chromosome | 37,226 | 54.5 % |
| chromosome | unplaced contig | 1,004 | 0.0 % |
| unplaced contig | chromosome | 748 | 0.0 % |
| unplaced contig | unplaced contig | 1,507 | 46.6 % |

### Ties between a chromosome copy and an unplaced one (CERTA and bwa-mem2 apart, bwa-mem2 MAPQ 0)

| CERTA | bwa-mem2 | mates | the chromosome copy at the truth | the unplaced copy at the truth | neither |
|---|---|---:|---:|---:|---:|
| chromosome | unplaced contig | 2,999 | 2,190 | 99 | 710 |
| unplaced contig | chromosome | 195 | 66 | 20 | 109 |

### The cap's lowered labelled mates (truth_2027-01_far): 43,434, CERTA at the truth for 23,368 (53.8 %)

| S - XJ | mates | CERTA at the truth |
|---|---:|---:|
| 0 | 39,500 | 52.6 % |
| 1-4 | 1,456 | 52.3 % |
| 5-9 | 2,422 | 73.5 % |
| 10 or more | 2 | 50.0 % |
| other (no XJ, or a mate without AS) | 54 | 81.5 % |

Their MAPQ before the cap, by decade: 0: 13,968, 10: 25,019, 20: 1,218, 30: 1,430, 40: 1,436, 50: 363.
