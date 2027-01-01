## test A (simulated from HG002; the control)

**Check:** the cap run changed MAPQ alone (placements, tiers, AS and proper flags the same, MAPQ never higher, lower only with XJ, no XJ in the off run).

Pairs 10,000,000; labelled mates 18,818,766; mates at an exact tie (E) 562,217, of them labelled 298,500, CERTA at the truth for 98,987 (33.2 %).

### D: labelled mates at exact ties that CERTA and the comparator put on different chromosome copies

The comparator gives them MAPQ 0, so both choices are coin tosses between copies. q: CERTA's share of the mates that exactly one of the two places at the truth; 95 % interval by resampling the truth's 100-kb bins (2,000 times, seed 1).

| comparator | D | CERTA only at the truth | comparator only | both | neither | q (95 % interval) | truth bins (top 10's share of D) | CERTA CPU / peak memory | comparator CPU / peak memory |
|---|---:|---:|---:|---:|---:|---|---|---|---|
| bwa-mem2 | 164,774 | 36,906 | 37,139 | 69 | 90,660 | 0.498 (0.493–0.504) | 4,359 (12.8 %) | 2,311 s / 24.91 GiB | 9,759 s / 33.38 GiB |
| minibwa | 161,774 | 36,831 | 36,836 | 39 | 88,068 | 0.500 (0.495–0.505) | 4,050 (12.5 %) | 2,311 s / 24.91 GiB | 2,167 s / 10.27 GiB |


### Labelled mates at exact ties, by bwa-mem2's MAPQ: each aligner's share at the truth

| set | mates | CERTA | bwa-mem2 | minibwa |
|---|---:|---:|---:|---:|
| bwa-mem2 MAPQ 0 | 288,769 | 33.4 % | 32.1 % | 32.1 % |
| bwa-mem2 MAPQ above 0 | 9,731 | 26.6 % | 34.2 % | 31.3 % |
| bwa-mem2 unmapped | 0 | – | – | – |
| all | 298,500 | 33.2 % | 32.2 % | 32.1 % |

### Labelled mates at exact ties, by where CERTA and the truth are

| CERTA's placement | truth | mates | CERTA at the truth |
|---|---|---:|---:|
| chromosome | chromosome | 284,559 | 33.8 % |
| chromosome | unplaced contig | 5,758 | 0.0 % |
| unplaced contig | chromosome | 2,423 | 0.0 % |
| unplaced contig | unplaced contig | 5,760 | 46.8 % |

### Ties between a chromosome copy and an unplaced one (CERTA and bwa-mem2 apart, bwa-mem2 MAPQ 0)

| CERTA | bwa-mem2 | mates | the chromosome copy at the truth | the unplaced copy at the truth | neither |
|---|---|---:|---:|---:|---:|
| chromosome | unplaced contig | 10,812 | 5,248 | 1,198 | 4,366 |
| unplaced contig | chromosome | 857 | 310 | 147 | 400 |

### The cap's lowered labelled mates (truth_2027-01_far): 286,138, CERTA at the truth for 105,454 (36.9 %)

| S - XJ | mates | CERTA at the truth |
|---|---:|---:|
| 0 | 272,157 | 35.8 % |
| 1-4 | 3,303 | 46.4 % |
| 5-9 | 10,599 | 60.8 % |
| 10 or more | 4 | 0.0 % |
| other (no XJ, or a mate without AS) | 75 | 53.3 % |

Their MAPQ before the cap, by decade: 0: 163,748, 10: 104,060, 20: 5,000, 30: 4,966, 40: 5,747, 50: 2,617.
