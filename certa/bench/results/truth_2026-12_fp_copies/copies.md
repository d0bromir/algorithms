# HG002's extra low-map false-allele reads, scored at each aligner's copy

## Checks

Sequences: all 133 mates found in the FASTQ; where CERTA's haplotype SAMs hold the same reads (20076 records of the site reads), none differs.

AS is compared with the best contiguous stretch of the record's own CIGAR score for BWA-MEM2 (the plan's clarified check), and with its CIGAR's score less 5 per clipped end for CERTA (its AS includes the clip penalty). minibwa's AS uses other scores.

| run | records | NM recomputed = NM tag | AS equal | band below own CIGAR |
|---|---:|---:|---:|---:|
| `S_t2trefit` | 133 | 133 of 133 | 133 of 133 | 8 |
| `S_refit` | 133 | 133 of 133 | 133 of 133 | 8 |
| minibwa | 106 | 106 of 106 | 0 of 106 | 10 |
| BWA-MEM2 | 100 | 100 of 100 | 98 of 100 | 9 |

The plan's checks (NM >= 99 % in every run, BWA-MEM2's AS >= 95 %): pass.

## 1. The rule: the reads minibwa puts at another copy

| aligner | reads at another copy | equal (abs D <= 4) | CERTA's better (D >= 5) | its own better (D <= -5) | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|
| minibwa | 69 | 44 | 21 | 4 | 75,512 s | 9.5 GiB |
| BWA-MEM2 | 30 | 25 | 2 | 3 | 333,333 s | 34.6 GiB |

CERTA's own row: `S_t2trefit` places all of them at its copy (6,461 s, 42.8 GiB).
**Verdict: the copies tie** for 44 of 69 (at least half).

## 2. D, CERTA's score minus the other aligner's, at the reads it puts at another copy

- minibwa: <= -10: 1, -9 to -5: 3, -4 to -1: 1, 0: 36, 1 to 4: 7, 5 to 9: 8, >= 10: 13
- BWA-MEM2: <= -10: 1, -9 to -5: 2, -4 to -1: 1, 0: 23, 1 to 4: 1, 5 to 9: 2, >= 10: 0
- minibwa, another locus (36): equal 21, CERTA's better 12, other's better 3
- minibwa, shifted (33): equal 23, CERTA's better 9, other's better 1

## 3. BWA-MEM2's own second copy (AS - XS)

- minibwa below the floor at the site (51): AS = XS 26, not in the targets or unmapped 12, 1-4 8, >= 10 3, 5-9 2
- all 156 (156): AS = XS 69, not in the targets or unmapped 36, 5-9 21, 1-4 19, >= 10 11

## 4. The scores

- minibwa: CERTA's locus score median 116, its own 116
- BWA-MEM2: CERTA's locus score median 126, its own 126
