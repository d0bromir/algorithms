# CERTA-only false SNV sites: where the false allele lies in the reads, and what the other aligners do with it

Reads per class (S_t2trefit's counted reads at the CERTA-only sites): low-map: 156 false-allele reads only CERTA counts, 174 both count, 602 other reads; segdup: 246 false-allele reads only CERTA counts, 129 both count, 649 other reads; other: 50 false-allele reads only CERTA counts, 388 both count, 588 other reads.

Distinct mates among the low-map 156: 133.

## 1. The rule: the low-map false-allele reads only CERTA counts, by what the other aligner does with that read base

| aligner | reads | not in the targets or unmapped | another locus | clipped | shifted | below the floor | at the site, MAPQ >= 5 | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| minibwa | 156 | 33 | 36 | 1 | 35 | 51 | 0 | 75,512 s | 9.5 GiB |
| BWA-MEM2 | 156 | 36 | 14 | 1 | 17 | 48 | 40 | 333,333 s | 34.6 GiB |

minibwa clips 1 of 156 (0.6 %); the rule's threshold is 1/3 (52 reads).
**Verdict: less than 1/3.** Clipping is not a main source, and no clipping rule follows. The largest other outcome: another locus or not in the targets (69; another locus or not in the targets 69, below the floor 51, shifted 35).

## 2. Where the false allele lies in CERTA's record

Distance from the read base at the site to the nearer end of CERTA's aligned part (0: the outermost aligned base). Uniform positions would put about 13 % within 10 bases of an end of a 151-base read.

| reads | n | median | 0-4 | 5-9 | 10-19 | >= 20 | of those within 20, nearer the 3' end | CERTA's record soft-clipped | run | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| low-map, only CERTA counts them | 156 | 33 | 6 % | 7 % | 12 % | 75 % | 20 of 39 | 36 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| &nbsp;&nbsp;minibwa: not in the targets or unmapped | 33 | 35 | 9 % | 9 % | 15 % | 67 % | 6 of 11 | 2 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| &nbsp;&nbsp;minibwa: another locus | 36 | 31.5 | 6 % | 3 % | 14 % | 78 % | 4 of 8 | 10 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| &nbsp;&nbsp;minibwa: clipped | 1 | 4 | 100 % | 0 % | 0 % | 0 % | 0 of 1 | 1 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| &nbsp;&nbsp;minibwa: shifted | 35 | 46 | 6 % | 3 % | 6 % | 86 % | 4 of 5 | 12 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| &nbsp;&nbsp;minibwa: below the floor | 51 | 32 | 2 % | 12 % | 14 % | 73 % | 6 of 14 | 11 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| low-map, both count them (the control) | 174 | 35 | 7 % | 6 % | 14 % | 72 % | 27 of 49 | 26 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| low-map, CERTA's other counted reads | 602 | 32 | 10 % | 8 % | 14 % | 68 % | 85 of 193 | 81 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| segdup, only CERTA counts them | 246 | 33 | 11 % | 8 % | 15 % | 67 % | 40 of 82 | 10 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| segdup, both count them | 129 | 36 | 7 % | 9 % | 6 % | 78 % | 17 of 29 | 7 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| other, only CERTA counts them | 50 | 44 | 4 % | 8 % | 18 % | 70 % | 4 of 15 | 13 | `S_t2trefit` | 6,461 s | 42.8 GiB |
| other, both count them | 388 | 30 | 7 % | 8 % | 23 % | 62 % | 89 of 148 | 68 | `S_t2trefit` | 6,461 s | 42.8 GiB |

## 3. The low-map reads only CERTA counts, by outcome


### minibwa: not in the targets or unmapped (33)

- CERTA's tier: MR 22, R 5, IV 2, S0 2, S1 1, SR 1
- CERTA's NM: 0-2 31, 3-6 1, >= 7 1
- BWA-MEM2: not in the targets or unmapped 23, below the floor 6, at the site, MAPQ >= 5 3, shifted 1
- minibwa's record: not in the targets 33

### minibwa: another locus (36)

- CERTA's tier: IV 21, MR 6, R 6, PR 3
- CERTA's NM: 0-2 14, >= 7 13, 3-6 9
- BWA-MEM2: at the site, MAPQ >= 5 13, another locus 11, below the floor 10, not in the targets or unmapped 1, shifted 1
- minibwa's record: MAPQ < 5 21, MAPQ >= 5 15
- how far from CERTA's: same contig, < 1 kb 25, same contig, 1 kb - 1 Mb 11

### minibwa: clipped (1)

- CERTA's tier: IV 1
- CERTA's NM: 0-2 1
- BWA-MEM2: below the floor 1
- minibwa's clip there: 1-9 1
- the false allele's depth in the clip (0: next to the aligned part): 0 1
- the clipped end, as sequenced: 5' 1
- minibwa's MAPQ: < 5 1

### minibwa: shifted (35)

- CERTA's tier: IV 15, PR 8, S1 7, MR 4, S0 1
- CERTA's NM: 3-6 19, 0-2 10, >= 7 6
- BWA-MEM2: shifted 13, at the site, MAPQ >= 5 12, below the floor 9, clipped 1
- where minibwa aligns that read base: > 100 bp 14, 21-50 bp 12, 51-100 bp 7, 6-20 bp 1, in an insertion 1
- minibwa's MAPQ: < 5 18, >= 5 17

### minibwa: below the floor (51)

- CERTA's tier: MR 20, IV 13, PR 10, S1 4, R 3, S0 1
- CERTA's NM: 0-2 36, 3-6 11, >= 7 4
- BWA-MEM2: below the floor 22, at the site, MAPQ >= 5 12, not in the targets or unmapped 12, another locus 3, shifted 2

## 4. By site (low-map)

- 55 sites; 46 have a false-allele read only CERTA counts; 36 have 2 or more.
- Sites where minibwa clips more than half of them: 0; where it clips any: 1.
- sites by their most common outcome: below the floor 15, not in the targets or unmapped 12, shifted 12, another locus 7

## 5. The segdup and other sites (reported)


### segdup: false-allele reads only CERTA counts

| aligner | reads | not in the targets or unmapped | another locus | clipped | shifted | below the floor | at the site, MAPQ >= 5 | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| minibwa | 246 | 107 | 21 | 0 | 1 | 117 | 0 | 75,512 s | 9.5 GiB |
| BWA-MEM2 | 246 | 91 | 15 | 0 | 1 | 136 | 3 | 333,333 s | 34.6 GiB |

### other: false-allele reads only CERTA counts

| aligner | reads | not in the targets or unmapped | another locus | clipped | shifted | below the floor | at the site, MAPQ >= 5 | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| minibwa | 50 | 3 | 8 | 0 | 31 | 8 | 0 | 75,512 s | 9.5 GiB |
| BWA-MEM2 | 50 | 3 | 0 | 1 | 15 | 7 | 24 | 333,333 s | 34.6 GiB |

## Checks

- no read-length or strand differences at the locus
