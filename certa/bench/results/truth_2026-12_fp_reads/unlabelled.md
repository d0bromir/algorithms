# CERTA-only false SNV sites: what the truth labels leave open

## 1. Counted reads at each site, S_t2trefit against minibwa

| class | sites | sites where CERTA counts more false-allele reads | where minibwa does | as many | CERTA false-allele reads | minibwa's | in both | CERTA other reads | minibwa's |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lowmap | 55 | 38 | 7 | 10 | 330 | 219 | 174 | 602 | 496 |
| segdup | 41 | 34 | 4 | 3 | 375 | 161 | 129 | 649 | 346 |
| other | 38 | 13 | 10 | 15 | 438 | 459 | 388 | 588 | 571 |

## 2. CERTA's counted false-allele reads that minibwa does not count there


### lowmap: 156 reads

- minibwa: at the site, MAPQ < 5 or base quality < 10 59, not over the site: not in the targets 33, not over the site: elsewhere, truth unknown, MAPQ < 5 27, not over the site: elsewhere, truth unknown, MAPQ >= 5 17, not over the site: elsewhere, truth right, MAPQ >= 5 10, not over the site: elsewhere, truth right, MAPQ < 5 5, at the site with another base 5
- truth: unknown 135, right 11, misplaced 10
- MAPQ without --t2t: 20-49 64, < 5 50, 50-60 30, 5-19 12
- tier: IV 52, MR 52, PR 21, R 14, S1 12, S0 4, SR 1

### segdup: 246 reads

- minibwa: at the site, MAPQ < 5 or base quality < 10 118, not over the site: not in the targets 107, not over the site: elsewhere, truth unknown, MAPQ < 5 19, not over the site: elsewhere, truth right, MAPQ < 5 2
- truth: unknown 211, misplaced 33, right 2
- MAPQ without --t2t: 5-19 183, < 5 53, 20-49 10
- tier: PR 219, IV 13, S1 12, MR 2

### other: 50 reads

- minibwa: at the site with another base 16, at the site, MAPQ < 5 or base quality < 10 9, not over the site: elsewhere, truth unknown, MAPQ >= 5 8, not over the site: elsewhere, truth unknown, MAPQ < 5 7, not over the site: elsewhere, truth right, MAPQ >= 5 4, not over the site: not in the targets 3, not over the site: elsewhere, truth right, MAPQ < 5 2, not over the site: elsewhere, truth misplaced, MAPQ < 5 1
- truth: unknown 31, right 17, misplaced 2
- MAPQ without --t2t: 50-60 32, 20-49 12, < 5 6
- tier: PR 20, IV 18, S1 8, MR 4

## 3. Why the unlabelled ones have no label (CERTA's default mode on the two haplotypes)

| class | CERTA's counted false-allele reads | unlabelled | unique on a haplotype | a repeat on both | not placed on either | a repeat on one, not placed on the other |
|---|---|---:|---:|---:|---:|---:|
| lowmap | only CERTA counts them | 135 | 15 | 50 | 53 | 17 |
| lowmap | minibwa counts them too | 126 | 31 | 53 | 30 | 12 |
| segdup | only CERTA counts them | 211 | 18 | 180 | 10 | 3 |
| segdup | minibwa counts them too | 117 | 16 | 92 | 6 | 3 |
| other | only CERTA counts them | 31 | 11 | 10 | 8 | 2 |
| other | minibwa counts them too | 259 | 88 | 116 | 33 | 22 |

## 4. The unlabelled reads not placed on either haplotype


### lowmap, only CERTA counts them: 53

- minibwa's best MAPQ: 1-29 27, >= 30 21, 0 5
- minibwa's clipped bases: >= 20 28, none 21, 1-19 4
- minibwa's NM: 0-2 31, 3-6 16, >= 7 6
- CERTA's tier on GRCh38: IV 37, MR 9, R 6, S1 1
- CERTA's NM on GRCh38: 0-2 25, 3-6 18, >= 7 10

### lowmap, minibwa counts them too: 30

- minibwa's best MAPQ: >= 30 17, 1-29 11, 0 2
- minibwa's clipped bases: >= 20 13, none 13, 1-19 4
- minibwa's NM: 0-2 14, >= 7 9, 3-6 7
- CERTA's tier on GRCh38: IV 22, R 4, MR 3, S0 1
- CERTA's NM on GRCh38: 0-2 13, >= 7 11, 3-6 6

### segdup, only CERTA counts them: 10

- minibwa's best MAPQ: 1-29 7, >= 30 3
- minibwa's clipped bases: none 5, >= 20 5
- minibwa's NM: >= 7 4, 3-6 4, 0-2 2
- CERTA's tier on GRCh38: IV 9, MR 1
- CERTA's NM on GRCh38: >= 7 4, 0-2 3, 3-6 3

### segdup, minibwa counts them too: 6

- minibwa's best MAPQ: >= 30 6
- minibwa's clipped bases: 1-19 3, none 2, >= 20 1
- minibwa's NM: 3-6 4, >= 7 2
- CERTA's tier on GRCh38: IV 6
- CERTA's NM on GRCh38: 3-6 4, >= 7 2

### other, only CERTA counts them: 8

- minibwa's best MAPQ: >= 30 5, 1-29 3
- minibwa's clipped bases: >= 20 6, none 1, 1-19 1
- minibwa's NM: 0-2 6, >= 7 2
- CERTA's tier on GRCh38: IV 5, MR 3
- CERTA's NM on GRCh38: >= 7 4, 0-2 3, 3-6 1

### other, minibwa counts them too: 33

- minibwa's best MAPQ: >= 30 30, 1-29 2, 0 1
- minibwa's clipped bases: >= 20 20, 1-19 10, none 3
- minibwa's NM: 0-2 15, 3-6 10, >= 7 8
- CERTA's tier on GRCh38: IV 26, MR 7
- CERTA's NM on GRCh38: 3-6 13, 0-2 12, >= 7 8
