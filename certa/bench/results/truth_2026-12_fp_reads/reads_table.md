# Reads at false SNV sites against the truth (locus 150 bp)

| sites | class | run | sites | counted (>= 2 labelled false-allele reads) | misplacement-driven | false-allele reads: right | misplaced | no linear truth | unknown | right locus, wrong strand |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA-only | lowmap | S_t2trefit | 55 | 13 | 3 | 57 | 12 | 0 | 261 | 0 |
| CERTA-only | segdup | S_t2trefit | 41 | 8 | 8 | 2 | 45 | 0 | 328 | 0 |
| CERTA-only | other | S_t2trefit | 38 | 24 | 1 | 137 | 2 | 9 | 290 | 0 |
| minibwa-only | lowmap | minibwa | 15 | 3 | 0 | 30 | 0 | 0 | 86 | 0 |
| minibwa-only | segdup | minibwa | 39 | 13 | 4 | 44 | 41 | 0 | 270 | 0 |
| minibwa-only | other | minibwa | 41 | 16 | 0 | 64 | 0 | 5 | 1108 | 0 |

Rule (CERTA-only low-map sites): 55 sites, 13 counted, 3 misplacement-driven -> no conclusion: fewer than half of the CERTA-only low-map sites have 2 labelled false-allele reads.


## CERTA's false-allele reads at the CERTA-only lowmap sites (330 reads)


### misplaced: 12

- tier (XT): IV 7, PR 4, MR 1
- XB: 1 7, 2 4, 0 1
- MAPQ with --t2t: 20-49 6, 50-60 5, 5-19 1
- MAPQ without --t2t: < 5, lower 4, 20-49, lower 4, 5-19, lower 3, 50-60, higher 1
- T2T class (XC): T2T: here 12
- minibwa: right, MAPQ >= 5 7, right, MAPQ < 5 3, misplaced, MAPQ >= 5 2
- BWA-MEM2: misplaced, MAPQ >= 5 9, misplaced, MAPQ < 5 2, right, MAPQ >= 5 1
- truth from the site: within 10 kb 8, within 1 Mb 4

### right: 57

- tier (XT): S1 25, PR 18, IV 8, R 3, MR 3
- XB: 1 52, 0 3, 2 2
- MAPQ with --t2t: 50-60 53, 20-49 4
- MAPQ without --t2t: 50-60, lower 31, 20-49, lower 22, 50-60, same 3, 50-60, higher 1
- T2T class (XC): T2T: here 56, T2T: elsewhere in GRCh38 1
- minibwa: right, MAPQ >= 5 49, right, MAPQ < 5 7, misplaced, MAPQ < 5 1
- BWA-MEM2: right, MAPQ >= 5 50, right, MAPQ < 5 7
- truth from the site: within 10 kb 57

### unknown: 261

- tier (XT): MR 86, IV 69, PR 36, S1 31, S0 19, R 19, SR 1
- XB: 1 145, 0 86, 2 30
- MAPQ with --t2t: 20-49 123, 50-60 111, 5-19 27
- MAPQ without --t2t: 20-49, lower 72, < 5, lower 60, 50-60, lower 55, 20-49, higher 25, 50-60, higher 19, 5-19, lower 19, 20-49, same 5, 5-19, same 3, 50-60, same 3
- T2T class (XC): T2T: here 214, T2T: elsewhere in GRCh38 47
- minibwa: unknown truth, MAPQ >= 5 148, unknown truth, MAPQ < 5 80, not in the targets 33
- BWA-MEM2: unknown truth, MAPQ >= 5 164, unknown truth, MAPQ < 5 61, not in the targets 36
- truth from the site: - 261

## CERTA's false-allele reads at the CERTA-only segdup sites (375 reads)


### misplaced: 45

- tier (XT): PR 36, S1 9
- XB: 2 35, 1 10
- MAPQ with --t2t: 5-19 34, 20-49 9, 50-60 2
- MAPQ without --t2t: 5-19, same 21, 20-49, higher 6, < 5, lower 5, 5-19, higher 4, 5-19, lower 3, 50-60, higher 2, 50-60, lower 2, 20-49, lower 2
- T2T class (XC): T2T: here 24, T2T: elsewhere in GRCh38 21
- minibwa: misplaced, MAPQ < 5 16, not in the targets 15, misplaced, MAPQ >= 5 12, right, MAPQ < 5 2
- BWA-MEM2: not in the targets 17, misplaced, MAPQ < 5 14, misplaced, MAPQ >= 5 13, right, MAPQ < 5 1
- truth from the site: within 1 Mb 38, other contig 7

### right: 2

- tier (XT): PR 2
- XB: 2 2
- MAPQ with --t2t: 20-49 2
- MAPQ without --t2t: < 5, lower 2
- T2T class (XC): T2T: here 2
- minibwa: right, MAPQ < 5 2
- BWA-MEM2: right, MAPQ < 5 1, not in the targets 1
- truth from the site: within 10 kb 2

### unknown: 328

- tier (XT): PR 267, S1 23, IV 19, S0 11, MR 7, R 1
- XB: 2 233, 1 88, 0 7
- MAPQ with --t2t: 5-19 184, 20-49 134, 50-60 10
- MAPQ without --t2t: 5-19, same 123, 20-49, lower 59, < 5, lower 47, 20-49, higher 39, 5-19, lower 30, 5-19, higher 11, 50-60, higher 9, 20-49, same 8, 50-60, same 1, 50-60, lower 1
- T2T class (XC): T2T: here 251, T2T: elsewhere in GRCh38 77
- minibwa: unknown truth, MAPQ < 5 119, unknown truth, MAPQ >= 5 117, not in the targets 92
- BWA-MEM2: unknown truth, MAPQ < 5 136, unknown truth, MAPQ >= 5 119, not in the targets 73
- truth from the site: - 328

## CERTA's false-allele reads at the CERTA-only other sites (438 reads)


### misplaced: 2

- tier (XT): IV 2
- XB: 1 2
- MAPQ with --t2t: 50-60 2
- MAPQ without --t2t: 20-49, lower 2
- T2T class (XC): T2T: here 2
- minibwa: right, MAPQ >= 5 2
- BWA-MEM2: misplaced, MAPQ >= 5 2
- truth from the site: within 10 kb 2

### right: 137

- tier (XT): S1 61, PR 36, IV 29, R 5, MR 3, S0 3
- XB: 1 127, 2 7, 0 3
- MAPQ with --t2t: 50-60 136, 20-49 1
- MAPQ without --t2t: 50-60, lower 85, 50-60, same 25, 20-49, lower 21, 50-60, higher 6
- T2T class (XC): T2T: here 137
- minibwa: right, MAPQ >= 5 131, right, MAPQ < 5 5, misplaced, MAPQ < 5 1
- BWA-MEM2: right, MAPQ >= 5 128, right, MAPQ < 5 8, misplaced, MAPQ >= 5 1
- truth from the site: within 10 kb 137

### nolinear: 9

- tier (XT): S1 5, IV 3, PR 1
- XB: 1 9
- MAPQ with --t2t: 20-49 5, 50-60 4
- MAPQ without --t2t: 50-60, higher 5, 50-60, lower 2, 20-49, higher 2
- T2T class (XC): T2T: CHM13 only 7, T2T: here 2
- minibwa: nolinear truth, MAPQ >= 5 9
- BWA-MEM2: nolinear truth, MAPQ >= 5 9
- truth from the site: - 9

### unknown: 290

- tier (XT): IV 139, S1 86, PR 39, MR 18, S0 4, R 4
- XB: 1 263, 0 18, 2 9
- MAPQ with --t2t: 50-60 180, 20-49 103, 5-19 7
- MAPQ without --t2t: 50-60, higher 105, 50-60, lower 83, 20-49, lower 40, 20-49, higher 27, 50-60, same 21, < 5, lower 7, 20-49, same 5, 5-19, lower 2
- T2T class (XC): T2T: here 161, T2T: CHM13 only 126, T2T: elsewhere in GRCh38 3
- minibwa: unknown truth, MAPQ >= 5 274, unknown truth, MAPQ < 5 13, not in the targets 3
- BWA-MEM2: unknown truth, MAPQ >= 5 271, not in the targets 11, unknown truth, MAPQ < 5 8
- truth from the site: - 290

## Reads from each site that a run does not count there (CERTA-only sites)

Reads of the site pairs whose mate's truth covers the site (leftmost base within 150 bp before it), by what each run does with them.

- lowmap, S_t2trefit: counted there 179, there, below MAPQ 5 or base quality 10 7, not over the site: right, MAPQ >= 5 6, not over the site: misplaced, MAPQ < 5 1
- lowmap, minibwa: counted there 148, there, below MAPQ 5 or base quality 10 26, not over the site: right, MAPQ >= 5 9, not over the site: right, MAPQ < 5 9, not over the site: misplaced, MAPQ >= 5 1
- lowmap, bwa-mem2: counted there 162, there, below MAPQ 5 or base quality 10 19, not over the site: right, MAPQ >= 5 5, not over the site: right, MAPQ < 5 4, not over the site: not in the targets 1, not over the site: misplaced, MAPQ >= 5 1, not over the site: misplaced, MAPQ < 5 1
- segdup, S_t2trefit: counted there 42, not over the site: misplaced, MAPQ >= 5 26, not over the site: misplaced, MAPQ < 5 2, not over the site: right, MAPQ >= 5 1
- segdup, minibwa: there, below MAPQ 5 or base quality 10 35, not over the site: not in the targets 22, counted there 13, not over the site: right, MAPQ < 5 1
- segdup, bwa-mem2: there, below MAPQ 5 or base quality 10 38, not over the site: not in the targets 20, counted there 13
- other, S_t2trefit: counted there 364, not over the site: right, MAPQ >= 5 10
- other, minibwa: counted there 346, not over the site: right, MAPQ >= 5 12, not over the site: misplaced, MAPQ >= 5 8, there, below MAPQ 5 or base quality 10 4, not over the site: misplaced, MAPQ < 5 2, not over the site: right, MAPQ < 5 2
- other, bwa-mem2: counted there 343, there, below MAPQ 5 or base quality 10 11, not over the site: right, MAPQ >= 5 10, not over the site: right, MAPQ < 5 7, not over the site: misplaced, MAPQ >= 5 2, not over the site: not in the targets 1
