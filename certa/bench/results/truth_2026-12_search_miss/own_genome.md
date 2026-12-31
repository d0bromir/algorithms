Each set's mates by their class in HG002's own genome:

| set | mates | labelled | no linear truth | excluded | unique on a haplotype, unlabelled by the other rules | a repeat on both haplotypes | a repeat on one, not placed on the other | not placed on either haplotype | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lost (minibwa MAPQ >= 20, CERTA elsewhere) | 63,544 | 388 | 765 | 5 | 6,874 | 25,545 | 6,871 | 23,096 | 0 |
| reverse (CERTA MAPQ >= 20, minibwa elsewhere) | 64,639 | 1,512 | 389 | 4 | 2,938 | 38,839 | 8,458 | 12,499 | 0 |
| all of test B's mates | 39,887,166 | 32,571,657 | 28,201 | 91,115 | 1,244,642 | 4,728,895 | 438,746 | 783,910 | 0 |

All of test B's mates in each class, and those each run places with MAPQ >= 20:

| class | mates | CERTA, MAPQ >= 20 | minibwa, MAPQ >= 20 |
|---|---:|---:|---:|
| labelled | 32,571,657 | 32,505,000 | 32,502,993 |
| no linear truth | 28,201 | 9,329 | 11,218 |
| excluded | 91,115 | 76,532 | 76,669 |
| unique on a haplotype, unlabelled by the other rules | 1,244,642 | 1,082,262 | 1,098,246 |
| a repeat on both haplotypes | 4,728,895 | 2,760,129 | 2,735,288 |
| a repeat on one, not placed on the other | 438,746 | 135,637 | 150,682 |
| not placed on either haplotype | 783,910 | 383,459 | 417,727 |

The other run's MAPQ at the mates that are a repeat on both haplotypes:

| set | whose MAPQ | 0 | 1-4 | 5-19 | 20-59 | 60 |
|---|---|---:|---:|---:|---:|---:|
| lost | CERTA's | 11,726 | 9,618 | 1,603 | 2,598 | 0 |
| reverse | minibwa's | 26,562 | 5,699 | 3,980 | 2,392 | 206 |

Their states on the two haplotypes (maternal, paternal), the six most frequent:

| set | states | mates |
|---|---|---:|
| lost | pair within the margin, pair within the margin | 10,105 |
| lost | SR, SR | 7,223 |
| lost | a second locus within 1 edit, a second locus within 1 edit | 1,422 |
| lost | pair within the margin, a second locus within 1 edit | 1,272 |
| lost | tied, tied | 930 |
| lost | pair within the margin, SR | 892 |
| reverse | SR, SR | 12,872 |
| reverse | pair within the margin, pair within the margin | 12,614 |
| reverse | a second locus within 1 edit, a second locus within 1 edit | 2,711 |
| reverse | tied, tied | 2,328 |
| reverse | pair within the margin, SR | 1,709 |
| reverse | SR, pair within the margin | 1,210 |
