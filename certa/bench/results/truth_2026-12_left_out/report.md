# The MAPQ each aligner gives the test B mates its labels leave out

Test B: 19,943,583 pairs, 39,887,166 mates. U (left out by design): 5,951,551 mates (14.92 %). Region: GIAB's low-map regions outside segdups, by each run's own placement ([POS, POS + 150) overlapping them). Counted: primary records with MAPQ >= 5.

## The plan's measure

| run | U placed in the region | N: U there at MAPQ >= 5 | N / minibwa's | labelled there at MAPQ >= 5 | / minibwa's | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--t2t` refit | 2,034,497 | **889,430** | 0.874 | 835,929 | 1.003 | 6,568 s | 42.8 GiB |
| CERTA refit, no `--t2t` | 2,034,497 | **971,086** | 0.954 | 834,860 | 1.002 | 3,597 s | 21.4 GiB |
| minibwa | 2,049,196 | **1,018,206** | 1.000 | 833,395 | 1.000 | 3,367 s | 9.7 GiB |

**Rule:** N(t2t) / N(minibwa) = 0.874 < 1.2: test B does not show that the models' MAPQ on those reads makes HG002's low-map excess. Next: how the reads at the excess sites are aligned.

## By class (reported, not judged)

| class | mates | run | placed | MAPQ >= 5 | >= 5 in the region | >= 5 in segdups | >= 20 in the region | CPU | memory |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| labelled | 32,571,657 | CERTA `--t2t` refit | 32,571,553 | 32,528,153 | 835,929 | 958,669 | 834,449 | 6,568 s | 42.8 GiB |
| labelled | 32,571,657 | CERTA refit, no `--t2t` | 32,571,553 | 32,542,559 | 834,860 | 971,036 | 830,888 | 3,597 s | 21.4 GiB |
| labelled | 32,571,657 | minibwa | 32,571,623 | 32,521,074 | 833,395 | 953,761 | 828,739 | 3,367 s | 9.7 GiB |
| unique on a haplotype, unlabelled by the other rules | 1,244,642 | CERTA `--t2t` refit | 1,225,014 | 1,101,337 | 134,176 | 145,762 | 131,042 | 6,568 s | 42.8 GiB |
| unique on a haplotype, unlabelled by the other rules | 1,244,642 | CERTA refit, no `--t2t` | 1,225,014 | 1,118,930 | 136,732 | 155,004 | 132,617 | 3,597 s | 21.4 GiB |
| unique on a haplotype, unlabelled by the other rules | 1,244,642 | minibwa | 1,232,158 | 1,133,375 | 140,625 | 147,783 | 132,588 | 3,367 s | 9.7 GiB |
| U: all three below | 5,951,551 | CERTA `--t2t` refit | 5,767,405 | 3,436,130 | 889,430 | 750,836 | 856,127 | 6,568 s | 42.8 GiB |
| U: all three below | 5,951,551 | CERTA refit, no `--t2t` | 5,767,405 | 3,822,710 | 971,086 | 956,076 | 898,708 | 3,597 s | 21.4 GiB |
| U: all three below | 5,951,551 | minibwa | 5,830,682 | 3,719,047 | 1,018,206 | 731,014 | 869,007 | 3,367 s | 9.7 GiB |
| a repeat on both haplotypes | 4,728,895 | CERTA `--t2t` refit | 4,651,995 | 2,919,810 | 772,351 | 713,753 | 745,889 | 6,568 s | 42.8 GiB |
| a repeat on both haplotypes | 4,728,895 | CERTA refit, no `--t2t` | 4,651,995 | 3,236,025 | 830,269 | 894,950 | 780,085 | 3,597 s | 21.4 GiB |
| a repeat on both haplotypes | 4,728,895 | minibwa | 4,676,091 | 3,046,751 | 859,781 | 652,907 | 753,765 | 3,367 s | 9.7 GiB |
| of which tied (or SR) on both haplotypes | 745,301 | CERTA `--t2t` refit | 715,162 | 67,211 | 40,337 | 14,893 | 35,168 | 6,568 s | 42.8 GiB |
| of which tied (or SR) on both haplotypes | 745,301 | CERTA refit, no `--t2t` | 715,162 | 145,989 | 56,684 | 54,813 | 44,340 | 3,597 s | 21.4 GiB |
| of which tied (or SR) on both haplotypes | 745,301 | minibwa | 724,238 | 171,778 | 74,613 | 56,056 | 36,691 | 3,367 s | 9.7 GiB |
| a repeat on one, not placed on the other | 438,746 | CERTA `--t2t` refit | 434,955 | 113,977 | 37,842 | 11,964 | 34,861 | 6,568 s | 42.8 GiB |
| a repeat on one, not placed on the other | 438,746 | CERTA refit, no `--t2t` | 434,955 | 167,875 | 55,591 | 28,101 | 45,378 | 3,597 s | 21.4 GiB |
| a repeat on one, not placed on the other | 438,746 | minibwa | 436,686 | 205,720 | 61,577 | 42,101 | 41,191 | 3,367 s | 9.7 GiB |
| not placed on either haplotype | 783,910 | CERTA `--t2t` refit | 680,455 | 402,343 | 79,237 | 25,119 | 75,377 | 6,568 s | 42.8 GiB |
| not placed on either haplotype | 783,910 | CERTA refit, no `--t2t` | 680,455 | 418,810 | 85,226 | 33,025 | 73,245 | 3,597 s | 21.4 GiB |
| not placed on either haplotype | 783,910 | minibwa | 717,905 | 466,576 | 96,848 | 36,006 | 74,051 | 3,367 s | 9.7 GiB |
| other | 0 | CERTA `--t2t` refit | 0 | 0 | 0 | 0 | 0 | 6,568 s | 42.8 GiB |
| other | 0 | CERTA refit, no `--t2t` | 0 | 0 | 0 | 0 | 0 | 3,597 s | 21.4 GiB |
| other | 0 | minibwa | 0 | 0 | 0 | 0 | 0 | 3,367 s | 9.7 GiB |
| no linear truth | 28,201 | CERTA `--t2t` refit | 27,023 | 9,431 | 1,375 | 3,749 | 1,039 | 6,568 s | 42.8 GiB |
| no linear truth | 28,201 | CERTA refit, no `--t2t` | 27,023 | 12,224 | 2,307 | 4,574 | 1,681 | 3,597 s | 21.4 GiB |
| no linear truth | 28,201 | minibwa | 27,740 | 15,761 | 2,889 | 5,396 | 1,663 | 3,367 s | 9.7 GiB |
| excluded | 91,115 | CERTA `--t2t` refit | 76,809 | 76,383 | 0 | 3 | 0 | 6,568 s | 42.8 GiB |
| excluded | 91,115 | CERTA refit, no `--t2t` | 76,809 | 76,580 | 0 | 4 | 0 | 3,597 s | 21.4 GiB |
| excluded | 91,115 | minibwa | 76,827 | 76,761 | 0 | 1 | 0 | 3,367 s | 9.7 GiB |

## Labelled mates misplaced at MAPQ >= 5 (reported)

Misplaced: another contig or strand, or over 150 bp from the truth.

| run | labelled at MAPQ >= 5 | misplaced | per million | in the region: at MAPQ >= 5 | misplaced | per million | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--t2t` refit | 32,528,153 | 19,504 | 600 | 835,929 | 1,194 | 1,428 | 6,568 s | 42.8 GiB |
| CERTA refit, no `--t2t` | 32,542,559 | 34,632 | 1,064 | 834,860 | 2,304 | 2,760 | 3,597 s | 21.4 GiB |
| minibwa | 32,521,074 | 25,325 | 779 | 833,395 | 1,813 | 2,175 | 3,367 s | 9.7 GiB |

## U's mates the `--t2t` refit counts in the region (reported)

| class | counted by the `--t2t` refit | minibwa: the same locus, MAPQ >= 5 | minibwa: the same locus, MAPQ < 5 | minibwa: elsewhere, MAPQ >= 5 | minibwa: elsewhere, MAPQ < 5 | minibwa: not placed |
|---|---:|---:|---:|---:|---:|---:|
| a repeat on both haplotypes | 772,351 | 736,663 | 17,762 | 1,712 | 16,195 | 19 |
| a repeat on one, not placed on the other | 37,842 | 33,344 | 2,029 | 397 | 2,059 | 13 |
| not placed on either haplotype | 79,237 | 70,085 | 4,177 | 913 | 4,043 | 19 |
| U | 889,430 | 840,092 | 23,968 | 3,022 | 22,297 | 51 |

Their tier on GRCh38 (the `--feature-tags` run of the same build, where it places them at the same locus): S0 485,466, PR 143,528, S1 99,512, MR 74,488, IV 45,705, R 36,469, SR 4,262.

Their MAPQ in the `--t2t` refit: 5-19 33,303, 20-39 41,277, 40-59 556,595, 60-255 258,255; without `--t2t`, below 5: 49,736.
