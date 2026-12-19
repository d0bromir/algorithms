## H (pair), the CERTA 0.5 truth

| run | 99.75 % | 99.29 % | 98.00 % | 95.00 % |
|---|---|---|---|---|
| old | 184.4 (5,543) | 60.7 (1,816) | 21.3 (629) | 10.0 (286) |
| fix | 185.1 (5,563) | 62.3 (1,863) | 22.0 (650) | 10.1 (288) |
| minibwa | 208.0 (6,250) | 79.9 (2,389) | 37.4 (1,104) | 37.4 (1,070) |
| bwa-mem2 | 202.2 (6,078) | 107.9 (3,229) | 107.9 (3,187) | 107.9 (3,089) |

30,127,192 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 0; with a truth 0: at the locus before 0, after 0 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 30,066,219 -> 30,066,247 mates; misplaced 9,000 -> 9,002
MAPQ >= 40, with a truth: 30,046,500 -> 30,047,217 mates; misplaced 4,906 -> 5,016
MAPQ >= 40 status changes (mates with a truth):
  620 becomes confident, same place, at the locus
  115 becomes confident, same place, elsewhere
  13 stops being confident, same place, at the locus
  5 stops being confident, same place, elsewhere

## H (pair), the truth with pair labels

| run | 99.75 % | 99.29 % | 98.00 % | 95.00 % |
|---|---|---|---|---|
| old | 594.3 (18,254) | 154.9 (4,735) | 48.4 (1,462) | 15.5 (452) |
| fix | 594.4 (18,257) | 163.3 (4,992) | 50.4 (1,522) | 16.1 (472) |
| minibwa | 646.8 (19,866) | 198.1 (6,055) | 53.2 (1,606) | 52.7 (1,543) |
| bwa-mem2 | 634.2 (19,480) | 204.9 (6,263) | 155.5 (4,692) | 155.5 (4,548) |

30,792,296 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 0; with a truth 0: at the locus before 0, after 0 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 30,704,073 -> 30,704,195 mates; misplaced 15,821 -> 15,849
MAPQ >= 40, with a truth: 30,653,019 -> 30,660,260 mates; misplaced 8,241 -> 8,689
MAPQ >= 40 status changes (mates with a truth):
  7,138 becomes confident, same place, at the locus
  469 becomes confident, same place, elsewhere
  345 stops being confident, same place, at the locus
  21 stops being confident, same place, elsewhere

Mates with a truth: 30,792,296; labelled by the pair 673,778, of which in segmental duplications 108,761.

**labelled by their own edit certificate** (30,118,518 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (99.75 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 99.912 % | 99.904 % | 0.000 % | 99.73 % | 162 (4,873) | 185 (5,570) | 183 s (4,385 s CPU) | 25.0 GiB |
| fix | 99.912 % | 99.904 % | 0.000 % | 99.74 % | 166 (4,983) | 186 (5,580) | 189 s (4,391 s CPU) | 25.0 GiB |
| minibwa | 99.907 % | 99.898 % | 0.000 % | 99.75 % | 207 (6,220) | 207 (6,220) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 99.907 % | 99.897 % | 0.000 % | 99.77 % | 238 (7,152) | 202 (6,068) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 99.906 % | 99.897 % | 0.000 % | 99.58 % | 140 (4,188) | 323 (9,703) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 99.903 % | 99.893 % | 0.001 % | 99.68 % | 185 (5,543) | 250 (7,507) | 201 s (6,477 s CPU) | 12.7 GiB |

**labelled by the pair** (673,778 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (93.40 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 97.109 % | 97.001 % | 0.001 % | 91.20 % | 5,481 (3,368) | 7,308 (4,598) | 183 s (4,385 s CPU) | 25.0 GiB |
| fix | 97.109 % | 97.001 % | 0.001 % | 92.17 % | 5,968 (3,706) | 7,134 (4,489) | 189 s (4,391 s CPU) | 25.0 GiB |
| minibwa | 96.974 % | 96.863 % | 0.000 % | 93.40 % | 7,081 (4,456) | 7,081 (4,456) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 97.026 % | 96.908 % | 0.000 % | 94.69 % | 8,426 (5,376) | 8,096 (5,095) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 96.812 % | 96.705 % | 0.000 % | 82.70 % | 3,426 (1,909) | 10,279 (6,468) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 96.261 % | 96.144 % | 0.256 % | 89.69 % | 6,022 (3,639) | 8,746 (5,504) | 201 s (6,477 s CPU) | 12.7 GiB |

**labelled by the pair, in segmental duplications** (108,761 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (74.81 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 86.729 % | 86.685 % | 0.003 % | 61.48 % | 41,394 (2,768) | 51,463 (4,187) | 183 s (4,385 s CPU) | 25.0 GiB |
| fix | 86.729 % | 86.685 % | 0.003 % | 66.65 % | 42,725 (3,097) | 51,583 (4,197) | 189 s (4,391 s CPU) | 25.0 GiB |
| minibwa | 86.287 % | 86.239 % | 0.001 % | 74.81 % | 46,590 (3,791) | 46,590 (3,791) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 86.428 % | 86.378 % | 0.000 % | 79.12 % | 52,489 (4,517) | 52,349 (4,260) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 86.104 % | 86.058 % | 0.000 % | 30.98 % | 38,166 (1,286) | 55,796 (4,540) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 85.673 % | 85.624 % | 0.063 % | 63.09 % | 43,127 (2,959) | 52,360 (4,261) | 201 s (6,477 s CPU) | 12.7 GiB |

**all mates with a truth** (30,792,296 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (99.61 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 99.851 % | 99.840 % | 0.000 % | 99.55 % | 269 (8,241) | 335 (10,284) | 183 s (4,385 s CPU) | 25.0 GiB |
| fix | 99.851 % | 99.840 % | 0.000 % | 99.57 % | 283 (8,689) | 329 (10,086) | 189 s (4,391 s CPU) | 25.0 GiB |
| minibwa | 99.843 % | 99.832 % | 0.000 % | 99.61 % | 348 (10,676) | 348 (10,676) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 99.844 % | 99.832 % | 0.000 % | 99.66 % | 408 (12,528) | 385 (11,822) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 99.838 % | 99.827 % | 0.000 % | 99.21 % | 200 (6,097) | 505 (15,480) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 99.823 % | 99.811 % | 0.007 % | 99.46 % | 300 (9,182) | 424 (13,013) | 201 s (6,477 s CPU) | 12.7 GiB |

