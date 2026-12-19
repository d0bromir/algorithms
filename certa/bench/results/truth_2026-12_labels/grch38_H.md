## H, the CERTA 0.5 truth

| run | 99.75 % | 99.29 % | 98.00 % | 95.00 % |
|---|---|---|---|---|
| old | 318.3 (9,565) | 124.8 (3,734) | 71.5 (2,112) | 71.5 (2,047) |
| fix | 308.1 (9,258) | 123.8 (3,702) | 77.1 (2,275) | 77.1 (2,206) |
| minibwa | 208.0 (6,250) | 79.9 (2,389) | 37.4 (1,104) | 37.4 (1,070) |
| bwa-mem2 | 202.2 (6,078) | 107.9 (3,229) | 107.9 (3,187) | 107.9 (3,089) |

30,127,192 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 0; with a truth 0: at the locus before 0, after 0 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 30,043,380 -> 30,047,763 mates; misplaced 8,548 -> 8,568
MAPQ >= 40, with a truth: 29,931,423 -> 29,937,738 mates; misplaced 3,907 -> 3,916
MAPQ >= 40 status changes (mates with a truth):
  6,306 becomes confident, same place, at the locus
  9 becomes confident, same place, elsewhere

## H, the truth with pair labels

| run | 99.75 % | 99.29 % | 98.00 % | 95.00 % |
|---|---|---|---|---|
| old | 822.7 (25,270) | 284.5 (8,698) | 163.4 (4,931) | 111.1 (3,251) |
| fix | 791.5 (24,311) | 268.6 (8,212) | 165.8 (5,003) | 127.2 (3,720) |
| minibwa | 646.8 (19,866) | 198.1 (6,055) | 53.2 (1,606) | 52.7 (1,543) |
| bwa-mem2 | 634.2 (19,480) | 204.9 (6,263) | 155.5 (4,692) | 155.5 (4,548) |

30,792,296 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 0; with a truth 0: at the locus before 0, after 0 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 30,643,532 -> 30,667,344 mates; misplaced 15,108 -> 15,221
MAPQ >= 40, with a truth: 30,483,728 -> 30,516,425 mates; misplaced 7,215 -> 7,274
MAPQ >= 40 status changes (mates with a truth):
  32,638 becomes confident, same place, at the locus
  59 becomes confident, same place, elsewhere

Mates with a truth: 30,792,296; labelled by the pair 673,778, of which in segmental duplications 108,761.

**labelled by their own edit certificate** (30,118,518 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (99.75 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 99.912 % | 99.904 % | 0.000 % | 99.35 % | 130 (3,877) | 318 (9,550) | 72 s (4,162 s CPU) | 21.5 GiB |
| fix | 99.912 % | 99.904 % | 0.000 % | 99.37 % | 130 (3,885) | 308 (9,243) | 72 s (4,171 s CPU) | 21.5 GiB |
| minibwa | 99.907 % | 99.898 % | 0.000 % | 99.75 % | 207 (6,220) | 207 (6,220) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 99.907 % | 99.897 % | 0.000 % | 99.77 % | 238 (7,152) | 202 (6,068) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 99.906 % | 99.897 % | 0.000 % | 99.58 % | 140 (4,188) | 323 (9,703) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 99.903 % | 99.893 % | 0.001 % | 99.68 % | 185 (5,543) | 250 (7,507) | 201 s (6,477 s CPU) | 12.7 GiB |

**labelled by the pair** (673,778 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (93.40 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 97.109 % | 97.001 % | 0.001 % | 83.10 % | 5,962 (3,338) | 14,483 (9,114) | 72 s (4,162 s CPU) | 21.5 GiB |
| fix | 97.109 % | 97.001 % | 0.001 % | 87.01 % | 5,780 (3,389) | 10,923 (6,874) | 72 s (4,171 s CPU) | 21.5 GiB |
| minibwa | 96.974 % | 96.863 % | 0.000 % | 93.40 % | 7,081 (4,456) | 7,081 (4,456) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 97.026 % | 96.908 % | 0.000 % | 94.69 % | 8,426 (5,376) | 8,096 (5,095) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 96.812 % | 96.705 % | 0.000 % | 82.70 % | 3,426 (1,909) | 10,279 (6,468) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 96.261 % | 96.144 % | 0.256 % | 89.69 % | 6,022 (3,639) | 8,746 (5,504) | 201 s (6,477 s CPU) | 12.7 GiB |

**labelled by the pair, in segmental duplications** (108,761 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (74.81 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 86.729 % | 86.685 % | 0.003 % | 57.90 % | 43,291 (2,726) | 60,057 (4,887) | 72 s (4,162 s CPU) | 21.5 GiB |
| fix | 86.729 % | 86.685 % | 0.003 % | 58.81 % | 43,399 (2,776) | 59,434 (4,836) | 72 s (4,171 s CPU) | 21.5 GiB |
| minibwa | 86.287 % | 86.239 % | 0.001 % | 74.81 % | 46,590 (3,791) | 46,590 (3,791) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 86.428 % | 86.378 % | 0.000 % | 79.12 % | 52,489 (4,517) | 52,349 (4,260) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 86.104 % | 86.058 % | 0.000 % | 30.98 % | 38,166 (1,286) | 55,796 (4,540) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 85.673 % | 85.624 % | 0.063 % | 63.09 % | 43,127 (2,959) | 52,360 (4,261) | 201 s (6,477 s CPU) | 12.7 GiB |

**all mates with a truth** (30,792,296 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (99.61 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 99.851 % | 99.840 % | 0.000 % | 99.00 % | 237 (7,215) | 602 (18,481) | 72 s (4,162 s CPU) | 21.5 GiB |
| fix | 99.851 % | 99.840 % | 0.000 % | 99.10 % | 238 (7,274) | 527 (16,156) | 72 s (4,171 s CPU) | 21.5 GiB |
| minibwa | 99.843 % | 99.832 % | 0.000 % | 99.61 % | 348 (10,676) | 348 (10,676) | 172 s (3,741 s CPU) | 10.1 GiB |
| bwa-mem2 | 99.844 % | 99.832 % | 0.000 % | 99.66 % | 408 (12,528) | 385 (11,822) | 356 s (17,300 s CPU) | 32.9 GiB |
| strobealign | 99.838 % | 99.827 % | 0.000 % | 99.21 % | 200 (6,097) | 505 (15,480) | 175 s (4,000 s CPU) | 24.2 GiB |
| minimap2 | 99.823 % | 99.811 % | 0.007 % | 99.46 % | 300 (9,182) | 424 (13,013) | 201 s (6,477 s CPU) | 12.7 GiB |

