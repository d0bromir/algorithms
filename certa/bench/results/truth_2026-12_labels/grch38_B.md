## B, the CERTA 0.5 truth

| run | 99.75 % | 99.44 % | 95.58 % |
|---|---|---|---|
| old | 170.9 (5,443) | 134.8 (4,281) | 81.0 (2,471) |
| fix | 168.9 (5,378) | 134.0 (4,256) | 86.3 (2,633) |
| minibwa | 131.7 (4,195) | 88.7 (2,818) | 45.8 (1,397) |
| bwa-mem2 | 137.6 (4,384) | 114.3 (3,630) | 114.3 (3,489) |

31,931,012 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 0; with a truth 0: at the locus before 0, after 0 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 31,872,727 -> 31,876,995 mates; misplaced 9,036 -> 9,070
MAPQ >= 40, with a truth: 31,764,786 -> 31,771,085 mates; misplaced 4,406 -> 4,432
MAPQ >= 40 status changes (mates with a truth):
  6,273 becomes confident, same place, at the locus
  26 becomes confident, same place, elsewhere

## B, the truth with pair labels

| run | 99.75 % | 99.44 % | 95.58 % |
|---|---|---|---|
| old | 713.0 (23,165) | 312.5 (10,123) | 123.3 (3,839) |
| fix | 633.5 (20,581) | 295.9 (9,585) | 141.1 (4,392) |
| minibwa | 457.0 (14,848) | 250.9 (8,128) | 61.2 (1,905) |
| bwa-mem2 | 467.4 (15,185) | 302.9 (9,812) | 166.9 (5,196) |

32,571,657 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 0; with a truth 0: at the locus before 0, after 0 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 32,447,462 -> 32,466,790 mates; misplaced 16,843 -> 16,961
MAPQ >= 40, with a truth: 32,290,307 -> 32,317,924 mates; misplaced 8,206 -> 8,286
MAPQ >= 40 status changes (mates with a truth):
  27,537 becomes confident, same place, at the locus
  80 becomes confident, same place, elsewhere

Mates with a truth: 32,571,657; labelled by the pair 648,915, of which in segmental duplications 133,331.

**labelled by their own edit certificate** (31,922,742 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (99.84 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 99.916 % | 99.909 % | 0.000 % | 99.48 % | 136 (4,334) | 308 (9,818) | 64 s (3,670 s CPU) | 21.5 GiB |
| fix | 99.916 % | 99.909 % | 0.000 % | 99.50 % | 137 (4,360) | 300 (9,559) | 64 s (3,696 s CPU) | 21.5 GiB |
| minibwa | 99.911 % | 99.903 % | 0.000 % | 99.84 % | 198 (6,302) | 198 (6,302) | 69 s (3,367 s CPU) | 9.7 GiB |
| bwa-mem2 | 99.910 % | 99.901 % | 0.000 % | 99.86 % | 227 (7,249) | 193 (6,146) | 353 s (16,111 s CPU) | 31.5 GiB |
| strobealign | 99.910 % | 99.902 % | 0.000 % | 99.69 % | 133 (4,239) | 282 (8,981) | 78 s (3,752 s CPU) | 13.5 GiB |
| minimap2 | 99.909 % | 99.901 % | 0.001 % | 99.81 % | 185 (5,889) | 215 (6,844) | 131 s (6,677 s CPU) | 12.6 GiB |

**labelled by the pair** (648,915 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (91.28 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 96.301 % | 96.191 % | 0.001 % | 82.08 % | 7,270 (3,872) | 15,005 (8,888) | 64 s (3,670 s CPU) | 21.5 GiB |
| fix | 96.301 % | 96.191 % | 0.001 % | 85.37 % | 7,087 (3,926) | 12,282 (7,275) | 64 s (3,696 s CPU) | 21.5 GiB |
| minibwa | 96.173 % | 96.061 % | 0.000 % | 91.28 % | 9,091 (5,385) | 9,091 (5,385) | 69 s (3,367 s CPU) | 9.7 GiB |
| bwa-mem2 | 96.236 % | 96.118 % | 0.000 % | 93.05 % | 10,880 (6,570) | 10,497 (6,218) | 353 s (16,111 s CPU) | 31.5 GiB |
| strobealign | 96.027 % | 95.917 % | 0.000 % | 77.18 % | 4,151 (2,079) | 12,630 (7,481) | 78 s (3,752 s CPU) | 13.5 GiB |
| minimap2 | 95.753 % | 95.632 % | 0.262 % | 87.96 % | 7,660 (4,372) | 9,820 (5,817) | 131 s (6,677 s CPU) | 12.6 GiB |

**labelled by the pair, in segmental duplications** (133,331 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (74.20 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 86.559 % | 86.507 % | 0.001 % | 59.49 % | 39,200 (3,109) | 54,947 (5,436) | 64 s (3,670 s CPU) | 21.5 GiB |
| fix | 86.559 % | 86.507 % | 0.001 % | 60.12 % | 39,356 (3,155) | 54,513 (5,393) | 64 s (3,696 s CPU) | 21.5 GiB |
| minibwa | 86.231 % | 86.179 % | 0.000 % | 74.20 % | 45,447 (4,496) | 45,447 (4,496) | 69 s (3,367 s CPU) | 9.7 GiB |
| bwa-mem2 | 86.415 % | 86.356 % | 0.000 % | 78.87 % | 51,931 (5,461) | 51,962 (5,141) | 353 s (16,111 s CPU) | 31.5 GiB |
| strobealign | 86.234 % | 86.181 % | 0.000 % | 27.87 % | 39,023 (1,450) | 54,040 (5,346) | 78 s (3,752 s CPU) | 13.5 GiB |
| minimap2 | 86.135 % | 86.078 % | 0.049 % | 63.48 % | 42,415 (3,590) | 49,480 (4,895) | 131 s (6,677 s CPU) | 12.6 GiB |

**all mates with a truth** (32,571,657 mates). Misplaced: placed, not within 150 bp of the truth; N = minibwa's confident mates (99.67 %).

| run | at the locus | within 20 bp | unplaced | MAPQ ≥ 40 | misplaced at MAPQ ≥ 40, per million (count) | misplaced among the N most confident, per million (count) | time | memory |
|---|---|---|---|---|---|---|---|---|
| old | 99.844 % | 99.835 % | 0.000 % | 99.14 % | 254 (8,206) | 577 (18,740) | 64 s (3,670 s CPU) | 21.5 GiB |
| fix | 99.844 % | 99.835 % | 0.000 % | 99.22 % | 256 (8,286) | 509 (16,516) | 64 s (3,696 s CPU) | 21.5 GiB |
| minibwa | 99.836 % | 99.826 % | 0.000 % | 99.67 % | 360 (11,687) | 360 (11,687) | 69 s (3,367 s CPU) | 9.7 GiB |
| bwa-mem2 | 99.837 % | 99.826 % | 0.000 % | 99.73 % | 425 (13,819) | 402 (13,053) | 353 s (16,111 s CPU) | 31.5 GiB |
| strobealign | 99.832 % | 99.823 % | 0.000 % | 99.25 % | 195 (6,318) | 493 (16,018) | 78 s (3,752 s CPU) | 13.5 GiB |
| minimap2 | 99.826 % | 99.816 % | 0.006 % | 99.58 % | 316 (10,261) | 392 (12,737) | 131 s (6,677 s CPU) | 12.6 GiB |

