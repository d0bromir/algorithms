# Post hoc: the R1 estimate's extra misplaced mates (test H, without the PAR labels)

Produced by `posthoc.py` (this folder), after PLAN.txt's rule was read.

**Misplaced mates in each run's N**, by where BWA-MEM2 places them on T2T-CHM13.

| N | run | no lift | lifts into R1's regions | lifts into R2's other regions | lifts outside both | unmapped | CPU | memory |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 99.75 % | default build | 1,727 | 9,574 | 52 | 860 | 0 | 4,254 s | 24.78 GiB |
| 99.75 % | `--t2t` | 537 | 5,217 | 16 | 696 | 0 | 7,922 s | 42.81 GiB |
| 99.75 % | R1, estimate | 550 | 5,473 | 36 | 814 | 0 | not measured | about 28.1 GiB |
| 99.29 % | default build | 658 | 3,220 | 9 | 520 | 0 | 4,254 s | 24.78 GiB |
| 99.29 % | `--t2t` | 100 | 1,253 | 2 | 474 | 0 | 7,922 s | 42.81 GiB |
| 99.29 % | R1, estimate | 122 | 1,505 | 8 | 385 | 0 | not measured | about 28.1 GiB |
| 98.00 % | default build | 262 | 1,034 | 5 | 138 | 0 | 4,254 s | 24.78 GiB |
| 98.00 % | `--t2t` | 61 | 378 | 1 | 99 | 0 | 7,922 s | 42.81 GiB |
| 98.00 % | R1, estimate | 73 | 598 | 3 | 79 | 0 | not measured | about 28.1 GiB |
| 95.00 % | default build | 115 | 305 | 1 | 23 | 0 | 4,254 s | 24.78 GiB |
| 95.00 % | `--t2t` | 0 | 142 | 0 | 18 | 0 | 7,922 s | 42.81 GiB |
| 95.00 % | R1, estimate | 18 | 199 | 1 | 21 | 0 | not measured | about 28.1 GiB |

**The extra mates**: misplaced, in the R1 estimate's N, outside R1, and outside --t2t's N.

| N | extra | BWA-MEM2 lifts to the truth | its T2T MAPQ >= 20 | CERTA's placement in R1's regions | median MAPQ: default / --t2t | CPU: default / --t2t | memory: default / --t2t |
|---|---:|---:|---:|---:|---:|---:|---:|
| 99.75 % | 176 | 89 % | 94 % | 16 % | 50 / 16 | 4,254 s / 7,922 s | 24.78 GiB / 42.81 GiB |
| 99.29 % | 99 | 81 % | 94 % | 7 % | 55 / 27 | 4,254 s / 7,922 s | 24.78 GiB / 42.81 GiB |
| 98.00 % | 27 | 74 % | 85 % | 11 % | 57 / 38 | 4,254 s / 7,922 s | 24.78 GiB / 42.81 GiB |
| 95.00 % | 6 | 50 % | 83 % | 0 % | 58 / 44 | 4,254 s / 7,922 s | 24.78 GiB / 42.81 GiB |

Weights: a mate at a run's boundary MAPQ counts pro rata in the first table; the second counts each mate with any weight in the estimate's N once. CPU: user + system; memory: peak resident. The estimate's memory is --t2t's peak with the T2T index masked to R1, and its CPU is not measured.
