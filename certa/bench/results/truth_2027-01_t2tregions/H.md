# test H (HG005, held out): a T2T-CHM13 index of GRCh38's hard regions alone, estimated

Produced by `truth_t2t_regions.py` (bench/truth_t2t_regions.py); the plan is PLAN.txt beside this file.

- *Placements:* the same in both runs.
- *T2T-CHM13:* 3,117,292,070 bases in 25 contigs; the chain's blocks cover 2,904,939,099 (2,904,939,099 summed over blocks), so 212,352,971 (6.81 %) do not lift.
- *R1:* 264,353,978 more bases lift into its regions; 15.29 % of T2T-CHM13 in all.
- *R2:* 580,126,028 more bases lift into its regions; 25.42 % of T2T-CHM13 in all.
- *Memory:* the full T2T index holds 21.32 GiB (3,117,305,382 reference bytes, 3,117,291,545 entries of 6 bytes, a directory of 268,435,457). Masked to each set, it would hold R0 5.09 GiB, R1 6.57 GiB, R2 8.33 GiB.
- *BWA-MEM2's T2T placements of the labelled mates:* no lift 109,239, lifts into R1's regions 1,708,522, lifts into R2's other regions 9,150,438, lifts outside both 19,820,695, unmapped 3,402.

**Without the PAR labels** (30,766,319 mates). Misplaced per million among each run's N most confident placed labelled mates; in brackets, the share of --t2t's gain (default minus --t2t) that the estimate keeps.

| run | T2T-CHM13 indexed | 99.75 % | 99.29 % | 98.00 % | 95.00 % | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| default build | none | 397.9 | 144.3 | 47.7 | 15.2 | 4,254 s | 24.78 GiB |
| `--t2t` | 100 % | 210.7 | 59.8 | 17.9 | 5.4 | 7,922 s | 42.81 GiB |
| R0, estimate | 6.8 % | 384.2 (7 %) | 130.9 (16 %) | 42.8 (17 %) | 12.5 (28 %) | not measured | about 26.6 GiB |
| R1, estimate | 15.3 % | 223.9 (93 %) | 66.1 (93 %) | 25.0 (76 %) | 8.2 (72 %) | not measured | about 28.1 GiB |
| R2, estimate | 25.4 % | 219.1 (96 %) | 60.2 (100 %) | 22.0 (86 %) | 6.8 (86 %) | not measured | about 29.8 GiB |

*Where the gain lies (without the PAR labels):* misplaced mates in each run's N, by where BWA-MEM2 places them on T2T-CHM13.

| N | run | no lift | lifts into R1's regions | lifts into R2's other regions | lifts outside both | unmapped | CPU | memory |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 99.75 % | default build | 1,727 | 9,574 | 52 | 860 | 0 | 4,254 s | 24.78 GiB |
| 99.75 % | `--t2t` | 537 | 5,217 | 16 | 696 | 0 | 7,922 s | 42.81 GiB |
| 99.29 % | default build | 658 | 3,220 | 9 | 520 | 0 | 4,254 s | 24.78 GiB |
| 99.29 % | `--t2t` | 100 | 1,253 | 2 | 474 | 0 | 7,922 s | 42.81 GiB |
| 98.00 % | default build | 262 | 1,034 | 5 | 138 | 0 | 4,254 s | 24.78 GiB |
| 98.00 % | `--t2t` | 61 | 378 | 1 | 99 | 0 | 7,922 s | 42.81 GiB |
| 95.00 % | default build | 115 | 305 | 1 | 23 | 0 | 4,254 s | 24.78 GiB |
| 95.00 % | `--t2t` | 0 | 142 | 0 | 18 | 0 | 7,922 s | 42.81 GiB |

**All labels** (30,792,296 mates). Misplaced per million among each run's N most confident placed labelled mates; in brackets, the share of --t2t's gain (default minus --t2t) that the estimate keeps.

| run | T2T-CHM13 indexed | 99.75 % | 99.29 % | 98.00 % | 95.00 % | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| default build | none | 589.2 | 158.7 | 50.9 | 15.4 | 4,254 s | 24.78 GiB |
| `--t2t` | 100 % | 326.4 | 66.6 | 19.5 | 5.5 | 7,922 s | 42.81 GiB |
| R0, estimate | 6.8 % | 569.9 (7 %) | 143.8 (16 %) | 45.6 (17 %) | 12.7 (28 %) | not measured | about 26.6 GiB |
| R1, estimate | 15.3 % | 358.1 (88 %) | 75.4 (90 %) | 25.8 (80 %) | 8.3 (72 %) | not measured | about 28.1 GiB |
| R2, estimate | 25.4 % | 346.5 (92 %) | 69.3 (97 %) | 23.0 (89 %) | 7.0 (85 %) | not measured | about 29.8 GiB |

*Where the gain lies (all labels):* misplaced mates in each run's N, by where BWA-MEM2 places them on T2T-CHM13.

| N | run | no lift | lifts into R1's regions | lifts into R2's other regions | lifts outside both | unmapped | CPU | memory |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 99.75 % | default build | 2,283 | 14,799 | 58 | 957 | 0 | 4,254 s | 24.78 GiB |
| 99.75 % | `--t2t` | 980 | 8,252 | 27 | 767 | 0 | 7,922 s | 42.81 GiB |
| 99.29 % | default build | 718 | 3,563 | 10 | 563 | 0 | 4,254 s | 24.78 GiB |
| 99.29 % | `--t2t` | 107 | 1,402 | 3 | 524 | 0 | 7,922 s | 42.81 GiB |
| 98.00 % | default build | 274 | 1,106 | 5 | 151 | 0 | 4,254 s | 24.78 GiB |
| 98.00 % | `--t2t` | 63 | 411 | 1 | 114 | 0 | 7,922 s | 42.81 GiB |
| 95.00 % | default build | 116 | 311 | 1 | 24 | 0 | 4,254 s | 24.78 GiB |
| 95.00 % | `--t2t` | 0 | 144 | 0 | 18 | 0 | 7,922 s | 42.81 GiB |

CPU: user + system; memory: peak resident. The estimates are not runs: their memory is --t2t's peak with the T2T index masked to the set (its size from the index's layout), and their CPU is not measured.
