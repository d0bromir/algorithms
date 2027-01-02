# test H (HG005, held out): with and without the labels in chrX's PARs

Produced by `truth_nopar.py` (bench/truth_nopar.py).

Labelled mates: 30,792,296; with a truth in chrX's PARs: 25,977 (0.084 %).

**All labels** (30,792,296 mates). Misplaced per million among each run's N most confident placed labelled mates, at N = each share of them; MAPQ >= 20: the run's own confident mates.

| run | at the truth | 99.75 % (N = 30,715,315) | 99.29 % (N = 30,573,671) | 98.00 % (N = 30,176,450) | 95.00 % (N = 29,252,681) | MAPQ >= 20: share / misplaced per million | CPU / memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| certa | 99.851 % | 589.2 | 158.7 | 50.9 | 15.4 | 99.722 % / 529.2 | 4,254 s / 24.78 GiB |
| certa_t2t | 99.851 % | 326.4 | 66.6 | 19.5 | 5.5 | 99.760 % / 349.1 | 7,922 s / 42.81 GiB |
| minibwa | 99.843 % | 646.8 | 198.1 | 53.2 | 52.7 | 99.723 % / 554.8 | 3,741 s / 10.09 GiB |
| bwa-mem2 | 99.844 % | 634.2 | 204.9 | 155.5 | 155.5 | 99.766 % / 695.4 | 17,300 s / 32.94 GiB |
| strobealign | 99.838 % | 871.7 | 242.6 | 152.2 | 152.2 | 99.386 % / 342.5 | 4,000 s / 24.19 GiB |
| minimap2 | 99.823 % | 741.1 | 248.4 | 170.9 | 161.0 | 99.650 % / 488.4 | 6,477 s / 12.67 GiB |

**Without the PAR labels** (30,766,319 mates). Misplaced per million among each run's N most confident placed labelled mates, at N = each share of them; MAPQ >= 20: the run's own confident mates.

| run | at the truth | 99.75 % (N = 30,689,403) | 99.29 % (N = 30,547,878) | 98.00 % (N = 30,150,993) | 95.00 % (N = 29,228,003) | MAPQ >= 20: share / misplaced per million | CPU / memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| certa | 99.851 % | 397.9 | 144.3 | 47.7 | 15.2 | 99.804 % / 528.6 | 4,254 s / 24.78 GiB |
| certa_t2t | 99.851 % | 210.7 | 59.8 | 17.9 | 5.4 | 99.829 % / 347.9 | 7,922 s / 42.81 GiB |
| minibwa | 99.844 % | 405.7 | 167.5 | 52.6 | 52.6 | 99.807 % / 554.3 | 3,741 s / 10.09 GiB |
| bwa-mem2 | 99.844 % | 413.0 | 171.4 | 155.2 | 155.2 | 99.851 % / 694.7 | 17,300 s / 32.94 GiB |
| strobealign | 99.838 % | 633.7 | 199.2 | 152.1 | 152.1 | 99.470 % / 342.2 | 4,000 s / 24.19 GiB |
| minimap2 | 99.824 % | 519.1 | 244.0 | 167.6 | 160.9 | 99.734 % / 488.0 | 6,477 s / 12.67 GiB |

**The PAR labels alone.** At the truth, and at the run's own MAPQ >= 20 there (median MAPQ of the placed).

| run | at the truth | MAPQ >= 20 | median MAPQ |
|---|---:|---:|---:|
| certa | 99.37 % | 2.43 % | 16 |
| certa_t2t | 99.37 % | 17.29 % | 16 |
| minibwa | 99.37 % | 0.07 % | 0 |
| bwa-mem2 | 99.37 % | 0.08 % | 0 |
| strobealign | 99.39 % | 0.24 % | 0 |
| minimap2 | 99.30 % | 0.12 % | 0 |

CPU: user + system; memory: peak resident.
