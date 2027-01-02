# test B (HG002): with and without the labels in chrX's PARs

Produced by `truth_nopar.py` (bench/truth_nopar.py).

Labelled mates: 32,571,657; with a truth in chrX's PARs: 3,909 (0.012 %).

**All labels** (32,571,657 mates). Misplaced per million among each run's N most confident placed labelled mates, at N = each share of them; MAPQ >= 20: the run's own confident mates.

| run | at the truth | 99.75 % (N = 32,490,228) | 99.29 % (N = 32,340,398) | 98.00 % (N = 31,920,224) | 95.00 % (N = 30,943,074) | MAPQ >= 20: share / misplaced per million | CPU / memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| certa | 99.844 % | 438.7 | 147.4 | 49.8 | 20.9 | 99.795 % / 555.7 | 3,699 s / 21.48 GiB |
| minibwa | 99.836 % | 457.0 | 201.0 | 61.2 | 61.2 | 99.789 % / 580.3 | 3,367 s / 9.66 GiB |
| bwa-mem2 | 99.837 % | 467.4 | 211.5 | 166.9 | 166.9 | 99.834 % / 725.5 | 16,111 s / 31.47 GiB |
| strobealign | 99.832 % | 685.4 | 220.6 | 155.1 | 155.1 | 99.413 % / 327.4 | 3,752 s / 13.49 GiB |
| minimap2 | 99.826 % | 519.7 | 236.7 | 174.0 | 174.0 | 99.743 % / 505.6 | 6,677 s / 12.58 GiB |

**Without the PAR labels** (32,567,748 mates). Misplaced per million among each run's N most confident placed labelled mates, at N = each share of them; MAPQ >= 20: the run's own confident mates.

| run | at the truth | 99.75 % (N = 32,486,329) | 99.29 % (N = 32,336,517) | 98.00 % (N = 31,916,393) | 95.00 % (N = 30,939,361) | MAPQ >= 20: share / misplaced per million | CPU / memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| certa | 99.845 % | 411.0 | 144.7 | 49.3 | 20.8 | 99.807 % / 555.7 | 3,699 s / 21.48 GiB |
| minibwa | 99.836 % | 432.6 | 196.8 | 61.2 | 61.2 | 99.801 % / 580.3 | 3,367 s / 9.66 GiB |
| bwa-mem2 | 99.837 % | 446.0 | 208.8 | 166.9 | 166.9 | 99.846 % / 725.5 | 16,111 s / 31.47 GiB |
| strobealign | 99.832 % | 644.0 | 214.3 | 155.1 | 155.1 | 99.425 % / 327.3 | 3,752 s / 13.49 GiB |
| minimap2 | 99.826 % | 494.7 | 234.5 | 174.0 | 174.0 | 99.755 % / 505.6 | 6,677 s / 12.58 GiB |

**The PAR labels alone.** At the truth, and at the run's own MAPQ >= 20 there (median MAPQ of the placed).

| run | at the truth | MAPQ >= 20 | median MAPQ |
|---|---:|---:|---:|
| certa | 98.95 % | 5.83 % | 16 |
| minibwa | 99.08 % | 0.05 % | 0 |
| bwa-mem2 | 98.98 % | 0.10 % | 0 |
| strobealign | 99.10 % | 0.18 % | 0 |
| minimap2 | 99.00 % | 0.08 % | 0 |

CPU: user + system; memory: peak resident.
