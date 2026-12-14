## B: reference order (old) against chromosomes first, then a hash (new)

Mates with a GRCh38 truth: 31,931,012

| stratum | mates | old | new | minibwa | bwa-mem2 |
|---|---|---|---|---|---|
| all | 31,931,012 | 99.9126 % | 99.9151 % | 99.9093 % | 99.9085 % |
| segmental duplications | 857,838 | 97.5015 % | 97.5768 % | 97.4411 % | 97.4097 % |
| low mappability | 1,169,028 | 98.0119 % | 98.1024 % | 97.9470 % | 97.9292 % |
| tandem repeats | 8,287,406 | 99.8847 % | 99.8916 % | 99.8805 % | 99.8792 % |
| falsely duplicated genes (CMRG) | 1,115 | 24.2152 % | 58.4753 % | 61.7040 % | 61.2556 % |

new - old: +0.0025 points, 95 % [+0.0017, +0.0033]

| moved | mates | to the truth | away from it |
|---|---|---|---|
| all | 9,881 | 4,810 | 4,008 |
| within the chromosomes | 8,475 | 4,108 | 3,697 |
| chromosome to unplaced contig | 9 | 1 | 1 |
| unplaced contig to chromosome | 854 | 651 | 6 |
| between unplaced contigs | 543 | 50 | 304 |

## B: reference order (old) against a hash alone (new)

Mates with a GRCh38 truth: 31,931,012

| stratum | mates | old | new |
|---|---|---|---|
| all | 31,931,012 | 99.9126 % | 99.9094 % |
| segmental duplications | 857,838 | 97.5015 % | 97.4330 % |
| low mappability | 1,169,028 | 98.0119 % | 97.9442 % |
| tandem repeats | 8,287,406 | 99.8847 % | 99.8798 % |
| falsely duplicated genes (CMRG) | 1,115 | 24.2152 % | 58.4753 % |

new - old: -0.0032 points, 95 % [-0.0040, -0.0024]

| moved | mates | to the truth | away from it |
|---|---|---|---|
| all | 11,137 | 4,474 | 5,487 |
| within the chromosomes | 8,331 | 4,078 | 3,620 |
| chromosome to unplaced contig | 1,824 | 32 | 1,562 |
| unplaced contig to chromosome | 426 | 313 | 1 |
| between unplaced contigs | 556 | 51 | 304 |
