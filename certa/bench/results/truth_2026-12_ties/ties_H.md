## H: reference order (old) against chromosomes first, then a hash (new)

Mates with a GRCh38 truth: 30,127,192

| stratum | mates | old | new | minibwa | bwa-mem2 |
|---|---|---|---|---|---|
| all | 30,127,192 | 99.9060 % | 99.9109 % | 99.9059 % | 99.9057 % |
| segmental duplications | 815,143 | 97.3748 % | 97.5409 % | 97.4138 % | 97.4071 % |
| low mappability | 1,135,643 | 97.8686 % | 98.0216 % | 97.8786 % | 97.8769 % |
| tandem repeats | 7,626,213 | 99.8756 % | 99.8846 % | 99.8746 % | 99.8747 % |
| falsely duplicated genes (CMRG) | 1,252 | 22.5240 % | 62.1406 % | 55.5112 % | 56.7891 % |

new - old: +0.0049 points, 95 % [+0.0040, +0.0057]

| moved | mates | to the truth | away from it |
|---|---|---|---|
| all | 9,788 | 5,085 | 3,612 |
| within the chromosomes | 8,440 | 4,441 | 3,265 |
| chromosome to unplaced contig | 4 | 1 | 0 |
| unplaced contig to chromosome | 902 | 579 | 32 |
| between unplaced contigs | 442 | 64 | 315 |

## H: reference order (old) against a hash alone (new)

Mates with a GRCh38 truth: 30,127,192

| stratum | mates | old | new |
|---|---|---|---|
| all | 30,127,192 | 99.9060 % | 99.9063 % |
| segmental duplications | 815,143 | 97.3748 % | 97.4212 % |
| low mappability | 1,135,643 | 97.8686 % | 97.8922 % |
| tandem repeats | 7,626,213 | 99.8756 % | 99.8751 % |
| falsely duplicated genes (CMRG) | 1,252 | 22.5240 % | 62.1406 % |

new - old: +0.0002 points, 95 % [-0.0006, +0.0011]

| moved | mates | to the truth | away from it |
|---|---|---|---|
| all | 10,736 | 4,821 | 4,750 |
| within the chromosomes | 8,328 | 4,383 | 3,255 |
| chromosome to unplaced contig | 1,478 | 55 | 1,163 |
| unplaced contig to chromosome | 485 | 320 | 17 |
| between unplaced contigs | 445 | 63 | 315 |
