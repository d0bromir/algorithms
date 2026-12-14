## A: reference order (old) against chromosomes first, then a hash (new)

Mates with a GRCh38 truth: 18,818,766

| stratum | mates | old | new | minibwa | bwa-mem2 |
|---|---|---|---|---|---|
| all | 18,818,766 | 97.8460 % | 97.8492 % | 97.8111 % | 97.8281 % |
| segmental duplications | 1,028,193 | 77.8363 % | 78.0465 % | 77.5795 % | 77.6119 % |
| low mappability | 1,893,058 | 79.7547 % | 79.8909 % | 79.4512 % | 79.6259 % |
| tandem repeats | 5,372,530 | 95.6052 % | 95.6224 % | 95.5824 % | 95.5910 % |
| falsely duplicated genes (CMRG) | 620 | 22.7419 % | 58.3871 % | 60.0000 % | 52.4194 % |

new - old: +0.0033 points, 95 % [-0.0006, +0.0073]

| moved | mates | to the truth | away from it |
|---|---|---|---|
| all | 177,151 | 35,267 | 34,668 |
| within the chromosomes | 170,508 | 33,047 | 32,235 |
| chromosome to unplaced contig | 21 | 4 | 2 |
| unplaced contig to chromosome | 3,708 | 1,749 | 793 |
| between unplaced contigs | 2,914 | 467 | 1,638 |

## A: reference order (old) against a hash alone (new)

Mates with a GRCh38 truth: 18,818,766

| stratum | mates | old | new |
|---|---|---|---|
| all | 18,818,766 | 97.8460 % | 97.8283 % |
| segmental duplications | 1,028,193 | 77.8363 % | 77.5959 % |
| low mappability | 1,893,058 | 79.7547 % | 79.6165 % |
| tandem repeats | 5,372,530 | 95.6052 % | 95.5856 % |
| falsely duplicated genes (CMRG) | 620 | 22.7419 % | 58.3871 % |

new - old: -0.0177 points, 95 % [-0.0216, -0.0136]

| moved | mates | to the truth | away from it |
|---|---|---|---|
| all | 177,323 | 34,581 | 37,921 |
| within the chromosomes | 163,619 | 32,342 | 31,619 |
| chromosome to unplaced contig | 8,706 | 926 | 4,191 |
| unplaced contig to chromosome | 1,696 | 833 | 358 |
| between unplaced contigs | 3,302 | 480 | 1,753 |
