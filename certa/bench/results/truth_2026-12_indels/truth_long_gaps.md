# --long-gaps against the truth sets

Tests A (simulated HG002), B (real HG002) and H (real HG005, held out), mapped on galaxy's cores 0-63 by
this branch's build with `--intervals --iv-pair all --iv-rescue local` (default MAPQ) and `--long-gaps 0`
(old, without) or `1` (new, long-gaps), placed by `truth_t2t.py place`; the share at the locus (150 bp) by
`truth_ties.py`, the misplaced mates among each run's N most confident and the mates that changed by
`truth_rescue.py` (2026-12-17). minibwa's and BWA-MEM2's runs are those of the earlier tables.

## A

Mates with a GRCh38 truth: 18,818,766

| stratum | mates | old | new | minibwa | bwa-mem2 |
|---|---|---|---|---|---|
| all | 18,818,766 | 97.8492 % | 97.8492 % | 97.8111 % | 97.8281 % |
| segmental duplications | 1,028,193 | 78.0465 % | 78.0465 % | 77.5795 % | 77.6119 % |
| low mappability | 1,893,058 | 79.8909 % | 79.8909 % | 79.4512 % | 79.6259 % |
| tandem repeats | 5,372,530 | 95.6224 % | 95.6224 % | 95.5824 % | 95.5910 % |
| falsely duplicated genes (CMRG) | 620 | 58.3871 % | 58.3871 % | 60.0000 % | 52.4194 % |

| run | 94.13 % | 83.10 % |
|---|---|---|
| without | 1,260.6 (22,331) | 753.1 (11,777) |
| long-gaps | 1,260.6 (22,331) | 753.1 (11,777) |
| minibwa | 429.1 (7,601) | 261.7 (4,092) |
| bwa-mem2 | 766.6 (13,579) | 766.6 (11,988) |

18,818,766 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 4,781; with a truth 1,371: at the locus before 1,331, after 1,331 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 18,081,743 -> 18,081,743 mates; misplaced 57,205 -> 57,205
MAPQ >= 40, with a truth: 17,825,213 -> 17,825,213 mates; misplaced 23,850 -> 23,850
MAPQ >= 40 status changes (mates with a truth):

## B

Mates with a GRCh38 truth: 31,931,012

| stratum | mates | old | new | minibwa | bwa-mem2 |
|---|---|---|---|---|---|
| all | 31,931,012 | 99.9151 % | 99.9151 % | 99.9093 % | 99.9085 % |
| segmental duplications | 857,838 | 97.5768 % | 97.5768 % | 97.4411 % | 97.4097 % |
| low mappability | 1,169,028 | 98.1024 % | 98.1024 % | 97.9470 % | 97.9292 % |
| tandem repeats | 8,287,406 | 99.8916 % | 99.8916 % | 99.8805 % | 99.8792 % |
| falsely duplicated genes (CMRG) | 1,115 | 58.4753 % | 58.4753 % | 61.7040 % | 61.2556 % |

| run | 99.75 % | 99.44 % | 95.58 % |
|---|---|---|---|
| without | 170.9 (5,443) | 134.8 (4,281) | 81.0 (2,471) |
| long-gaps | 170.9 (5,443) | 134.8 (4,281) | 81.0 (2,471) |
| minibwa | 131.7 (4,195) | 88.7 (2,818) | 45.8 (1,397) |
| bwa-mem2 | 137.6 (4,384) | 114.3 (3,630) | 114.3 (3,489) |

31,931,012 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 6,863; with a truth 666: at the locus before 661, after 661 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 31,872,727 -> 31,872,727 mates; misplaced 9,036 -> 9,036
MAPQ >= 40, with a truth: 31,764,786 -> 31,764,786 mates; misplaced 4,406 -> 4,406
MAPQ >= 40 status changes (mates with a truth):

## H

Mates with a GRCh38 truth: 30,127,192

| stratum | mates | old | new | minibwa | bwa-mem2 |
|---|---|---|---|---|---|
| all | 30,127,192 | 99.9109 % | 99.9109 % | 99.9059 % | 99.9057 % |
| segmental duplications | 815,143 | 97.5409 % | 97.5409 % | 97.4138 % | 97.4071 % |
| low mappability | 1,135,643 | 98.0216 % | 98.0216 % | 97.8786 % | 97.8769 % |
| tandem repeats | 7,626,213 | 99.8846 % | 99.8846 % | 99.8746 % | 99.8747 % |
| falsely duplicated genes (CMRG) | 1,252 | 62.1406 % | 62.1406 % | 55.5112 % | 56.7891 % |

| run | 99.75 % | 99.29 % | 98.00 % | 95.00 % |
|---|---|---|---|---|
| without | 318.3 (9,565) | 124.8 (3,734) | 71.5 (2,112) | 71.5 (2,047) |
| long-gaps | 318.3 (9,565) | 124.8 (3,734) | 71.5 (2,112) | 71.5 (2,047) |
| minibwa | 208.0 (6,250) | 79.9 (2,389) | 37.4 (1,104) | 37.4 (1,070) |
| bwa-mem2 | 202.2 (6,078) | 107.9 (3,229) | 107.9 (3,187) | 107.9 (3,089) |

30,127,192 mates with a truth; misplaced per million among each run's N most confident (count).

mates placed differently: 7,561; with a truth 735: at the locus before 724, after 724 (wrong to right 0, right to wrong 0); unplaced before 0, after 0
MAPQ >= 20, with a truth: 30,043,380 -> 30,043,380 mates; misplaced 8,548 -> 8,548
MAPQ >= 40, with a truth: 29,931,423 -> 29,931,423 mates; misplaced 3,907 -> 3,907
MAPQ >= 40 status changes (mates with a truth):

## Time and memory of these runs

One run each on galaxy's cores 0-63 while another project's jobs used the other 64, with the SAM piped
to the placer (whose pace fills CERTA's write queue, hence the memory). The cost of `--long-gaps` is
measured back to back with the SAM to /dev/null on a2 (VALIDATION_RESULTS.md, "Long indels").

| test | run | wall | CPU | memory |
|---|---|---|---|---|
| A | without | 120 s | 2,206 s | 25.19 GiB |
| A | long-gaps | 122 s | 2,266 s | 25.20 GiB |
| B | without | 183 s | 3,463 s | 25.06 GiB |
| B | long-gaps | 173 s | 3,531 s | 25.05 GiB |
| H | without | 206 s | 3,985 s | 25.10 GiB |
| H | long-gaps | 233 s | 4,152 s | 25.22 GiB |
