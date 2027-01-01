# Confident errors on test B's labelled mates, CERTA and minibwa

Produced by `truth_confident.py context` (bench/truth_confident.py); the plan is PLAN.txt.

Labelled mates: 32,571,657. Confident: MAPQ >= 20. A confident error: confident and not at the locus (the truth's contig and strand, within 150 bp). Within 1 kb / elsewhere: the other run's placement within 1,000 bp of this run's on its contig, or not.

| run | confident mates | confident errors | per million labelled | the other at the locus, elsewhere | the other at the locus, within 1 kb | the other not at the locus, within 1 kb | the other not at the locus, elsewhere | the other unplaced | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA | 32,505,000 | 18,063 | 554.6 | 374 (50) | 30 (13) | 17,345 (15,076) | 314 (5) | 0 (0) | 3,704 s | 21.47 GiB |
| minibwa | 32,502,993 | 18,860 | 579.0 | 81 (34) | 30 (14) | 18,640 (15,076) | 101 (5) | 8 (0) | 3,367 s | 9.66 GiB |

Each cell: the mates, and in brackets those the other run also places with MAPQ >= 20. CERTA's first cell is W, minibwa's is W'.

- W (CERTA's confident errors where minibwa is at the locus, more than 1 kb away): 374. Of them, 50 are also in the lost set's M (minibwa MAPQ >= 20 there too).
- W' (the mirror): 81. Of them, 34 are also in the reverse set's C (CERTA MAPQ >= 20 there too).
- So PR 183's 424 (= M at MAPQ >= 20 plus reverse M) and 115 (= lost C plus reverse C at minibwa's MAPQ >= 20) count these twice: 50 and 34.

Misplaced share at each MAPQ level (labelled mates placed with that MAPQ; misplaced: not at the locus):

| MAPQ | CERTA: mates | misplaced | share | the Phred CERTA's levels stand for | its share | minibwa: mates | misplaced | share |
|---|---:|---:|---:|---|---|---:|---:|---:|
| 20-29 | 23,398 | 5,857 | 25.032 % | 5-6 | 25-32 % | 21,077 | 5,404 | 25.639 % |
| 30-39 | 12,957 | 1,893 | 14.610 % | 7-8 | 16-20 % | 17,174 | 1,769 | 10.300 % |
| 40-49 | 74,760 | 4,290 | 5.738 % | 9-13 | 5-13 % | 113,447 | 4,812 | 4.242 % |
| 50-54 | 245,091 | 3,487 | 1.423 % | 14-19 | 1.3-4 % | 256,343 | 4,080 | 1.592 % |
| 55-59 | 2,650,085 | 2,049 | 0.077 % | 20-39 | 0.013-1 % | 170,457 | 842 | 0.494 % |
| 60-60 | 29,498,709 | 487 | 0.002 % | 40 | 0.01 % | 31,924,495 | 1,953 | 0.006 % |

