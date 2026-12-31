# HG002's records whose nearby alignment scores above their own (`--near-copies cap`, without `--t2t`)

Records with XK > AS in S_near: 160; `--long-gaps` realigned (OC): 19; others: 141.

## Checks

For a record `--long-gaps` realigned, near_copy left out the diagonals of its certified alignment (OP/OC), so those are the record's own diagonals here.

- own CIGAR's score = AS: 160 of 160
- NM = NM tag: 160 of 160
- off >= XK: 160 of 160
- off = XK: 156 of 160
- own diagonals' best >= own CIGAR's score (OP/OC's for OC): 160 of 160

## By tier (records without OC)

| tier | records | own diagonals hold better | best is off them | off − own: 1–4 / 5 / 6–9 / 10+ | minibwa at own / copy / other | BWA-MEM2 at own / copy / other | copy d bp away, ≥ 90 % same |
|---|---:|---:|---:|---|---|---|---:|
| IV | 63 | 0 | 63 | 17 / 22 / 3 / 21 | 8 / 9 / 46 | 8 / 15 / 40 | 55 |
| MR | 47 | 0 | 47 | 8 / 16 / 4 / 19 | 3 / 7 / 37 | 2 / 8 / 37 | 36 |
| S1 | 31 | 0 | 31 | 23 / 3 / 4 / 1 | 3 / 21 / 7 | 4 / 23 / 4 | 11 |
| all | 141 | 0 | 141 | 48 / 41 / 11 / 41 | 14 / 37 / 90 | 14 / 46 / 81 | 102 |

## Tier S1: edits on CERTA's diagonals and on the copy's

Unit-cost edits of the whole read (THEORY.md section 3), on the record's own diagonals and on the copy's (within 7 of its start diagonal, off the record's).

| read | AS | XK | XE | edits own | edits copy | copy d | ≥ 90 % same | minibwa | BWA-MEM2 |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| A00744:46:HV3C3DSXX:2:2177:9353:19883/2 | 126 | 128 | 5 | 5 | 7 | -56 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:1453:3613:18803/1 | 126 | 128 | 4 | 4 | 5 | -61 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:1313:13458:34194/1 | 123 | 124 | 5 | 5 | 11 | 79 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:1340:29803:27774/1 | 123 | 137 | 5 | 5 | 6 | 79 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:1220:24288:28620/1 | 126 | 128 | 5 | 5 | 11 | 51 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:2506:16224:27837/1 | 131 | 132 | 4 | 4 | 5 | 424 | no | absent | absent |
| A00744:46:HV3C3DSXX:2:2228:22055:8594/2 | 131 | 132 | 4 | 4 | 5 | -257 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:2267:18575:7138/2 | 124 | 126 | 5 | 5 | 5 | -145 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:2118:20528:28181/2 | 133 | 138 | 3 | 3 | 4 | -133 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:1546:31783:18897/2 | 126 | 130 | 5 | 5 | 6 | 46 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:1129:19280:27461/2 | 131 | 132 | 5 | 5 | 6 | 87 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:1158:6949:13964/2 | 121 | 124 | 5 | 5 | 6 | -22 | no | own | copy |
| A00744:46:HV3C3DSXX:2:2521:26024:32941/2 | 136 | 142 | 3 | 3 | 4 | -788 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:1215:9100:21042/2 | 131 | 132 | 4 | 4 | 5 | -154 | yes | nearby -77 | nearby -77 |
| A00744:46:HV3C3DSXX:2:1443:4797:19038/2 | 136 | 138 | 3 | 3 | 4 | 154 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:1512:10113:31657/1 | 132 | 136 | 3 | 3 | 4 | 96 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:2166:6433:18051/2 | 128 | 131 | 5 | 5 | 6 | 50 | no | nearby +25 | copy |
| A00744:46:HV3C3DSXX:2:2166:7527:17127/2 | 128 | 131 | 5 | 5 | 6 | 50 | no | nearby +25 | copy |
| A00744:46:HV3C3DSXX:2:2272:19831:29794/2 | 129 | 131 | 4 | 4 | 7 | 26 | yes | copy | own |
| A00744:46:HV3C3DSXX:2:2310:17571:35149/2 | 136 | 139 | 3 | 3 | 5 | 84 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:2137:8196:4914/2 | 126 | 129 | 4 | 4 | 5 | -99 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:1515:4047:6496/2 | 129 | 130 | 5 | 5 | 6 | -186 | yes | own | nearby -93 |
| A00744:46:HV3C3DSXX:2:2134:16758:24972/2 | 136 | 141 | 3 | 3 | 4 | -194 | no | copy | own |
| A00744:46:HV3C3DSXX:2:1208:22571:13526/1 | 123 | 128 | 4 | 4 | 5 | 30 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:1247:31114:33614/1 | 129 | 130 | 4 | 4 | 6 | 810 | no | nearby +222 | nearby +222 |
| A00744:46:HV3C3DSXX:2:1605:7301:10097/1 | 131 | 138 | 4 | 4 | 5 | -275 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:1105:20211:4586/1 | 127 | 133 | 5 | 5 | 6 | 52 | yes | copy | copy |
| A00744:46:HV3C3DSXX:2:1627:18801:5650/1 | 134 | 137 | 3 | 3 | 4 | 147 | no | own | own |
| A00744:46:HV3C3DSXX:2:1206:27887:13996/1 | 136 | 139 | 3 | 3 | 3 | 53 | no | copy | copy |
| A00744:46:HV3C3DSXX:2:2426:13440:34381/1 | 126 | 127 | 4 | 4 | 5 | -43 | no | nearby +43 | copy |
| A00744:46:HV3C3DSXX:2:1626:15293:27320/1 | 136 | 137 | 3 | 3 | 4 | -148 | no | nearby +148 | own |

S1 records whose copy has fewer edits than their own diagonals: 0.

## The other aligners' alignment of the same mate, scored with CERTA's scores

Not in the plan (added after its first table): where minibwa and BWA-MEM2 are neither on the record's diagonals nor on the copy's, their own alignment scored as CERTA scores, against the best off the record's diagonals (the copy) and the record's own.

*absent*: no record of the mate in that run's CRAM, which holds only the records in the targets, so the run placed it outside them.

| tier | aligner | own | copy | as good as the copy | between | not above CERTA's | unscored | unmapped | absent |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| IV | minibwa | 8 | 9 | 13 | 4 | 9 | 0 | 0 | 20 |
| IV | BWA-MEM2 | 8 | 15 | 19 | 2 | 4 | 0 | 0 | 15 |
| MR | minibwa | 3 | 7 | 30 | 1 | 4 | 0 | 0 | 2 |
| MR | BWA-MEM2 | 2 | 8 | 31 | 0 | 4 | 0 | 0 | 2 |
| S1 | minibwa | 3 | 21 | 2 | 1 | 3 | 0 | 0 | 1 |
| S1 | BWA-MEM2 | 4 | 23 | 2 | 1 | 0 | 0 | 0 | 1 |
| all | minibwa | 14 | 37 | 45 | 6 | 16 | 0 | 0 | 23 |
| all | BWA-MEM2 | 14 | 46 | 52 | 3 | 8 | 0 | 0 | 18 |

Records with minibwa or BWA-MEM2 on the copy (the plan's count): 52 of 141; on the copy or one as good: 108 of 141.

## The copies, the pairs and the MAPQs

| tier | records | copy's distance ≤ 50 / 51–150 / > 150 bp (median) | proper pair | the mate's tier (- none in the targets) | MAPQ written | minibwa's MAPQ on the copy or one as good: 0 / 1–4 / 5–19 / ≥ 20 | BWA-MEM2's |
|---|---:|---|---:|---|---|---|---|
| IV | 63 | 8 / 24 / 31 (145) | 32 | MR 32, - 27, IV 4 | 0: 63 | 11 / 4 / 2 / 5 | 20 / 1 / 6 / 7 |
| MR | 47 | 1 / 3 / 43 (342) | 47 | MR 47 | 0: 47 | 29 / 2 / 2 / 4 | 27 / 4 / 4 / 4 |
| S1 | 31 | 7 / 15 / 9 (87) | 30 | S0 16, S1 13, - 1, MR 1 | 0: 31 | 0 / 6 / 4 / 13 | 3 / 2 / 4 / 16 |
| all | 141 | 16 / 42 / 83 (257) | 109 | MR 80, - 28, S0 16, S1 13, IV 4 | 0: 141 | 40 / 12 / 8 / 22 | 50 / 7 / 14 / 27 |

## The records `--long-gaps` realigned

19 records (PR 10, IV 6, MR 2, S1 1): the copy scores above the certified alignment (OP/OC) for 1; for the others only the written two-piece alignment's AS lies below it.

