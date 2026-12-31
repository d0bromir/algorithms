# HG002's records whose nearby alignment scores above their own

*(2026-12-31. The plan, [PLAN.txt](PLAN.txt), was committed at 12:50:57 UTC as
364e368, 27 s after the extraction on a2 began and before any of its output was
read.)*

With `--near-copies cap`, the default since PR #179, and without `--t2t`, 160
of HG002's records have a copy (XK) that scores above their own alignment (AS)
([truth_2026-12_near](../truth_2026-12_near/README.md#what-the-cap-does-to-the-records)).
19 of them are records `--long-gaps` realigned. The other 141 are in tiers IV
(63), MR (47) and S1 (31). This asks why CERTA's own alignment scores lower
there.

## The answer

- **CERTA's alignment is the best on its own diagonals** for all 141. Each
  read was aligned again over GRCh38 with CERTA's scores, and on its own
  diagonals (its CIGAR's range, ±7) none has a better alignment.
- **The better alignment is a copy 8 or more diagonals away** for all 141. It
  lies 20–810 bp away (median 257). For 102 of them the reference repeats over
  that distance (at least 90 % of the bases equal), so the read is in a
  tandem repeat or a duplicate close by.
- **Tier MR (47):** both mates of all 47 pairs are MR, so the pair stage moved
  both from their single-end placements (`place_pair`). A mate rescued in its
  partner's window is aligned there exhaustively, so the record is the other
  kind of mate: a tier R alternative or copy, or a mate of the joint seeds,
  each aligned only in a band. The better copy lies in the same proper-pair
  window, mostly more than 150 bp away (43 of 47; median 342).
- **Tier IV (63):** tier R's bands did not reach the better copy (median 145 bp
  away). Each band holds a sampled copy ±8, a chain or a vote group, and the
  wide band is aligned only for reads scoring 20 or more below a perfect match.
- **Tier S1 (31):** S1 certifies the fewest unit-cost edits over the whole read
  ([THEORY.md](../../../THEORY.md) §3), not CERTA's scores. The copy never has
  fewer edits than the record, so no certificate fails. For 18 of the 31 the
  copy has exactly the certified second-best distance XD (2 of these tie with
  the record, XB = 2). For 12 it has more edits than the radius R. For 1 it
  has more than XD. With CERTA's scores the copy is 1–7 higher (one 14). For
  23 it clips an end of the read where the record has its mismatches: the
  score pays 5 for the clip, while edits over the whole read count the
  clipped bases. For 7 it has a gap where the record has mismatches.
- **The rule:** by the plan's count, minibwa or BWA-MEM2 put 52 of the 141 on
  the copy itself. That is below the 2 in 3 (94) the plan set for a fix that
  moves such records to the copy, so no fix is planned. The plan's other
  branch, the record's own diagonals holding a better alignment, has no case.
- **Counted after the first table (not in the plan):** 108 of the 141 lie, in
  minibwa or BWA-MEM2, on the copy or on another copy that scores as well. In
  a tandem repeat several copies score the same, and the realignment names
  only one of them.
- **What it costs now:** CERTA writes all 141 with MAPQ 0 (the cap), so
  DeepVariant does not use them. Where minibwa or BWA-MEM2 put the read on the
  copy or one as good, they too give MAPQ 0 for 40 of 82 and 50 of 98. A move
  would therefore let at most the reads they trust there count: 30 and 41 with
  MAPQ ≥ 5 (S1 17 and 20, IV 7 and 13, MR 6 and 8).

## The records, by tier

By [near_above.md](near_above.md). CERTA's run is S_near (the default's records,
[truth_2026-12_near_fast](../truth_2026-12_near_fast/README.md)).

| tier | records | own diagonals hold a better alignment | the best is off them | off − own: 1–4 / 5 / 6–9 / 10+ | the copy in a repeat (≥ 90 % equal) | the copy's distance (median) | proper pair | the mate's tier |
|---|---:|---:|---:|---|---:|---:|---:|---|
| IV | 63 | 0 | 63 | 17 / 22 / 3 / 21 | 55 | 145 bp | 32 | MR 32, none in the targets 27, IV 4 |
| MR | 47 | 0 | 47 | 8 / 16 / 4 / 19 | 36 | 342 bp | 47 | MR 47 |
| S1 | 31 | 0 | 31 | 23 / 3 / 4 / 1 | 11 | 87 bp | 30 | S0 16, S1 13, none 1, MR 1 |
| all | 141 | 0 | 141 | 48 / 41 / 11 / 41 | 102 | 257 bp | 109 | |

## Where the other aligners put the same mates

The other aligners' primary record of the same mate, its alignment scored with
CERTA's scores. *On CERTA's*: on the record's own diagonals; *on the copy*:
within 7 of the copy's start diagonal; *as good*: elsewhere, scoring at least
the copy's score; *between*: above CERTA's alignment, below the copy; *not
above*: at most CERTA's score; *absent*: no record in the run's CRAM, which
holds only the records in the targets, so the aligner placed the mate outside
them. The last three columns break down *on the copy* and *as good* by MAPQ.

| aligner | on CERTA's | on the copy | as good | between | not above | absent | their MAPQ there: 0 / 1–4 / 5–19 / ≥ 20 | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| CERTA (S_near) | 141 | — | — | — | — | — | 141 at MAPQ 0 on its own | 3,647 s | 21.6 GiB |
| minibwa | 14 | 37 | 45 | 6 | 16 | 23 | 40 / 12 / 8 / 22 | 75,512 s | 9.5 GiB |
| BWA-MEM2 | 14 | 46 | 52 | 3 | 8 | 18 | 50 / 7 / 14 / 27 | 333,333 s | 34.6 GiB |

CPU (user + system) and memory: CERTA's for mapping the HG002 subset
([truth_2026-12_near/costs.tsv](../truth_2026-12_near/costs.tsv)), minibwa's
and BWA-MEM2's for the 30x pass, as in
[truth_2026-12_fp_reads](../truth_2026-12_fp_reads/README.md). The diagnosis
itself took 4 min on a2 (samtools with 4 threads) and 9 s on the PC.

By tier (minibwa, BWA-MEM2): on the copy 9 and 15 of IV's 63, 7 and 8 of MR's
47, 21 and 23 of S1's 31; on the copy or as good 22 and 34, 37 and 39, 23 and
25. Absent: 20 and 15 of IV's, 2 and 2 of MR's, 1 and 1 of S1's.

## The records `--long-gaps` realigned

The 19 (PR 10, IV 6, MR 2, S1 1) were picked only because AS, for them, is the
written two-piece alignment's. near_copy compares the copy with the certified
alignment (OP/OC), and that scores at least the copy for 18 of the 19.

## Runs and checks

- **Extraction** ([vc/near_above.sh](../../vc/near_above.sh); [run.out](run.out)):
  a2, 12:50:30–12:54:40 UTC, samtools 1.24. It picked the records of
  `~/vc/HG002/S_near.cram` with XK > AS (160), every record of those 160 reads
  in S_near, minibwa and bwa-mem2 (303, 271 and 278 records; the CRAMs hold
  only the target records), and 250 GRCh38 windows. The CRAMs' md5s are in
  [inputs.md5](inputs.md5); S_near's is the one in
  [truth_2026-12_near](../truth_2026-12_near/vc/HG002/S_near.cram.md5).
- **Scoring** ([vc/near_above.py](../../vc/near_above.py)): on the PC. Before
  the run, it was tested on simulated reads with mismatches, Ns, insertions,
  deletions, clips and a tandem repeat. In 300 trials, every traced CIGAR
  scored as the alignment did, on the band, off it and anywhere.
- **The plan's checks** ([near_above.md](near_above.md)): the record's CIGAR
  scored as CERTA scores equals its AS, and NM equals its NM tag, for all
  160. Off ≥ XK and own diagonals ≥ own CIGAR hold for all 160.
  - The first run failed off ≥ XK for 11 records, all `--long-gaps` ones. The
    script took the written CIGAR's diagonals as the record's own, while
    near_copy leaves out the certified alignment's. With OP/OC for those, the
    only change, all checks hold. The first run's tables were seen before
    this fix. The 141 other records' rows did not change with it, and their
    tables are the same in both runs.
  - Off equals XK for 156. The other 4 (tiers MR, IV, S1 and MR) have a better
    copy outside near_copy's window: before the forward mate, or more than
    850 bp past it (−342, +680, +810 and −92 bp). The realignment's window,
    1,000 bp on each side, holds it.
- **S1's certificates:** for each of the 31, the copy's edits were compared
  with the certificate's tags. All are consistent: the copy's edits equal XD
  (18), exceed XD (1), or exceed R where XD is −1 (12).
- **Files:** [near_above.md](near_above.md) (the script's tables) and
  [records.tsv](records.tsv) (one row per record: the realignments, the
  copy's distance, the mate, and the other aligners' records). The reads and
  windows stay on a2 in `~/near_diag/out`.

## What it leaves

- The 141 are explained, and none comes from a wrong certificate or from an
  alignment CERTA's own band missed.
- A fix that moves such records to the copy was not planned: the plan's count
  fell short. After the first table, 108 of 141 had another aligner on the
  copy or an equally good one. At most 30–41 reads, the ones the other aligners
  place there with MAPQ ≥ 5, could then count in calls.
- For MR, a moved mate that was not itself rescued is aligned only in a band.
  A rescue of it in its partner's window, which is exhaustive, would find the
  better copy, as near_copy did. How often this happens among records with
  MAPQ 0, which near_copy does not search, was not measured.
