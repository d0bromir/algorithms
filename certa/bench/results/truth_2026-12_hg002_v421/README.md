# HG002 against GIAB v4.2.1: the genome, not the truth set (2026-12-30)

With `--t2t`, CERTA's false SNV calls in segmental duplications fell on HG002 against v5.0q (101 without
`--t2t`, 73 with it, minibwa 71). They rose on HG005 and HG001 against v4.2.1 (80 to 98 and 56 to 103; minibwa
48 and 46). CERTA's placements are the same with and without `--t2t`, so the MAPQ alone makes the difference.
Either the genome explains it, since the `--t2t` model was fitted on HG002, or the truth set: HG002 had been
scored against v5.0q only.

- *Plan:* fixed before any result ([PLAN.txt](PLAN.txt); a2's copy is dated 07:20:51 UTC, the scoring began at
  07:22:11).
  - Score HG002's six call sets against v4.2.1.
  - Measure the `--t2t` refit's false SNV calls in segmental duplications minus minibwa's (the excess).
  - Read an excess of at least 30, with most of those calls real by v5.0q, as the truth set; at most 10 as the
    genome; anything between as mixed.
- *Truth:* GIAB HG002 v4.2.1 GRCh38, chr1-22, with the BED that leaves out the trio's inconsistent sites (the
  only BED in its folder). The folder has no md5s, so the files were checked by size; their md5s are in
  [run.out](run.out). On the targets it has 85,122 SNVs and 13,511 indels, against v5.0q's 94,222 and 23,144.
- *Runs:* the six HG002 call sets of [the refit's follow-ups](../truth_2026-12_refit/vc_errors_t2t.md),
  not called again, scored by `vc/call.sh` with `ONLY=v421` (hap.py 0.3.15, vcfeval, the same stratifications
  and targets as HG001 and HG005). [run_hg002_v421.sh](run_hg002_v421.sh) ran it all on a2 in 8.4 minutes.

| run | v4.2.1 SNV | v4.2.1 indel | v4.2.1 total | v5.0q total | false SNVs in segdups, v4.2.1 | the same, v5.0q | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair --t2t`, before the refit | 420 | **128** | 548 | 3,318 | 67 | 86 | 5,922 s (galaxy) | 42.9 GiB |
| CERTA `--mapq pair --t2t`, refit | **392** | 131 | **523** | **3,290** | 45 | 73 | 6,461 s (galaxy, shared) | 42.8 GiB |
| CERTA `--mapq pair`, main (8001bbe) | 572 | 134 | 706 | 3,512 | 49 | 99 | 3,324 s (a2) | 21.6 GiB |
| CERTA `--mapq pair`, refit | 572 | 135 | 707 | 3,512 | 47 | 101 | 3,321 s (a2) | 21.6 GiB |
| minibwa | 573 | 144 | 717 | 3,520 | **39** | **71** | 75,512 s (30x) | **9.5 GiB** |
| BWA-MEM2 | 558 | 145 | 703 | 3,609 | 47 | 82 | 333,333 s (30x) | 34.6 GiB |

Errors are hap.py's PASS FN + FP on the targets ([vc_errors_hg002_v421.md](vc_errors_hg002_v421.md)). CERTA's
CPU (user + system) and memory are for mapping the HG002 subset, from the refit's
[README](../truth_2026-12_refit/README.md): `--t2t` on galaxy, where the refit's run overlapped another session's
job; without `--t2t` on a2. minibwa's and BWA-MEM2's are for the 30x pass.

- **The excess is 6** (45 against 39): the genome, by the plan's rule. Against v5.0q it is 2 (73 against 71);
  on HG001 and HG005 against v4.2.1 it is 57 and 50.
- **The two truths agree on HG002.** None of any run's false SNV calls against v4.2.1 is a variant by v5.0q.
  Where both truths judge the duplications, the `--t2t` refit makes 23 false calls and minibwa 21. On HG001,
  under v4.2.1 and Platinum Pedigree, the same count is 78 and 32.
- **Against v4.2.1 overall,** the `--t2t` refit has 523 errors, 27 % fewer than minibwa's 717. It misses 299
  SNVs against minibwa's 513, and calls 93 false ones against 60.
- **The refit, with `--t2t`,** lowered the false SNV calls in duplications from 67 to 45 against v4.2.1 and
  from 86 to 73 against v5.0q.

## Where the excess false calls lie

*Looked at after the plan's reading.* GIAB's union of low-mappability regions and segmental duplications
(`lowmap_or_segdup`), PASS false SNV calls of the `--t2t` refit against minibwa's, read from each run's
`extended.csv` on a2.

- *HG002, v4.2.1:* 82 against 53 in the union (+29): +6 in the duplications and +23 outside them. In all
  regions, 93 against 60.
- *HG002, v5.0q:* 157 against 113 (+44): +2 and +42. In all regions, 351 against 309.
- *HG001, v4.2.1:* 125 against 60 (+65): +57 and +8. In all regions, 160 against 95.
- *HG005, v4.2.1:* 134 against 63 (+71): +50 and +21. In all regions, 146 against 71.

So:
- Every genome has the excess in hard-to-map sequence: 29 of HG002's 33 against v4.2.1, and nearly all of
  HG001's and HG005's.
- Only its share in segmental duplications depends on the genome: almost none on HG002, which the model was
  fitted on, and most of it on the two others.

## Files

- [PLAN.txt](PLAN.txt): the plan, as fixed before the result.
- [vc_errors_hg002_v421.md](vc_errors_hg002_v421.md): errors by region against v4.2.1, and the false SNV calls
  under the other truth (`vc/fp_cross_truth.sh HG002 v421 v5q ...`).
- [run_hg002_v421.sh](run_hg002_v421.sh), [run.out](run.out): the a2 run (download, size check, md5s,
  `truth.sh`, scoring); [call.log](call.log): `call.sh`'s log.
