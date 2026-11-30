# B7 EM-calibrated copy-deficit track — focused track FAILS; missing-copy signal ≠ paralog-ambiguity signal

**Date:** 2026-11-30. **Step:** Pillar B → Pillar A integration (deployable missing-copy signal).
**Code:** [`../../b5_track.py`](../../b5_track.py) (emits the EM phantom loci as a BED),
[`../../b7_track.sh`](../../b7_track.sh). Output: [`b7_out.txt`](b7_out.txt),
[`b7_hg002.md`](b7_hg002.md), [`b7_hg005.md`](b7_hg005.md), [`em_track.bed`](em_track.bed),
certificate [`b7_test.log`](b7_test.log).

## Hypothesis

Pillar A's production phantom posterior (`--bio-calibrated`, δ=0.006, π=0.003) uses the
**broad** segdup annotation as its copy-deficit track (`segdups.bed`, 7,432 loci / 166.9 Mb).
The B5 EM showed the no-linear-truth signal concentrates in just **69 phantom loci**
(4.27 Mb). Focusing the track on those EM-calibrated loci should make the abstention more
precise (down-weight MAPQ only where the aggregate missing-copy signal lives) and reduce
confident errors at least as well, with fewer reads affected.

Integration is **certificate-safe with no C++ change**: `RegionTrack` is intervals-only, so
the EM BED feeds the existing `--bio-phantom-bed` path; π applies inside the track,
`π_unique=0` outside.

## Result — the focused track barely reduces confident errors

Confident misplaced reads (placements identical across all runs — MAPQ-only):

| sample | track | MAPQ ≥ 40 | MAPQ ≥ 60 |
|---|---|---|---|
| HG002 (fit) | `--bio` baseline | 909 | 627 |
| HG002 | **segdups (production)** | **356 (−61%)** | **242 (−61%)** |
| HG002 | EM track (69 loci) | 891 (−2%) | 616 (−2%) |
| HG005 (holdout) | `--bio` baseline | 785 | 441 |
| HG005 | **segdups (production)** | **383 (−51%)** | **234 (−47%)** |
| HG005 | EM track | 777 (−1%) | 436 (−1%) |

The EM track covers only **2.6%** of the broad track's territory (4.27 / 166.9 Mb); ~98% of
confident errors lie **outside** it, so `π_unique=0` leaves them uncorrected. The strata
table shows the segdup track reducing errors broadly (HG005 ≥20: lowmap_segdup 1462→1276,
segdup 1258→1072, difficult 1552→1366, tandem 694→642); the EM track barely touches these.
Even the **no-linear-truth** abstention is barely improved by the EM track (HG005 nolin
MAPQ≥20: 333→328, vs segdups 333→300).

## Why — two distinct signals at distinct loci

- **Aggregate missing-copy enrichment** (B5 EM): reads whose origin is a *truly missing*
  copy (`cls==1`, no GRCh38 placement). These cluster in the 69 high-missing-copy loci.
- **Confident misplacement / paralog ambiguity** (Pillar A): reads placed to a *wrong but
  present* GRCh38 copy with high MAPQ (`cls==0`). These are spread across the **broad**
  segdup annotation, not concentrated in the 69 EM loci.

The phantom posterior's benefit is reducing **overconfidence at paralogous loci broadly**,
not abstaining on the missing-copy cluster. The focused EM track targets the wrong signal
for this purpose, and is too narrow + sample-specific (HG002-derived loci barely capture
HG005's nolin reads). This is the FixItFelix lesson generalized: the canonical/aggregate
missing-copy loci are **not** where the confident-misplacement signal sits.

## Implication

- **Keep the broad segdup track for `--bio-calibrated`** (production, −51% HG005 confident
  errors). The focused EM track is a **negative result** — do not substitute it.
- The aggregate EM enrichment is a **separate** missing-copy signal (a locus-level
  abstention/annotation), not a replacement for the paralog-ambiguity track. The two are
  complementary, not interchangeable.
- A per-locus *weighted* track (boost π at EM loci on top of the broad track) would not help
  confident errors either, since those errors are not at the EM loci.

## Verification & disk safety

Certificate test passed (`all certificate checks passed`, FAIL=0; checker rejected
13456/13456 falsified claims). Placements byte-identical across tracks (MAPQ-only).
RAM-only (`/dev/shm`, streamed SAM, no BAM); EM track + reports in RAM. Confirmed galaxy
ARM64. (a2 unusable: disk full, no numpy — truth-dependent runs are galaxy-only.)
