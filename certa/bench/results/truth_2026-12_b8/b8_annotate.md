# B8 deployable missing-copy annotation — truth-free locus abstention + per-read EM posteriors

**Date:** 2026-12-01. **Step:** Pillar B deployable output (user-selected next step).
**Code:** [`../../b8_annotate.py`](../../b8_annotate.py),
[`../../test_b8_annotate.py`](../../test_b8_annotate.py), [`../../b8_annotate.sh`](../../b8_annotate.sh).
Output: [`b8_out.txt`](b8_out.txt), [`hg002.loci.bed`](hg002.loci.bed),
[`hg002.summary.tsv`](hg002.summary.tsv).

## What this delivers

A **truth-free companion annotation** to the SAM: `b8_annotate.py` runs the calibrated B5
copy-level EM at the copy-deficit (phantom) loci and emits

- `*.loci.bed` — locus-level abstention track; BED score = `missing_fraction × 1000`.
- `*.summary.tsv` — per-locus `n_reads / n_missing / missing_fraction / mean_missing_post / n_copies`.
- `*.reads.tsv` (with `--per-read`) — per-read missing-copy posterior `1 − P(reference)` and best copy.

It **does not change placements** (certificate-safe); it flags loci/reads carrying aggregate
evidence of an unseen (missing) copy so downstream callers can abstain or down-weight there.
This is the **missing-copy signal**, distinct from the broad paralog-ambiguity phantom track
(B7 showed the two are not interchangeable).

## Result (HG002 test B, offset −2.0)

- **69 copy-deficit loci**, 14,022 reads; **9,005 flagged missing (64.2%)**.
- Graded abstention signal: `missing_fraction` spans **0.07–1.0**; **53 loci ≥ 0.5**, 28 at 1.0.
- High-fraction loci are biologically plausible copy-deficit regions: **Y ampliconic/palindromic**
  repeats, the **chr16:34.5 Mb** cluster, **chr10:41.8 Mb**, chr20:31 Mb.
- **Validation reproduces the calibrated EM exactly:** missing 9,005 | nolin 87 |
  **precision 0.97% | recall 97.8% | enrichment 24.2×** (matches `b5_em.py` at −2.0).

## How to use it

- **Locus-level abstention:** threshold `missing_fraction` (e.g. ≥ 0.5) to flag copy-deficit
  loci; treat variant calls / coverage there with caution (reads may originate from a missing
  paralog). The BED is a standard track loadable alongside the alignment.
- **Read-level caution:** `--per-read` gives each read's missing-copy posterior for
  fine-grained down-weighting.
- Truth-free: the annotation is computed without any truth; `--truth` only adds validation stats.

## Caveat (the known ceiling)

Per-read precision is low (0.97%) — this is an **aggregate / locus-level abstention** signal,
not a high-precision per-read copy call (the fundamental short-read ceiling, #84/#86). The
deployable quantity is the locus `missing_fraction` / enrichment, not a sharp per-read identity.

## Verification & disk safety

Unit test (`test_b8_annotate.py`: EM copy identity, locus stats, phantom detection) passed on
**Windows x64 and galaxy ARM64**. RAM-restricted catalog lift (2,344 copies retained for the 69
loci, not the genome-wide 40–60 GB); `/dev/shm` only, streamed SAM, no BAM, no disk writes.
a2 unusable (disk full / no numpy) — truth-dependent runs galaxy-only.
