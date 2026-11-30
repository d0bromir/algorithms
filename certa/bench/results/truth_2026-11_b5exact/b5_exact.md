# B5 exact-copy EM — base identity does NOT break the precision ceiling (fundamental limit)

**Date:** 2026-11-29. **Step:** Pillar B, exact HPRC2/CHM13 copy sequences.
**Code:** [`../../b5_exact.py`](../../b5_exact.py). Output:
[`b5exact_out.txt`](b5exact_out.txt).

## Hypothesis

The calibration ceiling (precision ~1.4%) was attributed to blunt chain-lifted
divergence profiles: a read mismatch at a divergence position was *assumed* to match
the copy. Verifying **actual base identity** (read_base == copy_base, exact CHM13 copy
bases via chain correspondence) should sharpen copy identity and raise precision.

## Result — identical to the divergence-profile heuristic

| ph_offset | missing | nolin | precision | recall | enrichment |
|---|---|---|---|---|---|
| −4.0 | 5,538 | 79 | 1.43% | 88.8% | 12.1× |
| −3.0 | 7,045 | 85 | 1.21% | 95.5% | 21.0× |
| −2.0 | 9,005 | 87 | 0.97% | 97.8% | 24.2× |
| −1.5 | 10,473 | 88 | 0.84% | 98.9% | 29.8× |
| −1.0 | 11,992 | 88 | 0.73% | 98.9% | 14.9× |

**Every number matches `b5_em.py` exactly.** Base-aware identity changes no
assignments.

## Why — the ceiling is fundamental, not a tooling artifact

At divergence positions the read base *already equals* the copy base (a read from a
copy carries that copy's base), so the divergence-set heuristic was not actually blunt
about base identity. The exact check confirms what the heuristic already captured.

The precision ceiling therefore comes from **short-read ambiguity between near-identical
copies**: a 150 bp read from a segmental duplication is often identical across copies,
so no copy catalog — chain-lifted or exact — can sharply assign it. This is the B6
conclusion re-confirmed at the sequence level: per-read copy identity is bounded by read
length vs copy divergence, and the aggregate EM enrichment (~14–30×) is the achievable
signal, not high per-read precision.

## Implication

- **Exact copy sequences do not raise precision** for short reads; the limit is
  information-theoretic (read length vs copy divergence), not reference resolution.
- The deployable missing-copy signal is the **aggregate EM enrichment** (abstention /
  MAPQ down-weighting on copy-deficit loci), not a high-precision per-read copy call.
- Higher per-read precision would require **long/linked reads** (a different modality)
  or population-level haplotype frequency priors, not better copy sequences.

## Disk safety & confirmation

Catalog cached in RAM; no disk writes. Confirmed galaxy ARM64.
