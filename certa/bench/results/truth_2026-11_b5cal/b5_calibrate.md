# B5 EM calibration — precision/recall trade-off of the phantom prior

**Date:** 2026-11-29. **Step:** Pillar B, calibrate the EM for precision.
**Code:** [`../../b5_em.py`](../../b5_em.py) (`--sweep`, parameterized
`--pen-miss/--pen-extra/--phantom-scale/--phantom-offset`; catalog cached for fast
sweeps; scoring optimized to one set intersection). Output:
[`b5cal_out.txt`](b5cal_out.txt).

## Why

The 14.6× B5 EM result over-assigned to the phantom copy (11,992 reads, only 88
no-linear-truth). The phantom score `ph_scale·|M_r| + ph_offset` was too permissive.
Calibration sweeps `ph_offset` (stricter = more negative) to trade recall for
precision.

## Result (HG002 test B, 69 phantom loci, 89 no-linear-truth reads total)

| ph_offset | missing calls | nolin | precision | recall | enrichment |
|---|---|---|---|---|---|
| −4.0 | 5,538 | 79 | **1.43%** | 88.8% | 12.1× |
| −3.0 | 7,045 | 85 | 1.21% | 95.5% | 21.0× |
| −2.0 | 9,005 | 87 | 0.97% | 97.8% | 24.2× |
| −1.5 | 10,473 | 88 | 0.84% | 98.9% | **29.8×** |
| −1.0 (original) | 11,992 | 88 | 0.73% | 98.9% | 14.9× |
| −0.5 | 13,598 | 89 | 0.65% | 100% | (ref nolin 0) |

- **Stricter phantom raises precision** (0.73% → 1.43% at −4.0) at a recall cost
  (98.9% → 88.8%). **Enrichment peaks ~30× at −1.5** (the reference-assigned nolin
  fraction falls as reads move to the missing class).
- Recommended operating points: **−2.0** (precision 0.97%, recall 97.8%, 24.2×) for
  balanced use; **−4.0** (precision 1.43%, recall 88.8%) when precision matters most.

## Interpretation

Calibration roughly **doubles precision** (0.73% → 1.43%) and reaches ~30×
enrichment, but **absolute precision stays low**: most reads at segdup loci are
correctly placed, and the chain-lifted divergence profiles do not sharply separate
the missing-copy reads. The phantom prior is a blunt instrument; the residual
confound is catalog resolution (chain-lifted profiles vs exact copy sequences).

## Next

- **Exact copy sequences** (HPRC2 haplotypes) instead of chain-lifted divergence
  profiles — sharper copy identity should raise precision further.
- Validate the calibrated call on the **FixItFelix genes** (KMT2C, KCNJ18, MAP2K3,
  DUSP22) where the absent copy is known, to measure precision against a gold truth.
- Integrate the calibrated missing-copy call as a CERTA abstention/MAPQ signal.

## Disk safety & confirmation

Catalog cached in RAM (`/dev/shm`); sweeps reuse it; no disk writes. Confirmed galaxy
ARM64.
