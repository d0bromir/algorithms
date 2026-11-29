# B5 copy-level EM with a sequence-resolved catalog — best missing-copy signal (14.6×)

**Date:** 2026-11-29. **Step:** Pillar B, B5 copy-level EM (the principled route).
**Code:** [`../../b5_em.py`](../../b5_em.py). Output: [`b5em_out.txt`](b5em_out.txt).

## Method

Per segdup locus with a B5 shared-haplotype cluster:
- **Sequence-resolved, non-redundant copy catalog**: the GRCh38 reference copy
  (empty divergence) + the CHM13 segdup copies that lift to the locus, each with a
  divergence profile `D_i` = GRCh38 positions where the CHM13 base differs (chain
  base correspondence). Catalog precomputed once (58,818 copies), deduped per locus
  (933 non-redundant across the 69 phantom loci).
- **EM** assigns reads to copies by mismatch-pattern likelihood (`|M_r ∩ D_i|` minus
  penalties for divergence/read mismatches not shared), plus a **phantom copy** for
  reads matching no catalog copy. Reads assigned to a CHM13-only copy or the phantom
  = missing-copy candidates.

## Result (galaxy, HG002 test B)

| assignment | reads | no-linear-truth | misplaced |
|---|---|---|---|
| **EM missing-copy** (CHM13-only/phantom) | 11,992 | **88 (0.73%)** | 77 (0.64%) |
| EM reference-copy | 2,030 | 1 (0.05%) | 6 (0.30%) |

**No-linear-truth enrichment: 0.73% / 0.05% ≈ 14.6×** — the best missing-copy signal
in the programme:

| approach | nolin enrichment |
|---|---|
| B6 per-read CHM13 mapping | 0× |
| B4+B5 coarse collapse anchoring | <1× (inverted) |
| B5 haplotype clustering | 11.5× |
| **B5 EM + sequence-resolved catalog** | **14.6×** |

## Interpretation

The principled route works: **aggregate copy-level EM anchored to a sequence-resolved
catalog** isolates the missing-copy class better than hard haplotype clustering, and
far better than per-read mapping or locus copy-counts. This confirms the B6 conclusion
(the aggregate signal is the informative one) and adds that sequence resolution of the
copies sharpens it.

**Remaining refinement — specificity:** the phantom copy over-assigns (11,992 reads,
most correctly placed; only 88 nolin). The phantom likelihood (`0.5·|M_r| − 1`) is too
permissive, and the catalog divergence profiles are coarse (chain base correspondence
over lifted SD intervals). Tightening the phantom prior, calibrating the
mismatch-likelihood temperatures, and using exact copy alignments (not chain-lifted
profiles) would raise precision while keeping the 14.6× enrichment.

## Next

- Calibrate the EM likelihood/phantom prior on the FixItFelix genes (known absent
  copies) to trade recall for precision.
- Exact copy sequences (HPRC2 haplotypes) instead of chain-lifted divergence profiles.
- Integrate the calibrated missing-copy call as an abstention/MAPQ signal in CERTA
  (the biological-correctness output).

## Disk safety & confirmation

References/catalog in RAM on galaxy; run detached (nohup); no disk writes. Confirmed
galaxy ARM64.
