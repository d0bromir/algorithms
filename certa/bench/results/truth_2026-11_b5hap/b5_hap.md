# B5 refinement — shared-haplotype copy assignment recovers the missing-copy signal

**Date:** 2026-11-28. **Step:** Pillar B, B5 refinement. **Code:**
[`../../b5_hap.py`](../../b5_hap.py). Output: [`b5hap_out.txt`](b5hap_out.txt).

## Why v1 failed and what changed

B5 v1 (`b5_copy_em.py`) flagged positions mismatched by ≥20% of reads. That
confounds **common het SNPs** (~50% allele frequency) with paralog divergence:
phantom-assigned reads had **0** no-linear-truth enrichment.

A missing copy is a **linked haplotype**, not isolated high-frequency positions:
reads from it share a *consistent set* of mismatch positions vs the collapsed
reference (the copy's fixed divergence). Het SNPs are isolated population
variants whose combination varies per read. `b5_hap.py` therefore clusters reads
by **shared multi-position mismatch pattern**: a phantom copy is ≥N reads sharing
≥K mismatch positions that dominate each member's mismatches.

## Result (galaxy, GRCh38 4 M-pair mapping; K=3, N=5)

- segdup loci: 7,011; used (≥10 reads): 3,111; **copy haplotype clusters: 399**.
- **phantom-assigned: 2,908 reads** — no-linear-truth **37 (1.27%)**, misplaced
  3 (0.10%), confident-misplaced 0.
- **reference-assigned: 551,667 reads** — no-linear-truth 585 (**0.11%**),
  misplaced 3,948 (0.72%), confident-misplaced 738.

**No-linear-truth enrichment: 1.27% / 0.11% ≈ 11.5×** (v1: 0×). The
shared-haplotype clustering isolates a genuine missing-copy signal that the
per-position frequency threshold missed.

## Interpretation

- The haplotype approach **works**: reads sharing a consistent alternative
  multi-position pattern are enriched ~11.5× for the missing-copy (no-linear-truth)
  class. This validates the copy-level reasoning B5 names.
- **Remaining confound:** most phantom-assigned reads are still *correctly placed*
  (misplaced 0.10% vs 0.72% reference). A shared haplotype can be a real GRCh38
  paralog copy or a haplotype block, not only an absent copy. To specifically flag
  *missing* copies, the clusters must be anchored to a **copy catalog** (B4:
  CHM13/HPRC2 copies) telling which haplotypes are absent from GRCh38.
- The phantom reads have **0 confident-misplacements** — consistent with them being
  a coherent copy (correctly placed at the collapsed locus or a real paralog),
  rather than random errors.

## Next

- **B4 copy catalog**: match each haplotype cluster to the CHM13/HPRC2 copies of
  the SD family; clusters matching a copy absent from GRCh38 = missing-copy reads
  (abstain / name the copy). This converts the 11.5× enrichment into a specific
  missing-copy call.
- Validate on the FixItFelix genes (KMT2C, KCNJ18, MAP2K3, DUSP22) where the
  missing-copy truth is known.

## Disk safety & confirmation

Reference/SAM read in RAM on galaxy; no disk writes. Confirmed galaxy ARM64.
