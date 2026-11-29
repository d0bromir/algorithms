# Pillar A production — `--bio-calibrated` preset validated on held-out HG005

**Date:** 2026-11-29. **Step:** consolidate Pillar A into production. **Code:**
`src/map_config.cpp` + `src/cli.h` (`--bio-calibrated`),
[`../../a_production.sh`](../../a_production.sh). Results:
[`a_production_report.md`](a_production_report.md), [`ap_out.txt`](ap_out.txt).

## The preset

`--bio-calibrated` enables the A5-calibrated phantom-copy posterior as a production
preset: `phantom_delta=0.006`, `phantom_pi=0.003` (in copy-deficit loci),
`phantom_pi_unique=0` — the parameters fit on HG002. Supply the copy-deficit track
with `--bio-phantom-bed` (e.g. the GRCh38 segdup BED); explicit `--bio-phantom*`
flags override. MAPQ-only: the ML certificate is unchanged.

Production command:
```
certa map ref.cidx R1.fq R2.fq --bio --bio-calibrated --bio-phantom-bed segdups.bed
```

## Holdout validation (HG005, 4 M pairs — params fit on HG002, never on HG005)

| run | at truth % | misplaced | MAPQ≥40 err | MAPQ≥60 err | MAPQ≥20 err |
|---|---|---|---|---|---|
| `--bio` baseline | 19.897 | 4,746 | 785 | 441 | 1,665 |
| `--bio-calibrated` | 19.897 | 4,746 | **383** | **234** | 1,462 |

- **MAPQ≥40 confident errors −51% (785 → 383)**, MAPQ≥60 −47% (441 → 234),
  MAPQ≥20 −12%. **Placements identical** (certificate intact).
- Certificate tests pass with the preset (`test_certa` FAIL=0).

## Conclusion

The HG002-fit calibration **transfers to the held-out HG005 sample** (~51% confident-
error reduction vs ~61% on HG002). The phantom-copy posterior is a robust,
certificate-safe production improvement: roughly half the confident misplacements
removed, with no change to placements and no overfitting (different sample). This is
the deployable Pillar A win.

## Usage notes

- The preset abstains more (lower MAPQ) on copy-deficit loci — the intended
  biological-correctness behavior (missing-copy reads should not be confident).
- Sensitivity at MAPQ≥40 drops slightly (more abstention); the trade is ~51% fewer
  confident errors for a modest confident-set reduction.
- For non-human or custom references, supply an appropriate copy-deficit track.

## Disk safety & confirmation

RAM build/run on galaxy; streamed SAM, no BAM. Confirmed galaxy ARM64; certificate
tests green.
