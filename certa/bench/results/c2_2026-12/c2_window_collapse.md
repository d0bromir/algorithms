# Pillar C — C2 window-collapse scan-hit cache: correct but ~neutral (reverted)

**Date:** 2026-12-04. **Step:** Pillar C, second optimization attempt (target: `window_search` ~24%).
**Code:** [`../../c2_diff.sh`](../../c2_diff.sh) (differential + timing harness, kept).
Output: [`c2_out.txt`](c2_out.txt), [`timings.tsv`](timings.tsv).

## What was tried

The refined optimization after C1's diagnosis: cache the reference **scan hits** of a window
(keyed by read, L, wq, pad, scan range `[lo,hi)`); for a later call whose range is **contained**
in the cached range with the same read/L/wq/pad, **filter** the cached hits to the sub-window
(`s >= lo && s + partlen <= hi`) instead of re-scanning, then run the chain/band stage fresh.
This targets the union→exact→sub-window redundancy in `place_pair`. The filter is provably
equal to a fresh scan (the rolling-key trigger depends only on the last `wq` bases, identical
for every `j >= lo + wq - 1`).

## Verification — correct (output-preserving)

- **Certificate test passed** (`all certificate checks passed`, FAIL=0).
- **Differential: byte-identical SAM** on 4M HG002 reads + pairs (`--intervals`, 64 cores):
  sha256(base) == sha256(c2) for SE and PE. Determinism moat preserved.

## Timing — ~neutral (mean of 3 reps)

| mode | baseline wall | c2 wall | Δ wall | baseline user | c2 user |
|---|---|---|---|---|---|
| single-end | 4.78 s | 4.77 s | −0.2% | 175.0 s | 175.2 s |
| paired | 12.40 s | 12.38 s | −0.1% | 619.1 s | 617.5 s (−0.26%) |

Within run-to-run noise; a faint CPU-time reduction (−0.26% paired user) but no meaningful wall
gain.

## Diagnosis — the scan is a small fraction; the DP fills dominate

`window_search`'s ~24% comprises the reference scan **plus** the chain logic **plus** the band
DP fills it invokes. The profile shows the DP fills as separate large symbols
(`band_score_vec` ~11.6%, `affine_align` ~11.8%). The scan-hit cache removes only the *exact
sub-window scan*, a small slice of the total — hence ~neutral. The union→exact redundancy is
real but minor on HG002 (the exact window is not much narrower than the union, and the band DP
runs regardless).

The guideline's "up to 100× in near-identical repeats" envision a **cross-read** window cache
(many reads scanning the *same* repeat window); this single-entry per-thread cache captures only
the within-pair union→exact nesting, not cross-read reuse. A multi-entry cache keyed by window
content could capture that, but needs repeat-enriched validation and more memory.

## Decision and path forward

**Reverted** (no measurable gain; do not add complexity/memory for ~0). Harness `c2_diff.sh`
kept. The dominant cost is the **DP fills**, so the higher-leverage Pillar C directions are:
- **C3 SIMD widening** of the band kernels (`affine_fill_vec16`, `band_score_vec`) — x86
  AVX2/AVX-512 (a2 cannot build; CI x86 is 1 vCPU); galaxy ARM NEON is already 128-bit.
- **GPU tier R / pair pass** (A100 on galaxy) — the largest lever per FINDINGS, more complex.
- A **cross-read window cache** (full Theorem R′) validated on repeat-enriched data — niche.

## Disk safety

galaxy ARM64; RAM-only; SAM streamed to `sha256sum` (never stored), no BAM, no disk writes.
