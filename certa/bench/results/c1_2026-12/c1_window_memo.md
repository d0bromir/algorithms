# Pillar C — C1 window_search full-result memoisation: correct but a net loss (reverted)

**Date:** 2026-12-04. **Step:** Pillar C, first optimization attempt (target: `window_search` ~24%).
**Code:** [`../../c1_diff.sh`](../../c1_diff.sh) (differential + timing harness, kept).
Output: [`c1_out.txt`](c1_out.txt), [`timings.tsv`](timings.tsv).

## What was tried

A per-thread direct-mapped cache of `window_search` **results**, keyed EXACTLY by
`(read bytes, L, smin, smax, wq, need)` (hash selects the slot; a hit requires a full key
match, so output is byte-identical). On a hit, return the cached score/band/threshold without
re-scanning the reference window. Implemented as a wrapper over `window_search_impl`.

## Verification — correct (output-preserving)

- **Certificate test passed** (`all certificate checks passed`, FAIL=0).
- **Differential: byte-identical SAM** on 4M HG002 reads and 4M pairs (`--intervals`, 64 cores):
  sha256(base) == sha256(memo) for both SE and PE. The memoisation preserves the determinism moat.

## Timing — net loss (mean of 3 reps, wall s)

| mode | baseline | memoised | Δ |
|---|---|---|---|
| single-end | 4.77 | 4.82 | **+1.0%** |
| paired | 12.46 | 12.68 | **+1.8%** |

System time rose (SE 3.6→4.3 s, PE 4.8→6.4 s): the ~24 MB of per-thread cache entries adds
memory traffic / page faults. With a near-zero hit rate, the hash + memcmp + memcpy overhead
dominates → a small slowdown.

## Diagnosis — the redundancy is overlapping windows, not exact repeats

In the pair-certificate flow (`place_pair`), the same mate read is searched at a **union**
window `[ulo, uhi]`, then an **exact** sub-window `[elo, ehi] ⊂ [ulo, uhi]`, then further
sub-windows (`ywin`). These have *different* `(smin, smax)`, so a full-result cache keyed on the
exact window almost never hits. The wasted work is the **reference scan repeated over
overlapping ranges**, not identical queries. Full-result memoisation targets the wrong
redundancy.

## Decision and path forward

**Reverted** the memoisation (do not merge a slowdown). The harness `c1_diff.sh` is kept for
future optimizations. The correct optimization (guideline C2, Theorem R′ window-collapse) is to
**cache the reference scan HITS** keyed by `(read, wq, pad, scan-range)` and, for a sub-window
call with the same read/wq/pad whose range is contained in the cached range, **filter the cached
hits** to the sub-window instead of re-scanning — then run the chain/band stage fresh (it depends
on `need`). This targets the actual union→exact→sub-window redundancy and should cut the ~24%
`window_search` cost. It is execution-only (byte-identical) and differential-testable with
`c1_diff.sh`. Implement as the next Pillar C step.

## Disk safety

galaxy ARM64; RAM-only; SAM streamed to `sha256sum` (never stored), no BAM, no disk writes.
