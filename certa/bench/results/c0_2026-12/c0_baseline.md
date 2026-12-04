# Pillar C — C0 fresh speed baseline + profile (galaxy, current main)

**Date:** 2026-12-04. **Step:** Pillar C foundation (measure before optimizing).
**Code:** [`../../c0_baseline.sh`](../../c0_baseline.sh). Output:
[`timings.tsv`](timings.tsv), [`profile_flat.txt`](profile_flat.txt).

## Protocol

Current `main` build (`28fe8e4` C++), galaxy ARM64 Ampere Altra, **64 cores**
(`taskset -c 0-63`), index `grch38.s1v3.cidx`, **4M HG002 reads** (single-end) and
**4M pairs**, SAM to `/dev/null`, 3 reps, page cache warmed. Disk-safe: all in
`/dev/shm`, no BAM. (The canonical `final_bench.sh` uses 20M reads; this 4M subset
is ~1/5 the work, for a fast reproducible baseline.)

## Baseline timings (mean of 3 reps, wall seconds)

| mode | CERTA interval | minibwa | bwa-mem2 | strobealign |
|---|---|---|---|---|
| single-end | **5.03** | 7.35 | 30.75 | 20.73 |
| paired | **12.61** | 14.06 | 77.20 | — |

`--bio` single-end (1 rep): **41.0 s** (user 2378 s) — ~8× the interval mode.

CERTA interval mode is **~1.46× faster than minibwa** (SE) and **~1.12×** (paired)
on wall, **~6× faster than bwa-mem2**. *Caveat:* `--intervals` writes every read to
SAM (uncertified reads as interval records), so this is interval-mode throughput,
not full placement; the full-placement comparison is the CERTA+minibwa pipe
(`final_bench.sh`). RSS ~22 GB (index in RAM).

## Fresh perf profile (paired interval, 2M samples)

| symbol | overhead |
|---|---|
| **`window_search`** (pair-certificate window search) | **18.77% + 5.05% ≈ 23.8%** |
| `affine_align` (DP fills / tracebacks) | 11.84% |
| `band_score_vec` | 10.17% + 1.40% ≈ 11.6% |
| `std::__introsort_loop` (sorting) | 5.62% + 2.03% + 0.78% ≈ 8.4% |
| `lookup_batch` (index lookups) | 7.11% |
| `pair_votes` | 6.14% |
| `repeat_tier` | 4.93% |
| `band_distance_vec` | 4.57% |
| `count_parts` | 2.42% + 2.40% ≈ 4.8% |
| `certify_pair` | 3.26% |
| `evaluate_clusters` | 2.19% |

**The dominant hotspot is `window_search` (~24%)** — the pair-certificate window
search invoked from `place_pair`/`pair_interval`. In interval mode this exceeds the
old tier-R-dominated breakdown (FINDINGS 2026-10: tier R 26%, window scans 7%),
because the interval pair path spends most of its time searching candidate windows.

## First optimization target (next Pillar C step)

**`window_search` memoisation / window-collapse (guideline C2, Theorem R′):** DP once
per *distinct window string*. In near-identical repeats many candidate windows share
the same sequence; caching the search/DP result keyed by the window string avoids
redundant work. This is **execution-only** (same input → same output), so it preserves
the determinism moat and is differential-testable (byte-identical SAM). Targeting the
~24% hotspot gives the largest single-thread lever available on galaxy (ARM NEON is
128-bit; SIMD widening to AVX-512 is x86-only and a2 cannot build). GPU tier R / pair
pass remains the larger but more complex lever (A100 available).

## Verification & disk safety

galaxy ARM64; RAM-only (`/dev/shm` 49 G free); SAM to `/dev/null`, no BAM, no disk
writes. a2 unusable (disk full) — galaxy-only. perf kernel symbols restricted
(`kptr_restrict`), user-space symbols resolved.
