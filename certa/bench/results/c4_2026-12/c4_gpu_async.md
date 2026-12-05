# Pillar C — C4 pinned/async GPU transfers: correct but a net loss (reverted)

**Date:** 2026-12-05. **Step:** implement the overhead fix the C3 diagnosis recommended.
**Code:** [`../../c4_diff.sh`](../../c4_diff.sh) (differential + timing harness, kept).
Output: [`c4_out.txt`](c4_out.txt), [`timings.tsv`](timings.tsv).

## What was tried

Pinned host staging buffers (`cudaMallocHost`) + `cudaMemcpyAsync` on a dedicated stream for the
per-batch GPU transfers (codes/offs/lens/hashes H2D, results D2H), replacing the synchronous
pageable `cudaMemcpy` + `cudaDeviceSynchronize`. Execution-only (same bytes to the kernel).

## Verification — correct

- **Byte-identical SAM:** opt vs baseline GPU (full sha256) = YES; opt vs CPU (alignment records,
  `@PG` stripped) = YES, for SE and PE. Determinism moat preserved.

## Timing — net loss (mean of 3 reps, wall s)

| mode | baseline GPU | pinned/async GPU | Δ |
|---|---|---|---|
| single-end | 7.99 | 8.40 | **+5.2%** |
| paired | 17.01 | 17.62 | **+3.6%** |

## Why it loses

1. **Extra host copy.** Staging `b.codes → h_codes` (explicit `memcpy`) then DMA `h_codes → device`
   copies the data twice on the host side. The original pageable `cudaMemcpy` already stages
   through a driver pinned buffer in one managed operation; the explicit staging adds traffic
   rather than removing it. (To truly benefit, the *read batch itself* would have to be encoded
   directly into pinned memory — an invasive change to the encoding path.)
2. **Per-batch transfers were never the dominant cost.** The C3 diagnosis showed the overhead is
   the **one-time index upload (~860 ms)** and the **kernel wait** (`cudaDeviceSynchronize`), not
   the small per-batch copies. Optimizing the small item while adding staging cost is a net loss.

## Conclusion — the GPU overhead is structural

Simple transfer optimizations do not help: the dominant GPU costs are the large fixed index
upload and the kernel execution/sync, neither addressed by per-batch pinned/async. The GPU
single-read offload remains slower than 64-core CPU for single-end. The only substantial GPU
lever is the **pair pass port** (pass 3 ≈ 70% of GPU-run CPU time), which is a major CUDA project
and would still face the index-upload/sync overhead — its payoff stays uncertain.

**Reverted** (net loss). Harness `c4_diff.sh` kept. Recommend: do not pursue further micro
transfer optimizations; the GPU pair-pass decision needs a fundamentally different approach
(e.g. persistent device index + a fused GPU pair kernel) and a clear amortization regime (very
large runs) before it can pay off.

## Disk safety

galaxy ARM64 + A100; `/dev/shm` only; SAM to `/dev/null`/`sha256sum`, no BAM, no disk writes.
