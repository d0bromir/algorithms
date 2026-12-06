# Pillar C (speed) — consolidated findings

**Date:** 2026-12-06. **Scope:** the speed pillar of the CERTA research guideline (C1–C4),
investigated 2026-12-04 → 12-05 on galaxy (ARM64 Ampere Altra, 64 cores, 2× A100 80 GB).
**Method:** measure-then-verify — every candidate optimization was differential-tested for
**byte-identical SAM** (the determinism moat) and timed (3 reps, 64 cores, 4M HG002 reads/pairs,
`grch38.s1v3.cidx`, RAM-only). Per-step reports: `certa/bench/results/c0_2026-12/` …
`c4_2026-12/`, `c3diag_2026-12/`. Harnesses: `c0_baseline.sh`, `c1_diff.sh`, `c2_diff.sh`,
`c3_gpu_scope.sh`, `c3_diag.sh`, `c4_diff.sh`.

**Headline:** CERTA is already fast, and the obvious speed levers do **not** pay off. The
single-thread cost is the band **DP fills**, not the reference scan; the GPU cost is **structural
data movement** (index upload + kernel sync), not the kernel or the per-batch transfers. Every
micro-optimization tried was correct but neutral-to-negative and was reverted. The remaining
levers are heavy (GPU pair-pass port, x86 SIMD widening) with uncertain payoff.

---

## 1. Baseline and profile (C0)

CERTA interval mode (`--intervals`, the production fast path), mean wall of 3 reps:

| mode | CERTA | minibwa | bwa-mem2 | strobealign |
|---|---|---|---|---|
| single-end | **5.03 s** | 7.35 | 30.75 | 20.73 |
| paired | **12.61 s** | 14.06 | 77.20 | — |

CERTA interval is **~1.46× minibwa** (SE), **~1.12×** (paired), **~6× bwa-mem2**. `--bio`
(maximum-likelihood placement) SE ≈ 41 s (~8× interval). *Caveat:* interval mode writes
uncertified reads as interval records (throughput, not full placement; full placement is the
CERTA+minibwa pipe).

Fresh `perf` profile (paired interval):

| symbol | overhead |
|---|---|
| `window_search` (pair window search) | ~24% |
| `band_score_vec` (band DP) | ~11.6% |
| `affine_align` (DP fills/traceback) | ~11.8% |
| sorting (`__introsort_loop`) | ~8.4% |
| `lookup_batch` | 7.1% |
| `pair_votes` | 6.1% |
| `repeat_tier` | 4.9% |

The band **DP fills** (`band_score_vec` + `affine_align` ≈ 23%) and `window_search` (~24%) dominate.

## 2. Single-thread memoisation — correct but no gain (C1, C2)

**C1 — full-result `window_search` cache** (exact key: read + window + params). Byte-identical;
certificate passed. **Net loss +1.0% SE / +1.8% PE.** Near-zero hit rate: the pair-certificate
redundancy is *overlapping* windows (union → exact sub-window → sub-windows), not exact
`(read, window, need)` repeats. Reverted.

**C2 — scan-hit window-collapse** (cache the reference scan hits; filter for contained
sub-windows; provably equal to a fresh scan). Byte-identical; certificate passed. **~neutral**
(SE −0.2%, PE −0.1%, paired user −0.26%). The scan is a *small slice* of `window_search`; the band
DP fills it invokes dominate and run regardless. Reverted.

**Lesson:** the reference scan is not the bottleneck — memoising it cannot help. The DP fills are.

## 3. GPU — the kernel is fast, data movement is the cost (C3 scope + diagnosis)

Architecture: passes 1–2 (`process_read`) run on the GPU (`map_kernel`, one thread/read);
**pass 3 (the pair pass) always runs on the CPU** (`map_pipeline.cpp:336`).

- **Determinism moat intact:** GPU vs CPU alignment records are byte-identical; only the `@PG`
  header `CL:` differs (`--gpu` flag).
- **GPU mode has no wall benefit:** SE CPU 4.81 s vs GPU 6.48 s (+35%); PE 12.43 vs 12.93 s (+4%).
  The GPU offloads passes 1–2 (CPU user −33%/−18%) but transfer/sync overhead offsets it.
- **Pass 3 ≈ 70% of GPU-run CPU time** (window_search ~28.6%, band_score_vec ~14.3%,
  affine_align 12.4%, pair_votes 7.3%, certify_pair 4%) — the port target.

`nsys` diagnosis (GPU SE 1M reads):

| activity | time | share |
|---|---|---|
| `map_kernel` (GPU) | ~123 ms / 1M reads ≈ **8M reads/s** | fast |
| `cudaMemcpy` | 1.64 s | **86.2%** of CUDA API time |
| `cudaDeviceSynchronize` | 247 ms | 13.0% |

H2D **22 GB / 1.62 s**, dominated by the **one-time index upload (~11.8 GB / 860 ms)**; per-batch
reads ≈ 168 MB. `map()` uses synchronous **pageable** `cudaMemcpy` + per-batch sync. GPU is slower
than CPU at **every** batch size (best 5.93 s @ 500k vs 4.82 s CPU) — **not batch-tunable**.

## 4. GPU transfer micro-optimization — correct but net loss (C4)

Pinned host staging (`cudaMallocHost`) + `cudaMemcpyAsync` on a stream for per-batch transfers.
Byte-identical (opt vs base, opt vs CPU records). **Net loss +5.2% SE / +3.6% PE.** Two reasons:
(1) explicit staging `b→h` then DMA `h→device` copies the data twice host-side (the pageable
`cudaMemcpy` already stages via a driver pinned buffer in one operation); (2) per-batch transfers
were never the bottleneck (index upload + kernel sync dominate). Reverted.

## 5. Conclusions

1. **CERTA is already fast** (~1.46× minibwa SE, ~6× bwa-mem2); the speed moat is adequate. The
   biological-correctness features (Pillar A phantom posterior, Pillar B missing-copy annotation)
   are the differentiator, not raw throughput.
2. **Single-thread:** the cost is the band DP fills, not the scan. Memoisation (C1/C2) cannot help.
   The remaining single-thread lever is **SIMD widening** of the band kernels (C3 guideline) —
   x86 AVX2/AVX-512; galaxy ARM NEON is already 128-bit, a2 cannot build (disk full), CI x86 is
   1 vCPU. Validation hosts are constrained.
3. **GPU:** the overhead is **structural** — the large fixed index upload (~860 ms) and kernel
   execution/sync, not the kernel (fast) or per-batch transfers (small). Micro transfer opts (C4)
   don't help. The only substantial GPU lever is the **pair-pass port** (pass 3 ≈ 70% of GPU-run
   CPU), a major CUDA project (large per-thread `PairScratch`, dynamic vectors, complex control
   flow, local-memory limits) that would *still* face the index-upload/sync overhead. Payoff
   uncertain; would need a persistent device index + a fused GPU pair kernel + very-large-run
   amortization.
4. **CI parallelization is irrelevant** (free runner ≈ 1 vCPU; OpenMP gave zero speedup, measured
   2026-11-28). The only durable CI saving was the dedup trigger (already merged).

## 6. Recommendation

Pillar C has been **thoroughly explored with honest negative results**. Further micro-optimization
has diminishing returns; the remaining levers (GPU pair-pass port, x86 SIMD widening) are heavy,
host-constrained, and uncertain. **Recommend closing Pillar C at this findings report** and
prioritizing the biological-correctness and publication deliverables, where the gains are concrete
and validated. Revisit speed only if (a) an x86 build host becomes available for SIMD widening, or
(b) a persistent-index + fused-kernel GPU design is prototyped and shows net wall gain on large runs.

## Verification & disk safety

All experiments galaxy ARM64 (+ A100 for GPU); RAM-only (`/dev/shm`), streamed SAM (to `/dev/null`
or `sha256sum`), no BAM, no disk writes. Every candidate byte-identical-verified before timing.
a2 unusable (disk full / no numpy). CI parallelization not pursued (1 vCPU).
