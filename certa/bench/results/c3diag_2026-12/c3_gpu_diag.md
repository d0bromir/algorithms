# Pillar C — C3 GPU overhead diagnosis (galaxy A100, nsys)

**Date:** 2026-12-05. **Step:** diagnose why GPU mode is not faster (gating question for the
GPU pair-pass port). **Code:** [`../../c3_diag.sh`](../../c3_diag.sh). Output:
[`c3diag_out.txt`](c3diag_out.txt), [`nsys_tables.txt`](nsys_tables.txt).

## nsys breakdown (GPU single-end, 1M reads)

| CUDA activity | time | share | note |
|---|---|---|---|
| `cudaMemcpy` (API) | 1.64 s, 14 calls | **86.2%** | max call 860 ms = the one-time **index upload** |
| `cudaDeviceSynchronize` | 247 ms, 2 calls | 13.0% | waits on the kernel |
| `map_kernel` (GPU) | **247 ms**, 2 instances | — | **~123 ms / 1M reads ≈ 8M reads/s — fast** |
| `cudaMalloc` / launch | ~4 ms | <1% | negligible |

Memory operations: **H2D 22.0 GB / 1.62 s** (12 calls; the ~11.8 GB index upload dominates;
per-batch reads ≈ 168 MB), **D2H 193 MB / 16 ms** (results).

**The kernel is not the bottleneck — data movement is.** The GPU certifies ~8M reads/s, but the
synchronous transfers + per-batch sync + the one-time index upload dominate the wall clock.

## Batch-size sweep (GPU SE, 4M reads, wall s)

| batch | 100k | 500k | 1M | 2M | 4M | CPU |
|---|---|---|---|---|---|---|
| wall | 7.64 | **5.93** | 6.51 | 6.70 | 7.38 | **4.82** |

GPU is slower than CPU at **every** batch size (best 5.93 s @ 500k vs 4.82 s CPU). The overhead
is **not batch-tunable** — it is structural (transfers + sync + index upload).

## Mechanism (mapper_gpu.cu)

`GpuMapper::map()` per batch: synchronous `cudaMemcpy` H2D of codes/offs/lens/hashes from
**pageable** host `std::vector`s → `map_kernel<<<…>>>` → `cudaDeviceSynchronize` → synchronous
`cudaMemcpy` D2H of results. Pageable copies stage through a pinned buffer and block; the
per-batch `cudaDeviceSynchronize` serializes; the constructor uploads the whole index
(reference + keys + positions + directory, ~11.8 GB) once (~860 ms).

## Conclusion — the GPU pair-pass payoff is gated by this overhead

For single-end, CPU passes 1–2 (64 cores) are already fast enough that the GPU's transfer + sync
+ index-upload overhead **exceeds** the kernel's benefit. A GPU **pair pass** would add a fast
kernel for the ~70% CPU pass-3 cost, but faces the **same** transfer/sync/index overhead — so its
net payoff is **uncertain until the overhead is reduced**.

**Concrete overhead reductions to try first (on the existing single-read GPU path):**
1. **Pinned host staging + `cudaMemcpyAsync` on streams + double-buffering** — overlap batch N+1
   H2D with batch N's kernel; avoid pageable staging. (Encode reads into pinned buffers.)
2. **Amortize the index upload** — it is ~860 ms fixed; only large runs (20M+ reads) amortize it.
   Consider a persistent device index across runs.
3. Re-measure GPU vs CPU after (1)+(2); only then assess the pair-pass port.

**Decision:** the GPU pair pass is **not** the immediate next implementation — reduce the
transfer/sync overhead first (it gates any GPU speedup). This diagnosis is the deliverable; no
mapper code changed. Harness `c3_diag.sh` kept.

## Disk safety

galaxy ARM64 + A100; `/dev/shm` only; SAM to `/dev/null`; nsys report in `/dev/shm`; no disk writes.
