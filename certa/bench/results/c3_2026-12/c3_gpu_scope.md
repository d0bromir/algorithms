# Pillar C — C3 GPU pair-pass scoping (galaxy A100)

**Date:** 2026-12-04. **Step:** scope the GPU pair-pass port (the profile's largest lever).
**Code:** [`../../c3_gpu_scope.sh`](../../c3_gpu_scope.sh). Output: [`c3_out.txt`](c3_out.txt),
[`timings.tsv`](timings.tsv), [`profile_flat.txt`](profile_flat.txt).

## Architecture

Passes 1–2 (`process_read`, single-read certification) run on the GPU (`map_kernel`, one thread
per read, ~26 KB `Workspace` in local memory). **Pass 3 — the pair pass (`pair_interval` /
`place_pair`, calling `window_search` + band DP) — "always on the CPU"** (`map_pipeline.cpp:336`).
Porting pass 3 to the GPU is the lever the profile points to.

## Determinism moat — intact

GPU vs CPU output is **byte-identical in the alignment records**. On 1000 reads the only `diff`
is the `@PG` header's `CL:` field (the GPU command line includes `--gpu`); all 1000 read records
match. (The whole-file sha256 differs *only* because of that header line — a differential harness
should compare alignment records, not the `@PG CL`.) x86/ARM/A100 placement identity holds.

## GPU mode timing (4M reads/pairs, 64 cores, mean of 3) — no wall benefit today

| mode | CPU wall | GPU wall | Δ wall | CPU user | GPU user |
|---|---|---|---|---|---|
| single-end | 4.81 s | 6.48 s | **+35%** | 176 s | 119 s (−33%) |
| paired | 12.43 s | 12.93 s | **+4%** | 620 s | 509 s (−18%) |

The GPU offloads passes 1–2 (less CPU user time) but **adds transfer/sync/launch overhead** that
offsets the benefit on wall clock — single-end is *slower* with GPU, paired ~unchanged. The CPU
pair pass (pass 3) dominates and is untouched by the current GPU offload.

## GPU-run CPU profile — pass 3 is the target

| symbol (CPU side of a GPU run) | overhead |
|---|---|
| `window_search` (pair window search) | 22.52% + 6.06% ≈ **28.6%** |
| `band_score_vec` (band DP) | 12.23% + 1.67% + 0.40% ≈ **14.3%** |
| `affine_align` (DP fills/traceback) | **12.4%** |
| `lookup_batch` | 8.55% |
| `pair_votes` | 7.31% |
| sorting (`__introsort_loop`) | ~10% |
| `repeat_tier` | 5.94% |
| `certify_pair` | 3.99% |

Pass 3 (window_search + band DP + affine_align + pair_votes + certify_pair) is **~70%** of the CPU
time in a GPU run — the pair-pass port target.

## Scoping assessment — high effort, uncertain payoff

Porting pass 3 to CUDA is a **major project**: `place_pair`/`pair_interval` use a large per-thread
`PairScratch` (dynamic `std::vector`s: keys, hits, chains, anchors), complex control flow, and
sorting — all needing CUDA adaptation under tight per-thread local-memory limits (the single-read
`Workspace` already pushes the 48 KB stack limit). Critically, **the current GPU offload shows no
wall benefit** (transfer/sync overhead), so a pair-pass port would face the same overhead *plus*
the port complexity. The payoff is not guaranteed.

**Recommended staged approach (before a full port):**
1. **Diagnose/reduce GPU overhead** — why is single-end GPU slower? Batch size, host↔device
   transfer overlap, kernel occupancy, `cudaDeviceSynchronize` per batch. If the overhead can't
   be amortized, the GPU pair pass won't pay off either.
2. **Prototype a GPU band-DP kernel** (`band_score`/`affine_fill`) for the pair certificate on a
   read subset, differential-tested byte-identical, measure the kernel speedup vs CPU.
3. Only if (1)+(2) show net wall gain, port the full pair pass.

## Decision

This step delivers the **measurement + scoping** (no code change to the mapper). The GPU pair pass
is the right theoretical target but a high-risk port with uncertain payoff given the observed GPU
overhead; pursue the staged diagnosis/prototype first. Harness `c3_gpu_scope.sh` kept.

## Disk safety

galaxy ARM64 + A100; CUDA build in `/dev/shm` (49 G free); SAM to `/dev/null`/`sha256sum`, no BAM,
no disk writes.
