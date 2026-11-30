# B5 FixItFelix gold-truth validation — the canonical collapsed genes are a low-power set for HG002 test B

**Date:** 2026-11-30. **Step:** Pillar B, FixItFelix gene validation (planned B5 prototype).
**Code:** [`../../b5_fixit.py`](../../b5_fixit.py) (reuses merged `b5_em.py`),
[`../../b5_fixit_diag.py`](../../b5_fixit_diag.py), [`../../fetch_fixit_genes.py`](../../fetch_fixit_genes.py).
Output: [`b5fixit_out.txt`](b5fixit_out.txt), [`b5fixit_diag.txt`](b5fixit_diag.txt).

## Hypothesis

The FixItFelix genes — **KMT2C, KCNJ18, MAP2K3, DUSP22** (+ FANCD2, GPRIN2, KCNJ12) —
are collapsed / falsely-duplicated loci where the absent copy is *known* (Behera et al.
*Genome Biol* 2023; Aganezov et al. 2022). Reads whose true origin is the missing paralog
carry `cls==1` (no-linear-truth) in the HG002 Q100 truth — a **gold positive**. Restricting
the calibrated copy-level EM to these genes should measure precision against a gold
standard, sharper than the genome-wide enrichment.

Gene spans fetched from Ensembl REST (GRCh38): KMT2C chr7:152,134,922–152,436,656;
KCNJ18 chr17:21,692,523–21,704,612; MAP2K3 chr17:21,284,672–21,315,240;
DUSP22 chr6:291,630–369,379; FANCD2 chr3:10,026,370–10,101,937;
GPRIN2 chr10:46,541,736–46,557,569; KCNJ12 chr17:21,376,209–21,419,870.

## Result — almost no gold positives at these genes in HG002 test B

12 gene-overlapping segdup loci, 206 catalog copies. Per-gene at the calibrated offsets:

| gene | missing (−2.0) | nolin | precision | recall | enrichment |
|---|---|---|---|---|---|
| KMT2C | 16 | 0 | 0% | — | — |
| KCNJ18 | 50 | 0 | 0% | — | — |
| **MAP2K3** | 42 | **3** | **7.14%** | **75.0%** | **6.8×** |
| DUSP22 | 0 | 0 | — | — | — |
| FANCD2 | 7 | 0 | 0% | — | — |
| GPRIN2 | 0 | 0 | — | — | — |
| KCNJ12 | 24 | 0 | 0% | — | — |
| **ALL (dedup)** | 139 | **3** | 2.16% | 75.0% | 24.6× |

At −1.5 MAP2K3 recovers **4/4 (100% recall, 8% precision)**; at −4.0 it drops to 0/4.
**Every other missing call at these genes is a false positive (`cls==0`).**

### Diagnostic — not a segdup-annotation artifact

Counting reads mapping *directly within the gene span* (independent of the SEGDUPS bed):

| gene | reads in gene | nolin | in segdups | nolin in sd |
|---|---|---|---|---|
| KMT2C | 928 | 0 | 393 | 0 |
| KCNJ18 | 46 | 0 | 46 | 0 |
| MAP2K3 | 125 | 3 | 24 | 0 |
| DUSP22 | 318 | 0 | 0 | 0 |
| FANCD2 | 228 | 0 | 103 | 0 |
| GPRIN2 | 100 | 0 | 0 | 0 |
| KCNJ12 | 156 | 0 | 89 | 0 |

No-linear-truth reads are essentially absent **even without the segdup filter** (MAP2K3 = 3,
all others 0). DUSP22/GPRIN2 are not in the SEGDUPS bed, but have 0 nolin regardless. So the
scarcity is a property of the **sample**, not the annotation or the tool.

## Interpretation

1. **HG002 test B carries almost no missing-copy reads at the canonical FixItFelix genes**
   (≤3–4 total, all near MAP2K3). The genome-wide signal (89 no-linear-truth reads across 69
   phantom loci) lives at **other loci**, not these genes. At ~0.4× coverage (4M pairs) a gene
   samples only ~100–900 reads, and HG002's own haplotypes evidently rarely use the missing
   paralogs at these specific genes (the FixItFelix examples were validated in other
   individuals / deeper data).
2. **Where signal exists (MAP2K3), the mechanism is confirmed:** the EM recovers 75–100% of
   the gold reads at ~7–8% precision (~7× over the ~1% genome-wide baseline) — consistent with
   the aggregate enrichment, but on tiny numbers (enrichment is unstable, → ∞ when no gold read
   is left in the reference class).
3. **The phantom K/N detector fires at none of these genes** (too few missing reads to form a
   K=3 / N=5 shared-mismatch cluster). The deployable detector targets loci with *many*
   missing-copy reads, not the FixItFelix handful.
4. All other missing calls are `cls==0` false positives — re-confirming the **fundamental
   precision ceiling** (read length vs copy divergence) even at canonical collapsed loci.

## Implication

- **FixItFelix is a low-power gold-truth set for this sample/coverage** — it cannot give a
  precise per-read precision estimate here. A proper gold-truth validation needs **deeper
  coverage** or a sample **known to carry the missing-copy haplotypes** at these genes.
- The deployable missing-copy signal remains the **aggregate EM enrichment** (abstention /
  MAPQ down-weighting on copy-deficit loci), diffuse across many loci — not a high-precision
  per-read call concentrated at the canonical genes.
- This is a clean, honest negative/nuanced result: the EM mechanism works at a known collapsed
  gene where signal exists, but the canonical FixItFelix genes are not where HG002 test B's
  missing-copy reads sit.

## Disk safety & confirmation

Only gene-overlapping loci (reads + catalog copies) retained — the genome-wide 40–60 GB
catalog precompute was avoided (process RSS ≪ 1 GB after load; `/dev/shm` 50 G free). No disk
writes. Confirmed galaxy ARM64.
