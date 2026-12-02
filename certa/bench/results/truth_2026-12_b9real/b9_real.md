# B9 real-data validation — HPRC population copy-expansion frequencies reweight the missing-copy EM

**Date:** 2026-12-02. **Step:** real-data validation of the B9 frequency-prior exploration (#93).
**Code:** [`../../b9_real.py`](../../b9_real.py), [`../../b9_fetch.py`](../../b9_fetch.py),
[`../../b9_freq.py`](../../b9_freq.py). Output: [`b9real_out.txt`](b9real_out.txt).

## Data & method

- **26 HPRC Release-2 haplotypes** (13 samples × 2; GBR, CHS, PUR, CLM, ACB, GWD, MSL, ESN),
  fetched as per-haplotype **SEDEF segdup BEDs + chains-to-GRCh38** (small files, ~525 MB total,
  RAM-only — no 3 GB FASTAs). Source: `s3://human-pangenomics` via the
  `hprc_intermediate_assembly` data tables.
- The HPRC chain is **GRCh38(query) → assembly(target)**; `b9_real.py` lifts the haplotype's
  segdup intervals back to GRCh38 (bisect-indexed chain blocks; PanSN contig names normalized).
  Per phantom locus, tally lifted segdup overlaps per haplotype → copy-count distribution.
- **f_extra(locus)** = fraction of haplotypes above the median copy count (population
  copy-expansion frequency). 35/69 loci have f_extra > 0; mean f_extra = 0.207.
- Reweight the B5 EM (`b9_freq.em`): phantom prior = f_extra, reference + catalog copies share
  (1 − f_extra); α = n_reads. Compare vs uniform-init B5 on HG002 test B truth (offset −2.0).

## Result

| mode | missing | nolin | precision | recall | enrichment |
|---|---|---|---|---|---|
| uniform (B5) | 9,005 | 87 | 0.97% | 97.8% | **24.2×** |
| HPRC frequency prior | 4,861 | 68 | **1.40%** | 76.4% | 6.1× |

(nolin in phantom loci = 89.)

## Interpretation — B9 precision gain confirmed; aggregate enrichment not improved

- **Precision rises 0.97% → 1.40%** (+44%): the B9-predicted direction — a population prior
  makes better guesses on ambiguous reads. The frequency prior **suppresses missing-copy calls
  at loci with no population copy-expansion evidence** (f_extra = 0 at 34/69 loci), removing
  false positives there. 1.40% matches the B5 calibration precision-first operating point.
- **Recall falls 97.8% → 76.4%** and **enrichment falls 24.2× → 6.1×**: suppressing calls also
  misses true no-linear-truth reads at f_extra = 0 loci, leaving more nolin in the reference
  class (which lowers the enrichment ratio).
- **The deployable aggregate-enrichment signal (B8) is best with uniform B5.** The frequency
  prior is a *precision-first variant*, not an improvement to the headline enrichment.
- **The per-read ceiling is intact** (precision ~1.4%, fundamental — #84).

## Limitations (honest)

- The frequency proxy counts **main-chromosome (CM*) segdup overlaps**, not literal copy number;
  copies assembled on **small unplaced contigs** are not liftable via the chromosome chain and
  are missed. So f_extra = 0 at some loci is a **proxy false negative**, which partly explains
  the recall drop (real missing-copy loci suppressed).
- f_extra = "fraction above median" is a crude expansion frequency, not the frequency of the
  *specific* missing copy sequence. A sequence-resolved population frequency (matching catalog
  copies across haplotypes) would be sharper but needs haplotype FASTAs.
- α = n_reads is a strong prior; an α sweep could trade precision/recall differently (follow-up).

## Verdict

The B9 theory is **confirmed on real data**: a population-frequency prior raises missing-copy
precision (Bayes-optimal direction) without breaking the ceiling. But it trades recall and does
**not** improve the deployable aggregate enrichment — **uniform B5 remains the production
choice**; the frequency prior is an optional precision-first mode. Population priors are a
bounded refinement, not a ceiling-breaker (consistent with #93).

## Verification & disk safety

galaxy ARM64; RAM-only (`/dev/shm`, 49 G free; root disk 98% — no disk writes). Catalog cached
for reruns; bisect-indexed lift. HPRC data from the public S3 bucket (no egress fee).
