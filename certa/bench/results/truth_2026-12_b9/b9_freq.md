# B9 exploration — population haplotype-frequency priors for the copy-level EM

**Date:** 2026-12-01. **Step:** new accuracy avenue (user-directed exploration).
**Code:** [`../../b9_freq.py`](../../b9_freq.py). Output: [`b9_out.txt`](b9_out.txt).

## Question

The per-read copy-identity ceiling (Limit 6) is information-theoretic: a short read
identical across copies carries no diagnostic signal. Can a **population
haplotype-frequency prior** improve assignment — and does it break the ceiling?

## Model — Bayesian (Dirichlet-prior) copy-level EM

The B5 EM (`b5_em.py`) initializes copy weights **uniform** and learns them from the
sample (frequentist M-step). A population prior regularizes the weights toward known
haplotype frequencies `f_i`:

```
weights_i = (n_i + α·f_i) / (N + α)
```

(`n_i` = expected reads assigned to copy `i`; `α` = prior pseudo-count strength; scoring
otherwise identical to B5). `b9_freq.py::em(..., freq_prior, alpha)` implements this.

**What it can / cannot do.** For a read with an *informative* likelihood (spans diagnostic
sites) the posterior is likelihood-dominated — the prior barely changes the call. For a
*likelihood-flat* read (identical across copies — the fundamentally ambiguous class) the
posterior **equals the prior**, so the MAP call becomes the most frequent copy. This raises
expected accuracy from ~`1/K` (uniform tie) to `f_max` — the **Bayes-optimal guess**. It adds
**no information**: `f_max` is an upper bound, so the identifiability ceiling is **not
broken**; the prior only realizes the best available guess.

**Gain bound.** `Δaccuracy ≤ (f_max − 1/K) × (ambiguous-read fraction)`. The gain is largest
when frequencies are skewed and reads are ambiguous, and matters most at **shallow coverage**,
where the sample cannot learn reliable weights (the FixItFelix regime, #86).

## Synthetic benchmark (Windows x64 + galaxy ARM64, identical)

| locus | uniform EM | frequency-prior EM | bound |
|---|---|---|---|
| fully ambiguous (3 identical copies, f=[0.1,0.2,0.7]) | 0.100 | **0.700** | f_max = 0.700 (ceiling intact ✓) |
| diagnostic (3 distinct copies) | 1.000 | 1.000 | prior does not hurt |
| mixed (partial ambiguity) | 0.809 | 0.899 | gain scales with ambiguous fraction |

The frequency prior achieves the Bayes-optimal bound on ambiguous reads (0.700 = f_max),
leaves informative reads unchanged, and gives an intermediate gain where ambiguity is partial.

## Prior art — the frequency-prior missing-copy EM is LIKELY NOVEL

- **Locityper** (Proksch et al., *Nat Genet* 2025, DOI 10.1038/s41588-025-02362-4) genotypes
  *known* haplotypes from a reference panel by alignment + read-depth likelihood, explicitly
  using **equal priors** ("Bayes' theorem with equal priors"); it selects the best two existing
  haplotypes and predicts missing genes only via padded panel haplotypes. It does **not** use
  population-frequency priors and is not a missing-copy aggregate EM. Its accuracy is limited by
  panel completeness (33% of haplotypes lack a good LOO representative).
- **Parascopy** (Prodanov & Bansal, *Nat. Commun.* 13:3221, 2022,
  DOI 10.1038/s41467-022-30930-3) — aggregate paralog copy-number + PSV calling with a
  total-copy constraint; not a frequency-prior per-read assignment.
- **Paraphase** (PacBio) — HiFi *long-read* paralog haplotypes (different modality).
- GATK/FreeBayes use population allele-frequency priors for *variant* calling, not paralog
  copy assignment / missing-copy detection.

**Verdict:** a population-frequency (Dirichlet) prior on the **missing-copy aggregate EM** —
weighting catalog + phantom copies by population haplotype frequency to make Bayes-optimal
calls on ambiguous reads — is not embodied by these tools. **LIKELY NOVEL**, positioned against
Locityper (equal priors, known haplotypes) and Parascopy (CN constraint). The *principle*
(posterior = prior when likelihood is flat) is standard Bayes; the contribution is the
quantified gain bound + the missing-copy EM application + the ceiling-invariance statement.

## Real-data feasibility (honest)

A real test needs population haplotype frequencies at the 69 phantom loci. **No HPRC haplotype
FASTAs are on galaxy** (only gnomAD chr21 sites for WES annotation; `/dev/shm` 50 G free). The
path forward:
1. Download a set of HPRC haplotype assemblies (HPRC2; ~3 GB each — a handful fit in RAM).
2. Lift their segmental duplications to GRCh38 (the B4 chain machinery) and count, per phantom
   locus, how many haplotypes carry each copy → empirical `f_i`.
3. Run `b9_freq.em` on the B5 catalog cache with `freq_prior = f_i`, `α` swept; measure
   precision/recall/enrichment vs the uniform B5 EM on HG002/HG005.

**Expected real-data gain is modest:** the B5 EM already learns weights from the sample, so at
adequate coverage the learned weights ≈ sample frequencies; the population prior mainly helps
the shallow-coverage / few-read loci (FixItFelix). It will **not** lift the per-read precision
ceiling for fully-identical reads beyond `f_max`.

## Conclusion

Population haplotype-frequency priors are a **legitimate, bounded improvement**: they make
Bayes-optimal guesses on ambiguous reads (gain up to `f_max − 1/K` on the ambiguous fraction),
do not hurt informative reads, and **do not break** the Limit-6 information-theoretic ceiling.
Worth pursuing as a shallow-coverage regularizer for the missing-copy EM; the deployable
aggregate-enrichment signal (B8) and the broad paralog-ambiguity MAPQ posterior (Pillar A)
remain the primary accuracy levers. A real-data validation requires HPRC haplotype frequencies
(not currently on the lab hosts).

## Verification & disk safety

Synthetic benchmark run on Windows x64 and galaxy ARM64 (identical); RAM-only, no disk writes.
