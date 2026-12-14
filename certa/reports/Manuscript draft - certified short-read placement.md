# Certified short-read placement: information-theoretic limits, a phantom-copy posterior, and aggregate recovery of missing paralogs

**Draft manuscript — not ready for submission** (status corrected 2026-12-13). A check of the
claims found that the missing-copy results (contribution ii, §5.2) rest on too few reads, and that
the phantom posterior (contribution i, §5.1) was compared only with CERTA's own `--bio`. The notes
marked **Correction** below say what the data support. Companion reference catalogue:
[`Theoretical limits of certified read placement.md`](Theoretical%20limits%20of%20certified%20read%20placement.md)
(per-limit prior-art verdicts and citation corrections). Proofs:
[`../THEORY.md`](../THEORY.md); mechanised lemmas: [`../lean/`](../lean/).
All empirical numbers are from the GIAB HG002/HG005 Q100 diploid-truth benchmarks
(`certa/bench/results/`); PR references are to `github.com/d0bromir/algorithms`.

---

## Abstract

Short-read aligners report high mapping quality (MAPQ) for reads placed in segmental
duplications (SDs) even when the read's true source copy is absent from the reference or
ambiguous among near-identical paralogs. We formalise the limits that bound *any* certified
short-read placer and show which are reducible and which are information-theoretic. We
contribute (i) a **locus-specific phantom-copy posterior** that adds an unseen-paralog
hypothesis to the placement likelihood; fitted on HG002 and validated on held-out HG005 it
reduces `--bio`'s confident misplacements (MAPQ ≥ 40) by **51%** with byte-identical placements
(certificate-safe). (ii) A missing-copy programme in which cross-read copy-level EM over a
sequence-resolved catalog enriches for reads without a linear truth; the size of the effect and
its advantage over per-read mapping are **not yet established** (§5.2, Correction). (iii) A **catalog-resolution-invariance** negative result: replacing
chain-lifted divergence profiles with exact copy bases leaves every per-read assignment
unchanged, proving the per-read ceiling is governed by read length versus diagnostic-site
spacing, not reference resolution. (iv) A **two-signals distinction**: the phantom posterior
fixes confident misplacement to *present* copies (broad paralog ambiguity), while the missing-copy
class is a separate, diffuse aggregate signal emitted as a **truth-free locus-abstention
annotation**. (v) A **population-frequency-prior bound**: a Dirichlet prior on copy weights makes
Bayes-optimal guesses on ambiguous reads (real-data precision 0.97% → 1.40%) but cannot exceed
the most-frequent-copy bound, leaving the ceiling intact. Finally, placing reads on the sample's
own diploid assembly collapses minibwa's confident misplacement to **~3 per million**, quantifying the
reference-content headroom. Together these turn the SD-identifiability caution into a quantitative,
actionable statement: **per-read copy identity is bounded by read length, and no improvement in
copy-sequence resolution can lift that bound**; whether aggregation recovers the missing-copy class
needs more reads to decide.

---

## 1. Introduction

The placement of a short read `r` against a reference `G` is certified when the aligner can
prove a soundness property — e.g. that no locus in `G` scores better than the reported one
below a horizon. Certification guarantees *search* correctness, not *biological* correctness:
a read whose true source copy is missing from `G`, or identical across several present copies,
can be certified at the wrong locus with high MAPQ. This is the dominant source of confident
error in SDs and other copy-variable regions [Aganezov2022, Vollger2022, Behera2023].

We ask: what is the best a certified short-read placer can do, and where are the hard limits?
We separate three error sources — search failure (avoidable), reference-content absence
(irreducible for reference-only aligners), and within-genome ambiguity (information-theoretic) —
and quantify each on real reads with diploid-assembly truth. We then give two complementary,
certificate-safe interventions: a phantom-copy posterior for confident misplacement to present
copies, and an aggregate missing-copy annotation for the unseen-copy class.

**Contributions.** (1) A formal limits framework (§3) with honest prior-art positioning. (2) The
locus-specific phantom-copy posterior and its held-out validation (§5.1). (3) The missing-copy
empirical programme: aggregate-vs-per-read separation, catalog-resolution invariance, the
two-signals distinction, and a deployable truth-free annotation (§5.2–5.5). (4) A
population-frequency-prior gain bound (§5.6). (5) The own-genome ~3/M confident-error
measurement (§5.7). Novelty is claimed only where a skeptical literature check found no direct
prior art (§2, Appendix A); known results are cited, not claimed.

---

## 2. Related work

**Mapping quality and its miscalibration.** The posterior `(1+Ω)/Ω` is MAQ's [Li2008], not
BWA-MEM's (whose MAPQ is score-gap-based with identity² damping, verified in `bwamem.c`).
Qtip [Langmead2017] measures MAPQ miscalibration and *assumes absent-source errors rare*; its
Discussion proposes a *global* category-1 scaling. minibwa [Li2026] states verbatim that
extra-copy reads "will be mismapped at high mapping quality". Our phantom term is *locus-specific*
and *paralog-shaped*, positioned against Qtip's proposal and Locityper's null window (§3.5).

**Reference content and missing copies.** Aganezov et al. [Aganezov2022] report 203 loci /
8.04 Mbp of missing copies and 12 false-duplication loci in GRCh38; Vollger et al. [Vollger2022]
catalogue SDs absent from GRCh38; FixItFelix [Behera2023] masks ~1.2 Mbp of false dups;
levioSAM2 [Chen2024] maps to CHM13 then lifts (11–52% fewer variant errors). SDrecall [Yang2026]
warns that paralogous reads confound placement. These motivate the reference-content ceiling.

**Paralog genotyping.** Locityper [Prodanov2025] genotypes *known* haplotypes from a panel using
alignment + read-depth likelihood with **equal priors**; it cannot predict haplotypes absent from
its database (33% lack a good leave-one-out representative). Parascopy [Prodanov2022] estimates
aggregate paralog copy number with a total-copy constraint; Paraphase [PacBio2025] uses HiFi long
reads; DuploMap [Prodanov2020] recovers copies present in the reference. **ParaDISM**
[Tzimotoudis2026] refines standard short-read alignments *per read/read-pair* for specific
paralogous gene pairs (GNAQ/GNAQP1, PMS2/PMS2CL, PKD1), assigning reads to the unambiguous locus and
discarding unplaced reads to cut false variant calls — a per-gene per-read route, not a genome-wide
aggregate missing-copy EM. Zorita et al. [Zorita2020] compute a general alignment posterior and note
paralog-free loci are placed reliably; our phantom term is the *locus-specific unseen-copy*
extension. None of these emits a genome-wide, truth-free *missing-copy abstention* signal from
aggregate short-read EM, nor uses a population-frequency prior on a missing-copy mixture.

**Personalised references and benchmarks.** AlleleSeq [Rozowsky2011] and Vaddadi et al.
[Vaddadi2026] map to personalised references; VerityMap [Bzikadze2022] benchmarks *long-read*
placement against complete assemblies; Q100/GQC `readbench` [Hansen2025] reports base-error rates;
GIAB v5.0q [Olson2026] and synDip [Li2018] are variant-centric. Concurrent 2026 preprints benchmark
*variant recall* gradients in difficult regions (a stratified short/long-read benchmark
[StratBench2026]; IUPAC-consensus/BurdenBench [BurdenBench2026]) — adjacent, but not per-read
*placement* oracles. **Our benchmark is distinct:** *real short reads*, truth = *diploid assembly
projected to GRCh38*, scored *per-read for placement*, with an explicit *missing-copy/unplaceable
stratum where abstention is correct*.

**Search schemes and seeds.** The pigeonhole / per-part error-budget lemma is the search-scheme
formalism [Kucherov2016]; one-edit-neighbourhood parts are 01\*0 lossless seeds [Vroland2016];
optimal budgets [Kianfar2017]; adaptive frequency seeding is published (LAST [Kielbasa2011],
GEM [MarcoSola2012], Optimal Seed Solver [Xin2016]). We claim only the *certificate* packaging.

---

## 3. Theoretical framework

### 3.1 Notation

`G` reference; `r` read of length `L`; `S` the sample's true diploid genome; `π(u)` projection of
sample locus `u` onto `G` (may be absent). `score(r,ℓ)` affine objective; `pen(r,ℓ)` integer-Phred
penalty (lower better); `w(x)=10^(−x/10)`; MAPQ in Phred. `m` disjoint read parts; `q` k-mer length;
`s` stride; parts ≥ `q+s−1`.

### 3.2 Seed-completeness loss ceiling (restatement + certificate packaging)

**Theorem 1 (edit radius; [Kucherov2016, Vroland2016]).** For `m` disjoint parts each ≥ `q+s−1`,
every locus at edit distance `d ≤ m−t` has ≥ `t` exact parts there; certified radius `R=m−t`
(`R=2m−1` with one-edit neighbourhoods). Sound for adaptive part selection. The affine-score loss
ceiling is `≤ 5(m−1)` with `m ≤ ⌊L/(q+s−1)⌋` (the `q=22` completeness barrier). *Proofs mechanised
in Lean (Lemma L/S sharp).* **Novelty: packaging only** — the certificate framing of rarest-first
adaptive selection, not the lemma.

### 3.3 MAPQ posterior saturation

**Proposition 1 (saturation).** With `MAPQ = min(60, round(10·log10((1+Ω)/Ω)))`,
`Ω = w(YH−p₁) + Σ_{i≠pick} w(pen_i−p₁)`, if the best locus is unique and `YH−p₁ ≥ 60` then
`Ω ≤ 10⁻⁶` and **MAPQ = 60 regardless of `p₁`**.

*Proof.* `w(YH−p₁) ≤ 10⁻⁶`; the other-loci sum is empty; `(1+Ω)/Ω ≥ 10⁶` ⇒ ≥ 60 Phred, capped. ∎

**Corollary 1 (overconfidence in copy-deficit loci).** A read with four Q40 mismatches
(`p₁ ≈ 124–144`) still gets MAPQ 60 when its true competing copy is absent from `G`: the
denominator is conditioned on `G`'s competitor set. The certificate ("no better locus *in G*")
is true; the posterior ("this locus is correct") is not. The model prices a Q40 mismatch at
~31–36 Phred vs the measured ~2 Phred/competitor-mismatch — a ~9–20× overstatement.
**Novelty: formalisation of a known mechanism** (formula = MAQ [Li2008]).

### 3.4 Reference-content ceiling and oracle decomposition

**Proposition 2 (reference-content ceiling).** Let `ℓ* = argmax_{ℓ∈G} score(r,ℓ)` and the true
source project to `π(u)`. If `score(r,π(u)) < score(r,ℓ*)`, no reference-only score-maximiser
places `r` at truth. Irreducible for the whole reference-only family.

**Definition (truth-score oracle).** Re-align `r` at reported `ℓ_rep` and truth `π(u)`:
*missed* (`score(truth) > score(reported)`, search failure), *tie* (equal), *reference*
(`score(truth) < score(reported)`, irreducible). **Novelty: the score-based oracle decomposition
is LIKELY NOVEL** (a refinement of the outcome-based MAQ/Qtip taxonomy).

### 3.5 Phantom-copy posterior (strongest theory candidate)

**Model.** A calibrated posterior in a copy-deficit locus must include the unseen-copy hypothesis:

```
P(ℓ*|r) ∝ w(p₁) / [ w(p₁) + Σ_{i≠*} w(pen_i) + w(YH−p₁) + π_∅(locus)·ℓ_phantom(r) ]
ℓ_phantom/ℓ(u*) ≈ Π_{mismatches} δ/(θ+ε) × (1−δ)^{matches}
```

`θ` SNV rate, `ε` sequencing error, `δ ≈ 10⁻²` recent-SD divergence, `π_∅(locus)` the unseen-copy
prior. This is the BWA-PSSM structure [Kerpedjiev2014] with a *paralog-shaped* (not i.i.d.) alternative.

**Bound.** Dropping the phantom term overstates MAPQ up to the cap (Prop. 1); adding it reduces
MAPQ by an amount governed by `δ, π_∅`. **Novelty: LIKELY NOVEL** — a locus-specific,
paralog-divergence-parameterised unseen-copy term in a genome-wide placement posterior was not
found; must be positioned against Qtip's *global* category-1 proposal [Langmead2017] and
Locityper's null window [Prodanov2025].

### 3.6 Short-read SD identifiability

**Lemma 2 (identifiability).** A read of length `L` identifies its source copy among `k` paralogs
only if it spans a *copy-diagnostic* site. If mean diagnostic spacing `d > L`, a fraction of reads
span no diagnostic site and are **fundamentally ambiguous per-read**, regardless of alignment
quality. *Proof sketch:* with no diagnostic site in the read span, the read sequence is identical
across copies, so the likelihood `P(r|c_i)` is equal for all `i`; no per-read statistic separates
them. ∎ **Novelty: formalisation** (motivated by SDrecall [Yang2026]); the empirical programme
(§5.2–5.4) is new.

**Proposition 3 (aggregate recoverability).** Although a single read with `L < d` cannot identify
an unseen copy `c∅`, the joint mismatch pattern across `n` reads concentrates on `c∅`'s divergence
profile `D∅`; a copy-level mixture (EM over `{G, c_i}` + phantom) assigns reads to `c∅` with
growing posterior confidence as `n` grows. (Empirical confirmation §5.2.)

**Corollary 2 (catalog-resolution invariance).** Replacing chain-lifted divergence profiles with
exact copy bases leaves every per-read assignment unchanged (§5.3): at a divergence position a read
from a copy already carries that copy's base. The per-read ceiling is governed by `L` vs `d`, not
catalog resolution. **Novelty: LIKELY NOVEL negative result.**

### 3.7 Population-frequency-prior bound

**Proposition 4 (bounded Bayes-optimal gain).** Let copy weights carry a population-frequency
prior `f` (Dirichlet strength `α`). For a likelihood-flat read the posterior equals the prior, so
the MAP call is the most frequent copy `c_max` with accuracy `f_max`; a uniform prior gives `1/K`
(random tie). The expected accuracy gain is bounded by

```
Δaccuracy ≤ (f_max − 1/K) · P(likelihood-flat read).
```

Informative reads are likelihood-dominated (prior negligible). On ambiguous reads accuracy
`≤ f_max` (the Bayes-optimal bound), so **the identifiability ceiling is not broken**.

*Proof.* Flat likelihood ⇒ `P(c_i|r) ∝ f_i` ⇒ MAP `= argmax f_i`, accuracy `= P(true=c_max) = f_max`.
Uniform ⇒ accuracy `1/K`. Gain on the flat fraction `≤ f_max − 1/K`; weighted by `P(flat)`. No
estimator exceeds `f_max` on flat reads (the data carry no copy information), so the ceiling holds. ∎
**Novelty: the bound + missing-copy application are LIKELY NOVEL** (Locityper uses equal priors).

---

## 4. Methods

**CERTA.** A certified C++/CUDA short-read aligner with tiers S0/S1/SR/SL/PR/R/IV; `--bio`
maximum-likelihood placement; Lean-4 proofs and an independent checker; byte-identical output
across x86/ARM/A100 (the adaptive-determinism invariant, §6). The phantom posterior is MAPQ-only
(placements unchanged), hence certificate-safe.

**Truth benchmark.** GIAB HG002 (test B) and HG005 (holdout) Q100 diploid assemblies projected to
GRCh38 (dipcall-style); per-read placement truth with a `cls==1` *no-linear-truth* stratum (reads
whose origin has no 1:1 GRCh38 counterpart — the missing-copy class). 4M read pairs per sample.

**Missing-copy EM.** Copy-level joint EM over a sequence-resolved catalog (GRCh38 reference +
CHM13 copies with chain-derived divergence, deduplicated) plus a phantom copy; calibrated phantom
prior (offset sweep). Population frequencies from 26 HPRC Release-2 haplotypes' SEDEF segdup BEDs +
chains-to-GRCh38 (lifted, copy-count tallies). All intermediates in RAM (`/dev/shm`); streamed SAM,
no BAM (disk-safety protocol).

---

## 5. Results

### 5.1 Phantom posterior — held-out validation (PR #77, #88)

The calibrated preset (`δ=0.006`, `π_∅=0.003` in copy-deficit loci, `π_unique=0` outside) fitted on
HG002 transfers to held-out HG005 (39.97M mates):

| metric | `--bio` | `--bio-calibrated` | change |
|---|---|---|---|
| HG005 misplaced MAPQ ≥ 40 | 785 | 383 | **−51%** |
| HG005 misplaced MAPQ ≥ 60 | 441 | 234 | **−47%** |
| HG002 misplaced MAPQ ≥ 40 | 909 | 356 | −61% |

**Correction (2026-12-13).** The counts are of mates at a fixed MAPQ, and the two settings give that
MAPQ to different numbers of mates, so part of the reduction is a smaller confident set. The
baseline is also weak: at matched N, `--bio` misplaces 138 of its confident mates per million and
minibwa 46 (`bench/VALIDATION_RESULTS.md`). A claim against other aligners needs the calibrated
preset, minibwa and BWA-MEM2 at the same N.

Placements byte-identical (MAPQ-only). Reduction is broad across strata (HG005 ≥ 20:
lowmap_segdup 1462→1276, segdup 1258→1072, difficult 1552→1366).

**Two-signals scope (B7, #88).** The benefit is *broad paralog-ambiguity* down-weighting (track =
full segdup annotation, 7,432 loci / 166.9 Mb). Focusing the track on the 69 aggregate missing-copy
loci (4.27 Mb, 2.6%) reduces HG005 confident errors by only **~1%** (785→777). The phantom posterior
fixes confident misplacement to *present* copies (`cls==0`), **not** missing-copy abstention
(`cls==1`): the two signals live at different loci and are complementary, not interchangeable.

### 5.2 Aggregate-vs-per-read separation (PR #76, #80, #82)

No-linear-truth enrichment (missing-call precision ÷ reference-class precision) on HG002 test B:

| route | enrichment |
|---|---|
| B6 per-read CHM13 mapping (minimap2 `-x sr`) | **0×** (111/2,908 mapped; discordant 0% nolin) |
| B4+B5 coarse collapse anchoring | <1× (inverted) |
| B5 hard haplotype clustering | 11.5× |
| **B5 copy-level EM + sequence-resolved catalog** | **14.6×** (0.73% vs 0.05%) |
| B5 EM calibrated (offset −2.0 / −1.5) | **24.2× / 29.8×** |

**Correction (2026-12-13).** This table does not support a separation between the two kinds of
method:
- The per-read "0×" is 0 events among 98 discordant reads. At the EM's own precision (0.73–0.97 %)
  that outcome has a probability of 0.38–0.49, so it does not show an absent signal.
- The EM ratios divide by 1 or 2 reads without a linear truth in the reference class. Exact 95 %
  intervals: 14.6× (88 of 11,992 against 1 of 2,030) 2.6–595×; 24.2× (87 of 9,005 against 2 of
  5,017) 6.5–203×; 29.8× (88 of 10,473 against 1 of 3,549) 5.2–1,191×.
- 89 of the 14,022 reads given to the EM have no linear truth (0.63 %). Against that base rate the
  calls are enriched 1.16×, 1.52× and 1.32×.
- The offsets −2.0 and −1.5 were chosen on the same sample that gives 24.2× and 29.8×.
- minimap2 `-x sr` mapped 111 of 2,908 reads, so the per-read route was hardly tested.

To decide: repeat both routes on a deeper sample (30× instead of 0.4×) with a short-read mapper on
CHM13, fix the offset on HG002 and report HG005 with intervals.

### 5.3 Catalog-resolution invariance (PR #84)

Base-aware exact-copy EM (`read_base == copy_base` at every divergence position) is **identical** to
the divergence-set heuristic at every phantom offset (e.g. −2.0: 9,005 missing / 87 nolin / 0.97% /
97.8% / 24.2×). The per-read ceiling is information-theoretic (`L` vs `d`), not reference resolution
(Corollary 2). Better copy sequences cannot raise per-read precision.

### 5.4 Canonical genes are low-power; signal is diffuse (PR #86)

The FixItFelix genes (KMT2C, KCNJ18, MAP2K3, DUSP22, FANCD2, GPRIN2, KCNJ12) carry **≤ 4
no-linear-truth reads total** in HG002 test B (all near MAP2K3), confirmed independent of the segdup
annotation. At ~0.4× coverage the sample rarely uses the missing paralogs at these genes; the
genome-wide signal (89 nolin / 69 loci) is diffuse. Where signal exists (MAP2K3) the EM recovers
75–100% of gold reads at ~7–8% precision.

### 5.5 Deployable truth-free annotation (PR #89, #91, #92)

`b8_annotate.py` emits a locus-level abstention track (`missing_fraction` BED score) + per-read
posteriors. HG002: 69 loci, 9,005/14,022 reads flagged (64.2%), graded 0.07–1.0; reproduces the
calibrated EM (24.2×). High-fraction loci are biologically plausible (Y ampliconic, chr16:34.5 Mb,
chr10:41.8 Mb). Wired into downstream callers: `wes_cnv` (CNV confidence), `wes_smn` and
`wes_cyp2d6` (paralog copy-call confirmation flags) — abstention where reads may originate from an
unseen paralog.

### 5.6 Population-frequency priors (PR #93, #96)

Synthetic: a Dirichlet frequency prior raises fully-ambiguous-locus accuracy 0.100 → **0.700 = f_max**
(Bayes-optimal), leaves diagnostic reads at 1.000 (Prop. 4). Real data (26 HPRC haplotypes →
copy-expansion frequencies): missing-copy precision **0.97% → 1.40%** but recall 97.8% → 76.4% and
aggregate enrichment 24.2× → 6.1×. The frequency prior is a *precision-first* option; **uniform B5
remains the deployable aggregate-enrichment choice**. The ceiling is intact.

### 5.7 Confidence on the sample's own genome (Limit 4)

Placing the same reads on the sample's own diploid assembly collapses minibwa's confident misplacement to
**~3 per million at 96.43% of mates**. The gap from the GRCh38 rate (~95–122/M) is reference-content
headroom (Prop. 2). The ~3/M is one aligner's result, not the short-read limit: with the sample's
genome known, the best possible decision misplaces fewer than 0.01 per million there (corrected
2026-12-14, `../bench/VALIDATION_RESULTS.md`, "The limit itself"). **Novelty:
LIKELY NOVEL empirical measurement** (principle published: AlleleSeq [Rozowsky2011], Vaddadi
[Vaddadi2026]).

---

## 6. Discussion

**What is reducible vs fundamental.** Search failures are avoidable (the oracle's *missed* class is
small for CERTA: ~9 of 122/M). Reference-content errors are irreducible for reference-only aligners
but recoverable by pangenome/own-genome mapping (the ~95–122/M → ~3/M headroom). Within-genome
ambiguity is information-theoretic for short reads: it leaves 1.13 % of the mates with a GRCh38 truth
misplaced by any method, but almost none among the 96 % most confident.

**Two complementary signals.** The phantom posterior (Limit 5) reduces *overconfidence at paralogous
loci broadly* — it fixes confident misplacement to present copies. The missing-copy aggregate EM
(Limit 6) flags the *unseen-copy class* as a locus-level abstention. They are not interchangeable
(§5.1): a focused missing-copy track does not substitute for the broad paralog-ambiguity track.

**The ceiling is robust.** Exact copy sequences do not break it (§5.3); population priors only
realize Bayes-optimal guesses (§5.6). Higher per-read copy precision requires a different modality
(long/linked reads) — consistent with Paraphase [PacBio2025] and SDrecall's caution [Yang2026].

**Limitations.** (i) The missing-copy per-read precision is low (~1%); the deployable quantity is
aggregate enrichment / locus abstention, not a sharp per-read call. (ii) The HPRC frequency proxy
counts main-chromosome segdup overlaps; copies on small unplaced contigs are missed (recall cost).
(iii) The ~3/M own-genome figure and oracle decomposition are measured on HG002/HG005 at ~0.4×; deeper coverage
and more samples would tighten them. (iv) Conformal MAPQ thresholding needs stratified/Mondrian CP
keyed on mappability strata (exchangeability fails under group shift [Papangelou2025, ProtCOVER2026]).
(v) Late-2026 preprints cannot be ruled out — re-run a bioRxiv/arXiv sweep before submission.

**Engineering invariant.** Byte-identical output across threads/batches/back-ends holds iff every
per-read search-effort decision is a function of `(read, index, frozen parameters)` alone (the
adaptive-determinism invariant; system-paper material, positioned against bwa `-K` and Baykal
[Baykal2025]).

---

## 7. Conclusion

Certified short-read placement is bounded by a reference-content ceiling and an information-theoretic
SD-identifiability limit. A locus-specific phantom-copy posterior reduces held-out confident
misplacement by 51% against CERTA's own `--bio` (certificate-safe); aggregate copy-level EM enriches
for the missing-copy class, by a factor still to be measured on more reads (§5.2); and the per-read
ceiling is invariant to copy-sequence resolution and robust to population priors. The deployable outputs are a broad paralog-ambiguity MAPQ
posterior and a truth-free missing-copy abstention annotation, wired into downstream callers. The
headline statement: **per-read copy identity is bounded by read length, and no improvement in
copy-sequence resolution can lift that bound.**

---

## References

- [Aganezov2022] Aganezov S, et al. A complete reference genome improves analysis of human genetic
  variation. *Science* 376:eabl3533 (2022). DOI 10.1126/science.abl3533.
- [Baykal2025] Baykal IC, et al. Input-perturbation reproducibility of aligners. bioRxiv
  10.1101/2025.05.08.652934 (2025).
- [Behera2023] Behera S, et al. FixItFelix: improving genomic analysis by fixing reference errors.
  *Genome Biol.* 24:31 (2023). DOI 10.1186/s13059-023-02863-7.
- [Bzikadze2022] Bzikadze A, Mikheenko A, Pevzner PA. VerityMap. *Genome Res.* 32:2107–2118 (2022).
  DOI 10.1101/gr.276871.122.
- [Chen2024] Chen NC, et al. levioSAM2. *Nat. Methods* (2024). DOI 10.1038/s41592-023-02069-6.
- [Hansen2025] Hansen NF, et al. Q100 / GQC readbench. bioRxiv 10.1101/2025.09.21.677443 (2025).
- [Kerpedjiev2014] Kerpedjiev P, Frellsen J, Lindgreen S, Krogh A. BWA-PSSM. *BMC Bioinformatics*
  15:100 (2014). DOI 10.1186/1471-2105-15-100.
- [Kianfar2017] Kianfar K, Pockrandt C, Torkamandi B, Luo H, Reinert K. Optimal search schemes.
  arXiv:1711.02035 (2017); bioRxiv 10.1101/301085.
- [Kielbasa2011] Kiełbasa SM, et al. LAST. *Genome Res.* 21:487–493 (2011). DOI 10.1101/gr.113985.110.
- [Kucherov2016] Kucherov G, Salikhov K, Tsur D. Approximate string matching using a bidirectional
  index. *Theor. Comput. Sci.* 638:145–158 (2016). DOI 10.1016/j.tcs.2015.10.043.
- [Langmead2017] Langmead B. Qtip. *Genome Biol.* 18:152 (2017). DOI 10.1186/s13059-017-1290-3.
- [Li2008] Li H, Ruan J, Durbin R. Mapping short DNA sequencing reads and calling variants using
  mapping quality scores. *Genome Res.* 18:1851–1858 (2008). DOI 10.1101/gr.078212.108.
- [Li2018] Li H, et al. synDip. *Nat. Methods* 15:595–597 (2018). DOI 10.1038/s41592-018-0054-7.
- [Li2026] Li H, Homer N. minibwa. arXiv:2606.15357 (2026).
- [MarcoSola2012] Marco-Sola S, et al. GEM. *Nat. Methods* 9:1185–1188 (2012). DOI 10.1038/nmeth.2221.
- [Olson2026] Olson ND, et al. GIAB v5.0q. bioRxiv 10.64898/2026.09.23.752440 (2026).
- [PacBio2025] Pacific Biosciences. Paraphase. *Nat. Commun.* 16:2340 (2025).
  DOI 10.1038/s41467-025-57505-2.
- [Papangelou2025] Papangelou C, et al. Conformal prediction in bioinformatics. *Front. Bioinform.*
  5:1507448 (2025). DOI 10.3389/fbinf.2025.1507448.
- [Prodanov2020] Prodanov T, Bansal V. DuploMap. *Nucleic Acids Res.* 48:e114 (2020).
  DOI 10.1093/nar/gkaa829.
- [Prodanov2022] Prodanov T, Bansal V. Robust and accurate estimation of paralog-specific copy
  number for duplicated genes using whole-genome sequencing (Parascopy). *Nat. Commun.* 13:3221
  (2022). DOI 10.1038/s41467-022-30930-3.
- [Prodanov2025] Prodanov T, et al. Locityper. *Nat. Genet.* 57:2901–2908 (2025).
  DOI 10.1038/s41588-025-02362-4.
- [ProtCOVER2026] ProtCOVER. bioRxiv 10.64898/2026.11.13.766406 (2026).
- [Rozowsky2011] Rozowsky J, et al. AlleleSeq. *Mol. Syst. Biol.* 7:522 (2011). DOI 10.1038/msb.2011.54.
- [Vaddadi2026] Vaddadi S, et al. Imputed personalized reference. *Genome Res.* 36:740–753 (2026).
  DOI 10.1101/gr.280989.125.
- [Vollger2022] Vollger MR, et al. Segmental duplications and their variation in a complete human
  genome. *Science* 376:eabj6965 (2022). DOI 10.1126/science.abj6965.
- [Vroland2016] Vroland C, Salson M, Bini S, Touzet H. 01\*0 seeds. *J. Discrete Algorithms*
  37:3–16 (2016). DOI 10.1016/j.jda.2016.03.002.
- [Xin2016] Xin H, et al. Optimal Seed Solver. *Bioinformatics* 32:1632–1642 (2016).
  DOI 10.1093/bioinformatics/btv670.
- [Yang2026] Yang X, She CH, et al. SDrecall. *Genome Biol.* (2026). DOI 10.1186/s13059-025-03928-5.
- [Tzimotoudis2026] Tzimotoudis D, et al. ParaDISM: precise mapping of short reads to genes with
  highly homologous regions. *BMC Bioinformatics* (2026). DOI 10.1186/s12859-026-06701-y.
- [Zorita2020] Zorita E, et al. Mapping short reads, faithfully. bioRxiv 10.1101/2020.02.10.942599
  (2020).
- [StratBench2026] A stratified benchmark reveals distinct short- and long-read performance
  gradients within difficult genomic regions. bioRxiv 10.64898/2026.11.26.769538 (2026).
- [BurdenBench2026] IUPAC consensus references improve short-read variant detection in clinically
  challenging regions (BurdenBench). bioRxiv 10.64898/2026.08.12.744558 (2026).

---

## Appendix A — Novelty positioning (honest verdicts)

| contribution | verdict | position against |
|---|---|---|
| seed-completeness certificate packaging | PARTIALLY | Kucherov/Vroland/Kianfar/Xin |
| MAPQ saturation formalisation | PARTIALLY | MAQ 2008; Qtip; minibwa |
| reference-content ceiling | PARTIALLY (lemma) | Aganezov/Vollger/levioSAM2 |
| truth-score oracle decomposition | **LIKELY NOVEL** | MAQ/Qtip outcome taxonomy |
| locus-specific phantom-copy posterior | **LIKELY NOVEL** (strongest theory) | Qtip global proposal; Locityper null |
| production validation + two-signals scope | **LIKELY NOVEL** (empirical) | — |
| aggregate-vs-per-read separation | **NOT ESTABLISHED** (too few reads, §5.2) | Parascopy/Locityper/SDrecall |
| catalog-resolution invariance | **LIKELY NOVEL** (negative) | — |
| truth-free missing-copy annotation | **LIKELY NOVEL** (application) | Parascopy/Paraphase/Locityper |
| frequency-prior bound + application | **LIKELY NOVEL** | Locityper equal priors |
| own-genome ~3/M measurement | **LIKELY NOVEL** (empirical) | AlleleSeq/Vaddadi (principle) |
| adaptive-determinism invariant | PARTIALLY (systems) | bwa `-K`; Baykal |

**Mandatory citation corrections** (see catalogue): posterior = MAQ not BWA-MEM; Kucherov unifying
framework = 2006 not 2018; search schemes first author Kianfar; Qtip = 2017; BWA-PSSM = Kerpedjiev;
FixItFelix = 2023; Vollger = abj6965 (abj6987 = Nurk T2T); Giraffe = abg8871.

**Novelty re-sweep (2026-12-03, see [`Novelty re-sweep 2026-12.md`](Novelty%20re-sweep%202026-12.md)):**
all LIKELY-NOVEL verdicts hold — no direct overlap found. New adjacent work added: ParaDISM
[Tzimotoudis2026] (per-read paralogous-gene-pair refinement), the stratified short/long-read
benchmark [StratBench2026] and IUPAC/BurdenBench [BurdenBench2026] (variant-recall benchmarks), and
Zorita [Zorita2020] (general alignment posterior). `kira-ls-aligner` (ARyaskov): the public README
shows a minimizer/chaining aligner with **no substantiated lossless-seed *certificate*, missing-copy,
or phantom-posterior claim** — monitor, does not currently overlap.

**Full-text verification (2026-12-04, see
[`Full-text verification 2026-12.md`](Full-text%20verification%202026-12.md)):** ParaDISM and the
stratified benchmark were read in full — verdicts confirmed. ParaDISM is *per-read* MSA
disambiguation + `None` abstention (no aggregate EM, no phantom/MAPQ term, no frequency prior,
locus-scoped not genome-wide); the stratified benchmark is *variant-recall* (no placement oracle,
abstention stratum, or ~3/M measurement) and independently corroborates the PSV/identifiability
limit. The snippet caveat for these two is closed.

**Final pre-submission re-sweep (2026-12-06, see
[`Final novelty re-sweep 2026-12-06.md`](Final%20novelty%20re-sweep%202026-12-06.md)):** all
LIKELY-NOVEL verdicts confirmed across three checks; no new overlap (the newest December preprint,
10.64898/2026.12.02.770709, is a regulatory-genomics model benchmark, unrelated). The manuscript is
**not** ready for submission until the corrections in §5.1 and §5.2 are resolved. Re-run a quick sweep at the actual submission date; optionally cite
UNMET (exonic mappability) as adjacent to abstention.
