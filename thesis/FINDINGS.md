# PhD findings inventory (as of 2026-12-28)

Thesis: "Компютърна обработка на биологични последователности" (Computer processing of
biological sequences), Burgas State University "Prof. Dr. Assen Zlatarov", Department of
Computer Systems and Technologies. Supervisors: Prof. Stanislav Simeonov, Assoc. Prof.
Veselin Georgiev.

This file is a thesis-level inventory across all projects. It complements, and does not
replace:

- [`certa/FINDINGS.md`](../certa/FINDINGS.md) and [`certa/THEORY.md`](../certa/THEORY.md) —
  the CERTA-specific record and proofs;
- [`SWOT_ANALYSIS.md`](../SWOT_ANALYSIS.md) and [`RESEARCH_ROADMAP.md`](../RESEARCH_ROADMAP.md);
- the verification reports in the local dissertation folder
  `Публикации/Дисертация/` (outside this repository): `certa-proverka/doklad.md`
  (CERTA and confidence-model verification), `granici/doklad.md` (theoretical limits),
  `otvoreni-problemi.md` (open problems А/Б/В/Г), `glava-1-obzor/plan.md` (contribution
  map, accepted 2026-12-12), and the pre-registered rules `pravilo_*.md`.

Every number below was re-checked against those reports on 2026-12-28. Where two
measurement versions exist, both are given with their dates. The task plan that follows
from this inventory is in [`PLAN.md`](PLAN.md).

---

## 1. Scientifically significant problems found

### 1.1 No per-read guarantee in production read mapping (contribution П1)

Production mappers (BWA-MEM2, minimap2, Bowtie 2, strobealign, minibwa) return a position
and a MAPQ that are products of heuristics. No per-read guarantee exists, and a wrong
position propagates silently into variant calling. Exact mappers (GEM, Yara, Columba)
guarantee optimality only up to a fixed error count and do not handle clipped alignments.

### 1.2 MAPQ is miscalibrated in repeats — for every program (П2)

Quantified with complete truth on HG005 (new truth, PR #136): among the most confident
reads, minibwa as distributed misplaces **646.8 per million at the 99.75 % threshold**
(198.1 / 53.2 / 52.7 at 99.29 / 98 / 95 %). The old truth gave 208.0 / 79.9 / 37.4 / 37.4
and **understated every program's errors**: it omitted 671,000 HG005 reads, many in
segmental duplications.

Why naive fixes fail: training a recalibrator only on real reads suffers label-selection
bias — only 2–3 % of real MAPQ-0 reads have a known true position, against ~45 % of
simulated ones.

### 1.3 The field compares aligners to each other, never to the best possible (П7)

An exact Bayes ceiling was proved and computed (`granici/skriptove/bayes_ceiling.cpp`):
with the person's genome known, **98.870 %** of simulated and **98.860 %** of real HG002
read pairs (1.8 M) can be placed correctly, against CERTA 97.841 / 97.808, BWA-MEM2
97.825 / 97.807, minibwa 97.812 / 97.790, minimap2 97.779 / 97.764. Decomposition of
CERTA's errors (simulated reads): **52 % unavoidable for any program, 2 % search
failures, 46 % because GRCh38 differs from the person's genome.** Consequence: better
search can no longer buy meaningful accuracy; only knowledge of the individual's genome
can.

### 1.4 Secondary discoveries (each independently publishable as an observation)

1. **Truth itself is alignment-dependent outside GIAB-verified regions.** Two alignments
   of the *same* assembled HG002 genome place 0.04 % of reads differently inside verified
   regions but **21 % outside them**. 94.6 % of reads (inside verified regions) carry only
   16 % of the minibwa–ceiling gap; the other 5.4 % carry 84 % (segmental duplications
   44 %, centromeres 23 %, unplaced GRCh38 pieces 8 %, chrY 6 %, other 3 %). The solid
   part of the gap is 0.18 pp vs minibwa and 0.17 pp vs CERTA; the 1.05 pp total must not
   be cited alone.
2. **GRCh38 is mathematically "easier" than a real genome** because it lacks copies that
   real genomes have — the formal reason all mappers are overconfident (D/N ceiling
   argument, `granici/doklad.md`).
3. **Tie-breaking order is a confounder.** Part of CERTA's apparent advantage came from
   leftmost-position ties; the chromosome-first order (PR #130) removed it.
4. **Benchmark hygiene is a real error source.** A forgotten `tail -f /dev/null` wait
   loop, combined with uutils' inotify-based `tail`, woke thousands of times per second
   on the timed runs' cores and slowed minibwa by 15 % (47 % of its involuntary context
   switches); `/dev/shm` scratch and huge-page compaction added further distortions.
   Guards are now in `certa/bench/final_bench.sh` (REVISION_NOTES, 2026-12-27).
5. **An independent checker found a real soundness bug** in the pair certificate: an
   anchor whose narrowed band held no pair above threshold bounded only that band, so
   `XS` could understate the best alternative pair. Fixed in PR #151 (`9f2e0c2`,
   2026-12-26); on 2 M HG005 pairs only two records change.
6. **Qtip optimizes a different objective than the one that matters here.** It reduces
   MAPQ mean-squared error (−17 %, works as designed) but worsens the top-confidence
   ranking. Calibration-to-MSE ≠ calibration-to-ranking.
7. **No proven lower bound on aligner throughput is known.** SETH-based bounds
   (Backurs–Indyk 2015; Abboud et al. 2014) are worst-case for edit distance / local
   alignment and do not bound mapping speed on similar strings; "we reached the speed
   limit" cannot be claimed.

---

## 2. What was attempted, verified state, expected outcome

### П1 — CERTA: per-read alignment certificates (thesis core, scientific)

**Attempt.** The rare-seed argument transferred to BWA-MEM scoring; a per-read proven
radius; certificates for pairs and intervals; an independent checker that recomputes
full dynamic programming over the whole reference without CERTA code; Lean 4 lemmas;
mutation testing.

**Verified.**
- 95.38 % of the 889 M HG002 reads certified (`certa/FINDINGS.md`).
- 161,318 independent claims checked, 0 violations (10 random genomes, half from real
  chr21 segments).
- Mutation suite: 141 mutants at the December verification (133 killed, 8 equivalent);
  the suite has since grown (`certa/THEORY.md` lists 271).
- Speed vs exact mappers (October version, most-certifying mode): 2.2–4.6× faster than
  Columba, 17–25× faster than Yara, including clipped alignments.
- Speed vs minibwa, current main (re-run 2026-12-27, `certa/paper/REVISION_NOTES.md`):
  paired **fallback** pipeline 1.32× (a2) / 1.24× (galaxy) — now the fastest CPU
  configuration; paired interval mode 1.22× (a2). Earlier December measurement
  (`certa-proverka/doklad.md`): paired 1.39× wall / 1.15× CPU; single-end 2.24× wall
  (18.5 s vs 41.6 s) / 1.62× CPU. **The paper still quotes the October 1.80–2.14× and
  must be reconciled to one version (open problem Б5).**
- Certificate fields added to the confidence model on top of *another* aligner (minibwa)
  reduce confident errors by 8–37 % at three of the four thresholds, on three genomes.
  No proven benefit at 99.75 % or inside duplications.

**Claim limits.** CERTA is **not** more accurate than minibwa in any meaningful sense:
+0.018 pp [0.012; 0.025] on real reads, no difference vs BWA-MEM2; inside duplications
minibwa is better (46,590 vs 51,583 wrong per million at equal confident counts).

**Expected outcome.** Thesis core contribution; paper in revision (`certa/paper/main.pdf`,
14 pp + 3 pp supplement, re-run on current main). Outstanding: human proof review (Б1),
Lean formalization of theorems L, P, V (Б2 — only lemmas are formalized today), claim
wording (Б4), one speed/accuracy version (Б5), prior-art sweep (Б8).

### П2 — Aligner-agnostic calibrated confidence (second scientific result)

**Attempt.** Gradient-boosted trees on features from both mates, trained across people,
with T2T-CHM13 as a second genome; applied to any aligner's output without modifying it.
Pre-registered six-criterion rule (`pravilo_P2_2026-12-26.md`) uploaded before training;
trained on HG002 (simulated + real reads), evaluated on 30.8 M HG005 reads with known
positions; models frozen; both directions HG002↔HG005; third, unseen individual PAN027.

**Verified.**
- With T2T: **2.5–8.9× fewer confident errors than minibwa on HG005 and 2.0–5.8× on
  HG002, significant at all four thresholds in both directions** — the claim that may
  enter the thesis. Reverse direction 1.4–2.2×; in duplications 1.9×.
- On unseen PAN027: 2.8× fewer than minibwa and 2.2× fewer than BWA-MEM2 at 99.75 %.
- vs Qtip (2017): 2.8–3.2× fewer confident errors at 99.75 %, 7.9–8.8× at 99.29 %.
  Disclosed: part of the gap comes from a better training algorithm, not only from the
  new features.
- Without T2T, training needs simulated reads (label-selection bias, §1.2).

**Claim limits.** HG005 has been used for evaluation repeatedly since November; a final
claim needs a new genome. The advantage is in the model + second genome, not in CERTA.

**Expected outcome.** A confidence method that improves any aligner. Next step: the
variant-level validation protocol written 2026-12-28
(`certa-proverka/pravilo_varianti_2026-12-28.md`): stage 1 on existing chr20+CMRG data
(~5 h, no downloads), stage 2 on HG003 whole genome (53 GB, ~25 h) only if stage 1
passes; power analysis says a ≥4 % SNV improvement is detectable. Still missing:
comparison with LoQuM / Cline-style recalibration (Б6).

### П3 — Reads from copies missing in the reference (excluded from claims)

Preliminary "14.6–29.8× enrichment by aggregation" is **statistically unsupported**:
0 of 98 reads, ratios divide by 1–2 control events (exact CI for 14.6: 2.6–595).
Excluded until a 30× re-run with BWA-MEM2 and a threshold fixed on a different genome.
Prior art to check first: Prodanov et al. 2026 (aggregate calling in paralogues,
Locityper).

### П4 — fastp-mt: pipelined FASTQ preprocessing (scientific-applied)

**Attempt.** Asynchronous double-buffered decompression + a pool of libdeflate compression
threads with a single ordered writer; drop-in compatibility with upstream fastp 1.3.3.
The GPU path was explored and honestly demoted (small whole-run effect); the repository
was renamed fastp-gpu → fastp-mt in December 2026 following a reviewer's suggestion.

**Verified.** 654/654 equivalence cases (decompressed output byte-identical); 19.5–56.1 %
less wall time on four whole-genome datasets at 8–32 cores — in the 8 of 12 settings
where upstream completed at least two of three runs. Known differences disclosed: BGZF
compressed bytes, thread-dependent statistics at `-w > 1`.

**Expected outcome.** Manuscript under review; releases archived on Zenodo (concept DOI
10.5281/zenodo.20094435). Pending: comparison with SOAPnuke3 and mim (В3).

### П5 — shmap-rs: threaded Rust long-read mapper (applied/engineering)

**Attempt.** Rust port of the Ivanov–Medvedev seed-heuristic mapper with threading, a
read-sized accumulator and a compact index. Adaptive placement was tried and retired
(failed its accuracy qualification); discriminative sketching was tried and rejected
after measurement (~50 % of the real genome captured).

**Verified.** 2.18–2.85× faster single-threaded than the C++ original, up to 17.4× at 32
threads, ~7× less memory, flat in coverage; simulated accuracy 99.19 % (r=0.01) to
99.63 % (r=0.10) vs Winnowmap2 99.65 %; minimap2 remains faster. Accuracy on real reads
with known truth is **not yet measured**.

**Expected outcome.** Applied contribution; the algorithm is Ivanov & Medvedev's, the
thesis share is implementation + measurement (disclosed). A possible new method —
denser sampling only in uncertain regions — is unverified.

### П6 — Reproducible clinical WES analysis (applied)

**Attempt.** Galaxy workflows, releases 0.19 → 0.50, 34 roadmap items
(`galaxy-workflows/wes-tertiary/ROADMAP.md`): mosaic variants with kit-specific panels of
normals, plain-language summaries, phenotype+variant ranking, CYP2D6 / SMN1/SMN2 / HBA /
STRC / NCF1 copy number, pseudogene-aware CYP21A2 / GBA1 / PMS2, structural variants,
mobile-element insertions, confirmation primers, blood groups, Rh C/c from depth,
genetic ancestry, ancestry-aware interpretation, combined-codon effects, 5′UTR uORF
variants, noisy-site rules, one-command run pipelines (`run_dragen.py`, `run_fastq.py`).

**Verified.** Deployed and run end-to-end on 12 real laboratory exomes; honest negative
results recorded (single-exon CNV scan not adopted: 10–25 % precision below the 50 %
rule; FASTQ-based laboratory references not adopted: 6 of 209 shared findings lost).

**Expected outcome.** Applied thesis chapter + companion paper (ngs-galaxy-pipelines,
Annual of Assen Zlatarov University). The "automatic fitness assessment" part is still a
project, not a program. **Gate: the 12 laboratory exomes are public in this repository,
including git history (А1) — resolve with the laboratory before any DOI (А2).**

### П7 — Fundamental limits of alignment accuracy (candidate scientific contribution)

**Attempt.** Theorems 1–4 (Bayes ceiling with known genome; D/N distinct-window bound;
Chow-style rejection rule; total-variation bound for an estimated genome);
`bayes_ceiling.cpp`; label-free accuracy estimation on real reads; plug-in experiments
with other genomes and with a genome assembled from the HPRC panel without HG002
(vg haplotype sampling, Sirén et al. 2024); a pre-registered indel model + duplication
rule (2026-12-26).

**Verified.**
- Ceiling and decomposition: §1.3. The D/N measure is Phan et al. 2015's; theorem 2
  explains why it correlates with accuracy. **Theorem 4 is a known inequality
  (Devroye–Györfi–Lugosi 1996) applied to genome positions — not a new result.**
- Label-free accuracy: the old benchmark kept only reads with a unique position (82 % of
  reads) and showed 99.9 % for every program; on the remaining 18 %, CERTA is at 84.2 %
  and the ceiling at 91.5 %.
- A genome assembled from other people's genomes closes **84.3 %** of the gap in verified
  regions (three foreign genomes: 70 %; combined 89 %). Outside verified regions the gain
  is 50–58 % and is **not a conclusion**, because truth there is alignment-dependent.
  Read errors are not the obstacle (ideal variant 83.5 % vs 84.3 %); the remainder is the
  mosaic-of-other-haplotypes problem.
- **A better genome does not by itself make probabilities honest.** At a "≥0.99999"
  claim (≤10 errors/M allowed): assembled genome 52/M, GRCh38 40/M, all genomes together
  20/M, minibwa 17/M.
- The pre-registered indel + duplication rule (κ = 8.8·10⁻⁴, estimated on odd
  chromosomes) achieves the honest claim: **5.3 errors/M [1.2; 10.5] at 96.74 % coverage**
  vs minibwa MAPQ 60 at 21.8 [12.3; 32.4] and 95.82 % coverage. All five criteria met
  (disclosed: the CI upper bound 10.5 slightly exceeds 10; the criterion was written for
  the point estimate). With all genomes + the rule: 0 errors in 514,049 reads; ranking
  3.8/M vs minibwa 87.6/M among the 98 % most confident.
- Remaining honesty gaps (disclosed in the report): κ estimated from only 11 errors
  (slightly low); the 0.99–0.999 band is actually 0.947 and the 0.999–0.99999 band
  0.9974 vs 0.9991 claimed; the rule relies on a duplication annotation and refuses
  confidence even where the true genome would justify it; a two-state ("near"/"far")
  genome model did not help (70.5 vs 71.6/M); the ceiling is indel-model-independent
  (99.774 % vs 99.775 % with the true genome).

**Expected outcome.** Scientific contribution if promoted. Needs: a second real genome +
truth; a *per-read* probability in duplications replacing the blanket κ discount (Б10);
comparison with personalized-reference methods (Vaddadi et al. 2026, DiGi, FDPI);
human review of theorems 1–4; an exhaustive prior-art search for "exact Bayes error bound
for read mapping", "optimal MAPQ", "label-free mapping accuracy".

---

## 3. Problems not yet turned into work (candidates, in recommended order)

The open-problems list (`otvoreni-problemi.md`) already catalogues most obvious gaps
(Б1–Б10). These five are absent from it, or flagged only as limitations:

### ① Variant-level uncertainty propagation — "certified variants" (П1 × П2 × П7)

The founding problem says errors pass silently into variant calling, but the whole
pipeline stops at the read level: the 2026-12-28 protocol only swaps MAPQ values before
DeepVariant. Nobody computes P(variant | reads) by **marginalizing over the placement
posterior** that the ceiling machinery already produces. A variant supported only by
reads whose placement posteriors sum to <0.9 is a different object from one supported by
certified reads; a "variant certificate" (all supporting reads certified + a posterior
bound) is a natural extension. All components exist: certificates, posteriors, GIAB
truth, the DeepVariant/hap.py pipeline, the power analysis. Highest scientific payoff;
builds directly on the Phase-2 infrastructure of the plan.

### ② Alignment-invariant truth — equivalence classes of positions (foundational)

The 21 % alignment-dependence outside verified regions (§1.4.1) is treated as a
limitation (Б9), but it is a solvable benchmark-methodology problem: define truth as an
**equivalence class of positions indistinguishable at read length** (the
`distinct.cpp` content-counting machinery already does this), report accuracy modulo
classes, and re-measure how much of the "84 % of the gap outside verified regions"
survives. Either outcome is publishable, and it repairs the foundation every other
claim stands on. Mostly re-analysis of existing data — cheapest high-value new work.

### ③ Calibrated confidence inside the clinical WES report (П2 × П6)

The clinical pipeline already ranks confirmation targets (primers, secondary findings,
"review" flags) and the confidence model is validated — **they are not connected**.
Per-variant confidence from supporting-read posteriors would re-rank confirmation
targets and flag confidently-wrong calls exactly in the pseudogene regions that
roadmap items 12–14 fight (CYP21A2, GBA1, PMS2, STRC). Concrete, clinically meaningful,
feasible on the 12 laboratory exomes after gate А1. Absent from both catalogues.

### ④ Beyond Illumina 2×150: long reads and pangenome graphs (scoping first)

All П2 evidence is 150 bp Illumina pairs. Long-read mappers have no calibration story in
repeats, and shmap-rs is an existing foothold. Certification against a pangenome graph
(search space = haplotype paths) is unexplored: the cited genome-estimation works
(Sirén 2024, DiGi, FDPI, Vaddadi 2026) give no per-read certificates. "Certified +
calibrated mapping to a pangenome with honest genome uncertainty" generalizes П7 step 4.
Bigger effort — start as a literature + feasibility note, no commitment.

### ⑤ Scaling and robustness studies (cheap, publishable)

(a) The PAN027 model was trained on 2 people; HPRC has 232. How does benefit scale with
the number of training genomes, and does ancestry matching help (`wes_ancestry` exists)?
The finding that simulated reads suffice suggests a panel-simulated "universal" model.
(b) How sensitive is the Bayes ceiling to error-model misspecification (context-dependent
errors, per the review chapter §1.2)? Robust → П7 strengthened; not robust → a finding.

---

## 4. Gates and risks (non-scientific, but they can invalidate everything)

| ID | Issue | Blocks |
|---|---|---|
| А1 | 12 real laboratory exomes public in this repo, **including git history** — decide with the laboratory (remove from history / keep private) | А2 |
| А2 | Zenodo DOI / public archive of results | thesis publication |
| А4 | ~300 of 530 commits marked co-authored with Claude — discuss with supervisors; be ready to derive every theorem at the board and explain every commit | originality declaration |
| А3 | Individual-plan dates inconsistent (2026-10-01 vs 2027-07-01) | plan approval |
| Б1 | Proofs need human (mathematician) review | П1, П7 claims |
| Б2 | Lean covers lemmas only; theorems L, P, V not formalized — "machine-checked proof" cannot be claimed yet | П1 claims |
| — | §2.2 of `Грешки при секвениране.docx` (local) is a verbatim translation of a Frontiers article — paraphrase + cite | review chapter |
| — | HG005 reused for evaluation since November — final П2 claim needs a new genome | П2 final claim |
| — | Fast-moving literature (DiGi, FDPI, Vaddadi 2026) — prior-art sweep before novelty claims | П7 promotion |

## 5. Claim hygiene (fixed by the verification reports)

**Must not be claimed:**
- "CERTA is more accurate than minibwa/BWA-MEM2" (difference ≤0.018 pp; in duplications
  minibwa is better).
- "1.80–2.14× faster than minibwa" for the current version (October numbers; see Б5).
- "14.6–29.8× enrichment for missing-copy reads" (divides by 1–2 events).
- "Machine-checked proof of the main theorems" (lemmas only, Б2).
- The 1.05/1.06 pp ceiling gap alone, without the verified-regions caveat (solid part:
  0.18/0.17 pp).
- Any П7 novelty claim before the prior-art sweep; theorem 4 is a known inequality applied.

**May be claimed (with the stated conditions):**
- Per-read certificates at scale: 95.38 % of 889 M reads; 161,318 independent checks,
  0 violations; faster than exact mappers with the same guarantee class.
- Confidence trained from another person's genome + a second genome leaves 2.0–8.9×
  fewer confident errors across both directions and four thresholds, on any aligner,
  including an unseen individual; beats Qtip (part of the gap: better training algorithm).
- Certificate fields improve another aligner's confidence at 3 of 4 thresholds on 3
  genomes (8–37 %); not at 99.75 %, not in duplications.
- Exact Bayes ceiling + error decomposition + label-free accuracy; honest "≥0.99999"
  achievable without the true genome (5.3/M at 96.74 % coverage) when the program admits
  what it does not know in duplications — with the disclosed κ and band caveats.
- fastp-mt: 19.5–56.1 % wall-time reduction in the settings where upstream completed;
  equivalence verified on the defined check set, not exhaustively.
