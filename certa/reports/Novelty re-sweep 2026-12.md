# Novelty re-sweep — December 2026 (pre-submission)

**Date:** 2026-12-03. **Purpose:** re-check the manuscript's LIKELY-NOVEL claims against
late-2026 bioRxiv/arXiv/journal literature before submission. Companion:
[`Manuscript draft - certified short-read placement.md`](Manuscript%20draft%20-%20certified%20short-read%20placement.md).

**Method:** targeted web searches (bioRxiv/arXiv/PubMed-adjacent) per claimed contribution.
**Caveat:** bioRxiv full-text/PDF fetching was blocked for several 2026 preprints; findings for
those rest on abstracts/snippets and secondary summaries, **not verified full text**. A full-text
read of the flagged items (esp. ParaDISM) is recommended before final submission.

---

## Verdicts — core claims remain LIKELY NOVEL

| claim | re-sweep verdict | new adjacent work to cite |
|---|---|---|
| Locus-specific phantom-copy posterior | **still LIKELY NOVEL** — no "phantom/unseen-copy" MAPQ posterior found | ParaDISM (per-read refinement); Zorita 2020 (general alignment posterior); Qtip; Locityper |
| Truth-score oracle decomposition | **still LIKELY NOVEL** — no score-based missed/tie/reference placement oracle found | stratified short/long-read benchmark (variant-recall gradients, not placement oracle) |
| Aggregate-vs-per-read separation (0×→14.6–29.8×) | **still LIKELY NOVEL** | ParaDISM (per-read); Parascopy (CN constraint) |
| Catalog-resolution invariance | **still LIKELY NOVEL** — no exact-copy-bases ≡ heuristic negative result found | — |
| Truth-free missing-copy annotation | **still LIKELY NOVEL** | ParaDISM discards unplaced reads (per-gene, not genome-wide abstention track) |
| Frequency-prior bound + application | **still LIKELY NOVEL** — no population-frequency prior on a missing-copy mixture found | Locityper (equal priors) |
| Own-genome ~3/M ceiling | **still LIKELY NOVEL** (empirical) | AlleleSeq/Vaddadi (principle) |

No search returned a paper embodying the *composite* novel contributions. The closest adjacent
work is **per-read** paralog refinement (ParaDISM) or **variant-recall** benchmarking — neither is
the genome-wide aggregate missing-copy EM + phantom posterior + invariance + abstention arc.

---

## New adjacent work found (add to Related work / references)

1. **ParaDISM** — Tzimotoudis D, et al. *ParaDISM: precise mapping of short reads to genes with
   highly homologous regions.* **BMC Bioinformatics** (2026). DOI **10.1186/s12859-026-06701-y**
   (bioRxiv 10.64898/2026.05.19.726275, 2026-05). A pipeline that **refines standard short-read
   alignments per read/read-pair** for specific paralogous gene pairs (GNAQ/GNAQP1, PMS2/PMS2CL,
   PKD1), assigning reads to the unambiguous locus and discarding unplaced reads, to cut
   misalignment-driven false variant calls. **Distinct from CERTA:** per-gene-pair per-read
   refinement, not a genome-wide aggregate missing-copy EM, not a phantom-copy MAPQ posterior,
   not a truth-free abstention track. **Position against it** as the closest per-read paralog
   placer; cite to show the per-read route does not recover the missing-copy class (our 0× result).

2. **Stratified short/long-read benchmark** — *A stratified benchmark reveals distinct short- and
   long-read performance gradients within difficult genomic regions.* bioRxiv
   **10.64898/2026.11.26.769538** (2026-11-27). Reports PSV-driven recall gradients, dependence on
   local paralogous sequence identity, and a MAPQ=0 burden in SDs. **Adjacent to Limit 4/6** but a
   *variant-recall* benchmark, not a per-read *placement* truth-score oracle with diploid projection
   + abstention stratum. Cite as concurrent benchmarking; our placement-oracle + ~3/M measurement
   remains distinct.

3. **IUPAC consensus / BurdenBench** — *IUPAC Consensus References Improve Short-Read Variant
   Detection in Clinically Challenging Regions.* bioRxiv **10.64898/2026.08.12.744558** (2026-08).
   Reference bias in low-mappability/SD regions. Adjacent to the reference-content ceiling; cite.

4. **Zorita et al. 2020** — *Mapping short reads, faithfully.* bioRxiv **10.1101/2020.02.10.942599**.
   Computes an alignment **posterior** and notes reads mapping to a sequence "without paralog in the
   genome" are highly likely correct. **Older prior art for the posterior concept** — add to the
   Limit-5 positioning (the phantom term is the locus-specific unseen-copy extension).

## Concurrent work to monitor

- **kira-ls-aligner** (ARyaskov, Rust; crates.io / GitHub). Current README: minimizer + chaining +
  BWA-MEM2-style anchors, `--seed-occ-cap`, ACCEPT shortcut; benchmarked on GIAB HG002 chr20
  *variant* F1. **No lossless-seed *certificate*, missing-copy, or phantom-posterior claim found**
  in the current README/docs (the earlier "certificate packaging" note is not substantiated by the
  public README). A possibly associated preprint is bioRxiv 10.64898/2026.05.19.726271. **Monitor**;
  it does not currently overlap the novel claims. Re-check its README/preprint before submission.

---

## Actions for the manuscript

- Add ParaDISM, the stratified benchmark, IUPAC/BurdenBench, and Zorita 2020 to Related work +
  References; position the phantom posterior against Zorita (general posterior) and ParaDISM
  (per-read paralog refinement).
- Soften the kira-ls-aligner note: no certificate claim substantiated in the public README; monitor.
- Keep all LIKELY-NOVEL verdicts (no direct overlap found), with the snippet-evidence caveat.
- **Before final submission:** re-run the sweep once more (late-2026 preprints move fast).
  *(Update 2026-12-04: the full-text read of ParaDISM + the stratified benchmark is DONE — see
  [`Full-text verification 2026-12.md`](Full-text%20verification%202026-12.md); verdicts confirmed,
  snippet caveat closed.)*

## Sources

- https://www.biorxiv.org/content/10.64898/2026.05.19.726275v1
- https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-026-06701-y
- https://bioengineer.org/paradism-new-tool-maps-tricky-short-reads-to-lookalike-genes-with-precision/
- https://www.biorxiv.org/content/10.64898/2026.11.26.769538v1.full
- https://www.biorxiv.org/content/10.64898/2026.08.12.744558v1
- https://www.biorxiv.org/content/10.1101/2020.02.10.942599v1
- https://github.com/ARyaskov/kira-ls-aligner
- https://www.biorxiv.org/content/10.64898/2026.05.19.726271v1
