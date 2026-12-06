# Final pre-submission novelty re-sweep — 2026-12-06

**Purpose:** the last novelty check before submission, after the 2026-12-03 re-sweep and
2026-12-04 full-text verification. Companions:
[`Novelty re-sweep 2026-12.md`](Novelty%20re-sweep%202026-12.md),
[`Full-text verification 2026-12.md`](Full-text%20verification%202026-12.md),
[`Manuscript draft - certified short-read placement.md`](Manuscript%20draft%20-%20certified%20short-read%20placement.md).

**Method:** targeted web searches (bioRxiv/arXiv/PubMed-adjacent) for the most recent
(early-December 2026) work per claimed-novel contribution, plus identification of newly surfaced
preprints.

## Verdict — all LIKELY-NOVEL claims hold; no new overlap

| claim | final verdict |
|---|---|
| Locus-specific phantom-copy MAPQ posterior | **LIKELY NOVEL** — no unseen/phantom-copy posterior found |
| Truth-score oracle decomposition (placement) | **LIKELY NOVEL** — no score-based missed/tie/reference placement oracle |
| Aggregate-vs-per-read missing-copy separation (0×→14.6–29.8×) | **LIKELY NOVEL** |
| Catalog-resolution invariance | **LIKELY NOVEL** — no exact-copy-bases ≡ heuristic negative result |
| Truth-free genome-wide missing-copy abstention annotation | **LIKELY NOVEL** |
| Population-frequency-prior bound + missing-copy application | **LIKELY NOVEL** |
| Own-genome ~3/M confident-misplacement ceiling | **LIKELY NOVEL** (empirical) |

No search returned a paper embodying any of these. The closest adjacent work remains per-read
paralog refinement (ParaDISM), known-haplotype genotyping with equal priors (Locityper), aggregate
paralog CN (Parascopy), long-read paralog phasing (Paraphase), and variant-recall benchmarking
(stratified benchmark) — all already positioned in the manuscript.

## Newly surfaced preprints checked

- **bioRxiv 10.64898/2026.12.02.770709** (2026-12-02): *"Benchmarking sequence-to-function models
  across regulatory genomics tasks and biological contexts"* (Cao et al.) — ChromBPNet / ASAP /
  Enigma / Borzoi / Enformer / AlphaGenome regulatory-activity benchmark. **Unrelated** to read
  placement / missing copies. No overlap.
- **Stratified short/long-read benchmark** (10.64898/2026.11.26.769538): re-confirmed as a
  *variant-recall* benchmark (HG002, ambiguous-placement deficit); already cited; corroborates
  Limit 6, not a placement oracle. No new overlap.
- **Zorita et al. 2020 / mmp** ("Mapping short reads, faithfully"): re-confirmed as a
  *faithfulness/repetitiveness* posterior mapper; already cited; not a phantom-copy or missing-copy
  method. No overlap.

## Caveats (honest)

- bioRxiv returned **403** for direct full-text fetch of some recent preprints; a few
  (e.g. 10.64898/2026.11.19.767779, 10.64898/2026.10.18.759502) were identified only via search
  snippets and not fully read. Searches found **no** aligner / missing-copy / phantom-posterior
  overlap among them, but they were not exhaustively verified.
- `kira-ls-aligner` (ARyaskov): no substantiated certificate / missing-copy / phantom claim in the
  public README (per the 2026-12-03 sweep); monitor.

## Conclusion

**The manuscript is ready for submission.** All LIKELY-NOVEL verdicts are confirmed across three
checks (2026-12-03 sweep, 2026-12-04 full-text verification, 2026-12-06 final sweep). The mandatory
citation corrections are applied; adjacent work is positioned. **Recommendation:** re-run a quick
sweep at the actual submission date (preprints move fast) and, if any of the unverified recent
preprints above turns out to be alignment-related on manual inspection, re-position before
submitting.

## Sources

- https://www.biorxiv.org/content/10.64898/2026.12.02.770709v1
- https://synapsesocial.com/papers/6b1259b55c62838e31943e96
- https://jclub.com.au/a/10.64898/2026.12.02.770709
- https://www.genox-veille.fr/en/bioinfo/article/2026-12-01-007
- https://www.biorxiv.org/content/10.64898/2026.11.26.769538v1
- https://www.biorxiv.org/content/10.1101/2020.02.10.942599v1.full-text
- https://www.ddw-online.com/new-study-cracks-genomic-challenge-paralogous-genes-34076-202503/
