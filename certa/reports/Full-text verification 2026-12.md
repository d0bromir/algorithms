# Full-text verification — ParaDISM & the stratified benchmark (December 2026)

**Date:** 2026-12-04. **Purpose:** close the snippet-evidence caveat from the
[novelty re-sweep](Novelty%20re-sweep%202026-12.md) by reading the full text of the two flagged
2026 works. Both full texts were retrieved (bioRxiv `.full`, HTTP 200). **All LIKELY-NOVEL verdicts
are confirmed with full-text evidence.**

---

## 1. ParaDISM — Tzimotoudis et al., *BMC Bioinformatics* 2026 (DOI 10.1186/s12859-026-06701-y; bioRxiv 10.64898/2026.05.19.726275)

**Method (verified):** a pipeline that **refines standard alignments per read / read-pair** using a
multiple-sequence alignment (MAFFT) of user-supplied homologous reference sequences. A read is
assigned to a sequence only if it is the *unique* candidate passing two hard rules:
- *Condition 1 (anchoring):* the read has ≥1 base matching the candidate but no other sequence at
  that MSA column;
- *Condition 2 (no conflict):* no base mismatches the candidate while matching another.
Otherwise the read is labeled **`None`** (abstention) and exported to a separate FASTQ. An *optional*
iterative step calls variants (FreeBayes) from confident reads, updates the references, and re-runs
on the remaining reads.

**Distinct from every CERTA novel claim:**

| CERTA claim | ParaDISM | overlap? |
|---|---|---|
| Aggregate cross-read copy-level EM | **per-read rule-based** MSA disambiguation; the only cross-read step is variant-call refinement, *not* a mixture over copy abundances | **no** |
| Phantom-copy MAPQ posterior | **no unseen-copy model, no MAPQ term**; ambiguity → `None` abstention | **no** |
| Population-frequency prior | **none** (AF only as a sample-level variant filter; haplotypes a stated limitation) | **no** |
| Genome-wide missing-copy detection | **user-supplied paralog sets, one per run** (PKD1+6 pseudogenes; GNAQ/GNAQP1); no CNV/missing-copy detection | **no** |
| Truth-free genome-wide abstention annotation | **per-read `None` + per-gene FASTQ/BAM**, locus-scoped; no genome-wide BED/score | **no** |

**Key quotes.** "ParaDISM assigns a read/read pair to a sequence only when supported by unambiguous
sequence-specific evidence by using a multiple sequence alignment of reference sequences to identify
disambiguating positions." — "A read is assigned to a sequence if it is the unique sequence which
passes both conditions … If no candidate passes, or if multiple candidates pass, the read (read pair)
is labeled None." — "the pipeline requires users to provide the specific sequences of interest and
can only analyze a single set of reference sequences at a time."

**Results (corroborate the ceiling).** Read-placement precision 0.78 → 0.88 but sensitivity
0.78 → 0.63; **27.7–30.1% of reads labeled `None`** at PKD1; GIAB ~10× SNV precision 0.78 → 1.00 at
sensitivity 0.60 → 0.23. ParaDISM explicitly motivated by the same "confident uncertainty" problem
(high-MAPQ misalignment) but solves it by **per-read abstention**, not a MAPQ posterior or aggregate
EM. Its precision/sensitivity trade and large `None` fraction independently support our thesis that
per-read copy precision is bounded and abstention is the correct response. It cites **UNMET**
(nucleotide-resolution exonic mappability score) as separate complementary work — an additional
adjacent tool to note.

**Positioning:** ParaDISM is the closest *per-read* paralog placer; cite it as the per-read
abstention route that does **not** recover the missing-copy class (consistent with our 0× per-read
result, §5.2) and is locus-scoped rather than genome-wide.

---

## 2. Stratified short/long-read benchmark — Zhang et al., bioRxiv 10.64898/2026.11.26.769538 (2026-11-27)

**Method (verified):** truth = **GIAB HG002 GRCh38 v4.2.1 small-variant benchmark**, scored for
**variant recall** with hap.py; reads mapped to GRCh38 (BWA-MEM / minimap2). Strata are
region/sequence-context based (GIAB v3.6: AllDifficult, LowMap, MHC, SegDup, TR/Homo).

**Distinct from the CERTA benchmark:**
- **Not** a diploid-assembly-projected-to-GRCh38 *per-read placement* truth. Assembly-based truth is
  explicitly **future work**: "complete reference genomes and assembly-based benchmarks will allow
  evaluation of the regions that current benchmarks leave out."
- **No** score-based missed/tie/reference oracle; **no** missing-copy/unplaceable abstention stratum
  (only a 0.08% exclusion of variants not assignable to a single copy). They explicitly *decline* to
  separate confident-but-wrong from true ambiguity: "these loci … may also include short-read false
  positives arising from confidently but incorrectly placed reads, and the two explanations are not
  distinguished here."
- **No** ~3-per-million own-genome confident-misplacement ceiling. Ambiguity is measured as
  **MAPQ=0 fractions** (e.g. SegDup tracts >10 kb: 2.6% near edge → 12.8% interior; LowMap >10 kb →
  57%).

**Corroborates Limit 6 (identifiability).** "An aligner can place a read in the correct copy only
when the read covers at least one PSV." — "At 99.9% identity, copies differ on average at one
position per kilobase, so most 250-bp reads contain no PSV, whereas a HiFi read of 10–20 kb is
expected to contain several." This is independent support for our diagnostic-spacing lemma; cite it
as corroborating evidence (and note its PSVs are reference-derived, not verified in HG002).

**Positioning:** concurrent *variant-recall* benchmarking, adjacent to Limit 4/6 but not a placement
oracle or abstention benchmark; our placement-oracle decomposition + ~3/M measurement remain
distinct.

---

## Conclusion

Full-text reading **confirms all LIKELY-NOVEL verdicts** — neither work embodies the phantom-copy
posterior, the truth-score placement oracle, the aggregate-vs-per-read missing-copy separation, the
catalog-resolution-invariance result, the genome-wide truth-free abstention annotation, or the
frequency-prior bound. The snippet-evidence caveat for these two items is **closed**. ParaDISM and
the stratified benchmark additionally *corroborate* the identifiability ceiling and the
precision/abstention trade-off.

**Remaining before submission:** a final novelty re-sweep closer to the submission date (late-2026
preprints move fast); optionally cite UNMET (exonic mappability) as adjacent to the abstention idea.

## Sources

- https://www.biorxiv.org/content/10.64898/2026.05.19.726275v1.full
- https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-026-06701-y
- https://www.biorxiv.org/content/10.64898/2026.11.26.769538v1.full
- https://github.com/BioGeMT/ParaDISM
