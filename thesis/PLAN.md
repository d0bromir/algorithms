# Task plan for a scientifically strong PhD thesis (2026-12-28)

Companion to [`FINDINGS.md`](FINDINGS.md). Contribution map: П1 CERTA certificates (core),
П2 calibrated confidence (second scientific result), П4 fastp-mt (scientific-applied),
П5 shmap-rs and П6 WES Galaxy (applied), П3 excluded until re-run, П7 limits (candidate).

**What "scientifically strong" means here** (the standard the verification reports already
set): every claim pre-registered before measurement; verified on ≥2 genomes/people where
possible; honest null results recorded; prior art checked before any novelty claim; proofs
human-reviewed; exact commits + data versions archived; nothing public before the gates.

**Rules every task follows** (mirroring `galaxy-workflows/wes-tertiary/ROADMAP.md`):
1. Criteria fixed and committed **before** running; changes after seeing results disclosed.
2. Measured, not assumed; tuning and held-out data kept apart.
3. Reproducible: exact commit, data version, host and script recorded with every result.
4. Claim wording follows `FINDINGS.md` §5 — no forbidden phrasings.
5. Update this file in every pull request that changes a task's state.

Status legend: `open` / `in progress` / `blocked` / `done` / `decision needed`.

---

## Phase 0 — Gates (decisions, not code; block everything public)

| ID | Task | Done when | Depends | Status |
|---|---|---|---|---|
| G1 (А1) | Decide with the laboratory what happens to the 12 real exomes in this repo **and its git history** (remove from history / make private / written consent) | Written decision recorded; repo state matches it | — | decision needed |
| G2 (А2) | Zenodo DOI / public archive of thesis results | G1 resolved; archive contains no unconsented patient data | G1 | blocked |
| G3 (А4) | Discuss AI co-authorship (~300/530 commits) with both supervisors; agree the originality-declaration wording; rehearse deriving every theorem (L, P, V, 1–4) at the board without notes | Supervisors' agreement recorded; each theorem derivable live | — | decision needed |
| G4 (А3) | Reconcile individual-plan dates (2026-10-01 vs 2027-07-01) with the department | One approved plan | — | open |
| G5 | Paraphrase + cite §2.2 of `Грешки при секвениране.docx` (verbatim translation of a Frontiers article); run the review chapter through the university's plagiarism check | Check passes; source cited | — | open |

## Phase 1 — Lock the verified core (П1 paper)

| ID | Task | Done when | Depends | Status |
|---|---|---|---|---|
| T1.1 (Б5) | One consistent speed/accuracy version in the paper: reconcile the October 1.80–2.14× with the current-main re-run (paired fallback 1.32×/1.24×, interval 1.22×; single-end per the re-run), regenerate `numbers.tex` via `make_numbers.py`, update abstract/§3.4/Limitations | Every quoted number traceable to `bench/results/rerun_2026-12/` or a named later session; `make_numbers.py` asserts pass | — | in progress (paper revision branch) |
| T1.2 (Б4) | Claim wording pass against `FINDINGS.md` §5: model improves any aligner; CERTA not more accurate; fastest CPU config = paired fallback | No forbidden phrasing remains in main.tex/supplement | T1.1 | open |
| T1.3 (Б1) | Human proof review of the certificate argument (theorems L, P, V) by a mathematician; record corrections in `certa/THEORY.md` | Signed-off review notes; all corrections merged | — | open |
| T1.4 (Б2) | Lean formalization of theorems L, P, V — or drop "machine-checked" wording and state exactly what is formalized (lemmas) | Either theorems compile in Lean, or the paper/thesis wording matches reality | T1.3 | open |
| T1.5 (Б8) | Prior-art sweep: Rabema, FEM, mrFAST/mrsFAST, Sirén 2024, Vaddadi 2026, DiGi, FDPI; queries "exact Bayes error bound read mapping", "optimal MAPQ", "posterior mapping accuracy upper bound", "label-free accuracy estimation"; record a novelty verdict per claim | Verdict table committed (thesis folder); DOI for every hit | — | open |
| T1.6 | Resubmit the CERTA paper | T1.1–T1.5 done; reviewer response letter written | T1.1–T1.5 | open |

## Phase 2 — П2 variant-level validation (protocol already written 2026-12-28)

| ID | Task | Done when | Depends | Status |
|---|---|---|---|---|
| T2.1 | Run stage 1 of `pravilo_varianti_2026-12-28.md`: existing chr20+CMRG data, 5 confidence conditions, DeepVariant + hap.py, pre-registered criteria (~5 h, no downloads) | Results + criteria table committed, including a null result if that is the outcome | — | open (ready to run) |
| T2.2 | Stage 2 only if stage 1 passes: HG003 whole genome (53 GB, ~25 h); power ≥4 % SNV improvement | Same protocol, held-out sample; outcome recorded either way | T2.1 | open |
| T2.3 (Б6) | Compare with LoQuM and Cline-style recalibration on the same alignments | Same-condition table; verdict recorded | T2.1 | open |
| T2.4 | Update paper/thesis claims with the variant-level outcome; if null, state that the read-level gain does not propagate | Claims match measurements | T2.1–T2.3 | open |
| T2.5 | Final П2 claim on a **new** genome (HG005 reused since November) | One unseen individual, both directions, four thresholds | T2.2 | open |

## Phase 3 — П7 promotion checks

| ID | Task | Done when | Depends | Status |
|---|---|---|---|---|
| T3.1 | Ceiling + label-free accuracy on a second real genome with its own truth | ≥2 individuals; CIs reported | — | open |
| T3.2 (Б10) | Per-read probability in duplications replacing the blanket κ discount (κ currently from 11 errors); make the 0.99–0.999 and 0.999–0.99999 bands honest | Pre-registered rule; band calibration table; no annotation-only refusal where confidence is justified | T3.1 | open |
| T3.3 | Compare against personalized-reference methods (Vaddadi 2026, DiGi, FDPI, vg haplotype sampling) on the same reads | Same-condition comparison; honest verdict on what is new | T1.5 | open |
| T3.4 | Human review of theorems 1–4 (theorem 4 = known inequality applied — state this); Lean or downgrade wording | Review notes; wording matches | T1.3 | open |
| T3.5 | **Decision gate:** promote П7 to a scientific contribution, or keep it as an analysis chapter | Written decision with reasons, based on T3.1–T3.4 | T3.1–T3.4 | decision needed |

## Phase 4 — New problems (from FINDINGS §3; pre-register each before running)

| ID | Task | Done when | Depends | Status |
|---|---|---|---|---|
| T4.1 (②) | **Equivalence-class truth**: define position classes indistinguishable at read length using the `distinct.cpp` machinery; pre-register the class definition; re-measure the gap outside GIAB regions under raw and class-modulo truth; report both | Protocol committed first; results on ≥2 genomes; verdict on how much of the 84 % survives | — | open (recommended first new work) |
| T4.2 (①) | **Variant-level uncertainty propagation**: marginalize placement posteriors into P(variant \| reads); define a "variant certificate" (all supporting reads certified + posterior bound); test on GIAB truth with the Phase-2 pipeline; pre-register adoption criteria | Protocol first; hap.py comparison vs MAPQ-swap baseline; honest verdict | T2.1, T3.2 | open |
| T4.3 (③) | **Clinical integration**: per-variant confidence from supporting-read posteriors re-ranks confirmation targets in the WES report; validate on the 12 laboratory exomes; pre-register an adoption rule (as in roadmap items 16/30) | G1 resolved; leave-one-out validation; adopted or explicitly not adopted with reasons | G1, T2.1 | open |
| T4.4 (④) | **Scoping note only**: long-read + pangenome-graph certification/calibration — literature, feasibility, what would be new vs Sirén/DiGi/FDPI/Vaddadi; no experimental commitment | Note committed; go/no-go decision | T1.5 | open |
| T4.5 (⑤) | **Scaling + robustness**: (a) benefit vs number of training genomes (2 → panel-simulated many; ancestry matching via `wes_ancestry`); (b) ceiling sensitivity to error-model misspecification (context-dependent errors) | Pre-registered curves/tables; verdicts recorded | T3.1 | open |

## Phase 5 — Remaining verification debt (parallel, cheap)

| ID | Task | Done when | Depends | Status |
|---|---|---|---|---|
| T5.1 (П3) | Missing-copy reads: check Prodanov 2026 (Locityper) first; if still open, 30× re-run with BWA-MEM2, threshold fixed on a different genome | Either prior art closes it, or a supported effect with CI; claims updated | — | open |
| T5.2 (П5) | shmap-rs accuracy on real reads with known truth; optionally test denser sampling only in uncertain regions (pre-registered) | Real-read accuracy table; idea adopted or rejected with data | — | open |
| T5.3 (В3) | fastp-mt vs SOAPnuke3 and mim; reviewer response | Comparison committed; response submitted | — | open |
| T5.4 (Б9) | Write the definition of "true position" outside verified regions as a standalone note — feeds T4.1 | Note committed | — | open |

## Phase 6 — Writing and defense

| ID | Task | Done when | Depends | Status |
|---|---|---|---|---|
| T6.1 | Review chapter text from the verified `glava-1-obzor` sources (due 2027-07-01 per individual plan); apply `swot-proverka` corrections; G5 plagiarism fix | Full draft; plagiarism check passes | G4, G5 | open (not started) |
| T6.2 | Thesis assembly: П1 core, П2 second scientific result, П4 scientific-applied, П5/П6 applied; П3 only if T5.1 supports it; П7 per T3.5; new problems per their outcomes | Complete draft; every claim traceable to a committed result | Phases 1–5 | open |
| T6.3 | Galaxy companion paper (ngs-galaxy-pipelines) | Submitted | G1 | open |
| T6.4 (Б7) | Archive exact commits + data versions + Zenodo DOI for every thesis result | Archive list complete; DOIs resolve | G1, G2 | blocked |
| T6.5 | Defense rehearsal: derive every theorem at the board; explain every commit (А4); claim-hygiene Q&A from `FINDINGS.md` §5 | Mock defense passed with supervisors | G3, T6.2 | open |

---

## Dependencies (critical path)

```
G1 ──> G2 ──> T6.4
G3 ──────────────────────────────> T6.5
T1.1 ─> T1.2 ─> T1.6 (paper)          T1.3 ─> T1.4 ─> T3.4
T1.5 ─> T3.3                          T2.1 ─> T2.2 ─> T2.5
T2.1 ─> T4.2 (with T3.2)              T3.1 ─> T3.2 ─> T3.5 (promotion decision)
G1 + T2.1 ─> T4.3                     T5.4 ─> T4.1
Phases 1–5 ─> T6.2 ─> T6.5
```

## Suggested immediate shortlist (this week)

1. **G1 and G3 conversations** — everything public depends on them; they take calendar
   time, not compute.
2. **T2.1** — the protocol is written and the data are already on disk (~5 h).
3. **T1.1/T1.2** — finish the paper revision already in progress on
   `claude/certa-paper-revision`.
4. **T1.5** — read-only prior-art sweep; can run in parallel with everything.
5. **T5.4 → T4.1 protocol** — cheapest foundational new work; write the class definition
   and commit it before measuring anything.

## What this plan deliberately does not promise

- No novelty claim before T1.5/T3.3 (theorem 4 is a known inequality applied; D/N is
  Phan et al. 2015's; personalized references are published).
- No "CERTA more accurate" anywhere; no October speed numbers for the current version.
- No П3 claim until T5.1; no "machine-checked proof" until T1.4.
- No public archive before G1/G2; no originality declaration before G3.
