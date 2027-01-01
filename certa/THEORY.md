# CERTA: the theory behind every bound

This document holds the written proofs for Aim 5 of
[EXACT_ALIGNMENT_PROPOSAL.md](../EXACT_ALIGNMENT_PROPOSAL.md). Every bound
the implementation uses is stated here and proven. Each statement also
names:
- the code that implements it;
- the oracle checks in `tests/test_certa.cpp` that test it against brute
  force;
- the mutants in `tests/mutants.tsv` that break it;
- for finite statements, the exhaustive check in `tests/verify_lemmas.cpp`.

**Review status.** Written, then cross-checked by:
- whole-reference oracles (4 seeds, ARM and x86);
- 271 mutants;
- exhaustive verification of the finite lemmas.

It has **not yet been reviewed by a second person**. §11 lists what a
reviewer should check first.

**Two bugs found while writing these proofs.** Both were in tier PR (§5) and
are now fixed and tested:
- S2 did not bound a second partner inside the winning anchor's window;
- the window search's band pad went negative for high thresholds.

## Contents

1. [Setting](#1-setting)
2. [The index](#2-the-index)
3. [End-to-end certificates (S0, S1, SR)](#3-end-to-end-certificates-s0-s1-sr)
4. [The affine local objective (Lemma L, SL, Lemma E)](#4-the-affine-local-objective)
5. [Pairs (Theorem P, S2)](#5-pairs-theorem-p-and-s2)
6. [Repeats (Theorems G and R, tier R)](#6-repeats)
7. [Interval output and XQ](#7-interval-output-and-xq)
8. [The checker (Theorem V)](#8-the-checker-theorem-v)
9. [Bounds proposed but not built (Lemma H, Proposition A, Theorem C)](#9-bounds-proposed-but-not-built)
   9a. [Mutants that survive by design](#9a-mutants-that-survive-by-design)
10. [Traceability](#10-traceability)
11. [For a reviewer](#11-for-a-reviewer)
12. [Maximum-likelihood placement (Lemma B, Theorem B, `--bio`)](#12-maximum-likelihood-placement---bio)

---

## 1. Setting

**Reference.** G is the contigs concatenated, each surrounded by runs of
`N` (512 bases). `N` never matches anything, itself included.

**Read.** A read r has length L. Both orientations are aligned: strand 0 is
r, strand 1 is its reverse complement.

**Alignment.** An alignment A aligns the read span [x, y) to a reference
interval. Its transcript is a sequence of aligned bases (match or mismatch),
insertions (read bases with no reference base) and deletions (reference
bases with no read base). A starts and ends with an aligned base.

**Scores** (BWA-MEM's defaults):
- σ(A) = #matches − 4·#mismatches − Σ over gap runs of (6 + run length)
  − 5·[x > 0] − 5·[y < L].
- **Loss** λ(A) = (y − x) − σ(A) − 5·[x > 0] − 5·[y < L]. Event by event, λ
  is the sum of:
  - mismatches, 5 each;
  - insertion runs of k bases, 6 + 2k each;
  - deletion runs of k bases, 6 + k each.

  Matches cost nothing.
- **Clipping:** a clipped end of c bases costs c + 5 relative to an
  alignment of the whole read.

**Optimum and loci.**
- **OPT(r)** = max σ(A) over all alignments, both strands, all of G.
- **Same locus:** two alignments are at the same locus when they are on the
  same strand and their reference intervals overlap.
- **SUB** = the best score of an alignment not at the reported one's locus.

**Diagonals.** The *diagonal* of an aligned base is its reference position
minus its read position. A gap run of length k moves the diagonal by k.
An insertion's cells and a deletion's cells lie between the diagonals of
the aligned bases around them.

**Parts and occurrences.**
- **Parts (probes):** disjoint read intervals.
- **Exact occurrence of a part in A:** all its bases are matches, and no
  deletion lies between two of them. A then maps the part, unchanged, onto a
  reference substring at a single diagonal.
- **Occurrence of a part in G:** a position where the reference substring
  equals the part, with no `N`.

## 2. The index

**Lemma I (enumeration).** Let the index hold every N-free q-mer of G that
starts at a multiple of s. Then every occurrence of a part of length
≥ q + s − 1 is found, exactly once, by looking up the part's q-mer at
offset i, for i in [0, s).

*Proof.* An occurrence at position p covers p … p + ℓ − 1, with ℓ ≥ q + s − 1.
Exactly one i in [0, s) makes p + i a multiple of s. The q-mer at p + i lies
inside the occurrence (i + q ≤ ℓ), is N-free, and is indexed. Its hits h give
p = h − i. The other offsets i′ give positions p + i′ that are not sampled. ∎

*Code:* `count_parts` and `enumerate_parts` (core.h), `Checker::occurrences`
(check.cpp). *Mutants:* E3, C4.

**Proposition V0 (index validation).** Suppose:
- every index entry's key equals the reference q-mer at its position, and
  that position is a multiple of s;
- no position appears twice;
- the number of entries equals the number of N-free q-mers at multiples of s;
- within each directory bucket, keys are sorted.

Then the index is exactly the set of sampled N-free q-mers, and a range
lookup (bucket, then binary search) returns exactly the entries with the
queried key.

*Proof.* The entries are distinct sampled N-free positions, by the first
two conditions. They number as many as all such positions, so they are all
of them. Sorting within the bucket fixed by the key's high bits makes the
equal keys contiguous, and the binary search finds that run. ∎

*Code:* `validate_index` (check.cpp), run as `certa check-index`.
*Tests:* three valid indexes accepted, five corruptions rejected.
*Mutants:* C8, C9.

## 3. End-to-end certificates (S0, S1, SR)

Here d(r, ℓ) is the semi-global unit-cost edit distance of the whole read
at locus ℓ, with `N` costing 1. These proofs were first written in
FINDINGS §2; they are restated briefly.

**Theorem 1 (pigeonhole), Theorem 1′ (q-gram threshold t).**
- *Statement:* let S be parts (each ≥ q + s − 1) with all occurrences
  enumerated. Every locus with d ≤ |S| − t has ≥ t parts of S occurring
  exactly there, at diagonals within ±d of the locus's start diagonal.
- *Proof:* an edit touches at most one part, so d edits leave
  ≥ |S| − d ≥ t parts untouched, each occurring exactly. Its diagonal
  differs from the start diagonal by the indels before it, at most d.
  Lemma I enumerates it. ∎
- *Radius:* R = |S| − t.
- *Mutants:* E1, E3.

**Theorem 2 (band).** Banded DP over the cluster's diagonals ± 2R finds
d(r, ℓ) exactly for every such locus. *Proof:* its alignment stays within
±R of its start diagonal, which is within ±R of a member diagonal. ∎
*Mutant:* E4.

**Theorem 3 (best two, in any order).** Clusters are verified keeping the
two smallest distances b1 ≤ b2, each with limit b2 − 1.
- *Statement:* b1 is the minimum. When b1 < b2 ≤ R, b2 is the exact second
  minimum over other clusters.
- *Proof:* a pruned cluster has distance ≥ the b2 of that moment, and b2
  only decreases. ∎
- *Mutants:* E5, E6. *Test:* a metamorphic test reverses the order.

**Theorem 4 (SR).** Two distinct exact full-length matches prove d1 = 0 and
n_opt ≥ 2, under any scoring. *Mutant:* E2.

**Edit attribution.** A substitution or an inserted read base belongs to its
read base; a deleted reference base, lying between read bases j − 1 and j,
belongs to read base j (to position L after the last base). So every edit
belongs to one read position, and touches at most one of any disjoint parts.

**Lemma N (one-edit neighbourhood).** Let p be a read q-mer, aligned with at
most one edit to the reference stretch that starts at position g (the first
reference base the alignment of p consumes, or would consume next). The
reference q-mer at g is then one of: p; p with one base substituted; p
without its base i, followed by any base (read base i missing from the
reference, 0 ≤ i < q); p with a base inserted before its base i, cut to q
bases (a reference base before read base i, 0 ≤ i < q).
*Proof:* by the edit. None: the q-mer is p. A substitution at i: p with
base i changed. Read base i inserted: the stretch is p without base i
(q − 1 bases), and the q-mer at g adds the next reference base. A
reference base before read base i (by the attribution, i < q): the stretch
is p with that base inserted, q + 1 bases, of which the q-mer is the first
q. ∎
- *Built:* `vparts_neighbours` (core.h), at most 1 + 11q keys.
- *Test:* 20,000 random q-mers (q = 8 … 32), one edit of each kind at
  every position, the reference continuing at random; the q-mer at g must
  be a neighbour.
- *Mutants:* V3, V4, V5.

**Theorem A (adaptive parts, pass V).** Let s = 1 (every reference position
indexed), and choose, per read and strand, disjoint read q-mers S, with all
their hits enumerated.
- *(A1) exact parts.* Every locus with d ≤ |S| − 1 edits has an untouched
  part of S (Theorem 1 with t = 1, which holds for any disjoint parts, so
  for parts chosen after the hit counts are known); its hit lies on the
  alignment, and every diagonal of the alignment is within ±d of the
  hit's (they differ by the indels between them). R = |S| − 1.
- *(A2) one-edit parts.* For every part p at read offset a, enumerate every
  position g whose q-mer is in Lemma N's set, as the diagonal g − a. Every
  locus with d ≤ 2|S| − 1 has a part with at most one edit (if every part
  had two, d ≥ 2|S|). By Lemma N its reference q-mer at g is enumerated;
  the alignment's diagonal at p is within ±1 of g − a (the edit may be an
  indel at p's first base), and every other diagonal of the alignment is
  within ±d of that one. R = 2|S| − 1.
- *Verification:* hits are clustered with pad R + 1, so the band of a
  cluster holds every such alignment (Theorem 2), and verified as in
  Theorem 3; R ≤ VMAX = 12, bands of up to BMAX = 96 diagonals (host only).
  The same |S| is used on both strands. The certified d1, d2, ties and SUB
  bound follow as for S1 (`finish_certified`).
- *Support bound (a skip, not a filter):* an alignment with d edits leaves
  ≥ m − d parts untouched (A1), or ≥ m − ⌊d/2⌋ parts with at most one edit
  (A2), and each of them has a hit in the alignment's cluster. So a cluster
  hit by s of the m parts holds only alignments with ≥ m − s (A1) or
  ≥ 2(m − s) (A2) edits. A cluster whose bound exceeds the current limit
  b2 − 1 is skipped: by Theorem 3 its verification could not have changed
  (b1, b2) or its recorded distance, so the output is the same byte for
  byte (checked on 2 M HG002 reads and pairs, every mode, CPU and A100). It
  saves 11 % of `--full-cert`'s time.
- *Choice of parts (any choice is sound):* (A1) the most disjoint q-mers
  whose hits fit the budget, least hits among them (a DP over read offsets,
  `vparts_dp`); (A2) the most disjoint q-mers with the fewest hits, then
  those whose neighbourhoods are cheapest while they fit the budget.
- *No witness:* the checker's probes are exact; pass V records carry none,
  and `--witness` turns pass V off.
- *Tests:* the oracle at radius 12 on 640 reads of 60–150 bases with up to
  13 edits, from unique sequence and every repeat of the test genome, six
  settings (budget 16 … 4096, radius cap 7 and 12): d1 equals the global
  minimum; a not-found read has nothing within R; a unique best with no
  second locus within R has none; threads and verification order change
  nothing; [XL, XU] holds OPT and SUB ≤ SUB_hi; at most `budget` hits are
  enumerated per strand. The DP is checked against brute force.
- *Mutants:* V1, V2, V6–V11. V8 (the larger strand's |S| on both
  strands) keeps the certificate sound, since every chosen part is still
  enumerated in full, but breaks the hit budget, so the budget check kills it.

## 4. The affine local objective

**Lemma L.** Let the parts be disjoint, each of length ≥ 3, and let N(A) be
the parts inside A's span that do not occur exactly in A. Then
λ(A) ≥ 5·|N(A)|.

*Proof.* Charge each event's cost to the parts it touches, with every part
in N(A) receiving ≥ 5. A part touched by an event is one that contains one
of its read bases, or both read bases around it.
- **A mismatch** lies in at most one part: charge 5.
- **A deletion run** of k lies between two consecutive read bases, so it
  touches at most the one part containing both: charge 6 + k ≥ 7.
- **An insertion run** of k consecutive read bases touches parts
  p₁, …, pⱼ, in read order.
  - The parts strictly between p₁ and pⱼ lie wholly inside the run, so
    k ≥ 2 + (j − 2)·ℓmin for j ≥ 2.
  - Its cost 6 + 2k ≥ 10 + 2(j − 2)·ℓmin ≥ 5j holds whenever ℓmin ≥ 3
    (10 + 6(j − 2) = 6j − 2 ≥ 5j for j ≥ 2). For j = 1 the cost is ≥ 8.
  - Split the cost evenly: ≥ 5 per part.

A part in N(A) has a mismatch, an inserted base or a deletion between two
of its bases, so it receives ≥ 5. Each event's charges sum to at most its
cost. ∎

- *Sharpness:* parts of length 2 fail. A 4-base insertion over three parts
  costs 14 < 15; `verify_lemmas` finds it.
- *Verified* exhaustively for parts ≥ 3: all layouts, all transcripts of
  9-base reads, 52.8 M cases.
- *Mechanized* in Lean 4 for transcripts of any length
  ([`lean/Certa/LemmaL.lean`](lean/Certa/LemmaL.lean), `lemmaL`), with a
  simpler charging: every base is credited with its own loss, and an
  insertion run's opening cost of 6 is split as 3 to its first base and 3 to
  its last. The credits sum to at most the loss, and every inexact part of
  length ≥ 3 collects at least 5. The length-2 counterexample is
  `lemmaL_length_two`.
- *Corollary (U_t):* an alignment with fewer than t exactly occurring parts
  (of a set S of m parts) scores at most

  U_t = max over spans [x, y) of (y − x) − 5·max(0, #parts of S inside − (t − 1)) − 5[x > 0] − 5[y < L].

  *Code:* `local_bound` (core.h), `span_bound` (pair.h), `lemma_l`
  (check.cpp). *Mutants:* L1, L2, L4, L5, C1.

**Lemma S (span candidates).** In U_t it suffices to try x in
{0} ∪ {off + 1} and y in {L} ∪ {end − 1}, because the value changes only
where a part enters or leaves the span. For parts ≥ 5, the full span [0, L)
alone attains the maximum.
- *Proof of the second claim:* starting the span just inside part k
  excludes k + 1 parts and saves at most 5(k + 1). It loses
  off_k + 1 ≥ k·ℓmin + 1 bases plus the 5-point clip. With ℓmin ≥ 5 the loss
  is the larger. Symmetrically for the end. ∎
- *Verified:* 181,860 cases (layouts on L = 24, every counted set,
  extra ≤ 2). `span_bound` equals the brute-force maximum on all of them.
  Parts of length 4 give 3,885 counterexamples.
- *So:* mutant L6, which shifts the span start candidates, is
  **equivalent**. CERTA's parts are ≥ 17 bases.
- *Used:* `span_bound` (pair.h) returns the closed form L − 5 per counted
  part whenever the counted parts are disjoint, in order, in [0, L) and
  ≥ 5 long, and tries every span candidate otherwise (mutant P15, the
  closed form for parts of 4, is killed by `verify_lemmas`).
- *Mechanized* (the second claim) in Lean 4 for reads of any length
  ([`lean/Certa/LemmaS.lean`](lean/Certa/LemmaS.lean)): `lemmaS`, every
  span's bound at most the full span's for disjoint parts of length ≥ 5,
  any counted set and any extra; `lemmaS_length_four`, three parts of 4
  where a shorter span wins. The proof counts the parts dropped at each
  end: at most (x + 4) / 5 start before x.

**Lemma W (gaps).** An alignment with gap total G ≥ 1 has λ ≥ 6 + G. So an
alignment scoring above b has G ≤ pad(b) = max(0, L − b − 7).
- *Proof:* a gap run of k costs ≥ 6 + k. ∎
- *Note:* pad(b) = 0 when b ≥ L − 7: such an alignment has no gap at all.
  The window search in pair.h missed this clamp (§5).
- *Mechanized* in Lean 4 ([`lean/Certa/LemmaW.lean`](lean/Certa/LemmaW.lean),
  `lemmaW`): on Lemma E's alignments, a score above b gives gap total
  ≤ max(0, L − b − 7).

**Lemma C (chains).** Let all occurrences of the parts of S be enumerated,
sorted by diagonal, and split where consecutive diagonals differ by more
than pad. Let A have ≥ 1 exactly occurring part and gap total ≤ pad. Then:
- all of A's exact parts' occurrences lie in one chain C;
- every aligned base of A lies on a diagonal in [min C − pad, max C + pad];
- σ(A) ≤ ub(C), the Lemma L bound with C's parts free.

*Proof.* A's exact parts lie on diagonals within G ≤ pad of each other, so
no split falls between them. A's diagonals stay within G of each exact
part's. A's exactly occurring parts are among C's. ∎

*Mechanized* in Lean 4 ([`lean/Certa/LemmaC.lean`](lean/Certa/LemmaC.lean)):
its geometric core, `diag_drift` (two aligned bases of A lie on diagonals at
most G apart; a diagonal moves only at gaps), `diag_within_pad` (with Lemma
W, at most pad(b) apart when A scores above b) and `no_split_within` (no
split falls between two sorted diagonals at most pad apart); and its bound,
`lemmaC_bound` (if every exactly occurring part of A is among C's parts, A
loses at least 5 for each part of its span that is not C's: Lemma L with C's
parts free, so σ(A) ≤ ub(C)).

*Mutants:* L7, C3.

**Theorem L (tier SL, certified local optimum).**
- *Setup:*
  - floor = U_t;
  - pad = pad(floor);
  - chains built as in Lemma C;
  - every chain with ub > floor is evaluated by banded DP over its diagonals
    ± pad, keeping the best two scores s1 ≥ s2 (initially floor);
  - a chain with ub ≤ s2 is skipped.
- *Statement:* if s1 > floor, then OPT = s1.
- *Proof:* let A score above s1.
  - A has ≥ t exact parts (else σ ≤ floor) and gap total ≤ pad (Lemma W),
    so it lies in a chain C (Lemma C).
  - If C was evaluated, the DP saw A, so σ(A) ≤ s1.
  - If C was skipped, σ(A) ≤ ub(C) ≤ s2 ≤ s1. ∎
- *Mutants:* L1–L8.

**Corollary L-long (long reads, Aim 6, `tools/lr_ceiling --certify`).**
- *Setup:*
  - the parts are Theorem G's partition at τ, with t = 1. Every occurrence
    is enumerated (Lemma R), and stretches where no part starts are left
    uncovered;
  - lb is the score of a known alignment, and lb > U₁;
  - the chains are built with pad = L − lb − 7;
  - every chain whose Lemma L bound (its parts free) exceeds the best score
    so far is evaluated by banded DP over its diagonals ± pad.
- *Statement:* OPT = max(lb, the best DP score).
- *Proof:* Theorem L with floor = lb.
  - An alignment above lb has an exact part, because lb > U₁.
  - It has gap total ≤ pad (Lemma W), so it lies in a chain (Lemma C).
  - Either the DP saw it, or it scores at most the chain's bound, which is ≤
    the best found.
  - Lemma L needs only disjoint parts of length ≥ 3, not a tiling: uncovered
    stretches are simply not charged. ∎
- *Checks* (`--verify`):
  - every part's occurrence count is recounted from a second anchor, and U₁
    recomputed by brute force;
  - a full DP around the known locus never exceeds the proven OPT.

**The band DP row (`band_row`; both long-read certificates).** One row of the
banded Gotoh DP, W cells at a time (W = 8 with AVX2, else 4; NEON on
aarch64). With h0 = max(m, ins), the deletion state unrolls to
D[b] = max over b' < b of (h0[b'] + b') − b − 6, because a deletion never
follows its own opening better than it extends it.
- Taking b' ≤ b adds h0[b] − 6, which never beats h0[b]. So
  H[b] = max(h0[b], max over b' ≤ b of (h0[b'] + b') − b − 6): an inclusive
  prefix maximum, computed by log₂ W shifts within a vector and a carry
  across vectors.
- H, I and the row's best m equal the scalar recurrence's values exactly.
  Every h0 is a real score (a piece's start value is ≥ −5), so the two can
  differ only in unreachable sentinel values of D.
- *Tests:* exact equality with `band_row_scalar` on 20,000 random rows
  (sentinels, N bases and first rows included), on x86 with AVX2, x86 with
  SSE and aarch64. The certificates' outputs on 500 HiFi reads are
  identical with and without it.
- *Mutants:* LR28–LR31 (a missing shift step, a deletion 1 too cheap in the
  vector body and in the tail, the carry kept per lane).
- *Mechanized* in Lean 4 ([`lean/Certa/BandRow.lean`](lean/Certa/BandRow.lean),
  `vec_eq_scalar`): the scalar recurrence and the vector form (the inclusive
  prefix maximum with a carry) give the same row, for rows of any width,
  whenever every h0 is at least the sentinel.

**The traceback DP, vectorized (`affine_fill_vec`; tiers PR and SL, the
reported CIGAR).** `affine_align` fills a band of B diagonals with
traceback bits, then traces back. Its fill runs 4 cells at a time (32-bit
lanes) when the padded band lies inside the reference, and must give the
scalar fill's (`affine_fill_scalar`) values and traceback bytes in every
cell, sentinel cells included, so the traceback, and therefore every CIGAR,
is unchanged.
- *E and the match term* read only the previous row, so they are
  computed lane-wise as in the scalar loop.
- *F, the deletion state,* is F[b] = max(hc[b−1] − 7, F[b−1] − 1) with
  hc = max(h0, F) and F[0] = NEG. Opening from an F cell
  (F[b−1] − 7) is dominated by extending it (F[b−1] − 1), so
  F[b] = max(h0[b−1] − 7, F[b−1] − 1). Unrolled, this is exactly
  F[b] = max(NEG + 6, max over b' < b of (h0[b'] + b')) − b − 6 for every
  integer input, so unlike the band DP row above no "real score" premise is
  needed. It is an exclusive prefix maximum: two shifts within a vector and
  a carry that starts at NEG + 6.
- *The bits.* "F extends F" at b is F[b−1] − 1 > hc[b−1] − 7, read from the
  previous lane. The H source compares the same values in the same order as
  the scalar loop. The best end cell is taken lane by lane, in order, so ties
  go to the same, first cell.
- *Memory:* each vector stores its four traceback bytes whole. Past a row's
  end they land on the first cells of the next row, which is written later;
  after the last row they land past every cell the traceback reads, still
  inside `tb` ((LMAX + 1) · BMAX bytes; a band whose width is not a multiple
  of 4 is narrower than BMAX = 96).
- *Tests:* every traceback byte and the best cell equal the scalar fill on
  4,000 random bands per seed (reads with N, start ranges, bands up to
  BMAX). On 2 M HG002 pairs the SAM and fallback files are byte-identical.
- *Mutants:* E10–E13 (a deletion one point too cheap, the F-extension bit
  off by one point, ties to the last cell, the start range one cell short).
  E9, the same start-range fault in the scalar fill, is caught by the same
  test. An inclusive prefix (b' ≤ b) would change F but no cell value and no
  bit: it adds h0[b] − 6 to F[b], which never exceeds h0[b] (so neither hc[b]
  nor the H source changes), and when it raises F[b] the next lane's
  "F extends F" test, F[b] + 6 > hc[b] = h0[b], stays false. A first mutant
  of that form survived the tests for this reason and was replaced.
- *Mechanized* in Lean 4 ([`lean/Certa/AffineFill.lean`](lean/Certa/AffineFill.lean),
  `vec_eq_scalar`): within a row of any width, the scalar loop and the
  vector form give the same F, the same cell value and the same "F extends
  F" bit in every cell, for any integers.
- *16-bit lanes (`affine_fill_vec16`, 8 cells at a time; used whenever the
  band padded to 8 lies inside the reference).* The same operations with
  NEG = −16000 instead of −2²⁰. Every value the fill compares is either a
  real score, above −9 LMAX − 5 (a cell loses at most 9 points a row), or
  NEG plus an offset in (−9 LMAX − BMAX, LMAX); so no lane wraps, real scores
  stay above every NEG-derived value, and two NEG-derived values compare as
  their offsets do, whichever NEG they start from. Every comparison, bit and
  best cell is therefore the same; a best derived from NEG (no allowed
  start) is returned shifted back to the 32-bit NEG. *Tests:* the same 4,000
  bands per seed, every byte. *Mutants:* E22 (the prefix maximum without its
  4-lane step), E23 (NEG returned in 16-bit form).

**The edit-distance band (`band_distance_vec`; tiers S0/S1 and S2's
search).** `band_distance_scalar` is the unit-cost semi-global DP of a read
on a band of B ≤ 48 diagonals, stopping with limit + 1 once a whole row
exceeds the limit. Two vector forms give its result for every input.
- *16-bit lanes, 8 cells:* match and insertion read the previous row; the
  deletion step cur[b] = min(v[b], cur[b−1] + 1) unrolls to
  cur[b] = b + min over b' ≤ b of (v[b'] − b'), an inclusive prefix minimum.
  The row minimum is min v (every cell is at least it, and its cell keeps it).
- *8-bit lanes, 16 cells, capped at cap = limit + 1* (limit ≤ 60, the
  band's window inside the reference; every caller's limit is ≤ S2_MAX).
  Each recurrence term is non-decreasing in its argument and adds ≥ 0, so
  min(D, cap) satisfies the recurrence with every term capped (cells outside
  the band count as cap). Row minima never decrease (each cell is at least
  some cell of the row above), so the scalar result is
  min(final row minimum, limit + 1), and so is the capped one. It stops once
  every cell is at the cap.
- *`hamming_vec`:* 16 positions at a time, the count clamped to limit + 1
  as the scalar loop leaves it.
- *Tests:* 20,000 random bands and windows per seed against the scalar
  forms: reads with N, bands past either end of the reference, reads copying
  a window across a contig's N padding (N facing N costs 1), reads with a
  5–13-base deletion starting on diagonal 1 or 2 (the deletion chain crosses
  most lanes of one vector), limits up to 14.
- *Mutants:* E14 and E15 (a prefix-minimum step dropped), E16 (the cap one
  too high), E17 (lanes past the band not reset), E18 and E19 (N matching N).

**The score-only band (`band_score_vec`; pair windows, chains, tier R).**
Each row in one 8-lane pass: the same int16 values as `band_score_scalar`
(substitution, start range, insertion, band_del16's deletion maximum, the
row's best), lanes past the band masked out of the best. With a threshold
θ, only scores above θ must be exact: an alignment continuing from row i
gains at most a point per remaining base (≤ H + L − i), and one starting
later starts at −kClip (≤ L − i − kClip), so the DP stops once both bounds
are ≤ θ, returning the exact score when it is above θ and the best so far
(≤ θ) otherwise. `window_search` passes θ = max(best band so far, its
threshold t): a band at or below θ can change neither its result nor the
band it reports, which callers read only when the result is above t.
*Tests:* equality with the scalar form, and the threshold contract, on
4,000 random bands per seed. *Mutants:* E20 (a prefix-maximum step
dropped), E21 (stopping one point early).

**Other kernels, same results.** `repeat_detail::match_run` (tier R's
exact-copy checks) counts matching bases 8 at a time with a word test that
cannot carry between bytes (bases are 0–4); tested against the scalar count
on 20,000 windows, mutant E24. `lookup_bucket` scans a bucket of at most 64
entries linearly for the first key ≥ k and the first > k (the keys are sorted
within a bucket), mutant E25. Tier R's lookups go through `lookup_batch`
(the same ranges, prefetched), and so do `find_copies`'s (the same rarest
q-mer, the first of equal counts); `find_copies` first takes the range of
any key the read's own lookups already gave (a range depends on the key
alone), so it looks up only the q-mers of A*'s reference string that the
read does not share. In `band_score_vec`, a row whose start range
excludes no cell of the band gives every lane the start value, the lanes
past the band included: no cell inside the band reads them (the deletion
maximum runs left to right, and the insertion term of the last cell takes
cell B, reset to minus infinity every row); mutant E26. It also keeps the
band's reference window as 16-bit lanes, once per call, instead of widening
it in every row. `map_cpu` prefetches the next reads'
directory entries and buckets, and tier R and `find_copies` the reference
bytes of the hit 16 ahead of the one being compared; a prefetch reads
nothing the computation sees.

**Reading and scheduling, same output.** None of the following changes a
byte of the output; each is checked by comparing whole SAM/FASTQ outputs
with those of the previous build (single-end and paired, with and without
intervals, CPU and GPU, default and 7,777-read batches).
- *FASTQ batches.* `MappedFastq::next_spans` finds the next batch's record
  boundaries on several threads where that is exact: the bytes expected to
  hold the batch are cut into pieces, the threads count the newlines in
  each, and if no line among them is empty ("" or "\r"), records are
  exactly four lines from the batch start, so every fourth newline ends one,
  which is what the serial scan finds (it only differs at empty lines
  between records, which it skips, and at a stray '\r' before a record).
  The counts tell each thread which of its piece's newlines those are and
  where they go; if a record would start with '\r', all of them are
  dropped. Otherwise, and for whatever the pieces do not hold whole, the
  serial scan runs. Hence the bytes scanned only decide how much the serial
  scan has left (mutant S5, half of them, is equivalent; so is S2, see
  §9a).
  *Test:* six random files (LF and CRLF, rare empty lines and stray '\r'
  between records, empty reads, no final newline) in batches of 1 to 9,000
  records on 1, 3 and 8 threads give the written records. *Mutants:* S1, S3, S4.
- *Exact shortcuts for one-edit reads.* (a) `evaluate_clusters`: when a
  cluster's Hamming upper bound is 1, the band's edit distance is 0 or 1,
  and it is 0 only on a diagonal without a mismatch (an alignment with no
  edit has no gap), so one Hamming check per diagonal of the band gives the
  banded DP's distance. (b) `align_best` with d1 = 1 and an ungapped
  alignment with one mismatch: d1 is the band's minimum edit distance, so
  that alignment scores L - 5, a gapped one at most L - 7, a clipped one at
  most L - 6 and an ungapped one with more mismatches less; the affine
  fill's first best end cell is then in row L on that diagonal, its
  traceback is the ungapped path, and the fill is skipped.
  *Test:* 6,000 random bands from unique sequence and repeats (reads with
  no or one substitution, or an N): `band_distance` with limit 1 equals the
  zero-mismatch check, and `affine_align` returns the first ungapped
  one-mismatch alignment (CIGAR LM, NM 1, score L - 5). *Mutants:* those of
  the replaced code (E9-E19, E22, E23) are still killed.
- *Fused stages.* Without a GPU, each batch runs every pass on one chunk of
  64 reads (32 pairs) after another, the threads taking chunks in turn,
  instead of each pass over the whole batch. A read's passes see only that
  read (its mate, in the pair pass), and a re-run read gets exactly its
  single-pass result (§3), so every read's result, and the formatted
  output written in input order, are the same.
- *Memory.* `MappedFastq::next_spans` drops the pages of the records parsed
  before the call (`MADV_DONTNEED`); the mapping is private and never
  written, so a page read again comes back from the file and every byte
  read is the same. The bucket directory is held as 32-bit offsets:
  `load_index` converts each of the file's 64-bit offsets exactly and
  rejects a file with one ≥ 2^32 (an index of a reference shorter than
  2^32 bases has fewer than 2^32 entries), so every lookup reads the same
  values, and Proposition V0 (`certa check-index`) checks the converted
  directory, which equals the file's. Files keep their format; old ones
  load. *Tests:* the directory survives the save/load round trip; an
  offset of 2^32 + n is rejected.

**Pruning the band (`band_best` with a floor; Corollary L-long).** The DP
needs only alignments above the best score so far, the floor. A cell (or
insertion state) of value v at read base f leads at most to
v + (L − 1 − f), since each later base adds at most 1; if that is ≤ the
floor, the cell is dead.
- Every cell on the best path to a live cell is live: its value is lower by
  at most the bases between them, and the bound grows by as many. So
  dropping dead cells leaves every live cell's value exact, and the end of
  any alignment above the floor is live. The DP's result is exact when it
  exceeds the floor, else at most the floor; max(floor, result) is
  unchanged.
- *The rows computed:* while a new piece can still lead above the floor
  (start + 1 + (L − 1 − f) > floor), the whole band. After that, a live
  cell's best path holds at least two aligned pairs (one pair and a gap is
  already below a new piece). Removing its last aligned pair moves the rest
  of the path up one row on the same diagonals and loses at most 1. So the
  cell above is live, and row f's live cells lie in the previous row's live
  range [c0, c1). Each row is computed on that range, and the dead cells at
  its ends are dropped.
- On HiFi, 35.5 % of the band's cells are live, and 35 % are computed.
- *Tests:* against the full DP on bands of random widths and offsets around
  each planted piece, with floors around the best (equal above the floor,
  at most the floor otherwise); every certificate on 242,534 HiFi reads is
  unchanged.
- *Mutants:* LR34–LR37 (the live test 1 too strict; the row range one cell
  short on either side; new pieces cut off 3 rows early).
- *Mechanized* in Lean 4 for alignment paths
  ([`lean/Certa/Prune.lean`](lean/Certa/Prune.lean)): `prefix_live` (every
  cell on a path to a live cell is live) and `above_live` (in a row where no
  new piece can lead above the floor, a live cell's path has two aligned
  pairs, and dropping one, `remove_pair`, gives a live path to the cell
  above). The scores are band_best's: start 0 or −5, pairs +1 / −4, a gap
  opening −7 and extending −1. That the DP's cell value is the best path
  ending there is Gotoh's recurrence, and is not mechanized.

**Jump (split) alignments (Aim 6 follow-up; `certa/longread.h`).** A long
read that crosses a structural variant has no good single local alignment.
- *The objective:* a jump alignment is a sequence of pieces A₁ … A_k, each a
  gapped local alignment of a read interval [a_j, b_j) on its own strand and
  locus, in read order (b_j ≤ a_{j+1}). It scores
  J = Σ σ(A_j) − P (k − 1) − 5 [a₁ > 0] − 5 [b_k < L], where σ has no clip
  penalties and read bases outside the pieces score 0.
  - k = 1 is the local objective.
  - P = 10 is how BWA-MEM scores a split read: two local alignments, each
    clipped at the junction.
  - The default is P = 30, so indels up to 24 bases stay gaps: a gap of k
    costs 6 + k, a jump P.
- *Lemma L-J:* if no piece holds an exact occurrence of a part of its strand,
  J ≤ U_J, the maximum over decompositions of
  Σ [(b_j − a_j) − 5 (parts of strand s_j inside [a_j, b_j))] − P (k − 1) −
  the end clips.
  - *Proof:* each piece is a local alignment of its read interval. Lemma L,
    applied to it without clip penalties, charges ≥ 5 for each inexact part
    inside it, disjointly. Summing over the pieces gives a decomposition's
    value, which is at most U_J. ∎
- *Computing U_J:* `lemma_l_jump` computes U_J exactly in one pass over the
  read. Its states are: inside a piece of strand s (with or without its
  current part covered from its first base), or between pieces.
  - *Verified:* against a brute force over all decompositions, on 210,000
    random two-strand part layouts and penalties
    (`tests/verify_lemmas.cpp`).
  - *How it compares with U₁:* U_J ≥ U₁. They differ only where the strands'
    partitions skip different stretches; on HiFi reads U_J − U₁ is 0.4 on
    average, up to 628.
- *A limit:* a novel insertion of length g, absent from the reference, can
  be a piece of its own that no part witnesses. Its bound is about
  g (1 − 5/ℓ) − 2P, where ℓ is the part length. So a long novel insertion
  cannot be certified exactly by exact parts; such a read keeps an
  interval.
- *Measured (bound side):* see proposal §6.6.

**Theorem L-J (the split optimum; `certify_jump`).**
- *Setup:*
  - lb ≤ OPT_J and lb > U_J;
  - *raising lb:* each round first combines the evaluated chains' pieces
    alone, which gives a real alignment. lb is raised to its score, so it
    stays ≤ OPT_J. Everything below uses the current lb, with
    pad = L − lb − 7;
  - chains of part occurrences are built per strand with the first pad. A
    later, smaller pad only coarsens that grouping, so Lemma C still holds
    for it. A *piece
    of chain C* holds an exact occurrence of a part of C, so its read
    interval contains that part. A piece holding no exact part of its strand
    is *unwitnessed*;
  - chains are *evaluated* in rounds. An evaluated chain C gets a read
    window W_C. Its pieces are then computed exactly: a banded DP over its
    diagonals ± pad, on the rows of W_C, in which a piece starts from the
    best prefix value minus P (or −5 / 0 for the first piece);
  - strand-1 chains run on the forward read against the reverse-complemented
    reference (diagonal N − L − d), so every chain advances with the read. A
    pass over the reversed read runs against the reversed reference and its
    complement, on the mirrored parts.
- *The values of a round:*
  - pre[a]: the best decomposition whose pieces all end at or before a. The
    evaluated chains' pieces are exact on their windows. The unevaluated
    chains' pieces are bounded by Lemma L with the union of their parts free
    (one type per strand). Unwitnessed pieces are bounded by Lemma L;
  - suf₂[b]: the same over pieces starting at or after b, from the same pass
    over the reversed read;
  - suf₁[b]: that pass without the unevaluated chains;
  - with st(a) = max(−5 [a > 0], pre[a] − P), en_i(b) = max(−5 [b < L],
    suf_i[b] − P) and V_C(a, b) = Lemma L for [a, b) with C's parts free.
- *Pruning:* pot(C) = max over [a, b) containing a part of C of
  st(a) + V_C(a, b) + en₁(b). Each round evaluates chains with pot(C) > lb:
  in the first round the one with the best single-piece bound, then the best
  by pot. The rounds end when no unevaluated chain has pot(C) > lb.
- *Windows:* when C is evaluated, W_C is the smallest interval holding every
  [a, b) that contains a part of C and has st(a) + V_C(a, b) + en₂(b) > lb.
- *The static path:* the first round's pre and suf₂ bound every alignment,
  because no chain is evaluated yet. So pot from them, with both-sided
  values, prunes in one step, and windows from them hold.
  - All chains with that pot above lb are then evaluated together, and the
    final pass follows.
  - It is taken when the rounds would cost more than half of it.
  - For reads where most chains need a DP, it costs the old single pass,
    instead of rounds that redo the evaluated chains each time.
- *The final pass:* the evaluated chains' exact pieces, with (upper) or
  without (lower) the unwitnessed pieces' Lemma L bounds.
- *Statement:* OPT_J ∈ [max(lb, lower), max(lb, upper)]; equal ends prove it.
  If a cell cap stops the rounds, OPT_J ∈ [lb, max(lb, U)], where U is the
  full value of the last pre pass.
- *Proof:* let A be a jump alignment above lb.
  - Each piece's gap total is ≤ pad: its loss is part of A's, which is
    < L − lb (Lemma W). A piece holding exact parts of its strand has them all
    in one chain C (Lemma C). So it lies on C's diagonals ± pad, and Lemma L
    with C's parts free bounds it.
  - *Windows, by induction over the rounds.* Claim: every piece of A of an
    evaluated chain lies in that chain's window. Let C be evaluated in round
    t, and p = [a, b) a piece of C in A.
    - The pieces of A before p are of three kinds: of chains evaluated
      earlier (in their windows by induction, so bounded by the exact DP); of
      chains unevaluated at t, C among them (Lemma L with the union free); or
      unwitnessed. So pre[a] bounds them.
    - Likewise suf₂[b] bounds the pieces after p.
    - So st(a) + V_C(a, b) + en₂(b) ≥ A > lb, and [a, b) ⊆ W_C.
  - *The pruned chains.* Suppose A uses a chain left unevaluated. Let p =
    [a, b) be A's last piece of such a chain C.
    - pre[a] bounds the pieces before p, as above.
    - The pieces after p are of evaluated chains (in their windows) or
      unwitnessed, so suf₁[b] bounds them.
    - So A ≤ pot(C) ≤ lb, a contradiction.
  - So every piece of A is either a piece of an evaluated chain in its window
    or unwitnessed, and A ≤ upper. The lower layer combines real pieces
    only, so it is attained.
  - Under the cap, the last pre pass bounds every piece of A in the same way,
    so A ≤ U.
  - *Raising lb* only shrinks the set of alignments to bound. A window set
    at an earlier, lower lb still holds every piece of an alignment above
    the current one.
  - *The static path:* every piece around a piece of C is bounded by the
    first round's values, which need no exact chain. So the window and the
    pruning arguments apply directly, with no induction. ∎
- *Why two suffix values:*
  - pruning bounds an alignment at its *last* piece of an unevaluated chain,
    so the unevaluated chains are needed on one side only. suf₁ ≤ suf₂, so it
    prunes more;
  - a window needs both sides, because an alignment may hold unevaluated
    pieces after a piece of C.
- *Verified* against brute force on 20,000 random layouts
  (`tests/verify_lemmas.cpp`): pre, suf₁ (through the reversed pass on the
  mirrored parts), pot (containment included) and the window each equal
  their definition.
- *Tests* (`tests/test_longread.cpp`):
  - a synthetic genome with planted deletions, small deletions, novel and
    diverged insertions, inversions, translocations, duplications, ragged
    ends, three loci (three chains in the optimum, the middle one
    reverse-complemented), and two loci joined by a diverged copy;
  - against an exact brute-force DP of the jump objective over the whole
    genome, both strands: every proven OPT_J equals it, and every interval
    contains it;
  - this holds from the known lb, from the weakest admissible lb (U_J + 1)
    and from lb = OPT_J − 1 (the narrowest band). Each is run three ways:
    with the default batch; with one chain per round, so that every pruning
    decision rests on the exact values of the chains evaluated before it;
    and on the static path;
  - under a small cell cap, the capped interval contains OPT_J;
  - every proven local optimum (Corollary L-long) equals the brute force
    with P = ∞.
  - *Mutants:* LR1–LR27. They cover pads; pruning; unwitnessed pieces; the
    strand-1 targets of both passes; the clip and jump penalties; Lemma L's
    charge and free parts; chain splitting; the prefix union type; the
    reversed pass's band, rows, parts and free flags; the suffix index; the
    windows (one-sided values, one base short at either end); the containment
    state; the capped interval; lb raised to a bound instead of a real
    alignment; and the static path's pot, set and windows.
- *Limits:*
  - an unwitnessed piece that pays off (a novel or diverged insertion) leaves
    an interval;
  - a read with a long lossy stretch, such as an insertion of repeat
    sequence:
    - while any chain covering the stretch is unevaluated, the union bound
      lets the prefix cross it almost free, so many chains look viable;
    - the unwitnessed bound (about 0.7 per base for parts of about 16 bases)
      leaves an interval about 0.7 × the stretch wide;
  - measured: proposal §6.6.

**SL's SUB bound (Aim 3).** SUB ≤ max(s2, the best alignment in the chosen
chain that starts before the reported one or at/after its end).
- *Proof:* an alignment at another locus outside the chosen chain is bounded
  as in Theorem L, by s2. One inside the chosen chain does not overlap the
  reported interval [p, p + span), so it starts < p or ≥ p + span. The start
  ranges cover both cases; the first is a superset. ∎
- *Mutants:* A4, A10, L1 (the planted floor reads put SUB exactly at the
  floor).

**Lemma E (edit distance to local score).** Let A be a local alignment whose
end-to-end completion has d ≥ 1 edits. Its completion aligns the clipped
bases diagonally, each counted as an edit in the worst case. Then
σ(A) ≤ edit_bound(L, d) = L − d − (d ≥ 2 ? 5 : 4).

*Proof.* L − σ(A) is the sum of event costs. Compare each event's cost to the
edits it adds:
- a mismatch: 5 for 1 edit;
- an insertion of k: 6 + 2k for k edits;
- a deletion of k: 6 + k for k edits;
- a clipped end of c bases: c + 5 for ≤ c edits.

So L − σ ≥ d + Σ(extras), with every extra ≥ 4. If d = 1 there is an event,
so L − σ ≥ d + 4. If d ≥ 2, either ≥ 2 events (extras ≥ 8), or one event
carrying ≥ 2 edits, which is a gap or a clip (extra ≥ 5). ∎

- *Tight:* one mismatch (d = 1), or a clipped end of d bases (d ≥ 2).
- *Verified* exhaustively: 8.1 M clipped transcripts of 8-base reads,
  attained for d = 1 … 4.
- *Mechanized* in Lean 4 for reads of any length
  ([`lean/Certa/LemmaE.lean`](lean/Certa/LemmaE.lean)): `lemmaE` (with the
  score defined as BWA-MEM's and shown equal to span − loss, `span_eq`),
  and `lemmaE_attained`, the bound attained for every d ≥ 1 by an alignment
  with an aligned base. The proof carries the "extra" through the
  transcript: ≥ 4 beyond the edits for one edit, ≥ 5 for two or more, and
  1 per further base of an insertion run already open.
- *Mutants:* A1, A5.

**Lemma O (overlap inside one band).** Let A and B be alignments whose
aligned bases all lie on diagonals of one band of w diagonals, and suppose
their reference intervals do not overlap. Then σ(B) ≤ L − σ(A) + w − 1.
- *Proof:* say B lies right of A. B's first aligned base x_B maps at or past
  A's last, so x_B + d_B ≥ y_A + d_A, with both diagonals in the band. Hence
  x_B ≥ y_A − (w − 1). B spans ≤ L − x_B ≤ L − y_A + w − 1 read bases, and
  y_A ≥ σ(A). Symmetrically on the left. ∎
- *In the code:* `process_read` uses the looser L − score + 2w + 6.
- *Why no real alignment reaches past Lemma E for L ≥ 98.* A certified S0/S1
  alignment with R ≤ 5 scores ≥ L − 8R ≥ 58 (an edit costs at most 8, a
  1-base insertion), and w ≤ 48. So the true in-band maximum
  L − score + w − 1 is below edit_bound(L, R + 1) ≥ L − R − 6.
- *So:* lowering the code's term (mutant A2) can tighten SUB_hi, but never
  below a real alignment. A2 is **equivalent** for these reads. It survives
  every test, as it should.

**Proposition E′ (S0/S1 interval and SUB).** Let a read be certified at
radius R, with best distance d1, tie count n_best and second distance d2.
Let d* = d1 if tied, else d2 if d2 ≤ R, else R + 1. Let w be the reported
cluster's band width. Then:
- OPT ≤ max(score, edit_bound(L, d*));
- SUB ≤ max(edit_bound(L, d*), min(score, L − score + 2w + 6)).

*Proof.*
- **Alignments outside the reported cluster's band.** Every locus outside
  the reported cluster has end-to-end distance ≥ d* (Theorems 1–3). Any
  alignment there scoring above edit_bound(L, R + 1) completes within R edits
  (Lemma E), so it lies in some other cluster, of distance ≥ d*.
- **Alignments inside the band** score ≤ score, the band optimum. A
  non-overlapping one there is bounded by Lemma O.
- **The rest:** Lemma E and monotonicity of edit_bound. ∎

*Mutants:* A1, A3, A5.

## 5. Pairs (Theorem P) and S2

**Objective.** σ(A₁) + σ(A₂) over proper pairs: opposite strands, with the
reverse mate's start 0 … D after the forward mate's.

**Lemma P0 (pair floor).** A proper pair with no exact enumerated part in
either mate scores ≤ U₁ + U₂ (Lemma L per mate). The pair floor is
max(U₁ + U₂, L₁ + L₂ − 7 − 47, L₁ + L₂ − max_loss). Pairs above it have
gap total ≤ pad = max(0, L₁ + L₂ − floor − 7) in each mate (Lemma W).

*Mutants:* P1 (family A plants a pair exactly at U₁ + U₂), P2 (family B
plants a 46-base deletion at pad 47).

**Lemma WS (window search).** Let y be a mate of length L with start range
[smin, smax]. Window parts: ~12-base pieces of y, scanned directly in the
reference. Let t = max(span_bound(all window parts), L − 7 − 47, need) and
pad_w = max(0, L − t − 7). Then window_search returns the best score of y
over alignments starting in [smin, smax], and every alignment it does not
return scores ≤ t.

*Proof.* Let A score above t.
- It has ≥ 1 exactly occurring window part (Lemma L, t = 1).
- Its gap total is ≤ pad_w (Lemma W).
- It ends before smax + L + pad_w, so the scan sees all its exact window
  parts.
- They lie in one chain (Lemma C), whose bound is ≥ σ(A), and the chain's
  bands cover A.
- Chains are processed best bound first and stop once a bound is ≤ the best
  found. So A is either found, or bounded by a found alignment. ∎
- *Tiles:* in near_copy's searches, window_search first aligns tiles of the
  bands' union, with the same result (Lemma NT, §7).

**Bug found (fixed).** The code computed pad_w = L − t − 7 without the clamp.
For t > L − 7 (a high `need`) the band was empty, so even an exact partner
was missed.
- *How it surfaced:* the new S2 oracle (seed 2, pair 110). The union window
  around a mate placement reported "nothing above 145" while a perfect mate
  (150) lay inside it.
- *Mutant:* P14 (the clamp removed). Inside Theorem P a partner's own
  anchor usually covers what the clamp-free search misses, so the pair
  oracle alone does not reliably catch it. The lemma is therefore also
  tested directly: windows around each threshold-family mate (centred on
  its best start, ending there, starting there), thresholds up to
  need = L − 2, against a brute-force oracle of the best alignment starting
  at each position.

**Theorem P (certified proper pair).** Statement and proof as in FINDINGS §2.
The proof uses only Lemmas P0, C and WS:
- every pair above the floor has an exact part in some mate x, so it passes
  through an anchor (a chain of x) and a partner in that anchor's union
  window;
- the anchors' bounds, and the `up` values of the evaluated ones, cover all
  pairs;
- certification requires every bound other than R1's own to be ≤ R1.

*Mutants:* P1–P3, P5–P7, P9, P10, P14, P17. Families A, B, D and E put pairs
at the floor, the band pad, the window threshold and the window chain skip.
The direct Lemma WS test catches P14.

*Partner lookup.* The chains of mate y within reach of an anchor (their
start ranges [slo, shi] meet its partner range) are found by binary search,
not by a scan of every chain. `build_chains` emits a strand's chains in
diagonal order, each starting more than pad diagonals after the previous
one's last, so on a strand both slo and shi increase strictly and the chains
meeting a range form one index interval: the same chains, in the same order,
as the scan. P17 (the other strand's interval) is killed.

**Proposition P2 (S2).** S2 bounds every proper pair P′ that differs from R1's
pair P* = (A₁*, A₂*) in some mate, i.e. that mate does not overlap.

*Proof.* Let P′ score above the floor. It passes through some anchor C, a
chain of mate x.
- **C is not one of R1's anchors.** Then P′ ≤ the value C contributed to
  S2. That is its bound, if skipped; its dynamic bound; the smaller of its
  `up` and its dynamic bound, if evaluated; or, if C held an earlier R1, the
  `upb` added when R1 moved on. The dynamic bound leaves out partners in
  finished chains, whose own evaluation bounded those pairs. It sums chain
  bounds, so it holds whatever band an evaluation narrows to.
  - *An evaluated C narrows x's band to its `relevant`:* a P′ whose x leaves
    the band scores ≤ relevant. `up` ≥ s_x + need = relevant covers it. When
    no pair in the band can exceed relevant (s_x + L_y ≤ relevant), C adds
    s_x + L_y for those and, after the anchor loop, the smaller of relevant,
    its full band's best + L_y (the full band holds the x of every pair
    above the floor) and its dynamic bound for the rest.
- **C is one of R1's anchors** (it realized P*). Then C's `up` ≥ P′, but
  `up` is about R1 itself and is not in S2. A mate that does not overlap
  R1's lies wholly left of it (ending before its start p) or starts at or
  after its end. Let cut = p − L − kPadMax for that mate. Split by mate x:
  - *x overlaps A_x\*:* then y does not overlap A_y\*, and y starts in C's
    union window. Let s_x be C's best for x.
    - y starts at or before the cut, or at/after A_y\*'s end: P′ ≤ s_x + (the
      window search over those start ranges).
    - y starts after the cut: it lies wholly in [cut + 1, p), so P′ ≤ s_x +
      (the exact best alignment of y there: window_fill's DP, whose
      alignments all end before p).
  - *x does not overlap A_x\*:* x starts in C at or before the cut, or
    at/after A_x\*'s end (the chain search over those start ranges), or after
    the cut, wholly in [cut + 1, p) (window_fill's DP, any alignment there).
    P′ ≤ that + max(fu, thr), which bounds any partner in the union window.
  - *Pairs at or below the anchor's `relevant`:* its bands were narrowed to
    that level, and S2 ≥ relevant covers them.
- **Finally,** S2 is capped at R1 = OPT. ∎

**Bug found (fixed).** Before Aim 5, S2 left out R1's anchors entirely. On
tandem-repeat pairs, a second partner in the winning window, often an exact
tie, went unbounded. For example, S2 was 246 while another pair also scored
275 = R1. The pair MAPQ was overstated.
- *How it surfaced:* the S2 oracle (best other proper pair, whole
  reference) failed 9 times on the old code.
- *Mutants:* P11, P12, P13.

**Looseness found (fixed): shifted copies of R1's own mates.** Until
2026-12-19 the searches before R1's mates took every alignment starting
before A\*'s start p, including those reaching into A\*. Such an alignment
is R1's own one shifted, not another pair, and the cheapest is one base to
the left with a 1-bp deletion:
- It costs 7 when the base before the mate repeats the mate's first base,
  and 12 at most (a mismatch and the deletion).
- So S2 was never more than 12 below R1, and only 7 below whenever a mate
  started after a repeated base. That is sound, but it hid every larger
  margin, however deep the proof.
- *How it surfaced:* labelling Test B's PR pairs (VALIDATION_RESULTS.md,
  "Labels from the pair certificate"). On 200,000 HG002 pairs proved to
  depth 40, no PR pair had R1 − S2 above 12. Of the 2,588 at 7, 97 % had a
  mate starting after a repeated base; of the 2,362 at 8–12, none had.
- *The fix:* the split at the cut above. Starting at or before the cut, an
  alignment reaching p has over kPadMax deleted bases, so it scores at most
  L − 7 − kPadMax, at or below the window threshold; the searches there are
  unchanged. After the cut, the exact DP sees only alignments wholly left of
  p (about L × (L + kPadMax) cells per mate).
- *The DP is mostly skipped:* when none of the mate's window parts occurs
  exactly in [cut + 1, p), Lemma L bounds every alignment there by
  span_bound over the parts (90 for 150 bases). That bound almost never
  reaches S2 or a reported S2f, and then the DP, which cannot exceed it, is
  not run (window_parts_absent). Output is the same either way.
- *Test:* threshold families L–N. L has a copy of y wholly left of R1's y,
  starting at the cut, just after it, or 160 bp before. M has a copy of x
  wholly left of R1's x, in R1's own chain. N has a shifted copy of y that
  scores 263 and a best other pair of 260. In L–N, S2 must equal the best
  other pair.
- *Mutants:* P19 and P20 (either DP dropped), P21 and P22 (the cut moved by
  one on either side), P23 (the pre-check never finds a part, so both DPs
  are skipped).

**Bug found (fixed): an anchor with none relevant in its band.** Until
2026-12-26 such an anchor added only s_x + L_y, a bound on the pairs whose x
lies in its narrowed band. A pair whose x has a longer gap than the band
scores ≤ relevant, which S2 reached only through R1's own anchors'
`relevant`: always, when R1 was known as they were evaluated, but not when R1
moved to them from a weaker pair, whose lower R1 left their `relevant`
lower. It needs a chain whose seeds all lie on one side of the gap (else its
band spans the gap). Before 2026-12-19 the shifted copies above kept S2
within 12 of R1, mostly 7, and hid this.
- *How it surfaced:* the paper's checker run on current main rejected 2 of
  4,000,000 honest HG005 records (XS unproven). The pair (chr16, 151 + 151 =
  R1 302) has an inverted copy 1 Mb upstream, where mate 2 is exact and mate
  1 scores 135 with a long gap: another proper pair at 286, against XS 277.
  A weaker copy (276) held R1 first, so R1's anchors' `relevant` was 266;
  mate 1's anchor at the inverted copy was then evaluated in a band of ±3
  (relevant 292), whose best was 125, and it added 125 + 151 = 276.
- *The fix:* the rest are bounded as in Proposition P2, by the smaller of
  relevant and the full band's best + L_y. This joins S2 after the anchor
  loop, as R1's anchors' `relevant` does, so that it cannot trigger the
  give-up (it is often exactly R1 − 10). Of the 4,000,000 records in each
  2M-pair set (HG002, HG005), only that pair's two change: XS 277 becomes
  286, the best other pair's score. MAPQ, XQ and every other field stay.
- *Test:* threshold family R. Copies C (x with a 34-bp deletion, 260), R1
  (y with a mismatch, 295) and D (x with a 12-bp deletion after its six
  searched parts, y with two mismatches, 272) are ordered by their anchors'
  bounds (300, 295, 290). C is R1 first, and D's x is evaluated once R1 is
  known, in a band of ±8 around its chain's one diagonal, which the deletion
  leaves. S2 was 265; it must now be 282 (132 + 150).
- *Mutants:* P25 (the bound after the loop dropped) and P26 (bounded by
  relevant alone, not the full band).

**How deep S2 is proven** (`--pair-prove`, `--pair-giveup`,
`--pair-anchors`). Which anchors are evaluated rather than bounded, and the
`relevant` level each evaluated anchor's bands are narrowed to, only decide
the work: every case of the proof above is covered by a bound, an `up`, or
`relevant`, whatever they are.
- *Default:* an anchor that cannot beat R1 is bounded, not evaluated, once its
  bound is ≤ R1 − 10 or S2 ≥ R1 − 10, and `relevant` is ≥ R1 − 10. A margin of
  10 already gives the pair MAPQ 60, so S2 is never proven more than ~10 below
  R1.
- *Deeper:* `--pair-prove N` evaluates anchors down to R1 − N and narrows bands
  only to it; `--pair-giveup N` bounds the rest only once S2 ≥ R1 − N;
  `--pair-anchors` raises the 16 anchors evaluated in full.
- *What stays:* R1 and its alignments. An anchor that cannot beat R1 never
  replaces it, and every pair above the default `relevant` also fits the
  default band. A higher anchor cap can certify pairs the default gives up
  on, whose mates then take the pair's placement.
- *Test:* the pair oracle again, at `--pair-prove 40 --pair-giveup 0
  --pair-anchors 64`. Every pair stays certified, with the same pair and
  alignments. S2 is never higher, and is still ≥ the best other pair. The
  best other pair found is never lower. The checker proves every deeper claim
  and rejects every falsified one. On the default seed, S2 is lower for 97 of
  152 pairs and equal to the oracle's best other pair for 110. The margin
  R1 − S2 is ≥ 10 for 88 pairs, against 52 at the default depth. Before the
  fix above the figures were 55, 54, 14 and 10.
- *Looseness found (fixed):* until 2026-12-19, an evaluated anchor that
  realized no pair added its `up` to S2 even when that was above its dynamic
  bound, which is what it adds when bounded instead. The default bounds most
  such anchors, but a deeper proof evaluates them, so its S2 could come out
  higher.
  - *How it surfaced:* CI seed 12 had a deeper S2 of 266 against the
    default's 265, with R1 = 266 and a best other pair of 227. Seed 3 had
    290 = R1 against 280, with a best other pair of 240.
  - *The fix:* such an anchor now adds the smaller of the two (Proposition
    P2).
  - *Effect:* on seeds 1–24 (3,870 pairs certified at both depths), no
    default S2 changes, and the two deeper ones above fall to 260 and 270.
    No other S2 changes.
  - *Mutant:* P24 (the cap ignores partners in unfinished chains).
- *Use:* truth labelling, where a pair label needs a proven margin
  (`bench/truth_label.py`; VALIDATION_RESULTS.md, "Labels from the pair
  certificate").

## 6. Repeats

**Theorem G (greedy partition).** Let F_τ be the intervals of the read
occurring ≤ τ times. Scanning left to right and taking at each position s
the shortest interval of F_τ that starts there gives the maximum number of
disjoint intervals of F_τ.

*Proof.* F_τ is closed under extension: occurrences of a superstring are a
subset. So e(s) is non-decreasing. Interval scheduling by earliest end is
optimal, and the earliest-ending interval starting at or after s starts at
s. ∎

*Verified* against a DP optimum on 20,000 random instances.

*Mechanized* in Lean 4 ([`lean/Certa/TheoremG.lean`](lean/Certa/TheoremG.lean)):
- `greedy_max`: for any family of intervals of [0, L) closed under
  extension, the greedy picks are disjoint intervals of the family, and no
  such family is larger. The proof: the first interval [i, j) of any family
  starting at or after s extends to [s, j), so the greedy interval at s
  ends at or before j, and the rest follows by induction.
- `greedy_max_tau`: the same for F_τ itself, with occurrences counted in a
  reference text. A superstring occurs at most as often as the string
  (`occ_super`): extending to the right removes matches at each position,
  and one character to the left maps each match to the next position.

**Lemma R (anchor extension, tier R's implementation of Theorem G).** The
occurrences of [s, b) are exactly the hits h of an anchor q-mer at c, with
s ≤ c and c + q ≤ b, whose exact match extends left to s and right to b.
- So occ(b) for every b comes from one pass over the anchor's hits, each
  extended once.
- A part containing a count-0 q-mer (or an `N`) has no occurrence: it is
  *absent*.

*Proof.* An occurrence of [s, b) contains the anchor at offset c − s, so it
is a hit with both extensions. Conversely, such a hit is an occurrence. ∎

*Mutants:* R4, R5. R4 (the extension stops one base short of the read
end) is caught by planted reads (j):
- the last stretch of the read occurs > τ times, up to the read end, so the
  partition ends before it;
- one base short, that stretch looks like a rare part with no occurrence,
  and is charged as an absent part;
- U then falls to 130, below OPT = 135.

**Theorem R-int (tier R interval).** Let U be the Lemma L bound of tier R's
parts (t = 1), U_eff = max(U, L − 7 − 47), and pad = pad(U_eff). Chains are
evaluated best bound first until a bound is ≤ max(lo, U_eff). Then
OPT ∈ [lo, max(lo, U_eff)], where lo is the best score computed.

*Proof.* As Theorem L, with floor = U_eff, plus:
- the rare parts' occurrences are complete (Lemma R; a part whose
  occurrences do not fit ends the partition before it, so fewer parts, still
  sound);
- absent parts have no occurrence;
- lo is a real alignment's score. ∎

*Mutants:* R1, R2, R3.

**Theorem R (ties).** If the reference string under A* occurs at another
non-overlapping position (or on the other strand), the same transcript gives
an alignment of equal score at a different locus. *Mutant:* R6.

**Tier R's SUB interval (Aim 3).**
- **Lower end:** sub_lo is the score of an evaluated band lying wholly at
  another locus, or lo with a copy.
- **Upper end, for an exact read:** sub_hi bounds SUB as in Theorem R-int.
  Away chains are bounded by their best score. The own chain is split by
  start: before p, or at/after p + span.
- **Upper end, open intervals:** sub_hi = hi, because SUB ≤ OPT ≤ hi.

*Mutants:* A6–A9, A11, A12.

**Theorem R′ (window collapse).** Identical reference windows have identical
band maxima. This is not built: it was not needed (proposal §6.2).

## 7. Interval output and XQ

**Proposition Q (XQ).** BWA-MEM's single-end MAPQ formula
mapq_se(score, sub, L) is non-increasing in sub and non-decreasing in score.
- **XQ** = min(MAPQ, mapq_se(score, SUB_hi, L)) is therefore ≤ the formula
  at the true SUB, for every record whose SUB_hi is proven.
- *Verified* on 2.3 M (L, score, sub) triples.
- *The formula's calibration is not a theorem.* §6.3 of the proposal
  measures it.

**What is not a certificate.** The pair placement of interval mode (MR
records) chooses among proven alignments. Its MAPQ and placement are
heuristic, and its records say so (XT:Z:MR, XQ 0).
- *The local mate rescue* (`--iv-rescue local`) adds one more alignment to
  choose from: when the window searches (Lemma WS) find no proper pair, a
  mate without a certificate is aligned in its partner's proper-pair window
  by the full DP of the window (`window_local`, no band), if the partner's
  MAPQ by `--iv-mapq cert`'s rule is at least 40.
  - That alignment is the window's best under the objective of Theorem L, so
    its score is a lower bound of OPT: it may raise XL, never above OPT.
  - XU and the witness stay the single-end ones, which hold whatever the
    pair placement chooses.
  - The DP runs only when the window search's threshold lies above the score
    the pair needs: above that threshold, Lemma WS has already proven there
    is nothing in the window.
  - Certified mates are never moved by it, and it never replaces a pair
    found end to end.

**Nearby copies (`--near-copies cap`).** A record's MAPQ is at most
BWA-MEM's formula with, as the second best, the best alignment of its read
near it on other diagonals (`near_copy`, `include/certa/interval.h`). That
alignment is window_search's (Lemma WS): in the partner's proper-pair
window, or among starts within L of the record's, with the record's own
diagonals ± (near_shift(L) − 1) left out, above t = max(need, L − 7 − 47).
Two steps leave out work whose result is known, so the records are the
same with and without them (bench/results/truth_2026-12_near_fast).

**Lemma NR (runs).** An alignment of a read of length L scoring S > t has an
exact run (bases matching in a row on one diagonal) of at least
K = near_run(L, t) = ⌈(t + 1 + 4e) / (e + 1)⌉ bases, e = ⌊(L − t − 1) / 5⌋.
- *Proof:* against L, a mismatch costs 5, a gap at least 7 (Lemma W) and a
  clipped end at least 5, and N matches nothing. So the alignment has
  E ≤ ⌊(L − S) / 5⌋ ≤ e mismatches and gaps, and at least S + 4E matched
  bases in at most E + 1 runs. (S + 4E) / (E + 1) = 4 + (S − 4) / (E + 1)
  rises with S and falls with E. ∎
- *Checked* in `verify_lemmas` against the best score of an alignment whose
  runs are all shorter (a DP over every transcript), for every t and every
  L ≤ 160, and longer reads to LMAX sampled: 15,485 (L, t) pairs, never
  above the shortest longest run, equal to it in 11,277.
- *Used:* `near_possible`, before the search. Every alignment above t lies
  in [smin, smax + L + pad_w) (Lemma WS). With k = min(16, K − 5) and
  s = K − k + 1, a run of K bases there holds one of the reference's k-base
  pieces at smin, smin + s, smin + 2s, ... Those are hashed; each k-mer of
  the read equal to one, on a diagonal not left out, is extended to its
  whole run. If none reaches K bases, no alignment scores above t, and
  near_copy returns no copy, as the search would. K is 73, 37 and 13 for
  t = 141, 134 and 97 (L = 151); under 13 (k < 8), the search runs.

**Lemma NT (tiles).** In window_search with threshold t, an alignment above
t lies on at most pad_w + 1 diagonals (Lemma W) inside one band, so inside
the bands' union, split around the left-out diagonals as the bands are.
Tiles BMAX wide, starting BMAX − pad_w apart from each part's first
diagonal, the last cut at its end (`band_tiles`, `include/certa/pair.h`),
hold it wholly: the last tile start c at or below its lowest diagonal x has
x − c < BMAX − pad_w. So if no tile's band_score is above t, no band's is,
and window_search returns kNoSub, as it would; otherwise the bands are
aligned as before. Only near_copy's searches use the tiles.
- *Tests:* `test_band_tiles` (every pad_w ≤ 47 and part of 1 to 400
  diagonals: every alignment in a tile); `test_near_sampled` (near_copy
  with and without both steps in about 4,500 cases a seed, copies at the
  run bound, single runs of 37 and 13 bases from every window start, and
  window_search with and without the tiles).
- *Mutants:* NC1 (K a base too long), NC2 (pieces a base too far apart),
  NC3 (a run of exactly K ruled out), NC4 (tiles a diagonal too far apart),
  NC5 (the tiles rule out an alignment scoring t + 1).

**Far copies (`--far-copies cap`, an option).** A mate of a proper pair has
MAPQ at most BWA-MEM's pair formula, mapq_margin(S − F) with S the pair's
score, where F is the best other proper pair found in which this mate does
not overlap its alignment (`XJ`). Nearby copies keep the partner where it
is; F also counts pairs that move both mates, as to another copy of a
duplicated region. F is a point estimate, like the best other pair found
(sub_found): it claims nothing, and nothing certified rests on it.
- *Tier PR:* every pair the certificate locates (Theorem P's anchors and
  R1's windows) raises the value of each mate it moves (`Result::sub_moved`;
  the larger of the two is sub_found). Locating a pair is skipped when it
  could not raise sub_found; with `--far-copies cap`
  (`PairParams::moved_exact`) it is skipped only when it could not raise
  that mate's value. Locating changes nothing else: R1, its alignments, S2
  and sub_found are the same either way (the oracle test of tier PR in
  `tests/test_certa.cpp` checks this on every certified pair, and each
  mate's value against the best pair with that mate elsewhere).
  A window whose DP is skipped because no pair in it could raise sub_found
  is not searched for a mate's value either.
- *Pairs placed by place_pair:* its candidate pairs other than the one
  taken, in which the mate does not overlap its placement there
  (`Placement::far`). These include S0 and S1 mates whose partner has no
  certificate, or which with `--iv-pair all` are not a proper pair as
  certified.
- A proper pair of two single-end certificates is written without a pair
  search: F is none and MAPQ is unchanged. So is every record when F is
  none or ≥ 10 below S. With `--witness`, a record whose XQ falls to 0
  loses XH, as any record with XQ 0 has none.
- *Tests:* `test_far_copies`, `test_pair_votes` (two copies of a fragment:
  F is the other copy's pair for both mates), `test_tie_order`.
- *Mutants:* FC1, FC2 (a pair that keeps the mate where it is counted as
  moving it), FC3 (the margin one point wider).

## 8. The checker (Theorem V)

**Theorem V (as built in `src/check.cpp`).** Assume an index validated by
Proposition V0. A record is accepted only if:
- AS rescores from the CIGAR within one contig;
- an alignment scoring at least XL is shown;
- for each bound b ∈ {XU, XH} below L, the witness (probes P, support t)
  satisfies:
  - (i) the probes are disjoint, in the read, and each ≥ q + s − 1 long;
  - (ii) U_t(P) ≤ b;
  - (iii) every chain of P's occurrences with ≥ t distinct probes and
    ub > b, built with pad(b) and searched by DP over its diagonals ± pad(b),
    holds no alignment above b. For XH, only alignments wholly left or right
    of the record's interval count;
- XQ ≤ MAPQ, and XQ ≤ mapq_se(AS, XH, L).

Every accepted claim is then true.

*Proof.* For XU:
- an alignment above b with fewer than t exact probes scores ≤ U_t ≤ b
  (Lemma L);
- otherwise it has gap total ≤ pad(b) (Lemma W) and lies in a chain with
  ≥ t probes, inside its diagonal band (Lemma C);
- the checker's own enumeration finds every occurrence (Lemma I, valid
  index), so that chain was built;
- if its bound exceeds b, the DP saw the alignment; otherwise σ ≤ ub ≤ b.

For XH, the same argument applies to alignments at other loci. The rest is
by recomputation. ∎

- *Witness sufficiency (why honest records pass):* each tier's bound was
  derived from the same probes by the same lemmas. Every U_t the checker
  computes is ≤ the mapper's bound (Lemma E ≥ Lemma L for S0/S1;
  sub_hi ≥ U_eff ≥ U for tier R; s2 ≥ floor for SL).
- *XQ ≤ MAPQ (why honest records pass it):* XQ is written as the smaller
  of the point MAPQ and the certified bound, and `--iv-mapq` writes one of
  the two as MAPQ. `--mapq cal` and `--mapq pair` replace MAPQ after that,
  and `--near-copies cap` and `--far-copies cap` lower it, so they can
  write less. XQ is then
  lowered to the MAPQ written (`cap_xq`, `include/certa/interval.h`), so
  it is still at most the formula, and the other checks hold as before.
  Without the cap, 0.66 % of the records of
  `--mapq pair` and 6.0 % of those of `--mapq cal` failed on 200,000 HG002
  pairs: XQ above MAPQ, and the PR mates of such records, whose pair term
  then went unproven. Tests: `test_xq_cap`, `test_near_copies`; mutants
  XQ1–XQ3.
- *Tests and mutants:* §6.4 of the proposal, and C1–C9.

**Theorem V, PR mates (closes the Aim 4 gap).** A PR mate's XQ follows
BWA-MEM's pairing rule. It is accepted only if XQ ≤ MAPQ and
XQ ≤ max(q_se, min(q_pe, q_se + 40)), where:
- **q_se** = mapq_se(σ(A), XH, L). A is the mate's single-end alignment (XV if
  present, else the record's own), and XH is proven as above about loci not
  overlapping A. Without XH, q_se = 0.
- **q_pe** is the raw MAPQ of AS + AS(mate) − XS. It counts only if:
  - both records rescore and form a proper pair: one contig, opposite
    strands, the reverse mate's first aligned base 0 … D after the forward
    mate's, with D from the pair witness XY;
  - the pair witness (each mate's parts per strand, support t) proves
    S2 ≤ XS, where S2 is the best proper pair that differs from the shown
    one in some mate (Proposition P2's quantity). With
    pad = L₁ + L₂ − XS − 7, the witness must satisfy:
    - **(P1)** U_t(mate 1) + U_t(mate 2) ≤ XS;
    - **(P2–P3)** for each mate x, take each chain C of its parts'
      occurrences (split where diagonals are > pad apart) with ≥ t distinct
      parts. x's first aligned base then lies in [d_lo, d_hi + L_x − 1],
      where [d_lo, d_hi] are C's diagonals ± pad.
      - *Skip:* C may be skipped when ub(C) + B_y ≤ XS, or when
        x_C + B_y ≤ XS, with B_y a bound on y in the window: the larger of
        U_t(y) and the bounds of y's chains whose start range meets it, and
        x_C the best x found in C's segment.
      - *Otherwise:* the exact best proper pair through C must be ≤ XS. Pair
        x's best score per first aligned base f (an exhaustive DP over C's
        segment) with y's best per first aligned base r (one over the
        window), over r within D of f on the other strand (r ∈ [f, f + D]
        for a forward x, [f − D, f] for a reverse one).
      - *The exclusion:* when C lies on the shown x's strand, the value is
        max(x outside A_x paired with any y, any x paired with y outside A_y),
        "outside" meaning wholly left or right of the record's alignment.

Every accepted XQ is then at most the pairing rule at the true inputs: q_se
at (σ(A), SUB(A)), and q_pe at the shown pair's true margin over S2.

*Proof.* The rule max(a, min(b, a + 40)) is non-decreasing in a and b.
- q_se is at most its true value: SUB(A) ≤ XH (the XH case above), and
  mapq_se falls as SUB rises.
- q_pe is at most its true value once S2 ≤ XS. Suppose a proper pair P′ =
  (B_x, B_y) differs from the shown pair in some mate and σ(P′) > XS.
  - *Neither mate has t exactly occurring parts:* then
    σ(P′) ≤ U_t + U_t ≤ XS (Lemma L, P1).
  - *So some mate x has.* σ(B_y) ≤ L_y, so B_x loses less than
    L₁ + L₂ − XS, and its gap total is ≤ pad (Lemma W). The same holds for
    B_y.
  - *B_x is in a chain.* Its exact parts lie in one chain C (Lemma C), with
    ≥ t distinct parts, and σ(B_x) ≤ ub(C). Its first aligned base f lies in
    [d_lo, d_hi + L_x − 1], and its cells inside C's segment. So x's
    per-start best at f is ≥ σ(B_x).
  - *B_y is in the window.* B_y, on the other strand, starts at r within D
    of f (properness). Its cells, gap total ≤ pad, lie inside the window. So
    y's per-start best at r is ≥ σ(B_y).
  - *The skip is sound.* σ(B_y) ≤ U_t(y) if B_y has fewer than t exact
    parts. Otherwise B_y lies in a chain of y whose start range contains r.
    Either way σ(B_y) ≤ B_y's bound used in the skip.
  - *The exclusion.* If C is not on A_x's strand, B_x does not overlap A_x.
    Otherwise the shown pair is proper, so A_y lies on B_y's strand. Then
    "differs in some mate" means B_x lies wholly left or right of A_x, or
    B_y wholly left or right of A_y: one of the two terms counts it.

  In every case σ(P′) is at most a checked value, which is ≤ XS. ∎

- *Witness sufficiency (honest claims pass):*
  - The pair witness is exactly the parts Lemma P0's floor used
    (support 1), so (P1) holds: U₁ + U₂ ≤ floor ≤ S2.
  - Every pair that (P3) counts is a real proper pair differing from the
    shown one in some mate. The one exception is a pair across a contig
    boundary within D. So (P3)'s value is ≤ S2 ≤ XS.
  - So an honest XS is always proven, up to the work caps.
  - *An earlier version* added the best x in a chain to the best y anywhere
    in its window. It combined placements that are not a proper pair, and
    failed to prove 12 honest HG002 pairs; exact local oracles confirmed
    that their S2 held. Pairing per start fixed it.
- *Tests:* every certified pair of the PR oracle tests and of the threshold
  families goes through the check. Honest claims are accepted. False ones
  are rejected: XS one below the oracle's best other pair, the pair witness
  dropped, D below the pair's distance, XQ one above the rule, a mate moved.
- *Mutants:* C10–C19.
  - Families G–J make each of (P1), the pad and the two exclusion terms the
    only thing that refutes a false XS.
  - The skip bounds are tight only at ties. Ties have XQ 0 honestly, so the
    tests also claim XS = R1 − 1 there, with XQ raised to what that margin
    gives.

**A realignment shown (OP, OC; `certa map --long-gaps`).** The record shows
an alignment S at POS and CIGAR, and keeps the certified alignment A in OP
(on the same contig and strand) and OC. It is accepted only if:
- AS rescores S's CIGAR, and A rescores too (to σ(A), computed here);
- S overlaps A on the reference (the verdict `moved` otherwise);
- everything above holds with A as the record's alignment and σ(A) as its
  score: XL is attained by S, A or XV; σ(S) ≤ XU and σ(A) ≤ XU; XH counts
  only alignments wholly left or right of A; XQ ≤ mapq_se(σ(A), XH, L); a PR
  mate's proper-pair condition and q_pe use the certified alignments and
  scores of both mates.

Every accepted claim is then true. The claims are about OPT, SUB(A) and S2,
which do not depend on which alignment a record shows, and every check of
them reads A, σ(A) and the witness as without OP and OC. S itself is an
alignment of the read that rescores, so it can only attain XL or refute XU.
- *What OP and OC add:* the alignment shown is checked to lie at the
  certified locus (it overlaps A), not proven better or worse under any
  objective; `--long-gaps` shows it because it scores more under two-piece
  gap costs (`include/certa/long_gaps.h`).
- *Tests:* each certified record of the claim tests is also checked with
  half of its last run of aligned bases clipped as S: accepted; AS one off,
  and S moved off A (its AS honest there), rejected.
- *Mutants:* C20–C22.

## 9. Bounds proposed but not built

**Lemma H (one-mismatch probes).** Let the parts have length ≥ 4. A part is
witnessed when an ungapped occurrence with ≤ 1 mismatch lies on A's path.
Then every unwitnessed part inside the span costs ≥ 7, disjointly.

*Proof.* Charge as in Lemma L, with these changes:
- **An insertion run of k** touching parts p₁ … pⱼ, holding k₁ … kⱼ of its
  bases:
  - charge 3 + 2kᵢ to each end part (i = 1, j);
  - charge 2kᵢ to each part it covers wholly;
  - the charges sum to 6 + 2k.
- **A wholly covered part** has kᵢ ≥ 4, so ≥ 8.
- **An unwitnessed part with no other event** is one of:
  - substitutions only: it needs ≥ 2 of them, ≥ 10;
  - a deletion inside it: ≥ 7, and a deletion touches no other part;
  - an insertion wholly inside it: ≥ 8;
  - an end share of a single base: its other bases lie on one diagonal, so
    the ungapped placement has ≤ 1 mismatch and the part *is* witnessed.

  So an unwitnessed part with an end share has kᵢ ≥ 2 (charge ≥ 7), or
  another event (≥ 5 more on top of ≥ 5). ∎
- *Verified* exhaustively: every layout at L = 10, and three parts of 4 at
  L = 12, 502 M cases.
- *Parts of length 3 fail:* a 7-base insertion over three parts costs
  20 < 21.
- *Mechanized* in Lean 4 for transcripts of any length
  ([`lean/Certa/LemmaH.lean`](lean/Certa/LemmaH.lean)): `lemmaH`, with
  `Witnessed` read off the transcript as `verify_lemmas`' `witnessed1`, and
  `lemmaH_length_three`, the counterexample above. Lemma L's credits
  suffice: every unwitnessed part of length ≥ 4 collects at least 7.
- *Witnessing:* the check reads it off the transcript. Coincidental extra
  witnesses only help.

**Proposition A (the ceiling for error-tolerant probes).** Proof in the
proposal §4.3. *Verified:* for e = 0 … 3 the constructed part costs e + 7,
and the nearest reference substring is e + 1 edits away. For e = 0, every
ungapped placement has ≥ 2 mismatches.

**Theorem C (completeness by refinement).** Proof in the proposal §4.6. Its
terminal step (BWT-SW on a suffix trie) is not built. What the implementation
guarantees is the interval [XL, XU] at whatever stage it stops.

## 9a. Mutants that survive by design

A mutant that changes no claim on any input cannot be killed by a test of
claims, so it must be argued instead. Eleven of the 271 survive. One of them,
F7 (at the end of this section), changes the point MAPQ, which is no claim: a
test of the point MAPQ could kill it, but none builds its case.
- **L6** (span start candidates shifted): Lemma S, §4.
- **B13** (an insertion inside a part not counted by Lemma B): a part of two
  or more bases can be touched by a deletion for go_min instead, which is
  never dearer; §12.
- **A2** (Lemma O's term lowered): §4.
- **P2, P8, P13** (band pad − 2, narrowed band − 3, `relevant` term dropped)
  and **P4** (window scan without pad): Theorem P is redundant at those
  points, as follows.
- **S5** (half the bytes scanned in parallel): the serial scan finds the
  rest of the batch, §4 ("Reading and scheduling").
- **S2** (an empty "\r" line not seen by the parallel scan): such a line
  between records makes the next record start with '\r', which the
  record-start check (S3) catches; inside a record (an empty read in a CRLF
  file) it is one of the record's four lines, as for the serial scan. So
  the clause is redundant: only empty lines between records need catching,
  and those start a record with '\n' (S1) or '\r' (S3).
- **F4** (the point MAPQ's window searches lose their guard against R1's
  y): every y those searches return scores above L − 7 − kPadMax, the window
  threshold. So it has at most kPadMax deleted bases and spans at most
  L + kPadMax.
  - One starting at or before the cut (p − L − kPadMax) ends before R1's y
    starts at p.
  - One starting at or after the end of R1's y cannot overlap it.
  - Between the cut and p, the DP sees only alignments wholly left of p. The
    guard matters only on the DP's fallback, for mates longer than LMAX,
    which prepare_mate rejects.

**Proposition P3 (the band edge is covered twice).** Let P = (A_x, A_y)
score above the floor. Suppose A_x has gap total G_x > pad − 3, the last two
diagonals of mate x's band, and every mate has m ≥ 1 enumerated parts. Then:
- A_y is exact;
- the anchor of y's chain bounds P, whatever happened to x's chain.

*Proof.*
- **A_y has an exact part.** If it did not, σ_y ≤ U_y. With
  floor ≥ U_x + U_y and σ_x ≤ L_x − 6 − G_x, P > floor would need
  G_x < pad + 1 − (L_y − U_y) ≤ pad − 4 (L_y − U_y = 5m_y ≥ 5).
- **A_y is exact.** From P > floor and σ_x ≤ L_x − 6 − (pad − 2): σ_y ≥ L_y − 2,
  and any event costs ≥ 5.
- **So P passes through y's chain C_y,** with A_x in C_y's union window.
  - *If C_y is evaluated:* the window search for x (Lemma WS) uses its own
    pad_w, which the mutation does not touch, so it finds or bounds A_x.
    C_y adds the smaller of that bound and its dynamic bound, which is ≥ P
    as in the next case.
  - *If C_y is skipped by its dynamic bound:* that bound replaces x-chains
    already done (possibly by the mutant, missing A_x) with U_x. So it is
    ≥ L_y + U_x. Meanwhile P ≤ L_y + L_x − 4 − pad ≤ L_y + U_x, because
    pad ≥ 5m_x − 4: with floor = U_x + U_y, pad = 5(m_x + m_y) − 7; with
    the band-term floor, pad = 47 and m_x ≤ 10. ∎

The same argument covers **P8**: there the edge is the narrowed band of an
anchor evaluated after R1 is known.

**P4 (scan without pad).** A union window's start range extends past the
anchor's diagonals by pad + L_x − 1. A pair above the floor has σ_x > L_x − 54,
so x is clipped by < 49 bases. Its partner therefore starts ≥ L_x − 50 > pad_w
before the end of the start range, and ends before smax + L_y, so the
union searches never need the pad.
- *The exact window* only yields realized pairs. If it misses a partner, the
  union bound makes upb > R1 and nothing is certified.
- *The left exclusion window of S2* only needs alignments that end before
  A_y\*'s start, which end before its scan end.

**P13 (`relevant` term).** S2's window term adds s_x + max(v, t) with
t ≥ need = relevant − s_x, so S2 ≥ relevant whenever one of the two start
ranges is non-empty. One always is: the union window spans ≥ D = 500 start
positions, more than a mate covers.

**F7** (x_found loses its guard against R1's x): only the point MAPQ
changes.
- *The x it lets in:* the guard drops an x of R1's x chain that starts at or
  before the cut (p − L − kPadMax) and still overlaps R1's x. Such an x
  spans more than L + kPadMax, so it deletes more than kPadMax bases. Its
  pair scores at most the floor, so it matters only when R1 is within
  mapq_margin of the floor. Pair chains (build_chains) have no width limit,
  so such an x can lie in R1's chain.
- *What it changes:* counted, it raises S2f, the best other pair found, to
  some s ≤ S2 (S2f is capped at S2). Only the point MAPQ reads S2f: its
  q_pe is mapq_margin(R1 − max(S2f, u)), with u the unpaired alternative.
  S2, and every claim (about OPT, SUB(A) and S2), stay as they were.
- *XQ stays too.* XQ = min(MAPQ, T), with T = max(q_se′, min(q_pe′,
  q_se′ + 40)), q_pe′ = mapq_margin(R1 − S2) (0 for a tie) and q_se′ ≤ the
  point MAPQ's q_se. Where the mutant changes MAPQ (s > u), the point
  MAPQ's q_pe is ≥ q_pe′, because s ≤ S2 and mapq_margin never decreases.
  So MAPQ ≥ T with and without the mutant, and XQ = T either way. Under
  `--mapq pair` or `cal`, MAPQ comes from S2, and S2f is not read.

## 10. Traceability

| Statement | Code | Oracle tests | Mutants | Exhaustive |
|---|---|---|---|---|
| Lemma B, Thm B, Prop. B2 (§12) | bio.h `bio_cover`, `bio_band`, `bio_place`, `bio_pair` | whole-reference likelihood oracle (loci, ties, YA, pairs), read families 0–8, three settings | B1–B12, B14; B13 equivalent | B |
| Lemma I, V0 | core.h `enumerate_parts`; check.cpp | all; index validation | E3, C4, C8, C9 | — |
| Thm 1, 1′, 2, 3, 4 | core.h `process_read`, `evaluate_clusters` | edit-distance oracle | E1–E7 | — |
| Lemma N, Thm A (pass V) | core.h `vparts_neighbours`, `vparts_dp`, `certify_vparts`, `evaluate_clusters` (support bound) | Lemma N directly; DP against brute force; edit-distance oracle at radius 12 | V1–V11 | — |
| Lemma L, S, W, C | core.h `local_bound`; pair.h `span_bound`; check.cpp | local oracle | L1–L5, L7, C1, C3; L6 equivalent (Lemma S) | L, S |
| Thm L, SL SUB | core.h `certify_local` | local + SUB oracles, planted reads e–i | L1–L5, L7, L8, A4, A10 | — |
| Lemma E, O, Prop. E′ | core.h `edit_bound`, `process_read`; interval.h | [XL, XU] and SUB oracles, planted reads | A1, A2 (equivalent), A3, A5 | E |
| Thm P, Lemma WS, Prop. P3 | pair.h | pair oracle, threshold families A–K, Lemma WS against a start oracle; S2 proven deeper (`--pair-prove`) against the same oracles | P1, P3, P5–P7, P9, P10, P14, P17; P2, P4, P8 equivalent (§9a) | — |
| Prop. P2 (S2) | pair.h | other-pair oracle, families F and L–N (S2 equal to the best other pair) | P11, P12, P19–P24; P13 equivalent (§9a) | — |
| Thm G, Lemma R, R-int, Thm R | repeat.h | local + SUB oracles, planted reads d and j | R1–R6, A6–A9, A11, A12 | G |
| Prop. Q (XQ) | interval.h `mapq_se` | — | C7 | XQ |
| Lemma NR, NT (§7: nearby copies) | interval.h `near_run`, `near_possible`, `near_copy`; pair.h `band_tiles`, `window_search` | near_copy and window_search with and without them, copies at the run bound, single runs from every window start; tiles over every pad and part to 400 diagonals | NC1–NC5 | NR, tiles |
| Thm V (incl. PR mates) | check.cpp; interval.h `cap_xq` | falsified claims rejected (single records and pairs), real-data fault injection; XQ ≤ MAPQ under `--mapq cal` and `--mapq pair` | C1–C22, mapper mutants K1–K6, XQ1–XQ3 | — |
| OP/OC (§8: a realignment shown) | long_gaps.h, gap2.h; check.cpp | gap2 against a brute-force two-piece DP, planted long indels, realigned claims | LG1–LG4, GP1–GP3; C20–C22 | — |
| Lemma H, Prop. A | not built | — | — | H, A |

## 11. For a reviewer

Points worth checking first:
1. **Lemma L's insertion case** (ℓmin ≥ 3) and Lemma H's charging scheme.
   These are the two places where a counting slip would make a bound
   unsound. Both are exhaustively verified on small instances, but the
   general argument is the proof.
2. **Lemma C's diagonal argument with insertions.** The claim is that an
   alignment's cells stay within G of each exact part's diagonal.
3. **Proposition P2's case split.** It is new in Aim 5 and replaces a bound
   that was wrong.
4. **The equivalence arguments** for the mutants that survive by design
   (L6, A2), and their stated preconditions (parts ≥ 5; reads ≥ 98 bp).
5. **Mechanization.** Lemmas L, E, H, S (its second claim, which makes
   mutant L6 equivalent) and W, Lemma C's geometric core, Theorem G, the
   band pruning's two path facts and the vector DP row's identity are
   machine-checked in Lean 4 ([`lean/`](lean/README.md)). Theorem L-J's
   pruning (rounds, windows) is not.
6. **Lemma B's trimming argument** (§12): that A's events, read in order
   and trimmed, give disjoint DP events no dearer than A.

## 12. Maximum-likelihood placement (`--bio`)

Every certificate above is about an optimization problem (fewest edits, or
BWA-MEM's score), and §2 of FINDINGS says why that is not the read's origin.
`--bio` (`include/certa/bio.h`) certifies the optimum of the read's
*likelihood* instead, under an explicit model of how the read arose. The
model is an assumption; the optimum under it is proven.

**The model and the penalty.** The read was sequenced from the sample's
genome, which differs from the reference by SNVs (rate θ = `--bio-snv`,
transitions `--bio-titv` times as frequent as transversions) and small
indels (rate `--bio-indel`, plus sequencing indels `--bio-seq-indel`,
lengths geometric with continuation p = `--bio-gap-ext`). Each base call is
wrong with the probability e = 10^(−Q/10) its quality Q states (Q clamped to
2–60), the wrong base uniform. The penalty of an end-to-end alignment A is
pen(A) = −10 log₁₀ (P(read | A) / P(read | a perfect match)), in integer
Phred units, as a sum of events:
- a match: 0. A read N: 0 against anything (it carries no information);
- read base b on reference base a ≠ b:
  m(Q, a, b) = round(10 log₁₀ (P(a | a) / P(b | a))) ≥ 1, with
  P(a | a) = (1 − θ)(1 − e) + θ e/3 and
  P(b | a) = (1 − θ) e/3 + θ [w(1 − e) + (1 − w) e/3], w = the share of
  substitutions a → b (transition or transversion);
- read base b on a reference N: the cheapest mismatch of b, mmin(Q) (as in
  the edit certificates, N never matches);
- a gap run of k bases: go(c) + (k − 1) ge, ge = round(−10 log₁₀ p),
  go(c) = max(ge, go₀ − min(cap, slope (c − c₀ + 1))) for a gap touching a
  tandem run (period 1–4) of c ≥ c₀ bases, else go₀ =
  round(−10 log₁₀ (½ (indel + seq_indel)(1 − p))). An insertion touches
  the run containing the reference base before or after it, a deletion the
  run containing its first deleted base, so every placement of an indel
  that shifts within a run costs the same;
- each inserted base also costs its emission, round(10 log₁₀ 4 P(a | a)).

Defaults (`BioParams`): θ = 10⁻³, ti/tv = 2.1, indel 10⁻⁴, sequencing
indel 10⁻⁵, p = 0.5, so a Q40 transition costs 31, a transversion 36, a
Q2 mismatch 2, go₀ = 46, ge = 3, go down to 22 in long tandem runs. An
alignment starts and ends with an aligned base, and no insertion is next to
a deletion. The **maximum-likelihood placement** is the least-penalty
alignment over the whole reference, both strands.

**Touched parts.** Let the read's P parts tile it (as in §1). A part is
*touched* by A when it does not occur exactly in A: one of its bases is
mismatched (or on an N) or inserted, or a deletion lies between two of its
bases. A deletion between two parts touches neither.

**Lemma B (cover).** For a set T of parts, let cover(T) be the least
total cost of *events* covering T, where an event is
- a single-part event on part j, costing
  c₁(j) = min(min over j's bases of mmin, go_min (if j has ≥ 2 bases),
  go_min + min over j's bases of the emission); or
- an insertion run from part x to part y > x, covering x … y and costing
  go_min + (k − 1) ge + the emissions of its k bases, where it inserts the
  last base of x, every base of the parts between and the first base of y.

Events cover disjoint intervals of parts; parts outside T may be covered
or not. Then every alignment A that touches every part of T costs
pen(A) ≥ cover(T). `bio_cover` computes cover(T) by a DP over the parts in
read order.

*Proof.* Every event of A that touches parts touches a contiguous interval
of them: a mismatch or a deletion one part; an insertion run the parts its
bases lie in, all the parts between included. Take the events of A that
touch parts, ordered by their first touched part, and remove from each
interval the parts an earlier one covers. Because every earlier interval
starts no later, what an earlier interval covers of a later one is a
prefix, so each remainder is an interval or empty. A remainder that is one
part j was touched by an event costing at least c₁(j): a mismatch at a base
of j costs ≥ mmin there, a deletion inside j ≥ go_min, an insertion run
reaching j ≥ go_min plus the emission of a base of j. A remainder x … y with
y > x is a suffix of an insertion run's interval; that run inserts every base
of x (x lies inside the original interval, or is its first part, whose last
base the run inserts), of the parts between and at least the first base of
y, so its cost is at least the DP event's. The remainders are disjoint, cover
every part A touches, and cost at most A's events: pen(A) ≥ cover(T). ∎
- *Verified* (`tests/test_bio.cpp`, `test_lemma_b`) against an exact DP over
  all transcripts (aligned bases, insertion runs, deletions, against any
  reference) on 4,000 random reads of 4–29 bases with 2–5 parts, random
  qualities and gap costs, every required set: 55,156 cases, cover equal to
  the exact least cost on all of them. So the bound is exact in that model.
- *Mutants:* B3, B4 killed. B13 (c₁ without its insertion term) is
  **equivalent**: a part of ≥ 2 bases has the deletion term, and
  go_min ≤ go_min + an emission, so the insertion term never sets c₁ (CERTA's
  parts have ≥ q + s − 1 ≥ 8 bases; the random check's ≥ 3).

**Lemma W_B (reach).** go(c) ≥ ge for every c, so an alignment whose gaps
total G ≥ 1 bases costs at least go_min + (G − 1) ge (one run is the
cheapest way to reach G). *Mutants:* B2, B14 (bands one diagonal short on
the left, on the right). Any reach G is sound, since the horizon takes the
same G (a smaller one only lowers H); a smaller G in the reach alone, as in
B2 and B14, is not.

**Theorem B (certified maximum-likelihood placement).** On each strand
let S be the parts that fit the hit budget (`--bio-budget`, all of them in
unique sequence), every occurrence enumerated (Lemma I), and
- H_S = min over strands of cover(S);
- G = the least gap total with go_min + G ge ≥ H_S (at most
  `--bio-gap-cap`), and H = min(H_S, go_min + G ge);
- clusters: the candidate diagonals of a strand, joined while within 2G, so
  the bands [d_min − G, d_max + G] are disjoint; a cluster's bound is
  b(C) = cover(S \ parts with a candidate in C).

Bands are aligned exactly by the Gotoh DP of the model (`bio_band`), in
order of increasing bound; the evaluation stops at the first cluster whose
bound is ≥ min(H, p₁ + δ) (δ = `--bio-delta`, p₁ the best so far), and
bands wider than `--bio-max-band` are not aligned. Let YH be the least of H,
the bound that stopped the evaluation and the bounds of the bands not
aligned for their width. Then, for every reference end position e of
either strand whose best alignment costs V(e) < YH, the DP computed V(e)
exactly. Hence if p₁ = the least V found is below YH, it is the global
optimum, and the loci below YH (below) are all known, with their penalties.

*Proof.* Let A be an alignment with pen(A) < YH ≤ H.
- A leaves a part of S exact: otherwise it touches all of S and costs
  ≥ cover(S) ≥ H (Lemma B).
- A's gaps total ≤ G: otherwise it costs ≥ go_min + G ge ≥ H (Lemma W_B).
- The exact part's occurrence is enumerated (Lemma I) at A's diagonal there,
  d_w. Every diagonal of A lies within its gap total of d_w, so within
  [d_w − G, d_w + G], inside the band of the cluster C holding d_w.
- Every part with no candidate in C's band is touched by A (an exact part
  has its candidate at A's diagonal, inside the band, and every candidate
  in the band belongs to C because clusters are joined within 2G). So
  pen(A) ≥ b(C), hence b(C) < YH: C was aligned (it precedes the stopping
  cluster in the order, and it is not too wide, both bounds being ≥ YH).
- The DP over C's band is exact for alignments inside it, so it saw A.
So for an end position e with V(e) < YH, an optimal alignment ending at e
lies in the band of its own cluster, which is the only band holding e's end
diagonal, and the DP's value there is V(e). ∎
- *Uniqueness and order.* The result is a function of the read, the index
  and the parameters: clusters are sorted by (bound, strand, position), ties
  between loci are broken by the read name's hash.
- *Mutants:* B1, B2, B5, B6, B14 (bounds); B7–B9 (the DP).

**Loci, second best, ties.** The end positions below YH, cheapest first
(then strand, then position), each kept unless a kept one lies within L
on its strand, are the read's *loci*. By Theorem B this list, with every
penalty, is exactly the one the oracle builds from V over the whole
reference. So `YB` (loci tied at p₁) and `YS` (the best other locus,
exact) are exact, and `YS = −1` proves no other locus below `YH`. Within a
locus, the end positions within L that cost the same as it are exact too;
`YA` is the span between the first and the last (0 if the alignment cannot
shift; the period's multiples in a tandem repeat otherwise), and the record
reports the leftmost. *Mutant:* B12.

**Pruning the band DP (`bio_band`'s threshold).** Every cost is
non-negative, so a cell's value is at least that of every cell on its best
path. Cells at or above the threshold H are dropped, and each row is computed
only over the cells the row before can reach (M from the same diagonal, I from
the next) and the deletion runs from them while they stay below H. Every cell
below H is computed exactly, so every end below H, which is all Theorem B
uses. On 300,000 simulated NovaSeq X reads the SAM output is the same, byte
for byte, with and without pruning.

**The traceback's band (`bio_align_locus`).** The reported alignment is
traced back at its locus ℓ (penalty V, end diagonal b) over a narrower band
than the cluster's: diagonals b − g … b + g, with g = 0 if V < go_min and
g = ⌊(V − go_min)/ge⌋ + 1 otherwise, cells at V + 1 or more dropped. A
rescued mate (Proposition B3) is traced the same way in its window. This
gives the whole band's traceback, ties included.

*Proof.* An alignment of penalty V has gaps totalling at most g (Lemma W_B,
since go_min ≥ ge), and each gap base moves its diagonal by one. So every
optimal alignment ending at ℓ lies within g diagonals of b, and each of its
cells is ≤ V (costs ≥ 0). Let c be a cell on the whole band's traceback, and
p a predecessor of c tied for c's minimum. An optimal path to p, the step
to c and the traceback's rest from c is an optimal alignment ending at ℓ.
So p's value is the same in the narrowed, pruned band. Every other
predecessor's value can only rise there (fewer paths), so it stays above the
minimum. The same predecessors tie at every cell of the traceback and the
tie rule picks the same one, so the traceback is the same, step by step
from ℓ. ∎
- A locus whose penalty the narrowed band does not reproduce (none, by the
  proof) is refused rather than traced, so a wrong penalty cannot walk the
  traceback out of its band.
- *Tests:* 80,000 ends of random bands are traced both ways. The reads have
  dense edits (gaps of 1–12 bases), or one clean gap in a long run, where the
  band is tight: a deletion of g bases at go_min reaches g diagonals below
  the end, an insertion of one Q2 base one above it. Each edge is required to
  be reached (about 7,600 and 2,500 times). So are every listed locus and
  every rescued mate of the oracle test.
- *Mutants:* B30 (g one short), B31 (the locus's own penalty pruned), B32
  and B33 (the band a diagonal short below or above the end); all killed.

**The tandem-run table (`--bio-run-table`, on by default).** Each band needs
the run length c of every reference base in its window, for go(c). go never
rises with c, and is constant from c_sat = the least c with
go(c) = go(`kBioCtxCap`) on (11 with the defaults). So a length clamped at
c_sat gives every gap the same open cost, for deletions (go(c)) and insertions
(go(max of two)) alike. `certa map` stores the clamped lengths of the whole
reference once, four bits a base (half a byte a base, 1.45 GiB for GRCh38),
and the bands read them instead of scanning. A run length depends only on the
reference within `kBioCtxCap` + 4 bases, so the reference can be tabulated in
independent stretches. The test runs every read and every rescue with the
table, packed in two halves, and requires the same results as with the scan.
*Mutant:* B18 (lengths clamped one below c_sat). With c_sat > 15 (other
`--bio-str-*` values) there is no table and each band scans its window.

**Bands in SIMD lanes (`bio_bands`).** Up to 16 bands of one read are
aligned at once, one 8-bit lane each, with the same ends as `bio_band`. Each
cell holds min(value, H), where H is the band's threshold. Every term of the
recurrences is non-decreasing in the cells it reads and adds a cost ≥ 0, so
these capped values satisfy the capped recurrences. A value below H is then
exact, and a cell at H is one `bio_band` drops. It needs H plus the largest
single cost (46 with the defaults, a gap opening outside tandem runs) to fit
in 255. That holds for every `bio_place` band (H ≤ go_min + 50 ge = 172) and
most rescue windows (threshold λ + improper). Other bands are aligned one at
a time.
- **Lanes of different widths:** a lane's cells past its band start at H in
  row 0 and its deletions are held there. Its M cells (the same diagonal a
  row up) and I cells (the next diagonal) therefore stay at H, and nothing
  enters the band from beyond it.
- **Pruning:** each row is computed over the union of the lanes' live cells,
  so every cell below H is still computed.
- **Order:** `bio_place` takes the bands in its usual order, cheapest bound
  first. When it reaches a band not yet aligned, that band is aligned
  together with the next ones it may reach: those not too wide whose bound
  is below its current threshold min(H, p₁ + δ). Only the ends of bands the
  loop reaches are used, so the output does not change; the cost is at most
  15 bands it then stops before. A rescue aligns the windows of tied loci of
  k together: once it reaches one it reaches them all (the best pair so far
  costs ≥ V(a) + λ, as does every pair through a tied locus).
- **Window setup (`bio_lane_setup`, `bio_opens8`):** a lane reads, at every
  position of its band's window, the reference base and the costs of opening
  a deletion of it or an insertion after it. With the run table these come
  16 positions at a time. The table's 4-bit runs are unpacked 32 at a time,
  and an open is one lookup in a 16-entry table, since a tabulated run is at
  most 15; an insertion takes the longer of the two runs beside it. Each
  band's window is written as a row, and the rows are transposed into the
  lanes 16 × 16 bytes at a time. The bytes are the ones the base-by-base
  fill wrote, so the ends do not change. Windows within 64 bases of the
  reference's ends, and every window when there is no table, are still
  filled base by base. `bio_window`, which `bio_band` uses, takes its gap
  opens from the same lookup.
- **Tests:** the test aligns every read's bands and random ones (some across
  the reference's ends), in random groups of 1–16 lanes, at H and two other
  thresholds, and compares every end with `bio_band`'s. It also runs every
  read and rescue one band at a time, requiring the same results. Then
  400,000 tiny cases (reads of 3–20 bases with dense edits, on a reference
  made mostly of tandem runs) check both `bio_band` and `bio_bands` against
  a plain band DP over every cell, without pruning. The lanes and the tiny
  cases are checked with the run table and without it. The lanes' inputs and
  `bio_window`'s are also compared byte for byte with costs computed from
  scratch, on 4,000 groups of 1–16 bands. The groups cover odd and even
  starts and both ends of a reference dense in tandem runs and N stretches.
- **Why the tiny cases:** a row reset skipped in either DP changes an end
  only when a deletion cell lies just below the threshold, every cell left
  of it dies in the next row, and an insertion then brings the live cells
  back. The reads' own bands never showed that, nor did 40,000 dense-edit
  reads of full length; the tiny cases find it about 190 times per million.
- **Mutants:** B19–B22 drop the held deletions, open insertions in row 1,
  cut deletion runs at the live cells, and skip the lanes' row reset; B23
  skips `bio_band`'s. B24–B29 break the window setup:
  - B24 swaps the two runs of a table byte;
  - B25 reads a window that starts at an odd position one base early;
  - B26 takes an insertion's tandem context on its left only;
  - B27 stops the transpose a round short;
  - B28 drops strand 1's offset of the reference codes;
  - B29 lets `bio_window`'s last insertion open take the base past the window.

  All eleven are killed.

**Proposition B2 (pairs).** The pair objective of loci a (mate 1) and b
(mate 2) is V(a) + V(b) + ins(a, b), with ins the fragment-length penalty
2.17 z² (z = (fragment − `--bio-insert` mean) / sd) of a proper pair
(opposite strands, one contig, the reverse mate starting 0 … `--max-dist`
after the forward one; starts taken as end − L + 1), capped at
`--bio-improper`, which every other pair costs. Each mate keeps its
cheapest `max_loci` loci, with ℓ = the least penalty of a locus left out
(YH if none). A pair using a locus left out of mate 1's list costs
≥ ℓ₁ + p₁(mate 2) (ins ≥ 0), and the other way round, so the best listed
pair is the pair optimum when it is below min(ℓ₁ + p₁₂, ℓ₂ + p₁₁). Each mate
is then re-aligned at its locus in that pair. *Mutants:* B10, B11.

**Proposition B3 (pair rescue).** Let mate k be certified (loci listed below
its ℓ_k, Theorem B) and mate f not, and let λ be a lower bound on every
alignment of f: its YH when no end position lay below it (Theorem B: every
alignment of f then costs ≥ YH), else 0. The objective is Proposition B2's,
with f over all its end positions rather than its loci. For listed loci a
of k, cheapest first, `bio_rescue` aligns f exactly (`bio_band`) over the end
diagonals that make a proper pair with a, widened by G = `--bio-gap-cap`
diagonals on each side; f ending at e pairs with a at V(a) + V_f(e) + ins.
It stops before a locus with V(a) + λ above the best pair so far, or after
`--bio-rescue-loci` windows. Every pair not evaluated costs at least one of:
- ℓ_k + λ: k at a locus left out of its list;
- V(a) + λ + improper, for an evaluated a: f outside a's proper window
  (by definition an improper pair);
- V(a) + max(λ, go_min + G ge), for an evaluated a: f inside the window
  whose gaps total more than G, which may leave the band (Lemma W_B);
- V(a) + λ, for a locus a whose window was not aligned.

So the best pair found is the optimum when it is below all of them, and f
is placed at its end there (`YR:i:1`; its YP is then ≥ its YH, since it is
not certified alone). The test (`tests/test_bio.cpp`) runs the rescue for
every certified mate of every pair in every setting, with λ = 0 and with
f's YH when no end lay below it, and checks it against the oracle's best
pair over k's loci and every end of f. Families: mates with a Q2 transition
every 10 bases, which no part survives (placed only by the pair, all at
the truth); discordant pairs whose improper pair beats a proper one with a
near copy (the improper bound must stop the rescue); the list-bound pairs
with three windows (q = 12, s = 1) and with three loci kept (tight).
*Mutants:* B15–B17 (each bound dropped). The posterior is Proposition B2's
convention: over the pairs found (f's ends grouped per locus of k, L apart)
plus one unseen pair at each bound above.

**Posterior MAPQ (a convention, not a bound).** The posterior of a locus is
its weight 10^(−V/10) over the sum of the weights of the listed loci plus
one competitor at YH (pairs: over listed pairs, plus one unseen locus at
each mate's ℓ paired with every listed locus of the other). MAPQ is the
Phred of one minus it, capped at 60. The loci below YH are exact; the one
competitor at YH stands for all the rest, which are unknown, and is what
keeps a read whose horizon is close to its optimum at a low MAPQ.

**Canonical alignments.** The traceback prefers, at equal penalty, an
aligned base over an insertion over a deletion, so every indel is placed
leftmost among equal-penalty placements (the VCF convention); the test
moves every reported gap one base left and checks the penalty rises. This is
tested, not proven.

**Tests** (`tests/test_bio.cpp`). The oracle is the model's Gotoh DP over the
whole test reference (151 kb: diverged and exact segment copies, 60
homopolymers, 40 short tandem repeats, a tandem array, N runs), both
strands, giving V(e) at every end position. Every certified read, in three
settings (q = 14, s = 4; the same with reach 6, δ = 12, bands ≤ 40 and 3
loci kept; q = 12, s = 1), must have: its CIGAR rescore to YP; p₁ equal to
the global minimum; the loci below YH equal to the oracle's, value for value,
YA included; the ties and the second best as the oracle's; no gap that moves
one base left at the same penalty; the same result in reverse order on
another workspace. Every jointly placed pair must be the oracle's best pair
of loci. Read families put alignments exactly at each bound: reads sampled
with NovaSeq-like qualities, sample variants and errors; reads whose base
qualities decide against fewer edits (a decoy with one Q37 mismatch against
three Q2 ones at the truth); reads touching every part at a Q2 base,
inside every q-mer looked up, with decoys just below, at and above cover(S);
indels in homopolymers and tandem repeats; the segment's copies; deletions
of exactly the reach in a homopolymer at either end of the read, beyond every
candidate, with a decoy one point below the horizon; tandem-array reads whose
band is too wide in the tight setting, with a decoy; pairs whose mate 1 has
more tied copies than the list keeps, with the partner's copy one Q2 mismatch
away at the second copy; reads with a decoy costing exactly its cluster's
bound, which δ leaves unaligned in the tight setting.

**What it does not do.** Reads are aligned end to end: adapters and poly-G
tails must be trimmed first (a read that keeps them costs too much and goes
to the fallback). Uncertified reads go to the fallback, as in the default
mode, unless their mate places them (Proposition B3). The prior over loci is uniform, the reference linear; a read from
sequence missing from the reference is placed at its best match there.
