# The truth labels at exact ties: fair; chrX's PARs make them look easy (2027-01-01)

[truth_2027-01_far](../truth_2027-01_far/README.md) left an open question.
On held-out test H, 71 % of the labelled mates that the far-copy cap lowered
were at their truth, though nearly all were exact ties, where two copies
score the same and a choice is a coin toss. Either CERTA's choice at a tie
carries information, or the labels favour it. Tests B and H label a mate
only where its placement on the haplotype genome is unique, which could
select the ties that CERTA's order gets right.

This check compares CERTA's choices at exact ties with BWA-MEM2's, where
BWA-MEM2 gives the mate MAPQ 0. If the labels favoured neither, each
aligner would be right at the same number of the ties where the two
differ.

**The plan was fixed before the galaxy run** ([PLAN.txt](PLAN.txt)). It
was committed with its scripts at 22:23:40 UTC (f5180e6), and the run
started at 22:24:50 with those files (md5 in [inputs.md5](inputs.md5)).
The plan fixes:
- the sets;
- the statistic, with its interval;
- a rule with four outcomes;
- that nothing is re-run or tuned after seeing the results.

## Verdict

- *E:* the mates at an exact tie: both mates have AS, and the best other
  proper pair that puts this mate elsewhere (XJ, from the far-copy build
  ed30a28) scores the same as the pair.
- *D:* the labelled mates in E that BWA-MEM2 gives MAPQ 0, where CERTA and
  BWA-MEM2 both place the mate on a chromosome but not at the same locus.
- *q:* CERTA's share of the mates in D that exactly one of the two places
  at the truth. The 95 % interval resamples the truth's 100-kb bins (2,000
  times, seed 1).
- [truth_tie_labels.py](../../truth_tie_labels.py) score wrote
  [H.md](H.md), [A.md](A.md) and [B.md](B.md), and its `rule` applied the
  plan ([rule.out](rule.out)).

| test | comparator | D | CERTA only at the truth | comparator only | q (95 % interval) | truth bins (top 10's share of D) | CERTA CPU / peak memory | comparator CPU / peak memory |
|---|---|---:|---:|---:|---|---|---|---|
| H (HG005, held out) | BWA-MEM2 | 13,693 | 5,775 | 5,588 | **0.508** (0.496–0.521) | 1,174 (27.7 %) | 4,254 s / 24.78 GiB | 17,300 s / 32.94 GiB |
| H | minibwa | 13,635 | 5,784 | 5,582 | 0.509 (0.496–0.523) | 1,132 (28.1 %) | 4,254 s / 24.78 GiB | 3,741 s / 10.09 GiB |
| A (simulated, the control) | BWA-MEM2 | 164,774 | 36,906 | 37,139 | **0.498** (0.493–0.504) | 4,359 (12.8 %) | 2,311 s / 24.91 GiB | 9,759 s / 33.38 GiB |
| A | minibwa | 161,774 | 36,831 | 36,836 | 0.500 (0.495–0.505) | 4,050 (12.5 %) | 2,311 s / 24.91 GiB | 2,167 s / 10.27 GiB |
| B (HG002, calibration) | BWA-MEM2 | 14,508 | 5,911 | 5,917 | 0.500 (0.487–0.511) | 1,115 (25.4 %) | 3,699 s / 21.48 GiB | 16,111 s / 31.47 GiB |
| B | minibwa | 14,505 | 5,879 | 6,014 | 0.494 (0.481–0.507) | 1,028 (25.6 %) | 3,699 s / 21.48 GiB | 3,367 s / 9.66 GiB |

- **Outcome (2): the labels are fair at chromosome ties.** Test H's
  interval holds 0.5. Test A, whose truth is the simulation and needs no
  unique placement, gives the same. So the lead closes.
- **By the label's source** on test H, q is 0.507 for the mate's own edit
  certificate (D 8,834) and 0.510 for the pair certificate (D 4,859).
- **Costs:** each mapping's user + system time and peak memory on
  galaxy.
  - CERTA's on tests H and B are the far study's off runs, and on test A
    this check's own.
  - minibwa's and BWA-MEM2's are earlier runs.

## Post hoc: why test H's labelled ties look easy

This was not in the plan. The check also showed that every aligner is
right at about 70 % of test H's labelled ties, 50 % of test B's and 33 % of
test A's. [truth_tie_labels.py](../../truth_tie_labels.py) diag split the
labelled mates in E that BWA-MEM2 gives MAPQ 0 ([diag/](diag/)):

| test | set | mates | CERTA at the truth | BWA-MEM2 at the truth | CERTA CPU / peak memory | BWA-MEM2 CPU / peak memory |
|---|---|---:|---:|---:|---|---|
| H | all | 57,371 | 71.2 % | 68.0 % | 4,254 s / 24.78 GiB | 17,300 s / 32.94 GiB |
| H | in chrX's PARs | 25,530 | 99.5 % | 99.5 % | | |
| H | outside the PARs | 31,841 | **48.4 %** | 42.7 % | | |
| B | all | 38,438 | 52.8 % | 47.2 % | 3,699 s / 21.48 GiB | 16,111 s / 31.47 GiB |
| B | in chrX's PARs | 3,818 | 99.1 % | 99.1 % | | |
| B | outside the PARs | 34,620 | **47.6 %** | 41.5 % | | |
| A | all | 288,769 | 33.4 % | 32.1 % | 2,311 s / 24.91 GiB | 9,759 s / 33.38 GiB |
| A | in chrX's PARs | 16,489 | 99.0 % | 99.1 % | | |
| A | outside the PARs | 272,280 | **29.4 %** | 28.1 % | | |

- **In chrX's pseudo-autosomal regions (PARs), either copy is right.**
  - Ensembl's chrY carries chrX's sequence there, so a read from a PAR
    ties between the X and Y copies.
  - The scoring moves a placement in a Y PAR to X
    ([truth_lift.py](../../truth_lift.py)'s `par_to_x`), as GIAB's analysis
    set masks chrY's PARs. So such a mate is at its truth whichever copy an
    aligner picks.
  - On test H, 25,977 labelled mates lie there, 25,531 of them at exact
    ties: 43 % of the labelled ties. Test B has 3,909, though it labels
    about as many mates.
  - Of the ten 100-kb bins with the most of these test H mates, eight lie
    in the PARs: X:700–800 kb, 2,300–2,700 kb and 155,700–156,000 kb, all
    99.8–100 % right for both aligners.
- **Outside the PARs, the labelled ties are coin tosses or worse** for
  both aligners. Tests B and H then agree: 48.4 % and 47.6 % for CERTA.
- **CERTA's edge there comes mostly from its chromosome-first tie order.**
  That order, from December, puts chromosomes before unplaced contigs.
  - On test H, CERTA puts 2,322 of these mates on a chromosome where
    BWA-MEM2 picks an unplaced contig. The chromosome copy is at the
    truth for 1,758 of them, the unplaced one for 126.
  - Where both pick chromosome copies (D), q is 0.5.
- **Test A's ties are harder** (29.4 % outside the PARs).
  - Its truth labels every simulated mate with a 1:1 counterpart,
    including mates in satellites and other many-copy repeats. Tests B
    and H leave those out, because their placement on the haplotype
    genome is not unique.
  - Its ten largest bins are mostly satellites, right at 0–5 %: chrY at
    56.6–56.8 Mb, and chr13, chr1 and chr6 near their centromeres.
- **The verdict does not depend on the PARs.** A PAR mate on either copy
  is at the same locus once chrY's PAR is moved to X, so D leaves it out.
- **The label's haplotype.** On test H, the mates labelled from both
  haplotypes at the same GRCh38 locus are right at 74.5 %, those from one
  haplotype at 45.5–51.9 %. This split includes the PAR mates.

## Post hoc: what the PAR labels change

[truth_tie_labels.py](../../truth_tie_labels.py) diag `--mask-par` wrote
tests H and B's truths without the PAR labels. truth_far.py score then
scored the far study's runs against them ([diag/](diag/)). The runs are the
same, so the costs are too.

**The far-copy cap.** Its failure of rule (1) on test H came from the PAR
mates:

| configuration | test H, misplaced summed over four N, with the PAR labels | without them | rule (1), with / without | CPU, off → cap | peak memory, off → cap |
|---|---|---|---|---|---|
| without `--t2t` | 24,937 → 25,704 (+3.1 %) | 18,503 → **18,176** (−1.8 %) | fails / passes | 4,254 → 4,247 s | 24.78 → 21.50 GiB |
| with `--t2t` | 12,813 → 17,550 (+37.0 %) | 8,994 → 9,026 (+0.4 %) | fails / fails | 7,922 → 7,927 s | 42.81 → 42.80 GiB |

- **Why:** the pair model gives the PAR mates a median MAPQ of 16, and
  the cap lowers 25,504 of them. Right on either copy, they then sit below
  the largest N's boundary, where misplaced mates would otherwise be left
  out.
- **Outside the PARs, the labelled mates it lowers are coin tosses:**
  50.3 % at their truth on test H (18,168 of 36,148), and 49.4 % on test
  B (19,594 of 39,630). With `--t2t`, 59.2 % (24,741 of 41,806).
- **The verdict stands.** Rule (2), DeepVariant's errors, failed in both
  configurations, and DeepVariant's targets hold no PAR interval. So the
  cap stays not adopted.
- **The write-up is corrected** in pull request 185 (a63bf17). It had said
  the cap lowers mates that are mostly placed right.

**Aligners at matched N.** The PAR labels widen CERTA's lead at the
largest N:

| test | run | 99.75 %, with the PAR labels | without them | four N summed, with | without | CPU | peak memory |
|---|---|---:|---:|---:|---:|---:|---:|
| H | CERTA `--mapq pair` | 18,097.3 | 12,212.7 | 24,937.3 | 18,503.4 | 4,254 s | 24.78 GiB |
| H | CERTA `--mapq pair --t2t` | **10,026.9** | **6,466.8** | **12,813.3** | **8,993.8** | 7,922 s | 42.81 GiB |
| H | minibwa | 19,865.9 | 12,451.0 | 29,070.0 | 20,694.1 | 3,741 s | 10.09 GiB |
| H | BWA-MEM2 | 19,480.3 | 12,676.0 | 34,982.9 | 27,130.4 | 17,300 s | 32.94 GiB |
| B | CERTA `--mapq pair` | **14,254.8** | **13,351.0** | **21,257.4** | **20,250.1** | 3,699 s | 21.48 GiB |
| B | minibwa | 14,848.3 | 14,053.5 | 25,193.2 | 24,264.0 | 3,367 s | 9.66 GiB |

- **The order holds:** CERTA has the fewest misplaced mates at every N
  either way.
- **The margins at 99.75 % shrink.** Without `--t2t`, CERTA's lead over
  minibwa on test H falls from 8.9 % to 1.9 %. With `--t2t` it changes
  little, from 1.98× to 1.93×. Summed over the four N, it goes from
  14.2 % to 10.6 % fewer without `--t2t`.
- **Test B changes less.** It has 3,909 PAR labels against test H's
  25,977.
- **Earlier test H tables count the PAR mates too**, including the
  paper's held-out comparisons. Whether to report them without the PAR
  labels is open.

**The pair model at PAR ties.**
- It gives test H's labelled PAR mates a median MAPQ of 16, about what
  it gives other ties: most of the labelled ties that the cap lowered had
  MAPQ 10–19.
- Its fit ([truth_mapq_pair.py](../../truth_mapq_pair.py), on test B's
  labels) counts the PAR mates as right, as the scoring does. They are 9 %
  of test B's labelled ties.
- BWA-MEM2 gives all but one of test H's labelled PAR ties MAPQ 0.
- No variant result here depends on it, since DeepVariant's targets hold
  no PAR interval. But on this reference, where chrY carries the PARs, a
  variant caller would see such reads split between X and Y, with MAPQ
  above its filter.

## Runs and checks

- **Galaxy, 2027-01-01 22:24:50–22:29:21 UTC** ([run.out](run.out)):
  - Test A was mapped twice with the far-copy build (md5 f2807e21…), `-t
    64 --intervals --iv-pair all --iv-rescue local --mapq pair`, then with
    `--far-copies cap`:
    - off: 2,311 s CPU, 24.91 GiB ([A_off.time](A_off.time),
      [A_off.log](A_off.log));
    - cap: 2,304 s CPU, 21.38 GiB ([A_cap.time](A_cap.time),
      [A_cap.log](A_cap.log)).
  - The first run read the reads cold (72 s wall against 40 s). So its
    peak memory is 3.5 GiB higher, as in truth_2027-01_far, not because of
    the cap.
  - Tests H and B reuse the far study's parses.
- **The cap changed MAPQ alone** on all three tests: the placements,
  tiers, AS and proper flags are the same, and MAPQ is never higher. It is
  lower only with XJ, and the off runs have no XJ (each .md's check
  line).
- **Tests of the scripts before the run** (this PC, synthetic data): a
  fair set gave q 0.497 and outcome (2), and a set biased toward CERTA
  gave q 0.693 and outcome (1).
- **The post hoc splits** ran afterwards on one core
  ([diag/](diag/)), with the `diag` subcommand of 5c86e5f and 932faf4.
  They also counted the cap's effect at MAPQ ≥ 20 outside the PARs. Of
  the labelled mates that it pushes below 20 on test H, 46 % were
  misplaced outside the PARs (751 of 1,649), against 36 % in all. With
  `--t2t` it is 17 % (2,386 of 14,095) against 13 %.
- **Two slips:**
  - 96a41cf wrote the new script over bench/truth_ties.py, December's
    tie-order report, which VALIDATION_RESULTS.md and
    truth_2026-12_indels cite. f5180e6 restored it unchanged and named
    the new one truth_tie_labels.py, 70 s before the run.
  - The script that waited for the run matched its own command line. So
    galaxy was reported free about 50 minutes after the run had ended.

## What it leaves

- **The lead closes** by the plan's rule. At an exact tie between
  chromosome copies, CERTA's choice is a coin toss, as its hash order
  intends, and the labels do not favour it.
- **Report test H without the PAR labels?** They are 0.08 % of its
  labelled mates but 43 % of its labelled ties. So they weigh most at the
  largest N and on anything that moves MAPQ at ties. *(2027-01-02: tests H
  and B were scored with and without them, on the default build's records
  and for every aligner
  ([truth_2027-01_nopar](../truth_2027-01_nopar/README.md)). CERTA stays
  ahead at every N on both. Paper 2 reports both.)*
- **The pair model's MAPQ at PAR ties** (median 16) is open. The scoring
  convention counts them right, and DeepVariant's targets do not test it.

## Files

- [PLAN.txt](PLAN.txt): the plan, and [inputs.md5](inputs.md5) the inputs'
  checksums.
- [H.md](H.md), [A.md](A.md), [B.md](B.md), with [H.tsv](H.tsv),
  [A.tsv](A.tsv) and [B.tsv](B.tsv): the scores. [rule.out](rule.out) is
  the verdict, and [run.out](run.out) the run's log.
- [A_off.parse.log](A_off.parse.log), [A_cap.parse.log](A_cap.parse.log):
  the test A parses. The scores wrote nothing to stderr, so their logs are
  not kept.
- [diag/](diag/): the post hoc splits (H.diag.md, H_t2t.diag.md, B.diag.md,
  A.diag.md). Also the re-scores without the PAR labels: H_nopar.md,
  H_t2t_nopar.md and B_nopar.md, with their .tsv files.
- Scripts: [truth_tie_labels.py](../../truth_tie_labels.py) and
  [vc/ties_run.sh](../../vc/ties_run.sh).
- Galaxy keeps test A's BAMs and parses in
  /data/mybook/scratch/certa/ties_2027-01. The truths without the PAR
  labels are in its diag/ folder.
