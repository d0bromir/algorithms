# Tests H and B without chrX's PAR labels (2027-01-02)

The tie-label check ([truth_2027-01_ties](../truth_2027-01_ties/README.md))
found 25,977 of test H's labels in chrX's pseudo-autosomal regions (PARs).
Ensembl's chrY carries chrX's sequence there, and the scoring moves a
placement in a chrY PAR to chrX. So a mate there is at its truth on either
copy. These labels are 0.084 % of test H's, but they weigh most at the
largest N. Tests H and B were scored again, with all labels and without the
PAR labels ([truth_nopar.py](../../truth_nopar.py), run by
[vc/nopar_run.sh](../../vc/nopar_run.sh)).

- *CERTA:* the default build's records (`--intervals --iv-pair all
  --iv-rescue local --mapq pair`), from the far-copy check's off runs
  ([truth_2027-01_far](../truth_2027-01_far/README.md)). `--t2t` was run on
  test H only.
- *The others:* their runs of November, as in every earlier table.
- *Each share's cell:* misplaced mates per million among the run's N most
  confident labelled mates, at N = that share of the labelled mates. The
  first number is without the PAR labels, the one in brackets with them.
- *At the truth:* the share of labelled mates placed within 150 bp of their
  truth, without the PAR labels. With them it differs by at most 0.0004
  points.
- *MAPQ ≥ 20:* each run's own confident mates, as a share of the labelled
  mates, and the misplaced among them per million, without the PAR labels.
- *CPU and memory:* from each run's time file, on galaxy (64 of its 128
  cores). CPU is user plus system time, memory the peak resident set.

## Test H (HG005, held out)

30,766,319 labelled mates without the PAR labels, 30,792,296 with them.

| run | at the truth | 99.75 % | 99.29 % | 98.00 % | 95.00 % | MAPQ ≥ 20: share / misplaced per million | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 99.851 % | 397.9 (589.2) | 144.3 (158.7) | 47.7 (50.9) | 15.2 (15.4) | 99.804 % / 528.6 | 4,254 s | 24.78 GiB |
| CERTA `--mapq pair --t2t` | 99.851 % | 210.7 (326.4) | 59.8 (66.6) | 17.9 (19.5) | 5.4 (5.5) | 99.829 % / 347.9 | 7,922 s | 42.81 GiB |
| minibwa | 99.844 % | 405.7 (646.8) | 167.5 (198.1) | 52.6 (53.2) | 52.6 (52.7) | 99.807 % / 554.3 | 3,741 s | 10.09 GiB |
| BWA-MEM2 | 99.844 % | 413.0 (634.2) | 171.4 (204.9) | 155.2 (155.5) | 155.2 (155.5) | 99.851 % / 694.7 | 17,300 s | 32.94 GiB |
| strobealign | 99.838 % | 633.7 (871.7) | 199.2 (242.6) | 152.1 (152.2) | 152.1 (152.2) | 99.470 % / 342.2 | 4,000 s | 24.19 GiB |
| minimap2 | 99.824 % | 519.1 (741.1) | 244.0 (248.4) | 167.6 (170.9) | 160.9 (161.0) | 99.734 % / 488.0 | 6,477 s | 12.67 GiB |

## Test B (HG002)

32,567,748 labelled mates without the PAR labels, 32,571,657 with them.
Test B is in-sample for the pair model, whose trees were fitted on every
pair of tests A and B.

| run | at the truth | 99.75 % | 99.29 % | 98.00 % | 95.00 % | MAPQ ≥ 20: share / misplaced per million | CPU | memory |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 99.845 % | 411.0 (438.7) | 144.7 (147.4) | 49.3 (49.8) | 20.8 (20.9) | 99.807 % / 555.7 | 3,699 s | 21.48 GiB |
| minibwa | 99.836 % | 432.6 (457.0) | 196.8 (201.0) | 61.2 (61.2) | 61.2 (61.2) | 99.801 % / 580.3 | 3,367 s | 9.66 GiB |
| BWA-MEM2 | 99.837 % | 446.0 (467.4) | 208.8 (211.5) | 166.9 (166.9) | 166.9 (166.9) | 99.846 % / 725.5 | 16,111 s | 31.47 GiB |
| strobealign | 99.832 % | 644.0 (685.4) | 214.3 (220.6) | 155.1 (155.1) | 155.1 (155.1) | 99.425 % / 327.3 | 3,752 s | 13.49 GiB |
| minimap2 | 99.826 % | 494.7 (519.7) | 234.5 (236.7) | 174.0 (174.0) | 174.0 (174.0) | 99.755 % / 505.6 | 6,677 s | 12.58 GiB |

## What changes

- **CERTA misplaces the fewest mates at every N on both tests, with or
  without the PAR labels.** It also places the most labelled mates at
  their truth.
- **On test H, the lead at 99.75 % shrinks.** Without the PAR labels CERTA
  misplaces 1.9 % fewer mates than minibwa, against 8.9 % with them.
  Against BWA-MEM2 the lead is 3.7 %, against 7.1 %.
- **At the other N it changes less.** Against minibwa the lead is 13.9 %
  (19.8 % with them) at 99.29 %, 9.3 % (4.4 %) at 98 % and 71.1 % (70.7 %)
  at 95 %. With `--t2t`, CERTA misplaces 1.93–9.67× fewer than minibwa
  (1.98–9.57×).
- **Test B barely moves.** Only 3,909 of its labels are in the PARs
  (0.012 %). CERTA's lead over minibwa at 99.75 % is 5.0 % without them
  and 4.0 % with them.
- **At each run's own MAPQ ≥ 20, strobealign and minimap2 misplace fewer
  per million** on test H (342.2 and 488.0, against CERTA's 528.6). They
  also call fewer mates confident: 99.470 % and 99.734 %, against 99.804 %.
  minibwa calls 99.807 % confident and misplaces 554.3 per million of them.
- **Paper 2 reports both** (decided 2027-01-02). Without the PAR labels,
  the comparison leaves out mates that every run places right. With them,
  it also rewards confidence at exact ties between chrX and chrY, which the
  scoring counts as right on either copy.

## Why the PAR labels favoured CERTA on test H

Test H's 25,977 PAR labels, per run:

| run | at the truth | MAPQ ≥ 20 | median MAPQ | CPU | memory |
|---|---:|---:|---:|---:|---:|
| CERTA `--mapq pair` | 99.37 % | 2.43 % | 16 | 4,254 s | 24.78 GiB |
| CERTA `--mapq pair --t2t` | 99.37 % | 17.29 % | 16 | 7,922 s | 42.81 GiB |
| minibwa | 99.37 % | 0.07 % | 0 | 3,741 s | 10.09 GiB |
| BWA-MEM2 | 99.37 % | 0.08 % | 0 | 17,300 s | 32.94 GiB |
| strobealign | 99.39 % | 0.24 % | 0 | 4,000 s | 24.19 GiB |
| minimap2 | 99.30 % | 0.12 % | 0 | 6,477 s | 12.67 GiB |

- **Every run places 99.3–99.4 % of them at their truth.** So they change
  only how the runs rank.
- **At the largest N only 0.25 % of the mates are left out.** A right mate
  ranked low takes one of those places, so a misplaced mate stays in. The
  other aligners give most PAR mates MAPQ 0, the lowest rank. CERTA ranks
  them higher (median MAPQ 16).
- **On Ensembl's GRCh38, a PAR mate fits chrX and chrY equally.** So
  BWA-MEM's MAPQ for it is 0. The pair model's training labels use the same
  scoring convention (`truth_mapq_pair.py feat` moves placements in chrY's
  PARs to chrX), so a PAR mate is right on either copy there too.
- **DeepVariant's targets here exclude the PARs**
  ([truth_2027-01_ties](../truth_2027-01_ties/README.md)), so the variant
  calls say nothing about these mates.

## Runs and checks

- **The run:** galaxy, 2027-01-02 06:51:25–06:52:50 UTC
  ([run.out](run.out)). Two processes ran at nice 10 on cores 64–127.
  Nothing was mapped or timed.
- **The inputs** ([inputs.md5](inputs.md5)) have the same checksums as in
  the tie-label check for the eight files both read. The `--t2t` records
  are the far-copy check's.
- **With all labels, the other aligners' figures equal those of the refit's
  HG005 table**
  ([holdout_H_pairlabels.md](../truth_2026-12_refit/holdout_H_pairlabels.md)).
  For example, minibwa has 646.8, 198.1, 53.2 and 52.7 in both.
  - CERTA's figures there differ slightly: 589.3, 159.4, 47.9 and 15.4 for
    the refit pair model.
  - That table ranked the trees' Phred, before `--near-copies cap` became
    the default on 2026-12-31. This one ranks the MAPQ CERTA writes.
- **Without the PAR labels, the figures equal the tie-label check's
  re-scores** ([H_nopar.md](../truth_2027-01_ties/diag/H_nopar.md),
  [H_t2t_nopar.md](../truth_2027-01_ties/diag/H_t2t_nopar.md),
  [B_nopar.md](../truth_2027-01_ties/diag/B_nopar.md)). For example, test
  H's CERTA and minibwa have 12,212.7 and 12,451.0 misplaced at 99.75 %,
  397.9 and 405.7 per million.

## What it leaves

- **The pair model's MAPQ at PAR ties** (median 16; MAPQ ≥ 20 on 2.4 %, and
  17.3 % with `--t2t`) is still open.
- **Test A**, the simulated control, was not scored again here.

## Files

- [H.md](H.md) and [B.md](B.md): the reports, with [H.tsv](H.tsv) and
  [B.tsv](B.tsv).
- [inputs.md5](inputs.md5) and [run.out](run.out). The scores wrote
  nothing to stderr, so their logs are not kept.
- Scripts: [truth_nopar.py](../../truth_nopar.py) and
  [vc/nopar_run.sh](../../vc/nopar_run.sh).
- Galaxy keeps a copy in /data/mybook/scratch/certa/nopar_2027-01.
