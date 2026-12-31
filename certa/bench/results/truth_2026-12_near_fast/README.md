# A cheaper search for `--near-copies cap`, the same records (2026-12-31)

In [truth_2026-12_near](../truth_2026-12_near/README.md), `--near-copies
cap` lowered DeepVariant's errors with and without `--t2t`. Without
`--t2t`, though, its search cost 6.7–7.4 % more CPU than `--near-copies
off`, over the 5 % its rule allows, so it stayed an option, off by default
(PR #176). This test asks only whether a search that writes the same
records for less stays within that limit.

**The plan was fixed before any galaxy run** ([PLAN.txt](PLAN.txt)). It
was committed with the code at 08:46:59 UTC (a4cc4fe). Galaxy's build
started at 08:48:23 and the first mapping at 08:58:07. The plan fixes the
runs, a check that the records are the same, the cost rule, and that
nothing is re-run or tuned after seeing the results.
- *One slip in its wording:* it gives the tiles' spacing as BMAX − pad − 1,
  an earlier form's. The code committed with it, which galaxy ran, spaces
  them BMAX − pad apart, as [THEORY.md](../../../THEORY.md) §7 (Lemma NT)
  says. Either spacing puts every alignment above the threshold wholly in
  a tile, so both write the same records. The timings are the committed
  spacing's.

## Verdict

| configuration | records | (1) HG002 v5.0q errors | (2) held out, summed | (3) CPU: HG002, HG005, HG001 | memory | rule |
|---|---|---|---|---|---|---|
| without `--t2t` | the same | 3,512 → **3,496** | 4,271 → **4,248** | +2.08 %, +2.23 %, +1.72 % | −0.17 %, −0.23 %, −0.02 % | **holds** |
| with `--t2t` | the same | 3,290 → **3,269** | 3,931 → **3,903** | +0.91 %, +0.79 %, +0.72 % | −0.01 %, +0.13 %, −0.04 % | **holds** |

Held out: HG005 v4.2.1, HG001 v4.2.1 and HG001 Platinum Pedigree. The
rule allows at most 5 % more CPU and 1 % more memory on each subset.
[vc/near_fast_rule.py](../../vc/near_fast_rule.py) applied it to
[costs.tsv](costs.tsv) ([rule.out](rule.out)).

- **The records are the same.** Each of the 12 CRAMs decodes to the same
  records as its counterpart from truth_2026-12_near, both with TLEN as
  decoded and with |TLEN| ([md5/](md5/)). So (1) and (2) of that test's
  rule hold as they did, and the errors are from its calls.
- **The cost rule holds in both configurations.** So `--near-copies cap`
  is now the default with `--intervals` and paired input, as the plan
  fixes, and `--near-copies off` turns it off
  ([README](../../../README.md)).
- **The CPU the search adds fell by 68–74 % without `--t2t` and 61–73 %
  with it**, to 2.7–3.6 µs a read and 2.1–2.7 µs.

## Errors, CPU and memory

| subset | errors, off → cap | CPU, off | CPU the cap adds: 12-30 search | this search | per read: 12-30 | this | memory, off → cap |
|---|---|---:|---:|---:|---:|---:|---:|
| HG002 | 3,512 → 3,496 | 3,409 s | +251 s (+7.39 %) | **+71 s (+2.08 %)** | 12.6 µs | **3.6 µs** | 21.52 → 21.48 GiB |
| HG002 `--t2t` | 3,290 → 3,269 | 5,951 s | +138 s (+2.33 %) | **+54 s (+0.91 %)** | 7.0 µs | **2.7 µs** | 42.86 → 42.85 GiB |
| HG005 | 647 → 647 | 3,210 s | +224 s (+6.95 %) | **+72 s (+2.23 %)** | 11.1 µs | **3.5 µs** | 21.52 → 21.47 GiB |
| HG005 `--t2t` | 561 → 560 | 5,808 s | +149 s (+2.58 %) | **+46 s (+0.79 %)** | 7.4 µs | **2.3 µs** | 42.84 → 42.89 GiB |
| HG001 | 699 → 697; PP 2,925 → 2,904 | 3,119 s | +207 s (+6.71 %) | **+54 s (+1.72 %)** | 10.3 µs | **2.7 µs** | 21.40 → 21.39 GiB |
| HG001 `--t2t` | 634 → 634; PP 2,736 → 2,709 | 5,843 s | +156 s (+2.69 %) | **+42 s (+0.72 %)** | 7.8 µs | **2.1 µs** | 42.74 → 42.73 GiB |

- *Errors:* FN + FP of DeepVariant's PASS calls on the targets, against
  v5.0q on HG002 and v4.2.1 on the others (PP: Platinum Pedigree v1.2.1).
  They are truth_2026-12_near's, whose records these runs write again.
- *CPU and memory:* user + system time and peak memory of mapping the
  subset on galaxy, `-t 64` on cores 0–63, each cap run against the off
  run just before it. The 12-30 search's figures are from truth_2026-12_near's
  [costs.tsv](../truth_2026-12_near/costs.tsv): HG005's pair with `--t2t`
  and both of HG001's come from its repeated pairs.
- *Per read:* the CPU the cap adds over the reads mapped: 19,890,218,
  20,193,432 and 20,079,468.
- *The host:* the off runs took −0.2 % to +1.0 % more CPU than on 12-30,
  for the same records, so galaxy was in about the same state.

## How the search got cheaper

Two steps skip work whose result is already known, so every record stays
as it was ([THEORY.md](../../../THEORY.md) §7; `near_possible` in
`include/certa/interval.h`, `band_tiles` in `include/certa/pair.h`). With
`--near-copies off` nothing runs differently.
- **Lemma NR, before the search.** An alignment of a read of L bases
  scoring above t has an exact run of at least near_run(L, t) bases. For
  151 bases that is 73 when the record matches exactly in a proper pair
  (t = 141), 37 outside a proper pair (t = 134) and 13 at the lowest
  threshold (t = 97). On a2, two thirds of the searches needed a run of 60
  or more.
  If no such run lies in the window, off the record's own diagonals, no
  copy can count, and the search is skipped.
- **Lemma NT, in the search.** The area the bands would cover is first
  aligned in tiles 96 diagonals wide, BMAX − pad apart. A copy that counts
  lies wholly inside one tile. If no tile scores above t, the search
  returns nothing, as it would have; otherwise the bands are aligned as
  before.
- **What each step removes** (a2, HG002's subset, instrumented builds):
  - The run check rules out 18,208,872 of the 19,142,293 searches
    (95.1 %), for 31.8 s of CPU in all.
  - The 933,421 searches it lets through took 106.9 s without the tiles.
    With them they took 35.2 s: 484,043 reached the tiles, and the tiles
    ruled out 463,397. The other 20,646 are the copies found, as many as
    without the steps.
  - The instrumented build with the tiles had the earlier spacing, a
    diagonal closer.

## Development on a2 (not part of the rule)

HG002's subset (9,945,109 pairs), `-t 32` on cores 0–31 of a2 (Xeon Gold
5218), with `--intervals --iv-pair all --iv-rescue local --mapq pair`.
Each cap run is timed against an off run of the same build.

| build | records, off and cap | CPU the cap adds | memory the cap adds |
|---|---|---:|---:|
| main 7c55dfc | main's | +7.33 %, +7.21 % | +0.00 %, −0.03 % |
| the run check alone | main's | +4.25 %, +4.26 % | +0.08 %, +0.07 % |
| run check, a q-gram gate and tiles (dropped) | main's | +2.43 %, +2.47 % | −0.00 %, +0.01 % |
| run check and tiles, BMAX − pad − 1 apart | main's | +1.94 % to +2.05 % (4 runs) | −0.03 % to +0.05 % |
| run check and tiles, BMAX − pad apart (committed) | main's | **+2.14 %, +2.09 %** | −0.13 %, +0.07 % |

- *Records:* every build's SAM has main's md5, with `--near-copies off`
  (`2c40f5b4…`) and with cap (`50566cf8…`).
- *The q-gram gate:* an alignment above t has at least (L − 7) − 8e of the
  read's 8-grams exactly. With the tiles, testing that cost more than it
  saved.
- *The spacing:* the last two rows differ by less than a2's spread between
  runs. Its off runs took 0.7–0.9 % more CPU in the last pair than in the
  pair before. The committed spacing is the widest that holds every
  alignment above t. Mutant NC4 spaces the tiles one diagonal wider, and
  the tests catch it.

## Runs and checks

- **Build:** a4cc4fe (main 7c55dfc plus the change). Galaxy's copy of
  `pair.h`, `interval.h` and `map_config.cpp` has the committed md5s. It
  was built with `-DCERTA_CUDA=OFF` and gcc 15.2.0
  ([build.log](build.log); certa md5 `2712ec94…`).
- **Mappings** ([run.out](run.out), by
  [vc/near_fast_run.sh](../../vc/near_fast_run.sh) and
  [vc/dv_final.sh](../../vc/dv_final.sh)): galaxy, 08:58–09:33 UTC,
  `-t 64` on cores 0–63, samtools on cores 64–95. Each genome's subset was
  mapped four times back to back: `--near-copies off` and `cap`, without
  and with `--t2t`. The subsets were built again from the target records
  ([subsets.md5](subsets.md5)). Times and logs are in [vc/](vc/).
- **Records** ([vc/near_md5.sh](../../vc/near_md5.sh), samtools 1.24,
  09:33–10:37 UTC): every CRAM against truth_2026-12_near's counterpart
  ([md5/](md5/)).
- **Other work** ([busy.tsv](busy.tsv), by
  [vc/busy_sampler.py](../../vc/busy_sampler.py) every 30 s, 216 samples):
  processes outside the run's session used 0.47–0.59 cores (mean 0.49),
  none more than 0.03. Every pair averaged 0.54–0.56 cores, below the 2
  that would have called for a repeat. At the start galaxy had 9.7 GB
  free and 222 GB available ([host_start.txt](host_start.txt)).
- **Tests before the runs** (WSL, on a4cc4fe's code):
  - The unit tests passed on seeds 1 and 11–13. They compare near_copy
    with and without both steps, including copies exactly at the run
    bound and single runs from every window start.
  - CI's suite passed: seeds 11–15 of test_certa, verify_lemmas, and
    test_longread 1 and 2.
  - The mutants NC1–NC5 were all caught. Failing checks on seed 1 / seed
    2: NC1 11/5, NC2 2/2, NC3 10/4, NC4 1/1, NC5 14/40.
- **Lemma NR, checked** (`verify_lemmas`, added with this write-up). A
  dynamic program gives the best score an alignment can reach with no
  exact run longer than R. near_run(L, t) is never above the shortest run
  an alignment above t must have. This held for every t, at every L up to
  160 and every 17th from 167 to 320: 15,485 (L, t) pairs, equal to the
  shortest run in 11,277.
- **The default** (`src/map_config.cpp`), on 100,000 simulated pairs in
  WSL:
  - With no `--near-copies`, `--intervals` writes the same SAM file,
    header included, as `--near-copies cap`, both with `--mapq pair` and
    with `--mapq point`.
  - `--near-copies off` turns it off. Its records differ from the
    default's in 1,792: a copy is found near each, and the cap lowers MAPQ
    on 1,630 of them.
  - `certa check` accepts 100 % of the default's records, as of off's,
    when the run writes witnesses (`--witness`).
  - Without `--intervals`, or with single-end reads, nothing changes, and
    `--near-copies cap` is still refused.
  - The header's `@PG` line lists `--near-copies cap` whenever it is on,
    the default included, because the version (VN) does not tell builds
    apart.
  - CI's suite passed on this build too: seeds 11–15 of test_certa,
    verify_lemmas (with the Lemma NR check) and test_longread 1 and 2.

## What it leaves

- **The scope of the measured gain.** Accuracy was measured with
  `--iv-pair all --iv-rescue local --mapq pair`. With `--mapq point` or
  `--mapq cal` the cap applies too, but its effect on calls was not
  scored.
- **A lead:** the 141 records whose nearby alignment outscores CERTA's
  own ([truth_2026-12_near](../truth_2026-12_near/README.md#what-the-cap-does-to-the-records)).
