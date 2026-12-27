# The paper's results, re-run on current main (December 2026)

Every result the paper quotes, re-run on main at `bcb9c86` (the merge of
PR #137; the CERTA code of `3132b6a`) with the original scripts and
protocols, except the items under "Not re-run". The paper revision's
`paper/make_numbers.py` and `paper/make_figures.py` (not committed yet) read
these files; each file's header names its host, date, build and script.

## Hosts

- **galaxy**, 2026-12-20, six sessions, and 2026-12-27, Table 2's session
  again and Columba's timing: Ampere Altra (Neoverse-N1, 128 cores), two
  A100 80GB. Every pipeline ran under `taskset -c 0-63`, and
  CERTA's GPU runs used A100 1 (an idle model held 40.7 GB of its memory).
  Versions: `versions_galaxy.txt`.
- **a2**, 2026-12-20 and 2026-12-26: 4 x Xeon Gold 5218 (64 cores in 4 NUMA
  nodes), no GPU. Every pipeline ran under `numactl --interleave=all`.
  Versions: `versions_a2.txt`.

On 2026-12-20, much of galaxy's memory was held: by the WES pipeline's
jobs, and by 75 GB of this project's own scratch files in its shared
memory (`/dev/shm/a2`, written 2026-11-21 to 12-05, found and deleted on
12-26). Against October's session, minibwa took 23 % (single-end) and
18 % (paired) more wall time and paired BWA-MEM2 7 % more, at the same CPU
time, whether or not each run first read its files into the page cache
(`warm()` in `bench/final_bench.sh`). So Table 2's session ran again on
2026-12-27 on a quiet galaxy, with 206-210 GiB of its 246 GiB available
(`final_galaxy.tsv`; the 12-20 session is kept as
`final_galaxy_2026-12-20.tsv`), and Columba's timing right after it
(`k_competitors.tsv`; 12-20: `k_competitors_2026-12-20.tsv`). Table 2's
galaxy column and Fig. S1 come from that one session.

In it, each run waited until cores 64-127, which no run used, were idle
(under 1 busy core in a 5-s sample), and a run during which they averaged
2 or more was repeated, up to three tries (`final_galaxy_runs.log`).
Another job ran on galaxy from 07:58 to 08:09 UTC. The three runs it
overlapped ran again after the session; `final_galaxy.tsv`'s header gives
the details.

The slowdown did not go away. On the quiet galaxy, minibwa still took
16 % more wall time than in October (single-end 33.1 s against 28.5 s,
paired 73.1 s against 62.8 s), paired BWA-MEM2 6 % more, and minimap2 and
strobealign 4-5 % more. Their CPU time was the same, their system time
higher. CERTA's pipelines with the fallback, whose code also changed
since October, took 1-3.5 % more, and its certified-only tiers 4-5 %
more. Interval mode took far more, which the defaults added since October
explain (`feature_cost_*.tsv`).

Memory pressure does not explain what remains: the kernel's reclaim
counters, logged during the last 33 minutes on galaxy, show no reclaim at
all, also during the repeated minibwa run, with at least 35 GiB free
(`final_galaxy_vmstat.log`). The binaries, their libraries and the
indexes (all dated before October's session) and the kernel (no reboot
since August) have not changed since October; the binaries' md5s were the
same before and after the session. The cause is not known. a2 was not
affected: its December rows of the other aligners are within 1.5 % of
October's, and its runs without `warm()` within 1.7 % of those with it.

## Files

| File | What | Host |
|---|---|---|
| `final_{galaxy,a2}.tsv` | Table 2: 20 M HG002 reads or pairs, every pipeline, three rounds (`bench/final_bench.sh`, with `warm()`); galaxy 2026-12-27 | galaxy, a2 |
| `final_galaxy_runs.log`, `final_galaxy_vmstat.log` | every try of galaxy's session (start, end, spare cores busy, memory available), and the kernel's reclaim counters | galaxy |
| `final_galaxy_2026-12-20.tsv` | galaxy's 2026-12-20 session, with much of its memory in use: superseded | galaxy |
| `final_{galaxy,a2}_unwarmed.tsv` | the same protocol without `warm()`, run first (2026-12-20) | galaxy, a2 |
| `fix_cost_galaxy.tsv`, `fix_cost_galaxy_runs.log` | CERTA's rows of Table 2 with the XS fix's build (`9f2e0c2`), right after the session | galaxy |
| `full_cert_{galaxy,a2}.tsv`, `full_cert_certified.txt` | `--full-cert` at full scale, and the certified shares | galaxy, a2 |
| `{galaxy,a2}_cpu_tier.stats.json`, `galaxy_gpu_tier.stats.json` | the certified-only tier of Table 2 | galaxy, a2 |
| `feature_cost_{galaxy,a2}.tsv`, `certified_20M_galaxy.txt`, `feature_cost_certified_a2.txt` | interval mode with and without the four defaults added since October (`bench/feature_cost_bench.sh`) | galaxy, a2 |
| `certa_se_full.stats.json` | HG002, the whole sample single-end (444,524,794 reads): identical to September's run except the later `sl` key (0) | galaxy |
| `certa_pe_full.stats.json`, `certa_pe_hg001.stats.json`, `certa_pe_hg005.stats.json` | HG002, HG001 and HG005, whole samples paired | galaxy |
| `giab_chr20_vcfeval*.tsv`, `hg005_iv_f1.tsv`, `hg005_intervals.json`, `hg005_fallback_batch_f1.tsv` | variant calling on chr20 against GIAB v4.2.1 (`bench/sample_accuracy.sh`, `bench/acc_fallback_batch.sh`); the BWA-MEM2 rows are October's | galaxy |
| `weaknesses_2M.txt` | provable errors of five aligners on 2 M HG002 reads | galaxy |
| `slow_galaxy.tsv`, `slow_hifi_and_logs.txt`, `slow_reliability.txt` | the fully sensitive mappers (`bench/slow_bench.sh`) and their reliability | galaxy |
| `slow_certified.tsv` | CERTA's certified share in each configuration of `slow_galaxy.tsv` (`slow_bench.sh` discards CERTA's logs) | a2 |
| `slow_headroom.txt` | exhaustive search on the reads CERTA leaves uncertified (`bench/headroom_bench.sh`) | galaxy |
| `k_competitors.{tsv,txt}` | Columba (timing 2026-12-27, reliability 2026-12-20); DRAGMAP stays October's | galaxy |
| `k_competitors_2026-12-20.tsv`, `k_competitors_spare.log` | Columba's 2026-12-20 timing (superseded), and the spare cores during the 12-27 one | galaxy |
| `lr_certify.txt` | the HiFi certificate and the split certificate (`tools/lr_ceiling`) | galaxy |
| `verify_lemmas.txt` | `tests/verify_lemmas.cpp` | galaxy |
| `check_hg00{2,5}_2M.log`, `tamper_hg002.tsv` | the checker on 2 M HG002 and HG005 pairs, and tampered records (`bench/aim4_tamper.py`): the build with the XS fix | a2 |
| `check_main_hg005_2M.log`, `fail_main_hg005.txt` | main's HG005 output, two records rejected | galaxy |
| `check_index.log` | `certa check-index` on GRCh38 | a2 |
| `mutants_fix.log` | the mutant suite (`tests/run_mutants.sh`, every mutant, seeds 1 and 2) on the tree with the XS fix | a2 |

## The XS fix

The checker rejected two of main's records on the 2 M HG005 pairs
(`check_main_hg005_2M.log`, `xs_unproven`). They are one pair's mates.
Their `XS`, 277, was below another pair that scores 286. An anchor whose
narrowed band held no pair above its threshold had bounded the pairs in
that band only. Pairs outside the band were bounded only through R1's own
anchors, which missed them when R1 moved to those anchors from a weaker
pair.

The fix is in `include/certa/pair.h` (`S2late`), merged in PR #151
(`9f2e0c2`). `THEORY.md`, "Bug found
(fixed): an anchor with none relevant in its band", gives the cause and
the proof. Test family R reproduces the case; mutant P25 removes the
fix and P26 weakens it. The fix changes only `XS`, and only in such pairs:
- On the 2 M HG002 pairs, its output equals main's.
- On the 2 M HG005 pairs, only those two records differ, in `XS`.

The checker's numbers come from the fixed build (certa md5
`033299555eb3613f83def5759a2ed40e`, a2), mapped with `--intervals
--witness`: `check_hg00{2,5}_2M.log` and `tamper_hg002.tsv`. The
whole-sample results stay on `bcb9c86`.

Table 2's CERTA rows stay on `bcb9c86` too. The fix's build (`9f2e0c2`),
timed with the same protocol right after galaxy's 2026-12-27 session
(`fix_cost_galaxy.tsv`), is within 0.6 % of them paired and 0.5 %
single-end (the GPU tier, timed once: 2.2 %).

The mutant suite ran on the fixed tree (`mutants_fix.log`). It kills 260
mutants; the other 11 are the equivalent ones. F7's line says
`UNEXPECTED` because it ran expecting "killed". `THEORY.md` §9a then
proved F7 equivalent: it changes only the point MAPQ, never `XQ`.

`bench/aim4_tamper.py` was fixed too. Its `dist-1` fault measured the
insert size from POS, not from the certified start (`OP`) of a record that
`--long-gaps` realigned, so two of its "false" records were true.

## Not re-run

- **Engineering history**, which stays on its builds by design:
  - the memory and speed changes (`../hg002_2026-10/memory_*`);
  - the exhaustive search before pass V (`../hg002_2026-10/slow_headroom.txt`,
    beside this folder's run on main);
  - the long-read optimization steps (`../aim6_2026-10/certify_cost.txt`).
- **Unchanged tools:**
  - DRAGMAP;
  - BWA-MEM2's variant-calling rows.
- **Fixed by construction:**
  - the k = 2 baseline without the second pass (`full_444M_gpu_k2`): its
    first pass is the default's, whose output is unchanged;
  - the long reads' statistics and verified subsample (`../aim6_2026-10`):
    the re-run reproduces every certificate count.
- **Not re-run, inputs checked:**
  - `within_rate.py` (each tool's unmapped reads against its own error
    rate);
  - the recheck of the misses.
  
  Their inputs are unchanged: the re-run's single-end reliability blocks
  equal October's line for line. The exception is RazerS 3's choice of
  primary record among equal hits, which moved for one read.
- **Not quoted:** the second index's first study (`../aim1_2026-10`):
  `make_numbers.py` still defines its macros, but the text uses none.
