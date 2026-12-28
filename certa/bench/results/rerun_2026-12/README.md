# The paper's results, re-run on current main (December 2026)

Every result the paper quotes, re-run on main at `bcb9c86` (the merge of
PR #137; the CERTA code of `3132b6a`) with the original scripts and
protocols, except the items under "Not re-run". The paper revision's
`paper/make_numbers.py` and `paper/make_figures.py` (not committed yet) read
these files; each file's header names its host, date, build and script.

## Hosts

- **galaxy**, 2026-12-20, six sessions, and 2026-12-27: Table 2's session,
  Columba's timing and `--full-cert` at full scale again. Ampere Altra
  (Neoverse-N1, 128 cores, one NUMA node), two A100 80GB. Every pipeline
  ran under `taskset -c 0-63`, and CERTA's GPU runs used A100 1 (an idle
  model held 40.7 GB of its memory). Versions: `versions_galaxy.txt`.
- **a2**, 2026-12-20 and 2026-12-26: 4 x Xeon Gold 5218 (64 cores in 4 NUMA
  nodes), no GPU. Every pipeline ran under `numactl --interleave=all`.
  Versions: `versions_a2.txt`.

On 2026-12-20, galaxy ran the other aligners slower than in October: at
the same CPU time, minibwa took 23 % (single-end) and 18 % (paired) more
wall time and paired BWA-MEM2 7 % more, whether or not each run first read
its files into the page cache (`warm()` in `bench/final_bench.sh`). Much of
galaxy's memory was held then, by the WES pipeline's jobs and by 75 GB of
this project's own scratch files in its shared memory (`/dev/shm/a2`,
deleted 12-26). So Table 2's session ran again on 2026-12-27 at 07:20 UTC
with 206-210 GiB of its 246 GiB available
(`final_galaxy_2026-12-27am.tsv`). minibwa still took 16 % more there
(33.1 s single-end, against 28.5 s), so a test of its own followed
(`minibwa_test.txt`, `bench/minibwa_sched_test.sh`).

The test found the cause: a forgotten waiting loop, `until ...; do timeout
60 tail -f /dev/null; done`, which another session had left on galaxy on
2026-12-11 at 13:12 UTC and which never ended. galaxy's coreutils are
uutils 0.2.2 (Rust), whose `tail -f` watches its file with inotify, and
inotify reports every write to /dev/null, where every timed run writes its
output. So the tail woke thousands of times a second during the runs, on
their cores: it took 47 % of the times minibwa's threads were switched out
while runnable, and the frequency governor's per-core sampling took most of
the rest. The loop was stopped at 10:25 UTC, and `bench/final_bench.sh` now
stops if any process watches /dev/null. Three minibwa runs at 15:41 UTC
took 28.9-29.0 s.

The loop did not slow every pipeline. In the morning's session, against
the evening's (below), minibwa took 15 % more wall time and minimap2 4 %
more, the other aligners at most 0.4 % more, and CERTA's pipelines at most
0.6 % more; CERTA's rows of 12-20 were no slower than the evening's either.
Columba, Yara, RazerS 3 and the HiFi runs of minimap2 and Winnowmap wrote
their output to files, not to /dev/null. So the other galaxy timings of
this re-run, all made while the loop was alive, stand:
`fix_cost_galaxy.tsv`, `feature_cost_galaxy.tsv` and
`full_cert_galaxy_2026-12-20.tsv` time CERTA alone, and `slow_galaxy.tsv`
CERTA and tools that wrote files. Only the minibwa and minimap2 rows of
`final_galaxy_unwarmed.tsv` are too long.

The next session, from 15:42 UTC, showed a second effect. Only 21 GB of
galaxy's memory was free: its page cache had grown to 195 GB, and another
session held 51 GB in /dev/shm. minibwa's index then missed huge pages, and
the kernel stalled to compact and reclaim memory: its run took 34.5 s and
5 % more CPU time. That session was stopped after five runs. With the other
session's files deleted, the next one started with 76 GiB free.
`bench/final_bench.sh` now stops if less than 40 GiB is free, and repeats
a run during which the kernel fell back from huge pages, stalled to compact
memory or reclaimed it directly.

Table 2's galaxy column and Fig. S1 come from that session, 2026-12-27
15:55-16:51 UTC (`final_galaxy.tsv`). Each run waited until cores 64-127,
which no run used, were idle (under 1 busy core in a 5-s sample), and was
to be repeated, up to three tries, if they averaged 2 or more during it or
if the kernel fell back from huge pages, compacted or reclaimed memory
meanwhile. No run was: 52 tries for 52 rows, the spare cores at most 0.78
busy, 76-77 GiB free (`final_galaxy_runs.log`; `final_galaxy_vmstat.log`,
the kernel's counters every 30 s). Columba's timing followed, then CERTA's
`--full-cert` on the same 2 M reads and pairs, for the paper's ratio
between the two (`k_competitors.tsv`), then `--full-cert` at full scale
(`full_cert_galaxy.tsv`).

Against October, at the same CPU time (within 0.4 %), minibwa took 0.7 %
(single-end) and 0.9 % (paired) more wall time, minimap2 1.1 % and
Bowtie 2 0.5 % more, BWA-MEM2 2.1 % and 5.6 % (paired, one run) more and
strobealign 3.6 % more. CERTA's pipelines with the fallback took 1.2-3.4 %
more and its certified-only tiers 6-7 % more: single-end at the same CPU
time as in October, paired with about 3 % more, after the code changes
since then. Against its own rows of 12-20, the same build, CERTA's took
0-0.9 s more wall time at the same CPU time. These last differences have
no known cause. Interval mode took far more than in October, which the
defaults added since then explain (`feature_cost_*.tsv`).

a2 was not affected: it has GNU coreutils and nothing watching /dev/null.
Its December rows of the other aligners are within 1.5 % of October's,
and its runs without `warm()` within 1.7 % of those with it.

## Files

| File | What | Host |
|---|---|---|
| `final_{galaxy,a2}.tsv` | Table 2: 20 M HG002 reads or pairs, every pipeline, three rounds (`bench/final_bench.sh`, with `warm()`); galaxy 2026-12-27 evening | galaxy, a2 |
| `final_galaxy_runs.log`, `final_galaxy_vmstat.log` | every try of galaxy's session (start, end, spare cores busy, memory available and free, and the kernel's huge-page fallbacks, compaction stalls and direct-reclaim scans during it), and the kernel's counters every 30 s | galaxy |
| `final_galaxy_2026-12-20.tsv` | galaxy's 2026-12-20 session, with much of its memory in use: superseded | galaxy |
| `final_galaxy_2026-12-27am.tsv`, `final_galaxy_runs_2026-12-27am.log`, `final_galaxy_vmstat_2026-12-27am.log` | galaxy's 2026-12-27 morning session, while the forgotten `tail -f /dev/null` ran: superseded | galaxy |
| `minibwa_test.txt` | the test that found it: minibwa under `perf sched`, its variants and preemptions (`bench/minibwa_sched_test.sh`, `bench/page_cache_folios.py`) | galaxy |
| `final_{galaxy,a2}_unwarmed.tsv` | the same protocol without `warm()`, run first (2026-12-20) | galaxy, a2 |
| `fix_cost_galaxy.tsv`, `fix_cost_galaxy_runs.log` | CERTA's rows of Table 2 with the XS fix's build (`9f2e0c2`), right after the session | galaxy |
| `fallback_rss_galaxy.tsv` | the peak memory of Table 2's CERTA + minibwa pipelines as a whole, three runs each (`bench/fallback_rss.sh`, `bench/pipeline_rss.py`; memory only), 2026-12-28 | galaxy |
| `full_cert_{galaxy,a2}.tsv`, `full_cert_certified.txt` | `--full-cert` at full scale, and the certified shares; galaxy 2026-12-27 evening | galaxy, a2 |
| `full_cert_galaxy_monitor.log`, `full_cert_galaxy_rows.log`, `full_cert_galaxy_2026-12-20.tsv` | galaxy's spare cores, free memory and kernel events every 5 s during that session, each row's end, and the 12-20 session: superseded | galaxy |
| `{galaxy,a2}_cpu_tier.stats.json`, `galaxy_gpu_tier.stats.json` | the certified-only tier of Table 2 | galaxy, a2 |
| `feature_cost_{galaxy,a2}.tsv`, `certified_20M_galaxy.txt`, `feature_cost_certified_a2.txt` | interval mode with and without the four defaults added since October (`bench/feature_cost_bench.sh`) | galaxy, a2 |
| `certa_se_full.stats.json` | HG002, the whole sample single-end (444,524,794 reads): identical to September's run except the later `sl` key (0) | galaxy |
| `certa_pe_full.stats.json`, `certa_pe_hg001.stats.json`, `certa_pe_hg005.stats.json` | HG002, HG001 and HG005, whole samples paired | galaxy |
| `giab_chr20_vcfeval*.tsv`, `hg005_iv_f1.tsv`, `hg005_intervals.json`, `hg005_fallback_batch_f1.tsv` | variant calling on chr20 against GIAB v4.2.1 (`bench/sample_accuracy.sh`, `bench/acc_fallback_batch.sh`); the BWA-MEM2 rows are October's | galaxy |
| `weaknesses_2M.txt` | provable errors of five aligners on 2 M HG002 reads | galaxy |
| `slow_galaxy.tsv`, `slow_hifi_and_logs.txt`, `slow_reliability.txt` | the fully sensitive mappers (`bench/slow_bench.sh`) and their reliability | galaxy |
| `slow_certified.tsv` | CERTA's certified share in each configuration of `slow_galaxy.tsv` (`slow_bench.sh` discards CERTA's logs) | a2 |
| `slow_headroom.txt` | exhaustive search on the reads CERTA leaves uncertified (`bench/headroom_bench.sh`) | galaxy |
| `k_competitors.{tsv,txt}` | Columba, timed with CERTA's `--full-cert` on the same reads in one session (2026-12-27 evening; reliability 2026-12-20); DRAGMAP stays October's | galaxy |
| `k_competitors_spare.log`, `k_competitors_certa_runs.log` | the spare cores during Columba's runs, and the kernel's events during CERTA's | galaxy |
| `k_competitors_2026-12-20.tsv`, `k_competitors_2026-12-27am.tsv`, `k_competitors_spare_2026-12-27am.log` | Columba's earlier timings: superseded | galaxy |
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
timed with the same protocol right after galaxy's 2026-12-27 morning
session (`fix_cost_galaxy.tsv`), was within 0.6 % of that session's rows
paired and 0.5 % single-end (the GPU tier, timed once: 2.2 %).

The mutant suite ran on the fixed tree (`mutants_fix.log`). It kills 260
mutants; the other 11 are the equivalent ones. F7's line says
`UNEXPECTED` because it ran expecting "killed". `THEORY.md` §9a then
proved F7 equivalent: it changes only the point MAPQ, never `XQ`.

`bench/aim4_tamper.py` was fixed too. Its `dist-1` fault measured the
insert size from POS, not from the certified start (`OP`) of a record that
`--long-gaps` realigned, so two of its "false" records were true.

## The fallback pipelines' memory

`/usr/bin/time`'s `%M` is the peak of the largest single process. For the
CERTA + minibwa pipelines, whose two processes run at the same time,
Table 2's session therefore recorded only CERTA's own peak.
`fallback_rss_galaxy.tsv` gives the pipelines' peak as a whole
(2026-12-28, `bench/fallback_rss.sh`). `bench/pipeline_rss.py` summed the
resident sets of each pipeline's processes every 0.1 s, in three more runs
of each of Table 2's five fallback configurations (64 + 64 threads; memory
only, so these runs did not wait for idle cores):
- **Single-end:** 29.0 GiB on the CPU and 31.8 GiB with the A100. CERTA's
  own peaks are 21.2 and 24.2 GiB, and minibwa's 7.7 GiB.
- **Paired, `-K 10m` (Table 2):** 29.4 GiB on the CPU and 33.0 GiB with the
  A100. CERTA's own peaks are 21.5 and 25.0 GiB, and minibwa's 8.0 GiB.
- **Paired, minibwa's default batch (Table 4's calls):** 36.3 GiB, with
  minibwa's own peak at 14.9 GiB.

The values are medians of three runs, which agree within 0.3 %. The two
processes peak together: the sum of their own peaks is at most 0.45 %
above the sampled peak. CERTA's own peak matches Table 2's session within
0.5 %: the largest difference is in the A100 single-end run, 24.15 against
24.26 GiB, and that session's own three runs range from 24.16 to 24.26 GiB.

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
