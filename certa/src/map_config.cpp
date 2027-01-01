#include "map_config.h"

#include <algorithm>
#include <cstdio>
#include <stdexcept>

namespace certa {

MapConfig MapConfig::from_args(const Args& a) {
  if (a.pos.size() != 2 && a.pos.size() != 3)
    throw std::runtime_error(
        "usage: certa map ref.cidx reads.fq[.gz] [mates.fq[.gz]] [-k 5] [--k1 2] [--budget 16] [--budget2 256] "
        "[--budget3 0] [--support3 2] [--local 0] [--full-cert] [--adaptive-parts 0|1|2] [--vbudget 4096] [--index2 second.cidx] [--mapq-limit 8] [--mapq-local] [-t N] [--gpu] [--device 0] [-o out.sam] "
        "[-u uncertified.fq] [-U uncertified_mates.fq] [--fallback-mates pair|single -S single_mates.fq] [--max-dist 850] [--pair-prove 10] [--pair-giveup 10] [--pair-anchors 16] [--stats s.json] [--batch N] [--io-threads N] [--serial-stages] "
        "[--bio [--bio-snv 0.001] [--bio-titv 2.1] [--bio-indel 0.0001] [--bio-seq-indel 0.00001] [--bio-gap-ext 0.5] "
        "[--bio-str-min 4] [--bio-str-slope 3] [--bio-str-cap 24] [--bio-gap-cap 50] [--bio-delta 60] [--bio-max-band 1024] "
        "[--bio-budget 4096] [--bio-insert 400,100] [--bio-improper 40] [--bio-rescue-loci 8] [--bio-run-table 1] "
        "[--bio-calibrated] [--bio-phantom 0] [--bio-phantom-pi 1e-6] [--bio-phantom-err 1e-3] "
        "[--bio-phantom-bed FILE] [--bio-phantom-pi-unique 0]]");
  MapConfig c;
  c.index_path = a.pos[0];
  c.reads_path = a.pos[1];
  // Paired-end: a second FASTQ with the mates, in the same order.
  if (a.pos.size() == 3) c.mates_path = a.pos[2];

  // Pass 1 runs every read with the small budget and without S2 (uniform,
  // fast GPU warps). Pass 2 re-runs only the reads pass 1 could not certify,
  // as a compacted batch with --budget2 and S2, so the expensive work stays
  // among hard reads. Each re-run read gets exactly its single-pass result.
  Params& p = c.p1;
  p.k = a.geti("-k", 5);
  p.budget = a.geti("--budget", a.geti("--cap", 16));  // --cap: the v0.1 name
  if (p.k < 0 || p.k > KMAX) throw std::runtime_error("-k must be in [0, 5]");
  if (p.budget < 1 || p.budget > GPU_BUDGET_MAX) throw std::runtime_error("--budget must be in [1, 256]");
  // --mapq cal (paired interval mode): the fitted MAPQ (certa/interval.h
  // cal_mapq); --mapq pair: the pair model's (certa/pair_model.h). Both were
  // fitted with --mapq-limit 10.
  const std::string mapq_model = a.get("--mapq", "point");
  if (mapq_model != "point" && mapq_model != "cal" && mapq_model != "pair")
    throw std::runtime_error("--mapq must be point, cal or pair");
  c.out.mapq_cal = mapq_model == "cal";
  c.out.mapq_pair = mapq_model == "pair";
  // PR mates' point MAPQ: from S2, the certified bound on every other pair
  // (bound, the default; what --mapq cal and --mapq pair were fitted on), or
  // from the best other pair found (found: BWA-MEM's rule; DeepVariant
  // misses fewer variants with it, but on HG002 tests A and B it nearly
  // doubles the misplaced mates among the confident ones;
  // bench/VALIDATION_RESULTS.md, "The MAPQ of mates placed by the pair").
  const std::string pr_mapq = a.get("--pr-mapq", "bound");
  if (pr_mapq != "bound" && pr_mapq != "found") throw std::runtime_error("--pr-mapq must be bound or found");
  if (pr_mapq == "found" && (c.out.mapq_cal || c.out.mapq_pair))
    throw std::runtime_error("--pr-mapq found does not combine with --mapq cal or pair (fitted on bound)");
  c.out.pr_mapq_bound = pr_mapq == "bound";
  // MAPQ only: the second-best estimate beyond the certified radius, up to
  // this many edits (0 = off).
  p.mapq_limit = a.geti("--mapq-limit", c.out.mapq_cal || c.out.mapq_pair ? 10 : 8);
  // --mapq-local: the second-best estimate beyond the radius is the best
  // *local* (clipped) affine score among the other candidates (BWA-MEM's XS,
  // counting partial paralogs), not the closest end-to-end one's score. MAPQ
  // only; the certificate and d2x are unchanged. No effect with --mapq-limit 0.
  p.mapq_local = a.has("--mapq-local") ? 1 : 0;
  // S2 is off by default: on synthetic truth most S2 placements with MAPQ >= 20
  // were wrong, and on HG002 S2 reads were enriched at false-positive calls.
  p.s2_limit = a.geti("--s2", 0);
  if (p.s2_limit < 0 || p.s2_limit > S2_MAX) throw std::runtime_error("--s2 must be in [0, 10]");
  c.out.s2_limit = p.s2_limit;
  Params& p2 = c.p2;
  p2 = p;
  p2.budget = a.geti("--budget2", 256);
  if (p2.budget != 0 && (p2.budget < p.budget || p2.budget > GPU_BUDGET_MAX))
    throw std::runtime_error("--budget2 must be 0 or in [budget, 256]");
  if (p2.budget == 0) p2.budget = p.budget;
  p.s2_limit = 0;
  // Pass 1 also uses a smaller radius (--k1): wide bands for R up to k are
  // only needed by the few reads pass 1 cannot certify.
  p.k = std::min(p2.k, a.geti("--k1", 2));
  if (p.k < 0) throw std::runtime_error("--k1 must be >= 0");

  // --full-cert: the most certified reads the certificates allow, at a cost
  // in speed: pass 3 with budget 4096, pass V (adaptive parts) and pass L
  // with t = 2 unless given.
  c.full_cert = a.has("--full-cert");
  // Pass 3 (CPU, opt-in): larger budgets for reads whose parts are all
  // repetitive. It certifies ~0.9% more reads but costs more CPU than the
  // fallback mapper spends on them, so it is off by default; use
  // --budget3 4096 (or --full-cert) for maximum certification.
  Params& p3 = c.p3;
  p3 = p2;
  p3.budget = a.geti("--budget3", c.full_cert ? HOST_BUDGET_MAX : 0);
  if (p3.budget != 0 && (p3.budget < p2.budget || p3.budget > HOST_BUDGET_MAX))
    throw std::runtime_error("--budget3 must be 0 or in [budget2, 4096]");
  if (p3.budget == 0) p3.budget = p2.budget;
  // Pass 3 verifies only clusters hit by >= t distinct parts (radius |S| - t),
  // which skips the flood of single-part hits from repetitive parts.
  p3.min_support = a.geti("--support3", 2);
  if (p3.min_support < 1 || p3.min_support > PMAX) throw std::runtime_error("--support3 must be in [1, 16]");
  // Pass L (CPU, opt-in): certified local alignment (tier SL) for reads still
  // uncertified. --local t verifies chains hit by >= t parts; 2 is the
  // cheap setting (t = 1 costs ~10x more on HG002 for +0.16 points).
  Params& pl = c.pl;
  pl = p2;
  pl.budget = std::max(p2.budget, p3.budget);
  pl.local = a.geti("--local", c.full_cert ? 2 : 0);
  pl.local_only = 1;
  if (pl.local < 0 || pl.local > PMAX) throw std::runtime_error("--local must be in [0, 16]");

  PairParams& pp = c.pp;
  pp.se = p2;
  pp.se.budget = std::max(p2.budget, p3.budget);
  pp.se.min_support = 1;
  pp.max_dist = a.geti("--max-dist", 850);
  if (pp.max_dist < 0) throw std::runtime_error("--max-dist must be >= 0");
  // How deep the pair certificate proves XS, its bound on every other proper
  // pair (certa/pair.h, PairParams). The defaults stop where the pair MAPQ
  // saturates; truth labelling proves deeper (bench/truth_label.py).
  pp.prove_margin = a.geti("--pair-prove", pp.mapq_margin);
  pp.giveup_margin = a.geti("--pair-giveup", pp.mapq_margin);
  pp.max_anchors = a.geti("--pair-anchors", 16);
  if (pp.prove_margin < 1 || pp.prove_margin > 1000) throw std::runtime_error("--pair-prove must be in [1, 1000]");
  if (pp.giveup_margin < 0 || pp.giveup_margin > 1000) throw std::runtime_error("--pair-giveup must be in [0, 1000]");
  if (pp.max_anchors < 1 || pp.max_anchors > 4096) throw std::runtime_error("--pair-anchors must be in [1, 4096]");
  c.out.max_dist = pp.max_dist;
  c.out.unc_tags = a.has("--unc-tags");

  // Interval output: no read goes to the fallback; tier R (CPU) for every
  // read still uncertified, pairs placed by certa/interval.h.
  c.intervals = a.has("--intervals");
  RepeatParams& rp = c.rp;
  rp.tau = a.geti("--iv-tau", 256);
  rp.cmax = a.geti("--iv-cmax", 4096);
  rp.samples = a.geti("--iv-samples", 8);
  rp.sub_margin = a.geti("--iv-margin", 20);
  rp.fallback_samples = a.geti("--iv-fallback", 8);
  rp.lb_chains = a.geti("--iv-chains", 8);
  rp.vote_occ = a.geti("--iv-vote-occ", 256);
  rp.vote_top = a.geti("--iv-vote-top", 8);
  rp.vote_pad = a.geti("--iv-vote-pad", 16);
  // --iv-wide 1: a band of BMAX - 1 diagonals around tier R's best alignment
  // when it may clip an indel (certa/repeat.h, RepeatParams::wide; 0: off).
  rp.wide = a.geti("--iv-wide", 1);
  if (rp.tau < 0 || rp.cmax < 1 || rp.samples < 1 || rp.sub_margin < 0 || rp.fallback_samples < 0 ||
      rp.lb_chains < 0 || rp.vote_occ < 0 || rp.vote_top < 0 || rp.vote_pad < 0 || rp.vote_pad > (BMAX - 1) / 2 ||
      (rp.wide != 0 && rp.wide != 1))
    throw std::runtime_error("bad --iv-* parameters");
  // --mapq cal and --mapq pair were fitted on the records of --iv-mapq cert
  // (their MAPQ is an input), which they imply.
  const bool fitted = c.out.mapq_cal || c.out.mapq_pair;
  const std::string mapq_mode = a.get("--iv-mapq", fitted ? "cert" : "point");
  if (mapq_mode != "point" && mapq_mode != "cons" && mapq_mode != "cert")
    throw std::runtime_error("--iv-mapq must be point, cons or cert");
  if (fitted && mapq_mode != "cert")
    throw std::runtime_error("--mapq cal and --mapq pair were fitted with --iv-mapq cert: drop --iv-mapq " + mapq_mode);
  c.out.iv_mapq = mapq_mode == "cons" ? IvMapq::kCons : mapq_mode == "cert" ? IvMapq::kCert : IvMapq::kPoint;
  const std::string pair_mode = a.get("--iv-pair", "uncert");
  if (pair_mode != "uncert" && pair_mode != "all") throw std::runtime_error("--iv-pair must be uncert or all");
  c.out.iv_pair_all = pair_mode == "all";
  // --iv-rescue local: when the pair window searches find no pair, a mate
  // without a certificate is aligned locally (clips, gaps of any length) in
  // the window of a confident partner (certa/interval.h, place_pair).
  const std::string rescue_mode = a.get("--iv-rescue", "e2e");
  if (rescue_mode != "e2e" && rescue_mode != "local") throw std::runtime_error("--iv-rescue must be e2e or local");
  c.out.iv_rescue_local = rescue_mode == "local";
  // --iv-pair-votes N: when the pair found does not score the sum of the
  // mates' best single-end scores, the N loci where both mates have the most
  // exact q-mers (those with at most --iv-pair-vote-occ hits) are aligned and
  // paired too, as BWA-MEM pairs every hit of both mates (certa/interval.h,
  // pair_votes). 0 turns it off.
  c.out.pair_votes.top = a.geti("--iv-pair-votes", 8);
  c.out.pair_votes.occ = c.out.pair_votes.top > 0 ? a.geti("--iv-pair-vote-occ", 4096) : 0;
  c.out.pair_votes.budget = a.geti("--iv-pair-vote-budget", 8192);
  c.out.pair_votes.pad = rp.vote_pad;
  if (c.out.pair_votes.top < 0 || c.out.pair_votes.top > kPairVoteTop || c.out.pair_votes.occ < 0 ||
      c.out.pair_votes.occ > 4096 || c.out.pair_votes.budget < 1 || c.out.pair_votes.budget > (1 << 20))
    throw std::runtime_error(
        "--iv-pair-votes must be in [0, 16], --iv-pair-vote-occ in [0, 4096], --iv-pair-vote-budget in [1, 2^20]");
  // --mapq-scale: what --mapq pair writes as MAPQ. bwa (the default): the
  // model's value on BWA-MEM's scale, which variant callers expect, with the
  // model's own value in XP; phred: the model's value, the Phred of its
  // misplacement probability (certa/pair_model.h, kBwaScale).
  const std::string scale = a.get("--mapq-scale", "bwa");
  if (scale != "bwa" && scale != "phred") throw std::runtime_error("--mapq-scale must be bwa or phred");
  if (a.has("--mapq-scale") && !c.out.mapq_pair) throw std::runtime_error("--mapq-scale needs --mapq pair");
  c.out.mapq_bwa = c.out.mapq_pair && scale == "bwa";
  c.out.witness = a.has("--witness");
  if (c.out.witness && !c.intervals) throw std::runtime_error("--witness needs --intervals");
  c.out.feature_tags = a.has("--feature-tags");
  if ((c.out.mapq_cal || c.out.mapq_pair || c.out.feature_tags || c.out.iv_pair_all || c.out.iv_rescue_local) &&
      !c.intervals)
    throw std::runtime_error(
        "--mapq cal, --mapq pair, --feature-tags, --iv-pair all and --iv-rescue local need --intervals");
  if (c.out.mapq_pair && !c.paired()) throw std::runtime_error("--mapq pair needs paired input");
  // --near-copies cap, the default in paired interval mode (off turns it
  // off): a record's MAPQ is at most BWA-MEM's with the best alignment of
  // its read near it on other diagonals, which CERTA's other second bests
  // leave out, as the second best (certa/interval.h, near_copy;
  // bench/results/truth_2026-12_near and truth_2026-12_near_fast).
  const bool paired_iv = c.intervals && c.paired();
  const std::string near = a.get("--near-copies", paired_iv ? "cap" : "off");
  if (near != "off" && near != "cap") throw std::runtime_error("--near-copies must be off or cap");
  c.out.near_copies = near == "cap";
  if (c.out.near_copies && !paired_iv) throw std::runtime_error("--near-copies cap needs --intervals and paired input");
  // --far-copies cap (off by default): a mate of a proper pair has MAPQ at
  // most BWA-MEM's with the best other pair found in which it lies elsewhere
  // as the second best (Placement::far; bench/results/truth_2027-01_far).
  const std::string far = a.get("--far-copies", "off");
  if (far != "off" && far != "cap") throw std::runtime_error("--far-copies must be off or cap");
  c.out.far_copies = far == "cap";
  if (c.out.far_copies && !paired_iv) throw std::runtime_error("--far-copies cap needs --intervals and paired input");
  c.pp.moved_exact = c.out.far_copies;
  // --t2t: every read is also mapped, the same way, on an index of
  // T2T-CHM13, whose placement --t2t-chain lifts to the reference; the pair
  // model then reads it (mapq_model_t2t.h). The records are the reference's.
  c.t2t_path = a.get("--t2t", "");
  c.t2t_chain_path = a.get("--t2t-chain", "");
  if (c.t2t() != !c.t2t_chain_path.empty()) throw std::runtime_error("--t2t and --t2t-chain go together");
  if (c.t2t() && (!c.intervals || !c.paired()))
    throw std::runtime_error("--t2t needs --intervals and paired input");
  if (c.t2t() && !c.out.mapq_pair && !c.out.feature_tags)
    throw std::runtime_error("--t2t is read by --mapq pair (or written by --feature-tags): give one");
  c.out.t2t_commit = a.has("--t2t-commit");
  c.out.t2t_commit_mapq = a.geti("--t2t-commit-mapq", c.out.t2t_commit_mapq);
  if (c.out.t2t_commit && !c.t2t()) throw std::runtime_error("--t2t-commit needs --t2t");
  if (c.out.t2t_commit_mapq < 0 || c.out.t2t_commit_mapq > 60)
    throw std::runtime_error("--t2t-commit-mapq in [0, 60]");
  // --long-gaps 1: a record with a long soft clip shows its realignment
  // through an indel of 12+ bases, with the certified alignment in OP and OC
  // (certa/long_gaps.h; 0: off).
  const int long_gaps = a.geti("--long-gaps", 1);
  if (long_gaps != 0 && long_gaps != 1) throw std::runtime_error("--long-gaps 0|1");
  c.out.long_gaps = long_gaps == 1;

  // --index2: a second index of the same reference (e.g. q = 15: more, shorter
  // parts) on which the reads still uncertified after every pass get every
  // pass again (CPU); a certificate found there is a certificate.
  c.index2_path = a.get("--index2", "");
  c.serial_stages = a.has("--serial-stages");
  if (c.index2() && c.out.witness)
    throw std::runtime_error("--witness with --index2: the witnesses would refer to two indexes");
  if (c.index2() && c.serial_stages)
    throw std::runtime_error("--index2 needs the fused stages (no --serial-stages)");
  if (c.t2t() && c.serial_stages) throw std::runtime_error("--t2t needs the fused stages (no --serial-stages)");
  if (c.t2t() && c.index2()) throw std::runtime_error("--t2t does not combine with --index2");

  // Pass V (CPU; --full-cert unless --witness): parts chosen per read on the
  // main index, the rarest disjoint q-mers (1), then also q-mers searched with
  // up to one edit (2), for the reads passes 1-3 leave uncertified; a
  // certificate found there is taken (core.h, certify_vparts).
  Params& pv = c.pv;
  pv = p2;
  pv.vparts = a.geti("--adaptive-parts", c.full_cert && !c.out.witness ? 2 : 0);
  if (pv.vparts < 0 || pv.vparts > 2) throw std::runtime_error("--adaptive-parts must be 0, 1 or 2");
  if (pv.vparts > 0 && c.out.witness)
    throw std::runtime_error("--witness with --adaptive-parts: no witness describes adaptive parts");
  pv.budget = a.geti("--vbudget", HOST_BUDGET_MAX);
  if (pv.budget < 1 || pv.budget > HOST_BUDGET_MAX) throw std::runtime_error("--vbudget must be in [1, 4096]");
  pv.k = VMAX;
  pv.min_support = 1;
  pv.s2_limit = 0;
  pv.local = pv.local_only = 0;

  // Outputs.
  if (c.intervals && (a.has("-u") || a.has("-U") || a.has("-S")))
    throw std::runtime_error("--intervals writes every read to SAM: no -u/-U/-S");
  c.sam_path = a.get("-o", "");
  c.fq_path = a.get("-u", "");
  c.fq2_path = a.get("-U", "");
  c.stats_path = a.get("--stats", "");
  // --fallback-mates single: the uncertified mate of a half-certified pair goes
  // single-end to -S (default "pair": both mates to -u/-U, renamed name~k).
  const std::string fb_mode = a.get("--fallback-mates", "pair");
  if (fb_mode != "pair" && fb_mode != "single") throw std::runtime_error("--fallback-mates must be pair or single");
  if (fb_mode == "single") {
    if (!a.has("-S")) throw std::runtime_error("--fallback-mates single needs -S single_mates.fq");
    c.single_path = a.get("-S", "");
    c.out.single_mates = true;
  }
  if (c.paired() && a.has("-u") && !a.has("-U")) throw std::runtime_error("paired input: -u needs -U for the mates");

  c.gpu = a.has("--gpu");
  c.device = a.geti("--device", 0);
  c.threads = a.geti("-t", default_threads());
  // Threads that parse and encode the next batch while the current one maps.
  c.io_threads = a.geti("--io-threads", std::max(1, std::min(16, c.threads / 4)));
  c.batch_size = static_cast<size_t>(a.geti("--batch", c.gpu ? 1000000 : 200000));

  // --bio: one CPU pass per read that certifies its maximum-likelihood
  // placement (certa/bio.h, THEORY.md section 12) under the model below;
  // pairs are placed jointly. The other passes are not run.
  c.bio = a.has("--bio");
  if (c.bio) {
    if (c.gpu) throw std::runtime_error("--bio runs on the CPU: drop --gpu");
    if (c.intervals) throw std::runtime_error("--bio does not combine with --intervals (its bounds are BWA-MEM scores)");
    if (c.index2()) throw std::runtime_error("--bio does not combine with --index2");
    if (c.serial_stages) throw std::runtime_error("--bio does not combine with --serial-stages");
  }
  c.bio_table = a.geti("--bio-run-table", 1) != 0;
  BioParams& bp = c.bp;
  bp.snv = a.getd("--bio-snv", bp.snv);
  bp.titv = a.getd("--bio-titv", bp.titv);
  bp.indel = a.getd("--bio-indel", bp.indel);
  bp.seq_indel = a.getd("--bio-seq-indel", bp.seq_indel);
  bp.gap_ext = a.getd("--bio-gap-ext", bp.gap_ext);
  bp.str_min = a.geti("--bio-str-min", bp.str_min);
  bp.str_slope = a.geti("--bio-str-slope", bp.str_slope);
  bp.str_cap = a.geti("--bio-str-cap", bp.str_cap);
  bp.gap_cap = a.geti("--bio-gap-cap", bp.gap_cap);
  bp.delta = a.geti("--bio-delta", bp.delta);
  bp.max_band = a.geti("--bio-max-band", bp.max_band);
  bp.improper = a.geti("--bio-improper", bp.improper);
  bp.rescue_loci = a.geti("--bio-rescue-loci", bp.rescue_loci);
  // --bio-calibrated: the A5-calibrated phantom posterior (fit on HG002:
  // delta=0.006, pi=0.003 in copy-deficit loci, pi_unique=0), the production
  // preset for ~61% fewer confident misplacements. Supply the copy-deficit track
  // with --bio-phantom-bed; explicit --bio-phantom* flags override these defaults.
  if (a.has("--bio-calibrated")) {
    bp.phantom_delta = 0.006;
    bp.phantom_pi = 0.003;
    bp.phantom_pi_unique = 0.0;
  }
  bp.phantom_delta = a.getd("--bio-phantom", bp.phantom_delta);
  bp.phantom_pi = a.getd("--bio-phantom-pi", bp.phantom_pi);
  bp.phantom_err = a.getd("--bio-phantom-err", bp.phantom_err);
  bp.phantom_pi_unique = a.getd("--bio-phantom-pi-unique", bp.phantom_pi_unique);
  c.phantom_bed = a.get("--bio-phantom-bed", "");
  const std::string ins = a.get("--bio-insert", "");
  if (!ins.empty()) {
    const size_t comma = ins.find(',');
    if (comma == std::string::npos) throw std::runtime_error("--bio-insert takes MEAN,SD");
    bp.insert_mean = std::atof(ins.substr(0, comma).c_str());
    bp.insert_sd = std::atof(ins.substr(comma + 1).c_str());
  }
  if (!(bp.snv > 0 && bp.snv < 0.5) || !(bp.titv > 0) || !(bp.indel > 0 && bp.indel < 0.5) ||
      !(bp.seq_indel >= 0 && bp.seq_indel < 0.5) || !(bp.gap_ext > 0 && bp.gap_ext < 1))
    throw std::runtime_error("--bio-snv/--bio-indel must be in (0, 0.5), --bio-seq-indel in [0, 0.5), "
                             "--bio-gap-ext in (0, 1), --bio-titv > 0");
  if (bp.str_min < 1 || bp.str_slope < 0 || bp.str_cap < 0 || bp.gap_cap < 0 || bp.gap_cap > 200 || bp.delta < 0 ||
      bp.max_band < 1 || bp.improper < 0 || bp.rescue_loci < 0 || !(bp.insert_sd > 0) || !(bp.insert_mean > 0))
    throw std::runtime_error("bad --bio-* parameters");
  if (!(bp.phantom_delta >= 0 && bp.phantom_delta < 1) || !(bp.phantom_pi >= 0) ||
      !(bp.phantom_err >= 0 && bp.phantom_err < 0.5) || !(bp.phantom_pi_unique >= 0))
    throw std::runtime_error("--bio-phantom in [0,1), --bio-phantom-pi/-pi-unique >= 0, --bio-phantom-err in [0,0.5)");
  if (!c.phantom_bed.empty() && bp.phantom_delta <= 0)
    throw std::runtime_error("--bio-phantom-bed needs --bio-phantom > 0");
  Params& pb = c.pb;
  pb = c.p2;
  pb.k = KMAX;
  pb.budget = a.geti("--bio-budget", HOST_BUDGET_MAX);
  if (pb.budget < 1 || pb.budget > HOST_BUDGET_MAX) throw std::runtime_error("--bio-budget must be in [1, 4096]");
  pb.min_support = 1;
  pb.s2_limit = 0;
  pb.mapq_limit = 0;
  pb.local = pb.local_only = 0;
  pb.vparts = 0;
  return c;
}

void MapConfig::fit_index(int s) {
  if (bio) return;  // pass V is not run
  if (pass_v() && s != 1) {
    std::fprintf(stderr, "[map] pass V needs an index of every position (s = 1); off\n");
    pv.vparts = 0;
  }
}

std::string MapConfig::command_line() const {
  if (bio) {
    char b[512];
    std::snprintf(b, sizeof b,
                  "certa map --bio --bio-budget %d --bio-snv %g --bio-titv %g --bio-indel %g --bio-seq-indel %g "
                  "--bio-gap-ext %g --bio-str-min %d --bio-str-slope %d --bio-str-cap %d --bio-gap-cap %d "
                  "--bio-delta %d --bio-max-band %d --bio-insert %g,%g --bio-improper %d --bio-rescue-loci %d --max-dist %d",
                  pb.budget, bp.snv, bp.titv, bp.indel, bp.seq_indel, bp.gap_ext, bp.str_min, bp.str_slope,
                  bp.str_cap, bp.gap_cap, bp.delta, bp.max_band, bp.insert_mean, bp.insert_sd, bp.improper,
                  bp.rescue_loci, pp.max_dist);
    std::string s = b;
    if (bp.phantom_delta > 0) {
      char ph[128];
      std::snprintf(ph, sizeof ph, " --bio-phantom %g --bio-phantom-pi %g --bio-phantom-err %g",
                    bp.phantom_delta, bp.phantom_pi, bp.phantom_err);
      s += ph;
    }
    if (!phantom_bed.empty()) {
      s += " --bio-phantom-bed " + phantom_bed;
      char pu[64];
      std::snprintf(pu, sizeof pu, " --bio-phantom-pi-unique %g", bp.phantom_pi_unique);
      s += pu;
    }
    if (!out.long_gaps) s += " --long-gaps 0";
    return s;
  }
  // The certification passes beyond the defaults, when on (the default
  // command line is unchanged).
  std::string extra;
  if (p2.mapq_local) extra += " --mapq-local";
  if (pass3()) extra += " --budget3 " + std::to_string(p3.budget) + " --support3 " + std::to_string(p3.min_support);
  if (pass_l()) extra += " --local " + std::to_string(pl.local);
  if (pass_v()) extra += " --adaptive-parts " + std::to_string(pv.vparts) + " --vbudget " + std::to_string(pv.budget);
  if (index2()) extra += " --index2 " + index2_path;
  if (t2t()) extra += " --t2t " + t2t_path + " --t2t-chain " + t2t_chain_path;
  if (out.t2t_commit) extra += " --t2t-commit --t2t-commit-mapq " + std::to_string(out.t2t_commit_mapq);
  // Listed whenever it is on, its default too, so a header says whether
  // MAPQ was capped (VN does not tell builds apart).
  if (out.near_copies) extra += " --near-copies cap";
  if (out.far_copies) extra += " --far-copies cap";
  if (!out.long_gaps) extra += " --long-gaps 0";
  if (pp.prove_margin != pp.mapq_margin) extra += " --pair-prove " + std::to_string(pp.prove_margin);
  if (pp.giveup_margin != pp.mapq_margin) extra += " --pair-giveup " + std::to_string(pp.giveup_margin);
  if (pp.max_anchors != 16) extra += " --pair-anchors " + std::to_string(pp.max_anchors);
  return "certa map -k " + std::to_string(p2.k) + " --k1 " + std::to_string(p1.k) + " --budget " +
         std::to_string(p1.budget) + " --budget2 " + std::to_string(p2.budget) + " --s2 " +
         std::to_string(p2.s2_limit) + (gpu ? " --gpu" : "") + extra;
}

}  // namespace certa
