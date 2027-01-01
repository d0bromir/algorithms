// CERTA interval output (host only). EXACT_ALIGNMENT_PROPOSAL.md Aim 3.
//
// With `certa map --intervals` no read goes to a heuristic mapper. Every
// read leaves with:
//  - an alignment, or none (unmapped);
//  - [XL, XU] containing OPT, the best local score (the objective of
//    Theorem L) over the whole reference, both strands;
//  - XQ, a certified lower bound of BWA-MEM's MAPQ formula. The formula
//    rises with the score and falls with SUB, the best score at a locus that
//    does not overlap the reported one; evaluated at a proven SUB_hi >= SUB,
//    it bounds the formula at the true SUB from below.
//
// Bounds by tier:
//  - S0/S1 certify end-to-end edit distance, not the local score. Every
//    other locus has distance >= d* (the exact second best, or R + 1), so by
//    Lemma E OPT <= max(score, edit_bound(L, d*)); SUB_hi from process_read;
//  - SR: two exact full-length copies, OPT = SUB = L;
//  - SL: OPT = score (Theorem L); SUB_hi from certify_local;
//  - PR mates: the pair certificate; a mate's single-end bounds come from its
//    single-end result if that was certified, else XU = L;
//  - every other read: tier R, [lo, hi] and SUB in [sub_lo, sub_hi].
//
// Pairs with an uncertified mate are placed the way BWA-MEM places pairs,
// from what the tiers found: each mate's single-end alignment (and its proven
// copy, Theorem R), and the best alignment of one mate in the proper-pair
// window of the other's (the window search of Theorem P, exhaustive in the
// window above about L - 54; with --iv-rescue local, below that too when no
// pair was found: a full local alignment of the window, as BWA-MEM's mate
// rescue, for a mate without a certificate next to a confident partner). The best
// pair is taken if it beats the sum of the mates' best single-end scores
// minus BWA-MEM's unpaired penalty; MAPQ as in mem_sam_pe,
// except that the pair is trusted no more than its more confident mate (on
// simulated pairs this cut the misplaced records with MAPQ >= 20 from 6,203
// to 539 of 1.91 M). This placement is a choice among proven alignments, not
// a certificate: the record says so (XT:Z:MR, XQ 0, and [XL, XU] stays the
// single-end interval).
//
// XQ bounds the formula, not the error rate: it makes the formula's inputs
// exact. In duplications a one-mismatch margin gives MAPQ 30 by the formula,
// while one read error or SNV flips the optimum far more often than 1/1000.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>

#include "certa/core.h"
#include "certa/mapq_table.h"
#include "certa/pair.h"
#include "certa/repeat.h"

namespace certa {

constexpr int kPenUnpaired = 17;  // BWA-MEM -U
constexpr int kMinScore = 30;     // BWA-MEM -T: alignments below are not reported

// mem_approx_mapq_se (mapQ_coef_len = 50) on a read of length L, before
// clamping and the sub_n correction.
inline int mapq_se_raw(int score, int sub, int L) {
  const double l = L, identity = 1.0 - (l * kMatch - score) / (kMatch + kMismatch) / l;
  double t = l < 50 ? 1.0 : std::log(50.0) / std::log(l);
  t *= identity * identity;
  return static_cast<int>(6.02 * (score - sub) / kMatch * t * t + 0.499);
}

// The same with BWA-MEM's floor of 19 for sub (min_seed_len x match), 0 when
// sub >= score, clamped to [0, 60]. Non-increasing in sub.
inline int mapq_se(int score, int sub, int L) {
  if (sub < 19) sub = 19;
  if (score <= 0 || sub >= score) return 0;
  const int q = mapq_se_raw(score, sub, L);
  return q < 0 ? 0 : (q > 60 ? 60 : q);
}

// BWA-MEM's raw_mapq of a pair score margin, clamped to [0, 60].
inline int mapq_margin(int d) {
  const int q = static_cast<int>(6.02 * d / kMatch + 0.499);
  return q < 0 ? 0 : (q > 60 ? 60 : q);
}

// A pair margin of kFarMargin gives MAPQ 60 (mapq_margin): an other pair
// that far below caps nothing (--far-copies cap; PairParams::mapq_margin).
constexpr int kFarMargin = 10;

inline int64_t ref_span_of(const Result& r) {
  int64_t span = 0;
  for (int i = 0; i < r.n_cigar; ++i)
    if ((r.cigar[i] & 0xF) == kOpM || (r.cigar[i] & 0xF) == kOpD) span += r.cigar[i] >> 4;
  return span;
}

// Same locus: same strand and overlapping reference intervals.
inline bool same_locus(const Result& a, const Result& b) {
  return a.strand == b.strand && a.ref_pos < b.ref_pos + ref_span_of(b) && b.ref_pos < a.ref_pos + ref_span_of(a);
}

// A result holding only an alignment (affine_align fills ref_pos, CIGAR, nm
// and score; everything else is reset).
inline Result alignment_only(const Result& a, int strand, uint8_t tier) {
  Result o{};
  o.ref_pos = a.ref_pos;
  o.n_cigar = a.n_cigar;
  for (int i = 0; i < a.n_cigar; ++i) o.cigar[i] = a.cigar[i];
  o.nm = a.nm;
  o.score = a.score;
  o.strand = (uint8_t)strand;
  o.tier = tier;
  o.radius = -1;
  o.d1 = -1;
  o.d2 = -1;
  o.d2x = -1;
  o.sub_score = kNoSub;
  o.sub_hi = kNoSub;
  o.sub_found = kNoSub;
  o.sub_moved = kNoSub;
  return o;
}

// The witness of a record's bounds (Theorem V, checked by certa check): the
// disjoint read intervals ("probes") whose exact occurrences the bound was
// proven from, per strand (strand 1 in reverse-complement coordinates), and
// the support t: alignments with fewer than t exact probes are bounded by
// Lemma L alone. t = 0: no witness (the record claims nothing that needs one).
struct Witness {
  int t = 0;
  int n[2] = {0, 0};
  int16_t off[2][PMAX], end[2][PMAX];
};

// The parts a certified result enumerated (tiers S0, S1, SL; for PR, the
// parts of the pair certificate, see pair.h).
inline Witness witness_of(const Result& r, int L) {
  Witness w;
  if (r.tier != kTierS0 && r.tier != kTierS1 && r.tier != kTierSL && r.tier != kTierPR) return w;
  w.t = r.support;
  for (int st = 0; st < 2; ++st)
    for (int j = 0; j < r.parts; ++j)
      if ((r.probes[st] >> j) & 1) {
        int off, len;
        part_geometry(L, r.parts, j, &off, &len);
        w.off[st][w.n[st]] = (int16_t)off;
        w.end[st][w.n[st]] = (int16_t)(off + len);
        ++w.n[st];
      }
  return w;
}

// Tier R's parts (t = 1).
inline Witness witness_of(const RepeatOut& iv) {
  Witness w;
  w.t = 1;
  for (int st = 0; st < 2; ++st) {
    w.n[st] = iv.np[st];
    for (int j = 0; j < iv.np[st]; ++j) {
      w.off[st][j] = iv.poff[st][j];
      w.end[st][j] = iv.pend[st][j];
    }
  }
  return w;
}

// One SAM record of interval output.
struct Placement {
  Result r{};                // the alignment, when mapped
  bool mapped = false;
  int mapq = 0, xq = 0;      // MAPQ and its certified lower bound
  int xl = kNoSub, xu = 0;   // OPT in [xl, xu]; xl = kNoSub: no alignment found
  int sub_lo = kNoSub, sub_hi = 0;
  Witness w;                 // proves xu and sub_hi
  bool xl_sep = false;       // xl is attained by xl_r, not by r (PR: xl_r is the single-end alignment)
  Result xl_r{};
  // PR mates: the pair term of XQ (q_pe, from the certified margin R1 - S2;
  // -1 for other records), and whether sub_hi is the single-end SUB bound
  // that the single-end term of XQ rests on (relative to xl_r if xl_sep,
  // else to r).
  int q_pe = -1;
  bool pr_xh = false;
  Witness pw;  // PR mates: the pair certificate's parts, which prove S2
  // A pair placed by place_pair: its score minus the best other pair found
  // or the unpaired alternative, whichever is higher (> 0, at most 255; -1
  // for other records). An input of the pair model (XM with --feature-tags).
  int pair_gap = -1;
  // --mapq pair: the model's MAPQ, a Phred (XP when MAPQ is written on
  // BWA-MEM's scale, --mapq-scale bwa); -1 without the model.
  int phred = -1;
  // --near-copies cap: the score of the best alignment of the read near this
  // one on other diagonals (near_copy; XK), kNoSub if none was found or none
  // was looked for, and whether the cap lowered MAPQ.
  int near = kNoSub;
  bool near_capped = false;
  // --far-copies cap: the best other proper pair found in which this mate
  // lies elsewhere (a pair score; XJ), kNoSub if none was found above the
  // pair's score minus kFarMargin, and whether the cap lowered MAPQ. PR
  // mates: Result::sub_moved; a pair placed by place_pair: its candidates.
  int far = kNoSub;
  bool far_capped = false;
};

// What interval mode writes as MAPQ (--iv-mapq).
enum class IvMapq : uint8_t {
  kPoint,  // point: the point estimate, BWA-MEM's formula with the best other locus found
  kCons,   // cons: XQ, its certified lower bound, for every record
  kCert,   // cert: XQ for tiers R, IV and MR (reads the default certificate left), the point estimate otherwise
};

// The MAPQ of a record under --iv-mapq m. On real reads the point estimate
// of tiers IV and MR is far overconfident (bench/VALIDATION_RESULTS.md,
// "MAPQ of the uncertified mates"); XQ for every record drops reads that
// carry variants (FINDINGS.md, Aim 3).
inline int iv_mapq(const Placement& p, IvMapq m) {
  const bool uncertified = p.r.tier == kTierR || p.r.tier == kTierIV || p.r.tier == kTierMR;
  return m == IvMapq::kCons || (m == IvMapq::kCert && uncertified) ? p.xq : p.mapq;
}

// XQ never exceeds the MAPQ written: certa check accepts a record only if
// XQ <= MAPQ (THEORY.md, Theorem V). XQ is computed as the smaller of the
// point MAPQ and the certified bound, and --iv-mapq writes one of the two,
// but --mapq cal and --mapq pair replace MAPQ afterwards and can write less.
// XQ then drops to the MAPQ written: a weaker bound of BWA-MEM's formula
// that still holds.
inline void cap_xq(Placement& p) { p.xq = std::min(p.xq, p.mapq); }

// --mapq cal (paired interval mode): MAPQ as the Phred of the share of such
// records placed away from their origin on HG002, fitted at the locus
// (certa/mapq_table.h, bench/truth_mapq_fit.py). The formula saturates where
// no second locus is close, while on real reads the error rate falls with the
// gap to the second-best locus over its whole range: a nearby paralog in the
// reference marks reads whose own copy may be missing from it. A record with
// MAPQ m >= 40 in tier S0, S1 or PR is looked up by its edits, that gap
// (within --mapq-limit) and the clusters verified; any other by tier and m.
// The placement is unchanged; set_cal_mapq lowers XQ (a bound of BWA-MEM's
// formula) to the MAPQ written where that is less.
inline int cal_mapq(const Result& r, int m) {
  const int ti = r.tier == kTierS0 ? 0 : r.tier == kTierS1 ? 1 : r.tier == kTierPR ? 2 : -1;
  if (m >= 40 && ti >= 0) {
    const int second = r.d2 >= 0 ? r.d2 : r.d2x;
    const int d1 = r.d1 < 0 ? 0 : (r.d1 > 5 ? 5 : r.d1);
    const int gap = second >= 0 ? std::min(std::max(second - r.d1, 0), 10) : 11;
    const int x = r.n_clusters < 2 ? 0 : r.n_clusters < 5 ? 1 : r.n_clusters < 17 ? 2 : 3;
    return kCalConf[ti][d1][gap][x];
  }
  if (r.tier > kTierMR) return m;
  return kCalLow[r.tier][m < 39 ? m : 39];
}

// --mapq cal on a placement: its MAPQ from the table, and XQ no higher.
inline void set_cal_mapq(Placement& p) {
  p.mapq = cal_mapq(p.r, p.mapq);
  cap_xq(p);
}

// Single-end bounds of a certified result (tiers S0, S1, SR, SL).
inline void certified_bounds(const Result& r, int L, int* xl, int* xu, int* sub_hi) {
  *xl = r.score;
  if (r.tier == kTierSL) {
    *xu = r.score;
    *sub_hi = r.sub_hi;
  } else if (r.tier == kTierSR) {
    *xu = *sub_hi = L * kMatch;
  } else {
    const int dstar = r.n_best > 1 ? r.d1 : (r.d2 >= 0 ? r.d2 : r.radius + 1);
    *xu = std::max<int>(r.score, edit_bound(L, dstar));
    *sub_hi = r.sub_hi;
  }
}

// Single-end placement: a certified result (cert_mapq is its MAPQ), else
// tier R's alignment (unmapped below kMinScore, as in BWA-MEM).
inline Placement place_single(const Result& r, int cert_mapq, const RepeatOut* iv, int L) {
  Placement o;
  if (r.certified == 1 && r.tier != kTierPR) {
    o.r = r;
    o.mapped = true;
    o.mapq = cert_mapq;
    certified_bounds(r, L, &o.xl, &o.xu, &o.sub_hi);
    o.sub_lo = r.sub_score;
    o.xq = std::min(o.mapq, mapq_se(r.score, o.sub_hi, L));
    o.w = witness_of(r, L);
    return o;
  }
  o.xu = L * kMatch;
  if (!iv || !iv->claim) return o;
  o.xl = iv->lo;
  o.xu = iv->hi;
  o.sub_lo = iv->sub_lo;
  o.sub_hi = iv->sub_hi;
  o.w = witness_of(*iv);
  if (iv->has_aln && iv->lo < kMinScore) {  // too low to report: XL's alignment goes in the witness
    o.xl_sep = true;
    o.xl_r = alignment_only(iv->aln, iv->aln.strand, kTierIV);
  }
  if (!iv->has_aln || iv->lo < kMinScore) {
    if (!iv->has_aln) o.xl = kNoSub;  // no alignment to show for it
    return o;
  }
  o.r = alignment_only(iv->aln, iv->aln.strand, iv->exact ? kTierR : kTierIV);
  o.r.certified = iv->exact ? 1 : 0;
  o.r.n_best = (uint16_t)(iv->copies >= 2 && iv->exact ? 2 : 1);
  o.r.sub_score = (int16_t)std::max<int>(iv->sub_lo, kNoSub);
  o.mapped = true;
  o.mapq = iv->copies >= 2 ? 0 : mapq_se(iv->lo, iv->sub_lo, L);
  o.xq = std::min(o.mapq, mapq_se(iv->lo, iv->sub_hi, L));
  return o;
}

inline bool same_alignment(const Result& a, const Result& b) {
  if (a.ref_pos != b.ref_pos || a.strand != b.strand || a.n_cigar != b.n_cigar) return false;
  for (int i = 0; i < a.n_cigar; ++i)
    if (a.cigar[i] != b.cigar[i]) return false;
  return true;
}

// The MAPQ of a PR mate r (mate: the other mate's alignment; q_se: r's
// single-end MAPQ, 0 without a certified single-end result). BWA-MEM's
// pairing rule, max(q_se, min(q_pe, q_se + 40)), with q_pe from the pair's
// margin over the best other pair found (sub_found) or the best unpaired
// alternative `un` (the mates' best single-end scores minus kPenUnpaired),
// whichever is higher, as BWA-MEM takes it. With `bound`, q_pe is from S2,
// the certified bound on every other pair (0 for a tie): the MAPQ that
// --mapq cal and --mapq pair were fitted on, and XQ's pair term.
inline int pr_mapq(const Result& r, const Result& mate, int q_se, int un, bool bound) {
  const int pair = r.score + mate.score;
  int q_pe;
  if (bound) {
    q_pe = r.n_best == 1 ? mapq_margin(pair - r.sub_score) : 0;
  } else {
    const int subo = std::max<int>(r.sub_found, un);
    q_pe = subo >= pair ? 0 : mapq_margin(pair - subo);
  }
  return q_pe > q_se ? std::min(q_pe, q_se + 40) : q_se;
}

// pr_mapq's unpaired alternative for a PR pair (r, mate; se, se_mate: their
// single-end results): each mate's best single-end score known (its pair
// alignment's, or its certified single-end optimum), minus kPenUnpaired.
inline int pr_unpaired(const Result& r, const Result& mate, const Result& se, const Result& se_mate) {
  const int b0 = se.certified == 1 ? std::max<int>(r.score, se.score) : r.score;
  const int b1 = se_mate.certified == 1 ? std::max<int>(mate.score, se_mate.score) : mate.score;
  return b0 + b1 - kPenUnpaired;
}

// A PR mate r (mate: the other mate's alignment; se: its single-end result,
// whose MAPQ is se_mapq). The single-end bounds come from se when it is
// certified, else XU = L. XQ follows BWA-MEM's pairing rule,
// max(q_se, min(q_pe, q_se + 40)):
//  - q_pe from the certified pair margin R1 - S2 (0 for a tie);
//  - q_se from se and its proven SUB bound, which is about loci not
//    overlapping se. So se is shown (xl_r) whenever it is not r itself.
inline Placement pr_placement(const Result& r, const Result& mate, const Result& se, int L, int mapq,
                              int se_mapq) {
  Placement o;
  o.r = r;
  o.mapped = true;
  o.mapq = mapq;
  int q_se = 0;
  o.xl = r.score;
  o.xu = L * kMatch;
  if (se.certified == 1) {
    int sh;
    certified_bounds(se, L, &o.xl, &o.xu, &sh);
    if (!same_alignment(se, r)) {
      o.xl_sep = true;
      o.xl_r = se;
    }
    o.xl = std::max<int>(o.xl, r.score);
    o.sub_hi = sh;
    o.pr_xh = true;
    q_se = std::min(se_mapq, mapq_se(se.score, sh, L));
    o.w = witness_of(se, L);
  }
  o.q_pe = r.n_best == 1 ? mapq_margin(r.score + mate.score - r.sub_score) : 0;
  o.xq = std::min(mapq, std::max(q_se, std::min(o.q_pe, q_se + 40)));
  o.pw = witness_of(r, L);
  return o;
}

// A* moved to its proven copy (Theorem R): the same CIGAR there, or, for a
// copy of the reverse complement, the other strand with the CIGAR reversed.
// Same score.
inline Result copy_placement(const RepeatOut& iv) {
  Result c = alignment_only(iv.aln, iv.aln.strand, kTierIV);
  c.ref_pos = iv.copy_pos[1];
  if (iv.copy_strand[1] != iv.copy_strand[0]) {
    c.strand = (uint8_t)(1 - c.strand);
    std::reverse(c.cigar, c.cigar + c.n_cigar);
  }
  return c;
}

// The proper-pair window of alignment x for the other mate (codes forward,
// length L <= LMAX): the mate on the opposite strand (returned; rd receives
// the mate as it aligns there), the reverse one starting 0..max_dist after
// the forward one, so its first aligned base lies in [*smin, *smax].
inline int mate_window(const Result& x, int max_dist, const uint8_t* codes, int L, uint8_t* rd, int64_t* smin,
                       int64_t* smax) {
  const int st = 1 - x.strand;
  for (int i = 0; i < L; ++i) {
    const uint8_t c = codes[st ? L - 1 - i : i];
    rd[i] = st ? (c < 4 ? (uint8_t)(3 - c) : (uint8_t)4) : c;
  }
  if (x.strand == 0) {
    *smin = x.ref_pos;
    *smax = x.ref_pos + max_dist;
  } else {
    *smin = x.ref_pos - max_dist;
    *smax = x.ref_pos;
  }
  return st;
}

// The best alignment of a mate (codes forward, length L) that makes a proper
// pair with alignment x of the other mate. Exhaustive in that window above
// max(need, the window threshold), which goes to *thr when thr is given;
// false if nothing scores above it.
inline bool rescue_mate(const IndexView& ix, int max_dist, int wq, const Result& x, const uint8_t* codes, int L,
                        int need, PairScratch& sc, Result& out, int* thr = nullptr) {
  if (thr) *thr = L * kMatch;
  if (L > LMAX) return false;
  uint8_t rd[LMAX];
  int64_t smin, smax;
  const int st = mate_window(x, max_dist, codes, L, rd, &smin, &smax);
  Band b;
  int t;
  const int v = window_search(ix, rd, L, smin, smax, wq, need, sc, &b, &t);
  if (thr) *thr = t;
  if (v == kNoSub) return false;
  Result a;
  if (!affine_align(ix, rd, L, b.lo, b.B, *sc.ws, a, false, smin, smax) || a.score != v) return false;
  out = alignment_only(a, st, kTierMR);
  return true;
}

// --iv-rescue local: a mate's partner vouches for its window when its
// single-end placement has at least this MAPQ by --iv-mapq cert's rule (XQ
// for tiers R and IV, the point estimate for certified tiers), whatever
// MAPQ is written. On HG002 tests A and B, a partner with a point estimate
// >= 20 was misplaced, and took the rescued mate with it, for 29-44 % of
// the rescued mates with a truth; with this rule, for 7-20 %
// (bench/VALIDATION_RESULTS.md, "A local mate rescue").
constexpr int kRescueLocalMapq = 40;

// Mate rescue by local alignment (--iv-rescue local; BWA-MEM's mem_matesw):
// the best alignment of the mate in the proper-pair window of x, within x's
// contig (contig_of), with clips and gaps of any length (window_local,
// exhaustive in the window). True if it scores above need.
template <class ContigOf>
inline bool rescue_mate_local(const IndexView& ix, int max_dist, const Result& x, const uint8_t* codes, int L,
                              int need, PairScratch& sc, ContigOf contig_of, Result& out) {
  if (L > LMAX) return false;
  const int c = contig_of(x.ref_pos);
  if (c < 0) return false;
  uint8_t rd[LMAX];
  int64_t smin, smax;
  const int st = mate_window(x, max_dist, codes, L, rd, &smin, &smax);
  // An alignment scoring above need has deletions totalling <= L - need - 7
  // (a gap of k costs 6 + k), so it ends before hi.
  int64_t hi = smax + L + std::max(0, L * kMatch - need - 7);
  // Within x's contig: [smin, hi) holds x.ref_pos, and contig_of is c on one
  // interval, so the window's ends in it are found by bisection.
  int64_t a = std::max<int64_t>(smin, 0), b = x.ref_pos;
  while (a < b) {
    const int64_t m = a + (b - a) / 2;
    if (contig_of(m) == c) b = m;
    else a = m + 1;
  }
  smin = a;
  a = x.ref_pos;
  b = std::min<int64_t>(hi, (int64_t)ix.ref_len) - 1;
  while (a < b) {
    const int64_t m = b - (b - a) / 2;
    if (contig_of(m) == c) a = m;
    else b = m - 1;
  }
  hi = a + 1;
  Result w;
  if (!window_local(ix, rd, L, smin, smax, hi, need, sc, w)) return false;
  out = alignment_only(w, st, kTierMR);
  return true;
}

// Joint seeds of a pair (place_pair; --iv-pair-votes). The window searches
// look for a mate beside the other mate's single-end placement (and its
// proven copy). When both mates lie in a repeat, the copy where the two
// align best together is often beside neither: each mate's placement is one
// copy among several that score as well or better. BWA-MEM pairs every hit
// of one mate with every hit of the other; here the two mates' exact q-mers
// find those loci.
struct PairVoteParams {
  int occ = 0;   // a q-mer with 1..occ hits votes for its diagonal (0: off)
  int top = 8;   // joint loci aligned, most votes first (at most kPairVoteTop)
  int pad = 16;  // band half-width around a group's diagonals
  // Diagonals per mate and strand: the rarest q-mers vote first, and a q-mer
  // whose hits would pass the budget ends the votes. The rare q-mers are the
  // ones that tell the copies of a repeat apart (they cover the sites where
  // the copies differ); a q-mer every copy holds votes for all of them alike.
  int budget = 8192;
};
constexpr int kPairVoteTop = 16;
// A pair this far below the best one changes neither the pair chosen nor its
// MAPQ (mapq_margin(10) is 60).
constexpr int kPairVoteMargin = 10;
// Joint loci examined per pair: bounds the work in tandem arrays.
constexpr int kPairVoteWork = 1 << 18;
// A certified unique mate with at least this point MAPQ anchors its pair
// (place_pair skips the joint seeds).
constexpr int kPairVoteAnchorMapq = 20;

// Every q-mer of a mate with 1..pv.occ hits votes for its diagonal, on each
// strand; runs of diagonals at most pv.pad apart (within one band) form
// groups, as tier R's seed votes do. A joint locus is a group of one mate on
// the forward strand and a group of the other on the reverse strand whose
// diagonals allow a proper pair (the reverse mate's within [-pad, max_dist +
// pad] of the forward mate's). The pv.top joint loci with the most votes of
// both mates are aligned, each mate in the band of its group; pairs scoring
// above `need`, both mates at least kMinScore, go to add(mate 0's alignment,
// mate 1's). Only candidates are produced: place_pair checks that a pair is
// proper and chooses among all it has.
template <class Add>
inline void pair_votes(const IndexView& ix, const PairVoteParams& pv, int max_dist, const uint8_t* const* codes,
                       const int* L, int need, PairScratch& sc, Add add) {
  const int q = ix.q;
  if (pv.occ <= 0 || pv.top <= 0 || ix.s != 1) return;
  for (int m = 0; m < 2; ++m)
    if (L[m] < q || L[m] > LMAX) return;
  const int vpad = std::max(0, std::min(pv.pad, (BMAX - 1) / 2));
  const int64_t span_max = BMAX - 2 * vpad - 1;  // a group's diagonals fit one band
  uint8_t rd[2][2][LMAX];                        // [mate][strand]
  for (int m = 0; m < 2; ++m) {
    for (int i = 0; i < L[m]; ++i) {
      rd[m][0][i] = codes[m][i];
      const uint8_t c = codes[m][L[m] - 1 - i];
      rd[m][1][i] = c < 4 ? (uint8_t)(3 - c) : (uint8_t)4;
    }
    const int nq = L[m] - q + 1;
    sc.vkey.resize(nq);
    sc.vok.resize(nq);
    sc.vlo.resize(nq);
    sc.vcnt.resize(nq);
    for (int st = 0; st < 2; ++st) {
      qmer_keys(rd[m][st], L[m], q, sc.vkey.data(), sc.vok.data());
      lookup_batch(ix, sc.vkey.data(), sc.vok.data(), nq, sc.vlo.data(), sc.vcnt.data());
      // The voting q-mers, rarest first (then by position), within the budget.
      std::vector<uint64_t>& ord = sc.vord;
      ord.clear();
      for (int i = 0; i < nq; ++i) {
        const uint32_t n = sc.vcnt[i];
        if (n == 0 || n > (uint32_t)pv.occ) continue;
        ord.push_back((uint64_t)n << 32 | (uint32_t)i);
      }
      std::sort(ord.begin(), ord.end());
      std::vector<int64_t>& d = sc.vdiag;
      d.clear();
      for (uint64_t k : ord) {
        const uint32_t n = (uint32_t)(k >> 32);
        const int i = (int)(uint32_t)k;
        if (d.size() + n > (size_t)pv.budget) break;
        for (uint64_t e = sc.vlo[i]; e < sc.vlo[i] + n; ++e) d.push_back((int64_t)ix.pos[e] - i);
      }
      std::sort(d.begin(), d.end());
      std::vector<PairScratch::VGroup>& g = sc.vgrp[m][st];
      g.clear();
      size_t a = 0;
      while (a < d.size()) {
        size_t e = a + 1;
        while (e < d.size() && d[e] - d[e - 1] <= vpad && d[e] - d[a] <= span_max) ++e;
        g.push_back({(int)(e - a), d[a], d[e - 1]});
        a = e;
      }
    }
  }
  // The joint loci with the most votes. Loci with the same votes are ordered
  // as tie_key does (pair.h): chromosomes before unplaced contigs, then by a
  // hash of the pair's bases and the locus, not by position. Among the copies
  // of a repeat that fit a pair equally well, each pair then takes its own,
  // instead of every pair the first copy of the reference. The order is fixed
  // by the reads alone (no thread timing). Groups are in diagonal order and
  // disjoint, so the reverse groups in reach of a forward group are a range
  // that only moves forward.
  typedef PairScratch::VJoint J;
  const uint64_t seed = bases_hash(codes[1], L[1], bases_hash(codes[0], L[0]));
  auto key_of = [&](int o, size_t f, size_t r) {
    uint64_t h = seed ^ ((uint64_t)o << 62) ^ ((uint64_t)f << 31) ^ (uint64_t)r;
    h ^= h >> 33;
    h *= 0xff51afd7ed558ccdull;
    h ^= h >> 33;
    const bool unplaced = ix.unplaced && sc.vgrp[o][0][f].dmin >= (int64_t)ix.unplaced;
    return (uint32_t)((h & 0x7fffffffu) | ((uint32_t)unplaced << 31));
  };
  auto before = [](const J& x, const J& y) {
    if (x.votes != y.votes) return x.votes > y.votes;
    if (x.key != y.key) return x.key < y.key;
    if (x.o != y.o) return x.o < y.o;
    if (x.f != y.f) return x.f < y.f;
    return x.r < y.r;
  };
  std::vector<J>& top = sc.vjoint;
  top.clear();
  const size_t ntop = (size_t)std::min(pv.top, kPairVoteTop);
  int work = kPairVoteWork;
  for (int o = 0; o < 2 && work > 0; ++o) {
    const std::vector<PairScratch::VGroup>& gf = sc.vgrp[o][0];      // mate o forward
    const std::vector<PairScratch::VGroup>& gr = sc.vgrp[1 - o][1];  // the other mate reverse
    if (gf.empty() || gr.empty()) continue;
    int rmax = 0;
    for (const PairScratch::VGroup& x : gr) rmax = std::max(rmax, x.votes);
    // Forward groups with the most votes first: once one cannot reach the
    // last of the top loci even with the best reverse group, none after it
    // can. `before` is a strict total order, so the top loci are those of a
    // scan of every group (unless kPairVoteWork ends the scan first).
    std::vector<uint64_t>& fo = sc.vord;
    fo.clear();
    for (size_t f = 0; f < gf.size(); ++f) fo.push_back((uint64_t)(0x7fffffff - gf[f].votes) << 32 | (uint32_t)f);
    std::sort(fo.begin(), fo.end());
    for (uint64_t k : fo) {
      if (work <= 0) break;
      const size_t f = (uint32_t)k;
      if (top.size() == ntop && gf[f].votes + rmax < top.back().votes) break;
      const int64_t lo = gf[f].dmin - vpad, hi = gf[f].dmax + max_dist + vpad;
      // Groups are disjoint and in diagonal order: dmax increases with dmin.
      size_t r = std::lower_bound(gr.begin(), gr.end(), lo, [](const PairScratch::VGroup& g, int64_t v) {
                   return g.dmax < v;
                 }) - gr.begin();
      for (; r < gr.size() && gr[r].dmin <= hi && work > 0; ++r, --work) {
        const J j{gf[f].votes + gr[r].votes, key_of(o, f, r), o, (int)f, (int)r};
        if (top.size() < ntop) top.push_back(j);
        else if (before(j, top.back())) top.back() = j;
        else continue;
        for (size_t x = top.size() - 1; x > 0 && before(top[x], top[x - 1]); --x) std::swap(top[x], top[x - 1]);
      }
    }
  }
  for (const J& j : top) {
    const int mf = j.o, mr = 1 - j.o;
    const PairScratch::VGroup& F = sc.vgrp[mf][0][j.f];
    const PairScratch::VGroup& R = sc.vgrp[mr][1][j.r];
    const int64_t flo = F.dmin - vpad, rlo = R.dmin - vpad;
    const int fB = (int)(F.dmax - F.dmin) + 2 * vpad + 1, rB = (int)(R.dmax - R.dmin) + 2 * vpad + 1;
    const int sf = band_score(ix, rd[mf][0], L[mf], flo, fB);
    // The other mate scores at most L: a pair that cannot pass `need` even so is not aligned.
    if (sf == kNoSub || sf < kMinScore || sf + L[mr] * kMatch <= need) continue;
    const int sr = band_score(ix, rd[mr][1], L[mr], rlo, rB);
    if (sr == kNoSub || sr < kMinScore || sf + sr <= need) continue;
    Result af, ar;
    if (!affine_align(ix, rd[mf][0], L[mf], flo, fB, *sc.ws, af) || af.score != sf) continue;
    if (!affine_align(ix, rd[mr][1], L[mr], rlo, rB, *sc.ws, ar) || ar.score != sr) continue;
    const Result xf = alignment_only(af, 0, kTierMR), xr = alignment_only(ar, 1, kTierMR);
    if (mf == 0) add(xf, xr);
    else add(xr, xf);
  }
}

// Places a pair in which at least one mate is not certified. se[x]: the
// single-end placements; iv[x]: tier R's output for mate x, or null.
// contig_of(pos) gives a reference position's contig. Returns true for a
// proper pair (out = the pair), false otherwise (out = se).
// local_q >= 0 (--iv-rescue local): when the window searches found no proper
// pair at all, a mate without a certificate (unmapped, tier R or IV) is
// aligned locally (rescue_mate_local) in the window of its partner's
// single-end placement, if that has MAPQ >= local_q by --iv-mapq cert's
// rule, as BWA-MEM rescues mates. It never competes with a pair found end
// to end (which may have moved a certified mate), and never moves a
// certified mate itself. The window search is exhaustive above its
// threshold thr, so it runs only when thr > the score the pair needs.
// pv (--iv-pair-votes): when no pair found so far scores the sum of the
// mates' best single-end scores (so a better pair may exist elsewhere), the
// other mate is also searched in the window of each alternative of a mate,
// and the loci where both mates have exact q-mers are aligned (pair_votes).
template <class ContigOf>
inline bool place_pair(const IndexView& ix, int max_dist, int wq, const Placement* se, const RepeatOut* const* iv,
                       const uint8_t* const* codes, const int* L, PairScratch& sc, ContigOf contig_of,
                       Placement* out, int local_q = -1, const PairVoteParams* pv = nullptr) {
  out[0] = se[0];
  out[1] = se[1];
  struct Cand { Result a[2]; int score; };
  constexpr int kMaxCand = 8 + 2 * kRepAlt + kRepAlt * kRepAlt + 2 * kRepAlt + kPairVoteTop;
  Cand cand[kMaxCand];
  int nc = 0;
  auto add = [&](const Result& a0, const Result& a1) {
    if (nc == kMaxCand || a0.strand == a1.strand) return;
    const Result& f = a0.strand ? a1 : a0;
    const Result& r = a0.strand ? a0 : a1;
    if (r.ref_pos < f.ref_pos || r.ref_pos - f.ref_pos > max_dist) return;
    const int c = contig_of(a0.ref_pos);
    if (c < 0 || contig_of(a0.ref_pos + ref_span_of(a0) - 1) != c || contig_of(a1.ref_pos) != c ||
        contig_of(a1.ref_pos + ref_span_of(a1) - 1) != c)
      return;
    cand[nc].a[0] = a0;
    cand[nc].a[1] = a1;
    cand[nc].score = a0.score + a1.score;
    ++nc;
  };
  if (se[0].mapped && se[1].mapped) add(se[0].r, se[1].r);
  int thr_se[2] = {0, 0};  // the window search's threshold for mate y around se[1 - y]
  for (int x = 0; x < 2; ++x) {
    const int y = 1 - x;
    Result anc[2];
    int na = 0;
    if (se[x].mapped) anc[na++] = se[x].r;
    if (se[x].mapped && iv[x] && iv[x]->has_aln && iv[x]->copies >= 2 && se[x].r.tier != kTierMR &&
        (se[x].r.tier == kTierR || se[x].r.tier == kTierIV))
      anc[na++] = copy_placement(*iv[x]);
    for (int k = 0; k < na; ++k) {
      const int need = se[y].mapped ? se[y].r.score - kPenUnpaired : kMinScore;
      Result w;
      int thr;
      if (rescue_mate(ix, max_dist, wq, anc[k], codes[y], L[y], need, sc, w, &thr)) {
        if (x == 0) add(anc[k], w);
        else add(w, anc[k]);
      }
      if (k == 0) thr_se[y] = thr;
      if (k > 0 && se[y].mapped) {
        if (x == 0) add(anc[k], se[y].r);
        else add(se[y].r, anc[k]);
      }
    }
  }
  if (nc == 0 && local_q >= 0) {
    for (int x = 0; x < 2; ++x) {
      const int y = 1 - x;
      // Mate y has no certificate (unmapped, or placed by tier R); its
      // partner's single-end placement vouches for its window.
      const bool y_open = !se[y].mapped || se[y].r.tier == kTierR || se[y].r.tier == kTierIV;
      if (!se[x].mapped || iv_mapq(se[x], IvMapq::kCert) < local_q || !y_open) continue;
      // Scores >= kMinScore (BWA-MEM -T) and above what the pair needs; above
      // thr_se[y] the window search has proven there is nothing.
      const int need = se[y].mapped ? se[y].r.score - kPenUnpaired : kMinScore;
      const int need_l = std::max(need, kMinScore - 1);
      Result w;
      if (thr_se[y] > need_l && rescue_mate_local(ix, max_dist, se[x].r, codes[y], L[y], need_l, sc, contig_of, w)) {
        if (x == 0) add(se[x].r, w);
        else add(w, se[x].r);
      }
    }
  }
  // Tier R's other alignments (RepeatOut::alt) of a mate placed by tier R,
  // paired with the other mate's placement and its alternatives: BWA-MEM
  // pairs every alignment it found of one mate with every one of the other,
  // so a repeat mate goes to the copy beside its partner when that pair beats
  // the single-end bests minus the unpaired penalty. Alternatives also count
  // as other pairs for the pair's MAPQ. Added after the local rescue, which
  // runs only when nothing above was found, so they never suppress it.
  Result alt[2][kRepAlt];
  int nalt[2] = {0, 0};
  for (int x = 0; x < 2; ++x) {
    if (!se[x].mapped || !iv[x] || !iv[x]->has_aln || (se[x].r.tier != kTierR && se[x].r.tier != kTierIV) ||
        L[x] > LMAX)
      continue;
    for (int k = 0; k < iv[x]->n_alt; ++k) {
      const RepeatOut::Alt& v = iv[x]->alt[k];
      uint8_t rd[LMAX];
      for (int i = 0; i < L[x]; ++i) {
        const uint8_t c = codes[x][v.strand ? L[x] - 1 - i : i];
        rd[i] = v.strand ? (c < 4 ? (uint8_t)(3 - c) : (uint8_t)4) : c;
      }
      Result a;
      if (!affine_align(ix, rd, L[x], v.lo, v.B, *sc.ws, a) || a.score != v.score) continue;
      const int c = contig_of(a.ref_pos);
      if (c < 0 || contig_of(a.ref_pos + ref_span_of(a) - 1) != c) continue;
      alt[x][nalt[x]++] = alignment_only(a, v.strand, kTierIV);
    }
  }
  for (int x = 0; x < 2; ++x) {
    const int y = 1 - x;
    for (int k = 0; k < nalt[x]; ++k) {
      if (se[y].mapped) {
        if (x == 0) add(alt[x][k], se[y].r);
        else add(se[y].r, alt[x][k]);
      }
      if (x == 0)
        for (int j = 0; j < nalt[1]; ++j) add(alt[0][k], alt[1][j]);
    }
  }
  if (pv && pv->occ > 0 && pv->top > 0) {
    // A pair scores at most the sum of its mates' best single-end scores:
    // once a pair found attains that sum (as known here), no other can beat
    // it, and nothing more is searched.
    int bs[2], bestc = -BIG;
    for (int x = 0; x < 2; ++x) {
      bs[x] = se[x].mapped ? se[x].r.score : -BIG;
      for (int c = 0; c < nc; ++c) bs[x] = std::max(bs[x], (int)cand[c].a[x].score);
    }
    for (int c = 0; c < nc; ++c) bestc = std::max(bestc, cand[c].score);
    const bool known = bs[0] > -BIG && bs[1] > -BIG;
    // A mate certified unique with a confident point MAPQ (the second locus
    // two or more edits away) anchors the pair: the window searches around
    // it are the search that matters. It is not searched for beside the
    // other mate's alternatives, and the joint seeds are skipped. Both
    // mates' repeats are what they are for.
    bool anch[2];
    for (int x = 0; x < 2; ++x)
      anch[x] = se[x].mapped && se[x].r.certified == 1 && se[x].r.n_best == 1 &&
                (se[x].r.tier == kTierS0 || se[x].r.tier == kTierS1 || se[x].r.tier == kTierSL) &&
                se[x].mapq >= kPairVoteAnchorMapq;
    const bool anchored = anch[0] || anch[1];
    if (!(nc > 0 && known && bestc >= bs[0] + bs[1])) {
      // Only a pair above the unpaired alternative can be taken, and only one
      // within kPairVoteMargin of the best can change its MAPQ.
      const int need = std::max(std::max(known ? bs[0] + bs[1] - kPenUnpaired : -BIG,
                                         bestc > -BIG ? bestc - kPairVoteMargin : -BIG),
                                2 * kMinScore - 1);
      // The other mate in the window of each alternative, as in the window
      // of a single-end placement above (not an anchored mate).
      for (int x = 0; x < 2; ++x) {
        const int y = 1 - x;
        for (int k = 0; k < nalt[x] && !anch[y]; ++k) {
          Result w;
          const int need_y = std::max(need - (int)alt[x][k].score, kMinScore - 1);
          if (!rescue_mate(ix, max_dist, wq, alt[x][k], codes[y], L[y], need_y, sc, w)) continue;
          if (x == 0) add(alt[x][k], w);
          else add(w, alt[x][k]);
        }
      }
      if (!anchored) pair_votes(ix, *pv, max_dist, codes, L, need, sc, add);
    }
  }
  if (nc == 0) return false;
  int b = 0;
  for (int c = 1; c < nc; ++c)
    if (cand[c].score > cand[b].score) b = c;
  int best_se[2];
  for (int x = 0; x < 2; ++x) {
    best_se[x] = se[x].mapped ? se[x].r.score : -BIG;
    for (int c = 0; c < nc; ++c) best_se[x] = std::max(best_se[x], (int)cand[c].a[x].score);
  }
  const int un = best_se[0] + best_se[1] - kPenUnpaired;
  if (cand[b].score <= un) return false;
  int subo = un;
  for (int c = 0; c < nc; ++c)
    if (c != b && (!same_locus(cand[c].a[0], cand[b].a[0]) || !same_locus(cand[c].a[1], cand[b].a[1])))
      subo = std::max(subo, cand[c].score);
  // --far-copies cap: per mate, the best other pair found in which that mate
  // does not overlap its placement here (Placement::far).
  int moved[2] = {kNoSub, kNoSub};
  for (int c = 0; c < nc; ++c)
    for (int x = 0; x < 2; ++x)
      if (c != b && !same_locus(cand[c].a[x], cand[b].a[x])) moved[x] = std::max(moved[x], cand[c].score);
  // BWA-MEM pairs every alignment it found of one mate with every one of the
  // other; here a repeat mate contributes one alignment, one copy and at
  // most kRepAlt alternatives, so many other pairs of a duplicated region
  // stay unseen. The pair is
  // therefore trusted no more than its more confident mate: a unique mate
  // vouches for its partner's window, two repeat mates vouch for nothing.
  // A mate stays at its single-end placement only when the pair uses that very
  // alignment: one that merely overlaps it (a window alignment shifted by an
  // indel or a clip) is written instead, as moved, or the pair written would
  // not be the proper pair found.
  bool at_se[2];
  int q_se[2];
  for (int x = 0; x < 2; ++x) {
    const Result& p = cand[b].a[x];
    at_se[x] = se[x].mapped && same_alignment(p, se[x].r);
    q_se[x] = at_se[x] ? se[x].mapq : 0;
  }
  const int q_pe = std::min(mapq_margin(cand[b].score - subo), std::max(q_se[0], q_se[1]));
  for (int x = 0; x < 2; ++x) {
    const Result& p = cand[b].a[x];
    Placement& o = out[x];
    if (!at_se[x]) {
      // XL stays the single-end best when that beats the pair placement.
      const Result best_se = se[x].mapped ? se[x].r : se[x].xl_r;
      const bool se_best = (se[x].mapped || se[x].xl_sep) && best_se.score > p.score;
      o.r = p;
      o.r.tier = kTierMR;
      o.r.certified = 0;
      o.mapped = true;
      o.xl = se_best ? (int)best_se.score : (int)p.score;
      o.xl_sep = se_best;
      if (se_best) o.xl_r = best_se;
      o.xq = 0;
    }
    o.mapq = std::max(q_se[x], std::min(q_pe, q_se[x] + 40));
    o.pair_gap = std::min(cand[b].score - subo, 255);
    o.far = moved[x] > cand[b].score - kFarMargin ? moved[x] : kNoSub;
  }
  return true;
}

// --near-copies cap (paired interval mode): a copy of a record's alignment on
// other diagonals near it. CERTA's second bests count only loci that do not
// overlap the reported alignment (tier R's sub_lo, place_pair's other pairs,
// the pair certificate's S2), and a window search returns only its window's
// best alignment. So a tandem copy shifted by less than a read length, or one
// beside the alignment in the partner's proper-pair window, never lowers
// MAPQ. BWA-MEM keeps both alignments of such a copy (mem_sort_dedup_patch
// drops one of two only when they overlap by more than 95 % on both the
// reference and the read), and its MAPQ falls with the better one
// (bench/results/truth_2026-12_near).

// The smallest shift between two alignments of a read of length L that
// BWA-MEM keeps as two: ceil(L / 20), 8 for 151 bp.
inline int near_shift(int L) { return (L + 19) / 20; }

// The diagonals (reference position of the read's first base, in the
// alignment's orientation) that alignment a passes through: [*dmin, *dmax].
inline void diag_range(const Result& a, int64_t* dmin, int64_t* dmax) {
  int64_t d = a.ref_pos - (a.n_cigar > 0 && (a.cigar[0] & 0xF) == kOpS ? (int64_t)(a.cigar[0] >> 4) : 0);
  *dmin = *dmax = d;
  for (int i = 0; i < a.n_cigar; ++i) {
    const uint32_t op = a.cigar[i] & 0xF;
    const int64_t n = a.cigar[i] >> 4;
    if (op == kOpD) d += n;
    else if (op == kOpI) d -= n;
    else continue;
    *dmin = std::min(*dmin, d);
    *dmax = std::max(*dmax, d);
  }
}

// The read bases [*q0, *q1) that alignment a aligns (its soft clips left out).
inline void read_span(const Result& a, int L, int* q0, int* q1) {
  *q0 = a.n_cigar > 0 && (a.cigar[0] & 0xF) == kOpS ? (int)(a.cigar[0] >> 4) : 0;
  *q1 = a.n_cigar > 1 && (a.cigar[a.n_cigar - 1] & 0xF) == kOpS ? L - (int)(a.cigar[a.n_cigar - 1] >> 4) : L;
}

// Whether alignments a and c of a read of length L compete for MAPQ: they
// overlap on the read by at least half the shorter (BWA-MEM's mask_level).
// Pieces of a read that one alignment clips and another aligns do not.
// Above the window search's threshold (L - 54 or more) two alignments of a
// read of 147 bases or more always overlap so; shorter reads can split.
inline bool competes(const Result& a, const Result& c, int L) {
  int a0, a1, c0, c1;
  read_span(a, L, &a0, &a1);
  read_span(c, L, &c0, &c1);
  return 2 * (std::min(a1, c1) - std::max(a0, c0)) >= std::min(a1 - a0, c1 - c0);
}

// The shortest exact run that every alignment of a read of length L scoring
// above t has: bases matching in a row on one diagonal (L + 1 when none
// scores above t). Against L * kMatch, each mismatch costs kMatch +
// kMismatch (5), each gap at least kGapOpen + kGapExt (7), and clipping only
// lowers the score, so an alignment scoring S > t has E <= e = (L - S) / 5
// mismatches and gaps. Its matched bases, at least S + kMismatch * E, lie in
// at most E + 1 runs, and (S + kMismatch * E) / (E + 1) falls as E grows.
// N matches nothing, so it counts as a mismatch.
inline int near_run(int L, int t) {
  static_assert(kMatch == 1 && kMatch + kMismatch <= kGapOpen + kGapExt, "near_run's bound");
  const int S = t + 1;
  if (S > L * kMatch) return L + 1;
  const int e = (L * kMatch - S) / (kMatch + kMismatch);
  return (S + kMismatch * e + e) / (e + 1);  // ceil((S + kMismatch * e) / (e + 1))
}

// Whether ref[lo, hi) may hold an alignment of rd (length L) scoring above t
// whose DP cells all lie outside the diagonals [xlo[x], xhi[x]] (x < nx):
// false only when it cannot, so a window search there finds nothing above t.
// Such an alignment lies in [lo, hi) with an exact run of K = near_run(L, t)
// bases on a diagonal outside those ranges, so a k-base piece of the run
// (k = min(16, K - 5)) starts at one of lo, lo + s, lo + 2s, ... (s = K - k +
// 1, 6 or more). Those pieces of the reference (none with N) are hashed,
// each k-mer of the read is looked up among them, and a hit on a diagonal
// outside the ranges is extended to the whole run through it within [lo,
// hi). True, for the caller to search, when K is under 13 or the pieces too
// many.
inline bool near_possible(const IndexView& ix, const uint8_t* rd, int L, int64_t lo, int64_t hi, int t,
                          const int64_t* xlo, const int64_t* xhi, int nx) {
  const int K = near_run(L, t);
  if (K > L) return false;
  if (lo < 0) lo = 0;
  if (hi > static_cast<int64_t>(ix.ref_len)) hi = static_cast<int64_t>(ix.ref_len);
  if (hi - lo < K) return false;
  const int kk = std::min(16, K - 5);  // a piece: one key of 2 kk <= 32 bits
  if (kk < 8) return true;
  const int s = K - kk + 1;
  const uint32_t kmask = kk == 16 ? ~0u : (1u << (2 * kk)) - 1;
  const int64_t np = (hi - lo - kk) / s + 1;  // pieces at lo + i s, i < np
  constexpr int kMaxBits = 10;
  int bits = 6;
  while ((int64_t{1} << bits) < 4 * np) ++bits;
  if (bits > kMaxBits) return true;
  const uint32_t mask = (1u << bits) - 1;
  uint32_t key[1 << kMaxBits];
  int32_t at[1 << kMaxBits];  // the piece's start - lo, or -1
  std::fill(at, at + (1 << bits), -1);
  auto slot = [bits](uint32_t k) { return static_cast<uint32_t>((k * 2654435761u) >> (32 - bits)); };
  for (int64_t i = 0; i < np; ++i) {
    const int64_t j = lo + i * s;
    uint32_t k = 0;
    int b = 0;
    while (b < kk && ix.ref[j + b] < 4) k = (k << 2) | ix.ref[j + b++];
    if (b < kk) continue;  // a piece with N is in no run
    uint32_t h = slot(k);
    while (at[h] >= 0) h = (h + 1) & mask;
    key[h] = k;
    at[h] = static_cast<int32_t>(j - lo);
  }
  uint32_t k = 0;
  int valid = 0;
  for (int i = 0; i < L; ++i) {
    if (rd[i] > 3) {
      valid = 0;
      continue;
    }
    k = ((k << 2) | rd[i]) & kmask;
    if (++valid < kk) continue;
    for (uint32_t h = slot(k); at[h] >= 0; h = (h + 1) & mask) {
      if (key[h] != k) continue;
      const int q = i - kk + 1;  // rd[q, q + kk) = ref[j, j + kk)
      const int64_t j = lo + at[h], d = j - q;
      bool left_out = false;
      for (int x = 0; x < nx && !left_out; ++x) left_out = d >= xlo[x] && d <= xhi[x];
      if (left_out) continue;
      int a = 0, b = 0;  // the run's bases before and after the piece
      while (q - a > 0 && j - a > lo && rd[q - a - 1] < 4 && ix.ref[j - a - 1] == rd[q - a - 1]) ++a;
      while (q + kk + b < L && j + kk + b < hi && rd[q + kk + b] < 4 && ix.ref[j + kk + b] == rd[q + kk + b]) ++b;
      if (a + kk + b >= K) return true;
    }
  }
  return false;
}

// The best alignment of a mate's read (codes forward, length L) on alignment
// a's strand, away from a:
//  - every DP cell more than near_shift(L) - 1 diagonals from a's;
//  - competing with a for MAPQ (competes): a piece of the read that a leaves
//    clipped is no other copy, so its diagonals are left out too and the
//    window searched again, up to kNearTries times.
// Searched in the proper-pair window of `partner` when it is given, else
// among starts within L of a's; exhaustive above max(need, the window
// threshold). Returns the alignment's score, or kNoSub if none scores above
// need or the window is too repetitive to search. near_possible rules most
// windows out before the search, and window_search's tiles most of the
// others, with the same result (`check`; off only in tests, to compare).
constexpr int kNearTries = 3;
inline int near_copy(const IndexView& ix, int max_dist, int wq, const Result& a, const Result* partner,
                     const uint8_t* codes, int L, int need, PairScratch& sc, bool check = true) {
  if (L < 1 || L > LMAX) return kNoSub;
  uint8_t rd[LMAX];
  int64_t smin, smax;
  if (partner) {
    if (mate_window(*partner, max_dist, codes, L, rd, &smin, &smax) != a.strand) return kNoSub;
  } else {
    for (int i = 0; i < L; ++i) {
      const uint8_t c = codes[a.strand ? L - 1 - i : i];
      rd[i] = a.strand ? (c < 4 ? (uint8_t)(3 - c) : (uint8_t)4) : c;
    }
    smin = a.ref_pos - L;
    smax = a.ref_pos + L;
  }
  const int g = near_shift(L) - 1;
  int64_t xlo[kNearTries], xhi[kNearTries];
  diag_range(a, &xlo[0], &xhi[0]);
  xlo[0] -= g;
  xhi[0] += g;
  if (check) {
    // window_search's threshold is at least t, so it looks in [smin, smax + L + pad) at most.
    const int t = std::max(need, L * kMatch - 7 - kPadMax);
    const int pad = std::max(0, L * kMatch - t - 7);
    if (!near_possible(ix, rd, L, smin, smax + L + pad, t, xlo, xhi, 1)) return kNoSub;
  }
  for (int nx = 1; nx <= kNearTries; ++nx) {
    Band b;
    int thr;
    const int v = window_search(ix, rd, L, smin, smax, wq, need, sc, &b, &thr, xlo, xhi, nx, check);
    if (v == kNoSub) return kNoSub;
    Result c{};
    if (!affine_align(ix, rd, L, b.lo, b.B, *sc.ws, c, false, smin, smax) || c.score != v) return kNoSub;
    if (competes(a, c, L)) return v;
    if (nx == kNearTries) break;
    diag_range(c, &xlo[nx], &xhi[nx]);
    xlo[nx] -= g;
    xhi[nx] += g;
  }
  return kNoSub;
}

// BWA-MEM's MAPQ for an alignment scoring `score` with a copy scoring `near`
// as its second best: the pair margin (mem_sam_pe's q_pe) in a proper pair,
// the single-end formula (mem_approx_mapq_se) otherwise; 60 without a copy.
inline int near_cap(int score, int near, int L, bool proper) {
  if (near == kNoSub) return 60;
  if (near >= score) return 0;
  return proper ? mapq_margin(score - near) : mapq_se(score, near, L);
}

// near_copy's need: copies scoring at or below it cap MAPQ at 60 (none
// below BWA-MEM's -T).
inline int near_need(int score, int L, bool proper) {
  int d = 1;
  while (d < score && near_cap(score, score - d, L, proper) < 60) ++d;
  return std::max(score - d, kMinScore - 1);
}

}  // namespace certa
