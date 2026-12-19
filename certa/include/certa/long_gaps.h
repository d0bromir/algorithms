// --long-gaps (on by default): the alignment a record shows at its certified
// locus.
//
// CERTA's certificates are about the locus; the alignment reported there
// maximizes BWA-MEM's score (core.h affine_align), in which a gap of k bases
// costs 6 + k. A read across an insertion or deletion of more than about a
// dozen bases then scores as well clipped as aligned through it, or better,
// and is reported clipped, so a variant caller sees no indel in it
// (bench/results/truth_2026-12_indels/gap2.md). Here a record with a soft
// clip of kLongGapClip or more bases is aligned again under minibwa's
// two-piece gap cost (gap2.h) on the diagonals within kLongGapBand of its own
// (from its first aligned base's to its last's), within its contig. The new
// alignment is shown instead when it scores more under that cost, has a gap of
// kLongGapMin or more bases and overlaps the certified alignment on the
// reference. An alignment without such a gap scores exactly twice its
// BWA-MEM score under that cost, so it beats the certified one only where
// CERTA's bands missed it; those are left alone (taking them too did not
// improve the calls, gap2.md).
//
// Everything certified (the locus, MAPQ, XE and the interval tags) still
// describes the certified alignment; the record keeps it in OP and OC (SAM's
// original position and CIGAR), and AS is the BWA-MEM score of the CIGAR shown.
#pragma once

#include <algorithm>
#include <cstdint>

#include "certa/core.h"
#include "certa/gap2.h"

namespace certa {

constexpr int kLongGapClip = 10;   // a soft clip of at least this many bases triggers it
constexpr int kLongGapMin = 12;    // the alignment shown instead has a gap of at least this many bases
constexpr int kLongGapBand = 100;  // diagonals either side of the certified alignment's

// BWA-MEM's local score (core.h: +1, -4, a gap of k bases 6 + k, 5 per
// clipped end) of `cigar` for read rd as aligned, its first aligned base on
// ref[0].
inline int bwa_score_of(const uint8_t* rd, const uint8_t* ref, const uint32_t* cigar, int n) {
  int score = 0, i = 0;
  int64_t j = 0;
  for (int k = 0; k < n; ++k) {
    const int len = (int)(cigar[k] >> 4);
    switch (cigar[k] & 0xF) {
      case kOpM:
        for (int x = 0; x < len; ++x, ++i, ++j) score += (rd[i] == ref[j] && rd[i] < 4) ? kMatch : -kMismatch;
        break;
      case kOpI:
        score -= kGapOpen + kGapExt * len;
        i += len;
        break;
      case kOpD:
        score -= kGapOpen + kGapExt * len;
        j += len;
        break;
      case kOpS:
        score -= kClip;
        i += len;
        break;
      default:
        break;
    }
  }
  return score;
}

// The alignment to show for the mapped record r (read rd as aligned, length
// L) whose contig is [lo, hi) of ref (codes 0..3, 4 = N): true, with *out,
// when it is realigned as above; *out is r with another ref_pos, cigar,
// n_cigar, nm and score (BWA-MEM's, of the new CIGAR). False: show r.
inline bool long_gap_alignment(const uint8_t* ref, int64_t lo, int64_t hi, const uint8_t* rd, int L, const Result& r,
                               Gap2Work& w, Result* out) {
  const int n = r.n_cigar;
  if (n == 0 || L <= 0) return false;
  const int lead = (r.cigar[0] & 0xF) == kOpS ? (int)(r.cigar[0] >> 4) : 0;
  const int trail = (r.cigar[n - 1] & 0xF) == kOpS ? (int)(r.cigar[n - 1] >> 4) : 0;
  if (lead < kLongGapClip && trail < kLongGapClip) return false;
  int64_t span = 0;
  for (int k = 0; k < n; ++k)
    if ((r.cigar[k] & 0xF) == kOpM || (r.cigar[k] & 0xF) == kOpD) span += r.cigar[k] >> 4;
  if (r.ref_pos < lo || r.ref_pos + span > hi) return false;
  const int64_t w0 = std::max(lo, r.ref_pos - lead - kLongGapBand);
  const int64_t w1 = std::min(hi, r.ref_pos + span + trail + kLongGapBand);
  const int W = (int)(w1 - w0);
  const uint8_t* t = ref + w0;
  const Gap2 s;
  const int old2 = gap2_score(rd, L, ref + r.ref_pos, r.cigar, n, s);
  // Diagonals (window offset minus read offset) at the first and the last
  // aligned base.
  const int ds = (int)(r.ref_pos - w0) - lead, de = (int)(r.ref_pos + span - w0) - (L - trail);
  const int dlo = std::min(ds, de) - kLongGapBand, dhi = std::max(ds, de) + kLongGapBand;
  if (gap2_best(rd, L, t, W, s, w, dlo, dhi) <= old2) return false;
  Gap2Aln a;
  if (!gap2_align(rd, L, t, W, s, w, a, dlo, dhi) || a.score <= old2 || (int)a.cigar.size() > MAX_CIGAR) return false;
  bool long_gap = false;
  int64_t nspan = 0;
  for (const uint32_t c : a.cigar) {
    const uint32_t op = c & 0xF;
    if ((op == kOpI || op == kOpD) && (int)(c >> 4) >= kLongGapMin) long_gap = true;
    if (op == kOpM || op == kOpD) nspan += c >> 4;
  }
  const int64_t p = w0 + a.tstart;
  if (!long_gap || p >= r.ref_pos + span || r.ref_pos >= p + nspan) return false;
  *out = r;
  out->ref_pos = p;
  out->n_cigar = (uint8_t)a.cigar.size();
  std::copy(a.cigar.begin(), a.cigar.end(), out->cigar);
  out->nm = (uint8_t)std::min(a.nm, 255);
  out->score = (int16_t)bwa_score_of(rd, ref + p, out->cigar, out->n_cigar);
  return true;
}

}  // namespace certa
