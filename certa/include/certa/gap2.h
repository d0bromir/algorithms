// Two-piece affine realignment of a read near its locus (long gaps).
//
// CERTA's certificates pick the locus by unit-cost edit distance; the
// alignment it reports there maximizes BWA-MEM's score, whose gap of k bases
// costs 6 + k. That makes clipping a read across a long insertion or
// deletion score as well as aligning through it, or better, so reads that
// carry a long indel are reported clipped and a variant caller sees no indel
// in them (bench/results/truth_2026-12_indels).
//
// The scores here are minibwa's and minimap2's short-read defaults: match
// +2, mismatch -8, a gap of k bases min(12 + 2k, 23 + k), and BWA-MEM's
// clipping penalty, 10 per clipped end in these units. For a gap of up to 11
// bases min(12 + 2k, 23 + k) = 2 (6 + k), so an alignment whose gaps are all
// that short scores exactly twice its BWA-MEM score; only a longer gap scores
// more than twice. Reads are aligned semi-globally against a reference
// window: read ends clipped at the penalty, reference ends free.
#pragma once

#include <algorithm>
#include <climits>
#include <cstdint>
#include <vector>

namespace certa {

struct Gap2 {
  int a = 2, b = 8, q1 = 12, e1 = 2, q2 = 23, e2 = 1, clip = 10;
  int gap(int k) const { return std::min(q1 + e1 * k, q2 + e2 * k); }
};

// An alignment: CIGAR in BAM encoding ((len << 4) | op; ops M 0, I 1, D 2,
// S 4), the window offset of its first aligned reference base, its score
// and its edits (mismatches, N included, plus inserted and deleted bases).
struct Gap2Aln {
  std::vector<uint32_t> cigar;
  int tstart = 0;
  int score = 0;
  int nm = 0;
};

struct Gap2Work {
  std::vector<int> hp, hc, ep1, ec1, ep2, ec2;
  std::vector<uint8_t> tb;
};

namespace gap2_detail {
constexpr uint32_t kM = 0, kI = 1, kD = 2, kS = 4;
inline int sub(const Gap2& s, uint8_t x, uint8_t y) { return (x == y && x < 4) ? s.a : -s.b; }
}  // namespace gap2_detail

// The score under s of the alignment `cig` of read rd[0, L) whose first
// aligned base is reference t[0] (t long enough for its reference span).
inline int gap2_score(const uint8_t* rd, int L, const uint8_t* t, const uint32_t* cig, int n, const Gap2& s) {
  using namespace gap2_detail;
  int score = 0, i = 0, j = 0;
  for (int x = 0; x < n; ++x) {
    const int len = (int)(cig[x] >> 4);
    switch (cig[x] & 0xF) {
      case kM:
        for (int k = 0; k < len; ++k) score += sub(s, rd[i + k], t[j + k]);
        i += len;
        j += len;
        break;
      case kI:
        score -= s.gap(len);
        i += len;
        break;
      case kD:
        score -= s.gap(len);
        j += len;
        break;
      case kS:
        score -= len > 0 ? s.clip : 0;
        i += len;
        break;
      default:
        break;
    }
  }
  (void)L;
  return score;
}

// Whether a soft clip could hold the far side of a gap of min_off or more
// bases: some k-mer (A, C, G, T only) of a clipped end, rd[0, lead) or
// rd[L - trail, L), occurs in the window t[0, W) on a diagonal at least
// min_off away from the alignment's (diag: window offset of its first
// aligned base minus lead).
inline bool gap2_anchor(const uint8_t* rd, int L, int lead, int trail, const uint8_t* t, int W, int64_t diag,
                        int k = 12, int min_off = 12) {
  if (W < k) return false;
  const uint32_t mask = (1u << (2 * k)) - 1, none = ~0u;
  std::vector<uint32_t> win((size_t)(W - k + 1), none);
  uint32_t code = 0;
  int ok = 0;  // bases since the last N
  for (int q = 0; q < W; ++q) {
    code = ((code << 2) | (t[q] & 3)) & mask;
    ok = t[q] < 4 ? ok + 1 : 0;
    if (ok >= k) win[(size_t)(q - k + 1)] = code;
  }
  auto scan = [&](int b, int e) {  // k-mers of rd[b, e)
    uint32_t c = 0;
    int run = 0;
    for (int p = b; p < e; ++p) {
      c = ((c << 2) | (rd[p] & 3)) & mask;
      run = rd[p] < 4 ? run + 1 : 0;
      if (run < k) continue;
      const int64_t p0 = p - k + 1;
      for (size_t q = 0; q < win.size(); ++q)
        if (win[q] == c) {
          const int64_t off = (int64_t)q - p0 - diag;
          if (off >= min_off || off <= -min_off) return true;
        }
    }
    return false;
  };
  return (lead >= k && scan(0, lead)) || (trail >= k && scan(L - trail, L));
}

namespace gap2_detail {
constexpr int kNeg = INT_MIN / 4;

// The fill of gap2_align over the cells (i, j) whose diagonal j - i (window
// offset minus read offset) lies in [dlo, dhi]; cells outside count as
// unreachable. Returns the best score, its end cell in *bi, *bj (0 if none).
// With kTrace, cell (i, j)'s traceback bits go to w.tb[i * (W + 1) + j]: 0-2
// the state H takes (0 M, 1 E1, 2 E2, 3 F1, 4 F2); 3 M starts the alignment;
// 4 E1 extends; 5 E2 extends; 6 F1 extends; 7 F2 extends. E is an insertion
// (read base, no reference), F a deletion. Row 1 has no E (its values stay
// below every M).
template <bool kTrace>
inline int fill(const uint8_t* rd, int L, const uint8_t* t, int W, const Gap2& s, Gap2Work& w, int dlo, int dhi,
                int* bi_out, int* bj_out) {
  const int NEG = kNeg;
  const int C = W + 1;
  w.hp.assign(C, NEG); w.hc.assign(C, NEG);
  w.ep1.assign(C, NEG); w.ec1.assign(C, NEG);
  w.ep2.assign(C, NEG); w.ec2.assign(C, NEG);
  if (kTrace) w.tb.assign((size_t)(L + 1) * C, 0);
  // Local copies: a byte store to tb may alias anything the vectors and s
  // hold, which would reload them for every cell. A row reads the previous
  // one only within its own band, which starts and ends one cell right of the
  // previous row's; what lies right of that still holds NEG.
  int* hp = w.hp.data();
  int* hc = w.hc.data();
  int* ep1 = w.ep1.data();
  int* ec1 = w.ec1.data();
  int* ep2 = w.ep2.data();
  int* ec2 = w.ec2.data();
  uint8_t* const tb = kTrace ? w.tb.data() : nullptr;
  const int A = s.a, B = s.b, O1 = s.q1 + s.e1, E1 = s.e1, O2 = s.q2 + s.e2, E2 = s.e2, CL = s.clip;
  int best = NEG, bi = 0, bj = 0;
  for (int i = 1; i <= L; ++i) {
    const int jlo = std::max(1, i + dlo), jhi = std::min(W, i + dhi);
    if (jlo > jhi) {
      std::swap(hp, hc);
      std::swap(ep1, ec1);
      std::swap(ep2, ec2);
      continue;
    }
    const uint8_t c = rd[i - 1] < 4 ? rd[i - 1] : (uint8_t)5;  // an N matches nothing
    const int start = i == 1 ? 0 : -CL;
    const int clip_end = i < L ? CL : 0;
    int f1 = NEG, f2 = NEG, hl = NEG;  // hl: H of the cell to the left
    uint8_t* const tbr = kTrace ? tb + (size_t)i * C : nullptr;
    int row_best = best, row_bj = 0;
    for (int j = jlo; j <= jhi; ++j) {
      const int d0 = hp[j - 1];
      const int st = start >= d0;
      const int m = (st ? start : d0) + (t[j - 1] == c ? A : -B);
      const int o1 = hp[j] - O1, x1 = ep1[j] - E1;
      const int e1 = o1 >= x1 ? o1 : x1;
      const int o2 = hp[j] - O2, x2 = ep2[j] - E2;
      const int e2 = o2 >= x2 ? o2 : x2;
      const int g1 = hl - O1, y1 = f1 - E1;
      f1 = g1 >= y1 ? g1 : y1;
      const int g2 = hl - O2, y2 = f2 - E2;
      f2 = g2 >= y2 ? g2 : y2;
      int h = m, src = 0;
      if (e1 > h) { h = e1; src = 1; }
      if (e2 > h) { h = e2; src = 2; }
      if (f1 > h) { h = f1; src = 3; }
      if (f2 > h) { h = f2; src = 4; }
      hc[j] = h; ec1[j] = e1; ec2[j] = e2; hl = h;
      if (kTrace)
        tbr[j] = (uint8_t)(src | st << 3 | (x1 > o1) << 4 | (x2 > o2) << 5 | (y1 > g1) << 6 | (y2 > g2) << 7);
      const int end = m - clip_end;  // the alignment ends with this match or mismatch
      if (end > row_best) { row_best = end; row_bj = j; }
    }
    if (row_bj) { best = row_best; bi = i; bj = row_bj; }
    std::swap(hp, hc);
    std::swap(ep1, ec1);
    std::swap(ep2, ec2);
  }
  *bi_out = bi;
  *bj_out = bj;
  return best;
}
}  // namespace gap2_detail

// The best score under s of an alignment of read rd[0, L) within reference
// window t[0, W) on diagonals [dlo, dhi] (as gap2_align; no traceback), or
// INT_MIN / 4 if there is none.
inline int gap2_best(const uint8_t* rd, int L, const uint8_t* t, int W, const Gap2& s, Gap2Work& w,
                     int dlo = INT_MIN / 2, int dhi = INT_MAX / 2) {
  if (L <= 0 || W <= 0) return gap2_detail::kNeg;
  int bi, bj;
  return gap2_detail::fill<false>(rd, L, t, W, s, w, dlo, dhi, &bi, &bj);
}

// The best alignment under s of read rd[0, L) within reference window
// t[0, W), read ends clipped (penalty s.clip each), reference ends free; no
// alignment starts or ends with a gap. Only cells (i, j) with j - i (window
// offset minus read offset) in [dlo, dhi] take part (default: all). Ties go
// to the first end cell in row-major order and, at a cell, to a match over
// E1, E2, F1, F2 and to an opened gap over an extended one. Returns false if
// L or W is 0 or the band holds no cell.
inline bool gap2_align(const uint8_t* rd, int L, const uint8_t* t, int W, const Gap2& s, Gap2Work& w,
                       Gap2Aln& out, int dlo = INT_MIN / 2, int dhi = INT_MAX / 2) {
  using namespace gap2_detail;
  if (L <= 0 || W <= 0) return false;
  const int C = W + 1;
  int bi, bj;
  const int best = fill<true>(rd, L, t, W, s, w, dlo, dhi, &bi, &bj);
  if (bi == 0) return false;
  // Traceback from (bi, bj) in state M.
  std::vector<uint32_t> rev;
  uint32_t run_op = 99, run_len = 0;
  auto emit = [&](uint32_t op) {
    if (op == run_op) { ++run_len; return; }
    if (run_len) rev.push_back((run_len << 4) | run_op);
    run_op = op;
    run_len = 1;
  };
  int i = bi, j = bj, state = 0, nm = 0, first_i = 1, first_j = 1;
  for (;;) {
    const uint8_t bits = w.tb[(size_t)i * C + j];
    if (state == 0) {
      emit(kM);
      nm += !(rd[i - 1] == t[j - 1] && rd[i - 1] < 4);
      if (bits & 8) { first_i = i; first_j = j; break; }
      --i; --j;
      state = w.tb[(size_t)i * C + j] & 7;
    } else if (state == 1 || state == 2) {
      emit(kI);
      ++nm;
      const bool ext = state == 1 ? (bits & 16) : (bits & 32);
      --i;
      if (!ext) state = w.tb[(size_t)i * C + j] & 7;
    } else {
      emit(kD);
      ++nm;
      const bool ext = state == 3 ? (bits & 64) : (bits & 128);
      --j;
      if (!ext) state = w.tb[(size_t)i * C + j] & 7;
    }
  }
  if (run_len) rev.push_back((run_len << 4) | run_op);
  out.cigar.clear();
  const int lead = first_i - 1, trail = L - bi;
  if (lead > 0) out.cigar.push_back(((uint32_t)lead << 4) | kS);
  for (int x = (int)rev.size() - 1; x >= 0; --x) out.cigar.push_back(rev[x]);
  if (trail > 0) out.cigar.push_back(((uint32_t)trail << 4) | kS);
  out.tstart = first_j - 1;
  out.score = best;
  out.nm = nm;
  return true;
}

}  // namespace certa
