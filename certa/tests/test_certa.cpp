// Brute-force validation of the certificate.
//
// The oracle is Sellers' semi-global edit-distance DP over the *entire*
// reference on both strands, with Ukkonen's cutoff: it lists every
// reference end position where the read aligns with <= KMAX edits.
// For every read and every (k, cap) setting it checks:
//   1. soundness      - the reported CIGAR re-scores to exactly d1 edits;
//   2. optimality     - a certified d1 equals the oracle's global minimum;
//   3. losslessness   - if the oracle has any locus within the radius R, the
//                       read is not rejected as "not found";
//   4. uniqueness     - if CERTA reports a unique best with no second locus
//                       within R, the oracle has no other locus within R;
//   5. determinism    - results are identical with 1 and 4 threads.
// Tier SL (certified local alignment) is checked against a second oracle:
// the best affine local score (bwa-mem defaults, clip penalty per clipped
// end) over the entire reference, both strands, by full Gotoh DP.
// Interval output (certa/interval.h): every [XL, XU] must contain that
// optimum, and every SUB bound must hold against the best score at a locus
// not overlapping the reported one (the same DP on the other strand and on
// the reference left and right of the reported interval).
// The independent checker (check.h, Theorem V) must accept every honest
// claim and reject every claim made false against the oracles, and index
// validation must reject corrupted indexes and FASTAs.
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <functional>
#include <tuple>
#include <vector>

#include <unistd.h>

#include "index.h"
#include "certa/interval.h"
#include "certa/pair_model.h"
#include "chain.h"
#include "check.h"
#include "certa/pair.h"
#include "certa/repeat.h"
#include "certa/bio.h"
#include "certa/long_gaps.h"
#include "mapper.h"
#include "sam_output.h"

using namespace certa;

namespace {

int failures = 0;
#define CHECK(cond, ...)                                  \
  do {                                                    \
    if (!(cond)) {                                        \
      if (++failures <= 20) {                             \
        std::fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
        std::fprintf(stderr, __VA_ARGS__);                \
        std::fprintf(stderr, "\n");                       \
      }                                                   \
    }                                                     \
  } while (0)

struct Hit { int64_t end; int dist; int strand; };

// All end positions (inclusive) with distance <= K, both strands.
std::vector<Hit> oracle(const std::vector<uint8_t>& ref, const uint8_t* fwd, int L, int K) {
  std::vector<uint8_t> rc(L);
  for (int i = 0; i < L; ++i) rc[i] = fwd[L - 1 - i] < 4 ? 3 - fwd[L - 1 - i] : 4;
  std::vector<Hit> hits;
  std::vector<int> C(L + 1);
  for (int st = 0; st < 2; ++st) {
    const uint8_t* rd = st ? rc.data() : fwd;
    for (int i = 0; i <= L; ++i) C[i] = std::min(i, K + 1);
    int lact = std::min(K, L);
    for (size_t j = 0; j < ref.size(); ++j) {
      int diag = 0;  // D[0][j-1] = 0 (free start)
      int top = std::min(lact + 1, L);
      for (int i = 1; i <= top; ++i) {
        int old = C[i];
        int v = diag + sub_cost(rd[i - 1], ref[j]);
        if (C[i - 1] + 1 < v) v = C[i - 1] + 1;
        if (old + 1 < v) v = old + 1;
        C[i] = std::min(v, K + 1);
        diag = old;
      }
      lact = top;
      while (lact > 0 && C[lact] > K) --lact;
      if (lact == L) hits.push_back({static_cast<int64_t>(j), C[L], st});
    }
  }
  return hits;
}

// Best affine local score over the whole reference (the objective of
// affine_align with an unbounded band): alignments end with a match/mismatch
// and pay kClip per clipped read end.
int oracle_local(const std::vector<uint8_t>& ref, const uint8_t* fwd, int L) {
  const int NEG = -(1 << 20);
  std::vector<uint8_t> rc(L);
  for (int i = 0; i < L; ++i) rc[i] = fwd[L - 1 - i] < 4 ? 3 - fwd[L - 1 - i] : 4;
  std::vector<int> hp(L + 1), hc(L + 1), yp(L + 1), yc(L + 1);
  int best = NEG;
  for (int st = 0; st < 2; ++st) {
    const uint8_t* rd = st ? rc.data() : fwd;
    hp.assign(L + 1, NEG);
    yp.assign(L + 1, NEG);
    hp[0] = 0;
    for (size_t j = 0; j < ref.size(); ++j) {
      hc[0] = 0;
      yc[0] = NEG;
      int x = NEG;  // insertion state at (i - 1, j)
      for (int i = 1; i <= L; ++i) {
        const int start = i == 1 ? 0 : -kClip;
        const int m = std::max(hp[i - 1], start) +
                      (sub_cost(rd[i - 1], ref[j]) ? -kMismatch : kMatch);
        x = i > 1 ? std::max(hc[i - 1] - kGapOpen - kGapExt, x - kGapExt) : NEG;
        yc[i] = std::max(hp[i] - kGapOpen - kGapExt, yp[i] - kGapExt);
        hc[i] = std::max(m, std::max(x, yc[i]));
        best = std::max(best, m - (i < L ? kClip : 0));
      }
      std::swap(hp, hc);
      std::swap(yp, yc);
    }
  }
  return best;
}

// Best affine local score of `rd` (one orientation) against ref[j0, j1),
// the same recurrences as oracle_local; kNoSub-like -2^20 if the range is empty.
int local_one(const std::vector<uint8_t>& ref, const uint8_t* rd, int L, int64_t j0, int64_t j1) {
  const int NEG = -(1 << 20);
  std::vector<int> hp(L + 1, NEG), hc(L + 1), yp(L + 1, NEG), yc(L + 1);
  hp[0] = 0;
  int best = NEG;
  for (int64_t j = std::max<int64_t>(0, j0); j < j1 && j < static_cast<int64_t>(ref.size()); ++j) {
    hc[0] = 0;
    yc[0] = NEG;
    int x = NEG;
    for (int i = 1; i <= L; ++i) {
      const int start = i == 1 ? 0 : -kClip;
      const int m = std::max(hp[i - 1], start) + (sub_cost(rd[i - 1], ref[j]) ? -kMismatch : kMatch);
      x = i > 1 ? std::max(hc[i - 1] - kGapOpen - kGapExt, x - kGapExt) : NEG;
      yc[i] = std::max(hp[i] - kGapOpen - kGapExt, yp[i] - kGapExt);
      hc[i] = std::max(m, std::max(x, yc[i]));
      best = std::max(best, m - (i < L ? kClip : 0));
    }
    std::swap(hp, hc);
    std::swap(yp, yc);
  }
  return best;
}

// SUB: the best local score at a locus not overlapping [p, p + span) on
// `strand` (anything on the other strand; on the same strand, alignments
// lying wholly left or right of the interval).
int oracle_sub(const std::vector<uint8_t>& ref, const std::vector<uint8_t>& fwd, int strand, int64_t p,
               int64_t span) {
  const int L = static_cast<int>(fwd.size());
  std::vector<uint8_t> rc(L);
  for (int i = 0; i < L; ++i) rc[i] = fwd[L - 1 - i] < 4 ? 3 - fwd[L - 1 - i] : 4;
  const uint8_t* same = strand ? rc.data() : fwd.data();
  const uint8_t* other = strand ? fwd.data() : rc.data();
  const int64_t n = static_cast<int64_t>(ref.size());
  return std::max(local_one(ref, other, L, 0, n),
                  std::max(local_one(ref, same, L, 0, p), local_one(ref, same, L, p + span, n)));
}

// For every reference position j: the best affine local score of `rd`
// (aligned forward) among alignments whose first aligned base is j. Local DP
// on the reversed read against the reference read backwards (its end column
// is the start in forward coordinates; clip penalties are symmetric).
std::vector<int> oracle_starts(const std::vector<uint8_t>& ref, const uint8_t* rd, int L) {
  const int NEG = -(1 << 20);
  std::vector<int> best(ref.size(), NEG), hp(L + 1), hc(L + 1), yp(L + 1), yc(L + 1);
  hp.assign(L + 1, NEG);
  yp.assign(L + 1, NEG);
  hp[0] = 0;
  for (size_t jj = ref.size(); jj-- > 0;) {
    hc[0] = 0;
    yc[0] = NEG;
    int x = NEG;
    for (int i = 1; i <= L; ++i) {
      const uint8_t c = rd[L - i];
      const int start = i == 1 ? 0 : -kClip;
      const int m = std::max(hp[i - 1], start) + (sub_cost(c, ref[jj]) ? -kMismatch : kMatch);
      x = i > 1 ? std::max(hc[i - 1] - kGapOpen - kGapExt, x - kGapExt) : NEG;
      yc[i] = std::max(hp[i] - kGapOpen - kGapExt, yp[i] - kGapExt);
      hc[i] = std::max(m, std::max(x, yc[i]));
      best[jj] = std::max(best[jj], m - (i < L ? kClip : 0));
    }
    std::swap(hp, hc);
    std::swap(yp, yc);
  }
  return best;
}

// Best proper pair: opposite strands, reverse mate starting 0..D after the
// forward mate (sliding-window maximum).
int oracle_pair(const std::vector<uint8_t>& ref, const std::vector<uint8_t>& m1,
                const std::vector<uint8_t>& m2, int D) {
  auto rc = [](const std::vector<uint8_t>& v) {
    std::vector<uint8_t> o(v.size());
    for (size_t i = 0; i < v.size(); ++i) o[i] = v[v.size() - 1 - i] < 4 ? 3 - v[v.size() - 1 - i] : 4;
    return o;
  };
  const std::vector<uint8_t> r1 = rc(m1), r2 = rc(m2);
  const auto F1 = oracle_starts(ref, m1.data(), static_cast<int>(m1.size()));
  const auto R1 = oracle_starts(ref, r1.data(), static_cast<int>(r1.size()));
  const auto F2 = oracle_starts(ref, m2.data(), static_cast<int>(m2.size()));
  const auto R2 = oracle_starts(ref, r2.data(), static_cast<int>(r2.size()));
  const int n = static_cast<int>(ref.size());
  int best = INT32_MIN;
  for (int pass = 0; pass < 2; ++pass) {
    const std::vector<int>& F = pass ? F2 : F1;
    const std::vector<int>& R = pass ? R1 : R2;
    std::vector<int> dq;  // indices into R, decreasing values, window [f, f + D]
    size_t head = 0;
    int next = 0;
    for (int f = 0; f < n; ++f) {
      while (next < n && next <= f + D) {
        while (dq.size() > head && R[dq.back()] <= R[next]) dq.pop_back();
        dq.push_back(next++);
      }
      while (head < dq.size() && dq[head] < f) ++head;
      if (head < dq.size()) best = std::max(best, F[f] + R[dq[head]]);
    }
  }
  return best;
}

// The claims of an interval-output record, as certa check reads them.
check::Claim claim_of(const Placement& p, const std::vector<uint8_t>& read, int pair_dist = -1) {
  check::Claim c;
  c.read = read;
  c.mapped = p.mapped;
  auto aln = [](const Result& r) {
    check::Aln a;
    a.pos = r.ref_pos;
    a.strand = r.strand;
    a.cigar.assign(r.cigar, r.cigar + r.n_cigar);
    return a;
  };
  if (p.mapped) {
    c.aln = aln(p.r);
    c.as = p.r.score;
  }
  c.mapq = p.mapq;
  c.xl = p.xl == kNoSub ? check::kNone : p.xl;
  c.xu = p.xu;
  c.xq = p.xq;
  c.pair_xq = p.mapped && p.r.tier == kTierPR;
  if (p.xq > 0 && (!c.pair_xq || p.pr_xh)) c.xh = p.sub_hi;
  if (c.pair_xq) c.xs = p.r.sub_score;
  if (p.xl_sep) {
    c.has_alt = true;
    c.alt = aln(p.xl_r);
  }
  c.t = p.w.t;
  for (int st = 0; st < 2; ++st)
    for (int j = 0; j < p.w.n[st]; ++j) c.probes[st].push_back({p.w.off[st][j], p.w.end[st][j]});
  if (p.mapped && p.pw.t > 0) {
    c.pd = pair_dist;
    c.pt = p.pw.t;
    for (int st = 0; st < 2; ++st)
      for (int j = 0; j < p.pw.n[st]; ++j) c.pprobes[st].push_back({p.pw.off[st][j], p.pw.end[st][j]});
  }
  return c;
}

// A certified pair (r: both mates, tier PR; se: their single-end results)
// as certa map --intervals --witness writes it, through the checker's pair
// check. Honest claims must be accepted. Claims made false must not be:
// XS one below sub (the best proper pair differing in some mate, from the
// oracle) with XQ raised to what that margin gives, the pair witness
// dropped, D too small for the pair to be proper, XQ one above the pairing
// rule, a mate's alignment moved.
struct PrCheck {
  int pairs = 0, needed = 0, proven = 0, tampered = 0, caught = 0;
};
void check_pr(const check::Checker& ck, const Result* r, const Result* se, const std::vector<uint8_t>* m, int D,
              int sub, const char* what, size_t id, PrCheck& st) {
  check::Claim c[2];
  for (int x = 0; x < 2; ++x) {
    const Placement pl = pr_placement(r[x], r[1 - x], se[x], static_cast<int>(m[x].size()), 60, 60);
    c[x] = claim_of(pl, m[x], D);
  }
  check::Work w[2];
  check::Verdict v[2];
  ck.check_pair(c[0], c[1], &w[0], &w[1], &v[0], &v[1]);
  ++st.pairs;
  for (int x = 0; x < 2; ++x) {
    st.needed += w[x].needs_pair;
    st.proven += w[x].xs_checked;
    CHECK(v[x] == check::kAccepted, "%s %zu mate %d: checker says %s (XQ %d, q_se %d, XS %d, AS %d + %d)", what, id,
          x + 1, check::kVerdictNames[v[x]], c[x].xq, w[x].q_se, c[x].xs, c[0].as, c[1].as);
  }
  auto expect_reject = [&](check::Claim a, check::Claim b, const char* how) {
    check::Work wa, wb;
    check::Verdict va, vb;
    ck.check_pair(a, b, &wa, &wb, &va, &vb);
    ++st.tampered;
    const bool caught = va != check::kAccepted || vb != check::kAccepted;
    st.caught += caught;
    CHECK(caught, "%s %zu: false pair claim accepted (%s)", what, id, how);
  };
  const int R1 = c[0].as + c[1].as;
  if (sub > INT32_MIN / 2 && sub - 1 < c[0].xs) {
    check::Claim t[2] = {c[0], c[1]};
    int raised = 0;
    for (int x = 0; x < 2; ++x) {
      t[x].xs = sub - 1;
      const int q = std::max(w[x].q_se, std::min(mapq_margin(R1 - (sub - 1)), w[x].q_se + 40));
      if (q > w[x].q_se) {
        t[x].xq = q;
        t[x].mapq = 60;
        ++raised;
      }
    }
    if (raised) expect_reject(t[0], t[1], "XS = the best other pair - 1");  // also ties (XQ 0 honestly)
  }
  if (!w[0].needs_pair && !w[1].needs_pair) return;  // XS carries no other claim here
  {
    check::Claim t[2] = {c[0], c[1]};
    t[0].pt = t[1].pt = 0;
    expect_reject(t[0], t[1], "no pair witness");
  }
  {
    check::Claim t[2] = {c[0], c[1]};
    const check::Aln& f = t[0].aln.strand ? t[1].aln : t[0].aln;
    const check::Aln& rv = t[0].aln.strand ? t[0].aln : t[1].aln;
    t[0].pd = t[1].pd = static_cast<int>(rv.pos - f.pos) - 1;
    expect_reject(t[0], t[1], "D one below the pair's distance");
  }
  for (int x = 0; x < 2; ++x) {
    if (!w[x].needs_pair) continue;
    const int q = std::max(w[x].q_se, std::min(mapq_margin(R1 - c[x].xs), w[x].q_se + 40));
    if (q >= 60) continue;
    check::Claim t[2] = {c[0], c[1]};
    t[x].xq = q + 1;
    t[x].mapq = 60;
    expect_reject(t[0], t[1], "XQ one above the pairing rule");
  }
  {
    check::Claim t[2] = {c[0], c[1]};
    t[0].aln.pos += 1;
    expect_reject(t[0], t[1], "mate 1 moved by one base");
  }
}

// The best pair from per-start bests: forward mate starting at f, reverse
// mate starting at r in [f, f + D] (sliding-window maximum).
int pair_from_starts(const std::vector<int>& F, const std::vector<int>& R, int D) {
  const int n = static_cast<int>(F.size());
  int best = INT32_MIN;
  std::vector<int> dq;
  size_t head = 0;
  int next = 0;
  for (int f = 0; f < n; ++f) {
    while (next < n && next <= f + D) {
      while (dq.size() > head && R[dq.back()] <= R[next]) dq.pop_back();
      dq.push_back(next++);
    }
    while (head < dq.size() && dq[head] < f) ++head;
    if (head < dq.size()) best = std::max(best, F[f] + R[dq[head]]);
  }
  return best;
}

// Per-start bests of `rd` over alignments that do not overlap [p, p + span):
// the oracle on the reference left of it and right of it.
std::vector<int> starts_outside(const std::vector<uint8_t>& ref, const uint8_t* rd, int L, int64_t p, int64_t span) {
  std::vector<int> out(ref.size(), -(1 << 20));
  const std::vector<uint8_t> left(ref.begin(), ref.begin() + std::max<int64_t>(0, p));
  const std::vector<uint8_t> right(ref.begin() + std::min<int64_t>(static_cast<int64_t>(ref.size()), p + span), ref.end());
  const std::vector<int> a = oracle_starts(left, rd, L), b = oracle_starts(right, rd, L);
  for (size_t j = 0; j < a.size(); ++j) out[j] = a[j];
  for (size_t j = 0; j < b.size(); ++j) out[ref.size() - right.size() + j] = b[j];
  return out;
}

// SUB of a pair: the best proper pair in which some mate does not overlap
// the reported one (a1 for m1, a2 for m2; strand 1 = reverse complement).
// only = 0 or 1: the best in which that mate (m1 or m2) does not overlap.
int oracle_pair_sub(const std::vector<uint8_t>& ref, const std::vector<uint8_t>& m1, const std::vector<uint8_t>& m2,
                    int D, const Result& a1, const Result& a2, int only = -1) {
  auto rc = [](const std::vector<uint8_t>& v) {
    std::vector<uint8_t> o(v.size());
    for (size_t i = 0; i < v.size(); ++i) o[i] = v[v.size() - 1 - i] < 4 ? 3 - v[v.size() - 1 - i] : 4;
    return o;
  };
  auto span = [](const Result& a) {
    int64_t n = 0;
    for (int c = 0; c < a.n_cigar; ++c)
      if ((a.cigar[c] & 0xF) == kOpM || (a.cigar[c] & 0xF) == kOpD) n += a.cigar[c] >> 4;
    return n;
  };
  const std::vector<uint8_t> seq[2][2] = {{m1, rc(m1)}, {m2, rc(m2)}};  // [mate][strand]
  const Result* rep[2] = {&a1, &a2};
  std::vector<int> full[2][2], other[2][2];
  for (int m = 0; m < 2; ++m)
    for (int st = 0; st < 2; ++st) {
      const int L = static_cast<int>(seq[m][st].size());
      full[m][st] = oracle_starts(ref, seq[m][st].data(), L);
      other[m][st] = st == rep[m]->strand
                         ? starts_outside(ref, seq[m][st].data(), L, rep[m]->ref_pos, span(*rep[m]))
                         : full[m][st];
    }
  int best = INT32_MIN;
  for (int f = 0; f < 2; ++f) {  // f: the forward mate; 1 - f the reverse one
    const int r = 1 - f;
    if (only != r) best = std::max(best, pair_from_starts(other[f][0], full[r][1], D));  // mate f elsewhere
    if (only != f) best = std::max(best, pair_from_starts(full[f][0], other[r][1], D));  // mate r elsewhere
  }
  return best;
}

// The best proper pair whose mates do not both start where a1 and a2 do (on
// their strands): every pair a search can find other than the reported one.
int oracle_pair_other_start(const std::vector<uint8_t>& ref, const std::vector<uint8_t>& m1,
                            const std::vector<uint8_t>& m2, int D, const Result& a1, const Result& a2) {
  auto rc = [](const std::vector<uint8_t>& v) {
    std::vector<uint8_t> o(v.size());
    for (size_t i = 0; i < v.size(); ++i) o[i] = v[v.size() - 1 - i] < 4 ? 3 - v[v.size() - 1 - i] : 4;
    return o;
  };
  const std::vector<uint8_t> seq[2][2] = {{m1, rc(m1)}, {m2, rc(m2)}};  // [mate][strand]
  const Result* rep[2] = {&a1, &a2};
  std::vector<int> full[2][2], other[2][2];
  for (int m = 0; m < 2; ++m)
    for (int st = 0; st < 2; ++st) {
      full[m][st] = oracle_starts(ref, seq[m][st].data(), static_cast<int>(seq[m][st].size()));
      other[m][st] = full[m][st];
      if (st == rep[m]->strand) other[m][st][rep[m]->ref_pos] = -(1 << 20);
    }
  int best = INT32_MIN;
  for (int f = 0; f < 2; ++f) {
    const int r = 1 - f;
    best = std::max(best, pair_from_starts(other[f][0], full[r][1], D));
    best = std::max(best, pair_from_starts(full[f][0], other[r][1], D));
  }
  return best;
}

// Affine score of a reported alignment, clip penalties included.
int rescore_affine(const IndexView& ix, const Result& r, const std::vector<uint8_t>& fwd) {
  const int L = static_cast<int>(fwd.size());
  std::vector<uint8_t> rd(fwd);
  if (r.strand)
    for (int i = 0; i < L; ++i) rd[i] = fwd[L - 1 - i] < 4 ? 3 - fwd[L - 1 - i] : 4;
  int64_t j = r.ref_pos;
  int i = 0, sc = 0;
  for (int c = 0; c < r.n_cigar; ++c) {
    const int len = static_cast<int>(r.cigar[c] >> 4);
    switch (r.cigar[c] & 0xF) {
      case kOpS: sc -= kClip; i += len; break;
      case kOpI: sc -= kGapOpen + kGapExt * len; i += len; break;
      case kOpD: sc -= kGapOpen + kGapExt * len; j += len; break;
      default:
        for (int x = 0; x < len; ++x) sc += sub_cost(rd[i++], ref_at(ix, j++)) ? -kMismatch : kMatch;
    }
  }
  return i == L ? sc : -100000;
}

uint8_t rand_base(std::mt19937_64& g) { return static_cast<uint8_t>(g() % 4); }

std::vector<uint8_t> random_seq(std::mt19937_64& g, size_t n) {
  std::vector<uint8_t> s(n);
  for (auto& c : s) c = rand_base(g);
  return s;
}

void mutate(std::mt19937_64& g, std::vector<uint8_t>& s, int edits) {
  for (int e = 0; e < edits && !s.empty(); ++e) {
    size_t p = g() % s.size();
    switch (g() % 3) {
      case 0: s[p] = static_cast<uint8_t>((s[p] + 1 + g() % 3) % 4); break;
      case 1: s.insert(s.begin() + p, rand_base(g)); break;
      default: s.erase(s.begin() + p); break;
    }
  }
}

// Reference with the structures that stress a certificate: diverged copies
// of a segment, an exact duplicate across contigs, a tandem repeat, N runs.
Reference make_reference(std::mt19937_64& g) {
  std::vector<uint8_t> c1 = random_seq(g, 90000), c2 = random_seq(g, 40000);
  std::vector<uint8_t> seg = random_seq(g, 2000);
  for (int copy = 0; copy < 3; ++copy) {
    std::vector<uint8_t> m = seg;
    mutate(g, m, 3 + copy * 2);  // near-identical copies
    std::copy(m.begin(), m.end(), c1.begin() + 10000 + copy * 20000);
  }
  std::copy(seg.begin(), seg.end(), c2.begin() + 5000);  // exact duplicate
  std::vector<uint8_t> unit = random_seq(g, 37);
  for (int r = 0; r < 30; ++r)
    std::copy(unit.begin(), unit.end(), c1.begin() + 75000 + r * 37);
  std::fill(c1.begin() + 60000, c1.begin() + 60100, 4);  // N run
  // High-copy exact repeat (Alu-like): 40 copies in chr1, 10 in chr2, with a
  // few diverged copies, so budgets overflow and tier SR is exercised.
  std::vector<uint8_t> elem = random_seq(g, 300);
  for (int r = 0; r < 40; ++r) {
    std::vector<uint8_t> e = elem;
    if (r % 7 == 3) mutate(g, e, 2);
    e.resize(300, 0);  // a deletion may have shortened it
    std::copy(e.begin(), e.end(), c1.begin() + 60200 + r * 350);
  }
  for (int r = 0; r < 10; ++r)
    std::copy(elem.begin(), elem.end(), c2.begin() + 20000 + r * 350);
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  const std::vector<uint8_t>* cs[2] = {&c1, &c2};
  for (int c = 0; c < 2; ++c) {
    ref.names.push_back("chr" + std::to_string(c + 1));
    ref.offsets.push_back(ref.seq.owned.size());
    ref.lengths.push_back(cs[c]->size());
    ref.seq.owned.insert(ref.seq.owned.end(), cs[c]->begin(), cs[c]->end());
    ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  }
  return ref;
}

int rescore(const IndexView& ix, const Result& r, const std::vector<uint8_t>& fwd) {
  const int L = static_cast<int>(fwd.size());
  std::vector<uint8_t> rd(fwd);
  if (r.strand)
    for (int i = 0; i < L; ++i) rd[i] = fwd[L - 1 - i] < 4 ? 3 - fwd[L - 1 - i] : 4;
  int64_t j = r.ref_pos;
  int i = 0, d = 0;
  for (int c = 0; c < r.n_cigar; ++c) {
    uint32_t len = r.cigar[c] >> 4, op = r.cigar[c] & 0xF;
    for (uint32_t x = 0; x < len; ++x) {
      if (op == kOpM) d += sub_cost(rd[i++], ref_at(ix, j++));
      else if (op == kOpI) { ++i; ++d; }
      else if (op == kOpS) { ++i; }  // soft clip: read base, no cost
      else { ++j; ++d; }
    }
  }
  return i == L ? d : -1000;
}

// MappedFastq's parallel boundary scan must give the serial scan's batches.
// Random FASTQ files with LF or CRLF line ends, rare blank lines and stray
// '\r' between records, rare empty reads, varying lengths and sometimes no
// final newline are read in batches of several sizes on 1 thread (serial
// scan) and on several; batches and records must match the written records.
void test_fastq_scan(std::mt19937_64& g) {
  const std::string path = "test_certa." + std::to_string(getpid()) + ".tmp.fq";
  int files = 0, batches = 0;
  for (int shape = 0; shape < 6; ++shape) {
    std::vector<FastqRecord> truth;
    std::string text;
    const bool crlf = shape == 1 || shape == 4;
    const char* eol = crlf ? "\r\n" : "\n";
    const int nrec = 20000 + static_cast<int>(g() % 5000);
    for (int i = 0; i < nrec; ++i) {
      if (shape >= 2 && g() % 700 == 0) text += g() % 2 ? "\n" : "\r\n";  // blank line
      if (shape >= 3 && g() % 900 == 0) text += "\r";                    // stray '\r' before '@'
      FastqRecord r;
      r.name = "r" + std::to_string(i) + (g() % 3 == 0 ? "/1" : "");
      int len = shape == 0 ? 150 : 50 + static_cast<int>(g() % 260);
      if (shape >= 3 && g() % 1000 == 0) len = 0;  // an empty read: empty lines inside a record
      for (int j = 0; j < len; ++j) r.seq += "ACGTN"[g() % 5];
      for (int j = 0; j < len; ++j) r.qual += static_cast<char>('!' + g() % 40);
      text += "@" + r.name + (g() % 2 ? " comment x" : "") + eol + r.seq + eol + "+" + eol + r.qual;
      if (i + 1 < nrec || shape != 5) text += eol;  // shape 5: no final newline
      truth.push_back(r);
    }
    std::FILE* f = std::fopen(path.c_str(), "wb");
    std::fwrite(text.data(), 1, text.size(), f);
    std::fclose(f);
    ++files;
    for (size_t max_records : {size_t(1), size_t(7), size_t(1000), size_t(3333), size_t(9000)}) {
      if (max_records == 1 && shape > 1) continue;  // slow and covered by the others
      for (int threads : {1, 3, 8}) {
        MappedFastq mf(path);
        std::vector<FastqRecord> out;
        size_t got = 0;
        bool ok = true;
        std::string err;
        try {
          for (size_t n; ok && (n = mf.next_batch(out, max_records, threads)) > 0;) {
            ++batches;
            ok = n == out.size() && (n == max_records || got + n == truth.size());
            for (size_t i = 0; ok && i < n; ++i) {
              const FastqRecord& t = truth[got + i];
              ok = out[i].name == t.name && out[i].seq == t.seq && out[i].qual == t.qual;
            }
            got += n;
          }
        } catch (const std::exception& e) {
          ok = false;
          err = e.what();
        }
        CHECK(ok && got == truth.size(), "FASTQ scan shape %d, batch %zu, %d threads: records differ (%zu of %zu read) %s",
              shape, max_records, threads, got, truth.size(), err.c_str());
      }
    }
  }
  std::remove(path.c_str());
  std::fprintf(stderr, "FASTQ batches: %d files, %d batches identical on 1, 3 and 8 threads\n", files, batches);
}

// Mate names: /1 and /2 go only when the rest agrees.
void test_mate_suffix() {
  const char* const cases[][4] = {{"r7/1", "r7/2", "r7", "r7"},       {"r7", "r7", "r7", "r7"},
                                  {"r7/1", "r8/2", "r7/1", "r8/2"},   {"r7/2", "r7/1", "r7/2", "r7/1"},
                                  {"r7/1", "r7/1", "r7/1", "r7/1"},   {"/1", "/2", "/1", "/2"},
                                  {"a/1/1", "a/1/2", "a/1", "a/1"},   {"r7/1", "r77/2", "r7/1", "r77/2"}};
  for (const auto& c : cases) {
    std::string a = c[0], b = c[1];
    strip_mate_suffix(a, b);
    CHECK(a == c[2] && b == c[3], "mate names %s %s became %s %s", c[0], c[1], a.c_str(), b.c_str());
  }
}

// --iv-mapq (interval.h iv_mapq): point writes the point estimate, cons
// writes XQ, and cert writes XQ for tiers R, IV and MR only.
void test_iv_mapq() {
  for (int t = kTierS0; t <= kTierBM; ++t) {
    Placement p;
    p.r.tier = static_cast<uint8_t>(t);
    p.mapq = 60;
    p.xq = 7;
    const bool uncertified = t == kTierR || t == kTierIV || t == kTierMR;
    CHECK(iv_mapq(p, IvMapq::kPoint) == 60, "--iv-mapq point, tier %d: MAPQ %d", t, iv_mapq(p, IvMapq::kPoint));
    CHECK(iv_mapq(p, IvMapq::kCons) == 7, "--iv-mapq cons, tier %d: MAPQ %d", t, iv_mapq(p, IvMapq::kCons));
    CHECK(iv_mapq(p, IvMapq::kCert) == (uncertified ? 7 : 60), "--iv-mapq cert, tier %d: MAPQ %d", t,
          iv_mapq(p, IvMapq::kCert));
  }
}

// A PR mate's MAPQ (interval.h pr_mapq): BWA-MEM's pairing rule over a
// direct reading, with q_pe from the best other pair found or the unpaired
// alternative (the point estimate), or from S2 (bound, the fitted MAPQs').
void test_pr_mapq() {
  int checked = 0;
  for (int q_se : {0, 5, 19, 20, 25, 60})
    for (int found : {static_cast<int>(kNoSub), 250, 292, 295, 297, 300, 302})
      for (int s2 : {250, 292, 297, 300, 302})
        for (int un : {200, 285, 295, 302})
          for (int nb : {1, 2}) {
            if (found != kNoSub && found > s2) continue;  // a pair found is one S2 bounds
            Result r{}, m{};
            r.tier = m.tier = kTierPR;
            r.score = 151;
            m.score = 151;  // the pair: 302
            r.sub_score = static_cast<int16_t>(s2);
            r.sub_found = static_cast<int16_t>(found);
            r.n_best = static_cast<uint16_t>(nb);
            auto rule = [&](int q_pe) { return q_pe > q_se ? std::min(q_pe, q_se + 40) : q_se; };
            const int subo = std::max(found, un);
            const int want_point = rule(subo >= 302 ? 0 : std::min(60, static_cast<int>(6.02 * (302 - subo) + 0.499)));
            const int want_bound = rule(nb == 1 ? std::min(60, static_cast<int>(6.02 * (302 - s2) + 0.499)) : 0);
            CHECK(pr_mapq(r, m, q_se, un, false) == want_point,
                  "pr_mapq point: q_se %d found %d S2 %d un %d: %d, not %d", q_se, found, s2, un,
                  pr_mapq(r, m, q_se, un, false), want_point);
            CHECK(pr_mapq(r, m, q_se, un, true) == want_bound, "pr_mapq bound: q_se %d S2 %d XB %d: %d, not %d", q_se,
                  s2, nb, pr_mapq(r, m, q_se, un, true), want_bound);
            ++checked;
          }
  // No other pair found and every mate at its single-end best: the pair
  // margin over the unpaired alternative is 17, so q_pe is 60.
  Result r{}, m{};
  r.tier = m.tier = kTierPR;
  r.score = m.score = 151;
  r.sub_score = 297;
  r.sub_found = kNoSub;
  r.n_best = 1;
  CHECK(pr_mapq(r, m, 0, 302 - kPenUnpaired, false) == 40 && pr_mapq(r, m, 20, 302 - kPenUnpaired, false) == 60 &&
            pr_mapq(r, m, 20, 302 - kPenUnpaired, true) == 30,
        "pr_mapq: a repeat mate with a unique partner");
  // The unpaired alternative: a certified single-end result counts where it
  // beats the pair's alignment of that mate; an uncertified one never.
  Result se{}, sm{};
  r.score = 140;
  m.score = 151;
  for (int c0 : {0, 1, 2})
    for (int c1 : {0, 1, 2})
      for (int s0 : {120, 140, 150})
        for (int s1 : {151, 130}) {
          se.certified = static_cast<uint8_t>(c0);
          sm.certified = static_cast<uint8_t>(c1);
          se.score = static_cast<int16_t>(s0);
          sm.score = static_cast<int16_t>(s1);
          const int want = (c0 == 1 ? std::max(140, s0) : 140) + (c1 == 1 ? std::max(151, s1) : 151) - kPenUnpaired;
          CHECK(pr_unpaired(r, m, se, sm) == want, "pr_unpaired: certified %d/%d scores %d/%d: %d, not %d", c0, c1, s0,
                s1, pr_unpaired(r, m, se, sm), want);
        }
  std::fprintf(stderr, "pr_mapq: %d cases against the pairing rule\n", checked);
}

// Tier R's seed votes (RepeatParams::vote_occ). A family of 60 copies of a
// 300-bp element, each with its own substitutions at 5 % of the sites, so
// most q-mers occur more than tau times and tier R's parts grow long. A read
// from a copy carries the consensus base at most of that copy's own sites
// (as a haplotype whose alleles match the other copies) and 2 more
// substitutions: at its copy most parts hold a difference, while the other
// copies match the read longest from a part's start, so the sampled copies
// miss the read's copy. With votes, every bound stays sound (lo <= OPT <=
// hi, exact => lo = OPT, the CIGAR rescores to lo), lo never falls and hi
// only follows it, and lo reaches OPT on more reads.
void test_tier_r_votes(std::mt19937_64& g) {
  std::vector<uint8_t> c1 = random_seq(g, 60000);
  const std::vector<uint8_t> elem = random_seq(g, 300);
  std::vector<int64_t> copy_at;
  std::vector<std::vector<int>> own;  // each copy's own sites
  for (int r = 0; r < 60; ++r) {
    std::vector<uint8_t> e = elem;
    own.emplace_back();
    for (int p = 0; p < 300; ++p)
      if (g() % 20 == 0) {
        e[p] = static_cast<uint8_t>((e[p] + 1 + g() % 3) % 4);
        own.back().push_back(p);
      }
    std::copy(e.begin(), e.end(), c1.begin() + 8000 + r * 700);
    copy_at.push_back(8000 + r * 700);
  }
  // A short-period tandem repeat (6-bp unit, 80 copies): its q-mers vote for
  // diagonals 6 apart, which must still be split into groups that fit a band.
  const std::vector<uint8_t> unit = random_seq(g, 6);
  for (int r = 0; r < 80; ++r) std::copy(unit.begin(), unit.end(), c1.begin() + 52000 + r * 6);
  for (int e = 0; e < 3; ++e) c1[52000 + g() % 480] = rand_base(g);
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  ref.names.push_back("chr1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c1.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  const auto& R = ref.seq.owned;
  RepeatParams off;  // interval mode's tier R, with a small tau so that parts grow
  off.tau = 8;
  off.sub_margin = 20;
  off.fallback_samples = 8;
  off.lb_chains = 8;
  RepeatParams on = off;
  on.vote_occ = 256;
  on.vote_top = 8;
  std::unique_ptr<Workspace> ws(new Workspace);
  RepeatScratch sc;
  int n = 0, opt_off = 0, opt_on = 0, raised = 0, exact_off = 0, exact_on = 0;
  for (int k = 0; k < 180; ++k) {
    const int L = 150;
    std::vector<uint8_t> s;
    if (k < 160) {
      const size_t cp = g() % copy_at.size();
      const int off0 = static_cast<int>(g() % 140);
      const int64_t start = static_cast<int64_t>(ref.offsets[0]) + copy_at[cp] + off0;
      s.assign(R.begin() + start, R.begin() + start + L);
      for (int p : own[cp])
        if (p >= off0 && p < off0 + L && g() % 10 < 7) s[p - off0] = elem[p];
    } else {  // from the tandem repeat
      const int64_t start = static_cast<int64_t>(ref.offsets[0]) + 52000 + static_cast<int64_t>(g() % 330);
      s.assign(R.begin() + start, R.begin() + start + L);
    }
    for (int e = 0; e < 2; ++e) {
      const size_t p = g() % s.size();
      s[p] = static_cast<uint8_t>((s[p] + 1 + g() % 3) % 4);
    }
    if (g() % 2) {
      std::vector<uint8_t> rc(L);
      for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
      s.swap(rc);
    }
    const RepeatOut a = repeat_tier(view, off, s.data(), L, *ws, sc);
    const RepeatOut b = repeat_tier(view, on, s.data(), L, *ws, sc);
    if (!a.claim || !b.claim) continue;
    const int opt = oracle_local(R, s.data(), L);
    ++n;
    for (const RepeatOut* o : {&a, &b}) {
      CHECK(o->lo == kNoSub || (o->lo <= opt && opt <= o->hi), "votes read %d: OPT %d outside [%d, %d]", k, opt, o->lo,
            o->hi);
      CHECK(!o->exact || o->lo == opt, "votes read %d: exact %d but OPT %d", k, o->lo, opt);
      CHECK(o->lo == kNoSub || (o->has_aln && rescore_affine(view, o->aln, s) == o->lo),
            "votes read %d: lo %d without a CIGAR that scores it", k, o->lo);
      CHECK(o->sub_hi <= o->hi && (o->sub_lo == kNoSub || o->sub_lo <= o->sub_hi),
            "votes read %d: SUB interval [%d, %d], hi %d", k, o->sub_lo, o->sub_hi, o->hi);
    }
    CHECK(b.lo >= a.lo && b.hi == std::max(b.lo, a.hi), "votes read %d: votes give [%d, %d], without [%d, %d]", k,
          b.lo, b.hi, a.lo, a.hi);
    CHECK(b.nparts == a.nparts && b.nocc == a.nocc, "votes read %d: the parts changed", k);
    opt_off += a.lo == opt;
    opt_on += b.lo == opt;
    raised += b.lo > a.lo;
    exact_off += a.exact;
    exact_on += b.exact;
  }
  CHECK(n >= 170, "votes: only %d reads claimed", n);
  // 178-180 of 180 on seeds 20260927, 1, 2 and 13 (139-164 without votes);
  // votes for a q-mer's first hit only, or for the weakest groups, give 139-169.
  CHECK(opt_on > opt_off && opt_on * 100 >= 97 * n, "votes: lo = OPT on %d of %d reads with votes, %d without",
        opt_on, n, opt_off);
  std::fprintf(stderr, "tier R votes: %d diverged-copy and tandem reads; lo = OPT on %d with votes, %d without (%d raised); "
                       "exact %d / %d\n", n, opt_on, opt_off, raised, exact_on, exact_off);
}

// Tier R's wide band (RepeatParams::wide). Reads with an insertion or a
// deletion of 9-40 bases at least 30 bases from either end.
// - From a 400-bp element with 20 identical copies, no part is rare, so no
//   chain spans the indel. The two sides lie on diagonals 9-40 apart, more
//   than a sampled copy's band (+-8) or a vote group (+-16) holds, so without
//   the wide band tier R's best alignment clips one side whenever they are
//   more than 16 apart. With it lo reaches OPT, through the indel.
// - From unique sequence, the chains of rare parts already span the indel.
// Every read's bounds stay sound, hi is max(lo, hi without it), the parts are
// the same, and every read the wide band raises has the indel in its CIGAR.
void test_tier_r_wide(std::mt19937_64& g) {
  std::vector<uint8_t> c1 = random_seq(g, 60000);
  const std::vector<uint8_t> elem = random_seq(g, 400);
  for (int r = 0; r < 20; ++r) std::copy(elem.begin(), elem.end(), c1.begin() + 20000 + r * 1000);
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  ref.names.push_back("chr1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c1.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  const auto& R = ref.seq.owned;
  RepeatParams off;  // interval mode's tier R, votes on, as certa map --intervals
  off.tau = 8;
  off.sub_margin = 20;
  off.fallback_samples = 8;
  off.lb_chains = 8;
  off.vote_occ = 256;
  off.vote_top = 8;
  RepeatParams on = off;
  on.wide = 1;
  std::unique_ptr<Workspace> ws(new Workspace);
  RepeatScratch sc;
  int n = 0, nrep = 0, opt_off = 0, opt_on = 0, raised = 0, raised_indel = 0;
  for (int k = 0; k < 160; ++k) {
    const int L = 150, m = 9 + static_cast<int>(g() % 32);
    const bool ins = g() % 2, rep = k >= 40;
    const int p = 30 + static_cast<int>(g() % (L - 60 - m));
    // In the element: the read and the bases it skips lie in one copy.
    const int64_t start = static_cast<int64_t>(ref.offsets[0]) +
                          (rep ? 20000 + 1000 * static_cast<int64_t>(g() % 20) + static_cast<int64_t>(g() % (400 - L - m))
                               : 1000 + static_cast<int64_t>(g() % 15000));
    std::vector<uint8_t> s(R.begin() + start, R.begin() + start + p);
    if (ins) {
      for (int i = 0; i < m; ++i) s.push_back(rand_base(g));
      s.insert(s.end(), R.begin() + start + p, R.begin() + start + L - m);
    } else {
      s.insert(s.end(), R.begin() + start + p + m, R.begin() + start + L + m);
    }
    if (g() % 2) {
      std::vector<uint8_t> rc(L);
      for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
      s.swap(rc);
    }
    const RepeatOut a = repeat_tier(view, off, s.data(), L, *ws, sc);
    const RepeatOut b = repeat_tier(view, on, s.data(), L, *ws, sc);
    if (!a.claim || !b.claim) continue;
    const int opt = oracle_local(R, s.data(), L);
    ++n;
    for (const RepeatOut* o : {&a, &b}) {
      CHECK(o->lo == kNoSub || (o->lo <= opt && opt <= o->hi), "wide read %d: OPT %d outside [%d, %d]", k, opt, o->lo,
            o->hi);
      CHECK(!o->exact || o->lo == opt, "wide read %d: exact %d but OPT %d", k, o->lo, opt);
      CHECK(o->lo == kNoSub || (o->has_aln && rescore_affine(view, o->aln, s) == o->lo),
            "wide read %d: lo %d without a CIGAR that scores it", k, o->lo);
    }
    CHECK(b.lo >= a.lo && b.hi == std::max(b.lo, a.hi), "wide read %d: the wide band gives [%d, %d], without [%d, %d]",
          k, b.lo, b.hi, a.lo, a.hi);
    CHECK(b.nparts == a.nparts && b.nocc == a.nocc, "wide read %d: the parts changed", k);
    if (b.lo > a.lo) {
      bool gap = false;
      for (int i = 0; b.has_aln && i < b.aln.n_cigar; ++i) {
        const uint32_t op = b.aln.cigar[i] & 0xF;
        gap |= (op == kOpI || op == kOpD) && static_cast<int>(b.aln.cigar[i] >> 4) >= 9;
      }
      ++raised;
      raised_indel += gap;
    }
    if (!rep) continue;
    ++nrep;
    opt_off += a.lo == opt;
    opt_on += b.lo == opt;
  }
  CHECK(n >= 155 && nrep >= 115, "wide: only %d reads claimed (%d from the element)", n, nrep);
  // Without the wide band, about the reads whose indel is at most 16 bases.
  CHECK(opt_on * 100 >= 95 * nrep && opt_on > opt_off && raised_indel == raised,
        "wide: lo = OPT on %d of %d element reads with the wide band, %d without; %d raised, %d through the indel",
        opt_on, nrep, opt_off, raised, raised_indel);
  std::fprintf(stderr, "tier R wide band: %d reads with a 9-40 bp indel (%d in a 20-copy element); lo = OPT on %d of "
                       "those with it, %d without; %d raised, all through the indel\n", n, nrep, opt_on, opt_off, raised);
}

// The pair stage's use of tier R's alternatives (RepeatOut::alt, place_pair).
// Mate x is a 90-bp piece P of an element plus 60 bases Q of its own. Copy A
// of P is followed by other bases, so x aligns there 90M60S (85); copy B has
// one substitution in P and is followed by Q's first 15 bases, so x scores
// best there (105 aligned with one mismatch, one clip: 95). Mate y lies on
// the reverse strand 300 bp after copy A. Without the local rescue, the
// window search around y (exhaustive above about L - 54) misses x at A, so
// without the alternatives x stays at B; with them, the pair (A, y) scores
// 85 + 150 = 235 against the unpaired 95 + 150 - 17 = 228, and x moves to A
// as MR, with XQ 0 and MAPQ at most 40.
void test_pair_alts(std::mt19937_64& g) {
  std::vector<uint8_t> c1 = random_seq(g, 60000);
  const std::vector<uint8_t> P = random_seq(g, 90), Q = random_seq(g, 60);
  const int64_t A = 10000, B = 40000;
  std::copy(P.begin(), P.end(), c1.begin() + A);
  for (int i = 0; i < 8; ++i) c1[A + 90 + i] = static_cast<uint8_t>((Q[i] + 1) % 4);  // no extension past P
  std::vector<uint8_t> P2 = P;
  P2[45] = static_cast<uint8_t>((P2[45] + 1) % 4);
  std::copy(P2.begin(), P2.end(), c1.begin() + B);
  std::copy(Q.begin(), Q.begin() + 15, c1.begin() + B + 90);
  for (int i = 0; i < 8; ++i) c1[B + 105 + i] = static_cast<uint8_t>((Q[15 + i] + 1) % 4);
  // Both mates in repeats: x2 = P3 + Q3 is best at B2 (95: P3 with one
  // substitution, then Q3's first 10 bases) and aligns 95M55S at A2 (90);
  // y2's forward image U + S is best at D (95: U's last 10 bases, then S with
  // one substitution) and aligns 55S95M at A2 + 355 (90). Only the two
  // alternatives make a proper pair: 180 against 95 + 95 - 17 = 173.
  const std::vector<uint8_t> P3 = random_seq(g, 95), Q3 = random_seq(g, 55), U = random_seq(g, 55),
                             S = random_seq(g, 95);
  const int64_t A2 = 15000, B2 = 45000, D = 50000;
  std::copy(P3.begin(), P3.end(), c1.begin() + A2);
  for (int i = 0; i < 8; ++i) c1[A2 + 95 + i] = static_cast<uint8_t>((Q3[i] + 1) % 4);
  std::copy(S.begin(), S.end(), c1.begin() + A2 + 355);
  for (int i = 0; i < 8; ++i) c1[A2 + 354 - i] = static_cast<uint8_t>((U[54 - i] + 1) % 4);
  std::vector<uint8_t> P4 = P3, S2 = S;
  P4[47] = static_cast<uint8_t>((P4[47] + 1) % 4);
  S2[47] = static_cast<uint8_t>((S2[47] + 1) % 4);
  std::copy(P4.begin(), P4.end(), c1.begin() + B2);
  std::copy(Q3.begin(), Q3.begin() + 10, c1.begin() + B2 + 95);
  for (int i = 0; i < 8; ++i) c1[B2 + 105 + i] = static_cast<uint8_t>((Q3[10 + i] + 1) % 4);
  std::copy(U.begin() + 45, U.end(), c1.begin() + D);
  std::copy(S2.begin(), S2.end(), c1.begin() + D + 10);
  for (int i = 0; i < 8; ++i) c1[D - 1 - i] = static_cast<uint8_t>((U[44 - i] + 1) % 4);
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  ref.names.push_back("chr1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c1.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  const int64_t off = static_cast<int64_t>(ref.offsets[0]);
  const auto& R = ref.seq.owned;
  std::vector<uint8_t> x(P);
  x.insert(x.end(), Q.begin(), Q.end());
  std::vector<uint8_t> y(R.begin() + off + A + 300, R.begin() + off + A + 450);
  std::reverse(y.begin(), y.end());
  for (auto& c : y) c = static_cast<uint8_t>(3 - c);
  RepeatParams rp;  // as certa map --intervals
  rp.tau = 256;
  rp.sub_margin = 20;
  rp.fallback_samples = 8;
  rp.lb_chains = 8;
  rp.vote_occ = 256;
  rp.vote_top = 8;
  rp.wide = 1;
  std::unique_ptr<Workspace> ws(new Workspace);
  RepeatScratch sc;
  const RepeatOut ivx = repeat_tier(view, rp, x.data(), 150, *ws, sc);
  const RepeatOut ivy = repeat_tier(view, rp, y.data(), 150, *ws, sc);
  CHECK(ivx.has_aln && ivx.lo == 95 && ivx.aln.ref_pos == off + B && ivx.aln.strand == 0,
        "pair alternatives: x's best is %d at %lld (strand %d), not 95 at copy B", ivx.lo,
        static_cast<long long>(ivx.aln.ref_pos - off), ivx.aln.strand);
  bool alt_a = false;
  for (int k = 0; k < ivx.n_alt; ++k) {
    CHECK(ivx.alt[k].score >= kRepAltMin && ivx.alt[k].score > ivx.lo - kRepAltDrop && ivx.alt[k].B <= BMAX &&
              (k == 0 || ivx.alt[k].score <= ivx.alt[k - 1].score),
          "pair alternatives: alternative %d scores %d (lo %d, B %d)", k, ivx.alt[k].score, ivx.lo, ivx.alt[k].B);
    alt_a |= ivx.alt[k].score == 85 && ivx.alt[k].strand == 0 && ivx.alt[k].lo <= off + A &&
             off + A < ivx.alt[k].lo + ivx.alt[k].B;
  }
  CHECK(alt_a, "pair alternatives: copy A (85) is not among x's %d alternatives", ivx.n_alt);
  CHECK(ivy.has_aln && ivy.exact && ivy.lo == 150 && ivy.aln.ref_pos == off + A + 300 && ivy.aln.strand == 1,
        "pair alternatives: y not placed exactly at A + 300");
  Placement se[2] = {place_single(Result(), 0, &ivx, 150), place_single(Result(), 0, &ivy, 150)};
  const uint8_t* cp[2] = {x.data(), y.data()};
  const int Ls[2] = {150, 150};
  PairScratch psc;
  auto contig_of = [&](int64_t pos) { return ref.contig_of(pos); };
  RepeatOut ivx0 = ivx;
  ivx0.n_alt = 0;
  const RepeatOut* without[2] = {&ivx0, &ivy};
  Placement o0[2];
  const bool p0 = place_pair(view, 850, 12, se, without, cp, Ls, psc, contig_of, o0);
  CHECK(!p0 && o0[0].r.ref_pos == off + B, "pair alternatives: without them x is paired (%d) or moved to %lld", p0,
        static_cast<long long>(o0[0].r.ref_pos - off));
  const RepeatOut* with[2] = {&ivx, &ivy};
  Placement o[2];
  const bool p = place_pair(view, 850, 12, se, with, cp, Ls, psc, contig_of, o);
  CHECK(p && o[0].r.ref_pos == off + A && o[0].r.strand == 0 && o[0].r.score == 85 && o[0].r.tier == kTierMR &&
            o[0].xq == 0 && o[0].mapq <= 40 && o[0].xl == 95 && o[1].r.ref_pos == off + A + 300,
        "pair alternatives: proper %d, x at %lld score %d tier %d XQ %d MAPQ %d XL %d", p,
        static_cast<long long>(o[0].r.ref_pos - off), o[0].r.score, o[0].r.tier, o[0].xq, o[0].mapq, o[0].xl);
  CHECK(rescore_affine(view, o[0].r, x) == o[0].r.score, "pair alternatives: x's CIGAR scores %d, AS %d",
        rescore_affine(view, o[0].r, x), o[0].r.score);

  // Both mates in repeats: only their alternatives pair, and two repeat
  // mates vouch for nothing (MAPQ 0).
  std::vector<uint8_t> x2(P3), y2(U);
  x2.insert(x2.end(), Q3.begin(), Q3.end());
  y2.insert(y2.end(), S.begin(), S.end());
  std::reverse(y2.begin(), y2.end());
  for (auto& c : y2) c = static_cast<uint8_t>(3 - c);
  const RepeatOut ivx2 = repeat_tier(view, rp, x2.data(), 150, *ws, sc);
  const RepeatOut ivy2 = repeat_tier(view, rp, y2.data(), 150, *ws, sc);
  CHECK(ivx2.has_aln && ivx2.lo == 95 && ivx2.aln.ref_pos == off + B2 && ivy2.has_aln && ivy2.lo == 95 &&
            ivy2.aln.ref_pos == off + D && ivy2.aln.strand == 1,
        "pair alternatives, two repeat mates: bests %d at %lld and %d at %lld (strand %d)", ivx2.lo,
        static_cast<long long>(ivx2.aln.ref_pos - off), ivy2.lo, static_cast<long long>(ivy2.aln.ref_pos - off),
        ivy2.aln.strand);
  Placement se2[2] = {place_single(Result(), 0, &ivx2, 150), place_single(Result(), 0, &ivy2, 150)};
  const uint8_t* cp2[2] = {x2.data(), y2.data()};
  RepeatOut ivx20 = ivx2, ivy20 = ivy2;
  ivx20.n_alt = ivy20.n_alt = 0;
  const RepeatOut* without2[2] = {&ivx20, &ivy20};
  Placement q0[2];
  CHECK(!place_pair(view, 850, 12, se2, without2, cp2, Ls, psc, contig_of, q0),
        "pair alternatives, two repeat mates: paired without them");
  const RepeatOut* with2[2] = {&ivx2, &ivy2};
  Placement q[2];
  const bool p2 = place_pair(view, 850, 12, se2, with2, cp2, Ls, psc, contig_of, q);
  CHECK(p2 && q[0].r.ref_pos == off + A2 && q[0].r.score == 90 && q[0].r.tier == kTierMR &&
            q[1].r.ref_pos == off + A2 + 355 && q[1].r.score == 90 && q[1].r.tier == kTierMR && q[0].mapq == 0 &&
            q[1].mapq == 0 && q[0].xq == 0 && q[1].xq == 0,
        "pair alternatives, two repeat mates: proper %d, x2 at %lld (%d, MAPQ %d), y2 at %lld (%d, MAPQ %d)", p2,
        static_cast<long long>(q[0].r.ref_pos - off), q[0].r.score, q[0].mapq,
        static_cast<long long>(q[1].r.ref_pos - off), q[1].r.score, q[1].mapq);
  CHECK(rescore_affine(view, q[0].r, x2) == 90 && rescore_affine(view, q[1].r, y2) == 90,
        "pair alternatives, two repeat mates: CIGARs score %d and %d", rescore_affine(view, q[0].r, x2),
        rescore_affine(view, q[1].r, y2));
  std::fprintf(stderr, "pair alternatives: x moves from copy B (95) to copy A (85) beside its mate (MAPQ %d, "
                       "%d alternatives); two repeat mates pair by their alternatives (MAPQ %d)\n",
               o[0].mapq, ivx.n_alt, q[0].mapq);
}

// The pair stage's joint seeds (pair_votes, place_pair). A 500-bp fragment F
// has three copies: A holds mate x (F's first 150 bases) exactly and mate y
// (the reverse complement of its last 150) with 4 substitutions; B holds y
// exactly and x with 4; T holds each with one. So each mate's best
// single-end alignment (150) is at a copy where the other scores 130: the
// window search around it (above the other mate's 150 - 17) finds nothing,
// and the mates stay unpaired, although the pair at T scores 290 against the
// unpaired 283. Both mates have exact q-mers at T, most at T of the three
// copies: the joint seeds find that pair. A second copy of T ties with it.
void test_pair_votes(std::mt19937_64& g) {
  const int L = 150;
  auto sub = [](std::vector<uint8_t>& v, int i) { v[i] = static_cast<uint8_t>((v[i] + 1) % 4); };
  const std::vector<uint8_t> F = random_seq(g, 500);
  std::vector<uint8_t> T = F, A = F, B = F;
  sub(T, 75);
  sub(T, 425);
  for (int i : {360, 400, 440, 480}) sub(A, i);
  for (int i : {30, 60, 100, 140}) sub(B, i);
  const int64_t pT = 10000, pA = 30000, pB = 50000, pT2 = 65000;
  auto build = [&](bool second, Reference& ref) {
    std::vector<uint8_t> c1 = random_seq(g, 80000);
    std::copy(T.begin(), T.end(), c1.begin() + pT);
    std::copy(A.begin(), A.end(), c1.begin() + pA);
    std::copy(B.begin(), B.end(), c1.begin() + pB);
    if (second) std::copy(T.begin(), T.end(), c1.begin() + pT2);
    ref.seq.owned.assign(kContigPad, 4);
    ref.names.push_back("chr1");
    ref.offsets.push_back(ref.seq.owned.size());
    ref.lengths.push_back(c1.size());
    ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
    ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  };
  auto rc = [](std::vector<uint8_t> v) {
    std::reverse(v.begin(), v.end());
    for (auto& c : v) c = static_cast<uint8_t>(3 - c);
    return v;
  };
  RepeatParams rp;  // as certa map --intervals
  rp.tau = 256;
  rp.sub_margin = 20;
  rp.fallback_samples = 8;
  rp.lb_chains = 8;
  rp.vote_occ = 256;
  rp.vote_top = 8;
  rp.wide = 1;
  PairVoteParams pv;  // as certa map --intervals
  pv.occ = 512;
  pv.top = 8;
  pv.pad = rp.vote_pad;
  std::unique_ptr<Workspace> ws(new Workspace);
  RepeatScratch sc;
  PairScratch psc;
  const int Ls[2] = {L, L};

  Reference ref;
  build(false, ref);
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  const int64_t off = static_cast<int64_t>(ref.offsets[0]);
  auto contig_of = [&](int64_t pos) { return ref.contig_of(pos); };
  const std::vector<uint8_t> x(F.begin(), F.begin() + L), y = rc(std::vector<uint8_t>(F.begin() + 350, F.end()));
  const RepeatOut ivx = repeat_tier(view, rp, x.data(), L, *ws, sc);
  const RepeatOut ivy = repeat_tier(view, rp, y.data(), L, *ws, sc);
  CHECK(ivx.has_aln && ivx.lo == 150 && ivx.aln.ref_pos == off + pA && ivx.aln.strand == 0 && ivy.has_aln &&
            ivy.lo == 150 && ivy.aln.ref_pos == off + pB + 350 && ivy.aln.strand == 1,
        "pair votes: bests %d at %lld and %d at %lld, not 150 at copies A and B", ivx.lo,
        static_cast<long long>(ivx.aln.ref_pos - off), ivy.lo, static_cast<long long>(ivy.aln.ref_pos - off));
  bool alt_t = false;
  for (int k = 0; k < ivx.n_alt; ++k)
    alt_t |= ivx.alt[k].score == 145 && ivx.alt[k].strand == 0 && ivx.alt[k].lo <= off + pT &&
             off + pT < ivx.alt[k].lo + ivx.alt[k].B;
  CHECK(alt_t, "pair votes: copy T (145) is not among x's %d alternatives", ivx.n_alt);
  const Placement se[2] = {place_single(Result(), 0, &ivx, L), place_single(Result(), 0, &ivy, L)};
  const uint8_t* cp[2] = {x.data(), y.data()};
  RepeatOut ivx0 = ivx, ivy0 = ivy;
  ivx0.n_alt = ivy0.n_alt = 0;
  const RepeatOut* none[2] = {&ivx0, &ivy0};
  auto at_t = [&](const Placement* o, int64_t t, int s) {
    return o[0].mapped && o[1].mapped && o[0].r.ref_pos == off + t + s && o[0].r.strand == 0 && o[0].r.score == 145 &&
           o[0].r.tier == kTierMR && o[1].r.ref_pos == off + t + 350 - s && o[1].r.strand == 1 &&
           o[1].r.score == 145 && o[1].r.tier == kTierMR;
  };
  // Without the joint seeds (and without tier R's alternatives): unpaired.
  Placement o0[2];
  CHECK(!place_pair(view, 850, 12, se, none, cp, Ls, psc, contig_of, o0) && o0[0].r.ref_pos == off + pA &&
            o0[1].r.ref_pos == off + pB + 350 && o0[0].pair_gap == -1,
        "pair votes: paired without them, or a mate moved");
  // With them: the pair at T, 7 above the unpaired alternative; two moved
  // mates vouch for nothing (MAPQ 0, XQ 0); the alignments rescore.
  for (int top : {8, 1}) {
    PairVoteParams p1 = pv;
    p1.top = top;
    Placement o[2];
    const bool p = place_pair(view, 850, 12, se, none, cp, Ls, psc, contig_of, o, -1, &p1);
    // The next best pairs (at A and B) score 280, 10 below: no other pair
    // found has a mate elsewhere within kFarMargin (Placement::far).
    CHECK(p && at_t(o, pT, 0) && o[0].pair_gap == 7 && o[1].pair_gap == 7 && o[0].mapq == 0 && o[1].mapq == 0 &&
              o[0].xq == 0 && o[1].xq == 0 && o[0].xl == 150 && o[1].xl == 150 && o[0].far == kNoSub &&
              o[1].far == kNoSub,
          "pair votes (top %d): proper %d, x at %lld (%d), y at %lld (%d), gap %d, MAPQ %d / %d", top, p,
          static_cast<long long>(o[0].r.ref_pos - off), o[0].r.score, static_cast<long long>(o[1].r.ref_pos - off),
          o[1].r.score, o[0].pair_gap, o[0].mapq, o[1].mapq);
    CHECK(rescore_affine(view, o[0].r, x) == 145 && rescore_affine(view, o[1].r, y) == 145,
          "pair votes: the CIGARs score %d and %d", rescore_affine(view, o[0].r, x), rescore_affine(view, o[1].r, y));
  }
  // Every 14-mer of a mate occurs in two or three copies: with one hit
  // allowed nothing votes, and the pair is not found ...
  PairVoteParams p_occ1 = pv;
  p_occ1.occ = 1;
  Placement o1[2];
  CHECK(!place_pair(view, 850, 12, se, none, cp, Ls, psc, contig_of, o1, -1, &p_occ1),
        "pair votes: paired by q-mers with more hits than allowed");
  // ... unless x's alternative at T is given: y is then searched in its window.
  const RepeatOut* x_alts[2] = {&ivx, &ivy0};
  Placement o2[2];
  CHECK(!place_pair(view, 850, 12, se, x_alts, cp, Ls, psc, contig_of, o2),
        "pair votes: x's alternatives alone pair the mates without the window search");
  const bool p2 = place_pair(view, 850, 12, se, x_alts, cp, Ls, psc, contig_of, o2, -1, &p_occ1);
  CHECK(p2 && at_t(o2, pT, 0) && o2[0].pair_gap == 7,
        "pair votes: y not found in the window of x's alternative (proper %d, x at %lld, y at %lld)", p2,
        static_cast<long long>(o2[0].r.ref_pos - off), static_cast<long long>(o2[1].r.ref_pos - off));
  // A pair that already scores the sum of its mates' bests: nothing is
  // searched, and the records are the same with and without the joint seeds.
  {
    const std::vector<uint8_t> xt(T.begin(), T.begin() + L), yt = rc(std::vector<uint8_t>(T.begin() + 350, T.end()));
    const RepeatOut ix2 = repeat_tier(view, rp, xt.data(), L, *ws, sc), iy2 = repeat_tier(view, rp, yt.data(), L, *ws, sc);
    const Placement s2[2] = {place_single(Result(), 0, &ix2, L), place_single(Result(), 0, &iy2, L)};
    const uint8_t* c2[2] = {xt.data(), yt.data()};
    const RepeatOut* iv2[2] = {&ix2, &iy2};
    Placement a[2], b[2];
    const bool pa = place_pair(view, 850, 12, s2, iv2, c2, Ls, psc, contig_of, a);
    const bool pb = place_pair(view, 850, 12, s2, iv2, c2, Ls, psc, contig_of, b, -1, &pv);
    bool same = pa && pb;
    for (int m = 0; m < 2; ++m)
      same = same && a[m].r.ref_pos == b[m].r.ref_pos && a[m].r.tier == b[m].r.tier && a[m].mapq == b[m].mapq &&
             a[m].xq == b[m].xq && a[m].pair_gap == b[m].pair_gap && a[m].r.score == 150 && a[m].pair_gap == 17;
    CHECK(same && a[0].r.ref_pos == off + pT && a[1].r.ref_pos == off + pT + 350,
          "pair votes: a pair at its mates' bests changes with the joint seeds (proper %d / %d)", pa, pb);
  }

  // Two copies of T: the pair fits both equally (gap 0, MAPQ 0). Which one a
  // pair takes follows from its bases, so the same pair takes the same copy
  // again, and pairs shifted along the fragment do not all take the same.
  Reference ref2;
  build(true, ref2);
  Index ix2 = Index::build(ref2, 14, 1, 4);
  const IndexView view2 = ix2.view(ref2);
  const int64_t off2 = static_cast<int64_t>(ref2.offsets[0]);
  auto contig_of2 = [&](int64_t pos) { return ref2.contig_of(pos); };
  int first = 0, second = 0;
  for (int s = 0; s < 16; ++s) {
    const std::vector<uint8_t> xs(F.begin() + s, F.begin() + s + L),
        ys = rc(std::vector<uint8_t>(F.begin() + 350 - s, F.begin() + 500 - s));
    RepeatOut jx = repeat_tier(view2, rp, xs.data(), L, *ws, sc), jy = repeat_tier(view2, rp, ys.data(), L, *ws, sc);
    jx.n_alt = jy.n_alt = 0;
    const Placement s3[2] = {place_single(Result(), 0, &jx, L), place_single(Result(), 0, &jy, L)};
    const uint8_t* c3[2] = {xs.data(), ys.data()};
    const RepeatOut* iv3[2] = {&jx, &jy};
    Placement o[2], again[2];
    const bool p = place_pair(view2, 850, 12, s3, iv3, c3, Ls, psc, contig_of2, o, -1, &pv);
    const bool q = place_pair(view2, 850, 12, s3, iv3, c3, Ls, psc, contig_of2, again, -1, &pv);
    const bool t1 = p && o[0].r.ref_pos == off2 + pT + s && o[1].r.ref_pos == off2 + pT + 350 - s;
    const bool t2 = p && o[0].r.ref_pos == off2 + pT2 + s && o[1].r.ref_pos == off2 + pT2 + 350 - s;
    // The other copy's pair moves both mates (--far-copies cap: MAPQ 0).
    CHECK((t1 || t2) && o[0].r.score == 145 && o[1].r.score == 145 && o[0].pair_gap == 0 && o[0].mapq == 0 &&
              o[1].mapq == 0 && o[0].far == 290 && o[1].far == 290,
          "pair votes, two copies (shift %d): proper %d, x at %lld (%d), y at %lld (%d), gap %d, far %d/%d", s, p,
          static_cast<long long>(o[0].r.ref_pos - off2), o[0].r.score, static_cast<long long>(o[1].r.ref_pos - off2),
          o[1].r.score, o[0].pair_gap, o[0].far, o[1].far);
    CHECK(q == p && again[0].r.ref_pos == o[0].r.ref_pos && again[1].r.ref_pos == o[1].r.ref_pos,
          "pair votes, two copies (shift %d): the same pair takes another copy the second time", s);
    first += t1;
    second += t2;
  }
  CHECK(first > 0 && second > 0, "pair votes, two copies: %d pairs take the first copy and %d the second", first, second);
  std::fprintf(stderr, "pair votes: mates best at different copies (150 + 130) pair at the copy that fits both "
                       "(145 + 145); of 16 pairs on two such copies, %d take the first and %d the second\n",
               first, second);
}

// --mapq cal (interval.h cal_mapq): the cell of each record against a
// direct reading of the key, over every tier, edit count, second-best
// distance (within R, beyond it, none), cluster count and MAPQ.
void test_cal_mapq() {
  int checked = 0;
  const int clusters[] = {0, 1, 2, 4, 5, 16, 17, 300};
  for (int t = kTierS0; t <= kTierBM; ++t)
    for (int d1 = -1; d1 <= 7; ++d1)
      for (int s = -1; s <= 20; ++s)
        for (int within = 0; within < 2; ++within)
          for (int nc : clusters)
            for (int m : {0, 17, 39, 40, 41, 60}) {
              Result r{};
              r.tier = static_cast<uint8_t>(t);
              r.d1 = static_cast<int8_t>(d1);
              r.d2 = static_cast<int8_t>(within ? s : -1);  // second best within R, else the candidate beyond it
              r.d2x = static_cast<int8_t>(within ? -1 : s);
              r.n_clusters = static_cast<uint16_t>(nc);
              const int ti = t == kTierS0 ? 0 : t == kTierS1 ? 1 : t == kTierPR ? 2 : -1;
              int want;
              if (m >= 40 && ti >= 0) {
                const int e = d1 < 0 ? 0 : d1 > 5 ? 5 : d1;
                const int g = s < 0 ? 11 : s - d1 < 0 ? 0 : s - d1 > 10 ? 10 : s - d1;
                const int x = nc >= 17 ? 3 : nc >= 5 ? 2 : nc >= 2 ? 1 : 0;
                want = kCalConf[ti][e][g][x];
              } else {
                want = t > kTierMR ? m : kCalLow[t][m > 39 ? 39 : m];
              }
              const int got = cal_mapq(r, m);
              CHECK(got == want, "--mapq cal: tier %d d1 %d second %d (%s) clusters %d MAPQ %d: %d, not %d", t, d1, s,
                    within ? "within R" : "beyond", nc, m, got, want);
              ++checked;
            }
  // The table itself: the none-within-the-limit cell of a clean unique
  // read is the most confident of its tier (the gap ordering it was fitted on).
  CHECK(kCalConf[0][0][11][0] >= kCalConf[0][0][2][0] && kCalConf[1][1][11][0] >= kCalConf[1][1][2][0],
        "--mapq cal table: a unique read below one with a close second locus");
  std::fprintf(stderr, "--mapq cal: %d keys checked\n", checked);
}

// A mapped placement for the pair model's tests.
Placement model_placement(int tier, int mapq, int d1, int d2, int d2x, int clusters, int n_best, int xq, int nm,
                          int clip, int score, int sub_score = kNoSub) {
  Placement p;
  p.mapped = true;
  p.mapq = mapq;
  p.xq = xq;
  Result& r = p.r;
  r.tier = static_cast<uint8_t>(tier);
  r.d1 = static_cast<int8_t>(d1);
  r.d2 = static_cast<int8_t>(d2);
  r.d2x = static_cast<int8_t>(d2x);
  r.n_clusters = static_cast<uint16_t>(clusters);
  r.n_best = static_cast<uint16_t>(n_best);
  r.nm = static_cast<uint8_t>(nm);
  r.score = static_cast<int16_t>(score);
  r.sub_score = static_cast<int16_t>(sub_score);
  r.n_cigar = 0;
  if (clip) r.cigar[r.n_cigar++] = static_cast<uint32_t>(clip) << 4 | kOpS;
  r.cigar[r.n_cigar++] = static_cast<uint32_t>(150 - clip) << 4 | kOpM;
  return p;
}

// --mapq pair (pair_model.h): the inputs of both mates against
// bench/truth_mapq_pair.py's definitions, worked by hand; the tree walk and
// the MAPQ thresholds on a hand-made model; the T2T inputs and classes.
void test_pair_model() {
  auto same = [](const int* f, std::initializer_list<int> want) {
    int k = 0;
    for (int w : want)
      if (f[k++] != w) return false;
    return true;
  };
  // a: S1, 2 edits, second best 5 edits beyond R, 6 clusters, 5 bases clipped.
  // b: PR, AS 150, XS 240 (the bound on every other proper pair).
  const Placement a = model_placement(kTierS1, 37, 2, -1, 5, 6, 1, 20, 3, 5, 120);
  const Placement b = model_placement(kTierPR, 60, 0, -1, -1, 0, 1, 55, 0, 0, 150, 240);
  int f[kT2tFeatures];
  pair_model_features(a, b, true, 350, f);
  CHECK(same(f, {2, 37, 3, 3, 2, 1, 20, 3, 1, 0, 2, 3, 6, 60, 11, 1, 55, 0, 0, 31}), "pair model inputs of mate a");
  pair_model_features(b, a, true, 350, f);
  CHECK(same(f, {6, 60, 11, 1, 0, 1, 55, 0, 0, 31, 2, 3, 2, 37, 3, 3, 20, 3, 1, 0}), "pair model inputs of mate b");
  // The other mate unmapped: pp says so, its inputs are those of no record.
  Placement u;
  pair_model_features(a, u, false, 0, f);
  CHECK(same(f, {2, 37, 3, 3, 2, 1, 20, 3, 1, 0, 1, 0, 0, 0, 11, 0, 0, 0, 0, 0}), "pair model inputs, mate unmapped");
  // A PR mate without a bound (kNoSub) or with a margin past 40.
  pair_model_features(model_placement(kTierPR, 60, 0, -1, -1, 1, 1, 55, 0, 0, 150), a, false, 0, f);
  CHECK(f[9] == 0 && f[4] == 1, "PR mate without XS: margin %d, clusters %d", f[9], f[4]);
  pair_model_features(model_placement(kTierPR, 60, 0, -1, -1, 65535, 9, 70, 30, 100, 150, 100), a, false, 0, f);
  CHECK(f[9] == 41 && f[4] == 15 && f[5] == 3 && f[6] == 60 && f[7] == 15 && f[8] == 15,
        "PR mate, clamped inputs: margin %d xn %d xb %d xq %d nm %d clip %d", f[9], f[4], f[5], f[6], f[7], f[8]);
  // |TLEN| classes: 1, 200, 300, 400, 500, 700, 1000.
  const int64_t tl[] = {0, 1, 199, 200, 350, 699, 700, 999, 1000, 5000};
  const int tc[] = {0, 1, 1, 2, 3, 5, 6, 6, 7, 7};
  for (int k = 0; k < 10; ++k) {
    pair_model_features(a, b, true, tl[k], f);
    CHECK(f[11] == tc[k], "|TLEN| %lld: class %d, not %d", static_cast<long long>(tl[k]), f[11], tc[k]);
  }
  // The second best within R takes precedence over the one beyond it; the
  // gap is clamped to 0..10.
  pair_model_features(model_placement(kTierS1, 30, 3, 4, 9, 1, 1, 0, 3, 0, 130), b, true, 0, f);
  CHECK(f[2] == 1, "gap with XD 4, XO 9, XE 3: %d", f[2]);
  pair_model_features(model_placement(kTierS0, 60, 0, -1, 12, 1, 1, 60, 0, 0, 150), b, true, 0, f);
  CHECK(f[2] == 10 && f[3] == 1, "gap with XO 12, XE 0: %d (xe %d)", f[2], f[3]);

  // The T2T inputs: class, gap there, XE minus XE there, MAPQ there / 5, tier.
  T2tView ta, tb;
  t2t_model_features(a, ta, tb, f);
  CHECK(same(f, {0, 12, 9, 0, 0, 0, 12}), "T2T inputs, unmapped there");
  ta.cls = 1, ta.tier = kTierS1, ta.mapq = 47, ta.xe = 1, ta.xd = -1, ta.xo = 4;
  tb.cls = 2, tb.xe = 0, tb.xd = 0, tb.xo = -1;
  t2t_model_features(a, ta, tb, f);
  CHECK(same(f, {1, 3, 4, 9, 2, 2, 0}), "T2T inputs, lifted here");
  ta.xe = 9;
  ta.mapq = 200;
  t2t_model_features(a, ta, tb, f);
  CHECK(f[2] == 0 && f[3] == 12, "T2T inputs, XE far below there: dx %d, mq %d", f[2], f[3]);

  // The classes of a lift, on a reference of two contigs.
  Reference two;
  two.names = {"1", "2"};
  two.offsets = {0, 10000};
  two.lengths = {10000, 10000};
  Placement p = model_placement(kTierS0, 60, 0, -1, -1, 1, 1, 60, 0, 10, 140);
  p.r.ref_pos = 10500;  // unclipped leftmost 10490
  p.r.strand = 1;
  T2tLift l;
  CHECK(t2t_view(l, p, two).cls == 0, "lift: unmapped there");
  l.state = 3;
  l.mapq = 33;
  CHECK(t2t_view(l, p, two).cls == 3 && t2t_view(l, p, two).mapq == 33, "lift: not lifted");
  l.state = 1, l.contig = 1, l.strand = 1, l.left = 10490 + 150;
  CHECK(t2t_view(l, p, two).cls == 1, "lift: 150 bp away is here");
  l.left = 10490 - 151;
  CHECK(t2t_view(l, p, two).cls == 2, "lift: 151 bp away is elsewhere");
  l.left = 10490, l.strand = 0;
  CHECK(t2t_view(l, p, two).cls == 2, "lift: the other strand is elsewhere");
  l.strand = 1, l.contig = 0;
  CHECK(t2t_view(l, p, two).cls == 2, "lift: another contig is elsewhere");
  Placement unmapped;
  l.contig = 1;
  CHECK(t2t_view(l, unmapped, two).cls == 0, "lift of an unmapped record");

  // A hand-made model: tree 0 splits on MAPQ (> 39), tree 1 on the tier
  // (> 5) one level down; every other node goes left.
  int8_t feat[2][15], thr[2][15];
  double leaf[2][16];
  for (int t = 0; t < 2; ++t)
    for (int k = 0; k < 15; ++k) feat[t][k] = -1, thr[t][k] = 0;
  for (int t = 0; t < 2; ++t)
    for (int k = 0; k < 16; ++k) leaf[t][k] = 100 * t + k;
  feat[0][0] = 1, thr[0][0] = 39;
  feat[1][1] = 0, thr[1][1] = 5;
  int x[kT2tFeatures] = {};
  x[0] = 6, x[1] = 40;  // tree 0: right at the root, then left (node 8); tree 1: left, right (node 4)
  CHECK(tree_score(x, 0.5, feat, thr, leaf) == 0.5 + 8 + 104, "tree walk: %g", tree_score(x, 0.5, feat, thr, leaf));
  x[0] = 5, x[1] = 39;
  CHECK(tree_score(x, 0.5, feat, thr, leaf) == 0.5 + 0 + 100, "tree walk at the thresholds: %g",
        tree_score(x, 0.5, feat, thr, leaf));
  // MAPQ thresholds: decreasing; a score at a threshold takes it.
  for (int k = 1; k < 60; ++k) CHECK(kModelQ[k] < kModelQ[k - 1] && kT2tModelQ[k] < kT2tModelQ[k - 1], "kModelQ order");
  CHECK(score_mapq(100, kModelQ) == 0 && score_mapq(-100, kModelQ) == 60 && score_mapq(kModelQ[29], kModelQ) == 30 &&
            score_mapq(std::nextafter(kModelQ[29], 1e9), kModelQ) == 29,
        "MAPQ from the score");
  // -10 log10 p rounded: a score at log odds of p = 10^-3.04 is MAPQ 30.
  const double p3 = std::pow(10.0, -3.04);
  CHECK(score_mapq(std::log(p3 / (1 - p3)), kModelQ) == 30, "MAPQ 30 at p = 10^-3.04");

  // pair_model_mapq: an unmapped mate keeps its MAPQ; the result is
  // deterministic and within 0..60 for both models.
  Placement two_pl[2] = {a, u};
  two_pl[1].mapq = 7;
  pair_model_mapq(two_pl, false, 0, nullptr);
  CHECK(two_pl[1].mapq == 7 && two_pl[0].mapq >= 0 && two_pl[0].mapq <= 60, "pair_model_mapq, one mate unmapped");
  Placement q1[2] = {a, b}, q2[2] = {a, b};
  T2tView tv[2] = {ta, tb};
  pair_model_mapq(q1, true, 350, tv);
  pair_model_mapq(q2, true, 350, tv);
  CHECK(q1[0].mapq == q2[0].mapq && q1[1].mapq == q2[1].mapq && q1[0].mapq <= 60 && q1[1].mapq <= 60,
        "pair_model_mapq with T2T views");
  CHECK(same_alignment(q1[0].r, a.r) && q1[0].xq == std::min(a.xq, q1[0].mapq),
        "pair_model_mapq changed more than MAPQ and the XQ cap");
  // --mapq-scale bwa: the same model value, kept in phred, written through
  // kBwaScale; the scale is monotone, 0 at 0 and 60 from its last entry.
  CHECK(q1[0].phred == q1[0].mapq && q1[1].phred == q1[1].mapq, "pair_model_mapq: phred %d / %d, MAPQ %d / %d",
        q1[0].phred, q1[1].phred, q1[0].mapq, q1[1].mapq);
  Placement w1[2] = {a, b};
  pair_model_mapq(w1, true, 350, tv, true);
  for (int x = 0; x < 2; ++x)
    CHECK(w1[x].phred == q1[x].phred && w1[x].mapq == kBwaScale[std::min(q1[x].phred, kBwaScaleMax)],
          "--mapq-scale bwa, mate %d: phred %d, MAPQ %d (scale %d)", x, w1[x].phred, w1[x].mapq,
          kBwaScale[std::min(q1[x].phred, kBwaScaleMax)]);
  CHECK(kBwaScale[0] == 0 && kBwaScale[kBwaScaleMax] == 60 && bwa_scale(kBwaScaleMax + 5) == 60 && bwa_scale(-3) == 0,
        "kBwaScale ends");
  for (int m = 1; m <= kBwaScaleMax; ++m)
    CHECK(kBwaScale[m] >= kBwaScale[m - 1] && kBwaScale[m] >= m, "kBwaScale at %d: %d after %d", m, kBwaScale[m],
          kBwaScale[m - 1]);
  // The levels against BWA-MEM's meaning on HG002 (VALIDATION_RESULTS.md,
  // "The fitted MAPQ on BWA's scale"): Phred 5 is minibwa's 20-29 band,
  // Phred 15 its 50-54 band, Phred 20 its 55-59 band, Phred 40 its 60.
  CHECK(bwa_scale(5) >= 20 && bwa_scale(5) <= 29 && bwa_scale(15) >= 50 && bwa_scale(15) <= 54 && bwa_scale(20) >= 55 &&
            bwa_scale(20) <= 59 && bwa_scale(40) == 60,
        "kBwaScale levels: %d, %d, %d, %d", bwa_scale(5), bwa_scale(15), bwa_scale(20), bwa_scale(40));
  Placement w2[2] = {a, u};
  w2[1].mapq = 7;
  pair_model_mapq(w2, false, 0, nullptr, true);
  CHECK(w2[1].mapq == 7 && w2[1].phred == -1, "--mapq-scale bwa: an unmapped mate keeps its MAPQ and has no phred");
  std::fprintf(stderr, "--mapq pair: inputs, T2T classes, tree walk, MAPQ thresholds and the BWA scale checked\n");
}

// --mapq cal and --mapq pair replace MAPQ after XQ was computed (cap_xq):
// on random placements, with XQ up to the point MAPQ as the writer leaves
// it, MAPQ is what the table or the model gives from the inputs before the
// cap, and XQ is the smaller of its old value and that MAPQ. Two certified
// mates go through pair_model_mapq_certified, as the writer sends them: the
// model reads both as mapped, and MAPQ, the Phred and XQ come back.
void test_xq_cap(std::mt19937_64& g) {
  auto rnd = [&](int lo, int hi) { return lo + static_cast<int>(g() % static_cast<uint64_t>(hi - lo + 1)); };
  auto placement = [&]() {
    const int tier = rnd(kTierS0, kTierMR);
    const int mapq = rnd(0, 60);
    const int xq = rnd(0, 2) ? mapq : rnd(0, mapq);  // XQ <= the point MAPQ, often equal
    const int d1 = rnd(-1, 7);
    const int d2 = rnd(0, 2) ? -1 : d1 + rnd(0, 10);
    const int d2x = rnd(0, 1) ? -1 : d1 + rnd(0, 12);
    const int score = rnd(60, 150);
    const int sub = tier == kTierPR && rnd(0, 3) ? 2 * score - rnd(0, 50) : kNoSub;
    return model_placement(tier, mapq, d1, d2, d2x, rnd(0, 300), rnd(1, 3), xq, rnd(0, 20), rnd(0, 40), score, sub);
  };
  int cal_capped = 0, pair_capped = 0, cert_capped = 0, mates = 0;
  for (int it = 0; it < 4000; ++it) {
    Placement p = placement();  // --mapq cal
    const Placement p0 = p;
    set_cal_mapq(p);
    const int want = cal_mapq(p0.r, p0.mapq);
    CHECK(p.mapq == want && p.xq == std::min(p0.xq, want), "--mapq cal: MAPQ %d XQ %d from MAPQ %d XQ %d (table %d)",
          p.mapq, p.xq, p0.mapq, p0.xq, want);
    cal_capped += p0.xq > want;
    // --mapq pair, with or without T2T views and BWA-MEM's scale.
    const bool proper = rnd(0, 1), bwa = rnd(0, 1), t2t = rnd(0, 1);
    const int64_t tl = rnd(0, 1200);
    T2tView tv[2];
    for (T2tView& v : tv) {
      v.cls = rnd(0, 3), v.tier = rnd(-1, kTierMR), v.mapq = rnd(0, 60);
      v.xe = rnd(-1, 10), v.xd = rnd(-1, 12), v.xo = rnd(-1, 12);
    }
    // The model's MAPQ (Phred) for mate x of the pair ab, from both mates'
    // inputs as they were before the cap.
    auto model = [&](const Placement* ab, int x) {
      int f[kT2tFeatures];
      pair_model_features(ab[x], ab[1 - x], proper, tl, f);
      if (!t2t) return score_mapq(tree_score(f, kModelBase, kModelFeat, kModelThr, kModelLeaf), kModelQ);
      t2t_model_features(ab[x], tv[x], tv[1 - x], f + kPairFeatures);
      return score_mapq(tree_score(f, kT2tModelBase, kT2tModelFeat, kT2tModelThr, kT2tModelLeaf), kT2tModelQ);
    };
    // pair_model_mapq, the other mate unmapped one time in ten: it keeps its
    // MAPQ and XQ.
    Placement pl[2] = {placement(), rnd(0, 9) ? placement() : Placement()};
    const Placement o[2] = {pl[0], pl[1]};
    pair_model_mapq(pl, proper, tl, t2t ? tv : nullptr, bwa);
    for (int x = 0; x < 2; ++x) {
      if (!o[x].mapped) {
        CHECK(pl[x].mapq == o[x].mapq && pl[x].xq == o[x].xq, "--mapq pair: an unmapped mate changed");
        continue;
      }
      const int q = model(o, x), m = bwa ? bwa_scale(q) : q;
      CHECK(pl[x].mapq == m && pl[x].phred == q && pl[x].xq == std::min(o[x].xq, m),
            "--mapq pair, mate %d: MAPQ %d XQ %d, not %d and %d (XQ before %d)", x, pl[x].mapq, pl[x].xq, m,
            std::min(o[x].xq, m), o[x].xq);
      pair_capped += o[x].xq > m;
      ++mates;
    }
    // pair_model_mapq_certified: a mate off its contig one time in ten
    // (keep_within_contigs: unmapped, MAPQ and XQ 0) is still read as mapped.
    Placement c[2] = {placement(), placement()};
    for (Placement& pc : c)
      if (rnd(0, 9) == 0) pc.mapped = false, pc.mapq = pc.xq = 0;
    const Placement co[2] = {c[0], c[1]};
    Placement as[2] = {c[0], c[1]};
    as[0].mapped = as[1].mapped = true;
    pair_model_mapq_certified(c, proper, tl, t2t ? tv : nullptr, bwa);
    for (int x = 0; x < 2; ++x) {
      const int q = model(as, x), m = bwa ? bwa_scale(q) : q;
      CHECK(c[x].mapped == co[x].mapped && c[x].mapq == m && c[x].phred == q && c[x].xq == std::min(co[x].xq, m),
            "two certified mates, mate %d: MAPQ %d XQ %d, not %d and %d (XQ before %d)", x, c[x].mapq, c[x].xq, m,
            std::min(co[x].xq, m), co[x].xq);
      cert_capped += co[x].xq > m;
    }
  }
  CHECK(cal_capped >= 100 && pair_capped >= 100 && cert_capped >= 100,
        "XQ cap: only %d (--mapq cal), %d (--mapq pair) and %d (two certified mates) records capped", cal_capped,
        pair_capped, cert_capped);
  std::fprintf(stderr,
               "XQ cap: %d of 4000 --mapq cal, %d of %d --mapq pair and %d of 8000 certified mates' records capped, "
               "XQ <= MAPQ in all\n",
               cal_capped, pair_capped, mates, cert_capped);
}

// The chain lift (src/chain.cpp, bench/lift_sam.py's rule) on a small chain
// file: a block, a gap, a reversed chain and a contig not in the reference.
void test_chain() {
  CHECK(ensembl_name("chr1") == "1" && ensembl_name("chrM") == "MT" && ensembl_name("chrX") == "X" &&
            ensembl_name("chrUn_KI270302v1") == "KI270302.1" && ensembl_name("chr1_KI270706v1_random") == "KI270706.1" &&
            ensembl_name("chr10_KN196480v1_fix") == "10_KN196480v1_fix" && ensembl_name("HLA-A") == "HLA-A",
        "ensembl_name");
  const std::string path = "test_certa." + std::to_string(getpid()) + ".tmp.chain";
  {
    std::ofstream o(path);
    o << "chain 1000 chr1 1000 + 100 400 chr2 900 + 50 350 1\n100\t10\t20\n190\n\n"
         "chain 1000 chr1 1000 + 500 600 chrUn_KI270302v1 500 - 0 100 2\n100\n\n"
         "chain 10 chr1 1000 + 700 800 chrZ 1000 + 0 100 3\n100\n";
  }
  Reference ref;
  ref.names = {"2", "KI270302.1"};
  ref.offsets = {0, 900};
  ref.lengths = {900, 500};
  const Chain c = Chain::load(path, ref);
  std::remove(path.c_str());
  CHECK(c.blocks() == 4, "chain blocks: %zu", c.blocks());
  int ct;
  int64_t pos;
  bool rev;
  struct Want { int64_t p; bool ok; int c; int64_t out; bool rev; };
  const Want w[] = {{100, true, 0, 50, false}, {150, true, 0, 100, false}, {199, true, 0, 149, false},
                    {200, false, 0, 0, false}, {205, false, 0, 0, false}, {210, true, 0, 170, false},
                    {399, true, 0, 359, false}, {400, false, 0, 0, false}, {99, false, 0, 0, false},
                    {500, true, 1, 499, true},  {599, true, 1, 400, true},  {750, true, -1, 50, false}};
  for (const Want& x : w) {
    const bool ok = c.lift("chr1", x.p, &ct, &pos, &rev);
    CHECK(ok == x.ok && (!ok || (ct == x.c && pos == x.out && rev == x.rev)), "lift chr1:%lld: %d %d %lld %d",
          static_cast<long long>(x.p), ok, ct, static_cast<long long>(pos), rev);
  }
  CHECK(!c.lift("chr9", 150, &ct, &pos, &rev), "lift on a contig without chains");
  bool flip;
  CHECK(c.lift_record("chr1", 100, 50, &ct, &pos, &flip) && ct == 0 && pos == 50 && !flip, "record at a block start");
  CHECK(c.lift_record("chr1", 195, 20, &ct, &pos, &flip) && ct == 0 && pos == 145 && !flip,
        "record into a gap: its first base");
  CHECK(c.lift_record("chr1", 203, 20, &ct, &pos, &flip) && ct == 0 && pos == 163 && !flip,
        "record from a gap: its last base, offset by the span");
  CHECK(c.lift_record("chr1", 500, 50, &ct, &pos, &flip) && ct == 1 && pos == 450 && flip,
        "record on a reversed chain: %d %lld %d", ct, static_cast<long long>(pos), flip);
  CHECK(!c.lift_record("chr1", 700, 10, &ct, &pos, &flip), "record lifted to a contig not in the reference");
  CHECK(!c.lift_record("chr1", 401, 20, &ct, &pos, &flip), "record between chains");
  std::fprintf(stderr, "chain lift: %zu blocks, positions and records checked\n", c.blocks());
}

// An index saved as v4 with 8 key bits per entry and with none, and loaded
// back memory-mapped (the keyless one narrowed from the loaded 8-bit one).
struct V4Copies {
  Reference r8, r0;
  Index i8, i0;
};
void v4_copies(const Reference& ref, const Index& ix, V4Copies& c) {
  const std::string tmp = "test_certa." + std::to_string(getpid()) + ".v4.tmp.cidx";
  save_index(tmp, ref, ix, 8);
  load_index(tmp, c.r8, c.i8);
  std::remove(tmp.c_str());
  save_index(tmp, c.r8, c.i8, 0);
  load_index(tmp, c.r0, c.i0);
  std::remove(tmp.c_str());
  const int shift = 2 * ix.q - ix.dir_bits;
  const IndexView v8 = c.i8.view(c.r8), v0 = c.i0.view(c.r0);
  CHECK(c.i8.key_bits() == 8 && v8.keys8 && v8.ref_key_bits == shift - 8 && !v8.keys16 && !v8.keys,
        "v4 8-bit index: %d key bits, %d from the reference", c.i8.key_bits(), v8.ref_key_bits);
  CHECK(c.i0.key_bits() == 0 && !v0.keys8 && v0.ref_key_bits == shift && !v0.keys16 && !v0.keys,
        "v4 keyless index: %d key bits, %d from the reference", c.i0.key_bits(), v0.ref_key_bits);
}

// Every lookup range of a v4 copy equals the full-key index's: for every
// 3rd entry's key, the same key with its last base changed (mostly absent,
// in a populated bucket), with a base changed just below the stored byte,
// and random keys. Returns the keys tried.
uint64_t check_v4_ranges(const Reference& ref, const Index& ix, const V4Copies& c, uint64_t seed) {
  const IndexView full = ix.view(ref), v8 = c.i8.view(c.r8), v0 = c.i0.view(c.r0);
  const int shift = 2 * ix.q - ix.dir_bits;
  const uint64_t all = (uint64_t(1) << (2 * ix.q)) - 1;
  std::mt19937_64 kg(seed);
  uint64_t tried = 0, diff = 0, nonempty = 0, present = 0;
  auto same = [&](uint64_t key) {
    uint64_t l[3], h[3];
    lookup(full, key, &l[0], &h[0]);
    lookup(v8, key, &l[1], &h[1]);
    lookup(v0, key, &l[2], &h[2]);
    ++tried;
    nonempty += h[0] > l[0];
    for (int k = 1; k < 3; ++k)
      if (l[k] != l[0] || h[k] != h[0]) {
        if (++diff <= 3)
          CHECK(false, "v4 range of key %llx: [%llu, %llu) with %s, [%llu, %llu) with full keys",
                static_cast<unsigned long long>(key), static_cast<unsigned long long>(l[k]),
                static_cast<unsigned long long>(h[k]), k == 1 ? "8 bits" : "no bits",
                static_cast<unsigned long long>(l[0]), static_cast<unsigned long long>(h[0]));
      }
  };
  for (uint64_t e = 0; e < ix.keys.size(); e += 3) {
    const uint64_t key = ix.keys[e];
    same(key);
    ++present;
    same(key ^ (1 + kg() % 3));                                 // the last base
    if (shift >= 10) same(key ^ (uint64_t(1 + kg() % 3) << (shift - 10)));  // a base below the stored byte
  }
  for (int i = 0; i < 100000; ++i) same(kg() & all);
  CHECK(diff == 0, "%llu of %llu v4 lookups differ from full keys", static_cast<unsigned long long>(diff),
        static_cast<unsigned long long>(tried));
  CHECK(nonempty >= present, "v4 range test: %llu keys found, %llu entries' own keys tried",
        static_cast<unsigned long long>(nonempty), static_cast<unsigned long long>(present));
  return tried;
}

}  // namespace

// Ties between identical copies (tie_key): four copies of a 2-kb element on a
// chromosome, the third reverse-complemented, and one on an unplaced contig.
// Pairs and reads from inside it fit every copy equally, so the pair
// certificate and tier R must report a tie, give the same copy for the same
// bases, never the unplaced one, and spread different reads evenly over the
// others: in reference order nearly all would go to one or two of them.
void test_tie_order(std::mt19937_64& g) {
  const int L = 150, E = 2000, K = 4, N = 400;
  auto rc = [](std::vector<uint8_t> v) {
    std::reverse(v.begin(), v.end());
    for (auto& c : v) c = static_cast<uint8_t>(3 - c);
    return v;
  };
  const std::vector<uint8_t> el = random_seq(g, E), er = rc(el);
  const int64_t at[K] = {10000, 30000, 50000, 70000};
  std::vector<uint8_t> c1 = random_seq(g, 90000);
  for (int k = 0; k < K; ++k) std::copy((k == 2 ? er : el).begin(), (k == 2 ? er : el).end(), c1.begin() + at[k]);
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  ref.names.push_back("chr1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c1.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  CHECK(ref.unplaced_start() == 0, "ties: unplaced contigs in a reference without any");
  std::vector<uint8_t> c2 = random_seq(g, 5000);
  std::copy(el.begin(), el.end(), c2.begin() + 1500);
  ref.names.push_back("chrUn_KI270742v1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c2.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c2.begin(), c2.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  CHECK(ref.unplaced_start() == ref.offsets[1], "ties: the unplaced contig is not recognized");
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  auto copy_of = [&](const Result& r) {  // -1: elsewhere, the unplaced contig included
    for (int k = 0; k < K; ++k)
      if (r.ref_pos >= static_cast<int64_t>(ref.offsets[0]) + at[k] &&
          r.ref_pos < static_cast<int64_t>(ref.offsets[0]) + at[k] + E)
        return k;
    return -1;
  };
  PairParams pp;
  pp.se = Params{5, 256};
  RepeatParams rp;
  rp.tau = 256;
  rp.sub_margin = 20;
  std::unique_ptr<Workspace> w1(new Workspace), w2(new Workspace);
  PairScratch psc;
  RepeatScratch rsc;
  int np[K] = {}, nr[K] = {}, npairs = 0;
  for (int n = 0; n < N; ++n) {
    const int F = 300 + static_cast<int>(g() % 200), f = static_cast<int>(g() % static_cast<uint64_t>(E - F));
    std::vector<uint8_t> a(el.begin() + f, el.begin() + f + L), b = rc({el.begin() + f + F - L, el.begin() + f + F});
    for (int m = 0; m < n % 4; ++m) {  // the same mismatches against every copy
      std::vector<uint8_t>& v = m % 2 ? b : a;
      const int i = 10 + static_cast<int>(g() % (L - 20));
      v[i] = static_cast<uint8_t>((v[i] + 1) % 4);
    }
    if (g() % 2) std::swap(a, b);
    Result r[2], again[2];
    const PairOut po = certify_pair(view, pp, a.data(), L, b.data(), L, *w1, *w2, psc, r[0], r[1]);
    if (po.certified) {
      const int k = copy_of(r[0]);
      CHECK(k >= 0 && copy_of(r[1]) == k && po.sub == po.score && r[0].n_best == 2,
            "ties: pair %d at copies %d and %d, score %d, other pairs <= %d", n, k, copy_of(r[1]), po.score, po.sub);
      CHECK(r[0].sub_found == po.score && r[1].sub_found == po.score && r[0].sub_moved == po.score &&
                r[1].sub_moved == po.score,
            "ties: pair %d's other pair found %d/%d, with the mate elsewhere %d/%d (score %d)", n, r[0].sub_found,
            r[1].sub_found, r[0].sub_moved, r[1].sub_moved, po.score);
      const PairOut p2 = certify_pair(view, pp, a.data(), L, b.data(), L, *w1, *w2, psc, again[0], again[1]);
      CHECK(p2.certified && again[0].ref_pos == r[0].ref_pos && again[1].ref_pos == r[1].ref_pos,
            "ties: pair %d takes another copy the second time", n);
      if (k >= 0) ++np[k];
      ++npairs;
    }
    const RepeatOut o = repeat_tier(view, rp, a.data(), L, *w1, rsc);
    const RepeatOut o2 = repeat_tier(view, rp, a.data(), L, *w1, rsc);
    const int k = o.has_aln ? copy_of(o.aln) : -1;
    CHECK(k >= 0 && o.exact && o.copies == 2 && o.sub_lo == o.lo, "ties: read %d at copy %d, exact %d, copies %d", n, k,
          o.exact, o.copies);
    CHECK(o2.aln.ref_pos == o.aln.ref_pos && o2.lo == o.lo, "ties: read %d takes another copy the second time", n);
    if (k >= 0) ++nr[k];
  }
  // A quarter each; 5 standard deviations (binomial) either way.
  CHECK(npairs > N / 2, "ties: only %d of %d pairs certified", npairs, N);
  for (int k = 0; k < K; ++k) {
    const double dp = 5 * std::sqrt(npairs * 3 / 16.0), dr = 5 * std::sqrt(N * 3 / 16.0);
    CHECK(std::fabs(np[k] - npairs / 4.0) < dp && std::fabs(nr[k] - N / 4.0) < dr,
          "ties: copy %d takes %d of %d pairs and %d of %d reads", k, np[k], npairs, nr[k], N);
  }
  // The order follows the bases, not the locus alone: pairs that start and end
  // at the same places but differ in one base do not all take the same copy.
  int same[K] = {}, nsame = 0;
  for (int i = 10; i < L - 10; i += 3) {
    std::vector<uint8_t> a(el.begin() + 700, el.begin() + 700 + L), b = rc({el.begin() + 900, el.begin() + 900 + L});
    a[i] = static_cast<uint8_t>((a[i] + 1) % 4);
    Result r[2];
    if (!certify_pair(view, pp, a.data(), L, b.data(), L, *w1, *w2, psc, r[0], r[1]).certified) continue;
    const int k = copy_of(r[0]);
    if (k >= 0) ++same[k], ++nsame;
  }
  CHECK(nsame > 20 && *std::max_element(same, same + K) < nsame, "ties: all %d pairs of one place take the same copy",
        nsame);
  std::fprintf(stderr, "ties: 4 copies take %d/%d/%d/%d pairs and %d/%d/%d/%d reads\n", np[0], np[1], np[2], np[3],
               nr[0], nr[1], nr[2], nr[3]);
}

// ---- --long-gaps. The two-piece realignment (certa/gap2.h) against a
// brute-force DP that tries every gap length, on reads with planted long
// indels, banded and not; then long_gap_alignment (certa/long_gaps.h) on
// planted indels at a locus.

// The best score under s of read rd within window t on diagonals [dlo, dhi]
// (cells (i, j), 1-based, with j - i in it): read ends clipped at s.clip,
// window ends free, no gap at either end; gap2_detail::kNeg if none.
int gap2_oracle(const std::vector<uint8_t>& rd, const std::vector<uint8_t>& t, const Gap2& s, int dlo, int dhi) {
  const int L = static_cast<int>(rd.size()), W = static_cast<int>(t.size());
  const int NEG = gap2_detail::kNeg;
  // G[i][j]: the best alignment of rd[0, i) whose last cell is (i, j), a
  // match, mismatch or gap of any length ending there, its lead clip charged.
  std::vector<std::vector<int>> G(static_cast<size_t>(L + 1), std::vector<int>(static_cast<size_t>(W + 1), NEG));
  int best = NEG;
  for (int i = 1; i <= L; ++i)
    for (int j = 1; j <= W; ++j) {
      if (j - i < dlo || j - i > dhi) continue;
      const int sub = (rd[i - 1] == t[j - 1] && rd[i - 1] < 4) ? s.a : -s.b;
      const int m = std::max(i == 1 ? 0 : -s.clip, G[i - 1][j - 1]) + sub;
      int h = m;
      for (int k = 1; k < i; ++k)
        if (G[i - k][j] > NEG) h = std::max(h, G[i - k][j] - s.gap(k));
      for (int k = 1; k < j; ++k)
        if (G[i][j - k] > NEG) h = std::max(h, G[i][j - k] - s.gap(k));
      G[i][j] = h;
      best = std::max(best, m - (i < L ? s.clip : 0));
    }
  return best;
}

void test_gap2(std::mt19937_64& g) {
  const Gap2 s;
  Gap2Work w;
  int cases = 0, aligned = 0, with_long = 0, in_band = 0;
  for (int it = 0; it < 600; ++it) {
    // Half the cases: short windows and reads of any shape. The others: an
    // indel of 12-29 bases between two runs of 16-35 matching bases, which
    // the optimum mostly takes as one long gap (unless a band cuts it).
    const bool long_indel = it % 2 == 1;
    const int W = long_indel ? 90 + static_cast<int>(g() % 40) : 1 + static_cast<int>(g() % 70);
    std::vector<uint8_t> t(static_cast<size_t>(W));
    for (auto& b : t) b = g() % 50 == 0 ? 4 : static_cast<uint8_t>(g() % 4);
    // The read: random flanks around a piece of the window that carries an
    // insertion or a deletion and a few substitutions.
    std::vector<uint8_t> rd;
    auto rnd = [&](int n) {
      for (int k = 0; k < n; ++k) rd.push_back(g() % 40 == 0 ? 4 : static_cast<uint8_t>(g() % 4));
    };
    rnd(static_cast<int>(g() % 4));
    int j = static_cast<int>(g() % static_cast<uint64_t>(long_indel ? 8 : W));
    const int x = long_indel ? 16 + static_cast<int>(g() % 20) : static_cast<int>(g() % 20);
    const int k = long_indel ? 12 + static_cast<int>(g() % 18) : static_cast<int>(g() % 25);
    const int y = long_indel ? 16 + static_cast<int>(g() % 20) : static_cast<int>(g() % 20);
    for (int n = 0; n < x && j < W; ++n) rd.push_back(t[static_cast<size_t>(j++)]);
    if (g() % 2) rnd(k);
    else j += k;
    for (int n = 0; n < y && j < W; ++n) rd.push_back(t[static_cast<size_t>(j++)]);
    rnd(static_cast<int>(g() % 4));
    if (rd.empty()) rd.push_back(static_cast<uint8_t>(g() % 4));
    if (rd.size() > 110) rd.resize(110);
    if (!long_indel)
      for (int n = static_cast<int>(g() % 3); n > 0; --n) rd[g() % rd.size()] = static_cast<uint8_t>(g() % 4);
    const int L = static_cast<int>(rd.size());
    int dlo = INT_MIN / 2, dhi = INT_MAX / 2;
    if (g() % (long_indel ? 3 : 2) == 0) {
      dlo = -L - 5 + static_cast<int>(g() % static_cast<uint64_t>(L + W + 5));
      dhi = dlo + static_cast<int>(g() % 30);
      ++in_band;
    }
    ++cases;
    const int want = gap2_oracle(rd, t, s, dlo, dhi);
    const int got = gap2_best(rd.data(), L, t.data(), W, s, w, dlo, dhi);
    CHECK(got == want, "gap2 case %d (L %d W %d band [%d, %d]): best %d, brute force %d", it, L, W, dlo, dhi, got,
          want);
    Gap2Aln a;
    const bool ok = gap2_align(rd.data(), L, t.data(), W, s, w, a, dlo, dhi);
    CHECK(ok == (want > gap2_detail::kNeg), "gap2 case %d: aligned %d, brute force %d", it, ok, want);
    if (!ok) continue;
    ++aligned;
    CHECK(a.score == want, "gap2 case %d: alignment scores %d, brute force %d", it, a.score, want);
    const int n = static_cast<int>(a.cigar.size());
    CHECK(gap2_score(rd.data(), L, t.data() + a.tstart, a.cigar.data(), n, s) == a.score,
          "gap2 case %d: the CIGAR rescores to %d, not %d", it, gap2_score(rd.data(), L, t.data() + a.tstart,
                                                                           a.cigar.data(), n, s), a.score);
    // It covers the read, starts and ends with an aligned base, keeps every
    // cell in the window and the band, and has a.nm edits.
    int i = 0, jj = a.tstart, nm = 0;
    bool inside = a.tstart >= 0, ends_ok = n > 0;
    bool has_long = false;
    for (int q = 0; q < n; ++q) {
      const int len = static_cast<int>(a.cigar[q] >> 4), op = static_cast<int>(a.cigar[q] & 0xF);
      const bool edge = q == 0 || q == n - 1;
      if (op == 4) {
        ends_ok = ends_ok && edge;
        i += len;
        continue;
      }
      if (op == 0) {
        for (int z = 0; z < len; ++z, ++i, ++jj) {
          inside = inside && jj - i >= dlo && jj - i <= dhi;
          nm += !(rd[static_cast<size_t>(i)] == t[static_cast<size_t>(jj)] && rd[static_cast<size_t>(i)] < 4);
        }
      } else {
        ends_ok = ends_ok && !edge && (a.cigar[q - 1] & 0xF) != 4 && (a.cigar[q + 1] & 0xF) != 4;
        has_long = has_long || len >= 12;
        for (int z = 0; z < len; ++z) {
          const int d = op == 1 ? jj - i - 1 : jj + 1 - i;  // cell (i + 1, jj) or (i, jj + 1)
          inside = inside && d >= dlo && d <= dhi;
          if (op == 1) ++i;
          else ++jj;
        }
        nm += len;
      }
    }
    with_long += has_long;
    CHECK(i == L && jj <= W && inside && ends_ok && nm == a.nm,
          "gap2 case %d: bad alignment (covers %d of %d, ends at %d of %d, in band %d, ends %d, NM %d vs %d)", it, i, L,
          jj, W, inside, ends_ok, nm, a.nm);
  }
  std::fprintf(stderr, "gap2: %d cases against the brute force (%d banded), %d aligned, %d with a gap of 12+\n", cases,
               in_band, aligned, with_long);
  CHECK(with_long >= 40, "gap2: only %d alignments with a long gap", with_long);

  // long_gap_alignment at a locus: planted indels in a contig [lo, hi) of
  // random sequence. Each read's certified alignment (as CERTA reports it)
  // clips the far side of the indel; the realignment is known exactly
  // because the bases next to each gap differ from those that would let it
  // slide.
  std::vector<uint8_t> ref(4000);
  for (auto& b : ref) b = static_cast<uint8_t>(g() % 4);
  const int64_t lo = 500, hi = 3500;
  auto seg = [&](int64_t a, int64_t b) { return std::vector<uint8_t>(ref.begin() + a, ref.begin() + b); };
  auto other = [&](uint8_t b) { return static_cast<uint8_t>((b + 1 + g() % 3) % 4); };
  auto cigar_str = [](const uint32_t* c, int n) {
    std::string out;
    for (int q = 0; q < n; ++q) out += std::to_string(c[q] >> 4) + "MIDNS"[c[q] & 0xF];
    return out;
  };
  struct Case {
    const char* what;
    std::vector<uint8_t> read;
    int64_t pos;               // the certified alignment
    std::vector<uint32_t> cig;
    bool realign;              // expected
    int64_t new_pos;
    const char* new_cig;
    int new_as;                // BWA-MEM's score of the realignment
  };
  auto M = [](int n) { return static_cast<uint32_t>(n) << 4; };
  auto S = [](int n) { return (static_cast<uint32_t>(n) << 4) | 4; };
  std::vector<Case> cs;
  {  // a 30-base insertion 25 bases before the read's end: 95M55S -> 95M30I25M
    std::vector<uint8_t> r = seg(1000, 1095), x(30);
    for (auto& b : x) b = static_cast<uint8_t>(g() % 4);
    x.front() = other(ref[1095]);
    x.back() = other(ref[1094]);
    r.insert(r.end(), x.begin(), x.end());
    const auto b = seg(1095, 1120);
    r.insert(r.end(), b.begin(), b.end());
    cs.push_back({"insertion of 30", r, 1000, {M(95), S(55)}, true, 1000, "95M30I25M", 120 - 36});
  }
  {  // the same on the read's left: 55S95M -> 25M30I95M
    std::vector<uint8_t> r = seg(1500, 1525), x(30);
    for (auto& b : x) b = static_cast<uint8_t>(g() % 4);
    x.front() = other(ref[1525]);
    x.back() = other(ref[1524]);
    r.insert(r.end(), x.begin(), x.end());
    const auto b = seg(1525, 1620);
    r.insert(r.end(), b.begin(), b.end());
    cs.push_back({"insertion of 30, left", r, 1525, {S(55), M(95)}, true, 1500, "25M30I95M", 120 - 36});
  }
  {  // a 40-base deletion 40 bases before the end: 110M40S -> 110M40D40M
    ref[2150] = other(ref[2110]);
    ref[2149] = other(ref[2109]);
    std::vector<uint8_t> r = seg(2000, 2110);
    const auto b = seg(2150, 2190);
    r.insert(r.end(), b.begin(), b.end());
    cs.push_back({"deletion of 40", r, 2000, {M(110), S(40)}, true, 2000, "110M40D40M", 150 - 46});
  }
  {  // a 12-base insertion, 13 bases after it: BWA-MEM ties, the two-piece cost does not
    std::vector<uint8_t> r = seg(2500, 2625), x(12);
    for (auto& b : x) b = static_cast<uint8_t>(g() % 4);
    x.front() = other(ref[2625]);
    x.back() = other(ref[2624]);
    r.insert(r.end(), x.begin(), x.end());
    const auto b = seg(2625, 2638);
    r.insert(r.end(), b.begin(), b.end());
    cs.push_back({"insertion of 12", r, 2500, {M(125), S(25)}, true, 2500, "125M12I13M", 138 - 18});
  }
  {  // a 5-base insertion: the realignment beats this clip but has no long gap, so it is not shown
    std::vector<uint8_t> r = seg(1200, 1295), x(5);
    for (auto& b : x) b = static_cast<uint8_t>(g() % 4);
    r.insert(r.end(), x.begin(), x.end());
    const auto b = seg(1295, 1345);
    r.insert(r.end(), b.begin(), b.end());
    cs.push_back({"insertion of 5", r, 1200, {M(95), S(55)}, false, 0, "", 0});
  }
  {  // a clip of random bases: nothing to realign
    std::vector<uint8_t> r = seg(1800, 1930);
    for (int n = 0; n < 20; ++n) r.push_back(static_cast<uint8_t>(g() % 4));
    cs.push_back({"random clip", r, 1800, {M(130), S(20)}, false, 0, "", 0});
  }
  {  // a deletion of 40 at the contig's end: the window stops at hi
    ref[hi - 50] = other(ref[hi - 90]);
    ref[hi - 51] = other(ref[hi - 91]);
    std::vector<uint8_t> r = seg(hi - 200, hi - 90);
    const auto b = seg(hi - 50, hi - 10);
    r.insert(r.end(), b.begin(), b.end());
    cs.push_back({"deletion of 40 at the contig end", r, hi - 200, {M(110), S(40)}, true, hi - 200, "110M40D40M",
                  150 - 46});
  }
  {  // the clipped end continues past the contig's end, where no alignment may go
    std::vector<uint8_t> r = seg(hi - 150, hi - 40);
    const auto b = seg(hi + 10, hi + 50);
    r.insert(r.end(), b.begin(), b.end());
    cs.push_back({"deletion into the next contig", r, hi - 150, {M(110), S(40)}, false, 0, "", 0});
  }
  int realigned = 0;
  for (const Case& c : cs) {
    Result r{};
    r.ref_pos = c.pos;
    r.n_cigar = static_cast<uint8_t>(c.cig.size());
    std::copy(c.cig.begin(), c.cig.end(), r.cigar);
    const int L = static_cast<int>(c.read.size());
    r.score = static_cast<int16_t>(bwa_score_of(c.read.data(), ref.data() + c.pos, r.cigar, r.n_cigar));
    Result out{};
    const bool got = long_gap_alignment(ref.data(), lo, hi, c.read.data(), L, r, w, &out);
    CHECK(got == c.realign, "long gaps, %s: realigned %d, expected %d", c.what, got, c.realign);
    if (!got || !c.realign) continue;
    ++realigned;
    const std::string cig = cigar_str(out.cigar, out.n_cigar);
    CHECK(out.ref_pos == c.new_pos && cig == c.new_cig, "long gaps, %s: %lld %s, expected %lld %s", c.what,
          static_cast<long long>(out.ref_pos), cig.c_str(), static_cast<long long>(c.new_pos), c.new_cig);
    CHECK(out.score == c.new_as && out.score == bwa_score_of(c.read.data(), ref.data() + out.ref_pos, out.cigar,
                                                             out.n_cigar),
          "long gaps, %s: AS %d, expected %d", c.what, out.score, c.new_as);
    CHECK(out.score <= r.score, "long gaps, %s: the realignment scores above the certified one under BWA-MEM", c.what);
  }
  std::fprintf(stderr, "long gaps: %zu planted loci, %d realigned as expected\n", cs.size(), realigned);
}

// --near-copies cap (near_copy, near_cap, apply_near_cap). Mate x of a proper
// pair (its partner y 600 bases on, reverse) lies at P in one of these:
//  - a tandem array of period 40 (x also aligns exactly 40 and 80 bases on):
//    a copy, MAPQ 0;
//  - period 8, the smallest shift BWA-MEM keeps for 150 bases: MAPQ 0;
//  - period 7 (x aligns exactly 7 on, which BWA-MEM drops as redundant; 14
//    on it is clipped by 7): no copy close enough to cap;
//  - unique, with an exact copy 250 on (beside it, in y's window): MAPQ 0;
//  - period 40 with one substitution in the copy: margin 5, MAPQ 30 (27 on
//    BWA-MEM's scale through the pair model's Phred);
//  - split by 120 bases the band cannot span (x aligns its first half and
//    clips the rest; its second half aligns alone 120 on): no copy. The
//    other half scores 70, below the window search's threshold, so pieces of
//    150 bases never compete; competes() is checked on its own;
//  - unique: no copy.
// Without the partner (unpaired), only starts within L of x's are searched.
void test_near_copies(std::mt19937_64& g) {
  const int L = 150;
  std::vector<uint8_t> c1 = random_seq(g, 64000);
  // A periodic stretch [p, p + len) of period `per`, with the bases around
  // it breaking the period (so shifted alignments end at its edges).
  auto periodic = [&](int64_t p, int per, int len) {
    for (int i = per; i < len; ++i) c1[p + i] = c1[p + i - per];
    for (int i = 0; i < 2 * per; ++i) {
      c1[p + len + i] = static_cast<uint8_t>((c1[p + len + i - per] + 1) % 4);
      c1[p - 1 - i] = static_cast<uint8_t>((c1[p - 1 - i + per] + 1) % 4);
    }
  };
  const int64_t P40 = 4000, P8 = 12000, P7 = 20000, PB = 28000, PM = 36000, PS = 44000, PU = 52000;
  periodic(P40, 40, L + 80);
  periodic(P8, 8, L + 8);
  periodic(P7, 7, L + 7);
  std::copy(c1.begin() + PB, c1.begin() + PB + L, c1.begin() + PB + 250);
  periodic(PM, 40, L + 40);
  c1[PM + L + 20] = static_cast<uint8_t>((c1[PM + L + 20] + 1) % 4);  // the copy 40 on: read base 130
  // Split: x is c1[PS, PS + 75) then c1[PS + 195, PS + 270).
  std::vector<uint8_t> xs(c1.begin() + PS, c1.begin() + PS + 75);
  xs.insert(xs.end(), c1.begin() + PS + 195, c1.begin() + PS + 270);
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  ref.names.push_back("chr1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c1.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  const int64_t off = static_cast<int64_t>(ref.offsets[0]);
  PairScratch psc;
  auto aln = [&](int64_t pos, int strand, int m, int clip, int score) {  // mM clipS at pos
    Result r{};
    r.ref_pos = off + pos;
    r.strand = static_cast<uint8_t>(strand);
    r.n_cigar = 0;
    r.cigar[r.n_cigar++] = (static_cast<uint32_t>(m) << 4) | kOpM;
    if (clip) r.cigar[r.n_cigar++] = (static_cast<uint32_t>(clip) << 4) | kOpS;
    r.score = static_cast<int16_t>(score);
    return r;
  };
  struct Case { const char* what; int64_t p; int m, clip, score, want, cap; };
  const Case cases[] = {
      {"period 40", P40, L, 0, L, L, 0},     {"period 8", P8, L, 0, L, L, 0},
      {"period 7", P7, L, 0, L, kNoSub, 60}, {"copy beside", PB, L, 0, L, L, 0},
      {"one substitution", PM, L, 0, L, L - 5, 30},
      {"split by 120", PS, 75, 75, 75 - kClip, kNoSub, 60}, {"unique", PU, L, 0, L, kNoSub, 60},
  };
  for (const Case& c : cases) {
    const std::vector<uint8_t> x = c.p == PS ? xs : std::vector<uint8_t>(c1.begin() + c.p, c1.begin() + c.p + L);
    const Result ax = aln(c.p, 0, c.m, c.clip, c.score);
    CHECK(rescore_affine(view, ax, x) == c.score, "near copies, %s: x's alignment scores %d", c.what,
          rescore_affine(view, ax, x));
    std::vector<uint8_t> yf(c1.begin() + c.p + 600, c1.begin() + c.p + 600 + L), y(yf.rbegin(), yf.rend());
    for (auto& b : y) b = static_cast<uint8_t>(3 - b);
    const Result ay = aln(c.p + 600, 1, L, 0, L);
    const int need = near_need(c.score, L, true);
    const int v = near_copy(view, 850, 12, ax, &ay, x.data(), L, need, psc);
    const int cap = near_cap(c.score, v, L, true);
    // Period 7: the copies 7 on (redundant) and 14 on (clipped) are no copy
    // that can cap; whatever is found scores at or below need.
    CHECK(c.want == kNoSub ? (v == kNoSub && cap == 60) : (v == c.want && cap == c.cap),
          "near copies, %s: XK %d, cap %d (want %d, %d)", c.what, v, cap, c.want, c.cap);
    CHECK(near_copy(view, 850, 12, ay, &ax, y.data(), L, near_need(L, L, true), psc) == kNoSub,
          "near copies, %s: the unique partner has a copy", c.what);
  }
  // BWA-MEM's mask_level: 60M40S and 45S55M of a 100-base read overlap on 15
  // read bases, under half of 55; 60M40S and 30S70M on 30, over half of 60.
  {
    const Result a = aln(0, 0, 60, 40, 55);
    Result b{}, c{};
    b.n_cigar = c.n_cigar = 2;
    b.cigar[0] = (45u << 4) | kOpS;
    b.cigar[1] = (55u << 4) | kOpM;
    c.cigar[0] = (30u << 4) | kOpS;
    c.cigar[1] = (70u << 4) | kOpM;
    CHECK(!competes(a, b, 100) && competes(a, c, 100) && competes(a, a, 100),
          "near copies: mask_level %d %d %d", competes(a, b, 100), competes(a, c, 100), competes(a, a, 100));
  }
  // Unpaired: starts within L of x's only. Period 40's copies are there; the
  // copy beside (250 on) is not.
  {
    const std::vector<uint8_t> x(c1.begin() + P40, c1.begin() + P40 + L), xb(c1.begin() + PB, c1.begin() + PB + L);
    const int v = near_copy(view, 850, 12, aln(P40, 0, L, 0, L), nullptr, x.data(), L, near_need(L, L, false), psc);
    const int vb = near_copy(view, 850, 12, aln(PB, 0, L, 0, L), nullptr, xb.data(), L, near_need(L, L, false), psc);
    CHECK(v == L && near_cap(L, v, L, false) == 0 && vb == kNoSub,
          "near copies, unpaired: XK %d (want %d) and %d beside (want none)", v, L, vb);
    // The single-end formula: a margin of 5 on 150 bases.
    CHECK(near_cap(L, L - 5, L, false) == mapq_se(L, L - 5, L) && near_need(L, L, false) == L - 17 &&
              near_need(L, L, true) == L - 10,
          "near copies: single-end cap %d, needs %d and %d", near_cap(L, L - 5, L, false), near_need(L, L, false),
          near_need(L, L, true));
  }
  // The cap on the scale written.
  {
    Placement p;
    p.mapped = true;
    p.mapq = 60;
    p.xq = 50;
    apply_near_cap(p, 30, false);  // the point MAPQ
    CHECK(p.mapq == 30 && p.xq == 30 && p.near_capped, "near cap, point MAPQ: %d, XQ %d", p.mapq, p.xq);
    Placement q;
    q.mapped = true;
    q.phred = 35;
    q.mapq = bwa_scale(35);
    q.xq = 20;
    apply_near_cap(q, 30, true);  // the pair model on BWA-MEM's scale: Phred 6 is 27 there, 7 is 32
    CHECK(q.phred == 6 && q.mapq == 27 && q.xq == 20 && q.near_capped, "near cap, --mapq pair (bwa): XP %d, MAPQ %d",
          q.phred, q.mapq);
    Placement r;
    r.mapped = true;
    r.phred = r.mapq = 35;
    apply_near_cap(r, 0, false);  // --mapq-scale phred, a tie
    CHECK(r.phred == 0 && r.mapq == 0, "near cap, --mapq pair (phred): XP %d, MAPQ %d", r.phred, r.mapq);
    Placement u;
    u.mapped = true;
    u.mapq = 60;
    u.phred = 50;
    apply_near_cap(u, 60, true);  // no copy: unchanged
    CHECK(u.mapq == 60 && u.phred == 50 && !u.near_capped, "near cap 60 changed MAPQ %d, XP %d", u.mapq, u.phred);
  }
  std::fprintf(stderr, "near copies: tandem copies 40 and 8 on, a copy beside and a copy with one substitution "
                       "cap MAPQ (0, 0, 0, 30); 7 on, a split read and a unique one do not\n");
}

// --far-copies cap. A 1,000-base element has a second copy 30,000 bases on,
// with one substitution in mate y's part. The pair in the first copy scores
// 300; the pair in the second moves both mates and scores 295, out of the
// partner's window (no near copy). So each mate's MAPQ is capped at
// BWA-MEM's for a pair margin of 5 (30). A pair whose mate y lies in the
// unique flank has no other pair: x's second copy is not in y's window. In
// place_pair, a mate with a tandem copy in its partner's window moves there,
// and the other pair found moves that mate only.
void test_far_copies(std::mt19937_64& g) {
  const int L = 150;
  auto rc = [](std::vector<uint8_t> v) {
    std::reverse(v.begin(), v.end());
    for (auto& c : v) c = static_cast<uint8_t>(3 - c);
    return v;
  };
  std::vector<uint8_t> c1 = random_seq(g, 60000);
  const int64_t P1 = 10000, P2 = 40000;
  std::copy(c1.begin() + P1, c1.begin() + P1 + 1000, c1.begin() + P2);
  c1[P2 + 675] = static_cast<uint8_t>((c1[P2 + 675] + 1) % 4);
  const int64_t PT = 50000;  // x's tandem copy 300 bases on, one substitution in the first
  std::copy(c1.begin() + PT, c1.begin() + PT + L, c1.begin() + PT + 300);
  c1[PT + 50] = static_cast<uint8_t>((c1[PT + 50] + 1) % 4);
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  ref.names.push_back("chr1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c1.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  const int64_t off = static_cast<int64_t>(ref.offsets[0]);
  PairParams pp;
  pp.se = Params{5, 256};
  std::unique_ptr<Workspace> w1(new Workspace), w2(new Workspace);
  PairScratch psc;
  const std::vector<uint8_t> x(c1.begin() + P1 + 100, c1.begin() + P1 + 100 + L),
      y = rc({c1.begin() + P1 + 600, c1.begin() + P1 + 600 + L});
  const std::vector<uint8_t> xf(c1.begin() + P1 + 800, c1.begin() + P1 + 800 + L),
      yf = rc({c1.begin() + P1 + 1300, c1.begin() + P1 + 1300 + L});
  for (int exact = 0; exact < 2; ++exact) {
    pp.moved_exact = exact == 1;
    Result r[2];
    const PairOut po = certify_pair(view, pp, x.data(), L, y.data(), L, *w1, *w2, psc, r[0], r[1]);
    CHECK(po.certified && po.score == 300 && r[0].ref_pos == off + P1 + 100 && r[1].ref_pos == off + P1 + 600 &&
              po.sub >= 295 && r[0].sub_found == 295 && r[0].sub_moved == 295 && r[1].sub_moved == 295,
          "far copies (moved_exact %d): certified %d, score %d at %lld and %lld, S2 %d, found %d, per mate %d/%d",
          exact, po.certified, po.score, static_cast<long long>(r[0].ref_pos - off),
          static_cast<long long>(r[1].ref_pos - off), po.sub, r[0].sub_found, r[0].sub_moved, r[1].sub_moved);
    Result q[2];
    const PairOut pq = certify_pair(view, pp, xf.data(), L, yf.data(), L, *w1, *w2, psc, q[0], q[1]);
    CHECK(pq.certified && pq.score == 300 && q[0].sub_found == kNoSub && q[0].sub_moved == kNoSub &&
              q[1].sub_moved == kNoSub,
          "far copies, mate in the flank (moved_exact %d): certified %d, score %d, found %d, per mate %d/%d", exact,
          pq.certified, pq.score, q[0].sub_found, q[0].sub_moved, q[1].sub_moved);
  }
  // place_pair: x placed at PT (145), y at PT + 600 (150). The window around
  // y finds x's copy at PT + 300 (150): the pair there (300) beats the pair
  // at the placements (295) by 5, x moves (MR), and that other pair has x
  // elsewhere but y where it is.
  {
    auto aln = [&](int64_t pos, int strand, int score) {
      Placement p;
      p.mapped = true;
      p.r.ref_pos = off + pos;
      p.r.strand = static_cast<uint8_t>(strand);
      p.r.n_cigar = 1;
      p.r.cigar[0] = (static_cast<uint32_t>(L) << 4) | kOpM;
      p.r.score = static_cast<int16_t>(score);
      p.r.certified = 1;
      p.r.tier = kTierS1;
      p.r.n_best = 1;
      return p;
    };
    const std::vector<uint8_t> xt(c1.begin() + PT + 300, c1.begin() + PT + 300 + L),
        yt = rc({c1.begin() + PT + 600, c1.begin() + PT + 600 + L});
    const Placement se[2] = {aln(PT, 0, L - 5), aln(PT + 600, 1, L)};
    const RepeatOut* none[2] = {nullptr, nullptr};
    const uint8_t* cp[2] = {xt.data(), yt.data()};
    const int Ls[2] = {L, L};
    auto contig_of = [&](int64_t pos) { return ref.contig_of(pos); };
    Placement o[2];
    const bool p = place_pair(view, 850, 12, se, none, cp, Ls, psc, contig_of, o);
    CHECK(p && o[0].r.ref_pos == off + PT + 300 && o[0].r.tier == kTierMR && o[1].r.ref_pos == off + PT + 600 &&
              o[0].pair_gap == 5 && o[0].far == 295 && o[1].far == kNoSub,
          "far copies, place_pair: proper %d, x at %lld (tier %d), y at %lld, gap %d, far %d/%d", p,
          static_cast<long long>(o[0].r.ref_pos - off), o[0].r.tier, static_cast<long long>(o[1].r.ref_pos - off),
          o[0].pair_gap, o[0].far, o[1].far);
  }
  // The cap on the scale written: a margin of 5 is MAPQ 30; on BWA-MEM's
  // scale the model's Phred 6 is 27, 7 is 32. A tie gives 0; no other pair
  // found changes nothing.
  auto placed = [](int phred, int xq, int far) {
    Placement p;
    p.mapped = true;
    p.phred = phred;
    p.mapq = bwa_scale(phred);
    p.xq = xq;
    p.far = far;
    return p;
  };
  Placement a = placed(35, 40, 295), t = placed(35, 40, 300), u = placed(35, 40, kNoSub);
  apply_far_cap(a, 300, true);
  apply_far_cap(t, 300, true);
  apply_far_cap(u, 300, true);
  CHECK(a.phred == 6 && a.mapq == 27 && a.xq == 27 && a.far_capped && !a.near_capped,
        "far cap, margin 5: XP %d, MAPQ %d, XQ %d", a.phred, a.mapq, a.xq);
  CHECK(t.phred == 0 && t.mapq == 0 && t.xq == 0 && t.far_capped, "far cap, a tie: XP %d, MAPQ %d", t.phred, t.mapq);
  CHECK(u.phred == 35 && u.mapq == bwa_scale(35) && u.xq == 40 && !u.far_capped,
        "far cap, no other pair: XP %d, MAPQ %d, XQ %d", u.phred, u.mapq, u.xq);
  Placement m;  // the point MAPQ, no model
  m.mapped = true;
  m.mapq = 60;
  m.xq = 50;
  m.far = 298;
  apply_far_cap(m, 300, false);
  CHECK(m.mapq == 12 && m.xq == 12 && m.far_capped, "far cap, point MAPQ: %d, XQ %d", m.mapq, m.xq);
  std::fprintf(stderr, "far copies: the other copy's pair (295) caps both mates of a 300 pair (MAPQ %d); a mate in "
                       "the flank has no other pair\n",
               a.mapq);
}

// band_tiles (window_search's tiles): every alignment on pad + 1 diagonals
// inside a span lies wholly in one tile, and every tile in the span and at
// most BMAX wide, for every pad up to kPadMax and spans of 1 to 400.
void test_band_tiles() {
  long long n = 0, bad = 0;
  for (int pad = 0; pad <= kPadMax; ++pad)
    for (int len = 1; len <= 400; ++len) {
      const int64_t u0 = 1000, u1 = u0 + len - 1;
      std::vector<std::pair<int64_t, int>> ts;
      band_tiles(u0, u1, pad, [&](int64_t c, int w) {
        ts.push_back({c, w});
        return false;
      });
      for (const auto& tw : ts)
        bad += tw.first < u0 || tw.first + tw.second - 1 > u1 || tw.second < 1 || tw.second > BMAX;
      for (int64_t x = u0; x + pad <= u1; ++x, ++n) {
        bool in = false;
        for (const auto& tw : ts) in = in || (tw.first <= x && x + pad <= tw.first + tw.second - 1);
        bad += !in;
      }
    }
  CHECK(bad == 0, "band_tiles: %lld of %lld alignments or tiles out of place", bad, n);
  std::fprintf(stderr, "band tiles: each of %lld alignments in a tile\n", n);
}

// near_possible, the check before near_copy's search, and window_search's
// tiles: near_run's values, copies at the bound (mismatches spread evenly, so
// the longest exact run is the 37 or 13 bases the bound allows), near_copy
// with and without both, and window_search with and without its tiles
// on 400 windows: tandem and nearby copies shifted 8 to 700 bases either way
// with mismatches and indels around the threshold, tandem repeats of period 1
// to 6 and stretches of N; records forward and reverse, paired and not,
// clipped, and with mismatches of their own.
void test_near_sampled(std::mt19937_64& g) {
  CHECK(near_run(151, 141) == 73 && near_run(151, 134) == 37 && near_run(150, 133) == 37 &&
            near_run(151, 97) == 13 && near_run(150, 149) == 150 && near_run(150, 150) == 151,
        "near_run: %d %d %d %d %d %d", near_run(151, 141), near_run(151, 134), near_run(150, 133), near_run(151, 97),
        near_run(150, 149), near_run(150, 150));
  const int L = 150, kRegion = 3000, kRegions = 400;
  auto rnd = [&](int n) { return static_cast<int>(g() % static_cast<uint64_t>(n)); };
  std::vector<uint8_t> c1 = random_seq(g, static_cast<size_t>(kRegion) * (kRegions + 2));
  std::vector<int64_t> at(kRegions);
  for (int r = 0; r < kRegions; ++r) {
    const int64_t p = static_cast<int64_t>(r) * kRegion + 1000;
    at[r] = p;
    const int kind = r % 5;
    if (kind <= 2) {  // a copy of the read's stretch: mismatches spread evenly (0) or at random (1, 2), an indel (2)
      static const int shifts[] = {8, 9, 12, 20, 40, 75, 100, 149, 150, 151, 152, 300, 450, 600, 700};
      const int sh = shifts[rnd(15)] * (rnd(3) == 0 ? -1 : 1);
      std::vector<uint8_t> cp(c1.begin() + p, c1.begin() + p + L);
      const int m = rnd(6);
      for (int y = 0; y < m; ++y) {
        const int x = kind == 0 ? (y + 1) * L / (m + 1) : rnd(L);
        cp[x] = static_cast<uint8_t>((cp[x] + 1 + rnd(3)) % 4);
      }
      if (kind == 2) {
        const int x = 10 + rnd(L - 20), n = 1 + rnd(3);
        if (rnd(2)) {
          cp.erase(cp.begin() + x, cp.begin() + x + n);
        } else {
          for (int y = 0; y < n; ++y) cp.insert(cp.begin() + x, static_cast<uint8_t>(rnd(4)));
        }
      }
      std::copy(cp.begin(), cp.end(), c1.begin() + p + sh);
    } else if (kind == 3) {  // a tandem repeat over part of the read
      const int per = 1 + rnd(6), len = 30 + rnd(150);
      const int64_t a = p - 50 + rnd(100);
      for (int i = per; i < len; ++i) c1[a + i] = c1[a + i - per];
    } else {  // N near the read
      const int64_t a = p - 300 + rnd(600);
      const int len = 1 + rnd(40);
      for (int i = 0; i < len; ++i) c1[a + i] = 4;
    }
  }
  // The copy at the bound, 400 on from a read 1200 past the last region's.
  const int64_t pt = at[kRegions - 1] + 1200;
  {
    std::vector<uint8_t> cp(c1.begin() + pt, c1.begin() + pt + L);
    for (int x : {37, 75, 112}) cp[x] = static_cast<uint8_t>((cp[x] + 1) % 4);
    std::copy(cp.begin(), cp.end(), c1.begin() + pt + 400);
  }
  // The low bound, in a region of its own: 10 mismatches spread evenly, 400 on.
  const int64_t pl = static_cast<int64_t>(kRegion) * kRegions + 500;
  {
    std::vector<uint8_t> cp(c1.begin() + pl, c1.begin() + pl + L);
    for (int y = 0; y < 10; ++y) cp[(y + 1) * L / 11] = static_cast<uint8_t>((cp[(y + 1) * L / 11] + 1) % 4);
    std::copy(cp.begin(), cp.end(), c1.begin() + pl + 400);
  }
  // Single runs, in a region of their own: the 37 bases at 40 of a read, and
  // the 13 at 40 of another 1500 on, copied 400 on with a mismatch either
  // side, the rest random.
  const int64_t ps = static_cast<int64_t>(kRegion) * (kRegions + 1) + 300;
  for (int y = 0; y < 2; ++y) {
    const int64_t p = ps + 1500 * y, c = p + 400;
    const int n = y == 0 ? 37 : 13;
    std::copy(c1.begin() + p + 40, c1.begin() + p + 40 + n, c1.begin() + c + 40);
    c1[c + 39] = static_cast<uint8_t>((c1[p + 39] + 1) % 4);
    c1[c + 40 + n] = static_cast<uint8_t>((c1[p + 40 + n] + 1) % 4);
  }
  Reference ref;
  ref.seq.owned.assign(kContigPad, 4);
  ref.names.push_back("chr1");
  ref.offsets.push_back(ref.seq.owned.size());
  ref.lengths.push_back(c1.size());
  ref.seq.owned.insert(ref.seq.owned.end(), c1.begin(), c1.end());
  ref.seq.owned.insert(ref.seq.owned.end(), kContigPad, 4);
  Index ix = Index::build(ref, 14, 1, 4);
  const IndexView view = ix.view(ref);
  const int64_t off = static_cast<int64_t>(ref.offsets[0]);
  PairScratch psc;
  auto aln = [&](int64_t pos, int strand, int m, int clip, int score) {  // mM clipS at pos
    Result r{};
    r.ref_pos = off + pos;
    r.strand = static_cast<uint8_t>(strand);
    r.cigar[r.n_cigar++] = (static_cast<uint32_t>(m) << 4) | kOpM;
    if (clip) r.cigar[r.n_cigar++] = (static_cast<uint32_t>(clip) << 4) | kOpS;
    r.score = static_cast<int16_t>(score);
    return r;
  };
  auto revcomp = [](std::vector<uint8_t> s) {
    std::reverse(s.begin(), s.end());
    for (auto& b : s) b = b < 4 ? static_cast<uint8_t>(3 - b) : b;
    return s;
  };
  // The bound: a record scoring 143 in a proper pair needs 133, and the copy
  // scores 135 with runs of 37, 37, 36 and 37 in the partner's window.
  {
    const std::vector<uint8_t> x(c1.begin() + pt, c1.begin() + pt + L);
    const Result a = aln(pt, 0, L, 0, 143), partner = aln(pt + 600, 1, L, 0, L);
    const int need = near_need(143, L, true);
    int64_t xlo[1], xhi[1];
    diag_range(a, &xlo[0], &xhi[0]);
    xlo[0] -= near_shift(L) - 1;
    xhi[0] += near_shift(L) - 1;
    bool ok = true;  // wherever the window starts, so the pieces (22 apart) fall on every offset of the run
    for (int o = 0; o < 24; ++o)
      ok = ok && near_possible(view, x.data(), L, a.ref_pos - 250 - o, a.ref_pos + 600 + L + 10, need, xlo, xhi, 1);
    const int v = near_copy(view, 850, 12, a, &partner, x.data(), L, need, psc);
    CHECK(need == 133 && near_run(L, need) == 37 && ok && v == L - 15,
          "near check at the bound: need %d, run %d, possible %d, XK %d (want 133, 37, 1, %d)", need,
          near_run(L, need), ok, v, L - 15);
  }
  // The low bound: a record scoring 105 in a proper pair needs 95, the window
  // search's threshold is L - 54 = 96, and the copy scores 100 with runs of 12
  // and 13 bases.
  {
    const std::vector<uint8_t> x(c1.begin() + pl, c1.begin() + pl + L);
    const Result a = aln(pl, 0, L, 0, 105), partner = aln(pl + 600, 1, L, 0, L);
    const int need = near_need(105, L, true), t = std::max(need, L * kMatch - 7 - kPadMax);
    int64_t xlo[1], xhi[1];
    diag_range(a, &xlo[0], &xhi[0]);
    xlo[0] -= near_shift(L) - 1;
    xhi[0] += near_shift(L) - 1;
    bool ok = true;  // pieces 6 apart
    for (int o = 0; o < 8; ++o)
      ok = ok && near_possible(view, x.data(), L, a.ref_pos - 250 - o, a.ref_pos + 600 + L + std::max(0, L - t - 7), t,
                               xlo, xhi, 1);
    const int v = near_copy(view, 850, 12, a, &partner, x.data(), L, need, psc);
    CHECK(need == 95 && t == 96 && near_run(L, t) == 13 && ok && v == L - 50,
          "near check at the low bound: need %d, threshold %d, run %d, possible %d, XK %d (want 95, 96, 13, 1, %d)",
          need, t, near_run(L, t), ok, v, L - 50);
  }
  // The pieces on their own: a single run of K bases is let through wherever
  // the window starts (so the pieces, 22 and 6 apart, fall on every offset of
  // it), and the run of 37 is ruled out when K is 48.
  for (int y = 0; y < 2; ++y) {
    const int64_t p = ps + 1500 * y;
    const int n = y == 0 ? 37 : 13, t = y == 0 ? 133 : 96, s = n - std::min(16, n - 5) + 1;
    const std::vector<uint8_t> x(c1.begin() + p, c1.begin() + p + L);
    const Result a = aln(p, 0, L, 0, L);
    int64_t xlo[1], xhi[1];
    diag_range(a, &xlo[0], &xhi[0]);
    xlo[0] -= near_shift(L) - 1;
    xhi[0] += near_shift(L) - 1;
    int let = 0;
    for (int o = 0; o <= s + 1; ++o)
      let += near_possible(view, x.data(), L, a.ref_pos - 250 - o, a.ref_pos + 2 * L + 500, t, xlo, xhi, 1);
    const bool out = y == 1 || (near_run(L, 135) == 48 &&
                                !near_possible(view, x.data(), L, a.ref_pos - 250, a.ref_pos + 2 * L + 500, 135, xlo,
                                               xhi, 1));
    CHECK(near_run(L, t) == n && let == s + 2 && out,
          "near check, a single run of %d: K %d, let through from %d of %d starts, ruled out at K 48 %d", n,
          near_run(L, t), let, s + 2, out);
  }
  int cases = 0, found = 0, ruled_out = 0, let_through = 0, empty = 0;
  for (int r = 0; r < kRegions; ++r) {
    const int64_t p = at[r];
    for (int v = 0; v < 6; ++v) {
      std::vector<uint8_t> x(c1.begin() + p, c1.begin() + p + L);
      if (std::count(x.begin(), x.end(), static_cast<uint8_t>(4)) > 0) continue;
      const int k = v < 4 ? v : 0;  // the read's own mismatches
      for (int y = 0; y < k; ++y) {
        const int i = rnd(L);
        x[i] = static_cast<uint8_t>((x[i] + 1 + rnd(3)) % 4);
      }
      const bool clipped = v == 4, rev = v == 5 || (v == 1 && r % 2);
      const Result a = clipped ? aln(p, 0, L - 30, 30, L - 30 - kClip) : aln(p, rev, L, 0, L - 5 * k);
      const std::vector<uint8_t> codes = rev ? revcomp(x) : x;  // the read as sequenced
      for (int pp = 0; pp < 2; ++pp) {
        const Result partner = rev ? aln(p - 600, 0, L, 0, L) : aln(p + 600, 1, L, 0, L);
        const int need = near_need(a.score, L, pp);
        const int r0 = near_copy(view, 850, 12, a, pp ? &partner : nullptr, codes.data(), L, need, psc, false);
        const int r1 = near_copy(view, 850, 12, a, pp ? &partner : nullptr, codes.data(), L, need, psc);
        CHECK(r0 == r1, "near check, region %d (kind %d), case %d, %s: XK %d with the check, %d without", r, r % 5, v,
              pp ? "paired" : "unpaired", r1, r0);
        ++cases;
        found += r0 != kNoSub;
        if (!pp && !rev && !clipped) {  // the check on its own, unpaired forward: starts within L
          int64_t xlo[1], xhi[1];
          diag_range(a, &xlo[0], &xhi[0]);
          xlo[0] -= near_shift(L) - 1;
          xhi[0] += near_shift(L) - 1;
          const int t = std::max(need, L * kMatch - 7 - kPadMax);
          const bool ok = near_possible(view, x.data(), L, a.ref_pos - L, a.ref_pos + 2 * L + std::max(0, L - t - 7),
                                        t, xlo, xhi, 1);
          CHECK(ok || r0 == kNoSub, "near check, region %d: ruled out, yet XK %d", r, r0);
          ruled_out += !ok;
          // The tiles on their own: the same score, threshold and band.
          Band b0, b1;
          int t0, t1;
          const int64_t smin = a.ref_pos - L, smax = a.ref_pos + L;
          const int w0 = window_search(view, x.data(), L, smin, smax, 12, need, psc, &b0, &t0, xlo, xhi, 1, false);
          const int w1 = window_search(view, x.data(), L, smin, smax, 12, need, psc, &b1, &t1, xlo, xhi, 1, true);
          CHECK(w0 == w1 && t0 == t1 && (w0 == kNoSub || (b0.lo == b1.lo && b0.B == b1.B)),
                "near tiles, region %d: %d over %d in [%lld, +%d] with them, %d over %d in [%lld, +%d] without", r, w1,
                t1, static_cast<long long>(b1.lo), b1.B, w0, t0, static_cast<long long>(b0.lo), b0.B);
          let_through += ok;
          empty += ok && w0 == kNoSub;
        }
      }
    }
  }
  CHECK(found > 100 && ruled_out > 300 && empty > 30,
        "near check: %d of %d cases found a copy, %d ruled out, %d searched in vain (want > 100, > 300, > 30)", found,
        cases, ruled_out, empty);
  std::fprintf(stderr, "near check: the same XK with and without it in %d cases (%d with a copy); of the unpaired "
                       "forward ones it ruled out %d windows, and in %d of the %d let through the window search, "
                       "the same with and without tiles, found nothing\n", cases, found, ruled_out, empty, let_through);
}

int main(int argc, char** argv) {
  const uint64_t seed = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 20260927;
  std::fprintf(stderr, "seed %llu\n", static_cast<unsigned long long>(seed));
  std::mt19937_64 g(seed);
  {
    std::mt19937_64 gq(seed ^ 0x5eedf00dULL);  // its own stream: the other tests' data stay as they were
    test_fastq_scan(gq);
  }
  test_mate_suffix();
  test_iv_mapq();
  test_pr_mapq();
  test_cal_mapq();
  test_pair_model();
  {
    std::mt19937_64 gx(seed ^ 0x78716361ULL);  // its own stream
    test_xq_cap(gx);
  }
  test_chain();
  {
    std::mt19937_64 gv(seed ^ 0x766f746573ULL);  // its own stream: the other tests' data stay as they were
    test_tier_r_votes(gv);
  }
  {
    std::mt19937_64 gw(seed ^ 0x77696465ULL);  // its own stream
    test_tier_r_wide(gw);
  }
  {
    std::mt19937_64 gp(seed ^ 0x616c7473ULL);  // its own stream
    test_pair_alts(gp);
  }
  {
    std::mt19937_64 gj(seed ^ 0x6a6f696e74ULL);  // its own stream
    test_pair_votes(gj);
  }
  {
    std::mt19937_64 gt(seed ^ 0x74696573ULL);  // its own stream
    test_tie_order(gt);
  }
  {
    std::mt19937_64 ga(seed ^ 0x67617032ULL);  // its own stream
    test_gap2(ga);
  }
  {
    std::mt19937_64 gn(seed ^ 0x6e656172ULL);  // its own stream
    test_near_copies(gn);
  }
  {
    std::mt19937_64 gf(seed ^ 0x666172ULL);  // its own stream
    test_far_copies(gf);
  }
  {
    std::mt19937_64 gs(seed ^ 0x73616d706c65ULL);  // its own stream
    test_near_sampled(gs);
  test_band_tiles();
  }
  Reference ref = make_reference(g);
  // Adversarial reads for tier SL, planted before the index is built:
  //  (a) the read has a mismatch in most parts at its true locus (so few or
  //      no enumerated parts occur exactly there), and an exact copy of a
  //      piece of it is planted elsewhere as a slightly worse decoy, so the
  //      certificate threshold decides between the two;
  //  (b) a long deletion or insertion near a read end, so the optimum needs
  //      a wide band and competes with clipping.
  struct Planted { std::vector<uint8_t> seq; };
  std::vector<Planted> planted;
  {
    const int L = 150, P = part_count(L, 14, 4);
    auto& R = ref.seq.owned;
    for (int n = 0; n < 100; ++n) {
      const int64_t a = static_cast<int64_t>(ref.offsets[0]) + 1000 + static_cast<int64_t>(g() % 8000);
      std::vector<uint8_t> s(R.begin() + a, R.begin() + a + L);
      // One mismatch in each of `mut` random parts: the true alignment then
      // has exactly P - mut exact parts and scores L - 5 mut.
      const int mut = 2 + static_cast<int>(g() % (P - 1));
      int order[PMAX];
      for (int j = 0; j < P; ++j) order[j] = j;
      for (int j = P - 1; j > 0; --j) std::swap(order[j], order[g() % (j + 1)]);
      for (int y = 0; y < mut; ++y) {
        int off, len;
        part_geometry(L, P, order[y], &off, &len);
        const int x = off + 2 + static_cast<int>(g() % (len - 4));
        s[x] = static_cast<uint8_t>((s[x] + 1 + g() % 3) % 4);
      }
      // Decoy: an exact copy of a piece, scoring (y0 - x0) - 5 per clip.
      const int x0 = g() % 2 ? 0 : static_cast<int>(g() % 30), y0 = L - 5 - static_cast<int>(g() % 40);
      // Free stretches: chr1 32000-50000 and chr2 24000-40000.
      const int64_t d = n < 60 ? static_cast<int64_t>(ref.offsets[0]) + 32000 + n * 240
                               : static_cast<int64_t>(ref.offsets[1]) + 24000 + (n - 60) * 240;
      std::copy(s.begin() + x0, s.begin() + y0, R.begin() + d);
      planted.push_back({s});
    }
    for (int n = 0; n < 120; ++n) {
      const int c = static_cast<int>(g() % 2);
      const int64_t a = static_cast<int64_t>(ref.offsets[c]) + 1000 + static_cast<int64_t>(g() % 3000);
      // Gap lengths around the band limit, near a read end, where clipping
      // the short side competes with the gapped alignment.
      const int G = 8 + static_cast<int>(g() % 20);
      const int at = n % 2 ? 12 + static_cast<int>(g() % 16) : L - 12 - static_cast<int>(g() % 16);
      std::vector<uint8_t> s(R.begin() + a, R.begin() + a + at);
      if (n % 4 < 2) {  // deletion of G reference bases
        s.insert(s.end(), R.begin() + a + at + G, R.begin() + a + L + G);
      } else {          // insertion of G random bases
        std::vector<uint8_t> ins = random_seq(g, G);
        s.insert(s.end(), ins.begin(), ins.end());
        s.insert(s.end(), R.begin() + a + at, R.begin() + a + at + std::max(0, L - at - G));
      }
      s.resize(L);
      planted.push_back({s});
    }
  }
  // Adversarial pairs for tier PR: at the true locus mate 1 has k1
  // mismatches (in distinct parts) and mate 2 is exact; at a planted decoy
  // mate 1 is exact and mate 2 has kd mismatches, at a proper distance. The
  // two pair scores are close, either way round, so a loose bound or an early
  // stop picks the wrong pair.
  std::vector<std::pair<std::vector<uint8_t>, std::vector<uint8_t>>> decoy_pairs;
  {
    const int L = 150, P = part_count(L, 14, 4);
    auto& R = ref.seq.owned;
    auto rcv = [](std::vector<uint8_t> v) {
      std::reverse(v.begin(), v.end());
      for (auto& c : v) c = c < 4 ? static_cast<uint8_t>(3 - c) : c;
      return v;
    };
    for (int n = 0; n < 40; ++n) {
      const int F = 300 + static_cast<int>(g() % 150), Fd = 300 + static_cast<int>(g() % 100);
      const int64_t T = static_cast<int64_t>(ref.offsets[1]) + 1000 + static_cast<int64_t>(g() % 3000);
      std::vector<uint8_t> m1(R.begin() + T, R.begin() + T + L);
      const std::vector<uint8_t> fwd2(R.begin() + T + F - L, R.begin() + T + F);
      const int k1 = 1 + static_cast<int>(g() % 4), kd = 1 + static_cast<int>(g() % 6);
      int order[PMAX];
      for (int j = 0; j < P; ++j) order[j] = j;
      for (int j = P - 1; j > 0; --j) std::swap(order[j], order[g() % (j + 1)]);
      for (int y = 0; y < k1; ++y) {
        int off, len;
        part_geometry(L, P, order[y], &off, &len);
        const int x = off + 2 + static_cast<int>(g() % (len - 4));
        m1[x] = static_cast<uint8_t>((m1[x] + 1 + g() % 3) % 4);
      }
      // Decoy in chr1 12500-29500 (free): mate 1 exact, mate 2 with kd mismatches.
      const int64_t D = static_cast<int64_t>(ref.offsets[0]) + 12500 + 420 * n;
      std::copy(m1.begin(), m1.end(), R.begin() + D);
      std::vector<uint8_t> d2 = fwd2;
      for (int y = 0; y < kd; ++y) {
        const int x = static_cast<int>((y * L) / kd + g() % (L / kd));
        d2[x] = static_cast<uint8_t>((d2[x] + 1 + g() % 3) % 4);
      }
      std::copy(d2.begin(), d2.end(), R.begin() + D + Fd - L);
      decoy_pairs.push_back({m1, rcv(fwd2)});
    }
  }
  // Adversarial reads for the interval bounds (Aim 3), planted before the
  // index is built:
  //  (c) Lemma E tight: the read has 2 mismatches at its true locus (chr2
  //      1000-4000), and a decoy (chr2 34000-39850) equals the read except
  //      for its last 3 bases. The decoy's clipped alignment scores L - 8,
  //      above the true locus's L - 10, yet lies 3 edits away: outside
  //      radius 2, so only edit_bound(L, 3) = L - 8 covers it;
  //  (d) the own chain: a tandem array (16 copies of a 20-base unit, a
  //      period below the chain pad) in unique sequence (chr1 77000-83300).
  //      The read covers one end of the array (145 bases) and 5 flank
  //      bases; the copy of its tandem part 160 bases inside the array lies
  //      in the same chain, does not overlap the read's alignment, and
  //      scores L - 10 (above lo - 20, so tier R's SUB search must find
  //      it). Even n: the array's right end (copy to the left); odd n: its
  //      left end (copy to the right);
  //  (e) the SL floor (Aim 5): the read occurs exactly at its true locus
  //      (chr1 1000-9000), and a decoy (chr1 84000-89500) has one exact part
  //      and a mismatch in each of the other 7. With support 2 the decoy
  //      scores exactly the floor L - 35 and lies in no chain above it, so
  //      only the floor bounds SUB there;
  //  (f-i) tier SL at its other thresholds (local-only, 8 parts; support 2:
  //      floor L - 35, pad 28; support 3: floor L - 30, pad 23), on chr2
  //      7000-19000:
  //    f  the band pad: the read has a 27-bp deletion at a part boundary
  //       (117, gap 27 <= 28); a decoy clips 29 bases (116);
  //    g  the chain bound: the read is exact (150); one locus has a 1-bp
  //       deletion between parts (143, bound 150), another one mismatch (145,
  //       bound 145): SUB = 145 rests on evaluating a chain whose bound is
  //       2 above s2;
  //    h  chain splitting (support 3): a 12-bp deletion at a part boundary
  //       (132) against two decoys clipping 15 bases (130 each);
  //    i  the skip test: the read has one mismatch at its locus (145, bound
  //       145) against two loci with a 1-bp deletion (143 each, bound 150);
  //  (j) tier R, Theorem G at the read end (Aim 5): a 108-base element in 20
  //      copies (chr1 52000-58000), each after its own flank. The read is the
  //      last copy's 42-base flank, with mismatches at offsets 0, 20 and 34,
  //      then the element: three absent parts, then a stretch occurring 20
  //      times (> tau) up to the read end, which ends the partition. OPT is
  //      135, exactly U; the sampled copies score ~103. Charging the element
  //      as a fourth part would give U = 130.
  std::vector<std::vector<uint8_t>> bound_reads;
  {
    auto& R = ref.seq.owned;
    const int L = 150;
    for (int n = 0; n < 20; ++n) {
      const int64_t a = static_cast<int64_t>(ref.offsets[1]) + 1000 + static_cast<int64_t>(g() % 3000);
      std::vector<uint8_t> s(R.begin() + a, R.begin() + a + L);
      for (int y = 0; y < 2; ++y) {
        const int x = 10 + 60 * y + static_cast<int>(g() % 40);
        s[x] = static_cast<uint8_t>((s[x] + 1 + g() % 3) % 4);
      }
      std::vector<uint8_t> d = s;
      for (int x = L - 3; x < L; ++x) d[x] = static_cast<uint8_t>((s[x] + 1 + g() % 3) % 4);
      std::copy(d.begin(), d.end(), R.begin() + static_cast<int64_t>(ref.offsets[1]) + 34000 + 300 * n);
      bound_reads.push_back(s);
    }
    for (int n = 0; n < 10; ++n) {
      const int64_t at = static_cast<int64_t>(ref.offsets[0]) + 77000 + 700 * n;
      const std::vector<uint8_t> unit = random_seq(g, 20);
      for (int c = 0; c < 16; ++c) std::copy(unit.begin(), unit.end(), R.begin() + at + 20 * c);
      const int64_t from = n % 2 ? at - 5 : at + 175;
      bound_reads.push_back(std::vector<uint8_t>(R.begin() + from, R.begin() + from + L));
    }
    for (int n = 0; n < 10; ++n) {
      const int64_t a = static_cast<int64_t>(ref.offsets[0]) + 1000 + 800 * n;
      std::vector<uint8_t> s(R.begin() + a, R.begin() + a + L);
      std::vector<uint8_t> d = s;
      const int P = part_count(L, 14, 4), keep = static_cast<int>(g() % P);
      for (int j = 0; j < P; ++j) {
        if (j == keep) continue;
        int off, len;
        part_geometry(L, P, j, &off, &len);
        const int x = off + len / 2;
        d[x] = static_cast<uint8_t>((d[x] + 1 + g() % 3) % 4);
      }
      std::copy(d.begin(), d.end(), R.begin() + static_cast<int64_t>(ref.offsets[0]) + 84000 + 550 * n);
      bound_reads.push_back(s);
    }
    const int64_t c2 = static_cast<int64_t>(ref.offsets[1]);
    auto from = [&](int64_t a, int64_t b) { return std::vector<uint8_t>(R.begin() + a, R.begin() + b); };
    auto put = [&](int64_t at, const std::vector<uint8_t>& v) { std::copy(v.begin(), v.end(), R.begin() + at); };
    auto with_extra = [&](const std::vector<uint8_t>& v, int at) {  // one more reference base at read offset `at`
      std::vector<uint8_t> o(v.begin(), v.begin() + at);
      o.push_back(rand_base(g));
      o.insert(o.end(), v.begin() + at, v.end());
      return o;
    };
    auto changed = [&](std::vector<uint8_t> v, int at) {
      v[at] = static_cast<uint8_t>((v[at] + 1 + g() % 3) % 4);
      return v;
    };
    for (int n = 0; n < 6; ++n) {  // f
      const int64_t a = c2 + 7000 + 300 * n;
      std::vector<uint8_t> s = from(a, a + 76), tail = from(a + 103, a + 177);
      s.insert(s.end(), tail.begin(), tail.end());
      std::vector<uint8_t> d(s.begin(), s.begin() + 121);
      const std::vector<uint8_t> rnd = random_seq(g, 29);
      d.insert(d.end(), rnd.begin(), rnd.end());
      put(c2 + 8800 + 160 * n, d);
      bound_reads.push_back(s);
    }
    for (int n = 0; n < 6; ++n) {  // g
      const std::vector<uint8_t> s = from(c2 + 9800 + 160 * n, c2 + 9950 + 160 * n);
      put(c2 + 10800 + 320 * n, with_extra(s, 76));
      put(c2 + 10960 + 320 * n, changed(s, 47));
      bound_reads.push_back(s);
    }
    for (int n = 0; n < 6; ++n) {  // h
      const int64_t a = c2 + 12800 + 180 * n;
      std::vector<uint8_t> s = from(a, a + 76), tail = from(a + 88, a + 162);
      s.insert(s.end(), tail.begin(), tail.end());
      for (int k = 0; k < 2; ++k) {
        std::vector<uint8_t> d(s.begin(), s.begin() + 135);
        const std::vector<uint8_t> rnd = random_seq(g, 15);
        d.insert(d.end(), rnd.begin(), rnd.end());
        put(c2 + 13900 + 320 * n + 160 * k, d);
      }
      bound_reads.push_back(s);
    }
    for (int n = 0; n < 6; ++n) {  // i
      const std::vector<uint8_t> loc = from(c2 + 15900 + 160 * n, c2 + 16050 + 160 * n);
      const std::vector<uint8_t> s = changed(loc, 47);
      put(c2 + 16900 + 320 * n, with_extra(s, 76));
      put(c2 + 17060 + 320 * n, with_extra(s, 76));
      bound_reads.push_back(s);
    }
    for (int n = 0; n < 2; ++n) {  // j
      const std::vector<uint8_t> elem = random_seq(g, 108);
      int64_t last = 0;
      for (int c = 0; c < 20; ++c) {
        last = static_cast<int64_t>(ref.offsets[0]) + 52000 + 300 * c + 150 * n;
        put(last, elem);
      }
      std::vector<uint8_t> s = from(last - 42, last);
      for (int x : {0, 20, 34}) s = changed(s, x);
      s.insert(s.end(), elem.begin(), elem.end());
      bound_reads.push_back(s);
    }
  }
  Index ix = Index::build(ref, 14, 4, 4);
  const IndexView view = ix.view(ref);
  // Round trip through the on-disk format: with q = 14 the file stores only
  // 16-bit key suffixes and is memory-mapped; results must not change.
  // Per process: parallel runs in one directory must not share the file.
  const std::string tmp = "test_certa." + std::to_string(getpid()) + ".tmp.cidx";
  save_index(tmp, ref, ix);
  Reference ref_m;
  Index ix_m;
  load_index(tmp, ref_m, ix_m);
  std::remove(tmp.c_str());  // the mapping stays valid until ix_m is gone
  const IndexView view_m = ix_m.view(ref_m);
  CHECK(view_m.keys16 != nullptr, "saved index should use 16-bit keys (q=14)");
  // v4 files: 8 key bits per entry or none, the rest read from the
  // reference. The same ranges, so the same results (mapped below, as
  // view_m).
  const int kshift = 2 * ix.q - ix.dir_bits;
  CHECK(kshift > 8 && kshift <= 16, "test index: 2q - dir_bits = %d, not in (8, 16]", kshift);
  V4Copies c4;
  v4_copies(ref, ix, c4);
  const IndexView view_m8 = c4.i8.view(c4.r8), view_m0 = c4.i0.view(c4.r0);
  const uint64_t v4_tried = check_v4_ranges(ref, ix, c4, seed + 41);
  std::fprintf(stderr, "v4 index (q=14 s=4, %d key bits below the bucket): %llu lookups equal with 8 and 0 bits\n",
               kshift, static_cast<unsigned long long>(v4_tried));
  // The file stores the directory as 64 bits, memory holds it as 32.
  CHECK(ix_m.dir.size() == ix.dir.size() &&
            std::equal(ix.dir.data(), ix.dir.data() + ix.dir.size(), ix_m.dir.data()),
        "directory changed by the round trip");
  {
    // A directory offset that 32 bits cannot hold is rejected on load.
    save_index(tmp, ref, ix);
    {
      std::fstream f(tmp, std::ios::in | std::ios::out | std::ios::binary);
      f.seekp(-8, std::ios::end);  // the directory's last entry ends the file
      const uint64_t big = (uint64_t(1) << 32) + ix.pos.size();
      f.write(reinterpret_cast<const char*>(&big), sizeof big);
    }
    Reference r;
    Index x;
    bool thrown = false;
    try {
      load_index(tmp, r, x);
    } catch (const std::runtime_error&) {
      thrown = true;
    }
    std::remove(tmp.c_str());
    CHECK(thrown, "a directory offset beyond 2^32 - 1 accepted");
  }

  // Reads: from unique sequence, repeat copies, the exact duplicate, the
  // tandem repeat and near the N run; with 0..7 edits; plus random reads.
  struct Sim { std::vector<uint8_t> seq; int edits; };
  std::vector<Sim> reads;
  const int64_t anchors[] = {-1, -1, -1, 10000, 30000, 50000, 75000, 59900, 60250, 66000};
  for (int n = 0; n < 480; ++n) {
    int L = (n % 4 == 0) ? 110 : 150;
    std::vector<uint8_t> s;
    int edits = static_cast<int>(g() % 8);
    if (n % 25 == 0) {
      s = random_seq(g, L);
      edits = -1;
    } else {
      int c = static_cast<int>(g() % 2);
      int64_t a = anchors[g() % 10];
      int64_t start = a >= 0 && c == 0 ? a + static_cast<int64_t>(g() % 1500)
                                       : static_cast<int64_t>(g() % (ref.lengths[c] - L - 20));
      start += static_cast<int64_t>(ref.offsets[c]);
      s.assign(ref.seq.owned.begin() + start, ref.seq.owned.begin() + start + L + 10);
      mutate(g, s, edits);
      s.resize(L);
      if (g() % 2) {  // reverse strand
        std::vector<uint8_t> rc(L);
        for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
        s.swap(rc);
      }
    }
    if (n % 40 == 7) s[g() % L] = 4;  // an N in the read
    reads.push_back({s, edits});
  }
  for (auto& pl : planted) {
    std::vector<uint8_t> s = pl.seq;
    if (g() % 2) {
      const int L = static_cast<int>(s.size());
      std::vector<uint8_t> rc(L);
      for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
      s.swap(rc);
    }
    reads.push_back({s, -1});
  }
  // Reads for tier SL: an adapter-like random tail or head, or a chimera of
  // two loci, with 0..3 further edits.
  for (int n = 0; n < 120; ++n) {
    const int L = 150, cut = 2 + static_cast<int>(g() % 40);
    auto take = [&](int len) {
      int c = static_cast<int>(g() % 2);
      int64_t start = static_cast<int64_t>(g() % (ref.lengths[c] - len - 20)) + static_cast<int64_t>(ref.offsets[c]);
      if (n % 6 == 5) start = static_cast<int64_t>(ref.offsets[0]) + 10000 + static_cast<int64_t>(g() % 1500);
      return std::vector<uint8_t>(ref.seq.owned.begin() + start, ref.seq.owned.begin() + start + len);
    };
    std::vector<uint8_t> s = take(L + 10);
    mutate(g, s, static_cast<int>(g() % 4));
    s.resize(L);
    std::vector<uint8_t> other = n % 3 == 2 ? take(cut) : random_seq(g, cut);
    if (n % 2) std::copy(other.begin(), other.end(), s.begin());   // head
    else std::copy(other.begin(), other.end(), s.end() - cut);     // tail
    if (g() % 2) {
      std::vector<uint8_t> rc(L);
      for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
      s.swap(rc);
    }
    reads.push_back({s, -1});
  }
  // Reads for tier R: from inside copies of the 50-copy element (some copies
  // diverged), with 0-3 edits; the repeat tier must bound them exactly.
  const size_t repeat_first = reads.size();
  for (int n = 0; n < 60; ++n) {
    const int L = 150;
    const int64_t start = static_cast<int64_t>(ref.offsets[0]) + 60200 + 350 * static_cast<int64_t>(g() % 40) +
                          static_cast<int64_t>(g() % 150);
    std::vector<uint8_t> s(ref.seq.owned.begin() + start, ref.seq.owned.begin() + start + L + 10);
    mutate(g, s, static_cast<int>(g() % 4));
    s.resize(L);
    if (g() % 2) {
      std::vector<uint8_t> rc(L);
      for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
      s.swap(rc);
    }
    reads.push_back({s, -1});
  }

  // The planted interval-bound reads, on both strands; always checked.
  const size_t bounds_first = reads.size();
  for (const auto& b : bound_reads) {
    std::vector<uint8_t> s = b;
    if (g() % 2) {
      const int L = static_cast<int>(s.size());
      std::vector<uint8_t> rc(L);
      for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
      s.swap(rc);
    }
    reads.push_back({s, -1});
  }
  auto planted_bound = [&](size_t i) { return i >= bounds_first; };

  std::fprintf(stderr, "computing oracle for %zu reads over %zu bases...\n", reads.size(), ref.seq.size());
  // Each read's whole-reference Sellers oracle is independent (oracle() is pure),
  // so parallelize across reads; this is the dominant cost of the test. The pragma
  // is a no-op when built without OpenMP.
  std::vector<std::vector<Hit>> truth(reads.size());
  #pragma omp parallel for schedule(static)
  for (size_t i = 0; i < reads.size(); ++i)
    truth[i] = oracle(ref.seq.owned, reads[i].seq.data(), static_cast<int>(reads[i].seq.size()), KMAX);

  ReadBatch batch;
  for (size_t i = 0; i < reads.size(); ++i) {
    batch.offs.push_back(batch.codes.size());
    batch.codes.insert(batch.codes.end(), reads[i].seq.begin(), reads[i].seq.end());
    batch.lens.push_back(static_cast<uint16_t>(reads[i].seq.size()));
    batch.hashes.push_back(i * 0x9E3779B97F4A7C15ULL);
  }

  // {k, budget, reverse_order, s2_limit}
  const Params configs[] = {{2, 256}, {3, 256}, {5, 256}, {4, 64}, {4, 16}, {3, 4}, {2, 1},
                            {3, 16, 0, 8}, {5, 256, 0, 10}, {2, 4, 0, 6},
                            {5, 2048}, {4, 4096},   // host-only budgets (CPU pass 3)
                            // {k, budget, reverse, s2, mapq_limit, mapq_local, min_support}: q-gram filter
                            {3, 256, 0, 0, 0, 0, 2}, {4, 4096, 0, 0, 0, 0, 2}, {2, 16, 0, 0, 0, 0, 2},
                            {2, 64, 0, 0, 0, 0, 3},
                            // {.., min_support, local, local_only}: tier SL
                            {5, 256, 0, 0, 8, 0, 1, 2}, {5, 4096, 0, 0, 8, 0, 1, 1}, {3, 16, 0, 0, 0, 0, 1, 2},
                            {5, 256, 0, 0, 8, 0, 1, 2, 1}, {5, 4096, 0, 0, 0, 0, 1, 3, 1}};
  // The lists above are positional: a field added to Params before
  // local_only shifts them. One was (mapq_local), and from 2026-11-21 these
  // configurations ran without tier SL or the q-gram filter, still passing.
  {
    int n_sl = 0, n_only = 0, n_filter = 0;
    for (const Params& c : configs) {
      n_sl += c.local > 0;
      n_only += c.local_only != 0;
      n_filter += c.min_support > 1;
      CHECK(c.mapq_local == 0, "test configs: k=%d budget=%d sets mapq_local", c.k, c.budget);
    }
    CHECK(n_sl == 5 && n_only == 2 && n_filter == 4,
          "test configs: %d tier SL (%d local-only) and %d q-gram filter configurations, not 5 (2) and 4", n_sl,
          n_only, n_filter);
  }
  std::vector<int> local_truth(reads.size(), INT32_MIN);
  int local_checked = 0;
  // Interval output of certified reads: [XL, XU] and SUB_hi against the
  // oracles, for every third read (SUB oracles cached by reported locus).
  std::map<std::tuple<size_t, int, int64_t, int64_t>, int> sub_cache;
  int bounds_checked = 0, sub_checked = 0, sub_nontrivial = 0;
  auto oracle_opt = [&](size_t i) {
    if (local_truth[i] == INT32_MIN) {
      local_truth[i] = oracle_local(ref.seq.owned, reads[i].seq.data(), static_cast<int>(reads[i].seq.size()));
      ++local_checked;
    }
    return local_truth[i];
  };
  auto oracle_sub_at = [&](size_t i, const Result& r) {
    const int64_t span = ref_span_of(r);
    const auto key = std::make_tuple(i, static_cast<int>(r.strand), r.ref_pos, span);
    auto it = sub_cache.find(key);
    if (it != sub_cache.end()) return it->second;
    const int v = oracle_sub(ref.seq.owned, reads[i].seq, r.strand, r.ref_pos, span);
    sub_cache[key] = v;
    return v;
  };
  // Checker on the certified results (index q = 14, s = 4).
  const check::Checker checker4(ref, ix);
  int claims_accepted = 0, claims_tampered = 0, tamper_caught = 0, realigned_accepted = 0;
  int caught_by[check::kNumVerdicts] = {};  // rejections of falsified claims, by verdict
  auto check_claims = [&](size_t i, const Result& r, const Params& p) {
    if (r.tier != kTierS0 && r.tier != kTierS1 && r.tier != kTierSL) return;
    const int L = static_cast<int>(reads[i].seq.size());
    const Placement pl = place_single(r, 60, nullptr, L);
    check::Claim c = claim_of(pl, reads[i].seq);
    check::Work w;
    const check::Verdict v = checker4.check(c, &w);
    CHECK(v == check::kAccepted, "k=%d budget=%d local=%d read %zu tier %d: checker says %s (XL %d XU %d XH %d XQ %d)",
          p.k, p.budget, p.local, i, r.tier, check::kVerdictNames[v], c.xl, c.xu, c.xh, c.xq);
    claims_accepted += v == check::kAccepted;
    // Falsified claims must be rejected: XU below OPT, XH below SUB, AS off
    // by one, the alignment moved, the witness dropped.
    const int opt = oracle_opt(i);
    auto expect_reject = [&](check::Claim t, const char* what) {
      check::Work w2;
      const check::Verdict v2 = checker4.check(t, &w2);
      ++claims_tampered;
      tamper_caught += v2 != check::kAccepted;
      ++caught_by[v2];
      CHECK(v2 != check::kAccepted, "read %zu tier %d: false claim accepted (%s)", i, r.tier, what);
    };
    { check::Claim t = c; t.xu = opt - 1; expect_reject(t, "XU = OPT - 1"); }
    {  // the same with no alignment shown: only the bound search can refute it
      check::Claim t = c;
      t.mapped = false;
      t.xl = t.xh = check::kNone;
      t.xq = 0;
      t.has_alt = false;
      t.xu = opt - 1;
      expect_reject(t, "XU = OPT - 1, unmapped");
    }
    if (c.xh != check::kNone) { check::Claim t = c; t.xq = c.xq + 5; t.mapq = 99; expect_reject(t, "XQ + 5"); }
    { check::Claim t = c; t.as = c.as + 1; expect_reject(t, "AS + 1"); }
    { check::Claim t = c; t.aln.pos += 1; expect_reject(t, "alignment moved by one base"); }
    if (c.xu < L * kMatch) { check::Claim t = c; t.t = 0; expect_reject(t, "no witness"); }
    if (i % 6 == 0 || planted_bound(i)) {
      const int sub = oracle_sub_at(i, r);
      if (sub >= 19 && sub < c.as) {  // a claim XH = SUB - 1 with a positive XQ is false
        check::Claim t = c;
        t.xh = sub - 1;
        t.xq = 1;
        t.mapq = 60;
        expect_reject(t, "XH = SUB - 1");
      }
    }
    // A realignment shown (OP, OC: certa map --long-gaps): every claim stays
    // about the certified alignment, AS scores the one shown. Shown here:
    // the certified alignment with half its last run of aligned bases
    // clipped, which scores far less.
    if (v == check::kAccepted) {
      check::Claim t = c;
      t.realigned = true;
      t.shown = c.aln;
      std::vector<uint32_t>& cg = t.shown.cigar;
      const int n = static_cast<int>(cg.size());
      const int m = (cg[n - 1] & 0xF) == 4 ? n - 2 : n - 1;
      if (m >= 0 && (cg[m] & 0xF) == 0 && (cg[m] >> 4) > 1) {
        const uint32_t cut = (cg[m] >> 4) / 2;
        cg[m] -= cut << 4;
        if (m == n - 1) cg.push_back((cut << 4) | 4);
        else cg[n - 1] += cut << 4;
        t.as = checker4.rescore(t.read, t.shown);
        check::Work w3;
        const check::Verdict v3 = checker4.check(t, &w3);
        realigned_accepted += v3 == check::kAccepted;
        CHECK(v3 == check::kAccepted, "read %zu tier %d: realigned record rejected (%s; AS %d, certified %d)", i,
              r.tier, check::kVerdictNames[v3], t.as, c.as);
        { check::Claim u = t; u.as = t.as + 1; expect_reject(u, "realigned: AS + 1"); }
        {  // shown elsewhere, its AS honest there
          check::Claim u = t;
          int64_t span = 0;
          for (uint32_t x : c.aln.cigar)
            if ((x & 0xF) == 0 || (x & 0xF) == 2) span += x >> 4;
          u.shown.pos = c.aln.pos >= span + 50 ? c.aln.pos - span - 50 : c.aln.pos + span + 50;
          u.as = checker4.rescore(u.read, u.shown);
          if (u.as != check::kNone) expect_reject(u, "realigned: shown elsewhere");
        }
      }
    }
  };
  auto check_certified_bounds = [&](size_t i, const Result& r, const Params& p) {
    const int L = static_cast<int>(reads[i].seq.size());
    int xl, xu, sh;
    certified_bounds(r, L, &xl, &xu, &sh);
    const int opt = oracle_opt(i);
    ++bounds_checked;
    CHECK(xl <= opt && opt <= xu, "k=%d budget=%d local=%d read %zu tier %d: OPT %d outside [%d, %d]", p.k,
          p.budget, p.local, i, r.tier, opt, xl, xu);
    CHECK(sh != kNoSub, "read %zu tier %d: certified without a SUB bound", i, r.tier);
    if (sh >= opt) return;  // SUB <= OPT: nothing to check
    ++sub_nontrivial;
    if (i % 6 != 0 && !planted_bound(i)) return;  // oracle cost: half of them
    const int sub = oracle_sub_at(i, r);
    ++sub_checked;
    CHECK(sub <= sh, "k=%d budget=%d local=%d read %zu tier %d: SUB %d above SUB_hi %d (score %d, d1 %d d2 %d R %d)",
          p.k, p.budget, p.local, i, r.tier, sub, sh, r.score, r.d1, r.d2, r.radius);
  };
  for (const Params& p : configs) {
    std::vector<Result> res, res1, resrev, resm;
    map_cpu(view, p, batch, res, 4);
    map_cpu(view, p, batch, res1, 1);
    map_cpu(view_m, p, batch, resm, 4);
    for (size_t i = 0; i < reads.size(); ++i)
      CHECK(std::memcmp(&res[i], &resm[i], sizeof(Result)) == 0,
            "read %zu differs between in-memory and memory-mapped (16-bit key) index", i);
    for (const IndexView* v4 : {&view_m8, &view_m0}) {
      std::vector<Result> res4;
      map_cpu(*v4, p, batch, res4, 4);
      for (size_t i = 0; i < reads.size(); ++i)
        CHECK(std::memcmp(&res[i], &res4[i], sizeof(Result)) == 0, "read %zu differs with the v4 index (%d key bits)",
              i, v4->keys8 ? 8 : 0);
    }
    Params prev = p;
    prev.reverse_order = 1;
    map_cpu(view, prev, batch, resrev, 4);
    int certified = 0, easy = 0, easy_cert = 0, sr = 0, s2 = 0, sl = 0;
    int reasons[kNumReasons] = {};
    for (size_t i = 0; i < reads.size(); ++i) {
      const Result& r = res[i];
      CHECK(std::memcmp(&r, &res1[i], sizeof r) == 0, "read %zu differs between 1 and 4 threads", i);
      // Metamorphic: verifying clusters in reverse order must give the same
      // certificate (d1; d2 whenever the best locus is unique).
      const Result& rv = resrev[i];
      CHECK(r.tier != kTierSL || (rv.tier == kTierSL && r.score == rv.score),
            "local=%d read %zu: order-dependent SL score (%d vs %d)", p.local, i, r.score, rv.score);
      CHECK(r.certified == rv.certified && r.d1 == rv.d1 && r.radius == rv.radius,
            "k=%d budget=%d read %zu: order-dependent d1 (%d vs %d)", p.k, p.budget, i, r.d1, rv.d1);
      if (r.certified && r.n_best == 1 && rv.n_best == 1)
        CHECK(r.d2 == rv.d2, "k=%d budget=%d read %zu: order-dependent d2 (%d vs %d)",
              p.k, p.budget, i, r.d2, rv.d2);
      CHECK((r.n_best > 1) == (rv.n_best > 1), "k=%d budget=%d read %zu: order-dependent tie",
            p.k, p.budget, i);
      ++reasons[r.reason];
      int omin = 99;
      for (auto& h : truth[i]) omin = std::min(omin, h.dist);
      if (reads[i].edits >= 0 && reads[i].edits <= p.k) {
        ++easy;
        easy_cert += r.certified == 1;
      }
      if (r.reason == kNotFound && !p.local_only)
        CHECK(omin > r.radius, "k=%d budget=%d read %zu: lossless violated, oracle %d <= R %d",
              p.k, p.budget, i, omin, r.radius);
      if (!r.certified) continue;
      if (r.certified == 2) {  // S2: sound, not below the optimum, nothing within R
        ++s2;
        CHECK(r.tier == kTierS2 && r.d1 <= p.s2_limit, "read %zu: bad S2 result", i);
        CHECK(rescore(view, r, reads[i].seq) == r.nm, "S2 read %zu: CIGAR rescores to %d, NM %d",
              i, rescore(view, r, reads[i].seq), r.nm);
        CHECK(omin > r.radius, "S2 read %zu: a locus within R=%d exists (oracle %d)", i, r.radius, omin);
        CHECK(r.d1 >= (omin <= KMAX ? omin : KMAX + 1), "S2 read %zu: d1 %d below oracle %d", i, r.d1, omin);
        continue;
      }
      ++certified;
      if (i % 3 == 0 || planted_bound(i)) {
        check_certified_bounds(i, r, p);
        if (i % 6 == 0 || planted_bound(i)) check_claims(i, r, p);
      }
      if (r.tier == kTierSL) {  // the certified maximum local score
        ++sl;
        CHECK(rescore(view, r, reads[i].seq) == r.nm, "SL read %zu: CIGAR rescores to %d edits, NM %d",
              i, rescore(view, r, reads[i].seq), r.nm);
        CHECK(rescore_affine(view, r, reads[i].seq) == r.score, "SL read %zu: CIGAR scores %d, AS %d",
              i, rescore_affine(view, r, reads[i].seq), r.score);
        CHECK(r.score > r.floor, "SL read %zu: score %d not above floor %d", i, r.score, r.floor);
        if (local_truth[i] == INT32_MIN) {
          local_truth[i] = oracle_local(ref.seq.owned, reads[i].seq.data(), static_cast<int>(reads[i].seq.size()));
          ++local_checked;
        }
        CHECK(r.score == local_truth[i], "local=%d budget=%d read %zu: SL score %d != oracle %d",
              p.local, p.budget, i, r.score, local_truth[i]);
        continue;
      }
      // The reported alignment (affine, possibly clipped) must be what NM says;
      // unclipped, it cannot have fewer edits than the certified minimum d1.
      CHECK(rescore(view, r, reads[i].seq) == r.nm,
            "k=%d read %zu: CIGAR rescores to %d, NM %d", p.k, i,
            rescore(view, r, reads[i].seq), r.nm);
      bool clipped = false;
      for (int c = 0; c < r.n_cigar; ++c) clipped |= (r.cigar[c] & 0xF) == kOpS;
      CHECK(clipped || r.nm >= r.d1, "read %zu: unclipped NM %d below certified d1 %d", i, r.nm, r.d1);
      CHECK(r.d1 == omin, "k=%d budget=%d read %zu: d1 %d != oracle %d", p.k, p.budget, i, r.d1, omin);
      if (r.tier == kTierSR) {  // must be backed by >= 2 distinct exact loci
        ++sr;
        int exact = 0;
        for (auto& h : truth[i]) exact += h.dist == 0;
        CHECK(exact >= 2, "k=%d budget=%d read %zu: SR claims a repeat, oracle has %d exact loci",
              p.k, p.budget, i, exact);
      }
      if (r.n_best == 1 && r.d2 < 0) {
        int64_t span = 0;
        for (int c = 0; c < r.n_cigar; ++c)
          if ((r.cigar[c] & 0xF) == kOpM || (r.cigar[c] & 0xF) == kOpD) span += r.cigar[c] >> 4;
        const int64_t end = r.ref_pos + span - 1;
        for (auto& h : truth[i]) {
          if (h.dist > r.radius) continue;
          bool near = h.strand == r.strand && (h.end - end <= 2 * BMAX && end - h.end <= 2 * BMAX);
          CHECK(near, "k=%d read %zu: oracle locus (strand %d end %lld d %d) missed; chosen end %lld",
                p.k, i, h.strand, static_cast<long long>(h.end), h.dist, static_cast<long long>(end));
        }
      }
    }
    std::fprintf(stderr,
                 "k=%d budget=%-3d s2=%-2d local=%d%s certified %3d/%zu (SR %d, SL %d, S2 placed %d); reads with <=k edits certified %d/%d; "
                 "uncertified: length %d, radius<0 %d, not-found %d, wide %d\n",
                 p.k, p.budget, p.s2_limit, p.local, p.local_only ? "o" : " ", certified, reads.size(), sr, sl, s2,
                 easy_cert, easy, reasons[kBadLength],
                 reasons[kRadiusNegative], reasons[kNotFound], reasons[kClusterTooWide]);
  }
  std::fprintf(stderr, "SL scores checked against the local oracle for %d reads\n", local_checked);
  std::fprintf(stderr, "certified [XL, XU] checked %d times; SUB bounds below OPT %d, checked against the SUB oracle %d\n",
               bounds_checked, sub_nontrivial, sub_checked);
  std::fprintf(stderr, "checker: %d certified records accepted; %d of %d falsified claims rejected (", claims_accepted,
               tamper_caught, claims_tampered);
  for (int v = 1; v < check::kNumVerdicts; ++v)
    std::fprintf(stderr, "%s%s %d", v > 1 ? ", " : "", check::kVerdictNames[v], caught_by[v]);
  std::fprintf(stderr, ")\n");
  std::fprintf(stderr, "checker: %d realigned records (OP, OC) accepted\n", realigned_accepted);
  CHECK(realigned_accepted > 100, "only %d realigned records checked", realigned_accepted);

  // ---- band_del16 (vectorized where the compiler allows) must equal its
  // scalar reference on random rows, sentinels included.
  {
    std::mt19937_64 gd(seed * 3 + 1);
    int rows = 0, bad = 0;
    for (int it = 0; it < 20000; ++it) {
      const int B = 1 + static_cast<int>(gd() % BMAX);
      std::vector<int16_t> hq(B), h1(B), h2(B);
      for (auto& x : hq) x = gd() % 6 == 0 ? (int16_t)-16000 : (int16_t)((int)(gd() % 400) - 200);
      band_del16(B, hq.data(), h1.data(), (int16_t)-16000);
      band_del16_scalar(B, hq.data(), h2.data(), (int16_t)-16000);
      ++rows;
      bad += h1 != h2;
    }
    CHECK(bad == 0, "band_del16 differs from its scalar reference on %d of %d rows", bad, rows);
    std::fprintf(stderr, "band_del16 = band_del16_scalar on %d random rows: %s\n", rows, bad ? "no" : "yes");
  }
#ifdef CERTA_AFFINE_VEC
  // ---- affine_fill_vec must equal the scalar fill cell for cell: every
  // traceback byte (sentinel cells included) and the best end cell, on
  // random bands, start ranges and reads with N.
  {
    std::unique_ptr<Workspace> w1(new Workspace), w2(new Workspace);
    std::mt19937_64 ga(seed * 5 + 3);
    int bands = 0, bad = 0;
    for (int it = 0; it < 4000; ++it) {
      const int B = 1 + static_cast<int>(ga() % BMAX);
      const int64_t lo = static_cast<int64_t>(ga() % (ref.seq.size() - 600));
      std::vector<uint8_t> rd = reads[ga() % reads.size()].seq;
      if (it % 4 >= 2) {  // a read from this very place, so scores are high
        rd.assign(ref.seq.owned.begin() + lo + B / 2, ref.seq.owned.begin() + lo + B / 2 + 160);
        mutate(ga, rd, static_cast<int>(ga() % 8));
        rd.resize(150, 0);
      }
      if (it % 8 == 1) rd[ga() % rd.size()] = 4;  // an N in the read
      const int L = static_cast<int>(rd.size());
      int64_t smin = INT64_MIN, smax = INT64_MAX;
      if (it % 2) {
        smin = lo + static_cast<int64_t>(ga() % 200) - 50;
        smax = smin + static_cast<int64_t>(ga() % 120);
      }
      if (lo + L - 1 + (B + 3) / 4 * 4 > static_cast<int64_t>(view.ref_len)) continue;
      int i1 = -1, b1 = -1, i2 = -2, b2 = -2;
      const int s1 = affine_fill_vec(view, rd.data(), L, lo, B, *w1, smin, smax, &i1, &b1);
      const int s2 = affine_fill_scalar(view, rd.data(), L, lo, B, *w2, smin, smax, &i2, &b2);
      bool same = s1 == s2 && i1 == i2 && b1 == b2 &&
                  std::memcmp(w1->tb + B, w2->tb + B, static_cast<size_t>(L) * B) == 0;
      if (lo + L - 1 + (B + 7) / 8 * 8 <= static_cast<int64_t>(view.ref_len)) {  // the 16-bit fill too
        int i3 = -3, b3 = -3;
        const int s3 = affine_fill_vec16(view, rd.data(), L, lo, B, *w1, smin, smax, &i3, &b3);
        same = same && s3 == s2 && i3 == i2 && b3 == b2 &&
               std::memcmp(w1->tb + B, w2->tb + B, static_cast<size_t>(L) * B) == 0;
      }
      ++bands;
      bad += !same;
    }
    CHECK(bad == 0, "affine_fill_vec differs from affine_fill_scalar on %d of %d bands", bad, bands);
    std::fprintf(stderr, "affine_fill_vec (32- and 16-bit) = affine_fill_scalar (every traceback byte) on %d random bands: %s\n",
                 bands, bad ? "no" : "yes");
  }
#endif
  // ---- window_local (--iv-rescue local) on random windows (up to
  // kWinVecMax wide), start ranges and reads: unrelated ones, and reads from
  // the window with edits, a long deletion or insertion, a random end
  // (chimeric) and Ns. Its score is the oracle's best local score in the
  // window when every start is allowed, its CIGAR rescores to it, and the
  // 16-bit fill equals the scalar one cell for cell (every traceback byte in
  // the window and the best end cell), so the alignment is the same either way.
  {
    PairScratch s1, s2;
    std::mt19937_64 gw(seed * 7 + 5);
    int wins = 0, bad = 0, off_oracle = 0, bad_cigar = 0;
    const auto& R0 = ref.seq.owned;
    for (int it = 0; it < 300; ++it) {
      const int W = 1 + static_cast<int>(gw() % (it % 10 == 0 ? 4096 : 1400));
      const int64_t lo = static_cast<int64_t>(gw() % (R0.size() - W - 1));
      const int cmax = it % 2 ? W - 1 : static_cast<int>(gw() % W);
      std::vector<uint8_t> rd;
      if (it % 3 == 0) {
        rd = reads[gw() % reads.size()].seq;
      } else {
        const int64_t a = lo + static_cast<int64_t>(gw() % std::max(1, W / 2));
        rd.assign(R0.begin() + a, R0.begin() + std::min<int64_t>(a + 260, static_cast<int64_t>(R0.size())));
        mutate(gw, rd, static_cast<int>(gw() % 11));  // with the gap and clips, the CIGAR fits MAX_CIGAR
        if (rd.size() > 200 && gw() % 2) {  // a long deletion (bases dropped from the read) or insertion
          const size_t at = 40 + gw() % 100, n = 10 + gw() % 60;
          if (gw() % 2) rd.erase(rd.begin() + at, rd.begin() + at + n);
          else {
            const std::vector<uint8_t> ins = random_seq(gw, n);
            rd.insert(rd.begin() + at, ins.begin(), ins.end());
          }
        }
        rd.resize(std::min<size_t>(rd.size(), 30 + gw() % 240));
        if (gw() % 4 == 0) {  // a random end
          const size_t k = gw() % rd.size();
          const bool head = gw() % 2;
          for (size_t x = head ? 0 : k; x < (head ? k : rd.size()); ++x) rd[x] = rand_base(gw);
        }
      }
      if (rd.empty()) continue;
      if (gw() % 8 == 0) rd[gw() % rd.size()] = 4;  // an N in the read
      const int L = static_cast<int>(rd.size());
      ++wins;
      Result a1{}, a2{};
      const bool f1 = window_local(view, rd.data(), L, lo, lo + cmax, lo + W, -(1 << 18), s1, a1);
      const bool f2 = window_local(view, rd.data(), L, lo, lo + cmax, lo + W, -(1 << 18), s2, a2, true);
      bool same = f1 == f2 && (!f1 || (a1.ref_pos == a2.ref_pos && a1.score == a2.score && a1.nm == a2.nm &&
                                       a1.n_cigar == a2.n_cigar &&
                                       std::equal(a1.cigar, a1.cigar + a1.n_cigar, a2.cigar)));
#ifdef CERTA_AFFINE_VEC
      {
        const int Wp = (W + 7) / 8 * 8;
        int i1 = -1, c1 = -1, i2 = -2, c2 = -2;
        const int v1 = window_fill_vec16(rd.data(), L, W, Wp, cmax, s1, &i1, &c1);
        const int v2 = window_fill_scalar(rd.data(), L, W, Wp, cmax, s2, &i2, &c2);
        same = same && v1 == v2 && i1 == i2 && c1 == c2;
        for (int i = 1; same && i <= L; ++i)
          same = std::memcmp(s1.ltb.data() + static_cast<size_t>(i) * Wp, s2.ltb.data() + static_cast<size_t>(i) * Wp,
                             W) == 0;
      }
#endif
      bad += !same;
      if (f2) {
        bad_cigar += a2.ref_pos < lo || a2.ref_pos > lo + cmax || rescore_affine(view, a2, rd) != a2.score;
        if (cmax == W - 1) off_oracle += a2.score != local_one(R0, rd.data(), L, lo, lo + W);
      } else {
        off_oracle += cmax == W - 1;  // a window always holds an alignment
      }
    }
    CHECK(bad == 0, "window_local: the 16-bit and scalar fills differ on %d of %d windows", bad, wins);
    CHECK(bad_cigar == 0, "window_local: %d alignments start outside the range or rescore otherwise", bad_cigar);
    CHECK(off_oracle == 0, "window_local: %d windows' best differs from the oracle's", off_oracle);
    std::fprintf(stderr, "window_local on %d random windows: the oracle's best, 16-bit fill = scalar: %s\n", wins,
                 bad || bad_cigar || off_oracle ? "no" : "yes");
  }
  // ---- The two shortcuts for bands with a one-mismatch ungapped alignment.
  // evaluate_clusters, Hamming bound 1: the band's distance is 0 exactly when
  // a diagonal has no mismatch, else 1. align_best, d1 = 1: affine_align
  // reports the ungapped alignment on the first diagonal with one mismatch.
  // Reads with no or one substitution or N, from unique sequence and from the
  // repeats (several diagonals of a band may tie).
  {
    std::unique_ptr<Workspace> ws(new Workspace);
    std::mt19937_64 gu(seed * 7 + 5);
    const int64_t repeats[] = {10000, 30000, 50000, 60200, 75000};
    int bands = 0, bad_dist = 0, aligned = 0, bad_aln = 0;
    for (int it = 0; it < 6000; ++it) {
      const int L = it % 3 ? 150 : 101;
      const int c = static_cast<int>(gu() % 2);
      int64_t a = static_cast<int64_t>(ref.offsets[c]) + 1000 + static_cast<int64_t>(gu() % (ref.lengths[c] - L - 2000));
      if (it % 2) a = static_cast<int64_t>(ref.offsets[0]) + repeats[gu() % 5] + static_cast<int64_t>(gu() % 1200);
      std::vector<uint8_t> rd(ref.seq.owned.begin() + a, ref.seq.owned.begin() + a + L);
      const int x = static_cast<int>(gu() % L);
      if (it % 7 == 0) {
        // no edit
      } else if (it % 5 == 0) {
        rd[x] = 4;
      } else {
        rd[x] = static_cast<uint8_t>((rd[x] + 1 + gu() % 3) % 4);
      }
      const int B = 1 + static_cast<int>(gu() % BMAX);
      const int64_t lo = a - static_cast<int64_t>(gu() % B);
      int first = -1;
      bool exact = false;
      for (int b = 0; b < B; ++b) {
        const int h = hamming(view, rd.data(), L, lo + b, 1);
        exact |= h == 0;
        if (h == 1 && first < 0) first = b;
      }
      // The shortcut's case: a diagonal within one mismatch (not, e.g., a read
      // across the N run, where N mismatches even N).
      if (!exact && first < 0) continue;
      const int d = band_distance(view, rd.data(), L, lo, B, 1, ws->row_a, ws->row_b);
      ++bands;
      bad_dist += d != (exact ? 0 : 1);
      if (d != 1 || first < 0) continue;
      Result r{};
      const bool ok = affine_align(view, rd.data(), L, lo, B, *ws, r);
      ++aligned;
      bad_aln += !(ok && r.n_cigar == 1 && r.cigar[0] == ((static_cast<uint32_t>(L) << 4) | kOpM) &&
                   r.ref_pos == lo + first && r.nm == 1 && r.score == L * kMatch - (kMatch + kMismatch));
    }
    CHECK(bad_dist == 0, "Hamming bound 1: band_distance differs from the zero-mismatch check on %d of %d bands",
          bad_dist, bands);
    CHECK(bad_aln == 0, "d1 = 1: affine_align differs from the first one-mismatch ungapped alignment on %d of %d bands",
          bad_aln, aligned);
    std::fprintf(stderr,
                 "Hamming bound 1: band distance = zero-mismatch check on %d bands: %s; d1 = 1: affine_align = the "
                 "first ungapped one-mismatch alignment on %d bands: %s\n",
                 bands, bad_dist ? "no" : "yes", aligned, bad_aln ? "no" : "yes");
  }
  // ---- repeat_detail::match_run must count the leading same_base positions
  // as the scalar loop does: reads copied from the reference with a few
  // mismatches and N, windows reaching past either end.
  {
    std::mt19937_64 gm(seed * 11 + 7);
    const int64_t n = static_cast<int64_t>(view.ref_len);
    int runs = 0, bad = 0;
    for (int it = 0; it < 20000; ++it) {
      const int len = 1 + static_cast<int>(gm() % 200);
      int64_t j = static_cast<int64_t>(gm() % static_cast<uint64_t>(n));
      if (it % 10 == 0) j = n - static_cast<int64_t>(gm() % 60);
      if (it % 10 == 1) j = -static_cast<int64_t>(gm() % 20);
      std::vector<uint8_t> rd(len);
      for (int i = 0; i < len; ++i) rd[i] = ref_at(view, j + i) < 4 ? ref_at(view, j + i) : static_cast<uint8_t>(gm() % 4);
      if (it % 3) rd[gm() % len] = static_cast<uint8_t>(gm() % 4);  // a mismatch, or not
      if (it % 7 == 2) rd[gm() % len] = 4;                          // an N in the read
      int want = 0;
      while (want < len && repeat_detail::same_base(rd[want], ref_at(view, j + want))) ++want;
      ++runs;
      bad += repeat_detail::match_run(view, rd.data(), j, len) != want;
    }
    CHECK(bad == 0, "match_run differs from the scalar count on %d of %d windows", bad, runs);
    std::fprintf(stderr, "match_run = scalar same_base count on %d windows: %s\n", runs, bad ? "no" : "yes");
  }
#ifdef CERTA_EDIT_VEC
  // ---- band_distance_vec and hamming_vec must equal their scalar versions on
  // any band, limit and start: reads with N, bands reaching past either end of
  // the reference, early stops (limit + 1) included.
  {
    std::mt19937_64 ge(seed * 7 + 5);
    std::vector<int> pa(BMAX + 2), pb(BMAX + 2);
    const int64_t n = static_cast<int64_t>(view.ref_len);
    int bands = 0, bad_b = 0, windows = 0, bad_h = 0;
    for (int it = 0; it < 20000; ++it) {
      const int B = 1 + static_cast<int>(ge() % BAND_E2E);
      std::vector<uint8_t> rd = reads[ge() % reads.size()].seq;
      int64_t lo;
      if (it % 10 == 0) lo = -static_cast<int64_t>(ge() % 60);                            // before the start
      else if (it % 10 == 1) lo = n - static_cast<int64_t>(rd.size()) + static_cast<int64_t>(ge() % 60) - 30;  // past the end
      else lo = static_cast<int64_t>(ge() % static_cast<uint64_t>(n - 400));
      if (it % 4 >= 2 && lo >= 0 && lo + 200 < n) {  // a read from this very place: small distances
        rd.assign(ref.seq.owned.begin() + lo + B / 2, ref.seq.owned.begin() + lo + B / 2 + 160);
        mutate(ge, rd, static_cast<int>(ge() % 8));
        rd.resize(150, 0);
      }
      if (it % 8 == 1) rd[ge() % rd.size()] = 4;  // an N in the read
      if (it % 16 == 3 && ref.offsets.size() > 1) {
        // The read copies a window across a contig's N padding: N facing N
        // must still cost 1.
        lo = static_cast<int64_t>(ref.offsets[1]) - 40 - static_cast<int64_t>(ge() % 40);
        rd.assign(ref.seq.owned.begin() + lo + B / 2, ref.seq.owned.begin() + lo + B / 2 + 150);
      }
      int limit = static_cast<int>(ge() % 12) - 1;
      int Bt = B;
      if (it % 16 == 7) {
        // A long deletion: the optimum needs the deletion chain across many
        // lanes of one vector (every step of the prefix minimum), so the read
        // starts on diagonal 1 or 2 and the deletion keeps it in the first.
        const int dl = 5 + static_cast<int>(ge() % 9), b0 = 1 + static_cast<int>(ge() % 2);
        Bt = std::min(BAND_E2E, b0 + dl + 2 + static_cast<int>(ge() % 8));
        lo = static_cast<int64_t>(ge() % static_cast<uint64_t>(n - 400));
        const int64_t s0 = lo + b0, cut = 40 + static_cast<int64_t>(ge() % 70);
        rd.assign(ref.seq.owned.begin() + s0, ref.seq.owned.begin() + s0 + cut);
        rd.insert(rd.end(), ref.seq.owned.begin() + s0 + cut + dl, ref.seq.owned.begin() + s0 + 150 + dl);
        limit = dl + static_cast<int>(ge() % 3);
      }
      const int L = static_cast<int>(rd.size());
      const int d1 = band_distance_vec(view, rd.data(), L, lo, Bt, limit);      // the 8-bit form where it applies
      const int d3 = band_distance_vec16(view, rd.data(), L, lo, Bt, limit);
      const int d2 = band_distance_scalar(view, rd.data(), L, lo, Bt, limit, pa.data(), pb.data());
      ++bands;
      bad_b += d1 != d2 || d3 != d2;
      const int64_t st = it % 16 == 3 ? lo + B / 2 : lo + static_cast<int64_t>(ge() % static_cast<uint64_t>(B));
      const int h1 = hamming_vec(view, rd.data(), L, st, limit), h2 = hamming_scalar(view, rd.data(), L, st, limit);
      ++windows;
      bad_h += h1 != h2;
    }
    CHECK(bad_b == 0, "band_distance_vec differs from band_distance_scalar on %d of %d bands", bad_b, bands);
    CHECK(bad_h == 0, "hamming_vec differs from hamming_scalar on %d of %d windows", bad_h, windows);
    std::fprintf(stderr, "band_distance_vec (8- and 16-bit) = band_distance_scalar on %d random bands, hamming_vec = hamming_scalar on %d: %s\n",
                 bands, windows, bad_b || bad_h ? "no" : "yes");
  }
#endif
  // ---- band_score must equal affine_align's score on any band and start range.
  {
    std::unique_ptr<Workspace> ws(new Workspace);
    int compared = 0;
    for (int n = 0; n < 4000; ++n) {
      const int B = 1 + static_cast<int>(g() % BMAX);
      int64_t lo = static_cast<int64_t>(g() % (ref.seq.size() - 600));
      std::vector<uint8_t> rd = reads[g() % reads.size()].seq;
      if (n % 4 >= 2) {  // a read from this very place, so scores are high
        rd.assign(ref.seq.owned.begin() + lo + B / 2, ref.seq.owned.begin() + lo + B / 2 + 160);
        mutate(g, rd, static_cast<int>(g() % 8));
        rd.resize(150, 0);
      }
      const int L = static_cast<int>(rd.size());
      int64_t smin = INT64_MIN, smax = INT64_MAX;
      if (n % 2) {
        smin = lo + static_cast<int64_t>(g() % 200) - 50;
        smax = smin + static_cast<int64_t>(g() % 120);
      }
      if (n % 8 == 5) rd[g() % rd.size()] = 4;  // an N in the read
      Result tmp;
      const bool ok = affine_align(view, rd.data(), L, lo, B, *ws, tmp, true, smin, smax);
      const int v = band_score(view, rd.data(), L, lo, B, smin, smax);
      CHECK(ok ? v == tmp.score : v == kNoSub, "band_score %d vs affine_align %d (ok %d) lo %lld B %d", v,
            ok ? tmp.score : 0, ok, static_cast<long long>(lo), B);
      const int vs = band_score_scalar(view, rd.data(), L, lo, B, smin, smax);
      CHECK(v == vs, "band_score %d vs band_score_scalar %d lo %lld B %d", v, vs, static_cast<long long>(lo), B);
      // With a threshold: exact above it, at or below it otherwise.
      const int theta = (vs == kNoSub ? L - 40 : vs) + static_cast<int>(g() % 21) - 10;
      const int vt = band_score(view, rd.data(), L, lo, B, smin, smax, theta);
      CHECK(vs != kNoSub && vs > theta ? vt == vs : (vt == kNoSub || vt <= theta),
            "band_score with theta %d gives %d, exact %d (lo %lld B %d)", theta, vt, vs, static_cast<long long>(lo), B);

      ++compared;
    }
    std::fprintf(stderr, "band_score compared with affine_align on %d random bands\n", compared);
  }

  // ---- Paired-end certificate (tier PR) against the proper-pair oracle.
  {
    const int D = 500, L = 150;
    struct SimPair { std::vector<uint8_t> a, b; };
    std::vector<SimPair> pairs;
    auto& R = ref.seq.owned;
    auto rcv = [](std::vector<uint8_t> v) {
      std::reverse(v.begin(), v.end());
      for (auto& c : v) c = c < 4 ? static_cast<uint8_t>(3 - c) : c;
      return v;
    };
    for (int n = 0; n < 90; ++n) {
      const int F = L + static_cast<int>(g() % (D + 1));  // fragment length
      int64_t f;
      switch (n % 6) {
        case 0: case 1:  // unique sequence
          f = static_cast<int64_t>(ref.offsets[g() % 2]) + 1000 + static_cast<int64_t>(g() % 3000); break;
        case 2: case 3:  // one mate inside a copy of the 40/10-copy element
          f = static_cast<int64_t>(ref.offsets[0]) + 60200 + 350 * static_cast<int64_t>(g() % 40) -
              static_cast<int64_t>(F) + 100 + static_cast<int64_t>(g() % 150); break;
        case 4:          // diverged segment copies
          f = static_cast<int64_t>(ref.offsets[0]) + 10000 + 20000 * static_cast<int64_t>(g() % 3) +
              static_cast<int64_t>(g() % 1500); break;
        default:         // tandem repeat
          f = static_cast<int64_t>(ref.offsets[0]) + 74800 + static_cast<int64_t>(g() % 600); break;
      }
      std::vector<uint8_t> frag(R.begin() + f, R.begin() + f + F + 10);
      std::vector<uint8_t> a(frag.begin(), frag.begin() + L);
      std::vector<uint8_t> b(frag.begin() + F - L, frag.begin() + F);
      mutate(g, a, static_cast<int>(g() % 5));
      mutate(g, b, static_cast<int>(g() % 9));
      a.resize(L, 0);
      b.resize(L, 0);
      if (n % 7 == 3) {  // adapter-like tail on one mate
        const int cut = 5 + static_cast<int>(g() % 30);
        for (int i = L - cut; i < L; ++i) b[i] = rand_base(g);
      }
      b = rcv(b);
      if (g() % 2) std::swap(a, b);
      pairs.push_back({a, b});
    }
    for (auto& dp : decoy_pairs) {
      if (g() % 2) pairs.push_back({dp.first, dp.second});
      else pairs.push_back({dp.second, dp.first});
    }
    PairParams pp;
    pp.max_dist = D;
    const Params cfgs[] = {{5, 256}, {5, 16}};
    std::vector<int> truth_pair(pairs.size(), INT32_MIN);
    int checked = 0, sub_checked = 0, found_n = 0, below_s2 = 0;
    int moved_n = 0, moved_more = 0, moved_differ = 0;  // Result::sub_moved (--far-copies cap)
    // The mates single-end (the single-end term of a PR mate's XQ).
    ReadBatch mb;
    for (const auto& pr : pairs)
      for (const std::vector<uint8_t>* s : {&pr.a, &pr.b}) {
        mb.offs.push_back(mb.codes.size());
        mb.codes.insert(mb.codes.end(), s->begin(), s->end());
        mb.lens.push_back(static_cast<uint16_t>(s->size()));
        mb.hashes.push_back(mb.lens.size() * 0x9E3779B97F4A7C15ULL);
      }
    PrCheck prc, prc_deep;
    // A deeper proof of S2 (--pair-prove 40 --pair-giveup 0 --pair-anchors
    // 64, truth labelling): the same pair and alignments, S2 no higher and
    // still at least the best other pair, the best other pair found no lower,
    // and the checker proves it too.
    int deep_cert = 0, deep_lost = 0, deep_tighter = 0, deep_exact = 0, m10_default = 0, m10_deep = 0;
    auto same_aln = [](const Result& x, const Result& y) {
      if (x.ref_pos != y.ref_pos || x.strand != y.strand || x.score != y.score || x.nm != y.nm ||
          x.n_cigar != y.n_cigar)
        return false;
      for (int c = 0; c < x.n_cigar; ++c)
        if (x.cigar[c] != y.cigar[c]) return false;
      return true;
    };
    for (const Params& pc : cfgs) {
      pp.se = pc;
      PairParams exact = pp;  // --far-copies cap
      exact.moved_exact = true;
      PairParams deep = pp;
      deep.prove_margin = 40;
      deep.giveup_margin = 0;
      deep.max_anchors = 64;
      std::vector<Result> se_res;
      map_cpu(view, pc, mb, se_res, 4);
      int cert = 0;
      std::unique_ptr<Workspace> w1(new Workspace), w2(new Workspace);
      PairScratch sc;
      for (size_t i = 0; i < pairs.size(); ++i) {
        Result r1{}, r2{};
        const PairOut po = certify_pair(view, pp, pairs[i].a.data(), L, pairs[i].b.data(), L, *w1, *w2, sc, r1, r2);
        if (!po.certified) continue;
        ++cert;
        CHECK(r1.tier == kTierPR && r2.tier == kTierPR && r1.strand != r2.strand, "pair %zu: bad PR result", i);
        CHECK(rescore_affine(view, r1, pairs[i].a) == r1.score && rescore_affine(view, r2, pairs[i].b) == r2.score,
              "pair %zu: CIGARs score %d/%d, reported %d/%d", i, rescore_affine(view, r1, pairs[i].a),
              rescore_affine(view, r2, pairs[i].b), r1.score, r2.score);
        const Result& fw = r1.strand ? r2 : r1;
        const Result& rv = r1.strand ? r1 : r2;
        CHECK(rv.ref_pos >= fw.ref_pos && rv.ref_pos - fw.ref_pos <= D, "pair %zu: improper (%lld, %lld)", i,
              static_cast<long long>(fw.ref_pos), static_cast<long long>(rv.ref_pos));
        CHECK(po.score == r1.score + r2.score && po.score > po.floor && po.sub <= po.score,
              "pair %zu: inconsistent pair score", i);
        if (truth_pair[i] == INT32_MIN) {
          truth_pair[i] = oracle_pair(R, pairs[i].a, pairs[i].b, D);
          ++checked;
        }
        CHECK(po.score == truth_pair[i], "budget=%d pair %zu: PR score %d != oracle %d", pc.budget, i, po.score,
              truth_pair[i]);
        // S2 bounds every other proper pair (a mate not overlapping R1's).
        const int sub = oracle_pair_sub(R, pairs[i].a, pairs[i].b, D, r1, r2);
        ++sub_checked;
        CHECK(po.sub >= sub, "budget=%d pair %zu: S2 %d below the best other pair %d (R1 %d)", pc.budget, i, po.sub,
              sub, po.score);
        // The best other pair found (the point MAPQ): one S2 bounds, and a
        // proper pair other than R1's.
        CHECK(r1.sub_found == r2.sub_found && r1.sub_found <= po.sub,
              "budget=%d pair %zu: other pair found %d/%d, S2 %d", pc.budget, i, r1.sub_found, r2.sub_found, po.sub);
        if (r1.sub_found != kNoSub) {
          const int other = oracle_pair_other_start(R, pairs[i].a, pairs[i].b, D, r1, r2);
          CHECK(r1.sub_found <= other, "budget=%d pair %zu: other pair found %d, but none scores above %d", pc.budget,
                i, r1.sub_found, other);
          ++found_n;
        }
        below_s2 += r1.sub_found < po.sub;
        // Per mate (--far-copies cap): the larger of the mates' values is the
        // pair's; each is a proper pair with that mate elsewhere. moved_exact
        // locates more pairs and changes nothing but these values.
        CHECK(std::max(r1.sub_moved, r2.sub_moved) == r1.sub_found,
              "budget=%d pair %zu: other pairs found with a mate elsewhere %d/%d, the pair's %d", pc.budget, i,
              r1.sub_moved, r2.sub_moved, r1.sub_found);
        {
          Result e1{}, e2{};
          const PairOut pe =
              certify_pair(view, exact, pairs[i].a.data(), L, pairs[i].b.data(), L, *w1, *w2, sc, e1, e2);
          CHECK(pe.certified && pe.score == po.score && pe.sub == po.sub && pe.floor == po.floor && same_aln(e1, r1) &&
                    same_aln(e2, r2) && e1.sub_found == r1.sub_found && e2.sub_found == r2.sub_found &&
                    e1.sub_score == r1.sub_score && e1.n_best == r1.n_best && e2.n_best == r2.n_best,
                "budget=%d pair %zu: moved_exact changes the pair (score %d/%d, S2 %d/%d, found %d/%d)", pc.budget, i,
                pe.score, po.score, pe.sub, po.sub, e1.sub_found, r1.sub_found);
          CHECK(std::max(e1.sub_moved, e2.sub_moved) == e1.sub_found,
                "budget=%d pair %zu: exact, other pairs found with a mate elsewhere %d/%d, the pair's %d", pc.budget,
                i, e1.sub_moved, e2.sub_moved, e1.sub_found);
          const Result* ee[2] = {&e1, &e2};
          const Result* dd0[2] = {&r1, &r2};
          for (int k = 0; k < 2; ++k) {
            CHECK(ee[k]->sub_moved >= dd0[k]->sub_moved && ee[k]->sub_moved <= pe.sub,
                  "budget=%d pair %zu: mate %d's other pair found %d exact, %d by default, S2 %d", pc.budget, i,
                  k + 1, ee[k]->sub_moved, dd0[k]->sub_moved, pe.sub);
            if (ee[k]->sub_moved != kNoSub) {
              const int om = oracle_pair_sub(R, pairs[i].a, pairs[i].b, D, r1, r2, k);
              CHECK(ee[k]->sub_moved <= om,
                    "budget=%d pair %zu: mate %d's other pair found %d, none with it elsewhere above %d", pc.budget,
                    i, k + 1, ee[k]->sub_moved, om);
              ++moved_n;
            }
            moved_more += ee[k]->sub_moved > dd0[k]->sub_moved;
          }
          moved_differ += e1.sub_moved != e2.sub_moved;
        }
        const Result rr[2] = {r1, r2}, ss[2] = {se_res[2 * i], se_res[2 * i + 1]};
        const std::vector<uint8_t> mm[2] = {pairs[i].a, pairs[i].b};
        check_pr(checker4, rr, ss, mm, D, sub, "PR pair", i, prc);
        Result d1{}, d2{};
        const PairOut pd = certify_pair(view, deep, pairs[i].a.data(), L, pairs[i].b.data(), L, *w1, *w2, sc, d1, d2);
        m10_default += po.score - po.sub >= 10;
        if (!pd.certified) {
          ++deep_lost;
          continue;
        }
        ++deep_cert;
        CHECK(pd.score == po.score && same_aln(d1, r1) && same_aln(d2, r2),
              "budget=%d pair %zu: the deeper proof moves the pair (score %d, was %d)", pc.budget, i, pd.score,
              po.score);
        CHECK(pd.sub <= po.sub && pd.sub >= sub, "budget=%d pair %zu: deeper S2 %d, default %d, best other pair %d",
              pc.budget, i, pd.sub, po.sub, sub);
        CHECK(d1.sub_found == d2.sub_found && d1.sub_found >= r1.sub_found && d1.sub_found <= pd.sub,
              "budget=%d pair %zu: other pair found %d deeper, %d by default, S2 %d", pc.budget, i, d1.sub_found,
              r1.sub_found, pd.sub);
        deep_tighter += pd.sub < po.sub;
        deep_exact += pd.sub == sub;
        m10_deep += pd.score - pd.sub >= 10;
        const Result dd[2] = {d1, d2};
        check_pr(checker4, dd, ss, mm, D, sub, "PR pair, deeper S2", i, prc_deep);
      }
      std::fprintf(stderr, "pairs budget=%-3d certified %d/%zu\n", pc.budget, cert, pairs.size());
    }
    std::fprintf(stderr, "PR scores checked against the proper-pair oracle for %d pairs; S2 against the other-pair oracle %d times\n",
                 checked, sub_checked);
    // Most certified pairs have no other pair found within the margin, where
    // S2 is a bound: the point MAPQ differs from the bound's there.
    CHECK(found_n > 0 && below_s2 > 0, "other pairs found %d times, below S2 %d times", found_n, below_s2);
    std::fprintf(stderr, "PR other pair found: %d pairs, below S2 for %d of %d\n", found_n, below_s2, sub_checked);
    CHECK(moved_n > 0 && moved_differ > 0, "per mate: other pairs found for %d mates, the mates differ in %d pairs",
          moved_n, moved_differ);
    std::fprintf(stderr, "PR other pair found per mate (--far-copies cap): %d mates checked against the oracle, %d "
                         "more with moved_exact, the mates' values differ in %d pairs\n",
                 moved_n, moved_more, moved_differ);
    CHECK(deep_lost == 0 && deep_tighter > 0 && m10_deep > m10_default,
          "deeper S2: %d certified pairs lost, %d tighter, margin >= 10 for %d (default %d)", deep_lost, deep_tighter,
          m10_deep, m10_default);
    std::fprintf(stderr,
                 "deeper S2 (--pair-prove 40 --pair-giveup 0): %d pairs, tighter %d, equal to the best other pair %d, "
                 "margin >= 10 for %d (default %d); checker: %d pairs, %d of %d false claims rejected\n",
                 deep_cert, deep_tighter, deep_exact, m10_deep, m10_default, prc_deep.pairs, prc_deep.caught,
                 prc_deep.tampered);
    std::fprintf(stderr, "checker on PR pairs: %d pairs, %d mates' XQ resting on XS, %d proven; %d of %d false pair claims rejected\n",
                 prc.pairs, prc.needed, prc.proven, prc.caught, prc.tampered);
  }
  // ---- Tier PR at its thresholds (Aim 5): pairs built so that one bound of
  // Theorem P is tight, on a reference of their own. A mutant that moves the
  // bound by a few points certifies a wrong pair score or a too-low S2.
  //  A (floor, k = 3, so the floor is U1 + U2 = 260): at the true locus each
  //    mate has one mismatch in each of its 4 searched parts (no exact part:
  //    unseen, 260); a decoy pair scores 259.
  //  B (band pad, k = 5, floor 246, pad 47): mate 1 has a 46-bp deletion at a
  //    part boundary (98 + 150 = 248); a decoy pair scores 247.
  //  D (window threshold, 110-bp mates): the best pair scores 180; another
  //    has a partner with a mismatch in every window part, scoring exactly
  //    the window bound (65, never returned), so S2 must reach 175.
  //  E (window chain skip): two placements of each mate in one window, one
  //    with a 1-bp deletion between window parts (bound 150, score 143), one
  //    with a mismatch (bound 145, score 145); the best pair is 290.
  //  F (S2 through R1's own chain): a tandem mate with a non-overlapping
  //    exact copy and a partner without exact parts: a tie at 270.
  // For the checker's pair proof (check.h, P1-P3), an exact pair (300) and:
  //  G (k = 3): another pair with a mismatch in each searched part of both
  //    mates, scoring exactly U1 + U2 = 260: only (P1) refutes XS = 259;
  //  H: another pair, 900 bp on, whose mate 1 has a 3-bp deletion at a part
  //    boundary (141 + 150 = 291). XS = 290 gives pad 3, which joins its
  //    parts into one chain (bound 150). A pad of 1 splits them (bounds 140
  //    and 130): with the partner's 150 neither exceeds 290, from either
  //    mate, and the false XS would pass;
  //  I: F with a mismatch in x's second copy (265 against 270): the other
  //    pair keeps R1's y (no exact part), so only "x elsewhere in R1's
  //    chain" finds it;
  //  J (110-bp mates): R1's x with two partners without exact parts (180
  //    and 175): only "y elsewhere in R1's window" finds the second.
  // L-N (below): mates reaching into R1's from the left, which S2 leaves out.
  // O-Q (below): pairs the point MAPQ's other pair leaves out.
  // R (below): S2 and a mate outside the narrowed band it was bounded in.
  {
    std::mt19937_64 h(seed ^ 0xA5A5A5A5ULL);
    Reference tr;
    const int64_t len = 62000;
    tr.seq.owned.assign(kContigPad, 4);
    tr.names.push_back("thr");
    tr.offsets.push_back(kContigPad);
    tr.lengths.push_back(len);
    const std::vector<uint8_t> body = random_seq(h, len);
    tr.seq.owned.insert(tr.seq.owned.end(), body.begin(), body.end());
    tr.seq.owned.insert(tr.seq.owned.end(), kContigPad, 4);
    auto& T = tr.seq.owned;
    auto at = [&](int64_t x) { return static_cast<int64_t>(kContigPad) + x; };
    auto plant = [&](int64_t x, const std::vector<uint8_t>& v) { std::copy(v.begin(), v.end(), T.begin() + at(x)); };
    auto change = [&](std::vector<uint8_t> v, std::initializer_list<int> where) {
      for (int i : where) v[i] = static_cast<uint8_t>((v[i] + 1 + h() % 3) % 4);
      return v;
    };
    auto rcv = [](std::vector<uint8_t> v) {
      std::reverse(v.begin(), v.end());
      for (auto& c : v) c = c < 4 ? static_cast<uint8_t>(3 - c) : c;
      return v;
    };
    auto cat = [](std::vector<uint8_t> a, const std::vector<uint8_t>& b) {
      a.insert(a.end(), b.begin(), b.end());
      return a;
    };
    auto sub = [](const std::vector<uint8_t>& v, int a, int b) { return std::vector<uint8_t>(v.begin() + a, v.begin() + b); };
    struct Fam { char kind; std::vector<uint8_t> m1, m2; int k; };
    std::vector<Fam> fam;
    int64_t base = 200;
    for (int n = 0; n < 4; ++n, base += 1300) {  // A: floor
      const std::vector<uint8_t> frag = random_seq(h, 600);
      plant(base, frag);
      const std::vector<uint8_t> a = change(sub(frag, 0, 150), {9, 28, 47, 66});
      const std::vector<uint8_t> f2 = change(sub(frag, 250, 400), {9, 28, 47, 66});
      plant(base + 700, a);
      plant(base + 950, cat(sub(f2, 0, 114), random_seq(h, 36)));
      plant(base + 1150, sub(f2, 114, 150));  // parts 6-7 of mate 2 twice: parts 0-3 are the rarest
      fam.push_back({'A', a, rcv(f2), 3});
    }
    for (int n = 0; n < 4; ++n, base += 1300) {  // B: band pad
      const std::vector<uint8_t> frag = random_seq(h, 700);
      plant(base, frag);
      const std::vector<uint8_t> a = cat(sub(frag, 0, 76), sub(frag, 122, 196));  // 76M46D74M
      const std::vector<uint8_t> f2 = sub(frag, 300, 450);
      // The decoy's tail differs from mate 1 at every base, so it scores
      // exactly 102 - 5 (with a random tail it could extend by chance).
      std::vector<uint8_t> tail = sub(a, 102, 150);
      for (auto& c : tail) c = static_cast<uint8_t>((c + 1 + h() % 3) % 4);
      plant(base + 750, cat(sub(a, 0, 102), tail));
      plant(base + 1050, f2);
      fam.push_back({'B', a, rcv(f2), 5});
    }
    for (int n = 0; n < 4; ++n, base += 1300) {  // D: window threshold, 110-bp mates
      const std::vector<uint8_t> x = random_seq(h, 110), yf = random_seq(h, 110);
      plant(base, x);
      plant(base + 290, change(yf, {6, 19, 31, 43, 55, 67, 79, 91}));  // 8 window parts: 70
      plant(base + 650, x);
      plant(base + 940, change(yf, {6, 19, 31, 43, 55, 67, 79, 91, 103}));  // all 9: 65
      fam.push_back({'D', x, rcv(yf), 5});
    }
    for (int n = 0; n < 4; ++n, base += 1300) {  // F: S2, mate x elsewhere in R1's own chain
      // x lies in a tandem array (period 20, 320 bp): its placements at
      // shifts 0 and 160 are exact and do not overlap. y has a mismatch in 6
      // parts (no exact part, 120), 400 bp on: both pairs are proper and
      // score 270, so S2 must reach R1 through x's own chain.
      const std::vector<uint8_t> unit = random_seq(h, 20);
      std::vector<uint8_t> arr;
      for (int c = 0; c < 16; ++c) arr.insert(arr.end(), unit.begin(), unit.end());
      plant(base, arr);
      const std::vector<uint8_t> yref = random_seq(h, 150);
      plant(base + 400, yref);
      fam.push_back({'F', sub(arr, 0, 150), rcv(change(yref, {9, 28, 47, 66, 85, 104})), 5});
    }
    for (int n = 0; n < 4; ++n, base += 1300) {  // E: window chain skip
      const std::vector<uint8_t> x = random_seq(h, 150), yf = random_seq(h, 150);
      auto extra = [&](const std::vector<uint8_t>& v) {  // one more reference base at window boundary 78
        return cat(cat(sub(v, 0, 78), random_seq(h, 1)), sub(v, 78, 150));
      };
      plant(base, change(x, {20}));
      plant(base + 160, extra(x));
      plant(base + 330, extra(yf));
      plant(base + 490, change(yf, {20}));
      fam.push_back({'E', x, rcv(yf), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // G: the checker's (P1), U1 + U2
      const std::vector<uint8_t> x = random_seq(h, 150), yf = random_seq(h, 150);
      plant(base, x);
      plant(base + 400, yf);
      plant(base + 700, change(x, {9, 28, 47, 66}));  // a mismatch in each searched part
      plant(base + 1100, change(yf, {9, 28, 47, 66}));
      fam.push_back({'G', x, rcv(yf), 3});
    }
    for (int n = 0; n < 3; ++n, base += 1600) {  // H: the checker's pad
      const std::vector<uint8_t> x = random_seq(h, 150), yf = random_seq(h, 150);
      plant(base, x);
      plant(base + 400, yf);
      plant(base + 900, cat(cat(sub(x, 0, 76), random_seq(h, 3)), sub(x, 76, 150)));  // 76M3D74M: 141
      plant(base + 1200, yf);
      fam.push_back({'H', x, rcv(yf), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // I: the checker's x elsewhere in R1's chain
      const std::vector<uint8_t> unit = random_seq(h, 20);
      std::vector<uint8_t> arr;
      for (int c = 0; c < 16; ++c) arr.insert(arr.end(), unit.begin(), unit.end());
      plant(base, change(arr, {300}));  // x's copy at shift 160 now has a mismatch: 145
      const std::vector<uint8_t> yref = random_seq(h, 150);
      plant(base + 400, yref);
      fam.push_back({'I', sub(arr, 0, 150), rcv(change(yref, {9, 28, 47, 66, 85, 104})), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // J: the checker's other partner of R1's x
      const std::vector<uint8_t> x = random_seq(h, 110), yf = random_seq(h, 110);
      plant(base, x);
      plant(base + 290, change(yf, {6, 19, 31, 43, 55, 67, 79, 91}));       // 70
      plant(base + 450, change(yf, {6, 19, 31, 43, 55, 67, 79, 91, 103}));  // 65
      fam.push_back({'J', x, rcv(yf), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // K: a second partner found (the point MAPQ)
      // R1's x with two partners, as J, but the second scores above the
      // window bound (65), so the window search returns it: 7 mismatches and
      // a 1-bp deletion inside index part 2 (103 - 28 - 7 = 68; window part 8
      // exact), the pair 178. No index part of either partner is exact, so no
      // anchor realizes that pair: only "y elsewhere in R1's window" finds it.
      const std::vector<uint8_t> x = random_seq(h, 110), yf = random_seq(h, 110);
      plant(base, x);
      plant(base + 290, change(yf, {6, 19, 31, 43, 55, 67, 79, 91}));  // 70
      const std::vector<uint8_t> y2 = change(yf, {6, 19, 31, 43, 67, 79, 91});
      plant(base + 450, cat(cat(sub(y2, 0, 50), random_seq(h, 1)), sub(y2, 50, 110)));  // 50M1D60M: 68
      fam.push_back({'K', x, rcv(yf), 5});
    }
    // L-N: S2 and mates reaching into R1's from the left. Such a mate is a
    // shifted copy of R1's own alignment, not another pair; the searches
    // before R1's mate split at the cut, L + kPadMax before it (the window
    // search at or before it, the DP of window_fill after it).
    const std::initializer_list<int> F6 = {9, 28, 47, 66, 85, 104};  // F's y: no exact part, 120
    for (int n = 0; n < 3; ++n, base += 1300) {  // L: a copy of y wholly left of R1's y
      // One more mismatch (115, the pair 265), starting at the cut (the
      // window search), just after it (the DP) or 160 bp before R1's y.
      const std::vector<uint8_t> x = random_seq(h, 150), yref = random_seq(h, 150);
      plant(base, x);
      plant(base + 400, yref);
      const int64_t cut = 400 - 150 - kPadMax;
      plant(base + (n == 0 ? cut : n == 1 ? cut + 1 : 240), change(yref, {120}));
      fam.push_back({'L', x, rcv(change(yref, F6)), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // M: a copy of x wholly left of R1's x, in its chain
      // F's tandem array with a mismatch at 155 (in the placements at shifts
      // 20-140) and one at 5 (shift 0's): x is exact only at shift 160 (R1).
      // Its copy at shift 0 (145, the pair 265) lies wholly left of it, after
      // the cut; those at 20-140 overlap it.
      const std::vector<uint8_t> unit = random_seq(h, 20);
      std::vector<uint8_t> arr;
      for (int c = 0; c < 16; ++c) arr.insert(arr.end(), unit.begin(), unit.end());
      plant(base, change(arr, {5, 155}));
      const std::vector<uint8_t> yref = random_seq(h, 150);
      plant(base + 420, yref);
      fam.push_back({'M', sub(arr, 0, 150), rcv(change(yref, F6)), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // N: S2 tight, R1's shifted y left out
      // The base before R1's y repeats its first, so y one base left with a
      // 1-bp deletion scores 113 (the pair 263) and overlaps R1's y. The best
      // other pair, with y's copy wholly left (two more mismatches: 110), is
      // 260, and S2 must be exactly that.
      const std::vector<uint8_t> x = random_seq(h, 150), yref = random_seq(h, 150);
      plant(base, x);
      plant(base + 400, yref);
      T[at(base + 399)] = yref[0];
      plant(base + 240, change(yref, {120, 140}));
      fam.push_back({'N', x, rcv(change(yref, F6)), 5});
    }
    // O-Q: R1 is an exact pair (300) and one alternative scores within the
    // margin, but is not an other proper pair: counted, it would report a
    // pair found (the point MAPQ) where none exists. They lie on more
    // reference, drawn after the families above so that those (and every
    // result on them) stay as they were.
    {
      const std::vector<uint8_t> more = random_seq(h, 12000);
      T.insert(T.end() - kContigPad, more.begin(), more.end());
      tr.lengths.back() += 12000;
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // O: a partner beyond R1's x's partner range
      // y's copy (one mismatch, 145) starts 560 bp after x: inside the union
      // window of x's chain, whose starts reach pad + 149 past x's, but
      // beyond x's own partner range (500), so the pair (295) is improper.
      const std::vector<uint8_t> x = random_seq(h, 150), yref = random_seq(h, 150);
      plant(base, x);
      plant(base + 300, yref);
      plant(base + 560, change(yref, {75}));
      fam.push_back({'O', x, rcv(yref), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // P: x elsewhere in R1's chain, R1's y beyond its range
      // A tandem array (period 20, 360 bp) with mismatches at 5, 160 and 190:
      // x is exact only at shift 200 (R1, with y 400 bp on). Its copy at
      // shift 0 (145) starts before the cut (200 - 150 - kPadMax = 3), and
      // those at 20 and 40 (145) after it, all > 500 bp before y: improper.
      // Those at 100-180, in range, overlap R1's x.
      const std::vector<uint8_t> unit = random_seq(h, 20);
      std::vector<uint8_t> arr;
      for (int c = 0; c < 18; ++c) arr.insert(arr.end(), unit.begin(), unit.end());
      plant(base, change(arr, {5, 160, 190}));
      const std::vector<uint8_t> yref = random_seq(h, 150);
      plant(base + 600, yref);
      fam.push_back({'P', sub(arr, 0, 150), rcv(yref), 5});
    }
    for (int n = 0; n < 3; ++n, base += 1300) {  // Q: another anchor's pair, overlapping R1's in both mates
      // Both mates in two-copy tandems (period 100): x at 0 and 100, y at 400
      // and 500, four exact proper pairs. x's copies form two chains, more
      // than 2 pad + 1 apart, so the second x anchor realizes a pair that is
      // not R1's but overlaps it in both mates: a shifted copy of R1's pair.
      const std::vector<uint8_t> u = random_seq(h, 100), v = random_seq(h, 100);
      plant(base, cat(cat(u, u), sub(u, 0, 50)));
      plant(base + 400, cat(cat(v, v), sub(v, 0, 50)));
      fam.push_back({'Q', cat(u, sub(u, 0, 50)), rcv(cat(v, sub(v, 0, 50))), 5});
    }
    // R: S2 and a mate outside the band it was bounded in. Three copies of
    // the pair, each y about 300 bp after its x: C (x with a 34-bp deletion
    // at the part boundary 76: 110 + 150 = 260), R1 (y with a mismatch in a
    // searched part: 150 + 145 = 295) and D (x with a 12-bp deletion at 114,
    // y with two mismatches: 132 + 140 = 272). x's parts all occur three
    // times, so parts 0-5 are searched: D's x chain holds seeds only before
    // its deletion. Their anchors' bounds (C 300, R1 295, D 290) set the
    // order: the seed and C give R1 = 260, so R1's own anchor is evaluated
    // with relevant 250, and D's x anchor once R1 is known, in a band of +-8
    // around its one diagonal (relevant = R1 - 10 = 285), which the deletion
    // leaves. Bounded by the band's best (114 - 5 for the clip, + 150), S2
    // stayed at R1's y's bound (145 + U 120 = 265), below D's pair. More
    // reference, as for O-Q.
    {
      const std::vector<uint8_t> more = random_seq(h, 12000);
      T.insert(T.end() - kContigPad, more.begin(), more.end());
      tr.lengths.back() += 12000;
    }
    for (int n = 0; n < 3; ++n, base += 4000) {
      const std::vector<uint8_t> x = random_seq(h, 150), yref = random_seq(h, 150);
      auto deleted = [&](int at, int g) { return cat(cat(sub(x, 0, at), random_seq(h, g)), sub(x, at, 150)); };
      plant(base, deleted(76, 34));  // C
      plant(base + 334, yref);
      plant(base + 1300, x);  // R1
      plant(base + 1600, change(yref, {28}));
      plant(base + 2600, deleted(114, 12));  // D
      plant(base + 2912, change(yref, {66, 104}));
      fam.push_back({'R', x, rcv(yref), 5});
    }
    Index tix = Index::build(tr, 14, 4, 4);
    const IndexView tv = tix.view(tr);
    PairParams tp;
    tp.max_dist = 500;
    std::unique_ptr<Workspace> w1(new Workspace), w2(new Workspace);
    PairScratch tsc;
    int certified = 0, as_designed = 0;
    const check::Checker tck(tr, tix);
    PrCheck tprc;
    for (size_t i = 0; i < fam.size(); ++i) {
      const Fam& f = fam[i];
      tp.se = Params{f.k, 256};
      tp.se.min_support = 1;
      Result r1{}, r2{};
      const int L1 = static_cast<int>(f.m1.size()), L2 = static_cast<int>(f.m2.size());
      const PairOut po = certify_pair(tv, tp, f.m1.data(), L1, f.m2.data(), L2, *w1, *w2, tsc, r1, r2);
      const int opt = oracle_pair(T, f.m1, f.m2, tp.max_dist);
      const int expect = f.kind == 'A' ? 260 : f.kind == 'B' ? 248 : f.kind == 'D' ? 180 : f.kind == 'F' ? 270
                         : f.kind == 'G' || f.kind == 'H' ? 300 : f.kind == 'I' ? 270
                         : f.kind == 'J' || f.kind == 'K' ? 180 : f.kind == 'R' ? 295 : f.kind >= 'O' ? 300
                         : f.kind >= 'L' ? 270 : 290;
      const bool designed = opt == expect && (f.kind == 'A' ? !po.certified : po.certified);
      as_designed += designed;
      if (!designed)
        std::fprintf(stderr, "threshold pair %c%zu: oracle %d (designed %d), certified %d\n", f.kind, i, opt, expect,
                     static_cast<int>(po.certified));
      if (!po.certified) continue;
      ++certified;
      CHECK(po.score == opt, "threshold pair %c%zu: PR score %d != oracle %d", f.kind, i, po.score, opt);
      const int sub2 = oracle_pair_sub(T, f.m1, f.m2, tp.max_dist, r1, r2);
      CHECK(po.sub >= sub2, "threshold pair %c%zu: S2 %d below the best other pair %d", f.kind, i, po.sub, sub2);
      // L-N: S2 is the best other pair itself (N: not the shifted copy's 263).
      if (f.kind >= 'L' && f.kind <= 'N')
        CHECK(po.sub == sub2, "threshold pair %c%zu: S2 %d, the best other pair %d", f.kind, i, po.sub, sub2);
      // R: S2 is D's bound from x's full band (132 + 150), above its pair
      // (272) and below relevant (285).
      if (f.kind == 'R')
        CHECK(po.sub == 282, "threshold pair %c%zu: S2 %d, designed 282 (the best other pair %d)", f.kind, i, po.sub,
              sub2);
      // The best other pair found, by the path designed: x elsewhere in R1's
      // chain (F: a tie, I; M: wholly left of R1's x), y elsewhere in R1's
      // window (K; L: wholly left of R1's y), another anchor (H); D's and J's
      // other pairs score exactly the window bound, which the search never
      // returns: S2 bounds them, none is found. N's is 10 below R1: found,
      // and not reported (MAPQ 60 either way). O-Q have none: an improper
      // pair (O, P) or a shifted copy of R1's (Q) is not one. R's (C, 260)
      // is 35 below R1: not reported.
      const int found = f.kind == 'F' ? 270 : f.kind == 'I' || f.kind == 'L' || f.kind == 'M' ? 265
                        : f.kind == 'K' ? 178 : f.kind == 'H' ? 291
                        : f.kind == 'D' || f.kind == 'J' || f.kind == 'N' || f.kind >= 'O' ? kNoSub : INT32_MIN;
      CHECK(r1.sub_found == r2.sub_found && r1.sub_found <= po.sub, "threshold pair %c%zu: other pair found %d/%d, S2 %d",
            f.kind, i, r1.sub_found, r2.sub_found, po.sub);
      if (found != INT32_MIN)
        CHECK(r1.sub_found == found, "threshold pair %c%zu: other pair found %d, designed %d (S2 %d)", f.kind, i,
              r1.sub_found, found, po.sub);
      // The checker, with no single-end certificate: XQ rests on XS alone.
      const Result rr[2] = {r1, r2}, ss[2] = {Result{}, Result{}};
      const std::vector<uint8_t> mm[2] = {f.m1, f.m2};
      check_pr(tck, rr, ss, mm, tp.max_dist, sub2, "threshold pair", i, tprc);
    }
    std::fprintf(stderr, "threshold pairs: %zu built, %d behave as designed, %d certified and checked\n", fam.size(),
                 as_designed, certified);
    std::fprintf(stderr, "checker on threshold pairs: %d pairs, %d mates' XQ resting on XS, %d proven; %d of %d false "
                         "pair claims rejected\n",
                 tprc.pairs, tprc.needed, tprc.proven, tprc.caught, tprc.tampered);
    // Lemma WS itself: for each mate (reference orientation) and a range of
    // thresholds up to need = L - 2, in windows around its best start
    // (centred, ending there, starting there), window_search returns the
    // best alignment starting in the window, or that one scores <= *thr.
    int ws_checked = 0;
    for (size_t i = 0; i < fam.size(); ++i) {
      for (int x = 0; x < 2; ++x) {
        const std::vector<uint8_t> m = x ? rcv(fam[i].m2) : fam[i].m1;
        const int L = static_cast<int>(m.size());
        const std::vector<int> st = oracle_starts(T, m.data(), L);
        const int64_t p = std::max_element(st.begin(), st.end()) - st.begin();
        const int64_t win[3][2] = {{p - 150, p + 150}, {p - 300, p}, {p, p + 300}};
        for (const auto& w : win) {
          int opt = INT32_MIN;
          for (int64_t j = std::max<int64_t>(0, w[0]); j <= w[1] && j < static_cast<int64_t>(st.size()); ++j)
            opt = std::max(opt, st[j]);
          for (int need : {0, L - 30, L - 10, L - 7, L - 6, L - 5, L - 2}) {
            Band bd;
            int thr;
            const int v = window_search(tv, m.data(), L, w[0], w[1], tp.wq, need, tsc, &bd, &thr);
            ++ws_checked;
            CHECK(v == kNoSub ? opt <= thr : v == opt,
                  "Lemma WS %c%zu mate %d, starts [%lld, %lld], need %d: returned %d (threshold %d), best %d",
                  fam[i].kind, i, x + 1, static_cast<long long>(w[0]), static_cast<long long>(w[1]), need, v, thr,
                  opt);
          }
        }
      }
    }
    std::fprintf(stderr, "Lemma WS checked against the start oracle %d times\n", ws_checked);
  }


  // ---- Tier R (repeats): lo <= OPT <= hi against the whole-reference local
  // oracle; exact claims equal OPT; copies are verified string by string.
  {
    Index ix1 = Index::build(ref, 14, 1, 4);  // tier R needs s = 1
    const IndexView view1 = ix1.view(ref);
    // The same index as v4 files (8 key bits, none): equal ranges, and tier R
    // gives the same output with them (below).
    V4Copies c41;
    v4_copies(ref, ix1, c41);
    const uint64_t v4_tried1 = check_v4_ranges(ref, ix1, c41, seed + 43);
    std::fprintf(stderr, "v4 index (q=14 s=1, %d key bits below the bucket): %llu lookups equal with 8 and 0 bits\n",
                 2 * ix1.q - ix1.dir_bits, static_cast<unsigned long long>(v4_tried1));
    {
      // An odd number of key bits below the bucket (one directory bit less,
      // adjacent buckets merged): the reference supplies half a base more.
      Index ixo;
      ixo.q = ix1.q;
      ixo.s = ix1.s;
      ixo.dir_bits = ix1.dir_bits - 1;
      ixo.keys.owned.assign(ix1.keys.data(), ix1.keys.data() + ix1.keys.size());
      ixo.pos.owned.assign(ix1.pos.data(), ix1.pos.data() + ix1.pos.size());
      ixo.dir.owned.resize((size_t(1) << ixo.dir_bits) + 1);
      for (size_t b = 0; b < ixo.dir.owned.size(); ++b) ixo.dir.owned[b] = ix1.dir[2 * b];
      V4Copies co;
      v4_copies(ref, ixo, co);
      const uint64_t t = check_v4_ranges(ref, ixo, co, seed + 47);
      std::fprintf(stderr, "v4 index (q=14 s=1, %d key bits below the bucket): %llu lookups equal with 8 and 0 bits\n",
                   2 * ixo.q - ixo.dir_bits, static_cast<unsigned long long>(t));
    }
    const IndexView view1_v4[2] = {c41.i8.view(c41.r8), c41.i0.view(c41.r0)};
    RepeatScratch sc_v4[2];
    int v4_tier_r = 0;
    const auto& R = ref.seq.owned;
    auto rcs = [](std::vector<uint8_t> v) {
      std::reverse(v.begin(), v.end());
      for (auto& c : v) c = c < 4 ? static_cast<uint8_t>(3 - c) : c;
      return v;
    };
    RepeatParams cfgs[5];
    cfgs[1].tau = 2;
    cfgs[1].cmax = 64;
    cfgs[2].tau = 64;
    cfgs[2].samples = 2;
    for (int c = 3; c < 5; ++c) {  // interval mode: SUB bounds, extra chains, satellite fallback
      cfgs[c].tau = 256;
      cfgs[c].sub_margin = 20;
      cfgs[c].fallback_samples = 8;
      cfgs[c].lb_chains = 8;
    }
    cfgs[4].cmax = 8;  // most anchors unaffordable: the fallback samples
    cfgs[3].vote_occ = 256;  // seed votes as certa map --intervals (cfg 4 without)
    cfgs[3].vote_top = 8;
    cfgs[3].wide = 1;  // and the wide band
    std::unique_ptr<Workspace> ws(new Workspace);
    RepeatScratch sc;
    int checked = 0;
    int sub_r_checked = 0;
    for (int c = 0; c < 5; ++c) {
      int exact = 0, exact_rep = 0, ties = 0;
      for (size_t i = 0; i < reads.size(); ++i) {
        const bool rep = i >= repeat_first && i < bounds_first;
        if (!rep && !planted_bound(i) && i % 3 != 0) continue;  // oracle cost: all repeat and planted reads, a third of the others
        const auto& rd = reads[i].seq;
        const int L = static_cast<int>(rd.size());
        const RepeatOut o = repeat_tier(view1, cfgs[c], rd.data(), L, *ws, sc);
        for (int k = 0; k < 2; ++k) {
          const RepeatOut o4 = repeat_tier(view1_v4[k], cfgs[c], rd.data(), L, *ws, sc_v4[k]);
          ++v4_tier_r;
          CHECK(o4.claim == o.claim && o4.exact == o.exact && o4.lo == o.lo && o4.hi == o.hi &&
                    o4.copies == o.copies && o4.copy_pos[0] == o.copy_pos[0] && o4.copy_pos[1] == o.copy_pos[1] &&
                    o4.nparts == o.nparts && o4.nabsent == o.nabsent && o4.nocc == o.nocc && o4.sub_lo == o.sub_lo &&
                    o4.sub_hi == o.sub_hi && o4.has_aln == o.has_aln &&
                    (!o.has_aln || std::memcmp(&o4.aln, &o.aln, sizeof o.aln) == 0),
                "tier R cfg %d read %zu: output differs with the v4 index (%d key bits)", c, i, k ? 0 : 8);
        }
        if (!o.claim || o.lo == kNoSub) continue;
        if (local_truth[i] == INT32_MIN) local_truth[i] = oracle_local(R, rd.data(), L);
        ++checked;
        const int opt = local_truth[i];
        CHECK(o.lo <= opt && opt <= o.hi, "tier R cfg %d read %zu: OPT %d outside [%d, %d]", c, i, opt, o.lo, o.hi);
        CHECK(!o.exact || o.lo == opt, "tier R cfg %d read %zu: exact %d but OPT %d", c, i, o.lo, opt);
        CHECK(rescore_affine(view1, o.aln, rd) == o.lo, "tier R read %zu: CIGAR scores %d, lo %d", i,
              rescore_affine(view1, o.aln, rd), o.lo);
        CHECK(o.has_aln, "tier R read %zu: lo %d without an alignment", i, o.lo);
        // SUB interval: sub_lo <= SUB <= sub_hi, sub_hi <= hi.
        CHECK(o.sub_hi <= o.hi && (o.sub_lo == kNoSub || o.sub_lo <= o.sub_hi),
              "tier R cfg %d read %zu: SUB interval [%d, %d], hi %d", c, i, o.sub_lo, o.sub_hi, o.hi);
        if (o.has_aln && (o.sub_hi < opt || o.sub_lo != kNoSub) &&
            (planted_bound(i) || ((c == 3 || c == 4) && i % 2 == 0))) {
          const int sub = oracle_sub(R, rd, o.aln.strand, o.aln.ref_pos, ref_span_of(o.aln));
          ++sub_r_checked;
          CHECK(sub <= o.sub_hi, "tier R cfg %d read %zu: SUB %d above sub_hi %d (lo %d, exact %d)", c, i, sub,
                o.sub_hi, o.lo, o.exact);
          CHECK(o.sub_lo == kNoSub || o.sub_lo <= sub, "tier R cfg %d read %zu: sub_lo %d above SUB %d", c, i,
                o.sub_lo, sub);
        }
        exact += o.exact;
        exact_rep += o.exact && rep;
        if (o.copies >= 2) {
          ++ties;
          int64_t span = 0;
          for (int k = 0; k < o.aln.n_cigar; ++k)
            if ((o.aln.cigar[k] & 0xF) == kOpM || (o.aln.cigar[k] & 0xF) == kOpD) span += o.aln.cigar[k] >> 4;
          std::vector<uint8_t> w0(R.begin() + o.copy_pos[0], R.begin() + o.copy_pos[0] + span);
          std::vector<uint8_t> w1(R.begin() + o.copy_pos[1], R.begin() + o.copy_pos[1] + span);
          const bool same = o.copy_strand[1] == o.copy_strand[0];
          CHECK((same ? w1 == w0 : w1 == rcs(w0)), "tier R read %zu: claimed copy differs", i);
          CHECK(!same || o.copy_pos[1] + span <= o.copy_pos[0] || o.copy_pos[0] + span <= o.copy_pos[1],
                "tier R read %zu: claimed copy overlaps", i);
          for (uint8_t b : w0) CHECK(b < 4, "tier R read %zu: copy contains N", i);
        }
      }
      std::fprintf(stderr, "tier R cfg %d (tau %d, cmax %d): exact %d (repeat reads %d of %zu), copies>=2 %d\n", c,
                   cfgs[c].tau, cfgs[c].cmax, exact, exact_rep, bounds_first - repeat_first, ties);
    }
    std::fprintf(stderr, "tier R intervals checked against the local oracle: %d; SUB intervals: %d\n", checked,
                 sub_r_checked);
    std::fprintf(stderr, "tier R with the v4 index (8 and 0 key bits): %d outputs equal\n", v4_tier_r);

    // ---- Interval-mode placement of pairs (certa/interval.h): every record
    // rescores to its AS, [XL, XU] contains the mate's optimum, a proper pair
    // is proper, XQ <= MAPQ.
    {
      const int D = 500, Lp = 150;
      RepeatParams ip;
      ip.tau = 256;
      ip.sub_margin = 20;
      ip.fallback_samples = 8;
      ip.lb_chains = 8;
      ip.vote_occ = 256;  // as certa map --intervals
      ip.vote_top = 8;
      ip.wide = 1;  // the wide band, as certa map --intervals
      PairScratch psc;
      int placed = 0, proper_n = 0, rescued = 0, pair_checked = 0, improper_cert = 0, repaired = 0, local_paired = 0;
      auto contig_of = [&](int64_t pos) { return ref.contig_of(pos); };
      const check::Checker checker_p(ref, ix1);
      for (int n = 0; n < 60; ++n) {
        // Fragments from unique sequence, the 50-copy element and diverged
        // copies; mate 2 sometimes heavily mutated (only rescue can place it).
        const int F = Lp + static_cast<int>(g() % (D - Lp));
        int64_t f;
        switch (n % 3) {
          case 0: f = static_cast<int64_t>(ref.offsets[g() % 2]) + 1000 + static_cast<int64_t>(g() % 3000); break;
          case 1: f = static_cast<int64_t>(ref.offsets[0]) + 60200 + 350 * static_cast<int64_t>(g() % 40) -
                      static_cast<int64_t>(F) + 100 + static_cast<int64_t>(g() % 150); break;
          default: f = static_cast<int64_t>(ref.offsets[0]) + 10000 + 20000 * static_cast<int64_t>(g() % 3) +
                       static_cast<int64_t>(g() % 1500); break;
        }
        std::vector<uint8_t> a(R.begin() + f, R.begin() + f + Lp + 10);
        std::vector<uint8_t> b(R.begin() + f + F - Lp, R.begin() + f + F + 10);
        mutate(g, a, static_cast<int>(g() % 4));
        mutate(g, b, n % 4 == 3 ? 12 + static_cast<int>(g() % 8) : static_cast<int>(g() % 4));
        a.resize(Lp, 0);
        b.resize(Lp, 0);
        b = rcs(b);
        if (g() % 2) std::swap(a, b);
        const std::vector<uint8_t>* m[2] = {&a, &b};
        RepeatOut iv[2];
        Placement se[2], out[2];
        const RepeatOut* ivp[2] = {&iv[0], &iv[1]};
        const uint8_t* cp[2] = {a.data(), b.data()};
        const int Ls[2] = {Lp, Lp};
        for (int x = 0; x < 2; ++x) {
          iv[x] = repeat_tier(view1, ip, m[x]->data(), Lp, *ws, sc);
          Result none{};
          se[x] = place_single(none, 0, &iv[x], Lp);
        }
        const bool proper = place_pair(view1, D, 12, se, ivp, cp, Ls, psc, contig_of, out);
        proper_n += proper;
        for (int x = 0; x < 2; ++x) {
          const Placement& o = out[x];
          const int opt = local_one(R, m[x]->data(), Lp, 0, static_cast<int64_t>(R.size()));
          const std::vector<uint8_t> rcm = rcs(*m[x]);
          const int opt2 = std::max(opt, local_one(R, rcm.data(), Lp, 0, static_cast<int64_t>(R.size())));
          CHECK(o.xu >= opt2 && (o.xl == kNoSub || o.xl <= opt2), "pair %d mate %d: OPT %d outside [%d, %d]", n, x,
                opt2, o.xl, o.xu);
          CHECK(o.xq <= o.mapq, "pair %d mate %d: XQ %d above MAPQ %d", n, x, o.xq, o.mapq);
          if (!o.mapped) continue;
          ++placed;
          rescued += o.r.tier == kTierMR;
          CHECK(rescore_affine(view1, o.r, *m[x]) == o.r.score, "pair %d mate %d: CIGAR scores %d, AS %d", n, x,
                rescore_affine(view1, o.r, *m[x]), o.r.score);
          CHECK(o.xl != kNoSub && o.r.score <= o.xl, "pair %d mate %d: AS %d above XL %d", n, x, o.r.score, o.xl);
        }
        for (int x = 0; x < 2; ++x) {
          check::Work w;
          const check::Verdict v = checker_p.check(claim_of(out[x], *m[x]), &w);
          ++pair_checked;
          CHECK(v == check::kAccepted, "pair %d mate %d: checker says %s", n, x, check::kVerdictNames[v]);
        }
        if (proper) {
          const Result& fw = out[0].r.strand ? out[1].r : out[0].r;
          const Result& rv = out[0].r.strand ? out[0].r : out[1].r;
          CHECK(out[0].mapped && out[1].mapped && out[0].r.strand != out[1].r.strand && rv.ref_pos >= fw.ref_pos &&
                    rv.ref_pos - fw.ref_pos <= D,
                "pair %d: claimed proper but not", n);
        }
        // --iv-rescue local adds a pair only where the window searches found
        // none: a pair found end to end is written the same way. A pair it
        // finds keeps one mate's single-end record and moves the other, which
        // had no certificate (MR, XQ 0); the checker accepts both records.
        {
          Placement lo[2];
          const bool lp = place_pair(view1, D, 12, se, ivp, cp, Ls, psc, contig_of, lo, kRescueLocalMapq);
          bool same = lp == proper;
          for (int x = 0; x < 2 && same; ++x)
            same = lo[x].mapped == out[x].mapped && lo[x].mapq == out[x].mapq && lo[x].xl == out[x].xl &&
                   (!lo[x].mapped || (same_alignment(lo[x].r, out[x].r) && lo[x].r.tier == out[x].r.tier));
          if (proper || !lp) {
            CHECK(same, "pair %d: the local rescue changed a pair found end to end, or made none", n);
          } else {
            ++local_paired;
            int kept = 0;
            for (int x = 0; x < 2; ++x) {
              const bool k = se[x].mapped && same_alignment(lo[x].r, se[x].r);
              kept += k;
              CHECK(k || (lo[x].r.tier == kTierMR && lo[x].xq == 0 &&
                          (!se[x].mapped || se[x].r.tier == kTierR || se[x].r.tier == kTierIV) &&
                          rescore_affine(view1, lo[x].r, *m[x]) == lo[x].r.score),
                    "pair %d mate %d: placed by the local rescue as tier %d, XQ %d", n, x, lo[x].r.tier, lo[x].xq);
              check::Work w;
              const check::Verdict v = checker_p.check(claim_of(lo[x], *m[x]), &w);
              CHECK(v == check::kAccepted, "pair %d mate %d (local rescue): checker says %s", n, x,
                    check::kVerdictNames[v]);
            }
            CHECK(kept == 1, "pair %d: the local rescue kept %d single-end records", n, kept);
          }
        }
        // --iv-pair all: the same mates as if both were certified (tier S1,
        // MAPQ 60) and not a proper pair. A moved mate becomes MR with XQ 0 and
        // MAPQ <= 40; the other keeps its locus, tier and at least its MAPQ.
        const Result& f0 = se[0].r.strand ? se[1].r : se[0].r;
        const Result& r0s = se[0].r.strand ? se[0].r : se[1].r;
        if (se[0].mapped && se[1].mapped &&
            (se[0].r.strand == se[1].r.strand || r0s.ref_pos < f0.ref_pos || r0s.ref_pos - f0.ref_pos > D)) {
          Placement cs[2], co[2];
          for (int x = 0; x < 2; ++x) {
            cs[x] = se[x];
            cs[x].r.tier = kTierS1;
            cs[x].r.certified = 1;
            cs[x].mapq = 60;
          }
          const RepeatOut* none[2] = {nullptr, nullptr};
          ++improper_cert;
          if (place_pair(view1, D, 12, cs, none, cp, Ls, psc, contig_of, co)) {
            ++repaired;
            int moved = 0;
            for (int x = 0; x < 2; ++x) {
              CHECK(co[x].mapped, "certified pair %d mate %d: unmapped after re-pairing", n, x);
              CHECK(rescore_affine(view1, co[x].r, *m[x]) == co[x].r.score, "certified pair %d mate %d: CIGAR", n, x);
              if (co[x].r.tier == kTierMR) {
                ++moved;
                CHECK(co[x].xq == 0 && co[x].mapq <= 40, "certified pair %d mate %d: MR with XQ %d, MAPQ %d", n, x,
                      co[x].xq, co[x].mapq);
              } else {
                CHECK(co[x].r.tier == kTierS1 && same_locus(co[x].r, cs[x].r) && co[x].mapq >= cs[x].mapq,
                      "certified pair %d mate %d: the anchor changed", n, x);
              }
              check::Work w;
              const check::Verdict v = checker_p.check(claim_of(co[x], *m[x]), &w);
              CHECK(v == check::kAccepted, "certified pair %d mate %d: checker says %s", n, x, check::kVerdictNames[v]);
            }
            CHECK(moved >= 1, "certified pair %d: re-paired without moving a mate", n);
            const Result& fw = co[0].r.strand ? co[1].r : co[0].r;
            const Result& rv = co[0].r.strand ? co[0].r : co[1].r;
            CHECK(co[0].r.strand != co[1].r.strand && rv.ref_pos >= fw.ref_pos && rv.ref_pos - fw.ref_pos <= D,
                  "certified pair %d: re-paired but not proper", n);
          }
        }
      }
      {
        // A mate just beyond its partner's window, inside the tandem array
        // (30 copies of a 37-base unit at chr1:75000): its best alignments in
        // the window are its copies one and two units earlier, which overlap
        // its single-end alignment. The pair written must be the proper pair
        // found, with that mate moved (MR), not its single-end record kept
        // and flagged proper.
        const int64_t arr = static_cast<int64_t>(ref.offsets[0]) + 75000;
        const int64_t s1 = arr + 2 * 37 + 5, a0 = s1 - D - 20;
        CHECK(std::equal(R.begin() + s1 - 37, R.begin() + s1 - 37 + Lp, R.begin() + s1) &&
                  std::equal(R.begin() + s1 - 74, R.begin() + s1 - 74 + Lp, R.begin() + s1) &&
                  !std::equal(R.begin() + s1 - 111, R.begin() + s1 - 111 + Lp, R.begin() + s1),
              "tandem shift test: the array is not where expected");
        std::vector<uint8_t> a(R.begin() + a0, R.begin() + a0 + Lp);
        std::vector<uint8_t> b = rcs(std::vector<uint8_t>(R.begin() + s1, R.begin() + s1 + Lp));
        Placement cs[2], co[2];
        for (int x = 0; x < 2; ++x) {
          cs[x] = model_placement(kTierS1, 60, 0, 3, 3, 1, 1, 40, 0, 0, Lp * kMatch);
          cs[x].r.certified = 1;
          cs[x].r.strand = static_cast<uint8_t>(x);
          cs[x].r.ref_pos = x ? s1 : a0;
          cs[x].xl = cs[x].xu = Lp * kMatch;
        }
        CHECK(rescore_affine(view1, cs[0].r, a) == cs[0].r.score && rescore_affine(view1, cs[1].r, b) == cs[1].r.score,
              "tandem shift test: single-end alignments do not score %d", Lp * kMatch);
        const RepeatOut* none[2] = {nullptr, nullptr};
        const uint8_t* cp[2] = {a.data(), b.data()};
        const int Ls[2] = {Lp, Lp};
        const bool pr = place_pair(view1, D, 12, cs, none, cp, Ls, psc, contig_of, co);
        CHECK(pr, "tandem shift test: no proper pair found");
        if (pr) {
          const int64_t gap = co[1].r.ref_pos - co[0].r.ref_pos;
          CHECK(co[0].r.ref_pos == a0 && co[0].r.tier == kTierS1 && co[1].r.tier == kTierMR && co[1].xq == 0 &&
                    gap >= 0 && gap <= D && same_locus(co[1].r, cs[1].r) && co[1].r.ref_pos != s1,
                "tandem shift test: mate 2 at %lld (tier %d), %lld after mate 1; expected a moved copy within %d",
                static_cast<long long>(co[1].r.ref_pos - arr), co[1].r.tier, static_cast<long long>(gap), D);
        }
      }
      {
        // --iv-rescue local (rescue_mate_local, window_local): mates the
        // window search cannot find, in the window of a partner placed
        // exactly with MAPQ 60, in unique sequence (chr1 46500-49800, free):
        //  kind 0, chimeric: 55 bases from the window and 95 random ones,
        //    after them or (orient 1) before them (55M95S or 95S55M, 50;
        //    minibwa's 51M100S, 110S41M);
        //  kind 1, divergent: 16 mismatches, one every 9 bases (150M, 70);
        //  kind 2, long gaps: a 60-base deletion and a 2-base insertion
        //    (70M60D35M2I43M, 74), starting 5 bases from the window's far
        //    end, so the alignment ends 202 bases past it.
        // All score below the window search's threshold L - 54 = 96 (kind 2
        // also has a gap wider than its band). The anchor is the forward
        // mate (orient 0) or the reverse one (orient 1). With the local
        // rescue, the mate is placed (MR, XQ 0, MAPQ 40) at the window's
        // best alignment (the oracle's), the anchor is kept, and the checker
        // accepts the record. It is not placed without the local rescue,
        // next to a partner below kRescueLocalMapq (a certified one with
        // MAPQ 39, or one without a certificate with MAPQ 60 but XQ 39), or
        // below kMinScore (a 30-base piece, 25, against an IV record
        // scoring 35), and a certified mate is never moved.
        std::mt19937_64 gl(seed ^ 0x10ca1ULL);  // its own stream: the data of the tests after this stay as they were
        auto flip = [&](uint8_t c) { return static_cast<uint8_t>((c + 1 + gl() % 3) % 4); };
        int rescued_local = 0;
        for (int kind = 0; kind < 4; ++kind)
          for (int orient = 0; orient < 2; ++orient) {
            const int64_t sf = static_cast<int64_t>(ref.offsets[0]) + 46500 + 800 * kind + 300 * orient;
            // The forward mate starts at sf, the reverse one at sr; the
            // rescued mate (y) is built from the reference at sy.
            const int64_t sr = kind == 2 ? sf + (orient == 0 ? D - 5 : 5) : sf + 300;
            const int y = orient == 0 ? 1 : 0, xa = 1 - y;
            const int64_t sy = y == 1 ? sr : sf, sa = y == 1 ? sf : sr;
            auto from = [&](int64_t a, int64_t b) { return std::vector<uint8_t>(R.begin() + a, R.begin() + b); };
            std::vector<uint8_t> gy;  // mate y as it aligns (forward reference orientation)
            int planted_score;
            if (kind == 0 || kind == 3) {  // kind 3: the 30-base piece of the floor check
              const int keep = kind == 0 ? 55 : 30;
              gy = from(sy, sy + keep);
              std::vector<uint8_t> rest = random_seq(gl, Lp - keep);
              if (kind == 0 && orient == 1) {  // 95S55M: the clip before the piece
                rest.back() = flip(R[sy - 1]);
                gy.insert(gy.begin(), rest.begin(), rest.end());
              } else {
                rest[0] = flip(R[sy + keep]);
                gy.insert(gy.end(), rest.begin(), rest.end());
              }
              planted_score = keep - kClip;
            } else if (kind == 1) {
              gy = from(sy, sy + Lp);
              for (int k = 0; k < 16; ++k) gy[5 + 9 * k] = flip(gy[5 + 9 * k]);
              planted_score = Lp - 16 * (kMatch + kMismatch);
            } else {
              gy = from(sy, sy + 70);
              const std::vector<uint8_t> mid = from(sy + 130, sy + 165), ins = random_seq(gl, 2),
                                         tail = from(sy + 165, sy + 208);
              gy.insert(gy.end(), mid.begin(), mid.end());
              gy.insert(gy.end(), ins.begin(), ins.end());
              gy.insert(gy.end(), tail.begin(), tail.end());
              planted_score = (Lp - 2) - (kGapOpen + 60 * kGapExt) - (kGapOpen + 2 * kGapExt);
            }
            CHECK(static_cast<int>(gy.size()) == Lp, "local rescue kind %d: read length %zu", kind, gy.size());
            std::vector<uint8_t> m[2];
            m[y] = y == 1 ? rcs(gy) : gy;  // as sequenced
            m[xa] = xa == 1 ? rcs(from(sa, sa + Lp)) : from(sa, sa + Lp);
            const uint8_t* cp[2] = {m[0].data(), m[1].data()};
            const int Ls[2] = {Lp, Lp};
            const RepeatOut* none[2] = {nullptr, nullptr};
            Placement cs[2], co[2];
            cs[xa] = model_placement(kTierS1, 60, 0, 3, 3, 1, 1, 40, 0, 0, Lp * kMatch);
            cs[xa].r.certified = 1;
            cs[xa].r.strand = static_cast<uint8_t>(xa);
            cs[xa].r.ref_pos = sa;
            cs[xa].xl = cs[xa].xu = Lp * kMatch;
            CHECK(rescore_affine(view1, cs[xa].r, m[xa]) == Lp * kMatch, "local rescue kind %d: anchor scores %d", kind,
                  rescore_affine(view1, cs[xa].r, m[xa]));
            cs[y].xu = Lp * kMatch;  // unmapped, no interval claim (place_single)
            if (kind == 3) {         // an IV record elsewhere (chr2) scoring 35: the pair needs > 18
              cs[y] = model_placement(kTierIV, 0, 0, -1, -1, 1, 1, 0, 0, 0, 35);
              cs[y].r.strand = static_cast<uint8_t>(y);
              cs[y].r.ref_pos = static_cast<int64_t>(ref.offsets[1]) + 30000;
              cs[y].xl = 35;
              cs[y].xu = Lp * kMatch;
            }
            const bool off = place_pair(view1, D, 12, cs, none, cp, Ls, psc, contig_of, co);
            CHECK(!off && co[y].mapped == cs[y].mapped && (!co[y].mapped || co[y].r.tier == kTierIV),
                  "local rescue kind %d orient %d: placed by the window search alone (tier %d)", kind, orient,
                  co[y].r.tier);
            const bool on = place_pair(view1, D, 12, cs, none, cp, Ls, psc, contig_of, co, kRescueLocalMapq);
            if (kind == 3) {
              CHECK(!on && co[y].r.tier == kTierIV && co[y].r.ref_pos == cs[y].r.ref_pos,
                    "local rescue orient %d: a piece scoring %d below kMinScore was placed (tier %d)", orient,
                    planted_score, co[y].r.tier);
              continue;
            }
            CHECK(on, "local rescue kind %d orient %d: no proper pair", kind, orient);
            if (!on) continue;
            ++rescued_local;
            const Placement& o = co[y];
            // The window's best: starts in [smin, smax], as the read aligns there.
            const int64_t smin = y == 1 ? sa : sa - D, smax = y == 1 ? sa + D : sa;
            const int best = local_one(R, gy.data(), Lp, smin, smax + 2 * Lp);
            CHECK(o.mapped && o.r.tier == kTierMR && o.xq == 0 && o.mapq == 40 && o.r.strand == y &&
                      o.r.ref_pos == sy && o.r.score == best && best >= planted_score,
                  "local rescue kind %d orient %d: tier %d XQ %d MAPQ %d strand %d at %+lld, AS %d; expected MR, 0, "
                  "40, %d at 0, the window's best %d (planted %d)",
                  kind, orient, o.r.tier, o.xq, o.mapq, o.r.strand, static_cast<long long>(o.r.ref_pos - sy),
                  o.r.score, y, best, planted_score);
            CHECK(rescore_affine(view1, o.r, m[y]) == o.r.score,
                  "local rescue kind %d orient %d: CIGAR scores %d, AS %d", kind, orient,
                  rescore_affine(view1, o.r, m[y]), o.r.score);
            CHECK(o.xl == o.r.score && o.xu == Lp * kMatch, "local rescue kind %d orient %d: [XL, XU] = [%d, %d]", kind,
                  orient, o.xl, o.xu);
            CHECK(co[xa].r.tier == kTierS1 && co[xa].r.ref_pos == sa && co[xa].mapq == 60,
                  "local rescue kind %d orient %d: the anchor changed", kind, orient);
            check::Work w;
            const check::Verdict v = checker_p.check(claim_of(o, m[y]), &w);
            CHECK(v == check::kAccepted, "local rescue kind %d orient %d: checker says %s", kind, orient,
                  check::kVerdictNames[v]);
            // A partner below kRescueLocalMapq vouches for nothing; without
            // a certificate, its XQ counts, not its MAPQ.
            Placement weak[2] = {cs[0], cs[1]}, wo[2];
            weak[xa].mapq = kRescueLocalMapq - 1;
            CHECK(!place_pair(view1, D, 12, weak, none, cp, Ls, psc, contig_of, wo, kRescueLocalMapq) && !wo[y].mapped,
                  "local rescue kind %d orient %d: placed next to a partner with MAPQ %d", kind, orient,
                  weak[xa].mapq);
            for (int xq = kRescueLocalMapq - 1; xq <= kRescueLocalMapq; ++xq) {
              Placement iv_anchor[2] = {cs[0], cs[1]}, io[2];
              iv_anchor[xa].r.tier = kTierIV;
              iv_anchor[xa].r.certified = 0;
              iv_anchor[xa].mapq = 60;
              iv_anchor[xa].xq = xq;
              const bool ip = place_pair(view1, D, 12, iv_anchor, none, cp, Ls, psc, contig_of, io, kRescueLocalMapq);
              CHECK(ip == (xq >= kRescueLocalMapq) && io[y].mapped == ip,
                    "local rescue kind %d orient %d: an IV partner with MAPQ 60 and XQ %d %s", kind, orient, xq,
                    ip ? "vouched for its window" : "did not vouch for its window");
            }
            // A certified mate (here SL, elsewhere, scoring 60) stays.
            if (kind == 1) {
              Placement cert[2] = {cs[0], cs[1]}, ce[2];
              cert[y] = model_placement(kTierSL, 30, 0, -1, -1, 1, 1, 0, 0, 0, 60);
              cert[y].r.certified = 1;
              cert[y].r.strand = static_cast<uint8_t>(y);
              cert[y].r.ref_pos = static_cast<int64_t>(ref.offsets[1]) + 30000;
              cert[y].xl = 60;
              cert[y].xu = Lp * kMatch;
              CHECK(!place_pair(view1, D, 12, cert, none, cp, Ls, psc, contig_of, ce, kRescueLocalMapq) &&
                        ce[y].r.tier == kTierSL && ce[y].r.ref_pos == cert[y].r.ref_pos,
                    "local rescue orient %d: a certified mate was moved (tier %d)", orient, ce[y].r.tier);
            }
          }
        std::fprintf(stderr, "local mate rescue: %d of 6 mates placed\n", rescued_local);
        // The local rescue never competes with a pair found end to end. In
        // the 40-copy element (copies at chr1 60200 + 350 r, 300 bases, then
        // a unique 50-base spacer), mate 1 is the element's first 150 bases,
        // placed (as if confidently) at copy p; mate 2 is the 100 bases after
        // copy p's element start + 300, then copy q's spacer, and its IV
        // record is that spacer (100S50M, 45). The window search places mate
        // 1 at copy q next to mate 2 (195, above 150 + 45 - 17), so mate 1
        // moves. A local alignment of mate 2 in copy p's window (100M50S, 95)
        // would make a better pair (245, above 150 + 95 - 17), but there is
        // already one. Copies p and q (not the mutated ones, r % 7 == 3) are
        // chosen so that mate 2's alignment at copy p does not extend into
        // copy q's spacer: it scores at most 96, which the window search
        // does not find (the reference, and so this, depends on the seed).
        {
          const int64_t e0 = static_cast<int64_t>(ref.offsets[0]) + 60200;
          int64_t P = -1, Q = -1;
          int pbest = 0;
          std::vector<uint8_t> gb;
          for (int p = 4; p < 9 && P < 0; ++p)
            for (int q = 20; q < 30 && P < 0; ++q) {
              const int64_t cpp = e0 + 350 * p, cpq = e0 + 350 * q;
              if (p % 7 == 3 || q % 7 == 3 || !std::equal(R.begin() + cpp, R.begin() + cpp + Lp, R.begin() + cpq) ||
                  R[cpq + 300] == R[cpp + 400])
                continue;
              std::vector<uint8_t> g(R.begin() + cpp + 300, R.begin() + cpp + 400);
              g.insert(g.end(), R.begin() + cpq + 300, R.begin() + cpq + 350);
              const int o = local_one(R, g.data(), Lp, cpp, cpp + D + 2 * Lp);  // the window's best
              if (o >= 95 && o <= 96) {
                P = cpp;
                Q = cpq;
                pbest = o;
                gb = g;
              }
            }
          CHECK(P >= 0, "competition test: no pair of element copies fits");
          if (P < 0) P = e0 + 5 * 350, Q = e0 + 20 * 350, gb.assign(Lp, 0);
          std::vector<uint8_t> a(R.begin() + P, R.begin() + P + Lp);
          const std::vector<uint8_t> b = rcs(gb);
          Placement cs[2], co[2], cl[2];
          cs[0] = model_placement(kTierS1, 60, 0, 3, 3, 1, 1, 40, 0, 0, Lp * kMatch);
          cs[0].r.certified = 1;
          cs[0].r.ref_pos = P;
          cs[0].xl = cs[0].xu = Lp * kMatch;
          cs[1] = model_placement(kTierIV, 0, 0, -1, -1, 1, 1, 0, 0, 100, 45);
          cs[1].r.strand = 1;
          cs[1].r.ref_pos = Q + 300;
          cs[1].xl = 45;
          cs[1].xu = Lp * kMatch;
          CHECK(rescore_affine(view1, cs[1].r, b) == 45, "competition test: mate 2's record scores %d",
                rescore_affine(view1, cs[1].r, b));
          const RepeatOut* none[2] = {nullptr, nullptr};
          const uint8_t* cp[2] = {a.data(), b.data()};
          const int Ls[2] = {Lp, Lp};
          Result w;
          const bool lw = rescue_mate_local(view1, D, cs[0].r, b.data(), Lp, kMinScore - 1, psc, contig_of, w);
          CHECK(lw && w.score == pbest && w.ref_pos == P + 300,
                "competition test: the local alignment at copy p scores %d at %+lld, the window's best %d",
                lw ? w.score : -1, lw ? static_cast<long long>(w.ref_pos - P) : -1LL, pbest);
          const bool off = place_pair(view1, D, 12, cs, none, cp, Ls, psc, contig_of, co);
          const bool on = place_pair(view1, D, 12, cs, none, cp, Ls, psc, contig_of, cl, kRescueLocalMapq);
          CHECK(off && co[0].r.tier == kTierMR && co[0].r.ref_pos == Q && co[1].r.tier == kTierIV,
                "competition test: the window search did not move mate 1 to copy q");
          bool same = on == off;
          for (int x = 0; x < 2 && same; ++x)
            same = cl[x].mapped == co[x].mapped && cl[x].mapq == co[x].mapq && same_alignment(cl[x].r, co[x].r) &&
                   cl[x].r.tier == co[x].r.tier;
          CHECK(same, "competition test: the local rescue replaced a pair found end to end (mate 1 at %+lld)",
                static_cast<long long>(cl[0].r.ref_pos - Q));
        }
      }
      std::fprintf(stderr, "interval pairs: %d records placed (%d by the pair window), %d proper pairs of 60; %d checked\n",
                   placed, rescued, proper_n, pair_checked);
      std::fprintf(stderr, "improper certified pairs: %d, re-paired %d; pairs only the local rescue makes: %d\n",
                   improper_cert, repaired, local_paired);
      CHECK(repaired > 0, "no improper certified pair was re-paired");
    }

    // ---- The checker on tier R and pair records (index q = 14, s = 1), and
    // index validation.
    {
      const check::Checker checker1(ref, ix1);
      RepeatParams ip;
      ip.tau = 256;
      ip.sub_margin = 20;
      ip.fallback_samples = 8;
      ip.lb_chains = 8;
      ip.vote_occ = 256;  // as certa map --intervals
      ip.vote_top = 8;
      ip.wide = 1;  // the wide band, as certa map --intervals
      int acc = 0, total = 0, tampered = 0, caught = 0, by_proof = 0;
      for (size_t i = 0; i < reads.size(); ++i) {
        if (i % 2 && !planted_bound(i)) continue;
        const auto& rd = reads[i].seq;
        const int L = static_cast<int>(rd.size());
        const RepeatOut o = repeat_tier(view1, ip, rd.data(), L, *ws, sc);
        if (!o.claim) continue;
        Result none{};
        const Placement pl = place_single(none, 0, &o, L);
        const check::Claim c = claim_of(pl, rd);
        check::Work w;
        const check::Verdict v = checker1.check(c, &w);
        ++total;
        acc += v == check::kAccepted;
        CHECK(v == check::kAccepted, "tier R read %zu: checker says %s (XL %d XU %d XH %d XQ %d)", i,
              check::kVerdictNames[v], c.xl, c.xu, c.xh, c.xq);
        if (local_truth[i] == INT32_MIN) local_truth[i] = oracle_local(R, rd.data(), L);
        const int opt = local_truth[i];
        if (opt - 1 >= 0) {  // with no alignment shown, only the bound search can refute it
          check::Claim t = c;
          t.mapped = false;
          t.xl = t.xh = check::kNone;
          t.xq = 0;
          t.has_alt = false;
          t.xu = opt - 1;
          check::Work w2;
          ++tampered;
          const check::Verdict v2 = checker1.check(t, &w2);
          const bool rej = v2 != check::kAccepted;
          caught += rej;
          by_proof += v2 == check::kXUUnproven;
          CHECK(rej, "tier R read %zu: false XU = OPT - 1 = %d accepted", i, opt - 1);
        }
        if (pl.mapped && pl.xq > 0 && i % 4 == 0) {
          const int sub = oracle_sub(R, rd, pl.r.strand, pl.r.ref_pos, ref_span_of(pl.r));
          if (sub >= 19 && sub < c.as) {
            check::Claim t = c;
            t.xh = sub - 1;
            check::Work w2;
            ++tampered;
            const check::Verdict v2 = checker1.check(t, &w2);
            const bool rej = v2 != check::kAccepted;
            caught += rej;
            by_proof += v2 == check::kXHUnproven;
            CHECK(rej, "tier R read %zu: false XH = SUB - 1 = %d accepted", i, sub - 1);
          }
        }
      }
      std::fprintf(stderr,
                   "checker: tier R records accepted %d of %d; %d of %d falsified claims rejected (%d by the bound "
                   "search, the rest as XL > XU or wrong XQ)\n",
                   acc, total, caught, tampered, by_proof);

      // Index validation: the in-memory, the memory-mapped (16-bit keys) and
      // the s = 1 index are valid, with the reference written as FASTA;
      // corruptions are not.
      const std::string fa = "test_certa." + std::to_string(getpid()) + ".tmp.fa";
      {
        std::ofstream out(fa);
        for (size_t c = 0; c < ref.names.size(); ++c) {
          out << '>' << ref.names[c] << " test\n";
          for (uint64_t k = 0; k < ref.lengths[c]; ++k) {
            out << "ACGTN"[R[ref.offsets[c] + k]];
            if (k % 60 == 59 || k + 1 == ref.lengths[c]) out << '\n';
          }
        }
      }
      std::string why;
      CHECK(check::validate_index(ref, ix, fa, 4, &why), "index q14 s4 invalid: %s", why.c_str());
      CHECK(check::validate_index(ref, ix1, fa, 4, &why), "index q14 s1 invalid: %s", why.c_str());
      CHECK(check::validate_index(ref_m, ix_m, fa, 4, &why), "memory-mapped index invalid: %s", why.c_str());
      CHECK(check::validate_index(c4.r8, c4.i8, fa, 4, &why), "v4 index (8 key bits) invalid: %s", why.c_str());
      CHECK(check::validate_index(c4.r0, c4.i0, fa, 4, &why), "v4 index (no key bits) invalid: %s", why.c_str());
      {
        // A stored byte that disagrees with the reference is rejected.
        Index bad = c4.i8;
        bad.keys8.owned.assign(c4.i8.keys8.data(), c4.i8.keys8.data() + c4.i8.keys8.size());
        bad.keys8.ptr = nullptr;
        bad.keys8.owned[bad.keys8.owned.size() / 2] ^= 1;
        std::string w;
        CHECK(!check::validate_index(c4.r8, bad, "", 4, &w), "v4 index with a wrong key byte accepted");
      }
      auto corrupt = [&](const char* what, const std::function<void(Index&)>& f) {
        Index bad = ix;
        f(bad);
        std::string w;
        CHECK(!check::validate_index(ref, bad, "", 4, &w), "corrupted index accepted (%s)", what);
      };
      corrupt("position moved", [](Index& b) { b.pos.owned[b.pos.owned.size() / 2] += 4; });
      corrupt("key changed", [](Index& b) { b.keys.owned[b.keys.owned.size() / 3] ^= 1; });
      corrupt("entry dropped", [](Index& b) {
        b.keys.owned.pop_back();
        b.pos.owned.pop_back();
        b.dir.owned.back() -= 1;
      });
      corrupt("entry duplicated", [](Index& b) { b.pos.owned[1] = b.pos.owned[0]; b.keys.owned[1] = b.keys.owned[0]; });
      {
        Reference r2 = ref;
        r2.seq.owned[ref.offsets[1] + 77] = static_cast<uint8_t>((r2.seq.owned[ref.offsets[1] + 77] + 1) % 4);
        std::string w;
        CHECK(!check::validate_index(r2, ix, fa, 4, &w), "a reference differing from the FASTA accepted");
      }
      std::remove(fa.c_str());
      std::fprintf(stderr, "checker: index validation (5 valid, 6 corruptions rejected) done\n");
    }
  }

  // ---- Pass V (adaptive parts, certify_vparts; THEORY.md §4b) against the
  // edit-distance oracle with radii up to VMAX: a certified d1 is the global
  // minimum, nothing within the radius is missed, a unique best with no second
  // locus within R has none, the result does not depend on threads or on the
  // order clusters are verified in, and [XL, XU] holds OPT. Lemma N and the
  // DP over disjoint q-mers are checked directly.
  {
    std::mt19937_64 gv(seed ^ 0xadab7ee5ULL);  // its own stream: the other tests' data stay as they were
    const auto& R = ref.seq.owned;
    {  // Lemma N: the reference q-mer at the aligned start of a stretch within one edit is a neighbour
      uint64_t keys[NBMAX];
      int checked = 0, missing = 0;
      for (int it = 0; it < 20000; ++it) {
        const int qq = 8 + static_cast<int>(gv() % 25);
        const std::vector<uint8_t> s = random_seq(gv, qq);
        std::vector<uint8_t> t = s;
        const int kind = static_cast<int>(gv() % 4), at = static_cast<int>(gv() % qq);
        if (kind == 1) t[at] = static_cast<uint8_t>((t[at] + 1 + gv() % 3) % 4);  // a substitution
        if (kind == 2) t.erase(t.begin() + at);                                    // a read base missing from the reference
        if (kind == 3) t.insert(t.begin() + at, rand_base(gv));                    // a reference base before read base `at`
        while (static_cast<int>(t.size()) < qq) t.push_back(rand_base(gv));       // the reference continues
        t.resize(qq);
        const int n = vparts_neighbours(s.data(), qq, keys);
        uint64_t key;
        kmer_key(t.data(), qq, &key);
        ++checked;
        missing += !std::binary_search(keys, keys + n, key);
      }
      CHECK(missing == 0, "Lemma N: %d of %d one-edit reference q-mers not among the neighbours", missing, checked);
      std::fprintf(stderr, "Lemma N: %d one-edit reference q-mers, all among the neighbours: %s\n", checked,
                   missing ? "no" : "yes");
    }
    {  // vparts_dp / vparts_pick against brute force: the most disjoint q-mers within the budget, least cost
      std::unique_ptr<Workspace> ws(new Workspace);
      int checked = 0;
      for (int it = 0; it < 600; ++it) {
        const int L = 20 + static_cast<int>(gv() % 17), qq = 6 + static_cast<int>(gv() % 5), n = L - qq + 1;
        uint64_t cost[LMAX];
        for (int a = 0; a < n; ++a) cost[a] = gv() % 7 == 0 ? kVInf : gv() % 12;
        const uint64_t budget = it % 10 == 0 ? kVInf - 1 : gv() % 40;
        const int m = vparts_dp(L, qq, cost, budget, *ws, 0);
        int bm = 0;
        uint64_t bc = 0;
        std::function<void(int, int, uint64_t)> rec = [&](int from, int k, uint64_t c) {
          if (k > bm || (k == bm && c < bc)) { bm = k; bc = c; }
          for (int a = from; a < n; ++a)
            if (cost[a] < kVInf && c + cost[a] <= budget) rec(a + qq, k + 1, c + cost[a]);
        };
        rec(0, 0, 0);
        ++checked;
        CHECK(m == bm, "vparts_dp: %d parts, brute force %d (L %d q %d budget %llu)", m, bm, L, qq,
              static_cast<unsigned long long>(budget));
        if (m != bm || m == 0) continue;
        vparts_pick(L, m, *ws, 0);
        uint64_t c = 0;
        bool ok = true;
        for (int x = 0; x < m; ++x) {
          const int a = ws->voff[0][x];
          ok &= a >= 0 && a + qq <= L && (x == 0 || a >= ws->voff[0][x - 1] + qq) && cost[a] < kVInf;
          if (ok) c += cost[a];
        }
        CHECK(ok && c == bc, "vparts_pick: parts %s, cost %llu, brute force %llu", ok ? "disjoint" : "NOT disjoint",
              static_cast<unsigned long long>(c), static_cast<unsigned long long>(bc));
      }
      std::fprintf(stderr, "pass V DP checked against brute force %d times\n", checked);
    }
    const int q = 14;
    Index ixv = Index::build(ref, q, 1, 4);  // pass V needs s = 1
    const IndexView viewv = ixv.view(ref);
    // Reads: every second read above, and reads of 60-150 bases with 0..13
    // edits from unique sequence, the diverged copies, the 50-copy element and
    // the tandem repeat, on both strands (a few with an N).
    std::vector<std::vector<uint8_t>> vreads;
    for (size_t i = 0; i < reads.size(); i += 2) vreads.push_back(reads[i].seq);
    const int64_t vanchor[] = {-1, -1, -1, 10000, 30000, 50000, 60250, 66000, 75000};
    for (int n = 0; n < 400; ++n) {
      const int L = 60 + 20 * (n % 4) + (n % 4 == 3 ? 30 : 0);  // 60, 80, 100, 150
      const int c = static_cast<int>(gv() % 2);
      const int64_t an = vanchor[gv() % 9];
      int64_t start = an >= 0 && c == 0 ? an + static_cast<int64_t>(gv() % 1500)
                                        : static_cast<int64_t>(gv() % (ref.lengths[c] - L - 40));
      start += static_cast<int64_t>(ref.offsets[c]);
      std::vector<uint8_t> s(R.begin() + start, R.begin() + start + L + 20);
      mutate(gv, s, static_cast<int>(gv() % 14));
      s.resize(L);
      if (n % 37 == 11) s[gv() % L] = 4;
      if (gv() % 2) {
        std::vector<uint8_t> rc(L);
        for (int i = 0; i < L; ++i) rc[i] = s[L - 1 - i] < 4 ? 3 - s[L - 1 - i] : 4;
        s.swap(rc);
      }
      vreads.push_back(s);
    }
    ReadBatch vbatch;
    std::vector<int> vmin(vreads.size(), 99);
    std::vector<std::vector<Hit>> vtruth(vreads.size());
    for (size_t i = 0; i < vreads.size(); ++i) {
      vbatch.offs.push_back(vbatch.codes.size());
      vbatch.codes.insert(vbatch.codes.end(), vreads[i].begin(), vreads[i].end());
      vbatch.lens.push_back(static_cast<uint16_t>(vreads[i].size()));
      vbatch.hashes.push_back(i * 0x9E3779B97F4A7C15ULL + 7);
      vtruth[i] = oracle(R, vreads[i].data(), static_cast<int>(vreads[i].size()), VMAX);
      for (auto& h : vtruth[i]) vmin[i] = std::min(vmin[i], h.dist);
    }
    std::vector<int> vopt(vreads.size(), INT32_MIN);
    auto vp = [](int vparts, int budget, int k) {
      Params p{k, budget};
      p.vparts = vparts;
      p.mapq_limit = 8;
      return p;
    };
    const Params vcfgs[] = {vp(1, 4096, VMAX), vp(2, 4096, VMAX), vp(2, 256, VMAX), vp(2, 64, VMAX), vp(2, 16, VMAX),
                            vp(2, 4096, 7)};
    int beyond_kmax = 0, bounds = 0, subs = 0;
    for (const Params& p : vcfgs) {
      std::vector<Result> res, res1, resrev;
      map_cpu(viewv, p, vbatch, res, 4);
      map_cpu(viewv, p, vbatch, res1, 1);
      Params prev = p;
      prev.reverse_order = 1;
      map_cpu(viewv, prev, vbatch, resrev, 4);
      int cert = 0, deep = 0, nf = 0;
      for (size_t i = 0; i < vreads.size(); ++i) {
        const Result& r = res[i];
        const int L = static_cast<int>(vreads[i].size());
        CHECK(std::memcmp(&r, &res1[i], sizeof r) == 0, "pass V read %zu differs between 1 and 4 threads", i);
        const Result& rv = resrev[i];
        CHECK(r.certified == rv.certified && r.d1 == rv.d1 && r.radius == rv.radius,
              "pass V vparts=%d budget=%d read %zu: order-dependent result", p.vparts, p.budget, i);
        if (r.certified == 1 && r.n_best == 1 && rv.n_best == 1)
          CHECK(r.d2 == rv.d2, "pass V read %zu: order-dependent d2 (%d vs %d)", i, r.d2, rv.d2);
        CHECK((r.n_best > 1) == (rv.n_best > 1), "pass V read %zu: order-dependent tie", i);
        CHECK(r.radius <= std::min(p.k, VMAX), "pass V read %zu: radius %d above the cap", i, r.radius);
        // The budget bounds the work (and ws.cand): at most `budget` hits per strand.
        CHECK(r.ncand <= 2u * static_cast<uint32_t>(p.budget), "pass V budget=%d read %zu: %u hits enumerated",
              p.budget, i, r.ncand);
        if (r.certified != 1) {
          // Lossless: an uncertified read has nothing within the radius.
          if (r.reason == kNotFound) {
            ++nf;
            CHECK(vmin[i] > r.radius, "pass V vparts=%d budget=%d read %zu: oracle %d within R %d, not found",
                  p.vparts, p.budget, i, vmin[i], r.radius);
          }
          continue;
        }
        ++cert;
        deep += r.d1 > KMAX;
        CHECK(r.tier == kTierS0 || r.tier == kTierS1, "pass V read %zu: tier %d", i, r.tier);
        CHECK(r.d1 <= r.radius && r.support == 0 && r.probes[0] == 0 && r.probes[1] == 0,
              "pass V read %zu: d1 %d R %d support %d", i, r.d1, r.radius, r.support);
        CHECK(rescore(viewv, r, vreads[i]) == r.nm, "pass V read %zu: CIGAR rescores to %d, NM %d", i,
              rescore(viewv, r, vreads[i]), r.nm);
        bool clipped = false;
        for (int c = 0; c < r.n_cigar; ++c) clipped |= (r.cigar[c] & 0xF) == kOpS;
        CHECK(clipped || r.nm >= r.d1, "pass V read %zu: unclipped NM %d below d1 %d", i, r.nm, r.d1);
        CHECK(r.d1 == vmin[i], "pass V vparts=%d budget=%d read %zu: d1 %d != oracle %d", p.vparts, p.budget, i,
              r.d1, vmin[i]);
        if (r.n_best == 1 && r.d2 < 0) {  // no second locus within R
          int64_t span = 0;
          for (int c = 0; c < r.n_cigar; ++c)
            if ((r.cigar[c] & 0xF) == kOpM || (r.cigar[c] & 0xF) == kOpD) span += r.cigar[c] >> 4;
          const int64_t end = r.ref_pos + span - 1;
          for (auto& h : vtruth[i]) {
            if (h.dist > r.radius) continue;
            const bool near = h.strand == r.strand && h.end - end <= 2 * BMAX && end - h.end <= 2 * BMAX;
            CHECK(near, "pass V read %zu: oracle locus (strand %d end %lld d %d) within R %d missed", i, h.strand,
                  static_cast<long long>(h.end), h.dist, r.radius);
          }
        }
        if (i % 4 == 0) {  // [XL, XU] and SUB_hi against the local oracles
          if (vopt[i] == INT32_MIN) vopt[i] = oracle_local(R, vreads[i].data(), L);
          int xl, xu, sh;
          certified_bounds(r, L, &xl, &xu, &sh);
          ++bounds;
          CHECK(xl <= vopt[i] && vopt[i] <= xu, "pass V read %zu: OPT %d outside [%d, %d]", i, vopt[i], xl, xu);
          if (i % 8 == 0 && sh < vopt[i]) {
            const int sub = oracle_sub(R, vreads[i], r.strand, r.ref_pos, ref_span_of(r));
            ++subs;
            CHECK(sub <= sh, "pass V read %zu: SUB %d above SUB_hi %d (d1 %d d2 %d R %d)", i, sub, sh, r.d1, r.d2,
                  r.radius);
          }
        }
      }
      beyond_kmax += deep;
      std::fprintf(stderr, "pass V vparts=%d budget=%-4d k=%-2d certified %3d/%zu (%d beyond %d edits), not found %d\n",
                   p.vparts, p.budget, p.k, cert, vreads.size(), deep, KMAX, nf);
    }
    CHECK(beyond_kmax > 0, "pass V certified no read beyond %d edits: the test does not exercise it", KMAX);
    std::fprintf(stderr, "pass V: [XL, XU] checked %d times, SUB bounds %d times\n", bounds, subs);
  }
  {
    // A2 (--mapq-local): the best local affine competitor score (BWA-MEM's XS,
    // counting clipped partial paralogs) changes only sub_score (MAPQ), never
    // the certificate, the alignment or d2x, and is thread-order independent.
    Params p{5, 256};
    p.mapq_limit = 8;
    Params pl = p;
    pl.mapq_local = 1;
    std::vector<Result> r0, r1, r1t1;
    map_cpu(view, p, batch, r0, 4);
    map_cpu(view, pl, batch, r1, 4);
    map_cpu(view, pl, batch, r1t1, 1);
    int raised = 0;
    for (size_t i = 0; i < reads.size(); ++i) {
      const Result& a = r0[i];
      const Result& b = r1[i];
      CHECK(std::memcmp(&b, &r1t1[i], sizeof b) == 0, "mapq-local read %zu differs between 1 and 4 threads", i);
      CHECK(a.certified == b.certified && a.tier == b.tier && a.d1 == b.d1 && a.d2 == b.d2 && a.d2x == b.d2x &&
            a.n_best == b.n_best && a.ref_pos == b.ref_pos && a.radius == b.radius && a.sub_hi == b.sub_hi &&
            a.score == b.score && a.nm == b.nm && a.n_cigar == b.n_cigar &&
            std::memcmp(a.cigar, b.cigar, sizeof a.cigar) == 0,
            "mapq-local read %zu changed the certificate or alignment", i);
      CHECK(b.sub_score >= a.sub_score, "mapq-local read %zu: sub %d below default %d", i, b.sub_score, a.sub_score);
      raised += b.sub_score > a.sub_score;
    }
    CHECK(raised > 0, "mapq-local raised no sub_score: no clipped competitor exercised");
    std::fprintf(stderr, "mapq-local: sub_score raised on %d/%zu reads, certificate unchanged\n", raised, reads.size());
  }
  {
    // A3 (--bio-phantom): the phantom-copy posterior weight and the mismatch
    // counts it uses. MAPQ only; the ML certificate is untouched by construction
    // (the term is added to the posterior denominator after the optimum is fixed).
    BioParams bp;
    bp.snv = 1e-3;
    CHECK(bio_detail::phantom_weight(bp, 4, 146, bp.phantom_pi) == 0.0, "phantom term is off by default");
    bp.phantom_delta = 1e-2;
    bp.phantom_pi = 1e-6;
    bp.phantom_err = 1e-3;
    const double w0 = bio_detail::phantom_weight(bp, 0, 150, bp.phantom_pi);
    const double w4 = bio_detail::phantom_weight(bp, 4, 146, bp.phantom_pi);
    const double w8 = bio_detail::phantom_weight(bp, 8, 142, bp.phantom_pi);
    CHECK(w0 > 0 && w4 > w0 && w8 > w4, "phantom weight grows with divergence (%g %g %g)", w0, w4, w8);
    CHECK(bio_detail::posterior_mapq(w0) >= 55, "a perfect read stays confident (MAPQ %d)", bio_detail::posterior_mapq(w0));
    CHECK(bio_detail::posterior_mapq(w8) < 30, "a divergent read abstains (MAPQ %d)", bio_detail::posterior_mapq(w8));
    // mismatch/match counts from a traced CIGAR: 100M(5 mm) 2I 48M 3D, nm=10
    Result r;
    r.cigar[0] = (100u << 4) | kOpM;
    r.cigar[1] = (2u << 4) | kOpI;
    r.cigar[2] = (48u << 4) | kOpM;
    r.cigar[3] = (3u << 4) | kOpD;
    r.n_cigar = 4;
    r.nm = 10;
    int k = -1, matches = -1;
    bio_mm_counts(r, k, matches);
    CHECK(k == 5 && matches == 143, "bio_mm_counts: k=%d matches=%d (want 5, 143)", k, matches);
    std::fprintf(stderr, "bio-phantom: weight %.3g (0 mm) -> %.3g (8 mm); MAPQ %d -> %d; mm counts ok\n",
                 w0, w8, bio_detail::posterior_mapq(w0), bio_detail::posterior_mapq(w8));
  }
  {
    // A4 (--bio-phantom-bed): RegionTrack interval lookup + the locus-specific
    // prior (copy-deficit regions abstain, unique loci stay confident).
    RegionTrack tr;
    tr.add(100, 200);
    tr.add(150, 300);  // overlaps -> merged [100, 300)
    tr.add(500, 600);
    tr.finalize();
    CHECK(tr.size() == 2, "RegionTrack merged overlaps (size %zu)", tr.size());
    CHECK(!tr.contains(99) && tr.contains(100) && tr.contains(299) && !tr.contains(300),
          "RegionTrack half-open boundaries");
    CHECK(!tr.contains(400) && tr.contains(550) && !tr.contains(600), "RegionTrack second interval");
    BioParams bp;
    bp.snv = 1e-3;
    bp.phantom_delta = 1e-2;
    bp.phantom_err = 1e-3;
    bp.phantom_pi = 1e-2;        // copy-deficit locus prior
    bp.phantom_pi_unique = 0.0;  // unique locus: no phantom
    const double pi_in = tr.contains(150) ? bp.phantom_pi : bp.phantom_pi_unique;
    const double pi_out = tr.contains(400) ? bp.phantom_pi : bp.phantom_pi_unique;
    const double win = bio_detail::phantom_weight(bp, 4, 146, pi_in);
    const double wout = bio_detail::phantom_weight(bp, 4, 146, pi_out);
    CHECK(win > 0 && wout == 0.0, "locus prior: inside demotes, outside does not (%g vs %g)", win, wout);
    CHECK(bio_detail::posterior_mapq(win) < 30, "a divergent read in a copy-deficit locus abstains");
    CHECK(bio_detail::posterior_mapq(wout) == 60, "the same read in a unique locus stays confident");
    std::fprintf(stderr, "bio-phantom-bed: RegionTrack ok; locus prior MAPQ %d (in) vs %d (out)\n",
                 bio_detail::posterior_mapq(win), bio_detail::posterior_mapq(wout));
  }
  {
    // Paired production: bio_pair adds each mate's phantom weight to that
    // mate's posterior, demoting only the divergent mate.
    BioParams bp;
    BioOut o1, o2;
    o1.ok = o2.ok = true;
    o1.p1 = o2.p1 = 0;
    o1.list_bound = o2.list_bound = 200;
    BioLocus l1; l1.pen = 0; l1.strand = 0; l1.end = 1000;
    BioLocus l2; l2.pen = 0; l2.strand = 1; l2.end = 1400;
    o1.loci.push_back(l1);
    o2.loci.push_back(l2);
    auto contig_of = [](int64_t) { return 0; };
    o1.phantom_w = 0.5;  // mate 1 looks like a missing copy
    o2.phantom_w = 0.0;
    const BioPair pr = bio_pair(bp, o1, 150, o2, 150, 850, contig_of, 0);
    CHECK(pr.ok, "bio_pair ok");
    CHECK(pr.mapq[0] < 30 && pr.mapq[1] >= 55, "paired phantom demotes mate 1 only (%d vs %d)", pr.mapq[0], pr.mapq[1]);
    o1.phantom_w = 0.0;
    const BioPair pr0 = bio_pair(bp, o1, 150, o2, 150, 850, contig_of, 0);
    CHECK(pr0.mapq[0] >= 55 && pr0.mapq[1] >= 55, "no phantom: both mates confident (%d, %d)", pr0.mapq[0], pr0.mapq[1]);
    std::fprintf(stderr, "bio-pair phantom: MAPQ %d/%d (mate1 divergent) vs %d/%d (none)\n",
                 pr.mapq[0], pr.mapq[1], pr0.mapq[0], pr0.mapq[1]);
  }
  if (failures) {
    std::fprintf(stderr, "%d check(s) FAILED\n", failures);
    return 1;
  }
  std::fprintf(stderr, "all certificate checks passed\n");
  return 0;
}
