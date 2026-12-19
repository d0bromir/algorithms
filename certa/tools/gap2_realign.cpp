// gap2_realign: the two-piece affine realignment of include/certa/gap2.h
// applied to the records of a SAM stream, to measure what it does to variant
// calls before it goes into the mapper (bench/vc/gap2_emulate.sh).
//
//   gap2_realign find REF.fa [-c CLIP] [-g GAP] [-k K] [-B 1] < in.sam > changes.tsv
//   gap2_realign apply changes.tsv < in.sam > out.sam
//
// find: every primary mapped record with a soft clip of at least CLIP bases
// (default 10) is aligned again under gap2.h's scores against the reference
// from GAP bases (default 100) before its first base, clips included, to GAP
// bases after its last; with -k, only one whose clipped part has a K-mer in
// that window on a diagonal 12 or more away from the alignment's
// (gap2_anchor); with -B 1, only alignments on the diagonals within GAP of
// the record's are considered, and a score-only pass decides whether the
// traceback runs. The new alignment replaces the record's only if it scores
// more under the same scores. One line per replaced record: read name, mate
// (1 or 2, 0 unpaired), old and new 1-based position, old and new CIGAR, new
// NM, old and new score, old and new reference end (1-based, inclusive).
//
// apply: the records of changes.tsv get the new position, CIGAR and NM (MD is
// dropped; OP and OC keep the old position and CIGAR); their mates get the
// new position as PNEXT; both get the template length CERTA writes (from the
// pair's leftmost start to its rightmost end, positive on the leftmost mate,
// mate 1 on a tie), the mate's end taken from the old template length when
// it is the pair's rightmost, else estimated as its start plus the record's
// length. Everything else passes through unchanged.
#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "certa/gap2.h"

namespace {

std::vector<std::string> split(const std::string& s, char d, int max_fields = -1) {
  std::vector<std::string> out;
  size_t p = 0;
  while (true) {
    if (max_fields > 0 && (int)out.size() == max_fields - 1) {
      out.push_back(s.substr(p));
      break;
    }
    size_t q = s.find(d, p);
    if (q == std::string::npos) { out.push_back(s.substr(p)); break; }
    out.push_back(s.substr(p, q - p));
    p = q + 1;
  }
  return out;
}

uint8_t code(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
  }
}

bool parse_cigar(const std::string& s, std::vector<uint32_t>& out) {
  out.clear();
  uint32_t n = 0;
  bool digits = false;
  for (char c : s) {
    if (c >= '0' && c <= '9') { n = n * 10 + (uint32_t)(c - '0'); digits = true; continue; }
    if (!digits) return false;
    uint32_t op;
    switch (c) {
      case 'M': case '=': case 'X': op = 0; break;
      case 'I': op = 1; break;
      case 'D': op = 2; break;
      case 'S': op = 4; break;
      default: return false;  // N, H, P: left alone
    }
    out.push_back((n << 4) | op);
    n = 0;
    digits = false;
  }
  return !digits && !out.empty();
}

std::string cigar_str(const std::vector<uint32_t>& c) {
  std::string s;
  for (uint32_t x : c) s += std::to_string(x >> 4) + "MIDNS"[x & 0xF];
  return s;
}

int ref_span(const std::vector<uint32_t>& c) {
  int n = 0;
  for (uint32_t x : c)
    if ((x & 0xF) == 0 || (x & 0xF) == 2) n += (int)(x >> 4);
  return n;
}

int lead_clip(const std::vector<uint32_t>& c) { return (c.front() & 0xF) == 4 ? (int)(c.front() >> 4) : 0; }
int trail_clip(const std::vector<uint32_t>& c) { return (c.back() & 0xF) == 4 ? (int)(c.back() >> 4) : 0; }

std::string key_of(const std::string& name, int mate) { return name + '\t' + std::to_string(mate); }
int mate_of(int flag) { return (flag >> 6) & 3; }

int find(int argc, char** argv) {
  if (argc < 3) return 2;
  int clip_min = 10, gap = 100, anchor_k = 0, banded = 0;
  for (int i = 3; i + 1 < argc; i += 2) {
    if (!strcmp(argv[i], "-c")) clip_min = atoi(argv[i + 1]);
    else if (!strcmp(argv[i], "-g")) gap = atoi(argv[i + 1]);
    else if (!strcmp(argv[i], "-k")) anchor_k = atoi(argv[i + 1]);
    else if (!strcmp(argv[i], "-B")) banded = atoi(argv[i + 1]);
    else return 2;
  }
  std::unordered_map<std::string, std::vector<uint8_t>> ref;
  {
    std::ifstream fa(argv[2]);
    if (!fa) { std::cerr << "cannot read " << argv[2] << "\n"; return 1; }
    std::string line, name;
    std::vector<uint8_t>* cur = nullptr;
    while (std::getline(fa, line)) {
      if (!line.empty() && line[0] == '>') {
        name = line.substr(1, line.find_first_of(" \t") - 1);
        cur = &ref[name];
      } else if (cur) {
        for (char c : line) cur->push_back(code(c));
      }
    }
  }
  certa::Gap2 s;
  certa::Gap2Work w;
  certa::Gap2Aln aln;
  std::string line;
  std::vector<uint32_t> cig;
  std::vector<uint8_t> rd;
  long n_rec = 0, n_tried = 0, n_changed = 0, n_skipped = 0;
  while (std::getline(std::cin, line)) {
    if (line.empty() || line[0] == '@') continue;
    ++n_rec;
    auto f = split(line, '\t', 12);
    if (f.size() < 11) continue;
    const int flag = atoi(f[1].c_str());
    if (flag & 0x904) continue;
    if (!parse_cigar(f[5], cig)) continue;
    const int lc = lead_clip(cig), tc = trail_clip(cig);
    if (lc < clip_min && tc < clip_min) continue;
    auto it = ref.find(f[2]);
    if (it == ref.end()) continue;
    const std::vector<uint8_t>& chr = it->second;
    const int64_t pos0 = atoll(f[3].c_str()) - 1;  // first aligned base, 0-based
    const int L = (int)f[9].size();
    rd.resize(L);
    for (int i = 0; i < L; ++i) rd[i] = code(f[9][i]);
    const int64_t span = ref_span(cig);
    int64_t w0 = pos0 - lc - gap, w1 = pos0 + span + tc + gap;
    if (w0 < 0) w0 = 0;
    if (w1 > (int64_t)chr.size()) w1 = (int64_t)chr.size();
    if (pos0 < w0 || pos0 + span > w1) continue;
    if (anchor_k > 0 && !certa::gap2_anchor(rd.data(), L, lc, tc, chr.data() + w0, (int)(w1 - w0), pos0 - w0 - lc,
                                            anchor_k, 12)) {
      ++n_skipped;
      continue;
    }
    ++n_tried;
    const int old_score = certa::gap2_score(rd.data(), L, chr.data() + pos0, cig.data(), (int)cig.size(), s);
    int dlo = INT_MIN / 2, dhi = INT_MAX / 2;
    if (banded) {  // diagonals: window offset minus read offset, at the alignment's first and last base
      const int ds = (int)(pos0 - w0 - lc), de = (int)(pos0 + span - w0 - (L - tc));
      dlo = std::min(ds, de) - gap;
      dhi = std::max(ds, de) + gap;
      if (certa::gap2_best(rd.data(), L, chr.data() + w0, (int)(w1 - w0), s, w, dlo, dhi) <= old_score) continue;
    }
    if (!certa::gap2_align(rd.data(), L, chr.data() + w0, (int)(w1 - w0), s, w, aln, dlo, dhi)) continue;
    if (aln.score <= old_score) continue;
    ++n_changed;
    const int64_t new_pos0 = w0 + aln.tstart;
    std::cout << f[0] << '\t' << mate_of(flag) << '\t' << pos0 + 1 << '\t' << new_pos0 + 1 << '\t' << f[5] << '\t'
              << cigar_str(aln.cigar) << '\t' << aln.nm << '\t' << old_score << '\t' << aln.score << '\t'
              << pos0 + span << '\t' << new_pos0 + ref_span(aln.cigar) << '\n';
  }
  std::cerr << "[gap2_realign] records " << n_rec << ", aligned again " << n_tried << ", replaced " << n_changed;
  if (anchor_k > 0) std::cerr << ", skipped for want of a " << anchor_k << "-mer anchor " << n_skipped;
  std::cerr << "\n";
  return 0;
}

struct Change {
  int64_t old_pos, new_pos, old_end, new_end;  // 1-based
  std::string old_cigar, new_cigar;
  int nm;
};

// The template length of a record (start ps, end es exclusive, mate 1 or 2,
// SEQ length len; mate start pm; old TLEN t != 0) when its own alignment
// changes (x) and/or its mate's (y), as CERTA's tlen() computes it.
int64_t new_tlen(int64_t ps, int64_t es, int mate, int64_t len, int64_t pm, int64_t t, const Change* x,
                 const Change* y) {
  const int64_t lo = std::min(ps, pm), hi = lo + (t < 0 ? -t : t);
  int64_t em = y ? y->old_end + 1 : (es < hi ? hi : std::min(hi, pm + len));
  if (x) { ps = x->new_pos; es = x->new_end + 1; }
  if (y) { pm = y->new_pos; em = y->new_end + 1; }
  const int64_t span = std::max(es, em) - std::min(ps, pm);
  return ps < pm || (ps == pm && mate == 1) ? span : -span;
}

int apply(int argc, char** argv) {
  if (argc < 3) return 2;
  std::unordered_map<std::string, Change> ch;
  {
    std::ifstream in(argv[2]);
    std::string line;
    while (std::getline(in, line)) {
      auto f = split(line, '\t');
      if (f.size() < 11) continue;
      Change c;
      c.old_pos = atoll(f[2].c_str());
      c.new_pos = atoll(f[3].c_str());
      c.old_cigar = f[4];
      c.new_cigar = f[5];
      c.nm = atoi(f[6].c_str());
      c.old_end = atoll(f[9].c_str());
      c.new_end = atoll(f[10].c_str());
      ch[key_of(f[0], atoi(f[1].c_str()))] = c;
    }
  }
  std::string line;
  long n_rec = 0, n_own = 0, n_mate = 0;
  while (std::getline(std::cin, line)) {
    if (line.empty() || line[0] == '@') { std::cout << line << '\n'; continue; }
    ++n_rec;
    auto f = split(line, '\t');
    if (f.size() < 11) { std::cout << line << '\n'; continue; }
    const int flag = atoi(f[1].c_str());
    const int mate = mate_of(flag);
    const bool primary = !(flag & 0x900);
    const Change* x = nullptr;
    const Change* y = nullptr;
    if (primary) {
      auto it = ch.find(key_of(f[0], mate));
      if (it != ch.end() && it->second.old_pos == atoll(f[3].c_str()) && it->second.old_cigar == f[5]) x = &it->second;
      if (mate == 1 || mate == 2) {
        auto jt = ch.find(key_of(f[0], 3 - mate));
        if (jt != ch.end() && (flag & 1) && !(flag & 8) && jt->second.old_pos == atoll(f[7].c_str())) y = &jt->second;
      }
    }
    if (!x && !y) { std::cout << line << '\n'; continue; }
    const int64_t t = atoll(f[8].c_str());
    const bool same_contig = (f[6] == "=" || f[6] == f[2]) && !(flag & 8) && t != 0;
    if (same_contig) {
      std::vector<uint32_t> c;
      const int64_t ps = atoll(f[3].c_str());
      const int64_t es = ps + (parse_cigar(f[5], c) ? ref_span(c) : 0);
      f[8] = std::to_string(new_tlen(ps, es, mate, (int64_t)f[9].size(), atoll(f[7].c_str()), t, x, y));
    }
    if (x) {
      ++n_own;
      f[3] = std::to_string(x->new_pos);
      f[5] = x->new_cigar;
    }
    if (y) {
      ++n_mate;
      f[7] = std::to_string(y->new_pos);
    }
    std::string out;
    for (size_t k = 0; k < 11; ++k) out += (k ? "\t" : "") + f[k];
    for (size_t k = 11; k < f.size(); ++k) {
      if (x && (f[k].rfind("MD:Z:", 0) == 0)) continue;
      if (x && f[k].rfind("NM:i:", 0) == 0) { out += "\tNM:i:" + std::to_string(x->nm); continue; }
      out += "\t" + f[k];
    }
    if (x) out += "\tOP:i:" + std::to_string(x->old_pos) + "\tOC:Z:" + x->old_cigar;
    std::cout << out << '\n';
  }
  std::cerr << "[gap2_realign] records " << n_rec << ", replaced " << n_own << ", mates updated " << n_mate << "\n";
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  std::ios::sync_with_stdio(false);
  if (argc >= 2 && !strcmp(argv[1], "find")) return find(argc, argv);
  if (argc >= 2 && !strcmp(argv[1], "apply")) return apply(argc, argv);
  std::cerr << "usage: gap2_realign find REF.fa [-c CLIP] [-g GAP] < in.sam > changes.tsv\n"
               "       gap2_realign apply changes.tsv < in.sam > out.sam\n";
  return 2;
}
