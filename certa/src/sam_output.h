// SAM records and fallback FASTQ records of certa map.
#pragma once
#include <string>

#include "certa/bio.h"
#include "certa/interval.h"
#include "certa/pair_model.h"
#include "chain.h"
#include "index.h"
#include "seqio.h"

namespace certa {

// The certa map options that change what a record says.
struct OutputOptions {
  int s2_limit = 0;           // --s2: tier S2's edit limit (its second best lies beyond it)
  int max_dist = 850;         // --max-dist: proper pairs start 0..max_dist apart
  bool unc_tags = false;      // --unc-tags: uncertified reads carry parts, used and reason in a FASTQ comment
  bool single_mates = false;  // --fallback-mates single: a lone uncertified mate goes to the fallback alone
  bool witness = false;       // --witness: interval records carry what certa check needs (Theorem V)
  IvMapq iv_mapq = IvMapq::kPoint;  // --iv-mapq: what interval mode writes as MAPQ
  bool iv_pair_all = false;   // --iv-pair all: an improper certified pair also gets the pair window
  bool iv_rescue_local = false;  // --iv-rescue local: a mate the window search misses is aligned locally there
  bool mapq_cal = false;      // --mapq cal: paired interval records get the fitted MAPQ (cal_mapq)
  bool mapq_pair = false;     // --mapq pair: paired interval records get the pair model's MAPQ (pair_model.h)
  // PR mates' point MAPQ from S2, the certified bound on every other pair
  // (the default; what --mapq cal and --mapq pair, and the T2T placements
  // they read, were fitted on), instead of the best other pair found
  // (--pr-mapq found).
  bool pr_mapq_bound = true;
  bool feature_tags = false;  // --feature-tags: interval records carry XO, XN and XM (and XC with --t2t)
  // --mapq-scale bwa (the default with --mapq pair): the pair model's MAPQ is
  // written on BWA-MEM's scale (pair_model.h kBwaScale), and the model's own
  // value, a Phred, in XP.
  bool mapq_bwa = false;
  // --t2t-commit (B1): a confident T2T lift that lands elsewhere is re-aligned
  // on the reference and committed when it scores better (selective
  // lift-and-commit); the mate becomes kTierMR. Needs --t2t.
  bool t2t_commit = false;
  int t2t_commit_mapq = 40;  // --t2t-commit-mapq: the lift's minimum MAPQ to commit
  PairVoteParams pair_votes;  // --iv-pair-votes: joint seeds of both mates in place_pair (occ 0: off)
  // --long-gaps 1 (the default; 0: off): a record with a long soft clip shows
  // its realignment under a two-piece gap cost when that has a gap of 12+
  // bases (certa/long_gaps.h); OP and OC keep the certified alignment.
  bool long_gaps = true;
  // --near-copies cap (paired interval mode): a record's MAPQ is at most
  // BWA-MEM's with the best alignment of its read near it on other diagonals
  // as the second best (certa/interval.h, near_copy; XK).
  bool near_copies = false;
  // --far-copies cap (paired interval mode): a mate of a proper pair has
  // MAPQ at most BWA-MEM's with the best other pair found in which it lies
  // elsewhere as the second best (Placement::far; XJ).
  bool far_copies = false;
};

// The records of some reads, one string per output.
struct Records {
  std::string sam;
  std::string fq, fq2;  // for the fallback: reads (mate 1) and their mates
  std::string single;   // --fallback-mates single: lone mates
};

// Host-side check: a certified alignment must lie within one contig; one that
// does not becomes uncertified (kCrossContig).
void check_contig(Result& r, const Reference& ref);

// Appends the records of reads in the order they are written. Each call
// returns how the read (or pair) ended up: its final reason (kOk:
// certified, or placed by tier S2), after the contig check.
class RecordWriter {
 public:
  RecordWriter(const Reference& ref, const IndexView& view, const OutputOptions& opt)
      : ref_(ref), view_(view), opt_(opt) {}

  // Single-end: a SAM line if certified, else the FASTQ record for the
  // fallback. Returns the final reason.
  int single(const Result& r, const FastqRecord& rec, Records& out) const;

  // A pair (r, se and rec point at both mates; se: the single-end results,
  // for MAPQ): both mates as SAM lines if both are certified, else to the
  // fallback. Writes each mate's final reason to reason[0..1] and returns
  // whether both are certified as a proper pair.
  bool pair(const Result* r, const Result* se, const FastqRecord* rec, Records& out, int* reason) const;

  // Interval mode, single-end: every read gets a SAM record; its placement
  // goes to *placed. Returns the final reason (kNotFound for tier S2).
  int single_interval(const Result& r, const RepeatOut* iv, const FastqRecord& rec, Records& out,
                      Placement* placed) const;

  // Interval mode, a pair: both records (mates without a certificate placed
  // by tier R and the pair window, certa/interval.h), their placements to
  // placed[0..1] and final reasons to reason[0..1]. t2t: both mates' T2T
  // placements (--t2t), or null. Returns whether the pair is proper.
  bool pair_interval(const Result* r, const Result* se, const RepeatOut* const* iv, const uint8_t* const* codes,
                     const FastqRecord* rec, PairScratch& sc, Records& out, int* reason, Placement* placed,
                     const T2tLift* t2t = nullptr) const;

  // --bio, single-end: a SAM line for a certified maximum-likelihood
  // placement (tier BM, with the Y tags) or a proven repeat (SR), else the
  // FASTQ record for the fallback. Returns the final reason.
  int bio_single(const Result& r, const BioOut& o, const FastqRecord& rec, Records& out) const;

  // --bio, a pair (r, o and rec point at both mates): both mates as SAM
  // lines if both are reportable (BM or SR), placed jointly when o[x].pair_ok;
  // one reportable mate as in pair(). Returns whether the pair is proper.
  bool bio_pair(const Result* r, const BioOut* o, const FastqRecord* rec, Records& out, int* reason) const;

 private:
  bool certified_pair(const Result* r, const Result* se, const FastqRecord* rec, Records& out, Placement* placed,
                      const T2tLift* t2t = nullptr, const uint8_t* const* codes = nullptr,
                      PairScratch* sc = nullptr) const;
  // --near-copies cap on a pair's placements, their MAPQ final (codes: both
  // mates' reads, forward; L: their lengths).
  void near_copies(Placement* pl, const uint8_t* const* codes, const int* L, bool proper, PairScratch& sc) const;
  // --far-copies cap on a pair's placements, their MAPQ final.
  void far_copies(Placement* pl, bool proper) const;
  // The alignment a mapped record shows (--long-gaps): r, or its realignment
  // at the locus (certa/long_gaps.h), in which case *tags gets OP and OC.
  // Everything else about the record (MAPQ, flags, interval tags) is
  // computed from r.
  Result shown(const Result& r, const FastqRecord& rec, std::string* tags) const;

  const Reference& ref_;
  const IndexView& view_;
  OutputOptions opt_;
};

}  // namespace certa
