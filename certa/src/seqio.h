// Buffered line reading for plain or gzip-compressed FASTA/FASTQ.
#pragma once
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace certa {

class LineReader {
 public:
  explicit LineReader(const std::string& path);
  ~LineReader();
  LineReader(const LineReader&) = delete;
  LineReader& operator=(const LineReader&) = delete;
  // Reads one line without the trailing newline; false at end of file.
  bool getline(std::string& line);
  // Appends one line plus '\n' to `out`; returns the line length, or -1 at
  // end of file.
  long append_line(std::string& out);

 private:
  bool fill();
  void* gz_ = nullptr;     // gzFile when built with zlib
  std::FILE* fp_ = nullptr;
  std::vector<char> buf_;
  size_t beg_ = 0, end_ = 0;
  bool eof_ = false;
};

struct FastqRecord {
  std::string name, seq, qual;  // name without '@' and without comment
};

// Old FASTQ names end in /1 and /2 for the two mates, and both records of a
// pair need one QNAME: removes the suffixes when that makes the names equal
// (as BWA-MEM does), and leaves any other names as they are.
inline void strip_mate_suffix(std::string& a, std::string& b) {
  const size_t n = a.size();
  if (n > 2 && b.size() == n && a.compare(n - 2, 2, "/1") == 0 && b.compare(n - 2, 2, "/2") == 0 &&
      a.compare(0, n - 2, b, 0, n - 2) == 0) {
    a.resize(n - 2);
    b.resize(n - 2);
  }
}

// The records of one batch as text: record i is base[starts[i], starts[i + 1]).
struct FastqSpans {
  const char* base = nullptr;
  std::vector<size_t> starts;
  std::string block;  // the records' text, when read from a stream
  size_t size() const { return starts.empty() ? 0 : starts.size() - 1; }
};

// Builds the records of `sp` into out[0], out[stride], out[2 * stride], ...
// on several threads. Each record's strings are assigned, so storage left by
// an earlier batch is reused.
void parse_spans(const FastqSpans& sp, FastqRecord* out, size_t stride, int threads);

// Splits up to `max_records` records off a stream (serial); returns how many.
size_t read_fastq_spans(LineReader& in, FastqSpans& sp, size_t max_records);

// Reads up to `max_records` records into `out` (resized to that many); returns
// the number read. Line splitting is serial; building the records is spread
// over `threads` threads.
size_t read_fastq_batch(LineReader& in, std::vector<FastqRecord>& out,
                        size_t max_records, int threads = 1);

// Uncompressed FASTQ read in place from a memory mapping. Record boundaries
// are found on several threads where that is exact (see next_spans), and
// records are built on several threads. The spans of one next_spans call are
// to be parsed before the next call, which drops the pages before them from
// memory (so memory does not grow with the input).
class MappedFastq {
 public:
  explicit MappedFastq(const std::string& path);
  ~MappedFastq();
  MappedFastq(const MappedFastq&) = delete;
  MappedFastq& operator=(const MappedFastq&) = delete;
  // True for a regular file that is not gzip-named (pipes and .gz use LineReader).
  static bool usable(const std::string& path);
  size_t next_spans(FastqSpans& sp, size_t max_records, int threads);
  size_t next_batch(std::vector<FastqRecord>& out, size_t max_records, int threads);

 private:
  const char* base_ = nullptr;
  size_t size_ = 0, pos_ = 0;
  size_t released_ = 0;          // the pages before this offset were dropped
  double bytes_per_record_ = 0;  // in the previous batch
  FastqSpans spans_;             // next_batch's (buffers reused)
};

// A FASTQ input: memory-mapped when it is an uncompressed regular file,
// streamed otherwise (gzip, pipes).
class FastqInput {
 public:
  explicit FastqInput(const std::string& path) {
    if (MappedFastq::usable(path)) mapped_.reset(new MappedFastq(path));
    else stream_.reset(new LineReader(path));
  }
  // Up to n records into `out`; they are built on `threads` threads.
  size_t next_batch(std::vector<FastqRecord>& out, size_t n, int threads) {
    return mapped_ ? mapped_->next_batch(out, n, threads) : read_fastq_batch(*stream_, out, n, threads);
  }
  // Up to n records as text, for parse_spans (a stream is split on one thread).
  size_t next_spans(FastqSpans& sp, size_t n, int threads) {
    return mapped_ ? mapped_->next_spans(sp, n, threads) : read_fastq_spans(*stream_, sp, n);
  }

 private:
  std::unique_ptr<MappedFastq> mapped_;
  std::unique_ptr<LineReader> stream_;
};

}  // namespace certa
