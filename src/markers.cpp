// Competitive whole-sequence lookup and fragment counting for FASTQ.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <zlib.h>

using namespace std;
constexpr int SEED = 25;  // Variable-length probes in the optional fourth-field scan.
constexpr uint64_t MASK = (1ULL << (2 * SEED)) - 1;
const vector<string> panel = {"A",    "B",    "C",    "DPA1", "DPB1", "DQA1",
                              "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"};
class Fastq {
  gzFile file;

public:
  explicit Fastq(const char *path) : file(gzopen(path, "rb")) {
    if (!file)
      throw runtime_error(string("cannot open ") + path);
    gzbuffer(file, 1 << 19);
  }
  ~Fastq() { gzclose(file); }
  bool line(string &s) {
    char buf[4096];
    s.clear();
    while (gzgets(file, buf, sizeof(buf))) {
      s += buf;
      if (s.back() == '\n') {
        s.pop_back();
        if (!s.empty() && s.back() == '\r')
          s.pop_back();
        return true;
      }
    }
    int status = Z_OK;
    gzerror(file, &status);
    if (status != Z_OK && status != Z_STREAM_END)
      throw runtime_error("FASTQ decompression failed");
    return !s.empty();
  }
  bool read(string &name, string &seq, string &qual) {
    if (!line(name))
      return false;
    string plus;
    if (name.empty() || name[0] != '@' || !line(seq) || !line(plus) ||
        plus.empty() || plus[0] != '+' || !line(qual) ||
        seq.size() != qual.size() || seq.empty())
      throw runtime_error("malformed FASTQ");
    auto stop = name.find_first_of(" \t");
    if (stop != string::npos)
      name.resize(stop);
    if (name.size() >= 2 && name[name.size() - 2] == '/' &&
        (name.back() == '1' || name.back() == '2'))
      name.resize(name.size() - 2);
    return true;
  }
};
#include "genomic.hpp"
#include "dense.hpp"

// Exact fragment assignment uses both mates and the full 102-bit key.
void type_fragments(const char *probes, const char *masks, const char *left,
                    const char *right, const char *dest, const char *mapping,
                    unsigned requested) {
  dense::Lookup index(probes);
  vector<uint64_t> membership;
  ifstream input(masks);
  uint64_t mask;
  while (input >> mask) membership.push_back(mask);
  if (!input.eof() || membership.size() != index.size)
    throw runtime_error("invalid marker membership");
  Fastq a(left);
  unique_ptr<Fastq> b;
  if (string(right) != "-") b = make_unique<Fastq>(right);
  ofstream out(dest);
  FILE *rows = nullptr;
  if (string(mapping) != "-") {
    rows = fopen(mapping, "wb");
    if (!rows) throw runtime_error("cannot open alignment TSV");
    fputs("read_id\tlocus\tstatus\tscore\tmargin\n", rows);
  }
  string x,y,s,t,q,r;
  vector<unsigned> ids;
  array<uint64_t,11> assigned{};
  uint64_t total = 0;
  map<vector<unsigned>, uint64_t> counts;
  auto flush = [&] {
    for (auto &[sig,n] : counts) {
      out << n;
      for (auto id : sig) out << '\t' << id;
      out << '\n';
    }
    counts.clear();
  };
  vector<uint64_t> seen(index.size);
  while (true) {
    bool first = a.read(x,s,q);
    if (b && (b->read(y,t,r) != first || (first && x != y)))
      throw runtime_error("FASTQ mate mismatch");
    if (!first) break;
    ++total;
    ids.clear();
    array<double,12> scores{};
    uint64_t common = (1ULL << scores.size()) - 1;
    auto add = [&](unsigned id) {
      if (seen[id] == total) return;
      seen[id] = total;
      uint64_t m = membership[id];
      if (!m) return;
      common &= m;
      double weight = 1.0 / __builtin_popcountll(m);
      for (;m;m &= m-1) scores[__builtin_ctzll(m)] += weight;
      ids.push_back(id);
    };
    index.scan(s,&q,add);
    if (b) index.scan(t,&r,add);
    auto best = max_element(scores.begin(),scores.end());
    unsigned g = best - scores.begin();
    double score = *best;
    *best = 0;
    double margin = score - *max_element(scores.begin(),scores.end());
    const char *gene = ".", *status = "NO_MARKER";
    if (!ids.empty()) {
      if (!common || (common & (common-1))) status = "AMBIGUOUS";
      else if (g >= panel.size()) status = "DECOY";
      else {
        status = requested & (1U << g) ? "ASSIGNED" : "OTHER_LOCUS";
        gene = panel[g].c_str();
        ++assigned[g];
        sort(ids.begin(),ids.end());
        ids.insert(ids.begin(), g);
        ++counts[ids];
        if (counts.size() >= 262144) flush();
      }
    }
    if (rows && fprintf(rows, "%s\t%s\t%s\t%.3f\t%.3f\n",x.c_str()+1,gene,status,score,margin)<0)
      throw runtime_error("cannot write alignment TSV");
  }
  if (rows && fclose(rows)) throw runtime_error("cannot close alignment TSV");
  flush();
  out << "#pairs\t" << total << '\n';
  for (unsigned g=0;g<panel.size();++g)
    out << "#assigned." << panel[g] << '\t' << assigned[g] << '\n';
  if (!out.flush()) throw runtime_error("cannot write fragment counts");
}

int main(int argc, char **argv) {
  try {
    if (argc == 7 && string(argv[1])=="dense")
      dense::build(argv[2],argv[3],argv[4],argv[5],argv[6]);
    else if (argc == 9 && string(argv[1]) == "type")
      type_fragments(argv[2],argv[3],argv[4],argv[5],argv[6],argv[7],stoul(argv[8]));
    else if (argc == 5 && string(argv[1]) == "genomic-screen")
      genomic::screen(argv[2],argv[3],argv[4]);
    else if (argc == 7 && string(argv[1]) == "genomic-scan")
      genomic::scan(argv[2],argv[3],argv[4],argv[5],stoul(argv[6]));
    else
      throw runtime_error("expected dense, type, genomic-screen or genomic-scan");
  } catch (const exception &e) {
    cerr << e.what() << '\n';
    return 1;
  }
}
