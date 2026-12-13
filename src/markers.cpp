// Competitive exon-window lookup and fragment-level counting for paired FASTQ.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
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
constexpr int K = 25;
constexpr uint64_t MASK = (1ULL << (2 * K)) - 1;
const vector<string> panel = {"A",    "B",    "C",    "DPA1", "DPB1", "DQA1",
                              "DQB1", "DRB1", "DRB3", "DRB4", "DRB5"};
struct Marker {
  vector<pair<unsigned, unsigned>> labels;
  uint64_t membership = 0;
  double weight = 0;
};
using Index = unordered_map<uint64_t, Marker>;

template <class Consumer>
void words(const string &s, const string *quality, Consumer consume, int min_quality = 15) {
  uint64_t f = 0, r = 0;
  int valid = 0;
  for (size_t i = 0; i < s.size(); ++i) {
    unsigned b;
    switch (s[i]) {
    case 'A':
    case 'a':
      b = 0;
      break;
    case 'C':
    case 'c':
      b = 1;
      break;
    case 'G':
    case 'g':
      b = 2;
      break;
    case 'T':
    case 't':
      b = 3;
      break;
    default:
      valid = 0;
      f = r = 0;
      continue;
    }
    if (quality && (*quality)[i] < 33 + min_quality) {
      valid = 0;
      f = r = 0;
      continue;
    }
    f = ((f << 2) | b) & MASK;
    r = (r >> 2) | (uint64_t(3 - b) << (2 * (K - 1)));
    if (++valid >= K)
      consume(min(f, r));
  }
}

Index load(const char *path, unsigned &maxid) {
  ifstream in(path);
  if (!in)
    throw runtime_error("cannot open marker index");
  Index index;
  string word, gene;
  unsigned id;
  string line;
  while (getline(in, line)) {
    istringstream row(line);
    if (!(row >> word >> gene >> id) || word.size() != K || !id)
      throw runtime_error("invalid marker");
    auto owner = find(panel.begin(), panel.end(), gene);
    if (owner == panel.end())
      throw runtime_error("unknown marker locus");
    unsigned g = owner - panel.begin();
    uint64_t mask = 0;
    row >> mask;
    words(word, nullptr, [&](uint64_t key) {
      Marker &marker = index[key];
      marker.labels.emplace_back(g, id);
      marker.membership |= mask | (1ULL << g);
    });
    maxid = max(maxid, id);
  }
  if (!in.eof() || index.empty())
    throw runtime_error("invalid or empty marker index");
  return index;
}
void screen(const char *path, const char *bg, const char *dest) {
  unsigned maxid = 0;
  auto index = load(path, maxid);
  ifstream in(bg);
  if (!in)
    throw runtime_error("cannot open background");
  string line, gene;
  map<string, unsigned> genes;
  for (unsigned i = 0; i < panel.size(); ++i)
    genes[panel[i]] = i;
  uint64_t bit = 0;
  while (getline(in, line)) {
    if (line.empty())
      continue;
    if (line[0] == '>') {
      gene = line.substr(1);
      auto it = genes.emplace(gene, genes.size()).first;
      if (it->second >= 64)
        throw runtime_error("reference exceeds 64 competing loci");
      bit = 1ULL << it->second;
    } else
      words(line, nullptr, [&](uint64_t key) {
        auto it = index.find(key);
        if (it != index.end())
          it->second.membership |= bit;
      });
  }
  ifstream markers(path);
  ofstream out(dest);
  string word;
  unsigned id;
  while (markers >> word >> gene >> id)
    words(word, nullptr, [&](uint64_t key) {
      out << word << '\t' << gene << '\t' << id << '\t'
          << index.at(key).membership << '\n';
    });
  if (!out.flush())
    throw runtime_error("cannot write screened index");
}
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
// Keep a deterministic subset of genomic 25-mers, independent of sequence
// offsets and strand. They only establish origin for ambiguous exon variants.
void build_flanks(const char *markers, const char *sequences, const char *dest) {
  unsigned next = 0;
  auto coding = load(markers, next);
  ifstream input(sequences);
  ofstream keys(dest);
  if (!input || !keys)
    throw runtime_error("cannot open genomic flank files");
  unordered_map<uint64_t, unsigned> ids;
  string allele, seq;
  while (input >> allele >> seq) {
    vector<unsigned> found;
    words(seq, nullptr, [&](uint64_t key) {
      if (key % 7 || coding.count(key))
        return;
      auto entry = ids.emplace(key, next + 1);
      if (entry.second)
        keys << key << '\t' << ++next << '\n';
      found.push_back(entry.first->second);
    });
    sort(found.begin(), found.end());
    found.erase(unique(found.begin(), found.end()), found.end());
    cout << allele;
    for (unsigned id : found)
      cout << '\t' << id;
    cout << '\n';
  }
  if (!input.eof() || ids.empty() || !keys.flush() || !cout.flush())
    throw runtime_error("failed to build genomic flanks");
}

void count(const char *path, const char *left, const char *right,
           const char *dest, const char *mapping, uint64_t requested,
           const char *phase_file, const char *flank_file, const char *intron_file) {
  unsigned maxid = 0;
  auto index = load(path, maxid);
  unordered_map<uint64_t, unsigned> flanks;
  if (flank_file) {
    ifstream input(flank_file);
    uint64_t key;
    unsigned id;
    while (input >> key >> id) {
      if (id <= maxid || !flanks.emplace(key, id).second)
        throw runtime_error("invalid genomic marker");
    }
    if (!input.eof() || flanks.empty())
      throw runtime_error("cannot load genomic marker table");
  }
  unsigned ctrl_max = 0;
  Index introns;
  if (intron_file && ifstream(intron_file).peek() != EOF)
    introns = load(intron_file, ctrl_max);
  array<uint64_t, 11> intron_fragments{};
  vector<uint64_t> ctrl_count(ctrl_max + 1);
  vector<uint64_t> counts(maxid + 1);
  // Collapse identical marker observations across fragments. Keep each paired
  // fragment together so overlapping windows cannot become separate votes.
  map<vector<unsigned>, uint64_t> signature_counts;
  ofstream out(dest);
  if (!out)
    throw runtime_error("cannot create fragment counts");
  auto flush_signatures = [&]() {
    for (const auto &[ids, n] : signature_counts) {
      out << '%';
      for (size_t i = 0; i < ids.size(); ++i) {
        if (i)
          out << ',';
        out << ids[i];
      }
      out << '\t' << n << '\n';
    }
    signature_counts.clear();
    if (!out)
      throw runtime_error("cannot write fragment signatures");
  };
  vector<unsigned> signature;
  vector<int> position(maxid + 1, -1);
  ifstream phase_in(phase_file);
  if (!phase_in)
    throw runtime_error("cannot open phase index");
  unsigned marker_id, site_id;
  while (phase_in >> marker_id >> site_id)
    position.at(marker_id) = site_id;
  unordered_map<uint64_t, uint64_t> phase_counts;
  vector<pair<int, unsigned>> phase_hits;
  vector<const Marker *> hits;
  vector<uint8_t> filter(1U << 21);
  for (auto &[key, marker] : index) {
    filter[key & (filter.size() - 1)] = 1;
    marker.weight = 1.0 / __builtin_popcountll(marker.membership);
  }
  for (const auto &[key, marker] : introns)
    filter[key & (filter.size() - 1)] |= 2;
  Fastq a(left);
  unique_ptr<Fastq> b;
  if (string(right) != "-")
    b = make_unique<Fastq>(right);
  gzFile rows = nullptr;
  if (string(mapping) != "-") {
    rows = gzopen(mapping, "wb1");
    if (!rows)
      throw runtime_error("cannot create mapping TSV");
    gzbuffer(rows, 1 << 19);
    gzputs(rows, "read_id\tlocus\tstatus\tscore\tmargin\n");
  }
  array<uint64_t, 11> assigned{};
  auto write_row = [&](const string &id, const char *locus, const char *status,
                       double score, double margin) {
    if (rows && gzprintf(rows, "%s\t%s\t%s\t%.3f\t%.3f\n", id.c_str() + 1,
                         locus, status, score, margin) <= 0)
      throw runtime_error("mapping TSV write failed");
  };
  string x, y, s1, s2, q1, q2;
  uint64_t pairs = 0, matched = 0;
  for (;;) {
    bool ra = a.read(x, s1, q1), rb = b ? b->read(y, s2, q2) : ra;
    if (ra != rb || (ra && b && x != y))
      throw runtime_error("FASTQ mate mismatch");
    if (!ra)
      break;
    ++pairs;
    hits.clear();
    unsigned ctrl_mask = 0;
    auto hit = [&](uint64_t key) {
      const auto flags = filter[key & (filter.size() - 1)];
      if (flags & 2) {
        auto c = introns.find(key);
        if (c != introns.end()) {
          auto [gene, id] = c->second.labels.front();
          ctrl_mask |= (1u << gene);
          ++ctrl_count[id];
        }
      }
      if (!(flags & 1)) return;
      auto it = index.find(key);
      if (it != index.end())
        hits.push_back(&it->second);
    };
    words(s1, &q1, hit);
    if (b)
      words(s2, &q2, hit);
    if (ctrl_mask && !(ctrl_mask & (ctrl_mask - 1)))
      ++intron_fragments[__builtin_ctz(ctrl_mask)];
    if (hits.empty()) {
      write_row(x, ".", "NO_MARKER", 0, 0);
      continue;
    }
    sort(hits.begin(), hits.end(), less<const Marker *>());
    hits.erase(unique(hits.begin(), hits.end()), hits.end());
    array<double, 64> support{};
    uint64_t any = 0;
    for (const Marker *m : hits) {
      uint64_t mask = m->membership;
      any |= mask;
      double weight = m->weight;
      while (mask) {
        support[__builtin_ctzll(mask)] += weight;
        mask &= mask - 1;
      }
    }
    const bool check_flanks = !flanks.empty();
    unsigned winner = 0;
    double first = 0, second = 0;
    while (any) {
      unsigned g = __builtin_ctzll(any);
      if (support[g] > first) {
        second = first;
        first = support[g];
        winner = g;
      } else
        second = max(second, support[g]);
      any &= any - 1;
    }
    // Retain the observed sequences before catalogue-wide locus competition.
    // A sample-specific haplotype can resolve reads tied between paralogs.
    if ((first - second < 0.49 || winner < panel.size()) && hits.size() >= 2) {
      signature.clear();
      for (const Marker *m : hits)
        signature.push_back(m->labels.front().second);
      if (check_flanks) {
        auto add_flank = [&](uint64_t key) {
          if (key % 7)
            return;
          auto it = flanks.find(key);
          if (it != flanks.end())
            signature.push_back(it->second);
        };
        words(s1, &q1, add_flank);
        if (b)
          words(s2, &q2, add_flank);
      }
      sort(signature.begin(), signature.end());
      signature.erase(unique(signature.begin(), signature.end()), signature.end());
      ++signature_counts[signature];
      if (signature_counts.size() >= 131072)
        flush_signatures();
    }
    if (first - second < 0.49 || first < 1) {
      write_row(x, ".", "AMBIGUOUS", first, first - second);
      continue;
    }
    if (winner >= panel.size()) {
      write_row(x, ".", "DECOY", first, first - second);
      continue;
    }
    bool selected = (requested & (1ULL << winner)) != 0;
    write_row(x, panel[winner].c_str(), selected ? "ASSIGNED" : "OTHER_LOCUS",
              first, first - second);
    ++assigned[winner];
    ++matched;
    phase_hits.clear();
    for (const Marker *m : hits) {
      for (auto [gene, id] : m->labels) {
        if (gene != winner)
          continue;
        ++counts[id];
        if (position[id] >= 0)
          phase_hits.emplace_back(position[id], id);
      }
    }
    sort(phase_hits.begin(), phase_hits.end());
    auto conflicted = [&](size_t i) {
      return (i && phase_hits[i - 1].first == phase_hits[i].first) ||
             (i + 1 < phase_hits.size() &&
              phase_hits[i + 1].first == phase_hits[i].first);
    };
    for (size_t i = 0; i < phase_hits.size(); ++i) {
      if (conflicted(i))
        continue;
      for (size_t j = i + 1; j < phase_hits.size(); ++j) {
        if (conflicted(j))
          continue;
        uint64_t key =
            (uint64_t(phase_hits[i].second) << 32) | phase_hits[j].second;
        ++phase_counts[key];
      }
    }
  }
  if (rows && gzclose(rows) != Z_OK)
    throw runtime_error("cannot flush mapping TSV");
  flush_signatures();
  for (unsigned g = 0; g < panel.size(); ++g)
    out << "#assigned." << panel[g] << '\t' << assigned[g] << '\n';
  for (unsigned g = 0; g < panel.size(); ++g)
    if (intron_file)
      out << "#intron_fragments." << panel[g] << '\t' << intron_fragments[g] << '\n';
  for (const auto &[key, m] : introns) {
    auto [g, id] = m.labels.front();
    out << "#intron_marker." << panel[g] << "." << id << '\t' << ctrl_count[id] << '\n';
  }
  out << "#pairs\t" << pairs << "\n#matched\t" << matched << '\n';
  for (unsigned i = 1; i < counts.size(); ++i)
    if (counts[i])
      out << i << '\t' << counts[i] << '\n';
  for (auto [key, n] : phase_counts)
    out << "@" << (key >> 32) << "," << uint32_t(key) << "\t" << n << "\n";
  if (!out.flush())
    throw runtime_error("cannot write counts");
}
// Second pass for four-field typing. Count both mates as one signature.
// Keep markers from the same gene together even across a mate boundary.
void contrast(const char *path, const char *left, const char *right,
              const char *dest, unsigned limit) {
  unsigned maxid = 0;
  auto index = load(path, maxid);
  vector<bool> filter(1U << 22);
  for (const auto &entry : index)
    filter[entry.first & (filter.size()-1)] = true;
  Fastq a(left);
  unique_ptr<Fastq> b;
  if (string(right) != "-") b = make_unique<Fastq>(right);
  ofstream out(dest);
  if (!out) throw runtime_error("cannot write contrast counts");
  string x, y, s1, s2, q1, q2;
  vector<unsigned> ids;
  map<vector<unsigned>, uint64_t> counts;
  auto flush = [&]() {
    for (const auto &[key, count] : counts) {
      out << count;
      for (unsigned id : key) out << '\t' << id;
      out << '\n';
    }
    counts.clear();
  };
  auto hit = [&](uint64_t key) {
    if (!filter[key & (filter.size()-1)]) return;
    auto it = index.find(key);
    if (it != index.end()) ids.push_back(it->second.labels.front().second);
  };
  for (;;) {
    bool ra = a.read(x, s1, q1), rb = b ? b->read(y, s2, q2) : ra;
    if (ra != rb || (ra && b && x != y)) throw runtime_error("FASTQ mate mismatch");
    if (!ra) break;
    ids.clear();
    words(s1, &q1, hit, 20);
    if (b) words(s2, &q2, hit, 20);
    if (none_of(ids.begin(), ids.end(), [=](unsigned id) {return id <= limit;})) continue;
    sort(ids.begin(), ids.end());
    ids.erase(unique(ids.begin(), ids.end()), ids.end());
    ++counts[ids];
    if (counts.size() >= 131072) flush();
  }
  flush();
  if (!out.flush()) throw runtime_error("contrast output failed");
}

#include "genomic.hpp"
int main(int argc, char **argv) {
  try {
    if (argc == 5 && string(argv[1]) == "genomic-screen")
      genomic::screen(argv[2],argv[3],argv[4]);
    else if (argc == 7 && string(argv[1]) == "genomic-scan")
      genomic::scan(argv[2],argv[3],argv[4],argv[5],stoul(argv[6]));
    else if (argc == 7 && string(argv[1]) == "contrast")
      contrast(argv[2], argv[3], argv[4], argv[5], stoul(argv[6]));
    else if (argc == 5 && string(argv[1]) == "screen")
      screen(argv[2], argv[3], argv[4]);
    else if (argc == 5 && string(argv[1]) == "flanks")
      build_flanks(argv[2], argv[3], argv[4]);
    else if ((argc >= 9 && argc <= 11) && string(argv[1]) == "count")
      count(argv[2], argv[3], argv[4], argv[5], argv[6], stoull(argv[7]),
            argv[8], argc >= 10 ? argv[9] : nullptr, argc == 11 ? argv[10] : nullptr);
    else
      throw runtime_error("usage: evapipe-kmers screen WINDOWS BACKGROUND OUT "
                          "| count MARKERS R1 R2 OUT");
  } catch (const exception &e) {
    cerr << e.what() << '\n';
    return 1;
  }
}
