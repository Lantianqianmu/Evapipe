// Count fragments that distinguish two candidate haplotypes in the presence
// of the other called HLA alleles. Overlapping 25-mers cast one fragment vote.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

struct Test {
  unsigned mode = 0; // 0 competitive, 1 anchored, 2 exclusive, 3 whole signature
  vector<int> background;
  uint64_t left = 0, right = 0, tied = 0, partial = 0;
};

int main(int argc, char **argv) {
  try {
    if (argc < 3)
      throw runtime_error("expected a model and fragment counts");
    ifstream spec(argv[1]);
    unsigned nb, nt;
    if (!(spec >> nb >> nt))
      throw runtime_error("invalid comparison header");
    unsigned max_coding = 0;
    string rest;
    getline(spec, rest);
    if (rest.find_first_not_of(" \t") != string::npos)
      max_coding = stoul(rest);
    vector<vector<unsigned>> features;
    auto read_ids = [&](auto add) {
      unsigned n, id;
      if (!(spec >> n))
        throw runtime_error("invalid feature set");
      while (n--) {
        if (!(spec >> id))
          throw runtime_error("truncated feature set");
        add(id);
      }
    };
    auto feature = [&](unsigned label) {
      read_ids([&](unsigned id) {
        if (id >= features.size())
          features.resize(id + 1);
        features[id].push_back(label);
      });
    };
    for (unsigned j = 0; j < nb; ++j)
      feature(j);
    vector<Test> tests(nt);
    for (unsigned j = 0; j < nt; ++j) {
      if (!(spec >> tests[j].mode) || tests[j].mode > 3)
        throw runtime_error("invalid competition mode");
      read_ids([&](unsigned id) {
        if (id >= nb)
          throw runtime_error("invalid competitor");
        tests[j].background.push_back(id);
      });
      for (unsigned k = 0; k < 3; ++k)
        feature(nb + 3 * j + k);
    }
    vector<unsigned> hits(nb + 3 * nt), touched, active;
    vector<bool> seen(nt);
    for (int file = 2; file < argc; ++file) {
      ifstream in(argv[file]);
      if (!in)
        throw runtime_error("cannot read counts");
      string line;
      while (getline(in, line)) {
        if (line.empty() || line[0] != '%')
          continue;
        const char *p = line.data() + 1, *end = line.data() + line.size();
        uint64_t n = 0;
        unsigned coding = 0;
        while (p < end) {
          unsigned id;
          auto res = from_chars(p, end, id);
          if (res.ec != errc{} || res.ptr == end)
            throw runtime_error("invalid signature");
          if (id <= max_coding) ++coding;
          if (id < features.size())
            for (auto j : features[id]) {
              if (!hits[j]++)
                touched.push_back(j);
              if (j >= nb && !seen[(j - nb) / 3] &&
                  ((j - nb) % 3 || tests[(j - nb) / 3].mode == 3)) {
                seen[(j - nb) / 3] = true;
                active.push_back((j - nb) / 3);
              }
            }
          p = res.ptr + 1;
          if (*res.ptr == '\t') {
            auto count = from_chars(p, end, n);
            if (count.ec != errc{} || count.ptr != end)
              throw runtime_error("invalid multiplicity");
            break;
          }
        }
        for (auto j : active) {
          auto &t = tests[j];
          unsigned i = nb + 3 * j;
          auto x = hits[i + 1], y = hits[i + 2], match = hits[i] + max(x, y);
          unsigned other = 0;
          for (auto b : t.background)
            other = max(other, hits[b]);
          unsigned origin_score = t.mode == 1 ? hits[i] : match;
          if (t.mode == 3) {
            // A full match must beat every other final gene and decoy.
            // Count discordant combinations separately from shared fragments.
            if (match >= 2 && match > other) {
              if (match < coding) t.partial += n;
              else if (x == y) t.tied += n;
              else if (x > y) t.left += n;
              else t.right += n;
            }
          } else if (x == y || origin_score <= other || match < 2 || (t.mode == 2 && x && y))
            t.tied += n;
          else if (x > y)
            t.left += n;
          else
            t.right += n;
          seen[j] = false;
        }
        for (auto j : touched)
          hits[j] = 0;
        touched.clear();
        active.clear();
      }
      if (!in.eof())
        throw runtime_error("fragment read failed");
    }
    for (const auto &t : tests) {
      cout << t.left << '\t' << t.right << '\t' << t.tied;
      if (t.mode == 3) cout << '\t' << t.partial;
      cout << '\n';
    }
  } catch (const exception &e) {
    cerr << e.what() << '\n';
    return 1;
  }
}
