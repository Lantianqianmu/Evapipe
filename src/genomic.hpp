// Exact genomic probes with a 25-base seed, counted once per paired fragment.
// Included by markers.cpp to use the same FASTQ and quality parser.
namespace genomic {
struct Probe {
  string word;
  unsigned id, gene;
};

class Lookup {
  unordered_map<uint64_t, vector<Probe>> seeds;
  vector<unsigned char> filter = vector<unsigned char>(1U << 22);
public:
  unsigned size = 0;
  explicit Lookup(const char *path) {
    ifstream file(path);
    string w;
    unsigned id, gene;
    while (file >> w >> id >> gene) {
      if (w.size() < 25 || gene >= 64 || w.find_first_not_of("ACGT") != string::npos)
        throw runtime_error("invalid genomic probe");
      size = max(size, id + 1);
      for (int strand = 0; strand < 2; ++strand) {
        uint64_t key = 0;
        for (unsigned j = 0; j < 25; ++j) key = (key << 2) | ((w[j] >> 1) & 3);
        seeds[key].push_back({w, id, gene});
        filter[key & (filter.size()-1)] = 1;
        reverse(w.begin(), w.end());
        for (char &c : w) c = c=='A' ? 'T' : c=='C' ? 'G' : c=='G' ? 'C' : 'A';
      }
    }
    if (!file.eof()) throw runtime_error("cannot load genomic probes");
  }
  template<class Emit> void scan(const string &s, const string *q, Emit emit) const {
    uint64_t key = 0;
    for (size_t i = 0; i < s.size(); ++i) {
      key = ((key << 2) | ((s[i] >> 1) & 3)) & MASK;
      if (i < 24 || !filter[key & (filter.size()-1)]) continue;
      auto it = seeds.find(key);
      if (it == seeds.end()) continue;
      size_t pos = i - 24;
      for (const auto &p : it->second) {
        if (s.compare(pos, p.word.size(), p.word)) continue;
        if (q && *min_element(q->begin()+pos, q->begin()+pos+p.word.size()) < 53) continue;
        emit(p);
      }
    }
  }
};

void screen(const char *path, const char *bg, const char *output) {
  Lookup index(path);
  vector<uint64_t> masks(index.size);
  ifstream in(bg);
  string line;
  uint64_t bit = 0;
  while (getline(in,line)) {
    if (line.empty()) continue;
    if (line.front()=='>') {
      auto it = find(panel.begin(),panel.end(),line.substr(1));
      bit = 1ULL << (it-panel.begin());
    } else {
      index.scan(line,nullptr,[&](const Probe &p) { masks[p.id] |= bit; });
    }
  }
  ofstream dst(output);
  for (auto value : masks) dst << value << '\n';
  if (!in.eof() || !dst.flush()) throw runtime_error("genomic probe screening failed");
}

void scan(const char *path, const char *left, const char *right, const char *output,
          unsigned limit) {
  Lookup index(path);
  Fastq a(left);
  unique_ptr<Fastq> b;
  if (string(right)!="-") b = make_unique<Fastq>(right);
  ofstream dst(output);
  string x,y,s,t,q,r;
  vector<unsigned> ids;
  map<vector<unsigned>,uint64_t> counts;
  auto flush = [&]() {
    for (const auto &[signature,n] : counts) {
      dst << n;
      for (unsigned i : signature) dst << '\t' << i;
      dst << '\n';
    }
    counts.clear();
  };
  while (true) {
    bool first = a.read(x,s,q);
    if (b && (b->read(y,t,r)!=first || (first && x!=y)))
      throw runtime_error("FASTQ mate mismatch");
    if (!first) break;
    ids.clear();
    uint64_t anchors = 0;
    auto hit = [&](const Probe &p) {
      if (p.id > limit) anchors |= 1ULL << p.gene;
      else ids.push_back(p.id);
    };
    index.scan(s,&q,hit);
    if (b) index.scan(t,&r,hit);
    if (ids.empty()) continue;
    sort(ids.begin(), ids.end());
    ids.erase(unique(ids.begin(), ids.end()),ids.end());
    while (anchors) {
      ids.push_back(limit + 1 + __builtin_ctzll(anchors));
      anchors &= anchors - 1;
    }
    ++counts[ids];
    if (counts.size() >= 131072) flush();
  }
  flush();
  if (!dst.flush()) throw runtime_error("genomic fragment output failed");
}
}
