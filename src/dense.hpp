// Canonical 102-bit keys. Every unambiguous window is indexed in both modes.
namespace dense {
using Key = __uint128_t;

struct Hash {
  size_t operator()(Key k) const {
    uint64_t x = uint64_t(k) ^ (uint64_t(k >> 64) * 0x9e3779b97f4a7c15ULL);
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    return x ^ (x >> 27);
  }
};

template<class Emit>
void windows(const string &s, const string *q, Emit emit) {
  constexpr Key mask = (Key(1) << 102) - 1;
  Key f = 0, r = 0;
  unsigned valid = 0;
  for (size_t i=0; i<s.size(); ++i) {
    auto c = s[i];
    if ((q && (*q)[i] < 53) || (c!='A' && c!='C' && c!='G' && c!='T')) {
      valid = 0;
      continue;
    }
    unsigned base = (c >> 1) & 3; // ACTG, complement by toggling bit 1.
    f = ((f << 2) | base) & mask;
    r = (r >> 2) | (Key(base ^ 2) << 100);
    if (++valid >= 51) emit(min(f,r));
  }
}

string sequence(Key k) {
  string word(51,'A');
  for (int i=50;i>=0;--i,k>>=2) word[i]="ACTG"[k & 3];
  return word;
}

struct Entry {
  unsigned id=0, state=0, last=0;
  uint64_t loci=0;
};

// Extending an identical carrier history with the same next reference yields
// an identical new history. No probabilistic hashes of allele sets are used.
void build(const char *path, const char *refs, const char *background,
           const char *mask_path, const char *members) {
  unordered_map<Key,Entry,Hash> dict;
  unsigned next=0;
  {
    ifstream seeds(path);
    string word;
    unsigned id,g;
    while (seeds >> word >> id >> g) {
      windows(word,nullptr,[&](Key k){ dict[k].id=id; });
      next = max(next,id);
    }
    if (!seeds.eof()) throw runtime_error("invalid positional words");
  }
  ifstream input(refs);
  string s;
  unsigned locus, n=0, states=0;
  unordered_map<unsigned,unsigned> transitions;
  uint64_t offsets=0;
  while (input >> locus >> s) {
    ++n;
    transitions.clear();
    windows(s,nullptr,[&](Key k) {
      ++offsets;
      auto &e=dict[k];
      if (e.last==n) return;
      e.last=n;
      e.loci |= 1ULL << locus;
      if (!e.id) {
        auto [it,fresh] = transitions.emplace(e.state,states+1);
        if (fresh) ++states;
        e.state=it->second;
      }
    });
  }
  if (!input.eof()) throw runtime_error("cannot read reference sequences");
  ifstream bg(background);
  uint64_t bit=0;
  while (getline(bg,s)) {
    if (s.empty()) continue;
    if (s[0]=='>') {
      bit=1ULL << (find(panel.begin(),panel.end(),s.substr(1))-panel.begin());
    } else {
      windows(s,nullptr,[&](Key k){
        auto it=dict.find(k);
        if (it!=dict.end()) it->second.loci |= bit;
      });
    }
  }
  if (!bg.eof()) throw runtime_error("cannot read reference background");
  vector<uint64_t> masks(next+1);
  unordered_map<uint64_t,unsigned> classes;
  ofstream dst(path);
  for (auto &[k,e]:dict) {
    if (!e.last) throw runtime_error("positional word absent from physical sequence");
    if (!e.id) {
      auto [it,fresh]=classes.emplace((uint64_t(e.state)<<16)|e.loci,next+1);
      if (fresh) { ++next; masks.push_back(0); }
      e.id=it->second;
    }
    masks[e.id]=e.loci;
    dst << sequence(k) << '\t' << e.id << '\n';
  }
  ofstream mask_out(mask_path);
  for (auto m:masks) mask_out << m << '\n';
  input.clear();
  input.seekg(0);
  ofstream out(members);
  vector<unsigned> seen(next+1);
  n=0;
  uint64_t verified=0;
  while (input >> locus >> s) {
    ++n;
    windows(s,nullptr,[&](Key k) {
      auto id=dict.at(k).id;
      ++verified;
      if (seen[id]!=n) {
        out << id << ' ';
        seen[id]=n;
      }
    });
    out << '\n';
  }
  if (offsets!=verified || !input.eof() || !out.flush() || !mask_out.flush() || !dst.flush())
    throw runtime_error("incomplete 51-mer index");
  cout << verified << ' ' << dict.size() << ' ' << next << '\n';
}

class Lookup {
  unordered_map<Key,unsigned,Hash> index;
public:
  unsigned size=0;
  explicit Lookup(const char *path) {
    ifstream in(path);
    string word;
    unsigned id;
    while (in >> word >> id) {
      windows(word,nullptr,[&](Key k){index.emplace(k,id);});
      size=max(size,id+1);
    }
    if (!in.eof()) throw runtime_error("invalid 51-mer table");
  }
  template<class Emit> void scan(const string &s,const string *q, Emit emit) const {
    windows(s,q,[&](Key k){
      auto it=index.find(k);
      if (it!=index.end()) emit(it->second);
    });
  }
};
} // namespace dense
