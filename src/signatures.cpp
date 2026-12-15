// Symmetric, exhaustive fragment compatibility search. Columns are fragment
// classes ordered by multiplicity. Neither chromosome is held fixed.
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <numeric>
#include <vector>

using U = std::uint64_t;
extern "C" U evapipe_joint(unsigned n, unsigned m, const U *states, const U *counts,
                           const unsigned *gaps, unsigned *best, U *support,
                           U *ties, unsigned capacity, double fraction, double cost) {
  const unsigned stride = (n+63)/64, words = (m+63)/64;
  std::vector<U> absent(n*words);
  U total = 0;
  for (unsigned k=0; k<m; ++k) {
    total += counts[k];
    for (unsigned i=0; i<n; ++i) {
      if (states[k*stride+i/64] & (U(1)<<(i%64))) support[i] += counts[k];
      else absent[i*words+k/64] |= U(1)<<(k%64);
    }
  }
  std::vector<unsigned> order(n);
  std::iota(order.begin(),order.end(),0);
  std::stable_sort(order.begin(),order.end(),[&](unsigned a,unsigned b) {
    if (support[a]!=support[b]) return support[a]>support[b];
    return gaps[a]<gaps[b];
  });
  const unsigned single=order[0];
  best[0]=best[1]=best[2]=single;
  U winner=support[single];
  double objective=winner;
  // At the allowed minor-fraction boundary the binary entropy is minimal.
  // The resulting bound can only discard pairs unable to beat the incumbent.
  const double floor_cost=cost*(-fraction*std::log(fraction)
                               -(1-fraction)*std::log1p(-fraction));
  unsigned nt=0;
  for (unsigned u=0;u<n;++u) {
    unsigned a=order[u];
    if (2*support[a]*(1-floor_cost)<objective) break;
    for (unsigned v=u+1;v<n;++v) {
      unsigned b=order[v];
      U sum=support[a]+support[b];
      if (sum*(1-floor_cost)<objective) break;
      auto needed = static_cast<U>(std::max(0.,objective-floor_cost*sum)/(1-2*floor_cost));
      if (needed>total) continue;
      U score=total;
      for (unsigned j=0;j<words && score>=needed;++j) {
        U lost=absent[a*words+j]&absent[b*words+j];
        while (lost && score>=needed) {
          score-=counts[64*j+__builtin_ctzll(lost)];
          lost&=lost-1;
        }
      }
      if (score<needed || score<support[single]+5) continue;
      U x=score-support[b], y=score-support[a];
      if (y<5 || y<fraction*(x+y)) continue;
      // Estimate imbalance conservatively. Split ambiguous origins equally
      // so a small local difference cannot determine the entire mixture.
      double shared = double(score - x - y);
      double px = (x + 0.5*shared) / score;
      double py = (y + 0.5*shared) / score;
      double value = score + cost*(x*std::log(px) + y*std::log(py));
      if (value<objective) continue;
      if (value>objective || gaps[a]+gaps[b]<gaps[best[0]]+gaps[best[1]]) {
        if (value>objective) nt=0;
        objective=value;
        winner=score; best[0]=a; best[1]=b;
      }
      if (nt<capacity) ties[nt++]=U(a)<<32 | b;
    }
  }
  best[3]=nt;
  return winner;
}
