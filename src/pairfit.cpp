#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {
struct Column {
  std::uint64_t marker = 0;
  double first = 0, second = 0;

  void add(std::uint64_t id, double vote) {
    if (id == marker) return;  // same marker always has the same vote
    if (vote > first) {
      second = first;
      first = vote;
      marker = id;
    } else {
      second = std::max(second, vote);
    }
  }

  // Relax phase by allowing a different partner at every site. The sum
  // bounds every real partner, including a profile with untyped windows.
  double bound(std::uint64_t id, double vote, double penalty) const {
    if (!id) return (5 - penalty) * first;
    double other = marker == id ? second : first;
    return std::max(5 * vote, 4.35 * (vote + other));
  }
};
}

extern "C" double evapipe_best_pair(std::size_t n, std::size_t m,
                                     const std::uint64_t *patterns,
                                     const double *votes, const double *prior,
                                     double missing_penalty, const std::size_t *rank,
                                     std::size_t *best) {
  std::vector<Column> columns(m);
  for (std::size_t i = 0; i < n*m; ++i)
    columns[i % m].add(patterns[i], votes[i]);
  double max_prior = *std::max_element(prior, prior+n);
  std::vector<double> upper(n);
  for (std::size_t a = 0; a < n; ++a) {
    upper[a] = prior[a] + max_prior;
    for (std::size_t k = 0; k < m; ++k)
      upper[a] += columns[k].bound(patterns[a*m+k], votes[a*m+k], missing_penalty);
  }
  double winner = -1;
  constexpr double eps = 1e-8;
  for (std::size_t i = 0; i < n; ++i) {
    const auto a = rank[i];
    if (upper[a] + eps < winner) continue;
    for (std::size_t j = i; j < n; ++j) {
      const auto b = rank[j];
      if (upper[b] + eps < winner) continue;
      double score = prior[a] + prior[b];
      for (std::size_t k = 0; k < m; ++k) {
        auto u = patterns[a*m+k], v = patterns[b*m+k];
        double x = votes[a*m+k], y = votes[b*m+k];
        score += u == v ? 5*x : (u && v ? 4.35 : 5 - missing_penalty) * (x + y);
      }
      if (score > winner + eps) {
        winner = score;
        best[0] = a;
        best[1] = b;
      }
    }
  }
  return winner;
}
