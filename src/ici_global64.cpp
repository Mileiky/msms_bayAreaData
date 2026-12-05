// Overflow-safe global ICI-Kt numerical implementation for nonnegative peak heights.
// Equations and missing-value convention checked against MoseleyBioinformaticsLab/
// ICIKendallTau src/kendallc.cpp and R scale_and_reshape (version 1.2.21).
// Missing heights (0) form the lowest tied rank. All rows are retained.
// Independent Fenwick-tree implementation; 64-bit counts, long-double products.
// No correlation-significance p-values are calculated by this diagnostic backend.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using Count = std::int64_t;
long double choose2(Count n) { return (long double)n * (n - 1) / 2; }
struct Result { long double raw, maximum, complete; };
Result correlate(const std::vector<double>& x, const std::vector<double>& y) {
  const Count n = x.size();
  std::vector<Count> indices(n), rank(n);
  std::iota(indices.begin(), indices.end(), 0);
  std::sort(indices.begin(), indices.end(), [&](Count a, Count b) { return y[a] < y[b]; });
  long double ty = 0, tx = 0, txy = 0;
  Count nrank = 0, complete = 0;
  for (Count first = 0; first < n;) {
    Count end = first + 1;
    while (end < n && y[indices[end]] == y[indices[first]]) ++end;
    ++nrank;
    for (Count k = first; k < end; ++k) rank[indices[k]] = nrank;
    ty += choose2(end - first); first = end;
  }
  std::sort(indices.begin(), indices.end(), [&](Count a, Count b) {
    return x[a] < x[b] || (x[a] == x[b] && y[a] < y[b]);
  });
  std::vector<Count> tree(nrank + 1, 0);
  Count discordant = 0;
  for (Count first = 0; first < n;) {
    Count end = first + 1;
    while (end < n && x[indices[end]] == x[indices[first]]) ++end;
    tx += choose2(end - first);
    for (Count k = first; k < end; ++k) {
      Count at = indices[k], leq = 0;
      for (Count r = rank[at]; r > 0; r -= r & -r) leq += tree[r];
      discordant += first - leq;
      complete += x[at] > 0 && y[at] > 0;
    }
    for (Count k = first; k < end;) {
      Count next = k + 1;
      while (next < end && y[indices[next]] == y[indices[k]]) ++next;
      txy += choose2(next - k); k = next;
    }
    for (Count k = first; k < end; ++k)
      for (Count r = rank[indices[k]]; r <= nrank; r += r & -r) ++tree[r];
    first = end;
  }
  long double total = choose2(n), denom = std::sqrt((total-tx)*(total-ty));
  if (denom <= 0) throw std::runtime_error("Constant sample: undefined ICI");
  long double possible = total - tx - ty + txy;
  return {(possible-2*(long double)discordant)/denom, possible/denom,
    (long double)complete/n};
}
int main(int argc, char** argv) {
  try {
    if (argc != 3) throw std::runtime_error("Usage: ici_global64 matrix.txt pairs.csv");
    std::ifstream in(argv[1]); Count n, p; in >> n >> p;
    if (!in || n < 2 || p < 2) throw std::runtime_error("Invalid dimensions");
    std::vector<std::vector<double>> x(p, std::vector<double>(n));
    for (Count r=0; r<n; ++r) for (Count c=0; c<p; ++c) {
      in >> x[c][r];
      if (!in || !std::isfinite(x[c][r]) || x[c][r]<0) throw std::runtime_error("Invalid height");
    }
    std::ofstream out(argv[2]);
    out << "i,j,raw,taumax,completeness\n" << std::setprecision(17);
    for (Count i=0; i<p; ++i) for (Count j=i; j<p; ++j) {
      auto result = correlate(x[i], x[j]);
      out << i+1 << ',' << j+1 << ',' << result.raw << ',' << result.maximum << ',' << result.complete << '\n';
    }
  } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
