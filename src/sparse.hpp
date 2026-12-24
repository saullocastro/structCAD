// Linear systems of interpolation with expressions as entries. Only entries that are not zero are stored and visited, so a banded system
// takes O(n p^2) operations, and a periodic one, whose corners fill one more row and column, as well.
#pragma once
#include "core.hpp"
namespace sc {
class SparseLU {
  std::vector<std::vector<std::pair<int, Expr>>> r, l;       // rows, sorted by column: from the diagonal on after factor(); multipliers of every column (row, factor)
  static bool zero(const Expr &e) { return e.isconst() && e.c == 0; }
 public:
  explicit SparseLU(int n = 0) : r(n), l(n) {}
  Expr &at(int i, int j) { auto &q = r[i]; auto it = q.end(); while (it != q.begin() && it[-1].first >= j) --it; if (it == q.end() || it->first != j) it = q.insert(it, {j, Expr(0.0)}); return it->second; }
  // Elimination without pivoting: for totally positive, definite or diagonally dominant systems. False if a pivot vanishes.
  bool factor() {
    const int n = (int)r.size(); std::vector<std::vector<int>> col(n); for (int i = 0; i < n; i++) { std::vector<std::pair<int, Expr>> q; for (auto &e : r[i]) if (!zero(e.second)) { q.push_back(e); if (e.first < i) col[e.first].push_back(i); } r[i] = q; }
    for (int c = 0; c < n; c++) { if (r[c].empty() || r[c][0].first != c || !(std::fabs(r[c][0].second.c) > 1e-14)) return false; const auto p = r[c]; std::sort(col[c].begin(), col[c].end());
      for (int i : col[c]) { const Expr f = r[i][0].second / p[0].second; r[i].erase(r[i].begin()); l[c].push_back({i, f}); for (size_t k = 1; k < p.size(); k++) { const int j = p[k].first; const size_t have = r[i].size(); Expr &a = at(i, j); if (r[i].size() > have && j < i) col[j].push_back(i); a = a - f * p[k].second; } } }
    return true; }
  void solve(std::vector<E3> &q) const {
    const int n = (int)r.size(); for (int c = 0; c < n; c++) for (auto &e : l[c]) q[e.first] = q[e.first] - q[c] * e.second;
    for (int c = n - 1; c >= 0; c--) { for (size_t k = 1; k < r[c].size(); k++) q[c] = q[c] - q[r[c][k].first] * r[c][k].second; q[c] = q[c] / r[c][0].second; } }
};
}  // namespace sc
