// Interpolation of functions of one variable by polynomials between given breaks.
#pragma once
#include <functional>
#include <map>
#include "arclen.hpp"
namespace sc {
inline E3 comb(const std::vector<double> &w, const std::vector<E3> &x) { E3 r(0, 0, 0); for (size_t i = 0; i < w.size(); i++) if (std::fabs(w[i]) > 1e-16) r = r + x[i] * Expr(w[i]); return r; }
struct Pieces {                                              // degree p between the breaks b; values at the places t, knots K
  int p; std::vector<double> b, t, K, u; std::vector<std::vector<double>> inv;
  Pieces(std::vector<double> br, int p_) : p(p_), b(std::move(br)) { struct Rule { std::vector<double> u; std::vector<std::vector<double>> inv; }; thread_local std::map<int, Rule> rules; Rule &q = rules[p];      // the same for all intervals
    if (q.u.empty()) { for (int j = 0; j <= p; j++) q.u.push_back(0.5 * (1 + cheb_point(p, j))); std::vector<double> k; interp_matrix(q.u, p, k, q.inv); } u = q.u; inv = q.inv; K.assign(p + 1, b[0]);
    for (size_t i = 0; i + 1 < b.size(); i++) { for (int j = i ? 1 : 0; j <= p; j++) t.push_back(j == p ? b[i + 1] : b[i] + (b[i + 1] - b[i]) * u[j]); const bool last = i + 2 == b.size(); for (int j = 0; j < (last ? p + 1 : p); j++) K.push_back(b[i + 1]); } }
  std::vector<E3> operator()(const std::vector<E3> &y) const { std::vector<E3> r{y[0]}; for (size_t i = 0; i + 1 < b.size(); i++) { const std::vector<E3> z(y.begin() + i * p, y.begin() + (i + 1) * p + 1); for (int j = 1; j < p; j++) r.push_back(comb(inv[j], z)); r.push_back(z.back()); } return r; }      // control points
  std::vector<double> row(double x) const { size_t i = 0; while (i + 2 < b.size() && x > b[i + 1]) i++; const auto q = cheb_row(p, 2 * (x - b[i]) / (b[i + 1] - b[i]) - 1, 0); std::vector<double> r(t.size(), 0.0); for (int j = 0; j <= p; j++) r[i * p + j] = q[j]; return r; } };      // weights of the values for the value at x
// breaks with the intervals halved where an interpolation of degree p is less exact than tol; worst: the largest error left
template <class F> std::vector<double> refined(const std::vector<double> &z, int p, double tol, int depth, F &&f, double &worst) {      // f(x): points
  std::vector<double> b{z[0]}; std::function<void(double, double, int)> go = [&](double lo, double hi, int left) {
    const Pieces q({lo, hi}, p); std::vector<std::vector<V3>> y; for (double x : q.t) y.push_back(f(x)); double e = 0; for (double u : {0.05, 0.37, 0.8}) { const double x = lo + (hi - lo) * u; const auto r = q.row(x); const auto g = f(x); for (size_t k = 0; k < g.size(); k++) { V3 v; for (size_t a = 0; a < r.size(); a++) v += y[a][k] * r[a]; e = std::max(e, norm(v - g[k])); } }
    if (e > tol && left > 0) { go(lo, 0.5 * (lo + hi), left - 1); go(0.5 * (lo + hi), hi, left - 1); } else { worst = std::max(worst, e); b.push_back(hi); } };
  for (size_t i = 0; i + 1 < z.size(); i++) go(z[i], z[i + 1], depth); return b; }
inline std::vector<double> halved(const std::vector<double> &b, int n) { std::vector<double> r{b[0]}; for (size_t i = 0; i + 1 < b.size(); i++) for (int k = 1; k <= n; k++) r.push_back(k == n ? b[i + 1] : b[i] + (b[i + 1] - b[i]) * k / n); return r; }
}  // namespace sc
