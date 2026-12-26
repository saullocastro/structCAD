// Sums of expressions with numbers as weights: one node of the graph for each sum. The weights are stored once and serve for the three coordinates and for many control points.
#pragma once
#include "core.hpp"
namespace sc {
// Memory of the sums, one for each thread. A function gives it: the address of a thread_local variable of a shared library is looked up at each use otherwise, which was a fifth of the time of a patch.
struct SumWork { std::vector<double> v, own; std::vector<int> id[3], k; }; SumWork &sum_work();
struct Weights {
  Graph *g; std::vector<double> w; std::vector<int> k; int at = -1;      // the weights that are not zero, and which ones these are; their place in the graph, once they are used
  Weights(Graph &g_, const std::vector<double> &w_) : g(&g_) { w.reserve(w_.size()); k.reserve(w_.size()); for (size_t i = 0; i < w_.size(); i++) if (std::fabs(w_[i]) > 1e-16) w.push_back(w_[i]), k.push_back((int)i); }
  template <class F> Expr sum(const F &x) {                 // of w[i] x(i)
    std::vector<int> &id = sum_work().id[0]; id.clear(); double c = 0; for (size_t i = 0; i < w.size(); i++) { const Expr &e = x(k[i]); if (e.isconst()) c += e.c * w[i]; else { if (e.g != g) throw std::invalid_argument("expressions of different models cannot be combined"); id.push_back(e.i); } }
    if (id.empty()) return Expr(c); if (id.size() == w.size()) { if (w.size() == 1 && w[0] == 1) return Expr(g, id[0]); if (at < 0) at = g->weights(w); return Expr(g, g->sum((int)id.size(), id.data(), at, 0)); }
    std::vector<double> v; for (size_t i = 0; i < w.size(); i++) if (!x(k[i]).isconst()) v.push_back(w[i]); return v.size() == 1 && v[0] == 1 ? Expr(g, id[0]) + Expr(c) : Expr(g, g->sum((int)id.size(), id.data(), g->weights(v), c)); }
  template <class F> E3 operator()(const F &x) {            // the same for points
    const Expr a = sum([&](size_t i) { return x(i).x; }), b = sum([&](size_t i) { return x(i).y; }), c = sum([&](size_t i) { return x(i).z; }); return E3(a, b, c); }
};
// The same for weights that are used once; x(i): point or number
template <class F> auto weighted(const double *w, size_t count, const F &x) {
  constexpr int D = std::is_same<std::decay_t<decltype(x(0))>, Expr>::value ? 1 : 3; SumWork &work = sum_work(); auto &[v, own, id, k] = work; v.clear(); k.clear(); for (auto &q : id) q.clear(); Graph *g = nullptr; double c[3] = {0, 0, 0};
  auto part = [](const auto &p, int i) -> const Expr & { if constexpr (D == 1) return (void)i, p; else return p[i]; };
  for (size_t i = 0; i < count; i++) { if (std::fabs(w[i]) <= 1e-16) continue; decltype(auto) p = x(i); v.push_back(w[i]); k.push_back((int)i); for (int j = 0; j < D; j++) { const Expr &e = part(p, j); if (e.isconst()) c[j] += e.c * w[i]; else { if (g && e.g != g) throw std::invalid_argument("expressions of different models cannot be combined"); g = e.g; id[j].push_back(e.i); } } }
  int at = -1; auto one = [&, &v = v, &own = own, &id = id, &k = k](int j) { const auto &q = id[j]; if (q.empty()) return Expr(c[j]); if (q.size() == v.size() && !(v.size() == 1 && v[0] == 1)) { if (at < 0) at = g->weights(v); return Expr(g, g->sum((int)q.size(), q.data(), at, 0)); }
    own.clear(); for (size_t i = 0; i < k.size(); i++) if (decltype(auto) p = x(k[i]); !part(p, j).isconst()) own.push_back(v[i]); return own.size() == 1 && own[0] == 1 ? Expr(g, q[0]) + Expr(c[j]) : Expr(g, g->sum((int)q.size(), q.data(), g->weights(own), c[j])); };
  if constexpr (D == 1) return one(0); else { const Expr a = one(0), b = one(1), d = one(2); return E3(a, b, d); } }
// for functions only: a list of points has its own below
template <class F, class = decltype(std::declval<const F &>()(size_t(0)))> auto weighted(const std::vector<double> &w, const F &x) { return weighted(w.data(), w.size(), x); }
inline E3 weighted(const std::vector<double> &w, const std::vector<E3> &x) { return weighted(w, [&](size_t i) -> const E3 & { return x[i]; }); }
inline Expr weighted(const std::vector<double> &w, const std::vector<Expr> &x) { return weighted(w, [&](size_t i) -> const Expr & { return x[i]; }); }
}  // namespace sc
