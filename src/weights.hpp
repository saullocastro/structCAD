// Sums of expressions with numbers as weights: one node of the graph for each sum. The weights are stored once and serve for the three coordinates and for many control points.
#pragma once
#include "core.hpp"
namespace sc {
struct Weights {
  Graph *g; std::vector<double> w; std::vector<int> k; int at = -1;      // the weights that are not zero, and which ones these are; their place in the graph, once they are used
  Weights(Graph &g_, const std::vector<double> &w_) : g(&g_) { for (size_t i = 0; i < w_.size(); i++) if (std::fabs(w_[i]) > 1e-16) w.push_back(w_[i]), k.push_back((int)i); }
  template <class F> Expr sum(const F &x) {                 // of w[i] x(i)
    thread_local std::vector<int> id; id.clear(); double c = 0; for (size_t i = 0; i < w.size(); i++) { const Expr &e = x(k[i]); if (e.isconst()) c += e.c * w[i]; else { if (e.g != g) throw std::invalid_argument("expressions of different models cannot be combined"); id.push_back(e.i); } }
    if (id.empty()) return Expr(c); if (id.size() == w.size()) { if (w.size() == 1 && w[0] == 1) return Expr(g, id[0]); if (at < 0) at = g->weights(w); return Expr(g, g->sum((int)id.size(), id.data(), at, 0)); }
    std::vector<double> v; for (size_t i = 0; i < w.size(); i++) if (!x(k[i]).isconst()) v.push_back(w[i]); return v.size() == 1 && v[0] == 1 ? Expr(g, id[0]) + Expr(c) : Expr(g, g->sum((int)id.size(), id.data(), g->weights(v), c)); }
  template <class F> E3 operator()(const F &x) {            // the same for points
    const Expr a = sum([&](size_t i) -> const Expr & { return x(i).x; }), b = sum([&](size_t i) -> const Expr & { return x(i).y; }), c = sum([&](size_t i) -> const Expr & { return x(i).z; }); return E3(a, b, c); }
};
// The same for weights that are used once; x(i): point or number
template <class F> auto weighted(const std::vector<double> &w, const F &x) {
  constexpr bool one = std::is_same<std::decay_t<decltype(x(0))>, Expr>::value; Graph *g = nullptr;
  for (size_t i = 0; i < w.size() && !g; i++) { if constexpr (one) g = x(i).g; else { const E3 &p = x(i); g = p.x.g ? p.x.g : p.y.g ? p.y.g : p.z.g; } }
  static Graph none; Weights q(g ? *g : none, w); if constexpr (one) return q.sum(x); else return q(x); }
inline E3 weighted(const std::vector<double> &w, const std::vector<E3> &x) { return weighted(w, [&](size_t i) -> const E3 & { return x[i]; }); }
inline Expr weighted(const std::vector<double> &w, const std::vector<Expr> &x) { return weighted(w, [&](size_t i) -> const Expr & { return x[i]; }); }
}  // namespace sc
