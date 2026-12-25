// Sums of expressions with numbers as weights. A product with a number makes a node for the number and one for the product; where the same weights are used many times,
// for the three coordinates or for many control points, each of them is made once. Large nets of control points then need about half of the nodes.
#pragma once
#include "core.hpp"
namespace sc {
struct Weights {
  Graph *g; std::vector<double> w; std::vector<int> id;     // id: node of each weight, made when it is first needed
  Weights(Graph &g_, std::vector<double> w_) : g(&g_), w(std::move(w_)), id(w.size(), -1) {}
  template <class F> Expr sum(const F &x) {                 // of w[i] x(i)
    double c = 0; Expr r; bool any = false;
    for (size_t i = 0; i < w.size(); i++) { if (std::fabs(w[i]) <= 1e-16) continue; const Expr &e = x(i); if (e.isconst()) { c += e.c * w[i]; continue; }
      Expr t = e; if (w[i] != 1) { if (id[i] < 0) id[i] = g->add(Op::Const, -1, -1, w[i]); t = mk(Op::Mul, e, Expr(g, id[i])); } r = any ? r + t : t; any = true; }
    return any ? r + Expr(c) : Expr(c); }
  template <class F> E3 operator()(const F &x) {            // the same for points
    const Expr a = sum([&](size_t i) -> const Expr & { return x(i).x; }), b = sum([&](size_t i) -> const Expr & { return x(i).y; }), c = sum([&](size_t i) -> const Expr & { return x(i).z; }); return E3(a, b, c); }
};
}  // namespace sc
