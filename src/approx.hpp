// Splines through or near points, with parameters and knots that may depend on the design.
#pragma once
#include "build.hpp"
#include "sparse.hpp"
namespace sc {
struct Approx {                                              // N control points for points at the parameters u; the end points are kept
  int p, N, n; bool moving = false; std::vector<Expr> T; std::vector<double> K;      // knots as expressions; knots of the stored form
  std::vector<int> span; std::vector<std::vector<Expr>> rows; SparseLU A;                      // basis at the points; factorised system
  Approx(const std::vector<Expr> &u, int p, int N);
  std::vector<E3> spline(const std::vector<E3> &d) const;    // control points over the knots T
  std::vector<E3> stored(const std::vector<E3> &q) const;    // the same spline over the knots K
  std::vector<Expr> breaks() const; };
Body mk_approx(Model &m, const std::vector<E3> &P, int p, double tol, int count, std::vector<Expr> u, double &err, int &used);
Body mk_approx_surf(Model &m, const std::vector<E3> &P, int nu, int nv, int pu, int pv, double tol, int cu, int cv, std::vector<Expr> u, std::vector<Expr> v, double &err, int &Nu, int &Nv);
Body mk_parabola(Model &m, const E3 &o, const E3 &x, const E3 &y, const Expr &f, const Expr &t0, const Expr &t1);
Body mk_hyperbola(Model &m, const E3 &c, const E3 &x, const E3 &y, const Expr &a, const Expr &b, const Expr &t0, const Expr &t1);
Body mk_helix(Model &m, const E3 &o, const E3 &x, const E3 &y, const E3 &z, const Expr &r0, const Expr &r1, const Expr &h, const Expr &turns, double &err);
}  // namespace sc
