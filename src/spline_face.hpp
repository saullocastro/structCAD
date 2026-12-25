// Faces as one rational spline patch, with the outline in its chart, quadrature on cut elements and along shared edges.
#pragma once
#include "topo.hpp"
namespace sc {
// Piece of a curve over x in -1 .. 1 as Chebyshev coefficients; channels: nv values, then nv rates for every parameter.
struct Arc {
  static constexpr int M = 12;
  int he = -1, nv = 2; double fa = 0, fb = 0; bool straight = false;      // half edge it belongs to (-1: the side of a pole); fractions of the edge at the ends, in the direction of the loop
  std::vector<double> c;                                       // [channel][M]
  static void basis(double x, int o, double (*T)[M]);
  double get(int ch, const double *T) const { const double *q = &c[ch * M]; double r = 0; for (int k = M; k-- > 0;) r += q[k] * T[k]; return r; }
  V2 uv(double x) const { double T[1][M]; basis(x, 0, T); return {get(0, T[0]), get(1, T[0])}; }
  double x_of(double f) const { return 2 * (f - fa) / (fb - fa) - 1; } };
struct Use { int e; bool rev; int loop; bool slit; int first, count; };      // half edge of the outline, its arcs; slit: the face lies on both sides
struct CutRule { std::vector<signed char> status; std::vector<double> uv, w, err, buv, rate, dw; std::vector<int> start, bel; int nu = 0, nv = 0; };
struct SplineFace {
  const Model &m; int f, np; Surf<double> S; std::vector<Surf<D8>> dS;      // the patch, and once more with derivatives for every NP parameters
  std::string kind; double error = 0; bool whole = false, exact = true; std::vector<int> leaving;      // parameters for which edges leave the sides
  std::vector<Use> uses; std::vector<Arc> arcs; std::vector<std::vector<int>> loops;      // loops: arcs that bound the face, slits left out
  std::vector<int> side; bool pole[4] = {false, false, false, false};      // side (0 u0, 1 u1, 2 v0, 3 v1) of every half edge or -1; sides that are one point
  SplineFace(const Model &m, int f, double tol, bool box);
  double lo(int d) const { return d ? (*S.kv)[S.pv] : (*S.ku)[S.pu]; } double hi(int d) const { return d ? (*S.kv)[S.nv] : (*S.ku)[S.nu]; }
  CutRule rule(const std::vector<double> &u, const std::vector<double> &v, int degree, double tol, bool points) const;
  std::vector<double> crossings(int use, int d, double g) const;      // fractions of the edge where it crosses the line u or v = g
  // An approximated surface keeps the chart of the exact one: places are found there and mapped linearly.
  struct Fitted { int si = -1; bool swap = false; double lo[2], hi[2]; std::vector<std::array<D8, 2>> dlo, dhi; V2 from(const V2 &q) const { const double a = (q.u - lo[0]) / (hi[0] - lo[0]), b = (q.v - lo[1]) / (hi[1] - lo[1]); return swap ? V2{b, a} : V2{a, b}; } V2 to(const V2 &q) const { return {lo[0] + (hi[0] - lo[0]) * (swap ? q.v : q.u), lo[1] + (hi[1] - lo[1]) * (swap ? q.u : q.v)}; } } base;
 private:
  bool outline(double size); void rates(); };
void compress(CutRule &R, const std::vector<double> &u, const std::vector<double> &v, int a, int b, int np);      // the same integrals with fewer points
struct EdgeRule { int n = 0; std::vector<double> f, w, x, t, dw, dx, dt; std::vector<int> interval; struct Side { std::vector<double> uv, nor, con, ang, duv, dnor, dcon, dang; std::vector<int> el; }; std::vector<Side> side; };
struct EdgeSide { const SplineFace *f; int use; std::vector<double> u, v; };
EdgeRule edge_rule(const Model &m, int e, const std::vector<EdgeSide> &s, int n);
const std::vector<std::pair<double, double>> &legendre(int n);      // Gauss points and weights on 0 .. 1
}  // namespace sc
