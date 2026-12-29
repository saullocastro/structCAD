// Points of an edge at a fraction of its arc length, as expressions: the place on the edge does not depend on how the edge is parametrised or
// approximated, so shapes built on it are the same in a rebuild and have exact derivatives.
#pragma once
#include <functional>
#include <map>
#include "build.hpp"
namespace sc {
// Weights of the n + 1 values at the Chebyshev points -cos(pi j / n) for the interpolating polynomial at x: order 0 value, 1 .. 3 derivatives, -1 integral from -1
std::vector<double> cheb_row(int n, double x, int order);
double cheb_point(int n, int j);
struct Arclen {
  Model &m; int e; bool rev; double L = 0; E3 A, B;            // length now; ends in the direction of travel
  std::vector<double> breaks;                                 // fractions where the edge is less than five times differentiable
  Arclen(Model &m, int edge, bool rev, bool fine = false);      // fine: pieces are halved until the speed is as exact as the points, so that lengths within the edge are, too
  E3 at(const Expr &s, E3 *T = nullptr, E3 *K = nullptr) const;      // s in 0 .. 1; unit tangent; curvature vector
  V3 now(double s, V3 *T = nullptr, V3 *K = nullptr) const;      // the same as numbers, fast
  Expr length() const { return total; }
  // The place at a length l from the start, and the length at the point of the edge nearest to P. at() is a series about the design of now, for shapes that a rebuild makes
  // again; these repeat Newton's method in the expression, so that they also hold for other values of the parameters, as long as the place stays on the edge.
  E3 along(const Expr &l, E3 *T) const;
  Expr foot(const E3 &P, double s) const;                     // s: from nearest()
  double nearest(const V3 &P, double &dist) const;            // arc length fraction, as a number
  double fraction(double f) const;                            // arc length fraction of a fraction of the edge, both in the direction of travel
 private:
  static constexpr int n = 16; enum { Line, Arc, Any } kind = Any; Expr total;
  Curve<Expr> c; Expr a0, a1;                                 // circle and its angles
  struct Piece { double f0, f1, s0, s1; std::vector<E3> x; std::vector<Expr> v; Expr before; std::vector<double> f, cv; std::vector<V3> cx; }; std::vector<Piece> P;      // values at Chebyshev points, speeds there; coefficients of both
  const Piece &place(double s, double &x) const;
  std::vector<double> rough_;      // fractions where the edge is less than five times differentiable, with both ends
  struct Series { std::vector<E3> x, d; std::vector<Expr> v, s; double a = 0, b = 1; }; mutable std::map<long, Series> series_; const Series &series(const Piece &q) const;      // Chebyshev coefficients of points, derivatives, speeds and lengths, as functions of a + b x
  double err = 0; bool fine = false; void sample(double f0, double f1, int depth); void piece(Piece &q, bool isect) const; };
// Unit normal of a surface at a point X on it, and the normal curvature there: II(D) = n . (second derivative of a curve in the surface with tangent D)
struct SurfAt { E3 n; std::function<Expr(const E3 &)> II; };
SurfAt surface_at(Model &m, int surf, const E3 &X, const V2 *guess, bool curvature);
int parting(Model &m, const std::vector<std::pair<E3, E3>> &v, int &param);      // unit vectors that agree now: the first pair that does not for other values of a parameter, or -1
struct Scratch { Model &m; size_t n; explicit Scratch(Model &m_) : m(m_), n(m_.g.n.size()) {}      // expressions made in its life are dropped: for trials
  void keep() { n = (size_t)-1; }
  ~Scratch() { if (n == (size_t)-1) return; m.g.cut(n); if (m.ev_ && m.ev_->x.size() > n) m.ev_->x.resize(n); } };
}  // namespace sc
