// The smallest box around a shape. Model::bbox() is quick and safe, but grows by the sag of every curved edge, in all directions; here the farthest points are looked for on the exact curves and surfaces.
#include "build.hpp"
namespace sc {
namespace {
struct Extent {
  Model &m; BBox b;
  // largest value of g on [a, c]: golden section, enough for rounding as the value is stationary there
  template <class G> static double top(G g, double a, double c) {
    const double r = 0.6180339887498949; double x = c - r * (c - a), y = a + r * (c - a), p = g(x), q = g(y); for (int i = 0; i < 44 && c - a > 1e-9; i++) if (p > q) { c = y; y = x; q = p; x = c - r * (c - a); p = g(x); } else { a = x; x = y; p = q; y = a + r * (c - a); q = g(y); } return std::max(p, q); }
  double &side(int k, int s) { return s > 0 ? b.hi[k] : b.lo[k]; }
  void reach(int k, int s, double v) { double &q = side(k, s); q = s > 0 ? std::max(q, s * v) : std::min(q, s * v); }
  void edge(int e) {
    const Edge &E = m.E[e]; const size_t n = E.poly.size(); if (n < 3 && E.sag == 0) return;
    for (int k = 0; k < 3; k++) for (int s : {-1, 1}) for (size_t i = 0; i < n; i++) { const double v = s * E.poly[i][k]; if (v + 2 * E.sag <= s * side(k, s) || (i && s * E.poly[i - 1][k] > v) || (i + 1 < n && s * E.poly[i + 1][k] > v)) continue;
      reach(k, s, top([&](double f) { return s * m.epoint(e, f)[k]; }, i ? double(E.pf[i - 1]) : 0., i + 1 < n ? double(E.pf[i + 1]) : 1.)); } }
  // Newton's method on a spline surface from the highest corners of its triangles
  void spline(int f) {
    const auto &S = m.ev().surf(m.F[f].surf); const Facets &q = m.facets(f); const size_t n = q.x.size();
    for (int k = 0; k < 3; k++) for (int s : {-1, 1}) { std::vector<char> low(n, 0); for (auto &t : q.t) for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (s * q.x[t[i]][k] < s * q.x[t[j]][k]) low[t[i]] = 1;
      for (size_t i = 0; i < n; i++) { if (low[i] || s * q.x[i][k] + 2 * q.dev <= s * side(k, s)) continue; V2 c = q.uv[i]; double v = s * q.x[i][k]; const double du = 1e-4 * (S.u1 - S.u0), dv = 1e-4 * (S.v1 - S.v0); auto g = [&](double a, double d) { return s * S.eval<double>(std::min(std::max(a, S.u0), S.u1), std::min(std::max(d, S.v0), S.v1))[k]; };
        for (int it = 0; it < 30; it++) { V3 X, Su, Sv; S.d1(c.u, c.v, X, Su, Sv); const double a = s * Su[k], d = s * Sv[k]; V3 Y, Pu, Pv, Qu, Qv; S.d1(c.u + (c.u + du > S.u1 ? -du : du), c.v, Y, Pu, Pv); S.d1(c.u, c.v + (c.v + dv > S.v1 ? -dv : dv), Y, Qu, Qv); const double hu = c.u + du > S.u1 ? -du : du, hv = c.v + dv > S.v1 ? -dv : dv;
          const double A = s * (Pu[k] - Su[k]) / hu, C = s * (Qv[k] - Sv[k]) / hv, B = 0.5 * s * ((Pv[k] - Sv[k]) / hu + (Qu[k] - Su[k]) / hv), D = A * C - B * B; double x = D > 0 && A < 0 ? -(C * a - B * d) / D : a * 1e-2 * (S.u1 - S.u0) / (std::fabs(a) + 1e-300), y = D > 0 && A < 0 ? -(A * d - B * a) / D : d * 1e-2 * (S.v1 - S.v0) / (std::fabs(d) + 1e-300);
          bool up = false; for (int h = 0; h < 30 && !up; h++, x *= 0.5, y *= 0.5) { V2 z{std::min(std::max(c.u + x, S.u0), S.u1), std::min(std::max(c.v + y, S.v0), S.v1)}; const double w = g(z.u, z.v); if (w > v) { if (m.locate(f, S.eval<double>(z.u, z.v), z, 0) < 0) continue; c = z; v = w; up = true; } } if (!up) break; }
        reach(k, s, v); } } }
  Extent(Model &m_, const Body &body) : m(m_) {
    std::vector<int> f, e, v; collect(m, body, f, e, v); for (int i : v) b.add(m.V[i].x); for (int i : e) for (auto &x : m.E[i].poly) b.add(x);
    for (int i : e) edge(i);
    for (int i : f) { const auto &S = m.ev().surf(m.F[i].surf); if (S.type == ST::Nurbs) spline(i); else if (S.type == ST::Apex) point(i, S.o); else if (S.type == ST::Sphere || S.type == ST::Torus) for (int k = 0; k < 3; k++) { V3 d; d[k] = 1; if (S.type == ST::Sphere) { point(i, S.o + d * S.a); point(i, S.o - d * S.a); continue; }
      const double z = dot(d, S.ez); const V3 r = d - S.ez * z; const double q = norm(r); if (q < 1e-9) continue; for (double g : {-1., 1.}) for (double h : {-1., 1.}) point(i, S.o + r * (g * S.a / q) + d * (h * S.b)); } } }      // a whole circle of a level torus ends at the outline, or passes through it
  void point(int f, const V3 &X) {
    bool in = true; for (int k = 0; k < 3; k++) in = in && X[k] >= b.lo[k] && X[k] <= b.hi[k]; if (in) return;
    const auto &S = m.ev().surf(m.F[f].surf); const V2 c = project(S, X); if (norm(S.eval<double>(c.u, c.v) - X) < 1e-9 * (std::fabs(S.a) + std::fabs(S.b)) + 1e-300 && m.locate(f, X, c, 0) >= 0) b.add(X); }
};
}  // namespace
BBox extent(Model &m, const Body &b) { return Extent(m, b).b; }
}  // namespace sc
