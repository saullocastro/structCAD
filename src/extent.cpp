// The smallest box around a shape. Model::bbox() is quick and safe, but grows by the sag of every curved edge, in all directions; here the farthest points are looked for on the exact curves and surfaces.
#include "build.hpp"
namespace sc {
namespace {
struct Extent {
  Model &m; BBox b;
  // Largest value of g on [a, c], which holds one maximum: parabolas through the three best places, golden sections where they do not help (Brent). The value is stationary there: 1e-8 in the place is rounding in the value.
  template <class G> static double top(G g, double a, double c) {
    const double r = 0.3819660112501051; double x = a + r * (c - a), w = x, v = x, fx = g(x), fw = fx, fv = fx, d = 0, before = 0;
    for (int i = 0; i < 60; i++) { const double m = 0.5 * (a + c), tl = 5e-9; if (std::fabs(x - m) <= 2 * tl - 0.5 * (c - a)) break; bool golden = true;
      if (std::fabs(before) > tl) { const double p1 = (x - w) * (fx - fv), p2 = (x - v) * (fx - fw); double p = (x - v) * p2 - (x - w) * p1, q = 2 * (p2 - p1); if (q > 0) p = -p; q = std::fabs(q); const double last = before; before = d; if (std::fabs(p) < std::fabs(0.5 * q * last) && p > q * (a - x) && p < q * (c - x)) { d = p / q; const double u = x + d; if (u - a < 2 * tl || c - u < 2 * tl) d = x < m ? tl : -tl; golden = false; } }
      if (golden) { before = x < m ? c - x : a - x; d = r * before; }
      const double u = std::fabs(d) >= tl ? x + d : x + (d > 0 ? tl : -tl), fu = g(u);
      if (fu >= fx) { (u >= x ? a : c) = x; v = w; fv = fw; w = x; fw = fx; x = u; fx = fu; } else { (u < x ? a : c) = u; if (fu >= fw || w == x) { v = w; fv = fw; w = u; fw = fu; } else if (fu >= fv || v == x || v == w) { v = u; fv = fu; } } }
    return fx; }
  double &side(int k, int s) { return s > 0 ? b.hi[k] : b.lo[k]; }
  void reach(int k, int s, double v) { double &q = side(k, s); q = s > 0 ? std::max(q, s * v) : std::min(q, s * v); }
  // Splines stay inside the hull of their control points, and planes across an axis at one place: a side that these do not pass needs no search. Without this every corner of an edge level with an axis would be tried.
  static BBox hull(const std::vector<V3> &P) { BBox h; for (auto &x : P) h.add(x); return h; }
  static BBox hull(const Surf<double> &S) {
    if (S.type == ST::Nurbs && !S.hasoff) return hull(S.cp); BBox h; h.lo = V3(-1e300, -1e300, -1e300); h.hi = h.lo * -1.; if (S.type == ST::Plane) for (int k = 0; k < 3; k++) if (S.ex[k] == 0 && S.ey[k] == 0) h.lo[k] = h.hi[k] = S.o[k]; return h; }
  // of a whole ellipse, wider by the rounding of its points, but not across an axis at one place: there every point has the same value
  static BBox hull(const Curve<double> &c) { BBox h; for (int k = 0; k < 3; k++) { const double p = std::fabs(c.a * c.ex[k]), q = std::fabs(c.b * c.ey[k]), r = p == 0 && q == 0 ? 0 : std::hypot(p, q) + 1e-14 * (std::fabs(c.o[k]) + p + q); h.lo[k] = c.o[k] - r; h.hi[k] = c.o[k] + r; } return h; }
  bool beyond(const BBox &h, int k, int s) { return s > 0 ? h.hi[k] > b.hi[k] : h.lo[k] < b.lo[k]; }
  void edge(int e) {
    const Edge &E = m.E[e]; const size_t n = E.poly.size(); if (n < 3 && E.sag == 0) return; std::vector<BBox> H; if (E.curve >= 0) { const auto &c = m.ev().curve(E.curve); if (c.type == CT::Nurbs) H.push_back(hull(c.cp)); if (c.type == CT::Ellipse) H.push_back(hull(c)); } else for (int i : {E.s1, E.s2}) H.push_back(hull(m.ev().surf(i)));
    for (int k = 0; k < 3; k++) for (int s : {-1, 1}) if (std::all_of(H.begin(), H.end(), [&](const BBox &h) { return beyond(h, k, s); })) for (size_t i = 0; i < n; i++) { const double v = s * E.poly[i][k]; if (v + 2 * E.sag <= s * side(k, s) || (i && s * E.poly[i - 1][k] > v) || (i + 1 < n && s * E.poly[i + 1][k] > v)) continue;
      if ((i == 0 || i + 1 == n) && (i ? -s : s) * m.etangent(e, i ? 1 : 0)[k] < 0) continue;      // it falls from its end, which is counted already
      reach(k, s, top([&](double f) { return s * m.epoint(e, f)[k]; }, i ? double(E.pf[i - 1]) : 0., i + 1 < n ? double(E.pf[i + 1]) : 1.)); } }
  // Newton's method on a spline surface from the highest corners of its triangles
  void spline(int f) {
    const auto &S = m.ev().surf(m.F[f].surf); const Facets &q = m.facets(f); const size_t n = q.x.size(); const BBox H = hull(S);
    for (int k = 0; k < 3; k++) for (int s : {-1, 1}) if (beyond(H, k, s)) { std::vector<char> low(n, 0); for (auto &t : q.t) for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (s * q.x[t[i]][k] < s * q.x[t[j]][k]) low[t[i]] = 1;
      for (size_t i = 0; i < n; i++) { if (low[i] || s * q.x[i][k] + 2 * q.dev <= s * side(k, s)) continue; const double du = 1e-4 * (S.u1 - S.u0), dv = 1e-4 * (S.v1 - S.v0); auto at = [&](const V2 &c) { return S.eval<double>(c.u, c.v); };
        // climb from the corner; inside: every step stays on the face, else only the last place is compared with the outline, which takes longer than the steps
        auto climb = [&](bool inside, V2 &c) { c = q.uv[i]; double v = s * q.x[i][k];
          for (int it = 0; it < 30; it++) { V3 X, Su, Sv; S.d1(c.u, c.v, X, Su, Sv); const double a = s * Su[k], d = s * Sv[k], hu = c.u + du > S.u1 ? -du : du, hv = c.v + dv > S.v1 ? -dv : dv; V3 Y, Pu, Pv, Qu, Qv; S.d1(c.u + hu, c.v, Y, Pu, Pv); S.d1(c.u, c.v + hv, Y, Qu, Qv);
            const double A = s * (Pu[k] - Su[k]) / hu, C = s * (Qv[k] - Sv[k]) / hv, B = 0.5 * s * ((Pv[k] - Sv[k]) / hu + (Qu[k] - Su[k]) / hv), D = A * C - B * B; double x = D > 0 && A < 0 ? -(C * a - B * d) / D : a * 1e-2 * (S.u1 - S.u0) / (std::fabs(a) + 1e-300), y = D > 0 && A < 0 ? -(A * d - B * a) / D : d * 1e-2 * (S.v1 - S.v0) / (std::fabs(d) + 1e-300);
            bool up = false; for (int h = 0; h < 30 && !up; h++, x *= 0.5, y *= 0.5) { const V2 z{std::min(std::max(c.u + x, S.u0), S.u1), std::min(std::max(c.v + y, S.v0), S.v1)}; const V3 Z = at(z); if (s * Z[k] > v && !(inside && m.locate(f, Z, z, 0) < 0)) c = z, v = s * Z[k], up = true; } if (!up) break; }
          return v; };
        V2 c; double v = climb(false, c); if (v - s * side(k, s) <= 1e-15 * std::max(std::fabs(b.lo[k]), std::fabs(b.hi[k]))) continue;      /* the top of an edge once more, with other rounding */
        if (m.locate(f, at(c), c, 0) < 0) v = climb(true, c);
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
