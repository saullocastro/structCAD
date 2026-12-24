// Hidden lines: exact visible and hidden parts of the edges and outlines of shapes in a parallel or central projection.
// Curves of a drawing are the edges and the outlines, where the line of sight touches a curved face. Whether a point of such a curve is visible can
// change only where another curve passes in front of it, at its ends, and where the line of sight touches a face next to it. All these places are
// found on the exact geometry; between two of them one ray decides.
#include "hlr.hpp"
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <map>
#include <set>
#include "distance.hpp"
#include "pyconv.hpp"
namespace sc {
namespace {
// ------------------------------------------------------------------------------------------------ projection
// Point in the drawing: x, y and the height z towards the eye. o: origin, x, y: axes of the drawing, w: towards the eye, f: distance of the eye from the plane
template <class P> struct View {
  Vec3<P> o, x, y, w; P f; bool eye = false;
  Vec3<P> at(const Vec3<P> &X) const { const Vec3<P> r = X - o; const P a = dot(r, x), b = dot(r, y), z = dot(r, w); if (!eye) return {a, b, z}; const P s = f / (f - z); return {a * s, b * s, z}; }
  Vec3<P> to_eye(const Vec3<P> &X) const { return eye ? o + w * f - X : w; }      // not a unit vector for an eye
  Vec3<P> along(const Vec3<P> &X, const Vec3<P> &T) const {      // derivative of at(X) for dX = T
    const P a = dot(T, x), b = dot(T, y), z = dot(T, w); if (!eye) return {a, b, z}; const Vec3<P> r = X - o; const P s = f / (f - dot(r, w)), q = s * s * z / f; return {a * s + dot(r, x) * q, b * s + dot(r, y) * q, z}; }
};
struct Sight { E3 dir, up, o; Expr f; bool eye; };
template <class P, class M34, class F> View<P> look(const Sight &s, const M34 &M, const F &g) {      // in the coordinates of a part with the placement M
  const Vec3<P> d = g(s.dir), u = g(s.up), q = g(s.o); View<P> v; const Vec3<P> w = -unit(d), x = unit(cross(u, w)), y = cross(w, x);
  auto back = [&](const Vec3<P> &a) { Vec3<P> r; for (int j = 0; j < 3; j++) r[j] = a.x * P(M[0][j]) + a.y * P(M[1][j]) + a.z * P(M[2][j]); return r; };
  v.w = back(w); v.x = back(x); v.y = back(y); v.o = back(q - Vec3<P>(V3(M[0][3], M[1][3], M[2][3]))); v.eye = s.eye; v.f = s.eye ? g(s.f) : P(0.0); return v; }
inline double len(const V3 &a) { return std::hypot(a.x, a.y); }      // in the drawing
inline double crs(const V3 &a, const V3 &b) { return a.x * b.y - a.y * b.x; }
inline double ip(const V3 &a, const V3 &b) { return a.x * b.x + a.y * b.y; }

// ------------------------------------------------------------------------------------------------ surfaces with the derivatives of their normals
template <class P> struct Bend { Vec3<P> X, u, v, n, nu, nv; };      // point, tangents, unit normal of the chart and its derivatives, at a fixed place of the chart
template <class P> Bend<P> bend(const Surf<P> &S, const V2 &c) {
  Bend<P> b; if (S.type != ST::Nurbs) { S.d1(P(c.u), P(c.v), b.X, b.u, b.v); const double side = dot(cross(val(S.ex), val(S.ey)), val(S.ez)) > 0 ? 1 : -1; const P sg(side);
    switch (S.type) {
      case ST::Plane: b.n = unit(cross(S.ex, S.ey)); return b;
      case ST::Cone: { const double cu = std::cos(c.u), su = std::sin(c.u); const P q = (val(S.a) + val(S.b) * c.v < 0 ? -sg : sg) / sqrt(P(1.0) + S.b * S.b); b.n = (S.ex * P(cu) + S.ey * P(su) - S.ez * S.b) * q; b.nu = (S.ey * P(cu) - S.ex * P(su)) * q; return b; }
      case ST::Apex: { const double s2 = c.u * c.u + c.v * c.v; const P sa = sin(S.a), ca = cos(S.a), th = P(std::atan2(c.v, c.u)) / sa, ct = cos(th), st = sin(th); const Vec3<P> e = S.ex * ct + S.ey * st, g = (S.ey * ct - S.ex * st) * (ca * sg / (sa * P(s2 > 0 ? s2 : 1.0))); b.n = (e * ca - S.ez * sa) * sg; b.nu = g * P(-c.v); b.nv = g * P(c.u); return b; }
      case ST::Sphere: { const P q = sg / S.a; b.n = (b.X - S.o) * q; b.nu = b.u * q; b.nv = b.v * q; return b; }
      case ST::Torus: { const double cu = std::cos(c.u), su = std::sin(c.u), cv = std::cos(c.v), sv = std::sin(c.v); const Vec3<P> e = S.ex * P(cu) + S.ey * P(su); b.n = (e * P(cv) + S.ez * P(sv)) * sg; b.nu = (S.ey * P(cu) - S.ex * P(su)) * (P(cv) * sg); b.nv = (S.ez * P(cv) - e * P(sv)) * sg; return b; }
      default: break; } }
  Vec3<P> A[3][3]; S.derivs(c.u, c.v, 2, A); b.X = A[0][0]; b.u = A[1][0]; b.v = A[0][1]; const Vec3<P> k = cross(b.u, b.v); const double l = norm(val(k));
  if (!(l > 1e-12 * norm(val(b.u)) * norm(val(b.v))) || !(l > 0)) { b.n = Vec3<P>(S.normal(P(c.u), P(c.v))); return b; }      // pole: the limit
  const P g = P(1.0) / norm(k); b.n = k * g; auto dn = [&](const Vec3<P> &e) { return (e - b.n * dot(b.n, e)) * g; }; b.nu = dn(cross(A[2][0], b.v) + cross(b.u, A[1][1])); b.nv = dn(cross(A[1][1], b.v) + cross(b.u, A[0][2]));
  if (S.hasoff) { b.X = b.X + b.n * S.off; b.u = b.u + b.nu * S.off; b.v = b.v + b.nv * S.off; } return b; }
template <class P> void in_chart(const Bend<P> &b, const Vec3<P> &T, P &p, P &q) { const P E = dot(b.u, b.u), F = dot(b.u, b.v), G = dot(b.v, b.v), a = dot(b.u, T), c = dot(b.v, T), D = P(1.0) / (E * G - F * F); p = (a * G - c * F) * D; q = (c * E - a * F) * D; }      // T = p u + q v
// Normal curvature along the line of sight, up to its sign: zero where the outline ends in a cusp of the drawing. Its derivative along a direction of the chart
// comes from third derivatives of the surface.
template <class P> P along_sight(const Bend<P> &b, const Vec3<P> &W) { P p, q; in_chart(b, W, p, q); return dot(b.nu, W) * p + dot(b.nv, W) * q; }
double along_sight_d(const Surf<double> &S, const View<double> &V, const V2 &c, const V2 &d) {
  using U = Jet<double, 1>; using A = Jet<U, 2>; using B = Jet<A, 2>; B u, v; u.v = A(U(c.u), 0); u.v.v.d[0] = d.u; u.d[0] = A(1.0); v.v = A(U(c.v), 1); v.v.v.d[0] = d.v; v.d[1] = A(1.0); const auto r = S.eval<B>(u, v);
  auto pick = [&](auto f) { return Vec3<U>(f(r.x), f(r.y), f(r.z)); }; Bend<U> b; b.X = pick([](const B &x) { return x.v.v; }); b.u = pick([](const B &x) { return x.d[0].v; }); b.v = pick([](const B &x) { return x.d[1].v; });
  const Vec3<U> uu = pick([](const B &x) { return x.d[0].d[0]; }), uv = pick([](const B &x) { return x.d[0].d[1]; }), vv = pick([](const B &x) { return x.d[1].d[1]; }), k = cross(b.u, b.v); const U g = U(1.0) / norm(k); b.n = k * g;
  if (dot(val(b.n), S.normal(c.u, c.v)) < 0) b.n = -b.n; const double sg = dot(val(b.n), val(k)) < 0 ? -1 : 1; auto dn = [&](const Vec3<U> &e) { return (e - b.n * dot(b.n, e)) * (g * U(sg)); }; b.nu = dn(cross(uu, b.v) + cross(b.u, uv)); b.nv = dn(cross(uv, b.v) + cross(b.u, vv));
  const Vec3<U> W = V.eye ? Vec3<U>(V.to_eye(V3())) - b.X : Vec3<U>(V.w); return along_sight(b, W).d[0]; }

// ------------------------------------------------------------------------------------------------ outlines in the chart
// n . W as a polynomial in Bernstein form over a patch: the signs of its coefficients prove where no outline is and where it is one simple arc.
struct Pol { int m = 0, n = 0; std::vector<double> c; double &at(int i, int j) { return c[i * (n + 1) + j]; } double at(int i, int j) const { return c[i * (n + 1) + j]; } Pol() {} Pol(int m_, int n_) : m(m_), n(n_), c((m_ + 1) * (n_ + 1), 0.0) {} };
double choose(int n, int k) { double r = 1; for (int i = 1; i <= k; i++) r = r * (n - k + i) / i; return r; }
Pol scaled(Pol a, bool up) { std::vector<double> x, y; for (int i = 0; i <= a.m; i++) x.push_back(choose(a.m, i)); for (int j = 0; j <= a.n; j++) y.push_back(choose(a.n, j)); for (int i = 0; i <= a.m; i++) for (int j = 0; j <= a.n; j++) { const double b = x[i] * y[j]; a.at(i, j) *= up ? b : 1 / b; } return a; }
void add_product(Pol &r, const Pol &a, const Pol &b, double f) { for (int i = 0; i <= a.m; i++) for (int j = 0; j <= a.n; j++) { const double x = f * a.at(i, j); if (x != 0) for (int k = 0; k <= b.m; k++) for (int l = 0; l <= b.n; l++) r.at(i + k, j + l) += x * b.at(k, l); } }      // of scaled coefficients
Pol slope(const Pol &a, bool u) { if ((u ? a.m : a.n) == 0) return Pol(0, 0); Pol r(a.m - u, a.n - !u); for (int i = 0; i <= r.m; i++) for (int j = 0; j <= r.n; j++) r.at(i, j) = u ? a.m * (a.at(i + 1, j) - a.at(i, j)) : a.n * (a.at(i, j + 1) - a.at(i, j)); return r; }
void halve(const Pol &p, bool u, double s, Pol &a, Pol &b) { a = b = p; const int d = u ? p.m : p.n, o = u ? p.n : p.m; for (int k = 0; k <= o; k++) { double w[64]; for (int i = 0; i <= d; i++) w[i] = u ? p.at(i, k) : p.at(k, i); for (int r = 0; r <= d; r++) { (u ? a.at(r, k) : a.at(k, r)) = w[0]; (u ? b.at(d - r, k) : b.at(k, d - r)) = w[d - r]; for (int i = 0; i < d - r; i++) w[i] = (1 - s) * w[i] + s * w[i + 1]; } } }
double line_value(const std::vector<double> &c, double s) { double w[64]; const int d = (int)c.size() - 1; std::copy(c.begin(), c.end(), w); for (int r = d; r > 0; r--) for (int i = 0; i < r; i++) w[i] = (1 - s) * w[i] + s * w[i + 1]; return w[0]; }
void line_roots(const std::vector<double> &c, double lo, double hi, int depth, std::vector<double> &out) {      // of a polynomial in one variable; pairs closer than 1e-9 are left out
  int turns = 0; for (size_t i = 1; i < c.size(); i++) turns += (c[i] >= 0) != (c[i - 1] >= 0); if (!turns) return;
  if (turns == 1) { double a = 0, b = 1; const bool up = c[0] < 0; for (int it = 0; it < 54; it++) { const double x = 0.5 * (a + b); ((line_value(c, x) >= 0) == up ? b : a) = x; } out.push_back(lo + (hi - lo) * 0.5 * (a + b)); return; }
  if (depth > 30) return; const double s = 0.4871; Pol p(0, (int)c.size() - 1), a, b; p.c = c; halve(p, false, s, a, b); const double mid = lo + (hi - lo) * s; line_roots(a.c, lo, mid, depth + 1, out); line_roots(b.c, mid, hi, depth + 1, out); }

struct Tracer {                                              // outline curves of one surface as chains of exact points of the chart
  const Surf<double> &S; const View<double> &V; V2 lo, hi; double top = 0;      // window; largest coefficient
  struct Patch { Pol g; V2 a, b; double k = 0, l = 0; int i, j, sign = 0; }; std::vector<Patch> P; std::vector<std::vector<V2>> arcs; std::vector<V2> odd;      // k, l: tan(range / 4) of the angles of a torus; odd: places without a direction
  Tracer(const Surf<double> &s, const View<double> &v, const V2 &a, const V2 &b) : S(s), V(v), lo(a), hi(b) {}
  double g(const V2 &c, V2 *d = nullptr) const { const Bend<double> b = bend(S, c); const V3 W = V.to_eye(b.X); const double q = 1 / norm(W); if (d) *d = {dot(b.nu, W) * q, dot(b.nv, W) * q}; return dot(b.n, W) * q; }
  V2 place(const Patch &p, const V2 &s) const { if (p.k == 0) return {p.a.u + (p.b.u - p.a.u) * s.u, p.a.v + (p.b.v - p.a.v) * s.v}; return {0.5 * (p.a.u + p.b.u) + 2 * std::atan(p.k * (2 * s.u - 1)), 0.5 * (p.a.v + p.b.v) + 2 * std::atan(p.l * (2 * s.v - 1))}; }
  void patches() {
    if (S.type == ST::Torus) {                               // with tan(angle / 4) as coordinates it is a polynomial of degree 2 x 2
      const int nu = std::max(1, (int)std::ceil((hi.u - lo.u) / 1.5)), nv = std::max(1, (int)std::ceil((hi.v - lo.v) / 1.5)); const V3 q = V.eye ? V.to_eye(S.o) : V.w; const double x = dot(q, S.ex), y = dot(q, S.ey), z = dot(q, S.ez), R = V.eye ? S.a : 0, r = V.eye ? S.b : 0;
      for (int i = 0; i < nu; i++) for (int j = 0; j < nv; j++) { Patch p; p.i = i; p.j = j; p.a = {lo.u + (hi.u - lo.u) * i / nu, lo.v + (hi.v - lo.v) * j / nv}; p.b = {lo.u + (hi.u - lo.u) * (i + 1) / nu, lo.v + (hi.v - lo.v) * (j + 1) / nv}; p.k = std::tan((p.b.u - p.a.u) / 4); p.l = std::tan((p.b.v - p.a.v) / 4); p.g = Pol(2, 2); double F[3][3];
          for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) { const V2 c = place(p, {0.5 * a, 0.5 * b}); const double s = p.k * (a - 1), t = p.l * (b - 1); F[a][b] = ((x * std::cos(c.u) + y * std::sin(c.u) - R) * std::cos(c.v) + z * std::sin(c.v) - r) * (1 + s * s) * (1 + t * t); }
          double G[3][3]; for (int a = 0; a < 3; a++) { G[a][0] = F[a][0]; G[a][2] = F[a][2]; G[a][1] = 2 * F[a][1] - 0.5 * (F[a][0] + F[a][2]); } for (int b = 0; b < 3; b++) { p.g.at(0, b) = G[0][b]; p.g.at(2, b) = G[2][b]; p.g.at(1, b) = 2 * G[1][b] - 0.5 * (G[0][b] + G[2][b]); } P.push_back(p); }
      return; }
    { V3 A[3][3]; S.fast((*S.ku)[S.pu], (*S.kv)[S.pv], 0, A); } const Patches &B = *S.bez; const bool general = V.eye && S.hasoff;
    std::vector<std::vector<double>> inv; std::vector<double> at; if (general) { for (int i = 0; i <= 12; i++) at.push_back(0.5 - 0.5 * std::cos(PI * i / 12)); std::vector<std::vector<double>> a(13, std::vector<double>(26, 0.0)); for (int i = 0; i < 13; i++) { for (int j = 0; j < 13; j++) a[i][j] = choose(12, j) * std::pow(at[i], j) * std::pow(1 - at[i], 12 - j); a[i][13 + i] = 1; }
      for (int c = 0; c < 13; c++) { int p = c; for (int r = c + 1; r < 13; r++) if (std::fabs(a[r][c]) > std::fabs(a[p][c])) p = r; std::swap(a[p], a[c]); const double q = 1 / a[c][c]; for (auto &x : a[c]) x *= q; for (int r = 0; r < 13; r++) if (r != c) { const double f = a[r][c]; for (int k = 0; k < 26; k++) a[r][k] -= f * a[c][k]; } } for (auto &r : a) inv.push_back(std::vector<double>(r.begin() + 13, r.end())); }
    for (int i = 0; i < (int)B.U.a.size(); i++) for (int j = 0; j < (int)B.V.a.size(); j++) { Patch p; p.i = i; p.j = j; p.a = {B.U.a[i], B.V.a[j]}; p.b = {B.U.b[i], B.V.b[j]}; if (p.a.u > hi.u || p.b.u < lo.u || p.a.v > hi.v || p.b.v < lo.v) continue;
        if (general) {                                       // an offset seen from a point is no polynomial: degree 12 finds the places, the points come from the surface
          Pol f(12, 12), h(12, 12); for (int a = 0; a <= 12; a++) for (int b = 0; b <= 12; b++) { const Bend<double> q = bend(S, place(p, {at[a], at[b]})); f.at(a, b) = dot(q.n, V.to_eye(q.X)); } p.g = Pol(12, 12); for (int a = 0; a <= 12; a++) for (int b = 0; b <= 12; b++) for (int k = 0; k <= 12; k++) h.at(a, b) += inv[a][k] * f.at(k, b); for (int a = 0; a <= 12; a++) for (int b = 0; b <= 12; b++) for (int k = 0; k <= 12; k++) p.g.at(a, b) += inv[b][k] * h.at(a, k); P.push_back(p); continue; }
        V3 A[3][3]; S.fast(0.5 * (p.a.u + p.b.u), 0.5 * (p.a.v + p.b.v), 0, A); const std::vector<double> &N = B.net[i * B.V.a.size() + j]; const int m = S.pu, n = S.pv; Pol q[3] = {Pol(m, n), Pol(m, n), Pol(m, n)}; const V3 O = A[0][0], E = V.at(O);      // homogeneous coordinates of the drawing, about the middle
        for (int a = 0; a <= m; a++) for (int b = 0; b <= n; b++) { const double *c = &N[4 * (a * (n + 1) + b)]; const V3 r = V3(c[0], c[1], c[2]) - O * c[3]; const double z = dot(r, V.w) + E.z * c[3], h = V.eye ? c[3] - z / V.f : c[3]; q[0].at(a, b) = dot(r, V.x) + dot(O - V.o, V.x) * c[3] - E.x * h; q[1].at(a, b) = dot(r, V.y) + dot(O - V.o, V.y) * c[3] - E.y * h; q[2].at(a, b) = h; }
        Pol s[3], u[3], v[3]; for (int k = 0; k < 3; k++) { s[k] = scaled(q[k], true); u[k] = scaled(slope(q[k], true), true); v[k] = scaled(slope(q[k], false), true); }
        bool even = true; for (double x : q[2].c) even &= std::fabs(x - q[2].c[0]) <= 1e-14 * std::fabs(q[2].c[0]); if (even) { p.g = Pol(2 * m - 1, 2 * n - 1); add_product(p.g, u[0], v[1], 1); add_product(p.g, u[1], v[0], -1); p.g = scaled(p.g, false); P.push_back(p); continue; }
        p.g = Pol(3 * m - 1, 3 * n - 1); for (int k = 0; k < 3; k++) { Pol c(2 * m - 1, 2 * n - 1); add_product(c, u[(k + 1) % 3], v[(k + 2) % 3], 1); add_product(c, u[(k + 2) % 3], v[(k + 1) % 3], -1); add_product(p.g, s[k], c, 1); } p.g = scaled(p.g, false); P.push_back(p); } }
  int sign_of(const Pol &c) const { double a = 1e300, b = -1e300; for (double x : c.c) a = std::min(a, x), b = std::max(b, x); const double e = 1e-9 * top; return b <= e && a >= -e ? 0 : a >= -e ? 1 : b <= e ? -1 : 2; }
  V2 solve(const Patch &p, V2 a, V2 b, bool alongv) const {  // on the segment a b of the patch, where n . W changes its sign
    double s = alongv ? a.v : a.u, t = alongv ? b.v : b.u; auto q = [&](double x) { return place(p, alongv ? V2{a.u, x} : V2{x, a.v}); }; double fs = g(q(s)), ft = g(q(t)); if ((fs > 0) == (ft > 0)) return q(std::fabs(fs) < std::fabs(ft) ? s : t);
    for (int it = 0; it < 80 && std::fabs(t - s) > 1e-15; it++) { double x = it % 3 == 2 ? 0.5 * (s + t) : s - fs * (t - s) / (ft - fs); if (!(x > std::min(s, t) && x < std::max(s, t))) x = 0.5 * (s + t); const double f = g(q(x)); if (f == 0) return q(x); if ((f > 0) == (fs > 0)) { s = x; fs = f; } else { t = x; ft = f; } } return q(std::fabs(fs) < std::fabs(ft) ? s : t); }
  void cell(const Patch &p, const Pol &c, V2 a, V2 b, int depth, int &room) {
    const int sg = sign_of(c); if (sg != 2) return; double size = 0; for (double x : c.c) size = std::max(size, std::fabs(x));
    if (size < 1e-8 * top || depth > 40 || --room < 0) { odd.push_back(place(p, (a + b) * 0.5)); return; }
    const Pol gu = slope(c, true), gv = slope(c, false); auto range = [](const Pol &q, double &least, double &most) { double l = 1e300, h = -1e300; for (double x : q.c) l = std::min(l, x), h = std::max(h, x); most = std::max(std::fabs(l), std::fabs(h)); least = l > 0 ? l : h < 0 ? -h : 0; }; double lu, mu, lv, mv; range(gu, lu, mu); range(gv, lv, mv);
    if ((lv > 0 && mu <= 3 * lv) || (lu > 0 && mv <= 3 * lu)) {      // a graph over u (or v): its ends are on the border of the cell
      const bool over = lv > 0 && mu <= 3 * lv; std::vector<double> A, B, x{0, 1}; const int d = over ? c.m : c.n; for (int i = 0; i <= d; i++) { A.push_back(over ? c.at(i, 0) : c.at(0, i)); B.push_back(over ? c.at(i, c.n) : c.at(c.m, i)); } line_roots(A, 0, 1, 0, x); line_roots(B, 0, 1, 0, x); std::sort(x.begin(), x.end());
      for (size_t i = 0; i + 1 < x.size(); i++) { const double m = 0.5 * (x[i] + x[i + 1]); if ((line_value(A, m) >= 0) == (line_value(B, m) >= 0)) continue; std::vector<V2> z; const int n = 4; for (int k = 0; k <= n; k++) { const double t = x[i] + (x[i + 1] - x[i]) * k / n; z.push_back(over ? solve(p, {a.u + (b.u - a.u) * t, a.v}, {a.u + (b.u - a.u) * t, b.v}, true) : solve(p, {a.u, a.v + (b.v - a.v) * t}, {b.u, a.v + (b.v - a.v) * t}, false)); } arcs.push_back(z); }
      return; }
    const double s = 0.4871; Pol q[2], r[2]; const V2 m = a + V2{(b.u - a.u) * s, (b.v - a.v) * s}; const bool du = mu > 0.05 * mv, dv = mv > 0.05 * mu;      // not in the middle, where symmetric shapes have their outlines
    if (du) halve(c, true, s, q[0], q[1]); else q[0] = c; for (int i = 0; i <= (int)du; i++) { const double u0 = i ? m.u : a.u, u1 = du && !i ? m.u : b.u; if (dv) { halve(q[i], false, s, r[0], r[1]); cell(p, r[0], {u0, a.v}, {u1, m.v}, depth + 1, room); cell(p, r[1], {u0, m.v}, {u1, b.v}, depth + 1, room); } else cell(p, q[i], {u0, a.v}, {u1, b.v}, depth + 1, room); } }
  std::vector<std::vector<V2>> run() {
    patches(); for (auto &p : P) for (double x : p.g.c) top = std::max(top, std::fabs(x)); double seen = 0; for (int i = 1; i < 6; i++) for (int j = 1; j < 6; j++) seen = std::max(seen, std::fabs(g({lo.u + (hi.u - lo.u) * i / 6.1, lo.v + (hi.v - lo.v) * j / 6.1}))); if (!(seen > 1e-9) || !(top > 0)) return {};      // seen along its whole length
    std::map<std::pair<int, int>, int> at; for (size_t i = 0; i < P.size(); i++) { P[i].sign = sign_of(P[i].g); at[{P[i].i, P[i].j}] = (int)i; int room = 4000; if (P[i].sign == 2) cell(P[i], P[i].g, {0, 0}, {1, 1}, 0, room); }
    for (auto &p : P) for (int k = 0; k < 2; k++) { auto it = at.find({p.i + (k == 0), p.j + (k == 1)}); if (it == at.end()) continue; const Patch &q = P[it->second]; if (p.sign == 2 || q.sign == 2 || p.sign == q.sign) continue;      // an outline exactly between two patches
        bool zero = true; for (int i = 0; i <= (k ? p.g.m : p.g.n) && zero; i++) zero = std::fabs(k ? p.g.at(i, p.g.n) : p.g.at(p.g.m, i)) < 1e-9 * top; if (!zero) continue; std::vector<V2> z; for (int i = 0; i <= 4; i++) z.push_back(place(p, k ? V2{0.25 * i, 1} : V2{1, 0.25 * i})); arcs.push_back(z); }
    return chains(); }
  std::vector<std::vector<V2>> chains() {
    const double su = 1 / (hi.u - lo.u), sv = 1 / (hi.v - lo.v); auto gap = [&](const V2 &a, const V2 &b) { return std::hypot((a.u - b.u) * su, (a.v - b.v) * sv); };
    std::vector<V2> knots; for (V2 c : odd) { bool ok = false; for (int it = 0; it < 30; it++) { const double hu = 1e-5 / su, hv = 1e-5 / sv; V2 d, a, b, e, f; g(c, &d); g({c.u + hu, c.v}, &a); g({c.u - hu, c.v}, &b); g({c.u, c.v + hv}, &e); g({c.u, c.v - hv}, &f); const double A = (a.u - b.u) / (2 * hu), B = 0.5 * ((e.u - f.u) / (2 * hv) + (a.v - b.v) / (2 * hu)), C = (e.v - f.v) / (2 * hv), D = A * C - B * B; if (!(std::fabs(D) > 1e-12 * (A * A * sv * sv / su / su + C * C * su * su / sv / sv + B * B))) break; const V2 s{-(d.u * C - d.v * B) / D, -(d.v * A - d.u * B) / D}; if (std::hypot(s.u * su, s.v * sv) > 0.01) break; c = c + s; if (std::hypot(s.u * su, s.v * sv) < 1e-12) { ok = std::fabs(g(c)) < 1e-9; break; } }
      if (ok) { bool old = false; for (auto &k : knots) old |= gap(k, c) < 1e-7; if (!old) knots.push_back(c); } }      // where outlines cross: the gradient vanishes
    std::vector<std::vector<V2>> A; for (auto &a : arcs) { double L = 0; for (size_t i = 0; i + 1 < a.size(); i++) L += gap(a[i], a[i + 1]); if (L > 1e-9) A.push_back(a); }
    for (auto &a : A) for (int e = 0; e < 2; e++) for (auto &k : knots) { V2 &z = e ? a.back() : a[0]; const double d = gap(z, k); if (d < 2e-3 && d > 0 && [&]() { for (auto &b : A) if (&b != &a && (gap(b[0], z) < 1e-8 || gap(b.back(), z) < 1e-8)) return false; return true; }()) { if (e) a.push_back(k); else a.insert(a.begin(), k); break; } }
    // ends that lie together, nearest first; at a crossing the arcs stay apart
    const int n = (int)A.size(); std::vector<int> to(2 * n, -1); auto end = [&](int i) { return i % 2 ? A[i / 2].back() : A[i / 2][0]; }; std::map<std::pair<long, long>, std::vector<int>> grid; const double w = 1e-6; auto key = [&](const V2 &c) { return std::make_pair((long)std::floor((c.u - lo.u) * su / w), (long)std::floor((c.v - lo.v) * sv / w)); }; for (int i = 0; i < 2 * n; i++) grid[key(end(i))].push_back(i);
    std::vector<std::tuple<double, int, int>> near; for (int i = 0; i < 2 * n; i++) { bool knot = false; for (auto &k : knots) knot |= gap(k, end(i)) < 1e-7; if (knot) continue; const auto k = key(end(i)); for (int x = -1; x < 2; x++) for (int y = -1; y < 2; y++) { auto it = grid.find({k.first + x, k.second + y}); if (it != grid.end()) for (int j : it->second) if (j > i && gap(end(i), end(j)) < w) near.push_back({gap(end(i), end(j)), i, j}); } }
    std::sort(near.begin(), near.end()); for (auto &q : near) { const int i = std::get<1>(q), j = std::get<2>(q); if (to[i] < 0 && to[j] < 0) to[i] = j, to[j] = i; }
    std::vector<std::vector<V2>> R; std::vector<char> done(n, 0); auto follow = [&](int s) { std::vector<V2> r; int i = s; while (true) { const int k = i / 2; if (done[k]) { if (!r.empty()) r.back() = r[0]; break; } done[k] = 1; std::vector<V2> a = A[k]; if (i % 2) std::reverse(a.begin(), a.end()); r.insert(r.end(), a.begin() + (r.empty() ? 0 : 1), a.end()); i = to[i ^ 1]; if (i < 0) break; } R.push_back(r); };
    for (int i = 0; i < 2 * n; i++) if (to[i] < 0 && !done[i / 2]) follow(i); for (int i = 0; i < n; i++) if (!done[i]) follow(2 * i); return R; }
};

// ------------------------------------------------------------------------------------------------ curves of the drawing
enum Class { Sharp, Smooth, Seam, Outline };
enum State { Visible, Hidden, Covered };                     // covered: exactly behind another line of the drawing
struct Outer {                                               // outline of a face: line or circle, or a chain of points in the chart
  int part, face; bool plain = true; Curve<double> c; std::vector<V2> uv, across; std::vector<double> t; };      // across: directions of the chart in which points move onto the outline
// What fixes the end of a piece. Fix: a vertex or a free place; Root: the face `face` is seen edge-on there (e: on that edge at te); Cusp; Cross: passes behind
// curve j at tj; On: the end tj of curve j lies on it; Open: unknown
struct End { enum Kind { Fix, Root, Cusp, Cross, On, Open } k = Fix; double t = 0; int j = -1; double tj = 0; int e = -1, face = -1; V2 uv; };
struct Cur { int part, e = -1, o = -1; double a = 0, b = 1; End ea, eb; Class cls = Sharp; bool front = false, closed = false, straight = false; int a0 = 0, a1 = 0; std::vector<End> cut; };      // front: faces can end there, so it can hide others
struct Arc { int cur; double t0, t1; V3 p, q; double dev = 0, cone = 0; BBox box; };      // dev: distance of the arc from its chord; cone: largest angle between them
struct Part { const Model *m; Body body; double M[3][4]; View<double> v; std::vector<int> fs, es; std::map<int, std::vector<HE>> ef; std::map<int, int> sign; std::vector<int> occ; BoxTree tree; std::unique_ptr<Near> near; std::vector<std::unique_ptr<Inside>> in; std::vector<BBox> inbox; };
struct Stretch { int cur; End a, b; int state; };

class Lines {
 public:
  std::vector<std::unique_ptr<Part>> parts; Sight sight; std::vector<Outer> outer; std::vector<Cur> cur; std::vector<Arc> arc; BoxTree tree; std::vector<Stretch> out; std::set<std::pair<int, int>> overlap; double size = 0, tol = 0, bend_angle; int rays = 0;
  Lines(std::vector<std::unique_ptr<Part>> p, const Sight &s, double angle) : parts(std::move(p)), sight(s), bend_angle(angle) {
    BBox B; double top = -1e300; for (auto &q : parts) { q->v = look<double>(sight, q->M, [](const auto &e) { return val(e); }); const BBox b = q->m->bbox(q->body); for (int i = 0; i < 8; i++) { const V3 x(i & 1 ? b.hi.x : b.lo.x, i & 2 ? b.hi.y : b.lo.y, i & 4 ? b.hi.z : b.lo.z); View<double> flat = q->v; flat.eye = false; const V3 y = flat.at(x); top = std::max(top, y.z); B.add(y); } }
    if (!(B.diag() > 0)) throw std::invalid_argument("project: the shape is empty or a single point"); size = B.diag(); const double f = parts[0]->v.f; if (sight.eye && !(f > 0)) throw std::invalid_argument("project: the distance of the eye must be positive, not " + std::to_string(f));
    if (sight.eye && !(top < f - 1e-6 * size)) throw std::invalid_argument("project: the shape reaches " + std::to_string(top) + " towards the eye, which is only " + std::to_string(f) + " from the drawing plane: a larger distance is needed");
    tol = 1e-9 * size; for (size_t i = 0; i < parts.size(); i++) prepare((int)i); make_arcs(); meet_ends(); cross_all(); decide(); }

  // -- points of a curve in the coordinates of its part
  struct At { V3 X, T; V2 uv, d; };
  At at(const Outer &o, double t) const {
    At r; const Part &p = *parts[o.part]; const Surf<double> &S = p.m->ev().surf(p.m->F[o.face].surf); if (o.plain) { r.X = o.c.eval<double>(t); r.T = o.c.d1(t); r.uv = project(S, r.X, o.uv.empty() ? nullptr : &o.uv[0]); return r; }
    const int n = (int)o.t.size(), k = std::max(0, std::min(n - 2, int(std::upper_bound(o.t.begin(), o.t.end(), t) - o.t.begin()) - 1)); const V2 D = (o.uv[k + 1] - o.uv[k]) * (1 / (o.t[k + 1] - o.t[k])), m = o.across[k]; r.uv = o.uv[k] + D * (t - o.t[k]); Bend<double> b; V2 g; double before = 1e300;
    for (int it = 0; it < 12; it++) { b = bend(S, r.uv); const V3 W = p.v.to_eye(b.X); const double q = 1 / norm(W); g = {dot(b.nu, W) * q, dot(b.nv, W) * q}; const double h = dot(b.n, W) * q, s = dot2(g, m); if (s == 0) break; const double st = -h / s; if (!(std::fabs(st) < before) || std::fabs(h) < 1e-16) break; before = std::fabs(st); r.uv = r.uv + m * st; }
    b = bend(S, r.uv); r.X = b.X; const double s = dot2(g, m); r.d = s != 0 ? D - m * (dot2(g, D) / s) : D; r.T = b.u * r.d.u + b.v * r.d.v; return r; }
  At at(const Cur &c, double t) const { if (c.closed && t > c.b) t -= c.b - c.a; if (c.o >= 0) return at(outer[c.o], t); At r; const Model &m = *parts[c.part]->m; r.X = m.epoint(c.e, t); r.T = m.etangent(c.e, t); return r; }
  V3 image(const Cur &c, double t, V3 *T = nullptr) const { const At r = at(c, t); const View<double> &v = parts[c.part]->v; if (T) *T = v.along(r.X, r.T); return v.at(r.X); }

  // -- one part: classes of its edges, outlines of its faces, faces that can hide something
  double facing(const Part &p, int f, const V3 &X, const V2 &uv) const { const V3 W = p.v.to_eye(X); return dot(p.m->ev().surf(p.m->F[f].surf).normal(uv.u, uv.v), W) / norm(W); }
  static V2 chart(const Model &m, int f, int e, double t, const V3 &X) { const int s = m.F[f].surf; const Surf<double> &S = m.ev().surf(s); const auto uv = m.epoly_uv(s, e, false); const auto &pf = m.E[e].pf; const int n = (int)pf.size(), k = std::max(0, std::min(n - 2, int(std::upper_bound(pf.begin(), pf.end(), t) - pf.begin()) - 1)); if (t == pf[k]) return uv[k]; if (t == pf[k + 1]) return uv[k + 1]; const V2 g = uv[k] + (uv[k + 1] - uv[k]) * ((t - pf[k]) / (pf[k + 1] - pf[k])); return project(S, X, &g); }
  struct Root { int e; double t; V3 X; V2 uv; };
  // where the line of sight touches face f along edge e; none and flat = true if it does so along the whole edge
  void touches(const Part &p, int f, int e, std::vector<Root> &out, bool &flat) const {
    const Model &m = *p.m; std::vector<double> t; const auto &pf = m.E[e].pf; const int more = pf.size() < 5 ? 8 : 2; for (size_t i = 0; i + 1 < pf.size(); i++) for (int k = 0; k < more; k++) t.push_back(pf[i] + (pf[i + 1] - pf[i]) * k / more); t.push_back(1);
    auto h = [&](double x) { const V3 X = m.epoint(e, x); return facing(p, f, X, chart(m, f, e, x, X)); }; std::vector<double> y; double top = 0; for (double x : t) { y.push_back(h(x)); top = std::max(top, std::fabs(y.back())); } flat = top < 1e-7; if (flat) return;
    auto add = [&](double x) { Root r; r.e = e; r.t = x; r.X = m.epoint(e, x); r.uv = chart(m, f, e, x, r.X); out.push_back(r); }; const double zero = 1e-12;
    auto root = [&](double a, double b, double ha, double hb) { for (int it = 0; it < 100 && std::fabs(b - a) > 1e-16; it++) { double x = it % 3 == 2 ? 0.5 * (a + b) : a - ha * (b - a) / (hb - ha); if (!(x > std::min(a, b) && x < std::max(a, b))) x = 0.5 * (a + b); if (x == a || x == b) break; const double q = h(x); if (q == 0) { a = b = x; break; } if ((q > 0) == (ha > 0)) a = x, ha = q; else b = x, hb = q; } add(std::fabs(ha) < std::fabs(hb) ? a : b); };
    const int n = (int)t.size(); for (int i = 0; i < n; i++) { if (std::fabs(y[i]) < zero) { add(t[i]); continue; } if (i + 1 < n && std::fabs(y[i + 1]) >= zero && (y[i] > 0) != (y[i + 1] > 0)) root(t[i], t[i + 1], y[i], y[i + 1]);
      if (i > 0 && i + 1 < n && (y[i] > 0) == (y[i - 1] > 0) && (y[i] > 0) == (y[i + 1] > 0) && std::fabs(y[i]) <= std::fabs(y[i - 1]) && std::fabs(y[i]) <= std::fabs(y[i + 1]) && std::fabs(y[i]) < 0.5 * std::max(std::fabs(y[i - 1]), std::fabs(y[i + 1]))) {      // two roots between the samples?
        double a = t[i - 1], b = t[i + 1]; const double s = y[i] > 0 ? 1 : -1, r = 0.6180339887498949; double x = b - r * (b - a), z = a + r * (b - a), hx = s * h(x), hz = s * h(z); for (int it = 0; it < 60 && hx > 0 && hz > 0 && b - a > 1e-10; it++) { if (hx < hz) { b = z; z = x; hz = hx; x = b - r * (b - a); hx = s * h(x); } else { a = x; x = z; hx = hz; z = a + r * (b - a); hz = s * h(z); } }
        if (hx < 0 || hz < 0) { const double w = hx < 0 ? x : z, hw = h(w); root(t[i - 1], w, y[i - 1], hw); root(w, t[i + 1], hw, y[i + 1]); } } } }
  void prepare(int ip_) {
    Part &p = *parts[ip_]; const Model &m = *p.m; std::vector<int> vs; collect(m, p.body, p.fs, p.es, vs); std::set<int> twice; for (auto &s : p.body.solids) for (auto &sh : s.shells) for (auto &u : sh) { if (p.sign.count(u.f)) twice.insert(u.f); p.sign[u.f] = u.sign; } for (int f : twice) p.sign.erase(f); for (int f : p.body.faces) p.sign.erase(f);
    for (int f : p.fs) for (auto &l : m.F[f].loops) for (auto &h : l) p.ef[h.e].push_back({f, h.rev});
    std::map<int, std::vector<Root>> on; std::map<std::pair<int, int>, bool> flat; std::map<int, bool> edge_on;
    for (int f : p.fs) { const Surf<double> &S = m.ev().surf(m.F[f].surf); if (S.type == ST::Plane) { const V3 X = m.V[m.E[m.F[f].loops[0][0].e].v0].x; edge_on[f] = std::fabs(facing(p, f, X, {0, 0})) < 1e-10; continue; } bool all = true; for (auto &l : m.F[f].loops) for (auto &h : l) { bool q; std::vector<Root> r; auto it = flat.find({f, h.e}); if (it != flat.end()) continue; touches(p, f, h.e, r, q); flat[{f, h.e}] = q; all &= q; for (auto &x : r) on[f].push_back(x); } if (all) { const V2 c = m.interior_uv(f); all = std::fabs(facing(p, f, S.eval<double>(c.u, c.v), c)) < 1e-9; } edge_on[f] = all; }
    for (int e : p.es) { Cur c; c.part = ip_; c.e = e; const Edge &E = m.E[e]; c.straight = E.curve >= 0 ? m.curves[E.curve].type == CT::Line : E.fit && E.fit->type == CT::Line; auto it = p.ef.find(e); c.cls = it == p.ef.end() || it->second.size() != 2 ? Sharp : kind(p, e, it->second, flat); c.ea.t = 0; c.eb.t = 1;
      if (it == p.ef.end()) c.front = false; else if (c.cls == Outline) c.front = true; else if (c.cls != Sharp) c.front = false; else { c.front = true; if (it->second.size() == 2) { const int a = it->second[0].e, b = it->second[1].e; if (p.sign.count(a) && p.sign.count(b) && m.surfs[m.F[a].surf].type == ST::Plane && m.surfs[m.F[b].surf].type == ST::Plane) { const V3 X = m.V[E.v0].x; c.front = !(facing(p, a, X, {0, 0}) * p.sign[a] * facing(p, b, X, {0, 0}) * p.sign[b] > 1e-20); } } }
      std::vector<End> cut; if (it != p.ef.end()) for (auto &h : it->second) { auto r = on.find(h.e); if (r != on.end()) for (auto &x : r->second) if (x.e == e && x.t > 1e-12 && x.t < 1 - 1e-12) { End q; q.k = End::Root; q.t = x.t; q.face = h.e; q.uv = x.uv; cut.push_back(q); } }
      for (double t : folds(c)) { End q; q.t = t; cut.push_back(q); }      // a curve seen edge-on turns back there
      c.cut = cut; cur.push_back(c); }
    for (int f : p.fs) if (!edge_on[f] && m.surfs[m.F[f].surf].type != ST::Plane) outlines(ip_, f, on[f]);
    std::vector<BBox> bx; Body bumps; for (int f : p.fs) { if (edge_on[f]) continue; const Facets &F = m.facets(f); BBox b; const double d = 1.05 * F.dev + tol; for (auto &x : F.x) { if (!p.v.eye) { b.add(p.v.at(x)); continue; } for (int k = 0; k < 8; k++) b.add(p.v.at(x + p.v.x * (k & 1 ? d : -d) + p.v.y * (k & 2 ? d : -d) + p.v.w * (k & 4 ? d : -d))); } if (!p.v.eye) b.grow(d); p.occ.push_back(f); bx.push_back(b); const ST s = m.surfs[m.F[f].surf].type; if (s == ST::Nurbs || s == ST::Torus) bumps.faces.push_back(f); }
    p.tree = BoxTree(bx); if (!bumps.faces.empty()) p.near.reset(new Near(m, bumps)); for (auto &s : p.body.solids) { p.in.emplace_back(new Inside(m, s)); BBox b; for (auto &sh : s.shells) for (auto &u : sh) b.add(m.fbox(u.f)); p.inbox.push_back(b); } }
  Class kind(const Part &p, int e, const std::vector<HE> &u, const std::map<std::pair<int, int>, bool> &flat) const {
    const Model &m = *p.m; double angle = 0, jump = 0, rate[2] = {0, 0}; V3 n0;
    for (double t : {0.07, 0.31, 0.52, 0.77, 0.95}) { const V3 X = m.epoint(e, t), T = unit(m.etangent(e, t)); V3 c[2], n[2]; double k[2], r[2]; for (int i = 0; i < 2; i++) { const Surf<double> &S = m.ev().surf(m.F[u[i].e].surf); const Bend<double> b = bend(S, chart(m, u[i].e, e, t, X)); n[i] = b.n; c[i] = cross(b.n, T) * (u[i].rev ? -1.0 : 1.0); double x, y; in_chart(b, c[i], x, y); const V3 d = b.nu * x + b.nv * y; k[i] = dot(d, c[i]); r[i] = dot(d, p.v.to_eye(X)); }
      const double s = dot(n[0], n[1]) < 0 ? -1 : 1; angle = std::max(angle, norm(c[0] + c[1])); jump = std::max(jump, std::fabs(k[0] - s * k[1])); rate[0] += r[0]; rate[1] += s * r[1]; }
    if (!(angle < bend_angle)) return Sharp; const bool same = m.F[u[0].e].surf == m.F[u[1].e].surf || jump * size < 1e-5; auto on = [&](int f) { auto it = flat.find({f, e}); if (it != flat.end()) return it->second; const V3 X = m.epoint(e, 0.5); return std::fabs(facing(p, f, X, chart(m, f, e, 0.5, X))) < 1e-7; };
    if (on(u[0].e) && on(u[1].e)) { const double top = std::max(std::fabs(rate[0]), std::fabs(rate[1])), z = std::max(1e-6 * top, 1e-6 * norm(p.v.to_eye(m.epoint(e, 0.5))) / size); auto sg = [&](double x) { return x > z ? 1 : x < -z ? -1 : 0; }; if (sg(rate[0]) != sg(rate[1])) return Outline; }      // the visible side ends there
    return same ? Seam : Smooth; }
  std::vector<double> folds(const Cur &c) const {
    std::vector<double> r; if (c.straight) return r; const auto &pf = parts[c.part]->m->E[c.e].pf; std::vector<double> t(pf.begin(), pf.end()); if (t.size() < 9) { t.clear(); for (int i = 0; i <= 16; i++) t.push_back(i / 16.0); } V3 A; image(c, 0.7 * t[0] + 0.3 * t[1], &A); double a = 0.7 * t[0] + 0.3 * t[1];
    for (size_t i = 1; i < t.size(); i++) { const double b = i + 1 < t.size() ? t[i] : 0.7 * t[i] + 0.3 * t[i - 1]; V3 B; image(c, b, &B); if (ip(A, B) < 0) { double lo = a, hi = b; V3 T; for (int k = 0; k < 60; k++) { const double x = 0.5 * (lo + hi); image(c, x, &T); (ip(A, T) > 0 ? lo : hi) = x; } const At q = at(c, lo); image(c, lo, &T); if (len(T) < 1e-7 * norm(q.T)) r.push_back(0.5 * (lo + hi)); } A = B; a = b; } return r; }

  // -- outlines of one curved face, cut where they leave it
  void outlines(int ip_, int f, const std::vector<Root> &on) {
    const Part &p = *parts[ip_]; const Model &m = *p.m; const Surf<double> &S = m.ev().surf(m.F[f].surf); V2 lo{1e300, 1e300}, hi{-1e300, -1e300}; for (auto &l : m.face_uv(f)) for (auto &q : l) lo = {std::min(lo.u, q.u), std::min(lo.v, q.v)}, hi = {std::max(hi.u, q.u), std::max(hi.v, q.v)}; const V2 mid = (lo + hi) * 0.5; const V3 W = p.v.eye ? p.v.to_eye(S.o) : p.v.w; const double L = norm(W);
    auto inside = [&](const Outer &o, double t) { const At q = at(o, t); return m.locate(f, q.X, q.uv, 1e-7 * size) == 1; };
    auto emit = [&](Outer &o, std::vector<End> cut, bool closed, double period) {      // pieces between neighbouring cuts that lie in the face
      std::sort(cut.begin(), cut.end(), [](const End &a, const End &b) { return a.t < b.t; }); std::vector<End> z; for (auto &c : cut) { if (!z.empty() && norm(at(o, c.t).X - at(o, z.back().t).X) < 1e-8 * size && (period == 0 || c.t - z.back().t < 0.5 * period)) { if (z.back().k == End::Open) z.back() = c; continue; } z.push_back(c); }
      const int id = (int)outer.size(); bool used = false; auto keep = [&](const End &a, const End &b, bool whole) { if (!(b.t > a.t) || !inside(o, a.t + 0.4871 * (b.t - a.t))) return; Cur c; c.part = ip_; c.o = id; c.a = a.t; c.b = b.t; c.ea = a; c.eb = b; c.cls = Outline; c.front = true; c.closed = whole; c.straight = o.plain && o.c.type == CT::Line; cusps(o, c); used = true; };
      if (closed && z.empty()) { End a, b; a.t = 0; b.t = period; keep(a, b, true); } else { if (closed) { End b = z[0]; b.t += period; z.push_back(b); } for (size_t i = 0; i + 1 < z.size(); i++) keep(z[i], z[i + 1], false); } if (used) outer.push_back(o); };
    auto cuts = [&](const Outer &o, bool closed) { std::vector<End> r; for (auto &x : on) { double t = 0; if (o.plain) { t = project(o.c, x.X); if (closed) t -= 2 * PI * std::floor(t / (2 * PI)); } else { double best = 1e300; for (size_t k = 0; k + 1 < o.uv.size(); k++) { const V2 d = o.uv[k + 1] - o.uv[k]; const double w = std::min(1.0, std::max(0.0, dot2(x.uv - o.uv[k], d) / dot2(d, d))), g = len2(o.uv[k] + d * w - x.uv); if (g < best) best = g, t = o.t[k] + w * (o.t[k + 1] - o.t[k]); } for (int it = 0; it < 20; it++) { const At q = at(o, t); const double st = dot(x.X - q.X, q.T) / std::max(dot(q.T, q.T), 1e-300), n = std::min(1.0, std::max(0.0, t + st)); const bool stop = std::fabs(n - t) < 1e-14; t = n; if (stop) break; } }
        if (norm(at(o, t).X - x.X) > 1e-7 * size) continue; End c; c.k = End::Root; c.t = t; c.e = x.e; c.tj = x.t; c.face = f; c.uv = x.uv; r.push_back(c); } return r; };
    Outer o; o.part = ip_; o.face = f;
    if (S.type == ST::Cone || S.type == ST::Apex) {          // n . W = A cos u + B sin u - C is constant along the lines of the surface
      const bool tip = S.type == ST::Apex; const double A = dot(S.ex, W) / L, B = dot(S.ey, W) / L, sl = tip ? std::tan(S.a) : S.b, C = sl * dot(S.ez, W) / L + (p.v.eye && !tip ? S.a / L : 0), R = std::hypot(A, B); if (!(R > 1e-12) || std::fabs(C) >= R * (1 - 1e-14)) return; const double c = std::atan2(B, A), w = std::acos(C / R), sa = tip ? std::sin(S.a) : 1;
      for (int s = -1; s < 2; s += 2) for (int k = -2; k < 3; k++) { const double u = c + s * w + 2 * PI * k; o.c = Curve<double>(); o.c.type = CT::Line; const V3 e = S.ex * std::cos(u) + S.ey * std::sin(u); std::vector<End> z;
          if (tip) { const double ph = u * sa; if (std::fabs(ph) > PI) continue; o.uv = {{std::cos(ph), std::sin(ph)}}; o.c.o = S.o; o.c.ex = e * sa + S.ez * std::cos(S.a); End q; if (m.locate(f, S.o, {0, 0}, 1e-9 * size) >= 0) z.push_back(q); } else { if (u < lo.u - 1e-9 || u > hi.u + 1e-9) continue; o.uv = {{u, mid.v}}; o.c.o = S.o + e * S.a; o.c.ex = e * S.b + S.ez; }
          for (auto &q : cuts(o, false)) z.push_back(q); emit(o, z, false, 0); }
      return; }
    if (S.type == ST::Sphere) { const double h = p.v.eye ? S.a / L : 0; if (h >= 1) return; const V3 w = W * (1 / L), x = unit(std::fabs(w.x) < 0.6 ? cross(w, V3(1, 0, 0)) : cross(w, V3(0, 1, 0))); o.c.type = CT::Ellipse; o.c.o = S.o + w * (S.a * h); o.c.ex = x; o.c.ey = cross(w, x); o.c.a = o.c.b = S.a * std::sqrt(1 - h * h); o.c.t0 = 0; o.c.t1 = 2 * PI; emit(o, cuts(o, true), true, 2 * PI); return; }
    if (S.type == ST::Torus) { const V2 d = (hi - lo) * 1e-3; lo = lo - d; hi = hi + d; } else { lo = {std::max(lo.u - 1e-3 * (hi.u - lo.u), (*S.ku)[S.pu]), std::max(lo.v - 1e-3 * (hi.v - lo.v), (*S.kv)[S.pv])}; hi = {std::min(hi.u + 1e-3 * (hi.u - lo.u), (*S.ku)[S.nu]), std::min(hi.v + 1e-3 * (hi.v - lo.v), (*S.kv)[S.nv])}; }
    Tracer T(S, p.v, lo, hi); for (auto &ch : T.run()) { o = Outer(); o.part = ip_; o.face = f; o.plain = false; o.uv = ch; const bool closed = ch.size() > 3 && len2(ch[0] - ch.back()) < 1e-9 * len2(hi - lo); finer(o); auto z = cuts(o, closed);
      if (closed && !z.empty()) { const double t0 = z[0].t; std::vector<V2> q{at(o, t0).uv}; const int n = (int)o.uv.size() - 1; int k = 0; while (k < n && o.t[k] <= t0 + 1e-9) k++; for (int i = 0; i < n; i++) { const int j = (k + i) % n; const double s = o.t[j] - t0; if (std::fabs(s) > 1e-9) q.push_back(o.uv[j]); } q.push_back(q[0]); o.uv = q; finer(o); z = cuts(o, false); }      // starts at a cut
      if (!closed || !z.empty()) for (double t : {0.0, 1.0}) { End c; c.k = End::Open; c.t = t; for (auto &q : z) if (norm(at(o, q.t).X - at(o, t).X) < 1e-6 * size) { c = q; c.t = t; } z.push_back(c); }
      emit(o, z, closed && z.empty(), 1); } }
  void finer(Outer &o) const {                               // enough points for at(), and lengths as parameters
    const Part &p = *parts[o.part]; const Surf<double> &S = p.m->ev().surf(p.m->F[o.face].surf); for (int it = 0; it < 12; it++) {
      const int n = (int)o.uv.size(); std::vector<V3> x; for (auto &c : o.uv) x.push_back(S.eval<double>(c.u, c.v)); o.t.assign(n, 0); for (int i = 1; i < n; i++) o.t[i] = o.t[i - 1] + std::max(norm(x[i] - x[i - 1]), 1e-14 * size); for (auto &q : o.t) q /= o.t.back(); o.t[n - 1] = 1; o.across.clear();
      for (int i = 0; i + 1 < n; i++) { V3 X, a, b; const V2 d = o.uv[i + 1] - o.uv[i], c = (o.uv[i] + o.uv[i + 1]) * 0.5; S.d1(c.u, c.v, X, a, b); const double la = std::max(norm(a), 1e-300), lb = std::max(norm(b), 1e-300), l = std::hypot(d.u * la, d.v * lb); o.across.push_back(V2{-d.v * lb / la, d.u * la / lb} * (1 / l)); }
      std::vector<V2> r{o.uv[0]}; bool any = false; for (int i = 0; i + 1 < n; i++) { const double l = norm(x[i + 1] - x[i]); if (l > 1e-6 * size) { const At q = at(o, 0.5 * (o.t[i] + o.t[i + 1])); if (norm(q.X - (x[i] + x[i + 1]) * 0.5) > 0.03 * l) r.push_back(q.uv), any = true; } r.push_back(o.uv[i + 1]); } if (!any) break; o.uv = r; } }
  void cusps(const Outer &o, Cur c) {                        // a cusp of the drawing divides the outline into two curves
    std::vector<End> z{c.ea}; if (!o.plain) { const Part &p = *parts[o.part]; const Surf<double> &S = p.m->ev().surf(p.m->F[o.face].surf); auto k = [&](double t) { const Bend<double> b = bend(S, at(o, t).uv); return along_sight(b, p.v.to_eye(b.X)); }; std::vector<double> t{c.a}; for (double x : o.t) if (x > c.a + 1e-12 && x < c.b - 1e-12) t.push_back(0.5 * (t.back() + x)), t.push_back(x); t.push_back(0.5 * (t.back() + c.b)); t.push_back(c.b); const double in = 1e-7 * (c.b - c.a); double a = t[0] + in, ha = k(a);
      for (size_t i = 1; i < t.size(); i++) { const double b = i + 1 < t.size() ? t[i] : t[i] - in, hb = k(b); if ((ha > 0) != (hb > 0)) { double u = a, v = b; for (int it = 0; it < 60; it++) { const double x = 0.5 * (u + v); ((k(x) > 0) == (ha > 0) ? u : v) = x; } End e; e.k = End::Cusp; e.t = 0.5 * (u + v); z.push_back(e); } a = b; ha = hb; } }
    z.push_back(c.eb); if (z.size() == 2) { cur.push_back(c); return; } if (c.closed) { for (size_t i = 1; i + 2 < z.size(); i++) { Cur q = c; q.closed = false; q.ea = z[i]; q.eb = z[i + 1]; q.a = q.ea.t; q.b = q.eb.t; cur.push_back(q); } Cur q = c; q.closed = false; q.ea = z[0]; q.eb = z[1]; q.a = q.ea.t; q.b = q.eb.t; cur.push_back(q); q.ea = z[z.size() - 2]; q.eb = z.back(); q.a = q.ea.t; q.b = q.eb.t; cur.push_back(q); return; }
    for (size_t i = 0; i + 1 < z.size(); i++) { Cur q = c; q.ea = z[i]; q.eb = z[i + 1]; q.a = q.ea.t; q.b = q.eb.t; cur.push_back(q); } }

  // -- arcs that turn little, with a bound of their distance from the chord
  V3 heading(const Cur &c, double t, double to) const { V3 T; image(c, t, &T); if (len(T) > 1e-6 * norm(at(c, t).T)) return T; image(c, t + 1e-4 * (to - t), &T); return T; }      // at a cusp the limit
  Arc measure(int ic, double t0, double t1, const V3 &p, const V3 &q) const {
    const Cur &c = cur[ic]; Arc a; a.cur = ic; a.t0 = t0; a.t1 = t1; a.p = p; a.q = q; a.box.add(p); a.box.add(q); const V3 d = q - p; const double l = len(d); if (c.straight) { a.box.grow(tol); return a; }
    V3 T; const V3 m = image(c, 0.5 * (t0 + t1), &T); const V3 e = m - (p + q) * 0.5; const double off = l > 0 ? std::fabs(crs(d, e)) / l : len(e); a.dev = 1.5 * off; auto angle = [&](const V3 &g) { return std::fabs(std::atan2(crs(d, g), ip(d, g))); };
    if (l > 0) { a.cone = std::max(angle(heading(c, t0, t1)), angle(heading(c, t1, t0))); if (len(T) > 0) a.cone = std::max(a.cone, angle(T)); a.cone = 1.3 * a.cone + 1e-9; } else a.cone = PI; a.box.add(m); for (int k = 0; k < 2; k++) a.box.lo[k] -= a.dev + tol, a.box.hi[k] += a.dev + tol; const double z = 0.5 * std::fabs(m.z - 0.5 * (p.z + q.z)) + tol; a.box.lo.z -= z; a.box.hi.z += z; return a; }
  void make_arcs() {
    std::vector<Cur> kept; for (auto &c : cur) { std::sort(c.cut.begin(), c.cut.end(), [](const End &a, const End &b) { return a.t < b.t; }); kept.push_back(c); } cur.swap(kept); std::vector<char> gone(cur.size(), 0);
    for (size_t i = 0; i < cur.size(); i++) { Cur &c = cur[i]; std::vector<double> t{c.a}; if (!c.straight) { std::vector<double> x; if (c.e >= 0) x = parts[c.part]->m->E[c.e].pf; else if (!outer[c.o].plain) x = outer[c.o].t; else for (int k = 0; k <= 48; k++) x.push_back(c.a + (c.b - c.a) * k / 48); for (auto &q : c.cut) x.push_back(q.t); std::sort(x.begin(), x.end()); for (double q : x) if (q > t.back() + 1e-9 * (c.b - c.a) && q < c.b - 1e-9 * (c.b - c.a)) t.push_back(q); } t.push_back(c.b);
      c.a0 = (int)arc.size(); double L = 0; std::vector<V3> x; for (double q : t) x.push_back(image(c, q)); std::function<void(double, double, const V3 &, const V3 &, int)> go = [&](double t0, double t1, const V3 &p, const V3 &q, int depth) { const Arc a = measure((int)i, t0, t1, p, q); if (a.cone > 0.4 && depth < 14 && (len(q - p) > 1e-6 * size || a.dev > 1e-6 * size)) { const double m = 0.5 * (t0 + t1); const V3 y = image(c, m); go(t0, m, p, y, depth + 1); go(m, t1, y, q, depth + 1); return; } L += len(q - p); arc.push_back(a); };
      for (size_t k = 0; k + 1 < t.size(); k++) go(t[k], t[k + 1], x[k], x[k + 1], 0); c.a1 = (int)arc.size(); if (L < 10 * tol) gone[i] = 1; }      // seen end-on: a point of the drawing
    std::vector<int> to(cur.size(), -1); std::vector<Cur> c2; std::vector<Arc> a2; for (size_t i = 0; i < cur.size(); i++) { if (gone[i]) continue; to[i] = (int)c2.size(); Cur c = cur[i]; const int a0 = c.a0, a1 = c.a1; c.a0 = (int)a2.size(); for (int k = a0; k < a1; k++) { a2.push_back(arc[k]); a2.back().cur = to[i]; } c.a1 = (int)a2.size(); c2.push_back(c); } cur.swap(c2); arc.swap(a2); std::vector<BBox> b; for (auto &a : arc) b.push_back(a.box); tree = BoxTree(b); }
  // place on an arc nearest to a point of the drawing
  double foot(const Arc &a, const V3 &P, double &t) const {
    const Cur &c = cur[a.cur]; const V3 d = a.q - a.p; const double l2 = ip(d, d); double w = l2 > 0 ? std::min(1.0, std::max(0.0, ip(P - a.p, d) / l2)) : 0.5; t = a.t0 + w * (a.t1 - a.t0); if (c.straight && !sight.eye) return len(a.p + d * w - P); double best = 1e300, tb = t;
    for (int it = 0; it < 40; it++) { V3 T; const V3 x = image(c, t, &T); const double g = len(x - P), s2 = ip(T, T); if (g < best) best = g, tb = t; if (!(s2 > 0) || g < 1e-3 * tol) break; const double n = std::min(a.t1, std::max(a.t0, t + ip(P - x, T) / s2)); const bool stop = std::fabs(n - t) < 1e-15 * (1 + std::fabs(t)); t = n; if (stop) break; }
    for (double e : {a.t0, a.t1}) { const double g = len((e == a.t0 ? a.p : a.q) - P); if (g < best) best = g, tb = e; } t = tb; return best; }
  template <class F> void near(const V3 &P, const F &f) const { BBox q; q.lo = {P.x - tol, P.y - tol, -1e300}; q.hi = {P.x + tol, P.y + tol, 1e300}; tree.walk([&](const BBox &b) { return b.hits(q); }, [&](int i) { double t; if (foot(arc[i], P, t) < 4 * tol) f(arc[i], t); }); }

  // -- where the drawing of one curve meets another
  static bool inner(const Cur &c, double t) { return t > c.a + 1e-10 * (c.b - c.a) && t < c.b - 1e-10 * (c.b - c.a); }
  void meet_ends() { std::vector<std::vector<End>> add(cur.size()); for (size_t i = 0; i < cur.size(); i++) { const Cur &c = cur[i]; std::vector<double> t; if (!c.closed) t = {c.a, c.b}; if (c.e >= 0) for (auto &q : c.cut) if (q.k == End::Fix) t.push_back(q.t); for (double s : t) near(image(c, s), [&](const Arc &a, double u) { if (a.cur == (int)i && std::fabs(u - s) < 1e-3 * (c.b - c.a)) return; if (!inner(cur[a.cur], u)) return; End q; q.k = End::On; q.t = u; q.j = (int)i; q.tj = s; add[a.cur].push_back(q); }); }
    for (size_t i = 0; i < cur.size(); i++) for (auto &q : add[i]) cur[i].cut.push_back(q); }
  // is the solid itself in front of the curve at t? Only where all faces next to it are seen from inside
  bool behind(const Cur &c, double t) const { if (c.e < 0) return false; const Part &p = *parts[c.part]; auto it = p.ef.find(c.e); if (it == p.ef.end()) return false; const V3 X = p.m->epoint(c.e, t); for (auto &h : it->second) { auto s = p.sign.find(h.e); if (s == p.sign.end() || !(s->second * facing(p, h.e, X, chart(*p.m, h.e, c.e, t, X)) < -1e-7)) return false; } return true; }
  bool cross_newton(const Arc &a, const Arc &b, double &s, double &t) const {      // from the crossing of the chords
    const Cur &c = cur[a.cur], &d = cur[b.cur]; const V3 u = a.q - a.p, v = b.q - b.p, r = b.p - a.p; double D = crs(u, v); if (D == 0) return false; auto cl = [](double x, double l, double h) { return std::min(h, std::max(l, x)); };
    s = a.t0 + cl(crs(r, v) / D, 0, 1) * (a.t1 - a.t0); t = b.t0 + cl(crs(r, u) / D, 0, 1) * (b.t1 - b.t0); for (int it = 0; it < 50; it++) { V3 A, B; const V3 x = image(c, s, &A), y = image(d, t, &B), g = y - x; D = crs(A, B); if (!(std::fabs(D) > 0)) return false; const double ds = crs(g, B) / D, e = crs(g, A) / D, s1 = cl(s + ds, a.t0, a.t1), t1 = cl(t + e, b.t0, b.t1); const bool still = std::fabs(s1 - s) < 1e-15 * (1 + std::fabs(s)) && std::fabs(t1 - t) < 1e-15 * (1 + std::fabs(t)); s = s1; t = t1; if (len(g) < 1e-14 * size || still) break; }
    return len(image(c, s) - image(d, t)) < 0.1 * tol; }
  void cross_all() {
    std::vector<std::vector<End>> add(cur.size()); for (size_t i = 0; i < cur.size(); i++) {
      const Cur &c = cur[i]; std::vector<double> z{c.a}; for (auto &q : c.cut) if (q.k == End::Root) z.push_back(q.t); std::sort(z.begin(), z.end()); z.push_back(c.b); std::vector<char> dead; bool any = false; for (size_t k = 0; k + 1 < z.size(); k++) { dead.push_back(behind(c, z[k] + 0.4871 * (z[k + 1] - z[k]))); any |= !dead.back(); } if (!any) continue; auto live = [&](double t) { const int k = std::max(0, std::min((int)dead.size() - 1, int(std::upper_bound(z.begin(), z.end(), t) - z.begin()) - 1)); return !dead[k]; };
      auto found = [&](double s, int j, double t, bool touch) { if (!inner(c, s) || !live(s)) return; End q; q.k = touch ? End::Open : End::Cross; q.t = s; q.j = j; q.tj = t; if (!(image(cur[j], t).z > image(c, s).z + 1e-7 * size)) return; if (touch) for (auto &o : add[i]) if (o.k == End::Open && len(image(c, o.t) - image(c, s)) < 1e-3 * size) return; add[i].push_back(q); };
      for (int k = c.a0; k < c.a1; k++) { const Arc &a = arc[k]; if (!live(0.5 * (a.t0 + a.t1)) && !live(a.t0) && !live(a.t1)) continue; BBox q = a.box; q.hi.z = 1e300;
        tree.walk([&](const BBox &b) { return b.hits(q); }, [&](int l) { const Arc &b = arc[l]; if (!cur[b.cur].front || std::abs(k - l) <= (b.cur == (int)i)) return; cross_pair(a, b, found); }); } }
    for (size_t i = 0; i < cur.size(); i++) for (auto &q : add[i]) cur[i].cut.push_back(q); }
  template <class F> void cross_pair(const Arc &A, const Arc &B, const F &found) const {
    struct Q { Arc a, b; int depth; }; std::vector<Q> st{{A, B, 0}}; int count = 0; while (!st.empty() && ++count < 3000) { const Q q = st.back(); st.pop_back(); const Arc &a = q.a, &b = q.b; if (a.box.lo.x > b.box.hi.x || a.box.hi.x < b.box.lo.x || a.box.lo.y > b.box.hi.y || a.box.hi.y < b.box.lo.y || b.box.hi.z < a.box.lo.z) continue;
      const V3 u = a.q - a.p, v = b.q - b.p; const double lu = len(u), lv = len(v), room = a.dev + b.dev + tol; auto apart = [&](const V3 &o, const V3 &d, double l, const V3 &x, const V3 &y) { const double g = crs(d, x - o) / l, h = crs(d, y - o) / l; return (g > room && h > room) || (g < -room && h < -room); }; if ((lu > 0 && apart(a.p, u, lu, b.p, b.q)) || (lv > 0 && apart(b.p, v, lv, a.p, a.q))) continue;
      const double angle = lu > 0 && lv > 0 ? std::atan2(std::fabs(crs(u, v)), std::fabs(ip(u, v))) : 0; double s, t; if (angle > a.cone + b.cone + 1e-12) { if (cross_newton(a, b, s, t)) found(s, b.cur, t, false); continue; }
      if (cur[a.cur].straight && cur[b.cur].straight) continue;      // on one line: the ends are known already
      if (q.depth % 6 == 0) { int same = 0; for (double w : {0.13, 0.5, 0.81}) { double x; bool hit = false; near(image(cur[a.cur], a.t0 + w * (a.t1 - a.t0)), [&](const Arc &o, double y) { x = y; hit |= o.cur == b.cur; }); same += hit; } if (same == 3) continue; if (same == 0 && lu < 1e-3 * tol) continue; }      // the same course
      if (a.dev < 0.02 * tol && b.dev < 0.02 * tol) { if (cross_newton(a, b, s, t)) found(s, b.cur, t, true); continue; }      // they touch
      const bool first = cur[b.cur].straight || (!cur[a.cur].straight && lu * a.cone >= lv * b.cone); const Arc &w = first ? a : b; const double m = 0.5 * (w.t0 + w.t1); const V3 x = image(cur[w.cur], m); const Arc l = measure(w.cur, w.t0, m, w.p, x), r = measure(w.cur, m, w.t1, x, w.q); if (first) { st.push_back({l, b, q.depth + 1}); st.push_back({r, b, q.depth + 1}); } else { st.push_back({a, l, q.depth + 1}); st.push_back({a, r, q.depth + 1}); } } }

  // -- one ray for every piece
  static int rank(Class c) { return c == Seam ? 0 : c == Smooth ? 1 : 2; }
  bool blocked(const Cur &c, const V3 &P, const V3 &X0) {     // is a face between the point and the eye?
    const Part &home = *parts[c.part]; rays++; for (auto &pp : parts) {
      const Part &p = *pp; V3 X = X0; if (&p != &home) { V3 g; for (int i = 0; i < 3; i++) g[i] = home.M[i][0] * X0.x + home.M[i][1] * X0.y + home.M[i][2] * X0.z + home.M[i][3] - p.M[i][3]; for (int j = 0; j < 3; j++) X[j] = p.M[0][j] * g.x + p.M[1][j] * g.y + p.M[2][j] * g.z; }
      const V3 W = p.v.to_eye(X); const double far = p.v.eye ? norm(W) : 1e300; const V3 d = W * (1 / norm(W)); const double least = (c.cls == Outline ? 1e-6 : 1e-7) * size; bool hit = false, bump = false; auto own = [&](int f) { if (&p != &home || c.cls != Outline) return false; if (c.o >= 0) return outer[c.o].face == f; auto it = p.ef.find(c.e); if (it != p.ef.end()) for (auto &h : it->second) if (h.e == f) return true; return false; };
      p.tree.walk([&](const BBox &b) { return !hit && b.lo.x <= P.x && b.hi.x >= P.x && b.lo.y <= P.y && b.hi.y >= P.y && b.hi.z > P.z; }, [&](int i) {
        const int f = p.occ[i]; const Surf<double> &S = p.m->ev().surf(p.m->F[f].surf); auto test = [&](double t) { if (!(t > least && t < far)) return; const V3 Y = X + d * t; const V2 uv = project(S, Y); if (p.m->locate(f, Y, uv, tol) >= 0) hit = true; };
        switch (S.type) {
          case ST::Plane: { const V3 n = cross(S.ex, S.ey); const double s = dot(n, d); if (std::fabs(s) > 1e-14 * norm(n)) test(dot(n, S.o - X) / s); return; }
          case ST::Nurbs: case ST::Torus: bump = true; return;
          default: break; }
        if (own(f)) return;                                  // a tangent of a quadric meets it only once
        const V3 r = X - S.o; double A, B, C, k = 0, a = 0; if (S.type == ST::Sphere) { A = 1; B = dot(r, d); C = dot(r, r) - S.a * S.a; } else { k = S.type == ST::Apex ? std::tan(S.a) : S.b; a = S.type == ST::Apex ? 0 : S.a; const double z = dot(r, S.ez), dz = dot(d, S.ez), q = a + k * z; const V3 e = r - S.ez * z, g = d - S.ez * dz; A = dot(g, g) - k * k * dz * dz; B = dot(e, g) - k * dz * q; C = dot(e, e) - q * q; }
        auto good = [&](double t) { if (S.type == ST::Sphere || k == 0 || a + k * dot(r + d * t, S.ez) >= 0) test(t); }; if (std::fabs(A) < 1e-14) { if (B != 0) good(-0.5 * C / B); return; } const double D = B * B - A * C; if (D < 0) return; const double q = -(B + (B < 0 ? -1 : 1) * std::sqrt(D)); if (q != 0) good(C / q); if (!hit) good(q / A); });
      if (!hit && bump) { Foot q; if (p.near->ray(X, d, least, q) < far) hit = true; } if (hit) return true; }
    return false; }
  int state(int i, double t) {
    const Cur &c = cur[i]; V3 T; const V3 P = image(c, t, &T); int s = Visible; const double close = 1e-6 * size; near(P, [&](const Arc &a, double u) { const Cur &d = cur[a.cur]; if (rank(d.cls) < rank(c.cls) || (a.cur == i && std::fabs(u - t) < 1e-9 * (c.b - c.a))) return; V3 B; const V3 Q = image(d, u, &B); if (std::fabs(crs(T, B)) > 1e-4 * len(T) * len(B)) return; if (Q.z > P.z + close || (std::fabs(Q.z - P.z) <= close && a.cur < i)) s = Covered; }); if (s == Covered) return s;
    return behind(c, t) || blocked(c, P, at(c, t).X) ? Hidden : Visible; }
  void inside_others(int i, double t) {                      // solids that share material: their common curve would be missing
    const Cur &c = cur[i]; const Part &h = *parts[c.part]; const V3 X0 = at(c, t).X; int base = 0; for (auto &pp : parts) { const Part &p = *pp; const int first = base; base += (int)p.in.size(); V3 X = X0; if (&p != &h) { V3 g; for (int k = 0; k < 3; k++) g[k] = h.M[k][0] * X0.x + h.M[k][1] * X0.y + h.M[k][2] * X0.z + h.M[k][3] - p.M[k][3]; for (int j = 0; j < 3; j++) X[j] = p.M[0][j] * g.x + p.M[1][j] * g.y + p.M[2][j] * g.z; } else if (p.in.size() < 2) continue;
      for (size_t k = 0; k < p.in.size(); k++) if (p.inbox[k].has(X) && p.in[k]->classify(X, 1e-7 * size) == 1) overlap.insert({c.part, first + (int)k}); } }
  void decide() {
    for (size_t i = 0; i < cur.size(); i++) { Cur &c = cur[i]; if (c.cls == Seam) continue; auto order = [](const End &e) { return e.k == End::Root || e.k == End::Cusp || (e.k == End::Fix) ? 0 : e.k == End::Cross ? 1 : e.k == End::On ? 2 : 3; };
      std::stable_sort(c.cut.begin(), c.cut.end(), [](const End &a, const End &b) { return a.t < b.t; }); std::vector<End> z; End a = c.ea, b = c.eb; a.t = c.a; b.t = c.b; z.push_back(a); V3 last = image(c, c.a); const double w = c.b - c.a; for (auto &q : c.cut) { if (!inner(c, q.t)) continue; const V3 P = image(c, q.t); if (len(P - last) < 4 * tol && q.t - z.back().t < 1e-3 * w) { if (z.size() > 1 && order(q) < order(z.back())) z.back() = q, last = P; continue; } z.push_back(q); last = P; } if (z.size() > 1 && len(last - image(c, c.b)) < 4 * tol && c.b - z.back().t < 1e-3 * w) z.pop_back(); z.push_back(b);
      std::vector<Stretch> r; for (size_t k = 0; k + 1 < z.size(); k++) { const double t = z[k].t + 0.4871 * (z[k + 1].t - z[k].t); Stretch s{(int)i, z[k], z[k + 1], state((int)i, t)}; const bool tiny = len(image(c, z[k].t) - image(c, z[k + 1].t)) < 1e-7 * size && len(image(c, t) - image(c, z[k].t)) < 1e-7 * size; if (!tiny) inside_others((int)i, t); if (tiny && r.empty()) s.state = -1; if (!r.empty() && (r.back().state == s.state || tiny || r.back().state < 0)) { r.back().b = s.b; if (r.back().state < 0) r.back().state = s.state; continue; } r.push_back(s); }
      if (c.closed && r.size() > 1 && r[0].state == r.back().state) { r[0].a = r.back().a; r[0].b.t += w; r.pop_back(); }
      for (auto &s : r) if (s.state >= 0) out.push_back(s); } }

  // -- exact form of a curve in the drawing: P = C + A cos s + B sin s for s = s0 + s1 t, if it is an ellipse there
  bool ellipse(const Cur &c, V3 q[3], double &s0, double &s1) const {
    if (sight.eye) return false; const Part &p = *parts[c.part]; const Curve<double> *k = nullptr; s0 = 0; s1 = 1; if (c.o >= 0) { if (outer[c.o].plain) k = &outer[c.o].c; } else { const Edge &e = p.m->E[c.e]; if (e.curve >= 0) k = &p.m->ev().curve(e.curve), s0 = e.t0, s1 = e.t1 - e.t0; else if (e.fit) k = e.fit.get(), s0 = k->t0, s1 = k->t1 - k->t0; }
    if (!k || k->type != CT::Ellipse) return false; q[0] = p.v.at(k->o); q[1] = p.v.along(k->o, k->ex * k->a); q[2] = p.v.along(k->o, k->ey * k->b); return true; }

  // -- derivatives with respect to the parameters. A piece keeps its shape t(s) = ta + s (tb - ta) while its ends move along the curve
  struct Rates {
    const Lines &L; Eval<D8> &E; std::vector<View<D8>> v;
    Rates(const Lines &l, Eval<D8> &e) : L(l), E(e) { for (auto &p : L.parts) { const ExprEval<D8> g{&E.x}; struct { const ExprEval<D8> &g; D8 operator()(const Expr &x) const { return g(x); } Vec3<D8> operator()(const E3 &x) const { return g(x); } } f{g}; v.push_back(look<D8>(L.sight, p->M, f)); } }
    static D8 rest(D8 a) { a.v = 0; return a; }              // only the derivatives
    // motion of the point at a fixed t; on an outline the shortest way in the chart that keeps it an outline. G: that way for a unit change of n . W, h: the change
    Vec3<D8> hold(const Cur &c, double t, V2 *G = nullptr, D8 *h = nullptr) {
      const View<D8> &w = v[c.part]; if (c.o < 0) return w.at(E.edge(c.e, t)); const Outer &o = L.outer[c.o]; const Part &p = *L.parts[c.part]; const int s = p.m->F[o.face].surf; const Surf<double> &S = p.m->ev().surf(s); const At a = L.at(c, t); if (S.type == ST::Apex && len2(a.uv) < 1e-9 * L.size) return w.at(E.surf(s).o);
      const Bend<double> b = bend(S, a.uv); const Bend<D8> d = bend(E.surf(s), a.uv); const V3 W = p.v.to_eye(b.X); const D8 q = rest(dot(d.n, w.to_eye(d.X))); const double gu = dot(b.nu, W), gv = dot(b.nv, W), aa = dot(b.u, b.u), bb = dot(b.v, b.v), k = 1 / (gu * gu / aa + gv * gv / bb); const V2 g{gu / aa * k, gv / bb * k}; if (G) *G = g; if (h) *h = q; return w.at(d.X - Vec3<D8>(b.u * g.u + b.v * g.v) * q); }
    static D8 none() { D8 r(0.0); r.d.fill(std::nan("")); return r; }
    // motion of t at an end
    D8 slide(int i, const End &e) {
      const Cur &c = L.cur[i]; const Part &p = *L.parts[c.part]; if (e.k == End::Fix) return D8(0.0); if (e.k == End::Open) return none(); V3 T; L.image(c, e.t, &T); const double tt = ip(T, T);
      auto edge_root = [&](int ed, double t, int f, const V2 &uv) { const int s = p.m->F[f].surf; const Surf<double> &S = p.m->ev().surf(s); const Surf<D8> &S8 = E.surf(s); const Vec3<D8> X = E.edge(ed, t); const V3 g = p.m->etangent(ed, t); D8 u, w; Proj<D8>::uv(S8, S, X, &uv, u, w); const V2 at{val(u), val(w)}; const Bend<D8> b = bend(S8, at); const Bend<double> b0 = bend(S, at); double x, y; in_chart(b0, g, x, y); const V3 W = p.v.to_eye(b0.X); const D8 h = dot(b.n + b.nu * rest(u) + b.nv * rest(w), v[c.part].to_eye(X)); return rest(h) * D8(-1 / dot(b0.nu * x + b0.nv * y, W)); };
      if (e.k == End::Root) { if (c.o < 0) return edge_root(c.e, e.t, e.face, e.uv); const D8 s = edge_root(e.e, e.tj, e.face, e.uv); const Vec3<D8> P = v[c.part].at(E.edge(e.e, e.tj)) + Vec3<D8>(p.v.along(p.m->epoint(e.e, e.tj), p.m->etangent(e.e, e.tj))) * s, r = P - hold(c, e.t); return rest(r.x * D8(T.x / tt) + r.y * D8(T.y / tt)); }
      if (e.k == End::Cusp) { const Outer &o = L.outer[c.o]; const Surf<double> &S = p.m->ev().surf(p.m->F[o.face].surf); const At a = L.at(c, e.t); V2 G; D8 h; hold(c, e.t, &G, &h); const Bend<D8> b = bend(E.surf(p.m->F[o.face].surf), a.uv); const D8 k = along_sight(b, v[c.part].to_eye(b.X)); return rest(k - h * D8(along_sight_d(S, p.v, a.uv, G))) * D8(-1 / along_sight_d(S, p.v, a.uv, a.d)); }
      const Cur &o = L.cur[e.j]; V3 B; L.image(o, e.tj, &B); const Vec3<D8> mine = hold(c, e.t); Vec3<D8> r = hold(o, e.tj) - mine;
      if (e.k == End::Cross) { const double D = crs(T, B); if (!(std::fabs(D) > 1e-9 * len(T) * len(B))) return none(); return rest((r.x * D8(B.y) - r.y * D8(B.x)) * D8(1 / D)); }
      if (e.tj == o.a || e.tj == o.b) { const D8 s = slide(e.j, e.tj == o.a ? o.ea : o.eb); r = r + Vec3<D8>(B) * s; } D8 z(0.0); for (int k = 0; k < NP; k++) { const double x = r.x.d[k], y = r.y.d[k], off = std::fabs(T.x * y - T.y * x) / std::sqrt(tt); z.d[k] = off <= 1e-7 * (std::hypot(x, y) + std::hypot(mine.x.d[k], mine.y.d[k])) ? (x * T.x + y * T.y) / tt : std::nan(""); } return z; }      // stays on the curve or not
  };
  void rates(const Stretch &s, const std::vector<double> &at, double *out) const {      // at: places 0 .. 1 of the piece; out: n x parameters x 2
    const Model &m = *parts[0]->m; for (auto &p : parts) if (p->m != &m) throw std::invalid_argument("derivatives of a drawing need all parts in one model"); const auto p0 = m.pvals(); const int np = (int)p0.size(); const Cur &c = cur[s.cur];
    for (int k0 = 0; k0 < np; k0 += NP) { const int k1 = std::min(np, k0 + NP); std::vector<D8> pv(p0.begin(), p0.end()); for (int k = k0; k < k1; k++) pv[k].d[k - k0] = 1; Eval<D8> E(m, pv, &m.ev()); Rates R(*this, E); End ea = s.a, eb = s.b; const double w = c.b - c.a; if (c.closed && eb.t > c.b) eb.t -= w; const D8 a = R.slide(s.cur, ea), b = R.slide(s.cur, eb);
      for (size_t i = 0; i < at.size(); i++) { const double t = s.a.t + (s.b.t - s.a.t) * at[i], u = c.closed && t > c.b ? t - w : t; V3 T; image(c, u, &T); const Vec3<D8> P = R.hold(c, u); for (int k = k0; k < k1; k++) { const int j = k - k0; const double dt = (at[i] < 1 ? a.d[j] * (1 - at[i]) : 0) + (at[i] > 0 ? b.d[j] * at[i] : 0); out[2 * (i * np + k)] = P.x.d[j] + T.x * dt; out[2 * (i * np + k) + 1] = P.y.d[j] + T.y * dt; } } } }
};
struct Drawn { std::vector<py::object> keep; std::unique_ptr<Lines> L; const Stretch &piece(int i) const { return L->out.at(i); } };
py::array_t<double> rows(const std::vector<double> &v, size_t k) { py::array_t<double> a({(py::ssize_t)(v.size() / k), (py::ssize_t)k}); std::copy(v.begin(), v.end(), a.mutable_data()); return a; }
}  // namespace
void bind_hlr(py::module_ &mod) {
  py::class_<Drawn>(mod, "Drawn")
    .def(py::init([](const py::list &parts, py::object dir, py::object up, py::object origin, py::object dist, double angle) {
      Sight s; s.dir = e3(dir); s.up = e3(up); s.o = e3(origin); s.eye = !dist.is_none(); if (s.eye) s.f = ex(dist); auto D = std::make_unique<Drawn>(); std::vector<std::unique_ptr<Part>> P; for (auto h : parts) { auto t = py::reinterpret_borrow<py::tuple>(h); D->keep.push_back(t[0]); auto p = std::make_unique<Part>(); p->m = &t[0].cast<const Model &>(); p->body = t[1].cast<Body>(); const auto M = t[2].cast<std::vector<std::vector<double>>>(); for (int i = 0; i < 3; i++) for (int j = 0; j < 4; j++) p->M[i][j] = M.at(i).at(j); P.push_back(std::move(p)); }
      if (P.empty()) throw std::invalid_argument("project: the assembly is empty"); D->L = std::make_unique<Lines>(std::move(P), s, angle); return D; }))
    // (part, entity kind 1 edge or 2 face, its number, class, state, form, its numbers, range of the parameter, kinds of the ends)
    .def("pieces", [](const Drawn &D) { py::list r; const Lines &L = *D.L; for (auto &s : L.out) { const Cur &c = L.cur[s.cur]; V3 q[3]; double s0, s1; std::string form = c.straight ? "line" : "curve"; std::vector<double> v; if (L.ellipse(c, q, s0, s1)) { form = "ellipse"; for (auto &x : q) { v.push_back(x.x); v.push_back(x.y); } v.push_back(s0 + s1 * s.a.t); v.push_back(s0 + s1 * s.b.t); }
        r.append(py::make_tuple(c.part, c.o >= 0 ? 2 : 1, c.o >= 0 ? L.outer[c.o].face : c.e, (int)c.cls, s.state, form, v, py::make_tuple(s.a.t, s.b.t), py::make_tuple((int)s.a.k, (int)s.b.k))); } return r; })
    .def("points", [](const Drawn &D, int i, const std::vector<double> &at) { const Stretch &s = D.piece(i); std::vector<double> r; for (double w : at) { V3 T; const V3 P = D.L->image(D.L->cur[s.cur], w == 1 ? s.b.t : s.a.t + (s.b.t - s.a.t) * w, &T); T = T * (s.b.t - s.a.t); for (double x : {P.x, P.y, P.z, T.x, T.y, T.z}) r.push_back(x); } return rows(r, 6); })
    .def("rates", [](const Drawn &D, int i, const std::vector<double> &at) { const size_t np = D.L->parts[0]->m->g.params.size(); py::array_t<double> r({(py::ssize_t)at.size(), (py::ssize_t)np, (py::ssize_t)2}); if (np) D.L->rates(D.piece(i), at, r.mutable_data()); return r; })
    .def_property_readonly("frame", [](const Drawn &D) { const View<double> v = look<double>(D.L->sight, std::array<std::array<double, 4>, 3>{{{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}}}, [](const auto &e) { return val(e); }); std::vector<double> r; for (auto &x : {v.o, v.x, v.y, v.w}) for (int k = 0; k < 3; k++) r.push_back(x[k]); return py::make_tuple(rows(r, 3), v.eye ? py::object(py::float_(v.f)) : py::object(py::none())); })
    .def_property_readonly("overlap", [](const Drawn &D) { return D.L->overlap; }).def_property_readonly("rays", [](const Drawn &D) { return D.L->rays; }).def_property_readonly("size", [](const Drawn &D) { return D.L->size; });
}
}  // namespace sc
