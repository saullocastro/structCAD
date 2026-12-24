// Curves and surfaces with parametric definition data. One templated evaluation per type; all derivatives come from AD.
#pragma once
#include "core.hpp"

namespace sc {
using Knots = std::shared_ptr<const std::vector<double>>;

// B-spline basis functions of degree p at u (Cox - de Boor), any scalar type
inline int find_span(const std::vector<double> &U, int p, int n, double u) {   // n = number of control points
  if (u >= U[n]) { int i = n - 1; while (i > p && U[i] >= U[n]) i--; return i; }
  if (u <= U[p]) { int i = p; while (i < n - 1 && U[i + 1] <= U[p]) i++; return i; }
  return int(std::upper_bound(U.begin() + p, U.begin() + n + 1, u) - U.begin()) - 1; }
template <class U> void basis(const std::vector<double> &K, int p, int s, const U &u, U *N) {
  U l[16], r[16]; N[0] = U(1.0);
  for (int j = 1; j <= p; j++) {
    l[j] = u - U(K[s + 1 - j]); r[j] = U(K[s + j]) - u; U sv(0.0);
    for (int k = 0; k < j; k++) { double den = K[s + k + 1] - K[s + 1 - j + k]; U t = N[k] * U(1.0 / den);
      N[k] = sv + r[k + 1] * t; sv = l[j - k] * t; }
    N[j] = sv; } }

// knots where a spline is less than five times differentiable, with the ends
inline std::vector<double> rough(const std::vector<double> &k, int p) { std::vector<double> r{k[p]}; const size_t n = k.size() - p - 1; for (size_t i = p + 1, j; i < n; i = j) { j = i; while (j < n && k[j] == k[i]) j++; if (p - (int)(j - i) < 5) r.push_back(k[i]); } r.push_back(k[n]); return r; }
// values and derivatives up to order o <= 2 of the nonzero basis functions; derivatives from the functions of lower degree
inline void basis_d(const std::vector<double> &K, int p, int s, double u, int o, double (*N)[16]) {
  basis(K, p, s, u, N[0]); if (o < 1) return; double L[16], Q[16]; for (int k = 1; k <= o; k++) for (int j = 0; j <= p; j++) N[k][j] = 0;
  auto down = [&](const double *lo, int q, double *out) { for (int j = 0; j <= q; j++) { int i = s - q + j; double a = K[i + q] - K[i], b = K[i + q + 1] - K[i + 1]; out[j] = (j > 0 && a > 0 ? q * lo[j - 1] / a : 0) - (j < q && b > 0 ? q * lo[j] / b : 0); } };   // from degree q - 1 to the derivative at degree q
  if (p >= 1) { basis(K, p - 1, s, u, L); down(L, p, N[1]); } if (o >= 2 && p >= 2) { double D[16]; basis(K, p - 2, s, u, Q); down(Q, p - 1, D); down(D, p, N[2]); } }

enum class CT { Line, Ellipse, Nurbs };
template <class P> struct Curve {
  CT type = CT::Line; Vec3<P> o, ex, ey; P a{0.0}, b{0.0};  // Line: o + t ex ; Ellipse: o + a cos t ex + b sin t ey
  double t0 = 0, t1 = 1;                                    // nominal window
  int p = 0; Knots k; std::vector<Vec3<P>> cp; std::vector<P> w;
  std::vector<P> T;                                         // breakpoints of a spline in Bezier form whose parameters move with the design (not mapped)
  template <class U> Vec3<U> eval(const U &t) const {
    if (type == CT::Line) return Vec3<U>(o) + Vec3<U>(ex) * t;
    if (type == CT::Ellipse) return Vec3<U>(o) + Vec3<U>(ex) * (U(a) * cos(t)) + Vec3<U>(ey) * (U(b) * sin(t));
    int s = find_span(*k, p, (int)cp.size(), val(t)); U N[16]; basis(*k, p, s, t, N); Vec3<U> r; U den(0.0);
    for (int i = 0; i <= p; i++) { U c = N[i]; if (!w.empty()) { c = c * U(w[s - p + i]); den += c; } r += Vec3<U>(cp[s - p + i]) * c; }
    return w.empty() ? r : r * (U(1.0) / den); }
  // derivative with respect to t
  Vec3<P> d1(const P &t) const { using J = Jet<P, 1>; auto r = eval<J>(J(t, 0)); return {r.x.d[0], r.y.d[0], r.z.d[0]}; }
  template <class F> auto map(F f) const {
    using Q = decltype(f(a)); Curve<Q> c; c.type = type; c.o = f(o); c.ex = f(ex); c.ey = f(ey); c.a = f(a); c.b = f(b);
    c.t0 = t0; c.t1 = t1; c.p = p; c.k = k; for (auto &q : cp) c.cp.push_back(f(q)); for (auto &q : w) c.w.push_back(f(q)); return c; }
};
double project(const Curve<double> &c, const V3 &X, const double *guess = nullptr);

enum class ST { Plane, Cone, Apex, Sphere, Torus, Nurbs };
template <class P> struct Surf {
  ST type = ST::Plane; Vec3<P> o, ex, ey, ez; P a{0.0}, b{0.0};
  // Plane: o + u ex + v ey
  // Cone (cylinder when b=0): o + (a + b v)(cos u ex + sin u ey) + v ez ; b = tan(half angle)
  // Apex: developed cone, half angle a: s=|(u,v)|, th=atan2(v,u)/sin a: o + s (sin a (cos th ex + sin th ey) + cos a ez)
  // Sphere radius a, stereographic chart centred on the pole +ez;  Torus: major a, minor b
  // Nurbs: optionally offset along its unit normal by `off`
  double u0 = 0, u1 = 1, v0 = 0, v1 = 1;                    // nominal window
  int pu = 0, pv = 0, nu = 0, nv = 0; Knots ku, kv; std::vector<Vec3<P>> cp; std::vector<P> w; bool hasoff = false; P off{0.0};
  mutable std::shared_ptr<std::vector<std::pair<V2, V3>>> grid;   // seeds for projection (double only)

  template <class U> Vec3<U> nurbs(const U &u, const U &v) const {
    int s = find_span(*ku, pu, nu, val(u)), q = find_span(*kv, pv, nv, val(v)); U N[16], M[16];
    basis(*ku, pu, s, u, N); basis(*kv, pv, q, v, M); Vec3<U> r; U den(0.0);
    for (int i = 0; i <= pu; i++) { Vec3<U> ri; U di(0.0);
      for (int j = 0; j <= pv; j++) { int id = (s - pu + i) * nv + q - pv + j; U c = M[j]; if (!w.empty()) { c = c * U(w[id]); di += c; } ri += Vec3<U>(cp[id]) * c; }
      r += ri * N[i]; if (!w.empty()) den += di * N[i]; }
    return w.empty() ? r : r * (U(1.0) / den); }
  template <class U> Vec3<U> eval(const U &u, const U &v) const {
    using VU = Vec3<U>;
    switch (type) {
      case ST::Plane: return VU(o) + VU(ex) * u + VU(ey) * v;
      case ST::Cone: { U r = U(a) + U(b) * v; return VU(o) + VU(ex) * (r * cos(u)) + VU(ey) * (r * sin(u)) + VU(ez) * v; }
      case ST::Apex: { if (val(u) == 0 && val(v) == 0) return VU(o);
        U s = sqrt(u * u + v * v), sa = sin(U(a)), th = atan2(v, u) / sa, q = s * sa;
        return VU(o) + VU(ex) * (q * cos(th)) + VU(ey) * (q * sin(th)) + VU(ez) * (s * cos(U(a))); }
      case ST::Sphere: { U q = u * u + v * v, f = U(a) / (U(1.0) + q); return VU(o) + VU(ex) * (f * u * U(2.0)) + VU(ey) * (f * v * U(2.0)) + VU(ez) * (f * (U(1.0) - q)); }
      case ST::Torus: { U r = U(a) + U(b) * cos(v); return VU(o) + VU(ex) * (r * cos(u)) + VU(ey) * (r * sin(u)) + VU(ez) * (U(b) * sin(v)); }
      case ST::Nurbs: {
        if (!hasoff) return nurbs(u, v);
        using J = Jet<U, 2>; auto r = nurbs<J>(J(u, 0), J(v, 1)); VU su(r.x.d[0], r.y.d[0], r.z.d[0]), sv(r.x.d[1], r.y.d[1], r.z.d[1]);
        return VU(r.x.v, r.y.v, r.z.v) + unit(cross(su, sv)) * U(off); } }
    return VU(); }
  void d1(const P &u, const P &v, Vec3<P> &X, Vec3<P> &Su, Vec3<P> &Sv) const {
    switch (type) {                                         // written out: these are evaluated millions of times
      case ST::Plane: X = o + ex * u + ey * v; Su = ex; Sv = ey; return;
      case ST::Cone: { const P c = cos(u), s = sin(u), r = a + b * v; const Vec3<P> e = ex * c + ey * s; X = o + e * r + ez * v; Su = (ey * c - ex * s) * r; Sv = e * b + ez; return; }
      case ST::Torus: { const P c = cos(u), s = sin(u), bc = b * cos(v), bs = b * sin(v), r = a + bc; const Vec3<P> e = ex * c + ey * s; X = o + e * r + ez * bs; Su = (ey * c - ex * s) * r; Sv = ez * bc - e * bs; return; }
      case ST::Sphere: { const P w = u * u + v * v, q = P(1.0) / (P(1.0) + w), f = a * q, f2 = f * P(2.0), g = f2 * q * P(2.0); X = o + ex * (f2 * u) + ey * (f2 * v) + ez * (f * (P(1.0) - w)); Su = ex * (f2 - g * u * u) - ey * (g * u * v) - ez * (g * u); Sv = ey * (f2 - g * v * v) - ex * (g * u * v) - ez * (g * v); return; }
      case ST::Apex: { if (val(u) == 0 && val(v) == 0) break; const P s = sqrt(u * u + v * v), sa = sin(a), ca = cos(a), th = atan2(v, u) / sa, c = cos(th), d = sin(th), cu = u / s, cv = v / s; const Vec3<P> e = ex * c + ey * d, g = ey * c - ex * d, D = e * sa + ez * ca; X = o + D * s; Su = D * cu - g * cv; Sv = D * cv + g * cu; return; }
      default: break; }
    using J = Jet<P, 2>; auto r = eval<J>(J(u, 0), J(v, 1)); X = {r.x.v, r.y.v, r.z.v};
    Su = {r.x.d[0], r.y.d[0], r.z.d[0]}; Sv = {r.x.d[1], r.y.d[1], r.z.d[1]}; }
  // NURBS point and first derivatives at a fixed chart point, offset included: only control points, weights and offset carry parameter derivatives
  // A[k][l] = d^(k+l) S / du^k dv^l of the surface without offset, up to total order o <= 2
  void derivs(double u, double v, int o, Vec3<P> A[3][3]) const {
    double N[3][16], M[3][16]; const int s = find_span(*ku, pu, nu, u), q = find_span(*kv, pv, nv, v); basis_d(*ku, pu, s, u, o, N); basis_d(*kv, pv, q, v, o, M); P W[3][3]; for (auto &r : W) for (auto &x : r) x = P(0.0);
    for (int i = 0; i <= pu; i++) { Vec3<P> r[3]; P z[3] = {P(0.0), P(0.0), P(0.0)};
      for (int j = 0; j <= pv; j++) { int id = (s - pu + i) * nv + q - pv + j; if (w.empty()) for (int k = 0; k <= o; k++) r[k] += cp[id] * P(M[k][j]); else { const Vec3<P> h = cp[id] * w[id]; for (int k = 0; k <= o; k++) { P b(M[k][j]); r[k] += h * b; z[k] += w[id] * b; } } }
      for (int k = 0; k <= o; k++) for (int l = 0; k + l <= o; l++) { P b(N[k][i]); A[k][l] += r[l] * b; if (!w.empty()) W[k][l] += z[l] * b; } }
    if (w.empty()) return;
    P g = P(1.0) / W[0][0], two(2.0); A[0][0] = A[0][0] * g; if (o < 1) return; const Vec3<P> Y = A[0][0]; A[1][0] = (A[1][0] - Y * W[1][0]) * g; A[0][1] = (A[0][1] - Y * W[0][1]) * g; if (o < 2) return;
    A[2][0] = (A[2][0] - A[1][0] * (two * W[1][0]) - Y * W[2][0]) * g; A[1][1] = (A[1][1] - A[1][0] * W[0][1] - A[0][1] * W[1][0] - Y * W[1][1]) * g; A[0][2] = (A[0][2] - A[0][1] * (two * W[0][1]) - Y * W[0][2]) * g; }
  void d1_fixed(double u, double v, Vec3<P> &X, Vec3<P> &Su, Vec3<P> &Sv) const {
    Vec3<P> A[3][3]; derivs(u, v, hasoff ? 2 : 1, A);
    X = A[0][0]; Su = A[1][0]; Sv = A[0][1]; if (!hasoff) return;
    Vec3<P> c = cross(Su, Sv); P g = P(1.0) / norm(c); Vec3<P> n = c * g; auto dn = [&](const Vec3<P> &e) { return (e - n * dot(n, e)) * (g * off); };
    Vec3<P> a = dn(cross(A[2][0], Sv) + cross(Su, A[1][1])), b = dn(cross(A[1][1], Sv) + cross(Su, A[0][2])); X = X + n * off; Su = Su + a; Sv = Sv + b; }
  Vec3<P> normal(const P &u, const P &v) const {            // unit chart normal Su x Sv
    if (type == ST::Plane) return unit(cross(ex, ey));
    if (type == ST::Sphere) return (eval<P>(u, v) - o) * (dot(cross(val(ex), val(ey)), val(ez)) > 0 ? P(1.0) : P(-1.0)) * (P(1.0) / a);
    if (type == ST::Nurbs) { using J = Jet<P, 2>; auto r = nurbs<J>(J(u, 0), J(v, 1)); const Vec3<P> Su(r.x.d[0], r.y.d[0], r.z.d[0]), Sv(r.x.d[1], r.y.d[1], r.z.d[1]);
      const double u0 = (*ku)[pu], du = (*ku)[nu] - u0, v0 = (*kv)[pv], dv = (*kv)[nv] - v0, la = norm(val(Su)) * du, lb = norm(val(Sv)) * dv; if (std::min(la, lb) > 1e-8 * std::max(la, lb)) return unit(cross(Su, Sv));
      // at a pole: the limit; next to a side where S_u = 0, S_u is (v - v_side) S_uv
      Vec3<P> A[3][3]; derivs(val(u), val(v), 2, A); return la < lb ? unit(cross(A[1][1], A[0][1])) * P(val(v) < v0 + 0.5 * dv ? 1.0 : -1.0) : unit(cross(A[1][0], A[1][1])) * P(val(u) < u0 + 0.5 * du ? 1.0 : -1.0); }
    Vec3<P> X, Su, Sv; d1(u, v, X, Su, Sv); return unit(cross(Su, Sv)); }
  template <class F> auto map(F f) const {
    using Q = decltype(f(a)); Surf<Q> c; c.type = type; c.o = f(o); c.ex = f(ex); c.ey = f(ey); c.ez = f(ez); c.a = f(a); c.b = f(b);
    c.u0 = u0; c.u1 = u1; c.v0 = v0; c.v1 = v1; c.pu = pu; c.pv = pv; c.nu = nu; c.nv = nv; c.ku = ku; c.kv = kv; c.hasoff = hasoff; c.off = f(off);
    c.cp.reserve(cp.size()); for (auto &q : cp) c.cp.push_back(f(q)); for (auto &q : w) c.w.push_back(f(q)); return c; }
};
// closest point; inside=false when the foot is on the border of a bounded chart and the residual is not normal to the surface
V2 project(const Surf<double> &s, const V3 &X, const V2 *guess = nullptr, bool *inside = nullptr);
// signed distance along the chart normal
double sdist(const Surf<double> &s, const V3 &X, V2 *uv = nullptr, bool *inside = nullptr, const V2 *guess = nullptr);

// (u,v) of a point lying on the surface: solved in double, then one Gauss-Newton step with P (exact first derivatives)
// NURBS point and derivatives at a chart point that varies with the parameters. P holds first derivatives at most, so the Taylor
// step from the fixed point is exact; it avoids nested derivatives of the control points.
template <class P> void d1_vary(const Surf<P> &s, const Surf<double> &s0, const P &u, const P &v, Vec3<P> &X, Vec3<P> &Su, Vec3<P> &Sv) {
  const double a = val(u), b = val(v); s.d1_fixed(a, b, X, Su, Sv); P du = u - P(a), dv = v - P(b); X += Su * du + Sv * dv;
  if (!s.hasoff) { V3 d[3][3]; s0.derivs(a, b, 2, d); Su += Vec3<P>(d[2][0]) * du + Vec3<P>(d[1][1]) * dv; Sv += Vec3<P>(d[1][1]) * du + Vec3<P>(d[0][2]) * dv; return; }
  using I = Jet<double, 2>; using J = Jet<I, 2>; J p, q; p.v = I(a, 0); p.d[0] = I(1.0); q.v = I(b, 1); q.d[1] = I(1.0); auto r = s0.template eval<J>(p, q);
  auto d2 = [&](int i, int j) { return Vec3<P>(V3(r.x.d[i].d[j], r.y.d[i].d[j], r.z.d[i].d[j])); }; Su += d2(0, 0) * du + d2(0, 1) * dv; Sv += d2(0, 1) * du + d2(1, 1) * dv; }

template <class P> struct Proj {
  static Vec3<P> fixed(const Surf<P> &s, const V2 &c) { if (s.type != ST::Nurbs) return s.template eval<P>(P(c.u), P(c.v)); Vec3<P> X, a, b; s.d1_fixed(c.u, c.v, X, a, b); return X; }
  static void uv(const Surf<P> &s, const Surf<double> &s0, const Vec3<P> &X, const V2 *guess, P &u, P &v) {
    V2 c = project(s0, val(X), guess); V3 x, a, b; s0.d1(c.u, c.v, x, a, b);
    if (s0.type == ST::Apex && c.u == 0 && c.v == 0) { u = v = P(0.0); return; }
    double aa = dot(a, a), ab = dot(a, b), bb = dot(b, b), D = aa * bb - ab * ab; if (!(D > 0)) { u = c.u; v = c.v; return; }
    Vec3<P> r = X - fixed(s, c); P ra = dot(Vec3<P>(a), r), rb = dot(Vec3<P>(b), r);
    u = P(c.u) + (ra * P(bb) - rb * P(ab)) * P(1 / D); v = P(c.v) + (rb * P(aa) - ra * P(ab)) * P(1 / D); }
  static P t(const Curve<P> &c, const Curve<double> &c0, const Vec3<P> &X, const double *guess) {
    double q = project(c0, val(X), guess); V3 d = c0.d1(q); Vec3<P> r = X - c.template eval<P>(P(q));
    return P(q) + dot(Vec3<P>(d), r) * P(1 / dot(d, d)); }
};
template <> struct Proj<double> {
  static V3 fixed(const Surf<double> &s, const V2 &c) { return s.eval<double>(c.u, c.v); }
  static void uv(const Surf<double> &s, const Surf<double> &, const V3 &X, const V2 *g, double &u, double &v) { V2 c = project(s, X, g); u = c.u; v = c.v; }
  static double t(const Curve<double> &c, const Curve<double> &, const V3 &X, const double *g) { return project(c, X, g); }
};
}  // namespace sc
