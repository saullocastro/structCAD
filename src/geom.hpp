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

enum class CT { Line, Ellipse, Nurbs };
template <class P> struct Curve {
  CT type = CT::Line; Vec3<P> o, ex, ey; P a{0.0}, b{0.0};  // Line: o + t ex ; Ellipse: o + a cos t ex + b sin t ey
  double t0 = 0, t1 = 1;                                    // nominal window
  int p = 0; Knots k; std::vector<Vec3<P>> cp; std::vector<P> w;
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
    using J = Jet<P, 2>; auto r = eval<J>(J(u, 0), J(v, 1)); X = {r.x.v, r.y.v, r.z.v};
    Su = {r.x.d[0], r.y.d[0], r.z.d[0]}; Sv = {r.x.d[1], r.y.d[1], r.z.d[1]}; }
  // NURBS point and first derivatives at a fixed chart point: only the control points and weights carry parameter derivatives
  void d1_fixed(double u, double v, Vec3<P> &X, Vec3<P> &Su, Vec3<P> &Sv) const {
    using J = Jet<double, 1>; int s = find_span(*ku, pu, nu, u), q = find_span(*kv, pv, nv, v); J N[16], M[16]; basis(*ku, pu, s, J(u, 0), N); basis(*kv, pv, q, J(v, 0), M);
    Vec3<P> A, Au, Av; P W(0.0), Wu(0.0), Wv(0.0);
    for (int i = 0; i <= pu; i++) { Vec3<P> r, rv; P z(0.0), zv(0.0);
      for (int j = 0; j <= pv; j++) { int id = (s - pu + i) * nv + q - pv + j; if (w.empty()) { r += cp[id] * P(M[j].v); rv += cp[id] * P(M[j].d[0]); } else { Vec3<P> h = cp[id] * w[id]; r += h * P(M[j].v); rv += h * P(M[j].d[0]); z += w[id] * P(M[j].v); zv += w[id] * P(M[j].d[0]); } }
      A += r * P(N[i].v); Au += r * P(N[i].d[0]); Av += rv * P(N[i].v); if (!w.empty()) { W += z * P(N[i].v); Wu += z * P(N[i].d[0]); Wv += zv * P(N[i].v); } }
    if (w.empty()) { X = A; Su = Au; Sv = Av; return; }
    P k = P(1.0) / W; X = A * k; Su = (Au - X * Wu) * k; Sv = (Av - X * Wv) * k; }
  Vec3<P> normal(const P &u, const P &v) const {            // unit chart normal Su x Sv
    if (type == ST::Plane) return unit(cross(ex, ey));
    if (type == ST::Sphere) return (eval<P>(u, v) - o) * (dot(cross(val(ex), val(ey)), val(ez)) > 0 ? P(1.0) : P(-1.0)) * (P(1.0) / a);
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
template <class P> struct Proj {
  static void uv(const Surf<P> &s, const Surf<double> &s0, const Vec3<P> &X, const V2 *guess, P &u, P &v) {
    V2 c = project(s0, val(X), guess); V3 x, a, b; s0.d1(c.u, c.v, x, a, b);
    if (s0.type == ST::Apex && c.u == 0 && c.v == 0) { u = v = P(0.0); return; }
    double aa = dot(a, a), ab = dot(a, b), bb = dot(b, b), D = aa * bb - ab * ab; if (!(D > 0)) { u = c.u; v = c.v; return; }
    Vec3<P> r = X - s.template eval<P>(P(c.u), P(c.v)); P ra = dot(Vec3<P>(a), r), rb = dot(Vec3<P>(b), r);
    u = P(c.u) + (ra * P(bb) - rb * P(ab)) * P(1 / D); v = P(c.v) + (rb * P(aa) - ra * P(ab)) * P(1 / D); }
  static P t(const Curve<P> &c, const Curve<double> &c0, const Vec3<P> &X, const double *guess) {
    double q = project(c0, val(X), guess); V3 d = c0.d1(q); Vec3<P> r = X - c.template eval<P>(P(q));
    return P(q) + dot(Vec3<P>(d), r) * P(1 / dot(d, d)); }
};
template <> struct Proj<double> {
  static void uv(const Surf<double> &s, const Surf<double> &, const V3 &X, const V2 *g, double &u, double &v) { V2 c = project(s, X, g); u = c.u; v = c.v; }
  static double t(const Curve<double> &c, const Curve<double> &, const V3 &X, const double *g) { return project(c, X, g); }
};
}  // namespace sc
