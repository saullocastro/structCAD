// Curves and surfaces with parametric definition data. One templated evaluation per type; all derivatives come from AD.
#pragma once
#include <atomic>
#include "core.hpp"
#include "weights.hpp"

namespace sc {
// Cosine and sine of a chart: the seams of cylinders lie at a quarter of a turn, where libraries work out many digits (glibc 2.17: 40 times longer). The values are the same, to the last bit.
// Next to 1 to 4 quarter turns, where circles are divided, the library takes many times longer; there the first terms in the distance r from the quarter turn are exact to rounding.
inline int quarter(double u, double &r) {      // u >= 0; 0: not next to one
  static const double hi[5] = {0, 0.5 * PI, PI, 4.71238898038468985769, 2 * PI}, lo[5] = {0, 6.123233995736766e-17, 1.2246467991473532e-16, 1.8369701987210297e-16, 2.4492935982947064e-16};
  const double q = u * (2 / PI); if (!(q > 0.5 && q < 4.5)) return 0; const int k = (int)(q + 0.5); if (std::fabs(q - k) > 1e-6) return 0; r = (u - hi[k]) - lo[k]; return k; }
inline double cos_of(double u) { double r = 0; const int k = u == 0 ? 4 : quarter(std::fabs(u), r); if (!k) return std::cos(u); return k == 1 ? -r * (1 - r * r / 6) : k == 3 ? r * (1 - r * r / 6) : (k == 2 ? -1 : 1) * (1 - 0.5 * r * r); }
inline double sin_of(double u) { double r; if (u == 0) return u; const int k = quarter(std::fabs(u), r); if (!k) return std::sin(u); const double s = k == 1 ? 1 - 0.5 * r * r : k == 3 ? 0.5 * r * r - 1 : (k == 2 ? -r : r) * (1 - r * r / 6); return u < 0 ? -s : s; }
template <class T, int N> Jet<T, N> cos_of(const Jet<T, N> &a) { return a.chain(cos_of(a.v), -sin_of(a.v)); }
template <class T, int N> Jet<T, N> sin_of(const Jet<T, N> &a) { return a.chain(sin_of(a.v), cos_of(a.v)); }
inline Expr cos_of(const Expr &a) { return cos(a); }
inline Expr sin_of(const Expr &a) { return sin(a); }
using Knots = std::shared_ptr<const std::vector<double>>;

// B-spline basis functions of degree p at u (Cox - de Boor), any scalar type
inline int find_span(const std::vector<double> &U, int p, int n, double u) {   // n = number of control points; a value that is not a number stays one, in the last span
  if (!(u < U[n])) { int i = n - 1; while (i > p && U[i] >= U[n]) i--; return i; }
  if (u <= U[p]) { int i = p; while (i < n - 1 && U[i + 1] <= U[p]) i++; return i; }
  return int(std::upper_bound(U.begin() + p, U.begin() + n + 1, u) - U.begin()) - 1; }
template <class U> void basis(const std::vector<double> &K, int p, int s, const U &u, U *N) {
  U l[16], r[16]; N[0] = U(1.0);
  for (int j = 1; j <= p; j++) {
    l[j] = u - U(K[s + 1 - j]); r[j] = U(K[s + j]) - u; U sv(0.0);
    for (int k = 0; k < j; k++) { double den = K[s + k + 1] - K[s + 1 - j + k]; U t = N[k] * U(1.0 / den);
      N[k] = sv + r[k + 1] * t; sv = l[j - k] * t; }
    N[j] = sv; } }

// The same in plain numbers. k: knot at the start of the span; P: degree, or 0 for p
template <int P> inline void basis_fixed(const double *k, int p, double u, double *N) {
  if (P) p = P; double T[16]; N[0] = 1;
  #pragma GCC unroll 4
  for (int j = 1; j <= p; j++) { double q = 0;
    #pragma GCC unroll 8
    for (int i = 0; i < j; i++) T[i] = N[i] * (1.0 / (k[i + 1] - k[1 - j + i]));
    #pragma GCC unroll 8
    for (int i = 0; i < j; i++) { N[i] = q + (k[i + 1] - u) * T[i]; q = (u - k[1 - j + i]) * T[i]; }
    N[j] = q; } }
// The divisors belong to the knots: their reciprocals are kept for every span that has been used, p (p + 1) / 2 numbers each.
struct Spans { std::shared_ptr<const std::vector<double>> k; int p = 0; std::unique_ptr<double[]> r; std::vector<char> have; };      // r: set only where have is 1, as many curves are evaluated at a few places only
void basis_known(const std::shared_ptr<const std::vector<double>> &K, int p, int s, double u, double *N, std::shared_ptr<Spans> &S);
template <> inline void basis<double>(const std::vector<double> &K, int p, int s, const double &u, double *N) { const double *k = K.data() + s; if (p == 3) basis_fixed<3>(k, p, u, N); else if (p == 2) basis_fixed<2>(k, p, u, N); else if (p == 1) basis_fixed<1>(k, p, u, N); else basis_fixed<0>(k, p, u, N); }

// knots where a spline is less than five times differentiable, with the ends
inline std::vector<double> rough(const std::vector<double> &k, int p, int smooth = 5) {      // knots where fewer than `smooth` derivatives are continuous
  std::vector<double> r{k[p]}; const size_t n = k.size() - p - 1; for (size_t i = p + 1, j; i < n; i = j) { j = i; while (j < n && k[j] == k[i]) j++; if (p - (int)(j - i) < smooth) r.push_back(k[i]); } r.push_back(k[n]); return r; }
// Values and derivatives up to order o <= 2 of the nonzero basis functions. The quotients of the recursion at the last degree, T, are those of the derivative: N'[i] = p (T[i - 1] - T[i]).
template <int P> inline void basis_d_fixed(const double *k, int p, double u, int o, double (*N)[16]) {
  if (P) p = P; double T[16], D[16], *B = N[0]; B[0] = 1; for (int q = 1; q <= o; q++) for (int i = 0; i <= p; i++) N[q][i] = 0;
  #pragma GCC unroll 5
  for (int j = 1; j <= p; j++) { double q = 0, h[16];
    #pragma GCC unroll 8
    for (int i = 0; i < j; i++) h[i] = 1.0 / (k[i + 1] - k[1 - j + i]), T[i] = B[i] * h[i];
    if (j == p && o >= 1) for (int i = 0; i < j; i++) { const double t = p * T[i]; N[1][i] -= t; N[1][i + 1] = t; }
    if (o >= 2 && j == p - 1) { for (int i = 0; i <= j; i++) D[i] = 0; for (int i = 0; i < j; i++) { const double t = j * T[i]; D[i] -= t; D[i + 1] = t; } }
    if (o >= 2 && j == p && p >= 2) for (int i = 0; i < j; i++) { const double t = p * D[i] * h[i]; N[2][i] -= t; N[2][i + 1] = t; }
    #pragma GCC unroll 8
    for (int i = 0; i < j; i++) { B[i] = q + (k[i + 1] - u) * T[i]; q = (u - k[1 - j + i]) * T[i]; }
    B[j] = q; } }
inline void basis_d(const std::vector<double> &K, int p, int s, double u, int o, double (*N)[16]) { const double *k = K.data() + s; if (p == 3) basis_d_fixed<3>(k, p, u, o, N); else if (p == 5) basis_d_fixed<5>(k, p, u, o, N); else basis_d_fixed<0>(k, p, u, o, N); }

enum class CT { Line, Ellipse, Nurbs };
// Taylor coefficients of the basis functions at u, the first M: T[k][i] times d^k, summed over k, is function i at u + d within the span
template <int M> inline void basis_taylor(const std::vector<double> &K, int p, int s, double u, double (*T)[16]) {
  double N[16][M] = {{1}}; for (int j = 1; j <= p; j++) { double z[M] = {0}; for (int k = 0; k < j; k++) { const double a = K[s + k + 1], b = K[s + 1 - j + k], h = 1 / (a - b), r = a - u, l = u - b; double t[M + 1]; t[0] = 0; for (int q = 0; q < M; q++) t[q + 1] = N[k][q] * h; for (int q = 0; q < M; q++) N[k][q] = z[q] + r * t[q + 1] - t[q], z[q] = l * t[q + 1] + t[q]; } for (int q = 0; q < M; q++) N[j][q] = z[q]; }
  for (int k = 0; k < M; k++) for (int i = 0; i <= p; i++) T[k][i] = N[i][k]; }
// Sum of points x(i), i <= p, times the basis functions at an expression u: a polynomial of u minus its value now, which is zero
template <class F> E3 along(const std::vector<double> &K, int p, int s, const Expr &u, const F &x) {
  double T[16][16]; if (u.isconst()) { basis(K, p, s, u.c, T[0]); return weighted(T[0], p + 1, x); }
  basis_taylor<16>(K, p, s, u.c, T); const Expr d = u - Expr(u.c); E3 r = weighted(T[p], p + 1, x); for (int k = p - 1; k >= 0; k--) r = weighted(T[k], p + 1, x) + r * d; return r; }
// its derivative with respect to u
template <class F> E3 along_d1(const std::vector<double> &K, int p, int s, const Expr &u, const F &x) {
  double T[16][16]; if (u.isconst()) { basis_taylor<2>(K, p, s, u.c, T); return weighted(T[1], p + 1, x); }
  basis_taylor<16>(K, p, s, u.c, T); for (int k = 2; k <= p; k++) for (int i = 0; i <= p; i++) T[k][i] *= k;
  const Expr d = u - Expr(u.c); E3 r = weighted(T[p], p + 1, x); for (int k = p - 1; k >= 1; k--) r = weighted(T[k], p + 1, x) + r * d; return r; }
template <class P> struct Curve {
  CT type = CT::Line; Vec3<P> o, ex, ey; P a{0.0}, b{0.0};  // Line: o + t ex ; Ellipse: o + a cos t ex + b sin t ey
  double t0 = 0, t1 = 1;                                    // nominal window
  int p = 0; Knots k; std::vector<Vec3<P>> cp; std::vector<P> w;
  mutable std::shared_ptr<Spans> spans;                     // for evaluation; belongs to the knots
  std::vector<P> T;                                         // breakpoints of a spline in Bezier form whose parameters move with the design (not mapped)
  template <class U> Vec3<U> eval(const U &t) const {
    if (type == CT::Line) return Vec3<U>(o) + Vec3<U>(ex) * t;
    if (type == CT::Ellipse) return Vec3<U>(o) + Vec3<U>(ex) * (U(a) * cos_of(t)) + Vec3<U>(ey) * (U(b) * sin_of(t));
    if constexpr (std::is_same<U, Expr>::value) if (w.empty()) { const int s = find_span(*k, p, (int)cp.size(), t.c); return along(*k, p, s, t, [&](size_t i) -> const E3 & { return cp[s - p + i]; }); }
    int s = find_span(*k, p, (int)cp.size(), val(t)); U N[16]; if constexpr (std::is_same<U, double>::value) basis_known(k, p, s, t, N, spans); else basis(*k, p, s, t, N); Vec3<U> r; U den(0.0);
    for (int i = 0; i <= p; i++) { U c = N[i]; if (!w.empty()) { c = c * U(w[s - p + i]); den += c; } r += Vec3<U>(cp[s - p + i]) * c; }
    return w.empty() ? r : r * (U(1.0) / den); }
  // derivative with respect to t
  Vec3<P> d1(const P &t) const { if (type == CT::Line) return ex; if constexpr (std::is_same<P, double>::value) { if (type == CT::Ellipse) return ey * (b * cos_of(t)) - ex * (a * sin_of(t)); V3 X, d; point_d1(t, X, d); return d; }
    if constexpr (std::is_same<P, Expr>::value) if (type == CT::Nurbs && w.empty()) { const int s = find_span(*k, p, (int)cp.size(), t.c); return along_d1(*k, p, s, t, [&](size_t i) -> const E3 & { return cp[s - p + i]; }); }
    using J = Jet<P, 1>; auto r = eval<J>(J(t, 0)); return {r.x.d[0], r.y.d[0], r.z.d[0]}; }
  // point and derivative at once, in plain numbers
  void point_d1(double t, V3 &X, V3 &d) const {
    static_assert(std::is_same<P, double>::value, ""); if (type != CT::Nurbs) { X = eval<double>(t); d = d1(t); return; }
    const int s = find_span(*k, p, (int)cp.size(), t); double N[3][16]; basis_d(*k, p, s, t, 1, N); X = d = V3(); double g = 0, h = 0;
    for (int i = 0; i <= p; i++) { const double q = w.empty() ? 1 : w[s - p + i], a = N[0][i] * q, b = N[1][i] * q; X += cp[s - p + i] * a; d += cp[s - p + i] * b; g += a; h += b; }
    if (!w.empty()) X = X * (1 / g), d = (d - X * h) * (1 / g); }
  template <class F> auto map(F f) const {
    using Q = decltype(f(a)); Curve<Q> c; c.type = type; c.o = f(o); c.ex = f(ex); c.ey = f(ey); c.a = f(a); c.b = f(b);
    c.t0 = t0; c.t1 = t1; c.p = p; c.k = k; for (auto &q : cp) c.cp.push_back(f(q)); for (auto &q : w) c.w.push_back(f(q)); return c; }
};
double project(const Curve<double> &c, const V3 &X, const double *guess = nullptr);

// Spline surface as Bezier patches, made when they are first needed: values and derivatives without divisions.
struct Patches {
  typedef double Q4 __attribute__((vector_size(32)));
  struct Dir { int p = 0; std::vector<double> a, b; std::vector<int> at; mutable std::atomic<int> last{0}; std::vector<double> E; std::vector<char> have;      // spans, index of a knot span, extraction matrices
    void init(const std::vector<double> &K, int deg, int n) { p = deg; at.assign(n + 1, -1); for (int s = p; s < n; s++) { if (!(K[s + 1] > K[s])) continue; at[s] = (int)a.size(); a.push_back(K[s]); b.push_back(K[s + 1]); } }
    void extract(const std::vector<double> &K, int s) {      // the matrix of the knot span s, when a patch needs it
      const int m = (p + 1) * (p + 1), i0 = at[s] * m; if (E.empty()) E.resize(a.size() * m), have.assign(a.size(), 0); if (have[at[s]]) return; have[at[s]] = 1;
        for (int j = 0; j <= p; j++) for (int c = 0; c <= p; c++) { double d[16]; for (int i = 0; i <= p; i++) d[i] = i == c; for (int r = 1; r <= p; r++) { const double t = r <= p - j ? K[s] : K[s + 1]; for (int i = p; i >= r; i--) { const int k = s - p + i; const double w = (t - K[k]) / (K[k + p - r + 1] - K[k]); d[i] = (1 - w) * d[i - 1] + w * d[i]; } } E[i0 + j * (p + 1) + c] = d[p]; } }
    int find(const std::vector<double> &K, int n, double u) const { int i = last.load(std::memory_order_relaxed); if (u >= a[i] && u < b[i]) return i; i = at[find_span(K, p, n, u)]; last.store(i, std::memory_order_relaxed); return i; }      // mostly the span of the last point
    void basis(int i, double u, int o, double (*N)[16]) const; };      // Bernstein polynomials and derivatives up to order o <= 2 with respect to the parameter
  Dir U, V; std::vector<std::vector<double>> net;
  void eval(int i, double u, int j, double v, int o, bool rational, V3 (*A)[3]) const;      // point and derivatives up to order o on the patch i, j
};

struct Seeds { int n = 0, m = 0; std::vector<V2> uv; std::vector<double> X, ball; std::vector<int> at; std::vector<V3> spine; };      // points of a surface on a grid of n by m cells; X: coordinates in blocks of 4 x, 4 y, 4 z, sorted by tiles of 4 by 4 points; at: their places in uv, -1: none; ball: centres and radii of 4 tiles each

enum class ST { Plane, Cone, Apex, Sphere, Torus, Nurbs };
template <class P> struct Surf {
  ST type = ST::Plane; Vec3<P> o, ex, ey, ez; P a{0.0}, b{0.0};
  // Plane: o + u ex + v ey
  // Cone (cylinder when b=0): o + (a + b v)(cos u ex + sin u ey) + v ez ; b = tan(half angle)
  // Apex: developed cone, half angle a: s=|(u,v)|, th=atan2(v,u)/sin a: o + s (sin a (cos th ex + sin th ey) + cos a ez)
  // Sphere radius a, stereographic chart centred on the pole +ez;  Torus: major a, minor b
  // Nurbs: optionally offset along its unit normal by `off`
  double u0 = 0, u1 = 1, v0 = 0, v1 = 1;                    // nominal window
  int pu = 0, pv = 0, nu = 0, nv = 0; Knots ku, kv; std::vector<Vec3<P>> cp; std::vector<P> w; bool hasoff = false; P off{0.0}; std::vector<Vec3<P>> spine;      // spine: of a folded pipe the curve about which the lines u = const are arcs, on the knots ku
  mutable std::shared_ptr<Seeds> grid;                      // seeds for projection (double only)
  mutable std::shared_ptr<Patches> bez;                      // the same for evaluation; both belong to the control points
  void fast(double u, double v, int o, V3 A[3][3]) const {   // derivs() for plain numbers
    if (!bez) { bez = std::make_shared<Patches>(); bez->U.init(*ku, pu, nu); bez->V.init(*kv, pv, nv); bez->net.resize(bez->U.a.size() * bez->V.a.size()); }
    const int a = bez->U.find(*ku, nu, u), b = bez->V.find(*kv, nv, v); if (bez->net[a * bez->V.a.size() + b].empty()) fill(a, b, u, v); bez->eval(a, u, b, v, o, !w.empty(), A); }
  void fill(int a, int b, double u, double v) const {        // control points of a patch, homogeneous
    Patches &B = *bez; const int m = pv + 1; auto &C = B.net[a * B.V.a.size() + b]; const int s = find_span(*ku, pu, nu, u), q = find_span(*kv, pv, nv, v); B.U.extract(*ku, s); B.V.extract(*kv, q); C.assign(4 * (pu + 1) * m, 0); const double *Eu = &B.U.E[a * (pu + 1) * (pu + 1)], *Ev = &B.V.E[b * m * m]; std::vector<double> T(4 * (pu + 1) * m, 0);
      for (int i = 0; i <= pu; i++) for (int l = 0; l < m; l++) for (int j = 0; j < m; j++) { const int id = (s - pu + i) * nv + q - pv + j; const double g = w.empty() ? 1 : val(w[id]), e = Ev[l * m + j] * g; const V3 c = val(cp[id]); double *t = &T[4 * (i * m + l)]; t[0] += e * c.x; t[1] += e * c.y; t[2] += e * c.z; t[3] += e; }
      for (int k = 0; k <= pu; k++) for (int i = 0; i <= pu; i++) for (int l = 0; l < 4 * m; l++) C[4 * k * m + l] += Eu[k * (pu + 1) + i] * T[4 * i * m + l]; }

  template <class U> Vec3<U> nurbs(const U &u, const U &v) const {
    if constexpr (std::is_same<U, double>::value && std::is_same<P, double>::value) { V3 A[3][3]; fast(u, v, 0, A); return A[0][0]; }
    int s = find_span(*ku, pu, nu, val(u)), q = find_span(*kv, pv, nv, val(v));
    if constexpr (std::is_same<U, Expr>::value) {            // a polynomial in both directions, for homogeneous coordinates
      const bool rat = !w.empty(); E3 x[16], y[16]; auto at = [&](int i, size_t j) { return (s - pu + i) * nv + q - pv + (int)j; };
      std::vector<E3> h; if (rat) for (int i = 0; i <= pu; i++) for (int j = 0; j <= pv; j++) h.push_back(cp[at(i, j)] * w[at(i, j)]);
      for (int i = 0; i <= pu; i++) { x[i] = along(*kv, pv, q, v, [&](size_t j) -> const E3 & { return rat ? h[i * (pv + 1) + j] : cp[at(i, j)]; }); if (rat) y[i] = along(*kv, pv, q, v, [&](size_t j) { return E3(w[at(i, j)], Expr(0.0), Expr(0.0)); }); }
      const E3 r = along(*ku, pu, s, u, [&](size_t i) -> const E3 & { return x[i]; }); return rat ? r * (Expr(1.0) / along(*ku, pu, s, u, [&](size_t i) -> const E3 & { return y[i]; }).x) : r; }
    U N[16], M[16];
    basis(*ku, pu, s, u, N); basis(*kv, pv, q, v, M); Vec3<U> r; U den(0.0);
    for (int i = 0; i <= pu; i++) { Vec3<U> ri; U di(0.0);
      for (int j = 0; j <= pv; j++) { int id = (s - pu + i) * nv + q - pv + j; U c = M[j]; if (!w.empty()) { c = c * U(w[id]); di += c; } ri += Vec3<U>(cp[id]) * c; }
      r += ri * N[i]; if (!w.empty()) den += di * N[i]; }
    return w.empty() ? r : r * (U(1.0) / den); }
  template <class U> Vec3<U> eval(const U &u, const U &v) const {
    using VU = Vec3<U>;
    switch (type) {
      case ST::Plane: return VU(o) + VU(ex) * u + VU(ey) * v;
      case ST::Cone: { U r = U(a) + U(b) * v; return VU(o) + VU(ex) * (r * cos_of(u)) + VU(ey) * (r * sin_of(u)) + VU(ez) * v; }
      case ST::Apex: { if (val(u) == 0 && val(v) == 0) return VU(o);
        U s = sqrt(u * u + v * v), sa = sin(U(a)), th = atan2(v, u) / sa, q = s * sa;
        return VU(o) + VU(ex) * (q * cos(th)) + VU(ey) * (q * sin(th)) + VU(ez) * (s * cos(U(a))); }
      case ST::Sphere: { U q = u * u + v * v, f = U(a) / (U(1.0) + q); return VU(o) + VU(ex) * (f * u * U(2.0)) + VU(ey) * (f * v * U(2.0)) + VU(ez) * (f * (U(1.0) - q)); }
      case ST::Torus: { U r = U(a) + U(b) * cos_of(v); return VU(o) + VU(ex) * (r * cos_of(u)) + VU(ey) * (r * sin_of(u)) + VU(ez) * (U(b) * sin_of(v)); }
      case ST::Nurbs: {
        if (!hasoff) return nurbs(u, v);
        using J = Jet<U, 2>; auto r = nurbs<J>(J(u, 0), J(v, 1)); VU su(r.x.d[0], r.y.d[0], r.z.d[0]), sv(r.x.d[1], r.y.d[1], r.z.d[1]);
        return VU(r.x.v, r.y.v, r.z.v) + unit(cross(su, sv)) * U(off); } }
    return VU(); }
  void d1(const P &u, const P &v, Vec3<P> &X, Vec3<P> &Su, Vec3<P> &Sv) const {
    switch (type) {                                         // written out: these are evaluated millions of times
      case ST::Plane: X = o + ex * u + ey * v; Su = ex; Sv = ey; return;
      case ST::Cone: { const P c = cos_of(u), s = sin_of(u), r = a + b * v; const Vec3<P> e = ex * c + ey * s; X = o + e * r + ez * v; Su = (ey * c - ex * s) * r; Sv = e * b + ez; return; }
      case ST::Torus: { const P c = cos_of(u), s = sin_of(u), bc = b * cos_of(v), bs = b * sin_of(v), r = a + bc; const Vec3<P> e = ex * c + ey * s; X = o + e * r + ez * bs; Su = (ey * c - ex * s) * r; Sv = ez * bc - e * bs; return; }
      case ST::Sphere: { const P w = u * u + v * v, q = P(1.0) / (P(1.0) + w), f = a * q, f2 = f * P(2.0), g = f2 * q * P(2.0); X = o + ex * (f2 * u) + ey * (f2 * v) + ez * (f * (P(1.0) - w)); Su = ex * (f2 - g * u * u) - ey * (g * u * v) - ez * (g * u); Sv = ey * (f2 - g * v * v) - ex * (g * u * v) - ez * (g * v); return; }
      case ST::Apex: { if (val(u) == 0 && val(v) == 0) break; const P s = sqrt(u * u + v * v), sa = sin(a), ca = cos(a), th = atan2(v, u) / sa, c = cos(th), d = sin(th), cu = u / s, cv = v / s; const Vec3<P> e = ex * c + ey * d, g = ey * c - ex * d, D = e * sa + ez * ca; X = o + D * s; Su = D * cu - g * cv; Sv = D * cv + g * cu; return; }
      case ST::Nurbs: if constexpr (std::is_same<P, double>::value) { d1_fixed(u, v, X, Su, Sv); return; } break;
      default: break; }
    using J = Jet<P, 2>; auto r = eval<J>(J(u, 0), J(v, 1)); X = {r.x.v, r.y.v, r.z.v};
    Su = {r.x.d[0], r.y.d[0], r.z.d[0]}; Sv = {r.x.d[1], r.y.d[1], r.z.d[1]}; }
  // NURBS point and first derivatives at a fixed chart point, offset included: only control points, weights and offset carry parameter derivatives
  // A[k][l] = d^(k+l) S / du^k dv^l of the surface without offset, up to total order o <= 2
  void derivs(double u, double v, int o, Vec3<P> A[3][3]) const {
    if constexpr (std::is_same<P, double>::value) { fast(u, v, o, A); return; }
    double N[3][16], M[3][16]; const int s = find_span(*ku, pu, nu, u), q = find_span(*kv, pv, nv, v); basis_d(*ku, pu, s, u, o, N); basis_d(*kv, pv, q, v, o, M); P W[3][3]; for (auto &r : W) for (auto &x : r) x = P(0.0);
    for (int i = 0; i <= pu; i++) { Vec3<P> r[3]; P z[3] = {P(0.0), P(0.0), P(0.0)};
      for (int j = 0; j <= pv; j++) { int id = (s - pu + i) * nv + q - pv + j; if (w.empty()) for (int k = 0; k <= o; k++) r[k] += cp[id] * P(M[k][j]); else { const Vec3<P> h = cp[id] * w[id]; for (int k = 0; k <= o; k++) { P b(M[k][j]); r[k] += h * b; z[k] += w[id] * b; } } }
      for (int k = 0; k <= o; k++) for (int l = 0; k + l <= o; l++) { P b(N[k][i]); A[k][l] += r[l] * b; if (!w.empty()) W[k][l] += z[l] * b; } }
    if (w.empty()) return;
    quotient(A, W, o); }
  static void quotient(Vec3<P> A[3][3], P W[3][3], int o) {      // from homogeneous coordinates
    P g = P(1.0) / W[0][0], two(2.0); A[0][0] = A[0][0] * g; if (o < 1) return; const Vec3<P> Y = A[0][0]; A[1][0] = (A[1][0] - Y * W[1][0]) * g; A[0][1] = (A[0][1] - Y * W[0][1]) * g; if (o < 2) return;
    A[2][0] = (A[2][0] - A[1][0] * (two * W[1][0]) - Y * W[2][0]) * g; A[1][1] = (A[1][1] - A[1][0] * W[0][1] - A[0][1] * W[1][0] - Y * W[1][1]) * g; A[0][2] = (A[0][2] - A[0][1] * (two * W[0][1]) - Y * W[0][2]) * g; }
  void d1_fixed(double u, double v, Vec3<P> &X, Vec3<P> &Su, Vec3<P> &Sv) const {
    Vec3<P> A[3][3]; derivs(u, v, hasoff ? 2 : 1, A); lift(A, X, Su, Sv); }
  void lift(const Vec3<P> A[3][3], Vec3<P> &X, Vec3<P> &Su, Vec3<P> &Sv) const {      // with the offset
    X = A[0][0]; Su = A[1][0]; Sv = A[0][1]; if (!hasoff) return;
    Vec3<P> c = cross(Su, Sv); P g = P(1.0) / norm(c); Vec3<P> n = c * g; auto dn = [&](const Vec3<P> &e) { return (e - n * dot(n, e)) * (g * off); };
    Vec3<P> a = dn(cross(A[2][0], Sv) + cross(Su, A[1][1])), b = dn(cross(A[1][1], Sv) + cross(Su, A[0][2])); X = X + n * off; Su = Su + a; Sv = Sv + b; }
  // Of a folded pipe: the direction away from the centre line C, on the side of C' x Sv. Su is a multiple of C' that vanishes at the tips of a fold, where rounding would choose the side of Su x Sv.
  Vec3<P> away(const P &u, const P &v, const Vec3<P> &X, const Vec3<P> &sv) const {
    const int k = find_span(*ku, pu, nu, val(u)); P N[16]; basis(*ku, pu, k, u, N); Vec3<P> c; for (int i = 0; i <= pu; i++) c = c + spine[k - pu + i] * N[i]; const Vec3<P> e = unit(X - c);
    double M[16]; basis(*ku, pu - 1, k, val(u), M); V3 T; for (int i = 0; i < pu; i++) { const int j = k - pu + 1 + i; const double h = (*ku)[j + pu] - (*ku)[j]; if (h > 0) T += (val(spine[j]) - val(spine[j - 1])) * (M[i] * pu / h); }
    return e * P(dot(cross(T, val(sv)), val(e)) > 0 ? 1.0 : -1.0); }
  Vec3<P> normal(const P &u, const P &v) const {            // unit chart normal Su x Sv
    if (!spine.empty()) { Vec3<P> X, a, b; d1(u, v, X, a, b); return away(u, v, X, b); }
    if (type == ST::Plane) return unit(cross(ex, ey));
    if (type == ST::Sphere) return (eval<P>(u, v) - o) * (dot(cross(val(ex), val(ey)), val(ez)) > 0 ? P(1.0) : P(-1.0)) * (P(1.0) / a);
    if (type == ST::Nurbs) { Vec3<P> Su, Sv; if constexpr (std::is_same<P, double>::value) { V3 A[3][3]; fast(u, v, 1, A); Su = A[1][0]; Sv = A[0][1]; } else { using J = Jet<P, 2>; auto r = nurbs<J>(J(u, 0), J(v, 1)); Su = Vec3<P>(r.x.d[0], r.y.d[0], r.z.d[0]); Sv = Vec3<P>(r.x.d[1], r.y.d[1], r.z.d[1]); }
      const double u0 = (*ku)[pu], du = (*ku)[nu] - u0, v0 = (*kv)[pv], dv = (*kv)[nv] - v0, la = norm(val(Su)) * du, lb = norm(val(Sv)) * dv; if (std::min(la, lb) > 1e-8 * std::max(la, lb)) return unit(cross(Su, Sv));
      // at a pole: the limit; next to a side where S_u = 0, S_u is (v - v_side) S_uv
      Vec3<P> A[3][3]; derivs(val(u), val(v), 2, A); return la < lb ? unit(cross(A[1][1], A[0][1])) * P(val(v) < v0 + 0.5 * dv ? 1.0 : -1.0) : unit(cross(A[1][0], A[1][1])) * P(val(u) < u0 + 0.5 * du ? 1.0 : -1.0); }
    Vec3<P> X, Su, Sv; d1(u, v, X, Su, Sv); return unit(cross(Su, Sv)); }
  template <class F> auto map(F f) const {
    using Q = decltype(f(a)); Surf<Q> c; c.type = type; c.o = f(o); c.ex = f(ex); c.ey = f(ey); c.ez = f(ez); c.a = f(a); c.b = f(b);
    c.u0 = u0; c.u1 = u1; c.v0 = v0; c.v1 = v1; c.pu = pu; c.pv = pv; c.nu = nu; c.nv = nv; c.ku = ku; c.kv = kv; c.hasoff = hasoff; for (auto &q : spine) c.spine.push_back(f(q)); c.off = f(off);
    c.cp.reserve(cp.size()); for (auto &q : cp) c.cp.push_back(f(q)); for (auto &q : w) c.w.push_back(f(q)); return c; }
};
// closest point; inside=false when the foot is on the border of a bounded chart and the residual is not normal to the surface
V2 project(const Surf<double> &s, const V3 &X, const V2 *guess = nullptr, bool *inside = nullptr);
// The unit normal n (of either sign) at the foot of X on a plane or a surface of revolution, and the distance d along it, without the angles of the chart; false for the others.
inline bool upright(const Surf<double> &s, const V3 &X, V3 &n, double &d) {
  const V3 r = X - s.o; if (s.type == ST::Plane) { n = s.normal(0, 0); d = dot(n, r); return true; } if (s.type == ST::Sphere) { const double l = norm(r); if (!(l > 0)) return false; n = r * (1 / l); d = l - s.a; return true; }
  if (s.type != ST::Cone && s.type != ST::Torus) return false; const double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), h = std::sqrt(x * x + y * y); if (!(h > 0)) return false; const V3 out = (s.ex * x + s.ey * y) * (1 / h); double a = h - s.a, l;
  if (s.type == ST::Cone) { l = 1 / std::sqrt(1 + s.b * s.b); n = (out - s.ez * s.b) * l; d = (a - s.b * z) * l; return true; }
  l = std::sqrt(a * a + z * z); if (!(l > 0)) return false; n = (out * a + s.ez * z) * (1 / l); d = l - s.b; return true; }
// signed distance along the chart normal
double sdist(const Surf<double> &s, const V3 &X, V2 *uv = nullptr, bool *inside = nullptr, const V2 *guess = nullptr);

// (u,v) of a point lying on the surface: solved in double, then one Gauss-Newton step with P (exact first derivatives)
// Many points of a spline surface on one line v = const: the control net is collapsed once, and basis values along u can be used again for other lines.
struct AlongU { int s; double N[3][16]; template <class S> AlongU(const S &f, double u) : s(find_span(*f.ku, f.pu, f.nu, u)) { basis_d(*f.ku, f.pu, s, u, 2, N); } };
inline void axpy(double &r, double a, double b) { r += a * b; }
inline void axpy(D8 &r, const D8 &a, double b) { r.v += a.v * b; for (int i = 0; i < NP; i++) r.d[i] += a.d[i] * b; }
template <class P> void axpy(Vec3<P> &r, const Vec3<P> &a, double b) { axpy(r.x, a.x, b); axpy(r.y, a.y, b); axpy(r.z, a.z, b); }
template <class P> struct Row {
  const Surf<P> &f; int o, q; double M[3][16]; std::vector<std::array<Vec3<P>, 3>> r; std::vector<std::array<P, 3>> z; std::vector<char> have;
  Row(const Surf<P> &f_, double v, int o_) : f(f_), o(o_), q(find_span(*f_.kv, f_.pv, f_.nv, v)), r(f_.nu), z(f_.w.empty() ? 0 : f_.nu), have(f_.nu, 0) { basis_d(*f.kv, f.pv, q, v, o, M); }
  void derivs(const AlongU &b, Vec3<P> A[3][3]) {
    P W[3][3]; const bool rat = !f.w.empty(); for (int k = 0; k <= o; k++) for (int l = 0; k + l <= o; l++) { A[k][l] = Vec3<P>(); W[k][l] = P(0.0); }
    for (int i = 0; i <= f.pu; i++) { const int c = b.s - f.pu + i; if (!have[c]) { have[c] = 1; for (auto &x : r[c]) x = Vec3<P>(); if (rat) z[c].fill(P(0.0)); for (int j = 0; j <= f.pv; j++) { const int id = c * f.nv + q - f.pv + j; if (!rat) for (int l = 0; l <= o; l++) axpy(r[c][l], f.cp[id], M[l][j]); else { const Vec3<P> h = f.cp[id] * f.w[id]; for (int l = 0; l <= o; l++) { axpy(r[c][l], h, M[l][j]); axpy(z[c][l], f.w[id], M[l][j]); } } } }
      for (int k = 0; k <= o; k++) for (int l = 0; k + l <= o; l++) { axpy(A[k][l], r[c][l], b.N[k][i]); if (rat) axpy(W[k][l], z[c][l], b.N[k][i]); } }
    if (rat) Surf<P>::quotient(A, W, o); } };

// The same for plain numbers: points as x, y, z, w one after the other, so that the sums go through the memory in order
template <> struct Row<double> {
  const Surf<double> &f; int o, q; typedef double Quad __attribute__((vector_size(32), aligned(16))); double M[3][16]; std::vector<Quad> r; std::vector<char> have;
  Row(const Surf<double> &f_, double v, int o_) : f(f_), o(o_), q(find_span(*f_.kv, f_.pv, f_.nv, v)), r(3 * (size_t)f_.nu), have(f_.nu, 0) { basis_d(*f.kv, f.pv, q, v, o, M); }
  void derivs(const AlongU &b, V3 A[3][3]) {
    Quad S[3][3] = {}; sums(*this, b, S);
    double W[3][3]; for (int k = 0; k <= o; k++) for (int l = 0; k + l <= o; l++) { const Quad &s = S[k][l]; A[k][l] = V3(s[0], s[1], s[2]); W[k][l] = s[3]; } if (!f.w.empty()) Surf<double>::quotient(A, W, o); }
  static void sums(Row &r, const AlongU &b, Quad (*S)[3]);      // geom.cpp
};

// A spline surface with expressions, for many places: the homogeneous control points are made once, and every value is a sum over one patch of the net.
struct SplineNet {
  const Surf<Expr> *f = nullptr; std::vector<E3> h; std::vector<char> have;
  SplineNet() {}
  explicit SplineNet(const Surf<Expr> &s) : f(&s) { if (!s.w.empty()) h.resize(s.cp.size()), have.assign(s.cp.size(), 0); }
  void sum(int s, const double *N, int q, const double *M, E3 &X, Expr &W) {      // spans and weights in both directions
    const int a = f->pu + 1, b = f->pv + 1; double w[256]; int id[256], n = 0; const bool rat = !f->w.empty(); for (int i = 0; i < a; i++) for (int j = 0; j < b; j++) { const double z = N[i] * M[j]; if (std::fabs(z) <= 1e-16) continue; const int k = (s - f->pu + i) * f->nv + q - f->pv + j; w[n] = z; id[n++] = k; if (rat && !have[k]) h[k] = f->cp[k] * f->w[k], have[k] = 1; }
    X = weighted(w, n, [&](size_t k) -> const E3 & { return rat ? h[id[k]] : f->cp[id[k]]; }); if (rat) W = weighted(w, n, [&](size_t k) -> const Expr & { return f->w[id[k]]; }); }
  void derivs(double u, double v, int o, E3 A[3][3]) {      // of the surface without its offset
    double N[3][16], M[3][16]; const int s = find_span(*f->ku, f->pu, f->nu, u), q = find_span(*f->kv, f->pv, f->nv, v); basis_d(*f->ku, f->pu, s, u, o, N); basis_d(*f->kv, f->pv, q, v, o, M); Expr W[3][3]; for (int k = 0; k <= o; k++) for (int l = 0; k + l <= o; l++) sum(s, N[k], q, M[l], A[k][l], W[k][l]); if (!f->w.empty()) Surf<Expr>::quotient(A, W, o); }
  // the point at u, v, with the motion of u up to the third order: the error grows with the fourth power of what u moves
  E3 at(const Expr &u, double v) {
    double T[4][16], M[16]; const int s = find_span(*f->ku, f->pu, f->nu, u.c), q = find_span(*f->kv, f->pv, f->nv, v); basis_taylor<4>(*f->ku, f->pu, s, u.c, T); basis(*f->kv, f->pv, q, v, M); const Expr d = u - Expr(u.c); E3 X, Y; Expr W, Z; const int top = d.isconst() ? 0 : std::min(3, f->pu);
    for (int k = top; k >= 0; k--) { sum(s, T[k], q, M, Y, Z); if (k == top) X = Y, W = Z; else { X = Y + X * d; if (!f->w.empty()) W = Z + W * d; } } return f->w.empty() ? X : X * (Expr(1.0) / W); }
};

template <class P> struct Proj {
  static Vec3<P> fixed(const Surf<P> &s, const V2 &c) { if (s.type != ST::Nurbs) return s.template eval<P>(P(c.u), P(c.v)); Vec3<P> X, a, b; s.d1_fixed(c.u, c.v, X, a, b); return X; }
  static void uv(const Surf<P> &s, const Surf<double> &s0, const Vec3<P> &X, const V2 *guess, P &u, P &v) { at(s, s0, X, project(s0, val(X), guess), u, v); }
  static void at(const Surf<P> &s, const Surf<double> &s0, const Vec3<P> &X, const V2 &c, P &u, P &v) {      // c: the known place of the point
    V3 x, a, b; s0.d1(c.u, c.v, x, a, b);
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
  static void at(const Surf<double> &, const Surf<double> &, const V3 &, const V2 &c, double &u, double &v) { u = c.u; v = c.v; }
  static double t(const Curve<double> &c, const Curve<double> &, const V3 &X, const double *g) { return project(c, X, g); }
};
}  // namespace sc
