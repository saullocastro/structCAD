// Distances, interference, rays and inscribed balls on exact geometry.
// The triangles of the faces, each with a bound on its distance from the face, give lower bounds; Newton iterations on the surfaces and curves give the
// solutions. Triangles are divided until the lower bound of everything that is left reaches the best solution.
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <queue>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include "build.hpp"
#include "distance.hpp"
#include "parallel.hpp"
namespace py = pybind11;
namespace sc {
namespace {
using JJ = Jet<Jet<double, 2>, 2>;
// point, first derivatives and second derivatives uu, uv, vv of a surface
void second(const Surf<double> &S, const V2 &c, V3 D[6]) {
  if (S.type == ST::Nurbs && !S.hasoff) { V3 A[3][3]; S.derivs(c.u, c.v, 2, A); D[0] = A[0][0]; D[1] = A[1][0]; D[2] = A[0][1]; D[3] = A[2][0]; D[4] = A[1][1]; D[5] = A[0][2]; return; }
  JJ u, v; u.v = Jet<double, 2>(c.u, 0); u.d[0] = Jet<double, 2>(1.0); v.v = Jet<double, 2>(c.v, 1); v.d[1] = Jet<double, 2>(1.0); const auto r = S.eval<JJ>(u, v);
  auto at = [&](int i, int j) { return V3(r.x.d[i].d[j], r.y.d[i].d[j], r.z.d[i].d[j]); }; D[0] = V3(r.x.v.v, r.y.v.v, r.z.v.v); D[1] = V3(r.x.d[0].v, r.y.d[0].v, r.z.d[0].v); D[2] = V3(r.x.d[1].v, r.y.d[1].v, r.z.d[1].v); D[3] = at(0, 0); D[4] = at(0, 1); D[5] = at(1, 1); }
// curvature vector of a path from its first two derivatives
template <class V> V bend(const V &a, const V &b) { const auto q = dot(a, a); return (b - a * (dot(a, b) / q)) * (decltype(q)(1.0) / q); }
template <class P> void second(const Curve<P> &c, double t, Vec3<P> &a, Vec3<P> &b) {
  using J = Jet<Jet<P, 1>, 1>; J x; x.v = Jet<P, 1>(P(t), 0); x.d[0] = Jet<P, 1>(1.0); const auto r = c.template eval<J>(x); a = {r.x.v.d[0], r.y.v.d[0], r.z.v.d[0]}; b = {r.x.d[0].d[0], r.y.d[0].d[0], r.z.d[0].d[0]}; }
double box_gap(const BBox &a, const BBox &b) { double s = 0; for (int k = 0; k < 3; k++) { const double g = std::max({0.0, a.lo[k] - b.hi[k], b.lo[k] - a.hi[k]}); s += g * g; } return std::sqrt(s); }

// ------------------------------------------------------------------------------------------------ points, segments and triangles
struct Close { double d = 1e300; double a[3], b[3]; };       // squared distance and barycentric coordinates in both
struct Spot { double d, a[3], b[3]; };                       // distance of two pieces and the middle of their closest places
void on_triangle(const V3 &p, const V3 *t, double w[3]) {    // closest point of a triangle by the regions of its corners, sides and inside
  const V3 ab = t[1] - t[0], ac = t[2] - t[0], ap = p - t[0]; const double d1 = dot(ab, ap), d2 = dot(ac, ap); auto set = [&](double x, double y, double z) { w[0] = x; w[1] = y; w[2] = z; }; if (d1 <= 0 && d2 <= 0) return set(1, 0, 0);
  const V3 bp = p - t[1]; const double d3 = dot(ab, bp), d4 = dot(ac, bp); if (d3 >= 0 && d4 <= d3) return set(0, 1, 0);
  const double vc = d1 * d4 - d3 * d2; if (vc <= 0 && d1 >= 0 && d3 <= 0) { const double v = d1 / (d1 - d3); return set(1 - v, v, 0); }
  const V3 cp = p - t[2]; const double d5 = dot(ab, cp), d6 = dot(ac, cp); if (d6 >= 0 && d5 <= d6) return set(0, 0, 1);
  const double vb = d5 * d2 - d1 * d6; if (vb <= 0 && d2 >= 0 && d6 <= 0) { const double v = d2 / (d2 - d6); return set(1 - v, 0, v); }
  const double va = d3 * d6 - d5 * d4; if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { const double v = (d4 - d3) / ((d4 - d3) + (d5 - d6)); return set(0, 1 - v, v); }
  const double q = 1 / (va + vb + vc); set(1 - (vb + vc) * q, vb * q, vc * q); }
void on_simplex(int n, const V3 &p, const V3 *t, double w[3]) {
  w[0] = 1; w[1] = w[2] = 0; if (n == 1) return; if (n == 3) return on_triangle(p, t, w);
  const V3 d = t[1] - t[0]; const double L = dot(d, d); const double f = L > 0 ? std::min(1.0, std::max(0.0, dot(p - t[0], d) / L)) : 0; w[0] = 1 - f; w[1] = f; }
void segments(const V3 &p, const V3 &q, const V3 &u, const V3 &v, double &s, double &t) {
  const V3 a = q - p, b = v - u, r = p - u; const double A = dot(a, a), B = dot(b, b), f = dot(b, r), c = dot(a, r), g = dot(a, b), D = A * B - g * g; auto cl = [](double x) { return std::min(1.0, std::max(0.0, x)); };
  if (!(A > 0)) { s = 0; t = B > 0 ? cl(f / B) : 0; return; }
  if (!(B > 0)) { t = 0; s = cl(-c / A); return; }
  s = D > 1e-14 * A * B ? cl((g * f - c * B) / D) : 0; t = (g * s + f) / B; if (t < 0) { t = 0; s = cl(-c / A); } else if (t > 1) { t = 1; s = cl((g - c) / A); } }
bool pierces(const V3 &p, const V3 &q, const V3 *t, double &s, double w[3]) {
  const V3 d = q - p; const double x = dot(d, cross(t[1] - p, t[2] - p)), y = dot(d, cross(t[2] - p, t[0] - p)), z = dot(d, cross(t[0] - p, t[1] - p)); if ((x < 0 || y < 0 || z < 0) && (x > 0 || y > 0 || z > 0)) return false;
  const double k = x + y + z; if (k == 0) return false; const V3 n = cross(t[1] - t[0], t[2] - t[0]); s = dot(t[0] - p, n) / dot(d, n); if (!(s >= 0 && s <= 1)) return false; w[0] = x / k; w[1] = y / k; w[2] = z / k; return true; }
// Closest points of two pieces; all: every pair of features that reaches the distance within tol (their hull holds all solutions).
Close closest(const Piece &A, const Piece &B, std::vector<Close> *all = nullptr, double tol = 0) {
  const int na = A.n(), nb = B.n(); Close best, z; Close list[24]; int n = 0; auto take = [&]() { V3 p, q; for (int i = 0; i < na; i++) p += A.x[i] * z.a[i]; for (int i = 0; i < nb; i++) q += B.x[i] * z.b[i]; const V3 r = p - q; z.d = dot(r, r); if (z.d < best.d) best = z; if (all) list[n++] = z; };
  auto zero = [&](double *w) { w[0] = w[1] = w[2] = 0; };
  for (int i = 0; i < na; i++) { zero(z.a); z.a[i] = 1; on_simplex(nb, A.x[i], B.x, z.b); take(); } for (int i = 0; i < nb; i++) { zero(z.b); z.b[i] = 1; on_simplex(na, B.x[i], A.x, z.a); take(); }
  const int ea = na == 3 ? 3 : na - 1, eb = nb == 3 ? 3 : nb - 1; for (int i = 0; i < ea; i++) for (int j = 0; j < eb; j++) { double s, t; const int k = (i + 1) % 3, l = (j + 1) % 3; segments(A.x[i], A.x[k], B.x[j], B.x[l], s, t); zero(z.a); zero(z.b); z.a[i] = 1 - s; z.a[k] = s; z.b[j] = 1 - t; z.b[l] = t; take(); }
  if (nb == 3) for (int i = 0; i < ea; i++) { double s; const int k = (i + 1) % 3; if (pierces(A.x[i], A.x[k], B.x, s, z.b)) { zero(z.a); z.a[i] = 1 - s; z.a[k] = s; take(); best.d = std::min(best.d, 1e-300); } }
  if (na == 3) for (int j = 0; j < eb; j++) { double s; const int l = (j + 1) % 3; if (pierces(B.x[j], B.x[l], A.x, s, z.a)) { zero(z.b); z.b[j] = 1 - s; z.b[l] = s; take(); best.d = std::min(best.d, 1e-300); } }
  best.d = std::sqrt(best.d); if (all) { all->clear(); for (int i = 0; i < n; i++) if ((list[i].d = std::sqrt(list[i].d)) <= best.d + tol) all->push_back(list[i]); }
  return best; }
}  // namespace

// ------------------------------------------------------------------------------------------------ bounds on second derivatives
// The error of linear interpolation over a triangle with ranges du, dv is at most (Muu du^2 + 2 Muv du dv + Mvv dv^2) / 8.
struct SecondBound {
  const Surf<double> &S; struct Span { double uu = 0, uv = 0, vv = 0; }; std::vector<Span> sp; std::vector<double> U, W, cu, cv; int nu = 0, nv = 0;      // cu, cv: largest jump of the first derivative at a knot
  explicit SecondBound(const Surf<double> &s) : S(s) { if (S.type != ST::Nurbs) return;
    auto knots = [](const std::vector<double> &K, int p, int n, std::vector<double> &x, std::vector<double> &c, std::vector<int> &at) { for (int i = p; i < n; i++) if (K[i + 1] > K[i]) { x.push_back(K[i]); at.push_back(i); int m = 0; for (double k : K) m += k == K[i]; c.push_back(i > p && m >= p ? m : 0); } x.push_back(K[n]); };
    std::vector<int> iu, iv; knots(*S.ku, S.pu, S.nu, U, cu, iu); knots(*S.kv, S.pv, S.nv, W, cv, iv); nu = (int)iu.size(); nv = (int)iv.size(); sp.resize(nu * nv);
    if (S.hasoff) {                                          // no control points: largest value at 25 points of the span, with half as much again
      for (int a = 0; a < nu; a++) for (int b = 0; b < nv; b++) { Span q; for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) { V3 D[6]; second(S, {U[a] + (U[a + 1] - U[a]) * (0.001 + 0.2495 * i), W[b] + (W[b + 1] - W[b]) * (0.001 + 0.2495 * j)}, D); q.uu = std::max(q.uu, 1.5 * norm(D[3])); q.uv = std::max(q.uv, 1.5 * norm(D[4])); q.vv = std::max(q.vv, 1.5 * norm(D[5])); } sp[a * nv + b] = q; }
      return; }
    // Every span is divided further and written with Bezier points (blossoms of its polynomial): the derivatives lie in the hull of their differences
    const auto &Ku = *S.ku, &Kv = *S.kv; const int p = S.pu, q = S.pv; const bool rat = !S.w.empty(); using H = std::array<double, 4>; const int part = nu * nv <= 16 ? 4 : nu * nv <= 400 ? 2 : 1;
    auto finer = [&](std::vector<double> &x, std::vector<double> &c, std::vector<int> &at) { std::vector<double> y, d; std::vector<int> i; for (size_t k = 0; k < at.size(); k++) for (int j = 0; j < part; j++) { y.push_back(x[k] + (x[k + 1] - x[k]) * j / part); d.push_back(j ? 0 : c[k]); i.push_back(at[k]); } y.push_back(x.back()); x = y; c = d; at = i; };
    finer(U, cu, iu); finer(W, cv, iv); nu = (int)iu.size(); nv = (int)iv.size(); sp.assign(nu * nv, Span());
    // Bezier points on [a, b] of the polynomial of span s: rows of the matrix from its control points
    auto blossom = [](const std::vector<double> &K, int p, int s, double a, double b) { std::vector<double> M((p + 1) * (p + 1)); for (int i = 0; i <= p; i++) for (int c = 0; c <= p; c++) { double d[16]; for (int j = 0; j <= p; j++) d[j] = j == c; for (int r = 1; r <= p; r++) { const double t = r <= i ? b : a; for (int j = p; j >= r; j--) { const double w = (t - K[s - p + j]) / (K[s + 1 + j - r] - K[s - p + j]); d[j] = (1 - w) * d[j - 1] + w * d[j]; } } M[i * (p + 1) + c] = d[p]; } return M; };
    std::vector<std::vector<double>> Bu, Bv; for (int a = 0; a < nu; a++) Bu.push_back(blossom(Ku, p, iu[a], U[a], U[a + 1])); for (int b = 0; b < nv; b++) Bv.push_back(blossom(Kv, q, iv[b], W[b], W[b + 1]));
    for (int a = 0; a < nu; a++) for (int b = 0; b < nv; b++) { const int s = iu[a], t = iv[b], c = q + 1; const V3 O = S.cp[(s - p / 2) * S.nv + t - q / 2]; std::vector<H> G((p + 1) * c), T(G.size()), P(G.size()); for (int i = 0; i <= p; i++) for (int j = 0; j <= q; j++) { const int id = (s - p + i) * S.nv + t - q + j; const double w = rat ? S.w[id] : 1; const V3 x = S.cp[id] - O; G[i * c + j] = {x.x * w, x.y * w, x.z * w, w}; }
        for (int i = 0; i <= p; i++) for (int j = 0; j <= q; j++) for (int l = 0; l < 4; l++) { double x = 0; for (int k = 0; k <= p; k++) x += Bu[a][i * (p + 1) + k] * G[k * c + j][l]; T[i * c + j][l] = x; } for (int i = 0; i <= p; i++) for (int j = 0; j <= q; j++) for (int l = 0; l < 4; l++) { double x = 0; for (int k = 0; k <= q; k++) x += Bv[b][j * c + k] * T[i * c + k][l]; P[i * c + j][l] = x; }
        V3 C; double wmin = 1e300, R = 0; for (auto &x : P) C += V3(x[0], x[1], x[2]) * (1 / (x[3] * P.size())); for (auto &x : P) { for (int l = 0; l < 3; l++) x[l] -= C[l] * x[3]; wmin = std::min(wmin, x[3]); R = std::max(R, norm(V3(x[0], x[1], x[2])) / x[3]); }      // about the middle: the terms with the weights count from there
        const double hu = U[a + 1] - U[a], hv = W[b + 1] - W[b]; auto diff = [&](int du, int dv) { std::vector<H> r = P; for (int k = 0; k < du; k++) for (int i = 0; i + k < p; i++) for (int j = 0; j <= q; j++) for (int l = 0; l < 4; l++) r[i * c + j][l] = (p - k) / hu * (r[(i + 1) * c + j][l] - r[i * c + j][l]); for (int k = 0; k < dv; k++) for (int j = 0; j + k < q; j++) for (int i = 0; i + du <= p; i++) for (int l = 0; l < 4; l++) r[i * c + j][l] = (q - k) / hv * (r[i * c + j + 1][l] - r[i * c + j][l]);
          std::array<double, 2> m{0, 0}; for (int i = 0; i + du <= p; i++) for (int j = 0; j + dv <= q; j++) { const H &x = r[i * c + j]; m[0] = std::max(m[0], norm(V3(x[0], x[1], x[2]))); m[1] = std::max(m[1], std::fabs(x[3])); } return m; };
        const auto u = diff(1, 0), v = diff(0, 1), uu = diff(2, 0), uv = diff(1, 1), vv = diff(0, 2); const double g = 1 / wmin; Span &z = sp[a * nv + b]; const double su = (u[0] + u[1] * R) * g, sv = (v[0] + v[1] * R) * g; z.uu = (uu[0] + 2 * u[1] * su + uu[1] * R) * g; z.uv = (uv[0] + u[1] * sv + v[1] * su + uv[1] * R) * g; z.vv = (vv[0] + 2 * v[1] * sv + vv[1] * R) * g; }
    if (rat) rings(iu, iv, Bu, Bv);
    // at a knot of multiplicity p the surface passes through a row of control points: the jump is the difference of the slopes to both neighbours
    for (int d = 0; d < 2; d++) { const auto &K = d ? Kv : Ku; auto &c = d ? cv : cu; const auto &at = d ? iv : iu; const int g = d ? q : p, n = d ? S.nu : S.nv; for (size_t a = 0; a < c.size(); a++) { if (c[a] == 0) continue; if (c[a] > g) throw std::runtime_error("distance: a spline surface is torn at a knot of multiplicity " + std::to_string((int)c[a])); double J = 0; const int i = at[a] - g; const double hr = g / (K[at[a] + 1] - K[at[a]]), hl = g / (K[at[a]] - K[at[a] - g]);
          const auto id0 = [&](int j, int k) { return d ? j * S.nv + k : k * S.nv + j; }; const auto w = [&](int k) { return rat ? S.w[k] : 1.0; };
          for (int j = 0; j < n; j++) { auto id = [&](int k) { return id0(j, k); }; auto w = [&](int k) { return rat ? S.w[id(k)] : 1.0; }; const V3 x = (S.cp[id(i + 1)] - S.cp[id(i)]) * (w(i + 1) / w(i) * hr) - (S.cp[id(i)] - S.cp[id(i - 1)]) * (w(i - 1) / w(i) * hl); J = std::max(J, norm(x)); }
          // Weights that are products of one row and one column, as those of every swept circle: both slopes are the same means of the differences of the control points, and so is their jump
          bool product = rat; double wide = 0; if (rat) for (int j = 1; j < n && product; j++) { for (int k : {i - 1, i + 1}) product = product && std::fabs(w(id0(0, k)) / w(id0(0, i)) * w(id0(j, i)) - w(id0(j, k))) <= 1e-13 * w(id0(j, k)); wide = std::max(wide, norm(S.cp[id0(j, i)] - S.cp[id0(0, i)])); }
          if (product) { c[a] = J + 1e-12 * wide * (hl + hr); continue; }
          if (rat) { double lo = 1e300, hi = 0; for (int j = 0; j < n; j++) { const double z = S.w[d ? j * S.nv + i : i * S.nv + j]; lo = std::min(lo, z); hi = std::max(hi, z); } J *= hi / lo; if (hi > lo * (1 + 1e-12)) { double e = 0; for (int j = 0; j < n; j++) { const int k = d ? j * S.nv + i : i * S.nv + j, s = d ? 1 : S.nv; e = std::max(e, std::fabs((S.w[k + s] - S.w[k]) * hr - (S.w[k] - S.w[k - s]) * hl)); } double D = 0; for (int j = 1; j < n; j++) D = std::max(D, norm(S.cp[d ? j * S.nv + i : i * S.nv + j] - S.cp[d ? i : i * S.nv])); J += e * D / lo; } }
          c[a] = J; } } }
  // A section with weights that is swept without any, as a tube: S = sum A_k(u) C_k(v), where A_k are the rational basis functions of the section and C_k splines. The sum of the A_k is one, so
  // S_uu = sum A_k'' (C_k - C_m) and S_uv = sum A_k' (C_k - C_m)', and S_vv is a mean of the C_k''. That is several times closer than the quotient rule with the largest value of every factor.
  void rings(const std::vector<int> &iu, const std::vector<int> &iv, const std::vector<std::vector<double>> &Bu, const std::vector<std::vector<double>> &Bv) {
    const int p = S.pu, q = S.pv, c = q + 1; if (p < 2 || q < 2 || p > 7) return; for (int i = 0; i < S.nu; i++) for (int j = 1; j < S.nv; j++) if (std::fabs(S.w[i * S.nv + j] - S.w[i * S.nv]) > 1e-13 * S.w[i * S.nv]) return;
    using Poly = std::vector<double>; const auto choose = [](int n, int k) { double r = 1; for (int i = 0; i < k; i++) r = r * (n - i) / (i + 1); return r; };      // polynomials by their Bernstein coefficients
    const auto times = [&](const Poly &f, const Poly &g) { const int m = (int)f.size() - 1, n = (int)g.size() - 1; Poly r(m + n + 1, 0.0); for (int i = 0; i <= m; i++) for (int j = 0; j <= n; j++) r[i + j] += choose(m, i) * choose(n, j) / choose(m + n, i + j) * f[i] * g[j]; return r; };
    const auto slope = [](const Poly &f, double h) { Poly r(f.size() - 1); for (size_t i = 0; i < r.size(); i++) r[i] = r.size() / h * (f[i + 1] - f[i]); return r; }; const auto less = [](Poly f, const Poly &g, double k) { for (size_t i = 0; i < f.size(); i++) f[i] -= k * g[i]; return f; };
    for (int a = 0; a < nu; a++) { const double h = U[a + 1] - U[a]; const int s = iu[a]; std::vector<Poly> n(p + 1, Poly(p + 1)); Poly w(p + 1, 0.0); for (int k = 0; k <= p; k++) for (int i = 0; i <= p; i++) w[i] += n[k][i] = Bu[a][i * (p + 1) + k] * S.w[(s - p + k) * S.nv]; const double least = *std::min_element(w.begin(), w.end()); if (!(least > 0)) continue;
      const Poly dw = slope(w, h); std::vector<Poly> one, two; for (auto &f : n) { const Poly D = less(times(slope(f, h), w), times(f, dw), 1); one.push_back(D); two.push_back(less(times(slope(D, h), w), times(dw, D), 2)); }      // A' = D / w^2, A'' = (D' w - 2 w' D) / w^3
      for (int b = 0; b < nv; b++) { const int t = iv[b]; const double hv = W[b + 1] - W[b]; std::vector<std::vector<V3>> Q(p + 1, std::vector<V3>(c)); for (int k = 0; k <= p; k++) for (int j = 0; j <= q; j++) for (int l = 0; l <= q; l++) Q[k][j] += S.cp[(s - p + k) * S.nv + t - q + l] * Bv[b][j * c + l];
        std::vector<double> d(p + 1, 0.0), e(p + 1, 0.0); double vv = 0; for (int k = 0; k <= p; k++) { const auto &M = Q[p / 2]; for (int j = 0; j <= q; j++) { d[k] = std::max(d[k], norm(Q[k][j] - M[j])); if (j < q) e[k] = std::max(e[k], q / hv * norm(Q[k][j + 1] - Q[k][j] - M[j + 1] + M[j])); if (j + 1 < q) vv = std::max(vv, q * (q - 1) / (hv * hv) * norm(Q[k][j + 2] - Q[k][j + 1] * 2.0 + Q[k][j])); } }
        const auto most = [&](const std::vector<Poly> &f, const std::vector<double> &g, double z) { double r = 0; for (size_t i = 0; i < f[0].size(); i++) { double x = 0; for (int k = 0; k <= p; k++) x += std::fabs(f[k][i]) * g[k]; r = std::max(r, x); } return (1 + 1e-9) * r / z; };
        Span &z = sp[a * nv + b]; z.uu = std::min(z.uu, most(two, d, least * least * least)); z.uv = std::min(z.uv, most(one, e, least * least)); z.vv = std::min(z.vv, (1 + 1e-9) * vv); } } }
  double operator()(const V2 *c) const {
    const double lu = std::min({c[0].u, c[1].u, c[2].u}), hu = std::max({c[0].u, c[1].u, c[2].u}), lv = std::min({c[0].v, c[1].v, c[2].v}), hv = std::max({c[0].v, c[1].v, c[2].v}), du = hu - lu, dv = hv - lv;
    switch (S.type) {
      case ST::Plane: return 0;
      case ST::Cone: return (std::max(std::fabs(S.a + S.b * lv), std::fabs(S.a + S.b * hv)) * du * du + 2 * std::fabs(S.b) * du * dv) / 8;
      case ST::Torus: return ((S.a + S.b) * du * du + 2 * S.b * du * dv + S.b * dv * dv) / 8;
      case ST::Sphere: { const double x = lu > 0 ? lu : hu < 0 ? hu : 0, y = lv > 0 ? lv : hv < 0 ? hv : 0; return S.a * (du + dv) * (du + dv) / (2 * std::pow(1 + x * x + y * y, 1.5)); }      // |S_uu|, |S_uv|, |S_vv| <= 4 a (1 + u^2 + v^2)^(-3/2)
      case ST::Apex: {                                       // the chart is an unrolled cone: curvature 1 / (s tan a) across the ray at the distance s from the tip
        auto far = [](const V2 &a, const V2 &b) { const V2 d = b - a; const double L = dot2(d, d), t = L > 0 ? std::min(1.0, std::max(0.0, -dot2(a, d) / L)) : 0; return len2(a + d * t); }; double L = std::max({len2(c[1] - c[0]), len2(c[2] - c[1]), len2(c[0] - c[2])}), s;
        int tip = -1, tips = 0; for (int k = 0; k < 3; k++) if (len2(c[k]) < 1e-12 * L) tip = k, tips++; if (tips > 1) return 0;
        if (tip >= 0) { L = len2(c[(tip + 1) % 3] - c[(tip + 2) % 3]); s = far(c[(tip + 1) % 3], c[(tip + 2) % 3]); }      // straight along the rays: only the far side counts
        else { s = std::min({far(c[0], c[1]), far(c[1], c[2]), far(c[2], c[0])}); const double x = cross2(c[1] - c[0], V2{0, 0} - c[0]), y = cross2(c[2] - c[1], V2{0, 0} - c[1]), z = cross2(c[0] - c[2], V2{0, 0} - c[2]); if ((x > 0) == (y > 0) && (y > 0) == (z > 0)) s = 0; }
        return std::min(L, s > 0 ? L * L / (4 * s * std::tan(S.a)) : L); }
      default: break; }
    auto range = [](const std::vector<double> &K, int n, double lo, double hi, int &a, int &b) { a = std::min(n - 1, std::max(0, int(std::upper_bound(K.begin(), K.end(), lo) - K.begin()) - 1)); b = std::max(a, std::min(n - 1, int(std::lower_bound(K.begin(), K.end(), hi) - K.begin()) - 1)); };
    int a0, a1, b0, b1; range(U, nu, lu, hu, a0, a1); range(W, nv, lv, hv, b0, b1); Span m; for (int a = a0; a <= a1; a++) for (int b = b0; b <= b1; b++) { const Span &q = sp[a * nv + b]; m.uu = std::max(m.uu, q.uu); m.uv = std::max(m.uv, q.uv); m.vv = std::max(m.vv, q.vv); }
    if (a0 == a1 && b0 == b1 && lu >= U[a0] && hu <= U[a0 + 1] && lv >= W[b0] && hv <= W[b0 + 1]) return (m.uu * du * du + 2 * m.uv * du * dv + m.vv * dv * dv) / 8;      // within one span the sums below are larger
    // Large second derivatives in a short part of the range, as at the end of a pipe along a sharp bend, count less. Taylor's formula from a place to the three corners gives the error as an integral of them;
    // in one direction their weight is at most that of a chord, (x - l) (h - x) / (h - l)
    auto chord = [](double l, double h, double a, double b) { a = std::max(a, l) - l; b = std::min(b, h) - l; return h > l && b > a ? ((h - l) * (b * b - a * a) / 2 - (b * b * b - a * a * a) / 3) / (h - l) : 0.0; };
    double iu = 0, iw = 0, jv = 0, jw = 0; for (int a = a0; a <= a1; a++) { double x = 0, y = 0; for (int b = b0; b <= b1; b++) x = std::max(x, sp[a * nv + b].uu), y = std::max(y, sp[a * nv + b].uv); iu += x * chord(lu, hu, U[a], U[a + 1]); iw += y * std::max(0.0, std::min(hu, U[a + 1]) - std::max(lu, U[a])); }
    for (int b = b0; b <= b1; b++) { double x = 0, y = 0; for (int a = a0; a <= a1; a++) x = std::max(x, sp[a * nv + b].vv), y = std::max(y, sp[a * nv + b].uv); jv += x * chord(lv, hv, W[b], W[b + 1]); jw += y * std::max(0.0, std::min(hv, W[b + 1]) - std::max(lv, W[b])); }
    double r = std::min(m.uu * du * du / 8, iu) + std::min(m.uv * du * dv / 4, 2 * std::min(iw * dv, jw * du)) + std::min(m.vv * dv * dv / 8, jv);
    auto kink = [](double l, double h, double x) { return h > l ? std::max(0.0, x - l) * std::max(0.0, h - x) / (h - l) : 0.0; }; for (int a = a0 + 1; a <= a1; a++) r += cu[a] * kink(lu, hu, U[a]); for (int b = b0 + 1; b <= b1; b++) r += cv[b] * kink(lv, hv, W[b]); return r; }
};

// ------------------------------------------------------------------------------------------------ the shape and its pieces
Near::~Near() {}
const SecondBound &Near::bound(int s) const { auto &q = sb[s]; if (!q) q.reset(new SecondBound(m.ev().surf(s))); return *q; }
Near::Near(const Model &m_, const Body &b, bool later) : m(m_), body(b) {
  collect(m, body, fs, es, vs); if (vs.empty()) throw std::invalid_argument("distance: the shape is empty");
  std::set<int> twice; auto use = [&](int f, int s) { if (sign.count(f)) twice.insert(f); sign[f] = s; }; for (auto &s : body.solids) for (auto &sh : s.shells) for (auto &u : sh) use(u.f, u.sign); for (int f : twice) sign.erase(f); for (int f : body.faces) sign.erase(f);
  std::set<int> own; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) { ef[h.e].push_back({f, h.rev}); own.insert(h.e); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) if (vf[v].empty() || vf[v].back() != f) vf[v].push_back(f); }
  for (int e : es) { const Edge &q = m.E[e]; ve[q.v0].push_back(e); if (q.v1 != q.v0) ve[q.v1].push_back(e); } loose = own.size() < es.size() || !body.verts.empty(); if (!later) grow(); }
Near::Near(const Near &w, const std::vector<int> &some, double coarse) : m(w.m), body(w.body), fs(w.fs), es(w.es), vs(w.vs), ef(w.ef), ve(w.ve), vf(w.vf), sign(w.sign) { pieces(some, coarse); size = w.size; scale = w.scale; whole = w.whole; }
Near &Near::grow() { if (!grown) pieces(fs, 0.02), grown = true; return *this; }
const std::vector<BBox> &Near::covers() {
  if (!cover.empty() || fs.empty()) return cover; for (int f : fs) { const auto &S = m.ev().surf(m.F[f].surf); BBox b; if (S.type == ST::Nurbs && !S.hasoff) for (auto &x : S.cp) b.add(x); else b = m.fbox(f); whole.add(b); cover.push_back(b); }
  if (!grown) { size = scale = whole.diag(); for (int k = 0; k < 3; k++) scale = std::max({scale, std::fabs(whole.lo[k]), std::fabs(whole.hi[k])}); } for (auto &b : cover) b.grow(1e-12 * scale); whole.grow(1e-12 * scale); return cover; }
void Near::pieces(const std::vector<int> &some, double coarse) {
  BBox B; std::set<int> ends; for (int e : es) { const Edge &q = m.E[e]; ends.insert(q.v0); ends.insert(q.v1); if (ef.count(e)) continue;
    for (size_t k = 0; k + 1 < q.poly.size(); k++) { Piece p; p.kind = 1; p.id = e; p.x[0] = q.poly[k]; p.x[1] = q.poly[k + 1]; p.e[0] = e; p.fa[0] = q.pf[k]; p.fb[0] = q.pf[k + 1]; p.sag[0] = q.sag > 0 ? sagitta(p, 0) : 0; p.dev = deviation(p); c.push_back(p); } }
  for (int v : vs) { if (!ends.count(v)) { Piece p; p.kind = 0; p.id = v; p.x[0] = m.V[v].x; c.push_back(p); } }
  for (int f : some) faces_of(f);
  { std::map<int, int> slot; for (int f : fs) slot.emplace(f, (int)slot.size()); for (auto &p : c) if (p.kind == 2) p.slot = slot[p.id]; }
  for (int v : vs) B.add(m.V[v].x);
  { const double most = coarse * B.diag(); const size_t room = c.size() + 20000; bool any = false; for (size_t i = 0; i < c.size() && c.size() < room; i++) if (c[i].dev > most) split((int)i), any = true; if (any) c.erase(std::remove_if(c.begin(), c.end(), [](const Piece &p) { return p.kid >= 0; }), c.end()); }      // loose bounds would spoil the tree
  std::vector<BBox> bx; for (size_t i = 0; i < c.size(); i++) { bx.push_back(box((int)i)); B.add(bx.back()); } tree = BoxTree(bx); size = B.diag(); scale = size; for (int k = 0; k < 3; k++) scale = std::max({scale, std::fabs(B.lo[k]), std::fabs(B.hi[k])}); whole = B; }
BBox Near::box(int i) const { const Piece &p = c[i]; BBox b; for (int k = 0; k < p.n(); k++) b.add(p.x[k]); b.grow(p.dev); return b; }
// distance of an edge from the chord of a side, from its middle, with half as much again for unsymmetric arcs
double Near::sagitta(const Piece &p, int k) const { const int l = p.kind == 1 ? 1 : (k + 1) % 3; return 1.5 * norm(m.epoint(p.e[k], 0.5 * (p.fa[k] + p.fb[k])) - (p.x[k] + p.x[l]) * 0.5); }
double Near::deviation(Piece &p) const { if (p.kind == 0) return 0; if (p.kind == 1) return p.sag[0]; return bound(m.F[p.id].surf)(p.uv) + std::max({p.sag[0], p.sag[1], p.sag[2]}) + std::max({p.off[0], p.off[1], p.off[2]}); }
void Near::faces_of(int f) {
  const Facets &T = m.facets(f); const Surf<double> &S = m.ev().surf(m.F[f].surf); struct Bits { size_t operator()(const V3 &x) const { size_t h = 0; for (double z : {x.x, x.y, x.z}) h = (h ^ std::hash<double>()(z)) * 0x9E3779B97F4A7C15ull, h ^= h >> 32; return h; } }; struct Same { bool operator()(const V3 &a, const V3 &b) const { return a.x == b.x && a.y == b.y && a.z == b.z; } };
  std::unordered_map<V3, int, Bits, Same> id(2 * T.x.size()); std::vector<int> next(T.x.size(), -1); for (size_t i = T.x.size(); i-- > 0;) { auto it = id.emplace(T.x[i], -1).first; next[i] = it->second; it->second = (int)i; }      // the points at a place, in their order
  auto find = [&](const V3 &x) { std::vector<int> r; auto it = id.find(x); if (it != id.end()) for (int i = it->second; i >= 0; i = next[i]) r.push_back(i); return r; };
  std::map<int, std::vector<int>> ends; std::vector<double> off(T.x.size(), -1); for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; for (int k = 0; k < 2; k++) { auto &q = ends[k ? e.v1 : e.v0]; for (int i : find(k ? e.poly.back() : e.poly[0])) q.push_back(i); } }
  struct Side { int e, i; double fi, fj; }; std::map<std::pair<int, int>, Side> side;      // sides of the triangles that stand for a part of an edge
  for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; const int n = (int)e.poly.size(); std::vector<int> a = ends[e.v0]; for (int k = 1; k < n; k++) { const std::vector<int> b = k == n - 1 ? ends[e.v1] : find(e.poly[k]); for (int i : a) for (int j : b) side[{std::min(i, j), std::max(i, j)}] = {h.e, i, e.pf[k - 1], e.pf[k]}; a = b; } }
  for (auto &s : side) for (int i : {s.first.first, s.first.second}) if (off[i] < 0) off[i] = norm(T.x[i] - S.eval<double>(T.uv[i].u, T.uv[i].v));
  if (c.capacity() < c.size() + T.t.size()) c.reserve(3 * (c.size() + T.t.size()));
  for (auto &t : T.t) { Piece p; p.kind = 2; p.id = f; for (int k = 0; k < 3; k++) { const int i = t[k], j = t[(k + 1) % 3]; p.x[k] = T.x[i]; p.uv[k] = T.uv[i]; if (off[i] < 0) continue; p.off[k] = off[i]; if (off[j] < 0) continue; auto it = side.find({std::min(i, j), std::max(i, j)}); if (it != side.end()) { const Side &q = it->second; p.e[k] = q.e; p.fa[k] = q.i == i ? q.fi : q.fj; p.fb[k] = q.i == i ? q.fj : q.fi; } }
    for (int k = 0; k < 3; k++) if (p.e[k] >= 0 && m.E[p.e[k]].sag > 0) p.sag[k] = sagitta(p, k);
    p.dev = deviation(p); c.push_back(p); } }
int Near::split(int i) {
  if (c[i].kid >= 0) return c[i].kid; const Piece p = c[i]; Piece a = p, b = p; const int kid = (int)c.size(); c[i].kid = kid;
  if (p.kind == 1) { const double f = 0.5 * (p.fa[0] + p.fb[0]); a.fb[0] = b.fa[0] = f; a.x[1] = b.x[0] = m.epoint(p.id, f); }
  else { const Surf<double> &S = m.ev().surf(m.F[p.id].surf); const SecondBound &M = bound(m.F[p.id].surf); int s = 0; double best = -1; for (int pass = 0; pass < 2 && best <= 0; pass++) for (int k = 0; k < 3; k++) { const V2 q[3] = {p.uv[k], p.uv[(k + 1) % 3], p.uv[k]}; const double z = pass ? norm(p.x[k] - p.x[(k + 1) % 3]) : M(q) + 1.01 * p.sag[k]; if (z > best) best = z, s = k; }      // the side with the largest error, else the longest
    const int t = (s + 1) % 3, r = (s + 2) % 3; V2 uv = (p.uv[s] + p.uv[t]) * 0.5; V3 x; double off = 0, f = 0; if (p.e[s] >= 0) { f = 0.5 * (p.fa[s] + p.fb[s]); x = m.epoint(p.e[s], f); uv = project(S, x, &uv); off = norm(x - S.eval<double>(uv.u, uv.v)); } else x = S.eval<double>(uv.u, uv.v);
    a.x[t] = b.x[s] = x; a.uv[t] = b.uv[s] = uv; a.off[t] = b.off[s] = off; a.fb[s] = b.fa[s] = f; a.e[t] = b.e[r] = -1; a.sag[t] = b.sag[r] = 0; if (p.sag[s] > 0) { a.sag[s] = sagitta(a, s); b.sag[s] = sagitta(b, s); } }
  if (p.kind == 1 && p.sag[0] > 0) { a.sag[0] = sagitta(a, 0); b.sag[0] = sagitta(b, 0); }
  a.dev = std::min(deviation(a), 0.999 * p.dev + 1e-300); b.dev = std::min(deviation(b), 0.999 * p.dev + 1e-300); c.push_back(a); c.push_back(b); return kid; }

Foot Near::foot(int i, const double w[3]) const {
  const Piece &p = c[i]; Foot q; q.kind = p.kind; q.id = p.id; if (p.kind == 0) { q.x = p.x[0]; return q; }
  if (p.kind == 1) { q.f = p.fa[0] * w[0] + p.fb[0] * w[1]; q.x = m.epoint(p.id, q.f); settle(q); return q; }
  for (int k = 0; k < 3; k++) if (p.e[k] >= 0 && w[(k + 2) % 3] < 1e-9) { q.kind = 1; q.id = p.e[k]; q.f = p.fa[k] * w[k] + p.fb[k] * w[(k + 1) % 3]; q.x = m.epoint(q.id, q.f); settle(q); return q; }
  q.uv = p.uv[0] * w[0] + p.uv[1] * w[1] + p.uv[2] * w[2]; q.x = m.ev().surf(m.F[p.id].surf).eval<double>(q.uv.u, q.uv.v);
  if (std::max({w[0], w[1], w[2]}) > 1 - 1e-9) settle(q); return q; }      // the corner of a triangle without a side on the outline can be a vertex
bool Near::on(const Foot &q, bool strict) const { return q.kind != 2 || m.locate(q.id, q.x, q.uv, 1e-9 * size) >= (strict ? 1 : 0); }
bool Near::hold(Foot &q) const {
  if (q.kind != 2 || on(q)) return false; double best = 1e300, f = 0; int e = -1; BBox p; p.add(q.x);
  for (auto &l : m.F[q.id].loops) for (auto &h : l) { BBox b = m.E[h.e].box; b.grow(m.E[h.e].sag); if (box_gap(b, p) >= best) continue; double g; const double d = m.eproject(h.e, q.x, g); if (d < best) best = d, f = g, e = h.e; }
  if (e < 0) return false;      // the search ran away to a place that is not a number: it does not count
  q.kind = 1; q.id = e; q.f = f; q.x = m.epoint(e, f); settle(q); return true; }
void Near::settle(Foot &q) const {
  const double tl = 1e-9 * size; if (q.kind == 2) { if (on(q, true)) return; const auto &O = m.outline(q.id); if (O.he.empty()) m.reaches(q.id, O); BBox X; X.add(q.x); X.grow(tl);
    for (int i : O.edges.hits(X)) { const int e = O.he[i].e; BBox b = m.E[e].box; b.grow(m.E[e].sag + tl); double f; if (b.has(q.x) && m.eproject(e, q.x, f) <= tl) { q.kind = 1; q.id = e; q.f = f; settle(q); return; } } return; }
  if (q.kind == 1) { const Edge &e = m.E[q.id]; for (int k = 0; k < 2; k++) { const int v = k ? e.v1 : e.v0; if ((k ? q.f > 0.5 : q.f < 0.5) && norm(q.x - m.V[v].x) <= tl) { q.kind = 0; q.id = v; q.x = m.V[v].x; return; } } } }
bool Near::release(Foot &q, const V3 &r) const {
  const double R = norm(r), e = 1e-9 * R; if (!(R > 0)) return false; Foot to; double best = -e;
  auto face = [&](int f, bool rev, int edge, double t) { const Surf<double> &S = m.ev().surf(m.F[f].surf); const V2 c = project(S, q.x); const V3 w = unit(cross(S.normal(c.u, c.v), m.etangent(edge, t) * (rev ? -1.0 : 1.0))); const double z = dot(r, w); if (z < best) { best = z; to.kind = 2; to.id = f; to.uv = c; to.x = q.x; } };
  if (q.kind == 1) { auto it = ef.find(q.id); if (it == ef.end()) return false; for (auto &h : it->second) face(h.e, h.rev, q.id, q.f); }
  else if (q.kind == 0) {
    auto it = ve.find(q.id); double len = size; if (it != ve.end()) for (int i : it->second) { len = std::min(len, m.E[i].len); for (int k = 0; k < 2; k++) if ((k ? m.E[i].v1 : m.E[i].v0) == q.id) { const double z = dot(r, unit(m.etangent(i, k)) * (k ? -1.0 : 1.0)); if (z < best) { best = z; to.kind = 1; to.id = i; to.f = k; to.x = q.x; } } }
    auto jt = vf.find(q.id); if (jt != vf.end()) for (int f : jt->second) { const Surf<double> &S = m.ev().surf(m.F[f].surf); const V2 c = project(S, q.x); const V3 n = S.normal(c.u, c.v); if (!(dot(n, n) > 0.5)) continue; const V3 p = n * dot(n, r) - r; const double z = norm(p); if (!(-z < best)) continue; const V3 x = q.x + p * (1e-3 * len / z); const V2 g = project(S, x, &c); const V3 y = S.eval<double>(g.u, g.v); if (m.locate(f, y, g, 1e-9 * size) == 1) { best = -z; to.kind = 2; to.id = f; to.uv = g; to.x = y; } } }
  if (to.kind < 0) return false; q = to; return true; }
V3 Near::outward(const Foot &q) const { auto it = sign.find(q.id); return m.ev().surf(m.F[q.id].surf).normal(q.uv.u, q.uv.v) * double(it == sign.end() ? 1 : it->second); }
bool Near::knife(int f) const {
  auto it = sharp.find(f); if (it != sharp.end()) return it->second; bool r = false; auto own = ef.end();
  for (auto &l : m.F[f].loops) for (auto &h : l) { own = ef.find(h.e); if (r || own == ef.end() || own->second.size() != 2) continue; const int a = own->second[0].e, b = own->second[1].e; if (a == b || !closed(a) || !closed(b)) continue;
    for (double t : {.5, .1, .9}) { const V3 x = m.epoint(h.e, t); V3 n[2]; int k = 0; for (int g : {a, b}) { const auto &S = m.ev().surf(m.F[g].surf); const V2 uv = project(S, x); n[k++] = S.normal(uv.u, uv.v) * double(sign.at(g)); } r = r || dot(n[0], n[1]) < -1 + 1e-6; } }
  return sharp[f] = r; }
int Near::inside(const V3 &x, double tol) const { if (in.empty()) for (auto &s : body.solids) in.emplace_back(new Inside(m, s)); int r = -1; for (size_t i = 0; i < in.size(); i++) { const int z = in[i]->classify(x, tol); if (z > r) r = z, at = (int)i; } return r; }
std::vector<std::vector<Foot>> Near::parts() const {
  std::vector<std::vector<Foot>> R; auto add = [&](const std::vector<int> &f, const std::vector<int> &e, const std::vector<int> &v) { R.emplace_back(); auto &r = R.back(); auto vertex = [&](int i) { Foot q; q.kind = 0; q.id = i; q.x = m.V[i].x; r.push_back(q); }; auto edge = [&](int i) { Foot q; q.kind = 1; q.id = i; q.f = 0.5; q.x = m.epoint(i, 0.5); r.push_back(q); };
    for (int i : v) vertex(i); for (int i : e) vertex(m.E[i].v0), edge(i); if (!f.empty()) for (auto &h : m.F[f[0]].loops[0]) vertex(m.E[h.e].v0), edge(h.e); for (int i : f) { Foot q; q.kind = 2; q.id = i; q.f = -1; r.push_back(q); } };      // f = -1: point still to be found
  for (auto &s : body.solids) for (auto &sh : s.shells) { std::vector<int> f; for (auto &u : sh) f.push_back(u.f); add(f, {}, {}); } for (int f : body.faces) add({f}, {}, {}); for (int e : body.edges) add({}, {e}, {}); for (int v : body.verts) add({}, {}, {v}); return R; }

// ------------------------------------------------------------------------------------------------ local minimum on the exact geometry
namespace {
struct Place { int n = 0; V3 x, d[2], h[3]; };               // derivatives with respect to the free coordinates; h: uu, uv, vv
Place place(const Near &N, const Foot &q) {
  Place p; p.x = q.x; const Model &m = N.m; if (q.kind == 2) { V3 D[6]; second(m.ev().surf(m.F[q.id].surf), q.uv, D); p.n = 2; p.x = D[0]; p.d[0] = D[1]; p.d[1] = D[2]; p.h[0] = D[3]; p.h[1] = D[4]; p.h[2] = D[5]; return p; }
  if (q.kind != 1) return p;
  p.n = 1; const Edge &e = m.E[q.id]; p.x = m.epoint(q.id, q.f); const Curve<double> *c = e.curve >= 0 ? &m.ev().curve(e.curve) : e.fit.get();
  if (c) { const double a = e.curve >= 0 ? e.t0 : c->t0, w = (e.curve >= 0 ? e.t1 : c->t1) - a; using J = Jet<Jet<double, 1>, 1>; J t; t.v = Jet<double, 1>(a + w * q.f, 0); t.d[0] = Jet<double, 1>(1.0); const auto r = c->eval<J>(t); p.d[0] = V3(r.x.d[0].v, r.y.d[0].v, r.z.d[0].v) * w; p.h[0] = V3(r.x.d[0].d[0], r.y.d[0].d[0], r.z.d[0].d[0]) * (w * w); return p; }
  // intersection of two surfaces: the curvature vector k has n_i . k = second fundamental form of surface i along the tangent
  p.d[0] = m.etangent(q.id, q.f); const double L = norm(p.d[0]); if (!(L > 0)) return p; const V3 t = p.d[0] * (1 / L); V3 n[2]; double k[2]; for (int i = 0; i < 2; i++) { const Surf<double> &S = m.ev().surf(i ? e.s2 : e.s1); const V2 u = project(S, p.x); V3 D[6]; second(S, u, D); n[i] = S.normal(u.u, u.v); const double A = dot(D[1], D[1]), B = dot(D[1], D[2]), C = dot(D[2], D[2]), g = dot(D[1], t), h = dot(D[2], t), z = A * C - B * B; if (!(z > 1e-20 * A * C)) return p; const double a = (g * C - h * B) / z, b = (h * A - g * B) / z; k[i] = dot(n[i], D[3] * (a * a) + D[4] * (2 * a * b) + D[5] * (b * b)); }
  const double g = dot(n[0], n[1]), D = 1 - g * g; if (D > 1e-8) p.h[0] = (n[0] * ((k[0] - g * k[1]) / D) + n[1] * ((k[1] - g * k[0]) / D)) * (L * L); return p; }
void move(const Near &N, Foot &q, const double *z) {
  const Model &m = N.m; if (q.kind == 1) { q.f = std::min(1.0, std::max(0.0, q.f + z[0])); q.x = m.epoint(q.id, q.f); return; }
  if (q.kind != 2) return; const Surf<double> &S = m.ev().surf(m.F[q.id].surf); q.uv = {q.uv.u + z[0], q.uv.v + z[1]}; if (S.type == ST::Nurbs) q.uv = {std::min((*S.ku)[S.nu], std::max((*S.ku)[S.pu], q.uv.u)), std::min((*S.kv)[S.nv], std::max((*S.kv)[S.pv], q.uv.v))}; q.x = S.eval<double>(q.uv.u, q.uv.v); }
// Newton iteration for the smallest |x - y| with x and y free on their surfaces and curves, damped so that it falls in every step
void solve(const Near &A, const Near &B, Foot &a, Foot &b, double scale) {
  double lam = 0; for (int it = 0; it < 60; it++) {
    const V3 r = a.x - b.x; const double f0 = dot(r, r); if (f0 < 1e-32 * scale * scale) return; const Place P = place(A, a), Q = place(B, b); const int n = P.n + Q.n; if (!n) return;
    V3 d[4]; double g[4], H[4][4], s[4]; bool fix[4]; for (int i = 0; i < n; i++) { const bool ina = i < P.n; d[i] = ina ? P.d[i] : -Q.d[i - P.n]; s[i] = norm(d[i]); s[i] = s[i] > 1e-14 * scale ? 1 / s[i] : 0; d[i] = d[i] * s[i]; g[i] = dot(r, d[i]);
      const Foot &q = ina ? a : b; const int k = ina ? i : i - P.n; double lo = -1e300, hi = 1e300, at = 0; if (q.kind == 1) lo = 0, hi = 1, at = q.f; else { const Surf<double> &S = (ina ? A : B).m.ev().surf((ina ? A : B).m.F[q.id].surf); if (S.type == ST::Nurbs) { lo = k ? (*S.kv)[S.pv] : (*S.ku)[S.pu]; hi = k ? (*S.kv)[S.nv] : (*S.ku)[S.nu]; at = k ? q.uv.v : q.uv.u; } }
      fix[i] = s[i] == 0 || (at <= lo && g[i] > 0) || (at >= hi && g[i] < 0); }
    double slope = 0; for (int i = 0; i < n; i++) if (!fix[i]) slope = std::max(slope, std::fabs(g[i])); if (slope <= 1e-16 * scale) return;
    double G[4][4]; for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { G[i][j] = dot(d[i], d[j]); double c = 0; if (i < P.n && j < P.n) c = dot(r, P.h[i + j]); else if (i >= P.n && j >= P.n) c = -dot(r, Q.h[i + j - 2 * P.n]); H[i][j] = G[i][j] + c * s[i] * s[j]; if (fix[i] || fix[j]) G[i][j] = H[i][j] = i == j; }
    bool down = false; double z[4]; Foot a1, b1; for (int attempt = 0; attempt < 14 && !down; attempt++) {
      const bool full = attempt == 0 && lam == 0; if (!full && lam == 0) lam = 1e-10; double C[4][4]; bool ok = true;
      for (int i = 0; i < n && ok; i++) for (int j = 0; j <= i; j++) { double t = full || attempt < 2 ? H[i][j] : G[i][j]; if (i == j) t += full ? 0 : lam; for (int k = 0; k < j; k++) t -= C[i][k] * C[j][k]; if (i == j) { if (!(t > 1e-13)) { ok = false; break; } C[i][i] = std::sqrt(t); } else C[i][j] = t / C[j][j]; }
      if (!ok) { if (!full) lam *= 10; continue; }
      for (int i = 0; i < n; i++) { z[i] = fix[i] ? 0 : -g[i]; for (int k = 0; k < i; k++) z[i] -= C[i][k] * z[k]; z[i] /= C[i][i]; } for (int i = n - 1; i >= 0; i--) { for (int k = i + 1; k < n; k++) z[i] -= C[k][i] * z[k]; z[i] /= C[i][i]; }
      double st[4]; for (int i = 0; i < n; i++) st[i] = z[i] * s[i]; for (double w = 1; w > 0.1; w *= 0.5) { a1 = a; b1 = b; double t[4]; for (int i = 0; i < n; i++) t[i] = w * st[i]; move(A, a1, t); move(B, b1, t + P.n); const V3 r1 = a1.x - b1.x; if (dot(r1, r1) < f0) { down = true; break; } }
      if (down) { if (attempt == 0) lam = lam < 1e-9 ? 0 : lam * 0.1; } else lam = std::max(1e-10, lam * 30); }
    if (!down) return; double step = 0; for (int i = 0; i < n; i++) step = std::max(step, std::fabs(z[i])); a = a1; b = b1; if (step < 1e-15 * scale) return; } }
// Next to contact the smallest |x - y| is flat. With the direction N and the distance t as unknowns the conditions stay regular there:
// N perpendicular to all tangents, x - y = t N, |N| = 1.
void touch(const Near &A, const Near &B, Foot &a, Foot &b, double scale) {
  V3 r = a.x - b.x; double t = norm(r); if (!(t > 0) || t > 1e-6 * scale) return; V3 N = r * (1 / t); { const Place P = place(A, a), Q = place(B, b); if (P.n == 2) N = unit(cross(P.d[0], P.d[1])); else if (Q.n == 2) N = unit(cross(Q.d[0], Q.d[1])); if (dot(N, r) < 0) N = -N; if (!(dot(N, N) > 0.5)) return; t = dot(N, r); }
  Foot a1 = a, b1 = b; double last = 1e300; for (int it = 0; it < 12; it++) { const Place P = place(A, a1), Q = place(B, b1); const int n = P.n + Q.n, k = n + 4; double J[8][8] = {}, f[8], M[8][8], g[8], s[4];
    r = a1.x - b1.x; for (int i = 0; i < n; i++) { const V3 d = i < P.n ? P.d[i] : -Q.d[i - P.n]; s[i] = norm(d); if (!(s[i] > 1e-14 * scale)) return; s[i] = scale / s[i]; const V3 e = d * (s[i] / scale); f[i] = dot(N, e); for (int j = 0; j < 3; j++) { J[i][n + j] = e[j]; J[n + j][i] = e[j]; } }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { V3 h; if (i < P.n && j < P.n) h = P.h[i + j]; else if (i >= P.n && j >= P.n) h = -Q.h[i + j - 2 * P.n]; J[i][j] = dot(N, h) * s[i] * s[j] / scale; }
    for (int j = 0; j < 3; j++) { f[n + j] = (r[j] - t * N[j]) / scale; J[n + j][n + j] = -t / scale; J[n + j][n + 3] = -N[j]; J[n + 3][n + j] = 2 * N[j]; } f[n + 3] = dot(N, N) - 1;
    double res = 0; for (int i = 0; i < k; i++) res += f[i] * f[i]; if (it > 3 && !(res < last)) break; last = res;
    double tr = 0; for (int i = 0; i < k; i++) { g[i] = 0; for (int l = 0; l < k; l++) g[i] -= J[l][i] * f[l]; for (int j = 0; j < k; j++) { M[i][j] = 0; for (int l = 0; l < k; l++) M[i][j] += J[l][i] * J[l][j]; } tr += M[i][i]; } for (int i = 0; i < k; i++) M[i][i] += 1e-13 * tr;
    for (int i = 0; i < k; i++) for (int j = 0; j <= i; j++) { double q = M[i][j]; for (int l = 0; l < j; l++) q -= M[i][l] * M[j][l]; if (i == j) { if (!(q > 0)) return; M[i][i] = std::sqrt(q); } else M[i][j] = q / M[j][j]; }
    for (int i = 0; i < k; i++) { for (int l = 0; l < i; l++) g[i] -= M[i][l] * g[l]; g[i] /= M[i][i]; } for (int i = k - 1; i >= 0; i--) { for (int l = i + 1; l < k; l++) g[i] -= M[l][i] * g[l]; g[i] /= M[i][i]; }
    double z[4]; for (int i = 0; i < n; i++) { if (std::fabs(g[i]) > 0.01) return; z[i] = g[i] * s[i]; } move(A, a1, z); move(B, b1, z + P.n); for (int j = 0; j < 3; j++) N[j] += g[n + j]; t += g[n + 3] * scale; if (norm(a1.x - b1.x) < norm(a.x - b.x)) a = a1, b = b1; } }

// ------------------------------------------------------------------------------------------------ sharp lower bounds for whole faces
// part of the axis next to a face of revolution
void along_axis(const Near &N, int f, const Surf<double> &S, double &v0, double &v1) {
  v0 = 1e300; v1 = -1e300; const Model &m = N.m; for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; double a = 1e300, b = -1e300; for (auto &x : e.poly) { const double v = dot(x - S.o, S.ez); a = std::min(a, v); b = std::max(b, v); } if (e.sag > 0 && b - a > 1e-13 * N.scale) a -= 3 * e.sag, b += 3 * e.sag; v0 = std::min(v0, a); v1 = std::max(v1, b); } }
// Distance of a point from a cylinder between the ends of a face.
double from_tube(const Near &N, int f, const Surf<double> &S, const V3 &x) { double v0, v1; along_axis(N, f, S, v0, v1); const V3 r = x - S.o; const double v = dot(r, S.ez); return std::hypot(norm(r - S.ez * v) - S.a, std::max({0.0, v0 - v, v - v1})); }
// Smallest n . (x - x0) over a face. It is exact where the face does not bend away from the plane, so that the piece with the solution needs no division.
double lowest(const Near &N, int f, const V3 &n, const V3 &x0) {
  const Model &m = N.m; const Surf<double> &S = m.ev().surf(m.F[f].surf); const double c = dot(S.o - x0, n); double lo = 1e300;
  if (S.type == ST::Sphere) return c - S.a;
  if (S.type == ST::Torus) { const double z = dot(S.ez, n); return c - S.a * std::sqrt(std::max(0.0, 1 - z * z)) - S.b; }
  if (S.type == ST::Plane) { for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; for (auto &x : e.poly) lo = std::min(lo, dot(x - x0, n)); if (e.sag == 0) continue; const Curve<double> *k = e.curve >= 0 ? &m.ev().curve(e.curve) : e.fit.get(); if (!k || k->type != CT::Ellipse) { lo -= 3 * e.sag; continue; }
        const double p = k->a * dot(k->ex, n), q = k->b * dot(k->ey, n), t0 = e.curve >= 0 ? e.t0 : k->t0, t1 = e.curve >= 0 ? e.t1 : k->t1, mid = 0.5 * (t0 + t1); double t = std::atan2(-q, -p); t -= 2 * PI * std::round((t - mid) / (2 * PI)); if (std::fabs(t - mid) <= 0.5 * std::fabs(t1 - t0)) lo = std::min(lo, dot(k->o - x0, n) - std::hypot(p, q)); }
    return lo; }
  if (S.type != ST::Cone && S.type != ST::Apex) return -1e300;
  double v0, v1; along_axis(N, f, S, v0, v1);
  const double z = dot(S.ez, n), w = std::sqrt(std::max(0.0, 1 - z * z)); for (double v : {v0, v1}) lo = std::min(lo, c + v * z - w * std::fabs(S.type == ST::Cone ? S.a + S.b * v : v * std::tan(S.a))); return lo; }
// Distance of two whole surfaces that are each at a constant distance from a point, a line, a circle or a plane; 0 if unknown.
double apart(const Surf<double> &A, const Surf<double> &B, double size) {
  auto rank = [](const Surf<double> &S) { return S.type == ST::Sphere ? 0 : S.type == ST::Cone && S.b == 0 ? 1 : S.type == ST::Torus ? 2 : S.type == ST::Plane ? 3 : 9; }; const int a = rank(A), b = rank(B); if (a > b) return apart(B, A, size); if (b == 9) return 0;
  // a ring in a cylinder or beside another ring: with a common axis both are lines or circles in one half plane, to which every point can be turned without coming farther from the other surface
  if (a > 0 && b == 2) { if (a == 2 && !(A.a >= A.b)) return 0; const V3 q = B.o - A.o; const double h = dot(q, B.ez), off = norm(q - B.ez * h) + norm(cross(A.ez, B.ez)) * 4 * size; if (!(B.a >= B.b) || off > 1e-9 * size) return 0;
    if (a == 1) return std::max(0.0, std::fabs(B.a - A.a) - B.b - off); const double D = std::hypot(B.a - A.a, h); return std::max({0.0, D - A.b - B.b - off, std::fabs(A.b - B.b) - D - off}); }
  const V3 r = B.o - A.o; const double ra = a == 0 ? A.a : a == 1 ? A.a : 0, rb = b < 2 ? B.a : 0; auto bend = [&](double sine) { return sine < 1e-9 ? sine * 4 * size : 1e300; };
  if (b == 3) { const V3 n = unit(cross(B.ex, B.ey)); const double t = a == 0 ? 0 : a == 1 ? bend(std::fabs(dot(n, A.ez))) : a == 2 ? A.a * norm(cross(n, A.ez)) + A.b : bend(norm(cross(n, unit(cross(A.ex, A.ey))))); return std::max(0.0, std::fabs(dot(r, n)) - ra - t); }
  double D, t = 0; if (b == 0) D = norm(r); else if (a == 0 && b == 1) D = norm(r - B.ez * dot(r, B.ez)); else if (b == 1) { const V3 c = cross(A.ez, B.ez); t = norm(c); if (t > 1e-9) return std::max(0.0, std::fabs(dot(r, c)) / t - ra - rb); t *= 4 * size; D = norm(r - A.ez * dot(r, A.ez)); }
  else { const double h = dot(r, B.ez); D = std::hypot(norm(r - B.ez * h) - B.a, h); return std::max({0.0, D - ra - B.b, B.b - D - ra}); }
  return std::max({0.0, D - ra - rb - t, rb - D - ra - t, a == b ? ra - D - rb - t : 0.0}); }
struct Gaps {                                                 // lower bound for the pieces of two faces from their whole surfaces
  const Near &A, &B; std::unordered_map<long long, double> g;
  double operator()(int a, int b) { const Piece &p = A.c[a], &q = B.c[b]; if (p.kind != 2 || q.kind != 2) return 0; const long long k = (long long)p.slot * (long long)B.fs.size() + q.slot; auto it = g.find(k); if (it != g.end()) return it->second; return g[k] = apart(A.m.ev().surf(A.m.F[p.id].surf), B.m.ev().surf(B.m.F[q.id].surf), std::max(A.size, B.size)) - 1e-14 * std::max(A.scale, B.scale); } };
double apart(const Surf<double> &S, const V3 &x) {           // of a point from a whole surface
  const V3 r = x - S.o; switch (S.type) {
    case ST::Plane: return std::fabs(dot(r, unit(cross(S.ex, S.ey)))); case ST::Sphere: return std::fabs(norm(r) - S.a); case ST::Nurbs: return 0;
    default: { const double z = dot(r, S.ez), h = norm(r - S.ez * z); if (S.type == ST::Torus) return std::fabs(std::hypot(h - S.a, z) - S.b); const double a = S.type == ST::Cone ? S.a : 0, b = S.type == ST::Cone ? S.b : std::tan(S.a); return std::fabs(h - a - b * z) / std::sqrt(1 + b * b); } } }
// |x - y| >= n . (x - y) for the direction n of the best solution x0, y0: smallest n . (x - x0) of pieces and nodes, found when asked for
struct Reach {
  const Near &N; V3 n, x0; std::vector<double> node, face; explicit Reach(const Near &N_) : N(N_) {}
  void aim(const V3 &d, const V3 &x) { n = d; x0 = x; node.assign(N.tree.n.size(), 1e301); face.assign(N.fs.size(), 1e301); }
  double piece(int i) { const Piece &p = N.c[i]; double z = 1e300; for (int k = 0; k < p.n(); k++) z = std::min(z, dot(p.x[k] - x0, n)); z -= p.dev; if (p.kind != 2 || z >= 0) return z; double &f = face[p.slot]; if (f > 1e300) f = lowest(N, p.id, n, x0); return std::max(z, f); }
  double below(int k) { double &r = node[k]; if (r <= 1e300) return r; const auto &q = N.tree.n[k]; double z = 1e300; if (q.kid >= 0) z = std::min(below(q.kid), below(q.kid + 1)); else for (int i = q.lo; i < q.hi; i++) z = std::min(z, piece(N.tree.item[i])); return node[k] = z; }
};
}  // namespace
Pair local(const Near &A, const Near &B, Foot a, Foot b) {
  Pair best; const double scale = std::max(A.scale, B.scale), tiny = 1e-15 * scale; auto better = [&]() { const double d = norm(a.x - b.x); if (!(d < best.d - tiny)) return false; best = {d, a, b}; return true; };
  if (A.on(a) && B.on(b)) better();
  for (int turn = 0; turn < 16; turn++) { solve(A, B, a, b, scale); touch(A, B, a, b, scale); const bool x = A.hold(a), y = B.hold(b); if (x || y) continue; A.settle(a); B.settle(b); const bool fell = better(); if (turn > 0 && !fell && best.d < 1e299 && turn > 3) break; const V3 r = a.x - b.x; if (norm(r) <= tiny) break; const bool u = A.release(a, r), v = B.release(b, -r); if (!u && !v) break; }
  return best; }

// ------------------------------------------------------------------------------------------------ branch and bound
namespace {
struct Item { double lb; int a, b; bool leaf; Close w; bool operator<(const Item &o) const { return lb > o.lb; } };      // nodes of the trees, or pieces
template <class F> void both(const Near &A, const Near &B, int a, int b, const F &f) {      // the pairs below a pair of nodes
  const auto &p = A.tree.n[a], &q = B.tree.n[b]; if (p.kid < 0 && q.kid < 0) { for (int i = p.lo; i < p.hi; i++) for (int j = q.lo; j < q.hi; j++) f(A.tree.item[i], B.tree.item[j], true); return; }
  if (q.kid < 0 || (p.kid >= 0 && p.box.diag() >= q.box.diag())) for (int k = 0; k < 2; k++) f(p.kid + k, b, false); else for (int k = 0; k < 2; k++) f(a, q.kid + k, false); }
template <class F> void halves(Near &A, Near &B, int a, int b, const F &f) { if (A.c[a].dev >= B.c[b].dev) { const int k = A.split(a); f(k, b); f(k + 1, b); } else { const int k = B.split(b); f(a, k); f(a, k + 1); } }
double smaller(const Near &A, const Near &B) { const double s = std::min(A.size, B.size); return s > 0 ? s : std::max(A.size, B.size); }      // a point has no size
// a common point because a part of one shape lies inside a solid of the other
bool contains(const Near &A, const Near &B, double tol, Pair &p) {
  if (A.body.solids.empty()) return false; const BBox &q = A.whole; if (!q.hits(B.whole)) return false;
  for (auto &part : B.parts()) for (Foot f : part) { if (f.f < 0) { f.uv = B.m.interior_uv(f.id); f.f = 0; f.x = B.m.ev().surf(B.m.F[f.id].surf).eval<double>(f.uv.u, f.uv.v); } const int z = q.has(f.x) ? A.inside(f.x, tol) : -1; if (z == 0) continue; if (z < 0) break; p.d = 0; p.b = f; p.a = Foot(); p.a.kind = 3; p.a.id = A.at; p.a.x = f.x; return true; }
  return false; }
bool contained(const Near &A, const Near &B, double tol, Pair &p) { if (contains(A, B, tol, p)) return true; if (!contains(B, A, tol, p)) return false; std::swap(p.a, p.b); return true; }
}  // namespace

// Is the solution the only one next to it? Second derivatives of the distance in the directions in which the points can move.
static bool isolated(const Near &A, const Near &B, const Pair &p) {
  const Place P = place(A, p.a), Q = place(B, p.b); const int n = P.n + Q.n; const V3 r = p.a.x - p.b.x; double C[4][4], s[4]; V3 d[4]; for (int i = 0; i < n; i++) { d[i] = i < P.n ? P.d[i] : -Q.d[i - P.n]; s[i] = norm(d[i]); if (!(s[i] > 0)) return false; s[i] = 1 / s[i]; }
  for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) { double t = dot(d[i], d[j]) * s[i] * s[j]; if (i < P.n && j < P.n) t += dot(r, P.h[i + j]) * s[i] * s[j]; else if (i >= P.n && j >= P.n) t -= dot(r, Q.h[i + j - 2 * P.n]) * s[i] * s[j]; for (int k = 0; k < j; k++) t -= C[i][k] * C[j][k]; if (i > j) { C[i][j] = t / C[j][j]; continue; } if (!(t > 1e-6)) return false; C[i][i] = std::sqrt(t); }
  return true; }
// The distance from whole faces, before anything is divided: a solution between the faces that are closest by their boxes and surfaces excludes most of the others.
// 2: it is the only one, since its distance is that of the two whole surfaces and all other faces are farther away. 1: some holds the faces that can be nearer. 0: nothing known.
int whole_faces(Near &A, Near &B, double tol, Search &R, std::vector<int> (&some)[2]) {
  const auto &p = A.covers(), &q = B.covers(); if (A.loose || B.loose || p.size() * q.size() > 200000) return 0; struct C { double lb; int i, j; }; std::vector<C> c; c.reserve(p.size() * q.size()); auto S = [](const Near &N, int i) -> const Surf<double> & { return N.m.ev().surf(N.m.F[N.fs[i]].surf); };
  for (size_t i = 0; i < p.size(); i++) for (size_t j = 0; j < q.size(); j++) c.push_back({box_gap(p[i], q[j]), (int)i, (int)j}); auto less = [](const C &a, const C &b) { return a.lb < b.lb; }; const double size = std::max(A.size, B.size), low = 1e-14 * std::max(A.scale, B.scale);
  std::vector<char> done(c.size(), 0); auto sharp = [&](size_t k) { if (done[k]) return c[k].lb; done[k] = 1; const auto &P = S(A, c[k].i), &Q = S(B, c[k].j); double d = apart(P, Q, size); auto tube = [](const Surf<double> &F) { return F.type == ST::Cone && F.b == 0; };
    if (tube(P) && Q.type == ST::Sphere) d = std::max(d, from_tube(A, A.fs[c[k].i], P, Q.o) - Q.a); if (tube(Q) && P.type == ST::Sphere) d = std::max(d, from_tube(B, B.fs[c[k].j], Q, P.o) - P.a); return c[k].lb = std::max(c[k].lb, d - low); };      // only where the boxes leave a pair among the first
  Pair best; std::set<size_t> tried; for (int turn = 0; turn < 3; turn++) {
    size_t k = 0; for (double lb = 1e300;; lb = 1e300) { for (size_t i = 0; i < c.size(); i++) if (c[i].lb < lb && !tried.count(i)) lb = c[i].lb, k = i; if (lb > 1e299 || done[k]) { if (lb >= best.d) turn = 3; break; } sharp(k); } if (turn == 3) break; tried.insert(k);
    const int i = c[k].i, j = c[k].j; const auto &P = S(A, i), &Q = S(B, j); auto put = [](const Near &N, int i, const Surf<double> &F, const V3 &y) { Foot f; f.kind = 2; f.id = N.fs[i]; f.uv = project(F, y); f.x = F.eval<double>(f.uv.u, f.uv.v); return f; };
    Foot a, b; if (P.type == ST::Sphere) b = put(B, j, Q, P.o), a = put(A, i, P, b.x); else a = put(A, i, P, Q.type == ST::Sphere ? Q.o : (q[j].lo + q[j].hi) * 0.5), b = put(B, j, Q, a.x), a = put(A, i, P, b.x);
    const Pair z = local(A, B, a, b); if (z.d < best.d) best = z; if (best.d <= c[k].lb + tol) break; }
  // a spline surface and a sphere: from the centre, where only the spline surface has to be divided
  for (size_t k = 0; k < c.size() && best.d < 1e299; k++) { if (c[k].lb >= best.d - tol) continue; const bool ball = S(B, c[k].j).type == ST::Sphere; if (!ball && S(A, c[k].i).type != ST::Sphere) continue; Near &N = ball ? A : B; const int f = N.fs[ball ? c[k].i : c[k].j]; const auto &Q = ball ? S(B, c[k].j) : S(A, c[k].i); if (N.m.ev().surf(N.m.F[f].surf).type != ST::Nurbs) continue;
    Near one(N, {f}); double lb; const Pair z = one.nearest(Q.o, best.d + Q.a, &lb); if (z.d < best.d + Q.a && z.d > Q.a) { Foot y; y.kind = 2; y.id = ball ? B.fs[c[k].j] : A.fs[c[k].i]; y.uv = project(Q, z.a.x); y.x = Q.eval<double>(y.uv.u, y.uv.v); const Pair w = ball ? local(A, B, z.a, y) : local(A, B, y, z.a); if (w.d < best.d) best = w; } c[k].lb = std::max(c[k].lb, lb - Q.a); }
  if (!(best.d < 1e299) || best.d <= 100 * tol) return 0; std::vector<size_t> left; std::set<int> fa, fb; for (size_t k = 0; k < c.size(); k++) if (c[k].lb <= best.d + tol && sharp(k) <= best.d + tol) left.push_back(k), fa.insert(A.fs[c[k].i]), fb.insert(B.fs[c[k].j]);
  some[0].assign(fa.begin(), fa.end()); some[1].assign(fb.begin(), fb.end()); if (left.empty()) return 0; if (!isolated(A, B, best)) return 1;
  // several pairs only if the solution lies on their common edge, or if they are parts of the same two surfaces: these come closest at one place
  auto same = [&](const Surf<double> &F, const Surf<double> &G) { return F.type == G.type && F.type != ST::Nurbs && F.type != ST::Plane && norm(F.o - G.o) <= low && norm(cross(F.ez, G.ez)) <= 1e-14 && std::fabs(F.a - G.a) <= low && std::fabs(F.b - G.b) <= low; };
  auto holds = [&](const Near &N, const Foot &q, int f) { if (q.kind == 2) return q.id == f || same(N.m.ev().surf(N.m.F[q.id].surf), N.m.ev().surf(N.m.F[f].surf)); if (q.kind == 0) { const auto &v = N.vf.at(q.id); return std::find(v.begin(), v.end(), f) != v.end(); } for (auto &h : N.ef.at(q.id)) if (h.e == f) return true; return false; };
  double lb = best.d; for (size_t k : left) { if (c[k].lb < best.d - tol || !holds(A, best.a, A.fs[c[k].i]) || !holds(B, best.b, B.fs[c[k].j])) return 1; lb = std::min(lb, c[k].lb); }
  R.all = {best}; R.group = {0}; R.bound = lb; return 2; }

// Pairs closer than `below`, and always those that touch: the search ends at its tolerance before the bound, so the bound has to lie beyond it, also for below = 0
static Search search(Near &A, Near &B, double below, bool all) {
  Search R; const double scale = std::max(A.scale, B.scale), zero = 1e-13 * scale, limit = std::max(below, 0.0) + 4e-9 * scale; Pair best;
  double tol = 1e-9 * scale; Gaps faces{A, B, {}};
  Reach ra(A), rb(B); bool aimed = false; double slack = -1e-12 * scale; auto found = [&](const Pair &p) { if (!(p.d < best.d)) return; best = p; aimed = p.d > zero; if (aimed) { const V3 n = (p.a.x - p.b.x) * (1 / p.d); ra.aim(n, p.a.x); rb.aim(-n, p.b.x); } };
  std::priority_queue<Item> q; auto left = [&]() { return std::min(best.d, limit); };
  auto add = [&](int a, int b, double lb, double cut) { Item i; i.a = a; i.b = b; i.leaf = true; const double g = box_gap(A.box(a), B.box(b)); if (g > cut || (aimed && ra.piece(a) + rb.piece(b) >= slack)) return; i.w = closest(A.c[a], B.c[b]); i.lb = std::max({lb, g, faces(a, b), i.w.d - A.c[a].dev - B.c[b].dev}); if (i.lb <= cut) q.push(i); };
  auto nodes = [&](int a, int b, double lb, double cut) { Item i; i.a = a; i.b = b; i.leaf = false; i.lb = std::max(lb, box_gap(A.tree.n[a].box, B.tree.n[b].box)); if (i.lb <= cut && !(aimed && ra.below(a) + rb.below(b) >= slack)) q.push(i); };
  { int a = 0, b = 0; for (bool leaf = false; !leaf;) { double g = 1e300; int u = 0, v = 0; both(A, B, a, b, [&](int x, int y, bool l) { const BBox p = l ? A.box(x) : A.tree.n[x].box, z = l ? B.box(y) : B.tree.n[y].box; const double h = box_gap(p, z) + 1e-3 * norm(p.lo + p.hi - z.lo - z.hi); if (h < g) g = h, u = x, v = y, leaf = l; }); a = u; b = v; }      // a first solution straight down the trees
    const Close w = closest(A.c[a], B.c[b]); found(local(A, B, A.foot(a, w.a), B.foot(b, w.b))); }
  nodes(0, 0, 0, left()); double low = 0; bool done = false;
  while (!q.empty()) { const Item i = q.top(); if (i.lb >= left() - tol || best.d <= zero) { low = std::min(i.lb, left()); done = true; break; } q.pop(); if (++R.steps % 5000 == 0) tol *= 10; if (R.steps > 40000) { low = i.lb; done = true; R.complete = false; break; }
    if (!i.leaf) { if (!(aimed && ra.below(i.a) + rb.below(i.b) >= slack)) both(A, B, i.a, i.b, [&](int a, int b, bool leaf) { if (leaf) add(a, b, i.lb, left()); else nodes(a, b, i.lb, left()); }); continue; }
    if (aimed && ra.piece(i.a) + rb.piece(i.b) >= slack) continue;
    const double dev = A.c[i.a].dev + B.c[i.b].dev; const Foot a = A.foot(i.a, i.w.a), b = B.foot(i.b, i.w.b); const bool last = dev <= 0.1 * tol; if (last || norm(a.x - b.x) < left()) { found(local(A, B, a, b)); }
    if (!last) halves(A, B, i.a, i.b, [&](int a, int b) { add(a, b, i.lb, left()); }); }
  // Faces that cross at a very flat angle are near each other for a long way: the search ends with a larger tolerance, at the depth of one part in the other, on one order of the parts and not on the other. Then the crossing itself is looked for. Such depths are small; parts farther apart than 1e-4 of the size are not asked, as it can take seconds for long ones.
  if (done && tol > 1e-9 * scale && best.d > zero && best.d < 1e-4 * scale && low <= zero) { Pair p; if (contact(A, B, 1e-9 * scale, p) != Contact::None && p.d < best.d) best = p, low = 0; }
  if (best.d <= zero) { best.d = 0; best.a.x = best.b.x = (best.a.x + best.b.x) * 0.5; }
  R.bound = best.d == 0 ? 0 : done ? std::max(0.0, low) : left(); if (best.d >= below && best.d > 1e-9 * scale) return R;
  R.all = {best}; R.group = {0}; if (!all) return R; slack = 1e-9 * scale;
  // every solution: the pieces that can hold one are divided to 2e-3 of the size and searched from their closest points
  const double small = smaller(A, B), same = 1e-9 * scale, cut = best.d + same, fine = 2e-3 * small, near = 1e-6 * small + 1e-12 * scale; q = std::priority_queue<Item>(); nodes(0, 0, 0, cut); int count = 0; std::vector<Close> w;
  std::map<std::array<long long, 3>, std::vector<int>> grid; auto cell = [&](const V3 &x) { return std::array<long long, 3>{(long long)std::floor(x.x / near), (long long)std::floor(x.y / near), (long long)std::floor(x.z / near)}; }; grid[cell(best.a.x)].push_back(0);
  while (!q.empty()) { const Item i = q.top(); q.pop(); if (++count > 40000 || R.all.size() > 1500) { R.complete = false; break; } if (!i.leaf) { both(A, B, i.a, i.b, [&](int a, int b, bool leaf) { if (leaf) add(a, b, i.lb, cut); else nodes(a, b, i.lb, cut); }); continue; }
    if (A.c[i.a].dev + B.c[i.b].dev > fine) { halves(A, B, i.a, i.b, [&](int a, int b) { add(a, b, i.lb, cut); }); continue; }
    closest(A.c[i.a], B.c[i.b], &w, same); for (auto &z : w) { Pair p = local(A, B, A.foot(i.a, z.a), B.foot(i.b, z.b)); if (!(p.d <= cut)) continue; if (p.d <= zero) p.d = 0, p.a.x = p.b.x = (p.a.x + p.b.x) * 0.5; const auto k = cell(p.a.x); bool old = false;
      for (int x = -1; x < 2 && !old; x++) for (int y = -1; y < 2 && !old; y++) for (int t = -1; t < 2 && !old; t++) { auto it = grid.find({k[0] + x, k[1] + y, k[2] + t}); if (it != grid.end()) for (int j : it->second) if (norm(R.all[j].a.x - p.a.x) < near && norm(R.all[j].b.x - p.b.x) < near) { old = true; break; } }
      if (!old) { grid[k].push_back((int)R.all.size()); R.all.push_back(p); } } }
  // solutions belong together if the distance is also reached halfway between them: every set is compared with the nearest ones until none can be joined
  const int n = (int)R.all.size(); std::vector<int> up(n); std::iota(up.begin(), up.end(), 0); auto top = [&](int i) { while (up[i] != i) i = up[i] = up[up[i]]; return i; }; std::set<std::pair<int, int>> tried;
  auto halfway = [&](const Pair &p, const Pair &z, double gap) { const V3 x = (p.a.x + z.a.x) * 0.5, y = (p.b.x + z.b.x) * 0.5; const Pair h = local(A, B, A.nearest(x).a, B.nearest(y).a); return h.d <= cut && norm(h.a.x - x) < 0.25 * gap && norm(h.b.x - y) < 0.25 * gap; };
  for (bool joined = n > 1; joined;) { joined = false; std::map<int, std::vector<std::tuple<double, int, int>>> o; for (int i = 0; i < n; i++) { double g = 1e300; int k = -1; for (int j = 0; j < n; j++) if (top(j) != top(i)) { const double d = std::max(norm(R.all[i].a.x - R.all[j].a.x), norm(R.all[i].b.x - R.all[j].b.x)); if (d < g && !tried.count({std::min(i, j), std::max(i, j)})) g = d, k = j; } if (k >= 0) o[top(i)].push_back({g, i, k}); }
    for (auto &q : o) { std::sort(q.second.begin(), q.second.end()); int count = 0; for (auto &z : q.second) { const int i = std::get<1>(z), j = std::get<2>(z); if (top(i) == top(j)) continue; if (++count > 6) break; tried.insert({std::min(i, j), std::max(i, j)}); if (halfway(R.all[i], R.all[j], std::get<0>(z))) { up[top(j)] = top(i); joined = true; } } } }
  std::map<int, int> number; R.group.clear(); for (int i = 0; i < n; i++) R.group.push_back(number.emplace(top(i), (int)number.size()).first->second);
  return R; }

Search distance(Near &A, Near &B, double limit, bool all) {
  const bool some = !all && !A.loose && !B.loose; if (!some) A.grow(), B.grow(); A.covers(); B.covers(); const double tol = 1e-9 * std::max(A.scale, B.scale); Search R; Pair p; if (contained(A, B, tol, p)) { R.all = {p}; R.group = {0}; return R; } if (!some) return search(A, B, limit, all);
  std::vector<int> f[2]; const int k = whole_faces(A, B, tol, R, f); if (k == 2) { if (R.all[0].d >= limit && R.all[0].d > tol) R = Search(), R.bound = limit; return R; }
  std::unique_ptr<Near> part[2]; Near *N[2] = {&A, &B}; for (int i = 0; i < 2; i++) { if (k == 1 && !N[i]->grown && ++N[i]->asked < 3) part[i].reset(new Near(*N[i], f[i])), N[i] = part[i].get(); else N[i]->grow(); }      // a shape that is asked again and again gets all its pieces once
  return search(*N[0], *N[1], limit, all); }

// Common point of two pieces inside the outlines of their faces, and how the faces (or a free edge and a face) lie there
static Spot spot(const Piece &p, const Piece &q, double tol) {
  std::vector<Close> w; Spot r; r.d = closest(p, q, &w, 0.1 * tol).d; for (int k = 0; k < 3; k++) { r.a[k] = r.b[k] = 0; for (auto &z : w) r.a[k] += z.a[k] / w.size(), r.b[k] += z.b[k] / w.size(); } return r; }
static bool outline(const Piece &p, const double w[3]) { for (int k = 0; k < 3; k++) if (p.e[k] >= 0 && w[(k + 2) % 3] < 1e-9) return true; return false; }      // of a triangle: as in Near::foot
static bool meet(Near &A, Near &B, int i, int j, double tol, const Spot &w, Meeting &r);
bool meet(Near &A, Near &B, int i, int j, double tol, Meeting &r) { return (A.c[i].kind == 2 || B.c[j].kind == 2) && meet(A, B, i, j, tol, spot(A.c[i], B.c[j], tol), r); }
static bool meet(Near &A, Near &B, int i, int j, double tol, const Spot &w, Meeting &r) {
  const int ka = A.c[i].kind, kb = B.c[j].kind; if ((ka == 2 && outline(A.c[i], w.a)) || (kb == 2 && outline(B.c[j], w.b))) return false;
  Foot a = A.foot(i, w.a), b = B.foot(j, w.b); if ((ka == 2 && a.kind != 2) || (kb == 2 && b.kind != 2)) return false; solve(A, B, a, b, std::max(A.scale, B.scale)); if (!(norm(a.x - b.x) <= tol) || !A.on(a, true) || !B.on(b, true)) return false; r.p = {norm(a.x - b.x), a, b}; r.angle = ka > 0 && kb > 0; if (!r.angle) return true;
  double bend = 0; V3 n[2]; for (int k = 0; k < 2; k++) { const Foot &q = k ? b : a; const Near &N = k ? B : A; if (q.kind == 2) { n[k] = N.outward(q); bend += std::max(std::fabs(N.curvature(q, n[k])), std::fabs(N.curvature(q, -n[k]))); } else n[k] = unit(N.m.etangent(q.id, q.f)); }
  const double flat = std::sqrt(4 * bend * tol) + 1e-7, c = dot(n[0], n[1]); r.same = c > 0; r.crossing = (ka == 2 && kb == 2 ? norm(cross(n[0], n[1])) : std::fabs(c)) > flat; return true; }      // surfaces that cross at an angle t with the curvature k are t^2 / 2 k deep in each other

// Do two shapes only touch? Two faces of solids that cross at an angle inside their outlines have material in common next to the crossing, and
// so have coincident faces with the material on the same side. Faces that run beside each other, as the flanks of a nut that is a little too high on its bolt, do not cross: there a point of one
// boundary that lies deeper than the tolerance in the other solid is the proof. sure: the search came to its end.
// Two faces of solids on one plane, cylinder, cone, sphere or torus with the material on different sides, as a bolt that fills its hole: wherever they meet they only touch. same_surface: how far both surfaces are
// apart at most within the boxes of the faces, 1e300 if they are of different kinds. It has to be a tenth of the tolerance, so no point of one face lies deeper than the tolerance behind the other, and their normals cannot tell a crossing.
static double same_surface(const Near &A, int f, const Near &B, int g) {
  const Surf<double> &F = A.m.ev().surf(A.m.F[f].surf), &G = B.m.ev().surf(B.m.F[g].surf); if (F.type != G.type || F.hasoff || G.hasoff || !A.closed(f) || !B.closed(g)) return 1e300; BBox box = A.m.fbox(f); const BBox &other = B.m.fbox(g); box.add(other.lo); box.add(other.hi); const V3 c = (box.lo + box.hi) * 0.5; const double r = 0.5 * box.diag();
  if (F.type == ST::Sphere) return norm(F.o - G.o) + std::fabs(F.a - G.a);
  if (F.type == ST::Plane) { const V3 n = F.normal(0, 0), k = G.normal(0, 0) * (dot(n, G.normal(0, 0)) < 0 ? -1. : 1.); return std::fabs(dot(c - F.o, n) - dot(c - G.o, k)) + r * norm(n - k); }
  if (F.type == ST::Cone) { const double s = dot(F.ez, G.ez) < 0 ? -1 : 1, h = dot(c - F.o, F.ez), k = dot(c - G.o, G.ez); return norm(F.o + F.ez * h - G.o - G.ez * k) * (1 + std::fabs(F.b)) + std::fabs(F.a + F.b * h - G.a - G.b * k) + r * (norm(F.ez - G.ez * s) * (1 + std::fabs(F.b)) + std::fabs(F.b - s * G.b)); }
  if (F.type == ST::Torus) return norm(F.o - G.o) + std::fabs(F.a - G.a) + std::fabs(F.b - G.b) + F.a * norm(F.ez - G.ez * (dot(F.ez, G.ez) < 0 ? -1. : 1.));
  return 1e300; }
static bool facing(const Near &A, int f, const Near &B, int g, double tol) {
  if (!(same_surface(A, f, B, g) <= 0.1 * tol)) return false; const Surf<double> &F = A.m.ev().surf(A.m.F[f].surf), &G = B.m.ev().surf(B.m.F[g].surf); Foot x, y; x.kind = y.kind = 2; x.id = f; y.id = g; x.uv = A.m.interior_uv(f); x.x = F.eval<double>(x.uv.u, x.uv.v); y.uv = project(G, x.x); y.x = G.eval<double>(y.uv.u, y.uv.v); return dot(A.outward(x), B.outward(y)) < -0.99; }
// A plane face f and a face g on a plane, cylinder or cone cannot cross inside of their outlines if one lies on one side of the surface of the other: they have parts of their outlines in common at most, as
// the head of a bolt and the hole below it. Heights over the plane are linear along the straight lines of g, which end at its outline; distances from an axis have their largest value on the outline of a plane
// face, and in a plane across the axis the smallest one too, unless the axis passes through the face.
static bool one_side(const Near &A, int f, const Near &B, int g, double tol) {
  const Surf<double> &F = A.m.ev().surf(A.m.F[f].surf), &G = B.m.ev().surf(B.m.F[g].surf); const double lim = 0.1 * tol; if (F.type != ST::Plane || (G.type != ST::Plane && G.type != ST::Cone)) return false;
  // smallest and largest value of a function on the outline of a face; exact: gives them for edges where they are known, else the polyline and its sagitta
  const auto range = [](const Model &m, int face, auto value, auto exact, double &lo, double &hi) { lo = 1e300; hi = -1e300; for (auto &l : m.F[face].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; double a = 1e300, b = -1e300; if (!exact(e, a, b)) { for (auto &x : e.poly) a = std::min(a, value(x)), b = std::max(b, value(x)); a -= 1.5 * e.sag; b += 1.5 * e.sag; } lo = std::min(lo, a); hi = std::max(hi, b); } };
  double lo, hi; const V3 n = F.normal(0, 0), z = G.ez;
  range(B.m, g, [&](const V3 &x) { return dot(x - F.o, n); }, [&](const Edge &e, double &a, double &b) {
    if (e.curve >= 0) { const auto &c = B.m.ev().curve(e.curve); if (c.type != CT::Ellipse) return false; const double h = dot(c.o - F.o, n), w = std::hypot(c.a * dot(c.ex, n), c.b * dot(c.ey, n)); a = h - w; b = h + w; return true; }
    for (int k : {e.s1, e.s2}) if (k >= 0) if (const auto &S = B.m.ev().surf(k); S.type == ST::Plane) { const V3 q = S.normal(0, 0); if (norm(cross(q, n)) * e.len <= 0.01 * lim) { a = 1e300; b = -1e300; for (auto &x : e.poly) a = std::min(a, dot(x - F.o, n)), b = std::max(b, dot(x - F.o, n)); return true; } } return false; }, lo, hi);
  if (lo >= -lim || hi <= lim) return true; if (G.type != ST::Cone || G.b != 0) return false;
  const auto away = [&](const V3 &x) { const V3 r = x - G.o; return norm(r - z * dot(r, z)); };
  range(A.m, f, away, [&](const Edge &e, double &a, double &b) {
    if (e.curve >= 0) { const auto &c = A.m.ev().curve(e.curve); if (c.type != CT::Ellipse || c.a != c.b || norm(cross(cross(c.ex, c.ey), z)) * c.a > 0.01 * lim) return false; const double w = away(c.o); a = c.a - w; b = c.a + w; return a > 0; }
    for (int k : {e.s1, e.s2}) if (k >= 0) if (const auto &S = A.m.ev().surf(k); S.type == ST::Cone && S.b == 0 && norm(cross(S.ez, z)) * (e.len + norm(e.poly[0] - S.o)) <= 0.01 * lim) { const double w = away(S.o); a = S.a - w; b = S.a + w; return a > 0; } return false; }, lo, hi);
  if (hi <= G.a + lim) return true; if (!(lo >= G.a - lim) || norm(cross(n, z)) > 1e-9) return false; const V3 x = G.o + z * (dot(F.o - G.o, n) / dot(z, n)); return A.m.locate(f, x, project(F, x), 0) < 0; }
Contact contact(Near &A, Near &B, double tol, Pair &hit, bool *sure) {
  A.grow(); B.grow(); Pair p; if (contained(A, B, tol, p)) { hit = p; return Contact::Overlap; } const double scale = std::max(A.scale, B.scale), whole = smaller(A, B); Contact R = Contact::None; Gaps faces{A, B, {}}; std::vector<Item> st, late; int count = 0;      // late: triangles as coarse as those of a long wire, and apart from each other; what lies close is asked first
  std::map<std::pair<int, int>, int> asked; std::map<std::pair<int, int>, bool> level_with; const auto level = [&](int f, int g) { const auto q = level_with.emplace(std::make_pair(f, g), false); if (q.second) q.first->second = facing(A, f, B, g, tol); return q.first->second; };
  // An edge of a face that is level with another one lies in the surface of that one, and does not cross it. Asked with every point of the edge, as edges of files can lie beside their faces.
  std::map<int, std::vector<int>> faces_of[2]; std::map<std::array<int, 3>, bool> level_edge; const auto lies = [&](const Near &P, int e, const Near &Q, int g, bool turn) { const auto q = level_edge.emplace(std::array<int, 3>{e, g, turn}, false); if (!q.second) return q.first->second; auto &of = faces_of[turn]; if (of.empty()) for (auto &s : P.body.solids) for (auto &sh : s.shells) for (auto &u : sh) for (auto &l : P.m.F[u.f].loops) for (auto &h : l) of[h.e].push_back(u.f); bool on = false; for (int f : of[e]) on = on || (turn ? level(g, f) : level(f, g)); if (!on) return false;
    const Surf<double> &S = Q.m.ev().surf(Q.m.F[g].surf); const Edge &E = P.m.E[e]; for (size_t i = 0; on && i < E.poly.size(); i++) on = std::fabs(sdist(S, E.poly[i])) <= 0.5 * tol && (i == 0 || std::fabs(sdist(S, P.m.epoint(e, 0.5 * (E.pf[i - 1] + E.pf[i])))) <= 0.5 * tol); return q.first->second = on; };
  // Pairs that cannot change the answer any more once a contact is known: only a face tells an overlap, and only where it meets a face or an edge.
  // Faces that cannot cross can still tell that a point of one lies deep in the other part. That is asked a dozen times for a pair of faces; afterwards nothing is left to ask.
  std::map<std::pair<int, int>, bool> apart_with; const auto silent = [&](int f, int g) { const auto n = asked.find({f, g}); if (n == asked.end() || n->second < 12) return false; const auto q = apart_with.emplace(std::make_pair(f, g), false); if (q.second) q.first->second = one_side(A, f, B, g, tol) || one_side(B, g, A, f, tol); return q.first->second; };
  const auto rests = [&](int a, int b) { const int ka = A.c[a].kind, kb = B.c[b].kind; if (ka == 0 || kb == 0 || (ka == 1 && kb == 1)) return true; return ka == 2 && kb == 2 ? level(A.c[a].id, B.c[b].id) || silent(A.c[a].id, B.c[b].id) : ka == 1 ? lies(A, A.c[a].id, B, B.c[b].id, false) : lies(B, B.c[b].id, A, A.c[a].id, true); };
  auto add = [&](int a, int b) { if (box_gap(A.box(a), B.box(b)) > tol || faces(a, b) > tol || (R == Contact::Touch && rests(a, b))) return; Item i; i.a = a; i.b = b; i.leaf = true; i.w = closest(A.c[a], B.c[b]); const double dev = A.c[a].dev + B.c[b].dev; if (i.w.d <= dev + tol) (dev > 0.02 * whole && i.w.d > 0.1 * dev ? late : st).push_back(i); };
  auto nodes = [&](int a, int b) { if (box_gap(A.tree.n[a].box, B.tree.n[b].box) > tol) return; Item i; i.a = a; i.b = b; i.leaf = false; st.push_back(i); }; nodes(0, 0);
  const auto behind = [&](const Near &P, int p, const double *w, const Near &Q, int g, double far, Pair &z, bool turn) {      // the point of the piece p of P, at most far behind the face g of Q
    if (Q.body.solids.empty() || P.body.solids.empty()) return false; Foot x = P.foot(p, w); if (x.kind != 2 || !P.on(x, true)) return false; Foot y; y.kind = 2; y.id = g; const Surf<double> &S = Q.m.ev().surf(Q.m.F[g].surf); y.uv = project(S, x.x); y.x = S.eval<double>(y.uv.u, y.uv.v); const double d = norm(x.x - y.x);
    if (d <= tol || d > far || !Q.closed(g) || !Q.on(y, true) || !(dot(x.x - y.x, Q.outward(y)) < -0.99 * d) || Q.inside(x.x, tol) != 1) return false; z.a = turn ? y : x; z.b = turn ? x : y; return true; };
  const double mid[3] = {1 / 3.0, 1 / 3.0, 1 / 3.0};
  const auto deep = [&](const Near &P, int p, const Near &Q, int q, Pair &z, bool turn) { return behind(P, p, mid, Q, Q.c[q].id, Q.c[q].dev + P.c[p].dev + tol, z, turn); };
  // The dozen pieces of a pair of faces that are asked first lie beside each other, where a part moved by a few tolerances can stand clear of its socket. So points from all over both faces are asked once, before the search divides them to the end.
  std::map<int, std::vector<int>> pieces_of[2]; const auto pieces = [&](const Near &P, bool turn) { auto &of = pieces_of[turn]; if (of.empty()) for (size_t i = 0; i < P.c.size(); i++) if (P.c[i].kind == 2) of[P.c[i].id].push_back((int)i); };
  const auto spread = [&](const Near &P, int f, const Near &Q, int g, Pair &z, bool turn) {
    pieces(P, turn); const auto &v = pieces_of[turn][f]; const size_t n = std::min<size_t>(v.size(), 24); for (size_t k = 0; k < n; k++) if (behind(P, v[(2 * k + 1) * v.size() / (2 * n)], mid, Q, g, 1e300, z, turn)) return true; return false; };
  // Two parts of which one was moved along a common wall by much more than the tolerance: the new place of the wall lies deep in the other part and near no face of it, and its rim runs along the other faces. No pair of pieces
  // tells that, so points of every face are asked against the whole other part; the one that is found has to be farther than the tolerance from its boundary.
  const auto within = [&](const Near &P, Near &Q, Pair &z, bool turn) {
    if (Q.body.solids.empty() || P.body.solids.empty()) return false; pieces(P, turn); const auto &of = pieces_of[turn]; BBox room = Q.whole; room.grow(-tol); const size_t most = std::min<size_t>(24, 1 + 400 / of.size());
    for (auto &v : of) { if (!P.closed(v.first)) continue; const size_t n = std::min(v.second.size(), most); for (size_t k = 0; k < n; k++) { const Foot x = P.foot(v.second[(2 * k + 1) * v.second.size() / (2 * n)], mid); if (x.kind != 2 || !room.has(x.x) || !P.on(x, true) || Q.inside(x.x, tol) != 1) continue; const Pair q = Q.closest_to(x.x); if (!(q.d > tol)) continue; z.a = turn ? q.a : x; z.b = turn ? x : q.a; return true; } }
    return false; };
  // A small piece of P that lies on the outer side of the surface of a piece of Q, as faces that only have a line in common: nothing crosses there. Its corners and the middles of its sides are asked.
  const auto outside = [&](const Near &P, int p, const Near &Q, int q) {
    const Piece &z = Q.c[q]; if (!Q.closed(z.id)) return false; const Surf<double> &S = Q.m.ev().surf(Q.m.F[z.id].surf); V2 at = (z.uv[0] + z.uv[1] + z.uv[2]) * (1 / 3.0); static const double W[6][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0.5, 0.5, 0}, {0, 0.5, 0.5}, {0.5, 0, 0.5}};
    for (auto &w : W) { const V3 x = P.foot(p, w).x; Foot y; y.kind = 2; y.id = z.id; y.uv = at = project(S, x, S.type == ST::Nurbs ? &at : nullptr); y.x = S.eval<double>(at.u, at.v); if (!(dot(x - y.x, Q.outward(y)) >= -tol)) return false; } return true; };      // also beside a spline that ends before: over the plane at its border
  // Two surfaces of one kind that nearly coincide, as a part a little out of its socket, are near each other everywhere, and dividing never ends. The height of the one over the other is a function as smooth as the surfaces and not
  // larger than their distance `far`. On a piece that turns by the angle s it is the quadratic function through its values at the corners and the middles of the sides, but for less than 0.05 far s^3 (on a line far s^3 / 125),
  // and that function is nowhere below its smallest Bernstein coefficient. Where this is not deeper than the tolerance, on the outer side of a face that looks the other way, the faces do not cross.
  // As long as no contact is known they must not touch either: the function has to stay above the tolerance.
  std::map<std::pair<int, int>, double> far_apart; const auto clear = [&](const Near &P, int p, const Near &Q, int q, double far) {
    const Piece &u = P.c[p]; const Surf<double> &F = P.m.ev().surf(P.m.F[u.id].surf), &S = Q.m.ev().surf(Q.m.F[Q.c[q].id].surf); static const double W[6][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {0.5, 0.5, 0}, {0, 0.5, 0.5}, {0.5, 0, 0.5}}; double h[6], least = 0; Foot x, y; x.kind = y.kind = 2; x.id = u.id; y.id = Q.c[q].id;
    for (int k = 0; k < 6; k++) { x.uv = u.uv[0] * W[k][0] + u.uv[1] * W[k][1] + u.uv[2] * W[k][2]; x.x = F.eval<double>(x.uv.u, x.uv.v); y.uv = project(S, x.x); y.x = S.eval<double>(y.uv.u, y.uv.v); const V3 n = Q.outward(y);
      if (k == 0) { const V3 l = P.outward(x); const double s2 = 8 * u.dev * std::max(P.curvature(x, l), P.curvature(x, -l)); if (!(dot(l, n) < -0.99) || !(s2 <= 0.5)) return false; least = 0.05 * far * s2 * std::sqrt(s2) + (R == Contact::None ? tol : -tol); }
      h[k] = dot(x.x - y.x, n); if (!(h[k] >= least)) return false; }
    for (int k = 0; k < 3; k++) if (!(2 * h[3 + k] - 0.5 * (h[k] + h[(k + 1) % 3]) >= least)) return false; return true; };
  const auto cleared = [&](int a, int b) { const int f = A.c[a].id, g = B.c[b].id; const auto q = far_apart.emplace(std::make_pair(f, g), 0); if (q.second) q.first->second = same_surface(A, f, B, g); const double far = q.first->second; return far <= 1e5 * tol && (clear(A, a, B, b, far) || clear(B, b, A, a, far)); };
  // How far the pieces are divided is measured by the size of the smaller body, but the wire of a long spring is thousands of times thinner: twenty widths of the narrower face are the limit
  std::map<std::pair<const Near *, int>, double> widths; const auto wide = [&](const Near &N, const Piece &p) { if (p.kind != 2) return 1e300; const auto q = widths.emplace(std::make_pair(&N, p.id), 1e300); if (!q.second) return q.first->second; double A = 0, L = 0; const Facets &T = N.m.facets(p.id); for (auto &t : T.t) A += 0.5 * norm(cross(T.x[t[1]] - T.x[t[0]], T.x[t[2]] - T.x[t[0]])); for (auto &l : N.m.F[p.id].loops) for (auto &h : l) L += N.m.E[h.e].len; return q.first->second = L > 0 ? 2 * A / L : 1e300; };
  const int most = (sure ? 600000 : 60000) + (int)std::min<size_t>(4 * (A.c.size() + B.c.size()), 4000000);      // the way down the trees of a long part alone takes a step for every piece
  bool asked_all = false; for (; (!st.empty() || !late.empty()) && ++count < most;) { if (st.empty()) st.push_back(late.back()), late.pop_back();
    const Item i = st.back(); st.pop_back(); if (!i.leaf) { both(A, B, i.a, i.b, [&](int a, int b, bool leaf) { if (leaf) add(a, b); else nodes(a, b); }); continue; }
    if (!asked_all && R == Contact::Touch && count > 4000) { asked_all = true; if (within(A, B, hit, false) || within(B, A, hit, true)) { hit.d = 0; return Contact::Overlap; } }      // before a long search
    if (R == Contact::Touch && rests(i.a, i.b)) continue;
    const double dev = A.c[i.a].dev + B.c[i.b].dev; const int ka = A.c[i.a].kind, kb = B.c[i.b].kind; const double size = std::min(whole, 20 * std::min(wide(A, A.c[i.a]), wide(B, B.c[i.b]))); bool deepest = false; Meeting z; if (sure && R == Contact::Touch && ka == 2 && kb == 2 && dev > 1e-4 * size && dev < 2e-3 * size && (outside(A, i.a, B, i.b) || outside(B, i.b, A, i.a))) continue;
    if (ka == 2 && kb == 2 && cleared(i.a, i.b)) continue;
    if (meet(A, B, i.a, i.b, tol, z)) { hit = z.p; hit.d = 0; if (R == Contact::None) R = Contact::Touch; const bool ca = ka == 2 && A.closed(z.p.a.id), cb = kb == 2 && B.closed(z.p.b.id); if ((ca || cb) && z.angle) { if (z.crossing || (ca && cb && z.same)) return Contact::Overlap; deepest = true; } }
    if (R == Contact::None) { const Pair z = local(A, B, A.foot(i.a, i.w.a), B.foot(i.b, i.w.b)); if (z.d <= tol) hit = z, R = Contact::Touch; }
    const bool divide = dev > (deepest ? 2e-3 : 1e-4) * size; if (divide) halves(A, B, i.a, i.b, add); if (ka != 2 || kb != 2 || (divide && dev > 0.02 * size)) continue; int &n = asked[{A.c[i.a].id, B.c[i.b].id}]; if (n > 12) continue; const int f = A.c[i.a].id, g = B.c[i.b].id;
    if (n++ < 12 ? deep(A, i.a, B, i.b, hit, false) || deep(B, i.b, A, i.a, hit, true) : spread(A, f, B, g, hit, false) || spread(B, g, A, f, hit, true)) { hit.d = 0; return Contact::Overlap; } }
  if (!asked_all && R == Contact::Touch && (within(A, B, hit, false) || within(B, A, hit, true))) { hit.d = 0; return Contact::Overlap; }
  if (sure) *sure = st.empty() && late.empty(); return R; }

// Pairs of faces of one shape that meet away from their common edges and vertices; with a face only its own pairs
// Two neighbours that cannot meet away from their common edges, proven for whole faces; most pairs next to a blend are such. Tangent faces stay so close to each other beside their
// common edge that the pieces there would be divided hundreds of times. least: heights below it only occur at common edges.
struct Neighbours {
  const Model &m; const double least, small; const std::vector<int> &common;      // small: contacts so close to a common edge are none
  // the heights of the face over the surface, on one side (+-1), where only the border at a common edge comes down to it; 0: not known
  template <class H> bool rest(int f, double side, const H &h) const { for (auto &l : m.F[f].loops) for (auto &q : l) if (!std::count(common.begin(), common.end(), q.e) && !(side * h(m.epoint(q.e, 0.5)) > least)) return false; return true; }      // the other edges leave it
  void range(int f, V2 &lo, V2 &hi) const { lo = {1e300, 1e300}; hi = {-1e300, -1e300}; for (auto &l : m.face_uv(f)) for (auto &q : l) lo = {std::min(lo.u, q.u), std::min(lo.v, q.v)}, hi = {std::max(hi.u, q.u), std::max(hi.v, q.v)}; }
  // The plane of a common edge has one face on each side. strict: the face has nothing but common edges in it; for the other one it is enough not to cross it.
  int side(int f, const V3 &o, const V3 &n, bool strict) const {
    const Surf<double> &S = m.ev().surf(m.F[f].surf); int s = 0; const auto h = [&](const V3 &x) { return dot(x - o, n); };
    if (S.type == ST::Torus) { if (std::fabs(dot(S.ez, n)) > 1e-10 || std::fabs(h(S.o)) > least || !(S.a > S.b)) return 0; V2 lo, hi; range(f, lo, hi); const double w = std::atan2(dot(S.ex, n), dot(S.ey, n)); double a = lo.u + w, b = hi.u + w; const double k = std::floor((0.5 * (a + b)) / PI) * PI; a -= k; b -= k; if (a < -1e-9 || b > PI + 1e-9) return 0; s = std::sin(0.5 * (lo.u + hi.u) + w) > 0 ? 1 : -1; }      // the height goes with the sine of the angle from the plane
    else if (S.type == ST::Nurbs && !S.hasoff) { for (double w : S.w) if (!(w > 0)) return 0; std::vector<int> low; double far = 0; for (auto &x : S.cp) if (std::fabs(h(x)) > std::fabs(far)) far = h(x); s = far > 0 ? 1 : -1; bool b[4] = {true, true, true, true}; for (int i = 0; i < S.nu; i++) for (int j = 0; j < S.nv; j++) { const double d = s * h(S.cp[i * S.nv + j]); if (d < -least) return 0; if (d > least || !strict) continue; b[0] &= i == 0; b[1] &= i == S.nu - 1; b[2] &= j == 0; b[3] &= j == S.nv - 1; } if (strict && !b[0] && !b[1] && !b[2] && !b[3]) return 0; }      // only one border lies in the plane
    else if (S.type == ST::Cone && S.b == 0) {      // straight lines that climb and end at the outline: it tells for all of the face
      if (std::fabs(dot(S.ez, n)) < 0.02) return 0; std::set<int> ends; for (int e : common) ends.insert(m.E[e].v0), ends.insert(m.E[e].v1); for (auto &l : m.F[f].loops) for (auto &q : l) { if (std::count(common.begin(), common.end(), q.e)) continue; const Edge &E = m.E[q.e]; const size_t k = E.poly.size();
          if (!s) s = h(m.epoint(q.e, 0.5)) > 0 ? 1 : -1; for (size_t i = 0; i < k; i++) { const int v = i == 0 ? E.v0 : i + 1 == k ? E.v1 : -1; if (s * h(E.poly[i]) - E.sag < (v >= 0 && E.sag == 0 && ends.count(v) ? -least : least)) return 0; } }
      return s; }
    else return 0;
    return !strict || rest(f, s, h) ? s : 0; }
  bool divided(int f, int g) const { for (int e : common) { const Edge &E = m.E[e]; const size_t k = E.poly.size(); if (E.sag == 0 || k < 3) continue; const V3 o = E.poly[0]; V3 n; for (size_t i = 1; i + 1 < k; i++) if (const V3 c = cross(E.poly[i] - o, E.poly[k - 1] - o); norm(c) > norm(n)) n = c; if (!(norm(n) > 0)) continue; n = unit(n); bool plane = true; for (auto &x : E.poly) plane &= std::fabs(dot(x - o, n)) < 1e-2 * least; if (!plane) continue; for (const bool first : {true, false}) if (const int a = side(f, o, n, first)) if (side(g, o, n, !first) == -a) return true; } return false; }
  // Two parts of one cylinder on different sides of common straight edges, as the halves of a bore: their angles do not overlap, and the outline of f comes to the ends of its angles only in the
  // common edges. Every point of the other edges is asked, with the sagitta of the polyline.
  bool halves(int f, int g) const {
    const Surf<double> &S = m.ev().surf(m.F[f].surf), &T = m.ev().surf(m.F[g].surf); if (!one_cylinder(S, T)) return false; V2 a, b, c, d; range(f, a, b); range(g, c, d); const double turn = std::atan2(dot(T.ex, S.ey), dot(T.ex, S.ex)), R = S.a; c.u += turn; d.u += turn; const double k = 2 * PI * std::round((0.5 * (a.u + b.u) + PI - 0.5 * (c.u + d.u)) / (2 * PI)), eps = 0.01 * least / R;
    if (!(c.u + k > b.u - eps && d.u + k < a.u + 2 * PI + eps)) return false; std::set<int> ends; for (int e : common) if (m.E[e].sag == 0) ends.insert(m.E[e].v0), ends.insert(m.E[e].v1); const auto &uv = m.face_uv(f); const auto &lo = m.F[f].loops; if (uv.size() != lo.size()) return false;
    const auto free = [&](double u, double sag) { return R * std::min(u - a.u, b.u - u) > least + sag; };
    for (auto &l : lo) for (auto &q : l) { const Edge &E = m.E[q.e]; if (E.sag == 0 && std::count(common.begin(), common.end(), q.e)) continue; const size_t n = E.poly.size(); const auto angle = [&](const V3 &x) { const V2 y = project(S, x); return y.u + 2 * PI * std::round((0.5 * (a.u + b.u) - y.u) / (2 * PI)); };
        if (!free(angle(m.epoint(q.e, 0.5)), E.sag)) return false; for (size_t i = 0; i < n; i++) { const int v = i == 0 ? E.v0 : i + 1 == n ? E.v1 : -1; if (!(v >= 0 && ends.count(v)) && !free(angle(E.poly[i]), E.sag)) return false; } }
    return true; }
  // the blend f over the plane, cylinder or cone g, which it touches along a common edge
  bool over(int f, int g) const {
    const Surf<double> &S = m.ev().surf(m.F[f].surf), &G = m.ev().surf(m.F[g].surf); const bool plane = G.type == ST::Plane; if (!plane && G.type != ST::Cone) return false; const V3 n = plane ? G.normal(0, 0) : G.ez; const double c = plane ? 1 : 1 / std::sqrt(1 + G.b * G.b);
    const auto h = [&](const V3 &x) { const V3 r = x - G.o; const double z = dot(r, n); return plane ? z : (norm(r - n * z) - G.a - G.b * z) * c; };
    if (S.type == ST::Torus) {      // about the same direction: the height is A + B cos v + C sin v
      if (norm(cross(S.ez, n)) > 1e-10 || !(S.a > S.b)) return false; const V3 r = S.o - G.o; const double z = dot(r, n), d = dot(S.ez, n) > 0 ? 1 : -1; if (!plane && norm(r - n * z) > 1e-2 * least) return false; const double A = plane ? z : (S.a - G.a - G.b * z) * c, B = plane ? 0 : S.b * c, C = plane ? d * S.b : -d * G.b * S.b * c; V2 lo, hi; range(f, lo, hi);
      const auto at = [&](double v) { return A + B * std::cos(v) + C * std::sin(v); }; const double s = at(0.5 * (lo.v + hi.v)) > 0 ? 1 : -1; if (!(s * at(lo.v) > -least) || !(s * at(hi.v) > -least)) return false; const double top = std::atan2(C, B); for (int k = -4; k <= 4; k++) if (const double v = top + k * PI; v > lo.v + 1e-6 && v < hi.v - 1e-6 && !(s * at(v) > least)) return false; return rest(f, s, h); }
    if (S.type != ST::Nurbs || S.hasoff) return false; const bool cross_v = S.nv == S.pv + 1; if (!cross_v && S.nu != S.pu + 1) return false; const int q = cross_v ? S.pv : S.pu, p = cross_v ? S.pu : S.pv, k = cross_v ? S.nu : S.nv; if (q < 1 || q > 4) return false; for (double w : S.w) if (!(w > 0)) return false; const int low = std::min(q, 2);
    // Across the blend one Bezier arc: the height over a plane, or the square of the distance from the axis less that of the radius, in the basis of Bernstein, followed along the blend. All
    // coefficients are positive but for the first two at the contact line (the first one where a wall of straight lines stands on it); at a tip, where the blend runs out to a point, none is negative.
    const std::vector<double> &K = cross_v ? *S.ku : *S.kv; const int deg = plane ? q : 2 * q; double last[9]; int s = 0, from = -1; bool tip = false; double bin[9][9] = {{0}}; for (int i = 0; i < 9; i++) { bin[i][0] = 1; for (int j = 1; j <= i; j++) bin[i][j] = bin[i - 1][j - 1] + (j < i ? bin[i - 1][j] : 0); }
    const double size = plane ? 1 : 2 * std::fabs(G.a); if (!(size > 0)) return false;
    for (int i = p; i < k; i++) { if (!(K[i + 1] > K[i])) continue; const int parts = 3 * (p + 1); for (int t = 0; t <= parts; t++) { double N[16]; basis(K, p, i, K[i] + (K[i + 1] - K[i]) * t / parts, N); V3 X[5], E0, E1; double W[5] = {0}, R[5], co[9] = {0};
        for (int r = 0; r <= q; r++) { for (int j = 0; j <= p; j++) { const int l = i - p + j, id = cross_v ? l * S.nv + r : r * S.nv + l; const double w = N[j] * (S.w.empty() ? 1 : S.w[id]); X[r] += (S.cp[id] - G.o) * w; W[r] += w; } const double z = dot(X[r], n); if (r == 0) E0 = X[0]; if (r == q) E1 = X[q]; if (plane) co[r] = z / W[r]; else X[r] = X[r] - n * z, R[r] = G.a * W[r] + G.b * z; }
        const V3 X0 = E0 * (1 / W[0]), X1 = E1 * (1 / W[q]); if (!plane) for (int r = 0; r <= q; r++) for (int l = 0; l <= q; l++) co[r + l] += bin[q][r] * bin[q][l] / bin[deg][r + l] * (dot(X[r], X[l]) - R[r] * R[l]) / size;
        if (from < 0) { basis(K, p, i, 0.5 * (K[i] + K[i + 1]), N); double y[2] = {0, 0}; for (int e = 0; e < 2; e++) { V3 x; double w = 0; for (int j = 0; j <= p; j++) { const int l = i - p + j, r = e ? q : 0, id = cross_v ? l * S.nv + r : r * S.nv + l; const double z = N[j] * (S.w.empty() ? 1 : S.w[id]); x += S.cp[id] * z; w += z; } y[e] = h(x * (1 / w)); } from = std::fabs(y[0]) < std::fabs(y[1]) ? 0 : 1; s = y[1 - from] > 0 ? 1 : -1; } const bool was = tip; tip = norm(X0 - X1) < small; for (int j = 0; j <= deg; j++) { const double x = s * co[from ? deg - j : j]; if (j < low || tip ? !(x > -least) : !(x > least && (t == 0 || was || std::min(x, last[j]) > 0.25 * std::fabs(x - last[j])))) return false; last[j] = x; } } }
    return from >= 0 && rest(f, s, h); }
};

// Curvature vector of an edge, from its curve, or from the normal curvatures of the two surfaces that it lies on: the vector is square to the edge and has these components along the normals
V3 edge_curvature(const Model &m, int e, double f) {
  const Edge &q = m.E.at(e); const Curve<double> *c = q.curve >= 0 ? &m.ev().curve(q.curve) : q.fit.get(); if (c) { const double t = q.curve >= 0 ? q.t0 + (q.t1 - q.t0) * f : c->t0 + (c->t1 - c->t0) * f; if (c->type == CT::Line) return V3(); V3 a, b; second(*c, t, a, b); if (!(norm(a) > 0)) throw std::invalid_argument("curvature: the curve stands still at " + where(m.epoint(e, f))); return bend(a, b); }
  const V3 X = m.epoint(e, f), t = unit(m.etangent(e, f)); V3 n[2]; double k[2]; const int s[2] = {q.s1, q.s2};
  for (int i = 0; i < 2; i++) { const auto &S = m.ev().surf(s[i]); const V2 c = project(S, X); V3 D[6]; second(S, c, D); n[i] = cross(D[1], D[2]); const double g = norm(n[i]); if (!(g > 1e-12 * norm(D[1]) * norm(D[2])) || !(g > 0)) throw std::invalid_argument("curvature: a face has no normal at " + where(X)); n[i] = n[i] * (1 / g);
    const double E = dot(D[1], D[1]), F = dot(D[1], D[2]), G = dot(D[2], D[2]), x = dot(t, D[1]), y = dot(t, D[2]), w = E * G - F * F, u = (G * x - F * y) / w, v = (E * y - F * x) / w; k[i] = u * u * dot(D[3], n[i]) + 2 * u * v * dot(D[4], n[i]) + v * v * dot(D[5], n[i]); }
  const double z = dot(n[0], n[1]), w = dot(cross(n[0], n[1]), cross(n[0], n[1])); if (!(w > 1e-10)) throw std::invalid_argument("curvature: the faces at the edge have one tangent plane at " + where(X) + ", and their curvatures alone do not tell that of the edge");
  return n[0] * ((k[0] - z * k[1]) / w) + n[1] * ((k[1] - z * k[0]) / w); }
// The same as expressions, at a fixed parameter of the curve. false where that is not the place that follows the edge: without a curve of its own, and on a part of a curve whose curvature changes along it
bool edge_curvature(const Model &m, int e, double f, E3 &k) {
  const Edge &q = m.E.at(e); if (q.curve < 0) return false; const Curve<Expr> &c = m.curves[q.curve]; if (c.type == CT::Line) { k = E3(); return true; }
  if (c.type == CT::Ellipse ? !(c.a.i == c.b.i && c.a.c == c.b.c) : std::min(q.t0, q.t1) != c.k->front() || std::max(q.t0, q.t1) != c.k->back()) return false;
  E3 a, b; second(c, q.t0 + (q.t1 - q.t0) * f, a, b); k = bend(a, b); return true; }
double surfaces_apart(const Surf<double> &A, const Surf<double> &B, double size) { return apart(A, B, size); }
// A plane between two sets of points, and between everything between them: the nearest points of their convex hulls (Gilbert, Johnson, Keerthi). The largest gap found between two parallel
// planes is a proof by itself, however far the search came; it stops at enough, or when no plane is left.
double hull_gap(const std::vector<V3> &A, const std::vector<V3> &B, double enough) {
  V3 P[4], v = A[0] - B[0]; int n = 0; double best = -1e300; for (int turn = 0; turn < 40; turn++) { const double l = norm(v); if (!(l > 0)) return best; const V3 d = v * (1 / l); double a = 1e300, b = -1e300; V3 p, q; for (auto &x : A) if (const double h = dot(x, d); h < a) a = h, p = x; for (auto &x : B) if (const double h = dot(x, d); h > b) b = h, q = x;
    best = std::max(best, a - b); if (best > enough || l - (a - b) < 1e-3 * l) return best; const V3 w = p - q; for (int k = 0; k < n; k++) if (P[k].x == w.x && P[k].y == w.y && P[k].z == w.z) return best; P[n++] = w;
    if (n < 4) { double c[3]; on_simplex(n, V3(), P, c); v = V3(); int m = 0; for (int k = 0; k < n; k++) if (c[k] > 0) v += P[k] * c[k], P[m++] = P[k]; n = m; continue; }
    double near = 1e300; V3 T[3]; int m = 0; bool in = true; for (int k = 0; k < 4; k++) { const V3 t[3] = {P[(k + 1) % 4], P[(k + 2) % 4], P[(k + 3) % 4]}; const V3 o = cross(t[1] - t[0], t[2] - t[0]); if (dot(P[k] - t[0], o) * dot(-t[0], o) > 0) continue; in = false; double c[3]; on_simplex(3, V3(), t, c); V3 x; for (int i = 0; i < 3; i++) x += t[i] * c[i]; if (norm(x) < near) { near = norm(x); v = x; m = 0; for (int i = 0; i < 3; i++) if (c[i] > 0) T[m++] = t[i]; } }
    if (in) return best; n = m; for (int k = 0; k < m; k++) P[k] = T[k]; }
  return best; }

// Faces that a proof keeps apart from each other: they have nothing but common edges and vertices in common. Every pair is asked once.
struct Proven {
  const Model &m; const double tol, size; struct Ring { std::unordered_set<int> e, v; }; std::unordered_map<int, Ring> rings; std::unordered_map<long long, bool> known;
  // Edges and vertices of a face, kept: a plate with a thousand holes is in as many pairs. The smaller face of a pair is looked up in the larger one.
  const Ring &ring(int f) { const auto it = rings.find(f); if (it != rings.end()) return it->second; Ring &r = rings[f]; for (auto &l : m.F[f].loops) for (auto &h : l) { r.e.insert(h.e); r.v.insert(m.E[h.e].v0); r.v.insert(m.E[h.e].v1); } return r; }
  // Is the face f on one side of the plane of the face g, with nothing but common edges and vertices in it? On planes, cylinders and cones the height over the plane is linear along
  // straight lines, which end at the outline: only that has to be looked at. The lines must climb, so that none lies in the plane.
  bool beyond(int f, int g) {
    const Surf<double> &S = m.ev().surf(m.F[f].surf), &P = m.ev().surf(m.F[g].surf); if (P.type != ST::Plane || (S.type != ST::Plane && S.type != ST::Cone)) return false; const V3 n = P.normal(0, 0), o = P.eval<double>(0, 0);
    if (S.type == ST::Plane ? norm(cross(S.normal(0, 0), n)) < 0.02 : S.b == 0 ? std::fabs(dot(S.ez, n)) < 0.02 : norm(cross(S.ez, n)) > 1e-9) return false; const Ring &G = ring(g); double lo = 1e300, hi = -1e300; const double off = 10 * tol;
    for (auto &l : m.F[f].loops) for (auto &h : l) { if (G.e.count(h.e)) continue; const Edge &e = m.E[h.e]; for (size_t k = 0; k < e.poly.size(); k++) { const int v = k == 0 ? e.v0 : k + 1 == e.poly.size() ? e.v1 : -1; if (v >= 0 && e.sag == 0 && G.v.count(v)) continue; const double d = dot(e.poly[k] - o, n); lo = std::min(lo, d - e.sag); hi = std::max(hi, d + e.sag); } }
    return lo < 1e299 && (lo > off || hi < -off); }
  // Points whose convex hull contains the face, grown by slack. Planes, cylinders, cones and strips of straight lines lie between the points of their outline, other splines between their control points.
  struct Cloud { std::vector<V3> x; double slack = 0; bool can = false; }; std::unordered_map<int, Cloud> clouds;
  const Cloud &cloud(int f) { const auto it = clouds.find(f); if (it != clouds.end()) return it->second; Cloud &c = clouds[f]; const Surf<double> &S = m.ev().surf(m.F[f].surf); const bool nurbs = S.type == ST::Nurbs && !S.hasoff, straight = nurbs && ((S.pu == 1 && S.nu == 2) || (S.pv == 1 && S.nv == 2)); for (double w : S.w) if (nurbs && !(w > 0)) return c;
    if (S.type == ST::Plane || S.type == ST::Cone || straight) { for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; c.x.insert(c.x.end(), e.poly.begin(), e.poly.end()); c.slack = std::max(c.slack, e.sag); } c.can = !c.x.empty(); } else if (nurbs) c.x = S.cp, c.can = true; return c; }
  // Looked for where the triangles would be many: their number goes with that of the points on the outline
  bool between(int f, int g) { size_t a = 0, b = 0; for (auto &l : m.F[f].loops) for (auto &h : l) a += m.E[h.e].poly.size(); for (auto &l : m.F[g].loops) for (auto &h : l) b += m.E[h.e].poly.size(); if (surfaces_apart(m.ev().surf(m.F[f].surf), m.ev().surf(m.F[g].surf), size) > 10 * tol) return true; if (a * b < 1000) return false; const Cloud &A = cloud(f), &B = cloud(g); const double s = A.slack + B.slack + 10 * tol; return A.can && B.can && hull_gap(A.x, B.x, s) > s; }
  bool apart(int f, int g) { if (f > g) std::swap(f, g); const auto q = known.emplace(((long long)f << 32) | g, false); if (q.second) { const size_t a = ring(f).e.size(), b = ring(g).e.size(); q.first->second = a < b ? beyond(f, g) || (b < 50 && beyond(g, f)) : beyond(g, f) || (a < 50 && beyond(f, g)); if (!q.first->second && std::min(a, b) < 50) { std::vector<int> e; for (int i : (a < b ? ring(f) : ring(g)).e) if ((a < b ? ring(g) : ring(f)).e.count(i)) e.push_back(i); if (!e.empty()) { const Neighbours c{m, 10 * tol, 5e-4 * size, e}; q.first->second = c.over(f, g) || c.over(g, f) || c.divided(f, g) || c.halves(f, g) || c.halves(g, f); } else if (![&] { for (int v : ring(f).v) if (ring(g).v.count(v)) return true; return false; }()) q.first->second = between(f, g); } } return q.first->second; }
  bool already(int f, int g) const { if (f > g) std::swap(f, g); const auto it = known.find(((long long)f << 32) | g); return it != known.end() && it->second; }
};

Separate::Separate(const Model &m, double tol, double size) : p(new Proven{m, tol, size, {}, {}, {}}) {} Separate::~Separate() {} bool Separate::operator()(int f, int g) { return p->apart(f, g); }

std::vector<Meeting> crossings(Near &whole, double tol, int face, const std::set<int> *kept, const BlockPairs *only) {
  // Without triangles: only faces need them whose box meets the one of another face without a proof that both are apart. The boxes contain the faces (covers), so no crossing is lost.
  Near *made = &whole; std::unique_ptr<Near> part; std::unique_ptr<Proven> proof;
  if (whole.c.empty() && !whole.grown) { const auto &box = whole.covers(); proof.reset(new Proven{whole.m, tol, whole.size, {}, {}, {}}); std::vector<BBox> wide = box; for (auto &b : wide) b.grow(tol); const BoxTree t(wide); std::vector<char> need(box.size(), 0);
    for (int i = 0; i < (int)box.size(); i++) for (int j : t.hits(wide[i])) { const int f = whole.fs[i], g = whole.fs[j]; if (j <= i || (need[i] && need[j]) || (face >= 0 && f != face && g != face) || (kept && kept->count(f) && kept->count(g))) continue; if (only || !proof->apart(f, g)) need[i] = need[j] = 1; }
    std::vector<int> some; for (size_t i = 0; i < box.size(); i++) if (need[i]) some.push_back(whole.fs[i]); if (some.empty()) return {}; part.reset(new Near(whole, some, 0.02)); made = part.get(); }
  Near &N = *made; if (!proof) proof.reset(new Proven{N.m, tol, N.size, {}, {}, {}}); const auto ring = [&](int f) -> const Proven::Ring & { return proof->ring(f); };
  const auto unlike = [&](int f, int g) { return !only && proof->apart(f, g); };      // blocks are given: the question was asked before
  std::vector<Meeting> R; Gaps faces{N, N, {}}; struct Two { int a, b; Spot w; }; std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> cand; std::vector<char> old(N.fs.size(), 0); if (kept) for (size_t i = 0; i < N.fs.size(); i++) old[i] = kept->count(N.fs[i]); const int n = (int)N.tree.b.size();
  // Which boxes come near a triangle: those that no plane through it or along one of its sides keeps apart from it. The outline of a long plate has fans of thin triangles, whose
  // own boxes contain everything.
  // From the larger triangle of each pair. A tree of the faces and one of the triangles of each: the long triangles of one face do not hide the small ones of the others. least: the
  // smallest width below a node.
  struct Tree { BoxTree t; std::vector<double> least; void widths(const std::vector<double> &w) { const auto &n = t.n; least.assign(n.size(), 1e300); for (size_t k = n.size(); k-- > 0;) { double &q = least[k]; if (n[k].kid >= 0) q = std::min(least[n[k].kid], least[n[k].kid + 1]); else for (int i = n[k].lo; i < n[k].hi; i++) q = std::min(q, w[t.item[i]]); } } };
  std::vector<double> wide(n); for (int i = 0; i < n; i++) wide[i] = N.box(i).diag();
  struct Group { std::vector<int> all; Tree t; }; std::vector<Group> of(N.fs.size()); for (int i = 0; i < n; i++) if (N.c[i].kind == 2) of[N.c[i].slot].all.push_back(i);
  // Only the blocks of two spline faces that are not proven apart: triangles that lie in none of them have no part in it.
  const auto block = [&](int i) { const V2 *q = N.c[i].uv; Rect r{{std::min({q[0].u, q[1].u, q[2].u}), std::min({q[0].v, q[1].v, q[2].v})}, {std::max({q[0].u, q[1].u, q[2].u}), std::max({q[0].v, q[1].v, q[2].v})}}; if (N.m.surfs[N.m.F[N.c[i].id].surf].type != ST::Nurbs) return Rect{{-1e300, -1e300}, {1e300, 1e300}}; const V2 g = (r.hi - r.lo) * 0.1; return Rect{r.lo - g, r.hi + g}; };      // wider, as a curved outline is not that of the triangles
  BoxTree blocks; if (only) { std::vector<BBox> b[2]; for (auto &q : *only) for (int k = 0; k < 2; k++) { const Rect &r = k ? q.second : q.first; BBox x; x.add(V3(r.lo.u, r.lo.v, k ? 0 : q.second.lo.u)); x.add(V3(r.hi.u, r.hi.v, k ? 0 : q.second.hi.u)); b[k].push_back(x); }
    blocks = BoxTree(b[0]); const BoxTree other(b[1]); for (auto &g : of) { std::vector<int> some; for (int i : g.all) { const Rect r = block(i); const bool one = N.c[i].id == whole.body.faces[0]; BBox x; x.add(V3(r.lo.u, r.lo.v, one ? -1e300 : 0)); x.add(V3(r.hi.u, r.hi.v, one ? 1e300 : 0)); bool in = false; (one ? blocks : other).walk([&](const BBox &y) { return !in && y.hits(x); }, [&](int) { in = true; }); if (in) some.push_back(i); } g.all = std::move(some); } }
  const auto may = [&](int i, int j) { if (N.c[i].id != whole.body.faces[0]) std::swap(i, j); const Rect r = block(i), s = block(j); BBox x; x.add(V3(r.lo.u, r.lo.v, s.lo.u)); x.add(V3(r.hi.u, r.hi.v, s.hi.u)); bool in = false; blocks.walk([&](const BBox &y) { return !in && y.hits(x); }, [&](int k) { const Rect &t = (*only)[k].second; in = in || (t.lo.v <= s.hi.v && s.lo.v <= t.hi.v); }); return in; };
  auto close = [&](int a, int b, Spot &w) { if (only && !may(a, b)) return false; if (box_gap(N.box(a), N.box(b)) > tol || faces(a, b) > tol) return false; w = spot(N.c[a], N.c[b], tol); return w.d <= N.c[a].dev + N.c[b].dev + tol; };
  parallel(of.size(), [&](size_t g) { Group &q = of[g]; std::vector<BBox> b; std::vector<double> w; for (int i : q.all) b.push_back(N.tree.b[i]), w.push_back(wide[i]); q.t.t = BoxTree(b); q.t.widths(w); });
  Tree top; { std::vector<BBox> b; std::vector<double> w; for (auto &q : of) b.push_back(q.all.empty() ? BBox() : q.t.t.n[0].box), w.push_back(q.all.empty() ? 1e300 : q.t.least[0]); top.t = BoxTree(b); top.widths(w); }
  // A face with many triangles, long ones among them, meets the boxes of as many faces again with each: its partners without a proof are found once. The others have few triangles
  const size_t many = 64; struct Partners { std::vector<int> g; Tree t; }; std::unordered_map<int, Partners> partners; std::vector<char> large(of.size(), 0);
  for (size_t g = 0; g < of.size(); g++) if (of[g].all.size() >= many) { large[g] = 1; Partners &q = partners[(int)g]; std::vector<BBox> b; std::vector<double> w; std::vector<int> hit = top.t.hits(top.t.b[g]); std::sort(hit.begin(), hit.end());
      for (int k : hit) if (k != (int)g && !of[k].all.empty() && !(old[g] && old[k]) && !unlike(N.fs[g], N.fs[k])) q.g.push_back(k), b.push_back(top.t.b[k]), w.push_back(of[k].t.least[0]); if (!q.g.empty()) q.t.t = BoxTree(b), q.t.widths(w); }
  auto beside = [&](int i, std::vector<int> &near) {
    const Piece &p = N.c[i]; const BBox own = N.box(i); near.clear(); V3 q[4]; double lo[4], hi[4]; int k = 0; const V3 z = N.m.flat(p.id) ? N.m.ev().surf(N.m.F[p.id].surf).normal(0, 0) : cross(p.x[1] - p.x[0], p.x[2] - p.x[0]); const double slack = p.dev + tol + 1e-12 * N.scale;      // the bounds hold for any direction
    for (; k < 4; k++) { const V3 e = k < 3 ? cross(p.x[(k + 1) % 3] - p.x[k], z) : z; if (!(norm(e) > 0)) break; q[k] = unit(e); lo[k] = 1e300; hi[k] = -1e300; for (auto &x : p.x) { const double d = dot(q[k], x); lo[k] = std::min(lo[k], d); hi[k] = std::max(hi[k], d); } lo[k] -= slack; hi[k] += slack; }
    auto hit = [&](const BBox &b) { if (!b.hits(own)) return false; for (int a = 0; a < k; a++) { const double c = 0.5 * dot(q[a], b.lo + b.hi), h = 0.5 * (std::fabs(q[a].x) * (b.hi.x - b.lo.x) + std::fabs(q[a].y) * (b.hi.y - b.lo.y) + std::fabs(q[a].z) * (b.hi.z - b.lo.z)); if (c - h > hi[a] || c + h < lo[a]) return false; } return true; };
    auto down = [&](const Tree &T, auto &&use) { const auto &tn = T.t.n; int st[128], m = 0; if (!tn.empty()) st[m++] = 0; while (m) { const int g = st[--m]; if (T.least[g] > wide[i] || !hit(tn[g].box)) continue; if (tn[g].kid >= 0) { st[m++] = tn[g].kid + 1; st[m++] = tn[g].kid; } else for (int q = tn[g].lo; q < tn[g].hi; q++) use(T.t.item[q]); } };
    const auto into = [&](int g) { down(of[g].t, [&](int k) { const int j = of[g].all[k]; if (wide[j] <= wide[i] && hit(N.tree.b[j]) && (!only || may(i, j))) near.push_back(j); }); };
    if (large[p.slot]) { const Partners &q = partners.at(p.slot); down(q.t, [&](int k) { into(q.g[k]); }); return; }
    down(top, [&](int g) { if (g != p.slot && !of[g].all.empty() && !(old[p.slot] && old[g]) && !(large[g] && proof->already(p.id, N.fs[g]))) into(g); }); };
  // In parts, so that the memory has a limit: when many millions of pairs have come together they are looked at before the search goes on. A pair of faces that is known to cross is not asked again.
  const int chunk = 256, chunks = n / chunk + 1; const size_t most = 8000000; std::set<std::pair<int, int>> settled; size_t held = 0; int step = 16; for (int first = 0; first < chunks;) { const int last = std::min(chunks, first + step);
  std::vector<std::vector<std::pair<int, int>>> found(last - first); parallel(found.size(), [&](size_t q0) { const int k = first + (int)q0; std::vector<int> near; for (int i = k * chunk; i < std::min(n, (k + 1) * chunk); i++) if (N.c[i].kind == 2) { beside(i, near); for (int j : near) found[q0].push_back({i, j}); } });
  int la = -1, lb = -1; std::vector<std::pair<int, int>> *into = nullptr;      // of the last pair of faces: the next triangles mostly belong to it
  for (auto &some : found) { for (auto &q : some) { const int i = q.first, j = q.second; if (N.c[j].kind != 2 || N.c[j].id == N.c[i].id || wide[j] > wide[i] || (wide[j] == wide[i] && j < i)) continue; const bool up = N.c[i].id < N.c[j].id; const int a = up ? i : j, b = up ? j : i;
      if (N.c[a].id != la || N.c[b].id != lb) la = N.c[a].id, lb = N.c[b].id, into = (face < 0 || la == face || lb == face) && !unlike(la, lb) && !settled.count({la, lb}) ? &cand[{la, lb}] : nullptr;
      if (into) into->push_back({a, b}), held++; } some = {}; }      // their distances are computed when their turn comes: of the millions of pairs between the turns of a coil a few thousand are asked
  first = last; if (first < chunks && held < most) continue; held = 0; 
  for (auto &q : cand) std::make_heap(q.second.begin(), q.second.end());      // the last ones first, sorted only as far as they are asked
  auto both = [](const std::unordered_set<int> &a, const std::unordered_set<int> &b, std::vector<int> &r) { const bool less = a.size() < b.size(); for (int i : less ? a : b) if ((less ? b : a).count(i)) r.push_back(i); std::sort(r.begin(), r.end()); };
  for (auto &q : cand) { const auto &a = ring(q.first.first), &b = ring(q.first.second); std::vector<int> e, v; both(a.e, b.e, e); both(a.v, b.v, v); const bool plain = N.m.surfs[N.m.F[q.first.first].surf].type == ST::Plane && N.m.surfs[N.m.F[q.first.second].surf].type == ST::Plane;
    if (plain && !e.empty()) { const V3 x = N.m.ev().surf(N.m.F[q.first.first].surf).normal(0, 0), y = N.m.ev().surf(N.m.F[q.first.second].surf).normal(0, 0); bool straight = false; for (int i : e) straight |= N.m.E[i].sag == 0; if (straight && norm(cross(x, y)) > 1e-6 && a.v.size() + b.v.size() == 8) { bool convex = true; for (int f : {q.first.first, q.first.second}) { const auto uv = N.m.face_uv(f); if (uv.size() != 1 || uv[0].size() != 4) { convex = false; break; } for (int k = 0; k < 4; k++) if (cross2(uv[0][(k + 1) % 4] - uv[0][k], uv[0][(k + 2) % 4] - uv[0][(k + 1) % 4]) < 0) convex = false; } if (convex) continue; } }      // two convex plane faces have only their common side in common
    auto shared = [&](const V3 &x) { double d = 1e300, f; for (int i : e) d = std::min(d, N.m.eproject(i, x, f)); for (int i : v) d = std::min(d, norm(x - N.m.V[i].x)); return d; }; std::vector<Two> st; auto &rest = q.second; bool found = false; int count = 0; const auto next = [&] { while (st.empty() && !rest.empty()) { std::pop_heap(rest.begin(), rest.end()); Two t{rest.back().first, rest.back().second, {}}; rest.pop_back(); if (close(t.a, t.b, t.w)) st.push_back(t); } return !st.empty(); };
    const auto tell = [&](const Two &k) { Meeting z; if (!meet(N, N, k.a, k.b, tol, k.w, z)) return false; const double d = shared(z.p.a.x); if (!(d > 1e-3 * N.size || (z.crossing && d > 100 * tol))) return false; R.push_back(z); return found = true; };      // smooth neighbours stay close to each other next to their common edge
    while (!found && next() && ++count < 4000) { const Two k = st.back(); st.pop_back(); if (tell(k)) break;
      if (N.c[k.a].dev + N.c[k.b].dev > (v.empty() ? 1e-4 : 1e-3) * N.size) halves(N, N, k.a, k.b, [&](int x, int y) { Two t{x, y, {}}; if (close(x, y, t.w)) st.push_back(t); }); }
    const size_t left = rest.size(), looks = std::min<size_t>(left, 2000); for (size_t k = 0; k < looks && !found; k++) { Two t{rest[k * left / looks].first, rest[k * left / looks].second, {}}; if (close(t.a, t.b, t.w)) tell(t); }      // the limit came first, at one end of two long faces: a look along all of them
    if (found) settled.insert(q.first); }
  cand.clear(); }
  return R; }

// ------------------------------------------------------------------------------------------------ points and rays
// A search that takes long, as from the centre of a ball, ends with a coarse tolerance. So that it cannot end at a place that is only near by, the exact feet on all faces and edges are asked first
void Near::sure(const V3 &x, const Foot &y, Pair &best) const {
  BBox X; X.add(x); auto take = [&](const Foot &a) { if (!(norm(a.x - x) < best.d)) return; const Pair p = local(*this, *this, a, y); if (p.d < best.d) best = p; };
  for (int f : fs) { const auto &S = m.ev().surf(m.F[f].surf); if (box_gap(m.fbox(f), X) - 3 * m.fdev(f) >= best.d || apart(S, x) >= best.d) continue; Foot a; a.kind = 2; a.id = f; a.uv = project(S, x); a.x = S.eval<double>(a.uv.u, a.uv.v); if (on(a)) take(a); }
  for (int e : es) { BBox b = m.E[e].box; b.grow(m.E[e].sag); if (box_gap(b, X) >= best.d) continue; Foot a; a.kind = 1; a.id = e; m.eproject(e, x, a.f); a.x = m.epoint(e, a.f); settle(a); take(a); } }
Pair Near::nearest(const V3 &x, double limit, double *low) {
  if (tree.b.empty()) grow(); if (low) *low = limit; Pair best; Foot y; y.x = x; BBox X; X.add(x); double s = scale; for (int k = 0; k < 3; k++) s = std::max(s, std::fabs(x[k])); double tol = 1e-10 * s; struct Q { double lb; int i; bool leaf; double w[3]; bool operator<(const Q &o) const { return lb > o.lb; } }; std::priority_queue<Q> q; std::vector<double> whole(fs.size(), -1); auto left = [&]() { return std::min(best.d, limit); };
  auto add = [&](int i, double lb) { Q z; z.i = i; z.leaf = true; const Piece &p = c[i]; on_simplex(p.n(), x, p.x, z.w); V3 r = -x; for (int k = 0; k < p.n(); k++) r += p.x[k] * z.w[k]; z.lb = std::max(lb, norm(r) - p.dev); if (z.lb >= left()) return; if (p.kind == 2) { double &w = whole[p.slot]; if (w < 0) w = apart(m.ev().surf(m.F[p.id].surf), x) - 1e-14 * s; z.lb = std::max(z.lb, w); } if (z.lb < left()) q.push(z); };
  auto node = [&](int i, double lb) { Q z; z.i = i; z.leaf = false; z.lb = std::max(lb, box_gap(tree.n[i].box, X)); if (z.lb < left()) q.push(z); }; node(0, 0);
  for (int count = 1; !q.empty(); count++) { const Q z = q.top(); if (low) *low = std::min(z.lb, left()); if (z.lb >= left() - tol) break; q.pop(); if (count == 500) sure(x, y, best); if (count % 500 == 0) tol *= 10; if (count > 4000) break; if (!z.leaf) { const auto &t = tree.n[z.i]; if (t.kid >= 0) { node(t.kid, z.lb); node(t.kid + 1, z.lb); } else for (int k = t.lo; k < t.hi; k++) add(tree.item[k], z.lb); continue; }
    const Foot a = foot(z.i, z.w); const bool last = c[z.i].dev <= 0.1 * tol; if (last || norm(a.x - x) < left()) { const Pair p = local(*this, *this, a, y); if (p.d < best.d) best = p; } if (!last) { const int k = split(z.i); add(k, z.lb); add(k + 1, z.lb); } }
  if (low && q.empty()) *low = left(); return best; }
// The foot on a whole surface is the solution if it lies inside the face and no other surface or box of a face comes closer; else the pieces are needed.
Pair Near::closest_to(const V3 &x) {
  tie = true; if (grown || loose || fs.empty() || fs.size() > 100) return nearest(x); const auto &q = covers(); BBox X; X.add(x); double s = scale; for (int k = 0; k < 3; k++) s = std::max(s, std::fabs(x[k])); const double tol = 1e-10 * s; Pair best; std::vector<double> lb;
  for (size_t i = 0; i < fs.size(); i++) lb.push_back(std::max(box_gap(q[i], X), apart(m.ev().surf(m.F[fs[i]].surf), x) - 1e-14 * s)); const double low = *std::min_element(lb.begin(), lb.end());
  for (size_t i = 0; i < fs.size(); i++) { const auto &S = m.ev().surf(m.F[fs[i]].surf); if (lb[i] > low + tol || S.type == ST::Nurbs) continue; Foot a; a.kind = 2; a.id = fs[i]; a.uv = project(S, x); a.x = S.eval<double>(a.uv.u, a.uv.v); const double d = norm(a.x - x); if (d > low + tol || !on(a, true)) continue; best.d = d; best.a = a; best.b = Foot(); best.b.x = x; const double most = d + 2 * m.tol * size; tie = false; for (size_t k = 0; k < fs.size() && !tie; k++) tie = lb[k] <= most && k != i; return best; }
  return nearest(x); }
double Near::ray(const V3 &x, const V3 &d, double tmin, Foot &hit, double far, bool any) {
  grow(); double best = far; struct Q { double lb; int i; bool leaf; double t; bool whole; bool operator<(const Q &o) const { return lb > o.lb; } }; std::priority_queue<Q> q; const double room = 1e-9 * size + 1e-12 * scale; const V3 inv(1 / d.x, 1 / d.y, 1 / d.z);
  auto span = [&](const BBox &b, double &lo, double &hi) { lo = tmin; hi = best; for (int k = 0; k < 3; k++) { if (d[k] == 0) { if (x[k] < b.lo[k] || x[k] > b.hi[k]) return false; continue; } double a = (b.lo[k] - x[k]) * inv[k], c = (b.hi[k] - x[k]) * inv[k]; if (a > c) std::swap(a, c); lo = std::max(lo, a); hi = std::min(hi, c); } return lo <= hi; };
  auto add = [&](int i, double lb, bool whole = false) { double lo, hi; BBox b = box(i); b.grow(room); if (!span(b, lo, hi)) return;      // room: that of on(), so that a ray through an edge finds one of its faces
    Piece s; s.kind = 1; s.x[0] = x + d * lo; s.x[1] = x + d * std::min(hi, lo + 2 * b.diag()); const Close z = closest(s, c[i]); if (z.d > c[i].dev + room) return; q.push({std::max(lb, lo), i, true, lo + z.a[1] * norm(s.x[1] - s.x[0]), whole}); };
  auto node = [&](int i, double lb) { double lo, hi; BBox b = tree.n[i].box; b.grow(room); if (span(b, lo, hi)) q.push({std::max(lb, lo), i, false, 0, false}); }; node(0, tmin);
  for (int count = 0; !q.empty() && count < 20000; count++) { const Q z = q.top(); q.pop(); if (z.lb >= best) break; if (!z.leaf) { const auto &t = tree.n[z.i]; if (t.kid >= 0) { node(t.kid, z.lb); node(t.kid + 1, z.lb); } else for (int k = t.lo; k < t.hi; k++) if (c[tree.item[k]].kind == 2) add(tree.item[k], z.lb, true); continue; }
    // the first triangles and the smallest pieces are always asked, others only where the ray passes them steeply: along a surface Newton's method would creep, in vain
    const Piece &g0 = c[z.i]; const bool small = !(g0.dev > 1e-9 * scale); if (!small && !z.whole) { const V3 e = g0.x[1] - g0.x[0], f = g0.x[2] - g0.x[0], n = cross(e, f); const double longest = std::sqrt(std::max({dot(e, e), dot(f, f), dot(f - e, f - e)})); if (!(std::fabs(dot(n, d)) > 4 * g0.dev * longest * norm(d))) { const int k = split(z.i); add(k, z.lb); add(k + 1, z.lb); continue; } }
    double w[3]; on_simplex(3, x + d * z.t, c[z.i].x, w); Foot a; a.kind = 2; a.id = c[z.i].id; a.uv = c[z.i].uv[0] * w[0] + c[z.i].uv[1] * w[1] + c[z.i].uv[2] * w[2]; const Surf<double> &S = m.ev().surf(m.F[a.id].surf); if (S.type == ST::Plane && std::fabs(dot(S.normal(0, 0), d)) <= 1e-12 * norm(d)) continue;      // a ray in a plane face does not cross it: it ends at the next wall, not where a triangle begins
    double t = z.t; bool ok = false;
    for (int it = 0; it < 30; it++) { V3 X, u, v; S.d1(a.uv.u, a.uv.v, X, u, v); a.x = X; const V3 r = x + d * t - X; if (norm(r) < 1e-14 * scale) { ok = true; break; } const double D = dot(d, cross(u, v)); if (!(std::fabs(D) > 1e-12 * norm(u) * norm(v))) break; const V3 k = r * (1 / D); const V2 g{dot(k, cross(v, d)), dot(k, cross(d, u))}; const double dt = -dot(k, cross(u, v)); a.uv = a.uv + g; if (S.type == ST::Nurbs) a.uv = {std::min((*S.ku)[S.nu], std::max((*S.ku)[S.pu], a.uv.u)), std::min((*S.kv)[S.nv], std::max((*S.kv)[S.pv], a.uv.v))}; t += dt; if (std::fabs(dt) + norm(u) * std::fabs(g.u) + norm(v) * std::fabs(g.v) < 1e-15 * scale) { a.x = S.eval<double>(a.uv.u, a.uv.v); ok = norm(x + d * t - a.x) < 1e-10 * scale; break; } }
    if (ok && t > tmin && t < best && on(a)) { best = t; hit = a; if (any) break; } if (!small) { const int k = split(z.i); add(k, z.lb); add(k + 1, z.lb); } }
  return best; }
double Near::curvature(const Foot &q, const V3 &n) const {
  V3 D[6]; second(m.ev().surf(m.F[q.id].surf), q.uv, D); const double E = dot(D[1], D[1]), F = dot(D[1], D[2]), W = E * dot(D[2], D[2]) - F * F; if (!(W > 1e-14 * E * dot(D[2], D[2]))) return 0;
  const double c = std::sqrt(E / W), b = -F * c / E, p = dot(D[3], n) / E, r = b * b * dot(D[3], n) + 2 * b * c * dot(D[4], n) + c * c * dot(D[5], n), h = (b * dot(D[3], n) + c * dot(D[4], n)) / std::sqrt(E); return 0.5 * (p + r) + std::hypot(0.5 * (p - r), h); }      // second fundamental form in an orthonormal basis

// ------------------------------------------------------------------------------------------------ derivatives, Python
namespace {
// Derivative of the distance of every pair with respect to the parameters: the points may be held at their places on the entities (envelope theorem).
// move: the largest relative speed of the two points, for contact, where the direction does not exist
void rates(const Model &m, const std::vector<Pair> &p, double *out, double *move) {
  const auto p0 = m.pvals(); const int np = (int)p0.size(); for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed());
    auto at = [&](const Foot &q) { if (q.kind == 0) return E.vertex(q.id); if (q.kind == 1) return E.edge(q.id, q.f); if (q.kind == 2) return Proj<D8>::fixed(E.surf(m.F[q.id].surf), q.uv); return Vec3<D8>(q.x); };
    for (size_t i = 0; i < p.size(); i++) { const Vec3<D8> r = at(p[i].a) - at(p[i].b); const V3 g = p[i].a.x - p[i].b.x; const double d = norm(g); const V3 n = d > 0 ? g * (1 / d) : V3(); for (int k = c; k < e; k++) { const V3 v(r.x.d[k - c], r.y.d[k - c], r.z.d[k - c]); out[i * np + k] = dot(n, v); if (move) move[i * np + k] = norm(v); } } } }
// velocities (n x 3 x parameters) of the first points of the pairs, held at their places on the entities
py::array_t<double> speeds(const Model &m, const std::vector<Pair> &p) {
  const auto p0 = m.pvals(); const int np = (int)p0.size(); py::array_t<double> R({(py::ssize_t)p.size(), (py::ssize_t)3, (py::ssize_t)np}); double *r = R.mutable_data(); for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed());
    for (size_t i = 0; i < p.size(); i++) { const Foot &q = p[i].a; const Vec3<D8> x = q.kind == 0 ? E.vertex(q.id) : q.kind == 1 ? E.edge(q.id, q.f) : Proj<D8>::fixed(E.surf(m.F[q.id].surf), q.uv); for (int j = 0; j < 3; j++) for (int k = c; k < e; k++) r[(i * 3 + j) * np + k] = x[j].d[k - c]; } }
  return R; }
// Does another wall pass the foot q, where the outward normal is n, within the tolerance, looking the other way, as where two cylinders touch inside each other along a line? Rounding tells which of them is the nearer one, so its
// normal says nothing of the side. knife() finds those with a common edge; walls that only touch have none.
bool faced(Near &A, const Foot &q, const V3 &n) {
  const double thin = 2 * A.m.tol * A.size; bool r = false; const int own = A.m.F[q.id].surf; const auto &Q = A.m.ev().surf(own); auto near = [&](const BBox &b) { for (int k = 0; k < 3; k++) if (b.lo[k] > q.x[k] + thin || b.hi[k] < q.x[k] - thin) return false; return true; };
  auto look = [&](int g) { if (r || A.m.F[g].surf == own) return; const auto &S = A.m.ev().surf(A.m.F[g].surf); if (apart(S, q.x) > thin || one_cylinder(S, Q) || !A.closed(g)) return; if (S.type == ST::Nurbs && A.grown) { bool any = false; A.tree.walk(near, [&](int i) { any = any || (A.c[i].kind == 2 && A.c[i].id == g); }); if (!any) return; } Foot y; y.kind = 2; y.id = g; r = std::fabs(sdist(S, q.x, &y.uv)) <= thin && dot(n, A.outward(y)) < -0.99; };
  if (A.room.b.empty()) A.room = BoxTree(A.covers()); A.room.walk(near, [&](int i) { look(A.fs[i]); }); return r; }
py::tuple foot_py(const Foot &q) { return py::make_tuple(q.kind, q.id, q.x.x, q.x.y, q.x.z, q.uv.u, q.uv.v, q.f); }
py::array_t<double> table(const std::vector<double> &v, size_t n, size_t k) { py::array_t<double> a({(py::ssize_t)n, (py::ssize_t)k}); std::copy(v.begin(), v.end(), a.mutable_data()); return a; }
std::vector<V3> points(const py::array_t<double, py::array::c_style | py::array::forcecast> &x) { if (x.ndim() != 2 || x.shape(1) != 3) throw std::invalid_argument("expected points as an array of shape (n, 3)"); std::vector<V3> r; const double *d = x.data(); for (py::ssize_t i = 0; i < x.shape(0); i++) { r.push_back({d[3 * i], d[3 * i + 1], d[3 * i + 2]}); if (!std::isfinite(norm(r.back()))) throw std::invalid_argument("point " + std::to_string(i) + " is not finite"); } return r; }
}  // namespace
void bind_distance(py::module_ &mod) {
  using Arr = py::array_t<double, py::array::c_style | py::array::forcecast>;
  py::class_<Near>(mod, "Near").def(py::init([](const Model &m, const Body &b) { return new Near(m, b, true); }), py::keep_alive<1, 2>()).def_property_readonly("size", [](Near &N) { return N.grow().size; }).def_property_readonly("n_pieces", [](Near &N) { return N.grow().c.size(); })
    .def("distance", [](Near &A, Near &B, double limit, bool all) -> py::tuple { const Search R = distance(A, B, limit, all); py::list l; for (auto &p : R.all) l.append(py::make_tuple(p.d, foot_py(p.a), foot_py(p.b))); std::vector<double> d, v; if (all && !R.all.empty()) { const size_t np = A.m.g.params.size(); d.resize(np * R.all.size()); v.resize(d.size()); rates(A.m, R.all, d.data(), v.data()); return py::make_tuple(l, R.group, R.bound, R.steps, R.complete, table(d, R.all.size(), np), table(v, R.all.size(), np)); } return py::make_tuple(l, R.group, R.bound, R.steps, R.complete, py::none(), py::none()); })
    // largest measured deviation of points of a piece from it, relative to its bound, for verification: must not exceed 1
    .def("tightness", [](Near &A, int k) { double worst = 0; for (auto &p : A.grow().c) { if (p.kind != 2 || p.kid >= 0 || !(p.dev > 1e-13 * A.scale)) continue; const Surf<double> &S = A.m.ev().surf(A.m.F[p.id].surf); for (int i = 0; i <= k; i++) for (int j = 0; i + j <= k; j++) { const double a = double(i) / k, b = double(j) / k, c = 1 - a - b; const V2 uv = p.uv[0] * a + p.uv[1] * b + p.uv[2] * c; const V3 x = S.eval<double>(uv.u, uv.v) - (p.x[0] * a + p.x[1] * b + p.x[2] * c); worst = std::max(worst, norm(x) / p.dev); } } return worst; })
    .def("contact", [](Near &A, Near &B, double tol) { Pair p; const Contact r = contact(A, B, tol, p); return py::make_tuple((int)r, r == Contact::None ? py::object(py::none()) : py::object(py::make_tuple(foot_py(p.a), foot_py(p.b)))); })
    .def("points", [](Near &A, const Arr &x, bool sign, bool grad) { A.covers(); const auto X = points(x); const size_t n = X.size(); std::vector<Pair> P(n); std::vector<double> d(n), y; std::vector<int> ent; const double tol = 1e-12 * A.scale;
        for (size_t i = 0; i < n; i++) { P[i] = A.closest_to(X[i]); double s = 1; if (sign && P[i].d > tol) { const Foot &q = P[i].a; double h = 0; if (q.kind == 2 && A.closed(q.id) && !A.knife(q.id)) h = dot(X[i] - q.x, A.outward(q)); if (A.tie && std::fabs(h) > 0.99 * P[i].d && faced(A, q, (X[i] - q.x) * (1 / h))) h = 0; s = std::fabs(h) > 0.99 * P[i].d ? h < 0 || (A.body.solids.size() > 1 && A.inside(X[i], 0) > 0) ? -1 : 1 : A.inside(X[i], 0) > 0 ? -1 : 1; }      /* outside of the solid with this face, but perhaps in the one that touches it there */      /* a foot on the border, within the tolerance of the face: the way to it does not leave the face along its normal, which says nothing then */ d[i] = s * P[i].d; for (int k = 0; k < 3; k++) y.push_back(P[i].a.x[k]); ent.push_back(P[i].a.kind); ent.push_back(P[i].a.id); }
        py::array_t<int> en({(py::ssize_t)n, (py::ssize_t)2}); std::copy(ent.begin(), ent.end(), en.mutable_data()); py::object g = py::none(); if (grad) { const size_t np = A.m.g.params.size(); std::vector<double> G(n * np); rates(A.m, P, G.data(), nullptr); for (size_t i = 0; i < n; i++) for (size_t k = 0; k < np; k++) G[i * np + k] = P[i].d <= tol ? std::nan("") : G[i * np + k] * (d[i] < 0 ? -1 : 1); g = table(G, n, np); }
        return py::make_tuple(table(d, n, 1), table(y, n, 3), en, g); }, py::arg("x"), py::arg("sign"), py::arg("grad"))
    // nearest points for a fit: distance, foot, (kind, number), direction and velocities of the feet at their places on the shape. The direction is the unit normal
    // of a face or the unit tangent of an edge; zero at vertices and where a face has none
    .def("feet", [](Near &A, const Arr &x, bool rate) { A.covers(); const auto X = points(x); const size_t n = X.size(); std::vector<Pair> P(n); std::vector<double> d(n), y, t; std::vector<int> ent;
        for (size_t i = 0; i < n; i++) { P[i] = A.closest_to(X[i]); const Foot &q = P[i].a; V3 v; if (q.kind == 1) v = A.m.etangent(q.id, q.f); if (q.kind == 2) { V3 z, a, b; A.m.ev().surf(A.m.F[q.id].surf).d1(q.uv.u, q.uv.v, z, a, b); v = cross(a, b); if (!(norm(v) > 1e-12 * norm(a) * norm(b))) v = V3(); } const double l = norm(v); if (l > 0) v = v * (1 / l);
          d[i] = P[i].d; for (int k = 0; k < 3; k++) y.push_back(q.x[k]), t.push_back(v[k]); ent.push_back(q.kind); ent.push_back(q.id); }
        py::array_t<int> en({(py::ssize_t)n, (py::ssize_t)2}); std::copy(ent.begin(), ent.end(), en.mutable_data()); py::object V = py::none(); if (rate) V = speeds(A.m, P);
        return py::make_tuple(table(d, n, 1), table(y, n, 3), en, table(t, n, 3), V); }, py::arg("x"), py::arg("rate"))
    // thickness of the material below the boundary point next to each x: along the inward normal, or of the largest ball that touches there
    .def("thickness", [](Near &A, const Arr &x, bool ball) { A.grow(); const auto X = points(x); std::vector<double> t, y; const double tmin = 1e-7 * A.size; for (auto &p : X) { Foot a = A.nearest(p).a; if (a.kind != 2) { Foot b; double best = 1e300; for (int f : A.fs) { if (!A.closed(f)) continue; const Surf<double> &S = A.m.ev().surf(A.m.F[f].surf); V2 uv; bool in; const double d = std::fabs(sdist(S, a.x, &uv, &in)); if (d < best && A.m.locate(f, S.eval<double>(uv.u, uv.v), uv, 1e-7 * A.size) >= 0) { best = d; b.kind = 2; b.id = f; b.uv = uv; b.x = S.eval<double>(uv.u, uv.v); } } if (b.kind == 2) a = b; }
          if (a.kind != 2 || !A.closed(a.id)) throw std::invalid_argument("thickness: no face that bounds a single solid next to the point (" + std::to_string(p.x) + ", " + std::to_string(p.y) + ", " + std::to_string(p.z) + ")"); const V3 n = -A.outward(a); Foot h; double r = A.ray(a.x, n, tmin, h); if (r > 1e299) throw std::runtime_error("thickness: the ray from (" + std::to_string(a.x.x) + ", " + std::to_string(a.x.y) + ", " + std::to_string(a.x.z) + ") does not leave the solid");
          double facing = dot(-n, A.outward(h)); if (ball) { r *= 0.5; const double k = A.curvature(a, n); if (k * r > 1) r = 1 / k, h = a, facing = 1; for (int it = 0; it < 100; it++) { const Pair q = A.nearest(a.x + n * r); const V3 g = q.a.x - a.x; const double w = dot(g, n), s = dot(g, g); if (q.d >= r - 1e-11 * A.scale || !(w > 0) || std::sqrt(s) < 1e-6 * r) break; r = s / (2 * w); h = q.a; facing = q.d > 0 ? dot(-n, (q.a.x - a.x - n * r) * (1 / norm(q.a.x - a.x - n * r))) : 0; } r *= 2; }
          t.push_back(r); t.push_back(facing); for (int k = 0; k < 3; k++) y.push_back(h.x[k]); for (int k = 0; k < 3; k++) y.push_back(a.x[k]); }
        return py::make_tuple(table(t, X.size(), 2), table(y, X.size(), 6)); });
}
}  // namespace sc
