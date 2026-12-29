// Length, area, volume, first and second moments with derivatives: Gauss quadrature on exact geometry.
// Face integrals are reduced to boundary integrals in the chart; edges are differentiated spectrally on their Gauss nodes.
#include "build.hpp"
#include "parallel.hpp"
#include <cstring>
#include <map>
#include <set>
namespace sc {
long points_lost();                                         // topo.cpp: points of edges that miss their surfaces, so far in this thread
int course_at_cusp(const Model &m, int s, int e, int end, std::array<double, 4> &w);      // topo.cpp
namespace {
constexpr int NG = 10;
struct Gauss { double x[NG], w[NG], D[NG][NG], C[NG][NG], T[NG][6]; Gauss() {      // on [0,1]
    for (int i = 0; i < NG; i++) { double z = std::cos(PI * (i + 0.75) / (NG + 0.5)), pp = 1; for (int it = 0; it < 100; it++) { double p1 = 1, p2 = 0; for (int j = 0; j < NG; j++) { double p3 = p2; p2 = p1; p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1); } pp = NG * (z * p1 - p2) / (z * z - 1); double z1 = z; z = z1 - p1 / pp; if (std::fabs(z - z1) < 1e-16) break; } x[NG - 1 - i] = 0.5 * (1 + z); w[NG - 1 - i] = 1 / ((1 - z * z) * pp * pp); }
    double b[NG]; for (int i = 0; i < NG; i++) { b[i] = 1; for (int j = 0; j < NG; j++) if (j != i) b[i] /= x[i] - x[j]; } for (int i = 0; i < NG; i++) { D[i][i] = 0; for (int j = 0; j < NG; j++) if (j != i) { D[i][j] = b[j] / b[i] / (x[i] - x[j]); D[i][i] -= D[i][j]; } }
    for (int i = 0; i < NG; i++) { const double z = 2 * x[i] - 1; double p = 1, q = 0; for (int k = 0; k < NG; k++) { C[k][i] = (2 * k + 1) * w[i] * p; const double n = ((2 * k + 1) * z * p - k * q) / (k + 1); q = p; p = n; } for (int k = 0; k < 6; k++) T[i][k] = C[NG - 6 + k][i]; } }      // C: Legendre coefficients, T: the last six by columns
  // Error of the rule for the values f, and of their interpolation, from the decay of the coefficients: the rule sees the terms up to degree 2 NG - 1.
  double tail(const double *f, double *interpolation = nullptr) const { typedef double Two __attribute__((vector_size(16), aligned(8))); Two d[3] = {}; for (int i = 0; i < NG; i++) for (int k = 0; k < 3; k++) d[k] += *(const Two *)(T[i] + 2 * k) * f[i]; const double c[6] = {d[0][0], d[0][1], d[1][0], d[1][1], d[2][0], d[2][1]}; const double t = std::max(std::fabs(c[4]), std::fabs(c[5])), m = std::max(std::fabs(c[0]), std::fabs(c[1])), q = t < m ? std::sqrt(std::sqrt(t / m)) : 1; if (interpolation) *interpolation = t * q; double r = t * std::sqrt(q); for (int k = 0; k < NG / 2; k++) r *= q; return r; } };      // half the exponent: the full one is too optimistic near a singularity
const Gauss &gs() { static Gauss g; return g; }
// Where an edge crosses the knot lines of a spline surface it lies on (fractions): the surface is only piecewise smooth there.
const std::vector<double> &knot_crossings(const Model &m, int si, int ei, const std::vector<double> &have) {
  const long long key = (long long)si << 32 | (unsigned)ei; auto it = m.eknots.find(key); if (it != m.eknots.end()) return it->second; std::vector<double> r; const Surf<double> &S = m.ev().surf(si); const Edge &e = m.E[ei];
  if (S.type == ST::Nurbs) { const auto uv = m.epoly_uv(si, ei, false); const int n = (int)uv.size(); const std::vector<double> pf = n == (int)e.pf.size() ? e.pf : std::vector<double>{0, 1};
    for (int d = 0; d < 2; d++) { const auto &K = d ? *S.kv : *S.ku; const std::vector<double> kn = rough(K, d ? S.pv : S.pu, 99); const double z = 1e-10 * (kn.back() - kn[0]); auto c = [&](const V2 &q) { return d ? q.v : q.u; };
      for (size_t j = 1; j + 1 < kn.size(); j++) { const double k = kn[j]; for (int i = 0; i + 1 < n; i++) { double a = c(uv[i]) - k, b = c(uv[i + 1]) - k; const bool za = std::fabs(a) < z, zb = std::fabs(b) < z; if (za && zb) continue; if (za || zb) { r.push_back(pf[za ? i : i + 1]); continue; } if ((a > 0) == (b > 0)) continue;
          double lo = pf[i], hi = pf[i + 1], f = -1; auto at = [&](double t) { const double w = (t - pf[i]) / (pf[i + 1] - pf[i]); const V2 g = uv[i] * (1 - w) + uv[i + 1] * w; return c(project(S, m.ev().edge(ei, t), &g)) - k; };
          for (auto t = std::upper_bound(have.begin(), have.end(), lo + 1e-9); t != have.end() && *t < hi - 1e-9; ++t) if (std::fabs(at(*t)) < z) f = *t;
          double fa = a, fb = b; int side = 0; for (int q = 0; f < 0 && q < 60; q++) { double t = (lo * fb - hi * fa) / (fb - fa); if (!(t > lo && t < hi)) t = 0.5 * (lo + hi); const double y = at(t); if (std::fabs(y) < z || hi - lo < 1e-11) { f = t; break; }      /* regula falsi, Illinois rule */
            if ((y > 0) == (fa > 0)) { lo = t; fa = y; if (side == 1) fb *= 0.5; side = 1; } else { hi = t; fb = y; if (side == 2) fa *= 0.5; side = 2; } }
          r.push_back(f < 0 ? 0.5 * (lo + hi) : f); } } } }
  std::sort(r.begin(), r.end()); return m.eknots[key] = r; }
std::vector<double> merged(std::vector<double> a, const std::vector<double> &b) { if (b.empty()) return a; const size_t n = a.size(); for (double x : b) { auto i = std::lower_bound(a.begin(), a.begin() + n, x); if (x > 1e-7 && x < 1 - 1e-7 && (i == a.begin() + n || *i - x > 1e-7) && (i == a.begin() || x - i[-1] > 1e-7) && (a.size() == n || x - a.back() > 1e-7)) a.push_back(x); } std::sort(a.begin(), a.end()); return a; }
std::vector<double> panels(const Model &m, int ei) {
  const Edge &e = m.E[ei]; std::vector<double> r{0}; if (e.fit) { const int n = e.fit->type == CT::Line ? 2 : std::max(1, (int)std::ceil(std::fabs(e.fit->t1 - e.fit->t0) / 0.6)); for (int i = 1; i < n; i++) r.push_back(double(i) / n); }
  else if (e.curve >= 0) { const auto &c = m.curves[e.curve]; if (c.type == CT::Ellipse) { int n = std::max(1, (int)std::ceil(std::fabs(e.t1 - e.t0) / 0.6)); for (int i = 1; i < n; i++) r.push_back(double(i) / n); }
    else if (c.type == CT::Nurbs) { std::set<double> s; for (double k : rough(*c.k, c.p, 99)) { double f = (k - e.t0) / (e.t1 - e.t0); if (f > 1e-9 && f < 1 - 1e-9) s.insert(f); } std::vector<double> q{0}; q.insert(q.end(), s.begin(), s.end()); q.push_back(1); r.clear(); for (size_t i = 0; i + 1 < q.size(); i++) { int n = q.size() < 5 ? 2 : 1; for (int j = 0; j < n; j++) r.push_back(q[i] + (q[i + 1] - q[i]) * j / n); } }
    else r.push_back(0.5); }
  else if (e.poly.size() > 2) for (size_t i = 1; i + 1 < e.pf.size(); i++) r.push_back(e.pf[i]);          // the map is smooth between guide points only
  r.push_back(1); if (e.curve < 0 && !e.fit) for (int k : {e.s1, e.s2}) r = merged(r, knot_crossings(m, k, ei, r));
  return r; }
// every interval cut into k equal parts
std::vector<double> finer(const std::vector<double> &p, int k) { std::vector<double> r{p[0]}; for (size_t i = 0; i + 1 < p.size(); i++) for (int j = 1; j <= k; j++) r.push_back(j == k ? p[i + 1] : p[i] + (p[i + 1] - p[i]) * j / k); return r; }
double size_of(double a) { return std::fabs(a); }
double size_of(const D8 &a) { double r = std::fabs(a.v); for (double x : a.d) r = std::max(r, std::fabs(x)); return r; }
double varies(double) { return 0; }
double varies(const D8 &a) { double r = 0; for (double x : a.d) r = std::max(r, std::fabs(x)); return r; }
// Points of the edges at the Gauss nodes, used by both faces at an edge.
template <class P> struct Nodes { std::vector<double> pn; std::vector<Vec3<P>> X; };
template <class P> struct Cache : std::map<std::array<int, 3>, Nodes<P>> { const Cache *common = nullptr; bool keep = false; };      // common: made before and only read, by several threads; keep: moments of single outlines go to Model::lint
template <class P> const Nodes<P> &nodes(Cache<P> &C, Eval<P> &E, int e, int fine, int surf = -1) {      // surf: a spline surface with knot lines that cross the edge
  if (surf >= 0) { const Edge &a = E.m.E[e]; if (surf == a.s1 || surf == a.s2 || E.b0().surf(surf).type != ST::Nurbs) surf = -1; }
  if (C.common) if (const auto it = C.common->find({e, fine, surf}); it != C.common->end()) return it->second;
  auto it = C.find({e, fine, surf}); if (it != C.end()) return it->second; std::vector<double> pn = panels(E.m, e); if (surf >= 0) { const size_t n = pn.size(); pn = merged(pn, knot_crossings(E.m, surf, e, pn)); if (pn.size() == n) return nodes(C, E, e, fine); }
  Nodes<P> &q = C[{e, fine, surf}]; const Gauss &G = gs(); q.pn = finer(pn, fine);
  for (size_t k = 0; k + 1 < q.pn.size(); k++) for (int i = 0; i < NG; i++) q.X.push_back(E.edge(e, q.pn[k] + (q.pn[k + 1] - q.pn[k]) * G.x[i]));
  return q; }
typedef std::map<int, std::vector<double>> Cuts;
template <class P> const Nodes<P> &nodes_cut(Cache<P> &C, Eval<P> &E, int e, int f, int dim, const std::vector<double> &pn) {      // with panels of its own for this face
  Nodes<P> &q = C[{e, -dim, f}]; if (q.pn == pn) return q; const Gauss &G = gs(); q.pn = pn; q.X.clear(); for (size_t k = 0; k + 1 < pn.size(); k++) for (int i = 0; i < NG; i++) q.X.push_back(E.edge(e, pn[k] + (pn[k + 1] - pn[k]) * G.x[i])); return q; }
// Faces whose integrals are products of polynomials and sines: the plain rule is exact to rounding, nothing has to be refined.
bool plain(const Model &m, int f) {
  const int si = m.F[f].surf; const auto &S = m.ev().surf(si); if (S.type == ST::Nurbs || S.type == ST::Sphere) return false;
  for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; if (e.curve < 0 && !e.fit) return false; const auto &c = e.fit ? *e.fit : m.ev().curve(e.curve); if (c.type == CT::Line) continue; if (c.type != CT::Ellipse) return false; if (S.type == ST::Plane) continue; if (c.a != c.b) return false;
    const auto uv = m.epoly_uv(si, h.e, false); double du = 0, dv = 0, ds = 0, s = 0; for (auto &q : uv) { du = std::max(du, std::fabs(q.u - uv[0].u)); dv = std::max(dv, std::fabs(q.v - uv[0].v)); s = std::max(s, len2(q)); ds = std::max(ds, std::fabs(len2(q) - len2(uv[0]))); }
    const double z = 1e-11, L = S.type == ST::Cone ? e.box.diag() : 1; if (S.type == ST::Apex ? ds > z * s : du > z && dv > z * L) return false; }
  return true; }
// Around an axis (cylinders, cones, tori) all moments are trigonometric polynomials of degree 4 or less in u: nine points of the circle give them, and the integral from
// u0 to u1 has the closed form sum of f(u_k) W_k with W_k = (u + 2 sum over m of sin(m (u - u_k)) / m) / 9 between the ends. Exact, with the derivatives.
struct Ninths { double c[9][5], s[9][5]; Ninths() { for (int k = 0; k < 9; k++) for (int m = 0; m < 5; m++) c[k][m] = std::cos(2 * PI * ((k * m) % 9) / 9), s[k][m] = std::sin(2 * PI * ((k * m) % 9) / 9); } };
const Ninths &ninths() { static const Ninths n; return n; }
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
#define SC_WIDE __attribute__((target_clones("avx", "default")))
#else
#define SC_WIDE
#endif
// The ten moments of face_int() at up to 12 points at once, four side by side: x, y, z from the origin of the moments and the normal, by rows. Added to I with the weights W;
// e: the area or volume and the sum of the second moments at each point, for the estimate of the error.
constexpr int LANES = 12; typedef double Four __attribute__((vector_size(32)));
SC_WIDE void moments_of(const double (*XN)[LANES], int dim, double sign, const double *W, double *I, double (*e)[LANES]) {
  Four S[10] = {}; const double t = 1 / 3.;
  for (int b = 0; b < LANES; b += 4) { Four x, y, z, n[3], w, q[10]; std::memcpy(&x, XN[0] + b, 32); std::memcpy(&y, XN[1] + b, 32); std::memcpy(&z, XN[2] + b, 32); for (int k = 0; k < 3; k++) std::memcpy(&n[k], XN[3 + k] + b, 32); std::memcpy(&w, W + b, 32);
    if (dim == 3) { for (auto &k : n) k = k * sign; q[0] = (x * n[0] + y * n[1] + z * n[2]) * t; const Four a = x * x * n[0], c = y * y * n[1], d = z * z * n[2]; q[1] = a * 0.5; q[2] = c * 0.5; q[3] = d * 0.5; q[4] = a * x * t; q[5] = c * y * t; q[6] = d * z * t; q[7] = q[1] * y; q[8] = q[1] * z; q[9] = q[2] * z; }
    else { Four A = n[0] * n[0] + n[1] * n[1] + n[2] * n[2]; for (int k = 0; k < 4; k++) A[k] = std::sqrt(A[k]); q[0] = A; q[1] = A * x; q[2] = A * y; q[3] = A * z; q[4] = q[1] * x; q[5] = q[2] * y; q[6] = q[3] * z; q[7] = q[1] * y; q[8] = q[1] * z; q[9] = q[2] * z; }
    for (int c = 0; c < 10; c++) S[c] += q[c] * w; if (e) { const Four sum = q[4] + q[5] + q[6]; std::memcpy(e[0] + b, &q[0], 32); std::memcpy(e[1] + b, &sum, 32); } }
  for (int c = 0; c < 10; c++) I[c] += (S[c][0] + S[c][1]) + (S[c][2] + S[c][3]); }
// Points of a sphere on the line v of its chart, which keeps angles: the normal Su x Sv is the direction from the centre times the square of the scale.
SC_WIDE void on_sphere(const Surf<double> &S, const V3 &about, const double *u, double v, double (*XN)[LANES]) {
  const double hand = dot(cross(S.ex, S.ey), S.ez) > 0 ? 1 : -1, r[3] = {S.o.x - about.x, S.o.y - about.y, S.o.z - about.z}, E[3][3] = {{S.ex.x, S.ex.y, S.ex.z}, {S.ey.x, S.ey.y, S.ey.z}, {S.ez.x, S.ez.y, S.ez.z}};
  for (int b = 0; b < LANES; b += 4) { Four a; std::memcpy(&a, u + b, 32); const Four w = a * a + v * v, q = 1.0 / (1.0 + w), f = 2.0 * q, fu = f * a, fv = f * v, fz = q * (1.0 - w), g = f * S.a, h = g * g * hand;
    for (int k = 0; k < 3; k++) { const Four d = fu * E[0][k] + fv * E[1][k] + fz * E[2][k], X = d * S.a + r[k], N = d * h; std::memcpy(XN[k] + b, &X, 32); std::memcpy(XN[3 + k] + b, &N, 32); } } }
SC_WIDE void on_circle(const double (*R)[LANES], const V3 &O, double rho, double g, double h, double (*XN)[LANES]) {
  const double o[3] = {O.x, O.y, O.z}; for (int b = 0; b < LANES; b += 4) for (int k = 0; k < 3; k++) { Four a, u, w; std::memcpy(&a, R[k] + b, 32); std::memcpy(&u, R[3 + k] + b, 32); std::memcpy(&w, R[6 + k] + b, 32); const Four X = a * rho + o[k], N = u * g + w * h; std::memcpy(XN[k] + b, &X, 32); std::memcpy(XN[3 + k] + b, &N, 32); } }
// Sine and cosine together
inline void both(double a, double &c, double &s) {
#ifdef __GLIBC__
  ::sincos(a, &s, &c);
#else
  c = std::cos(a); s = std::sin(a);
#endif
}
template <class P> void both(const P &a, P &c, P &s) { c = cos(a); s = sin(a); }
template <class P> struct Round {
  static constexpr int K = 9; const Surf<P> &S; Vec3<P> rad[K], up[K], out[K]; const double (&c)[K][5], (&s)[K][5]; std::array<P, K> w0; double flat[9][LANES] = {};      // flat: rad, up, out by rows, for numbers without derivatives
  Round(const Surf<P> &S_, double u0) : S(S_), c(ninths().c), s(ninths().s) { for (int k = 0; k < K; k++) { rad[k] = S.ex * P(c[k][1]) + S.ey * P(s[k][1]); const Vec3<P> tan = S.ey * P(c[k][1]) - S.ex * P(s[k][1]); up[k] = cross(tan, rad[k]); out[k] = cross(tan, S.ez); if constexpr (std::is_same<P, double>::value) for (int d = 0; d < 3; d++) flat[d][k] = rad[k][d], flat[3 + d][k] = up[k][d], flat[6 + d][k] = out[k][d]; } w0 = upto(P(u0)); }
  std::array<P, K> upto(const P &u) const {
    P C[5], Z[5]; both(u, C[1], Z[1]); for (int m = 2; m < 5; m++) C[m] = C[m - 1] * C[1] - Z[m - 1] * Z[1], Z[m] = Z[m - 1] * C[1] + C[m - 1] * Z[1];
    for (int m = 1; m < 5; m++) C[m] = C[m] * P(2.0 / m), Z[m] = Z[m] * P(2.0 / m);
    std::array<P, K> w; for (int k = 0; k <= K / 2; k++) { P z = u, y(0.0); for (int m = 1; m < 5; m++) z += Z[m] * P(c[k][m]), y += C[m] * P(s[k][m]); w[k] = (z - y) * P(1.0 / K); if (k) w[K - k] = (z + y) * P(1.0 / K); } return w; }      // the points k and K - k mirror each other
  template <class F> void integrate(const P &u, const P &v, F moments, P *I, const V3 &about, int dim, int sign) const {
    P rho, z, g, h; if (S.type == ST::Torus) { P cv, sv; both(v, cv, sv); rho = S.a + S.b * cv; z = S.b * sv; g = P(0.0) - z; h = S.b * cv; } else { rho = S.a + S.b * v; z = v; g = S.b; h = P(1.0); }
    const auto w = upto(u); const Vec3<P> O = S.o + S.ez * z; g = g * rho; h = h * rho;
    if constexpr (std::is_same<P, double>::value) { double XN[6][LANES], W[LANES] = {}; on_circle(flat, O - about, rho, g, h, XN); for (int k = 0; k < K; k++) W[k] = w[k] - w0[k]; moments_of(XN, dim, sign, W, I, nullptr); return; }
    P q[10];
    for (int k = 0; k < K; k++) { moments(O + rad[k] * rho, up[k] * g + out[k] * h, q); const P W = w[k] - w0[k]; for (int c = 0; c < 10; c++) I[c] += q[c] * W; } } };
template <class P> void face_int(Cache<P> &C, Eval<P> &E, int f, int sign, int dim, const V3 &O, P *out, int fine, int fineu, double *est = nullptr, const std::vector<double> *ub = nullptr, std::map<double, double> *pe = nullptr, const std::vector<HE> *only = nullptr, const std::map<int, int> *once = nullptr, std::map<int, double> *ee = nullptr, const Cuts *cut = nullptr, Cuts *pk = nullptr) {      // panels along the edges, and along u in the chart; est: L and the largest coordinate R; then the errors in both directions, relative to L^dim and L^dim R^2; ub: breaks along u of a spline face, if not all its knots; pe: error per panel along u, by its first break; once: edges with fewer panels than fine; ee: error along every edge; cut: panels of the edges, if not fine or once; pk: error in every panel
  double size = 1, along = 0; if (est) { const double L = est[0], R = est[1]; size = std::pow(L, dim); along = 1 / (size * R * R); size = 1 / size; est[0] = est[1] = 0; } double es[2][NG];
  const Model &m = E.m; const Gauss &G = gs(); int si = m.F[f].surf; const Surf<P> &S = E.surf(si); const Surf<double> &S0 = E.b0().surf(si); bool apex = S0.type == ST::Apex, plane = S0.type == ST::Plane; std::vector<double> brk; if (S0.type == ST::Nurbs) brk = finer(ub && !ub->empty() ? *ub : rough(*S0.ku, S0.pu, 99), fineu);
  const std::vector<std::vector<HE>> single = only ? std::vector<std::vector<HE>>{*only} : std::vector<std::vector<HE>>(); const auto &loops = only ? single : m.F[f].loops;
  // A plate with many holes that gets one more: only the new outline is integrated, the others are known from the plate before.
  if constexpr (std::is_same<P, double>::value) if (C.keep && plane && !only && !est && sign == 1 && loops.size() > 16) { if (m.lint.size() > 200000) m.lint.clear();
    for (auto &l : loops) { auto &k = m.lint[{si, 2 * l[0].e + (l[0].rev ? 1 : 0), dim, fine}]; const bool same = k.l.size() == l.size() && norm(k.O - O) == 0 && std::equal(l.begin(), l.end(), k.l.begin(), [](const HE &a, const HE &b) { return a.e == b.e && a.rev == b.rev; });
      if (!same) { k.q.fill(0); face_int(C, E, f, sign, dim, O, k.q.data(), fine, fineu, nullptr, nullptr, nullptr, &l); k.l = l; k.O = O; } for (int c = 0; c < 10; c++) out[c] += k.q[c]; }
    return; }
  auto along_u = [&](double a, double b, double e) { est[1] += e; if (pe) { auto it = std::upper_bound(brk.begin(), brk.end(), 0.5 * (a + b)); (*pe)[it == brk.begin() ? brk[0] : *(it - 1)] += e; } };
  // The integrals along u may start anywhere, as every loop is closed: at the median of the loop they are short, also around a hole far from the border.
  // Of two equal places, as on a symmetric face, it is always the first one: an outline is closed up to the tolerance only, and the side would show in the result.
  std::vector<double> start; for (auto &l : loops) { std::vector<std::pair<double, double>> q; double sum = 0; for (auto &h : l) { const auto uv = m.epoly_uv(si, h.e, false); for (size_t i = 0; i + 1 < uv.size(); i++) { const double dv = std::fabs(uv[i + 1].v - uv[i].v); q.push_back({0.5 * (uv[i].u + uv[i + 1].u), dv}); sum += dv; } } std::sort(q.begin(), q.end()); double s = 0, u = q[0].first; for (auto &x : q) { u = x.first; if ((s += x.second) >= (0.5 - 1e-6) * sum) break; } start.push_back(u); }
  const Vec3<P> about(O);
  auto moments = [&](const Vec3<P> &X0, Vec3<P> N, P *q) { const Vec3<P> X = X0 - about; if (dim == 3) { P sg = P((double)sign), h(0.5), t(1 / 3.); N = N * sg; q[0] = dot(X, N) * t; for (int k = 0; k < 3; k++) { P x2 = X[k] * X[k] * N[k]; q[1 + k] = x2 * h; q[4 + k] = x2 * X[k] * t; } P xx = X.x * X.x * N.x * h; q[7] = xx * X.y; q[8] = xx * X.z; q[9] = X.y * X.y * N.y * h * X.z; } else { P A = norm(N); q[0] = A; for (int k = 0; k < 3; k++) { q[1 + k] = A * X[k]; q[4 + k] = A * X[k] * X[k]; } q[7] = A * X.x * X.y; q[8] = A * X.x * X.z; q[9] = A * X.y * X.z; } };
  auto integrand = [&](const P &u, const P &v, P *q) { Vec3<P> X, a, b; if (!brk.empty()) S.d1_fixed(val(u), val(v), X, a, b); else S.d1(u, v, X, a, b); moments(X, cross(a, b), q); };
  // Spline faces: the points stay where they are in the chart, and the motion (u', v') of the outline adds the integral of F (u' dv - v' du) along it (transport
  // theorem). It is exact, needs no derivatives of the surface beyond the integrand, and the ends of consecutive edges may move apart.
  const bool fixed = !brk.empty(); const auto parts = [&](int e) { if (!once || once->empty()) return fine; const auto it = once->find(e); return it == once->end() ? fine : it->second; };
  const auto along_e = [&](int e) -> const Nodes<P> & { if (cut && !cut->empty()) if (const auto it = cut->find(e); it != cut->end()) return nodes_cut(C, E, e, f, dim, it->second); return nodes(C, E, e, parts(e), si); };
  std::map<double, std::unique_ptr<Round<P>>> rounds; bool turned = S0.type == ST::Torus || S0.type == ST::Cone; if (turned) { double rho = S0.type == ST::Torus ? S0.a + S0.b : 0; if (S0.type == ST::Cone) for (auto &l : loops) for (auto &h : l) for (auto &q : m.epoly_uv(si, h.e, false)) rho = std::max(rho, std::fabs(S0.a + S0.b * q.v)); turned = rho < 5 * m.fbox(f).diag(); }      // a flat piece of a large circle would lose digits
  std::map<std::pair<double, double>, std::vector<AlongU>> known_u;      // basis values at the Gauss nodes of the panels between knots
  // A long blend has hundreds of panels along u and short ends: every point of the far end would integrate over all of them. Such an edge gets a start of its own, the knot before it, and the rectangle
  // between the two starts is added once, over the way of the edge along v: the integral along v = const from one start to the other depends on v only.
  const std::vector<double> kv = fixed ? rough(*S0.kv, S0.pv, 99) : std::vector<double>();
  std::map<int, double> own; if (fixed && brk.size() > 64 && !(cut && !cut->empty())) for (auto &l : loops) for (auto &h : l) { const double ur = start[&l - &loops[0]]; V2 lo{1e300, 1e300}, hi{-1e300, -1e300}; for (auto &q : m.epoly_uv(si, h.e, false)) lo = {std::min(lo.u, q.u), std::min(lo.v, q.v)}, hi = {std::max(hi.u, q.u), std::max(hi.v, q.v)}; const auto at = [&](double u) { return (long)(std::upper_bound(brk.begin(), brk.end(), u) - brk.begin()); };
    const long i = at(ur), a = at(lo.u) - 2, b = at(hi.u) + 1; if (hi.u - lo.u > 0.5 * (brk.back() - brk.front())) continue;
    size_t rows = 1; for (double k : kv) rows += k > lo.v && k < hi.v; if (along_e(h.e).pn.size() <= 2 * parts(h.e) * rows) continue;      // the rectangle has two rows of points for every knot along v: at the tip of a wing more than its outline has
    if (a > i + 32) own[h.e] = brk[(size_t)a]; else if (b < i - 32 && b >= 0) own[h.e] = brk[(size_t)b]; }
  for (auto &l : loops) for (auto &h : l) { const auto mine = own.find(h.e); const double ur = mine == own.end() ? start[&l - &loops[0]] : mine->second; const Nodes<P> &nd = along_e(h.e); const auto &pn = nd.pn; V2 g0; double fm = 0.5; { int n = (int)m.E[h.e].poly.size(); const auto &p = m.E[h.e].poly; if (n > 2) fm = m.E[h.e].pf[n / 2]; g0 = project(S0, !C.common ? E.b0().edge(h.e, fm) : n > 2 ? p[n / 2] : (p[0] + p[1]) * 0.5); }
    // chart coordinates from the middle outwards, each guided by its neighbour: an edge can go more than half around
    const int np = (int)pn.size() - 1; int km = 0; while (km + 1 < np && pn[km + 1] <= fm) km++;
    // An edge along a side of the patch, with its parameter: the place is known. A search from the neighbouring point can end at another place where the patch is pinched or crosses its own side.
    const auto &way = m.epoly_uv(si, h.e); const auto &pf = m.E[h.e].pf; V2 way0 = way.front(), way1 = way.back(); bool side = S0.type == ST::Nurbs && !S0.hasoff && way.size() == pf.size(); const double close = 1e-13 * (m.E[h.e].len + norm(val(nd.X[0])));
    if (side) { const double lo[2] = {(*S0.ku)[S0.pu], (*S0.kv)[S0.pv]}, hi[2] = {(*S0.ku)[S0.nu], (*S0.kv)[S0.nv]}; for (V2 *q : {&way0, &way1}) for (int d = 0; d < 2; d++) for (double x : {lo[d], hi[d]}) if (double &y = d ? q->v : q->u; std::fabs(y - x) < 1e-9 * (hi[d] - lo[d])) y = x;
      way1 = way1 - way0; side = (way1.u == 0) != (way1.v == 0); const double most = 1e-9 * (std::fabs(way1.u) + std::fabs(way1.v)); for (size_t k = 0; side && k < way.size(); k++) { const V2 d = way[k] - way0 - way1 * pf[k]; side = std::fabs(d.u) < most && std::fabs(d.v) < most; } }
    std::vector<std::array<P, NG>> U(np), W(np); auto place = [&](int k, int i, V2 &g) { const Vec3<P> &X = nd.X[k * NG + i]; if (side) { const V2 c = way0 + way1 * (pn[k] + (pn[k + 1] - pn[k]) * G.x[i]); if (norm(S0.eval<double>(c.u, c.v) - val(X)) <= close) { Proj<P>::at(S, S0, X, c, U[k][i], W[k][i]); g = c; return; } }
      Proj<P>::uv(S, S0, X, &g, U[k][i], W[k][i]); g = {val(U[k][i]), val(W[k][i])}; };
    { V2 g = g0; for (int k = km; k < np; k++) for (int i = 0; i < NG; i++) place(k, i, g); g = {val(U[km][0]), val(W[km][0])}; for (int k = km - 1; k >= 0; k--) for (int i = NG - 1; i >= 0; i--) place(k, i, g); }
    // An edge of a Boolean has points very close to its ends. At a cusp of the patch their coordinate along the pole is known less well than its course farther away.
    if (fixed && m.E[h.e].curve < 0) for (int end : {0, 1}) { std::array<double, 4> w; const int at = course_at_cusp(m, si, h.e, end, w); if (at) for (int k = 0; k < np; k++) for (int i = 0; i < NG; i++) { const double f = pn[k] + (pn[k + 1] - pn[k]) * G.x[i], t = (end ? 1 - f : f) / 5e-3; if (t < 1) { P &z = at < 3 ? W[k][i] : U[k][i]; z += P(w[0] + t * (w[1] + t * (w[2] + t * w[3])) - val(z)); } } }
    for (int k = 0; k < np; k++) { auto u = U[k], v = W[k]; if (fixed) for (int i = 0; i < NG; i++) u[i] = P(val(u[i])), v[i] = P(val(v[i]));
      bool level = false; if (!apex) { double z = 0, moved = 0; for (int i = 0; i < NG; i++) { z = std::max(z, size_of(v[i] - v[0])); if (fixed) moved = std::max(moved, varies(W[k][i])); } const double none = !brk.empty() ? 1e-12 : S0.type == ST::Plane || S0.type == ST::Cone ? 1e-14 * m.E[h.e].len : 1e-14; level = z < none; if (level && moved < none) continue; }      // along a chart line v = const nothing is added but its motion
      double In[2][NG], ea[2][NG];
      for (int i = 0; i < NG; i++) { P du(0.0), dv(0.0); for (int j = 0; j < NG; j++) dv += v[j] * P(G.D[i][j]); if (apex || fixed) for (int j = 0; j < NG; j++) du += u[j] * P(G.D[i][j]); P I[10], q[10]; for (auto &z : I) z = P(0.0);
        if (apex) { for (int j = 0; j < NG; j++) { P la(G.x[j]); integrand(u[i] * la, v[i] * la, q); for (int c = 0; c < 10; c++) I[c] += q[c] * P(G.x[j] * G.w[j]); } P w = (u[i] * dv - v[i] * du) * P(G.w[i] * (h.rev ? -1 : 1)); for (int c = 0; c < 10; c++) out[c] += I[c] * w; continue; }
        if (turned) { auto &c = rounds[ur]; if (!c) c.reset(new Round<P>(S, ur)); c->integrate(u[i], v[i], moments, I, O, dim, sign); if (est) In[0][i] = val(I[0]), In[1][i] = val(I[4]) + val(I[5]) + val(I[6]), ea[0][i] = In[0][i] * val(dv), ea[1][i] = In[1][i] * val(dv);
          const P w = dv * P(G.w[i] * (h.rev ? -1 : 1)); for (int c = 0; c < 10; c++) out[c] += I[c] * w; continue; }
        std::unique_ptr<Row<P>> row; if (fixed) row.reset(new Row<P>(S, val(v[i]), S.hasoff ? 2 : 1));
        std::vector<P> b{P(ur)}; double ue = val(u[i]); if (level) b.clear(); else if (!brk.empty()) { if (ue > ur) { for (double z : brk) if (z > ur + 1e-12 && z < ue - 1e-12) b.push_back(P(z)); } else for (size_t z = brk.size(); z-- > 0;) if (brk[z] < ur - 1e-12 && brk[z] > ue + 1e-12) b.push_back(P(brk[z])); } else if (!plane) { const int n = S0.type == ST::Sphere ? 2 * fineu : fineu * std::max(1, (int)std::ceil(std::fabs(ue - ur) / 1.3)); for (int z = 1; z < n; z++) b.push_back(P(ur) + (u[i] - P(ur)) * P(double(z) / n)); } b.push_back(u[i]);
        for (size_t s = 0; s + 1 < b.size(); s++) { P L = b[s + 1] - b[s]; if (plane) { for (double x : {0.5 - 0.5 / std::sqrt(3.), 0.5 + 0.5 / std::sqrt(3.)}) { integrand(b[s] + L * P(x), v[i], q); P w = L * P(0.5); for (int c = 0; c < 10; c++) I[c] += q[c] * w; } continue; }      /* a cubic along the line */
          if (fixed) { const bool keep = s + 2 < b.size(); std::vector<AlongU> here; auto &B = keep ? known_u[{val(b[s]), val(b[s + 1])}] : here; if (B.empty()) B.reserve(NG); if (B.empty()) for (int j = 0; j < NG; j++) B.emplace_back(S0, val(b[s]) + val(L) * G.x[j]);
            for (int j = 0; j < NG; j++) { Vec3<P> A[3][3], X, Su, Sv; row->derivs(B[j], A); S.lift(A, X, Su, Sv);
              moments(X, cross(Su, Sv), q); if (est) es[0][j] = val(q[0]), es[1][j] = val(q[4]) + val(q[5]) + val(q[6]); const P w = L * P(G.w[j]); for (int c = 0; c < 10; c++) I[c] += q[c] * w; }
            if (est) along_u(val(b[s]), val(b[s + 1]), std::fabs(val(L) * val(dv)) * G.w[i] * std::max(G.tail(es[0]) * size, G.tail(es[1]) * along)); continue; }
          if constexpr (std::is_same<P, double>::value) if (S0.type == ST::Sphere) { double XN[6][LANES], x[LANES], W[LANES] = {}, e[2][LANES]; for (int j = 0; j < LANES; j++) x[j] = b[s] + L * G.x[std::min(j, NG - 1)]; for (int j = 0; j < NG; j++) W[j] = L * G.w[j]; on_sphere(S, O, x, v[i], XN); moments_of(XN, dim, sign, W, I, e);
            if (est) est[1] += std::fabs(L * dv) * G.w[i] * std::max(G.tail(e[0]) * size, G.tail(e[1]) * along); continue; }
          for (int j = 0; j < NG; j++) { integrand(b[s] + L * P(G.x[j]), v[i], q); if (est) es[0][j] = val(q[0]), es[1][j] = val(q[4]) + val(q[5]) + val(q[6]); P w = L * P(G.w[j]); for (int c = 0; c < 10; c++) I[c] += q[c] * w; }
          if (est) est[1] += std::fabs(val(L) * val(dv)) * G.w[i] * std::max(G.tail(es[0]) * size, G.tail(es[1]) * along); }
        if (est) In[0][i] = val(I[0]), In[1][i] = val(I[4]) + val(I[5]) + val(I[6]), ea[0][i] = In[0][i] * val(dv), ea[1][i] = In[1][i] * val(dv);
        P w = dv * P(G.w[i] * (h.rev ? -1 : 1)); for (int c = 0; c < 10; c++) out[c] += I[c] * w;
        if (fixed && !std::is_same<P, double>::value) { const P mu = U[k][i] - u[i], mv = W[k][i] - v[i]; const P z = (mu * dv - mv * du) * P(G.w[i] * (h.rev ? -1 : 1)); if (varies(z) > 0) { Vec3<P> A[3][3], X, Su, Sv; row->derivs(AlongU(S0, val(u[i])), A); S.lift(A, X, Su, Sv); moments(X, cross(Su, Sv), q); for (int c = 0; c < 10; c++) out[c] += P(val(q[c])) * z; } } }
      if (est && !apex) { double vv[NG], iv, big[2] = {0, 0}; for (int i = 0; i < NG; i++) { vv[i] = val(v[i]); for (int c = 0; c < 2; c++) big[c] = std::max(big[c], std::fabs(In[c][i])); } G.tail(vv, &iv); const double z = std::max((G.tail(ea[0]) + iv * big[0]) * size, (G.tail(ea[1]) + iv * big[1]) * along); est[0] += z; if (ee) (*ee)[h.e] += z; if (pk) { auto &w = (*pk)[h.e]; w.resize(np, 0.0); w[k] += z; } } } }
  // sides of a NURBS patch that are one point (poles) belong to the outline in the chart
  auto between = [&](double from, double to) { std::vector<double> z{from}; if (to > from) { for (double k : brk) if (k > from + 1e-12 && k < to - 1e-12) z.push_back(k); } else for (size_t k = brk.size(); k-- > 0;) if (brk[k] < from - 1e-12 && brk[k] > to + 1e-12) z.push_back(brk[k]); z.push_back(to); return z; };
  auto strip = [&](double from, double to, double u0, double u1) {      // the integral between u0 and u1, over the way along v
    const double lo = std::min(from, to), hi = std::max(from, to); std::vector<double> pv{lo}; for (double k : rough(*S0.kv, S0.pv, 99)) if (k > lo + 1e-12 && k < hi - 1e-12) pv.push_back(k); pv.push_back(hi); pv = finer(pv, 2 * fine); const std::vector<double> z = between(u0, u1);
    for (size_t c = 0; c + 1 < pv.size(); c++) { double ea[2][NG] = {{0}}; const double H = pv[c + 1] - pv[c]; for (int y = 0; y < NG; y++) { const double v = pv[c] + H * G.x[y], w = H * G.w[y] * (to > from ? 1 : -1); Row<P> row(S, v, S.hasoff ? 2 : 1); for (size_t k = 0; k + 1 < z.size(); k++) for (int j = 0; j < NG; j++) { P q[10]; Vec3<P> A[3][3], X, Su, Sv; auto &B = known_u[{z[k], z[k + 1]}]; if (B.empty()) for (int t = 0; t < NG; t++) B.emplace_back(S0, z[k] + (z[k + 1] - z[k]) * G.x[t]); row.derivs(B[j], A); S.lift(A, X, Su, Sv); moments(X, cross(Su, Sv), q); if (est) { es[0][j] = val(q[0]), es[1][j] = val(q[4]) + val(q[5]) + val(q[6]); for (int e = 0; e < 2; e++) ea[e][y] += es[e][j] * (z[k + 1] - z[k]) * G.w[j]; } for (int e = 0; e < 10; e++) out[e] += q[e] * P(w * (z[k + 1] - z[k]) * G.w[j]); if (est && j == NG - 1) along_u(z[k], z[k + 1], std::fabs(w * (z[k + 1] - z[k])) * std::max(G.tail(es[0]) * size, G.tail(es[1]) * along)); } }
      if (est) est[0] += H * std::max(G.tail(ea[0]) * size, G.tail(ea[1]) * along); } };
  if (S0.type == ST::Nurbs) for (auto &l : loops) for (size_t i = 0; i < l.size(); i++) { const double ur = start[&l - &loops[0]];
    const HE &g = l[i], &n = l[(i + 1) % l.size()]; const V2 a = m.epoly_uv(si, g.e, g.rev).back(), b = m.epoly_uv(si, n.e, n.rev)[0]; std::vector<V2> q0; pole_corner(S0, a, b, q0); if (q0.empty() || std::fabs(b.v - a.v) < 1e-12) continue;
    strip(a.v, b.v, ur, a.u); }
  if (!own.empty()) for (auto &l : loops) { const double ur = start[&l - &loops[0]]; const size_t n = l.size(); size_t first = 0; auto of = [&](size_t i) { const auto it = own.find(l[i % n].e); return it == own.end() ? ur : it->second; }; while (first < n && of(first) == of(first + n - 1)) first++; if (first == n) first = 0;
    for (size_t i = first, k; i < first + n; i = k) { const double u = of(i); for (k = i + 1; k < first + n && of(k) == u;) k++; if (u == ur) continue; const double v0 = m.epoly_uv(si, l[i % n].e, l[i % n].rev)[0].v, v1 = m.epoly_uv(si, l[(k - 1) % n].e, l[(k - 1) % n].rev).back().v; if (std::fabs(v1 - v0) > 1e-12) strip(v0, v1, ur, u); } }
  // The ends of consecutive edges can move apart to first order where two edges end at one vertex by coincidence (two fillets that reach a sharp
  // edge at the same point). The faces move consistently there, but the outline has to be closed for the derivative.
  if constexpr (!std::is_same<P, double>::value) if (!fixed) for (auto &l : loops) for (size_t i = 0; i < l.size(); i++) { const double ur = start[&l - &loops[0]];
    const HE &a = l[i], &b = l[(i + 1) % l.size()]; const Vec3<P> A = E.edge(a.e, a.rev ? 0 : 1, true), B = E.edge(b.e, b.rev ? 1 : 0, true); if (varies(B.x - A.x) + varies(B.y - A.y) + varies(B.z - A.z) < 1e-9) continue;
    V2 g = project(S0, E.b0().edge(a.e, a.rev ? 0.02 : 0.98)); P u0, v0, u1, v1; Proj<P>::uv(S, S0, A, &g, u0, v0); g = {val(u0), val(v0)}; Proj<P>::uv(S, S0, B, &g, u1, v1); const double uu = val(u0), vv = val(v0); P du = u1 - u0, dv = v1 - v0; du = du - P(val(du)); dv = dv - P(val(dv)); P I[10], q[10]; for (auto &z : I) z = P(0.0);
    if (apex) { for (int j = 0; j < NG; j++) { integrand(P(uu * G.x[j]), P(vv * G.x[j]), q); for (int c = 0; c < 10; c++) I[c] += q[c] * P(G.x[j] * G.w[j]); } const P w = dv * P(uu) - du * P(vv); for (int c = 0; c < 10; c++) out[c] += I[c] * w; continue; }
    std::vector<double> z = between(ur, uu); if (brk.empty() && !plane) { z.pop_back(); for (int j = 1; j < 2 * fineu; j++) z.push_back(ur + (uu - ur) * 0.5 * j / fineu); z.push_back(uu); }
    for (size_t k = 0; k + 1 < z.size(); k++) for (int j = 0; j < NG; j++) { integrand(P(z[k] + (z[k + 1] - z[k]) * G.x[j]), P(vv), q); for (int c = 0; c < 10; c++) I[c] += q[c] * P((z[k + 1] - z[k]) * G.w[j]); }
    for (int c = 0; c < 10; c++) out[c] += I[c] * dv; } }
// The way along a straight edge is that between its corners: from points inside of it the rounding of large coordinates is several times larger.
template <class P> void edge_int(Cache<P> &C, Eval<P> &E, int e, const V3 &O, P *out, int fine) { const Gauss &G = gs(); const Vec3<P> about(O); const Nodes<P> &nd = nodes(C, E, e, fine); const Edge &q = E.m.E[e]; const bool straight = q.sag == 0 && q.poly.size() == 2; Vec3<P> way; if (straight) way = E.vertex(q.v1) - E.vertex(q.v0);
  for (size_t k = 0; k + 1 < nd.pn.size(); k++) { const Vec3<P> *X = &nd.X[k * NG]; for (int i = 0; i < NG; i++) { Vec3<P> d; if (straight) d = way * P(nd.pn[k + 1] - nd.pn[k]); else for (int j = 0; j < NG; j++) d += X[j] * P(G.D[i][j]); P w = norm(d) * P(G.w[i]); const Vec3<P> Y = X[i] - about; out[0] += w; for (int c = 0; c < 3; c++) { out[1 + c] += w * Y[c]; out[4 + c] += w * Y[c] * Y[c]; } out[7] += w * Y.x * Y.y; out[8] += w * Y.x * Y.z; out[9] += w * Y.y * Y.z; } } }
// Refinement per face (along its edges, along u) or edge: each direction is doubled until the integrals agree, on plain numbers;
// the derivatives use the result.
template <class F> std::array<int, 2> converge(F integrate, double L, int dim, int nd, double tol, double R, std::array<int, 2> k = {1, 1}, double floor = 1e-10) {
  const double far = dim == 3 ? R / L : 1; bool done[2] = {false, nd < 2}; double before[2] = {0, 0}; const double p0 = std::pow(L, dim); auto at = [&](std::array<int, 2> q) { std::array<double, 10> a; a.fill(0); integrate(q, a.data()); return a; }; auto a = at(k);
  while (!done[0] || !done[1]) { std::array<int, 2> next = k; std::array<double, 10> last = a; for (int d = 0; d < 2; d++) { if (done[d]) continue; auto q = k; q[d] *= 2; const auto b = at(q); double e = 0; for (int c = 0; c < 10; c++) e = std::max(e, std::fabs(a[c] - b[c]) / (p0 * (c == 0 ? 1 : c < 4 ? R : R * R)));
      if (e < 1e-13 * far) { done[d] = true; continue; } const bool again = before[d] > 0; if (e < floor && e > before[d] / 10 && k[d] > 2) done[d] = true;      // slow convergence: not worth more
      before[d] = e; next[d] *= 2; last = b; if ((again && e < tol) || next[d] >= 32) done[d] = true; }      // the error falls by orders of magnitude at each doubling, but two coarse rules can agree by chance
    const bool both = next[0] != k[0] && next[1] != k[1]; k = next; if (!done[0] || !done[1]) a = both ? at(k) : last; }
  return k; }
// Moments are integrated about a point near the body, else the digits of a body far from the origin are lost in the products: an error of an area counts with the cube
// of the distance. The origin serves for all bodies around it, so that solids measured alone and together share the integrals of their faces; else a point close
// to the centre, on a grid.
V3 near_point(const BBox &b) {
  const double D = b.diag(); if (!(D > 0) || !std::isfinite(D)) return V3(0, 0, 0); const V3 C = (b.lo + b.hi) * 0.5; if (norm(C) <= 4 * D) return V3(0, 0, 0);
  const double g = 0.5 * std::exp2(std::ceil(std::log2(D))); return V3(std::round(C.x / g) * g, std::round(C.y / g) * g, std::round(C.z / g) * g); }
const Model::Integral &known(const Model &m, int i, int dim, double L, const V3 &O, Cache<double> &C) {      // dim: 1 edge, 2 area, 3 volume (outward = chart normal)
  auto &K = m.fint[dim - 1]; auto it = K.find(i); if (it != K.end() && L >= 0.5 * it->second.L && norm(it->second.O - O) == 0) return it->second;      // the accuracy asked for is relative to the size of the body
  C.keep = true; Eval<double> &E = m.ev(); Model::Integral r; r.fine = {1, 1}; r.L = L; r.O = O;
  // Rounding: the moments are about O, and a volume is the sum of the cones from it, so a body at the distance R from it cannot be better than that allows.
  const BBox box = dim == 1 ? m.E[i].box : m.fbox(i); double R = L; for (int c = 0; c < 3; c++) R = std::max({R, std::fabs(box.lo[c] - O[c]), std::fabs(box.hi[c] - O[c])}); const double limit = 1e-14 * (dim == 3 ? R / L : 1); Model::Integral best; double low = 1e300;
  if (dim == 1) r.fine = converge([&](const std::array<int, 2> &k, double *o) { edge_int(C, E, i, O, o, k[0]); }, L, 1, 1, 1e-12, R);
  else if (!plain(m, i)) { const ST t = m.surfs[m.F[i].surf].type; const int nd = t != ST::Plane && t != ST::Apex ? 2 : 1;
    const long lost = points_lost(); const auto astray = [&] { return points_lost() - lost > 200; };      // a damaged face: no rule converges, and every point is a long search
    // first by the estimates of single passes; comparisons only where they do not become small
    // Along u of a spline face only the panels with a large error are halved: a nose of an aerofoil needs many small ones, the rest none.
    if (t != ST::Apex && E.surf(m.F[i].surf).spine.empty()) for (int pass = 0; pass < 40 && !astray(); pass++) { std::map<double, double> pe; std::map<int, double> ee; double e[2] = {L, R}; r.q.fill(0); face_int(C, E, i, 1, dim, O, r.q.data(), r.fine[0], r.fine[1], e, &r.ub, &pe, nullptr, &r.once, &ee); if (nd < 2) e[1] = 0; if (e[0] < limit && e[1] < limit) return K[i] = r;
      if ((e[0] >= limit && r.fine[0] >= 8) || (e[1] >= limit && (r.fine[1] >= 8 || r.ub.size() > 2000))) break;
      if (e[0] >= limit) { for (auto &q : ee) if (q.second <= 0.5 * limit / ee.size()) r.once.emplace(q.first, r.fine[0]); else r.once.erase(q.first); if (r.once.size() == ee.size()) r.once.clear(); r.fine[0] *= 2; }      /* only the edges with a large error are halved */ if (e[1] < limit) continue; if (t != ST::Nurbs) { r.fine[1] *= 2; continue; }
      const auto &S = E.surf(m.F[i].surf); const std::vector<double> old = r.ub.empty() ? rough(*S.ku, S.pu, 99) : r.ub; r.ub.clear(); for (size_t k = 0; k < old.size(); k++) { r.ub.push_back(old[k]); auto it = pe.find(old[k]); if (k + 1 < old.size() && it != pe.end() && it->second > 0.5 * limit / pe.size()) r.ub.push_back(0.5 * (old[k] + old[k + 1])); } }
    if (astray()) { r.once.clear(); r.ub.clear(); r.fine = {1, 1}; r.q.fill(0); face_int(C, E, i, 1, dim, O, r.q.data(), 1, 1); return K[i] = r; }
    // The normal of a twisted patch can nearly vanish at a point; the length of it is as sharp there as the tip of a cone. Halving all panels gains little then (areas were wrong by up to 1e-4): only those with a large error are halved, on both sides.
    if (t == ST::Nurbs && E.surf(m.F[i].surf).spine.empty()) { const double want = std::max(limit, 1e-11); Model::Integral a = r; a.once.clear(); a.fine = {8, 1}; for (auto &l : m.F[i].loops) for (auto &h : l) a.cut[h.e] = nodes(C, E, h.e, 1, m.F[i].surf).pn;
      for (int pass = 0, idle = 0; pass < 60 && idle < 4 && !astray(); pass++) { std::map<double, double> pe; Cuts pk; double e[2] = {L, R}; a.q.fill(0); face_int(C, E, i, 1, dim, O, a.q.data(), 8, 1, e, &a.ub, &pe, nullptr, nullptr, nullptr, &a.cut, &pk); const double now = std::max(e[0], e[1]); idle = now < 0.5 * low ? 0 : idle + 1; if (now < low) low = now, best = a; if (now < want) return K[i] = a;
        size_t n = 0; for (auto &q : pk) n += q.second.size();
        if (n * std::max<size_t>(a.ub.size(), 4) > 20000) break;      /* some two million points */
        if (e[0] >= want) for (auto &q : pk) { auto &c = a.cut[q.first]; std::vector<double> w; q.second.resize(c.size(), 0.0); for (size_t k = 0; k < c.size(); k++) { w.push_back(c[k]); if (k + 1 < c.size() && q.second[k] > 0.5 * want / n) w.push_back(0.5 * (c[k] + c[k + 1])); } c = w; }
        if (e[1] >= want) { const auto &S = E.surf(m.F[i].surf); const std::vector<double> old = a.ub.empty() ? rough(*S.ku, S.pu, 99) : a.ub; a.ub.clear(); for (size_t k = 0; k < old.size(); k++) { a.ub.push_back(old[k]); auto it = pe.find(old[k]); if (k + 1 < old.size() && it != pe.end() && it->second > 0.5 * want / pe.size()) a.ub.push_back(0.5 * (old[k] + old[k + 1])); } } }
      if (low < 1e-10 || low > 1e-6) return K[i] = best; }      // nor would halving all of them help where this fails by so much, as at an outline that crosses itself in a damaged file: it took 5 s
    r.once.clear(); r.fine = converge([&](const std::array<int, 2> &k, double *o) { face_int(C, E, i, 1, dim, O, o, k[0], k[1], nullptr, &r.ub); }, L, dim, nd, 1e-11, R, {1, 1}, E.surf(m.F[i].surf).spine.empty() ? 1e-10 : 3e-9); }      // the chart of a folded pipe is singular at the tips of the fold: its outline is known less well there
  r.q.fill(0); if (low < 1e300) { double e[2] = {L, R}; face_int(C, E, i, 1, dim, O, r.q.data(), r.fine[0], r.fine[1], e, &r.ub); return K[i] = low < std::max(e[0], e[1]) ? best : r; }
  if (dim == 1) edge_int(C, E, i, O, r.q.data(), r.fine[0]); else face_int(C, E, i, 1, dim, O, r.q.data(), r.fine[0], r.fine[1], nullptr, &r.ub, nullptr, nullptr, &r.once);
  return K[i] = r; }
// Which blocks of parameters a face or an edge depends on: one bit for each block, from the expressions of its surface, curves and vertices. With more than 64 blocks some share a bit
struct Blocks {
  const Model &m; std::vector<uint64_t> node; std::unordered_map<int, uint64_t> s, c, e, f;
  Blocks(const Model &m_) : m(m_), node(m_.g.n.size(), 0) {
    const Graph &g = m.g; for (size_t k = 0; k < g.params.size(); k++) node[g.params[k]] |= uint64_t(1) << (k / NP % 64);
    for (size_t i = 0; i < node.size(); i++) { const auto &q = g.n[i]; if (q.op == Op::Sum) g.terms(q, [&](int j, double) { node[i] |= node[j]; }); else if (q.op == Op::VCoord) node[i] |= vertex(q.a); else if (q.op == Op::ECoord) node[i] |= edge(q.a); else if (q.op != Op::Const && q.op != Op::Param) { if (q.a >= 0) node[i] |= node[q.a]; if (q.b >= 0) node[i] |= node[q.b]; } } }
  struct Read { const std::vector<uint64_t> &node; uint64_t &r; double operator()(const Expr &e) const { if (e.g) r |= node[e.i]; return e.c; } V3 operator()(const E3 &e) const { return {(*this)(e.x), (*this)(e.y), (*this)(e.z)}; } };
  uint64_t surf(int i) { const auto q = s.emplace(i, 0); if (q.second) m.surfs[i].map(Read{node, q.first->second}); return q.first->second; }
  uint64_t curve(int i) { const auto q = c.emplace(i, 0); if (q.second) m.curves[i].map(Read{node, q.first->second}); return q.first->second; }
  uint64_t edge(int i) { const auto it = e.find(i); if (it != e.end()) return it->second; const Edge &q = m.E[i]; uint64_t r = q.curve >= 0 ? curve(q.curve) : surf(q.s1) | surf(q.s2);
    for (int v : {q.v0, q.v1}) if (v >= 0) r |= vertex(v); return e[i] = r; }
  uint64_t vertex(int v) { const Vertex &x = m.V[v]; uint64_t r = 0; if (x.pt >= 0) Read{node, r}(m.points[x.pt]); for (int k : x.curves) r |= curve(k); for (int k : x.surfs) r |= surf(k); return r; }
  uint64_t face(int i) { const auto it = f.find(i); if (it != f.end()) return it->second; uint64_t r = surf(m.F[i].surf); for (auto &l : m.F[i].loops) for (auto &h : l) r |= edge(h.e); return f[i] = r; }
};
// What moves with one block of parameters. On a surface that stays only the outlines that move give a derivative.
struct Moving {
  Blocks &b; uint64_t bit; bool operator()(int i, int dim) { return ((dim == 1 ? b.edge(i) : b.face(i)) & bit) != 0; }
  std::vector<const std::vector<HE> *> loops(int f) { std::vector<const std::vector<HE> *> r; const Face &F = b.m.F[f]; const bool all = b.surf(F.surf) & bit; for (auto &l : F.loops) if (all || std::any_of(l.begin(), l.end(), [&](const HE &h) { return b.edge(h.e) & bit; })) r.push_back(&l); return r; }
};
// Integral of a face of which only some outlines move: value from the plain numbers, derivative from these outlines
template <class P> void face_part(Cache<P> &C, Eval<P> &E, int f, int sign, int dim, const V3 &O, P *out, const Model::Integral &k, const std::vector<const std::vector<HE> *> &loops) {
  if (loops.size() == E.m.F[f].loops.size()) { face_int(C, E, f, sign, dim, O, out, k.fine[0], k.fine[1], nullptr, &k.ub, nullptr, nullptr, &k.once, nullptr, &k.cut); return; }
  std::array<P, 10> t; t.fill(P(0.0)); for (auto *l : loops) face_int(C, E, f, sign, dim, O, t.data(), k.fine[0], k.fine[1], nullptr, &k.ub, nullptr, l, &k.once, nullptr, &k.cut); for (int c = 0; c < 10; c++) out[c] += t[c] + P(sign * k.q[c] - val(t[c])); }
// Many faces on several threads. An evaluation remembers where it searched last, so its results depend in the last digit on what was asked before: the work is divided into the same
// blocks for any number of threads, each block starts with an evaluation of its own, and the sums are added in the order of the blocks.
template <class P> struct Own { Eval<double> base; Eval<P> E; Own(Eval<P> &from) : base(from.m, {}, nullptr, Eval<double>::Needed()), E(from.m, from.x.lazy->pv, &base, typename Eval<P>::Needed()) { base.x.lazy.reset(); static_cast<std::vector<double> &>(base.x) = from.b0().x; base.now = true; } };
template <class P> void in_blocks(Eval<P> &E, const std::vector<std::pair<int, int>> &faces, int dim, double L, const V3 &O, Cache<double> &C0, P *q, Moving *moves) {
  const Model &m = E.m; std::vector<const Model::Integral *> k; std::vector<std::vector<const std::vector<HE> *>> part; Cache<P> common; std::vector<std::pair<const std::array<int, 3>, Nodes<P>> *> todo; std::vector<size_t> from{0}; size_t n = 0;
  for (size_t i = 0; i < faces.size(); i++) { const Face &f = m.F[faces[i].first]; k.push_back(&known(m, faces[i].first, dim, L, O, C0)); m.fbox(faces[i].first);      // everything that the model keeps is there before the threads start
    if (moves) part.push_back(moves->loops(faces[i].first)); else { part.emplace_back(); for (auto &l : f.loops) part[i].push_back(&l); }
    for (auto *l : part[i]) for (auto &h : *l) { const auto less = k[i]->once.find(h.e); const int fine = less == k[i]->once.end() ? k[i]->fine[0] : less->second; m.epoly_uv(f.surf, h.e); if (m.E[h.e].curve < 0) for (int s : {m.E[h.e].s1, m.E[h.e].s2}) if (m.surfs[s].type == ST::Nurbs) panels(m, h.e); if (m.surfs[f.surf].type == ST::Nurbs) nodes(C0, E.b0(), h.e, fine, f.surf); const auto r = common.insert({{h.e, fine, -1}, Nodes<P>()}); if (r.second) todo.push_back(&*r.first); n++; } if (n >= 512) n = 0, from.push_back(i + 1); }
  if (from.back() != faces.size()) from.push_back(faces.size()); m.ev(); const size_t step = 512;
  parallel((todo.size() + step - 1) / step, [&](size_t b) { Own<P> o(E); Cache<P> C; for (size_t i = b * step; i < std::min(todo.size(), (b + 1) * step); i++) todo[i]->second = nodes(C, o.E, todo[i]->first[0], todo[i]->first[1]); });
  std::vector<std::array<P, 10>> sum(from.size() - 1);
  parallel(sum.size(), [&](size_t b) { Own<P> o(E); Cache<P> C; C.common = &common; std::array<P, 10> r; r.fill(P(0.0)); for (size_t i = from[b]; i < from[b + 1]; i++) face_part(C, o.E, faces[i].first, faces[i].second, dim, O, r.data(), *k[i], part[i]); sum[b] = r; });
  for (auto &r : sum) for (int c = 0; c < 10; c++) q[c] += r[c]; }
// moves: tells which faces (edges, if dim is 1) depend on the parameters of E; the others are constants
template <class P> std::array<P, 10> all(Eval<P> &E, const Body &b, int dim, const V3 &A, Moving *moves = nullptr) {
  std::array<P, 10> q; q.fill(P(0.0)); std::vector<int> f, e, v; collect(E.m, b, f, e, v); const Model &m = E.m; const BBox box = m.bbox(b); const double L = box.diag(); const V3 O = near_point(box), T = O - A; static thread_local Cache<double> C0; C0.clear(); Cache<P> C;
  auto add = [&](int i, int sign) { const auto &k = known(m, i, dim, L, O, C0); if (std::is_same<P, double>::value || (moves && !(*moves)(i, dim))) { for (int c = 0; c < 10; c++) q[c] += P(sign * k.q[c]); } else if (dim == 1) edge_int(C, E, i, O, q.data(), k.fine[0]); else if (moves) face_part(C, E, i, sign, dim, O, q.data(), k, moves->loops(i)); else face_int(C, E, i, sign, dim, O, q.data(), k.fine[0], k.fine[1], nullptr, &k.ub, nullptr, nullptr, &k.once, nullptr, &k.cut); };
  std::vector<std::pair<int, int>> use, many; if (dim == 3) { for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) use.push_back({u.f, u.sign}); } else for (int i : dim == 2 ? f : e) use.push_back({i, 1});
  if (!std::is_same<P, double>::value && dim > 1 && f.size() > 128) for (auto &u : use) if (!moves || (*moves)(u.first, dim)) many.push_back(u);
  if (many.size() > 128) { if constexpr (!std::is_same<P, double>::value) { in_blocks(E, many, dim, L, O, C0, q.data(), moves); if (moves) for (auto &u : use) if (!(*moves)(u.first, dim)) add(u.first, u.second); } }
  else for (auto &u : use) add(u.first, u.second);
  if constexpr (std::is_same<P, double>::value) if (dim == 3) {      // the triangulated faces enclose the same volume up to their distance from the surfaces
    double w = 0, room = 0; if (b.solids.empty()) return q; const V3 Q = m.E[m.F[b.solids[0].shells[0][0].f].loops[0][0].e].poly[0]; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) { double A = 0; w += u.sign * m.cone6(u.f, Q, &A) / 6; double sag = m.fdev(u.f); for (auto &l : m.F[u.f].loops) for (auto &h : l) sag = std::max(sag, m.E[h.e].sag); room += 1.5 * A * (sag + m.tol * L); }      /* vertices can be beside a face by the tolerance */
    if (!(std::fabs(w - q[0]) <= room + 1e-6 * std::fabs(w) + 1e-9 * L * L * L)) throw std::runtime_error("the volume integral (" + std::to_string(q[0]) + ") disagrees with the triangulated faces (" + std::to_string(w) + "): a face is not described consistently"); }
  static const int at[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}}; for (int k = 0; k < 6; k++) { const int i = at[k][0], j = at[k][1]; q[4 + k] += q[1 + j] * P(T[i]) + q[1 + i] * P(T[j]) + q[0] * P(T[i] * T[j]); }
  if (val(q[0]) != 0) for (int k = 1; k < 4; k++) q[k] = q[k] / q[0] + P(O[k - 1]);
  return q; }
}  // namespace
Props props(Model &m, const Body &b, int dim, const V3 &about, bool derivatives) {
  Props R; auto a = all<double>(m.ev(), b, dim, about); R.v.assign(a.begin(), a.end()); auto p0 = m.pvals(); int np = (int)p0.size(); R.d.assign(10, std::vector<double>(np, 0)); if (!derivatives) return R;
  std::unique_ptr<Blocks> B; if (np > NP) B.reset(new Blocks(m));
  for (int c = 0; c < np; c += NP) {
    std::vector<D8> pv(p0.begin(), p0.end()); for (int k = c; k < std::min(np, c + NP); k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed()); std::unique_ptr<Moving> M; if (B) M.reset(new Moving{*B, uint64_t(1) << (c / NP % 64)}); auto q = all<D8>(E, b, dim, about, M.get()); for (int i = 0; i < 10; i++) for (int k = c; k < std::min(np, c + NP); k++) R.d[i][k] = q[i].d[k - c]; }
  return R; }
double shell_volume(Model &m, const std::vector<FaceUse> &sh) { double v = 0; Cache<double> C; BBox b; for (auto &u : sh) b.add(m.fbox(u.f)); const V3 O = near_point(b); for (auto &u : sh) v += u.sign * known(m, u.f, 3, b.diag(), O, C).q[0]; return v; }      // kept for the measures that follow
}  // namespace sc
