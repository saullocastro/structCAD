#include "geom.hpp"
// Functions with a second version for processors with 256 bit registers, chosen when the program starts. The results are the same to the last bit: no fused operations.
#if defined(__x86_64__) && defined(__gnu_linux__) && !defined(__clang__)
#define SC_WIDE __attribute__((target_clones("avx", "default")))
#else
#define SC_WIDE
#endif
namespace sc {
SumWork &sum_work() { thread_local SumWork w; return w; }
typedef Patches::Q4 Q4;
typedef double D4 __attribute__((vector_size(32), aligned(8), may_alias));
#define SC_IN static inline __attribute__((always_inline))
// Bernstein polynomials of degree p and their derivatives up to order o <= 2 with respect to the parameter, whose span has the length 1 / h; t and q: distances from its ends times h
SC_IN void bernstein(const int p, const double h, const double t, const double q, const int o, double (*N)[16]) {
  double B[16]; B[0] = 1;
  #pragma GCC unroll 8
  for (int k = 1; k <= p; k++) {
    if (o >= 2 && k == p - 1) { const double f = p * (p - 1) * h * h;
      #pragma GCC unroll 9
      for (int j = 0; j <= p; j++) N[2][j] = f * ((j >= 2 ? B[j - 2] : 0) - 2 * (j >= 1 && j <= p - 1 ? B[j - 1] : 0) + (j <= p - 2 ? B[j] : 0)); }
    if (o >= 1 && k == p) { const double f = p * h;
      #pragma GCC unroll 9
      for (int j = 0; j <= p; j++) N[1][j] = f * ((j ? B[j - 1] : 0) - (j < p ? B[j] : 0)); }
    double s = 0;
    #pragma GCC unroll 8
    for (int j = 0; j < k; j++) { const double x = B[j]; B[j] = s + q * x; s = t * x; }
    B[k] = s; }
  if (o >= 2 && p < 2) for (int j = 0; j <= p; j++) N[2][j] = 0;
  for (int j = 0; j <= p; j++) N[0][j] = B[j]; }
template <int o> SC_IN void bernstein(int p, const double *g, double (*N)[16]) {      // the common degrees with loops of a fixed length
  switch (p) { case 1: return bernstein(1, g[0], g[1], g[2], o, N); case 2: return bernstein(2, g[0], g[1], g[2], o, N); case 3: return bernstein(3, g[0], g[1], g[2], o, N); case 5: return bernstein(5, g[0], g[1], g[2], o, N); default: return bernstein(p, g[0], g[1], g[2], o, N); } }
template <int o> SC_IN void patch_sum(const double *c, const int pu, const int m, const double (*N)[16], const double (*M)[16], Q4 (*R)[3]) {
  const Q4 zero = {0, 0, 0, 0}; Q4 R00 = zero, R01 = zero, R10 = zero, R02 = zero, R11 = zero, R20 = zero;
  for (int i = 0; i <= pu; i++) { Q4 r0 = zero, r1 = zero, r2 = zero;
    #pragma GCC unroll 6
    for (int j = 0; j < m; j++) { const double *q = c + 4 * j; const Q4 x = {q[0], q[1], q[2], q[3]}; r0 += x * M[0][j]; if (o > 0) r1 += x * M[1][j]; if (o > 1) r2 += x * M[2][j]; }
    c += 4 * m; R00 += r0 * N[0][i]; if (o > 0) R01 += r1 * N[0][i], R10 += r0 * N[1][i]; if (o > 1) R02 += r2 * N[0][i], R11 += r1 * N[1][i], R20 += r0 * N[2][i]; }
  R[0][0] = R00; if (o > 0) R[0][1] = R01, R[1][0] = R10; if (o > 1) R[0][2] = R02, R[1][1] = R11, R[2][0] = R20; }
template <int o> SC_IN void patch_point(const double *c, int pu, int pv, const double *gu, const double *gv, bool rational, V3 (*A)[3]) {      // a function for every order keeps the sums in registers
  double N[3][16], M[3][16]; bernstein<o>(pu, gu, N); bernstein<o>(pv, gv, M);
  Q4 R[3][3]; switch (pv) { case 1: patch_sum<o>(c, pu, 2, N, M, R); break; case 2: patch_sum<o>(c, pu, 3, N, M, R); break; case 3: patch_sum<o>(c, pu, 4, N, M, R); break; case 5: patch_sum<o>(c, pu, 6, N, M, R); break; default: patch_sum<o>(c, pu, pv + 1, N, M, R); }
  auto set = [&](int k, int l, const Q4 &q) { A[k][l].x = q[0]; A[k][l].y = q[1]; A[k][l].z = q[2]; };
  if (rational) {                                            // quotient rule
    const double g = 1 / R[0][0][3]; const Q4 Y = R[0][0] * g; set(0, 0, Y); if (o < 1) return; const double wu = R[1][0][3], wv = R[0][1][3]; const Q4 Yu = (R[1][0] - Y * wu) * g, Yv = (R[0][1] - Y * wv) * g; set(1, 0, Yu); set(0, 1, Yv); if (o < 2) return;
    set(2, 0, (R[2][0] - Yu * (2 * wu) - Y * R[2][0][3]) * g); set(1, 1, (R[1][1] - Yu * wv - Yv * wu - Y * R[1][1][3]) * g); set(0, 2, (R[0][2] - Yv * (2 * wv) - Y * R[0][2][3]) * g); return; }
  set(0, 0, R[0][0]); if (o < 1) return; set(1, 0, R[1][0]); set(0, 1, R[0][1]); if (o < 2) return; set(2, 0, R[2][0]); set(1, 1, R[1][1]); set(0, 2, R[0][2]); }
SC_WIDE void patch_point(const double *c, int pu, int pv, int o, const double *gu, const double *gv, bool rational, V3 (*A)[3]) { if (o == 0) patch_point<0>(c, pu, pv, gu, gv, rational, A); else if (o == 1) patch_point<1>(c, pu, pv, gu, gv, rational, A); else patch_point<2>(c, pu, pv, gu, gv, rational, A); }
void Patches::Dir::basis(int i, double u, int o, double (*N)[16]) const { const double h = 1 / (b[i] - a[i]); bernstein(p, h, (u - a[i]) * h, (b[i] - u) * h, o, N); }
void Patches::eval(int i, double u, int j, double v, int o, bool rational, V3 (*A)[3]) const {
  const double h = 1 / (U.b[i] - U.a[i]), g = 1 / (V.b[j] - V.a[j]), gu[3] = {h, (u - U.a[i]) * h, (U.b[i] - u) * h}, gv[3] = {g, (v - V.a[j]) * g, (V.b[j] - v) * g}; patch_point(net[i * V.a.size() + j].data(), U.p, V.p, o, gu, gv, rational, A); }
template <int P> static inline void known_fixed(const double *k, const double *d, int p, double u, double *N) {      // basis_fixed() with the reciprocals d
  if (P) p = P; double T[16]; N[0] = 1;
  #pragma GCC unroll 8
  for (int j = 1; j <= p; j++) { double q = 0;
    #pragma GCC unroll 8
    for (int i = 0; i < j; i++) T[i] = N[i] * d[i];
    #pragma GCC unroll 8
    for (int i = 0; i < j; i++) { N[i] = q + (k[i + 1] - u) * T[i]; q = (u - k[1 - j + i]) * T[i]; }
    N[j] = q; d += j; } }
void basis_known(const Knots &K, int p, int s, double u, double *N, std::shared_ptr<Spans> &S) {
  const int m = p * (p + 1) / 2; if (!S || S->k != K || S->p != p) { S = std::make_shared<Spans>(); S->k = K; S->p = p; S->r.reset(new double[K->size() * m]); S->have.assign(K->size(), 0); }
  const double *k = K->data() + s; double *d = S->r.get() + s * m; if (!S->have[s]) { S->have[s] = 1; double *q = d; for (int j = 1; j <= p; j++) for (int i = 0; i < j; i++) *q++ = 1.0 / (k[i + 1] - k[1 - j + i]); }
  switch (p) { case 1: return known_fixed<1>(k, d, p, u, N); case 2: return known_fixed<2>(k, d, p, u, N); case 3: return known_fixed<3>(k, d, p, u, N); case 5: return known_fixed<5>(k, d, p, u, N); case 7: return known_fixed<7>(k, d, p, u, N); case 9: return known_fixed<9>(k, d, p, u, N); default: return known_fixed<0>(k, d, p, u, N); } }
static double near_period(double u, double mid) { return u - 2 * PI * std::round((u - mid) / (2 * PI)); }

static double curve_newton(const Curve<double> &c, const V3 &X, double t, double lo, double hi) {
  using J = Jet<Jet<double, 1>, 1>;
  for (int it = 0; it < 60; it++) {
    J q; q.v = Jet<double, 1>(t, 0); q.d[0] = Jet<double, 1>(1.0); auto r = c.eval<J>(q);
    V3 x(r.x.v.v, r.y.v.v, r.z.v.v), d(r.x.d[0].v, r.y.d[0].v, r.z.d[0].v), dd(r.x.d[0].d[0], r.y.d[0].d[0], r.z.d[0].d[0]);
    V3 e = x - X; double g = dot(e, d), h = dot(d, d) + dot(e, dd); if (h <= 0.1 * dot(d, d)) h = dot(d, d); if (h == 0) break;
    double s = -g / h, tn = std::min(hi, std::max(lo, t + s)); double f0 = dot(e, e);
    for (int k = 0; k < 12; k++) { V3 en = c.eval<double>(tn) - X; if (dot(en, en) <= f0 * (1 + 1e-14) + 1e-300) break; tn = t + 0.5 * (tn - t); }
    double dt = tn - t; t = tn; if (std::fabs(dt) <= 1e-15 * (std::fabs(t) + hi - lo)) break; }
  return t; }

double project(const Curve<double> &c, const V3 &X, const double *guess) {
  if (c.type == CT::Line) return dot(X - c.o, c.ex) / dot(c.ex, c.ex);
  if (c.type == CT::Ellipse) {
    V3 r = X - c.o; double mid = guess ? *guess : 0.5 * (c.t0 + c.t1), t = std::atan2(dot(r, c.ey) / c.b, dot(r, c.ex) / c.a);
    t = near_period(t, mid); return c.a == c.b ? t : curve_newton(c, X, t, t - PI, t + PI); }
  const auto &K = *c.k; double lo = K[c.p], hi = K[c.cp.size()];
  std::vector<std::pair<double, double>> cand;
  if (guess) cand.push_back({0, *guess});
  // An end of the curve, as in files: nothing is nearer. At a closed curve the search decides which end it is.
  else if (const V3 a = c.eval<double>(lo) - X, b = c.eval<double>(hi) - X; std::min(dot(a, a), dot(b, b)) < 1e-26 * dot(b - a, b - a)) cand.push_back({0, dot(a, a) < dot(b, b) ? lo : hi});
  else { int n = 6 * (int)c.cp.size() + 2; std::vector<double> d(n + 1);
    for (int i = 0; i <= n; i++) { V3 e = c.eval<double>(lo + (hi - lo) * i / n) - X; d[i] = dot(e, e); }
    for (int i = 0; i <= n; i++) if ((i == 0 || d[i] <= d[i - 1]) && (i == n || d[i] <= d[i + 1])) cand.push_back({d[i], lo + (hi - lo) * i / n});
    std::sort(cand.begin(), cand.end()); if (cand.size() > 3) cand.resize(3); }
  double best = 1e300, tb = lo;
  for (auto &q : cand) { double t = curve_newton(c, X, q.second, lo, hi); V3 e = c.eval<double>(t) - X; if (dot(e, e) < best) { best = dot(e, e); tb = t; } }
  return tb; }

// foot point on a NURBS surface; an offset has the same normals as its base, hence the same chart coordinates: the base is used for both
static V2 surf_newton1(const Surf<double> &s, const V3 &X, V2 c, double lo_u, double hi_u, double lo_v, double hi_v) {
  for (int it = 0; it < 60; it++) {
    V3 d[3][3]; s.derivs(c.u, c.v, 2, d); const V3 &x = d[0][0], &a = d[1][0], &b = d[0][1], &uu = d[2][0], &uv = d[1][1], &vv = d[0][2];
    V3 e = x - X; double g0 = dot(e, a), g1 = dot(e, b), aa = dot(a, a), ab = dot(a, b), bb = dot(b, b);
    double h00 = aa + dot(e, uu), h01 = ab + dot(e, uv), h11 = bb + dot(e, vv), D = h00 * h11 - h01 * h01;
    const bool sure = h00 > 0 && D > 1e-3 * aa * bb; if (!(h00 > 0 && D > 1e-6 * aa * bb)) { h00 = aa; h01 = ab; h11 = bb; D = aa * bb - ab * ab; if (!(D > 1e-20 * aa * bb)) { h00 += 1e-6 * aa + 1e-30; h11 += 1e-6 * bb + 1e-30; D = h00 * h11 - h01 * h01; } }
    // active bounds
    bool fu = (c.u <= lo_u && g0 > 0) || (c.u >= hi_u && g0 < 0), fv = (c.v <= lo_v && g1 > 0) || (c.v >= hi_v && g1 < 0);
    { const double la = std::sqrt(aa) * (hi_u - lo_u), lb = std::sqrt(bb) * (hi_v - lo_v); if (la < 1e-11 * lb) fu = true; else if (lb < 1e-11 * la) fv = true; }      // at a pole one direction means nothing: rounding must not move it
    double du = fu ? 0 : fv ? -g0 / h00 : -(g0 * h11 - g1 * h01) / D, dv = fv ? 0 : fu ? -g1 / h11 : -(g1 * h00 - g0 * h01) / D;
    V2 n{std::min(hi_u, std::max(lo_u, c.u + du)), std::min(hi_v, std::max(lo_v, c.v + dv))}; double f0 = dot(e, e);
    const double rel = std::max(std::fabs(n.u - c.u) / (hi_u - lo_u), std::fabs(n.v - c.v) / (hi_v - lo_v)); if (sure && rel < 1e-9) { c = n; break; }      // the error after a Newton step is of the order of its square
    for (int k = 0; k < 12 && !(sure && rel < 1e-5); k++) { V3 z[3][3]; s.derivs(n.u, n.v, 0, z); V3 en = z[0][0] - X; if (dot(en, en) <= f0 * (1 + 1e-14) + 1e-300) break; n = c + (n - c) * 0.5; }
    V2 st = n - c; c = n;
    if (std::fabs(st.u) <= 1e-15 * (hi_u - lo_u + std::fabs(c.u)) && std::fabs(st.v) <= 1e-15 * (hi_v - lo_v + std::fabs(c.v))) break; }
  return c; }

// At a pole (a side of the patch that is one point) the search has no direction along that side and can stop although the surface comes closer
// elsewhere: it starts again along the most promising line that leaves the pole.
static V2 surf_newton(const Surf<double> &s, const V3 &X, V2 c, double lo_u, double hi_u, double lo_v, double hi_v) {
  c = surf_newton1(s, X, c, lo_u, hi_u, lo_v, hi_v); const double L[2] = {hi_u - lo_u, hi_v - lo_v};
  for (int side = 0; side < 4; side++) { const int k = side / 2; const double edge = side == 0 ? lo_u : side == 1 ? hi_u : side == 2 ? lo_v : hi_v; if ((k ? c.v : c.u) != edge) continue; V3 d[3][3]; s.derivs(c.u, c.v, 1, d); const V3 e = X - d[0][0]; if (norm(d[k][1 - k]) * L[1 - k] > 1e-8 * norm(d[1 - k][k]) * L[k] || norm(e) < 1e-11 * norm(d[1 - k][k]) * L[k]) continue;
    const double sg = side % 2 ? -1 : 1; double best = 1e-9 * norm(e); V2 g = c; for (int i = 0; i <= 24; i++) { const double w = (k ? lo_u : lo_v) + L[1 - k] * i / 24; V3 z[3][3]; const V2 q = k ? V2{w, edge} : V2{edge, w}; s.derivs(q.u, q.v, 1, z); const V3 t = z[1 - k][k] * sg; const double a = dot(e, t) / std::max(norm(t), 1e-300); if (a > best) { best = a; const double st = std::min(0.25 * L[k], a / norm(t)); g = q; (k ? g.v : g.u) += sg * st; } }
    if (g.u == c.u && g.v == c.v) continue; const V2 n = surf_newton1(s, X, g, lo_u, hi_u, lo_v, hi_v); if (norm(s.eval<double>(n.u, n.v) - X) < norm(s.eval<double>(c.u, c.v) - X)) return n; }
  return c; }

SC_WIDE static void row_sums(Row<double> &R, const AlongU &b, Row<double>::Quad (*S)[3]) {
  typedef Row<double>::Quad Quad;const auto &f = R.f; const int o = R.o, q = R.q; const auto &M = R.M; auto &r = R.r; auto &have = R.have; const bool rat = !f.w.empty(); for (int i = 0; i <= f.pu; i++) { bool any = false; for (int k = 0; k <= o; k++) any |= b.N[k][i] != 0; if (!any) continue; /* at an end of the net only the outer columns count */ const int c = b.s - f.pu + i; Quad *y = &r[3 * (size_t)c];
      if (!have[c]) { have[c] = 1; for (int j = 0; j <= f.pv; j++) { bool use = false; for (int l = 0; l <= o; l++) use |= M[l][j] != 0; if (!use) continue; const int id = c * f.nv + q - f.pv + j; const V3 &X = f.cp[id]; const double g = rat ? f.w[id] : 1, m = M[0][j]; const Quad h = {X.x * g, X.y * g, X.z * g, g}; y[0] += h * m; for (int l = 1; l <= o; l++) y[l] += h * M[l][j]; } }
      for (int k = 0; k <= o; k++) { const double w = b.N[k][i]; Quad *s = S[k]; for (int l = 0; l <= o - k; l++) s[l] += y[l] * w; } }
}
void Row<double>::sums(Row &r, const AlongU &b, Quad (*S)[3]) { row_sums(r, b, S); }

struct Near { double d = 1e300; size_t i = 0; };
// The three nearest seeds; of equal ones the first. Tiles whose ball lies farther away than a ball with three seeds or more reaches are left out. A long thread has thousands of tiles: 16 at a time
// have a ball too, behind those of the tiles, and only the near ones are opened.
SC_WIDE void nearest(const Seeds &S, const V3 &P, Near *q) {
  const D4 x = {P.x, P.x, P.x, P.x}, y = {P.y, P.y, P.y, P.y}, z = {P.z, P.z, P.z, P.z}; const size_t nt = S.at.size() / 16, ng = (S.ball.size() - 5 * nt) / 4, step = ng ? 16 : nt; static thread_local std::vector<double> lo, far; if (lo.size() < nt) lo.resize(nt);
  double bar = 1e300; if (far.size() < ng + 1) far.resize(ng + 1); far[0] = 0; const double *C = S.ball.data() + 5 * nt;
  for (size_t g = 0; g < ng; g++, C += 4) { const double a = C[0] - P.x, b = C[1] - P.y, c = C[2] - P.z, d = std::sqrt(a * a + b * b + c * c); far[g] = d - C[3]; bar = std::min(bar, d + C[3]); }
  for (size_t g = 0, t = 0; t < nt; g++, t = g * step) { if (far[g] > bar) continue; const size_t end = std::min(nt, t + step); const double *B = &S.ball[5 * t];
    for (; t < end; t += 4, B += 20) { const D4 a = *(const D4 *)B - x, b = *(const D4 *)(B + 4) - y, c = *(const D4 *)(B + 8) - z, s = a * a + b * b + c * c; for (int k = 0; k < 4; k++) { const double d = std::sqrt(s[k]); lo[t + k] = d - B[12 + k]; bar = std::min(bar, d + B[16 + k]); } } }
  bar *= 1 + 1e-9; double top = bar * bar;
  for (size_t g = 0, t = 0; t < nt; g++, t = g * step) { if (far[g] > bar) continue; const size_t end = std::min(nt, t + step);
    for (; t < end; t++) { if (lo[t] > bar) continue; const double *G = &S.X[48 * t]; const int *at = &S.at[16 * t];
      for (int i = 0; i < 4; i++, G += 12, at += 4) { const D4 a = *(const D4 *)G - x, b = *(const D4 *)(G + 4) - y, c = *(const D4 *)(G + 8) - z, d = a * a + b * b + c * c; const auto less = d <= D4{top, top, top, top}; if (!(less[0] | less[1] | less[2] | less[3])) continue;
        for (int k = 0; k < 4; k++) { if (at[k] < 0) continue; auto before = [](const Near &f, const Near &g) { return f.d < g.d || (f.d == g.d && f.i < g.i); }; const Near w{d[k], (size_t)at[k]}; if (!before(w, q[2])) continue; q[2] = w; if (before(q[2], q[1])) std::swap(q[1], q[2]); if (before(q[1], q[0])) std::swap(q[0], q[1]); }
        top = std::min(top, q[2].d); } } } }
static std::shared_ptr<Seeds> seeds(const Surf<double> &s, double a, double b, double c, double d) {
  // A face that winds, as the flank of a thread, comes back beside itself after every turn: with as many seeds for ten turns as for one the nearest seed would lie on another turn.
  // The length over the size of the box tells short threads; that of a long one stays the same however many turns are added, so the turns themselves are counted too, 40 seeds for each.
  auto winds = [&](bool u) { const int k = u ? s.nu : s.nv; double L = 0, turn = 0; BBox q; V3 last; for (int i = 0; i < k; i++) { const V3 &x = s.cp[u ? i * s.nv : i]; q.add(x); if (!i) continue;
    const V3 d = x - s.cp[u ? (i - 1) * s.nv : i - 1]; const double l = norm(d); L += l; if (l > 0) { if (norm(last) > 0) turn += std::atan2(norm(cross(last, d)), dot(last, d)); last = d; } }
    const double w = L / std::max(q.diag(), 1e-300); return std::max(w > 5 ? std::min(16.0, w / 2.5) : 1.0, turn / (2 * PI) > 5 ? turn / (3 * PI) : 1.0); };
  auto g = std::make_shared<Seeds>(); int n = (int)std::min(60 * winds(true), 4.0 * (s.nu - s.pu) + 4), m = (int)std::min(60 * winds(false), 4.0 * (s.nv - s.pv) + 4); while ((n / 4 + 1) * (m / 4 + 1) > 8192) (n > m ? n : m) = (n > m ? n : m) * 3 / 4;
  g->n = n; g->m = m; const int tu = n / 4 + 1, tv = m / 4 + 1, nt = (tu * tv + 3) / 4 * 4; g->X.assign(48 * nt, 1e150); g->at.assign(16 * nt, -1); std::vector<V3> P; std::vector<std::vector<int>> T(nt);
  for (int i = 0; i <= n; i++) for (int j = 0; j <= m; j++) { const V2 p{a + (b - a) * i / n, c + (d - c) * j / m}; V3 x; if (!s.hasoff) x = s.nurbs<double>(p.u, p.v); else {      // of the offset itself: the next turn of a spiral can be nearer to the surface it was made from
      V3 A[3][3]; s.fast(p.u, p.v, 1, A); x = A[0][0]; const V3 q = cross(A[1][0], A[0][1]); const double l = norm(q); if (l > 1e-6 * norm(A[1][0]) * norm(A[0][1])) x += q * (s.off / l); else if (const V3 y = s.eval<double>(p.u, p.v); std::isfinite(y.x + y.y + y.z)) x = y; }
    const int t = i / 4 * tv + j / 4, k = 16 * t + i % 4 * 4 + j % 4; T[t].push_back((int)P.size()); g->at[k] = (int)P.size(); g->uv.push_back(p); P.push_back(x); for (int l = 0; l < 3; l++) g->X[12 * (k / 4) + 4 * l + k % 4] = x[l]; }
  g->ball.assign(5 * nt, 1e150);                            // centre, radius, and the radius again if it holds three seeds
  for (int t = 0; t < nt; t++) { double *B = &g->ball[t / 4 * 20 + t % 4]; B[12] = 0; if (T[t].empty()) continue; BBox q; for (int i : T[t]) q.add(P[i]); const V3 C = (q.lo + q.hi) * 0.5; double r = 0; for (int i : T[t]) r = std::max(r, norm(P[i] - C)); r += 1e-12 * (r + norm(C)); for (int l = 0; l < 3; l++) B[4 * l] = C[l]; B[12] = r; if (T[t].size() > 2) B[16] = r; }
  if (nt >= 128) for (int t = 0; t < nt; t += 16) { BBox q; size_t count = 0; for (int k = t; k < std::min(nt, t + 16); k++) for (int i : T[k]) q.add(P[i]), count++; if (!count) { g->ball.insert(g->ball.end(), {1e150, 1e150, 1e150, 0}); continue; }
    const V3 C = (q.lo + q.hi) * 0.5; double r = 0; for (int k = t; k < std::min(nt, t + 16); k++) for (int i : T[k]) r = std::max(r, norm(P[i] - C)); r += 1e-12 * (r + norm(C)); if (count < 3) r = 1e150; g->ball.insert(g->ball.end(), {C.x, C.y, C.z, r}); }
  return g; }

// The foot of a point that lies on a spline surface, from a place close to it: the tangent plane is enough then, without second derivatives and tests of the distance. False for other points,
// and where the place leaves the patch or a direction is lost.
static bool beside(const Surf<double> &s, const V3 &X, V2 c, double a, double b, double lo, double hi, V2 &r) {
  c = {std::min(b, std::max(a, c.u)), std::min(hi, std::max(lo, c.v))}; const V3 d0 = s.cp.back() - s.cp.front(), d1 = s.cp[s.nv - 1] - s.cp[(s.nu - 1) * s.nv]; const double sz = std::max(dot(d0, d0), dot(d1, d1)); double before = 1;
  for (int it = 0; it < 6; it++) {
    V3 Y, u, v; s.d1(c.u, c.v, Y, u, v); const V3 e = X - Y; const double aa = dot(u, u), ab = dot(u, v), bb = dot(v, v), x = dot(e, u), y = dot(e, v), D = aa * bb - ab * ab; if (!(D > 1e-6 * aa * bb)) return false;
    const double du = (x * bb - y * ab) / D, dv = (y * aa - x * ab) / D; V2 n{c.u + du, c.v + dv}; const double ru = std::fabs(du) / (b - a), rv = std::fabs(dv) / (hi - lo), rel = std::max(ru, rv); if (rel > 0.1 * before) return false;
    if (dot(e, e) - (x * du + y * dv) > (it ? 1e-16 : 1e-4) * sz) return false;      // the part of e across the tangent plane: the point is not on the surface
    if (n.u < a || n.u > b || n.v < lo || n.v > hi) { if (rel > 1e-9) return false; n = {std::min(b, std::max(a, n.u)), std::min(hi, std::max(lo, n.v))}; }
    c = n; if (rel < 1e-9) { if (dot(e, e) > 1e-16 * sz) return false; r = c; return true; }
    before = rel; }
  return false; }
// On a folded pipe the nearest seed can lie on the wrong sheet. The distance from X to the centres of the sections tells the sheets apart: the feet on the outer ones are its minima, those on the folded one a maximum.
static void pipe_starts(const Surf<double> &s, const V3 &X, double a, double b, double c, double d, std::vector<V2> &out) {
  auto &S = s.grid->spine; const int n = 60; auto at = [&](double u) { const auto &K = *s.ku; const int k = find_span(K, s.pu, s.nu, u); double N[16]; basis(K, s.pu, k, u, N); V3 r; for (int i = 0; i <= s.pu; i++) r += s.spine[k - s.pu + i] * N[i]; return r; }; if (S.empty()) for (int i = 0; i <= n; i++) S.push_back(at(a + (b - a) * i / n));
  for (int i = 0; i <= n; i++) { const double r = norm(X - S[i]); if ((i && norm(X - S[i - 1]) < r) || (i < n && norm(X - S[i + 1]) <= r)) continue; double lo = a + (b - a) * std::max(0, i - 1) / n, hi = a + (b - a) * std::min(n, i + 1) / n;
    for (int k = 0; k < 30; k++) { const double p = lo + 0.382 * (hi - lo), q = hi - 0.382 * (hi - lo); if (norm(X - at(p)) < norm(X - at(q))) hi = q; else lo = p; }
    const double u = 0.5 * (lo + hi); double best = 1e300, v = c; for (int j = 0; j <= 16; j++) { const double w = c + (d - c) * j / 16, h = norm(s.eval<double>(u, w) - X); if (h < best) best = h, v = w; } out.push_back({u, v}); } }

V2 project(const Surf<double> &s, const V3 &X, const V2 *guess, bool *inside) {
  if (inside) *inside = true;
  V3 r = X - s.o; double um = guess ? guess->u : 0.5 * (s.u0 + s.u1), vm = guess ? guess->v : 0.5 * (s.v0 + s.v1);
  switch (s.type) {
    case ST::Plane: { double aa = dot(s.ex, s.ex), ab = dot(s.ex, s.ey), bb = dot(s.ey, s.ey), p = dot(r, s.ex), q = dot(r, s.ey), D = aa * bb - ab * ab;
      return {(p * bb - q * ab) / D, (q * aa - p * ab) / D}; }
    case ST::Cone: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), h = std::hypot(x, y);
      return {near_period(std::atan2(y, x), um), (z + s.b * (h - s.a)) / (1 + s.b * s.b)}; }
    case ST::Apex: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), h = std::hypot(x, y), sa = std::sin(s.a), ca = std::cos(s.a);
      double q = h * sa + z * ca; if (q <= 0 || (h == 0 && z == 0)) return {0, 0};
      double th = near_period(std::atan2(y, x), std::atan2(vm, um) / sa) * sa; if (std::fabs(th) > PI) th = std::atan2(y, x) * sa;      /* the chart ends there */
      return {q * std::cos(th), q * std::sin(th)}; }
    case ST::Sphere: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), n = std::sqrt(x * x + y * y + z * z); if (n == 0) return {0, 0};
      double d = std::max(n + z, 1e-12 * n); return {x / d, y / d}; }
    case ST::Torus: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), h = std::hypot(x, y);
      return {near_period(std::atan2(y, x), um), near_period(std::atan2(z, h - s.a), vm)}; }
    case ST::Nurbs: {
      const auto &U = *s.ku, &V = *s.kv; double a = U[s.pu], b = U[s.nu], c = V[s.pv], d = V[s.nv]; V2 best; double fb = 1e300;
      if (guess && beside(s, X, *guess, a, b, c, d, best)) { if (inside) *inside = true; return best; }
      if (guess) { V2 g{std::min(b, std::max(a, guess->u)), std::min(d, std::max(c, guess->v))}; best = surf_newton(s, X, g, a, b, c, d); V3 e = s.eval<double>(best.u, best.v) - X; fb = dot(e, e); }
      bool foot = false; const V3 d0 = s.cp.back() - s.cp.front(), d1 = s.cp[s.nv - 1] - s.cp[(s.nu - 1) * s.nv]; const double sz = std::max(dot(d0, d0), dot(d1, d1)); if (guess) {
        if (s.spine.empty() && fb > 1e-16 * sz && fb < 1e-8 * sz) { V3 x, su, sv; s.d1(best.u, best.v, x, su, sv); const V3 e = X - x; const double n = 1e-6 * std::sqrt(fb); foot = std::fabs(dot(e, unit(su))) < n && std::fabs(dot(e, unit(sv))) < n; } }      // near the surface and right above the point found
      if (!guess || (fb > 1e-16 * sz && !foot)) {                      // no guess, or it did not lead to the point: search globally and keep the closest
        if (!s.grid) s.grid = seeds(s, a, b, c, d);
        const Seeds &G = *s.grid; Near q[3]; nearest(G, X, q);
        // A seed next to the point found leads there again: inside the same patch and no knot line, where the distance is clearly convex.
        bool convex = false; int iu = 0, iv = 0; auto look = [&] { convex = false; if (!(best.u > a && best.u < b && best.v > c && best.v < d)) return; V3 z[3][3]; s.fast(best.u, best.v, 2, z); const V3 e = z[0][0] - X, &p = z[1][0], &r = z[0][1]; const double aa = dot(p, p), ab = dot(p, r), bb = dot(r, r), h00 = aa + dot(e, z[2][0]), h01 = ab + dot(e, z[1][1]), h11 = bb + dot(e, z[0][2]), k = 1e-6 * norm(e);
          convex = h00 > 0.3 * aa && h11 > 0.3 * bb && h00 * h11 - h01 * h01 > 0.3 * (aa * bb - ab * ab) && aa * bb - ab * ab > 0.1 * aa * bb && std::fabs(dot(e, p)) <= k * std::sqrt(aa) && std::fabs(dot(e, r)) <= k * std::sqrt(bb); iu = s.bez->U.find(U, s.nu, best.u); iv = s.bez->V.find(V, s.nv, best.v); };
        if (guess) look();
        for (const Near &w : q) { const V2 g = G.uv[w.i]; if (convex && std::fabs(g.u - best.u) * G.n < 1.5 * (b - a) && std::fabs(g.v - best.v) * G.m < 1.5 * (d - c) && g.u > s.bez->U.a[iu] && g.u < s.bez->U.b[iu] && g.v > s.bez->V.a[iv] && g.v < s.bez->V.b[iv]) continue;
          V2 z = surf_newton(s, X, g, a, b, c, d); V3 e = s.eval<double>(z.u, z.v) - X;
          if (dot(e, e) < fb * (1 - 1e-9)) { fb = dot(e, e); best = z; if (fb < 1e-22 * sz) break; look(); } else if (fb < 1e-22 * sz) break; }
        if (!s.spine.empty() && fb > 1e-22 * sz) { std::vector<V2> g; pipe_starts(s, X, a, b, c, d, g); for (const V2 &w : g) { const V2 z = surf_newton(s, X, w, a, b, c, d); const V3 e = s.eval<double>(z.u, z.v) - X; if (dot(e, e) < fb) fb = dot(e, e), best = z; } } }
      if (inside) { V3 x, su, sv; s.d1(best.u, best.v, x, su, sv); V3 e = X - x; double n = norm(e);
        const double size = std::sqrt(std::max({sz, dot(su, su) * (b - a) * (b - a), dot(sv, sv) * (d - c) * (d - c)})); const double t = 1e-6 * n + 2e-15 * norm(X); *inside = n < 1e-9 * size || (std::fabs(dot(e, unit(su))) < t && std::fabs(dot(e, unit(sv))) < t); }      // far from the origin the coordinates are rounded
      return best; } }
  return {}; }

double sdist(const Surf<double> &s, const V3 &X, V2 *uv, bool *inside, const V2 *guess) {
  V2 c = project(s, X, guess, inside); if (uv) *uv = c;
  if (s.type == ST::Apex && c.u == 0 && c.v == 0) return norm(X - s.o) * (dot(cross(s.ex, s.ey), s.ez) > 0 ? -1 : 1);   // the chart normal points to the axis in a right-handed frame
  return dot(s.normal(c.u, c.v), X - s.eval<double>(c.u, c.v)); }
}  // namespace sc
