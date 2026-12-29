#include "pieces.hpp"
namespace sc {
double cheb_point(int n, int j) { return j == 0 ? -1 : j == n ? 1 : -std::cos(PI * j / n); }
// T_k(x), k = 0 .. n + 1, and derivatives up to order
using Cheb = double[4][24];
static void cheb(int n, double x, int order, Cheb &t) {
  if (n > 22 || order > 3) throw std::logic_error("cheb: order"); t[0][0] = 1; t[0][1] = x; for (int k = 2; k <= n + 1; k++) t[0][k] = 2 * x * t[0][k - 1] - t[0][k - 2];
  for (int d = 1; d <= order; d++) { t[d][0] = 0; t[d][1] = d == 1 ? 1 : 0; for (int k = 2; k <= n; k++) t[d][k] = 2 * x * t[d][k - 1] + 2 * d * t[d - 1][k - 1] - t[d][k - 2]; } }
static double cheb_int(int k, double x, const double *T) { const double sg = k % 2 ? -1 : 1; return k == 0 ? x + 1 : k == 1 ? (x * x - 1) / 2 : 0.5 * ((T[k + 1] + sg) / (k + 1) - (T[k - 1] + sg) / (k - 1)); }      // integral of T_k from -1
static const std::vector<double> &cheb_coef(int n) {        // entry j (n + 1) + k: part of value j in the coefficient of T_k
  static std::map<int, std::vector<double>> kept; auto &W = kept[n]; if (W.empty()) for (int j = 0; j <= n; j++) for (int k = 0; k <= n; k++) W.push_back((k == 0 || k == n ? 0.5 : 1.0) * std::cos(PI * k * (n - j) / n) * 2 / n * (j == 0 || j == n ? 0.5 : 1.0)); return W; }
std::vector<double> cheb_row(int n, double x, int order) {
  Cheb t; cheb(n, x, std::max(order, 0), t); double q[24]; for (int k = 0; k <= n; k++) q[k] = order >= 0 ? t[order][k] : cheb_int(k, x, t[0]);
  const auto &W = cheb_coef(n); std::vector<double> r(n + 1, 0.0); for (int j = 0; j <= n; j++) for (int k = 0; k <= n; k++) r[j] += W[j * (n + 1) + k] * q[k]; return r; }
static Expr comb(const std::vector<double> &w, const std::vector<Expr> &x) { return weighted(w, x); }

Arclen::Arclen(Model &m_, int e_, bool r, bool fine_) : m(m_), e(e_), rev(r), fine(fine_) {
  const Edge q = m.E[e]; A = m.vexpr(rev ? q.v1 : q.v0); B = m.vexpr(rev ? q.v0 : q.v1);
  if (q.curve >= 0) { c = m.curves[q.curve]; if (c.type == CT::Line) { kind = Line; total = norm(B - A); L = total.c; return; }
    if (c.type == CT::Ellipse && c.a.c == c.b.c && c.a.i == c.b.i) { kind = Arc; a0 = angle_on(c, A, rev ? q.t1 : q.t0); a1 = angle_on(c, B, rev ? q.t0 : q.t1); total = c.a * (a1 - a0) * Expr(a1.c > a0.c ? 1.0 : -1.0); L = total.c; return; } }
  std::vector<double> br{0, 1}; if (q.curve >= 0 && c.type == CT::Nurbs) { for (double k : rough(*c.k, c.p)) { double z = (k - q.t0) / (q.t1 - q.t0); if (rev) z = 1 - z; if (z > 1e-9 && z < 1 - 1e-9) br.push_back(z); } }
  if (q.curve < 0) for (int s : {q.s1, q.s2}) { const Surf<double> S = m.ev().surf(s); if (S.type != ST::Nurbs) continue;      // where the edge crosses a knot of a face
      const int M = 8 * (int)q.poly.size(); auto uv = [&](double f, const V2 *g) { return project(S, m.epoint(e, rev ? 1 - f : f), g); }; V2 a = uv(0, nullptr); for (int i = 1; i <= M; i++) { const double f0 = double(i - 1) / M, f1 = double(i) / M; const V2 b = uv(f1, &a);
        for (int d = 0; d < 2; d++) for (double k : rough(d ? *S.kv : *S.ku, d ? S.pv : S.pu)) { auto h = [&](const V2 &w) { return (d ? w.v : w.u) - k; }; if (!(h(a) * h(b) < 0)) continue; double lo = f0, hi = f1; V2 g = a; const double sg = h(a); for (int it = 0; it < 50 && hi - lo > 1e-14; it++) { const double x = 0.5 * (lo + hi); g = uv(x, &g); (h(g) * sg > 0 ? lo : hi) = x; } if (lo > 1e-7 && lo < 1 - 1e-7) br.push_back(lo); }
        a = b; } }
  std::sort(br.begin(), br.end()); rough_ = br; for (size_t i = 0; i + 1 < br.size(); i++) if (br[i + 1] - br[i] > 1e-9) sample(br[i], br[i + 1], 0);
  if (err > 1e-8) throw std::invalid_argument("edge " + std::to_string(e) + " bends too sharply to be followed (" + std::to_string(err) + " of its length)");
  total = Expr(0.0); for (auto &p : P) { p.before = total; p.s0 = total.c; total = total + comb(cheb_row(n, 1, -1), p.v); p.s1 = total.c; const auto &W = cheb_coef(n); p.cx.assign(n + 1, V3()); p.cv.assign(n + 1, 0.0); for (int j = 0; j <= n; j++) for (int k = 0; k <= n; k++) { p.cx[k] += val(p.x[j]) * W[j * (n + 1) + k]; p.cv[k] += p.v[j].c * W[j * (n + 1) + k]; } } L = total.c;
  for (size_t i = 1; i + 1 < br.size(); i++) breaks.push_back(fraction(br[i])); }

// Points of one piece. The fractions of an intersection edge are smooth between its guide points only. There the points lie in planes normal to a polynomial
// close to the edge, and their variation along the edge is made linear between the ends; it only shifts points along the edge.
void Arclen::piece(Piece &q, bool isect) const {
  const double w = q.f1 - q.f0; auto X = [&](double f) { return m.epoint(e, rev ? 1 - f : f); }; std::vector<V3> T; q.f.clear();
  if (!isect) for (int j = 0; j <= n; j++) q.f.push_back(q.f0 + w * 0.5 * (1 + cheb_point(n, j)));
  else { const int k = 8; std::vector<V3> y; for (int j = 0; j <= k; j++) y.push_back(X(q.f0 + w * 0.5 * (1 + cheb_point(k, j)))); auto g = [&](double x, int d) { const auto r = cheb_row(k, x, d); V3 v; for (int j = 0; j <= k; j++) v += y[j] * r[j]; return v; };
    for (int j = 0; j <= n; j++) { const double x = cheb_point(n, j); const V3 G = g(x, 0), t = unit(g(x, 1)); T.push_back(t); if (j == 0 || j == n) { q.f.push_back(j ? q.f1 : q.f0); continue; }
      auto h = [&](double f) { return dot(X(f) - G, t); }; double a = q.f0, b = q.f1, ha = h(a), hb = h(b); if (!(ha < 0 && hb > 0)) { q.f.clear(); return; } int side = 0;
      for (int it = 0; it < 100 && b - a > 1e-15; it++) { double z = it % 8 == 7 ? 0.5 * (a + b) : (a * hb - b * ha) / (hb - ha); const double hz = h(z); if (std::fabs(hz) < 1e-15 * m.E[e].len) { a = b = z; break; } if (hz < 0) { a = z; ha = hz; if (side == -1) hb *= 0.5; side = -1; } else { b = z; hb = hz; if (side == 1) ha *= 0.5; side = 1; } }
      q.f.push_back(0.5 * (a + b)); } }
  q.x.clear(); for (double f : q.f) q.x.push_back(f <= 0 ? A : f >= 1 ? B : m.eexpr(e, rev ? 1 - f : f));
  if (isect) { std::vector<V3> D; for (int j = 0; j <= n; j++) { const V3 c = m.etangent(e, rev ? 1 - q.f[j] : q.f[j]); D.push_back(c * (1 / dot(c, T[j]))); } auto drift = [&](int j) { const V3 v = val(q.x[j]); return (q.x[j].x - Expr(v.x)) * Expr(T[j].x) + (q.x[j].y - Expr(v.y)) * Expr(T[j].y) + (q.x[j].z - Expr(v.z)) * Expr(T[j].z); };
    const Expr a = drift(0), b = drift(n); for (int j = 1; j < n; j++) { const double z = 0.5 * (1 + cheb_point(n, j)); const Expr s = a * Expr(1 - z) + b * Expr(z) - drift(j); q.x[j] = q.x[j] + E3(s * Expr(D[j].x), s * Expr(D[j].y), s * Expr(D[j].z)); } }
  q.v.clear(); for (int j = 0; j <= n; j++) q.v.push_back(norm(comb(cheb_row(n, cheb_point(n, j), 1), q.x))); }

void Arclen::sample(double f0, double f1, int depth) {
  Piece q; q.f0 = f0; q.f1 = f1; const bool isect = m.E[e].curve < 0 && !m.E[e].fit; double tail = 1e300;
  { Scratch s(m); piece(q, isect); if (!q.f.empty()) { tail = 0; for (int k : {n - 2, n - 1, n}) { V3 a; for (int j = 0; j <= n; j++) a += val(q.x[j]) * ((j == 0 || j == n ? 1.0 : 2.0) / n * std::cos(PI * k * (n - j) / n)); tail = std::max(tail, norm(a) / m.E[e].len); } } }
  double rough = 0; if (fine && !q.f.empty()) { double mean = 0; for (auto &v : q.v) mean += v.c / (n + 1); for (int k : {n - 2, n - 1, n}) { double c = 0; for (int j = 0; j <= n; j++) c += q.v[j].c * ((j == 0 || j == n ? 1.0 : 2.0) / n * std::cos(PI * k * (n - j) / n)); rough = std::max(rough, std::fabs(c) / mean); } }
  if ((tail > 1e-12 || rough > 1e-12) && depth < 6) { const double h = 0.5 * (f0 + f1); sample(f0, h, depth + 1); sample(h, f1, depth + 1); return; }
  if (fine && depth < 6) { const double h = 0.5 * (f0 + f1); sample(f0, h, 100); sample(h, f1, 100); return; }      // once more, so that the polynomials also hold for shapes that differ from the present one
  err = std::max(err, tail); if (tail > 1e-8) return; piece(q, isect); P.push_back(q); }

double Arclen::fraction(double f) const {
  if (kind != Any) return f; for (auto &q : P) { if (f > q.f1 && &q != &P.back()) continue; double x = 2 * (f - q.f0) / (q.f1 - q.f0) - 1;
    if (f <= q.f0 || f >= q.f1) x = f <= q.f0 ? -1 : 1; else if (m.E[e].curve < 0) { double a = -1, b = 1; for (int it = 0; it < 60; it++) { const double z = 0.5 * (a + b); const auto r = cheb_row(n, z, 0); double g = 0; for (int j = 0; j <= n; j++) g += r[j] * q.f[j]; (g < f ? a : b) = z; } x = 0.5 * (a + b); }
    const auto r = cheb_row(n, x, -1); double s = q.s0; for (int j = 0; j <= n; j++) s += r[j] * q.v[j].c; return s / L; } return 1; }

const Arclen::Piece &Arclen::place(double s, double &x) const {
  const double l = s * L; size_t k = 0; while (k + 1 < P.size() && l > P[k].s1) k++; const Piece &q = P[k]; if (s <= 0 || s >= 1) { x = s <= 0 ? -1 : 1; return q; } x = 2 * (l - q.s0) / (q.s1 - q.s0) - 1;
  for (int it = 0; it < 50; it++) { Cheb t; cheb(n, x, 0, t); double g = q.s0 - l, h = 0; for (int j = 0; j <= n; j++) { g += cheb_int(j, x, t[0]) * q.cv[j]; h += t[0][j] * q.cv[j]; } const double y = std::min(1.0, std::max(-1.0, x - g / h)); const bool done = std::fabs(y - x) < 1e-15; x = y; if (done) break; } return q; }

V3 Arclen::now(double s, V3 *T, V3 *K) const {
  if (kind != Any) { E3 t, k; Scratch drop(m); const V3 x = val(at(Expr(s), T ? &t : nullptr, K ? &k : nullptr)); if (T) *T = val(t); if (K) *K = val(k); return x; }
  double x; const Piece &q = place(s, x); Cheb t; cheb(n, x, K ? 2 : T ? 1 : 0, t); V3 X, X1, X2; for (int j = 0; j <= n; j++) { X += q.cx[j] * t[0][j]; if (T || K) X1 += q.cx[j] * t[1][j]; if (K) X2 += q.cx[j] * t[2][j]; }
  if (T) *T = unit(X1); if (K) { const V3 u = unit(X1); *K = (X2 - u * dot(u, X2)) * (1 / dot(X1, X1)); } return X; }

E3 Arclen::at(const Expr &s, E3 *T, E3 *K) const {
  const bool lo = s.isconst() && s.c == 0, hi = s.isconst() && s.c == 1;
  if (kind == Line) { if (T) *T = (B - A) / total; if (K) *K = E3(0, 0, 0); return lo ? A : hi ? B : A + (B - A) * s; }
  if (kind == Arc) { const Expr t = a0 + (a1 - a0) * s; const E3 r = c.ex * cos(t) + c.ey * sin(t); if (T) *T = (c.ey * cos(t) - c.ex * sin(t)) * Expr(a1.c > a0.c ? 1.0 : -1.0); if (K) *K = r * (Expr(-1.0) / c.a); return lo ? A : hi ? B : c.o + r * c.a; }
  double x; const Piece &q = place(s.c, x);
  const auto r1 = cheb_row(n, x, 1); const Expr d = lo || hi ? Expr(0.0) : (s * total - q.before - comb(cheb_row(n, x, -1), q.v)) / comb(cheb_row(n, x, 0), q.v);      // the place x moves by d, zero now
  const E3 X1 = comb(r1, q.x), X2 = comb(cheb_row(n, x, 2), q.x); const E3 V = X1 + X2 * d; if (T) *T = unit(V);
  if (K) { const E3 W = X2 + comb(cheb_row(n, x, 3), q.x) * d, t = unit(V); *K = (W - t * dot(t, W)) / dot(V, V); }
  return lo ? A : hi ? B : comb(cheb_row(n, x, 0), q.x) + (X1 + X2 * (d * Expr(0.5))) * d; }

// Third derivatives of a spline surface: uuu, uuv, uvv, vvv; Taylor coefficients of the homogeneous point, divided by those of the weight
static void third_derivs(const Surf<double> &S, const V2 &c, V3 *d) {
  double N[4][16], M[4][16]; const int s = find_span(*S.ku, S.pu, S.nu, c.u), q = find_span(*S.kv, S.pv, S.nv, c.v); basis_taylor<4>(*S.ku, S.pu, s, c.u, N); basis_taylor<4>(*S.kv, S.pv, q, c.v, M); V3 A[4][4]; double W[4][4] = {{0}};
  for (int i = 0; i <= S.pu; i++) for (int j = 0; j <= S.pv; j++) { const int id = (s - S.pu + i) * S.nv + q - S.pv + j; const double g = S.w.empty() ? 1 : S.w[id]; const V3 X = S.cp[id] * g; for (int k = 0; k < 4; k++) for (int l = 0; k + l < 4; l++) { const double w = N[k][i] * M[l][j]; A[k][l] += X * w; W[k][l] += g * w; } }
  for (int n = 0; n < 4; n++) for (int k = 0; k <= n; k++) { const int l = n - k; V3 r = A[k][l]; if (!S.w.empty()) { for (int i = 0; i <= k; i++) for (int j = 0; j <= l; j++) if (i + j) r = r - A[k - i][l - j] * W[i][j]; r = r * (1 / W[0][0]); } A[k][l] = r; }
  d[0] = A[3][0] * 6; d[1] = A[2][1] * 2; d[2] = A[1][2] * 2; d[3] = A[0][3] * 6; }
SurfAt surface_at(Model &m, int si, const E3 &X, const V2 *guess, bool curvature) {
  const Surf<Expr> &S = m.surfs[si]; const E3 q = X - S.o; SurfAt r; auto off = [&](const E3 &v, const E3 &a) { return v - a * dot(v, a); };
  switch (S.type) {
    case ST::Plane: r.n = unit(cross(S.ex, S.ey)); r.II = [](const E3 &) { return Expr(0.0); }; return r;
    case ST::Sphere: { r.n = unit(q); const Expr a = S.a; r.II = [a](const E3 &D) { return -dot(D, D) / a; }; return r; }
    case ST::Cone: case ST::Apex: { const E3 p = off(q, S.ez); const Expr h = norm(p); const E3 e = p / h, c = cross(S.ez, e); const Expr cs = S.type == ST::Apex ? cos(S.a) : Expr(1.0) / sqrt(Expr(1.0) + S.b * S.b), sn = S.type == ST::Apex ? sin(S.a) : S.b * cs; r.n = e * cs - S.ez * sn; r.II = [c, h, cs](const E3 &D) { const Expr d = dot(D, c); return -(d * d * cs / h); }; return r; }
    case ST::Torus: { const E3 p = off(q, S.ez); const Expr h = norm(p); const E3 e = p / h, c = cross(S.ez, e), n = unit(q - e * S.a), w = cross(c, n); const Expr en = dot(e, n), b = S.b; r.n = n; r.II = [c, w, h, en, b](const E3 &D) { const Expr d = dot(D, c), g = dot(D, w); return -(d * d * en / h) - g * g / b; }; return r; }
    default: break; }
  // NURBS: values at the foot point now, and its motion to first order
  const Surf<double> &S0 = m.ev().surf(si); const V2 f = project(S0, val(X), guess); E3 A[3][3]; SplineNet(S).derivs(f.u, f.v, curvature ? 2 : 1, A); V3 A0[3][3]; S0.derivs(f.u, f.v, 2, A0); 
  V3 d3[4]; if (curvature) third_derivs(S0, f, d3);
  V3 Y, su, sv; S0.d1(f.u, f.v, Y, su, sv); const double aa = dot(su, su), ab = dot(su, sv), bb = dot(sv, sv), D = aa * bb - ab * ab; if (!(D > 1e-14 * aa * bb)) throw std::invalid_argument("a neighbouring NURBS face has no regular normal along the boundary (pole)");
  auto num = [](const V3 &v) { return E3(Expr(v.x), Expr(v.y), Expr(v.z)); }; E3 g = X - A[0][0]; if (S.hasoff) g = g - unit(cross(A[1][0], A[0][1])) * S.off; const Expr ra = dot(g, num(su)), rb = dot(g, num(sv)), du = (ra * Expr(bb) - rb * Expr(ab)) / Expr(D), dv = (rb * Expr(aa) - ra * Expr(ab)) / Expr(D);
  auto third = [&](int i, int j, int k) { return num(d3[i + j + k]); };
  const E3 Xuu0 = num(A0[2][0]), Xuv0 = num(A0[1][1]), Xvv0 = num(A0[0][2]), Xu = A[1][0] + Xuu0 * du + Xuv0 * dv, Xv = A[0][1] + Xuv0 * du + Xvv0 * dv; r.n = unit(cross(Xu, Xv)); if (!curvature) return r;
  const E3 uu = A[2][0] + third(0, 0, 0) * du + third(0, 0, 1) * dv, uv = A[1][1] + third(0, 0, 1) * du + third(0, 1, 1) * dv, vv = A[0][2] + third(0, 1, 1) * du + third(1, 1, 1) * dv; const E3 n = r.n;
  const Expr E = dot(Xu, Xu), F = dot(Xu, Xv), G = dot(Xv, Xv), h0 = dot(n, uu), h1 = dot(n, uv), h2 = dot(n, vv), d = S.hasoff ? S.off : Expr(0.0);
  r.II = [=](const E3 &V) { const Expr a = E - d * h0, b = F - d * h1, c = G - d * h2, p = dot(V, Xu), q = dot(V, Xv), k = a * c - b * b, x = (p * c - q * b) / k, y = (q * a - p * b) / k, s = h0 * x + h1 * y, t = h1 * x + h2 * y;      // V in the frame of the base surface
    Expr r = x * s + y * t; if (!is(d, 0)) r = r - d * (s * s * G - Expr(2.0) * s * t * F + t * t * E) / (E * G - F * F); return r; }; return r; }

int parting(Model &m, const std::vector<std::pair<E3, E3>> &v, int &param) {
  const auto p0 = m.pvals(); const int np = v.empty() ? 0 : (int)p0.size(); for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); for (int k = c; k < std::min(np, c + NP); k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed()); ExprEval<D8> f{&E.x};
    for (size_t j = 0; j < v.size(); j++) { const Vec3<D8> x = f(v[j].first), y = f(v[j].second); for (int k = c; k < std::min(np, c + NP); k++) { V3 d, g; for (int i = 0; i < 3; i++) d[i] = x[i].d[k - c] - y[i].d[k - c], g[i] = x[i].d[k - c]; if (norm(d) * std::max(std::fabs(p0[k]), 1e-3) > 1e-6 && norm(d) > 1e-5 * norm(g)) { param = k; return (int)j; } } } }
  return -1; }
}  // namespace sc
