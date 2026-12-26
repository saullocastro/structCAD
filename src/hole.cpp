// A hole whose sides may have very different lengths. Lines from the middles M_i of the sides to a centre O divide it into one four-sided face per corner:
//   Q(u, v), u along the first half of side i, v back along the last half of side i - 1; u = 1 is the line of side i and v = 1 that of side i - 1.
// Every face is the Coons surface of its four borders with their derivatives across them (cubic Hermite functions in both directions) [S. A. Coons, Surfaces for
// computer-aided design of space forms, MIT, 1967]. It meets its neighbours without a kink because
// - the derivative E_i across a side lies in the tangent plane of the neighbour;
// - the derivatives across a line on its two faces are W + c s' and -W + c s', with the derivative s' along it;
// - the lines end at O with the derivatives -T_i, T_i = a cos(i D) + b sin(i D), D = 2 pi / N, and T_(i-1) + T_(i+1) = 2 cos(D) T_i: c goes from 0 to cos(D);
// - the mixed derivatives agree at the corners of every face, at O because all lines have the same second derivative there.
// Everything is a closed formula of the borders, nothing is solved, so the control points have exact derivatives.
#include "hole.hpp"
#include "arclen.hpp"
#include "pieces.hpp"
#include "weights.hpp"
namespace sc {
namespace {
constexpr int DEG = HOLE_DEG;
E3 lit(const V3 &v) { return E3(Expr(v.x), Expr(v.y), Expr(v.z)); }
struct Line { E3 c[5]; E3 at(double x, int o = 0) const { E3 r(0, 0, 0); for (int k = 4; k >= o; k--) { double f = 1; for (int q = 0; q < o; q++) f *= k - q; r = r * Expr(x) + c[k] * Expr(f); } return r; } };      // polynomial

struct Fold : std::invalid_argument { using std::invalid_argument::invalid_argument; };

struct Hole {
  Model &m; const std::vector<HoleSide> &S; const int N; double size = 0; FillReport rep;
  struct Side { Curve<Expr> c; E3 C[3], D[3], E[3], dm; Expr h[3], g[3], dh[2], dg[2]; E3 A[3]; Expr hh[5], gg[5]; double turn = 1; std::array<V2, 3> foot; bool known = false; };      // foot: chart positions on a spline neighbour; at the start, the middle and the end: point, derivative, derivative E across; dh, dg at the ends, dm the derivative of E in the middle; hh, gg: what comp() sums
  // Neighbour on a spline surface: control points in homogeneous form, made once
  struct Sheet { Surf<Expr> f; std::vector<E3> h; std::vector<char> have; }; mutable std::vector<Sheet> sheet;
  std::vector<Side> s; std::vector<Line> line, W; std::vector<E3> T, twist; E3 O, bow; double cosD; const double less;      // less: factor of the derivatives across the middles of the sides and at the centre
  Hole(Model &m_, const std::vector<HoleSide> &q, double l) : m(m_), S(q), N((int)q.size()), less(l) {}
  int next(int i) const { return (i + 1) % N; } int prev(int i) const { return (i + N - 1) % N; }

  // unit normal of the neighbour at the point C of side i
  E3 normal(int i, double t, const E3 &C) const {
    const V2 g = near(i, t); Sheet &q = sheet[i]; if (!s[i].known || q.f.hasoff) return surface_at(m, S[i].surf, C, s[i].known ? &g : nullptr, false).n;
    // as in surface_at(): the normal at the foot point now, and its motion to first order; the net is summed along u first, which leaves pv + 1 points
    const Surf<Expr> &F = q.f; const Surf<double> &F0 = m.ev().surf(S[i].surf); const V2 c = project(F0, val(C), &g); double N[3][16], M[3][16]; const int a = find_span(*F.ku, F.pu, F.nu, c.u), b = find_span(*F.kv, F.pv, F.nv, c.v); basis_d(*F.ku, F.pu, a, c.u, 1, N); basis_d(*F.kv, F.pv, b, c.v, 1, M);
    const bool rat = !F.w.empty(); auto at = [&](int k, int l) { return (a - F.pu + k) * F.nv + b - F.pv + l; }; for (int k = 0; k <= F.pu; k++) for (int l = 0; l <= F.pv; l++) if (const int j = at(k, l); !q.have[j]) q.h[j] = rat ? F.cp[j] * F.w[j] : F.cp[j], q.have[j] = 1;
    E3 r[2][16], A[3][3]; Expr z[2][16], W[3][3]; W[0][0] = Expr(1.0); for (int o = 0; o < 2; o++) { Weights n(m.g, std::vector<double>(N[o], N[o] + F.pu + 1)); for (int l = 0; l <= F.pv; l++) { r[o][l] = n([&](size_t k) -> const E3 & { return q.h[at((int)k, l)]; }); if (rat) z[o][l] = n.sum([&](size_t k) -> const Expr & { return F.w[at((int)k, l)]; }); } }
    Weights m0(m.g, std::vector<double>(M[0], M[0] + F.pv + 1)), m1(m.g, std::vector<double>(M[1], M[1] + F.pv + 1)); auto put = [&](Weights &w, int o, E3 &X, Expr &Z) { X = w([&](size_t l) -> const E3 & { return r[o][l]; }); if (rat) Z = w.sum([&](size_t l) -> const Expr & { return z[o][l]; }); }; put(m0, 0, A[0][0], W[0][0]); put(m0, 1, A[1][0], W[1][0]); put(m1, 0, A[0][1], W[0][1]); if (rat) Surf<Expr>::quotient(A, W, 1);
    V3 B[3][3]; F0.derivs(c.u, c.v, 2, B); const V3 &su = B[1][0], &sv = B[0][1]; const double aa = dot(su, su), ab = dot(su, sv), bb = dot(sv, sv), D = aa * bb - ab * ab; if (!(D > 1e-14 * aa * bb)) throw std::invalid_argument("a neighbouring spline face has no regular normal along the border");
    const E3 e = C - A[0][0]; const Expr du = dot(e, lit((su * bb - sv * ab) * (1 / D))), dv = dot(e, lit((sv * aa - su * ab) * (1 / D))); return unit(cross(A[1][0] + lit(B[2][0]) * du + lit(B[1][1]) * dv, A[0][1] + lit(B[1][1]) * du + lit(B[0][2]) * dv)); }
  // point and derivatives of side i up to order o
  void border(int i, double t, int o, E3 *X) const { const Curve<Expr> &c = s[i].c; const double x = S[i].rev ? 1 - t : t; double N[3][16]; const int k = find_span(*c.k, c.p, (int)c.cp.size(), x); basis_d(*c.k, c.p, k, x, o, N); if (S[i].rev) for (double &v : N[1]) v = -v; for (int d = 0; d <= o; d++) X[d] = Weights(m.g, std::vector<double>(N[d], N[d] + c.p + 1))([&](size_t j) -> const E3 & { return c.cp[k - c.p + j]; }); }
  // E = h A + g D: through the values at the ends and in the middle, with the given derivatives at the ends
  template <class T> static T comp(const T *v, const T *d, double t) { const double p = t * (1 - t) * (1 - 2 * t); return v[0] * T((1 - t) * (1 - 2 * t)) + v[1] * T(4 * t * (1 - t)) - v[2] * T(t * (1 - 2 * t)) + (d[0] - natural(v, 0)) * T(p * (1 - t)) + (d[1] - natural(v, 1)) * T(p * t); }
  template <class T> static T natural(const T *v, int end) { return end ? v[0] - v[1] * T(4.0) + v[2] * T(3.0) : v[1] * T(4.0) - v[0] * T(3.0) - v[2]; }
  E3 across(int i, double t, E3 &C) const {                 // A: unit vector across the side in the tangent plane, towards the hole
    const Side &q = s[i]; E3 X[2], A; if (const double e = 2 * t; e == 0 || e == 1 || e == 2) C = q.C[(int)e], X[1] = q.D[(int)e], A = q.A[(int)e]; else { border(i, t, 1, X); C = X[0]; A = unit(cross(normal(i, t, C), X[1])) * Expr(q.turn); }
    const double p = t * (1 - t) * (1 - 2 * t); Weights w(m.g, {(1 - t) * (1 - 2 * t), 4 * t * (1 - t), -t * (1 - 2 * t), p * (1 - t), p * t}); return A * w.sum([&](size_t k) -> const Expr & { return q.hh[k]; }) + X[1] * w.sum([&](size_t k) -> const Expr & { return q.gg[k]; }); }      // comp()
  // the same as numbers, for trials: an expression for every step would cost more than all the rest
  struct Num { double h[3], g[3], dh[2], dg[2]; };
  Num numbers(int i) const { const Side &q = s[i]; Num r; for (int k = 0; k < 3; k++) r.h[k] = val(q.h[k]), r.g[k] = val(q.g[k]); for (int k = 0; k < 2; k++) r.dh[k] = val(q.dh[k]), r.dg[k] = val(q.dg[k]); return r; }
  V2 near(int i, double t) const { const auto &f = s[i].foot; return f[0] * ((1 - t) * (1 - 2 * t)) + f[1] * (4 * t * (1 - t)) + f[2] * (t * (2 * t - 1)); }
  V3 across(int i, double t, const Num &q, V3 &C) const {
    const auto &c = m.ev().curve(S[i].curve); const auto &F = m.ev().surf(S[i].surf); const double x = S[i].rev ? 1 - t : t; C = c.template eval<double>(x); const V3 D = c.d1(x) * (S[i].rev ? -1.0 : 1.0); V3 n;
    if (F.type == ST::Nurbs) { const V2 g = near(i, t), f = project(F, C, &g); V3 y, a, b; F.d1(f.u, f.v, y, a, b); n = cross(a, b); } else n = outward(F, C);
    return unit(cross(n, D)) * (s[i].turn * comp(q.h, q.dh, t)) + D * comp(q.g, q.dg, t); }
  static V3 outward(const Surf<double> &F, const V3 &X) {   // normal of an analytic surface like that of surface_at()
    const V3 q = X - F.o; if (F.type == ST::Plane) return cross(F.ex, F.ey); if (F.type == ST::Sphere) return q; const V3 e = unit(q - F.ez * dot(q, F.ez)); return F.type == ST::Torus ? q - e * F.a : F.type == ST::Apex ? e * std::cos(F.a) - F.ez * std::sin(F.a) : e - F.ez * F.b; }

  void build_lines() {
    s.resize(N); sheet.resize(N); for (int i = 0; i < N; i++) { s[i].c = m.curves[S[i].curve]; if (s[i].c.type != CT::Nurbs || !s[i].c.w.empty()) throw std::invalid_argument("a border must be a polynomial spline"); if (const Surf<double> &f = m.ev().surf(S[i].surf); f.type == ST::Nurbs) { const auto &c = m.ev().curve(S[i].curve); for (int k = 0; k < 3; k++) s[i].foot[k] = project(f, c.template eval<double>(S[i].rev ? 1 - 0.5 * k : 0.5 * k)); s[i].known = true; sheet[i].f = m.surfs[S[i].surf]; sheet[i].h.resize(sheet[i].f.cp.size()); sheet[i].have.assign(sheet[i].f.cp.size(), 0); } for (int k = 0; k <= 8; k++) size = std::max(size, norm(m.ev().curve(S[i].curve).template eval<double>(k / 8.0) - m.ev().curve(S[0].curve).template eval<double>(0))); }
    // A and D at the ends and in the middle, with their derivatives. The frame D / |D|, A, n turns along the side: A' n = II(D, A), A' D = -A D'
    struct Place { E3 A, D, dA, dD; }; std::vector<std::array<Place, 3>> F(N); for (int i = 0; i < N; i++) for (int e = 0; e < 3; e++) { Place &p = F[i][e]; E3 X[3]; border(i, 0.5 * e, 2, X); s[i].C[e] = X[0]; s[i].D[e] = p.D = X[1]; p.dD = X[2];
      const SurfAt a = surface_at(m, S[i].surf, X[0], s[i].known ? &s[i].foot[e] : nullptr, true); p.A = unit(cross(a.n, p.D)); p.dA = a.n * ((a.II(p.D + p.A) - a.II(p.D - p.A)) * Expr(0.25)) - p.D * (dot(p.A, p.dD) / dot(p.D, p.D)); }
    E3 mean(0, 0, 0); for (auto &q : s) mean = mean + q.C[1] * Expr(1.0 / N);
    for (int i = 0; i < N; i++) { Side &q = s[i]; q.E[0] = s[prev(i)].D[2] * Expr(-0.5); q.E[2] = s[next(i)].D[0] * Expr(0.5); if (dot(val(F[i][0].A), val(q.E[0])) < 0) { q.turn = -1; for (auto &p : F[i]) p.A = -p.A, p.dA = -p.dA; }
      const E3 way = mean - q.C[1]; for (int e = 0; e < 3; e += 2) { const E3 &a = F[i][e].A, &d = q.D[e]; q.h[e] = dot(q.E[e], a); q.g[e] = dot(q.E[e], d) / dot(d, d); if (!(val(q.h[e]) > 1e-3 * norm(val(q.E[e])))) throw std::invalid_argument("two borders are nearly in line at a corner"); }
      q.h[1] = less == 1 ? norm(way) : norm(way) * Expr(less); q.g[1] = Expr(0.0); q.E[1] = F[i][1].A * q.h[1]; }
    // The mixed derivative at a corner of the hole. The two sides would have different ones on their own. Of each side the part along its own direction is kept (this gave the
    // fewest folds of the possible choices in random corners); normal to both they agree if the neighbours fit together.
    auto own = [&](int i, int e) { const Side &q = s[i]; const Place &p = F[i][2 * e]; return p.A * natural(q.h, e) + p.dA * q.h[2 * e] + p.D * natural(q.g, e) + p.dD * q.g[2 * e]; };
    for (int i = 0; i < N; i++) { const E3 x = own(i, 0), y = -own(prev(i), 1), &a = F[i][0].A, b = unit(s[i].D[0]), n = cross(a, b); twist.push_back((a * dot(a, y) + b * dot(b, x) + n * (dot(n, x + y) * Expr(0.5))) * Expr(0.5)); }
    for (int i = 0; i < N; i++) { Side &q = s[i]; for (int e = 0; e < 2; e++) { const E3 r = twist[e ? next(i) : i] * Expr(e ? -2.0 : 2.0) - F[i][2 * e].dA * q.h[2 * e] - F[i][2 * e].dD * q.g[2 * e]; q.dh[e] = dot(r, F[i][2 * e].A); q.dg[e] = dot(r, q.D[2 * e]) / dot(q.D[2 * e], q.D[2 * e]); }
      for (int e = 0; e < 3; e++) q.A[e] = F[i][e].A, q.hh[e] = q.h[e], q.gg[e] = q.g[e]; for (int e = 0; e < 2; e++) q.hh[3 + e] = q.dh[e] - natural(q.h, e), q.gg[3 + e] = q.dg[e] - natural(q.g, e);
      auto middle = [&](const Expr *v, const Expr *d) { return v[2] - v[0] - ((d[0] - natural(v, 0)) + (d[1] - natural(v, 1))) * Expr(0.25); }; q.dm = F[i][1].A * middle(q.h, q.dh) + F[i][1].dA * q.h[1] + q.D[1] * middle(q.g, q.dg) + F[i][1].dD * q.g[1]; }
    // centre: every line would be a parabola there; the derivatives T_i come as close to them as the condition at the centre allows
    O = E3(0, 0, 0); for (auto &q : s) O = O + (q.C[1] + q.E[1] * Expr(0.5)) * Expr(1.0 / N); const double step = 2 * PI / N; cosD = std::cos(step); E3 a(0, 0, 0), b(0, 0, 0); bow = E3(0, 0, 0);
    for (int i = 0; i < N; i++) { const E3 t = (s[i].C[1] - O) * Expr(2.0) + s[i].E[1]; a = a + t * Expr(2 * std::cos(i * step) / N); b = b + t * Expr(2 * std::sin(i * step) / N); bow = bow + ((s[i].C[1] - O) * Expr(6.0) + s[i].E[1] * Expr(2.0)) * Expr(1.0 / N); }
    auto cubic = [](const E3 &p, const E3 &d, const E3 &q, const E3 &e) { Line l; l.c[0] = p; l.c[1] = d; l.c[2] = (q - p) * Expr(3.0) - d * Expr(2.0) - e; l.c[3] = (p - q) * Expr(2.0) + d + e; l.c[4] = E3(0, 0, 0); return l; };
    if (less != 1) a = a * Expr(less), b = b * Expr(less);
    for (int i = 0; i < N; i++) { T.push_back(a * Expr(std::cos(i * step)) + b * Expr(std::sin(i * step))); const E3 side = b * Expr(std::cos(i * step) * std::sin(step)) - a * Expr(std::sin(i * step) * std::sin(step)); Line l = cubic(s[i].C[1], s[i].E[1], O, -T[i]); const E3 k = (bow - l.at(1, 2)) * Expr(0.5); l.c[2] = l.c[2] + k; l.c[3] = l.c[3] - k * Expr(2.0); l.c[4] = k; line.push_back(l); W.push_back(cubic(s[i].D[1] * Expr(0.5), s[i].dm * Expr(0.5), side, E3(0, 0, 0))); }
  }
  // Control points between the breaks of p: of values at its places, of the powers of x, of line i and of the derivative across it on the face before (1) or after it (-1),
  // W sign + c line', c = cosD x^2 (3 - 2 x)
  std::vector<Weights> inv; std::vector<E3> net(const Pieces &p, const std::vector<E3> &y) { if (inv.empty()) for (auto &r : p.inv) inv.emplace_back(m.g, r); std::vector<E3> r{y[0]}; for (size_t i = 0; i + 1 < p.b.size(); i++) { for (int j = 1; j < p.p; j++) r.push_back(inv[j]([&](size_t k) -> const E3 & { return y[i * p.p + k]; })); r.push_back(y[(i + 1) * p.p]); } return r; }
  static std::vector<std::array<double, 7>> powers(const Pieces &p) { auto of = [](double x) { std::array<double, 7> r; r[0] = 1; for (int k = 1; k < 7; k++) r[k] = r[k - 1] * x; return r; }; std::vector<std::array<double, 7>> t, r(p.t.size()); for (double x : p.t) t.push_back(of(x));
    for (size_t i = 0; i + 1 < p.b.size(); i++) for (int j = 0; j <= p.p; j++) { auto &q = r[i * p.p + j]; if (j == 0 || j == p.p) { q = of(p.b[i + (j > 0)]); continue; } q.fill(0); for (int a = 0; a <= p.p; a++) for (int k = 0; k < 7; k++) q[k] += p.inv[j][a] * t[i * p.p + a][k]; } return r; }
  void lines(int i, double sign, const std::vector<std::array<double, 7>> &x, std::vector<E3> &at, std::vector<E3> &beside) const {
    for (auto &q : x) { Weights a(m.g, {q[0], q[1], q[2], q[3], q[4]}); at.push_back(a([&](size_t k) -> const E3 & { return line[i].c[k]; })); std::vector<double> w; for (int k = 0; k < 4; k++) w.push_back(sign * q[k]); for (int k = 1; k < 5; k++) w.push_back(cosD * k * (3 * q[k + 1] - 2 * q[k + 2])); Weights b(m.g, w); beside.push_back(b([&](size_t k) -> const E3 & { return k < 4 ? W[i].c[k] : line[i].c[k - 3]; })); } }

  // breaks of the halves of the sides: at knots of the border and of the neighbour, and where the interpolation asks for more
  std::vector<double> breaks(int i, int half) {
    std::vector<double> b{0}; const Curve<double> c = m.ev().curve(S[i].curve); if (c.type == CT::Nurbs) for (double k : *c.k) { double t = S[i].rev ? 1 - k : k; t = half ? 2 * (1 - t) : 2 * t; if (t > 1e-6 && t < 1 - 1e-6) b.push_back(t); }
    std::sort(b.begin(), b.end()); b.erase(std::unique(b.begin(), b.end(), [](double x, double y) { return y - x < 1e-9; }), b.end()); b.push_back(1); double worst = 0; const Num q = numbers(i);
    b = refined(b, DEG, 1e-11 * size, 4, [&](double x) { V3 C; const V3 E = across(i, half ? 1 - x / 2 : x / 2, q, C); return std::vector<V3>{C, E * 0.01}; }, worst);      // E holds a derivative of the border, which is less accurate
    if (worst > 1e-8 * size) throw std::invalid_argument("the border could not be represented accurately enough"); return b; }

  // face at the corner between the sides i - 1 and i
  Surf<Expr> face(int i, const Pieces &pu, const Pieces &pv) {
    const int h = prev(i); const Side &a = s[i], &b = s[h]; std::vector<E3> cu[4], cv[4]; const auto xu = powers(pu), xv = powers(pv);      // functions of u (borders v = 0, v = 1) and of v (u = 0, u = 1): value and derivative across, by control points
    for (int e = 0; e < 2; e++) { const Pieces &p = e ? pv : pu; std::vector<E3> C(p.t.size()), E(p.t.size()); for (size_t k = 0; k < p.t.size(); k++) E[k] = across(e ? h : i, e ? 1 - p.t[k] / 2 : p.t[k] / 2, C[k]); (e ? cv : cu)[0] = net(p, C); (e ? cv : cu)[1] = net(p, E); }
    lines(h, -1, xu, cu[2], cu[3]); lines(i, 1, xv, cv[2], cv[3]);
    const Expr half(0.5); const E3 X[4][4] = {{a.C[0], a.E[0], b.C[1], b.D[1] * -half}, {b.E[2], twist[i], b.E[1], b.dm * -half}, {a.C[1], a.E[1], O, -T[i]}, {a.D[1] * half, a.dm * half, -T[h], bow * Expr(cosD)}};      // u: 0, d/du at 0, 1, d/du at 1; v the same
    auto weights = [&](const std::vector<std::array<double, 7>> &x) { std::vector<Weights> r; for (auto &q : x) { std::vector<double> w{q[0] - 3 * q[2] + 2 * q[3], q[1] - 2 * q[2] + q[3], 3 * q[2] - 2 * q[3], q[3] - q[2]}; for (double &v : w) if (std::fabs(v) < 1e-15) v = 0; r.emplace_back(m.g, w); } return r; };      // the cubics of Hermite
    auto wu = weights(xu), wv = weights(xv); for (int k = 0; k < 4; k++) for (size_t j = 0; j < wv.size(); j++) cv[k][j] = cv[k][j] - wv[j]([&](size_t l) -> const E3 & { return X[k][l]; });
    Surf<Expr> F; F.type = ST::Nurbs; F.pu = F.pv = DEG; F.nu = (int)pu.t.size(); F.nv = (int)pv.t.size(); F.ku = std::make_shared<std::vector<double>>(pu.K); F.kv = std::make_shared<std::vector<double>>(pv.K); F.cp.reserve(F.nu * F.nv);
    for (int x = 0; x < F.nu; x++) for (int y = 0; y < F.nv; y++) F.cp.push_back(wv[y]([&](size_t k) -> const E3 & { return cu[k][x]; }) + wu[x]([&](size_t k) -> const E3 & { return cv[k][y]; }));
    return F; }

  Body build() {
    if (N < 3) throw std::invalid_argument("a hole needs at least three sides"); build_lines(); std::vector<Pieces> p[2]; for (int i = 0; i < N; i++) for (int e = 0; e < 2; e++) p[e].emplace_back(breaks(i, e), DEG);
    std::vector<int> id; for (int i = 0; i < N; i++) id.push_back(m.add_surf(face(i, p[0][i], p[1][prev(i)]))); report(id);
    const int c = m.add_vertex(O); std::vector<int> e; auto ends = [&](int i, int k) { const Edge &q = m.E[S[i].half[k]]; return S[i].rev ? std::make_pair(q.v1, q.v0) : std::make_pair(q.v0, q.v1); };
    for (int i = 0; i < N; i++) { const auto &l = line[i].c; Curve<Expr> k; k.type = CT::Nurbs; k.p = 4; k.k = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 0, 0, 0, 1, 1, 1, 1, 1}); const double B[5][5] = {{1}, {1, 0.25}, {1, 0.5, 1.0 / 6}, {1, 0.75, 0.5, 0.25}, {1, 1, 1, 1, 1}}; for (auto &r : B) { E3 x(0, 0, 0); for (int j = 0; j < 5; j++) if (r[j] != 0) x = x + l[j] * Expr(r[j]); k.cp.push_back(x); } e.push_back(m.add_edge(m.add_curve(k), ends(i, 0).second, c, 0, 1)); }
    // the places of the borders in the charts are known: no need to search for them. x: 0 to 1 along a line, or twice the way along a side
    auto known = [&](int f, int edge, auto at) { const Edge &E = m.E[edge]; std::vector<V2> r; for (double t : E.pf) r.push_back(at(E.t0 + (E.t1 - E.t0) * t)); m.euv[(long long)f << 32 | (unsigned)edge] = r; }; auto way = [&](int i, double t) { return 2 * (S[i].rev ? 1 - t : t); };
    for (int i = 0; i < N; i++) { const int h = prev(i); known(id[i], S[i].half[0], [&](double t) { return V2{way(i, t), 0}; }); known(id[i], S[h].half[1], [&](double t) { return V2{0, 2 - way(h, t)}; }); known(id[i], e[i], [](double t) { return V2{1, t}; }); known(id[i], e[h], [](double t) { return V2{t, 1}; }); }
    Body b; for (int i = 0; i < N; i++) { const int h = prev(i); b.faces.push_back(m.add_face(id[i], {{{S[i].half[0], S[i].rev}, {e[i], false}, {e[h], true}, {S[h].half[1], S[h].rev}}}, {"fill"})); } return b; }

  // Shorter derivatives can turn a fold into a crease: no normal flips, but the surface is no rounding. Radii of curvature below 1/100 of the hole are refused.
  void creased(const Surf<double> &F) const {
    constexpr int K = 60; std::vector<AlongU> U; for (int b = 0; b <= K; b++) U.emplace_back(F, double(b) / K); std::vector<V3> n(K + 1), X(K + 1);
    for (int a = 0; a <= K; a++) { Row<double> R(F, double(a) / K, 1); for (int b = 0; b <= K; b++) { V3 d[3][3]; R.derivs(U[b], d); const V3 q = unit(cross(d[1][0], d[0][1])), Y = d[0][0]; auto sharp = [&](int k) { return norm(q - n[k]) * size > 100 * norm(Y - X[k]); }; if ((b && sharp(b - 1)) || (a && sharp(b))) throw Fold("crease"); n[b] = q; X[b] = Y; } } }

  void report(const std::vector<int> &id) {
    auto angle = [](const V3 &a, const V3 &b) { return std::asin(std::min(1.0, norm(cross(unit(a), unit(b))))); }; constexpr int K = 20; std::vector<std::array<V3, K + 1>> u1(N), v1(N);      // normals along the lines u = 1 and v = 1
    for (int i = 0; i < N; i++) { const int h = prev(i); const auto &F = m.ev().surf(id[i]), &G0 = m.ev().surf(S[i].surf), &G1 = m.ev().surf(S[h].surf); const auto &c0 = m.ev().curve(S[i].curve), &c1 = m.ev().curve(S[h].curve);
      const AlongU left(F, 0), right(F, 1); Row<double> low(F, 0, 1), high(F, 1, 1); auto normal = [](Row<double> &R, const AlongU &U, V3 &X) { V3 d[3][3]; R.derivs(U, d); X = d[0][0]; return cross(d[1][0], d[0][1]); };
      for (int k = 0; k <= K; k++) { const double x = double(k) / K; const AlongU at(F, x); Row<double> row(F, x, 1); V3 X; u1[i][k] = normal(row, right, X); v1[i][k] = normal(high, at, X);
        for (int e = 0; e < 2; e++) { const double t = e ? 1 - x / 2 : x / 2; const V3 Y = (e ? c1 : c0).template eval<double>(S[e ? h : i].rev ? 1 - t : t), n = e ? normal(row, left, X) : normal(low, at, X); const auto &G = e ? G1 : G0; const V2 q = project(G, Y); rep.position = std::max(rep.position, norm(X - Y)); rep.angle = std::max(rep.angle, angle(n, G.normal(q.u, q.v))); } }
      // the normal must not flip between neighbouring places
      std::vector<AlongU> U; for (int b = 0; b <= 12; b++) U.emplace_back(F, b / 12.0);
      V3 last[13]; for (int a = 0; a <= 12; a++) { Row<double> R(F, a / 12.0, 1); for (int b = 0; b <= 12; b++) { V3 d[3][3]; R.derivs(U[b], d); const V3 &X = d[0][0], n = cross(d[1][0], d[0][1]); if (!(norm(n) > 1e-9 * size * size) || (b && dot(n, last[b - 1]) <= 0) || (a && dot(n, last[b]) <= 0)) { char t[160]; std::snprintf(t, sizeof t, "the patch would fold near (%.6g, %.6g, %.6g)", X.x, X.y, X.z); throw Fold(t); } last[b] = n; } }
      if (less != 1) creased(F); }
    for (int i = 0; i < N; i++) for (int k = 0; k <= K; k++) rep.inner_angle = std::max(rep.inner_angle, angle(u1[i][k], v1[next(i)][k])); }
};
}  // namespace
Body mk_hole(Model &m, const std::vector<HoleSide> &sides, FillReport &r) {
  // Every factor gives a patch without kinks. Where convex and concave edges alternate the usual one can fold, shorter derivatives sometimes do not. The first
  // message is kept: it names the place in the usual patch.
  std::string why; for (double less : {1.0, 0.7, 0.5}) try { Hole h(m, sides, less); Body b = h.build(); r = h.rep; return b; } catch (const Fold &x) { if (why.empty()) why = x.what(); }
  throw std::invalid_argument(why); }
}  // namespace sc
