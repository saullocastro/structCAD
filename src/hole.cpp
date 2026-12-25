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
namespace sc {
namespace {
constexpr int DEG = 9;
E3 lit(const V3 &v) { return E3(Expr(v.x), Expr(v.y), Expr(v.z)); }
// cubics with value and derivative (1, 0), (0, 1) at 0, then at 1
double blend(int k, double x) { const double y = 1 - x; return k == 0 ? (1 + 2 * x) * y * y : k == 1 ? x * y * y : k == 2 ? x * x * (3 - 2 * x) : -x * x * y; }
struct Line { E3 c[5]; E3 at(double x, int o = 0) const { E3 r(0, 0, 0); for (int k = 4; k >= o; k--) { double f = 1; for (int q = 0; q < o; q++) f *= k - q; r = r * Expr(x) + c[k] * Expr(f); } return r; } };      // polynomial

struct Hole {
  Model &m; const std::vector<HoleSide> &S; const int N; double size = 0; FillReport rep;
  struct Side { Curve<Expr> c; E3 C[3], D[3], E[3], dm; Expr h[3], g[3], dh[2], dg[2]; double turn = 1; std::array<V2, 3> foot; bool known = false; };      // foot: chart positions on a spline neighbour; at the start, the middle and the end: point, derivative, derivative E across; dh, dg at the ends, dm the derivative of E in the middle
  std::vector<Side> s; std::vector<Line> line, W; std::vector<E3> T, twist; E3 O, bow; double cosD;
  Hole(Model &m_, const std::vector<HoleSide> &q) : m(m_), S(q), N((int)q.size()) {}
  int next(int i) const { return (i + 1) % N; } int prev(int i) const { return (i + N - 1) % N; }

  // point, derivative and unit vector across the side in the tangent plane, towards the hole
  void frame(int i, double t, E3 &C, E3 &D, E3 &A) const { const Side &q = s[i]; const Expr x(S[i].rev ? 1 - t : t); C = q.c.template eval<Expr>(x); D = q.c.d1(x); if (S[i].rev) D = -D; const double a = (1 - t) * (1 - 2 * t), b = 4 * t * (1 - t), c = t * (2 * t - 1); const V2 near = q.foot[0] * a + q.foot[1] * b + q.foot[2] * c; A = unit(cross(surface_at(m, S[i].surf, C, q.known ? &near : nullptr, false).n, D)) * Expr(q.turn); }
  // E = h A + g D: through the values at the ends and in the middle, with the given derivatives at the ends
  static Expr comp(const Expr *v, const Expr *d, double t) { const double p = t * (1 - t) * (1 - 2 * t); return v[0] * Expr((1 - t) * (1 - 2 * t)) + v[1] * Expr(4 * t * (1 - t)) - v[2] * Expr(t * (1 - 2 * t)) + (d[0] - natural(v, 0)) * Expr(p * (1 - t)) + (d[1] - natural(v, 1)) * Expr(p * t); }
  static Expr natural(const Expr *v, int end) { return end ? v[0] - v[1] * Expr(4.0) + v[2] * Expr(3.0) : v[1] * Expr(4.0) - v[0] * Expr(3.0) - v[2]; }
  E3 across(int i, double t, E3 *C = nullptr) const { E3 X, D, A; frame(i, t, X, D, A); if (C) *C = X; return A * comp(s[i].h, s[i].dh, t) + D * comp(s[i].g, s[i].dg, t); }

  void build_lines() {
    s.resize(N); for (int i = 0; i < N; i++) { s[i].c = m.curves[S[i].curve]; if (const Surf<double> &f = m.ev().surf(S[i].surf); f.type == ST::Nurbs) { const auto &c = m.ev().curve(S[i].curve); for (int k = 0; k < 3; k++) s[i].foot[k] = project(f, c.template eval<double>(S[i].rev ? 1 - 0.5 * k : 0.5 * k)); s[i].known = true; } for (int k = 0; k <= 8; k++) size = std::max(size, norm(m.ev().curve(S[i].curve).template eval<double>(k / 8.0) - m.ev().curve(S[0].curve).template eval<double>(0))); }
    // A and D at the ends and in the middle, with their derivatives from Chebyshev points close by
    const int K = 8; const double wide = 0.12; struct Place { E3 A, D, dA, dD; }; std::vector<std::array<Place, 3>> F(N); for (int i = 0; i < N; i++) for (int e = 0; e < 3; e++) { const double t = 0.5 * e, lo = e == 0 ? 0 : e == 1 ? 0.5 - wide / 2 : 1 - wide; std::vector<E3> a, d; Place &p = F[i][e]; for (int k = 0; k <= K; k++) { const double x = 0.5 * (1 + cheb_point(K, k)); const bool here = k == e * K / 2; E3 C; a.emplace_back(); d.emplace_back(); frame(i, here ? t : lo + wide * x, C, d.back(), a.back()); if (here) s[i].C[e] = C, s[i].D[e] = p.D = d.back(), p.A = a.back(); }
      auto r = cheb_row(K, e - 1.0, 1); for (double &x : r) x *= 2 / wide; p.dA = comb(r, a); p.dD = comb(r, d); }
    E3 mean(0, 0, 0); for (auto &q : s) mean = mean + q.C[1] * Expr(1.0 / N);
    for (int i = 0; i < N; i++) { Side &q = s[i]; q.E[0] = s[prev(i)].D[2] * Expr(-0.5); q.E[2] = s[next(i)].D[0] * Expr(0.5); if (dot(val(F[i][0].A), val(q.E[0])) < 0) { q.turn = -1; for (auto &p : F[i]) p.A = -p.A, p.dA = -p.dA; }
      const E3 way = mean - q.C[1]; for (int e = 0; e < 3; e += 2) { const E3 &a = F[i][e].A, &d = q.D[e]; q.h[e] = dot(q.E[e], a); q.g[e] = dot(q.E[e], d) / dot(d, d); if (!(val(q.h[e]) > 1e-3 * norm(val(q.E[e])))) throw std::invalid_argument("two borders are nearly in line at a corner"); }
      q.h[1] = norm(way); q.g[1] = Expr(0.0); q.E[1] = F[i][1].A * q.h[1]; }
    // The mixed derivative at a corner of the hole. The two sides would have different ones on their own. Of each side the part along its own direction is kept (this gave the
    // fewest folds of the possible choices in random corners); normal to both they agree if the neighbours fit together.
    auto own = [&](int i, int e) { const Side &q = s[i]; const Place &p = F[i][2 * e]; return p.A * natural(q.h, e) + p.dA * q.h[2 * e] + p.D * natural(q.g, e) + p.dD * q.g[2 * e]; };
    for (int i = 0; i < N; i++) { const E3 x = own(i, 0), y = -own(prev(i), 1), &a = F[i][0].A, b = unit(s[i].D[0]), n = cross(a, b); twist.push_back((a * dot(a, y) + b * dot(b, x) + n * (dot(n, x + y) * Expr(0.5))) * Expr(0.5)); }
    for (int i = 0; i < N; i++) { Side &q = s[i]; for (int e = 0; e < 2; e++) { const E3 r = twist[e ? next(i) : i] * Expr(e ? -2.0 : 2.0) - F[i][2 * e].dA * q.h[2 * e] - F[i][2 * e].dD * q.g[2 * e]; q.dh[e] = dot(r, F[i][2 * e].A); q.dg[e] = dot(r, q.D[2 * e]) / dot(q.D[2 * e], q.D[2 * e]); }
      auto middle = [&](const Expr *v, const Expr *d) { return v[2] - v[0] - ((d[0] - natural(v, 0)) + (d[1] - natural(v, 1))) * Expr(0.25); }; q.dm = F[i][1].A * middle(q.h, q.dh) + F[i][1].dA * q.h[1] + q.D[1] * middle(q.g, q.dg) + F[i][1].dD * q.g[1]; }
    // centre: every line would be a parabola there; the derivatives T_i come as close to them as the condition at the centre allows
    O = E3(0, 0, 0); for (auto &q : s) O = O + (q.C[1] + q.E[1] * Expr(0.5)) * Expr(1.0 / N); const double step = 2 * PI / N; cosD = std::cos(step); E3 a(0, 0, 0), b(0, 0, 0); bow = E3(0, 0, 0);
    for (int i = 0; i < N; i++) { const E3 t = (s[i].C[1] - O) * Expr(2.0) + s[i].E[1]; a = a + t * Expr(2 * std::cos(i * step) / N); b = b + t * Expr(2 * std::sin(i * step) / N); bow = bow + ((s[i].C[1] - O) * Expr(6.0) + s[i].E[1] * Expr(2.0)) * Expr(1.0 / N); }
    auto cubic = [](const E3 &p, const E3 &d, const E3 &q, const E3 &e) { Line l; l.c[0] = p; l.c[1] = d; l.c[2] = (q - p) * Expr(3.0) - d * Expr(2.0) - e; l.c[3] = (p - q) * Expr(2.0) + d + e; l.c[4] = E3(0, 0, 0); return l; };
    for (int i = 0; i < N; i++) { T.push_back(a * Expr(std::cos(i * step)) + b * Expr(std::sin(i * step))); const E3 side = b * Expr(std::cos(i * step) * std::sin(step)) - a * Expr(std::sin(i * step) * std::sin(step)); Line l = cubic(s[i].C[1], s[i].E[1], O, -T[i]); const E3 k = (bow - l.at(1, 2)) * Expr(0.5); l.c[2] = l.c[2] + k; l.c[3] = l.c[3] - k * Expr(2.0); l.c[4] = k; line.push_back(l); W.push_back(cubic(s[i].D[1] * Expr(0.5), s[i].dm * Expr(0.5), side, E3(0, 0, 0))); }
  }
  E3 beside(int i, double x, double sign) const { return W[i].at(x) * Expr(sign) + line[i].at(x, 1) * Expr(cosD * x * x * (3 - 2 * x)); }      // derivative across a line, on the face before (1) and after it (-1)

  // breaks of the halves of the sides: at knots of the border and of the neighbour, and where the interpolation asks for more
  std::vector<double> breaks(int i, int half) {
    std::vector<double> b{0}; const Curve<double> c = m.ev().curve(S[i].curve); if (c.type == CT::Nurbs) for (double k : *c.k) { double t = S[i].rev ? 1 - k : k; t = half ? 2 * (1 - t) : 2 * t; if (t > 1e-6 && t < 1 - 1e-6) b.push_back(t); }
    std::sort(b.begin(), b.end()); b.erase(std::unique(b.begin(), b.end(), [](double x, double y) { return y - x < 1e-9; }), b.end()); b.push_back(1); double worst = 0; Scratch keep(m);
    b = refined(b, DEG, 1e-11 * size, 4, [&](double x) { Scratch t(m); E3 C; const E3 E = across(i, half ? 1 - x / 2 : x / 2, &C); return std::vector<V3>{val(C), val(E) * 0.01}; }, worst);      // E holds a derivative of the border, which is less accurate
    if (worst > 1e-8 * size) throw std::invalid_argument("the border could not be represented accurately enough"); return b; }

  // face at the corner between the sides i - 1 and i
  Surf<Expr> face(int i, const Pieces &pu, const Pieces &pv) const {
    const int h = prev(i); const Side &a = s[i], &b = s[h]; std::vector<E3> U[4], V[4];      // functions of u (borders v = 0, v = 1) and of v (u = 0, u = 1): value and derivative across
    for (double x : pu.t) { E3 C; const E3 E = across(i, x / 2, &C); U[0].push_back(C); U[1].push_back(E); U[2].push_back(line[h].at(x)); U[3].push_back(beside(h, x, -1)); }
    for (double x : pv.t) { E3 C; const E3 E = across(h, 1 - x / 2, &C); V[0].push_back(C); V[1].push_back(E); V[2].push_back(line[i].at(x)); V[3].push_back(beside(i, x, 1)); }
    const Expr half(0.5); const E3 X[4][4] = {{a.C[0], a.E[0], b.C[1], b.D[1] * -half}, {b.E[2], twist[i], b.E[1], b.dm * -half}, {a.C[1], a.E[1], O, -T[i]}, {a.D[1] * half, a.dm * half, -T[h], bow * Expr(cosD)}};      // u: 0, d/du at 0, 1, d/du at 1; v the same
    auto weights = [](const Pieces &p) { std::vector<std::array<double, 4>> r(p.t.size()); for (int k = 0; k < 4; k++) { std::vector<E3> y; for (double x : p.t) y.push_back(E3(Expr(blend(k, x)), Expr(0.0), Expr(0.0))); y = p(y); for (size_t j = 0; j < y.size(); j++) r[j][k] = val(y[j]).x; } return r; };
    const auto wu = weights(pu), wv = weights(pv); std::vector<E3> cu[4], cv[4]; for (int k = 0; k < 4; k++) cu[k] = pu(U[k]), cv[k] = pv(V[k]); for (int k = 0; k < 4; k++) for (size_t j = 0; j < cv[k].size(); j++) for (int l = 0; l < 4; l++) if (wv[j][l] != 0) cv[k][j] = cv[k][j] - X[k][l] * Expr(wv[j][l]);
    Surf<Expr> F; F.type = ST::Nurbs; F.pu = F.pv = DEG; F.nu = (int)pu.t.size(); F.nv = (int)pv.t.size(); F.ku = std::make_shared<std::vector<double>>(pu.K); F.kv = std::make_shared<std::vector<double>>(pv.K);
    for (int x = 0; x < F.nu; x++) for (int y = 0; y < F.nv; y++) { E3 p(0, 0, 0); for (int k = 0; k < 4; k++) { if (std::fabs(wv[y][k]) > 1e-15) p = p + cu[k][x] * Expr(wv[y][k]); if (std::fabs(wu[x][k]) > 1e-15) p = p + cv[k][y] * Expr(wu[x][k]); } F.cp.push_back(p); }
    return F; }

  Body build() {
    if (N < 3) throw std::invalid_argument("a hole needs at least three sides"); build_lines(); std::vector<Surf<Expr>> F; std::vector<Pieces> p[2]; for (int i = 0; i < N; i++) for (int e = 0; e < 2; e++) p[e].emplace_back(breaks(i, e), DEG);
    for (int i = 0; i < N; i++) F.push_back(face(i, p[0][i], p[1][prev(i)])); report(F);
    const int c = m.add_vertex(O); std::vector<int> e; auto ends = [&](int i, int k) { const Edge &q = m.E[S[i].half[k]]; return S[i].rev ? std::make_pair(q.v1, q.v0) : std::make_pair(q.v0, q.v1); };
    for (int i = 0; i < N; i++) { const auto &l = line[i].c; Curve<Expr> k; k.type = CT::Nurbs; k.p = 4; k.k = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 0, 0, 0, 1, 1, 1, 1, 1}); const double B[5][5] = {{1}, {1, 0.25}, {1, 0.5, 1.0 / 6}, {1, 0.75, 0.5, 0.25}, {1, 1, 1, 1, 1}}; for (auto &r : B) { E3 x(0, 0, 0); for (int j = 0; j < 5; j++) if (r[j] != 0) x = x + l[j] * Expr(r[j]); k.cp.push_back(x); } e.push_back(m.add_edge(m.add_curve(k), ends(i, 0).second, c, 0, 1)); }
    Body b; for (int i = 0; i < N; i++) { const int h = prev(i); b.faces.push_back(m.add_face(m.add_surf(F[i]), {{{S[i].half[0], S[i].rev}, {e[i], false}, {e[h], true}, {S[h].half[1], S[h].rev}}}, {"fill"})); } return b; }

  void report(const std::vector<Surf<Expr>> &FE) {
    std::vector<Surf<double>> F; for (auto &f : FE) F.push_back(f.map([](const auto &v) { return val(v); })); auto normal = [&](int i, double u, double v, V3 *X = nullptr) { V3 d[3][3]; F[i].derivs(u, v, 1, d); if (X) *X = d[0][0]; return cross(d[1][0], d[0][1]); }; auto angle = [](const V3 &a, const V3 &b) { return std::asin(std::min(1.0, norm(cross(unit(a), unit(b))))); };
    for (int i = 0; i < N; i++) { const int h = prev(i); const auto &G0 = m.ev().surf(S[i].surf), &G1 = m.ev().surf(S[h].surf); const auto &c0 = m.ev().curve(S[i].curve), &c1 = m.ev().curve(S[h].curve);
      for (int k = 0; k <= 20; k++) { const double x = k / 20.0; for (int e = 0; e < 2; e++) { const double t = e ? 1 - x / 2 : x / 2; const V3 Y = (e ? c1 : c0).template eval<double>(S[e ? h : i].rev ? 1 - t : t); V3 X; const V3 n = e ? normal(i, 0, x, &X) : normal(i, x, 0, &X); const auto &G = e ? G1 : G0; const V2 q = project(G, Y); rep.position = std::max(rep.position, norm(X - Y)); rep.angle = std::max(rep.angle, angle(n, G.normal(q.u, q.v))); }
        rep.inner_angle = std::max(rep.inner_angle, angle(normal(i, 1, x), normal(next(i), x, 1))); }
      // the normal must not flip between neighbouring places
      V3 last[13]; for (int a = 0; a <= 12; a++) for (int b = 0; b <= 12; b++) { V3 X; const V3 n = normal(i, a / 12.0, b / 12.0, &X); if (!(norm(n) > 1e-9 * size * size) || (b && dot(n, last[b - 1]) <= 0) || (a && dot(n, last[b]) <= 0)) { char t[160]; std::snprintf(t, sizeof t, "the patch would fold near (%.6g, %.6g, %.6g)", X.x, X.y, X.z); throw std::invalid_argument(t); } last[b] = n; } } }
};
}  // namespace
Body mk_hole(Model &m, const std::vector<HoleSide> &sides, FillReport &r) { Hole h(m, sides); Body b = h.build(); r = h.rep; return b; }
}  // namespace sc
