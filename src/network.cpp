// Surfaces from a net of curves (Gordon); four boundary curves are the smallest net (Coons).
//   S(u, v) = sum_i a_i(v) C_i(u) + sum_j b_j(u) D_j(v) - sum_ij a_i(v) b_j(u) P_ij
// a, b: splines that are 1 at their own curve and 0 at the others. The curves enter by arc length, with maps that bring all their crossings
// to the same, evenly spaced parameters. Crossings are expressions, so the parametrisation follows the design.
#include "fill.hpp"
#include "pieces.hpp"
namespace sc {
namespace {
// Degree 9 from 0 to 1 with slopes a, b and no second to fourth derivatives at the ends, so that curves of the net stay smooth where others cross them.
// Monotone for slopes up to 1.6
const double H0[] = {0, 1, 0, 0, 0, -70, 224, -280, 160, -35}, H1[] = {0, 0, 0, 0, 0, -56, 196, -260, 155, -35}, HS[] = {0, 0, 0, 0, 0, 126, -420, 540, -315, 70};
double horner(const double *c, double t) { double r = 0; for (int i = 9; i >= 0; i--) r = r * t + c[i]; return r; }
template <class S> S ease(const S &a, const S &b, double t) { return a * S(horner(H0, t)) + b * S(horner(H1, t)) + S(horner(HS, t)); }
// slope between intervals of lengths l and r, relative to the length d of one of them; at most sqrt(2)
template <class S> S mean(const S &l, const S &r, const S &d) { using std::sqrt; return l * r * sqrt(S(2.0) / (l * l + r * r)) / d; }

struct Line {                                               // one curve of the net; without an edge: a point
  std::vector<Arclen> a; E3 P; std::vector<Expr> s;          // places of the crossings
  bool even(int k) const { const int n = (int)s.size() - 1; auto one = [&](int j) { return j == 0 || j == n || (s[j - 1].isconst() && s[j].isconst() && s[j + 1].isconst() && std::fabs(s[j + 1].c - 2 * s[j].c + s[j - 1].c) < 1e-14); }; return one(k) && one(k + 1); }      // for every design, not only now
  E3 at(double u) const {                                   // the crossings lie at 0, 1 / n, .. 1
    if (a.empty()) return P; const int n = (int)s.size() - 1, k = std::min(n - 1, (int)std::floor(u * n + 1e-12)); const double t = u * n - k; const bool e0 = t < 1e-14, e1 = t > 1 - 1e-14; if (e0 || e1) return a[0].at(s[k + (e1 ? 1 : 0)]);
    const Expr d = s[k + 1] - s[k]; auto slope = [&](int j) { return j == 0 || j == n ? Expr(1.0) : mean(s[j] - s[j - 1], s[j + 1] - s[j], d); }; return a[0].at(s[k] + d * (even(k) ? Expr(t) : ease(slope(k), slope(k + 1), t))); }
  V3 now(double u) const {
    if (a.empty()) return val(P); const int n = (int)s.size() - 1, k = std::min(n - 1, (int)std::floor(u * n + 1e-12)); const double t = u * n - k, d = s[k + 1].c - s[k].c; auto slope = [&](int j) { return j == 0 || j == n ? 1.0 : mean(s[j].c - s[j - 1].c, s[j + 1].c - s[j].c, d); }; return a[0].now(s[k].c + d * (even(k) ? t : ease(slope(k), slope(k + 1), t))); }
  std::vector<double> breaks() const { std::vector<double> r; if (a.empty()) return r; const int n = (int)s.size() - 1; for (double x : a[0].breaks) { int k = 0; while (k < n - 1 && x > s[k + 1].c) k++; const double d = s[k + 1].c - s[k].c; auto sl = [&](int j) { return j == 0 || j == n ? 1.0 : mean(s[j].c - s[j - 1].c, s[j + 1].c - s[j].c, d); };
      double lo = 0, hi = 1; for (int i = 0; i < 60; i++) { const double t = 0.5 * (lo + hi); (s[k].c + d * (even(k) ? t : ease(sl(k), sl(k + 1), t)) < x ? lo : hi) = t; } r.push_back((k + lo) / n); } return r; } };

struct Net {
  Model &m; double size = 0, gap = 0; std::vector<Line> C, D; std::vector<std::vector<E3>> P;
  std::string where(const V3 &x) const { char t[96]; std::snprintf(t, sizeof t, "(%.6g, %.6g, %.6g)", x.x, x.y, x.z); return t; }

  // place where curve a comes closest to curve b
  Expr crossing(const Arclen &a, const Arclen &b, const char *na, int i, const char *nb, int j) {
    double s = 0, t = 0; { const int n = 24; double best = 1e300; std::vector<V3> X, Y; for (int k = 0; k <= n; k++) X.push_back(a.now(double(k) / n)), Y.push_back(b.now(double(k) / n)); for (int k = 0; k <= n; k++) for (int l = 0; l <= n; l++) if (norm(X[k] - Y[l]) < best) best = norm(X[k] - Y[l]), s = double(k) / n, t = double(l) / n;
    auto step = [&](double &s, double &t) { V3 T, U; const V3 r = a.now(s, &T) - b.now(t, &U), x = T * a.L, y = U * b.L; const double c = dot(x, y), D = a.L * a.L * b.L * b.L - c * c; if (!(D > 1e-8 * a.L * a.L * b.L * b.L)) return; const double p = dot(r, x), q = dot(r, y); s = std::min(1.0, std::max(0.0, s + (q * c - p * b.L * b.L) / D)); t = std::min(1.0, std::max(0.0, t + (q * a.L * a.L - p * c) / D)); }; for (int k = 0; k < 40; k++) { const double s0 = s, t0 = t; step(s, t); if (std::fabs(s - s0) + std::fabs(t - t0) < 1e-15) break; }
    for (double *z : {&s, &t}) if (*z < 1e-7) *z = 0; else if (*z > 1 - 1e-7) *z = 1; const V3 x = a.now(s), y = b.now(t); gap = std::max(gap, norm(x - y)); if (norm(x - y) > 1e-6 * size) throw std::invalid_argument("net of curves: curve " + std::to_string(i) + " of " + na + " and curve " + std::to_string(j) + " of " + nb + " do not meet; the smallest distance is " + std::to_string(norm(x - y)) + " at " + where(x)); }
    if (s == 0 || s == 1) return Expr(s); E3 T, U; const E3 r = a.at(Expr(s), &T) - b.at(Expr(t), &U); const Expr c = dot(T, U); return Expr(s) + (dot(r, U) * c - dot(r, T)) / ((Expr(1.0) - c * c) * a.length()); }

  void cross(const std::vector<int> &us, const std::vector<int> &vs) {
    for (int e : us) size = std::max(size, m.E[e].len); for (int e : vs) size = std::max(size, m.E[e].len);
    for (int e : us) C.push_back({{Arclen(m, e, false)}, E3(), {}}); for (int e : vs) D.push_back({{Arclen(m, e, false)}, E3(), {}});
    // all curves in the direction of the first of the others
    auto turn = [&](std::vector<Line> &A, const std::vector<int> &ids, const Line &first, const Line &last, int nl, const char *na, const char *nb) { for (size_t i = 0; i < A.size(); i++) { const double s0 = crossing(A[i].a[0], first.a[0], na, (int)i, nb, 0).c, s1 = crossing(A[i].a[0], last.a[0], na, (int)i, nb, nl).c; if (s0 > s1) { A[i].a.clear(); A[i].a.emplace_back(m, ids[i], true); } } };
    turn(C, us, D.front(), D.back(), (int)D.size() - 1, "u", "v"); turn(D, vs, C.front(), C.back(), (int)C.size() - 1, "v", "u");
    auto places = [&](std::vector<Line> &A, const std::vector<Line> &B, const char *na, const char *nb) { for (size_t i = 0; i < A.size(); i++) { for (size_t j = 0; j < B.size(); j++) { const Expr s = crossing(A[i].a[0], B[j].a[0], na, (int)i, nb, (int)j); if (j && !(s.c > A[i].s.back().c + 1e-6)) throw std::invalid_argument(std::string("net of curves: curve ") + std::to_string(i) + " of " + na + " does not cross the curves of " + nb + " in their order"); A[i].s.push_back(s); } if (!(A[i].s.front().isconst() && A[i].s.front().c == 0 && A[i].s.back().isconst() && A[i].s.back().c == 1)) throw std::invalid_argument(std::string("net of curves: curve ") + std::to_string(i) + " of " + na + " must start and end on the first and last curve of " + nb); } };
    places(C, D, "u", "v"); places(D, C, "v", "u"); }

  // cardinal splines: weights of the curves at x
  struct Card { std::vector<double> K; std::vector<std::vector<double>> inv; int p, n; explicit Card(int n_) : p(std::min(3, n_ - 1)), n(n_) { std::vector<double> u; for (int i = 0; i < n; i++) u.push_back(double(i) / (n - 1)); interp_matrix(u, p, K, inv); }
    std::vector<double> at(double x) const { double B[16]; const int s = find_span(K, p, n, x); basis(K, p, s, x, B); std::vector<double> r(n, 0.0); for (int j = 0; j < n; j++) { for (int i = 0; i <= p; i++) r[j] += B[i] * inv[s - p + i][j]; if (std::fabs(r[j]) < 1e-15) r[j] = 0; } return r; } };

  Pieces pieces(const std::vector<Line> &A, const Card &c, double &err) {      // the simplest that holds the curves
    std::vector<double> br{0, 1}, z{0}; const int n = c.n; for (int i = 1; i + 1 < n; i++) br.push_back(double(i) / (n - 1)); for (double k : c.K) br.push_back(k); for (auto &l : A) for (double t : l.breaks()) br.push_back(t); std::sort(br.begin(), br.end()); for (double t : br) if (t - z.back() > 1e-4) z.push_back(t); if (z.back() > 1 - 1e-4) z.back() = 1; else z.push_back(1);
    auto test = [&](const Pieces &p) { double e = 0; for (auto &l : A) { std::vector<V3> y; for (double t : p.t) y.push_back(l.now(t)); for (size_t k = 0; k + 1 < p.b.size(); k++) for (double w : {0.07, 0.36, 0.81}) { const double t = p.b[k] + (p.b[k + 1] - p.b[k]) * w; const auto r = p.row(t); V3 x; for (size_t i = 0; i < r.size(); i++) x += y[i] * r[i]; e = std::max(e, norm(x - l.now(t)) / size); } } return e; };
    for (int p : {1, 2, 3}) if (p >= c.p) { const Pieces q(z, p); if (test(q) < 1e-12) return q; }
    double e = 0; const auto b = refined(z, 9, 1e-11 * size, 5, [&](double t) { std::vector<V3> x; for (auto &l : A) x.push_back(l.now(t)); return x; }, e); err = std::max(err, e); return Pieces(b, 9); }

  Body build(int e0, int e1, int f0, int f1, NetReport &rep) {      // edges on the sides v = 0, v = 1 (-1: a point), u = 0, u = 1
    const int n = (int)C.size(), k = (int)D.size(); const Card cu(k), cv(n); const Pieces pu = pieces(C, cu, rep.position), pv = pieces(D, cv, rep.position); std::vector<std::vector<E3>> c, d; for (auto &l : C) { std::vector<E3> y; for (double t : pu.t) y.push_back(l.at(t)); c.push_back(pu(y)); } for (auto &l : D) { std::vector<E3> y; for (double t : pv.t) y.push_back(l.at(t)); d.push_back(pv(y)); }
    auto card = [](const Card &q, const Pieces &p) { std::vector<std::vector<double>> r(p.t.size(), std::vector<double>(q.n)); std::vector<E3> y(p.t.size()); for (int i = 0; i < q.n; i++) { for (size_t a = 0; a < p.t.size(); a++) y[a] = E3(Expr(q.at(p.t[a])[i]), Expr(0.0), Expr(0.0)); const auto z = p(y); for (size_t a = 0; a < z.size(); a++) r[a][i] = std::fabs(z[a].x.c) < 1e-15 ? 0 : z[a].x.c; } return r; };
    const auto B = card(cu, pu), A = card(cv, pv); const int nu = (int)pu.t.size(), nv = (int)pv.t.size(); std::vector<std::vector<E3>> R(k); for (int j = 0; j < k; j++) for (int b = 0; b < nv; b++) { std::vector<E3> p; for (int i = 0; i < n; i++) p.push_back(C[i].at(double(j) / (k - 1))); R[j].push_back(d[j][b] - comb(A[b], p)); }
    Surf<Expr> S; S.type = ST::Nurbs; S.pu = pu.p; S.pv = pv.p; S.nu = nu; S.nv = nv; S.ku = std::make_shared<std::vector<double>>(pu.K); S.kv = std::make_shared<std::vector<double>>(pv.K);
    for (int a = 0; a < nu; a++) for (int b = 0; b < nv; b++) { if (b == 0 || b == nv - 1) { S.cp.push_back(c[b ? n - 1 : 0][a]); continue; } if (a == 0 || a == nu - 1) { S.cp.push_back(d[a ? k - 1 : 0][b]); continue; } std::vector<E3> x, y; for (int i = 0; i < n; i++) x.push_back(c[i][a]); for (int j = 0; j < k; j++) y.push_back(R[j][b]); S.cp.push_back(comb(A[b], x) + comb(B[a], y)); }
    const Surf<double> s = S.map([](const auto &v) { return val(v); }); std::vector<V3> last; for (int a = 0; a <= 16; a++) { std::vector<V3> now; for (int b = 0; b <= 16; b++) { V3 X, x, y; s.d1(std::min(1.0, std::max(0.0, (a + 0.001) / 16.002)), (b + 0.001) / 16.002, X, x, y); const V3 q = sc::cross(x, y); if (!(norm(q) > 1e-7 * norm(x) * norm(y)) || (b && dot(q, now.back()) <= 0) || (a && dot(q, last[b]) <= 0)) throw std::invalid_argument("net of curves: the surface folds near " + where(X)); now.push_back(unit(q)); } last = now; }
    // sides meet at common vertices
    std::vector<int> e{f0, f1, e0}; if (e1 >= 0) e.push_back(e1); auto ends = [&](int q) { return std::array<int, 2>{m.E[q].v0, m.E[q].v1}; }; std::map<int, int> at; for (int q : e) for (int v : ends(q)) at[v]++; bool joined = true; for (auto &q : at) joined &= q.second == 2; if (!joined) { std::vector<Body> parts; for (int q : e) { Body b; b.edges = {q}; parts.push_back(b); } e = mk_wire(m, parts, 1e-6 * size).edges; }
    std::vector<HE> loop{{e[2], C[0].a[0].rev}, {e[1], D[k - 1].a[0].rev}}; if (e1 >= 0) loop.push_back({e[3], !C[n - 1].a[0].rev}); loop.push_back({e[0], !D[0].a[0].rev}); rep.gap = gap; Body b; b.faces.push_back(m.add_face(m.add_surf(S), {loop})); return b; } };
}  // namespace

Body mk_gordon(Model &m, const std::vector<int> &us, const std::vector<int> &vs, NetReport &r) {
  if (us.size() < 2 || vs.size() < 2) throw std::invalid_argument("net of curves: at least two curves in each direction are needed"); if (us.size() > 40 || vs.size() > 40) throw std::invalid_argument("net of curves: at most 40 curves in each direction"); Net q{m}; q.cross(us, vs); return q.build(us.front(), us.back(), vs.front(), vs.back(), r); }

Body mk_coons(Model &m, const std::vector<int> &edges, NetReport &r) {
  if (edges.size() != 3 && edges.size() != 4) throw std::invalid_argument("a Coons patch needs 3 or 4 boundary curves, not " + std::to_string(edges.size())); Net q{m}; std::vector<Body> parts; for (int e : edges) { Body b; b.edges = {e}; parts.push_back(b); q.size = std::max(q.size, m.E[e].len); }
  std::vector<int> ed = edges; std::vector<bool> rv; bool closed = false; auto ring = [&] { std::map<int, int> n; for (int e : ed) n[m.E[e].v0]++, n[m.E[e].v1]++; for (auto &z : n) if (z.second != 2) return false; return true; }; if (!ring()) ed = mk_wire(m, parts, 1e-6 * q.size).edges; if (!ring()) throw std::invalid_argument("the boundary curves of the patch do not form a closed loop"); const auto o = order_wire(m, ed, rv, closed);
  // first curve v = 0, second u = 1, third v = 1 (a point for three curves), last u = 0
  size_t s = 0; while (o[s] != ed[0]) s++; const size_t n = o.size(); const bool fwd = o[(s + 1) % n] == ed[1]; if (!fwd && o[(s + n - 1) % n] != ed[1]) throw std::invalid_argument("give the boundary curves of the patch in their order around it"); auto side = [&](size_t k, bool with) { const size_t i = fwd ? (s + k) % n : (s + n - k) % n; return Line{{Arclen(m, o[i], (rv[i] != !fwd) != !with)}, E3(), {Expr(0.0), Expr(1.0)}}; };
  q.C.push_back(side(0, true)); q.D.push_back(side(n - 1, false)); q.D.push_back(side(1, true)); if (n == 4) q.C.push_back(side(2, false)); else q.C.push_back(Line{{}, q.D[1].a[0].B, {}});
  return q.build(q.C[0].a[0].e, n == 4 ? q.C[1].a[0].e : -1, q.D[0].a[0].e, q.D[1].a[0].e, r); }
}  // namespace sc
