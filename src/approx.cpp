// Conic arcs, helices, and B-splines close to given points. Curves and surfaces through or near points use one solver: the
// parameters of the points are expressions, so the control points are exact functions of the points, their parameters included.
#include "approx.hpp"
namespace sc {
namespace {
bool zero(const Expr &e) { return e.isconst() && e.c == 0; }
int nurbs(Model &m, int p, const std::vector<double> &K, const std::vector<E3> &cp, const std::vector<Expr> &w = {}, const std::vector<Expr> &T = {}) {
  Curve<Expr> c; c.type = CT::Nurbs; c.p = p; c.k = std::make_shared<std::vector<double>>(K); c.cp = cp; c.w = w; c.T = T; return m.add_curve(c); }
Body one_edge(Model &m, int c, const E3 &a, const E3 &b) { Body r; r.edges.push_back(m.add_edge(c, m.add_vertex(a), m.add_vertex(b), 0, 1)); return r; }

// Chord length parameters of rows of points, averaged over the rows; from 0 to 1
std::vector<Expr> chords(const std::vector<std::vector<E3>> &rows) {
  const size_t n = rows[0].size(); std::vector<Expr> u(n, Expr(0.0)); int used = 0;
  for (auto &r : rows) { std::vector<Expr> s{Expr(0.0)}; double L = 0; for (size_t i = 1; i < n; i++) { const E3 d = r[i] - r[i - 1]; const double l = norm(val(d)); L += l; s.push_back(l > 0 ? s.back() + norm(d) : s.back()); }
    if (!(L > 0)) continue; used++; for (size_t i = 1; i < n; i++) u[i] = u[i] + s[i] / s.back(); }                      // a row that is one point has no lengths
  if (!used) throw std::invalid_argument("all points coincide"); for (auto &x : u) x = x / Expr((double)used); u.back() = Expr(1.0);
  for (size_t i = 1; i < n; i++) if (!(u[i].c - u[i - 1].c > 1e-12)) throw std::invalid_argument("points " + std::to_string(i - 1) + " and " + std::to_string(i) + " coincide"); return u; }
}  // namespace

Approx::Approx(const std::vector<Expr> &u, int p_, int N_) : p(p_), N(N_), n((int)u.size()) {
  // knots: averages of the parameters, so that every span holds points (de Boor); for N = n the usual ones of interpolation
  T.assign(p + 1, Expr(0.0));
  if (N == n) for (int j = 1; j < N - p; j++) { Expr s(0.0); for (int i = j; i < j + p; i++) s = s + u[i]; T.push_back(s / Expr((double)p)); }
  else { const double d = double(n) / (N - p); for (int j = 1; j < N - p; j++) { const int i = (int)(j * d); const double a = j * d - i; T.push_back(u[i - 1] * Expr(1 - a) + u[i] * Expr(a)); } }
  for (int i = 0; i <= p; i++) T.push_back(Expr(1.0));
  std::vector<double> t; for (auto &q : T) { moving |= !q.isconst(); t.push_back(q.c); }
  for (int i = 0; i < n; i++) { const int s = find_span(t, p, N, u[i].c); span.push_back(s); std::vector<Expr> B(p + 1), l(p + 1), r(p + 1); B[0] = Expr(1.0);
    for (int j = 1; j <= p; j++) { l[j] = u[i] - T[s + 1 - j]; r[j] = T[s + j] - u[i]; Expr sv(0.0); for (int k = 0; k < j; k++) { const Expr z = B[k] / (T[s + k + 1] - T[s + 1 - j + k]); B[k] = sv + r[k + 1] * z; sv = l[j - k] * z; } B[j] = sv; }
    if (i == 0) for (int j = 0; j <= p; j++) B[j] = Expr(j == 0 ? 1.0 : 0.0); if (i == n - 1) for (int j = 0; j <= p; j++) B[j] = Expr(j == p ? 1.0 : 0.0); rows.push_back(B); }
  // unknowns 1 .. N - 2 (the ends are the end points): collocation if N = n, else normal equations; both totally positive or definite: no pivoting
  const int M = N - 2; A.assign(std::max(M, 0), std::vector<Expr>(std::max(M, 0), Expr(0.0)));
  for (int i = 1; i + 1 < n; i++) for (int a = 0; a <= p; a++) { const int ca = span[i] - p + a - 1; if (ca < 0 || ca >= M) continue; if (N == n) { A[i - 1][ca] = rows[i][a]; continue; } for (int b = 0; b <= p; b++) { const int cb = span[i] - p + b - 1; if (cb >= 0 && cb < M) A[ca][cb] = A[ca][cb] + rows[i][a] * rows[i][b]; } }
  for (int c = 0; c < M; c++) { if (!(std::fabs(A[c][c].c) > 1e-14)) throw std::invalid_argument("the points do not determine the spline: use fewer control points or another parametrisation");
    for (int q = c + 1; q < M; q++) { if (zero(A[q][c])) continue; const Expr f = A[q][c] / A[c][c]; for (int k = c + 1; k < M; k++) if (!zero(A[c][k])) A[q][k] = A[q][k] - f * A[c][k]; A[q][c] = f; } }
  if (!moving) K = t; else { K.assign(p + 1, 0.0); for (int i = p + 1; i < N; i++) for (int j = 0; j < p; j++) K.push_back(t[i]); for (int i = 0; i <= p; i++) K.push_back(1.0); } }

std::vector<E3> Approx::spline(const std::vector<E3> &d) const {
  const int M = N - 2; std::vector<E3> q(std::max(M, 0), E3(0, 0, 0));
  for (int i = 1; i + 1 < n; i++) { E3 r = d[i]; for (int a = 0; a <= p; a++) { const int c = span[i] - p + a; if (c == 0) r = r - d.front() * rows[i][a]; else if (c == N - 1) r = r - d.back() * rows[i][a]; } if (N == n) { q[i - 1] = r; continue; } for (int a = 0; a <= p; a++) { const int c = span[i] - p + a - 1; if (c >= 0 && c < M) q[c] = q[c] + r * rows[i][a]; } }
  for (int c = 0; c < M; c++) for (int i = c + 1; i < M; i++) if (!zero(A[i][c])) q[i] = q[i] - q[c] * A[i][c];
  for (int c = M - 1; c >= 0; c--) { for (int k = c + 1; k < M; k++) if (!zero(A[c][k])) q[c] = q[c] - q[k] * A[c][k]; q[c] = q[c] / A[c][c]; }
  q.insert(q.begin(), d.front()); q.push_back(d.back()); return q; }

// Knots of a stored spline are plain numbers. Moving knots therefore need the Bezier form, whose control points are the blossoms of every span.
std::vector<E3> Approx::stored(const std::vector<E3> &q) const {
  if (!moving) return q; std::vector<E3> r{q.front()};
  for (int s = p; s < N; s++) for (int j = 1; j <= p; j++) { std::vector<E3> b(q.begin() + (s - p), q.begin() + s + 1);
      for (int k = 1; k <= p; k++) { const Expr &x = k <= j ? T[s + 1] : T[s]; for (int i = p; i >= k; i--) { const Expr &lo = T[s - p + i], &hi = T[s + i + 1 - k]; const Expr f = (x - lo) / (hi - lo); b[i] = b[i - 1] * (Expr(1.0) - f) + b[i] * f; } } r.push_back(b[p]); }
  r.back() = q.back(); return r; }
std::vector<Expr> Approx::breaks() const { return moving ? std::vector<Expr>(T.begin() + p, T.begin() + N + 1) : std::vector<Expr>(); }

namespace {
V3 at_row(const Approx &a, int i, const std::vector<V3> &q, int off, int step) { V3 r; for (int j = 0; j <= a.p; j++) r += q[off + (a.span[i] - a.p + j) * step] * a.rows[i][j].c; return r; }
std::vector<E3> plain(const std::vector<E3> &p) { std::vector<E3> r; for (auto &q : p) { const V3 x = val(q); r.push_back(E3(Expr(x.x), Expr(x.y), Expr(x.z))); } return r; }
std::vector<Expr> plain(const std::vector<Expr> &u) { std::vector<Expr> r; for (auto &x : u) r.push_back(Expr(x.c)); return r; }
std::vector<V3> numbers(const std::vector<E3> &p) { std::vector<V3> r; for (auto &q : p) r.push_back(val(q)); return r; }
void degree(int p, int n, const char *what) { if (p < 1 || p > 12) throw std::invalid_argument(std::string(what) + ": the degree must be 1 to 12"); if (n < 2) throw std::invalid_argument(std::string(what) + ": at least 2 points are needed"); }
void given(const std::vector<Expr> &u, int n) { if ((int)u.size() != n) throw std::invalid_argument("one parameter per point is needed: " + std::to_string(u.size()) + " for " + std::to_string(n) + " points"); if (!(u.front().isconst() && u.front().c == 0 && u.back().isconst() && u.back().c == 1)) throw std::invalid_argument("the parameters must run from 0 to 1");
  for (int i = 1; i < n; i++) if (!(u[i].c > u[i - 1].c)) throw std::invalid_argument("the parameters must increase: number " + std::to_string(i) + " does not"); }
// numbers of control points to try, from the fewest to interpolation
int more(int N, int p, int n) { return std::min(n, std::max(N + 1, p + (int)std::ceil((N - p) * 1.4))); }
}  // namespace

Body mk_approx(Model &m, const std::vector<E3> &P, int p, double tol, int count, std::vector<Expr> u, double &err, int &used) {
  const int n = (int)P.size(); degree(p, n, "approximation"); if (u.empty()) u = chords({P}); else given(u, n); p = std::min(p, n - 1);
  if (count && (count < p + 1 || count > n)) throw std::invalid_argument("approximation: the number of control points must be between " + std::to_string(p + 1) + " and " + std::to_string(n)); if (!count && !(tol > 0)) throw std::invalid_argument("approximation: the tolerance must be positive");
  const auto P0 = plain(P); const auto u0 = plain(u);        // search with numbers, then once with expressions
  for (int N = count ? count : p + 1;; N = more(N, p, n)) { const Approx a(u0, p, N); const auto q = numbers(a.spline(P0)); err = 0; for (int i = 0; i < n; i++) err = std::max(err, norm(at_row(a, i, q, 0, 1) - val(P[i]))); used = N; if (count || err <= tol || N == n) break; }
  const Approx a(u, p, used); return one_edge(m, nurbs(m, p, a.K, a.stored(a.spline(P)), {}, a.breaks()), P.front(), P.back()); }

Body mk_approx_surf(Model &m, const std::vector<E3> &P, int nu, int nv, int pu, int pv, double tol, int cu, int cv, std::vector<Expr> u, std::vector<Expr> v, double &err, int &Nu, int &Nv) {
  if ((int)P.size() != nu * nv) throw std::invalid_argument("the points must form a full grid"); degree(pu, nu, "surface through points"); degree(pv, nv, "surface through points"); pu = std::min(pu, nu - 1); pv = std::min(pv, nv - 1);
  std::vector<std::vector<E3>> R(nu), C(nv); for (int i = 0; i < nu; i++) for (int j = 0; j < nv; j++) { R[i].push_back(P[i * nv + j]); C[j].push_back(P[i * nv + j]); }
  if (u.empty()) u = chords(C); else given(u, nu); if (v.empty()) v = chords(R); else given(v, nv);
  for (auto z : {std::array<int, 3>{cu, pu, nu}, std::array<int, 3>{cv, pv, nv}}) if (z[0] && (z[0] < z[1] + 1 || z[0] > z[2])) throw std::invalid_argument("surface through points: the number of control points must be between " + std::to_string(z[1] + 1) + " and " + std::to_string(z[2]));
  if (!(cu && cv) && !(tol >= 0)) throw std::invalid_argument("surface through points: the tolerance must not be negative");
  // first across all rows of points, then across the rows of control points
  auto solve = [&](const Approx &a, const Approx &b, const std::vector<std::vector<E3>> &rows, bool store) { std::vector<std::vector<E3>> z; for (auto &r : rows) { auto q = b.spline(r); z.push_back(store ? b.stored(q) : q); } const size_t w = z[0].size(); std::vector<std::vector<E3>> cols(w); std::vector<E3> r;
    for (size_t j = 0; j < w; j++) { std::vector<E3> c; for (int i = 0; i < nu; i++) c.push_back(z[i][j]); auto q = a.spline(c); cols[j] = store ? a.stored(q) : q; } for (size_t i = 0; i < cols[0].size(); i++) for (size_t j = 0; j < w; j++) r.push_back(cols[j][i]); return r; };
  std::vector<std::vector<E3>> R0; for (auto &r : R) R0.push_back(plain(r)); const auto u0 = plain(u), v0 = plain(v); Nu = cu ? cu : tol > 0 ? pu + 1 : nu; Nv = cv ? cv : tol > 0 ? pv + 1 : nv;
  auto error = [&](int a, int b) { const Approx A(u0, pu, a), B(v0, pv, b); const auto q = numbers(solve(A, B, R0, false)); double e = 0; for (int i = 0; i < nu; i++) { std::vector<V3> row(b); for (int j = 0; j < b; j++) row[j] = at_row(A, i, q, j, b); for (int j = 0; j < nv; j++) e = std::max(e, norm(at_row(B, j, row, 0, 1) - val(P[i * nv + j]))); } return e; };
  for (;;) { err = error(Nu, Nv); const bool mu = !cu && Nu < nu, mv = !cv && Nv < nv; if (err <= tol || (!mu && !mv)) break;      // refine the direction that helps more
    const int a = more(Nu, pu, nu), b = more(Nv, pv, nv); if (mu && mv) { if (error(a, Nv) <= error(Nu, b)) Nu = a; else Nv = b; } else if (mu) Nu = a; else Nv = b; }
  const Approx A(u, pu, Nu), B(v, pv, Nv); const auto cp = solve(A, B, R, true); return mk_nurbs_face(m, pu, pv, (int)A.K.size() - pu - 1, (int)B.K.size() - pv - 1, A.K, B.K, cp, {}); }

// ---------------------------------------------------------------- conics and helices
Body mk_parabola(Model &m, const E3 &o, const E3 &x, const E3 &y, const Expr &f, const Expr &t0, const Expr &t1) {      // o + t^2 / (4 f) x + t y
  if (!(f.c > 0)) throw std::invalid_argument("the focal length of a parabola must be positive"); if (!(std::fabs(t1.c - t0.c) > 0)) throw std::invalid_argument("the parabola arc has no length");
  auto at = [&](const Expr &a, const Expr &b) { return o + x * (a * b / (Expr(4.0) * f)) + y * ((a + b) * Expr(0.5)); };             // blossom
  const std::vector<E3> cp{at(t0, t0), at(t0, t1), at(t1, t1)}; return one_edge(m, nurbs(m, 2, {0, 0, 0, 1, 1, 1}, cp), cp[0], cp[2]); }

Body mk_hyperbola(Model &m, const E3 &c, const E3 &x, const E3 &y, const Expr &a, const Expr &b, const Expr &t0, const Expr &t1) {     // c + a cosh t x + b sinh t y
  if (!(a.c > 0 && b.c > 0)) throw std::invalid_argument("the semi-axes of a hyperbola must be positive"); if (!(std::fabs(t1.c - t0.c) > 0)) throw std::invalid_argument("the hyperbola arc has no length");
  if (std::fabs(t1.c - t0.c) > 40) throw std::invalid_argument("the hyperbola arc is too long: its parameter changes by more than 40");
  auto ch = [](const Expr &t) { return (exp(t) + exp(-t)) * Expr(0.5); }; auto sh = [](const Expr &t) { return (exp(t) - exp(-t)) * Expr(0.5); }; auto at = [&](const Expr &t, const Expr &w) { return c + x * (a * ch(t) / w) + y * (b * sh(t) / w); };
  const Expr w = ch((t1 - t0) * Expr(0.5)), one(1.0); const std::vector<E3> cp{at(t0, one), at((t0 + t1) * Expr(0.5), w), at(t1, one)}; return one_edge(m, nurbs(m, 2, {0, 0, 0, 1, 1, 1}, cp, {one, w, one}), cp[0], cp[2]); }

// Radius r0 to r1 and height h over the given turns. Every piece turns by at most 60 degrees and is a polynomial of degree 9 through ten Chebyshev-like points.
Body mk_helix(Model &m, const E3 &o, const E3 &x, const E3 &y, const E3 &z, const Expr &r0, const Expr &r1, const Expr &h, const Expr &turns, double &err) {
  if (!(r0.c >= 0 && r1.c >= 0 && r0.c + r1.c > 0)) throw std::invalid_argument("the radii of a helix must not be negative, nor both zero"); if (!(std::fabs(turns.c) > 1e-9)) throw std::invalid_argument("a helix needs a number of turns"); if (std::fabs(turns.c) > 1000) throw std::invalid_argument("a helix may have at most 1000 turns");
  const int p = 9, np = std::max(1, (int)std::ceil(std::fabs(turns.c) * 6 - 1e-9)); std::vector<double> u, K; for (int i = 0; i <= p; i++) u.push_back(0.5 * (1 - std::cos(PI * (2 * i + 1) / (2 * p + 2)))); { const double a = u[0], b = u[p]; for (double &t : u) t = (t - a) / (b - a); }
  std::vector<std::vector<double>> inv; interp_matrix(u, p, K, inv); auto at = [&](const Expr &s) { const Expr t = turns * s * Expr(2 * PI), r = r0 + (r1 - r0) * s; return o + x * (r * cos(t)) + y * (r * sin(t)) + z * (h * s); };
  std::vector<double> kv(p + 1, 0.0); std::vector<E3> cp; err = 0;
  for (int k = 0; k < np; k++) { std::vector<E3> X; for (double t : u) X.push_back(at(Expr((k + t) / np))); if (k) X[0] = cp.back(); std::vector<V3> q; for (int i = 0; i <= p; i++) { E3 v(0, 0, 0); V3 w; for (int j = 0; j <= p; j++) if (std::fabs(inv[i][j]) > 1e-15) v = v + X[j] * Expr(inv[i][j]); if (i == 0) v = X[0]; if (i == p) v = X[p]; q.push_back(val(v)); if (i || !k) cp.push_back(v); }
    if (k < 1 || k == np - 1) for (int i = 0; i < p; i++) { const double t = 0.5 * (u[i] + u[i + 1]); double B[16]; basis(K, p, p, t, B); V3 Y; for (int j = 0; j <= p; j++) Y += q[j] * B[j]; err = std::max(err, norm(Y - val(at(Expr((k + t) / np))))); }      // the ends have the largest and the smallest radius
    for (int j = 0; j < (k + 1 < np ? p : p + 1); j++) kv.push_back(k + 1 < np ? double(k + 1) / np : 1.0); }
  return one_edge(m, nurbs(m, p, kv, cp), cp.front(), cp.back()); }
}  // namespace sc
