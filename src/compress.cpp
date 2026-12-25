// Quadrature on trimmed elements with one point for every polynomial: the weights of a rule with more points are moved to a part of its points that decides the polynomials.
#include "spline_face.hpp"
namespace sc {
namespace {
struct Matrix { int m, n; std::vector<double> a; Matrix(int m_, int n_) : m(m_), n(n_), a((size_t)m_ * n_, 0.0) {} double *col(int j) { return &a[(size_t)j * m]; } const double *col(int j) const { return &a[(size_t)j * m]; } };
typedef double D4 __attribute__((vector_size(32), aligned(8), may_alias));
inline double dotn(const double *a, const double *b, int n) { D4 q = {0, 0, 0, 0}; int i = 0; for (; i + 4 <= n; i += 4) q += *(const D4 *)(a + i) * *(const D4 *)(b + i); double s = q[0] + q[1] + q[2] + q[3]; for (; i < n; i++) s += a[i] * b[i]; return s; }
inline void axpy(double f, const double *a, double *b, int n) { const D4 F = {f, f, f, f}; int i = 0; for (; i + 4 <= n; i += 4) *(D4 *)(b + i) += F * *(const D4 *)(a + i); for (; i < n; i++) b[i] += f * a[i]; }

// Householder factors of A; order: columns by the size of what the ones before them do not explain, else left in place. Returns the rank.
struct Factors { Matrix Q; std::vector<double> tau; std::vector<int> order; int rank = 0;
  Factors(Matrix A, bool pivot, double small) : Q(std::move(A)), tau(Q.n, 0.0), order(Q.n) {
    const int m = Q.m, n = Q.n; std::vector<double> z(n), z0(n); for (int j = 0; j < n; j++) order[j] = j, z[j] = z0[j] = dotn(Q.col(j), Q.col(j), m); double top = 0;
    for (int k = 0; k < std::min(m, n); k++) {
      if (pivot) { const int b = int(std::max_element(z.begin() + k, z.end()) - z.begin()); if (b != k) { std::swap_ranges(Q.col(k), Q.col(k) + m, Q.col(b)); std::swap(z[k], z[b]); std::swap(z0[k], z0[b]); std::swap(order[k], order[b]); } }
      double *q = Q.col(k); const double r = std::sqrt(dotn(q + k, q + k, m - k)); top = std::max(top, r); if (!(r > small * top)) return; rank = k + 1; const double d = q[k] > 0 ? -r : r, v0 = q[k] - d; tau[k] = -v0 / d; for (int i = k + 1; i < m; i++) q[i] /= v0; q[k] = d;
      for (int j = k + 1; j < n; j++) { double *c = Q.col(j); reflect(k, c); z[j] -= c[k] * c[k]; if (!(z[j] > 1e-6 * z0[j])) z[j] = z0[j] = dotn(c + k + 1, c + k + 1, m - k - 1); } } }
  void reflect(int k, double *c) const { const double *q = Q.col(k); const double s = tau[k] * (c[k] + dotn(q + k + 1, c + k + 1, Q.m - k - 1)); c[k] -= s; axpy(-s, q + k + 1, c + k + 1, Q.m - k - 1); }
  void back(double *x, int r) const { for (int i = r; i-- > 0;) { x[i] /= Q.col(i)[i]; axpy(-x[i], Q.col(i), x, i); } }      // with the upper triangle of the first r columns
};

struct Element {                                            // polynomials of one element: products of Legendre polynomials in the box of its points
  int a, b, n; double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};      // b < 0: total degree a, else degrees a in u and b in v
  Element(int a_, int b_) : a(a_), b(b_), n(b_ < 0 ? (a_ + 1) * (a_ + 2) / 2 : (a_ + 1) * (b_ + 1)) {}
  void add(const double *x) { for (int d = 0; d < 2; d++) lo[d] = std::min(lo[d], x[d]), hi[d] = std::max(hi[d], x[d]); }
  void close(const double *l, const double *h) { for (int d = 0; d < 2; d++) if (!(hi[d] - lo[d] > 1e-6 * (h[d] - l[d]))) { const double c = 0.5 * (lo[d] + hi[d]), r = 1e-6 * (h[d] - l[d]); lo[d] = std::max(l[d], c - r); hi[d] = std::min(h[d], c + r); } }
  void values(const double *x, double *r) const {
    double P[2][34]; const int g[2] = {a, b < 0 ? a : b}; for (int d = 0; d < 2; d++) { const double z = (2 * x[d] - lo[d] - hi[d]) / (hi[d] - lo[d]); P[d][0] = 1; P[d][1] = z; for (int k = 1; k < g[d]; k++) P[d][k + 1] = ((2 * k + 1) * z * P[d][k] - k * P[d][k - 1]) / (k + 1); }
    for (int i = 0; i <= a; i++) for (int j = 0; j <= (b < 0 ? a - i : b); j++) *r++ = P[0][i] * P[1][j]; } };

// The weights w >= 0 of all points moved to the first `rank` points of F.order, without a change of the sums over the polynomials and without negative weights. S, x: the points that are left and their weights.
void exchange(const Factors &F, const std::vector<double> &w, std::vector<int> &S, std::vector<double> &x) {
  const int r = F.rank, n = F.Q.n; S.assign(F.order.begin(), F.order.begin() + r); x.resize(r); for (int i = 0; i < r; i++) x[i] = w[S[i]];
  Matrix D(r, n - r); for (int j = r; j < n; j++) { std::copy(F.Q.col(j), F.Q.col(j) + r, D.col(j - r)); F.back(D.col(j - r), r); }      // every other point as a combination of the chosen ones
  for (int j = 0; j < n - r; j++) {
    const double *d = D.col(j), wj = w[F.order[j + r]]; if (!(wj > 0)) continue; double t[2] = {1e300, 1e300}; int at[2] = {-1, -1};      // give its weight away, or take from the others, until one of them has nothing left
    for (int i = 0; i < r; i++) { const int s = d[i] < 0 ? 0 : 1; if (std::fabs(d[i]) > 1e-13 && x[i] < t[s] * std::fabs(d[i])) t[s] = x[i] / std::fabs(d[i]), at[s] = i; }
    if (t[0] >= wj) { for (int i = 0; i < r; i++) x[i] = std::max(0.0, x[i] + wj * d[i]); continue; }
    const int s = at[1] >= 0 && std::fabs(d[at[1]]) > std::fabs(d[at[0]]) ? 1 : 0, p = at[s]; const double g = s ? -t[1] : t[0]; for (int i = 0; i < r; i++) x[i] = std::max(0.0, x[i] + g * d[i]); x[p] = wj - g; S[p] = F.order[j + r];      // the larger divisor
    const std::vector<double> e(d, d + r); for (int l = j + 1; l < n - r; l++) { double *c = D.col(l); const double q = c[p] / e[p]; if (q == 0) continue; axpy(-q, e.data(), c, r); c[p] = q; } } }
}  // namespace

// Every element that is cut, or whose outline moves, gets as many points as there are polynomials of total degree a (b < 0) or of the degrees a and b. dw: derivatives of the weights at fixed points.
void compress(CutRule &R, const std::vector<double> &u, const std::vector<double> &v, int a, int b, int np) {
  const int ne = R.nu * R.nv; std::vector<std::vector<int>> out(ne); for (size_t k = 0; k < R.bel.size(); k++) out[R.bel[k]].push_back((int)k); CutRule N; std::vector<double> f, xs, ws;
  const int g[2] = {a, b < 0 ? a : b}; auto put = [&](double x, double y, double w) { N.uv.push_back(x); N.uv.push_back(y); N.w.push_back(w); N.dw.insert(N.dw.end(), np, 0.0); };
  auto grid = [&](const double *lo, const double *hi, int n, int m, std::vector<double> &x, std::vector<double> &w) { for (auto &p : legendre(n)) for (auto &q : legendre(m)) x.push_back(lo[0] + (hi[0] - lo[0]) * p.first), x.push_back(lo[1] + (hi[1] - lo[1]) * q.first), w.push_back((hi[0] - lo[0]) * (hi[1] - lo[1]) * p.second * q.second); };
  for (int e = 0; e < ne; e++) {
    N.start.push_back((int)N.w.size()); const int i = e / R.nv, j = e % R.nv; const double lo[2] = {u[i], v[j]}, hi[2] = {u[i + 1], v[j + 1]}; const bool moves = np && !out[e].empty(), full = R.status[e] == 1; if (!moves && R.status[e] == 0) continue;
    std::vector<double> x, w; if (full) grid(lo, hi, moves ? g[0] + 1 : g[0] / 2 + 1, moves ? g[1] + 1 : g[1] / 2 + 1, x, w); else x.assign(R.uv.begin() + 2 * R.start[e], R.uv.begin() + 2 * R.start[e + 1]), w.assign(R.w.begin() + R.start[e], R.w.begin() + R.start[e + 1]);
    Element E(a, b); if (!moves && (full || (int)w.size() <= E.n)) { for (size_t k = 0; k < w.size(); k++) put(x[2 * k], x[2 * k + 1], w[k]); continue; }
    for (size_t k = 0; k < w.size(); k++) E.add(&x[2 * k]); for (int k : out[e]) E.add(&R.buv[2 * k]); E.close(lo, hi); const int n = E.n; auto matrix = [&] { Matrix A(n, (int)w.size()); for (int k = 0; k < A.n; k++) E.values(&x[2 * k], A.col(k)); return A; };
    const Matrix A = matrix(); const Factors F(A, true, 1e-13);
    std::vector<int> S; std::vector<double> X; exchange(F, w, S, X); const int r = (int)S.size(); { std::vector<std::pair<int, double>> q(r); for (int k = 0; k < r; k++) q[k] = {S[k], X[k]}; std::sort(q.begin(), q.end()); for (int k = 0; k < r; k++) S[k] = q[k].first, X[k] = q[k].second; }
    // The weights once more from the sums, without the rounding of the exchange; with their derivatives from the sums along the outline.
    Matrix B(n, r); for (int k = 0; k < r; k++) std::copy(A.col(S[k]), A.col(S[k]) + n, B.col(k)); const Factors G(B, false, 0); std::vector<long double> m(n, 0.0L); for (int k = 0; k < A.n; k++) if (w[k] != 0) for (int l = 0; l < n; l++) m[l] += (long double)w[k] * A.col(k)[l];
    std::vector<double> y(r, 0.0), c(n); auto solve = [&](std::vector<double> &c) { for (int k = 0; k < r; k++) G.reflect(k, c.data()); G.back(c.data(), r); };
    for (int it = 0; it < 2; it++) { std::vector<long double> q = m; for (int k = 0; k < r; k++) for (int l = 0; l < n; l++) q[l] -= (long double)y[k] * B.col(k)[l]; for (int l = 0; l < n; l++) c[l] = (double)q[l]; solve(c); for (int k = 0; k < r; k++) y[k] += c[k]; }
    const size_t at = N.dw.size(); double area = 0; for (double z : w) area += z; if (r < n && *std::min_element(y.begin(), y.end()) < -1e-13 * area) y = X;      // points that hardly tell the polynomials apart: other weights with nearly the same sums, of any sign
    for (int k = 0; k < r; k++) put(x[2 * S[k]], x[2 * S[k] + 1], y[k] < 0 && y[k] > -1e-13 * area ? 0.0 : y[k]);
    double miss = 0; for (int l = 0; l < n; l++) { long double q = m[l]; for (int k = 0; k < r; k++) q -= (long double)N.w[N.w.size() - r + k] * B.col(k)[l]; miss = std::max(miss, std::fabs((double)q)); } R.err[e] += miss / ((hi[0] - lo[0]) * (hi[1] - lo[1]));
    if (!moves) continue; f.resize(n); Matrix M(n, np); std::vector<double> flux(np, 0.0); for (int k : out[e]) { E.values(&R.buv[2 * k], f.data()); for (int p = 0; p < np; p++) if (const double z = R.rate[(size_t)k * np + p]; z != 0) axpy(z, f.data(), M.col(p), n), flux[p] += std::fabs(z); }
    bool good = r == n; for (int p = 0; p < np && good; p++) if (flux[p] > 0) { c.assign(M.col(p), M.col(p) + n); solve(c); for (int k = 0; k < r; k++) N.dw[at + (size_t)k * np + p] = c[k], good = good && std::fabs(c[k]) < 300 * flux[p]; }
    if (good) continue;                                     // else a sliver: its own points hardly tell the polynomials apart. More points in its box, with the weight 0, and the smallest derivatives that give the sums.
    grid(E.lo, E.hi, g[0] + 1, g[1] + 1, xs = {}, ws = {}); const int all = r + (int)ws.size(); Matrix T(all, n); for (int k = 0; k < all; k++) { E.values(k < r ? &x[2 * S[k]] : &xs[2 * (k - r)], f.data()); for (int l = 0; l < n; l++) T.col(l)[k] = f[l]; if (k >= r) put(xs[2 * (k - r)], xs[2 * (k - r) + 1], 0); }
    const Factors H(T, false, 0); c.resize(all); for (int p = 0; p < np; p++) { std::fill(c.begin(), c.end(), 0.0); for (int l = 0; l < n; l++) c[l] = (M.col(p)[l] - dotn(H.Q.col(l), c.data(), l)) / H.Q.col(l)[l]; for (int k = n; k-- > 0;) H.reflect(k, c.data()); for (int k = 0; k < all; k++) N.dw[at + (size_t)k * np + p] = c[k]; } }
  N.start.push_back((int)N.w.size()); R.uv.swap(N.uv); R.w.swap(N.w); R.start.swap(N.start); R.dw.swap(N.dw); }
}  // namespace sc
