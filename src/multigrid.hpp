// Solution of K x = b for the symmetric positive definite matrices of the harmonic maps of meshes: conjugate gradients with one V-cycle of algebraic multigrid as preconditioner.
// Smoothed aggregation [Vanek, Mandel, Brezina 1996]: every coarse unknown stands for a node and its neighbours; one sweep of Gauss-Seidel before and one after, in the opposite order, so that the
// preconditioner is symmetric. The number of steps, about 20 to a residual of 1e-15, does not grow with the mesh; with the diagonal as preconditioner it was 340 for 160 000 nodes.
#pragma once
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>
#include "parallel.hpp"
namespace sc {
class Multigrid {
  struct Sparse { int n = 0, m = 0; std::vector<int> p{0}, c; std::vector<double> v, d; };      // rows; for square matrices the diagonal is kept apart in d
  struct Level { Sparse A, P, R; };
  std::vector<Level> level; std::vector<double> chol;      // the coarsest level is solved by Cholesky factors, or, if the matrix cannot be made small, only smoothed
  static constexpr int DIRECT = 200, LARGEST = 1200;
  // sum of products of rows: row(i, add) calls add(column, value)
  template <class F> static void fill(Sparse &A, bool square, const F &row) {
    std::vector<int> at(A.m, -1); if (square) A.d.assign(A.n, 0); A.p.reserve(A.n + 1);
    for (int i = 0; i < A.n; i++) { const int b = (int)A.c.size(); row(i, [&](int c, double v) { if (square && c == i) { A.d[i] += v; return; } if (at[c] < b) { at[c] = (int)A.c.size(); A.c.push_back(c); A.v.push_back(0); } A.v[at[c]] += v; }); A.p.push_back((int)A.c.size()); } }
  static Sparse transposed(const Sparse &A) {
    Sparse T; T.n = A.m; T.m = A.n; T.p.assign(T.n + 1, 0); for (int c : A.c) T.p[c + 1]++; for (int i = 0; i < T.n; i++) T.p[i + 1] += T.p[i]; T.c.resize(A.c.size()); T.v.resize(A.c.size());
    std::vector<int> q(T.p.begin(), T.p.end() - 1); for (int i = 0; i < A.n; i++) for (int k = A.p[i]; k < A.p[i + 1]; k++) { int &z = q[A.c[k]]; T.c[z] = i; T.v[z++] = A.v[k]; } return T; }
  static bool coarsen(Level &L, Sparse &C) {
    const Sparse &A = L.A; const int n = A.n; std::vector<int> g(n, -1); int ng = 0; auto strong = [&](int i, int k) { return A.v[k] < 0 && A.v[k] * A.v[k] > 4e-4 * A.d[i] * A.d[A.c[k]]; };
    for (int i = 0; i < n; i++) { if (g[i] >= 0) continue; bool free = true; for (int k = A.p[i]; k < A.p[i + 1] && free; k++) free = !(strong(i, k) && g[A.c[k]] >= 0); if (!free) continue; g[i] = ng; for (int k = A.p[i]; k < A.p[i + 1]; k++) if (strong(i, k)) g[A.c[k]] = ng; ng++; }
    std::vector<int> h = g; for (int i = 0; i < n; i++) if (g[i] < 0) { double b = 0; for (int k = A.p[i]; k < A.p[i + 1]; k++) if (strong(i, k) && g[A.c[k]] >= 0 && -A.v[k] > b) { b = -A.v[k]; h[i] = g[A.c[k]]; } }
    for (int &a : h) if (a < 0) a = ng++;
    if (ng > 0.7 * n) return false;
    // largest eigenvalue of D^-1 A: some steps of the power method, but not more than the bound of Gershgorin
    double bound = 0, most = 0; for (int i = 0; i < n; i++) { double s = A.d[i]; for (int k = A.p[i]; k < A.p[i + 1]; k++) s += std::fabs(A.v[k]); bound = std::max(bound, s / A.d[i]); }
    { std::vector<double> x(n), y(n); for (int i = 0; i < n; i++) x[i] = 1 + 0.0005 * ((i * 2654435761u >> 8) % 1000); for (int t = 0; t < 12; t++) { most = 0; for (int i = 0; i < n; i++) { double s = A.d[i] * x[i]; for (int k = A.p[i]; k < A.p[i + 1]; k++) s += A.v[k] * x[A.c[k]]; y[i] = s / A.d[i]; most = std::max(most, std::fabs(y[i])); } for (int i = 0; i < n; i++) x[i] = y[i] / most; } }
    const double w = 4 / (3 * std::min(bound, 1.1 * most)); Sparse P; P.n = n; P.m = ng; fill(P, false, [&](int i, auto add) { add(h[i], 1 - w); for (int k = A.p[i]; k < A.p[i + 1]; k++) add(h[A.c[k]], -w * A.v[k] / A.d[i]); });
    Sparse Q; Q.n = n; Q.m = ng; fill(Q, false, [&](int i, auto add) { for (int j = P.p[i]; j < P.p[i + 1]; j++) add(P.c[j], A.d[i] * P.v[j]); for (int k = A.p[i]; k < A.p[i + 1]; k++) for (int j = P.p[A.c[k]]; j < P.p[A.c[k] + 1]; j++) add(P.c[j], A.v[k] * P.v[j]); });
    Sparse R = transposed(P); C.n = C.m = ng; fill(C, true, [&](int i, auto add) { for (int k = R.p[i]; k < R.p[i + 1]; k++) for (int j = Q.p[R.c[k]]; j < Q.p[R.c[k] + 1]; j++) add(Q.c[j], R.v[k] * Q.v[j]); });
    L.P = std::move(P); L.R = std::move(R); return true; }
  // B columns side by side in memory
  template <int B> static void sweep(const Sparse &A, const double *f, double *x, bool up) {
    for (int j = 0; j < A.n; j++) { const int i = up ? j : A.n - 1 - j; double s[B]; for (int c = 0; c < B; c++) s[c] = f[i * (size_t)B + c]; for (int k = A.p[i]; k < A.p[i + 1]; k++) { const double *o = x + A.c[k] * (size_t)B, v = A.v[k]; for (int c = 0; c < B; c++) s[c] -= v * o[c]; } const double g = 1 / A.d[i]; for (int c = 0; c < B; c++) x[i * (size_t)B + c] = s[c] * g; } }
  template <int B> static void times(const Sparse &A, const double *x, double *y) {      // with the diagonal, if there is one
    for (int i = 0; i < A.n; i++) { double s[B]; const double g = A.d.empty() ? 0 : A.d[i]; for (int c = 0; c < B; c++) s[c] = A.d.empty() ? 0 : g * x[i * (size_t)B + c]; for (int k = A.p[i]; k < A.p[i + 1]; k++) { const double *o = x + A.c[k] * (size_t)B, v = A.v[k]; for (int c = 0; c < B; c++) s[c] += v * o[c]; } for (int c = 0; c < B; c++) y[i * (size_t)B + c] = s[c]; } }
  struct Work { std::vector<std::vector<double>> x, b, r; };
  template <int B> void cycle(Work &w, size_t l) const {
    const Sparse &A = level[l].A; const size_t n = A.n; double *x = w.x[l].data(); const double *f = w.b[l].data();
    if (l + 1 == level.size() && !chol.empty()) {
      for (size_t i = 0; i < n; i++) for (int c = 0; c < B; c++) { double s = f[i * B + c]; for (size_t j = 0; j < i; j++) s -= chol[i * n + j] * x[j * B + c]; x[i * B + c] = s / chol[i * n + i]; }
      for (size_t i = n; i-- > 0;) for (int c = 0; c < B; c++) { double s = x[i * B + c]; for (size_t j = i + 1; j < n; j++) s -= chol[j * n + i] * x[j * B + c]; x[i * B + c] = s / chol[i * n + i]; }
      return; }
    std::fill(w.x[l].begin(), w.x[l].end(), 0.0); sweep<B>(A, f, x, true);
    if (l + 1 < level.size()) { double *r = w.r[l].data(); times<B>(A, x, r); for (size_t i = 0; i < n * B; i++) r[i] = f[i] - r[i]; times<B>(level[l].R, r, w.b[l + 1].data()); cycle<B>(w, l + 1); times<B>(level[l].P, w.x[l + 1].data(), r); for (size_t i = 0; i < n * B; i++) x[i] += r[i]; }
    sweep<B>(A, f, x, false); }
  template <int B> void block(const double *b, double *to, int nc, const int *col) const {
    const Sparse &A = level[0].A; const size_t n = A.n; Work w; for (auto &L : level) { w.x.emplace_back((size_t)L.A.n * B); w.b.emplace_back((size_t)L.A.n * B); w.r.emplace_back((size_t)L.A.n * B); }
    std::vector<double> x(n * B, 0), p(n * B, 0), q(n * B), &r = w.b[0], &z = w.x[0]; for (size_t i = 0; i < n; i++) for (int c = 0; c < B; c++) r[i * B + c] = b[i * nc + col[c]];
    double rz[B] = {}, r0[B] = {}; for (int it = 0; it < 1000; it++) {
      cycle<B>(w, 0); double rn[B] = {}, be[B], pq[B] = {}, al[B]; for (size_t i = 0; i < n; i++) for (int c = 0; c < B; c++) rn[c] += r[i * B + c] * z[i * B + c]; if (!it) std::copy(rn, rn + B, r0);
      bool open[B], any = false; for (int c = 0; c < B; c++) { any |= open[c] = rn[c] > 1e-30 * r0[c] && rn[c] > 1e-300; be[c] = it && rz[c] > 0 ? rn[c] / rz[c] : 0; rz[c] = rn[c]; } if (!any) break;
      for (size_t i = 0; i < n; i++) for (int c = 0; c < B; c++) p[i * B + c] = z[i * B + c] + be[c] * p[i * B + c];
      times<B>(A, p.data(), q.data()); for (size_t i = 0; i < n; i++) for (int c = 0; c < B; c++) pq[c] += p[i * B + c] * q[i * B + c]; for (int c = 0; c < B; c++) al[c] = open[c] && pq[c] > 0 ? rz[c] / pq[c] : 0;
      for (size_t i = 0; i < n; i++) for (int c = 0; c < B; c++) { x[i * B + c] += al[c] * p[i * B + c]; r[i * B + c] -= al[c] * q[i * B + c]; } }
    for (size_t i = 0; i < n; i++) for (int c = 0; c < B; c++) to[i * nc + col[c]] = x[i * B + c]; }

 public:
  // K = diag - W: rows ptr, columns col (negative ones do not belong to the matrix), entries w
  Multigrid(const std::vector<int> &ptr, const std::vector<int> &col, const std::vector<double> &w, const std::vector<double> &diag) {
    level.emplace_back(); Sparse &A = level[0].A; A.n = A.m = (int)diag.size(); A.d = diag; A.p.reserve(A.n + 1); A.c.reserve(col.size()); A.v.reserve(col.size()); for (int i = 0; i < A.n; i++) { for (int k = ptr[i]; k < ptr[i + 1]; k++) if (col[k] >= 0) { A.c.push_back(col[k]); A.v.push_back(-w[k]); } A.p.push_back((int)A.c.size()); }
    while (level.back().A.n > DIRECT) { Sparse C; if (!coarsen(level.back(), C)) break; level.emplace_back(); level.back().A = std::move(C); }
    const Sparse &C = level.back().A; const size_t n = C.n; if (n > LARGEST) return; chol.assign(n * n, 0);
    for (size_t i = 0; i < n; i++) { chol[i * n + i] = C.d[i]; for (int k = C.p[i]; k < C.p[i + 1]; k++) chol[i * n + C.c[k]] = C.v[k]; }
    for (size_t i = 0; i < n; i++) for (size_t j = 0; j <= i; j++) { double s = chol[i * n + j]; for (size_t k = 0; k < j; k++) s -= chol[i * n + k] * chol[j * n + k]; if (i > j) chol[i * n + j] = s / chol[j * n + j]; else if (s > 0) chol[i * n + i] = std::sqrt(s); else { chol.clear(); return; } } }
  // The columns `col` of the nc columns of b, stored by rows; x gets the solutions at the same places. Four columns share the work on the matrix; the blocks are solved side by side.
  void solve(const double *b, double *x, int nc, const std::vector<int> &col) const {
    parallel((col.size() + 3) / 4, [&](size_t k) { const int *c = col.data() + 4 * k; switch (std::min<size_t>(4, col.size() - 4 * k)) { case 1: return block<1>(b, x, nc, c); case 2: return block<2>(b, x, nc, c); case 3: return block<3>(b, x, nc, c); default: return block<4>(b, x, nc, c); } }); }
};
}  // namespace sc
