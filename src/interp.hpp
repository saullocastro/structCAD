// Interpolation with parameters that may move with the design, shared by curves, lofts and sweeps.
#pragma once
#include "build.hpp"
namespace sc {
void interp(const std::vector<double> &u, int p, bool ends, std::vector<double> &K, std::vector<std::vector<double>> &inv);
E3 comb(const std::vector<double> &c, const std::vector<E3> &p);
// Interpolating spline whose parameters u may depend on the design. The knots of a curve or surface are plain numbers, so for
// moving parameters the spline is converted to Bezier form: its control points then carry the whole dependence of the shape.
struct Interp {
  int p, N; bool ends, moving = false; std::vector<double> K; std::vector<std::vector<double>> inv; std::vector<Expr> T; std::vector<std::vector<Expr>> A;
  static bool zero(const Expr &e) { return e.isconst() && e.c == 0; }
  Interp(const std::vector<Expr> &u, int p_, bool e) : p(p_), N((int)u.size() + (e ? 2 : 0)), ends(e) {
    int n = (int)u.size(); for (auto &q : u) moving |= !q.isconst(); std::vector<double> v; for (auto &q : u) v.push_back(q.c); if (!moving) { interp(v, p, ends, K, inv); return; }
    T.assign(p + 1, Expr(0.0)); if (ends) for (int i = 1; i < n - 1; i++) T.push_back(u[i]); else for (int j = 1; j < N - p; j++) { Expr s(0.0); for (int i = j; i < j + p; i++) s = s + u[i]; T.push_back(s / Expr((double)p)); } for (int i = 0; i <= p; i++) T.push_back(Expr(1.0));
    std::vector<double> Tv; for (auto &q : T) Tv.push_back(q.c); A.assign(N, std::vector<Expr>(N, Expr(0.0)));
    for (int i = 0; i < n; i++) { int row = !ends || i == 0 ? i : i == n - 1 ? N - 1 : i + 1; if (i == 0 || i == n - 1) { A[row][i ? N - 1 : 0] = Expr(1.0); continue; } int s = find_span(Tv, p, N, v[i]); std::vector<Expr> B(p + 1), l(p + 1), r(p + 1); B[0] = Expr(1.0);
      for (int j = 1; j <= p; j++) { l[j] = u[i] - T[s + 1 - j]; r[j] = T[s + j] - u[i]; Expr sv(0.0); for (int k = 0; k < j; k++) { Expr t = B[k] / (T[s + k + 1] - T[s + 1 - j + k]); B[k] = sv + r[k + 1] * t; sv = l[j - k] * t; } B[j] = sv; }
      for (int j = 0; j <= p; j++) A[row][s - p + j] = B[j]; }
    if (ends) { Expr a = Expr((double)p) / (T[p + 1] - T[1]), b = Expr((double)p) / (T[N + p - 1] - T[N - 1]); A[1][0] = -a; A[1][1] = a; A[N - 2][N - 2] = -b; A[N - 2][N - 1] = b; }
    for (int c = 0; c < N; c++) for (int q = c + 1; q < N; q++) { if (zero(A[q][c])) continue; Expr f = A[q][c] / A[c][c]; for (int k = c + 1; k < N; k++) if (!zero(A[c][k])) A[q][k] = A[q][k] - f * A[c][k]; A[q][c] = f; }   // totally positive: no pivoting
    K.assign(p + 1, 0.0); for (int i = p + 1; i < N; i++) for (int j = 0; j < p; j++) K.push_back(Tv[i]); for (int i = 0; i <= p; i++) K.push_back(1.0); }
  std::vector<E3> operator()(const std::vector<E3> &d, const E3 *d0 = nullptr, const E3 *d1 = nullptr) const {      // control points
    std::vector<E3> q = d; if (!moving) { if (ends) { q.push_back(*d0); q.push_back(*d1); } std::vector<E3> r; for (auto &w : inv) r.push_back(comb(w, q)); r.front() = d.front(); r.back() = d.back(); return r; }
    if (ends) { q.insert(q.begin() + 1, *d0); q.insert(q.end() - 1, *d1); }
    for (int c = 0; c < N; c++) for (int i = c + 1; i < N; i++) if (!zero(A[i][c])) q[i] = q[i] - q[c] * A[i][c]; for (int c = N - 1; c >= 0; c--) { for (int k = c + 1; k < N; k++) if (!zero(A[c][k])) q[c] = q[c] - q[k] * A[c][k]; q[c] = q[c] / A[c][c]; }
    std::vector<E3> r{d.front()}; for (int s = p; s < N; s++) for (int j = 1; j <= p; j++) { std::vector<E3> b(q.begin() + (s - p), q.begin() + s + 1);      // blossom of the span at (a, .., a, b, .., b)
        for (int k = 1; k <= p; k++) { const Expr &x = k <= j ? T[s + 1] : T[s]; for (int i = p; i >= k; i--) { const Expr &lo = T[s - p + i], &hi = T[s + i + 1 - k]; Expr f = (x - lo) / (hi - lo); b[i] = b[i - 1] * (Expr(1.0) - f) + b[i] * f; } } r.push_back(b[p]); }
    r.back() = d.back(); return r; } };
// Cubic spline in Bezier form through points at u, C2, with zero second derivative or a given first one at the ends, or periodic.
struct Across {
  int n, N; bool cyc, fix[2]; std::vector<Expr> h; std::vector<std::vector<Expr>> A; static bool zero(const Expr &e) { return e.isconst() && e.c == 0; }
  Across(const std::vector<Expr> &u, bool cyclic, bool f0, bool f1) : n((int)u.size() - 1), cyc(cyclic), fix{f0, f1} {
    for (int i = 0; i < n; i++) h.push_back(u[i + 1] - u[i]); N = cyc ? n : n + 1; A.assign(N, std::vector<Expr>(N, Expr(0.0)));
    for (int i = 0; i < N; i++) { if (!cyc && (i == 0 || i == n) && fix[i > 0]) { A[i][i] = Expr(1.0); continue; } if (cyc || i > 0) { const int k = (i + n - 1) % n, j = cyc ? k : i - 1; A[i][i] = A[i][i] + Expr(2.0) / h[k]; A[i][j] = A[i][j] + Expr(1.0) / h[k]; } if (cyc || i < n) { const int j = (i + 1) % N; A[i][i] = A[i][i] + Expr(2.0) / h[i]; A[i][j] = A[i][j] + Expr(1.0) / h[i]; } }
    for (int c = 0; c < N; c++) for (int q = c + 1; q < N; q++) { if (zero(A[q][c])) continue; const Expr f = A[q][c] / A[c][c]; for (int k = c + 1; k < N; k++) if (!zero(A[c][k])) A[q][k] = A[q][k] - f * A[c][k]; A[q][c] = f; } }      // diagonally dominant: no pivoting
  std::vector<E3> operator()(const std::vector<E3> &P, const E3 *d0, const E3 *d1) const {
    auto at = [&](int i) { return P[cyc ? i % n : i]; }; std::vector<E3> b; for (int i = 0; i < N; i++) { if (!cyc && (i == 0 || i == n) && fix[i > 0]) { b.push_back(i ? *d1 : *d0); continue; } E3 r(0, 0, 0); if (cyc || i > 0) { const int k = (i + n - 1) % n; r = r + (at(i) - at(k)) * (Expr(3.0) / (h[k] * h[k])); } if (cyc || i < n) r = r + (at(i + 1) - at(i)) * (Expr(3.0) / (h[i] * h[i])); b.push_back(r); }
    for (int c = 0; c < N; c++) for (int i = c + 1; i < N; i++) if (!zero(A[i][c])) b[i] = b[i] - b[c] * A[i][c]; for (int c = N - 1; c >= 0; c--) { for (int k = c + 1; k < N; k++) if (!zero(A[c][k])) b[c] = b[c] - b[k] * A[c][k]; b[c] = b[c] / A[c][c]; }
    std::vector<E3> r{P[0]}; const Expr t(1 / 3.0); for (int i = 0; i < n; i++) { const int j = cyc ? (i + 1) % n : i + 1; r.push_back(at(i) + b[i] * (h[i] * t)); r.push_back(at(i + 1) - b[j] * (h[i] * t)); r.push_back(at(i + 1)); } return r; } };
}  // namespace sc
