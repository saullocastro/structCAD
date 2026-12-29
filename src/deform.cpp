// Displacement fields on parts: search in finite element meshes, a smooth map of space fitted to nodal values, and the part carried by a map.
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <queue>
#include <set>
#include "build.hpp"
#include "pyconv.hpp"
namespace sc {
namespace {
namespace py = pybind11;
using Arr = py::array_t<double, py::array::c_style | py::array::forcecast>; using IArr = py::array_t<int, py::array::c_style | py::array::forcecast>;
py::array_t<double> out3(size_t n) { return py::array_t<double>({(py::ssize_t)n, (py::ssize_t)3}); }
void need3(const Arr &x) { if (x.ndim() != 2 || x.shape(1) != 3) throw std::invalid_argument("points must have shape (n, 3)"); }

// ================================================================================================ search in a mesh
// Shape functions are given as monomials and coefficients (elements.py): N_n(s) = sum_b m_b(s) C[b][n].
enum Kind { Line, Tri, Quad, Tet, Hex, Wedge };
struct Type { int kind, dim, nb, nn; std::vector<int> e; std::vector<double> C; std::vector<int> conn; };
struct Dom { int kind, k; V3 o, t[3]; };                    // part of a reference element: s = o + sum x_i t_i with x in the domain of the kind
struct Geo {                                                // position of one element as a polynomial in the reference coordinates
  const Type &T; std::vector<V3> q;
  Geo(const Type &t, const std::vector<V3> &X, int el) : T(t), q(t.nb) { for (int b = 0; b < t.nb; b++) for (int n = 0; n < t.nn; n++) q[b] += X[t.conn[el * t.nn + n]] * t.C[b * t.nn + n]; }
  void at(const V3 &s, int order, V3 &x, V3 *d, V3 (*dd)[3]) const {
    double P[3][3], D[3][3], H[3][3]; for (int i = 0; i < 3; i++) { P[i][0] = 1; P[i][1] = s[i]; P[i][2] = s[i] * s[i]; D[i][0] = 0; D[i][1] = 1; D[i][2] = 2 * s[i]; H[i][0] = H[i][1] = 0; H[i][2] = 2; }
    x = V3(); for (int i = 0; i < 3; i++) { d[i] = V3(); for (int j = 0; j < 3; j++) dd[i][j] = V3(); }
    for (int b = 0; b < T.nb; b++) { const int *e = &T.e[3 * b]; const double p0 = P[0][e[0]], p1 = P[1][e[1]], p2 = P[2][e[2]], d0 = D[0][e[0]], d1 = D[1][e[1]], d2 = D[2][e[2]];
      x += q[b] * (p0 * p1 * p2); d[0] += q[b] * (d0 * p1 * p2); d[1] += q[b] * (p0 * d1 * p2); d[2] += q[b] * (p0 * p1 * d2);
      if (order > 1) { dd[0][0] += q[b] * (H[0][e[0]] * p1 * p2); dd[1][1] += q[b] * (p0 * H[1][e[1]] * p2); dd[2][2] += q[b] * (p0 * p1 * H[2][e[2]]); dd[0][1] += q[b] * (d0 * d1 * p2); dd[0][2] += q[b] * (d0 * p1 * d2); dd[1][2] += q[b] * (p0 * d1 * d2); } }
    dd[1][0] = dd[0][1]; dd[2][0] = dd[0][2]; dd[2][1] = dd[1][2]; }
};
int dim_of(int k) { return k == Line ? 1 : k <= Quad ? 2 : 3; }
V3 middle(int kind) { return kind == Tri ? V3(1 / 3., 1 / 3., 0) : kind == Tet ? V3(.25, .25, .25) : kind == Wedge ? V3(1 / 3., 1 / 3., 0) : V3(); }
double beyond(int kind, const V3 &s) {                      // how far outside its domain, in reference coordinates; negative inside
  auto box = [&](int i) { return std::fabs(s[i]) - 1; };
  switch (kind) { case Line: return box(0); case Quad: return std::max(box(0), box(1)); case Hex: return std::max({box(0), box(1), box(2)}); case Tri: return std::max({-s.x, -s.y, s.x + s.y - 1}); case Tet: return std::max({-s.x, -s.y, -s.z, s.x + s.y + s.z - 1}); default: return std::max({-s.x, -s.y, s.x + s.y - 1, box(2)}); } }
std::vector<Dom> sides(const Dom &D) {
  auto P = [&](double a, double b, double c) { return D.o + D.t[0] * a + D.t[1] * b + D.t[2] * c; };
  auto L = [](const V3 &a, const V3 &b) { return Dom{Line, 1, (a + b) * .5, {(b - a) * .5, V3(), V3()}}; }; auto T = [](const V3 &a, const V3 &b, const V3 &c) { return Dom{Tri, 2, a, {b - a, c - a, V3()}}; }; auto Q = [](const V3 &a, const V3 &b, const V3 &d) { return Dom{Quad, 2, (b + d) * .5, {(b - a) * .5, (d - a) * .5, V3()}}; };
  switch (D.kind) {
    case Tri: { const V3 a = P(0, 0, 0), b = P(1, 0, 0), c = P(0, 1, 0); return {L(a, b), L(b, c), L(c, a)}; }
    case Quad: { const V3 a = P(-1, -1, 0), b = P(1, -1, 0), c = P(1, 1, 0), d = P(-1, 1, 0); return {L(a, b), L(b, c), L(c, d), L(d, a)}; }
    case Tet: { const V3 a = P(0, 0, 0), b = P(1, 0, 0), c = P(0, 1, 0), d = P(0, 0, 1); return {T(a, b, c), T(a, b, d), T(b, c, d), T(a, c, d)}; }
    case Hex: { std::vector<Dom> r; for (double z : {-1., 1.}) { r.push_back(Q(P(-1, -1, z), P(1, -1, z), P(-1, 1, z))); r.push_back(Q(P(-1, z, -1), P(1, z, -1), P(-1, z, 1))); r.push_back(Q(P(z, -1, -1), P(z, 1, -1), P(z, -1, 1))); } return r; }
    case Wedge: return {T(P(0, 0, -1), P(1, 0, -1), P(0, 1, -1)), T(P(0, 0, 1), P(1, 0, 1), P(0, 1, 1)), Q(P(0, 0, -1), P(1, 0, -1), P(0, 0, 1)), Q(P(1, 0, -1), P(0, 1, -1), P(1, 0, 1)), Q(P(0, 1, -1), P(0, 0, -1), P(0, 1, 1))};
    default: return {}; } }
bool solve_small(int k, double A[3][3], double b[3]) {      // symmetric or not, with pivoting
  for (int c = 0; c < k; c++) { int p = c; for (int r = c + 1; r < k; r++) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r; if (!(std::fabs(A[p][c]) > 1e-300)) return false; for (int j = 0; j < k; j++) std::swap(A[p][j], A[c][j]); std::swap(b[p], b[c]); for (int r = 0; r < k; r++) if (r != c) { const double f = A[r][c] / A[c][c]; for (int j = c; j < k; j++) A[r][j] -= f * A[c][j]; b[r] -= f * b[c]; } }
  for (int c = 0; c < k; c++) b[c] /= A[c][c]; return true; }
// Newton iteration in the plane, line or space of a part of the reference element: the point itself in solids, else the foot of the normal
bool foot(const Geo &g, const Dom &D, const V3 &X, V3 &x) {
  for (int it = 0; it < 40; it++) { V3 y, d[3], dd[3][3]; const V3 s = D.o + D.t[0] * x.x + D.t[1] * x.y + D.t[2] * x.z; g.at(s, D.k < 3 ? 2 : 1, y, d, dd); const V3 r = X - y; V3 e[3]; for (int i = 0; i < D.k; i++) for (int j = 0; j < 3; j++) e[i] += d[j] * D.t[i][j];
    double A[3][3], b[3]; if (D.k == 3) { for (int i = 0; i < 3; i++) { b[i] = r[i]; for (int j = 0; j < 3; j++) A[i][j] = e[j][i]; } if (!solve_small(3, A, b)) return false; }
    else { double M[3][3]; for (int i = 0; i < D.k; i++) { b[i] = dot(e[i], r); for (int j = 0; j < D.k; j++) { V3 h; for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) if (D.t[i][a] != 0 && D.t[j][c] != 0) h += dd[a][c] * (D.t[i][a] * D.t[j][c]); M[i][j] = dot(e[i], e[j]); A[i][j] = M[i][j] - dot(r, h); } }
      const double full = D.k == 1 ? A[0][0] : A[0][0] * A[1][1] - A[0][1] * A[1][0], flat = D.k == 1 ? M[0][0] : M[0][0] * M[1][1] - M[0][1] * M[1][0]; if (!(A[0][0] > 0 && full > 1e-3 * flat)) for (int i = 0; i < D.k; i++) for (int j = 0; j < D.k; j++) A[i][j] = M[i][j];
      if (!solve_small(D.k, A, b)) return false; }
    double n = 0; for (int i = 0; i < D.k; i++) n = std::max(n, std::fabs(b[i])); if (!std::isfinite(n)) return false; const double f = n > 1 ? 1 / n : 1; for (int i = 0; i < D.k; i++) x[i] += f * b[i];
    if (n < 1e-14 || (n < 1e-7 && it > 25)) return true; if (beyond(D.kind, x) > 20) return false; }
  return false; }
// nearest point of an element: inside, or on one of its sides
void nearest(const Geo &g, const Dom &D, const V3 &X, double &best, V3 &s) {
  V3 x = middle(D.kind); if (foot(g, D, X, x) && beyond(D.kind, x) <= 1e-9) { V3 y, d[3], dd[3][3]; const V3 z = D.o + D.t[0] * x.x + D.t[1] * x.y + D.t[2] * x.z; g.at(z, 1, y, d, dd); const double r = norm(X - y); if (r < best) best = r, s = z; return; }
  if (D.kind == Line) { for (double a : {-1., 1.}) { V3 y, d[3], dd[3][3]; const V3 z = D.o + D.t[0] * a; g.at(z, 1, y, d, dd); const double r = norm(X - y); if (r < best) best = r, s = z; } return; }
  for (auto &q : sides(D)) nearest(g, q, X, best, s); }

class Search {
  std::vector<V3> X; std::vector<Type> T; std::vector<std::pair<int, int>> el; BoxTree tree; std::vector<double> size;
  static Dom whole(int kind) { return {kind, dim_of(kind), V3(), {V3(1, 0, 0), V3(0, 1, 0), V3(0, 0, 1)}}; }
 public:
  Search(const Arr &x, const py::list &types) {
    need3(x); auto r = x.unchecked<2>(); for (py::ssize_t i = 0; i < x.shape(0); i++) X.push_back({r(i, 0), r(i, 1), r(i, 2)}); std::vector<BBox> b;
    for (auto h : types) { auto t = h.cast<py::tuple>(); Type q; q.kind = t[0].cast<int>(); q.dim = dim_of(q.kind); auto e = t[1].cast<IArr>(); auto C = t[2].cast<Arr>(); auto c = t[3].cast<IArr>(); q.nb = (int)e.shape(0); q.nn = (int)C.shape(1); q.e.assign(3 * q.nb, 0); for (int i = 0; i < q.nb; i++) for (int k = 0; k < e.shape(1); k++) q.e[3 * i + k] = e.at(i, k); q.C.assign(C.data(), C.data() + C.size()); q.conn.assign(c.data(), c.data() + c.size());
      for (int i = 0; i < c.shape(0); i++) { BBox a; for (int k = 0; k < q.nn; k++) a.add(X[q.conn[i * q.nn + k]]); size.push_back(a.diag()); a.grow(q.nn > (q.kind == Line ? 2 : q.kind == Tri ? 3 : q.kind <= Tet ? 4 : q.kind == Hex ? 8 : 6) ? 0.25 * a.diag() : 1e-9 * a.diag()); b.push_back(a); el.push_back({(int)T.size(), i}); }      // a curved element can reach beyond the box of its nodes
      T.push_back(q); }
    tree = BoxTree(b); }
  // type, element, reference coordinates (continued beyond the element for points next to it), those of the nearest point, distance, size of the element
  py::tuple find(const Arr &x) const {
    need3(x); if (el.empty()) throw std::invalid_argument("the mesh has no elements"); const py::ssize_t n = x.shape(0); py::array_t<int> t(n), e(n); py::array_t<double> s = out3(n), c = out3(n), d(n), h(n); auto in = x.unchecked<2>(); auto S = s.mutable_unchecked<2>(), C = c.mutable_unchecked<2>();
    for (py::ssize_t i = 0; i < n; i++) { const V3 p(in(i, 0), in(i, 1), in(i, 2)); if (!std::isfinite(dot(p, p))) throw std::invalid_argument("point " + std::to_string(i) + " is not finite"); int found = -1; V3 a, near; double best = 1e300;
      for (int k : tree.at(p)) { const Type &q = T[el[k].first]; if (q.dim < 3) break; const Geo g(q, X, el[k].second); V3 z = middle(q.kind); if (!foot(g, whole(q.kind), p, z)) continue; if (beyond(q.kind, z) <= 1e-10) { found = k; a = near = z; best = 0; break; } }
      if (found < 0) { auto gap = [&](const BBox &b) { double r = 0; for (int k = 0; k < 3; k++) { const double z = std::max({0.0, b.lo[k] - p[k], p[k] - b.hi[k]}); r += z * z; } return std::sqrt(r); };
        std::priority_queue<std::pair<double, int>, std::vector<std::pair<double, int>>, std::greater<std::pair<double, int>>> Q; Q.push({gap(tree.n[0].box), 0});
        while (!Q.empty() && Q.top().first < best) { const auto &q = tree.n[Q.top().second]; Q.pop(); if (q.kid >= 0) { for (int k : {q.kid, q.kid + 1}) { const double z = gap(tree.n[k].box); if (z < best) Q.push({z, k}); } continue; }
          for (int j = q.lo; j < q.hi; j++) { const int k = tree.item[j]; if (gap(tree.b[k]) >= best) continue; const Type &y = T[el[k].first]; double r = best; V3 z; nearest(Geo(y, X, el[k].second), whole(y.kind), p, r, z); if (r < best * (1 - 1e-12)) best = r, found = k, near = z; } }
        if (found < 0) throw std::runtime_error("no nearest element found"); const Type &y = T[el[found].first]; a = near; V3 z = near; if (foot(Geo(y, X, el[found].second), whole(y.kind), p, z) && norm(z - near) < 0.5) a = z; }
      t.mutable_data()[i] = el[found].first; e.mutable_data()[i] = el[found].second; d.mutable_data()[i] = best; h.mutable_data()[i] = size[found]; for (int k = 0; k < 3; k++) S(i, k) = a[k], C(i, k) = near[k]; }
    return py::make_tuple(t, e, s, c, d, h); }
};

// ================================================================================================ linear systems
// conjugate gradients with diagonal scaling for a symmetric positive definite matrix given by triplets, several right-hand sides
py::array_t<double> solve_spd(int n, const IArr &I, const IArr &J, const Arr &A, const Arr &B, double tol) {
  const size_t nz = A.size(); const int nc = B.ndim() == 2 ? (int)B.shape(1) : 1; std::vector<size_t> ptr(n + 1, 0); std::vector<int> col(nz); std::vector<double> a(nz), dg(n, 0); const int *i0 = I.data(), *j0 = J.data(); const double *v = A.data();
  for (size_t k = 0; k < nz; k++) { ptr[i0[k] + 1]++; if (i0[k] == j0[k]) dg[i0[k]] += v[k]; } for (int i = 0; i < n; i++) ptr[i + 1] += ptr[i]; { auto at = ptr; for (size_t k = 0; k < nz; k++) { const size_t z = at[i0[k]]++; col[z] = j0[k]; a[z] = v[k]; } }
  { std::vector<double> sum(n, 0); std::vector<int> mark(n, -1), cs; size_t w = 0, lo = 0; for (int i = 0; i < n; i++) { cs.clear(); const size_t hi = ptr[i + 1]; for (size_t k = lo; k < hi; k++) { if (mark[col[k]] != i) mark[col[k]] = i, sum[col[k]] = 0, cs.push_back(col[k]); sum[col[k]] += a[k]; } lo = hi; for (int c : cs) col[w] = c, a[w++] = sum[c]; ptr[i + 1] = w; } }
  for (int i = 0; i < n; i++) if (!(dg[i] > 0)) throw std::runtime_error("a node is not held by any element");
  py::array_t<double> R({(py::ssize_t)n, (py::ssize_t)nc}); std::vector<double> x(n), r(n), z(n), p(n), q(n);
  for (int c = 0; c < nc; c++) { double rz = 0; for (int i = 0; i < n; i++) { x[i] = 0; r[i] = B.data()[i * nc + c]; z[i] = p[i] = r[i] / dg[i]; rz += r[i] * z[i]; } const double stop = tol * tol * rz; int it = 0;
    for (; rz > stop && rz > 0; it++) { if (it > 20 * n + 1000) throw std::runtime_error("the linear system did not converge"); double pq = 0; for (int i = 0; i < n; i++) { double s = 0; for (size_t k = ptr[i]; k < ptr[i + 1]; k++) s += a[k] * p[col[k]]; q[i] = s; pq += p[i] * s; } if (!(pq > 0)) break; const double al = rz / pq; double nw = 0; for (int i = 0; i < n; i++) { x[i] += al * p[i]; r[i] -= al * q[i]; z[i] = r[i] / dg[i]; nw += r[i] * z[i]; } const double be = nw / rz; rz = nw; for (int i = 0; i < n; i++) p[i] = z[i] + be * p[i]; }
    for (int i = 0; i < n; i++) R.mutable_data()[i * nc + c] = x[i]; }
  return R; }

// Least squares with a tensor product of splines in space. Every point has p + 1 basis functions per axis, from index s on. The normal equations are a band
// matrix; differences of the coefficients with small factors settle what the points leave open, and iterated corrections remove their effect elsewhere.
class Lattice {
  typedef double Q4 __attribute__((vector_size(32), aligned(8)));
  int N, b, n[3], np[3], K; size_t m; std::vector<int> at; std::vector<double> val, w, L;
  static double prod(const double *x, const double *y, int k) { Q4 s = {0, 0, 0, 0}, t = s; int i = 0; for (; i + 8 <= k; i += 8) { s += *(const Q4 *)(x + i) * *(const Q4 *)(y + i); t += *(const Q4 *)(x + i + 4) * *(const Q4 *)(y + i + 4); } s += t; double r = s[0] + s[1] + s[2] + s[3]; for (; i < k; i++) r += x[i] * y[i]; return r; }
  double &l(int i, int j) { return L[(size_t)i * (b + 1) + j - i + b]; }
  void back(std::vector<double> &x, int nc) const { const size_t W = b + 1; std::vector<double> y(N); for (int c = 0; c < nc; c++) { for (int i = 0; i < N; i++) y[i] = x[(size_t)i * nc + c];
      for (int i = 0; i < N; i++) { const int lo = std::max(0, i - b); y[i] = (y[i] - prod(&L[i * W + lo - i + b], &y[lo], i - lo)) / L[i * W + b]; }
      for (int i = N - 1; i >= 0; i--) { y[i] /= L[i * W + b]; const double f = y[i]; const int lo = std::max(0, i - b); const double *q = &L[i * W + lo - i + b]; for (int j = lo; j < i; j++) y[j] -= f * q[j - lo]; } for (int i = 0; i < N; i++) x[(size_t)i * nc + c] = y[i]; } }
 public:
  Lattice(const std::array<int, 3> &num, const IArr &start, const std::array<Arr, 3> &B, const Arr &weight, const std::vector<std::pair<int, double>> &penalty) {
    for (int k = 0; k < 3; k++) n[k] = num[k], np[k] = (int)B[k].shape(1); N = n[0] * n[1] * n[2]; b = std::min(N - 1, (np[0] - 1) * n[1] * n[2] + (np[1] - 1) * n[2] + np[2] - 1); K = np[0] * np[1] * np[2]; m = weight.size(); w.assign(weight.data(), weight.data() + m); at.resize(m * K); val.resize(m * K);
    for (size_t i = 0; i < m; i++) { size_t q = i * K; const int *s = start.data() + 3 * i; for (int x = 0; x < np[0]; x++) for (int y = 0; y < np[1]; y++) for (int z = 0; z < np[2]; z++, q++) { at[q] = ((s[0] + x) * n[1] + s[1] + y) * n[2] + s[2] + z; val[q] = B[0].data()[i * np[0] + x] * B[1].data()[i * np[1] + y] * B[2].data()[i * np[2] + z]; } }
    L.assign((size_t)N * (b + 1), 0); double tr = 0; for (size_t i = 0; i < m; i++) { const int *a = &at[i * K]; const double *v = &val[i * K]; for (int j = 0; j < K; j++) { const double f = w[i] * v[j]; double *row = &L[(size_t)a[j] * (b + 1) + b - a[j]]; for (int k = 0; k <= j; k++) row[a[k]] += f * v[k]; tr += f * v[j]; } }
    const double sc = tr / N; const int st[3] = {n[1] * n[2], n[2], 1};
    for (auto &q : penalty) for (int ax = 0; ax < 3; ax++) { const int o = q.first; if (n[ax] <= o) continue; double c[5] = {1, 0, 0, 0, 0}; for (int i = 0; i < o; i++) for (int j = i + 1; j > 0; j--) c[j] -= c[j - 1]; for (int i = 0; i < N; i++) { if ((i / st[ax]) % n[ax] + o >= n[ax]) continue; for (int j = 0; j <= o; j++) for (int k = 0; k <= j; k++) l(i + j * st[ax], i + k * st[ax]) += sc * q.second * c[j] * c[k]; } if (o == 0) break; }
    const size_t W = b + 1; for (int i = 0; i < N; i++) { const int lo = std::max(0, i - b); double *r = &L[i * W + b - i]; for (int j = lo; j <= i; j++) { const int k = std::max(lo, j - b); const double s = r[j] - prod(r + k, &L[j * W + b - j + k], j - k); if (j < i) r[j] = s / L[j * W + b]; else { if (!(s > 0)) throw std::runtime_error("the points do not determine the map"); r[i] = std::sqrt(s); } } } }
  std::vector<double> apply(const double *c, int nc) const { std::vector<double> r(m * nc, 0); for (size_t i = 0; i < m; i++) for (int j = 0; j < K; j++) for (int k = 0; k < nc; k++) r[i * nc + k] += val[i * K + j] * c[(size_t)at[i * K + j] * nc + k]; return r; }
  std::vector<double> load(const double *d, int nc) const { std::vector<double> r((size_t)N * nc, 0); for (size_t i = 0; i < m; i++) for (int j = 0; j < K; j++) { const double f = w[i] * val[i * K + j]; for (int k = 0; k < nc; k++) r[(size_t)at[i * K + j] * nc + k] += f * d[i * nc + k]; } return r; }
  // coefficients for data at the points, plus an optional load on the coefficients
  py::array_t<double> fit(const Arr &d, py::object extra, int steps) const { if (d.ndim() != 2 || d.shape(0) != (py::ssize_t)m) throw std::invalid_argument("one row of data per point"); const int nc = (int)d.shape(1); auto rhs = load(d.data(), nc); if (!extra.is_none()) { auto e = extra.cast<Arr>(); for (size_t i = 0; i < rhs.size(); i++) rhs[i] += e.data()[i]; }
    std::vector<double> c((size_t)N * nc, 0); for (int it = 0; it < steps; it++) { auto r = it ? load(apply(c.data(), nc).data(), nc) : std::vector<double>(rhs.size(), 0); for (size_t i = 0; i < r.size(); i++) r[i] = rhs[i] - r[i]; back(r, nc); for (size_t i = 0; i < r.size(); i++) c[i] += r[i]; }
    py::array_t<double> R({(py::ssize_t)N, (py::ssize_t)nc}); std::copy(c.begin(), c.end(), R.mutable_data()); return R; }
};

// ================================================================================================ geometry of a part at many places
// derivatives of points with respect to all parameters, eight at a time
template <class F> py::array_t<double> rates(const Model &m, size_t n, F at) {
  const auto p0 = m.pvals(); const int np = (int)p0.size(); py::array_t<double> R({(py::ssize_t)n, (py::ssize_t)3, (py::ssize_t)np}); double *r = R.mutable_data(); Eval<double> E0(m, p0, nullptr, Eval<double>::Needed());
  for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &E0, Eval<D8>::Needed()); for (size_t i = 0; i < n; i++) { const Vec3<D8> x = at(E, i); for (int j = 0; j < 3; j++) for (int k = c; k < e; k++) r[(i * 3 + j) * np + k] = x[j].d[k - c]; } }
  return R; }
// A cone up to its tip has a developed chart, which no spline can follow at the tip. Distance from the tip and angle are used instead.
bool polar(const Surf<double> &s) { return s.type == ST::Apex; }
V2 chart(const Surf<double> &s, const V2 &c) { return polar(s) ? V2{c.u * std::cos(c.v * std::sin(s.a)), c.u * std::sin(c.v * std::sin(s.a))} : c; }
std::vector<std::vector<V2>> outline(const Model &m, int f) { const auto &s = m.ev().surf(m.F.at(f).surf); auto L = m.face_uv(f); if (!polar(s)) return L; const double sa = std::sin(s.a);
  for (auto &l : L) { double r = 0; for (auto &q : l) r = std::max(r, len2(q)); std::vector<V2> z; for (size_t i = 0; i < l.size(); i++) { auto th = [&](const V2 &q) { return std::atan2(q.v, q.u) / sa; }; if (len2(l[i]) > 1e-9 * r) z.push_back({len2(l[i]), th(l[i])}); else { z.push_back({0, th(l[(i + l.size() - 1) % l.size()])}); z.push_back({0, th(l[(i + 1) % l.size()])}); } } l = z; }
  return L; }
// Differentiability of a spline at its knots, from the difference of the two polynomials beyond the knot: it grows as h^(k+1). Splines in Bezier form
// have knots of full multiplicity that mean nothing.
template <class F> std::vector<std::pair<double, int>> joints(const std::vector<double> &K, int p, int n, double size, F gap) {
  std::vector<std::pair<double, int>> r; for (int i = p + 1; i < n;) { int j = i; while (j < n && K[j] == K[i]) j++; const double h = 0.1 * std::min(K[i] - K[i - 1], K[j] - K[i]); const double a = gap(i - 1, j - 1, K[i] + h); if (a > 1e-12 * size) { const double b = gap(i - 1, j - 1, K[i] + 0.5 * h); const int k = (int)std::lround(std::log2(a / std::max(b, 1e-300))) - 1; r.push_back({K[i], std::min(4, std::max(0, k))}); } i = j; } return r; }
template <class P> V3 span_value(const std::vector<P> &, const std::vector<V3> &cp, const std::vector<double> &w, const double *N, int p, int first, int step) { V3 r; double d = 0; for (int i = 0; i <= p; i++) { const int id = first + i * step; const double c = N[i] * (w.empty() ? 1 : w[id]); r += cp[id] * c; d += c; } return r * (1 / d); }

py::dict face_chart(const Model &m, int f) {
  const auto &s = m.ev().surf(m.F.at(f).surf); double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (auto &l : outline(m, f)) for (auto &q : l) { lo[0] = std::min(lo[0], q.u); hi[0] = std::max(hi[0], q.u); lo[1] = std::min(lo[1], q.v); hi[1] = std::max(hi[1], q.v); }
  py::dict d; bool pole[4] = {false, false, false, false}; std::vector<std::pair<double, int>> k[2]; d["inner"] = py::make_tuple(lo[0], hi[0], lo[1], hi[1]);
  for (int i = 0; i < 2; i++) { const double e = 0.02 * (hi[i] - lo[i]); lo[i] -= e; hi[i] += e; }
  if (polar(s)) { const double e = 0.02 / 1.04 * (hi[0] - lo[0]), z = lo[0] + e; if (z < 1e-9 * hi[0]) lo[0] = 0, pole[0] = true; else lo[0] = std::max(lo[0], 0.5 * z); }
  if (s.type == ST::Cone && s.b != 0) { const double t = -s.a / s.b, v0 = d["inner"].cast<py::tuple>()[2].cast<double>(), v1 = d["inner"].cast<py::tuple>()[3].cast<double>(); if (s.b > 0) lo[1] = std::max(lo[1], 0.5 * (t + v0)); else hi[1] = std::min(hi[1], 0.5 * (t + v1)); }
  if (s.type == ST::Nurbs) { const auto &U = *s.ku, &V = *s.kv; const double a[2] = {U[s.pu], V[s.pv]}, b[2] = {U[s.nu], V[s.nv]}; double size = 0; for (auto &q : s.cp) size = std::max(size, norm(q - s.cp[0]));
    for (int i = 0; i < 4; i++) { const int k2 = i / 2; double run = 0; V3 q0; for (int j = 0; j <= 6; j++) { const double w = a[1 - k2] + (b[1 - k2] - a[1 - k2]) * j / 6, x = i % 2 ? b[k2] : a[k2]; const V3 q = k2 ? s.eval<double>(w, x) : s.eval<double>(x, w); if (!j) q0 = q; run = std::max(run, norm(q - q0)); } if (run < 1e-9 * size) { if (i % 2 ? hi[k2] >= b[k2] : lo[k2] <= a[k2]) pole[i] = true, (i % 2 ? hi : lo)[k2] = i % 2 ? b[k2] : a[k2]; } }
    auto gap = [&](int dir) { return [&, dir](int l, int r, double x) { double g = 0; for (double t : {0.07, 0.31, 0.53, 0.77, 0.94}) { const double y = a[1 - dir] + t * (b[1 - dir] - a[1 - dir]); const int po = dir ? s.pu : s.pv, no = dir ? s.nu : s.nv, pi = dir ? s.pv : s.pu; const auto &Ko = dir ? U : V, &Ki = dir ? V : U; const int so = find_span(Ko, po, no, y); double No[16]; basis(Ko, po, so, y, No); V3 v[2]; for (int side : {0, 1}) { const int sp = side ? r : l; double Ni[16]; basis(Ki, pi, sp, x, Ni); double den = 0; for (int i = 0; i <= pi; i++) for (int j = 0; j <= po; j++) { const int id = dir ? (so - po + j) * s.nv + sp - pi + i : (sp - pi + i) * s.nv + so - po + j; const double c = Ni[i] * No[j] * (s.w.empty() ? 1 : s.w[id]); v[side] += s.cp[id] * c; den += c; } v[side] = v[side] * (1 / den); } g = std::max(g, norm(v[0] - v[1])); } return g; }; };
    k[0] = joints(U, s.pu, s.nu, size, gap(0)); k[1] = joints(V, s.pv, s.nv, size, gap(1)); if (s.hasoff) for (auto &q : k) for (auto &z : q) z.second = std::max(0, z.second - 1); }
  static const char *nm[] = {"plane", "cone", "apex", "sphere", "torus", "nurbs"}; d["type"] = nm[(int)s.type]; d["offset"] = s.hasoff; d["window"] = py::make_tuple(lo[0], hi[0], lo[1], hi[1]); d["poles"] = std::vector<bool>(pole, pole + 4); if (s.type == ST::Plane) { std::vector<std::vector<std::array<double, 2>>> q; for (auto &l : outline(m, f)) { q.emplace_back(); for (auto &z : l) q.back().push_back({z.u, z.v}); } d["outline"] = q; } d["joints"] = py::make_tuple(k[0], k[1]); return d; }
py::dict edge_chart(const Model &m, int e) {
  const Edge &q = m.E.at(e); py::dict d; std::vector<std::pair<double, int>> r; d["curve"] = q.curve >= 0; d["poly"] = q.pf;
  if (q.curve < 0) { if (!q.fit) for (size_t i = 1; i + 1 < q.pf.size(); i++) r.push_back({q.pf[i], 0}); }      // its fraction is measured along a polygon
  else { const auto &c = m.ev().curve(q.curve); if (c.type == CT::Nurbs) { const auto &K = *c.k; double size = 0; for (auto &x : c.cp) size = std::max(size, norm(x - c.cp[0])); auto z = joints(K, c.p, (int)c.cp.size(), size, [&](int l, int s, double x) { V3 v[2]; for (int i : {0, 1}) { const int sp = i ? s : l; double N[16]; basis(K, c.p, sp, x, N); v[i] = span_value(K, c.cp, c.w, N, c.p, sp - c.p, 1); } return norm(v[0] - v[1]); });
      for (auto &x : z) { const double f = (x.first - q.t0) / (q.t1 - q.t0); if (f > 1e-9 && f < 1 - 1e-9) r.push_back({f, x.second}); } std::sort(r.begin(), r.end()); } }
  d["joints"] = r; return d; }
py::tuple surface_at(const Model &m, int f, const Arr &uv, bool plain, bool rate) {      // plain: coordinates of the chart itself also next to a tip
  if (uv.ndim() != 2 || uv.shape(1) != 2) throw std::invalid_argument("chart coordinates must have shape (n, 2)"); const int si = m.F.at(f).surf; const auto &s = m.ev().surf(si); const size_t n = uv.shape(0); std::vector<V2> c(n); auto r = uv.unchecked<2>(); for (size_t i = 0; i < n; i++) { c[i] = {r(i, 0), r(i, 1)}; if (!plain) c[i] = chart(s, c[i]); }
  auto X = out3(n), A = out3(n), B = out3(n); for (size_t i = 0; i < n; i++) { V3 x, a, b; s.d1(c[i].u, c[i].v, x, a, b); if (!plain && polar(s)) { const double sa = std::sin(s.a), t = r(i, 1) * sa; const V2 q{std::cos(t), std::sin(t)}; if (r(i, 0) == 0) { const double e = 1e-3 * (s.u1 - s.u0) + 1e-6; V3 y; s.d1(q.u * e, q.v * e, y, a, b); } const V3 g = a * q.u + b * q.v, h = (b * q.u - a * q.v) * (r(i, 0) * sa); a = g; b = h; } for (int k = 0; k < 3; k++) X.mutable_at(i, k) = x[k], A.mutable_at(i, k) = a[k], B.mutable_at(i, k) = b[k]; }
  // at a tip the angle in space stays: the seams do not slide
  py::object V = py::none(); if (rate) V = rates(m, n, [&](Eval<D8> &E, size_t i) { const Surf<D8> &S = E.surf(si); if (plain || !polar(s) || r(i, 0) == 0) return Proj<D8>::fixed(S, c[i]); const D8 t = D8(r(i, 1)) * sin(S.a); return S.eval<D8>(D8(r(i, 0)) * cos(t), D8(r(i, 0)) * sin(t)); }); return py::make_tuple(X, A, B, V); }
py::array_t<bool> in_outline(const Model &m, int f, const Arr &uv) {
  const auto L = outline(m, f); const size_t n = uv.shape(0); py::array_t<bool> R(n); auto r = uv.unchecked<2>(); for (size_t i = 0; i < n; i++) { const double u = r(i, 0), v = r(i, 1); bool in = false; for (auto &l : L) for (size_t k = 0; k < l.size(); k++) { const V2 &a = l[k], &b = l[(k + 1) % l.size()]; if ((a.v > v) != (b.v > v) && u < a.u + (b.u - a.u) * (v - a.v) / (b.v - a.v)) in = !in; } R.mutable_data()[i] = in; } return R; }

// ================================================================================================ the deformed part
struct Linear {                                             // a number with given first derivatives, as an expression
  Model &m; std::vector<Expr> dp; int np; explicit Linear(Model &M) : m(M), np((int)M.g.params.size()) { for (int i : M.g.params) { Expr p(&M.g, i); dp.push_back(p - Expr(p.c)); } }
  E3 operator()(const double *x, const double *d) const { E3 r; for (int j = 0; j < 3; j++) { Expr e(x[j]); if (d) for (int k = 0; k < np; k++) if (std::fabs(d[j * np + k]) > 1e-14) e = e + dp[k] * Expr(d[j * np + k]); r[j] = e; } return r; }
  std::vector<E3> all(const Arr &x, const py::object &d) const { need3(x); std::vector<E3> r; Arr D; const bool has = !d.is_none(); if (has) { D = d.cast<Arr>(); if (D.size() != x.size() * np) throw std::invalid_argument("wrong size of derivatives"); } for (py::ssize_t i = 0; i < x.shape(0); i++) r.push_back((*this)(x.data() + 3 * i, has ? D.data() + 3 * np * i : nullptr)); return r; }
};
std::vector<int> add_surfaces(Model &m, const py::list &in) {
  Linear lin(m); std::vector<int> r; for (auto h : in) { auto t = h.cast<py::tuple>(); Surf<Expr> s; s.type = ST::Nurbs; auto ku = t[2].cast<std::vector<double>>(), kv = t[3].cast<std::vector<double>>(); s.pu = t[0].cast<int>(); s.pv = t[1].cast<int>(); s.nu = (int)ku.size() - s.pu - 1; s.nv = (int)kv.size() - s.pv - 1; s.u0 = ku.front(); s.u1 = ku.back(); s.v0 = kv.front(); s.v1 = kv.back(); s.ku = std::make_shared<std::vector<double>>(ku); s.kv = std::make_shared<std::vector<double>>(kv); s.cp = lin.all(t[4].cast<Arr>(), t[5]); if ((int)s.cp.size() != s.nu * s.nv) throw std::invalid_argument("wrong number of control points"); r.push_back(m.add_surf(s)); } return r; }
// sine of the smallest angle between two surfaces along points of their common edge
double crossing_angle(const Model &m, int s1, int s2, const Arr &x) { const auto &a = m.ev().surf(s1), &b = m.ev().surf(s2); double r = 1; V2 g, h; for (py::ssize_t i = 0; i < x.shape(0); i++) { const V3 p(x.at(i, 0), x.at(i, 1), x.at(i, 2)); g = project(a, p, i ? &g : nullptr); h = project(b, p, i ? &h : nullptr); const double z = norm(cross(a.normal(g.u, g.v), b.normal(h.u, h.v))); r = std::min(r, std::isfinite(z) ? z : 0); } return r; }

// The copies are made in the order of the old numbers: face i of the result belongs to face i of the shape.
template <class V, class E, class F> Body copy_body(const Model &m, const Body &b, V vert, E edge, F face) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); for (int i : vs) vert(i); for (int i : es) edge(i); for (int i : fs) face(i);
  Body r; for (auto &s : b.solids) { Solid q; for (auto &sh : s.shells) { q.shells.emplace_back(); for (auto &u : sh) q.shells.back().push_back({face(u.f), u.sign}); } r.solids.push_back(q); }
  for (int i : b.faces) r.faces.push_back(face(i));
  for (int i : b.edges) r.edges.push_back(edge(i));
  for (int i : b.verts) r.verts.push_back(vert(i));
  return r; }
// faces: face -> surface; verts: vertex -> (point, derivatives); edges: edge -> points of an intersection, or a spline (degree, knots, control points, derivatives)
py::tuple deformed_body(Model &m, const Body &b, const std::map<int, int> &faces, const std::map<int, std::pair<Arr, py::object>> &verts, const std::map<int, py::tuple> &edges) {
  Linear lin(m); std::map<int, std::set<int>> around; std::map<int, std::vector<int>> of; double size = 0, moved = 0, gap = 0; V3 gap_at; { BBox q; for (auto &v : verts) q.add({v.second.first.at(0), v.second.first.at(1), v.second.first.at(2)}); size = q.diag(); for (auto &f : faces) size = std::max(size, norm(val(m.surfs[f.second].cp.front()) - val(m.surfs[f.second].cp.back()))); }
  for (auto &f : faces) for (auto &l : m.F[f.first].loops) for (auto &h : l) { of[h.e].push_back(f.second); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) around[v].insert(f.second); }
  std::map<int, int> mv, me, mf;
  auto vert = [&](int v) { auto it = mv.find(v); if (it != mv.end()) return it->second; const auto &q = verts.at(v); V3 X(q.first.at(0), q.first.at(1), q.first.at(2)); const V3 X0 = X;
    for (int it2 = 0; it2 < 30; it2++) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; for (int s : around[v]) { const auto &S = m.ev().surf(s); const V2 c = project(S, X); const V3 n = S.normal(c.u, c.v); if (!(dot(n, n) > 0.5)) { g = V3(); break; } g += n * dot(n, X - S.eval<double>(c.u, c.v)); for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; }      // the common point of the fitted faces
      if (!(dot(g, g) > 0)) break; pinv_solve(A, B, 1e-4); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z; X = X - h; if (norm(h) < 1e-15 * size) break; }
    if (!(norm(X - X0) < 1e-6 * size)) X = X0; moved = std::max(moved, norm(X - X0)); const double x[3] = {X.x, X.y, X.z}; Arr D; if (!q.second.is_none()) D = q.second.cast<Arr>(); return mv[v] = m.add_vertex(lin(x, q.second.is_none() ? nullptr : D.data())); };
  auto edge = [&](int e) { auto it = me.find(e); if (it != me.end()) return it->second; const auto &t = edges.at(e); const int a = vert(m.E[e].v0), c = vert(m.E[e].v1); int r;
    if (t.size() == 3) { const auto x = t[2].cast<Arr>(); std::vector<V3> p{m.V[a].x}; for (py::ssize_t i = 1; i + 1 < x.shape(0); i++) p.push_back({x.at(i, 0), x.at(i, 1), x.at(i, 2)}); p.push_back(m.V[c].x); r = m.add_isect(t[0].cast<int>(), t[1].cast<int>(), a, c, p); }
    else { Curve<Expr> k; k.type = CT::Nurbs; k.p = t[0].cast<int>(); k.k = std::make_shared<std::vector<double>>(t[1].cast<std::vector<double>>()); k.cp = lin.all(t[2].cast<Arr>(), t[3]); k.t0 = 0; k.t1 = 1; r = m.add_edge(m.add_curve(k), a, c, 0, 1); }
    for (int s : of[e]) { const auto &S = m.ev().surf(s); V2 g; for (int i = 0; i <= 12; i++) { const V3 X = m.epoint(r, i / 12.0); g = project(S, X, i ? &g : nullptr); const double z = norm(X - S.eval<double>(g.u, g.v)); if (z > gap) gap = z, gap_at = X; } }
    m.E[r].tags = m.E[e].tags; return me[e] = r; };
  auto face = [&](int f) { auto it = mf.find(f); if (it != mf.end()) return it->second; const Face q = m.F[f]; auto L = q.loops; for (auto &l : L) for (auto &h : l) h.e = edge(h.e); return mf[f] = m.add_face(faces.at(f), L, q.tags); };
  Body r = copy_body(m, b, vert, edge, face); return py::make_tuple(r, gap, py::make_tuple(gap_at.x, gap_at.y, gap_at.z), moved); }

// Exact image under x -> R x + t. Planes, lines and splines keep their kind; the other surfaces become rational splines, circles too. If R is a
// rotation times the factor sim, all kinds are kept.
struct Affine {
  Model &m; Xform x; double sim; std::map<int, int> v, e, f, s, c; Affine(Model &M, const Xform &q, double k) : m(M), x(q), sim(k) {}
  Expr grown(const Expr &a) const { return sim == 1 ? a : a * Expr(sim); }
  template <class Q> void frame(Q &r) const { r.o = x.pt(r.o); for (E3 *d : axes(r)) *d = sim == 1 ? x.vec(*d) : x.vec(*d) / Expr(sim); }
  static std::vector<E3 *> axes(Surf<Expr> &r) { return {&r.ex, &r.ey, &r.ez}; }
  static std::vector<E3 *> axes(Curve<Expr> &r) { return {&r.ex, &r.ey}; }
  // circle or ellipse between two angles as points and weights of a rational spline over the angles
  struct Arc { std::vector<double> k, w; std::vector<std::array<double, 2>> q; };
  static Arc arc(double a, double b) { Arc r; const int n = std::max(1, (int)std::ceil((b - a) / (PI / 2) - 1e-9)); const double h = (b - a) / (2 * n), ch = std::cos(h); r.k = {a, a, a}; for (int i = 0; i <= 2 * n; i++) { const double t = a + h * i, z = i % 2 ? 1 / ch : 1; r.q.push_back({std::cos(t) * z, std::sin(t) * z}); r.w.push_back(i % 2 ? ch : 1); if (i % 2 == 0 && i && i < 2 * n) r.k.insert(r.k.end(), 2, t); } r.k.insert(r.k.end(), 3, b); return r; }
  int curve(int i) { auto it = c.find(i); if (it != c.end()) return it->second; Curve<Expr> q = m.curves[i];
    if (sim && q.type == CT::Ellipse) { frame(q); q.a = grown(q.a); q.b = grown(q.b); return c[i] = m.add_curve(q); }
    if (q.type == CT::Ellipse) { const double w = 0.02 * (q.t1 - q.t0); const Arc a = arc(q.t0 - w, q.t1 + w); Curve<Expr> n; n.type = CT::Nurbs; n.p = 2; n.k = std::make_shared<std::vector<double>>(a.k); n.t0 = a.k.front(); n.t1 = a.k.back(); for (size_t j = 0; j < a.w.size(); j++) { n.cp.push_back(x.pt(q.o + q.ex * (q.a * Expr(a.q[j][0])) + q.ey * (q.b * Expr(a.q[j][1])))); n.w.push_back(Expr(a.w[j])); } return c[i] = m.add_curve(n); }
    q.o = x.pt(q.o); q.ex = x.vec(q.ex); q.ey = x.vec(q.ey); for (auto &p : q.cp) p = x.pt(p); return c[i] = m.add_curve(q); }
  void window(int si, double lo[2], double hi[2]) const { lo[0] = lo[1] = 1e300; hi[0] = hi[1] = -1e300; for (int g : use.at(si)) for (auto &l : outline(m, g)) for (auto &q : l) { lo[0] = std::min(lo[0], q.u); hi[0] = std::max(hi[0], q.u); lo[1] = std::min(lo[1], q.v); hi[1] = std::max(hi[1], q.v); } }
  std::map<int, std::vector<int>> use;                      // surface -> faces on it
  int surf(int i) { auto it = s.find(i); if (it != s.end()) return it->second; const Surf<Expr> q = m.surfs[i]; const Surf<double> d = m.ev().surf(i); Surf<Expr> r = q;
    if (sim) { for (auto &p : r.cp) p = x.pt(p); if (q.hasoff) r.off = grown(q.off); if (q.type != ST::Nurbs) frame(r); if (q.type != ST::Plane && q.type != ST::Nurbs && q.type != ST::Apex) r.a = grown(q.a); if (q.type == ST::Torus) r.b = grown(q.b); return s[i] = m.add_surf(r); }
    if (q.type == ST::Plane) { r.o = x.pt(q.o); const E3 a = x.vec(q.ex), b = x.vec(q.ey); r.ex = unit(a); r.ey = unit(b - r.ex * dot(b, r.ex)); r.ez = cross(r.ex, r.ey); return s[i] = m.add_surf(r); }
    if (q.type == ST::Nurbs) { for (auto &p : r.cp) p = x.pt(p); return s[i] = m.add_surf(r); }
    double lo[2], hi[2]; window(i, lo, hi); for (int k = 0; k < 2; k++) { double z = 0.1 * (hi[k] - lo[k]); if (k == 0 && (q.type == ST::Cone || q.type == ST::Torus)) z = std::min(z, 0.45 * (2 * PI - hi[k] + lo[k])); lo[k] -= z; hi[k] += z; }      // room for other values of the parameters
    Surf<Expr> n; n.type = ST::Nurbs; auto net = [&](int pu, int pv, std::vector<double> ku, std::vector<double> kv) { n.pu = pu; n.pv = pv; n.nu = (int)ku.size() - pu - 1; n.nv = (int)kv.size() - pv - 1; n.u0 = ku.front(); n.u1 = ku.back(); n.v0 = kv.front(); n.v1 = kv.back(); n.ku = std::make_shared<std::vector<double>>(ku); n.kv = std::make_shared<std::vector<double>>(kv); }; auto put = [&](const E3 &p, double w) { n.cp.push_back(x.pt(p)); n.w.push_back(Expr(w)); };
    if (q.type == ST::Sphere) {                             // a rational function of degree 2 of its own chart
      net(2, 2, {lo[0], lo[0], lo[0], hi[0], hi[0], hi[0]}, {lo[1], lo[1], lo[1], hi[1], hi[1], hi[1]}); auto P = [](double a, double b, int j, int k) { const double t[3] = {a, 0.5 * (a + b), b}, sq[3] = {a * a, a * b, b * b}; return k == 0 ? 1.0 : k == 1 ? t[j] : sq[j]; };
      for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) { const double u = P(lo[0], hi[0], j, 1), w = P(lo[1], hi[1], k, 1), g = P(lo[0], hi[0], j, 2) + P(lo[1], hi[1], k, 2); put(q.o + (q.ex * Expr(2 * u) + q.ey * Expr(2 * w) + q.ez * Expr(1 - g)) * (q.a / Expr(1 + g)), 1 + g); } }
    else if (q.type == ST::Torus) { const Arc U = arc(lo[0], hi[0]), W = arc(lo[1], hi[1]); net(2, 2, U.k, W.k); for (size_t j = 0; j < U.w.size(); j++) for (size_t k = 0; k < W.w.size(); k++) put(q.o + (q.ex * Expr(U.q[j][0]) + q.ey * Expr(U.q[j][1])) * (q.a + q.b * Expr(W.q[k][0])) + q.ez * (q.b * Expr(W.q[k][1])), U.w[j] * W.w[k]); }
    else if (q.type == ST::Apex) { const Arc W = arc(lo[1], hi[1]); lo[0] = 0; net(1, 2, {0, 0, hi[0], hi[0]}, W.k); const Expr sa = sin(q.a), ca = cos(q.a); for (double g : {0.0, hi[0]}) for (size_t k = 0; k < W.w.size(); k++) put(g == 0 ? q.o : q.o + ((q.ex * Expr(W.q[k][0]) + q.ey * Expr(W.q[k][1])) * sa + q.ez * ca) * Expr(g), W.w[k]); }
    else { const Arc U = arc(lo[0], hi[0]); if (d.b != 0) { const double t = -d.a / d.b, z = 0.1 / 1.2 * (hi[1] - lo[1]); if (d.b > 0) lo[1] = std::max(lo[1], 0.5 * (t + lo[1] + z)); else hi[1] = std::min(hi[1], 0.5 * (t + hi[1] - z)); } net(2, 1, U.k, {lo[1], lo[1], hi[1], hi[1]}); for (size_t j = 0; j < U.w.size(); j++) for (double g : {lo[1], hi[1]}) put(q.o + (q.ex * Expr(U.q[j][0]) + q.ey * Expr(U.q[j][1])) * (q.a + q.b * Expr(g)) + q.ez * Expr(g), U.w[j]); }
    return s[i] = m.add_surf(n); }
  V3 num(const V3 &p) const { V3 X; for (int k = 0; k < 3; k++) X[k] = dot(val(x.r[k]), p) + x.t[k].c; return X; }
  int vertex(int i) { auto it = v.find(i); if (it != v.end()) return it->second; Vertex q = m.V[i]; if (q.pt >= 0) return v[i] = m.add_vertex(x.pt(m.points[q.pt])); q.x = num(q.x); for (int &k : q.curves) k = curve(k); for (int &k : q.surfs) { if (!sim && m.surfs[k].type != ST::Plane && m.surfs[k].type != ST::Nurbs && !use.count(k)) return v[i] = m.add_vertex(x.pt(m.vexpr(i))); k = surf(k); } m.V.push_back(q); return v[i] = (int)m.V.size() - 1; }
  int edge(int i) { auto it = e.find(i); if (it != e.end()) return it->second; const Edge q = m.E[i]; const int a = vertex(q.v0), b = vertex(q.v1); int r;
    if (!sim && q.curve >= 0 && m.curves[q.curve].type == CT::Ellipse) { NC n = nurbs_of_edge(m, i); for (auto &p : n.cp) p = x.pt(p); r = m.add_edge(nc_curve(m, n), a, b, 0, 1); }
    else if (q.curve >= 0) r = m.add_edge(curve(q.curve), a, b, q.t0, q.t1);
    else if (known(q.s1) && known(q.s2)) { std::vector<V3> p; const int n = std::max(1, (int)std::ceil(16.0 / (q.poly.size() - 1))); for (size_t k = 0; k + 1 < q.poly.size(); k++) for (int j = 0; j < n; j++) p.push_back(num(j ? m.epoint(i, q.pf[k] + (q.pf[k + 1] - q.pf[k]) * j / n) : q.poly[k])); p.push_back(num(q.poly.back())); r = m.add_isect(surf(q.s1), surf(q.s2), a, b, p); }
    else throw std::invalid_argument("an edge lies on a surface that no face of the shape uses");
    m.E[r].tags = q.tags; return e[i] = r; }
  bool known(int k) const { return sim || use.count(k) || m.surfs[k].type == ST::Plane || m.surfs[k].type == ST::Nurbs; }
  int face(int i) { auto it = f.find(i); if (it != f.end()) return it->second; const Face q = m.F[i]; auto L = q.loops; for (auto &l : L) for (auto &h : l) h.e = edge(h.e); const int si = surf(q.surf); return f[i] = m.add_face(si, L, q.tags); }
};
Body affine_body(Model &m, const Body &b, const py::sequence &r, const py::object &t, double sim) {
  Xform x; for (int i = 0; i < 3; i++) x.r[i] = e3(r[i]); x.t = e3(t);
  Affine A(m, x, sim); std::vector<int> f, e, v; collect(m, b, f, e, v); for (int i : f) A.use[m.F[i].surf].push_back(i); return copy_body(m, b, [&](int i) { return A.vertex(i); }, [&](int i) { return A.edge(i); }, [&](int i) { return A.face(i); }); }

// ================================================================================================ a surface that runs through itself
// first pair of triangles that cross and have no corner in common, with a point of the crossing
py::object crossing(const Arr &x, const IArr &t) {
  need3(x); auto r = x.unchecked<2>(); auto c = t.unchecked<2>(); const int n = (int)t.shape(0); auto P = [&](int i, int k) { const int v = c(i, k); return V3(r(v, 0), r(v, 1), r(v, 2)); }; std::vector<BBox> b(n); BBox all; for (int i = 0; i < n; i++) { for (int k = 0; k < 3; k++) b[i].add(P(i, k)); all.add(b[i]); } const double eps = 1e-9 * all.diag(); const BoxTree T(b);
  std::vector<V3> N0(n); for (int i = 0; i < n; i++) { const V3 A = P(i, 0); N0[i] = cross(P(i, 1) - A, P(i, 2) - A); N0[i] = N0[i] * (1 / std::max(norm(N0[i]), 1e-300)); }
  auto beside = [&](int i, int j) { const V3 A = P(i, 0); double lo = 1e300, hi = -1e300; for (int k = 0; k < 3; k++) { const double z = dot(N0[i], P(j, k) - A); lo = std::min(lo, z); hi = std::max(hi, z); } return lo > eps || hi < -eps; };      // of the pairs whose boxes meet nearly all lie apart
  for (int i = 0; i < n; i++) for (int j : T.hits(b[i])) { if (j <= i || beside(i, j) || beside(j, i)) continue; bool joined = false; for (int a = 0; a < 3 && !joined; a++) for (int k = 0; k < 3; k++) if (c(i, a) == c(j, k) || norm(P(i, a) - P(j, k)) < eps) { joined = true; break; } if (joined) continue;
      for (int side = 0; side < 2; side++) { const int s = side ? j : i, q = side ? i : j; const V3 A = P(q, 0), u = P(q, 1) - A, v = P(q, 2) - A, N = cross(u, v); const double nn = dot(N, N); if (!(nn > 0)) continue; for (int k = 0; k < 3; k++) { const V3 a = P(s, k), d = P(s, (k + 1) % 3) - a; const double z = dot(N, d); if (std::fabs(z) < 1e-12 * std::sqrt(nn) * norm(d)) continue; const double w = dot(N, A - a) / z; if (w < 0 || w > 1) continue; const V3 h = a + d * w - A; const double g = dot(cross(h, v), N) / nn, l = dot(cross(u, h), N) / nn; if (g >= 0 && l >= 0 && g + l <= 1) { const V3 y = h + A; return py::make_tuple(i, j, py::make_tuple(y.x, y.y, y.z)); } } } }
  return py::none(); }
}  // namespace

void bind_deform(py::module_ &mod) {
  py::class_<Search>(mod, "MeshSearch").def(py::init<const Arr &, const py::list &>()).def("find", &Search::find);
  py::class_<Lattice>(mod, "Lattice").def(py::init<const std::array<int, 3> &, const IArr &, const std::array<Arr, 3> &, const Arr &, const std::vector<std::pair<int, double>> &>()).def("fit", &Lattice::fit, py::arg("data"), py::arg("load") = py::none(), py::arg("steps") = 4);
  mod.def("solve_spd", &solve_spd, py::arg("n"), py::arg("i"), py::arg("j"), py::arg("a"), py::arg("b"), py::arg("tol") = 1e-14);
  mod.def("face_chart", &face_chart); mod.def("edge_chart", &edge_chart); mod.def("surface_at", &surface_at, py::arg("model"), py::arg("face"), py::arg("uv"), py::arg("plain") = false, py::arg("rate") = false); mod.def("in_outline", &in_outline);
  mod.def("edges_at", [](const Model &m, const std::vector<int> &e, const std::vector<std::vector<double>> &f, bool rate) { std::vector<std::pair<int, double>> q; for (size_t i = 0; i < e.size(); i++) for (double z : f.at(i)) q.push_back({e[i], z}); auto X = out3(q.size()); for (size_t i = 0; i < q.size(); i++) { const V3 x = m.ev().edge(q[i].first, q[i].second); for (int k = 0; k < 3; k++) X.mutable_at(i, k) = x[k]; } py::object V = py::none(); if (rate) V = rates(m, q.size(), [&](Eval<D8> &E, size_t i) { return E.edge(q[i].first, q[i].second); }); return py::make_tuple(X, V); });
  mod.def("vertices_at", [](const Model &m, const std::vector<int> &v) { return rates(m, v.size(), [&](Eval<D8> &E, size_t i) { return E.vertex(v[i]); }); });
  mod.def("expr_rate", [](const Model &m, const py::object &e) { const Expr q = ex(e); auto r = rates(m, 1, [&](Eval<D8> &E, size_t) { const D8 z = ExprEval<D8>{&E.x}(q); return Vec3<D8>(z, z, z); }); py::array_t<double> a((py::ssize_t)m.g.params.size()); std::copy(r.data(), r.data() + a.size(), a.mutable_data()); return a; });
  mod.def("linear_expr", [](const py::object &M, const Arr &x, const Arr &d) { Linear lin(M.cast<Model &>()); const py::ssize_t n = x.size(); if (d.size() != n * lin.np) throw std::invalid_argument("wrong size of derivatives"); py::list r; for (py::ssize_t i = 0; i < n; i++) { Expr e(x.data()[i]); for (int k = 0; k < lin.np; k++) if (d.data()[i * lin.np + k] != 0) e = e + lin.dp[k] * Expr(d.data()[i * lin.np + k]); py::object o = py::cast(e); py::detail::keep_alive_impl(o, M); r.append(o); } return r; });
  mod.def("add_surfaces", &add_surfaces); mod.def("crossing_angle", &crossing_angle); mod.def("deformed_body", &deformed_body); mod.def("affine_body", &affine_body); mod.def("self_crossing", &crossing);
}
}  // namespace sc
