// The inner loops of the pictures (python/structcad/render.py): one pass over all samples instead of a dozen passes of numpy over large temporary arrays.
#include <algorithm>
#include <cmath>
#include <limits>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <vector>
namespace py = pybind11;
namespace {
template <class T> using Arr = py::array_t<T, py::array::c_style | py::array::forcecast>;
typedef Arr<float> F;
typedef Arr<double> D;
typedef Arr<long long> I;
[[noreturn]] void bad() { throw py::value_error("arrays of a picture that do not fit each other"); }
void need(bool ok) { if (!ok) bad(); }
// points and directions: (n, 3)
template <class T> size_t rows(const Arr<T> &a, int k) { need(a.ndim() == 2 && a.shape(1) == k); return (size_t)a.shape(0); }
// the triangles T (n, 3) with corners below nx, and the samples t of them
void samples(const I &T, size_t nx, const I &t, const F &u, const F &v) {
  const size_t n = rows(T, 3), m = (size_t)t.size(); need((size_t)u.size() == m && (size_t)v.size() == m);
  const long long *c = T.data(), *s = t.data();
  for (size_t i = 0; i < 3 * n; i++) need(c[i] >= 0 && (size_t)c[i] < nx);
  for (size_t i = 0; i < m; i++) need(s[i] >= 0 && (size_t)s[i] < n); }
}
void bind_shade(py::module_ &m) {
  // Depth buffer: the triangles `which` of T with corners xy (pixels), depth and iz (1/z for a perspective, else not used). z, tri, u, v of the nearest one are left at each of the W x H pixels whose centre it covers
  m.def("nearest", [](const D &xy, const D &depth, const D &iz, const I &T, const I &which, bool perspective, int W, int H, F &zbuf, py::array_t<int, py::array::c_style> &tri, F &b1, F &b2) {
    const size_t nx = rows(xy, 2), all = (size_t)W * H; samples(T, nx, which, F(which.size()), F(which.size())); need(W > 0 && H > 0 && (size_t)depth.size() == nx && (size_t)iz.size() == nx && (size_t)zbuf.size() == all && (size_t)tri.size() == all && (size_t)b1.size() == all && (size_t)b2.size() == all);
    float *zb = zbuf.mutable_data(), *ub = b1.mutable_data(), *vb = b2.mutable_data(); int *tb = tri.mutable_data(); const double inf = std::numeric_limits<double>::infinity();
    for (size_t n = 0; n < (size_t)which.size(); n++) { const long long t = which.data()[n], *c = T.data() + 3 * t; const double *p = xy.data() + 2 * c[0], *q = xy.data() + 2 * c[1], *r = xy.data() + 2 * c[2];
      const double r0 = std::max(std::ceil(std::min({p[1], q[1], r[1]}) - .5), 0.), r1 = std::min(std::floor(std::max({p[1], q[1], r[1]}) - .5), H - 1.); if (!(r1 >= r0) || !(std::max({p[0], q[0], r[0]}) > 0) || !(std::min({p[0], q[0], r[0]}) < W)) continue;
      const double ax = q[0] - p[0], ay = q[1] - p[1], bx = r[0] - p[0], by = r[1] - p[1], det = ax * by - ay * bx; if (!(std::fabs(det) > 1e-12)) continue;
      double A[3][3] = {{0, 0, 0}, {by / det, -bx / det, (bx * p[1] - by * p[0]) / det}, {-ay / det, ax / det, (ay * p[0] - ax * p[1]) / det}}; for (int k = 0; k < 3; k++) A[0][k] = -A[1][k] - A[2][k]; A[0][2] += 1;      // l_i = a x + b y + c for the three corners
      const double Z[3] = {depth.data()[c[0]], depth.data()[c[1]], depth.data()[c[2]]}, V[3] = {iz.data()[c[0]], iz.data()[c[1]], iz.data()[c[2]]};
      for (long long y = (long long)r0; y <= (long long)r1; y++) { double e[3], lo = -inf, hi = inf; for (int k = 0; k < 3; k++) { const double a = A[k][0]; e[k] = A[k][1] * (y + .5) + A[k][2] + 1e-9; if (a > 0) lo = std::max(lo, -e[k] / a); else if (a < 0) hi = std::min(hi, -e[k] / a); else if (e[k] < 0) lo = inf; }
        const long long x0 = (long long)std::max(std::ceil(std::clamp(lo, -1., W + 1.) - .5), 0.), x1 = (long long)std::min(std::floor(std::clamp(hi, -1., W + 1.) - .5), W - 1.);
        for (long long x = x0; x <= x1; x++) { float u = float(A[1][0] * (x + .5) + e[1]), v = float(A[2][0] * (x + .5) + e[2]);
          if (perspective) { const double w0 = (1 - u - v) * V[0], w1 = u * V[1], w2 = v * V[2], s = w0 + w1 + w2; u = float(w1 / s); v = float(w2 / s); }
          const float z = float(Z[0] + u * (Z[1] - Z[0]) + v * (Z[2] - Z[0])); const long long i = y * W + x; if (z >= zb[i]) zb[i] = z, tb[i] = (int)t, ub[i] = u, vb[i] = v; } } } });
  // One direction of light: Q covers the solid with points, M turns to texels and to the depth. got += w where X sees the light, total += w; w: cosine with N, or 1
  m.def("depth_pass", [](const F &Q, const F &X, const F &N, const F &M, const F &d, int res, float tex, const F &jitter, bool weighted, F &total, F &got) {
    const size_t nq = rows(Q, 3), n = rows(X, 3); need(rows(N, 3) == n && rows(M, 3) == 3 && d.size() == 3 && rows(jitter, (int)n) == 2 && (size_t)total.size() == n && (size_t)got.size() == n && res > 0);
    const float *q = Q.data(), *x = X.data(), *nn = N.data(), *a = M.data(), *b = d.data(), *j = jitter.data(); float *t = total.mutable_data(), *g = got.mutable_data();
    const float half = res / 2.f, lift = .8f * tex; std::vector<float> Z((size_t)res * res, -std::numeric_limits<float>::infinity());
    auto turn = [&](const float *p, int k) { return p[0] * a[k] + p[1] * a[3 + k] + p[2] * a[6 + k]; };
    for (size_t i = 0; i < nq; i++, q += 3) { const float r = turn(q, 0) + half, s = turn(q, 1) + half; if (!(r >= 0 && r < res && s >= 0 && s < res)) continue; float &z = Z[(size_t)r * res + (size_t)s]; const float h = turn(q, 2); if (h > z) z = h; }
    for (size_t i = 0; i < n; i++, x += 3, nn += 3) {
      const float w = weighted ? std::max(0.f, nn[0] * b[0] + nn[1] * b[1] + nn[2] * b[2]) : 1.f; if (w == 0) continue;
      const float r = turn(x, 0) + half + j[i], s = turn(x, 1) + half + j[n + i]; t[i] += w;
      if (!(r >= 0 && r < res && s >= 0 && s < res) || turn(x, 2) + lift >= Z[(size_t)r * res + (size_t)s]) g[i] += w; } });
  // Values at samples: triangle t, barycentric coordinates u and v of the corners 1 and 2
  m.def("at_samples", [](const D &what, const I &T, const I &t, const F &u, const F &v) {
    const size_t k = (size_t)what.shape(1); samples(T, rows(what, (int)k), t, u, v); const size_t n = (size_t)t.size(); D r({n, k}); const double *w = what.data(); double *o = r.mutable_data();
    for (size_t i = 0; i < n; i++) { const long long *c = T.data() + 3 * t.data()[i]; const double p = u.data()[i], q = v.data()[i]; for (size_t j = 0; j < k; j++) { const double a = w[c[0] * k + j]; *o++ = a + p * (w[c[1] * k + j] - a) + q * (w[c[2] * k + j] - a); } }
    return r; });
  // Unit normals at samples, turned to the side that is seen
  m.def("sample_normals", [](const D &X, const F &N, const I &T, const I &t, const F &u, const F &v, const D &eye) {
    const size_t nx = rows(X, 3); need(rows(N, 3) == nx && eye.size() == 3); samples(T, nx, t, u, v); const size_t n = (size_t)t.size(); F r({n, (size_t)3}); float *o = r.mutable_data();
    const double *x = X.data(), *e = eye.data(); const float *w = N.data(); long long last = -1; double g[3] = {0, 0, 0}; bool away = false;
    for (size_t i = 0; i < n; i++, o += 3) {
      const long long *c = T.data() + 3 * t.data()[i]; const float p = u.data()[i], q = v.data()[i], *a = w + 3 * c[0], *b = w + 3 * c[1], *d = w + 3 * c[2];
      if (t.data()[i] != last) { last = t.data()[i]; double r1[3], r2[3]; for (int k = 0; k < 3; k++) r1[k] = x[3 * c[1] + k] - x[3 * c[0] + k], r2[k] = x[3 * c[2] + k] - x[3 * c[0] + k];
        for (int k = 0; k < 3; k++) g[k] = r1[(k + 1) % 3] * r2[(k + 2) % 3] - r1[(k + 2) % 3] * r2[(k + 1) % 3];
        away = g[0] * e[0] + g[1] * e[1] + g[2] * e[2] < 0; }
      float s = 0; for (int k = 0; k < 3; k++) { o[k] = a[k] + p * (b[k] - a[k]) + q * (d[k] - a[k]); s += o[k] * o[k]; }
      s = std::max(std::sqrt(s), 1e-30f); if (away != (g[0] * o[0] + g[1] * o[1] + g[2] * o[2] < 0)) s = -s;
      for (int k = 0; k < 3; k++) o[k] /= s; }
    return r; });
  // Mean of the light L (h, w, 2) of a pixel and its eight neighbours at the distance step, weighted by how well they lie on one surface: it does not cross edges
  m.def("smooth_light", [](const F &L, const F &P, const F &N, int step, float width) {
    need(L.ndim() == 3 && L.shape(2) == 2 && step > 0); const long long h = L.shape(0), w = L.shape(1); need(P.size() == 3 * h * w && N.size() == 3 * h * w); F r({h, w, 2LL}); float *o = r.mutable_data(); const float *l = L.data();
    static const int way[8][2] = {{0, 1}, {1, 0}, {0, -1}, {-1, 0}, {1, 1}, {-1, -1}, {1, -1}, {-1, 1}};
    for (long long i = 0, a = 0; i < h; i++) for (long long j = 0; j < w; j++, a++, o += 2) { const float *x = P.data() + 3 * a, *n = N.data() + 3 * a; float s0 = l[2 * a], s1 = l[2 * a + 1], low = 1;
      for (const auto &q : way) { const long long c = i + q[0] * step, d = j + q[1] * step; if (c < 0 || c >= h || d < 0 || d >= w) continue; const long long b = c * w + d; const float *y = P.data() + 3 * b, *k = N.data() + 3 * b;
        const float t = std::min(n[0] * k[0] + n[1] * k[1] + n[2] * k[2], 1.f); if (t <= 0) continue; const float e = std::abs((y[0] - x[0]) * n[0] + (y[1] - x[1]) * n[1] + (y[2] - x[2]) * n[2]) / width, t3 = t * t * t, t6 = t3 * t3, t12 = t6 * t6;
        const float f = t12 * t12 * std::exp(-std::min(e, 50.f)); s0 += f * l[2 * b]; s1 += f * l[2 * b + 1]; low += f; }
      o[0] = s0 / low; o[1] = s1 / low; }
    return r; });
  // The light L (h, w, 2), known at the points P with normals N of the pixels, for the samples X with normals M in the pixels i, j: that of the pixel, or of a neighbour that lies clearly better on the same surface
  m.def("light_of_pixels", [](const F &L, const F &P, const F &N, const F &X, const F &M, const I &i, const I &j, float width) {
    need(L.ndim() == 3 && L.shape(2) == 2); const long long h = L.shape(0), w = L.shape(1); const size_t n = rows(X, 3);
    need(P.size() == 3 * h * w && N.size() == 3 * h * w && rows(M, 3) == n && (size_t)i.size() == n && (size_t)j.size() == n); F r({n, (size_t)2}); float *o = r.mutable_data(); static const int step[5][2] = {{0, 0}, {0, 1}, {1, 0}, {0, -1}, {-1, 0}};
    for (size_t s = 0; s < n; s++, o += 2) { const float *x = X.data() + 3 * s, *m1 = M.data() + 3 * s; float fit = -1; const long long a = i.data()[s], b = j.data()[s]; need(a >= 0 && a < h && b >= 0 && b < w);
      for (int k = 0; k < 5; k++) { const long long c = std::clamp(a + step[k][0], 0LL, h - 1) * w + std::clamp(b + step[k][1], 0LL, w - 1); const float *p = P.data() + 3 * c, *q = N.data() + 3 * c, least = fit + (k ? .05f : 0.f);
        const float t = m1[0] * q[0] + m1[1] * q[1] + m1[2] * q[2]; if (k && !(t > least) && t >= 0) continue;                 // the factor below is at most 1
        const float v = t * std::exp(-std::min(std::abs((x[0] - p[0]) * m1[0] + (x[1] - p[1]) * m1[1] + (x[2] - p[2]) * m1[2]) / width, 50.f));
        if (k == 0 || v > least) o[0] = L.data()[2 * c], o[1] = L.data()[2 * c + 1]; if (v > least) fit = v; } }
    return r; });
}
