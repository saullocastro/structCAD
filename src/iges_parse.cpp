// IGES files of B-rep solids (186) for iges_in.py: text, directory, parameters and the common curves and surfaces. Everything else is Unusual or asked from the reader in Python.
#include <charconv>
#include <map>
#include <numeric>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "brep_io.hpp"
#include "io.hpp"
namespace sc {
namespace py = pybind11;
namespace {
using Row = std::array<double, 4>; using View = std::string_view;
View strip(View s) { size_t a = 0, b = s.size(); auto w = [](char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }; while (a < b && w(s[a])) a++; while (b > a && w(s[b - 1])) b--; return s.substr(a, b - a); }
struct Iges {
  struct Dir { int id, t = 0, m = 0, form = 0, first = 0, count = -1, p = -1; bool blank = false; char sub[2]; View label; };      // first, count: fields; p: its text
  std::string text; std::vector<std::string> par; std::vector<Dir> D; std::vector<int> index; std::vector<View> fields; std::string global; char sep = ',', end = ';'; double L = 1, miss = 0; BRep &b; py::object reader;
  std::map<std::pair<int, int>, int> mv, me;
  Iges(BRep &b_, const py::object &r) : b(b_), reader(r) {}

  static int whole(View s, bool blank = false) { s = strip(s); if (s.empty() && blank) return 0; if (s.empty()) throw Unusual(); int k = 0; const char *p = s.data() + (s[0] == '+'); const auto r = std::from_chars(p, s.data() + s.size(), k); if (r.ec != std::errc() || r.ptr != s.data() + s.size()) throw Unusual(); return k; }
  // sections of the file; every line has 72 characters of data, the letter of its section and a number
  void split(std::string s) {
    text = std::move(s); std::vector<View> dir; std::unordered_map<int, int> at; size_t n = 0; std::vector<std::pair<int, View>> P; std::vector<size_t> len;
    for (size_t i = 0; i < text.size(); i = n + 1) { n = text.find('\n', i); if (n == std::string::npos) n = text.size(); const View l(&text[i], n - i); for (unsigned char c : l) if (c < ' ' || c == 0x85) throw Unusual(); if (l.size() < 74) continue; const char k = l[72]; if (k != 'S' && k != 'G' && k != 'D' && k != 'P' && k != 'T') continue;
      const View num = strip(l.substr(73, 7)); if (num.empty() || num.find_first_not_of("0123456789") != View::npos) continue;
      if (k == 'G') global += l.substr(0, 72); if (k == 'D') { if (l.size() < 80) throw Unusual(); dir.push_back(l); }
      if (k == 'P') { const int d = whole(l.substr(64, 8)); auto it = at.find(d); if (it == at.end()) it = at.emplace(d, (int)len.size()).first, len.push_back(0); P.push_back({it->second, l.substr(0, 64)}); len[it->second] += 64; } }
    if (global.empty() || dir.empty() || P.empty()) throw Unusual(); par.resize(len.size()); for (size_t i = 0; i < len.size(); i++) par[i].reserve(len[i]); for (auto &q : P) par[q.first] += q.second;
    for (size_t i = 0; i + 1 < dir.size(); i += 2) { auto f = [&](int k, int j) { return dir[i + k].substr(8 * j, 8); }; Dir d; d.id = whole(dir[i].substr(73, 7)); d.t = whole(f(0, 0)); d.m = whole(f(0, 6), true); d.form = whole(f(1, 4), true); d.label = strip(f(1, 7)); std::string st(f(0, 8)); std::replace(st.begin(), st.end(), ' ', '0'); d.blank = st[0] == '0' && st[1] == '1'; d.sub[0] = st[2]; d.sub[1] = st[3];
      if (d.id < 0 || d.id > 10 * (int)dir.size() + 100) throw Unusual(); if (size_t(d.id) >= index.size()) index.resize(d.id + 1, -1); if (index[d.id] >= 0) throw Unusual(); index[d.id] = (int)D.size(); if (auto it = at.find(d.id); it != at.end()) d.p = it->second; D.push_back(d); } }
  int find(int i) const { return i >= 0 && size_t(i) < index.size() ? index[i] : -1; }

  // fields without the type
  struct Args { const Iges *q; const View *v; int n; View operator[](int i) const { if (i < 0 || i >= n) throw Unusual(); return v[i]; }
    double num(int i) const { const View s = (*this)[i]; double x = 0; if (!s.empty() && !parse_real(s.data(), s.data() + s.size(), x)) throw Unusual(); return x; }
    int i(int k) const { if (k >= n || v[k].empty()) return 0; const double x = num(k); if (!(std::fabs(x) < 2e9)) throw Unusual(); return (int)x; } V3 v3(int k) const { return V3(num(k), num(k + 1), num(k + 2)); } };
  Args args(int k) {
    Dir &d = D[k]; if (d.count < 0) { if (d.p < 0) throw Unusual(); const View s = par[d.p]; d.first = (int)fields.size(); const size_t n = s.size(); bool first = true; auto add = [&](View f) { if (!first) fields.push_back(f); first = false; };      // strings (5Habcde) may contain the delimiters
      if (s.find('H') == View::npos) { const View r = s.substr(0, s.find(end)); for (size_t i = 0;;) { const size_t j = r.find(sep, i); add(strip(r.substr(i, j == View::npos ? j : j - i))); if (j == View::npos) break; i = j + 1; } }
      else for (size_t i = 0; i < n;) { while (i < n && s[i] == ' ') i++; size_t j = i, c = 0; while (j < n && s[j] >= '0' && s[j] <= '9' && j - i < 9) c = 10 * c + (s[j++] - '0'); if (j > i && j < n && s[j] == 'H') { add(s.substr(j + 1, c)); j = std::min(n, j + 1 + c); while (j < n && s[j] != sep && s[j] != end) j++; } else { j = i; while (j < n && s[j] != sep && s[j] != end) j++; add(strip(s.substr(i, j - i))); }
          if (j >= n || s[j] == end) break; i = j + 1; if (i >= n) add(View()); }
      d.count = int(fields.size() - d.first); }
    return {this, fields.data() + d.first, d.count}; }
  int at(int id, int t = 0) const { const int k = find(id); if (k < 0 || (t && D[k].t != t)) throw Unusual(); return k; }

  struct Place { V3 r[3]; V3 t; double s = 1; V3 vec(const V3 &x) const { return V3(dot(r[0], x), dot(r[1], x), dot(r[2], x)) / s; } V3 pt(const V3 &x) const { return V3(dot(r[0], x), dot(r[1], x), dot(r[2], x)) + t; } };
  // Placement of an entity in the unit of the result. The rotation carries the rounding of the file: the nearest orthogonal matrix, by the iteration Q <- (Q + Q^-T) / 2.
  Place place(int k) {
    Place p; V3 r[3] = {V3(1, 0, 0), V3(0, 1, 0), V3(0, 0, 1)}, t;
    if (D[k].m) { const int j = at(D[k].m, 124); if (D[j].m) throw Unusual(); const Args a = args(j); for (int i = 0; i < 3; i++) r[i] = a.v3(4 * i), t[i] = a.num(4 * i + 3);
      for (int it = 0; it < 12; it++) { const V3 c[3] = {cross(r[1], r[2]), cross(r[2], r[0]), cross(r[0], r[1])}; const double det = dot(r[0], c[0]); if (!(std::fabs(std::fabs(det) - 1) < 1e-3)) throw Unusual(); double e = 0; for (int i = 0; i < 3; i++) { const V3 q = (r[i] + c[i] / det) * 0.5; e = std::max(e, norm(q - r[i])); r[i] = q; } if (e < 1e-15) break; } }
    for (int i = 0; i < 3; i++) p.r[i] = r[i] * L, p.t[i] = t[i] * L; p.s = std::cbrt(std::fabs(dot(p.r[0], cross(p.r[1], p.r[2])))); return p; }
  // the part [a, b] of a spline has to be the whole one, clamped
  static void knots(int p, size_t n, std::vector<double> &K, double a, double b) {
    if (K.size() != n + p + 1 || p < 1 || p > 15 || n <= size_t(p)) throw Unusual(); const double lo = K[p], hi = K[n], e = 1e-9 * (hi - lo); a = std::max(a, lo); b = std::min(b, hi); if (!(std::fabs(a - lo) <= e && std::fabs(b - hi) <= e) || (n > size_t(p) + 1 && (K[p + 1] - lo < 2 * e || hi - K[n - 1] < 2 * e))) throw Unusual();
    if (!unit_knots(p, n, K)) throw Unusual(); std::vector<double> R = K; for (double &k : R) k = std::nearbyint(k * 1e9) / 1e9; auto kinds = [](const std::vector<double> &k) { size_t c = 1; for (size_t i = 1; i < k.size(); i++) c += k[i] != k[i - 1]; return c; }; if (kinds(R) == kinds(K)) K = R; }      // without the rounding of the file, so that the edges and surfaces of one spline get the same ones
  static double extent(const std::vector<V3> &X, size_t from, size_t n, size_t step) { V3 lo = X[from], hi = lo; for (size_t i = 0; i < n; i++) for (int k = 0; k < 3; k++) lo[k] = std::min(lo[k], X[from + i * step][k]), hi[k] = std::max(hi[k], X[from + i * step][k]); return norm(hi - lo); }
  // Ends of a net that meet, or shrink to a point, but for the rounding of the file; n rows a stride apart with m places a step apart; m = 0: a curve
  static void closed(std::vector<Row> &H, size_t n, size_t stride, size_t m, size_t step) {
    const size_t M = std::max<size_t>(1, m), z = (n - 1) * stride; std::vector<V3> X; double top = 0, dw = 0, gap = 0; for (auto &h : H) X.emplace_back(h[0] / h[3], h[1] / h[3], h[2] / h[3]), top = std::max(top, std::fabs(h[3])); const double e = 1e-5 * extent(X, 0, X.size(), 1);
    for (size_t j = 0; j < M; j++) dw = std::max(dw, std::fabs(H[j * step][3] - H[z + j * step][3])), gap = std::max(gap, norm(X[j * step] - X[z + j * step]));
    if (dw < 1e-6 * top && gap < e) for (size_t j = 0; j < M; j++) for (int k = 0; k < 4; k++) H[j * step][k] = H[z + j * step][k] = (H[j * step][k] + H[z + j * step][k]) / 2;
    if (m) for (size_t i : {size_t(0), z}) if (const double d = extent(X, i, m, step); d > 0 && d < e) { V3 c; for (size_t j = 0; j < m; j++) c += X[i + j * step]; c = c / double(m); for (size_t j = 0; j < m; j++) for (int k = 0; k < 3; k++) H[i + j * step][k] = c[k] * H[i + j * step][3]; } }
  py::object other() { return reader(); }      // the reader in Python, made when it is needed
  struct Piece { Curve<double> c; double t0, t1; V3 at(double f) const { return c.eval<double>(t0 + (t1 - t0) * f); } };
  Piece curve(int id) {
    const int k = at(id); const Dir &d = D[k];
    if (d.t == 110) { const Args a = args(k); const Place p = place(k); const V3 A = p.pt(a.v3(0)), B = p.pt(a.v3(3)); const double n = norm(B - A); if (!(n > 0)) throw Unusual(); Curve<double> c; c.type = CT::Line; c.o = A; c.ex = (B - A) / n; return {c, 0, n}; }
    if (d.t == 100) { const Args a = args(k); double q[7]; for (int i = 0; i < 7; i++) q[i] = a.num(i); const Place p = place(k); const double r = std::hypot(q[3] - q[1], q[4] - q[2]); if (!(r > 0)) throw Unusual(); const double t0 = std::atan2(q[4] - q[2], q[3] - q[1]); double t1 = std::atan2(q[6] - q[2], q[5] - q[1]);
      if (std::hypot(q[5] - q[3], q[6] - q[4]) < 1e-9 * std::max({r, std::fabs(q[1]), std::fabs(q[2])})) t1 = t0; while (t1 <= t0 + 1e-12) t1 += 2 * PI; Curve<double> c; c.type = CT::Ellipse; c.o = p.pt(V3(q[1], q[2], q[0])); c.ex = p.vec(V3(1, 0, 0)); c.ey = p.vec(V3(0, 1, 0)); c.a = c.b = r * p.s; c.t1 = 2 * PI; return {c, t0, t1}; }
    if (d.t == 126) try { const Args a = args(k); const int n = a.i(0) + 1, p = a.i(1); if (p < 1 || p > 15 || n < 2 || n > a.n) throw Unusual(); const Place P = place(k); std::vector<double> K; int q = 6; for (int i = 0; i < n + p + 1; i++) K.push_back(a.num(q++)); std::vector<Row> H(n); for (int i = 0; i < n; i++) H[i][3] = a.num(q++); for (int i = 0; i < n; i++, q += 3) { const V3 x = P.pt(a.v3(q)) * H[i][3]; for (int c = 0; c < 3; c++) H[i][c] = x[c]; }
      const bool range = q + 1 < a.n; const double v0 = range ? a.num(q) : K[p], v1 = range ? a.num(q + 1) : K[n]; knots(p, n, K, v0, v1); closed(H, n, 1, 0, 1); Curve<double> c; c.type = CT::Nurbs; c.p = p; c.k = std::make_shared<std::vector<double>>(std::move(K)); set_net(c, H); return {c, 0, 1}; } catch (const Unusual &) {}
    const auto l = other().attr("curve")(id).cast<py::list>(); if (l.size() != 1) throw Unusual(); return {curve_of(l[0].attr("c")), l[0].attr("t0").cast<double>(), l[0].attr("t1").cast<double>()}; }
  static V3 side(const V3 &z) { return unit(cross(z, std::fabs(z.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))); }
  Surf<double> surface(int id, const std::vector<std::vector<std::pair<int, bool>>> &loops, bool &up) {
    const int k = at(id); const Dir &d = D[k]; up = true;
    if (d.t == 108) { const Args a = args(k); const V3 q = a.v3(0); const double n = norm(q); if (!(n > 0)) throw Unusual(); const Place p = place(k); const V3 z = p.vec(q / n), o = p.pt(q * a.num(3) / (n * n)), x = side(z); return simple<Surf<double>>(ST::Plane, o, x, cross(z, x), z, 0, 0); }
    if (d.t == 190 || d.t == 192 || d.t == 194 || d.t == 196 || d.t == 198) {
      const Args a = args(k); const Place p = place(k); auto vec = [&](int j) { const V3 v = p.vec(args(at(a.i(j))).v3(0)); if (!(norm(v) > 0)) throw Unusual(); return v / norm(v); }; const V3 o = p.pt(args(at(a.i(0))).v3(0)); const int iz = d.t == 196 ? 2 : 1, ix = d.t == 190 ? 2 : d.t == 192 || d.t == 196 ? 3 : 4;
      const V3 z = a.i(iz) ? vec(iz) : V3(0, 0, 1); V3 x; if (d.form == 1 && a.i(ix)) { x = vec(ix); x = x - z * dot(x, z); if (!(norm(x) > 0)) throw Unusual(); x = x / norm(x); } else x = side(z); const V3 y = cross(z, x); auto r = [&](int j) { return a.num(j) * p.s; };
      switch (d.t) { case 190: return simple<Surf<double>>(ST::Plane, o, x, y, z, 0, 0); case 192: return simple<Surf<double>>(ST::Cone, o, x, y, z, r(2), 0); case 194: return simple<Surf<double>>(ST::Cone, o, x, y, z, r(2), std::tan(a.num(3) * PI / 180)); case 196: return simple<Surf<double>>(ST::Sphere, o, x, y, z, r(1), 0);
        default: if (a.num(2) <= a.num(3)) throw Unusual(); return simple<Surf<double>>(ST::Torus, o, x, y, z, r(2), r(3)); } }
    if (d.t == 128) try {
      const Args a = args(k); const int n = a.i(0) + 1, m = a.i(1) + 1, p = a.i(2), q = a.i(3); if (p < 1 || q < 1 || p > 15 || q > 15 || n < 2 || m < 2 || n > a.n || m > a.n || (long long)n * m > a.n) throw Unusual(); const Place P = place(k); int j = 9; std::vector<double> U, W; for (int i = 0; i < n + p + 1; i++) U.push_back(a.num(j++)); for (int i = 0; i < m + q + 1; i++) W.push_back(a.num(j++));
      std::vector<Row> H(n * m); for (int l = 0; l < m; l++) for (int i = 0; i < n; i++) H[i * m + l][3] = a.num(j++); for (int l = 0; l < m; l++) for (int i = 0; i < n; i++, j += 3) { Row &h = H[i * m + l]; const V3 x = P.pt(a.v3(j)) * h[3]; for (int c = 0; c < 3; c++) h[c] = x[c]; }
      const bool range = j + 3 < a.n; const double r[4] = {range ? a.num(j) : U[p], range ? a.num(j + 1) : U[n], range ? a.num(j + 2) : W[q], range ? a.num(j + 3) : W[m]}; knots(p, n, U, r[0], r[1]); knots(q, m, W, r[2], r[3]); closed(H, n, m, m, 1); closed(H, m, 1, n, m);
      Surf<double> s; s.type = ST::Nurbs; s.pu = p; s.pv = q; s.nu = n; s.nv = m; s.ku = std::make_shared<std::vector<double>>(std::move(U)); s.kv = std::make_shared<std::vector<double>>(std::move(W)); set_net(s, H); return s; } catch (const Unusual &) {}
    std::vector<V3> X; for (auto &l : loops) for (auto &h : l) for (int i = 0; i < 9; i++) X.push_back(pieces[h.first].at(i / 8.0)); if (X.empty()) X.emplace_back(); py::array_t<double> x({(py::ssize_t)X.size(), (py::ssize_t)3}); double *f = x.mutable_data(); for (auto &q : X) *f++ = q.x, *f++ = q.y, *f++ = q.z;
    const auto r = other().attr("surface")(id, x).cast<py::tuple>(); up = py::bool_(r[1]); return surf_of(r[0]); }

  std::vector<Piece> pieces;
  int vertex(int l, int k) { auto it = mv.find({l, k}); if (it != mv.end()) return it->second; const int e = at(l); if (k < 1 || k > 500000000) throw Unusual(); const V3 x = place(e).pt(args(e).v3(3 * k - 2)); b.verts.push_back(x); return mv[{l, k}] = (int)b.verts.size() - 1; }
  // distance of a point from a curve: the grid around the nearest sample shrinks, which works at kinks too
  static double nearest(const Piece &p, const V3 &X) { int best = 0; double d = 1e300; for (int i = 0; i <= 64; i++) { const V3 q = p.at(i / 64.0) - X; if (dot(q, q) < d) d = dot(q, q), best = i; } double a = std::max(0, best - 1) / 64.0, z = std::min(64, best + 1) / 64.0;
    for (int it = 0; it < 12; it++) { d = 1e300; const double h = (z - a) / 8; for (int i = 0; i < 9; i++) { const V3 q = p.at(a + i * h) - X; if (dot(q, q) < d) d = dot(q, q), best = i; } const double a0 = a; a = a0 + std::max(0, best - 1) * h; z = a0 + std::min(8, best + 1) * h; } return std::sqrt(d); }
  int edge(int l, int k) {
    auto it = me.find({l, k}); if (it != me.end()) return it->second; if (k < 1 || k > 400000000) throw Unusual(); int q[5]; { const Args a = args(at(l)); for (int j = 0; j < 5; j++) q[j] = a.i(5 * k - 4 + j); } Piece p = curve(q[0]); const int v0 = vertex(q[1], q[2]), v1 = vertex(q[3], q[4]); const V3 ends[2] = {p.at(0), p.at(1)};
    for (int v : {v0, v1}) { const V3 X = b.verts[v]; const double m = std::min(norm(ends[0] - X), norm(ends[1] - X)); if (m > std::max(miss, 1e-12 * std::max({std::fabs(X.x), std::fabs(X.y), std::fabs(X.z)}))) miss = std::max(miss, nearest(p, X)); }      // a vertex is nearly always an end of the curve: the distance is not larger
    b.curves.push_back(p.c); b.edges.push_back({(int)b.curves.size() - 1, v0, v1, p.t1 > p.t0}); pieces.push_back(std::move(p)); return me[{l, k}] = (int)b.edges.size() - 1; }
  std::vector<std::string> name(int k, int n) {            // label and name properties (406 form 15), which follow the n own parameters
    std::vector<std::string> r; auto add = [&](View v) { for (unsigned char c : v) if (c >= 0x80) throw Unusual(); std::string s(v); std::replace(s.begin(), s.end(), ',', ' '); s = std::string(strip(s)); if (!s.empty() && std::find(r.begin(), r.end(), s) == r.end()) r.push_back(s); }; add(D[k].label);
    const Args a = args(k); const int j = n + 1 + a.i(n), c = a.i(j); if (c < 0 || c > a.n) throw Unusual(); for (int i = 0; i < c; i++) { const int q = find(args(k).i(j + 1 + i)); if (q >= 0 && D[q].t == 406 && D[q].form == 15) add(args(q)[1]); } return r; }
  void shell(int id, bool out, const std::vector<std::string> &tags, std::vector<int> &ids) {
    const int s = at(id, 514), nf = args(s).i(0); if (nf < 0 || nf > args(s).n) throw Unusual();
    for (int i = 0; i < nf; i++) { const int f = at(args(s).i(1 + 2 * i), 510); const bool same = (args(s).i(2 + 2 * i) == 1) == out; const int nl = args(f).i(1); if (nl < 0 || nl > args(f).n) throw Unusual(); std::vector<std::vector<std::pair<int, bool>>> loops;
      for (int j = 0; j < nl; j++) { const int c = at(whole(args(f)[3 + j]), 508), n = args(c).i(0); if (n < 0 || n > args(c).n) throw Unusual(); int k = 1; std::vector<std::pair<int, bool>> l; for (int u = 0; u < n; u++) { int q[5]; for (int w = 0; w < 5; w++) q[w] = args(c).i(k + w); if (q[4] < 0) throw Unusual(); k += 5 + 2 * q[4]; if (q[0] == 0) l.push_back({edge(q[1], q[2]), q[3] == 1}); } if (!l.empty()) loops.push_back(std::move(l)); }
      bool up; b.surfs.push_back(surface(args(f).i(0), loops, up)); if (!same) { up = !up; for (auto &l : loops) { std::reverse(l.begin(), l.end()); for (auto &h : l) h.second = !h.second; } }      // outlines keep the face on the left of the surface normal; here of the outer normal
      auto own = name(f, 3 + nl); const size_t n = own.size(); for (auto &t : tags) if (std::find(own.begin(), own.begin() + n, t) == own.begin() + n) own.push_back(t); b.faces.push_back({(int)b.surfs.size() - 1, up, std::move(loops), std::move(own)}); ids.push_back((int)b.faces.size() - 1); } }
  static bool group(const Dir &d) { return d.form == 1 || d.form == 7 || d.form == 14 || d.form == 15; }
  void solids(int k, const std::vector<std::string> &above, int depth) {            // a solid, or a group (402) of them
    const Dir d = D[k]; if (d.blank) return; if (depth > 40 || b.groups.size() > D.size()) throw Unusual(); auto with = [&](int own) { auto r = name(k, own); r.insert(r.end(), above.begin(), above.end()); return r; };
    if (d.t == 402) { if (!group(d)) return; const int n = args(k).i(0); if (n < 0 || n > args(k).n) throw Unusual(); const auto tags = with(1 + n); for (int j = 0; j < n; j++) solids(at(args(k).i(1 + j)), tags, depth + 1); return; }
    if (d.t != 186 || d.m) throw Unusual(); const int n = args(k).i(2); if (n < 0 || n > args(k).n) throw Unusual(); const auto tags = with(3 + 2 * n); std::vector<int> ids; shell(args(k).i(0), args(k).i(1) == 1, tags, ids); for (int j = 0; j < n; j++) shell(args(k).i(3 + 2 * j), args(k).i(4 + 2 * j) == 1, tags, ids); b.groups.push_back({true, std::move(ids)}); }
  // all solids; Unusual if the file has other shapes as well
  void read(char sep_, char end_, double L_) {
    sep = sep_; end = end_; L = L_; std::vector<char> below(D.size(), 0); auto part = [&](int id) { const int k = find(id); if (k >= 0) below[k] = 1; };
    for (size_t k = 0; k < D.size(); k++) { const int t = D[k].t; if (D[k].p < 0) { if (t == 186 || t == 514 || t == 510 || t == 144 || t == 143 || t == 140 || t == 402 || t == 308) throw Unusual(); continue; } if (t == 408 || t == 308) throw Unusual(); auto many = [&](int n) { if (n < 0 || n > args((int)k).n) throw Unusual(); return n; };
      if (t == 186) { part(args(k).i(0)); for (int j = 0, n = many(args(k).i(2)); j < n; j++) part(args(k).i(3 + 2 * j)); } else if (t == 144 || t == 510) part(args(k).i(0)); else if (t == 143) part(args(k).i(1)); else if (t == 140) part(args(k).i(4)); else if (t == 514) for (int j = 0, n = many(args(k).i(0)); j < n; j++) part(args(k).i(1 + 2 * j)); else if (t == 402 && group(D[k])) for (int j = 0, n = many(args(k).i(0)); j < n; j++) part(args(k).i(1 + j)); }
    for (size_t k = 0; k < D.size(); k++) { const Dir &d = D[k]; const int t = d.t; const bool shape = t == 186 || t == 514 || t == 510 || t == 144 || t == 143 || t == 402, alone = t == 128 || t == 114 || t == 118 || t == 120 || t == 122; if (!below[k] && (shape || (alone && d.sub[0] == '0' && (d.sub[1] == '0' || d.sub[1] == '2')))) solids((int)k, {}, 0); }
    if (b.groups.empty()) throw Unusual(); }
};
}  // namespace
void bind_iges(py::module_ &mod) {
  py::class_<Iges>(mod, "IgesSolids").def(py::init([](BRep &b, const py::bytes &text, const py::object &reader) { auto s = std::make_unique<Iges>(b, reader); s->split(std::string(text)); return s; }), py::keep_alive<1, 2>())
    .def_property_readonly("header", [](const Iges &s) { return py::reinterpret_steal<py::str>(PyUnicode_DecodeLatin1(s.global.data(), (Py_ssize_t)s.global.size(), nullptr)); }).def_readonly("miss", &Iges::miss)
    .def("read", [](Iges &s, const std::string &sep, const std::string &end, double L) { if (sep.size() != 1 || end.size() != 1) throw Unusual(); s.read(sep[0], end[0], L); });
}
}  // namespace sc
