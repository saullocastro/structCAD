// Geometry export data for the Python writers: analytic definitions at the current parameters.
#include "io.hpp"
#include "build.hpp"
#include "exchange.hpp"
#include "import.hpp"
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <cstring>
namespace sc {
// Offset of a NURBS surface as a B-spline of degree 7 for other programs: many cannot offset a surface with repeated knots.
static Surf<double> plain_spline(const Surf<double> &s) {
  const int p = 7; V3 a = s.cp[0], b = a; for (auto &q : s.cp) for (int i = 0; i < 3; i++) a[i] = std::min(a[i], q[i]), b[i] = std::max(b[i], q[i]); const double size = norm(b - a); const auto bu = rough(*s.ku, s.pu), bv = rough(*s.kv, s.pv);
  for (int n = 8;; n *= 2) {
    std::vector<double> t, K; std::vector<std::vector<double>> inv; for (int i = 0; i <= n; i++) t.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n); interp_matrix(t, p, K, inv);
    auto grid = [&](const std::vector<double> &br, std::vector<double> &x, std::vector<double> &k) { x.clear(); k.assign(p + 1, br[0]); for (size_t c = 0; c + 1 < br.size(); c++) { double w = br[c + 1] - br[c]; for (int i = c ? 1 : 0; i <= n; i++) x.push_back(i == n ? br[c + 1] : br[c] + w * t[i]); for (double q : K) if (q > 0 && q < 1) k.push_back(br[c] + w * q); for (int i = 0; i < (c + 2 < br.size() ? p : p + 1); i++) k.push_back(br[c + 1]); } };
    std::vector<double> x, y, ku, kv; grid(bu, x, ku); grid(bv, y, kv); const int N = (int)x.size(), M = (int)y.size(); std::vector<V3> P(N * M), Q(N * M), R(N * M); for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) P[i * M + j] = s.eval<double>(x[i], y[j]);
    for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) { int c = std::min(i / n, N / n - 1), r = i - c * n; if (r == 0 || r == n) Q[i * M + j] = P[i * M + j]; else for (int k = 0; k <= n; k++) Q[i * M + j] += P[(c * n + k) * M + j] * inv[r][k]; }
    for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) { int c = std::min(j / n, M / n - 1), r = j - c * n; if (r == 0 || r == n) R[i * M + j] = Q[i * M + j]; else for (int k = 0; k <= n; k++) R[i * M + j] += Q[i * M + c * n + k] * inv[r][k]; }
    Surf<double> f; f.type = ST::Nurbs; f.pu = f.pv = p; f.nu = N; f.nv = M; f.ku = std::make_shared<std::vector<double>>(ku); f.kv = std::make_shared<std::vector<double>>(kv); f.cp = R; double err = 0;
    for (int i = 0; i + 1 < N; i++) for (int j = 0; j + 1 < M; j++) { double u = 0.5 * (x[i] + x[i + 1]), v = 0.5 * (y[j] + y[j + 1]); err = std::max(err, norm(f.eval<double>(u, v) - s.eval<double>(u, v))); }
    if (err < 1e-9 * size || n >= 64) return f; } }
 namespace py = pybind11;
static py::tuple t3(const V3 &v) { return py::make_tuple(v.x, v.y, v.z); }
// Text of a file with thousands of numbers: the shortest digits that give the same number, as repr() of Python writes them, with the letter that the format wants before the exponent.
static void number(std::string &s, double x, char letter, bool plain) {      // plain: exponent without zeros in front
  if (const int k = std::fabs(x) < 1e6 ? (int)x : 0; k == x && (k || !std::signbit(x))) { s += std::to_string(k); s += ".0"; return; }
  char *t = PyOS_double_to_string(x, 'r', 0, Py_DTSF_ADD_DOT_0, nullptr); if (!t) throw py::error_already_set(); const char *e = std::strchr(t, 'e'); if (!e || !std::isfinite(x)) s += t; else { s.append(t, e - t); if (!std::memchr(t, '.', e - t)) s += '.'; s += letter; s += plain ? std::to_string(std::atoi(e + 1)) : std::string(e + 1); } PyMem_Free(t); }
static double real(const py::handle &h) { const double x = PyFloat_AsDouble(h.ptr()); if (x == -1 && PyErr_Occurred()) throw py::error_already_set(); return x; }
static void right(std::string &s, long long k, size_t width) { char t[24]; int n = 24; const bool minus = k < 0; if (minus) k = -k; do t[--n] = char('0' + k % 10); while (k /= 10); if (minus) t[--n] = '-'; if (width > size_t(24 - n)) s.append(width - (24 - n), ' '); s.append(t + n, 24 - n); }      // whole number at the end of its field
// Fields of an IGES entity joined by commas on lines of the given width; only strings may continue on the next line. end(): what follows a full line. Returns the number of lines.
template <class End> static int iges_lines(std::string &out, const std::vector<PyObject *> &par, size_t width, End end) {
  size_t from = out.size(), n = par.size(); int count = 0; std::string q; auto close = [&] { out.resize(from + width, ' '); end(); from = out.size(); count++; };
  for (size_t i = 0; i < n; i++) { PyObject *v = par[i]; const bool text = PyUnicode_Check(v); q.clear();
    if (PyFloat_Check(v)) { const double x = PyFloat_AS_DOUBLE(v); if (!std::isfinite(x)) throw std::invalid_argument("IGES: a coordinate is not a finite number"); number(q, x, 'D', true); }
    else if (text) { Py_ssize_t l; const char *t = PyUnicode_AsUTF8AndSize(v, &l); if (!t) throw py::error_already_set(); if (l) q = std::to_string(l) + "H", q.append(t, l); }
    else q = std::to_string(py::int_(py::reinterpret_borrow<py::object>(v)).cast<long long>());
    q += i + 1 < n ? ',' : ';'; const size_t have = out.size() - from; if (have + q.size() > width) { if (text && q.size() > width) { q.insert(0, out, from, have); out.resize(from); size_t k = 0; for (; q.size() - k > width; k += width) out.append(q, k, width), close(); out.append(q, k, std::string::npos); continue; } close(); } out += q; }
  close(); return count; }
static std::vector<PyObject *> items(const py::handle &h, std::vector<PyObject *> r = {}) { if (!PyList_Check(h.ptr())) throw py::type_error("a list of fields is needed"); for (Py_ssize_t i = 0; i < PyList_GET_SIZE(h.ptr()); i++) r.push_back(PyList_GET_ITEM(h.ptr(), i)); return r; }
void bind_io(py::module_ &mod) {
  // global section, directory and parameter section of an IGES file with their numbers of lines; entity: (type, fields, form, matrix, status, label, colour, level)
  mod.def("iges_sections", [](const py::list &global, const py::list &entities) { std::string G, D, P; int g = 0, p = 0, d = 1; g = iges_lines(G, items(global), 72, [&, k = 0]() mutable { G += 'G'; right(G, ++k, 7); G += '\n'; });
    for (auto h : entities) { const auto e = h.cast<py::tuple>(); auto I = [&](int k) { return e[k].cast<int>(); }; const int first = p + 1, n = iges_lines(P, items(e[1], {PyTuple_GET_ITEM(e.ptr(), 0)}), 64, [&] { right(P, d, 8); P += 'P'; right(P, ++p, 7); P += '\n'; });
      const auto status = e[4].cast<std::string>(), label = e[5].cast<std::string>(); for (int k : {I(0), first, 0, 0, I(7), 0, I(3), 0}) right(D, k, 8); D += status + 'D'; right(D, d, 7); D += '\n';
      for (int k : {I(0), 0, I(6), n, I(2)}) right(D, k, 8); D.append(16 + 8 - std::min<size_t>(8, label.size()), ' '); D += label; right(D, 0, 8); D += 'D'; right(D, d + 1, 7); D += '\n'; d += 2; }
    return py::make_tuple(G + D + P, g, d - 1, p); });
  mod.def("step_number", [](const py::object &x) { std::string s; number(s, real(x), 'E', false); return s; });
  auto triple = [](const char *name, double x, double y, double z) { std::string s = name; s += "('',("; number(s, x, 'E', false); s += ','; number(s, y, 'E', false); s += ','; number(s, z, 'E', false); s += "))"; return s; };
  mod.def("step_triple", triple);
  mod.def("step_points", [triple](const py::array_t<double, py::array::c_style | py::array::forcecast> &x) { if (x.ndim() != 2 || x.shape(1) != 3) throw std::invalid_argument("points must have shape (n, 3)"); py::list r; auto a = x.unchecked<2>();
    for (py::ssize_t i = 0; i < x.shape(0); i++) r.append(py::str(triple("CARTESIAN_POINT", a(i, 0), a(i, 1), a(i, 2)))); return r; });
  mod.def("surface_data", [](Model &m, int f) { const auto &s0 = m.ev().surf(m.F.at(f).surf); const Surf<double> s = s0.hasoff ? plain_spline(s0) : s0; py::dict d; static const char *nm[] = {"plane", "cone", "apex", "sphere", "torus", "nurbs"}; d["type"] = nm[(int)s.type]; d["o"] = t3(s.o); d["ex"] = t3(s.ex); d["ey"] = t3(s.ey); d["ez"] = t3(s.ez); d["a"] = s.a; d["b"] = s.b; if (s.type == ST::Nurbs) { d["pu"] = s.pu; d["pv"] = s.pv; d["nu"] = s.nu; d["nv"] = s.nv; d["ku"] = *s.ku; d["kv"] = *s.kv; py::list c; for (auto &p : s.cp) c.append(t3(p)); d["cp"] = c; d["w"] = s.w; } return d; });
  // chart parameters, feet and unit chart normals of points next to a face; the normal is zero where there is none (tip of a cone)
  mod.def("surface_points", [](Model &m, int f, const py::array_t<double, py::array::c_style | py::array::forcecast> &x) {
    if (x.ndim() != 2 || x.shape(1) != 3) throw std::invalid_argument("points must have shape (n, 3)");
    const auto &s = m.ev().surf(m.F.at(f).surf); const py::ssize_t n = x.shape(0); py::array_t<double> uv({n, (py::ssize_t)2}), X({n, (py::ssize_t)3}), N({n, (py::ssize_t)3}); auto in = x.unchecked<2>(); auto a = uv.mutable_unchecked<2>(), b = X.mutable_unchecked<2>(), c = N.mutable_unchecked<2>(); const V2 mid{0.5 * (s.u0 + s.u1), 0.5 * (s.v0 + s.v1)};
    for (py::ssize_t i = 0; i < n; i++) { const V2 q = project(s, V3(in(i, 0), in(i, 1), in(i, 2)), s.type == ST::Nurbs ? nullptr : &mid); const V3 y = s.eval<double>(q.u, q.v); V3 z = s.normal(q.u, q.v); if (!std::isfinite(dot(z, z)) || (s.type == ST::Apex && q.u == 0 && q.v == 0)) z = V3(0, 0, 0);
      a(i, 0) = q.u; a(i, 1) = q.v; for (int k = 0; k < 3; k++) b(i, k) = y[k], c(i, k) = z[k]; }
    return py::make_tuple(uv, X, N); });
  auto curve = [](const OutCurve &q) { const auto &c = q.c; py::dict d; d["type"] = c.type == CT::Line ? "line" : c.type == CT::Ellipse ? "ellipse" : "nurbs"; d["t0"] = c.t0; d["t1"] = c.t1; d["error"] = q.err; d["fitted"] = q.fitted;
    if (c.type != CT::Nurbs) { d["o"] = t3(c.o); d["ex"] = t3(c.ex); if (c.type == CT::Ellipse) { d["ey"] = t3(c.ey); d["a"] = c.a; d["b"] = c.b; } return d; }
    d["p"] = c.p; d["k"] = *c.k; py::array_t<double> P({(py::ssize_t)c.cp.size(), (py::ssize_t)3}); auto a = P.mutable_unchecked<2>(); for (size_t i = 0; i < c.cp.size(); i++) for (int k = 0; k < 3; k++) a(i, k) = c.cp[i][k]; d["cp"] = P; d["w"] = c.w; return d; };
  // an edge as line, conic or spline, and the same in the chart of a face, see exchange.hpp
  mod.def("curve_data", [curve](Model &m, int e) { py::dict d = curve(edge_curve(m, e)); d["verts"] = py::make_tuple(m.E[e].v0, m.E[e].v1); d["length"] = m.E[e].len; return d; });
  mod.def("chart_curve_data", [curve](Model &m, int e, int f) { return curve(edge_in_chart(m, e, f, edge_curve(m, e))); });
  mod.def("spline_points", [](int p, const std::vector<double> &K, const py::array_t<double, py::array::c_style | py::array::forcecast> &H, const std::vector<double> &t) {      // H: rows (w x, w y, w z, w)
    const int n = (int)H.shape(0); if (H.ndim() != 2 || H.shape(1) != 4 || p < 1 || p > 15 || (int)K.size() != n + p + 1) throw std::invalid_argument("spline_points: numbers of knots and points do not fit"); auto h = H.unchecked<2>(); py::array_t<double> P({(py::ssize_t)t.size(), (py::ssize_t)3}); auto a = P.mutable_unchecked<2>();
    for (size_t i = 0; i < t.size(); i++) { const double x = std::min(K[n], std::max(K[p], t[i])); const int s = find_span(K, p, n, x); double N[16], q[4] = {0, 0, 0, 0}; basis(K, p, s, x, N); for (int j = 0; j <= p; j++) for (int c = 0; c < 4; c++) q[c] += N[j] * h(s - p + j, c); for (int c = 0; c < 3; c++) a(i, c) = q[c] / q[3]; } return P; });
  mod.def("remove_knots", [](int p, std::vector<double> k, const py::array_t<double, py::array::c_style | py::array::forcecast> &H) { if (H.ndim() != 2 || p < 1 || (py::ssize_t)k.size() != H.shape(0) + p + 1) throw std::invalid_argument("remove_knots: numbers of knots and points do not fit"); std::vector<double> h(H.data(), H.data() + H.size()); const int m = (int)H.shape(1); remove_knots(p, k, h, m); py::array_t<double> r({(py::ssize_t)h.size() / m, (py::ssize_t)m}); std::copy(h.begin(), h.end(), r.mutable_data()); return py::make_tuple(k, r); });
  mod.def("import_brep", [](Model &m, const py::list &curves, const py::list &surfs, const std::vector<std::array<double, 3>> &verts, const std::vector<std::tuple<int, int, int, bool>> &edges, const py::list &faces, const std::vector<std::pair<bool, std::vector<int>>> &groups, double tol) {
    BRep b; auto v3 = [](const py::handle &h) { auto a = h.cast<std::array<double, 3>>(); return V3(a[0], a[1], a[2]); }; auto kn = [](const py::handle &h) { return std::make_shared<std::vector<double>>(h.cast<std::vector<double>>()); };
    for (auto h : curves) { auto d = h.cast<py::dict>(); Curve<double> c; const auto t = d["type"].cast<std::string>(); if (t == "nurbs") { c.type = CT::Nurbs; c.p = d["p"].cast<int>(); c.k = kn(d["k"]); for (auto q : d["cp"]) c.cp.push_back(v3(q)); c.w = d["w"].cast<std::vector<double>>(); c.t0 = (*c.k)[c.p]; c.t1 = (*c.k)[c.cp.size()]; if (c.k->size() != c.cp.size() + c.p + 1 || c.p > 15 || c.p < 1) throw std::invalid_argument("import: spline curve with a wrong number of knots"); } else { c.type = t == "line" ? CT::Line : CT::Ellipse; c.o = v3(d["o"]); c.ex = v3(d["ex"]); if (t != "line") { c.ey = v3(d["ey"]); c.a = d["a"].cast<double>(); c.b = d["b"].cast<double>(); c.t1 = 2 * PI; } } b.curves.push_back(c); }
    for (auto h : surfs) { auto d = h.cast<py::dict>(); Surf<double> s; const auto t = d["type"].cast<std::string>(); if (t == "nurbs") { s.type = ST::Nurbs; s.pu = d["pu"].cast<int>(); s.pv = d["pv"].cast<int>(); s.nu = d["nu"].cast<int>(); s.nv = d["nv"].cast<int>(); s.ku = kn(d["ku"]); s.kv = kn(d["kv"]); for (auto q : d["cp"]) s.cp.push_back(v3(q)); s.w = d["w"].cast<std::vector<double>>(); s.u0 = (*s.ku)[s.pu]; s.u1 = (*s.ku)[s.nu]; s.v0 = (*s.kv)[s.pv]; s.v1 = (*s.kv)[s.nv]; if (d.contains("off")) s.hasoff = true, s.off = d["off"].cast<double>(); if ((int)s.ku->size() != s.nu + s.pu + 1 || (int)s.kv->size() != s.nv + s.pv + 1 || (int)s.cp.size() != s.nu * s.nv || s.pu > 15 || s.pv > 15) throw std::invalid_argument("import: spline surface with a wrong number of knots or points"); }
      else { s.type = t == "plane" ? ST::Plane : t == "cone" ? ST::Cone : t == "sphere" ? ST::Sphere : ST::Torus; s.o = v3(d["o"]); s.ex = v3(d["ex"]); s.ey = v3(d["ey"]); s.ez = v3(d["ez"]); s.a = d["a"].cast<double>(); s.b = d["b"].cast<double>(); if (t != "plane") s.u1 = 2 * PI; } b.surfs.push_back(s); }
    for (auto &q : verts) b.verts.push_back(V3(q[0], q[1], q[2]));
    for (auto &q : edges) b.edges.push_back({std::get<0>(q), std::get<1>(q), std::get<2>(q), std::get<3>(q)});
    for (auto h : faces) { auto t = h.cast<py::tuple>(); b.faces.push_back({t[0].cast<int>(), t[1].cast<bool>(), t[2].cast<std::vector<std::vector<std::pair<int, bool>>>>(), t[3].cast<std::vector<std::string>>()}); }
    for (auto &g : groups) b.groups.push_back({g.first, g.second}); std::vector<std::string> notes; Body r = mk_import(m, b, tol, notes); return py::make_tuple(r, notes); });
}
}  // namespace sc
