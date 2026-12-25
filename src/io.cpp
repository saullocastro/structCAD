// Curves and surfaces as plain data for Python, at the current parameters, and the import of boundary representations.
#include "io.hpp"
#include "build.hpp"
#include "exchange.hpp"
#include "import.hpp"
#include "text.hpp"
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
namespace sc {
namespace py = pybind11;
static py::tuple t3(const V3 &v) { return py::make_tuple(v.x, v.y, v.z); }
void bind_io(py::module_ &mod) {
  py::class_<EdgeReport>(mod, "EdgeReport").def(py::init<>()).def_property_readonly("edges", [](const EdgeReport &r) { py::dict d; d["line"] = r.lines; d["circle"] = r.circles; d["ellipse"] = r.ellipses; d["spline"] = r.splines; return d; })
    .def_readonly("fitted", &EdgeReport::fitted).def_readonly("error", &EdgeReport::err).def_readonly("edge", &EdgeReport::edge).def_readonly("far", &EdgeReport::far);
  mod.def("surface_data", [](Model &m, int f) { m.F.at(f); const Surf<double> s = surface_out(m, f); py::dict d; static const char *nm[] = {"plane", "cone", "apex", "sphere", "torus", "nurbs"}; d["type"] = nm[(int)s.type]; d["o"] = t3(s.o); d["ex"] = t3(s.ex); d["ey"] = t3(s.ey); d["ez"] = t3(s.ez); d["a"] = s.a; d["b"] = s.b; if (s.type == ST::Nurbs) { d["pu"] = s.pu; d["pv"] = s.pv; d["nu"] = s.nu; d["nv"] = s.nv; d["ku"] = *s.ku; d["kv"] = *s.kv; py::list c; for (auto &p : s.cp) c.append(t3(p)); d["cp"] = c; d["w"] = s.w; } return d; });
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
