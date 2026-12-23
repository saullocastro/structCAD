// Geometry export data for the Python writers: analytic definitions at the current parameters.
#include "io.hpp"
#include <pybind11/stl.h>
namespace sc { namespace py = pybind11;
static py::tuple t3(const V3 &v) { return py::make_tuple(v.x, v.y, v.z); }
void bind_io(py::module_ &mod) {
  mod.def("surface_data", [](Model &m, int f) { const auto &s = m.ev().surf(m.F.at(f).surf); py::dict d; static const char *nm[] = {"plane", "cone", "apex", "sphere", "torus", "nurbs"}; d["type"] = nm[(int)s.type]; d["o"] = t3(s.o); d["ex"] = t3(s.ex); d["ey"] = t3(s.ey); d["ez"] = t3(s.ez); d["a"] = s.a; d["b"] = s.b; if (s.type == ST::Nurbs) { d["pu"] = s.pu; d["pv"] = s.pv; d["nu"] = s.nu; d["nv"] = s.nv; d["ku"] = *s.ku; d["kv"] = *s.kv; py::list c; for (auto &p : s.cp) c.append(t3(p)); d["cp"] = c; d["w"] = s.w; } return d; });
  mod.def("curve_data", [](Model &m, int e) { const Edge &q = m.E.at(e); py::dict d; if (q.curve < 0) { d["type"] = "intersection"; py::list p; int n = std::max<int>(16, 3 * (int)q.poly.size()); if (q.poly.size() == 2 && q.sag < 1e-14 * q.len) { d["type"] = "segment"; n = 1; } for (int i = 0; i <= n; i++) p.append(t3(m.epoint(e, double(i) / n))); d["points"] = p; return d; } const auto &c = m.ev().curve(q.curve); d["type"] = c.type == CT::Line ? "line" : c.type == CT::Ellipse ? "ellipse" : "nurbs"; d["o"] = t3(c.o); d["ex"] = t3(c.ex); d["ey"] = t3(c.ey); d["a"] = c.a; d["b"] = c.b; d["t0"] = q.t0; d["t1"] = q.t1; if (c.type == CT::Nurbs) { d["p"] = c.p; d["k"] = *c.k; py::list l; for (auto &p : c.cp) l.append(t3(p)); d["cp"] = l; d["w"] = c.w; } return d; });
}
}  // namespace sc
