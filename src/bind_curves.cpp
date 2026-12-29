// Python bindings of curves, approximation, planar wires and filling.
#include <pybind11/stl.h>
#include "approx.hpp"
#include "fill.hpp"
#include "planar.hpp"
#include "pyconv.hpp"
using namespace sc;
void bind_curves(py::module_ &m) {
  m.def("approx", [](Model &M, py::sequence P, int p, double tol, int count, py::sequence u) { double e; int n; Body b = mk_approx(M, e3s(P), p, tol, count, exs(u), e, n); return py::make_tuple(b, e, n); });
  m.def("approx_surf", [](Model &M, py::sequence P, int nu, int nv, int pu, int pv, double tol, int cu, int cv, py::sequence u, py::sequence v) { double e; int a, b; Body r = mk_approx_surf(M, e3s(P), nu, nv, pu, pv, tol, cu, cv, exs(u), exs(v), e, a, b); return py::make_tuple(r, e, a, b); });
  m.def("parabola", [](Model &M, py::object o, py::object x, py::object y, py::object f, py::object a, py::object b) { return mk_parabola(M, e3(o), e3(x), e3(y), ex(f), ex(a), ex(b)); });
  m.def("hyperbola", [](Model &M, py::object o, py::object x, py::object y, py::object a, py::object b, py::object s, py::object t) { return mk_hyperbola(M, e3(o), e3(x), e3(y), ex(a), ex(b), ex(s), ex(t)); });
  m.def("helix", [](Model &M, py::object o, py::object x, py::object y, py::object z, py::object r0, py::object r1, py::object h, py::object n) { double e; Body b = mk_helix(M, e3(o), e3(x), e3(y), e3(z), ex(r0), ex(r1), ex(h), ex(n), e); return py::make_tuple(b, e); });
  m.def("fill", [](Model &M, const std::vector<int> &e, const std::vector<int> &sup, int c, py::sequence pts) { FillReport r; Body b = mk_fill(M, e, sup, c, e3s(pts), r); py::dict d; d["position"] = r.position; if (c > 0) d["angle"] = r.angle; if (c > 1) d["curvature"] = r.curvature; d["inner_angle"] = r.inner_angle; d["inner_curvature"] = r.inner_curvature; if (py::len(pts)) d["points"] = r.points; return py::make_tuple(b, d); });
  m.def("coons", [](Model &M, const std::vector<int> &e) { NetReport r; Body b = mk_coons(M, e, r); return py::make_tuple(b, r.position, r.gap); });
  m.def("divide", [](Model &M, const Body &b, const std::vector<std::array<int, 3>> &at) { return mk_divide(M, b, at); });
  m.def("gordon", [](Model &M, const std::vector<int> &u, const std::vector<int> &v) { NetReport r; Body b = mk_gordon(M, u, v, r); return py::make_tuple(b, r.position, r.gap); });
  m.def("offset_wire", [](Model &M, const Body &w, py::object d, int joint, py::object n, bool whole) { E3 z; if (!n.is_none()) z = e3(n); int k; double e; Body b = mk_offset_wire(M, w, ex(d), joint, n.is_none() ? nullptr : &z, k, whole, e); return py::make_tuple(b, k, e); });
  m.def("corners", [](Model &M, const Body &w, const std::vector<int> &v, py::object a, py::object b, bool chamfer) { return mk_corners(M, w, v, ex(a), ex(b), chamfer); });
  // what to do at the ends of a wire: None, a length, or a wire to stop at
  struct Ends { Expr l[2]; Body w[2]; const Expr *pl[2] = {nullptr, nullptr}; const Body *pw[2] = {nullptr, nullptr}; Ends(py::object a, py::object b) { int k = 0; for (auto &o : {a, b}) { if (py::isinstance<Body>(o)) w[k] = o.cast<Body>(), pw[k] = &w[k]; else if (!o.is_none()) l[k] = ex(o), pl[k] = &l[k]; k++; } } };
  m.def("part_of_wire", [](Model &M, const Body &w, py::object a, py::object b) { return mk_part(M, w, ex(a), ex(b)); });
  m.def("trim", [](Model &M, const Body &w, py::object a, py::object b) { Ends e(a, b); return mk_trim(M, w, e.pl[0], e.pl[1], e.pw[0], e.pw[1]); });
  m.def("extend", [](Model &M, const Body &w, py::object a, py::object b, bool natural) { Ends e(a, b); return mk_extend(M, w, e.pl[0], e.pl[1], e.pw[0], e.pw[1], natural); });
}
