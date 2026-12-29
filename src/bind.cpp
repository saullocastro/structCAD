#include <pybind11/numpy.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>
#include "apart.hpp"
#include "arclen.hpp"
#include "blend.hpp"
#include "recess.hpp"
#include "roll.hpp"
#include "build.hpp"
#include "fill.hpp"
#include "distance.hpp"
#include "docs.hpp"
#include "stations.hpp"
#include "hlr.hpp"
#include "pyconv.hpp"
#ifndef SC_NOMESH
#include "mesh.hpp"
#include "io.hpp"
#include "tess.hpp"
#endif
namespace py = pybind11; using namespace sc;
static py::array_t<double> arr(const std::vector<V3> &x) { py::array_t<double> a({(py::ssize_t)x.size(), (py::ssize_t)3}); auto r = a.mutable_unchecked<2>(); for (size_t i = 0; i < x.size(); i++) for (int k = 0; k < 3; k++) r(i, k) = x[i][k]; return a; }
static py::tuple tup(const V3 &x) { return py::make_tuple(x.x, x.y, x.z); }
template <class T> static py::array_t<T> arr2(const std::vector<T> &v, size_t cols) { py::array_t<T> a({(py::ssize_t)(cols ? v.size() / cols : 0), (py::ssize_t)cols}); std::copy(v.begin(), v.end(), a.mutable_data()); return a; }

// The result of an operation made of Booleans. Every one of them warns if surfaces closer than a larger tolerance were taken for touching, whoever calls it.
// with the differences at joints that are not smooth, if there are any
static py::object joined(const Body &f, const JointAngle &J) { const FillReport &r = J.report(); if (!(r.angle > 0)) return py::cast(f); py::dict d; d["position"] = r.position; d["angle"] = r.angle; return py::make_tuple(f, d); }
static void warned(const std::string &s) { py::module_::import("structcad.arguments").attr("warn")(s); }
template <class F> static Body told(Model &M, F run) {
  M.near = 0; Body b = run(); if (!(M.near > 0)) return b; char d[32]; std::snprintf(d, sizeof d, "%.1e", M.near);
  warned(std::string("a Boolean operation found no clear curve between surfaces that nearly touch or are nearly the same: parts closer than ") + d + " were taken as touching, and the result can be off by this distance there"); return b; }
// a cut or a union by the user, told if the shapes overlap by no more than the tolerance; those inside other operations are checked by these
template <class F> static Body thin(Model &M, BoolOp op, F run) {
  M.off = 0; Body r = told(M, run); if (!(M.off > 0) || (op != BoolOp::Cut && op != BoolOp::Fuse)) return r; char d[240];
  std::snprintf(d, sizeof d, "%s: the shapes overlap by about the tolerance only, %.1e of their size, so the volume of the result can be off by up to %.2g", op == BoolOp::Cut ? "cut" : "fuse", M.tol, M.off); warned(d); return r; }
static Body fragment(Model &M, const Body &a, const std::vector<Body> &t, std::vector<int> *groups = nullptr, Origins *origins = nullptr, const char *what = "fragment: ") { std::vector<std::string> said; Body r = told(M, [&] { return mk_fragment(M, a, t, groups, said, origins); }); for (auto &s : said) warned(what + s); return r; }

// three expressions that keep their model alive (a tuple itself cannot)
static py::tuple kept(const py::object &model, const E3 &e) { py::tuple t(3); for (int k = 0; k < 3; k++) t[k] = held(e[k], model); return t; }

// A part of a solid around some edges, for operations that Python puts together from several steps
struct Surroundings { std::unique_ptr<Apart> part; Body whole; BBox near; double size = 0; };

// Expressions of a model repeated in another with the same parameters. Each is copied once, however many numbers of the shape use it.
struct Replay {
  Model &M; const Model &src; std::unordered_map<int, Expr> done; std::unordered_map<int, py::object> given; py::object owner;      // given: the same Python object for the same expression
  const Anchors *anchors; py::object again;                  // places on wires are found anew on the rebuilt wire by again(key), which gives their expressions
  Replay(const py::object &to, const Model &from, const Anchors *a, py::object f) : M(to.cast<Model &>()), src(from), owner(to), anchors(a), again(std::move(f)) {}
  py::object get(const py::object &o) {
    const Expr &e = o.cast<const Expr &>(); if (e.isconst()) return o; if (e.g != &src.g) throw std::invalid_argument("rebuild: an expression belongs to another model"); auto g = given.find(e.i); if (g != given.end()) return g->second;
    std::vector<int> todo{e.i};
    while (!todo.empty()) { const int i = todo.back(); if (done.count(i)) { todo.pop_back(); continue; }
      if (const auto a = anchors->of.find(i); a != anchors->of.end()) { const std::vector<int> nodes = anchors->nodes[a->second]; const std::vector<Expr> x = exs(py::sequence(again(a->second))); for (size_t k = 0; k < nodes.size(); k++) if (nodes[k] >= 0) done[nodes[k]] = x.at(k); continue; }
      const Graph::Node &q = src.g.n[i];
      if (q.op == Op::VCoord || q.op == Op::ECoord) throw std::invalid_argument("rebuild: this shape uses coordinates measured on another shape (.expr), which cannot be replayed yet");
      if (q.op == Op::Param) done[i] = Expr(&M.g, M.g.params.at(std::lower_bound(src.g.params.begin(), src.g.params.end(), i) - src.g.params.begin()));
      else if (q.op == Op::Const) done[i] = Expr(q.c);
      else if (q.op == Op::Sum) { bool ready = true; src.g.terms(q, [&](int k, double) { if (!done.count(k)) todo.push_back(k), ready = false; }); if (!ready) continue;
        std::vector<Expr> x; std::vector<double> w; src.g.terms(q, [&](int k, double v) { x.push_back(done.at(k)); w.push_back(v); }); done[i] = Weights(M.g, w).sum([&](size_t k) -> const Expr & { return x[k]; }) + Expr(q.c); }
      else { const auto a = done.find(q.a), b = q.b >= 0 ? done.find(q.b) : a; if (a == done.end() || b == done.end()) { if (b == done.end()) todo.push_back(q.b >= 0 ? q.b : q.a); if (a == done.end()) todo.push_back(q.a); continue; } const Expr r = mk(q.op, a->second, q.b >= 0 ? b->second : Expr(q.c)); done[i] = r; }
      todo.pop_back(); }
    return given[e.i] = held(done.at(e.i), owner); }
};

// While a rule of the user runs in a rebuilt model, the expressions it holds are those of the first model: they show their values in the rebuilt one.
static thread_local std::vector<py::object> lenses;
static double shown(const Expr &e) {
  if (lenses.empty() || e.isconst()) return e.c;
  Expr x = e; for (const auto &o : lenses) { Replay &r = o.cast<Replay &>(); if (!x.isconst() && x.g == &r.src.g) x = r.get(py::cast(x)).cast<Expr>(); } return x.c; }

void bind_curves(py::module_ &m); void bind_shade(py::module_ &m); namespace sc { void bind_structural(py::module_ &m); }
namespace sc { void bind_deform(py::module_ &m); void bind_spline_face(py::module_ &m); void bind_arguments(py::module_ &m); }
PYBIND11_MODULE(_core, m) {
  m.doc() = "structCAD kernel";
  py::options sig; sig.disable_function_signatures();        // the documentation gives its own
  py::class_<Expr> E(m, "Expr", EXPR_DOC); E.def(py::init<double>()).def_property_readonly("value", [](const Expr &e) { return shown(e); }, VALUE_DOC).def_property_readonly("is_constant", &Expr::isconst, CONST_DOC).def("__float__", [](const Expr &e) { return shown(e); }).def("__repr__", [](const Expr &e) { char b[40]; std::snprintf(b, sizeof b, "<Expr %.10g>", shown(e)); return std::string(b); }).def("__format__", [](const Expr &e, const std::string &f) -> py::object { return f.empty() ? py::str(py::cast(e)) : py::float_(shown(e)).attr("__format__")(f); }).def("__neg__", [](const Expr &a) { return -a; });
#define BO(nm, rn, o) E.def(nm, [](const Expr &a, const Expr &b) { return a o b; }, py::is_operator()).def(nm, [](const Expr &a, double b) { return a o Expr(b); }, py::is_operator()).def(rn, [](const Expr &a, double b) { return Expr(b) o a; }, py::is_operator());
  BO("__add__", "__radd__", +) BO("__sub__", "__rsub__", -) BO("__mul__", "__rmul__", *) BO("__truediv__", "__rtruediv__", /)
  E.def("__pow__", [](const Expr &a, double b) { return pow(a, Expr(b)); }).def("__pow__", [](const Expr &a, const Expr &b) { return pow(a, b); });
#define FN(f, what, arg) m.def(#f, [](py::object a) { return f(ex(a)); }, fn_doc(#f, what, arg).c_str());
  FN(sqrt, "Square root", "Argument, not negative.") FN(sin, "Sine", "Angle in radians.") FN(cos, "Cosine", "Angle in radians.") FN(tan, "Tangent", "Angle in radians.")
  FN(asin, "Angle in radians, from -pi/2 to pi/2, with a given sine", "Sine, from -1 to 1.") FN(acos, "Angle in radians, from 0 to pi, with a given cosine", "Cosine, from -1 to 1.")
  FN(exp, "Exponential function", "Argument.") FN(log, "Natural logarithm", "Argument, positive.")
  FN(atan, "Angle in radians, from -pi/2 to pi/2, with a given tangent", "Tangent.") FN(sinh, "Hyperbolic sine", "Argument.") FN(cosh, "Hyperbolic cosine", "Argument.") FN(tanh, "Hyperbolic tangent", "Argument.")
  FN(asinh, "Inverse of the hyperbolic sine", "Argument.") FN(acosh, "Inverse of the hyperbolic cosine", "Argument, at least 1.") FN(atanh, "Inverse of the hyperbolic tangent", "Argument, between -1 and 1.")
  m.def("log10", [](py::object a) { return log(ex(a)) * Expr(1 / std::log(10.0)); }, fn_doc("log10", "Logarithm to the base 10", "Argument, positive.").c_str());
  m.def("hypot", [](py::object a, py::object b) { const Expr x = ex(a), y = ex(b); return sqrt(x * x + y * y); }, HYPOT_DOC);
  m.def("minimum", [](py::object a, py::object b) { return minimum(ex(a), ex(b)); }, MIN_DOC); m.def("maximum", [](py::object a, py::object b) { return maximum(ex(a), ex(b)); }, MAX_DOC);
  // An expression is no number: a comparison would be decided once, at the values of now, and `==` of Python would always say no. Without a hash it cannot be the key of a dictionary either.
  const auto refuse = [&E](const char *name, const char *sign) { E.def(name, [sign](const Expr &a, py::object) -> bool { const std::string v = py::str(py::float_(a.c)); throw py::type_error("an expression cannot be compared with " + std::string(sign) + ": its value, " + v + " now, changes with the parameters. Compare the present number, x.value " + sign + " ... (for == better abs(x.value - y) < 1e-9); ask for a missing value with 'x is None'; the smaller or larger of two expressions is sc.minimum(x, y) or sc.maximum(x, y)"); }); };
  refuse("__eq__", "=="); refuse("__ne__", "!="); refuse("__lt__", "<"); refuse("__le__", "<="); refuse("__gt__", ">"); refuse("__ge__", ">="); E.attr("__hash__") = py::none();
  E.def("__bool__", [](const Expr &a) -> bool { throw py::type_error("an expression is neither true nor false: its value, " + std::string(py::str(py::float_(a.c))) + " now, changes with the parameters. Use the present number, 'if x.value:', or ask for a missing value with 'x is not None'"); });
  E.def("__abs__", [](const Expr &a) { return fabs(a); }).def("__rpow__", [](const Expr &a, double b) { return pow(Expr(b), a); });
  m.def("atan2", [](py::object a, py::object b) { return atan2(ex(a), ex(b)); }, ATAN2_DOC); sig.enable_function_signatures();

  py::class_<Surroundings>(m, "Surroundings").def_property_readonly("small", [](const Surroundings &s) { return s.part->small; })
    .def("back", [](const Surroundings &s, Body r, bool strict) -> py::object { BBox q = s.near; if (strict) q.grow(-2 * s.size); if (strict ? !s.part->within(r, q) : !s.part->inside(r, q)) return py::none();      // a ball reaches two radii beyond the edges of its blend
      const Body q0 = r; if (!s.part->back(r)) return py::none(); if (strict) s.part->ordered(s.whole, q0, r); return py::cast(r); }, py::arg("result"), py::arg("strict"), "The whole solid with the result for `small`; None if the result may depend on what was taken off");
  py::class_<Body>(m, "Body").def(py::init<>()).def_property_readonly("n_solids", [](const Body &b) { return b.solids.size(); }).def_readonly("free_faces", &Body::faces).def_readonly("free_edges", &Body::edges).def_readonly("free_verts", &Body::verts)
    .def("solid", [](const Body &b, size_t i) { if (i >= b.solids.size()) throw py::index_error(); Body r; r.solids.push_back(b.solids[i]); return r; })
    .def("shells", [](const Body &b, size_t i) { std::vector<std::vector<std::pair<int, int>>> r; for (auto &s : b.solids.at(i).shells) { r.emplace_back(); for (auto &u : s) r.back().push_back({u.f, u.sign}); } return r; })
    .def_static("of", [](std::vector<int> f, std::vector<int> e, std::vector<int> v) { Body b; b.faces = f; b.edges = e; b.verts = v; return b; })
    .def("merged", [](const Body &a, const Body &b) { Body r = a; r.solids.insert(r.solids.end(), b.solids.begin(), b.solids.end()); r.faces.insert(r.faces.end(), b.faces.begin(), b.faces.end()); r.edges.insert(r.edges.end(), b.edges.begin(), b.edges.end()); r.verts.insert(r.verts.end(), b.verts.begin(), b.verts.end()); return r; });

  py::class_<Model>(m, "Model").def(py::init<>()).def_readwrite("tol", &Model::tol).def("param", [](const py::object &M, const std::string &n, double v) { return held(M.cast<Model &>().param(n, v), M); }).def_property_readonly("param_names", [](const Model &M) { return M.g.names; }).def_property_readonly("param_values", &Model::pvals)
    .def("counts", [](const Model &M) { return py::make_tuple(M.V.size(), M.E.size(), M.F.size()); })
    .def("point", [](Model &M, py::object p) { return mk_point(M, e3(p)); })
    .def("polyline", [](Model &M, py::sequence p, bool c) { return mk_polyline(M, e3s(p), c); })
    .def("arc", [](Model &M, py::object c, py::object x, py::object y, py::object a, py::object b, py::object t0, py::object t1) { return mk_arc(M, e3(c), e3(x), e3(y), ex(a), ex(b), ex(t0), ex(t1)); })
    .def("ellipse", [](Model &M, py::object c, py::object x, py::object y, py::object a, py::object b) { Expr ea = ex(a), eb = ex(b); return mk_ellipse(M, e3(c), e3(x), e3(y), ea, eb); })
    .def("circle", [](Model &M, py::object c, py::object x, py::object y, py::object a) { Expr ea = ex(a); return mk_ellipse(M, e3(c), e3(x), e3(y), ea, ea); })
    .def("circ_arc", [](Model &M, py::object c, py::object x, py::object y, py::object a, py::object t0, py::object t1) { Expr r = ex(a); return mk_arc(M, e3(c), e3(x), e3(y), r, r, ex(t0), ex(t1)); })
    .def("spline", [](Model &M, py::sequence p, bool c, py::object d0, py::object d1) { E3 a, b; const bool s = !d0.is_none(), e = !d1.is_none(); if (s) a = e3(d0); if (e) b = e3(d1); return mk_spline(M, e3s(p), c, s ? &a : nullptr, e ? &b : nullptr); })
    .def("bspline", [](Model &M, py::sequence p, int deg, std::vector<double> k, py::sequence w) { return mk_bspline(M, e3s(p), deg, k, exs(w)); })
    .def("nurbs_face", [](Model &M, int pu, int pv, int nu, int nv, std::vector<double> ku, std::vector<double> kv, py::sequence cp, py::sequence w) { return mk_nurbs_face(M, pu, pv, nu, nv, ku, kv, e3s(cp), exs(w)); })
    .def("wire", [](Model &M, std::vector<Body> b, double t) { return mk_wire(M, b, t); }).def("face", [](Model &M, std::vector<Body> b) { return mk_face(M, b, true); })
    .def("frustum", [](Model &M, py::object c, py::object a, py::object x, py::object r1, py::object r2, py::object h, bool turned) { E3 d; if (!x.is_none()) d = e3(x); const Expr p = ex(r1); return mk_frustum(M, e3(c), e3(a), x.is_none() ? nullptr : &d, p, r2.is(r1) ? p : ex(r2), ex(h), turned); })
    .def("torus", [](Model &M, py::object c, py::object a, py::object x, py::object R, py::object r) { E3 d; if (!x.is_none()) d = e3(x); return mk_torus(M, e3(c), e3(a), x.is_none() ? nullptr : &d, ex(R), ex(r)); })
    .def("box", [](Model &M, py::object a, py::object b, py::object c, py::object o) { return mk_box(M, ex(a), ex(b), ex(c), e3(o)); })
    .def("extrude", [](Model &M, const Body &b, py::object d) { return mk_extrude(M, b, e3(d)); })
    .def("revolve", [](Model &M, const Body &b, py::object p, py::object a, py::object an, bool full) { const E3 o = e3(p), z = e3(a); return mk_revolve(M, b.solids.empty() ? divided_at_axis(M, b, o, z) : b, o, z, ex(an), full); })
    .def("loft", [](Model &M, std::vector<Body> s, bool ruled, bool solid, bool closed, py::sequence ends) { LoftOptions o; o.ruled = ruled; o.solid = solid; o.closed = closed; for (size_t i = 0; i < ends.size() && i < 2; i++) { py::tuple t = ends[i].cast<py::tuple>(); const std::string k = t[0].cast<std::string>(); EndSlope &e = o.end[i]; if (k == "vector") { e.kind = EndSlope::Vector; e.v = e3(t[1]); } else if (k == "normal") { e.kind = EndSlope::Normal; e.k = ex(t[1]); } else if (k == "faces") { e.kind = EndSlope::Faces; e.b = t[1].cast<Body>(); e.k = ex(t[2]); } } return mk_loft(M, s, o); })
    .def("path_returns", [](Model &M, const Body &b, double rho) { return path_returns(M, b, rho); })
    .def("sweep", [](Model &M, const Body &a, const Body &b, py::dict d) { SweepOptions o; auto law = [&](const char *k, std::vector<std::pair<Expr, Expr>> &l) { if (d.contains(k)) for (auto h : d[k]) { auto t = py::reinterpret_borrow<py::sequence>(h); l.push_back({ex(t[0]), ex(t[1])}); } }; law("twist", o.twist); law("scale", o.scale);
        const std::string f = d.contains("frame") ? d["frame"].cast<std::string>() : "minimal"; o.frame = f == "frenet" ? SweepOptions::Frenet : f == "fixed" ? SweepOptions::Fixed : f == "upright" ? SweepOptions::Upright : f == "guide" ? SweepOptions::Guide : SweepOptions::Minimal; if (d.contains("up")) o.up = e3(d["up"]); if (d.contains("guide")) o.guide = d["guide"].cast<Body>();
        auto flag = [&](const char *k) { return d.contains(k) && d[k].cast<bool>(); }; o.contact = flag("contact"); o.bylength = flag("bylength"); o.close = flag("close"); o.round = flag("round"); if (d.contains("bend")) { o.hasbend = true; o.bend = ex(d["bend"]); } if (d.contains("more")) o.more = d["more"].cast<std::vector<Body>>(); if (d.contains("at")) o.at = exs(d["at"]); return mk_sweep(M, a, b, o); })
    .def("polyhedron", [](Model &M, py::sequence p, const std::vector<std::vector<int>> &f) { return mk_polyhedron(M, e3s(p), f); })
    .def("face_normal", [](py::object M, int f) { Model &m = M.cast<Model &>(); const Surf<Expr> &s = m.surfs[m.F.at(f).surf]; if (s.type != ST::Plane) throw std::invalid_argument("the face is not plane"); return kept(M, unit(cross(s.ex, s.ey))); })
    .def("extrude_to", [](Model &M, const Body &b, py::object d, int face) { return mk_extrude_to(M, b, e3(d), M.F.at(face).surf); })
    .def("sphere", [](Model &M, py::object c, py::object x, py::object y, py::object r) { return mk_sphere(M, e3(c), e3(x), e3(y), ex(r)); })
    .def("loft_is_simple", &loft_is_simple)
    .def("solid", [](Model &M, std::vector<int> f) { return mk_solid(M, f); })
    .def("translate", [](Model &M, const Body &b, py::object t) { return mk_transform(M, b, xf_translate(e3(t))); })
    .def("rotate", [](Model &M, const Body &b, py::object p, py::object a, py::object an) { return mk_transform(M, b, xf_rotate(e3(p), e3(a), ex(an))); })
    .def("mirror", [](Model &M, const Body &b, py::object p, py::object n) { return mk_transform(M, b, xf_mirror(e3(p), e3(n))); })
    .def("scale", [](Model &M, const Body &b, py::object p, py::object x, py::object y, py::object z) { return mk_transform(M, b, xf_scale(e3(p), ex(x), ex(y), ex(z))); })
    .def("boolean", [](Model &M, const Body &a, const Body &b, int op) { return BoolOp(op) == BoolOp::Fragment ? fragment(M, a, {b}) : thin(M, BoolOp(op), [&] { return BoolOp(op) == BoolOp::Common && only_touch(M, a, b) ? Body() : mk_boolean_near(M, a, {b}, BoolOp(op)); }); }).def_readonly("near", &Model::near)
    .def("fuse_into", [](Model &M, const Body &a, const std::vector<Body> &t, int into) { Origins o; o.into = into; return told(M, [&] { return mk_boolean_near(M, a, t, BoolOp::Fuse, nullptr, true, &o); }); })
    .def("cells", [](Model &M, std::vector<Body> b) { for (auto &q : b) q.faces.clear(), q.edges.clear(), q.verts.clear(); Origins o; const int n = (int)b.at(0).solids.size(); if (b.size() == 1) { o.of.assign(n, {0}); return py::make_tuple(b[0], o.of); }
      Body r = fragment(M, b[0], {b.begin() + 1, b.end()}, nullptr, &o, "cells: "); for (auto &q : o.of) { std::set<int> k; for (int i : q) k.insert(i < n ? 0 : i - n + 1); q.assign(k.begin(), k.end()); } return py::make_tuple(r, o.of); })
    .def("materials", [](Model &M, const Body &all, const std::vector<int> &material) { std::vector<std::vector<int>> cells; Body r = mk_materials(M, all, material, cells); return py::make_tuple(r, cells); })
    .def("boolean_many", [](Model &M, const Body &a, const std::vector<Body> &t, int op, py::object groups) { if (BoolOp(op) == BoolOp::Common && t.size() == 1 && only_touch(M, a, t[0])) return Body(); const bool all = BoolOp(op) == BoolOp::Fragment; if (groups.is_none()) return all ? fragment(M, a, t) : thin(M, BoolOp(op), [&] { return mk_boolean_near(M, a, t, BoolOp(op)); }); py::list l = groups; std::vector<int> g; for (auto q : l) g.push_back(q.cast<int>()); Body r = all ? fragment(M, a, t, &g) : thin(M, BoolOp(op), [&] { return mk_boolean_near(M, a, t, BoolOp(op), &g); }); l.attr("clear")(); for (int q : g) l.append(q); return r; }, py::arg("a"), py::arg("tools"), py::arg("op"), py::arg("groups") = py::none())
    .def("degenerate", [](Model &M, const Body &b) { py::list r; for (auto &d : degenerate(M, b)) r.append(py::make_tuple(d.param, d.mismatch, tup(d.at))); return r; })
    .def("contacts", [](Model &M, const std::vector<Body> &b) { py::list r; for (auto &d : contacts(M, b)) r.append(py::make_tuple(d.param, d.mismatch, tup(d.at))); return r; })
    .def("owns", [](const Model &M, const Expr &e) { return !e.g || e.g == &M.g; }).def("tagged", [](Model &M, const Body &b, const std::string &t) { return tagged(M, b, t); }).def("tagged", [](Model &M, const Body &b, const std::string &t, const std::vector<int> &f) { return tagged(M, b, t, &f); })
    .def("tagged_edges", [](Model &M, const Body &b, const std::string &t, const std::vector<int> &e) { return tagged_edges(M, b, t, e); })
    .def("counterparts", [](const Model &M, const Model &from, bool face, int id, const Body &b) { return counterparts(from, face, id, M.pvals(), M, b); })
    .def("velocities", [](Model &M, const Body &b, int dim, const std::vector<std::array<double, 3>> &x, const std::vector<std::array<double, 3>> &d) { std::vector<V3> X, D; for (auto &p : x) X.push_back({p[0], p[1], p[2]}); for (auto &p : d) D.push_back({p[0], p[1], p[2]}); if (dim && D.size() != X.size()) throw std::invalid_argument("one direction per point is needed"); auto r = velocities(M, b, dim, X, D); size_t np = M.g.params.size(); py::array_t<double> ds((py::ssize_t)r.size()), v({(py::ssize_t)r.size(), (py::ssize_t)np, (py::ssize_t)3}); for (size_t i = 0; i < r.size(); i++) { ds.mutable_data()[i] = r[i].dist; for (size_t k = 0; k < np; k++) for (int j = 0; j < 3; j++) v.mutable_data()[(i * np + k) * 3 + j] = r[i].v[k][j]; } return py::make_tuple(ds, v); })
    .def("thicken", [](Model &M, const Body &b, py::object lo, py::object hi) { return mk_thicken(M, b, ex(lo), ex(hi), true); })
    .def("shell", [](Model &M, const Body &b, const std::map<int, py::object> &d, const std::vector<int> &open) -> py::object { std::map<int, Expr> q; for (auto &x : d) q[x.first] = ex(x.second); bool has; Body r = mk_shell(M, b, q, open, has); return has ? py::cast(r) : py::none(); })
    .def("ends_at_blend", [](Model &M, const Body &b, const std::vector<int> &open) { return ends_at_blend(M, b, open); })
    .def("openings", [](Model &M, const Body &b, const Body &inner, const std::vector<int> &open, const std::map<int, py::object> &d, const Body *outer) { std::map<int, Expr> q; for (auto &x : d) q[x.first] = ex(x.second); return told(M, [&] { return mk_openings(M, b, inner, open, q, outer); }); })
    .def("offset", [](Model &M, const Body &b, const std::map<int, py::object> &d, bool round, bool change) { std::map<int, Expr> q; for (auto &x : d) q[x.first] = ex(x.second); return told(M, [&] { return settled(M, mk_offset(M, b, q, round, change), b); }); }, py::arg("b"), py::arg("d"), py::arg("round"), py::arg("change") = true)
    .def("unify", [](Model &M, const Body &b) { return mk_unify(M, b); }).def("cut_names", [](Model &M, const Body &r, const Body &a, const std::vector<Body> &t) { return mk_cut_names(M, r, a, t); }).def("seamless", [](Model &M, const Body &r, const std::vector<Body> &from) { return mk_seamless(M, r, from); })
    // faces beside the edges of which nothing is left after a blend: no face of the result has their surface
    .def("covered", [](Model &M, const Body &b, const std::vector<int> &edges, const Body &after) {
      std::set<int> E(edges.begin(), edges.end()), have, fresh; std::vector<int> r; for (auto &s : after.solids) for (auto &h : s.shells) for (auto &u : h) have.insert(M.F[u.f].surf), fresh.insert(u.f); double e = -1;
      // a continued copy of the surface counts as well
      auto again = [&](int f) { if (e < 0) e = 10 * M.tol * M.bbox(b).diag(); const auto &S = M.ev().surf(M.F[f].surf); for (int g : fresh) { const auto &T = M.ev().surf(M.F[g].surf); if (T.type != S.type) continue; const V2 c = M.interior_uv(g); const V3 X = T.eval<double>(c.u, c.v); V2 q; if (std::fabs(sdist(S, X, &q)) < e && norm(cross(S.normal(q.u, q.v), T.normal(c.u, c.v))) < 1e-5) return true; } return false; };
      for (auto &s : b.solids) for (auto &h : s.shells) for (auto &u : h) if (!have.count(M.F[u.f].surf)) { bool on = false; for (auto &l : M.F[u.f].loops) for (auto &q : l) on = on || E.count(q.e); if (on && !again(u.f)) r.push_back(u.f); } return r; })
    .def("fillet", [](Model &M, const Body &b, std::vector<int> e, py::object r0, const std::vector<py::object> &g, bool constant, bool all, py::sequence P, py::sequence R, bool exact, double joints) -> py::object { FillReport r; const JointAngle J(joints); Body f = told(M, [&] { return settled(M, mk_fillet(M, b, e, ex(r0), E3(ex(g.at(0)), ex(g.at(1)), ex(g.at(2))), constant, all, e3s(P), exs(R), &r, exact), b); }); if (!(r.position > 0)) return py::cast(f); py::dict d; d["position"] = r.position; d["angle"] = r.angle; d["inner_angle"] = r.inner_angle; return py::make_tuple(f, d); }, py::arg("b"), py::arg("e"), py::arg("r0"), py::arg("g"), py::arg("constant"), py::arg("all"), py::arg("P"), py::arg("R"), py::arg("exact"), py::arg("joints") = 0.0)
    .def("fillets", [](Model &M, const Body &b, const std::vector<std::vector<int>> &sets, py::sequence R, bool rest, double joints) -> py::object { FillReport r; const JointAngle J(joints); Body f = told(M, [&] { return settled(M, mk_fillets(M, b, sets, exs(R), rest, &r), b); }); if (!(r.position > 0)) return py::cast(f); py::dict d; d["position"] = r.position; d["angle"] = r.angle; d["inner_angle"] = r.inner_angle; return py::make_tuple(f, d); }, py::arg("b"), py::arg("sets"), py::arg("R"), py::arg("rest"), py::arg("joints") = 0.0)
    .def("chamfer", [](Model &M, const Body &b, std::vector<int> e, py::object d, py::object o, bool angle, const std::vector<int> &on, bool all, double joints) { const JointAngle J(joints); return joined(told(M, [&] { return settled(M, mk_chamfer(M, b, e, ex(d), ex(o), angle, on, all), b); }), J); }, py::arg("b"), py::arg("e"), py::arg("d"), py::arg("o"), py::arg("angle"), py::arg("on"), py::arg("all"), py::arg("joints") = 0.0)
    .def("chamfers", [](Model &M, const Body &b, const std::vector<std::vector<int>> &sets, py::sequence D, bool rest, double joints) { const JointAngle J(joints); return joined(told(M, [&] { return settled(M, mk_chamfers(M, b, sets, exs(D), rest), b); }), J); }, py::arg("b"), py::arg("sets"), py::arg("D"), py::arg("rest"), py::arg("joints") = 0.0)
    .def("draft", [](Model &M, const Body &b, const std::vector<int> &f, py::object a, py::object o, py::object n, py::object d, const Body *sheet, py::object other) { Expr q; if (!other.is_none()) q = ex(other); return settled(M, mk_draft(M, b, f, ex(a), e3(o), e3(n), e3(d), sheet, other.is_none() ? nullptr : &q), b); })
    .def("touching", [](Model &M, const Body &b, const std::vector<std::vector<int>> &sets, py::sequence sizes, py::object o, bool angle, const std::vector<int> &on) { const std::vector<Expr> r = exs(sizes); std::vector<ChamferSize> c; if (!o.is_none()) for (auto &x : r) c.push_back({x, angle || py::len(sizes) == 1 ? ex(o) : x, angle, &on}); py::list l; for (auto &d : touching(M, b, sets, o.is_none() ? &r : nullptr, o.is_none() ? nullptr : &c)) l.append(py::make_tuple(d.param, d.mismatch, tup(d.at))); return l; })
    .def("blend_room", [](Model &M, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<double> &r, bool chamfer) { return blend_room(M, b, sets, r, chamfer); })
    .def("roll", [](Model &M, const Body &b, std::vector<int> e, py::object r) -> py::object {
      std::vector<V3> path; const Body q = told(M, [&] { return settled(M, mk_roll(M, b, e, ex(r), path), b); }); if (q.solids.empty()) return py::none(); std::vector<std::array<double, 3>> c; for (auto &x : path) c.push_back({x.x, x.y, x.z}); return py::make_tuple(q, c); }, py::arg("b"), py::arg("edges"), py::arg("radius"))
    .def("part_near", [](Model &M, const Body &b, const std::vector<int> &e, double size) -> std::unique_ptr<Surroundings> {
      std::unique_ptr<Surroundings> r(new Surroundings); r->part = part_near(M, b, e, size, r->near); if (!r->part) return nullptr;
      r->whole = b; r->size = size; return r; }, py::keep_alive<0, 1>(), "Part of a solid around some edges, without what is far from them and hangs on it by holes in plane faces; None if there is not enough to take off")
    .def("blend", [](Model &M, const Body &b, std::vector<int> e, py::object r, bool larger) { return told(M, [&] { return settled(M, mk_blend(M, b, e, ex(r), larger), b); }); }, py::arg("b"), py::arg("edges"), py::arg("radius"), py::arg("larger") = true)
    .def("measured", [](Model &M, const Body &b, int dim, const std::array<double, 3> &about) { return props(M, b, dim, V3(about[0], about[1], about[2]), false).v; }, py::arg("body"), py::arg("dim"), py::arg("about") = std::array<double, 3>{0, 0, 0}).def("props", [](Model &M, const Body &b, int dim, const std::array<double, 3> &about) { Props p = props(M, b, dim, V3(about[0], about[1], about[2])); return py::make_tuple(p.v, p.d); }, py::arg("body"), py::arg("dim"), py::arg("about") = std::array<double, 3>{0, 0, 0})
    .def("bbox", [](Model &M, const Body &b) { BBox q = M.bbox(b); return py::make_tuple(tup(q.lo), tup(q.hi)); }).def("extent", [](Model &M, const Body &b) { const BBox q = extent(M, b); return py::make_tuple(tup(q.lo), tup(q.hi)); })
    .def("entities", [](Model &M, const Body &b) { std::vector<int> f, e, v; collect(M, b, f, e, v); return py::make_tuple(f, e, v); })
    .def("classify", [](Model &M, const Body &b, std::array<double, 3> x) { V3 X(x[0], x[1], x[2]); int r = -1; double t = M.tol * M.bbox(b).diag(); for (auto &s : b.solids) r = std::max(r, M.classify(s, X, t)); return r; })
    .def("face_tags", [](Model &M, int f) { return shown(M.F.at(f).tags); })
    .def("vertex_x", [](Model &M, int v) { return tup(M.V.at(v).x); })
    .def("vexpr", [](py::object M, int v) { return kept(M, M.cast<Model &>().vexpr(v)); })
    // the ends of a wire, start first: point and unit tangent in the direction of travel
    .def("wire_ends", [](py::object M, const Body &w) { Model &m = M.cast<Model &>(); std::vector<bool> rev; bool closed; const auto o = order_wire(m, w.edges, rev, closed); py::list r;
      for (int k = 0; k < 2; k++) { const int i = k ? (int)o.size() - 1 : 0; const Arclen a(m, o[i], rev[i]); E3 T; const E3 X = a.at(Expr(double(k)), &T); r.append(py::make_tuple(kept(M, X), kept(M, T))); } return py::make_tuple(r, closed); })
    .def("eexpr", [](py::object M, int e, double f) { return kept(M, M.cast<Model &>().eexpr(e, f)); })
    .def("edge_info", [](Model &M, int e) { const Edge &q = M.E.at(e); py::dict d; d["verts"] = py::make_tuple(q.v0, q.v1); d["length"] = q.len; d["tags"] = shown(q.tags); d["automatic"] = automatic(q.tags); d["mid"] = tup(M.epoint(e, 0.5)); d["type"] = M.edge_type(e); return d; })
    .def("edge_point", [](Model &M, int e, double f) { return tup(M.epoint(e, f)); }).def("edge_tangent", [](Model &M, int e, double f) { return tup(M.etangent(e, f)); })
    .def("edge_curvature", [](Model &M, int e, double f) { return tup(edge_curvature(M, e, f)); })
    .def("edge_curvature_expr", [](py::object M, int e, double f) -> py::object { E3 k; if (!edge_curvature(M.cast<Model &>(), e, f, k)) return py::none(); return kept(M, k); })
    .def("edge_poly", [](Model &M, int e) { return arr(M.E.at(e).poly); })
    .def("face_info", [](Model &M, int f) { const Face &q = M.F.at(f); py::dict d; static const char *nm[] = {"plane", "cone", "cone", "sphere", "torus", "nurbs"}; const auto &s = M.surfs[q.surf]; d["type"] = s.type == ST::Cone && is(s.b, 0) ? "cylinder" : nm[(int)s.type]; d["tags"] = shown(q.tags); d["automatic"] = automatic(q.tags); V2 c = M.interior_uv(f); const auto &S = M.ev().surf(q.surf); d["point"] = tup(S.eval<double>(c.u, c.v)); d["normal"] = tup(S.normal(c.u, c.v)); std::vector<std::vector<std::pair<int, bool>>> L; for (auto &l : q.loops) { L.emplace_back(); for (auto &h : l) L.back().push_back({h.e, h.rev}); } d["loops"] = L; return d; })
    .def("tag_face", [](Model &M, int f, std::string t) { add_tag(M.F.at(f).tags, t); })
    .def("tag_edge", [](Model &M, int f, std::string t) { add_tag(M.E.at(f).tags, t); })
    .def("opened", [](Model &M, const Body &b) { return opened(M, b); }).def("thin_contacts", [](Model &M, const Body &b) { return thin_contacts(M, b); }).def("edge_angles", [](Model &M, const Body &b, std::vector<int> only) { return edge_angles(M, b, std::move(only)); }, py::arg("body"), py::arg("only") = std::vector<int>()).def("edge_sides", [](Model &M, const Body &b) { return edge_sides(M, b); }).def("edge_tags", [](Model &M, int e) { return M.E.at(e).tags; })
    .def("facets", [](Model &M, int f) { auto &q = M.facets(f); std::vector<int> t; for (auto &z : q.t) t.insert(t.end(), z.begin(), z.end()); return py::make_tuple(arr(q.x), arr2(t, 3), q.dev); });
  py::class_<Replay>(m, "Replay").def(py::init<const py::object &, const Model &, const Anchors *, py::object>(), py::keep_alive<1, 3>(), py::keep_alive<1, 4>()).def("get", &Replay::get);
  m.def("look", [](std::vector<py::object> through) { std::swap(lenses, through); return through; }, "Show the values of expressions through these replays; returns those before.");
  bind_distance(m); bind_heal(m); bind_recognise(m); bind_hlr(m);
  bind_curves(m); bind_stations(m); bind_shade(m); bind_structural(m); bind_deform(m); bind_spline_face(m); bind_arguments(m);
#ifndef SC_NOMESH
  bind_mesh(m); bind_io(m); bind_brep(m); bind_step(m); bind_iges(m); bind_step_write(m); bind_iges_write(m); bind_tess(m);
#endif
}
