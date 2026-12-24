// Queries for structural models: derivatives of expressions and of points on edges, and the mid-surfaces of thin walls.
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "build.hpp"
#include "pyconv.hpp"
namespace py = pybind11;
namespace sc {
namespace {
// f(E, c, e) for the parameters c to e of every forward pass
template <class F> void passes(Model &m, F f) {
  const auto p0 = m.pvals(); const int np = (int)p0.size();
  for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev()); f(E, c, e); } }
}  // namespace
void bind_structural(py::module_ &mod) {
  mod.def("expr_gradient", [](Model &M, py::sequence s) { const auto x = exs(s); const size_t n = x.size(), np = M.g.params.size(); py::array_t<double> v((py::ssize_t)n), d({(py::ssize_t)n, (py::ssize_t)np}); for (size_t i = 0; i < n; i++) { if (x[i].g && x[i].g != &M.g) throw std::invalid_argument("an expression belongs to another model"); v.mutable_data()[i] = x[i].c; }
    passes(M, [&](Eval<D8> &E, int c, int e) { ExprEval<D8> f{&E.x}; for (size_t i = 0; i < n; i++) { const D8 q = f(x[i]); for (int k = c; k < e; k++) d.mutable_data()[i * np + k] = q.d[k - c]; } }); return py::make_tuple(v, d); });
  // the same for expressions alone, whose graph knows the parameters
  mod.def("expr_gradient_of", [](py::sequence s) { const auto x = exs(s); const Graph *g = nullptr; for (auto &e : x) if (e.g) { if (g && g != e.g) throw std::invalid_argument("expressions of different models cannot be combined"); g = e.g; } const size_t n = x.size(), np = g ? g->params.size() : 0;
    py::array_t<double> v((py::ssize_t)n), d({(py::ssize_t)n, (py::ssize_t)np}); for (size_t i = 0; i < n; i++) v.mutable_data()[i] = x[i].c;
    for (auto &e : x) if (e.g) { const auto &q = g->n; for (auto &z : q) if (z.op == Op::VCoord || z.op == Op::ECoord) throw std::invalid_argument("coordinates measured on a shape (.expr) need the model"); break; }
    for (size_t c = 0; c < np; c += NP) { std::vector<D8> pv; for (size_t k = 0; k < np; k++) { D8 q(g->x[g->params[k]]); if (k >= c && k < c + NP) q.d[k - c] = 1; pv.push_back(q); } const auto r = g->eval<D8>(pv); ExprEval<D8> f{&r}; for (size_t i = 0; i < n; i++) { const D8 q = f(x[i]); for (size_t k = c; k < std::min(np, c + NP); k++) d.mutable_data()[i * np + k] = q.d[k - c]; } }
    return py::make_tuple(v, d); });
  mod.def("edge_motion", [](Model &M, int id, const std::vector<double> &f) { const size_t n = f.size(), np = M.g.params.size(); (void)M.E.at(id); py::array_t<double> x({(py::ssize_t)n, (py::ssize_t)3}), d({(py::ssize_t)n, (py::ssize_t)3, (py::ssize_t)np}); for (size_t i = 0; i < n; i++) { const V3 X = M.epoint(id, f[i]); for (int j = 0; j < 3; j++) x.mutable_data()[3 * i + j] = X[j]; }
    passes(M, [&](Eval<D8> &E, int c, int e) { for (size_t i = 0; i < n; i++) { const Vec3<D8> q = E.edge(id, f[i]); for (int j = 0; j < 3; j++) for (int k = c; k < e; k++) d.mutable_data()[(3 * i + j) * np + k] = q[j].d[k - c]; } }); return py::make_tuple(x, d); });
  // fractions between which a point of the edge is a smooth function of the fraction
  mod.def("edge_breaks", [](const Model &M, int id) { const Edge &e = M.E.at(id); const bool one = e.fit || (e.curve >= 0 && M.curves[e.curve].type != CT::Nurbs); return one ? std::vector<double>{0, 1} : e.pf; });
}
}  // namespace sc
