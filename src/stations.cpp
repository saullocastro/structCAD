// Places at given lengths along a wire, as expressions, and copies of a shape at many places.
//
// An edge that is no line and no circle has its points and speeds as Chebyshev polynomials (arclen.cpp). A place at the length l is the root x of S(x) = l, S the integral of the
// speed. The root of now is a number, and NEWTON steps of Newton's method from there are part of the expression: at the present parameters they change nothing, their
// derivative is that of the implicit function, and for other parameters they find the root again. A rebuild does not use them: see Anchors.
#include "stations.hpp"
#include <set>
#include <pybind11/stl.h>
#include "planar.hpp"
#include "weights.hpp"
namespace sc {
static constexpr int NEWTON = 4;                             // a place that moves by a tenth of its piece is found to 1e-16
static std::vector<Expr> values(const Expr &x, int n) { std::vector<Expr> t{Expr(1.0), x}; const Expr z = x * Expr(2.0); for (int k = 2; k <= n; k++) t.push_back(z * t[k - 1] - t[k - 2]); return t; }      // Chebyshev polynomials
static Expr sum(const std::vector<Expr> &c, const std::vector<Expr> &t) { Expr r = c[0]; for (size_t k = 1; k < c.size(); k++) r += c[k] * t[k]; return r; }
static E3 sum(const std::vector<E3> &c, const std::vector<Expr> &t) { E3 r = c[0]; for (size_t k = 1; k < c.size(); k++) r = r + c[k] * t[k]; return r; }

// The polynomials reach half a piece beyond both ends of the piece, but not across a knot: a place that moves with the parameters leaves its piece, and outside of their
// interval polynomials of this degree soon mean nothing. The points of an intersection edge are at no fixed fractions, so its pieces stay as they are.
const Arclen::Series &Arclen::series(const Piece &q0) const {
  Series &r = series_[&q0 - P.data()]; if (!r.x.empty()) return r; Piece q; double from = -1;
  if (m.E[e].curve < 0) q = q0; else { const double w = q0.f1 - q0.f0; double lo = 0, hi = 1; for (double k : rough_) { if (k <= q0.f0 + 1e-9) lo = std::max(lo, k); if (k >= q0.f1 - 1e-9) hi = std::min(hi, k); }
    q.f0 = std::max(lo, q0.f0 - w / 2); q.f1 = std::min(hi, q0.f1 + w / 2); piece(q, false); q.before = q0.before; r.b = w / (q.f1 - q.f0); from = 2 * (q0.f0 - q.f0) / (q.f1 - q.f0) - 1; r.a = from + r.b; }
  std::vector<std::vector<double>> c(n + 1, std::vector<double>(n + 1)), d(n, std::vector<double>(n + 1, 0.0));      // rows: weights of the values in the coefficients of a function and of its derivative
  for (int k = 0; k <= n; k++) for (int j = 0; j <= n; j++) c[k][j] = (k == 0 || k == n ? 1.0 : 2.0) / n * (j == 0 || j == n ? 0.5 : 1.0) * std::cos(PI * k * (n - j) / n);
  for (int k = n; k >= 1; k--) for (int j = 0; j <= n; j++) d[k - 1][j] = (k + 1 < n ? d[k + 1][j] : 0.0) + 2 * k * c[k][j];
  for (double &w : d[0]) w /= 2;
  for (auto &w : c) { r.x.push_back(weighted(w, q.x)); r.v.push_back(weighted(w, q.v)); } for (auto &w : d) r.d.push_back(weighted(w, q.x));
  r.s.push_back(Expr(0.0)); for (int k = 1; k <= n + 1; k++) { const Expr a = r.v[k - 1] * Expr(k == 1 ? 2.0 : 1.0); r.s.push_back((k + 1 <= n ? a - r.v[k + 1] : a) / Expr(2.0 * k)); }
  Expr s0(0.0); { std::vector<double> t{1, from}; for (int k = 2; k <= n + 1; k++) t.push_back(2 * from * t[k - 1] - t[k - 2]); for (int k = 1; k <= n + 1; k++) s0 += r.s[k] * Expr(t[k]); } r.s[0] = q.before - s0; return r; }      // the length at the start of the piece is known

E3 Arclen::along(const Expr &l, E3 *T) const {
  if (kind != Any) { const Expr s = l / total; return at(s, T); }
  double x0; const Piece &q = place(l.c / L, x0); const Series &r = series(q); Expr x(r.a + r.b * x0);
  for (int i = 0; i < NEWTON; i++) { const auto t = values(x, n + 1); x = x - (sum(r.s, t) - l) / sum(r.v, t); }
  const auto t = values(x, n); if (T) *T = unit(sum(r.d, t)); return sum(r.x, t); }

Expr Arclen::foot(const E3 &P, double s) const {
  if (kind == Line) return dot(P - A, B - A) / total;
  if (kind == Arc) return (angle_on(c, P, a0.c + (a1.c - a0.c) * s) - a0) * c.a * Expr(a1.c > a0.c ? 1.0 : -1.0);
  double x0; const Piece &q = place(s, x0); const Series &r = series(q); Expr x(r.a + r.b * x0);
  for (int i = 0; i < NEWTON; i++) { const auto t = values(x, n); const E3 d = sum(r.d, t); x = x - dot(d, sum(r.x, t) - P) / dot(d, d); }
  return sum(r.s, values(x, n + 1)); }

double Arclen::nearest(const V3 &P, double &dist) const {
  if (kind == Line) { const V3 a = val(A), d = val(B) - a; const double s = std::min(1.0, std::max(0.0, dot(P - a, d) / dot(d, d))); dist = norm(a + d * s - P); return s; }
  const int M = 24 * std::max(1, (int)this->P.size()); double best = 0; dist = 1e300; std::vector<double> far; auto off = [&](double s) { return norm(now(s) - P); }; for (int i = 0; i <= M; i++) far.push_back(off(double(i) / M));
  auto slope = [&](double s) { V3 T; const V3 X = now(s, &T); return dot(X - P, T); };
  for (int i = 0; i <= M; i++) { if ((i && far[i - 1] < far[i]) || (i < M && far[i + 1] < far[i])) continue;      // every smallest distance between its neighbours
    double lo = std::max(0, i - 1) / double(M), hi = std::min(M, i + 1) / double(M); if (slope(lo) >= 0) hi = lo; else if (slope(hi) <= 0) lo = hi;
    for (int it = 0; it < 60 && hi - lo > 1e-16; it++) { const double z = 0.5 * (lo + hi); (slope(z) < 0 ? lo : hi) = z; }
    const double s = 0.5 * (lo + hi), d = off(s); if (d < dist) dist = d, best = s; }
  return best; }

namespace {
py::tuple kept(const py::object &M, const E3 &e) { py::tuple t(3); for (int k = 0; k < 3; k++) t[k] = held(e[k], M); return t; }
struct Track {                                               // the edges of a wire in the direction of travel
  py::object owner; Model &m; Body wire; bool closed = false; std::vector<Arclen> arc; std::vector<Expr> before; Expr total{0.0};
  Track(const py::object &M, const std::vector<int> &edges, bool back) : owner(M), m(M.cast<Model &>()) {
    if (edges.empty()) throw std::invalid_argument("the wire has no edges");
    wire.edges = edges; std::vector<bool> rev; auto o = order_wire(m, edges, rev, closed); if (back) { std::reverse(o.begin(), o.end()); std::reverse(rev.begin(), rev.end()); for (size_t i = 0; i < rev.size(); i++) rev[i] = !rev[i]; }
    arc.reserve(o.size()); for (size_t i = 0; i < o.size(); i++) { arc.emplace_back(m, o[i], (bool)rev[i], true); before.push_back(total); total = total + arc[i].length(); } }
  int count() const { return (int)arc.size(); }
  // Point, unit tangent, the angle between the edges if a corner lies there (else 0), and the parameter that moves the place away from this corner, or -1. corner: tangent of the edge after it (0), before it (1), or their mean (2)
  py::tuple at(const py::handle &where, int corner) const {
    Expr l = ex(where); const double tol = 1e-9 * total.c; const int n = count(); int i = 0; while (i + 1 < n && l.c >= before[i + 1].c - tol) i++;
    if (closed && l.c >= total.c - tol) { l = l - total; i = 0; }
    E3 T, X; const bool joint = std::fabs(l.c - before[i].c) <= tol && (i > 0 || closed); if (!joint) { X = arc[i].along(l - before[i], &T); return py::make_tuple(kept(owner, X), kept(owner, T), 0.0, -1); }
    const int j = i ? i - 1 : n - 1; const Expr rest = l - before[i]; E3 T0; const E3 X0 = arc[j].along(rest + arc[j].length(), &T0); X = arc[i].along(rest, &T);
    const double turn = std::atan2(norm(cross(val(T0), val(T))), dot(val(T0), val(T))); if (turn < 1e-7) return py::make_tuple(kept(owner, X), kept(owner, T), 0.0, -1);
    int p = -1; const Expr one = Expr(1.0) / Expr(total.c); parting(m, {{E3(l * one, Expr(0.0), Expr(0.0)), E3(before[i] * one, Expr(0.0), Expr(0.0))}}, p);
    if (corner == 1) return py::make_tuple(kept(owner, X0), kept(owner, T0), turn, p); if (corner == 2) { const E3 s = T0 + T; if (norm(val(s)) < 1e-6) throw std::invalid_argument("the wire turns back there: the mean of both tangents is zero"); T = unit(s); } return py::make_tuple(kept(owner, X), kept(owner, T), turn, p); }
  // Length at the point of the wire nearest to P, their distance, and the parameter that takes P off the wire, or -1
  py::tuple foot(const py::handle &p) const {
    const E3 P = e3(p); double d = 1e300, s = 0; int i = 0; for (int k = 0; k < count(); k++) { double q; const double t = arc[k].nearest(val(P), q); if (q < d - 1e-12 * total.c) d = q, s = t, i = k; } if (d > 1e-7 * total.c) return py::make_tuple(py::none(), d, -1);
    const Expr l = arc[i].foot(P, s); int q = -1; const Expr one = Expr(1.0) / Expr(total.c); const V3 O = val(P); const E3 o(Expr(O.x), Expr(O.y), Expr(O.z)); parting(m, {{(P - o) * one, (arc[i].along(l, nullptr) - o) * one}}, q); return py::make_tuple(held(before[i] + l, owner), d, q); }
  py::tuple plane(const py::object &normal) const { E3 g; if (!normal.is_none()) g = e3(normal); double area; const E3 n = wire_normal(m, wire, normal.is_none() ? nullptr : &g, area); return py::make_tuple(kept(owner, n), area); }
  // The place on the wire where the direction n is not at right angles to it for other values of a parameter, as -1 or the number of the parameter
  int leaves(const std::vector<py::sequence> &T, const py::sequence &n) const { const E3 N = e3(n); std::vector<std::pair<E3, E3>> v; for (auto &t : T) { const E3 q = e3(t); v.push_back({q, q - N * dot(N, q)}); } int p = -1; parting(m, v, p); return p; } };
}  // namespace

void bind_stations(py::module_ &mod) {
  py::class_<Anchors>(mod, "Anchors").def(py::init<>()).def("add", [](Anchors &a, const py::object &M, const py::sequence &x) {      // new nodes for the expressions: an expression that has a node already may be used elsewhere, where a rebuild has to copy it; a number too, since a coordinate that is the same all along this edge changes when the place comes to the next one
    Graph &g = M.cast<Model &>().g;
    const int key = (int)a.nodes.size(); a.nodes.emplace_back(); py::tuple r(py::len(x)); size_t k = 0; for (auto h : x) { Expr e = ex(h); if (!g.params.empty()) { e = e.isconst() ? Expr(&g, g.add(Op::Const, -1, -1, e.c)) : mk(Op::Add, e, Expr(0.0)); a.of[e.i] = key; } a.nodes.back().push_back(e.isconst() ? -1 : e.i); r[k++] = held(e, M); } return py::make_tuple(key, r); });
  py::class_<Track>(mod, "Track").def(py::init<const py::object &, const std::vector<int> &, bool>()).def_property_readonly("length", [](const Track &t) { return held(t.total, t.owner); }).def_readonly("closed", &Track::closed)
    .def("at", &Track::at).def("foot", &Track::foot).def("plane", &Track::plane).def("leaves", &Track::leaves);
  // Unit normal of the chart of a face at a point near its surface
  mod.def("face_normal_at", [](const py::object &M, int f, const py::object &x) { Model &m = M.cast<Model &>(); const int s = m.F.at(f).surf; const E3 X = e3(x); E3 n = surface_at(m, s, X, nullptr, false).n; const Surf<double> S = m.ev().surf(s); const V2 q = project(S, val(X)); return kept(M, dot(S.normal(q.u, q.v), val(n)) < 0 ? -n : n); });
  // Copies of a shape, one after the other: moved by a vector, or turned into the frame (origin, x, y) as well. own: the first copy is the shape itself
  mod.def("copies", [](Model &m, const Body &b, const std::vector<py::sequence> &to, const std::vector<std::string> &names, bool own) {
    Body r; for (size_t i = 0; i < to.size(); i++) { Xform x; if (py::len(to[i]) == 1) x = xf_translate(e3(to[i][0])); else { const E3 X = e3(to[i][1]), Y = e3(to[i][2]), Z = cross(X, Y); for (int k = 0; k < 3; k++) x.r[k] = E3(X[k], Y[k], Z[k]); x.t = e3(to[i][0]); }
      const Body c = own && !i ? b : mk_transform(m, b, x);
      if (!names.empty()) { std::set<int> f(c.faces.begin(), c.faces.end()); for (auto &s : c.solids) for (auto &sh : s.shells) for (auto &u : sh) f.insert(u.f); for (int k : f) add_tag(m.F[k].tags, names[i]); if (f.empty()) for (int e : c.edges) add_tag(m.E[e].tags, names[i]); }
      r.solids.insert(r.solids.end(), c.solids.begin(), c.solids.end()); r.faces.insert(r.faces.end(), c.faces.begin(), c.faces.end()); r.edges.insert(r.edges.end(), c.edges.begin(), c.edges.end()); r.verts.insert(r.verts.end(), c.verts.begin(), c.verts.end()); }
    return r; });
}
}  // namespace sc
