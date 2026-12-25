#include "brep_io.hpp"
#include <charconv>
#include <map>
#include <numeric>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "io.hpp"
namespace sc {
namespace py = pybind11;
static V3 v3(const py::handle &h) { auto a = h.cast<std::array<double, 3>>(); return V3(a[0], a[1], a[2]); }
static py::list l3(const V3 &v) { py::list r(3); for (int i = 0; i < 3; i++) r[i] = v[i]; return r; }
static Knots knots(const py::handle &h) { return std::make_shared<std::vector<double>>(h.cast<std::vector<double>>()); }
Curve<double> curve_of(const py::handle &h) {
  auto d = h.cast<py::dict>(); Curve<double> c; const auto t = d["type"].cast<std::string>();
  if (t != "nurbs") { c.type = t == "line" ? CT::Line : CT::Ellipse; c.o = v3(d["o"]); c.ex = v3(d["ex"]); if (t != "line") { c.ey = v3(d["ey"]); c.a = d["a"].cast<double>(); c.b = d["b"].cast<double>(); c.t1 = 2 * PI; } return c; }
  c.type = CT::Nurbs; c.p = d["p"].cast<int>(); c.k = knots(d["k"]); for (auto q : d["cp"]) c.cp.push_back(v3(q)); c.w = d["w"].cast<std::vector<double>>();
  if (c.p > 15 || c.p < 1 || c.k->size() != c.cp.size() + c.p + 1 || (int)c.cp.size() <= c.p || (!c.w.empty() && c.w.size() != c.cp.size())) throw std::invalid_argument("import: spline curve with a wrong number of knots"); c.t0 = (*c.k)[c.p]; c.t1 = (*c.k)[c.cp.size()]; return c; }
Surf<double> surf_of(const py::handle &h) {
  auto d = h.cast<py::dict>(); const auto t = d["type"].cast<std::string>();
  if (t != "nurbs") return simple<Surf<double>>(t == "plane" ? ST::Plane : t == "cone" ? ST::Cone : t == "sphere" ? ST::Sphere : ST::Torus, v3(d["o"]), v3(d["ex"]), v3(d["ey"]), v3(d["ez"]), d["a"].cast<double>(), d["b"].cast<double>());
  Surf<double> s; s.type = ST::Nurbs; s.pu = d["pu"].cast<int>(); s.pv = d["pv"].cast<int>(); s.nu = d["nu"].cast<int>(); s.nv = d["nv"].cast<int>(); s.ku = knots(d["ku"]); s.kv = knots(d["kv"]); for (auto q : d["cp"]) s.cp.push_back(v3(q)); s.w = d["w"].cast<std::vector<double>>(); if (d.contains("off")) s.hasoff = true, s.off = d["off"].cast<double>();
  if (s.pu < 1 || s.pv < 1 || s.pu > 15 || s.pv > 15 || s.nu <= s.pu || s.nv <= s.pv || (int)s.ku->size() != s.nu + s.pu + 1 || (int)s.kv->size() != s.nv + s.pv + 1 || s.cp.size() != size_t(s.nu) * s.nv || (!s.w.empty() && s.w.size() != s.cp.size())) throw std::invalid_argument("import: spline surface with a wrong number of knots or points");
  s.u0 = (*s.ku)[s.pu]; s.u1 = (*s.ku)[s.nu]; s.v0 = (*s.kv)[s.pv]; s.v1 = (*s.kv)[s.nv]; return s; }
py::dict dict_of(const Curve<double> &c) {
  py::dict d; d["type"] = c.type == CT::Line ? "line" : c.type == CT::Ellipse ? "ellipse" : "nurbs"; if (c.type == CT::Nurbs) { d["p"] = c.p; d["k"] = *c.k; py::list P; for (auto &q : c.cp) P.append(l3(q)); d["cp"] = P; d["w"] = c.w; return d; }
  d["o"] = l3(c.o); d["ex"] = l3(c.ex); if (c.type == CT::Ellipse) { d["ey"] = l3(c.ey); d["a"] = c.a; d["b"] = c.b; } return d; }
py::dict dict_of(const Surf<double> &s) {
  py::dict d; static const char *nm[] = {"plane", "cone", "cone", "sphere", "torus", "nurbs"}; d["type"] = nm[(int)s.type]; if (s.type != ST::Nurbs) { d["o"] = l3(s.o); d["ex"] = l3(s.ex); d["ey"] = l3(s.ey); d["ez"] = l3(s.ez); d["a"] = s.a; d["b"] = s.b; return d; }
  d["pu"] = s.pu; d["pv"] = s.pv; d["nu"] = s.nu; d["nv"] = s.nv; d["ku"] = *s.ku; d["kv"] = *s.kv; py::list P; for (auto &q : s.cp) P.append(l3(q)); d["cp"] = P; d["w"] = s.w; if (s.hasoff) d["off"] = s.off; return d; }

// At most 19 digits and a power of ten up to 27 are exact in the 64 bits of a long double, so one division or product has one rounding; rounding again to 53 bits is
// safe unless the last bits lie next to the middle between two numbers. Everything else goes to the library.
bool parse_real(const char *b, const char *e, double &x) {
  static const long double ten[] = {1e0L, 1e1L, 1e2L, 1e3L, 1e4L, 1e5L, 1e6L, 1e7L, 1e8L, 1e9L, 1e10L, 1e11L, 1e12L, 1e13L, 1e14L, 1e15L, 1e16L, 1e17L, 1e18L, 1e19L, 1e20L, 1e21L, 1e22L, 1e23L, 1e24L, 1e25L, 1e26L, 1e27L};
  const char *p = b; const bool minus = p < e && *p == '-'; if (p < e && (*p == '-' || *p == '+')) p++; unsigned long long m = 0; int n = 0, k = 0; const char *d = p; bool cut = false;
  auto digit = [&](int s) { while (p < e && *p >= '0' && *p <= '9') { if (n < 18) { m = m * 10 + (*p - '0'); if (m) n++; k -= s; } else { cut = true; k += 1 - s; } p++; } }; digit(0); int any = int(p - d); if (p < e && *p == '.') { d = ++p; digit(1); any += int(p - d); } if (!any) return false;
  if (p < e && (*p == 'E' || *p == 'D' || *p == 'e' || *p == 'd')) { p++; const bool neg = p < e && *p == '-'; if (p < e && (*p == '-' || *p == '+')) p++; d = p; int q = 0; while (p < e && *p >= '0' && *p <= '9') { if (q < 100000) q = q * 10 + (*p - '0'); p++; } if (p == d) return false; k += neg ? -q : q; }
  if (p != e) return false;
  if (m == 0) { x = minus ? -0.0 : 0.0; return true; }
  if (sizeof(long double) == 16 && std::numeric_limits<long double>::digits == 64 && !cut && k >= -27 && k <= 27) { const long double y = k < 0 ? m / ten[-k] : m * ten[k]; unsigned long long bits; std::memcpy(&bits, &y, 8); const int low = int(bits & 0x7FF); if (low < 0x3FE || low > 0x402) { x = minus ? -(double)y : (double)y; return true; } }
  std::string s(b, e); for (char &c : s) if (c == 'D' || c == 'd') c = 'e'; x = PyOS_string_to_double(s.c_str(), nullptr, nullptr); if (PyErr_Occurred()) { PyErr_Clear(); return false; } return true; }

bool unit_knots(int p, size_t n, std::vector<double> &K) {
  if (p < 1 || p > 15 || n <= size_t(p) || K.size() != n + p + 1) return false; const double a = K[p], b = K[n]; if (K[0] != a || K[n + p] != b || !(b > a) || !std::is_sorted(K.begin(), K.end())) return false; for (double &k : K) k = (k - a) / (b - a); return true; }

void same_side(BRep &b) {
  for (auto &g : b.groups) { if (g.solid) continue; std::map<int, std::vector<std::pair<int, bool>>> at; for (int i : g.faces) for (auto &l : b.faces[i].loops) for (auto &h : l) at[h.first].push_back({i, h.second});
    std::map<int, bool> seen; for (int i0 : g.faces) { if (seen.count(i0)) continue; std::vector<int> part{i0}; seen[i0] = false; for (size_t k = 0; k < part.size(); k++) for (auto &l : b.faces[part[k]].loops) for (auto &h : l) if (const auto &q = at[h.first]; q.size() == 2) for (auto &u : q) if (!seen.count(u.first)) { seen[u.first] = seen[part[k]] != (u.second == h.second); part.push_back(u.first); }
      size_t n = 0; for (int i : part) n += seen[i]; const bool most = 2 * n > part.size();
      for (int i : part) if (seen[i] != most) { auto &f = b.faces[i]; f.sense = !f.sense; for (auto &l : f.loops) { std::reverse(l.begin(), l.end()); for (auto &h : l) h.second = !h.second; } } } } }
double import_tolerance(const BRep &b, double tol) {
  V3 lo(1e300, 1e300, 1e300), hi = lo * -1.0; bool any = false, bad = false; auto add = [&](const V3 &x) { any = true; for (int i = 0; i < 3; i++) lo[i] = std::min(lo[i], x[i]), hi[i] = std::max(hi[i], x[i]), bad = bad || std::isnan(x[i]); };
  for (auto &x : b.verts) add(x); for (auto &c : b.curves) for (auto &x : c.cp) add(x); for (auto &f : b.faces) if (f.loops.empty()) for (auto &x : b.surfs[f.surf].cp) add(x);
  double size = bad ? NAN : any ? norm(hi - lo) : 0; for (auto &e : b.edges) if (e.v0 == e.v1 && b.curves[e.curve].type == CT::Ellipse) size = std::max(size, 2 * b.curves[e.curve].a); for (auto &s : b.surfs) if (s.type == ST::Sphere || s.type == ST::Torus) size = std::max(size, 2 * std::max(std::fabs(s.a), std::fabs(s.b)));
  return std::min(std::max(1e-7 * size, tol), 1e-5 * size); }

static BRep brep_of(const py::list &curves, const py::list &surfs, const std::vector<std::array<double, 3>> &verts, const std::vector<std::tuple<int, int, int, bool>> &edges, const py::list &faces, const std::vector<std::pair<bool, std::vector<int>>> &groups) {
  BRep b; for (auto h : curves) b.curves.push_back(curve_of(h)); for (auto h : surfs) b.surfs.push_back(surf_of(h)); for (auto &q : verts) b.verts.push_back(V3(q[0], q[1], q[2]));
  auto in = [](int i, size_t n) { if (i < 0 || size_t(i) >= n) throw std::out_of_range("import: a number of a curve, surface, vertex, edge or face is out of range"); return i; };
  for (auto &q : edges) b.edges.push_back({in(std::get<0>(q), b.curves.size()), in(std::get<1>(q), b.verts.size()), in(std::get<2>(q), b.verts.size()), std::get<3>(q)});
  for (auto h : faces) { auto t = h.cast<py::tuple>(); b.faces.push_back({in(t[0].cast<int>(), b.surfs.size()), t[1].cast<bool>(), t[2].cast<std::vector<std::vector<std::pair<int, bool>>>>(), t[3].cast<std::vector<std::string>>()}); for (auto &l : b.faces.back().loops) for (auto &q : l) in(q.first, b.edges.size()); }
  for (auto &g : groups) { for (int f : g.second) in(f, b.faces.size()); b.groups.push_back({g.first, g.second}); } return b; }
void bind_brep(py::module_ &mod) {
  auto run = [](Model &m, const BRep &b, double tol) { std::vector<std::string> notes; Body r = mk_import(m, b, tol, notes); return py::make_tuple(r, notes); };
  py::class_<BRep>(mod, "BRep").def(py::init<>()).def(py::init(&brep_of), py::arg("curves"), py::arg("surfs"), py::arg("verts"), py::arg("edges"), py::arg("faces"), py::arg("groups"))
    .def("group", [](BRep &b, bool solid, const std::vector<int> &faces) { b.groups.push_back({solid, faces}); }).def_property_readonly("n_groups", [](const BRep &b) { return b.groups.size(); })
    .def("same_side", &same_side).def("tolerance", &import_tolerance)
    .def("lists", [](const BRep &b) { py::dict d; py::list C, S, V, E, F, G; for (auto &c : b.curves) C.append(dict_of(c)); for (auto &s : b.surfs) S.append(dict_of(s)); for (auto &x : b.verts) V.append(l3(x)); for (auto &e : b.edges) E.append(py::make_tuple(e.curve, e.v0, e.v1, e.same)); for (auto &f : b.faces) F.append(py::make_tuple(f.surf, f.sense, f.loops, f.tags)); for (auto &g : b.groups) G.append(py::make_tuple(g.solid, g.faces));
      d["curves"] = C; d["surfs"] = S; d["verts"] = V; d["edges"] = E; d["faces"] = F; d["groups"] = G; return d; });
  mod.def("import_brep", run);
  mod.def("import_brep", [run](Model &m, const py::list &curves, const py::list &surfs, const std::vector<std::array<double, 3>> &verts, const std::vector<std::tuple<int, int, int, bool>> &edges, const py::list &faces, const std::vector<std::pair<bool, std::vector<int>>> &groups, double tol) { return run(m, brep_of(curves, surfs, verts, edges, faces, groups), tol); });
}
}  // namespace sc
