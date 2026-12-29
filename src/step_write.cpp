// Text of a STEP file: the entities so far, and the faces of a shape with all that they are made of. Products, colours and assemblies are added by io.py.
#include <algorithm>
#include <deque>
#include <pybind11/stl.h>
#include "build.hpp"
#include "exchange.hpp"
#include "io.hpp"
#include "text.hpp"
namespace sc {
namespace py = pybind11;
namespace {
struct StepText {
  std::deque<std::string> lines; std::unordered_map<std::string_view, int> memo;
  // number of an entity; equal ones are shared unless fresh (topology of different parts must stay apart)
  int add(std::string s, bool fresh = false) {
    if (!fresh) if (auto it = memo.find(s); it != memo.end()) return it->second;
    lines.push_back(std::move(s)); return memo[lines.back()] = (int)lines.size(); }
  static std::string triple_text(const char *name, double x, double y, double z) { std::string s = name; s += "('',("; number(s, x, 'E', false); s += ','; number(s, y, 'E', false); s += ','; number(s, z, 'E', false); s += "))"; return s; }
  int triple(const char *name, double x, double y, double z) { return add(triple_text(name, x, y, z)); }
  int pt(const V3 &p) { return triple("CARTESIAN_POINT", p.x, p.y, p.z); }
  int dir(const V3 &d) { const double n = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z); return triple("DIRECTION", d.x / n, d.y / n, d.z / n); }
  int axis(const V3 &o, const V3 &z, const V3 &x) { std::string s = "AXIS2_PLACEMENT_3D('',"; ref(s, pt(o)); s += ','; ref(s, dir(z)); s += ','; ref(s, dir(x)); s += ')'; return add(std::move(s)); }
  static void ref(std::string &s, int id) { s += '#'; whole(s, id); }
  template <class F> static void seq(std::string &s, int n, F item) { s += '('; for (int i = 0; i < n; i++) { if (i) s += ','; item(i); } s += ')'; }
  static void knots(const std::vector<double> &k, std::string &mult, std::string &val) {
    std::vector<double> v; std::vector<int> m; for (double x : k) if (!v.empty() && x == v.back()) m.back()++; else v.push_back(x), m.push_back(1);
    seq(mult, (int)m.size(), [&](int i) { whole(mult, m[i]); }); seq(val, (int)v.size(), [&](int i) { number(val, v[i], 'E', false); }); }
  int spline(const Curve<double> &c) {
    std::vector<int> id; for (auto &p : c.cp) id.push_back(pt(p)); std::string P = std::to_string(c.p) + ",", K, k; seq(P, (int)id.size(), [&](int i) { ref(P, id[i]); }); P += ",.UNSPECIFIED.,.F.,.F."; knots(*c.k, K, k); K += "," + k + ",.UNSPECIFIED.";
    if (c.w.empty()) return add("B_SPLINE_CURVE_WITH_KNOTS(''," + P + "," + K + ")");
    std::string W; seq(W, (int)c.w.size(), [&](int i) { number(W, c.w[i], 'E', false); });
    return add("(BOUNDED_CURVE() B_SPLINE_CURVE(" + P + ") B_SPLINE_CURVE_WITH_KNOTS(" + K + ") CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(" + W + ") REPRESENTATION_ITEM(''))"); }
  int spline(const Surf<double> &s) {
    const Net n = plain_net(s); std::vector<int> id; for (int i = 0; i < n.nu; i++) for (int j = 0; j < n.nv; j++) { const double *h = n.at(i, j); id.push_back(triple("CARTESIAN_POINT", h[0] / h[3], h[1] / h[3], h[2] / h[3])); }
    std::string P = std::to_string(n.pu) + "," + std::to_string(n.pv) + ",", K, a, b; seq(P, n.nu, [&](int i) { seq(P, n.nv, [&](int j) { ref(P, id[i * n.nv + j]); }); }); P += ",.UNSPECIFIED.,.F.,.F.,.F."; knots(n.ku, K, a); K += ','; knots(n.kv, K, b); K += "," + a + "," + b + ",.UNSPECIFIED.";
    if (!n.rational) return add("B_SPLINE_SURFACE_WITH_KNOTS(''," + P + "," + K + ")");
    std::string W; seq(W, n.nu, [&](int i) { seq(W, n.nv, [&](int j) { number(W, n.at(i, j)[3], 'E', false); }); });
    return add("(BOUNDED_SURFACE() B_SPLINE_SURFACE(" + P + ") B_SPLINE_SURFACE_WITH_KNOTS(" + K + ") GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(" + W + ") REPRESENTATION_ITEM('') SURFACE())"); }
  int on_axis(const char *name, int ax, std::initializer_list<double> r) { std::string s = name; s += "('',"; ref(s, ax); for (double x : r) s += ',', number(s, x, 'E', false); s += ')'; return add(std::move(s)); }
  // the entity of a surface; n: its normal at the point X, chart: the normal of the chart there
  int surface(const Surf<double> &s, const V3 &X, const V3 &chart, V3 &n) {
    if (s.type == ST::Nurbs) { n = chart; return spline(s); }
    if (s.type == ST::Plane) { n = cross(s.ex, s.ey); return on_axis("PLANE", axis(s.o, n, s.ex), {}); }
    const V3 r = X - s.o, h = r - s.ez * dot(r, s.ez);
    if (s.type == ST::Sphere) { n = r; return on_axis("SPHERICAL_SURFACE", axis(s.o, s.ez, s.ex), {s.a}); }
    if (s.type == ST::Torus) { n = r - unit(h) * s.a; return on_axis("TOROIDAL_SURFACE", axis(s.o, s.ez, s.ex), {s.a, s.b}); }
    const bool tip = s.type == ST::Apex; const double b = tip ? std::tan(s.a) : s.b, q = tip ? std::fabs(dot(r, s.ez)) : 0, R = tip ? q * b : s.a; const V3 c = tip ? s.o + s.ez * q : s.o;
    if (b == 0) { n = h; return on_axis("CYLINDRICAL_SURFACE", axis(c, s.ez, s.ex), {R}); }
    n = unit(h) - s.ez * b; return on_axis("CONICAL_SURFACE", axis(c, b > 0 ? s.ez : s.ez * -1.0, s.ex), {R, std::atan(std::fabs(b))}); }
};
// Text of a STEP string: quotes doubled, other than ASCII characters as \X2\ codes.
std::string step_string(const std::string &t) {
  std::string s; bool open = false; auto close = [&] { if (open) s += "\\X0\\"; open = false; }; auto unit16 = [&](unsigned u) { char h[5]; std::snprintf(h, sizeof h, "%04X", u); s += h; };
  for (size_t i = 0; i < t.size();) { const unsigned char c = t[i]; if (c >= ' ' && c <= '~') { close(); if (c == '\\' || c == '\'') s += (char)c; s += (char)c; i++; continue; }
    const int n = c < 0x80 ? 1 : c < 0xE0 ? 2 : c < 0xF0 ? 3 : 4; unsigned u = n == 1 ? c : c & (0xFF >> (n + 1)); for (int k = 1; k < n && i + k < t.size(); k++) u = u << 6 | (t[i + k] & 0x3F); i += n;
    if (!open) s += "\\X2\\", open = true; if (u < 0x10000) unit16(u); else u -= 0x10000, unit16(0xD800 + (u >> 10)), unit16(0xDC00 + (u & 0x3FF)); }
  close(); return s; }

struct StepPart {                                            // faces of one shape; vertices and edges are written once
  StepText &s; Model &m; EdgeReport &rep; std::unordered_map<int, int> vert, edge;
  int V(int v) { auto it = vert.find(v); if (it != vert.end()) return it->second; std::string t = "VERTEX_POINT('v" + std::to_string(v) + "',"; s.ref(t, s.pt(m.V[v].x)); t += ')'; return vert[v] = s.add(std::move(t), true); }
  int E(int e) {
    auto it = edge.find(e); if (it != edge.end()) return it->second; const OutCurve &q = curve(e); const Curve<double> &c = q.c; const Edge &d = m.E[e]; rep.add(e, q, d.len); int id; bool same = true;
    if (c.type == CT::Line) { const V3 a = m.V[d.v0].x, b = m.V[d.v1].x; std::string t = "LINE('',", v = "VECTOR('',"; s.ref(t, s.pt(a)); s.ref(v, s.dir(b - a)); v += ",1.)"; t += ','; s.ref(t, s.add(std::move(v))); t += ')'; id = s.add(std::move(t)); }
    else { same = c.t1 > c.t0; if (c.type == CT::Nurbs) id = s.spline(c); else if (c.a == c.b) id = s.on_axis("CIRCLE", s.axis(c.o, cross(c.ex, c.ey), c.ex), {c.a}); else { const bool turn = c.b > c.a; const V3 x = turn ? c.ey : c.ex, y = turn ? V3(-c.ex.x, -c.ex.y, -c.ex.z) : c.ey; id = s.on_axis("ELLIPSE", s.axis(c.o, cross(x, y), x), {std::max(c.a, c.b), std::min(c.a, c.b)}); } }
    std::string t = "EDGE_CURVE('e" + std::to_string(e) + "',"; const int a = V(d.v0), b = V(d.v1); s.ref(t, a); t += ','; s.ref(t, b); t += ','; s.ref(t, id); t += same ? ",.T.)" : ",.F.)"; return edge[e] = s.add(std::move(t), true); }
  std::unordered_map<int, OutCurve> curves; const OutCurve &curve(int e) { auto it = curves.find(e); return it != curves.end() ? it->second : curves.emplace(e, edge_curve(m, e)).first->second; }
  // Axis and zero direction of a sphere in the file. Any do in theory, but a reader fits a curve in the chart of the sphere to every edge that is neither a parallel nor a meridian, and divides edges that cross the
  // seam (OCCT with an error of 1e-5 of the radius). So the axis that makes parallels and meridians of the outline, not running over a pole, or else keeps its other edges away from the poles, and a seam along the first edge beside a gap, or through a vertex if the face goes all round.
  void ball_frame(Surf<double> &s, int f) {
    std::vector<int> on; for (auto &l : m.F[f].loops) for (auto &h : l) if (std::find(on.begin(), on.end(), h.e) == on.end()) on.push_back(h.e);
    struct Ring { const Curve<double> *c; V3 n; double len; bool great; }; std::vector<Ring> ring;
    for (int e : on) { const auto &c = curve(e).c; if (c.type == CT::Ellipse && c.a == c.b) ring.push_back({&c, unit(cross(c.ex, c.ey)), m.E[e].len, norm(c.o - s.o) < 1e-9 * s.a}); }
    std::vector<V3> way{s.ez}; for (auto &r : ring) way.push_back(r.n);
    for (size_t i = 0; i < std::min<size_t>(ring.size(), 8); i++) for (size_t j = 0; j < i; j++) if (ring[i].great && ring[j].great) if (const V3 d = cross(ring[i].n, ring[j].n); norm(d) > 1e-3) way.push_back(unit(d));
    auto over = [&](const Curve<double> &c, const V3 &d) { const double a = std::min(c.t0, c.t1), b = std::max(c.t0, c.t1), t = std::atan2(dot(d, c.ey), dot(d, c.ex)), w = t - a - 2 * PI * std::floor((t - a) / (2 * PI)); return w > 1e-7 && w < b - a - 1e-7 && w < 2 * PI - 1e-7; };
    // The fitted curve is the worse the closer its edge comes to a pole, where the azimuth turns quickly: 7e-5 of the volume at 0.05 of the radius, 2e-8 far away. Where the edges cannot all be parallels and
    // meridians, directions between their axes compete too
    if (std::any_of(on.begin(), on.end(), [&](int e) { const auto &c = curve(e).c; return c.type != CT::Ellipse || c.a != c.b; }) || ring.size() > 1) {
      const size_t n = std::min<size_t>(ring.size(), 6); for (size_t i = 0; i < n; i++) for (size_t j = 0; j < i; j++) for (int g : {1, -1}) if (const V3 d = ring[i].n + ring[j].n * (double)g; norm(d) > 1e-3) way.push_back(unit(d));
      for (int i = -1; i < 2; i++) for (int j = -1; j < 2; j++) for (int k = 0; k < 2; k++) if (k || j > 0 || (j == 0 && i > 0)) way.push_back(unit(s.ex * i + s.ey * j + s.ez * k)); }
    std::vector<std::vector<V3>> dots; for (int e : on) { const auto &c = curve(e).c; dots.emplace_back(); for (int i = 0; i <= 64; i++) dots.back().push_back((c.eval(c.t0 + (c.t1 - c.t0) * i / 64) - s.o) * (1 / s.a)); }
    double least = 1e300; V3 z = s.ez;
    for (auto &d : way) { double sum = 0; size_t k = 0;
      for (size_t i = 0; i < on.size() && sum < least; i++) { const auto &c = curve(on[i]).c; const Ring *r = c.type == CT::Ellipse && c.a == c.b ? &ring[k++] : nullptr; if (r && (norm(cross(r->n, d)) < 1e-9 || (r->great && std::fabs(dot(r->n, d)) < 1e-9 && !over(c, d) && !over(c, d * -1.0)))) continue;
        double top = 0; for (size_t j = 0; j < 65; j += 2) top = std::max(top, std::fabs(dot(dots[i][j], d))); const double gap = std::max(std::sqrt(std::max(0.0, 1 - top * top)), 1e-3); sum += m.E[on[i]].len / (gap * gap * gap); }
      if (sum < least * (1 - 1e-9)) least = sum, z = d; }
    V3 x = std::fabs(dot(s.ex, z)) < .9 ? s.ex : s.ey; x = unit(x - z * dot(x, z)); const V3 y = cross(z, x); std::vector<std::pair<double, double>> part;      // azimuths that the edges cover
    auto turn = [&](const V3 &p, double &a) { const double u = dot(p, x), v = dot(p, y); if (std::hypot(u, v) < 1e-6) return false; a = std::atan2(v, u); return true; };
    double first = 0; bool have = false;
    for (size_t k = 0; k < on.size(); k++) { const int e = on[k]; double last = 0, lo = 0, hi = 0, w; bool run = false; for (int i = 0; i <= 64; i++) if (turn(dots[k][i], w)) { if (!run) run = true, last = lo = hi = w; else last += std::remainder(w - last, 2 * PI), lo = std::min(lo, last), hi = std::max(hi, last); }
      if (run) part.push_back({lo, hi}); if (!have) have = turn((m.V[m.E[e].v0].x - s.o) * (1 / s.a), first); }
    std::vector<std::pair<double, double>> flat; for (auto &q : part) { const double k = 2 * PI * std::floor((q.first + PI) / (2 * PI)); flat.push_back({q.first - k, q.second - k}); flat.push_back({q.first - k + 2 * PI, q.second - k + 2 * PI}); }
    std::sort(flat.begin(), flat.end()); double gap = 1e-3, at = first, end = flat.empty() ? 0 : flat[0].second; for (auto &q : flat) { if (q.first - end > gap) gap = q.first - end, at = q.first; end = std::max(end, q.second); }
    if (!have && at == first) at = 0;
    s.ez = z; s.ex = x * std::cos(at) + y * std::sin(at); s.ey = cross(s.ez, s.ex); }
  int F(int f, int sign) {
    const Spot p = inner_point(m, f); V3 z; Surf<double> S = surface_out(m, f); if (S.type == ST::Sphere) ball_frame(S, f); const int g = s.surface(S, p.x, p.n, z); std::string B; int k = 0;
    for (auto &loop : m.F[f].loops) { std::string l = "EDGE_LOOP('',"; const int n = (int)loop.size(); StepText::seq(l, n, [&](int i) { const HE h = loop[sign > 0 ? i : n - 1 - i]; std::string o = "ORIENTED_EDGE('',*,*,"; s.ref(o, E(h.e)); o += h.rev == (sign > 0) ? ",.F.)" : ",.T.)"; s.ref(l, s.add(std::move(o))); }); l += ')';
      std::string b = k ? "FACE_BOUND(''," : "FACE_OUTER_BOUND('',"; s.ref(b, s.add(std::move(l))); b += ",.T.)"; if (k++) B += ','; s.ref(B, s.add(std::move(b))); }
    std::string name; for (auto &t : shown(m.F[f].tags)) if (!dressing(t)) { if (!name.empty()) name += ','; name += t; }
    std::string t = "ADVANCED_FACE('" + step_string(name) + "',(" + B + "),"; s.ref(t, g); t += dot(p.n * double(sign), z) > 0 ? ",.T.)" : ",.F.)"; return s.add(std::move(t)); }
};
}  // namespace
void bind_step_write(py::module_ &mod) {
  auto name = [](int id) { std::string s; StepText::ref(s, id); return s; };
  py::class_<StepText>(mod, "StepText").def(py::init<>()).def("add", [name](StepText &s, std::string t, bool fresh) { return name(s.add(std::move(t), fresh)); }, py::arg("text"), py::arg("fresh") = false)
    .def("axis", [name](StepText &s, const std::array<double, 3> &o, const std::array<double, 3> &z, const std::array<double, 3> &x) { auto v = [](const std::array<double, 3> &a) { return V3(a[0], a[1], a[2]); }; return name(s.axis(v(o), v(z), v(x))); })
    .def("text", [](const StepText &s) { std::string r; size_t n = 0; for (auto &l : s.lines) n += l.size() + 12; r.reserve(n); int k = 0; for (auto &l : s.lines) { StepText::ref(r, ++k); r += '='; r += l; r += ";\n"; } return r; });
  py::class_<StepPart>(mod, "StepPart").def(py::init([](StepText &s, Model &m, EdgeReport &r) { return StepPart{s, m, r, {}, {}, {}}; }), py::keep_alive<1, 2>(), py::keep_alive<1, 3>(), py::keep_alive<1, 4>())
    .def("faces", [name](StepPart &p, const std::vector<std::pair<int, int>> &uses) { std::vector<std::string> r; for (auto &u : uses) { p.m.F.at(u.first); r.push_back(name(p.F(u.first, u.second))); } return r; });
  mod.def("step_string", step_string); mod.def("step_triple", &StepText::triple_text); mod.def("step_number", [](double x) { std::string s; number(s, x, 'E', false); return s; });
}
}  // namespace sc
