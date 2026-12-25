// Entities of a STEP file (ISO 10303-21) for step_in.py: a compact table, from which Python objects are made when they are asked for, and the common geometry read directly from it.
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <charconv>
#include <cstring>
#include <string>
#include "brep_io.hpp"
#include "io.hpp"
namespace sc {
namespace py = pybind11;
namespace {
struct Val { enum Kind : unsigned char { None, Int, Real, Ref, Enum, Str, List, Typed, Object } k = None; int n = 0; union { long long i; double d; }; Val() : i(0) {} };      // Enum, Str: n characters of the text from i; List: n values from i; Typed: its name i (number n) and the list after it at i; Object: made by Python
struct Part { int name, list; };                             // list: place of its value
struct Entity { long long id; int first, count; };
constexpr int DEEP = 1000;                                   // lists in lists

struct Table {
  std::string text; std::vector<Val> vals; std::vector<Part> parts; std::vector<Entity> ents; std::vector<std::string> names; std::unordered_map<std::string, int> name_id; std::vector<py::object> objects; std::unordered_map<long long, int> far; std::vector<int> near_; std::vector<py::object> made; py::object RefT, EnumT, decode;
  std::vector<std::vector<int>> by_name; bool sorted = false;
  int find(long long id) const { if (id >= 0 && size_t(id) < near_.size()) return near_[id] - 1; auto it = far.find(id); return it == far.end() ? -1 : it->second; }
  py::str latin(const char *p, size_t n) const { PyObject *u = PyUnicode_DecodeLatin1(p, (Py_ssize_t)n, nullptr); if (!u) throw py::error_already_set(); return py::reinterpret_steal<py::str>(u); }
  py::object object(const Val &v) const {
    switch (v.k) { case Val::Int: return py::int_(v.i); case Val::Real: return py::float_(v.d); case Val::Ref: return RefT(v.i); case Val::Enum: return EnumT(latin(&text[v.i], v.n)); case Val::Str: return latin(text.data() + v.i, v.n); case Val::Object: return objects[v.i];
      case Val::List: { py::list l(v.n); for (int k = 0; k < v.n; k++) l[k] = object(vals[v.i + k]); return std::move(l); } case Val::Typed: return py::make_tuple(names[v.n], object(vals[v.i])); default: return py::none(); } }
  py::object entity(int k) { if (made.size() < ents.size()) made.resize(ents.size()); if (!made[k]) { py::dict d; for (int j = 0; j < ents[k].count; j++) { const Part &p = parts[ents[k].first + j]; d[py::str(names[p.name])] = object(vals[p.list]); } made[k] = d; } return made[k]; }
  const std::vector<int> *named(const std::string &n) { if (!sorted) { by_name.assign(names.size(), {}); for (size_t k = 0; k < ents.size(); k++) for (int j = 0; j < ents[k].count; j++) { auto &l = by_name[parts[ents[k].first + j].name]; if (l.empty() || l.back() != (int)k) l.push_back((int)k); } sorted = true; } auto it = name_id.find(n); return it == name_id.end() ? nullptr : &by_name[it->second]; }
};

struct Reader {
  Table &t; const char *base, *p, *end; std::vector<Val> stack; std::string word_; int depth = 0;
  Reader(Table &t_, size_t from) : t(t_), base(t_.text.data()), p(base + from), end(base + t_.text.size()) {}
  static bool word(char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '!'; }
  std::string repr(const char *q) const { return py::repr(t.latin(q, std::min<long>(40, end - q))); }
  [[noreturn]] void bad(const char *q) const { throw py::value_error("STEP: cannot read " + repr(q)); }
  void space() { while (p < end) { if (*p == ' ' || (*p >= '\t' && *p <= '\r')) p++; else if (*p == '/' && p + 1 < end && p[1] == '*') { const char *q = p + 2; while (q + 1 < end && !(q[0] == '*' && q[1] == '/')) q++; if (q + 1 >= end) bad(p); p = q + 2; } else break; } }
  char peek() { space(); return p < end ? *p : '\0'; }
  const std::string &name() { word_.clear(); while (p < end && word(*p)) word_ += (char)(*p >= 'a' && *p <= 'z' ? *p - 32 : *p), p++; return word_; }
  int name_number() { auto it = t.name_id.find(name()); if (it != t.name_id.end()) return it->second; t.names.push_back(word_); return t.name_id[word_] = (int)t.names.size() - 1; }
  void push(Val::Kind k, long long i, int n = 0) { Val v; v.k = k; v.i = i; v.n = n; stack.push_back(v); }
  void keep(py::object o) { t.objects.push_back(std::move(o)); push(Val::Object, (long long)t.objects.size() - 1); }
  void number() {
    const char *b = p, *q = p; bool real = false; if (q < end && (*q == '+' || *q == '-')) q++; const char *d = q; while (q < end && *q >= '0' && *q <= '9') q++; if (q == d) bad(b);
    if (q < end && *q == '.') { real = true; q++; while (q < end && *q >= '0' && *q <= '9') q++; } if (q < end && (*q == 'e' || *q == 'E')) { const char *r = q + 1; if (r < end && (*r == '+' || *r == '-')) r++; if (r < end && *r >= '0' && *r <= '9') { real = true; while (r < end && *r >= '0' && *r <= '9') r++; q = r; } }
    p = q; const char *f = *b == '+' ? b + 1 : b;
    if (!real) { if (q - f < 18) { long long v = 0; std::from_chars(f, q, v); push(Val::Int, v); return; } PyObject *o = PyLong_FromString(std::string(f, q).c_str(), nullptr, 10); if (!o) throw py::error_already_set(); keep(py::reinterpret_steal<py::object>(o)); return; }
    Val v; v.k = Val::Real; if (!parse_real(b, q, v.d)) bad(b); stack.push_back(v); }
  void string() {
    const char *b = p++; bool plain = true, codes = false; for (;; p++) { if (p >= end) bad(b); if (*p == '\'') { if (p + 1 < end && p[1] == '\'') { plain = false; p++; continue; } break; } if (*p == '\n' || *p == '\r') plain = false; codes |= *p == '\\'; }
    const char *e = p++; if (plain && !codes) { push(Val::Str, b + 1 - base, int(e - b - 1)); return; }
    std::string s; for (const char *q = b + 1; q < e; q++) { if (*q == '\n' || *q == '\r') continue; s += *q; if (*q == '\'') q++; } py::object u = t.latin(s.data(), s.size()); keep(codes ? t.decode(u) : u); }
  void value() {
    const char c = peek(), *b = p; if (c == '\'') return string(); if (c == '(') return list(); if (c == '$' || c == '*') { p++; push(Val::None, 0); return; }
    if (c == '#') { p++; long long n = 0; const auto r = std::from_chars(p, end, n); if (r.ec != std::errc() || *p == '-') bad(b); p = r.ptr; push(Val::Ref, n); return; }
    if (c == '.') { p++; const char *a = p; const std::string &s = name(); const int n = (int)s.size(); if (!n || p >= end || *p != '.') bad(b); if (!std::memcmp(a, s.data(), n)) push(Val::Enum, a - base, n); else keep(t.EnumT(s)); p++; return; }
    if (c == '"') { const char *q = p + 1; while (q < end && *q != '"') q++; if (q >= end) bad(b); p = q + 1; keep(py::str(std::string(b, p))); return; }
    if (word(c) && !(c >= '0' && c <= '9')) { const int k = name_number(); if (peek() != '(') bad(b); list(); const Val l = stack.back(); stack.pop_back(); t.vals.push_back(l); push(Val::Typed, (long long)t.vals.size() - 1, k); return; }
    number(); }
  void list() {
    if (++depth > DEEP) throw py::value_error("STEP: lists are nested too deeply at " + repr(p)); const size_t from = stack.size(); p++;
    for (;;) { const char c = peek(); if (c == ')') { p++; break; } if (c == ',') { p++; continue; } if (c == '\0' || c == ';') bad(p); value(); }
    const int n = int(stack.size() - from); const long long at = (long long)t.vals.size(); t.vals.insert(t.vals.end(), stack.begin() + from, stack.end()); stack.resize(from); push(Val::List, at, n); depth--; }
  void section() {
    while (peek()) { const char *b = p; long long id = 0; if (*p != '#') throw py::value_error("STEP: an entity was expected near " + repr(b)); const auto r = std::from_chars(p + 1, end, id); if (r.ec != std::errc()) bad(b); p = r.ptr; if (peek() != '=') bad(b); p++;
      Entity e{id, (int)t.parts.size(), 0}; const bool many = peek() == '('; if (many) p++; while (word(peek())) { const int k = name_number(); if (peek() != '(') bad(b); list(); t.vals.push_back(stack.back()); stack.clear(); t.parts.push_back({k, (int)t.vals.size() - 1}); e.count++; } if (many) { if (peek() != ')') bad(b); p++; }
      if (peek() != ';') throw py::value_error("STEP: entity #" + std::to_string(id) + " is not closed"); p++;
      if (const int k = t.find(id); k >= 0) { t.ents[k] = e; continue; }      // a number given twice: the last one counts
      t.ents.push_back(e); const int k = (int)t.ents.size(); if (id >= 0 && size_t(id) < t.text.size()) { if (size_t(id) >= t.near_.size()) t.near_.resize(std::max(size_t(id) + 1, 2 * t.near_.size())); t.near_[id] = k; } else t.far[id] = k - 1; } }
};

// The geometry of solids and sheets, for the entities that nearly all files consist of. Curves and surfaces of other types are made by step_in.Step; anything else is Unusual.
struct Shapes {
  Table &t; BRep &b; py::object step; std::unordered_map<long long, std::string> color; std::unordered_map<long long, std::vector<std::string>> layer;
  double L = 1, A = 1, s = 1; V3 R[3], T; bool flip = false; std::unordered_map<long long, int> mv, me, mc; std::unordered_map<long long, V3> mp;
  std::vector<int> kind; enum { POINT = 1, DIRECTION, AXIS, VERTEX, VECTOR, LINE, CIRCLE, ELLIPSE, ON_SURFACE, TRIMMED, BCURVE, BCURVE_PLAIN, KNOTS, RCURVE, EDGE, ORIENTED, LOOP, VLOOP, BOUND, FACE, PLANE, CYLINDER, CONE, SPHERE, TORUS, BSURF, BSURF_PLAIN, SKNOTS, RSURF, SHELL, OSHELL, BASIS, COLOURLESS, CONIC };
  void names() { static const std::unordered_map<std::string, int> K{{"CARTESIAN_POINT", POINT}, {"DIRECTION", DIRECTION}, {"AXIS2_PLACEMENT_3D", AXIS}, {"VERTEX_POINT", VERTEX}, {"VECTOR", VECTOR}, {"LINE", LINE}, {"CIRCLE", CIRCLE}, {"ELLIPSE", ELLIPSE}, {"SURFACE_CURVE", ON_SURFACE}, {"SEAM_CURVE", ON_SURFACE}, {"INTERSECTION_CURVE", ON_SURFACE}, {"TRIMMED_CURVE", TRIMMED},
      {"B_SPLINE_CURVE", BCURVE}, {"B_SPLINE_CURVE_WITH_KNOTS", KNOTS}, {"RATIONAL_B_SPLINE_CURVE", RCURVE}, {"EDGE_CURVE", EDGE}, {"ORIENTED_EDGE", ORIENTED}, {"EDGE_LOOP", LOOP}, {"VERTEX_LOOP", VLOOP}, {"FACE_BOUND", BOUND}, {"FACE_OUTER_BOUND", BOUND}, {"ADVANCED_FACE", FACE}, {"FACE_SURFACE", FACE}, {"PLANE", PLANE}, {"CYLINDRICAL_SURFACE", CYLINDER}, {"CONICAL_SURFACE", CONE}, {"SPHERICAL_SURFACE", SPHERE},
      {"TOROIDAL_SURFACE", TORUS}, {"B_SPLINE_SURFACE", BSURF}, {"B_SPLINE_SURFACE_WITH_KNOTS", SKNOTS}, {"RATIONAL_B_SPLINE_SURFACE", RSURF}, {"CLOSED_SHELL", SHELL}, {"OPEN_SHELL", SHELL}, {"ORIENTED_CLOSED_SHELL", OSHELL}, {"PARABOLA", CONIC}, {"HYPERBOLA", CONIC}};
    kind.clear(); for (auto &n : t.names) { auto it = K.find(n); kind.push_back(it == K.end() ? 0 : it->second); } }
  struct Args { const Val *v; int n; const Val &operator[](int i) const { if (i >= n) throw Unusual(); return v[i]; } };
  Args args(const Val &v) const { if (v.k != Val::List) throw Unusual(); return {t.vals.data() + v.i, v.n}; }
  int at(const Val &v) const { if (v.k != Val::Ref) throw Unusual(); const int k = t.find(v.i); if (k < 0 || !t.ents[k].count) throw Unusual(); return k; }
  int type(int k) const { return kind[t.parts[t.ents[k].first].name]; }
  Args one(int k) const { return args(t.vals[t.parts[t.ents[k].first].list]); }      // of the first name
  Args one(const Val &v, int want) const { const int k = at(v); if (type(k) != want) throw Unusual(); return one(k); }
  bool part(int k, int want, Args &a) const { bool r = false; for (int j = 0; j < t.ents[k].count; j++) if (const Part &p = t.parts[t.ents[k].first + j]; kind[p.name] == want) a = args(t.vals[p.list]), r = true; return r; }
  static double num(const Val &v) { if (v.k == Val::Real) return v.d; if (v.k == Val::Int) return double(v.i); throw Unusual(); }
  static int whole(const Val &v) { if (v.k != Val::Int || std::llabs(v.i) > 1000000000) throw Unusual(); return (int)v.i; }
  bool flag(const Val &v) const { if (v.k != Val::Enum || v.n != 1 || (t.text[v.i] != 'T' && t.text[v.i] != 'F')) throw Unusual(); return t.text[v.i] == 'T'; }
  V3 triple(const Val &v, int want) const { const Args a = args(one(v, want)[1]); if (a.n != 3) throw Unusual(); return V3(num(a[0]), num(a[1]), num(a[2])); }
  V3 turn(const V3 &x) const { return V3(dot(R[0], x), dot(R[1], x), dot(R[2], x)); }
  V3 P(const V3 &x) const { return turn(x * L) + T; }
  const V3 &point(const Val &v) { if (v.k != Val::Ref) throw Unusual(); auto it = mp.find(v.i); return it != mp.end() ? it->second : mp[v.i] = P(triple(v, POINT)); }
  V3 vec(const Val &v) const { const V3 d = triple(v, DIRECTION); const double n = norm(d); if (!(n > 0 && n < 1e150)) throw Unusual(); return d / n; }
  struct Axes { V3 o, x, y, z; };
  Axes frame(const Val &v) {
    const Args a = one(v, AXIS); const V3 o = triple(a[1], POINT); const V3 z = a[2].k != Val::None ? vec(a[2]) : V3(0, 0, 1); V3 x = a.n > 3 && a[3].k != Val::None ? vec(a[3]) : V3(1, 0, 0);
    x = x - z * dot(x, z); if (norm(x) < 1e-9) x = cross(std::fabs(z.y) < 0.9 ? V3(0, 1, 0) : V3(1, 0, 0), z); x = x / norm(x); const V3 y = cross(z, x); return {P(o), turn(x) / s, turn(y) / s, turn(z) / s}; }
  // knots of one direction, repeated; n: number of points
  std::vector<double> knots(const Val &mult, const Val &val, int p, size_t n) const { const Args m = args(mult), v = args(val); if (m.n != v.n || p < 1 || p > 15) throw Unusual(); std::vector<double> K; for (int i = 0; i < m.n; i++) { const int k = whole(m[i]); if (k < 0 || K.size() + k > n + p + 1) throw Unusual(); K.insert(K.end(), k, num(v[i])); } if (!unit_knots(p, n, K)) throw Unusual(); return K; }
  py::object other(const char *what, long long r, const py::object &with) { return step.attr(what)(t.RefT(r), with); }      // by the reader in Python
  Curve<double> curve(const Val &v, int v0, int v1, int depth = 0) {
    const int k = at(v); const Args a = one(k); Args q{nullptr, 0}, kn{nullptr, 0}, w{nullptr, 0}; Curve<double> c; if (depth > 20) throw Unusual();
    if (part(k, ON_SURFACE, q)) { for (int i = 0; i < q.n; i++) if (q[i].k == Val::Ref) return curve(q[i], v0, v1, depth + 1); throw Unusual(); }
    if (t.ents[k].count == 1) switch (type(k)) { case TRIMMED: return curve(a[1], v0, v1, depth + 1);
      case LINE: { const Args d = one(a[2], VECTOR); c.type = CT::Line; c.o = point(a[1]); c.ex = turn(vec(d[1])) / s; return c; }
      case CIRCLE: case ELLIPSE: { const Axes f = frame(a[1]); const double g = L * s; c.type = CT::Ellipse; c.o = f.o; c.ex = f.x; c.ey = f.y; c.a = num(a[2]) * g; c.b = num(a[type(k) == CIRCLE ? 2 : 3]) * g; c.t1 = 2 * PI; return c; } default: break; }
    const bool complex = part(k, BCURVE, q); if (part(k, KNOTS, kn) && (complex || t.ents[k].count == 1)) try {
      const int o = complex && q.n == 5 ? 0 : 1; if (!complex) q = kn; const Args cp = args(q[o + 1]); c.type = CT::Nurbs; c.p = whole(q[o]); const int m = complex ? 0 : 6; if (complex && part(k, RCURVE, w)) { w = args(w[w.n - 1]); if (w.n != cp.n) throw Unusual(); } else w.n = 0;
      c.k = std::make_shared<std::vector<double>>(knots(kn[m], kn[m + 1], c.p, cp.n)); std::vector<std::array<double, 4>> H; for (int i = 0; i < cp.n; i++) { const double g = w.n ? num(w[i]) : 1; const V3 x = point(cp[i]) * g; H.push_back({x.x, x.y, x.z, g}); } set_net(c, H); return c; } catch (const Unusual &) { c = Curve<double>(); }
    return curve_of(other("curve", v.i, py::cast(std::vector<py::array_t<double>>{array({b.verts[v0]}, true), array({b.verts[v1]}, true)}))); }
  static py::array_t<double> array(const std::vector<V3> &X, bool flat = false) { py::array_t<double> r = flat ? py::array_t<double>(3) : py::array_t<double>({(py::ssize_t)X.size(), (py::ssize_t)3}); double *d = r.mutable_data(); for (auto &x : X) *d++ = x.x, *d++ = x.y, *d++ = x.z; return r; }
  using Loops = std::vector<std::vector<std::pair<int, bool>>>;
  std::vector<V3> around(const Loops &l) const {            // points on the outline of a face
    std::vector<V3> X; for (auto &q : l) for (auto &h : q) { const EdgeIn &e = b.edges[h.first]; const Curve<double> &c = b.curves[e.curve]; X.push_back(b.verts[e.v0]); X.push_back(b.verts[e.v1]); if (c.type == CT::Nurbs) X.insert(X.end(), c.cp.begin(), c.cp.end()); if (c.type == CT::Ellipse) for (auto [i, j] : {std::pair<int, int>{1, 0}, {0, 1}, {-1, 0}, {0, -1}}) X.push_back(c.o + c.ex * (c.a * i) + c.ey * (c.b * j)); }
    if (X.empty()) X.emplace_back(); return X; }
  // up: the chart normal is that of the surface in the file
  Surf<double> surface(const Val &v, const Loops &l, bool &up) {
    const int k = at(v); const Args a = one(k); up = true; const double g = L * s; auto make = [&](ST type, double p, double q) { const Axes f = frame(a[1]); return simple<Surf<double>>(type, f.o, f.x, f.y, f.z, p, q); };
    if (t.ents[k].count == 1) switch (type(k)) { case PLANE: return make(ST::Plane, 0, 0); case CYLINDER: return make(ST::Cone, num(a[2]) * g, 0); case CONE: return make(ST::Cone, num(a[2]) * g, std::tan(num(a[3]) * A)); case SPHERE: return make(ST::Sphere, num(a[2]) * g, 0);
      case TORUS: if (num(a[2]) < num(a[3]) * (1 - 1e-12)) throw Unusual(); return make(ST::Torus, num(a[2]) * g, num(a[3]) * g); default: break; }
    Args q{nullptr, 0}, kn{nullptr, 0}, w{nullptr, 0}; const bool complex = part(k, BSURF, q); if (part(k, SKNOTS, kn) && (complex || t.ents[k].count == 1)) try {
      Surf<double> S; const int o = complex && q.n == 7 ? 0 : 1; if (!complex) q = kn; S.type = ST::Nurbs; S.pu = whole(q[o]); S.pv = whole(q[o + 1]); const Args rows = args(q[o + 2]); S.nu = rows.n; S.nv = args(rows[0]).n; const int m = complex ? 0 : 8; if (complex && part(k, RSURF, w)) { w = args(w[w.n - 1]); if (w.n != rows.n) throw Unusual(); } else w.n = 0;
      S.ku = std::make_shared<std::vector<double>>(knots(kn[m], kn[m + 2], S.pu, S.nu)); S.kv = std::make_shared<std::vector<double>>(knots(kn[m + 1], kn[m + 3], S.pv, S.nv)); std::vector<std::array<double, 4>> H;
      for (int i = 0; i < S.nu; i++) { const Args r = args(rows[i]), z = w.n ? args(w[i]) : w; if (r.n != S.nv || (w.n && z.n != S.nv)) throw Unusual(); for (int j = 0; j < S.nv; j++) { const double f = w.n ? num(z[j]) : 1; const V3 x = point(r[j]) * f; H.push_back({x.x, x.y, x.z, f}); } }
      set_net(S, H); return S; } catch (const Unusual &) {}
    const auto r = other("surface", v.i, array(around(l))).cast<py::tuple>(); up = py::bool_(r[1]); return surf_of(r[0]); }
  int vertex(const Val &v) { if (v.k != Val::Ref) throw Unusual(); if (auto it = mv.find(v.i); it != mv.end()) return it->second; b.verts.push_back(point(one(v, VERTEX)[1])); return mv[v.i] = (int)b.verts.size() - 1; }
  int edge(const Val &v) {
    if (v.k != Val::Ref) throw Unusual(); if (auto it = me.find(v.i); it != me.end()) return it->second; const Args a = one(v, EDGE); const int v0 = vertex(a[1]), v1 = vertex(a[2]); if (type(at(a[3])) == CONIC) throw Unusual();
    auto it = mc.find(a[3].i); if (it == mc.end()) { b.curves.push_back(curve(a[3], v0, v1)); it = mc.emplace(a[3].i, (int)b.curves.size() - 1).first; } b.edges.push_back({it->second, v0, v1, flag(a[4])}); return me[v.i] = (int)b.edges.size() - 1; }
  std::vector<std::string> dressed(long long r, std::vector<std::string> tags) const {
    if (auto c = color.find(r); c != color.end()) { tags.erase(std::remove_if(tags.begin(), tags.end(), [](const std::string &q) { return !q.compare(0, 6, "color="); }), tags.end()); tags.push_back("color=" + c->second); }
    if (auto l = layer.find(r); l != layer.end()) { const size_t n = tags.size(); for (auto &q : l->second) if (std::find(tags.begin(), tags.begin() + n, q) == tags.begin() + n) tags.push_back(q); } return tags; }
  int face(const Val &v, const std::vector<std::string> &around_) {
    const Args a = one(v, FACE), B = args(a[1]); Loops loops;
    for (int i = 0; i < B.n; i++) { const Args q = one(B[i], BOUND); const int k = at(q[1]); const bool same = flag(q[2]); if (type(k) == VLOOP) continue; if (type(k) != LOOP) throw Unusual(); const Args e = args(one(k)[1]); std::vector<std::pair<int, bool>> l;
      for (int j = 0; j < e.n; j++) { const Args o = one(e[j], ORIENTED); const int id = edge(o[3]); l.push_back({id, flag(o[4])}); } if (!same) { std::reverse(l.begin(), l.end()); for (auto &h : l) h.second = !h.second; } if (!l.empty()) loops.push_back(std::move(l)); }
    bool up; b.surfs.push_back(surface(a[2], loops, up)); const int sf = (int)b.surfs.size() - 1; const bool sense = (flag(a[3]) == up) != flip;
    std::vector<std::string> own; std::string name; if (a[0].k == Val::Str) name = std::string(t.latin(&t.text[a[0].i], a[0].n)); else if (a[0].k == Val::Object && py::isinstance<py::str>(t.objects[a[0].i])) name = t.objects[a[0].i].cast<std::string>(); else if (a[0].k != Val::None) throw Unusual();
    for (size_t i = 0; i <= name.size();) { const size_t j = std::min(name.find(',', i), name.size()); if (j > i && name.compare(i, j - i, "NONE")) own.push_back(name.substr(i, j - i)); i = j + 1; } const size_t n = own.size();
    for (auto &q : dressed(v.i, around_)) if (std::find(own.begin(), own.begin() + n, q) == own.begin() + n) own.push_back(q); b.faces.push_back({sf, sense, std::move(loops), std::move(own)}); return (int)b.faces.size() - 1; }
  std::vector<int> shell(const Val &v, const std::vector<std::string> &tags, int depth = 0) {
    const int k = at(v); const auto on = dressed(v.i, tags); if (type(k) == OSHELL && depth < 20) return shell(one(k)[2], on, depth + 1); if (type(k) != SHELL) throw Unusual(); const Args f = args(one(k)[1]); std::vector<int> r; for (int i = 0; i < f.n; i++) r.push_back(face(f[i], on)); return r; }
};
}  // namespace

// number of an entity whatever a damaged file has in place of a reference, as a dict would find it
static int place(const Table &t, const py::object &r) { if (PyObject_Hash(r.ptr()) == -1) throw py::error_already_set(); if (PyFloat_Check(r.ptr())) { const double x = PyFloat_AS_DOUBLE(r.ptr()); return std::fabs(x) < 9e18 && x == std::floor(x) ? t.find((long long)x) : -1; } if (!PyLong_Check(r.ptr())) return -1; int o = 0; const long long id = PyLong_AsLongLongAndOverflow(r.ptr(), &o); return o ? -1 : t.find(id); }
void bind_step(py::module_ &mod) {
  static py::exception<Unusual> unusual(mod, "Unusual"); py::register_exception_translator([](std::exception_ptr p) { try { if (p) std::rethrow_exception(p); } catch (const Unusual &) { PyErr_SetString(unusual.ptr(), "an entity that only the reader in Python knows"); } });
  // sections: text between DATA; and ENDSEC;, in latin-1. A mapping {number: {name: arguments}}.
  py::class_<Table>(mod, "StepTable").def(py::init([](const std::vector<py::bytes> &sections, const py::object &Ref, const py::object &Enum, const py::object &text) {
      auto t = std::make_unique<Table>(); t->RefT = Ref; t->EnumT = Enum; t->decode = text; std::vector<std::string> S; size_t n = 0; for (auto &s : sections) S.emplace_back(s), n += S.back().size() + 1; if (n > 2000000000) throw std::invalid_argument("STEP: files above 2 GB are not supported"); t->text.reserve(n); for (auto &s : S) { const size_t from = t->text.size(); t->text += s; Reader(*t, from).section(); t->text += ' '; } return t; }))
    .def("get", [](Table &t, const py::object &r, const py::object &none) -> py::object { const int k = place(t, r); return k < 0 ? none : t.entity(k); }, py::arg("r"), py::arg("none") = py::none())
    .def("__getitem__", [](Table &t, const py::object &r) { const int k = place(t, r); if (k < 0) throw py::key_error(std::string(py::str(r))); return t.entity(k); })
    .def("items", [](Table &t) { py::list q; for (size_t k = 0; k < t.ents.size(); k++) q.append(py::make_tuple(t.ents[k].id, t.entity((int)k))); return q; }).def("names", [](Table &t) { t.named(""); py::list r; for (size_t i = 0; i < t.names.size(); i++) if (!t.by_name[i].empty()) r.append(t.names[i]); return r; })
    // [(number, entity)] with one of the names, in the order of the file
    .def("find", [](Table &t, const std::vector<std::string> &names) { std::vector<int> r; for (auto &n : names) if (auto *l = t.named(n)) r.insert(r.end(), l->begin(), l->end()); if (names.size() > 1) std::sort(r.begin(), r.end()), r.erase(std::unique(r.begin(), r.end()), r.end()); py::list q; for (int k : r) q.append(py::make_tuple(t.ents[k].id, t.entity(k))); return q; });
  py::class_<Shapes>(mod, "StepShapes").def(py::init([](Table &t, BRep &b, const py::object &step, std::unordered_map<long long, std::string> color, std::unordered_map<long long, std::vector<std::string>> layer) { auto s = std::make_unique<Shapes>(Shapes{t, b, step, std::move(color), std::move(layer)}); s->names(); return s; }), py::keep_alive<1, 2>(), py::keep_alive<1, 3>())
    .def("begin", [](Shapes &s, const std::array<std::array<double, 3>, 3> &R, const std::array<double, 3> &T, double scale, double L, double A, bool flip) { for (int i = 0; i < 3; i++) s.R[i] = V3(R[i][0], R[i][1], R[i][2]), s.T[i] = T[i]; s.s = scale; s.L = L; s.A = A; s.flip = flip; s.mv.clear(); s.me.clear(); s.mc.clear(); s.mp.clear(); })
    .def("shell", [](Shapes &s, long long r, const std::vector<std::string> &tags) { Val v; v.k = Val::Ref; v.i = r; return s.shell(v, tags); });
}
}  // namespace sc
