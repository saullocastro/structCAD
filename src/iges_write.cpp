// Entities of an IGES file and their text, and B-rep solids with their curves and surfaces. Trimmed surfaces, assemblies and the header are made by iges_out.py.
#include <map>
#include <variant>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "build.hpp"
#include "exchange.hpp"
#include "io.hpp"
#include "text.hpp"
namespace sc {
namespace py = pybind11;
namespace {
using Field = std::variant<long long, double, std::string>;      // whole numbers and pointers, reals, strings
using Fields = std::vector<Field>;
using Points = py::array_t<double, py::array::c_style | py::array::forcecast>;
void right(std::string &s, long long k, size_t width) { char t[24]; const size_t n = std::to_chars(t, t + 24, k).ptr - t; if (width > n) s.append(width - n, ' '); s.append(t, n); }      // whole number at the end of its field
// Fields of an entity joined by commas on lines of the given width; only strings may continue on the next line. end(): what follows a full line. Returns the number of lines.
template <class End> int lines(std::string &out, const Fields &par, size_t width, End end, const Field *head = nullptr) {      // head: a field in front of the others
  size_t from = out.size(), n = par.size() + (head ? 1 : 0); int count = 0; std::string q; auto close = [&] { out.resize(from + width, ' '); end(); from = out.size(); count++; };
  for (size_t i = 0; i < n; i++) { const Field &v = !head ? par[i] : i ? par[i - 1] : *head; const bool text = v.index() == 2; const size_t at = out.size();
    if (v.index() == 1) { const double x = std::get<1>(v); if (!std::isfinite(x)) throw std::invalid_argument("IGES: a coordinate is not a finite number"); number(out, x, 'D', true); }
    else if (text) { const auto &t = std::get<2>(v); if (!t.empty()) whole(out, (long long)t.size()), out += 'H', out += t; }
    else whole(out, std::get<0>(v));
    out += i + 1 < n ? ',' : ';'; if (out.size() - from <= width) continue;
    q.assign(out, at, std::string::npos); out.resize(at); const size_t have = at - from; if (text && q.size() > width) { q.insert(0, out, from, have); out.resize(from); size_t k = 0; for (; q.size() - k > width; k += width) out.append(q, k, width), close(); out.append(q, k, std::string::npos); continue; } close(); out += q; }
  close(); return count; }
Field field(const py::handle &h) {
  if (PyFloat_Check(h.ptr())) return PyFloat_AS_DOUBLE(h.ptr());
  if (PyUnicode_Check(h.ptr())) return h.cast<std::string>();
  return py::int_(py::reinterpret_borrow<py::object>(h)).cast<long long>(); }
Fields fields(const py::iterable &p) { Fields r; for (auto h : p) r.push_back(field(h)); return r; }

struct More { int form = 0, m = 0; const char *status = "00000000"; std::string label; std::vector<int> props; int color = 0, level = 0; };      // of the directory entry; m: placement; props: pointers to property entities
struct IgesText {
  struct Ent { int t; Fields par; int form, m; std::string status, label; int color, level; };
  std::vector<Ent> ents; std::unordered_map<std::string, int> memo; std::unordered_map<int, int> turned;      // turned: curves run the other way
  // a new entity; returns its pointer (directory line)
  int add(int t, Fields par, const More &q = {}) {
    if (!q.props.empty()) { par.push_back(0LL); par.push_back((long long)q.props.size()); for (int p : q.props) par.push_back((long long)p); }
    int *known = nullptr;
    if (t == 116 || t == 123 || t == 124 || t == 314 || t == 406) {      // points, directions, placements, colours and properties are shared
      std::string key; auto raw = [&](const auto &x) { key.append(reinterpret_cast<const char *>(&x), sizeof x); }; for (int k : {t, q.form, q.m, q.color, q.level}) raw(k); key += q.status; key += q.label; key += '\0';
      for (auto &f : par) { key += char('0' + f.index()); if (f.index() == 0) raw(std::get<0>(f)); else if (f.index() == 1) raw(std::get<1>(f) + 0.0); else key += std::to_string(std::get<2>(f).size()) + "H" + std::get<2>(f); }      // + 0.0: no difference between the two zeros
      known = &memo[key]; if (*known) return *known; }
    ents.push_back({t, std::move(par), q.form, q.m, q.status, q.label, q.color, q.level}); const int id = 2 * (int)ents.size() - 1; if (known) *known = id; return id; }
  Ent &at(int id) { if (id < 1 || id % 2 == 0 || size_t(id / 2) >= ents.size()) throw std::out_of_range("IGES: no entity with this pointer"); return ents[id / 2]; }

  static More use(const char *status, int form = 0, int m = 0) { More q; q.status = status; q.form = form; q.m = m; return q; }
  int point(const V3 &p) { return add(116, {p.x, p.y, p.z, 0LL}, use("00010000")); }
  int direction(const V3 &d) { const double n = std::sqrt(dot(d, d)); return add(123, {d.x / n, d.y / n, d.z / n}, use("00010000")); }
  // placement with the columns x, y, x cross y and the origin o
  int frame(const V3 &o, const V3 &x, const V3 &y) { const V3 z = cross(x, y); Fields R; bool same = true; for (int i = 0; i < 3; i++) for (int j = 0; j < 4; j++) { const double r = (j == 0 ? x : j == 1 ? y : j == 2 ? z : o)[i]; same = same && r == (i == j); R.push_back(r); } return same ? 0 : add(124, std::move(R), use("00010000")); }
  int line(const V3 &a, const V3 &b, const char *status) { return add(110, {a.x, a.y, a.z, b.x, b.y, b.z}, use(status)); }
  // arc of a circle or ellipse from t0 to t1 > t0, in a plane of its own
  int conic(const Curve<double> &c, double t0, double t1, bool all) {
    const double a = c.a, b = c.b, x0 = a * std::cos(t0), y0 = b * std::sin(t0), x1 = all ? x0 : a * std::cos(t1), y1 = all ? y0 : b * std::sin(t1); const int m = frame(c.o, c.ex, c.ey);
    return a == b ? add(100, {0.0, 0.0, 0.0, x0, y0, x1, y1}, use("00010000", 0, m)) : add(104, {b / a, 0.0, a / b, 0.0, 0.0, -a * b, 0.0, x0, y0, x1, y1}, use("00010000", 1, m)); }
  // Normal of the plane of points, if they lie in one to rounding. Points far from a plane through three of them do not; for the others the singular values decide.
  static bool planar(const std::vector<V3> &P, double size, V3 &n) {
    if (P.size() > 3) { const V3 *a = &P[0], *b = a; for (auto &p : P) if (norm(p - *a) > norm(*b - *a)) b = &p; const V3 e = *b - *a; V3 w; for (auto &p : P) { const V3 q = cross(e, p - *a); if (dot(q, q) > dot(w, w)) w = q; }
      if (const double l = norm(w); l > 1e-6 * dot(e, e)) for (auto &p : P) if (std::fabs(dot(w, p - *a)) > 1e-8 * size * l) return false; }
    // Plane of the least squares: the heights over the plane of the largest triangle at the centre, less their linear part. As much as the smallest singular value says, without numpy.
    V3 c; for (auto &p : P) c += p; c = c / double(P.size()); V3 x, z; double far = 0; for (auto &p : P) if (const V3 d = p - c; dot(d, d) > far) far = dot(d, d), x = d; if (!(far > 0)) return false; x = unit(x); double wide = 0; for (auto &p : P) if (const V3 w = cross(x, p - c); dot(w, w) > wide) wide = dot(w, w), z = w;
    if (!(wide > 1e-24 * size * size)) z = cross(x, std::fabs(x.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0)); z = unit(z); const V3 y = cross(z, x); double aa = 0, ab = 0, bb = 0, ah = 0, bh = 0; for (auto &p : P) { const V3 d = p - c; const double a = dot(d, x), b = dot(d, y), h = dot(d, z); aa += a * a; ab += a * b; bb += b * b; ah += a * h; bh += b * h; }
    const double D = aa * bb - ab * ab; double a = 0, b = 0; if (D > 1e-24 * aa * aa) a = (ah * bb - bh * ab) / D, b = (bh * aa - ah * ab) / D; n = unit(z - x * a - y * b); double left = 0; for (auto &p : P) left += std::pow(dot(p - c, n), 2); return std::sqrt(left) < 1e-12 * size; }
  int spline(int p, const std::vector<double> &K, const std::vector<V3> &P, const std::vector<double> &w, const char *status, bool flat) {
    if (P.empty() || K.size() != P.size() + p + 1 || (!w.empty() && w.size() != P.size())) throw std::invalid_argument("IGES: numbers of knots, points and weights do not fit");
    V3 lo = P[0], hi = lo, n; for (auto &q : P) for (int k = 0; k < 3; k++) lo[k] = std::min(lo[k], q[k]), hi[k] = std::max(hi[k], q[k]); const double size = norm(hi - lo); bool plane = flat; if (flat) n = V3(0, 0, 1); else plane = planar(P, size, n);
    const bool closed = norm(P[0] - P.back()) < 1e-12 * size, even = w.empty() || *std::min_element(w.begin(), w.end()) == *std::max_element(w.begin(), w.end());
    Fields f; f.reserve(11 + K.size() + 4 * P.size()); for (long long k : {(long long)P.size() - 1, (long long)p, (long long)plane, (long long)closed, (long long)even, 0LL}) f.push_back(k);
    for (double k : K) f.push_back(k); for (size_t i = 0; i < P.size(); i++) f.push_back(w.empty() ? 1.0 : w[i]); for (auto &q : P) for (int k = 0; k < 3; k++) f.push_back(q[k]);
    for (double x : {K[p], K[P.size()], n.x, n.y, n.z}) f.push_back(x); return add(126, std::move(f), use(status)); }
  // H: rows (w x, w y, w z, w), the index along v running fastest
  int surface(const Net &s) {
    const int n = s.nu, m = s.nv; std::vector<V3> X; V3 lo(1e300, 1e300, 1e300), hi = lo * -1.0; for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) { const double *h = s.at(i, j); X.emplace_back(h[0] / h[3], h[1] / h[3], h[2] / h[3]); for (int k = 0; k < 3; k++) lo[k] = std::min(lo[k], X.back()[k]), hi[k] = std::max(hi[k], X.back()[k]); }
    const double z = 1e-12 * norm(hi - lo); auto meet = [&](int count, auto a, auto b) { double d = 0; for (int i = 0; i < count; i++) for (int k = 0; k < 3; k++) d = std::max(d, std::fabs(X[a(i)][k] - X[b(i)][k])); return (long long)(d < z); };
    Fields f; f.reserve(15 + s.ku.size() + s.kv.size() + 4 * X.size()); for (long long k : {n - 1LL, m - 1LL, (long long)s.pu, (long long)s.pv, meet(m, [&](int j) { return j; }, [&](int j) { return (n - 1) * m + j; }), meet(n, [&](int i) { return i * m; }, [&](int i) { return i * m + m - 1; }), (long long)!s.rational, 0LL, 0LL}) f.push_back(k);
    for (auto *K : {&s.ku, &s.kv}) for (double k : *K) f.push_back(k); for (int j = 0; j < m; j++) for (int i = 0; i < n; i++) f.push_back(s.at(i, j)[3]); for (int j = 0; j < m; j++) for (int i = 0; i < n; i++) for (int k = 0; k < 3; k++) f.push_back(X[i * m + j][k]);
    for (double x : {s.ku[s.pu], s.ku[n], s.kv[s.pv], s.kv[m]}) f.push_back(x); return add(128, std::move(f), use("00010000")); }
  // the same curve run the other way
  int reversed(int c) {
    if (auto it = turned.find(c); it != turned.end()) return it->second; const Ent e = at(c); const Fields &a = e.par; auto num = [&](size_t i) { return std::get<1>(a[i]); }; More q = use(e.status.c_str(), e.form, e.m); Fields f; const size_t N = a.size();
    if (e.t == 110) f = {a[3], a[4], a[5], a[0], a[1], a[2]};
    else if (e.t == 126) { const size_t n = std::get<0>(a[0]) + 1, p = std::get<0>(a[1]), k = n + p + 1, w = 6 + k, x = w + n; f.assign(a.begin(), a.begin() + 6); const double sum = num(6) + num(6 + k - 1); for (size_t i = k; i-- > 0;) f.push_back(sum - num(6 + i)); for (size_t i = n; i-- > 0;) f.push_back(a[w + i]); for (size_t i = n; i-- > 0;) for (int j = 0; j < 3; j++) f.push_back(a[x + 3 * i + j]);
      f.push_back(Field(f[6 + p])); f.push_back(Field(f[6 + n])); f.insert(f.end(), a.end() - 3, a.end()); }
    else {                                                  // arcs: the same curve seen from the other side of its plane (y and z turned)
      Fields R = e.m ? at(e.m).par : Fields{1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0}; for (int i = 0; i < 12; i++) if (i % 4 == 1 || i % 4 == 2) R[i] = -std::get<1>(R[i]); q.m = add(124, std::move(R), use("00010000"));
      f.assign(a.begin(), a.end() - 4); for (double x : {num(N - 2), -num(N - 1), num(N - 4), -num(N - 3)}) f.push_back(x); }
    return turned[c] = add(e.t, std::move(f), q); }

  // global section, directory and parameter section with their numbers of lines
  py::tuple sections(const py::list &global) const {
    std::string G, D, P; { size_t n = 0; for (auto &e : ents) n += e.par.size(); P.reserve(24 * n + 80 * ents.size()); D.reserve(162 * ents.size() + 1); } int p = 0, d = 1; const int g = lines(G, fields(global), 72, [&, k = 0]() mutable { G += 'G'; right(G, ++k, 7); G += '\n'; });
    for (auto &e : ents) { const int first = p + 1; const Field type = (long long)e.t; const int n = lines(P, e.par, 64, [&] { right(P, d, 8); P += 'P'; right(P, ++p, 7); P += '\n'; }, &type);
      for (int k : {e.t, first, 0, 0, e.level, 0, e.m, 0}) right(D, k, 8); D += e.status + 'D'; right(D, d, 7); D += '\n';
      for (int k : {e.t, 0, e.color, n, e.form}) right(D, k, 8); D.append(16 + 8 - std::min<size_t>(8, e.label.size()), ' '); D += e.label; right(D, 0, 8); D += 'D'; right(D, d + 1, 7); D += '\n'; d += 2; }
    return py::make_tuple(G + D + P, g, d - 1, p); }
};

struct Part {                                                // curves and solids of one shape
  IgesText &s; Model &m; EdgeReport &rep; py::object looks; std::unordered_map<int, std::pair<int, bool>> curves;      // looks: function of io.py for tags with colours, layers or accents
  // pointer, and true if the curve runs against the edge
  std::pair<int, bool> curve(int e) {
    if (auto it = curves.find(e); it != curves.end()) return it->second; const OutCurve q = edge_curve(m, e); const Curve<double> &c = q.c; const Edge &d = m.E[e]; rep.add(e, q, d.len); const bool back = c.type != CT::Line && c.t1 < c.t0;
    const int id = c.type == CT::Line ? s.line(m.V[d.v0].x, m.V[d.v1].x, "00010000") : c.type == CT::Ellipse ? s.conic(c, std::min(c.t0, c.t1), std::max(c.t0, c.t1), d.v0 == d.v1) : s.spline(c.p, *c.k, c.cp, c.w, "00010000", false);      // arcs run counterclockwise
    return curves[e] = {id, back}; }
  // Unbounded analytic surface with its natural (outward) normal. n: that normal at the point, or the normal of the chart.
  int surface(int f, const Spot &at, V3 &n) {
    const Surf<double> d = surface_out(m, f); const char *const st = "00010000"; if (d.type == ST::Nurbs) { n = at.n; return s.surface(plain_net(d)); }
    auto P = [&](const V3 &p) { return Field((long long)s.point(p)); }; auto D = [&](const V3 &v) { return Field((long long)s.direction(v)); };
    if (d.type == ST::Plane) { n = cross(d.ex, d.ey); Field o = P(d.o), z = D(n), x = D(d.ex); return s.add(190, {o, z, x}, IgesText::use(st, 1)); }
    const V3 r = at.x - d.o; const double up = dot(r, d.ez); const V3 h = r - d.ez * up;
    if (d.type == ST::Sphere) { n = r; Field o = P(d.o), z = D(d.ez), x = D(d.ex); return s.add(196, {o, d.a, z, x}, IgesText::use(st, 1)); }
    if (d.type == ST::Torus) { n = r - unit(h) * d.a; Field o = P(d.o), z = D(d.ez), x = D(d.ex); return s.add(198, {o, z, d.a, d.b, x}, IgesText::use(st, 1)); }
    const bool tip = d.type == ST::Apex; const double b = tip ? std::tan(d.a) : d.b, R = tip ? up * b : d.a; const Field o = P(tip ? d.o + d.ez * up : d.o); const V3 e = unit(h);
    if (b == 0) { n = e; const Field z = D(d.ez), x = D(d.ex); return s.add(192, {o, z, R, x}, IgesText::use(st, 1)); }
    n = e - d.ez * b; const Field z = D(b > 0 ? d.ez : d.ez * -1.0), x = D(d.ex); return s.add(194, {o, z, R, std::atan(std::fabs(b)) * (180 / PI), x}, IgesText::use(st, 1)); }
  // names (406 form 15; also the label if it is short), colour (314) and levels (406 form 1) of a face
  More label(const std::vector<std::string> &tags) {
    More q; std::vector<std::string> names; std::vector<long long> on; py::object rgb = py::none(); bool plain = true; for (auto &t : tags) { plain = plain && !dressing(t); for (unsigned char c : t) plain = plain && c < 0x80; }
    if (plain && looks.is_none()) { for (auto &t : tags) if (!t.empty()) names.push_back(t); } else if (!tags.empty()) { const auto r = (looks.is_none() ? py::module_::import("structcad.iges_out").attr("_looks") : looks)(tags).cast<py::tuple>(); names = r[0].cast<std::vector<std::string>>(); rgb = r[1]; on = r[2].cast<std::vector<long long>>(); }
    for (auto &n : names) { q.props.push_back(s.add(406, {1LL, n}, IgesText::use("00010300", 15))); if (q.props.size() == 1 && n.size() <= 8) q.label = n; }
    if (!rgb.is_none()) q.color = -s.add(314, fields(rgb.cast<py::tuple>()), IgesText::use("00010200"));
    if (on.size() == 1) q.level = (int)on[0]; else if (!on.empty()) { Fields f{(long long)on.size()}; for (long long l : on) f.push_back(l); q.level = -s.add(406, std::move(f), IgesText::use("00010300", 1)); }
    return q; }
  // B-rep solid (186); vertices and edges are listed once for all of its shells
  int solid(const Solid &b) {
    const char *const st = "00010000"; std::vector<int> E, V; std::unordered_map<int, long long> ne, nv; for (auto &sh : b.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) if (ne.emplace(h.e, E.size() + 1).second) E.push_back(h.e);
    for (int e : E) for (int v : {m.E[e].v0, m.E[e].v1}) if (nv.emplace(v, V.size() + 1).second) V.push_back(v);
    Fields f{(long long)V.size()}; for (int v : V) for (int k = 0; k < 3; k++) f.push_back(m.V[v].x[k]); const long long lv = s.add(502, std::move(f), IgesText::use(st, 1));
    f = {(long long)E.size()}; for (int e : E) { const auto c = curve(e); const int a = m.E[e].v0, z = m.E[e].v1; for (long long k : {(long long)c.first, lv, nv[c.second ? z : a], lv, nv[c.second ? a : z]}) f.push_back(k); } const long long le = s.add(504, std::move(f), IgesText::use(st, 1));
    std::vector<int> out; for (auto &sh : b.shells) { Fields q{(long long)sh.size()};
      for (auto &u : sh) { const Spot at = inner_point(m, u.f); V3 n; Fields face{(long long)surface(u.f, at, n)}; const bool plus = u.sign > 0, same = dot(n, at.n * double(u.sign)) > 0; const auto &L = m.F[u.f].loops; face.push_back((long long)L.size()); face.push_back(1LL);      // same: the entity's normal is the outward one
        for (auto &l : L) { Fields r{(long long)l.size()}; for (size_t i = 0; i < l.size(); i++) { const HE h = l[plus == same ? i : l.size() - 1 - i]; for (long long k : {0LL, le, ne[h.e], (long long)((!h.rev == (plus == same)) != curves[h.e].second), 0LL}) r.push_back(k); } face.push_back((long long)s.add(508, std::move(r), IgesText::use(st, 1))); }
        More q1 = label(shown(m.F[u.f].tags)); q1.form = 1; q1.status = st; q.push_back((long long)s.add(510, std::move(face), q1)); q.push_back((long long)same); }
      out.push_back(s.add(514, std::move(q), IgesText::use(st, 1))); }
    f = {(long long)out[0], 1LL, (long long)out.size() - 1}; for (size_t i = 1; i < out.size(); i++) f.push_back((long long)out[i]), f.push_back(1LL); return s.add(186, std::move(f)); }
};
V3 v3(const std::array<double, 3> &a) { return V3(a[0], a[1], a[2]); }
}  // namespace
void bind_iges_write(py::module_ &mod) {
  using A3 = std::array<double, 3>;
  // Python: add(type, *fields, form, m, status, label, props, color, level)
  auto rows = [](const Points &x) { if (x.ndim() != 2 || x.shape(1) != 3) throw std::invalid_argument("points must have shape (n, 3)"); std::vector<V3> P; auto a = x.unchecked<2>(); for (py::ssize_t i = 0; i < x.shape(0); i++) P.emplace_back(a(i, 0), a(i, 1), a(i, 2)); return P; };
  py::class_<IgesText>(mod, "IgesText").def(py::init<>())
    .def("add", [](IgesText &s, int t, const py::args &par, int form, int m, const std::string &status, const std::string &label, const std::vector<int> &props, int color, int level) { More q; q.form = form; q.m = m; q.status = status.c_str(); q.label = label; q.props = props; q.color = color; q.level = level; return s.add(t, fields(par), q); },
         py::arg("type"), py::arg("form") = 0, py::arg("m") = 0, py::arg("status") = "00000000", py::arg("label") = "", py::arg("props") = std::vector<int>(), py::arg("color") = 0, py::arg("level") = 0)
    .def("frame", [](IgesText &s, const A3 &o, const A3 &x, const A3 &y) { return s.frame(v3(o), v3(x), v3(y)); })
    .def("line", [](IgesText &s, const A3 &a, const A3 &b, const std::string &use) { return s.line(v3(a), v3(b), use.c_str()); }, py::arg("a"), py::arg("b"), py::arg("use") = "00010000")
    .def("circle", [](IgesText &s, const A3 &o, const A3 &x, const A3 &y, double r) { Curve<double> c; c.type = CT::Ellipse; c.o = v3(o); c.ex = v3(x); c.ey = v3(y); c.a = c.b = r; return s.conic(c, 0, 2 * PI, true); })
    .def("flat_spline", [rows](IgesText &s, int p, const std::vector<double> &K, const Points &P) { return s.spline(p, K, rows(P), {}, "00010500", true); })      // curve in the parameters of a surface
    .def("nurbs_surface", [](IgesText &s, int p, const std::vector<double> &ku, int q, const std::vector<double> &kv, const Points &H, bool rational) { if (H.ndim() != 3 || H.shape(2) != 4 || p < 0 || q < 0 || (py::ssize_t)ku.size() != H.shape(0) + p + 1 || (py::ssize_t)kv.size() != H.shape(1) + q + 1) throw std::invalid_argument("IGES: numbers of knots and points do not fit"); return s.surface({p, q, (int)H.shape(0), (int)H.shape(1), ku, kv, std::vector<double>(H.data(), H.data() + H.size()), rational}); })
    .def("reversed", &IgesText::reversed).def("used_by_others", [](IgesText &s, int id) { s.at(id).status = "00010000"; }).def("sections", &IgesText::sections);
  // degrees, knots, homogeneous net and whether it is rational, of the surface of a face
  mod.def("plain_net", [](Model &m, int f) { m.F.at(f); const Net n = plain_net(surface_out(m, f)); py::array_t<double> H({n.nu, n.nv, 4}); std::copy(n.H.begin(), n.H.end(), H.mutable_data()); return py::make_tuple(n.pu, py::array_t<double>(n.ku.size(), n.ku.data()), n.pv, py::array_t<double>(n.kv.size(), n.kv.data()), H, n.rational); });
  py::class_<Part>(mod, "IgesPart").def(py::init([](IgesText &s, Model &m, EdgeReport &r, const py::object &looks) { return Part{s, m, r, looks, {}}; }), py::keep_alive<1, 2>(), py::keep_alive<1, 3>(), py::keep_alive<1, 4>())
    .def("curve", [](Part &p, int e) { p.m.E.at(e); return p.curve(e); }).def("solid", [](Part &p, const Body &b, int i) { return p.solid(b.solids.at(i)); })
    .def("label", [](Part &p, const std::vector<std::string> &tags) { const More q = p.label(tags); py::dict d; d["props"] = q.props; d["label"] = q.label; d["color"] = q.color; d["level"] = q.level; return d; });
}
}  // namespace sc
