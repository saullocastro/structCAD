#include "interp.hpp"
#include <set>
namespace sc {
static bool same(const V3 &a, const V3 &b, double t) { return norm(a - b) <= t; }
static E3 cvec(const V3 &a) { return E3(Expr(a.x), Expr(a.y), Expr(a.z)); }
static void invert(std::vector<std::vector<double>> a, std::vector<std::vector<double>> &b) {
  int n = (int)a.size(); b.assign(n, std::vector<double>(n, 0)); for (int i = 0; i < n; i++) b[i][i] = 1;
  for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (std::fabs(a[r][c]) > std::fabs(a[p][c])) p = r;
    if (std::fabs(a[p][c]) < 1e-14) throw std::runtime_error("singular interpolation system"); std::swap(a[p], a[c]); std::swap(b[p], b[c]); double q = 1 / a[c][c];
    for (int k = 0; k < n; k++) { a[c][k] *= q; b[c][k] *= q; }
    for (int r = 0; r < n; r++) if (r != c && a[r][c] != 0) { double f = a[r][c]; for (int k = 0; k < n; k++) { a[r][k] -= f * a[c][k]; b[r][k] -= f * b[c][k]; } } } }
E3 comb(const std::vector<double> &c, const std::vector<E3> &p) { return weighted(c, p); }
// knots by averaging and the inverse of the interpolation matrix, for few points and several uses; Interp solves without it
void interp_matrix(const std::vector<double> &u, int p, std::vector<double> &K, std::vector<std::vector<double>> &inv) {
  int N = (int)u.size(); K.assign(p + 1, 0.0);
  for (int j = 1; j < N - p; j++) { double s = 0; for (int i = j; i < j + p; i++) s += u[i]; K.push_back(s / p); }
  for (int i = 0; i <= p; i++) K.push_back(1.0);
  std::vector<std::vector<double>> A(N, std::vector<double>(N, 0));
  for (int i = 0; i < N; i++) { double B[16]; int s = find_span(K, p, N, u[i]); basis(K, p, s, u[i], B); for (int j = 0; j <= p; j++) A[i][s - p + j] = B[j]; }
  invert(A, inv); }
static std::vector<Expr> chord(const std::vector<E3> &p) { std::vector<Expr> u{Expr(0.0)}; for (size_t i = 1; i < p.size(); i++) u.push_back(u.back() + norm(p[i] - p[i - 1])); for (size_t i = 1; i + 1 < u.size(); i++) u[i] = u[i] / u.back(); u.back() = Expr(1.0); return u; }
std::vector<Expr> cvals(const std::vector<double> &u) { return std::vector<Expr>(u.begin(), u.end()); }
NC interp_nc(const std::vector<E3> &p, const std::vector<Expr> &u, const E3 *d0, const E3 *d1) { bool e = d0 && d1; NC r; r.p = e ? 3 : std::min<int>(3, (int)p.size() - 1); Interp q(u, r.p, e); r.k = q.K; r.cp = q(p, d0, d1); if (q.moving) r.T.assign(q.T.begin() + q.p, q.T.begin() + q.N + 1); return r; }
int nc_curve(Model &m, const NC &n) { Curve<Expr> c; c.type = CT::Nurbs; c.p = n.p; c.k = std::make_shared<std::vector<double>>(n.k); c.cp = n.cp; c.w = n.w; c.T = n.T; return m.add_curve(c); }

// ---------------------------------------------------------------- transformations
Xform xf_translate(const E3 &t) { Xform x; x.r[0] = E3(1, 0, 0); x.r[1] = E3(0, 1, 0); x.r[2] = E3(0, 0, 1); x.t = t; return x; }
static E3 direction(const E3 &d, const char *what) { if (!(norm(val(d)) > 0)) throw std::invalid_argument(std::string(what) + " must not be zero"); return unit(d); }
Xform xf_rotate(const E3 &p, const E3 &ax, const Expr &an) {
  E3 u = unit(ax); Expr c = cos(an), s = sin(an), k = Expr(1.0) - c; Xform x; x.r[0] = E3(c + u.x * u.x * k, u.x * u.y * k - u.z * s, u.x * u.z * k + u.y * s);
  x.r[1] = E3(u.y * u.x * k + u.z * s, c + u.y * u.y * k, u.y * u.z * k - u.x * s); x.r[2] = E3(u.z * u.x * k - u.y * s, u.z * u.y * k + u.x * s, c + u.z * u.z * k); x.t = p - x.vec(p); return x; }
Xform xf_mirror(const E3 &p, const E3 &n) { E3 u = direction(n, "the normal of the mirror plane"); Xform x; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) x.r[i][j] = Expr(i == j ? 1.0 : 0.0) - Expr(2.0) * u[i] * u[j]; x.t = p - x.vec(p); x.flip = true; return x; }
Xform xf_scale(const E3 &p, const Expr &a, const Expr &b, const Expr &c) { Xform x; x.r[0] = E3(a, 0, 0); x.r[1] = E3(0, b, 0); x.r[2] = E3(0, 0, c); x.t = p - x.vec(p); x.s = a;
  x.rigid = a.g == b.g && b.g == c.g && a.i == b.i && b.i == c.i && a.c == b.c && b.c == c.c; x.flip = (a.c < 0) != ((b.c < 0) != (c.c < 0));
  if (a.c == 0 || b.c == 0 || c.c == 0) throw std::invalid_argument("a scale factor is zero: the shape would lose a dimension"); if (x.rigid && a.c < 0) throw std::invalid_argument("scale factor must be positive"); return x; }

// A map of entities for shapes of any size: a primitive has a dozen, for which a list is quicker than a tree.
struct Few {
  std::vector<std::pair<int, int>> l; std::unordered_map<int, int> big;
  const int *find(int k) const { if (l.size() <= 24) { for (auto &q : l) if (q.first == k) return &q.second; return nullptr; } const auto it = big.find(k); return it == big.end() ? nullptr : &it->second; }
  int put(int k, int x) { if (l.size() <= 24) for (auto &q : l) if (q.first == k) return q.second = x; if (l.capacity() == 0) l.reserve(12); l.push_back({k, x}); if (l.size() == 25) for (auto &q : l) big[q.first] = q.second; if (l.size() > 25) { l.pop_back(); big[k] = x; } return x; }
};
struct Copier {                                               // copies topology through a transformation, sharing entities
  Model &m; const Xform &x; Few v, e, f, s, c; Copier(Model &m_, const Xform &x_) : m(m_), x(x_) {}
  int curve(int i) { if (const int *k = c.find(i)) return *k; Curve<Expr> q = m.curves[i];
    if (!x.rigid && q.type == CT::Ellipse) throw std::invalid_argument("different scale factors along the axes are not supported for circles and ellipses: scale the points of a spline instead, or use one factor");
    q.o = x.pt(q.o); q.ex = x.vec(q.ex); q.ey = x.vec(q.ey); if (q.type == CT::Ellipse && !is(x.s, 1)) { q.ex = q.ex / x.s; q.ey = q.ey / x.s; q.a = q.a * x.s; q.b = q.b * x.s; }
    for (auto &p : q.cp) p = x.pt(p);
    return c.put(i, m.add_curve(q)); }
  int surf(int i) { if (const int *k = s.find(i)) return *k; Surf<Expr> q = m.surfs[i]; bool pl = q.type == ST::Plane || (q.type == ST::Nurbs && !q.hasoff);
    if (!x.rigid && !pl) throw std::invalid_argument("different scale factors along the axes are supported for planes and spline surfaces only, not for cylinders, cones, spheres, tori and offsets: scale the profile before the extrusion or loft, or use one factor");
    q.o = x.pt(q.o); q.ex = x.vec(q.ex); q.ey = x.vec(q.ey); q.ez = x.vec(q.ez); if (!is(x.s, 1) && !pl) { q.ex = q.ex / x.s; q.ey = q.ey / x.s; q.ez = q.ez / x.s; if (q.type != ST::Apex) q.a = q.a * x.s; if (q.type == ST::Torus) q.b = q.b * x.s; q.off = q.off * x.s; }
    for (auto &p : q.cp) p = x.pt(p);
    if (x.flip && q.hasoff) q.off = -q.off;
    return s.put(i, m.add_surf(q)); }
  int vertex(int i) { if (const int *k = v.find(i)) return *k; Vertex q = m.V[i]; V3 X; for (int k = 0; k < 3; k++) X[k] = dot(val(x.r[k]), q.x) + x.t[k].c;
    if (q.pt >= 0) return v.put(i, m.add_vertex(x.pt(m.points[q.pt]))); q.x = X; for (int &k : q.curves) k = curve(k); for (int &k : q.surfs) k = surf(k); m.V.push_back(q); return v.put(i, (int)m.V.size() - 1); }
  int edge(int i) { if (const int *k = e.find(i)) return *k; Edge q = m.E[i]; int a = vertex(q.v0), b = vertex(q.v1), r;
    if (q.curve >= 0) r = m.add_edge(curve(q.curve), a, b, q.t0, q.t1);
    else { std::vector<V3> p; for (auto &y : q.poly) { V3 X; for (int k = 0; k < 3; k++) X[k] = dot(val(x.r[k]), y) + x.t[k].c; p.push_back(X); } r = m.add_isect(surf(q.s1), surf(q.s2), a, b, p); }
    m.E[r].tags = q.tags; return e.put(i, r); }
  int face(int i) { if (const int *k = f.find(i)) return *k; Face q = m.F[i]; q.surf = surf(q.surf); for (auto &l : q.loops) for (auto &h : l) h.e = edge(h.e); m.F.push_back(std::move(q)); return f.put(i, (int)m.F.size() - 1); }
};
Body mk_transform(Model &m, const Body &b, const Xform &x) {
  Copier c(m, x); Body r; int fl = x.flip ? -1 : 1; for (auto &s : b.solids) { Solid q; for (auto &sh : s.shells) { q.shells.emplace_back(); for (auto &u : sh) q.shells.back().push_back({c.face(u.f), u.sign * fl}); } r.solids.push_back(q); }
  for (int i : b.faces) r.faces.push_back(c.face(i));
  for (int i : b.edges) r.edges.push_back(c.edge(i));
  for (int i : b.verts) r.verts.push_back(c.vertex(i));
  return r; }

// ---------------------------------------------------------------- wires
Body mk_point(Model &m, const E3 &p) { Body b; b.verts.push_back(m.add_vertex(p)); return b; }
Body mk_polyline(Model &m, const std::vector<E3> &p, bool closed) {
  if (p.size() < 2) throw std::invalid_argument("polyline needs at least 2 points"); BBox bx; for (auto &q : p) bx.add(val(q)); const double same = 1e-12 * bx.diag();
  std::vector<int> v; for (auto &q : p) v.push_back(m.add_vertex(q)); Body b; for (size_t i = 0; i + 1 < v.size() + (closed ? 1 : 0); i++) { int a = v[i], c = v[(i + 1) % v.size()];
    if (norm(m.V[a].x - m.V[c].x) <= same) throw std::invalid_argument("polyline has two coincident consecutive points (points " + std::to_string(i + 1) + " and " + std::to_string((i + 1) % v.size() + 1) + ")"); b.edges.push_back(m.add_line(a, c)); }
  return b; }
Body mk_arc(Model &m, const E3 &c, const E3 &ex, const E3 &ey, const Expr &a, const Expr &b, const Expr &t0, const Expr &t1) {
  double D = t1.c - t0.c; if (std::fabs(D) < 1e-12 || std::fabs(D) > 2 * PI - 1e-9) throw std::invalid_argument("arc angle must be between 0 and 360 degrees (use circle for a full turn)");
  if (a.c <= 0 || b.c <= 0) throw std::invalid_argument("radius must be positive");
  int n = std::fabs(D) > PI + 1e-9 ? 2 : 1; Body r; int pv = -1; 
  for (int i = 0; i <= n; i++) { Expr t = i == n ? t1 : t0 + (t1 - t0) * Expr(double(i) / n); int v = m.add_vertex(c + ex * (a * cos(t)) + ey * (b * sin(t)));
    if (i) { Curve<Expr> k; k.type = CT::Ellipse; k.o = c; k.ex = ex; k.ey = ey; k.a = a; k.b = b; double q0 = t0.c + D * (i - 1) / n, q1 = t0.c + D * i / n; k.t0 = std::min(q0, q1); k.t1 = std::max(q0, q1); r.edges.push_back(m.add_edge(m.add_curve(k), pv, v, q0, q1)); }
    pv = v; }
  return r; }
Body mk_ellipse(Model &m, const E3 &c, const E3 &ex, const E3 &ey, const Expr &a, const Expr &b) {
  if (a.c <= 0 || b.c <= 0) throw std::invalid_argument("radius must be positive");
  int v[2] = {m.add_vertex(c + ex * a), m.add_vertex(c - ex * a)}; Body r; for (int i = 0; i < 2; i++) { Curve<Expr> k; k.type = CT::Ellipse; k.o = c; k.ex = ex; k.ey = ey; k.a = a; k.b = b; k.t0 = i * PI; k.t1 = (i + 1) * PI; r.edges.push_back(m.add_edge(m.add_curve(k), v[i], v[1 - i], k.t0, k.t1)); }
  return r; }
// One end derivative: the other end is free, without second derivative.
static NC half_free(const std::vector<E3> &p, const std::vector<Expr> &u, const E3 *d0, const E3 *d1) {
  const Across a(u, false, d0, d1); NC r; r.p = 3; r.cp = a(p, d0, d1); bool moving = false; for (auto &q : u) moving |= !q.isconst(); if (moving) r.T = u;
  r.k.assign(4, 0.0); for (size_t i = 1; i + 1 < u.size(); i++) for (int j = 0; j < 3; j++) r.k.push_back(u[i].c); for (int i = 0; i < 4; i++) r.k.push_back(1.0); return r; }
Body mk_spline(Model &m, const std::vector<E3> &p, bool closed, const E3 *d0, const E3 *d1) {
  { BBox bx; for (auto &q : p) bx.add(val(q)); for (size_t i = 0; i + (closed ? 0 : 1) < p.size(); i++) if (norm(val(p[i]) - val(p[(i + 1) % p.size()])) <= 1e-12 * bx.diag()) throw std::invalid_argument("spline has two coincident consecutive points (points " + std::to_string(i + 1) + " and " + std::to_string((i + 1) % p.size() + 1) + (closed && i + 1 == p.size() ? "; do not repeat the first point of a closed spline)" : ")")); }
  if (!closed && p.size() > 1 && !d0 != !d1) { Body b; b.edges.push_back(m.add_edge(nc_curve(m, half_free(p, chord(p), d0, d1)), m.add_vertex(p.front()), m.add_vertex(p.back()), 0, 1)); return b; }
  Body b; if (!closed) { if (p.size() < 2) throw std::invalid_argument("spline needs at least 2 points"); b.edges.push_back(m.add_edge(nc_curve(m, interp_nc(p, chord(p), d0, d1)), m.add_vertex(p.front()), m.add_vertex(p.back()), 0, 1)); return b; }
  int n = (int)p.size(), h = n / 2; if (n < 4) throw std::invalid_argument("closed spline needs at least 4 points"); int v[2] = {m.add_vertex(p[0]), m.add_vertex(p[h])};
  // The cubic spline through all points in one system, C2 at every point: periodic, or with the given derivatives at the first point. Its slopes at the joints fix the same curve on each half.
  std::vector<E3> q = p; q.push_back(p[0]); const std::vector<Expr> u = chord(q); if (!d0) d0 = d1; if (!d1) d1 = d0; const Across a(u, !d0, d0, d1); const std::vector<E3> c = a(q, d0, d1);
  auto slope = [&](int i, int side) { const int j = side ? i - 1 : i; return (side ? c[3 * i] - c[3 * i - 1] : c[3 * i + 1] - c[3 * i]) * (Expr(3.0) / a.h[j]); };
  for (int k = 0; k < 2; k++) { const int i0 = k ? h : 0, i1 = k ? n : h; const Expr L = u[i1] - u[i0]; const std::vector<E3> r(q.begin() + i0, q.begin() + i1 + 1); const E3 s0 = slope(i0, 0) * L, s1 = slope(i1, 1) * L;
    b.edges.push_back(m.add_edge(nc_curve(m, interp_nc(r, chord(r), &s0, &s1)), v[k], v[1 - k], 0, 1)); }
  return b; }
// Knots of a clamped spline of degree p with n control points, mapped to [0, 1]
static void check_knots(std::vector<double> &K, int p, int n, const std::string &what) {
  if (p < 1 || p > 12) throw std::invalid_argument(what + ": the degree must be from 1 to 12, here " + std::to_string(p)); if (n < p + 1) throw std::invalid_argument(what + ": degree " + std::to_string(p) + " needs at least " + std::to_string(p + 1) + " control points, here " + std::to_string(n));
  if ((int)K.size() != n + p + 1) throw std::invalid_argument(what + ": the knot vector must have n + degree + 1 = " + std::to_string(n + p + 1) + " entries, here " + std::to_string(K.size())); for (double k : K) if (!std::isfinite(k)) throw std::invalid_argument(what + ": a knot is not finite"); if (!std::is_sorted(K.begin(), K.end())) throw std::invalid_argument(what + ": the knot vector must be sorted");
  for (int i = 0; i <= p; i++) if (K[i] != K[0] || K[n + i] != K[n]) throw std::invalid_argument(what + ": the knot vector must be clamped, with the first and the last knot repeated degree + 1 times"); const double a = K[0], L = K[n] - a; if (!(L > 0)) throw std::invalid_argument(what + ": all knots are equal");
  for (int i = p + 1; i < n; i++) if (K[i] == K[i + p] && K[i] < K[n]) throw std::invalid_argument(what + ": an inner knot is repeated more than degree times: the spline would be torn"); for (auto &k : K) k = (k - a) / L; }
static void check_spread(const std::vector<E3> &p, const std::string &what) { for (auto &q : p) if (norm(val(q) - val(p[0])) > 0) return; throw std::invalid_argument(what + ": all control points coincide"); }
static void check_weights(const std::vector<Expr> &w, size_t n, const std::string &what) {
  if (!w.empty() && w.size() != n) throw std::invalid_argument(what + ": one weight per control point is needed: " + std::to_string(n) + ", here " + std::to_string(w.size())); for (auto &q : w) if (!(q.c > 0)) throw std::invalid_argument(what + ": weights must be positive, here " + std::to_string(q.c)); }
Body mk_bspline(Model &m, const std::vector<E3> &cp, int p, std::vector<double> K, std::vector<Expr> w) {
  int n = (int)cp.size(); if (K.empty() && p > 0 && n > p) { K.assign(p + 1, 0.0); for (int i = 1; i < n - p; i++) K.push_back(double(i) / (n - p)); for (int i = 0; i <= p; i++) K.push_back(1.0); }
  check_knots(K, p, n, "bspline"); check_weights(w, cp.size(), "bspline"); check_spread(cp, "bspline"); NC c{p, K, cp, w}; Body b; b.edges.push_back(m.add_edge(nc_curve(m, c), m.add_vertex(cp.front()), m.add_vertex(cp.back()), 0, 1)); return b; }
Body mk_wire(Model &m, const std::vector<Body> &parts, double tol) {
  std::map<int, int> rep; std::vector<int> all; Body r; auto get = [&](int v) { auto it = rep.find(v); if (it != rep.end()) return it->second; for (int q : all) if (same(m.V[q].x, m.V[v].x, tol)) return rep[v] = q; all.push_back(v); return rep[v] = v; };
  for (auto &b : parts) for (int e : b.edges) { Edge q = m.E[e]; q.v0 = get(q.v0); q.v1 = get(q.v1);
    if (q.v0 == q.v1 && q.curve >= 0) {   // one curve that ends where it starts, with or without a corner: every edge has two different ends
      const double t = 0.5 * (q.t0 + q.t1); const E3 x = m.curves[q.curve].eval(Expr(t)); const int v = m.add_vertex(x);
      for (int k = 0; k < 2; k++) { const int h = k ? m.add_edge(q.curve, v, q.v0, t, q.t1) : m.add_edge(q.curve, q.v0, v, q.t0, t); m.E[h].tags = q.tags; r.edges.push_back(h); } continue; }
    m.E.push_back(q); r.edges.push_back((int)m.E.size() - 1); } return r; }
std::vector<int> order_wire(const Model &m, const std::vector<int> &ed, std::vector<bool> &rev, bool &closed) {
  std::map<int, std::vector<int>> at; for (int e : ed) { at[m.E[e].v0].push_back(e); at[m.E[e].v1].push_back(e); } int st = m.E[ed[0]].v0; bool first0 = true;
  for (auto &q : at) if (q.second.size() > 2) throw std::invalid_argument("the wire branches: " + std::to_string(q.second.size()) + " edges meet at " + where(val(m.V[q.first].x)) + ", where a wire has two (a connecting line may start at the wrong end)");
  for (int e : ed) if (at[m.E[e].v0].size() == 1) { st = m.E[e].v0; first0 = false; break; }
  if (first0) for (auto &q : at) if (q.second.size() == 1) { st = q.first; first0 = false; break; }
  std::vector<int> r; std::set<int> used; rev.clear(); int v = st; while (true) { int nx = -1; for (int e : at[v]) if (!used.count(e) && (nx < 0 || (r.empty() && m.E[e].v0 == v))) nx = e; if (nx < 0) break; used.insert(nx); bool rv = m.E[nx].v0 != v; r.push_back(nx); rev.push_back(rv); v = rv ? m.E[nx].v0 : m.E[nx].v1; }
  closed = v == st; if (r.size() != ed.size()) throw std::invalid_argument("edges do not form one connected wire"); return r; }
static std::vector<HE> wire_loop(const Model &m, const Body &b) { std::vector<bool> rv; bool cl; auto o = order_wire(m, b.edges, rv, cl); if (!cl) throw std::invalid_argument("wire is not closed"); std::vector<HE> l; for (size_t i = 0; i < o.size(); i++) l.push_back({o[i], (bool)rv[i]}); return l; }
int plane_of(Model &m, const std::vector<int> &ed, double &err) {   // plane through three well-spread points of the edges
  std::vector<std::pair<int, double>> q; std::vector<V3> P; for (int e : ed) for (double f : {0.0, 0.5}) { if (f > 0 && m.E[e].sag == 0) continue; q.push_back({e, f}); P.push_back(m.epoint(e, f)); q.push_back({e, 1.0}); P.push_back(m.epoint(e, 1)); }
  size_t b = 0, c = 0; double d = -1; for (size_t i = 0; i < P.size(); i++) if (norm(P[i] - P[0]) > d * (1 + 1e-9)) { d = norm(P[i] - P[0]); b = i; } 
  d = -1; for (size_t i = 0; i < P.size(); i++) { double z = norm(cross(P[i] - P[0], P[b] - P[0])); if (z > d * (1 + 1e-9)) { d = z; c = i; } }
  auto ex = [&](size_t i) { return q[i].second == 0 ? m.vexpr(m.E[q[i].first].v0) : q[i].second == 1 ? m.vexpr(m.E[q[i].first].v1) : m.eexpr(q[i].first, 0.5); };
  E3 A = ex(0), u = unit(ex(b) - A), w = ex(c) - A; Surf<Expr> s; s.type = ST::Plane; s.o = A; s.ex = u; s.ey = unit(w - u * dot(w, u)); s.ez = cross(s.ex, s.ey);
  V3 n = unit(cross(val(s.ex), val(s.ey))); err = 0; for (int e : ed) for (auto &x : m.E[e].poly) err = std::max(err, std::fabs(dot(x - P[0], n)));
  // keep the normal in the positive sense of its largest component, so that directions are predictable
  int k = std::fabs(n.z) > 0.9 ? 2 : std::fabs(n.y) > 0.9 ? 1 : 0; if (n[k] < 0) { s.ey = -s.ey; s.ez = -s.ez; }
  return m.add_surf(s); }
double span_of(const Model &m, const std::vector<int> &ed) { BBox b; for (int e : ed) b.add(m.E[e].box); return b.diag(); }
Body mk_face(Model &m, const std::vector<Body> &w, bool check) {
  if (w.empty()) throw std::invalid_argument("face needs a wire"); 
  std::vector<std::vector<HE>> L; std::vector<int> all; for (auto &b : w) { L.push_back(wire_loop(m, b)); all.insert(all.end(), b.edges.begin(), b.edges.end()); }
  double err; int s = plane_of(m, w[0].edges, err); if (check && err <= 1e-6 * span_of(m, w[0].edges)) check_loops(m, s, L); if (err > 1e-6 * span_of(m, w[0].edges)) throw std::invalid_argument("the wire is not planar: Model.fill() and Model.loft() make curved faces"); Body b; b.faces.push_back(m.add_face(s, L)); return b; }

// ---------------------------------------------------------------- NURBS tools
// Angle of a point of an ellipse, near t. Measured from t: an atan2 at +-pi would change its branch with the rounding of the next evaluation.
Expr angle_on(const Curve<Expr> &c, const E3 &X, double t) { const E3 q = X - c.o; const Expr x = dot(q, c.ex) / c.a, y = dot(q, c.ey) / c.b, C(std::cos(t)), S(std::sin(t)); return Expr(t) + atan2(y * C - x * S, x * C + y * S); }
// The stored curve has the knots of today. Where they move with the design, its place t today is this parameter of the moving curve: the same share of its span
static Expr with_knots(const Curve<Expr> &c, const Expr &t) {
  if (c.T.empty() || t.c <= 0 || t.c >= 1) return t; size_t k = 0; while (k + 2 < c.T.size() && c.T[k + 1].c <= t.c) k++; const Expr a(c.T[k].c), b(c.T[k + 1].c); return c.T[k] + (c.T[k + 1] - c.T[k]) * ((t - a) / (b - a)); }
NC nurbs_of_edge(Model &m, int ei) {
  const Edge e = m.E[ei]; NC r; if (e.curve >= 0) { const Curve<Expr> c = m.curves[e.curve];
    if (c.type == CT::Line) { r.p = 1; r.k = {0, 0, 1, 1}; r.cp = {m.vexpr(e.v0), m.vexpr(e.v1)}; return r; }
    if (c.type == CT::Ellipse) {
      Expr t0 = angle_on(c, m.vexpr(e.v0), e.t0), t1 = angle_on(c, m.vexpr(e.v1), e.t1); int n = std::max(1, (int)std::ceil(std::fabs(e.t1 - e.t0) / (PI / 2) - 1e-9)); Expr h = (t1 - t0) / Expr(2.0 * n), ch = cos(h); r.p = 2; r.k = {0, 0, 0};
      for (int i = 0; i <= 2 * n; i++) { Expr t = t0 + h * Expr((double)i), q = i % 2 ? Expr(1.0) / ch : Expr(1.0); r.cp.push_back(i == 0 ? m.vexpr(e.v0) : i == 2 * n ? m.vexpr(e.v1) : c.o + c.ex * (c.a * cos(t) * q) + c.ey * (c.b * sin(t) * q)); r.w.push_back(i % 2 ? ch : Expr(1.0)); }
      for (int i = 1; i < n; i++) { r.k.push_back(double(i) / n); r.k.push_back(double(i) / n); } for (int i = 0; i < 3; i++) r.k.push_back(1); return r; }
    double lo = (*c.k)[c.p], hi = (*c.k)[c.cp.size()]; if (std::fabs(std::min(e.t0, e.t1) - lo) < 1e-12 && std::fabs(std::max(e.t0, e.t1) - hi) < 1e-12) { r.p = c.p; r.k = *c.k; r.cp = c.cp; r.w = c.w; r.T = c.T;
      if (e.t0 > e.t1) { std::reverse(r.cp.begin(), r.cp.end()); std::reverse(r.w.begin(), r.w.end()); std::reverse(r.k.begin(), r.k.end()); for (auto &k : r.k) k = 1 - k; std::reverse(r.T.begin(), r.T.end()); for (auto &t : r.T) t = Expr(1.0) - t; } return r; } }
  // a part of a spline: cut exactly. The place of an end on the curve moves with its vertex: one step of Newton in expressions gives its derivatives
  if (e.curve >= 0) { const Curve<Expr> c = m.curves[e.curve]; const auto &K = *c.k; const size_t z = K.size() - 1; if (K[0] == 0 && K[c.p] == 0 && K[z] == 1 && K[z - c.p] == 1) {
      auto end = [&](int v, double t) { const E3 d = c.d1(Expr(t)); const Expr s = dot(m.vexpr(v) - c.eval(Expr(t)), d) / dot(d, d); return with_knots(c, s.isconst() || std::fabs(t) < 1e-12 || std::fabs(t - 1) < 1e-12 || vanishes(m, {s}, 1) ? Expr(t) : Expr(t) + s); };
      const bool back = e.t0 > e.t1; const Expr a = end(e.v0, e.t0), b = end(e.v1, e.t1); r = back ? nc_cut({c.p, K, c.cp, c.w, c.T}, b, a) : nc_cut({c.p, K, c.cp, c.w, c.T}, a, b); if (back) nc_reverse(r); r.cp.front() = m.vexpr(e.v0); r.cp.back() = m.vexpr(e.v1); return r; } }
  // an intersection curve: a spline through its points, twice as many until it is within 1e-9 of the length between them
  for (int n = std::max(8, 2 * (int)e.poly.size());; n *= 2) { std::vector<E3> x, p; std::vector<double> u; for (int i = 0; i <= n; i++) { u.push_back(double(i) / n); x.push_back(cvec(m.epoint(ei, u.back()))); }
    const NC q = interp_nc(x, cvals(u), nullptr, nullptr); Curve<double> c; c.type = CT::Nurbs; c.p = q.p; c.k = std::make_shared<std::vector<double>>(q.k); for (auto &y : q.cp) c.cp.push_back(val(y));
    double worst = 0; for (int i = 0; i < n; i++) for (double f : {0.25, 0.5}) worst = std::max(worst, norm(c.eval<double>((i + f) / n) - m.epoint(ei, (i + f) / n)));
    if (worst > 1e-9 * e.len) { if (n < 1000) continue; if (worst > 1e-7 * e.len) { const V3 y = m.epoint(ei, 0.5); char t[200]; std::snprintf(t, sizeof t, "the edge at (%.6g, %.6g, %.6g) cannot be followed by a spline: the error is %.2g", y.x, y.y, y.z, worst); throw std::invalid_argument(t); } }
    for (int i = 0; i <= n; i++) p.push_back(i == 0 ? m.vexpr(e.v0) : i == n ? m.vexpr(e.v1) : m.eexpr(ei, u[i])); return interp_nc(p, cvals(u), nullptr, nullptr); } }
void nc_reverse(NC &c) { std::reverse(c.cp.begin(), c.cp.end()); std::reverse(c.w.begin(), c.w.end()); std::reverse(c.k.begin(), c.k.end()); for (auto &k : c.k) k = 1 - k; std::reverse(c.T.begin(), c.T.end()); for (auto &t : c.T) t = Expr(1.0) - t; }
using H4 = std::pair<E3, Expr>;
static std::vector<H4> homog(const NC &c) { std::vector<H4> r; for (size_t i = 0; i < c.cp.size(); i++) { Expr w = c.w.empty() ? Expr(1.0) : c.w[i]; r.push_back({c.w.empty() ? c.cp[i] : c.cp[i] * w, w}); } return r; }
void insert_knot(NC &c, double u) { auto h = homog(c); int n = (int)h.size(), s = find_span(c.k, c.p, n, u); std::vector<H4> q; for (int i = 0; i <= n; i++) { if (i <= s - c.p) q.push_back(h[i]); else if (i > s) q.push_back(h[i - 1]); else { double a = (u - c.k[i]) / (c.k[i + c.p] - c.k[i]); q.push_back({h[i - 1].first * Expr(1 - a) + h[i].first * Expr(a), h[i - 1].second * Expr(1 - a) + h[i].second * Expr(a)}); } }
  c.k.insert(c.k.begin() + s + 1, u); bool rat = !c.w.empty(); c.cp.clear(); c.w.clear(); for (auto &z : q) { c.cp.push_back(rat ? z.first / z.second : z.first); if (rat) c.w.push_back(z.second); } }
void to_bezier(NC &c) { std::map<double, int> mu; for (double k : c.k) mu[k]++; for (auto &q : mu) if (q.first > 0 && q.first < 1) for (int i = q.second; i < c.p; i++) insert_knot(c, q.first); }
void elevate(NC &c) { to_bezier(c); auto h = homog(c); int ns = ((int)h.size() - 1) / c.p, p = c.p; std::vector<H4> q{h[0]}; std::vector<double> br; for (double k : c.k) if (br.empty() || k != br.back()) br.push_back(k);
  for (int s = 0; s < ns; s++) for (int i = 1; i <= p + 1; i++) { double a = double(i) / (p + 1); H4 z = i == p + 1 ? h[s * p + p] : H4{h[s * p + i - 1].first * Expr(a) + h[s * p + i].first * Expr(1 - a), h[s * p + i - 1].second * Expr(a) + h[s * p + i].second * Expr(1 - a)}; q.push_back(z); }
  bool rat = !c.w.empty(); c.p++; c.k.assign(c.p + 1, 0.0); for (size_t i = 1; i + 1 < br.size(); i++) for (int j = 0; j < c.p; j++) c.k.push_back(br[i]); for (int i = 0; i <= c.p; i++) c.k.push_back(1.0); c.cp.clear(); c.w.clear(); for (auto &z : q) { c.cp.push_back(rat ? z.first / z.second : z.first); if (rat) c.w.push_back(z.second); } }
// The part from a to b as a curve on [0,1], by blossoms: a and b may move with the design.
NC nc_cut(NC c, const Expr &a, const Expr &b) {
  to_bezier(c); std::vector<Expr> B = c.T; if (B.empty()) for (double k : c.k) if (B.empty() || k != B.back().c) B.push_back(Expr(k)); const auto h = homog(c); const int p = c.p; std::vector<Expr> U{a}; for (auto &x : B) if (x.c > a.c + 1e-12 && x.c < b.c - 1e-12) U.push_back(x); U.push_back(b);
  NC q; q.p = p; std::vector<H4> r; for (size_t i = 0; i + 1 < U.size(); i++) { size_t k = 0; const double mid = 0.5 * (U[i].c + U[i + 1].c); while (k + 2 < B.size() && B[k + 1].c < mid) k++; const Expr L = B[k + 1] - B[k], s0 = (U[i] - B[k]) / L, s1 = (U[i + 1] - B[k]) / L;
    for (int j = i ? 1 : 0; j <= p; j++) { std::vector<H4> z(h.begin() + k * p, h.begin() + (k + 1) * p + 1); for (int l = 1; l <= p; l++) { const Expr &f = l <= j ? s1 : s0, e = Expr(1.0) - f; for (int m = 0; m + l <= p; m++) z[m] = {z[m].first * e + z[m + 1].first * f, z[m].second * e + z[m + 1].second * f}; } r.push_back(z[0]); } }
  for (auto &x : U) q.T.push_back((x - a) / (b - a)); q.T.front() = Expr(0.0); q.T.back() = Expr(1.0); q.k.assign(p + 1, 0.0); for (size_t i = 1; i + 1 < U.size(); i++) for (int j = 0; j < p; j++) q.k.push_back(q.T[i].c); for (int i = 0; i <= p; i++) q.k.push_back(1.0);
  for (auto &z : r) { q.cp.push_back(c.w.empty() ? z.first : z.first / z.second); if (!c.w.empty()) q.w.push_back(z.second); } return q; }
// The place at a share x of the parameter range as a rebuild finds it. Model::eexpr keeps the knots of today: with moving ones its derivative has another part along the curve
E3 nc_at(NC c, const Expr &x) { return x.isconst() && x.c >= 1 ? c.cp.back() : nc_cut(std::move(c), Expr(0.0), x).cp.back(); }
bool moving_knots(const Model &m, int e) { const int c = m.E[e].curve; return c >= 0 && !m.curves[c].T.empty(); }
E3 edge_place(Model &m, int e, double f) { return moving_knots(m, e) ? nc_at(nurbs_of_edge(m, e), Expr(f)) : m.eexpr(e, f); }
// Common parametrisation of curves of which some have moving breakpoints. Points with the same parameter are joined by the loft, so
// the breakpoints belong to its shape: every curve is cut at the breakpoints of all, by blossoms with the breakpoints as expressions.
static void compatible_moving(std::vector<NC> &c) {
  int p = 0; bool rat = false; for (auto &q : c) p = std::max(p, q.p), rat |= !q.w.empty(); std::vector<std::vector<Expr>> B; std::vector<Expr> U;
  for (auto &q : c) { to_bezier(q); while (q.p < p) elevate(q); std::vector<Expr> b = q.T; if (b.empty()) for (double k : q.k) if (b.empty() || k != b.back().c) b.push_back(Expr(k)); b.front() = Expr(0.0); b.back() = Expr(1.0); B.push_back(b); for (auto &x : b) { bool has = false; for (auto &y : U) has |= std::fabs(x.c - y.c) < 1e-9; if (!has) U.push_back(x); } }
  std::sort(U.begin(), U.end(), [](const Expr &a, const Expr &b) { return a.c < b.c; }); std::vector<double> K(p + 1, 0.0); for (size_t i = 1; i + 1 < U.size(); i++) for (int j = 0; j < p; j++) K.push_back(U[i].c); for (int i = 0; i <= p; i++) K.push_back(1.0);
  for (size_t n = 0; n < c.size(); n++) { NC &q = c[n]; const auto &b = B[n]; const auto h = homog(q); std::vector<H4> r{h.front()};
    for (size_t i = 0; i + 1 < U.size(); i++) { size_t k = 0; const double mid = 0.5 * (U[i].c + U[i + 1].c); while (k + 2 < b.size() && b[k + 1].c < mid) k++;
      auto part = [&](const Expr &x) { if (x.g == b[k].g && x.i == b[k].i && x.c == b[k].c) return Expr(0.0); if (x.g == b[k + 1].g && x.i == b[k + 1].i && x.c == b[k + 1].c) return Expr(1.0); return (x - b[k]) / (b[k + 1] - b[k]); }; const Expr s0 = part(U[i]), s1 = part(U[i + 1]);
      for (int j = 1; j <= p; j++) { std::vector<H4> z(h.begin() + k * p, h.begin() + (k + 1) * p + 1); for (int l = 1; l <= p; l++) { const Expr &f = l <= j ? s1 : s0, e = Expr(1.0) - f; for (int m = 0; m + l <= p; m++) z[m] = {z[m].first * e + z[m + 1].first * f, z[m].second * e + z[m + 1].second * f}; } r.push_back(z[0]); } }
    r.back() = h.back(); q.k = K; q.T = U; q.cp.clear(); q.w.clear(); for (auto &z : r) { q.cp.push_back(rat ? z.first / z.second : z.first); if (rat) q.w.push_back(z.second); } } }
void compatible(std::vector<NC> &c) {
  for (auto &q : c) if (!q.T.empty()) { compatible_moving(c); return; }
  int p = 0; bool rat = false, eq = true; for (auto &q : c) { p = std::max(p, q.p); rat |= !q.w.empty(); eq &= q.p == c[0].p && q.k == c[0].k; }
  if (!eq) { for (auto &q : c) while (q.p < p) elevate(q); std::map<double, int> mu; auto key = [](double k) { return std::round(k * 1e12) / 1e12; }; for (auto &q : c) { for (auto &k : q.k) k = key(k); std::map<double, int> z; for (double k : q.k) z[k]++; for (auto &y : z) mu[y.first] = std::max(mu[y.first], y.second); }
    for (auto &q : c) { std::map<double, int> z; for (double k : q.k) z[k]++; for (auto &y : mu) for (int i = z[y.first]; i < y.second; i++) insert_knot(q, y.first); } }
  if (rat) for (auto &q : c) if (q.w.empty()) q.w.assign(q.cp.size(), Expr(1.0)); }
Surf<Expr> skin(std::vector<NC> c, bool ruled, const std::vector<Expr> &vpar) {      // u along the curves, v across
  compatible(c); int n = (int)c.size(), nu = (int)c[0].cp.size(); bool rat = !c[0].w.empty(); Surf<Expr> s; s.type = ST::Nurbs; s.pu = c[0].p; s.nu = nu; s.nv = n; s.ku = std::make_shared<std::vector<double>>(c[0].k); std::unique_ptr<Interp> ip;
  if (ruled || n == 2) { s.pv = 1; std::vector<double> kv{0}; for (auto &v : vpar) kv.push_back(v.c); kv.push_back(1); s.kv = std::make_shared<std::vector<double>>(kv); } else { s.pv = std::min(3, n - 1); ip.reset(new Interp(vpar, s.pv, false)); s.kv = std::make_shared<std::vector<double>>(ip->K); s.nv = (int)ip->K.size() - s.pv - 1; }
  for (int i = 0; i < nu; i++) { std::vector<E3> h, hw; for (auto &q : c) { h.push_back(rat ? q.cp[i] * q.w[i] : q.cp[i]); hw.push_back(E3(rat ? q.w[i] : Expr(1.0), Expr(0.0), Expr(0.0))); } std::vector<E3> a = ip ? (*ip)(h) : h, b = ip && rat ? (*ip)(hw) : hw;
    for (int j = 0; j < s.nv; j++) { if (j == 0 || j == s.nv - 1) { const NC &q = c[j ? n - 1 : 0]; s.cp.push_back(q.cp[i]); if (rat) s.w.push_back(q.w[i]); } else if (rat) { s.cp.push_back(a[j] / b[j].x); s.w.push_back(b[j].x); } else s.cp.push_back(a[j]); } }
  return s; }
Body mk_nurbs_face(Model &m, int pu, int pv, int nu, int nv, std::vector<double> ku, std::vector<double> kv, const std::vector<E3> &cp, const std::vector<Expr> &w) {
  if (nu < 1 || nv < 1 || cp.size() != (size_t)nu * (size_t)nv) throw std::invalid_argument("nurbs_face: the control points must form a grid: rows of equal length"); check_knots(ku, pu, nu, "nurbs_face, first direction"); check_knots(kv, pv, nv, "nurbs_face, second direction"); check_weights(w, cp.size(), "nurbs_face"); check_spread(cp, "nurbs_face"); Surf<Expr> s; s.type = ST::Nurbs; s.pu = pu; s.pv = pv; s.nu = nu; s.nv = nv; s.cp = cp; s.w = w;
  s.ku = std::make_shared<std::vector<double>>(ku); s.kv = std::make_shared<std::vector<double>>(kv);
  // a face needs an outline of four sides with four corners: a closed grid or one that runs together in a point would give a shape that nothing can use
  { BBox bb; for (auto &x : cp) bb.add(val(x)); const V3 c[4] = {val(cp[0]), val(cp[(nu - 1) * nv]), val(cp[nu * nv - 1]), val(cp[nv - 1])}; const double tol = 1e-9 * bb.diag(); for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) if (norm(c[i] - c[j]) <= tol) {
      const bool u = i + j == 1 || i + j == 5, next = u || (i + j) % 4 == 3; const int fix = u ? (i ? nv - 1 : 0) : (i ? nu - 1 : 0); bool point = next, shut = next; char t[96]; std::snprintf(t, sizeof t, "(%.6g, %.6g, %.6g)", c[i].x, c[i].y, c[i].z);
      if (next) { for (int k = 0; k < (u ? nu : nv); k++) point = point && norm(val(cp[u ? k * nv + fix : fix * nv + k]) - c[i]) <= tol; for (int k = 0; k < (u ? nv : nu); k++) shut = shut && norm(val(cp[u ? k : k * nv]) - val(cp[u ? (nu - 1) * nv + k : k * nv + nv - 1])) <= tol; }
      throw std::invalid_argument(point ? "one side of the grid is a single point, " + std::string(t) + ", so the surface has no four sides: use loft() to a point, revolve() or fill()" : shut ? std::string(u ? "the first and the last row" : "the first and the last column") + " of the grid are the same, so the surface closes at " + t + " and has no outline: use loft() through closed curves with solid=False, or make two halves that share their border points and join them with fuse()"
        : "two corners of the grid lie at the same place, " + std::string(t) + ": divide the grid there"); } }
  auto iso = [&](bool u, int fix) { NC c; c.p = u ? pu : pv; c.k = u ? ku : kv; for (int i = 0; i < (u ? nu : nv); i++) { int id = u ? i * nv + fix : fix * nv + i; c.cp.push_back(cp[id]); if (!w.empty()) c.w.push_back(w[id]); } return c; };
  int v[4] = {m.add_vertex(cp[0]), m.add_vertex(cp[(nu - 1) * nv]), m.add_vertex(cp[nu * nv - 1]), m.add_vertex(cp[nv - 1])}; auto E = [&](const NC &c, int a, int b) { return m.add_edge(nc_curve(m, c), a, b, 0, 1); };
  int e0 = E(iso(true, 0), v[0], v[1]), e1 = E(iso(false, nu - 1), v[1], v[2]), e2 = E(iso(true, nv - 1), v[3], v[2]), e3 = E(iso(false, 0), v[0], v[3]); Body b; b.faces.push_back(m.add_face(m.add_surf(s), {{{e0, false}, {e1, false}, {e2, true}, {e3, true}}})); return b; }

// ---------------------------------------------------------------- solids from faces
// Orientation of a closed shell from a line through it: at the first and at the last crossing the outward normal points away from the shell. The crossings are
// Newton solutions on the exact surfaces, so walls thinner than the error of the facets do not matter. A line is given
// up where it comes close to a facet at a small angle, since crossings can be missed there. How close is estimated from the middles of the sides, so two lines have
// to agree; a sheet missed at one end of a line contradicts the other end. 1 if the signs give outward normals, -1 if inward, 0 if undecided.
int shell_outward(Model &m, const std::vector<FaceUse> &sh) {
  BBox bb; for (auto &u : sh) bb.add(m.fbox(u.f)); const double tol = 1e-9 * bb.diag(); struct Cross { double t; int out; };
  auto through = [&](const V3 &X, const V3 &d) { std::vector<Cross> c; const V3 a = unit(cross(d, std::fabs(d.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b = cross(d, a);
    for (auto &u : sh) { const Facets &q = m.facets(u.f); const auto &S = m.ev().surf(m.F[u.f].surf); const double near = 2 * q.dev + tol;
      for (auto &t : q.t) { V2 p[3]; for (int k = 0; k < 3; k++) { const V3 y = q.x[t[k]] - X; p[k] = {dot(y, a), dot(y, b)}; }
        if (std::min({p[0].u, p[1].u, p[2].u}) > near || std::max({p[0].u, p[1].u, p[2].u}) < -near || std::min({p[0].v, p[1].v, p[2].v}) > near || std::max({p[0].v, p[1].v, p[2].v}) < -near) continue;
        double w[3], area = 0, gap = 1e300; for (int k = 0; k < 3; k++) { const V2 &e = p[(k + 1) % 3], &f = p[(k + 2) % 3]; w[k] = e.u * f.v - e.v * f.u; area += w[k]; const double x = f.u - e.u, y = f.v - e.v, l = x * x + y * y, r = l > 0 ? std::clamp(-(e.u * x + e.v * y) / l, 0.0, 1.0) : 0; gap = std::min(gap, std::hypot(e.u + r * x, e.v + r * y)); }
        if (!(area != 0 && w[0] / area >= 0 && w[1] / area >= 0 && w[2] / area >= 0)) {      // beside the triangle: near enough only if the surface leaves it that far
          if (gap > near) continue; bool reach = gap <= tol; for (int k = 0; k < 4 && !reach; k++) { const int i = t[k % 3], j = t[(k + 1) % 3], l = k < 3 ? i : t[2]; const double w = 1 / 3.; const V2 y = (q.uv[i] + q.uv[j] + q.uv[l]) * w; reach = gap <= 3 * norm(S.eval<double>(y.u, y.v) - (q.x[i] + q.x[j] + q.x[l]) * w) + tol; }
          if (!reach) continue; }
        const V3 n = cross(q.x[t[1]] - q.x[t[0]], q.x[t[2]] - q.x[t[0]]); if (std::fabs(dot(n, d)) < 0.3 * norm(n)) return 0;
        V2 z = (q.uv[t[0]] + q.uv[t[1]] + q.uv[t[2]]) * (1 / 3.); double h = dot((q.x[t[0]] + q.x[t[1]] + q.x[t[2]]) * (1 / 3.) - X, d); V3 P, U, V; bool done = false;
        for (int it = 0; it < 12 && !done; it++) { S.d1(z.u, z.v, P, U, V); const V3 r = X + d * h - P, N = cross(U, V); const double D = dot(N, d); if (!(std::fabs(D) > 0.1 * norm(N))) return 0;
          const double dh = -dot(r, N) / D; const V3 g = r + d * dh; const double nn = dot(N, N); z.u += dot(cross(g, V), N) / nn; z.v += dot(cross(U, g), N) / nn; h += dh; done = norm(r) < 1e-3 * tol; }
        if (!done) return 0; if (m.locate(u.f, P, z, tol) >= 0) c.push_back({h, dot(cross(U, V), d) * u.sign > 0 ? 1 : -1}); } }
    if (c.empty()) return 0; auto [lo, hi] = std::minmax_element(c.begin(), c.end(), [](const Cross &x, const Cross &y) { return x.t < y.t; }); const int o = hi->out; if (lo->out != -o) return 0;
    for (auto &q : c) if ((q.t > hi->t - 10 * tol && q.out != o) || (q.t < lo->t + 10 * tol && q.out != -o)) return 0;
    return o; };
  int tries = 0, sum = 0; for (size_t k = 0; k < 4; k++) for (auto &u : sh) {      // from the largest triangle of every face, then from the second, ...
      const Facets &q = m.facets(u.f); if (q.t.size() <= k) continue; auto n = [&](const std::array<int, 3> &t) { return cross(q.x[t[1]] - q.x[t[0]], q.x[t[2]] - q.x[t[0]]); };
      std::vector<std::pair<double, int>> z; for (size_t i = 0; i < q.t.size(); i++) z.push_back({-norm(n(q.t[i])), (int)i}); std::nth_element(z.begin(), z.begin() + k, z.end()); if (z[k].first == 0) continue; const auto &t = q.t[z[k].second];
      if (const int o = through((q.x[t[0]] + q.x[t[1]] + q.x[t[2]]) * (1 / 3.), unit(n(t)))) { if (sum) return o == sum ? o : 0; sum = o; }
      if (++tries == 24) return 0; }
  return 0; }
Body mk_solid(Model &m, const std::vector<int> &fs, const std::vector<int> &caps, const FaceUse *known) {
  struct Use { int e, first; bool second; }; std::vector<Use> uses; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) uses.push_back({h.e, f, h.rev});      // sorted by the edge, two for each
  std::stable_sort(uses.begin(), uses.end(), [](const Use &a, const Use &b) { return a.e < b.e; });
  for (size_t i = 0, j; i < uses.size(); i = j) { for (j = i; j < uses.size() && uses[j].e == uses[i].e;) j++; if (j - i != 2) throw std::runtime_error("shell is not closed: edge " + std::to_string(uses[i].e) + " has " + std::to_string(j - i) + " face(s)"); }
  struct Two { const Use *a; const Use *begin() const { return a; } const Use *end() const { return a ? a + 2 : a; } }; auto at = [&](int e) { const auto it = std::lower_bound(uses.begin(), uses.end(), e, [](const Use &u, int k) { return u.e < k; }); return Two{it != uses.end() && it->e == e ? &*it : nullptr}; };
  // Which way a shell faces, from the face that was extruded, turned or lofted: beside its border the walls face away from it, whatever the direction in which they leave.
  // caps: this face first, then the one at the other end, which is not a wall: the two can meet at any angle, as in a turn of more than half a circle.
  // 1: as it is, -1: turn it round, 0: not known. A hole of a face that is not part of the solid (a full turn) gives a shell of its own, which must face the other way.
  // known: a face of the only shell with its sign.
  auto outside = [&](const std::vector<FaceUse> &shell) { if (known) { for (auto &u : shell) if (u.f == known->f) return u.sign == known->sign ? 1 : -1; } if (caps.empty()) return 0; const int profile = caps[0]; const bool part = std::find(fs.begin(), fs.end(), profile) != fs.end(); const auto &L = m.F[profile].loops;
    for (size_t l = 0; l < L.size(); l++) for (auto &h : L[l]) { for (auto &g : at(h.e)) { if (std::find(caps.begin(), caps.end(), g.first) != caps.end()) continue; int s = 0; for (auto &u : shell) if (u.f == g.first) s = u.sign; if (!s) continue;
      const V3 X = m.epoint(h.e, 0.5), T = m.etangent(h.e, 0.5) * (h.rev ? -1. : 1.); auto normal = [&](int f) { const auto &S = m.ev().surf(m.F[f].surf); const auto q = m.epoly_uv(m.F[f].surf, h.e, false); const size_t n = q.size(); const V2 near = (q[(n - 1) / 2] + q[n / 2]) * 0.5, c = project(S, X, &near); return S.normal(c.u, c.v); }; const double z = s * dot(unit(cross(T, normal(profile))), normal(g.first)); if (!(std::fabs(z) > 0.02)) continue; return (z > 0) == (l == 0 || part) ? 1 : -1; } }
    return 0; };
  std::map<int, int> sg; std::vector<std::vector<FaceUse>> sh; for (int f0 : fs) { if (sg.count(f0)) continue; sh.emplace_back(); std::vector<int> st{f0}; sg[f0] = 1; while (!st.empty()) { int f = st.back(); st.pop_back(); sh.back().push_back({f, sg[f]}); for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &o : at(h.e)) { if (o.first == f) continue; int s = o.second == h.rev ? -sg[f] : sg[f]; auto it = sg.find(o.first); if (it == sg.end()) { sg[o.first] = s; st.push_back(o.first); } else if (it->second != s) throw std::runtime_error("shell is not orientable"); } }
    if (int k = outside(sh.back())) { if (k < 0) for (auto &u : sh.back()) u.sign = -u.sign; continue; }
    double vol = 0, slack = 0; const V3 O = m.E[m.F[f0].loops[0][0].e].poly[0]; for (auto &u : sh.back()) { double a; vol += u.sign * m.cone6(u.f, O, &a); slack += 3 * m.fdev(u.f) * a; }
    if (std::fabs(vol) < 3 * slack) { const int o = shell_outward(m, sh.back()); vol = o ? o : shell_volume(m, sh.back()); }      // walls thinner than the error of the facets
    if (vol < 0) for (auto &u : sh.back()) u.sign = -u.sign; }
  Body b; if (sh.size() == 1) { b.solids.push_back({sh}); return b; }
  // a cavity can touch the wall, also in the first of its points: the first one that is not on the other shell tells on which side of it the shell is
  double L = 0; { BBox q; for (auto &x : sh) for (auto &u : x) q.add(m.fbox(u.f)); L = q.diag(); }
  auto within = [&](size_t i, size_t j) { const Solid o{{sh[j]}}; int r = 0; for (auto &u : sh[i]) for (auto &l : m.F[u.f].loops) for (auto &h : l) for (const V3 &X : {m.E[h.e].poly[0], m.epoint(h.e, 0.4)}) if ((r = m.classify(o, X, 1e-9 * L))) return r > 0;
    for (auto &u : sh[i]) { const V2 c = m.interior_uv(u.f); if ((r = m.classify(o, m.ev().surf(m.F[u.f].surf).eval<double>(c.u, c.v), 1e-9 * L))) return r > 0; } return false; };
  std::vector<int> depth(sh.size(), 0); std::vector<std::vector<char>> in(sh.size(), std::vector<char>(sh.size(), 0)); for (size_t i = 0; i < sh.size(); i++) for (size_t j = 0; j < sh.size(); j++) if (i != j && within(i, j)) in[i][j] = 1, depth[i]++;
  std::vector<int> idx(sh.size(), -1); for (size_t i = 0; i < sh.size(); i++) if (depth[i] % 2 == 0) { idx[i] = (int)b.solids.size(); b.solids.push_back({{sh[i]}}); }
  for (size_t i = 0; i < sh.size(); i++) if (depth[i] % 2) { for (size_t j = 0; j < sh.size(); j++) if (depth[j] == depth[i] - 1 && in[i][j]) { for (auto &u : sh[i]) u.sign = -u.sign; b.solids[idx[j]].shells.push_back(sh[i]); break; } }
  return b; }
static void merge(Body &a, const Body &b) { a.solids.insert(a.solids.end(), b.solids.begin(), b.solids.end()); a.faces.insert(a.faces.end(), b.faces.begin(), b.faces.end()); a.edges.insert(a.edges.end(), b.edges.begin(), b.edges.end()); a.verts.insert(a.verts.end(), b.verts.begin(), b.verts.end()); }
static void tag(Model &m, int f, const char *t) { m.F[f].tags.push_back(t); }

std::string where(const V3 &x) { char t[96]; std::snprintf(t, sizeof t, "(%.6g, %.6g, %.6g)", x.x, x.y, x.z); return t; }
// An extrusion is regular if no edge and no face turns back along its direction.
static void extrudable(Model &m, const Body &b, const V3 &d) {
  const double L = m.bbox(b).diag(), h = norm(d); if (!(h > 1e-12 * L)) throw std::invalid_argument("extrusion length is zero"); const V3 u = unit(d);
  for (int f : b.faces) { const auto &S = m.ev().surf(m.F[f].surf); int up = 0, down = 0; if (S.type == ST::Plane) { if (std::fabs(dot(S.normal(0, 0), u)) < 1e-9) throw std::invalid_argument("the extrusion direction lies in the plane of the face at " + where(m.facets(f).x[0]) + ": it gives no volume"); continue; }
    for (auto &c : m.facets(f).uv) { const V3 n = S.normal(c.u, c.v); if (!(dot(n, n) > 0.5)) continue; const double z = dot(n, u); if (z > 1e-9) up++; if (z < -1e-9) down++; if ((up && down) || std::fabs(z) <= 1e-9) throw std::invalid_argument("the extrusion direction is tangent to the curved face at " + where(S.eval<double>(c.u, c.v)) + ": the solid would cross itself"); } }
  std::set<int> es(b.edges.begin(), b.edges.end()); for (int f : b.faces) for (auto &l : m.F[f].loops) for (auto &q : l) es.insert(q.e);
  for (int e : es) { if (m.E[e].curve >= 0) { const auto &c = m.ev().curve(m.E[e].curve); if (c.type == CT::Ellipse && c.a == c.b && std::fabs(dot(cross(c.ex, c.ey), u)) > 0.5) continue; }      // the direction of an arc seen along u turns one way only
    const int n = m.E[e].sag > 0 ? (int)m.E[e].poly.size() * 2 : 1; V3 last; for (int i = 0; i < n; i++) { const double f = (i + 0.5) / n; const V3 c = cross(unit(m.etangent(e, f)), u); if (n == 1 ? norm(c) < 1e-9 : i && dot(c, last) < 0) throw std::invalid_argument(std::string(n == 1 ? "the straight edge at " : "the curved edge at ") + where(m.epoint(e, f)) + (n == 1 ? " is parallel to the extrusion direction" : " turns back along the extrusion direction")); last = c; } } }
Body mk_extrude(Model &m, const Body &b, const E3 &d) {
  if (!b.solids.empty()) throw std::invalid_argument("cannot extrude a solid"); extrudable(m, b, val(d)); Xform x = xf_translate(d); Copier c(m, x); std::map<int, int> lat, lf;
  auto L = [&](int v) { auto it = lat.find(v); if (it != lat.end()) return it->second; int w = c.vertex(v); Curve<Expr> k; k.type = CT::Line; k.o = m.vexpr(v); k.ex = d; return lat[v] = m.add_edge(m.add_curve(k), v, w, 0, 1); };
  auto LF = [&](int e) { auto it = lf.find(e); if (it != lf.end()) return it->second; int e2 = c.edge(e); const Edge q = m.E[e]; Surf<Expr> s; bool ok = false;
    if (q.curve >= 0) { const Curve<Expr> k = m.curves[q.curve]; if (k.type == CT::Line) { s.type = ST::Plane; s.o = m.vexpr(q.v0); s.ex = m.vexpr(q.v1) - s.o; s.ey = d; ok = true; }
      else if (k.type == CT::Ellipse && val(k.a) == val(k.b) && k.a.i == k.b.i) { V3 n = cross(val(k.ex), val(k.ey)); if (norm(cross(n, unit(val(d)))) < 1e-12) { bool up = dot(n, val(d)) > 0; s.type = ST::Cone; s.o = k.o; s.ex = k.ex; s.ey = k.ey; s.ez = cross(k.ex, k.ey); s.a = k.a; s.b = Expr(0.0); s.u0 = std::min(q.t0, q.t1); s.u1 = std::max(q.t0, q.t1); double h = norm(val(d)); s.v0 = up ? 0 : -h; s.v1 = up ? h : 0; ok = true; } } }
    if (!ok) { NC a = nurbs_of_edge(m, e), z = a; for (auto &p : z.cp) p = p + d; s = skin({a, z}, true, {0, 1}); }
    int f = m.add_face(m.add_surf(s), {{{e, false}, {L(q.v1), false}, {e2, true}, {L(q.v0), true}}}); tag(m, f, "side"); return lf[e] = f; };
  Body r; for (int v : b.verts) r.edges.push_back(L(v));
  for (int e : b.edges) r.faces.push_back(LF(e)); mk_same_side(m, r.faces);
  for (int f : b.faces) { std::vector<int> all; int f0 = (int)m.F.size(); m.F.push_back(Face(m.F[f])); int f2 = c.face(f0); m.F[f0].tags = {"start"}; m.F[f2].tags = {"end"}; all = {f0, f2}; for (auto &l : std::vector<std::vector<HE>>(m.F[f].loops)) for (auto &h : l) all.push_back(LF(h.e)); merge(r, mk_solid(m, all, {f0, f2})); }
  return r; }

// The rectangle at the bottom, extruded; the wall over its edge i belongs to the side i.
Body mk_box(Model &m, const Expr &a, const Expr &b, const Expr &c, const E3 &o) {
  const Expr no(0.0); const E3 O(o.x, o.y, o.z); const E3 P[4] = {O, {o.x + a, o.y, o.z}, {o.x + a, o.y + b, o.z}, {o.x, o.y + b, o.z}}; const Body w = mk_polyline(m, {P[0], P[1], P[2], P[3]}, true), r = mk_extrude(m, mk_face(m, {w}), {no, no, c});
  // a negative length turns the names round: they say where a side lies
  const bool x = a.c < 0, y = b.c < 0, z = c.c < 0; const char *side[4] = {y ? "ymax" : "ymin", x ? "xmin" : "xmax", y ? "ymin" : "ymax", x ? "xmax" : "xmin"}; for (auto &u : r.solids[0].shells[0]) { Face &f = m.F[u.f]; const char *t = (f.tags[0] == "start") != z ? "zmin" : "zmax"; if (f.tags[0] == "side") for (auto &h : f.loops[0]) for (int i = 0; i < 4; i++) if (h.e == w.edges[i]) t = side[i]; f.tags.push_back(t); }
  return r; }

// ---------------------------------------------------------------- revolution
// A profile may touch the axis of its revolution, but not lie on both sides of it.
static void revolvable(Model &m, const Body &b, const V3 &O, const V3 &A, double size) {
  const char *msg = ": divide the profile at the axis and revolve one side"; auto radial = [&](const V3 &x) { const V3 r = x - O; return r - A * dot(r, A); };
  auto sides = [&](const std::vector<int> &es, const char *what) { V3 far; double z0 = 1e300, z1 = -1e300; for (int e : es) for (auto &x : m.E[e].poly) { const V3 r = radial(x); if (dot(r, r) > dot(far, far) * (1 + 1e-9)) far = r; const double z = dot(x - O, A); z0 = std::min(z0, z); z1 = std::max(z1, z); }
    if (!(norm(far) > 1e-9 * size)) throw std::invalid_argument(std::string("the ") + what + " to revolve lies on the axis"); const V3 r = unit(far), n = cross(A, r); double lo = 0; V3 at; for (int e : es) for (auto &x : m.E[e].poly) { if (std::fabs(dot(x - O, n)) > 1e-9 * size) return z1 - z0 < 1e-9 * size; if (dot(x - O, r) < lo) lo = dot(x - O, r), at = x; }
    if (lo < -1e-9 * size) throw std::invalid_argument(std::string("the ") + what + " to revolve crosses the axis: it lies on both sides of it, e.g. at " + where(at) + msg); return z1 - z0 < 1e-9 * size; };
  for (int e : b.edges) sides({e}, "edge");
  for (int f : b.faces) { std::vector<int> es; for (auto &l : m.F[f].loops) for (auto &h : l) es.push_back(h.e); const auto &S = m.ev().surf(m.F[f].surf); const bool flat = S.type == ST::Plane;
    if (sides(es, "face") && flat) throw std::invalid_argument("the face to revolve lies in a plane normal to the axis: it gives no volume"); if (!flat) continue; const V3 n = S.normal(0, 0); const double c = dot(n, A); if (std::fabs(c) < 1e-9) continue;
    const V3 Q = O + A * (dot(S.o - O, n) / c); if (m.locate(f, Q, project(S, Q), 1e-9 * size) > 0) throw std::invalid_argument("the axis of the revolution goes through the face at " + where(Q) + msg); } }
// Circles and ellipses that touch the axis get a vertex there: every turned surface shrinks to a point at that place, and a face can have a pole at a corner of its outline, not inside of an edge.
// A full circle starts at this point instead of where it was made, so that no short edge remains beside it; an arc is divided.
Body divided_at_axis(Model &m, const Body &b, const E3 &p, const E3 &axis) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); BBox box; for (int e : es) box.add(m.E[e].box); const V3 O = val(p), A = unit(val(axis)); const double tl = 1e-9 * box.diag(); std::map<int, std::vector<int>> to;
  auto off = [&](const V3 &x) { const V3 r = x - O; return norm(r - A * dot(r, A)); };
  for (int i : es) { const Edge q = m.E[i]; if (q.curve < 0 || to.count(i)) continue; const Curve<double> c = m.ev().curve(q.curve); if (c.type != CT::Ellipse) continue; const V3 n = unit(cross(c.ex, c.ey)), r = cross(A, n); if (std::fabs(dot(n, A)) > 1e-9 || std::fabs(dot(c.o - O, n)) > tl) continue;
    const double x = c.a * dot(c.ex, r), y = c.b * dot(c.ey, r), d = dot(c.o - O, r), t = std::atan2(y, x) + (d > 0 ? PI : 0); if (std::fabs(std::fabs(d) - std::hypot(x, y)) > tl) continue;      // the place of the curve that is nearest to the axis
    const Curve<Expr> k = m.curves[q.curve]; auto part = [&](double t0, double t1, int v0, int v1, const Edge &from) { Curve<Expr> z = k; z.t0 = std::min(t0, t1); z.t1 = std::max(t0, t1); const int e = m.add_edge(m.add_curve(z), v0, v1, t0, t1); m.E[e].tags = from.tags; return e; };
    auto place = [&](double t) { return m.add_vertex(k.o + k.ex * (k.a * Expr(std::cos(t))) + k.ey * (k.b * Expr(std::sin(t)))); }; const V3 X = c.eval<double>(t);
    const auto rest = std::find_if(es.begin(), es.end(), [&](int j) { const Edge &g = m.E[j]; if (j == i || g.curve < 0 || g.v0 != q.v1 || g.v1 != q.v0) return false; const Curve<double> &h = m.ev().curve(g.curve); return h.type == CT::Ellipse && norm(h.o - c.o) + norm(h.ex * h.a - c.ex * c.a) + norm(h.ey * h.b - c.ey * c.b) < 1e-3 * tl && std::fabs(std::fabs(q.t1 - q.t0 + g.t1 - g.t0) - 2 * PI) < 1e-9; });
    if (rest != es.end()) { if (std::min(norm(m.V[q.v0].x - X), norm(m.V[q.v1].x - X)) < tl) continue; const double turn = q.t1 > q.t0 ? PI : -PI; const int v = place(t), w = place(t + turn); const Edge g = m.E[*rest]; to[i] = {part(t, t + turn, v, w, q)}; to[*rest] = {part(t + turn, t + 2 * turn, w, v, g)}; continue; }
    const double lo = std::min(q.t0, q.t1), hi = std::max(q.t0, q.t1), at = t + 2 * PI * std::ceil((lo - t) / (2 * PI)); if (at >= hi) continue; if ((at - lo < 1e-3 && off(m.V[q.t0 < q.t1 ? q.v0 : q.v1].x) < tl) || (hi - at < 1e-3 && off(m.V[q.t0 < q.t1 ? q.v1 : q.v0].x) < tl) || at - lo < 1e-9 || hi - at < 1e-9) continue;
    const int v = place(at); to[i] = {part(q.t0, at, q.v0, v, q), part(at, q.t1, v, q.v1, q)}; }
  if (to.empty()) return b; Body r = b; r.edges.clear(); for (int e : b.edges) if (const auto k = to.find(e); k == to.end()) r.edges.push_back(e); else r.edges.insert(r.edges.end(), k->second.begin(), k->second.end());
  for (int &f : r.faces) { Face g = m.F[f]; bool any = false; for (auto &l : g.loops) { std::vector<HE> z; for (auto &h : l) if (const auto k = to.find(h.e); k == to.end()) z.push_back(h); else { any = true; auto w = k->second; if (h.rev) std::reverse(w.begin(), w.end()); for (int e : w) z.push_back({e, h.rev}); } l = z; } if (any) m.F.push_back(g), f = (int)m.F.size() - 1; }
  return r; }
Body mk_revolve(Model &m, const Body &b, const E3 &p, const E3 &axis, const Expr &ang, bool full) {
  if (!b.solids.empty()) throw std::invalid_argument("cannot revolve a solid"); E3 az = unit(axis); V3 P0 = val(p), A0 = val(az); double tot = full ? 2 * PI : ang.c; if (!full && (std::fabs(tot) < 1e-12 || std::fabs(tot) >= 2 * PI - 1e-9)) throw std::invalid_argument("revolution angle must be below 360 degrees (leave the angle out for a full turn)");
  int n = full ? 2 : (std::fabs(tot) > PI + 1e-9 ? 2 : 1); std::vector<std::unique_ptr<Xform>> X; std::vector<std::unique_ptr<Copier>> C; Expr st = full ? Expr(PI) : ang / Expr((double)n);
  double size = 0; { std::vector<int> f, e, v; collect(m, b, f, e, v); BBox q; for (int i : e) q.add(m.E[i].box); for (int i : v) q.add(m.V[i].x); size = q.diag() + 1e-300; }
  revolvable(m, b, P0, A0, size);
  for (int k = 0; k <= n; k++) { X.emplace_back(new Xform(xf_rotate(p, az, st * Expr((double)k)))); C.emplace_back(new Copier(m, *X.back())); }
  if (full) { X[1]->r[0] = xf_mirror(p, az).r[0]; for (int i = 0; i < 3; i++) { for (int j = 0; j < 3; j++) X[1]->r[i][j] = Expr(2.0) * az[i] * az[j] - Expr(i == j ? 1.0 : 0.0); } X[1]->t = p - X[1]->vec(p); }   // exact half turn
  auto onax = [&](const V3 &q) { V3 r = q - P0; return norm(r - A0 * dot(r, A0)) < 1e-9 * (size + norm(r)); };
  std::map<std::pair<int, int>, int> av; auto rot = [&](int v, int k) { if (k == 0 || (full && k == n) || onax(m.V[v].x)) return v; auto it = av.find({v, k}); return it != av.end() ? it->second : (av[{v, k}] = C[k]->vertex(v)); };
  for (int k = 1; k <= n; k++) { std::vector<int> f, e, v; collect(m, b, f, e, v); for (int i : v) C[k]->v.put(i, rot(i, k)); if (full && k == n) for (int i : e) C[k]->e.put(i, i); }
  for (int k = 1; k <= n; k++) { std::vector<int> f, e, v; collect(m, b, f, e, v); for (int i : e) if (onax(m.V[m.E[i].v0].x) && onax(m.V[m.E[i].v1].x) && onax(m.epoint(i, 0.5))) C[k]->e.put(i, i); }
  auto radial = [&](const E3 &q, E3 &cen) { E3 r = q - p; Expr h = dot(r, az); cen = p + az * h; return q - cen; };
  std::map<std::pair<int, int>, int> arc; auto A = [&](int v, int k) { if (onax(m.V[v].x)) return -1; auto it = arc.find({v, k}); if (it != arc.end()) return it->second; E3 cen, r = radial(m.vexpr(v), cen); Curve<Expr> c; c.type = CT::Ellipse; c.o = cen; Expr R = norm(r); c.ex = r / R; c.ey = cross(az, c.ex); c.a = R; c.b = R; c.b.i = c.a.i; double t0 = tot * k / n, t1 = tot * (k + 1) / n; c.t0 = std::min(t0, t1); c.t1 = std::max(t0, t1); return arc[{v, k}] = m.add_edge(m.add_curve(c), rot(v, k), rot(v, k + 1), t0, t1); };
  std::map<int, std::vector<int>> fc; auto side = [&](int e) -> std::vector<int> { auto it = fc.find(e); if (it != fc.end()) return it->second; std::vector<int> out; const Edge q = m.E[e]; bool a0 = onax(m.V[q.v0].x), a1 = onax(m.V[q.v1].x); V3 xm = m.epoint(e, 0.5); if (a0 && a1 && onax(xm)) return fc[e] = out;
    const CT ct = q.curve >= 0 ? m.curves[q.curve].type : CT::Nurbs; int vr = a0 ? q.v1 : q.v0; E3 cen, rr = radial(m.vexpr(vr), cen); if (a0 && a1) { E3 y = m.eexpr(e, 0.5); rr = radial(y, cen); } E3 er = rr / norm(rr), et = cross(az, er); V3 nv = cross(val(er), A0); bool merid = true; for (auto &y : m.E[e].poly) if (std::fabs(dot(y - P0, nv)) > 1e-9 * size) merid = false; double z0 = dot(m.V[q.v0].x - P0, A0), z1 = dot(m.V[q.v1].x - P0, A0);
    if (ct == CT::Line && merid && std::fabs(z0 - z1) < 1e-10 * size && full) {                 // whole disc or annulus in one planar face
      Surf<Expr> s; s.type = ST::Plane; s.o = cen; s.ex = er; s.ey = et; s.ez = az; std::vector<std::vector<HE>> L; for (int v : {q.v0, q.v1}) if (!onax(m.V[v].x)) L.push_back({{A(v, 0), false}, {A(v, 1), false}}); out = {m.add_face(m.add_surf(s), L)}; tag(m, out[0], "side"); return fc[e] = out; }
    for (int k = 0; k < n; k++) { Surf<Expr> s; double t0 = tot * k / n, t1 = tot * (k + 1) / n; bool ok = false; E3 ps = m.vexpr(q.v0), pe = m.vexpr(q.v1);
      if (ct == CT::Line && merid) { ok = true; Expr h0 = dot(ps - p, az), h1 = dot(pe - p, az); E3 c0, c1; Expr r0 = a0 ? Expr(0.0) : dot(radial(ps, c0), er), r1 = a1 ? Expr(0.0) : dot(radial(pe, c1), er);
        if (std::fabs(z0 - z1) < 1e-10 * size) { s.type = ST::Plane; s.o = cen; s.ex = er; s.ey = et; s.ez = az; }
        else if (a0 || a1) { bool sw = a1; Expr dz = sw ? h0 - h1 : h1 - h0, r = sw ? r0 : r1; double sgn = dz.c > 0 ? 1 : -1; s.type = ST::Apex; s.a = atan2(r, dz * Expr(sgn)); s.o = sw ? pe : ps; Expr tm = st * Expr(k + 0.5); s.ex = er * cos(tm) + et * sin(tm); s.ez = az * Expr(sgn); s.ey = cross(s.ez, s.ex); s.u0 = 0; s.u1 = 1; s.v0 = -1; s.v1 = 1; }
        else { s.type = ST::Cone; s.o = p + az * h0; s.ex = er; s.ey = et; s.ez = az; s.a = r0; double dr = dot(m.V[q.v1].x - m.V[q.v0].x, val(er)); s.b = std::fabs(dr) < 1e-12 * size && vanishes(m, {r1 - r0}, size) ? Expr(0.0) : (r1 - r0) / (h1 - h0); s.u0 = std::min(t0, t1); s.u1 = std::max(t0, t1); s.v0 = std::min(0.0, z1 - z0); s.v1 = std::max(0.0, z1 - z0); } }
      else if (ct == CT::Ellipse && merid) { const Curve<Expr> c = m.curves[q.curve]; if (c.a.c == c.b.c && c.a.i == c.b.i) { E3 cc, cr = radial(c.o, cc); Expr tm = st * Expr(k + 0.5); E3 em = er * cos(tm) + et * sin(tm); ok = true;
          if (onax(val(c.o))) { V3 d = unit(xm - val(c.o)); double sz = dot(d, A0), cz = std::sqrt(std::max(0.0, 1 - sz * sz)); s.type = ST::Sphere; s.o = c.o; s.a = c.a; s.ez = em * Expr(cz) + az * Expr(sz); s.ex = cross(az, em); s.ey = cross(s.ez, s.ex); s.u0 = s.v0 = -1; }
          else if (!a0 && !a1) { s.type = ST::Torus; s.o = cc; s.ex = er; s.ey = et; s.ez = az; s.a = dot(cr, er); s.b = c.a; s.u0 = std::min(t0, t1); s.u1 = std::max(t0, t1); V3 e3 = val(er), oc = val(c.o); double lo = 1e9, hi = -1e9, pv = 0; bool f1 = true; for (auto &y : m.E[e].poly) { double an = std::atan2(dot(y - oc, A0), dot(y - oc, e3)); if (!f1) an -= 2 * PI * std::round((an - pv) / (2 * PI)); f1 = false; pv = an; lo = std::min(lo, an); hi = std::max(hi, an); } s.v0 = lo; s.v1 = hi; }
          else ok = false; } }
      if (!ok) { NC g = nurbs_of_edge(m, e); std::vector<NC> rows; int ns = std::max(1, (int)std::ceil(std::fabs(t1 - t0) / (PI / 2) - 1e-9)); Expr h = st / Expr(2.0 * ns), ch = cos(h); if (g.w.empty()) g.w.assign(g.cp.size(), Expr(1.0));
        s.type = ST::Nurbs; s.pu = g.p; s.nu = (int)g.cp.size(); s.pv = 2; s.nv = 2 * ns + 1; s.ku = std::make_shared<std::vector<double>>(g.k); std::vector<double> kv{0, 0, 0}; for (int i = 1; i < ns; i++) { kv.push_back(double(i) / ns); kv.push_back(double(i) / ns); } for (int i = 0; i < 3; i++) kv.push_back(1); s.kv = std::make_shared<std::vector<double>>(kv);
        for (size_t i = 0; i < g.cp.size(); i++) { E3 ci, ri = radial(g.cp[i], ci), ti = cross(az, ri); for (int j = 0; j < s.nv; j++) { Expr t = st * Expr((double)k) + h * Expr((double)j), f = j % 2 ? Expr(1.0) / ch : Expr(1.0); s.cp.push_back(ci + ri * (cos(t) * f) + ti * (sin(t) * f)); s.w.push_back(j % 2 ? g.w[i] * ch : g.w[i]); } } }
      int e0 = k == 0 ? e : C[k]->edge(e), e1 = C[k + 1]->edge(e), aa = A(q.v0, k), ab = A(q.v1, k); std::vector<HE> l{{e0, false}}; if (ab >= 0) l.push_back({ab, false}); l.push_back({e1, true}); if (aa >= 0) l.push_back({aa, true}); int f = m.add_face(m.add_surf(s), {l}); tag(m, f, "side"); out.push_back(f); }
    return fc[e] = out; };
  Body r; for (int v : b.verts) for (int k = 0; k < n; k++) { int a = A(v, k); if (a >= 0) r.edges.push_back(a); }
  for (int e : b.edges) for (int f : side(e)) r.faces.push_back(f); mk_same_side(m, r.faces);
  for (int f : b.faces) { std::vector<int> all, caps{f}; if (!full) { const int f0 = (int)m.F.size(); m.F.push_back(Face(m.F[f])); int f2 = C[n]->face(f0); m.F[f0].tags = {"start"}; m.F[f2].tags = {"end"}; all = caps = {f0, f2}; } for (auto &l : std::vector<std::vector<HE>>(m.F[f].loops)) for (auto &h : l) for (int g : side(h.e)) all.push_back(g); merge(r, mk_solid(m, all, caps)); }
  return r; }

// ---------------------------------------------------------------- cylinder, frustum, torus
// Built at once: which edges bound a face, which way round and which side is outside is known, so nothing has to be found or checked. Entities and expressions are those of the
// extruded disk and the turned polygon or circle. Those general ways are taken for a tip, a negative height and sizes at which rounding could matter,
// also for a frustum far from the origin: there the last digits decide whether it touches something, and models made before keep theirs.
static E3 direction(const E3 &a) { if (a.x.c == 0 && a.y.c == 0 && a.z.c == 0) throw std::invalid_argument("a direction must not be zero"); const Expr n = sqrt(a.x * a.x + a.y * a.y + a.z * a.z); return a / n; }
struct RoundFrame { E3 x, y, n; RoundFrame(const E3 &axis, const E3 *xdir) { n = direction(axis); const E3 e = xdir ? *xdir : std::fabs(n.x.c) < 0.9 ? E3(1.0, 0.0, 0.0) : E3(0.0, 1.0, 0.0); x = direction(e - n * dot(e, n)); y = cross(n, x); } };
static void half_turns(Model &m, const E3 &o, const E3 &x, const E3 &y, const Expr &r, int a, int b, int *e) { for (int i = 0; i < 2; i++) { Curve<Expr> k; k.type = CT::Ellipse; k.o = o; k.ex = x; k.ey = y; k.a = k.b = r; k.t0 = i * PI; k.t1 = (i + 1) * PI; e[i] = m.add_edge(m.add_curve(k), i ? b : a, i ? a : b, k.t0, k.t1); } }
static Surf<Expr> placed(ST t, const E3 &o, const RoundFrame &q) { Surf<Expr> s; s.type = t; s.o = o; s.ex = q.x; s.ey = q.y; s.ez = q.n; return s; }
static int known_face(Model &m, int s, std::vector<HE> loop, const char *tag) { Face f; f.surf = s; f.loops.push_back(std::move(loop)); f.tags.push_back(tag); m.F.push_back(std::move(f)); return (int)m.F.size() - 1; }
Body mk_frustum(Model &m, const E3 &c, const E3 &axis, const E3 *xdir, const Expr &r1, const Expr &r2, const Expr &h, bool turned) {
  const RoundFrame q(axis, xdir); const E3 up = q.n * h, top = c + up; const V3 C = val(c); const double least = std::min(std::min(r1.c, r2.c), h.c), size = std::max(std::max(r1.c, r2.c), h.c) + std::max(std::fabs(C.x), std::max(std::fabs(C.y), std::fabs(C.z)));
  if (!(least > (turned ? 1e-2 : 1e-6) * size)) { if (!turned) return mk_extrude(m, mk_face(m, {mk_ellipse(m, c, q.x, q.y, r1, r1)}), up);
    std::vector<E3> p{c}; if (r1.c != 0) p.push_back(c + q.x * r1); if (r2.c != 0) p.push_back(top + q.x * r2); p.push_back(top); return mk_revolve(m, mk_face(m, {mk_polyline(m, p, true)}, true), c, q.n, Expr(0.0), true); }
  int v[2][2], e[2][2], l[2]; for (int k = 0; k < 2; k++) { const E3 o = k ? top : c, d = q.x * (k ? r2 : r1), a = c + d, b = c - d; v[k][0] = m.add_vertex(k ? a + up : a); v[k][1] = m.add_vertex(k ? b + up : b); half_turns(m, o, q.x, q.y, k ? r2 : r1, v[k][0], v[k][1], e[k]); }
  for (int i = 0; i < 2; i++) { if (turned) { l[i] = m.add_line(v[0][i], v[1][i]); continue; } Curve<Expr> k; k.type = CT::Line; k.o = m.points[m.V[v[0][i]].pt]; k.ex = up; l[i] = m.add_edge(m.add_curve(k), v[0][i], v[1][i], 0, 1); }
  Solid s; s.shells.emplace_back(); auto &S = s.shells[0]; auto cap = [&](int k, int f, bool up) { S.push_back({known_face(m, f, up ? std::vector<HE>{{e[k][0], false}, {e[k][1], false}} : std::vector<HE>{{e[k][1], true}, {e[k][0], true}}, turned ? "side" : k ? "end" : "start"), (k == 1) == up ? 1 : -1}); };
  if (turned) cap(0, m.add_surf(placed(ST::Plane, c, q)), true); else { double err; const int f = plane_of(m, {e[0][0], e[0][1]}, err); Surf<Expr> z = m.surfs[f]; z.o = z.o + up; const bool same = dot(val(z.ez), val(q.n)) > 0; cap(0, f, same); cap(1, m.add_surf(z), same); }
  Surf<Expr> w = placed(ST::Cone, c, q); w.a = r1; if (r1.c != r2.c || r1.i != r2.i) w.b = (r2 - r1) / h; w.v0 = 0; w.v1 = h.c; if (!turned) w.ez = cross(q.x, q.y);
  for (int i = 0; i < 2; i++) { w.u0 = i * PI; w.u1 = (i + 1) * PI; S.push_back({known_face(m, m.add_surf(w), {{e[0][i], false}, {l[1 - i], false}, {e[1][i], true}, {l[i], true}}, "side"), 1}); }
  if (turned) cap(1, m.add_surf(placed(ST::Plane, top, q)), true);
  Body b; b.solids.push_back(std::move(s)); return b; }
Body mk_torus(Model &m, const E3 &c, const E3 &axis, const E3 *xdir, const Expr &R, const Expr &r) {
  const RoundFrame q(axis, xdir); const V3 C = val(c); const E3 o = c + q.x * R; if (!(std::min(r.c, R.c - r.c) > 1e-6 * (R.c + std::max(std::fabs(C.x), std::max(std::fabs(C.y), std::fabs(C.z)))))) return mk_revolve(m, mk_face(m, {mk_ellipse(m, o, q.x, q.n, r, r)}), c, q.n, Expr(0.0), true);
  int v[2][2], mer[2][2], par[2][2]; const Expr out[2] = {R + r, R - r};      // first index of v and mer: half turn about the axis, second: half turn of the tube
  for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) v[i][j] = m.add_vertex(i ? c - q.x * out[j] : c + q.x * out[j]);
  for (int i = 0; i < 2; i++) half_turns(m, i ? c - q.x * R : o, i ? -q.x : q.x, q.n, r, v[i][0], v[i][1], mer[i]);
  for (int j = 0; j < 2; j++) half_turns(m, c, q.x, q.y, out[j], v[0][j], v[1][j], par[j]);
  Body b; b.solids.emplace_back(); b.solids[0].shells.emplace_back(); Surf<Expr> s = placed(ST::Torus, c, q); s.a = R; s.b = r;
  for (int j = 0; j < 2; j++) for (int i = 0; i < 2; i++) { s.u0 = i * PI; s.u1 = (i + 1) * PI; s.v0 = j * PI; s.v1 = (j + 1) * PI; b.solids[0].shells[0].push_back({known_face(m, m.add_surf(s), {{par[j][i], false}, {mer[1 - i][j], false}, {par[1 - j][i], true}, {mer[i][j], true}}, "side"), 1}); }
  return b; }
// The wire with two vertices at its first point if it is a closed curve: a cut there, for what works on open wires. A polygon has no such point: all its corners
// are alike.
Body opened(Model &m, const Body &b) {
  if (b.edges.empty() || !b.faces.empty() || !b.solids.empty()) return b; std::vector<bool> rev; bool closed; const std::vector<int> o = order_wire(m, b.edges, rev, closed); if (!closed) return b;
  const V3 x = m.etangent(o[0], rev[0] ? 1 : 0) * (rev[0] ? -1.0 : 1.0), y = m.etangent(o.back(), rev.back() ? 0 : 1) * (rev.back() ? -1.0 : 1.0); if (dot(x, y) < (1 - 1e-9) * norm(x) * norm(y)) throw std::invalid_argument("a closed wire with a corner at its first point has no ends to trim; make it open there");
  Body r = b; r.edges = o; Vertex v = m.V[rev.back() ? m.E[o.back()].v0 : m.E[o.back()].v1]; m.V.push_back(v); Edge e = m.E[o.back()]; (rev.back() ? e.v0 : e.v1) = (int)m.V.size() - 1; m.E.push_back(e); r.edges.back() = (int)m.E.size() - 1; return r; }
// Angle between the tangent planes of the two faces at an edge, the largest along it: 0 where one face continues the other, pi where it turns back. Only for
// edges of exactly two faces. only: these edges, else all.
std::map<int, double> edge_angles(Model &m, const Body &b, std::vector<int> only) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); std::sort(only.begin(), only.end()); const bool every = only.empty(); struct Use { int f; bool rev; }; std::map<int, std::vector<Use>> uses; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) if (every || std::binary_search(only.begin(), only.end(), h.e)) uses[h.e].push_back({f, h.rev}); std::map<int, double> r;
  for (auto &q : uses) { if (q.second.size() != 2) continue; const int n = m.E[q.first].sag > 0 || m.surfs[m.F[q.second[0].f].surf].type != ST::Plane || m.surfs[m.F[q.second[1].f].surf].type != ST::Plane ? 12 : 1; double most = 0; V2 g[2];
    for (int i = 0; i < n; i++) { const double f = (i + 0.5) / n; const V3 X = m.epoint(q.first, f), T = unit(m.etangent(q.first, f)); V3 in[2]; bool ok = true;      // in: into the face, along it and normal to the edge
      for (int k = 0; k < 2; k++) { const Use &u = q.second[k]; const auto &S = m.ev().surf(m.F[u.f].surf); g[k] = project(S, X, i ? &g[k] : nullptr); const V3 N = S.normal(g[k].u, g[k].v); if (!(dot(N, N) > 0.5)) ok = false; in[k] = cross(N, T) * (u.rev ? -1.0 : 1.0); }
      if (ok) most = std::max(most, std::atan2(norm(cross(in[0], in[1])), -dot(in[0], in[1]))); }
    r[q.first] = most; }
  return r; }
// Which side of a solid lies at its edges: 1 where the two faces stand out (convex), -1 where they meet inwards (concave), at the place of the largest angle. Nothing for smooth
// edges, for edges of more or fewer than two faces, of sheets, and between faces that two solids share.
std::map<int, int> edge_sides(Model &m, const Body &b) {
  std::map<int, std::set<int>> sign; for (auto &S : b.solids) for (auto &sh : S.shells) for (auto &u : sh) sign[u.f].insert(u.sign);
  struct Use { int f; bool rev; }; std::map<int, std::vector<Use>> uses; for (auto &q : sign) for (auto &l : m.F[q.first].loops) for (auto &h : l) uses[h.e].push_back({q.first, h.rev}); std::map<int, int> r;
  for (auto &q : uses) { const auto &w = q.second; if (w.size() != 2 || sign[w[0].f].size() != 1 || sign[w[1].f].size() != 1) continue; const int n = m.E[q.first].sag > 0 || m.surfs[m.F[w[0].f].surf].type != ST::Plane || m.surfs[m.F[w[1].f].surf].type != ST::Plane ? 12 : 1; double most = 1e-6;
    for (int i = 0; i < n; i++) { const double f = (i + 0.5) / n; const V3 X = m.epoint(q.first, f), T = unit(m.etangent(q.first, f)); V3 in[2], N[2];
      for (int k = 0; k < 2; k++) { const auto &S = m.ev().surf(m.F[w[k].f].surf); const V2 c = project(S, X); N[k] = S.normal(c.u, c.v); in[k] = cross(N[k], T) * (w[k].rev ? -1.0 : 1.0); N[k] = N[k] * double(*sign[w[k].f].begin()); }
      const double a = std::atan2(norm(cross(in[0], in[1])), -dot(in[0], in[1])); if (a > most && dot(N[0], N[0]) > 0.5 && dot(N[1], N[1]) > 0.5) { most = a; r[q.first] = dot(N[0], in[1]) + dot(N[1], in[0]) < 0 ? 1 : -1; } } }
  return r; }
Body mk_sphere(Model &m, const E3 &c, const E3 &ex, const E3 &ey, const Expr &r) {
  if (r.c <= 0) throw std::invalid_argument("radius must be positive"); Body w = mk_ellipse(m, c, ex, ey, r, r); E3 ez = cross(ex, ey); std::vector<int> f; for (int k = 0; k < 2; k++) { Surf<Expr> s; s.type = ST::Sphere; s.o = c; s.a = r; s.ex = ex; s.ey = k ? -ey : ey; s.ez = k ? -ez : ez; s.u0 = s.v0 = -1; f.push_back(m.add_face(m.add_surf(s), {{{w.edges[0], false}, {w.edges[1], false}}})); tag(m, f.back(), "sphere"); } Body b; b.solids.push_back({{{{f[0], 1}, {f[1], 1}}}}); return b; }


// Solid with plane faces, each given by the numbers of its corners.
Body mk_polyhedron(Model &m, const std::vector<E3> &p, const std::vector<std::vector<int>> &faces) {
  std::vector<int> v, all; for (auto &q : p) v.push_back(m.add_vertex(q)); std::map<std::pair<int, int>, int> ed;
  for (auto &f : faces) { for (int i : f) if (i < 0 || i >= (int)p.size()) throw std::invalid_argument("a face of the polyhedron names point " + std::to_string(i) + ", but there are " + std::to_string(p.size()) + " points, counted from 0"); std::vector<HE> l; std::vector<int> es; for (size_t i = 0; i < f.size(); i++) { const int a = f[i], b = f[(i + 1) % f.size()]; auto it = ed.find({b, a}); const bool rev = it != ed.end(); if (!rev) { if (norm(m.V[v.at(a)].x - m.V[v.at(b)].x) < 1e-300) throw std::invalid_argument("two corners of a polyhedron coincide"); it = ed.emplace(std::make_pair(a, b), m.add_line(v[a], v[b])).first; } l.push_back({it->second, rev}); es.push_back(it->second); }
    double err; const int s = plane_of(m, es, err); if (err > 1e-9 * span_of(m, es)) throw std::invalid_argument("a face of the polyhedron is not plane"); all.push_back(m.add_face(s, {l})); }
  return mk_solid(m, all); }

// Solid between a planar face and a surface: the walls are those of the extrusion along d, and end where they meet the surface.
Body mk_extrude_to(Model &m, const Body &b, const E3 &d, int surf) {
  if (b.faces.size() != 1 || !b.solids.empty() || !b.edges.empty()) throw std::invalid_argument("only a single face can be extruded up to a surface"); const Surf<double> S = m.ev().surf(surf); const V3 D = unit(val(d)); BBox bb = m.fbox(b.faces[0]); for (auto &q : S.cp) bb.add(q); if (S.type != ST::Nurbs) bb.add(S.o); double L = 2 * bb.diag(); if (S.type != ST::Nurbs && S.type != ST::Plane) L += 4 * std::fabs(S.a);
  auto off = [&](const V3 &P) -> std::pair<bool, double> {          // first crossing of the ray from P with the surface
    if (S.type == ST::Plane) { const V3 n = S.normal(0, 0); const double z = dot(D, n); if (std::fabs(z) < 1e-9) return {false, 0}; const double t = dot(S.o - P, n) / z; return {t > 1e-9 * L, t}; }
    auto g = [&](double t) { V2 uv; bool in = true; const double r = sdist(S, P + D * t, &uv, &in); return std::make_pair(r, in); }; const int N = 200; double a = 0; auto fa = g(0); for (int i = 1; i <= N; i++) { const double c = L * i / N; auto fc = g(c); if (fa.first * fc.first < 0 && std::fabs(fa.first) + std::fabs(fc.first) < 3 * L / N) { double lo = a, hi = c; for (int it = 0; it < 80; it++) { const double h = 0.5 * (lo + hi); (g(h).first * fa.first > 0 ? lo : hi) = h; } if (hi > 1e-9 * L && g(hi).second) return {true, hi}; } a = c; fa = fc; } return {false, 0}; };
  auto hit = [&](const V3 &P) { auto r = off(P); if (!r.first) { char t[200]; std::snprintf(t, sizeof t, "the extrusion of (%.6g, %.6g, %.6g) does not reach the surface it should end at", P.x, P.y, P.z); throw std::invalid_argument(t); } return P + D * r.second; };
  // the same surface with its chart centred on the new face, away from the seam of cylinders and the far pole of spheres
  if (S.type == ST::Cone || S.type == ST::Apex || S.type == ST::Torus || S.type == ST::Sphere) { V3 c; std::vector<double> an; for (auto &h : m.F[b.faces[0]].loops[0]) for (int i = 0; i < 8; i++) { const V3 q = unit(hit(m.epoint(h.e, (h.rev ? 8 - i : i) / 8.0)) - S.o); c += q; an.push_back(std::atan2(dot(q, S.ey), dot(q, S.ex))); }
    double turn = 0; for (size_t i = 0; i < an.size(); i++) turn += std::remainder(an[(i + 1) % an.size()] - an[i], 2 * PI); if (S.type != ST::Sphere && std::fabs(turn) > PI) throw std::invalid_argument(S.type == ST::Torus ? "the end of the extrusion would wind round the axis of the torus" : "the end of the extrusion would contain the tip of the cone");
    const double x = dot(c, S.ex), y = dot(c, S.ey); Surf<Expr> q = m.surfs[surf];
    if (S.type != ST::Sphere) { const double w = std::atan2(y, x); const E3 e = q.ex * Expr(std::cos(w)) + q.ey * Expr(std::sin(w)); q.ey = q.ey * Expr(std::cos(w)) - q.ex * Expr(std::sin(w)); q.ex = e; }
    else { const V3 z = unit(V3(x, y, dot(c, S.ez))), a = unit(cross(z, std::fabs(z.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b2 = cross(z, a); const E3 X = q.ex, Y = q.ey, Z = q.ez; auto mix = [&](const V3 &t) { return X * Expr(t.x) + Y * Expr(t.y) + Z * Expr(t.z); }; q.ex = mix(a); q.ey = mix(b2); q.ez = mix(z); }
    surf = m.add_surf(q); }
  // the sides reach past every hit: NURBS sides end where they are made to end
  Body w; const auto loops = m.F[b.faces[0]].loops; for (auto &l : loops) for (auto &h : l) w.edges.push_back(h.e); double far = 0; for (int e : w.edges) for (int i = 0; i <= 16; i++) { const V3 X = m.epoint(e, i / 16.0); far = std::max(far, dot(hit(X) - X, D)); } const Body side = mk_extrude(m, w, unit(d) * Expr(1.5 * far)); std::map<int, int> sf, top, end, lat; for (size_t i = 0; i < w.edges.size(); i++) sf[w.edges[i]] = m.F[side.faces[i]].surf;
  auto V = [&](int v) { auto it = end.find(v); if (it != end.end()) return it->second; Curve<Expr> c; c.type = CT::Line; c.o = m.vexpr(v); c.ex = unit(d); const int k = m.add_curve(c); Vertex q; q.x = hit(m.V[v].x); q.curves = {k}; q.surfs = {surf}; m.V.push_back(q); const int id = (int)m.V.size() - 1; lat[v] = m.add_edge(k, v, id, 0, dot(q.x - m.V[v].x, D)); return end[v] = id; };
  std::vector<int> all{b.faces[0]}; std::vector<std::vector<HE>> T; for (auto &l : loops) { T.emplace_back(); for (auto &h : l) { const Edge e = m.E[h.e]; const int a = V(e.v0), c = V(e.v1), n = e.sag == 0 && S.type == ST::Plane ? 2 : std::max(12, (int)e.pf.size() - 1); std::vector<V3> p{m.V[a].x}; for (int i = 1; i < n; i++) p.push_back(hit(m.epoint(h.e, double(i) / n))); p.push_back(m.V[c].x); const int t = m.add_isect(sf[h.e], surf, a, c, p); T.back().push_back({t, h.rev}); const int f = m.add_face(sf[h.e], {{{h.e, false}, {lat[e.v1], false}, {t, true}, {lat[e.v0], true}}}); m.F[f].tags = {"side"}; all.push_back(f); } }
  const int f0 = (int)m.F.size(); m.F.push_back(Face(m.F[b.faces[0]])); m.F[f0].tags = {"start"}; all[0] = f0;
  int up = 0, down = 0; for (auto &l : T) for (auto &h : l) for (auto &X : m.E[h.e].poly) { V2 uv; sdist(S, X, &uv); const double z = dot(S.normal(uv.u, uv.v), D); if (z > 1e-9) up++; if (z < -1e-9) down++; }
  if (up && down) throw std::invalid_argument("the surface the extrusion should end at turns back along the direction of the extrusion");
  const int f = m.add_face(surf, T); m.F[f].tags = {"end"}; all.push_back(f); return mk_solid(m, all); }
}  // namespace sc
