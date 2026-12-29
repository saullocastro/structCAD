// Rolling-ball fillets of general edges: curved intersections, chains across smooth seams, variable radius.
// Ball centres are implicit vertices on the two offset faces and a section plane, so their parameter derivatives are exact.
// The blend is a rational surface through exact circular sections; the neighbouring faces are trimmed directly (no Boolean).
// Chamfers use the same chains, ends and trimming. Their section lies in the plane normal to the edge at a point G of it: the contact point
// on a face is at the straight distance d from G, and with an angle the chamfer line makes that angle with the face at its first contact point.
#include <functional>
#include <map>
#include <set>
#include "apart.hpp"
#include "blend.hpp"
#include "recess.hpp"
#include "distance.hpp"
#include "hole.hpp"
#include "pieces.hpp"
namespace sc {
namespace {
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("fillet: " + s); }
std::string patch_reason(const std::exception &x) { const std::string s = x.what(); return s.substr(0, s.find("; divide the hole")); }      // of a filling: its advice is for holes that a user has made
double joint_angle = 0;                                     // set for one call by JointAngle
FillReport joint_report;                                    // of the joints of that call
constexpr int DEG = 9;                                      // along the edge

// normal of an analytic surface, away from its axis or centre; also valid for points near the surface
inline V3 chart_normal(const Surf<double> &s, const V3 &X) { V2 c = project(s, X); return s.normal(c.u, c.v); }
// at the foot of X: found on the offset surface through X, because the derivative of a foot point is exact only for points on the surface
// known: the surface at the current parameters, if the model has it already: with its seeds and Bezier patches, which would be made again for every point
inline E3 chart_normal(const Surf<Expr> &s, const E3 &X, const Surf<double> *known = nullptr) {
  std::unique_ptr<Surf<double>> own; if (!known) own.reset(new Surf<double>(s.map([](const auto &x) { return val(x); }))); const Surf<double> &s0 = known ? *known : *own; const V2 c = project(s0, val(X)); const double d = dot(val(X) - s0.eval<double>(c.u, c.v), s0.normal(c.u, c.v));
  Surf<Expr> t = s; t.off = s.hasoff ? s.off + Expr(d) : Expr(d); t.hasoff = true; t.grid.reset(); Surf<double> t0 = s0; t0.off = val(t.off); t0.hasoff = true; t0.grid.reset(); Expr u, v; Proj<Expr>::uv(t, t0, X, &c, u, v); return s.normal(u, v); }
template <class T> Vec3<T> away(const Surf<T> &s, const Vec3<T> &X) {
  if (s.type == ST::Nurbs) return chart_normal(s, X);       // its chart normal
  Vec3<T> q = X - s.o; auto radial = [&] { return unit(q - s.ez * dot(q, s.ez)); };
  switch (s.type) {
    case ST::Plane: return unit(cross(s.ex, s.ey));
    case ST::Sphere: return unit(q);
    case ST::Cone: return unit(radial() - s.ez * s.b);
    case ST::Apex: return radial() * cos(s.a) - s.ez * sin(s.a);
    case ST::Torus: return unit(q - radial() * s.a);
    default: fail("unknown surface");
  }
}
// the surface moved by e along away()
template <class T> Surf<T> moved(Surf<T> s, const T &e) {
  switch (s.type) {
    case ST::Plane: s.o = s.o + unit(cross(s.ex, s.ey)) * e; break;
    case ST::Cone: s.a = s.a + e * sqrt(T(1.0) + s.b * s.b); break;
    case ST::Sphere: s.a = s.a + e; break;
    case ST::Apex: s.o = s.o - s.ez * (e / sin(s.a)); break;
    case ST::Torus: s.b = s.b + e; break;
    case ST::Nurbs: s.off = s.hasoff ? s.off + e : e; s.hasoff = true; break;
  }
  s.grid.reset(); s.bez.reset(); return s;
}
// distance of X from a surface and the unit normal there, along away(); g: chart position of the last foot point on a spline face, the start of the next search
inline double near_to(const Surf<double> &s, const V3 &X, V3 &n, V2 *g) {
  const V3 q = X - s.o; switch (s.type) {
    case ST::Plane: n = unit(cross(s.ex, s.ey)); return dot(n, q);
    case ST::Sphere: { const double l = norm(q); n = q * (1 / l); return l - s.a; }
    case ST::Cone: { const double z = dot(q, s.ez); const V3 e = q - s.ez * z; const double l = norm(e), w = 1 / std::sqrt(1 + s.b * s.b); n = (e * (1 / l) - s.ez * s.b) * w; return (l - s.a - s.b * z) * w; }
    case ST::Torus: { const V3 e = q - s.ez * dot(q, s.ez), c = q - e * (s.a / norm(e)); const double l = norm(c); n = c * (1 / l); return l - s.b; }
    default: { const V2 c = project(s, X, g && g->u < 1e299 ? g : nullptr); if (g) *g = c; n = s.normal(c.u, c.v); return dot(n, X - s.eval<double>(c.u, c.v)); } } }
template <class T> T combine(const std::vector<double> &c, const std::vector<T> &p) { T r = p[0] * c[0]; for (size_t i = 1; i < p.size(); i++) if (c[i] != 0) r = r + p[i] * c[i]; return r; }
E3 combine(const std::vector<double> &c, const std::vector<E3> &p) { return weighted(c, p); }
Expr combine(const std::vector<double> &c, const std::vector<Expr> &p) { return weighted(c, p); }
V3 combine(const std::vector<double> &c, const std::vector<V3> &p) { V3 r; for (size_t i = 0; i < p.size(); i++) r = r + p[i] * c[i]; return r; }

// circular section of the envelope of balls with centres C(u) and radii r(u): end points and middle control point with weight
template <class T> struct Section { Vec3<T> l, r, mid; T w; };
template <class T> Section<T> section(const Vec3<T> &C, const Vec3<T> &dC, const T &dr, const T &r, const Vec3<T> &l, const Vec3<T> &rr) {
  Vec3<T> c = C - dC * (r * dr / dot(dC, dC)), a = l - c, b = rr - c; T q = dot(a, a), k = dot(a, b);
  return {l, rr, c + (a + b) * (q / (q + k)), sqrt((T(1.0) + k / q) * T(0.5))};
}

struct Step { int e; bool fwd; int f[2]; int one = 0; };    // edge of a chain, direction, faces on the left and right seen from outside; one: side of the first distance

// Radius as a function of the position x of the ball centre: r0 + g . x, or through given points of the edge chain. Between the planes normal to
// the edge at two points, w = h1 / (h1 - h2) runs from 0 to 1 (h: distances from the planes) and the radius is a cubic of w with slopes m per length.
struct Law { Expr r0; E3 g; bool constant; std::vector<E3> P, T; std::vector<Expr> r, m; bool closed = false; int seg = 0;
  std::vector<Step> path; std::vector<double> knot;         // the chain that carries the points, and their places on it
  template <class X, class V> X through(const Vec3<X> &x, const V &v) const { const int n = (int)P.size(), i = seg, j = (i + 1) % n; const X a = dot(x - v(P[i]), v(T[i])), b = dot(x - v(P[j]), v(T[j])), l = a - b, w = a / l, u = X(1.0) - w; return v(r[i]) * (u * u * (X(1.0) + w * X(2.0))) + v(r[j]) * (w * w * (X(3.0) - w * X(2.0))) + (v(m[i]) * u - v(m[j]) * w) * (l * w * u); }
  struct Num { double operator()(const Expr &e) const { return val(e); } V3 operator()(const E3 &e) const { return val(e); } }; struct Same { template <class X> const X &operator()(const X &x) const { return x; } };
  Expr at(const E3 &x) const { return !P.empty() ? through<Expr>(x, Same()) : constant ? r0 : r0 + dot(g, x); }
  double at(const V3 &x) const { return !P.empty() ? through<double>(x, Num()) : val(r0) + (constant ? 0 : dot(val(g), x)); }
  V3 grad(const V3 &x) const { if (P.empty()) return constant ? V3() : val(g); using J = Jet<double, 3>; const auto y = through<J>({J(x.x, 0), J(x.y, 1), J(x.z, 2)}, [](const auto &e) { if constexpr (std::is_same<std::decay_t<decltype(e)>, Expr>::value) return J(val(e)); else return Vec3<J>(J(val(e.x)), J(val(e.y)), J(val(e.z))); }); return {y.d[0], y.d[1], y.d[2]}; } };

inline V3 across(const V3 &t) { return unit(cross(t, std::fabs(t.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))); }
inline E3 cst(const V3 &x) { return E3(Expr(x.x), Expr(x.y), Expr(x.z)); }
template <class T> Vec3<T> into(int z, const Vec3<T> &n, const Vec3<T> &t) { return unit(z ? cross(t, n) : cross(n, t)); }      // from the edge into its left (0) or right (1) face with outward normal n
// sphere with its chart around P, and plane through o with two directions
template <class T> Surf<T> ball_at(const Vec3<T> &G, const T &r, const V3 &d) { Surf<T> s; const V3 a = across(d), b = cross(d, a); s.type = ST::Sphere; s.o = G; s.a = r; s.ex = Vec3<T>(T(a.x), T(a.y), T(a.z)); s.ey = Vec3<T>(T(b.x), T(b.y), T(b.z)); s.ez = Vec3<T>(T(d.x), T(d.y), T(d.z)); return s; }
template <class T> Surf<T> plane_at(const Vec3<T> &o, const Vec3<T> &a, const Vec3<T> &b) { Surf<T> s; s.type = ST::Plane; s.o = o; s.ex = a; s.ey = b; return s; }

// stations of the interpolation, closer together at the ends of a piece
inline double station(int i, int n) { return i == 0 ? 0 : i >= n - 1 ? 1 : 0.35 * (1 - std::cos(PI * i / (n - 1))) + 0.3 * i / (n - 1); }

// chamfer: distance on the first face, and either the distance on the other face or the angle at the first contact point
struct Cut { Expr d, other; bool angle = false; std::set<int> on; };      // on: faces that carry d (empty: d on both)

struct Node { V3 X, C; Expr r; double soft = 0; int own[2] = {-1, -1}; Expr ownr[2]; int vc = -1, v[2] = {-1, -1}, sec = -1; Section<Expr> s; bool open = false, point = false, rest = false; int corner = -1, mitre = -1, step = -1; double limit = 1e300; int at = -1, fc[2][2] = {{-1, -1}, {-1, -1}}, seam[2] = {-1, -1}, wall[2] = {-1, -1}, over[2] = {0, 0}; bool cap = false; };      // point: the blend has no width there; rest: because the ball touches a third face in it; step: second end edge of a blend, on the face that the other blend leaves; limit: end of the contact curve on the old face; at: old vertex; chamfers: faces before and after the node, seam between them and its wall per side; over: the contact curve crosses the seam before (1) or after (2) the node
struct Blend { Step st; Node N[2]; int fs, cid[2], gf[2], ends[2][2], va, vb; V3 mid; double q; double um = 0.5, u[2] = {0, 1}, v[2] = {0, 1}; int short_[2] = {-1, -1}; std::vector<int> fan[2], rays[2]; };          // surface and contact curves of a blend, their ranges; its ends are closed later; fan: faces across an end where more than three edges meet, rays: the edges between them

// zero of f between a and b, where it has different signs: the line through two points, halved where that is slow [the Illinois method]
template <class F> double zero_of(double a, double b, F f) {
  double fa = f(a), fb = f(b); int side = 0; for (int i = 0; i < 200 && std::fabs(b - a) > 1e-16 && fa != 0 && fb != 0; i++) { double x = i % 8 == 7 ? 0.5 * (a + b) : (a * fb - b * fa) / (fb - fa); if (x == a || x == b) break; const double y = f(x); if (y * fa > 0) { a = x; fa = y; if (side == 1) fb *= 0.5; side = 1; } else { b = x; fb = y; if (side == 2) fa *= 0.5; side = 2; } }
  return std::fabs(fa) < std::fabs(fb) ? a : b; }

struct Filleter {
  Model &m; const Solid &S; Law law; double L, tol;
  std::map<int, int> sg; std::map<int, std::vector<int>> ef; std::map<int, std::set<int>> ve; std::map<int, bool> smooth_;
  std::map<std::pair<int, int>, int> newv;                  // (edge, old vertex) -> new vertex
  std::map<std::pair<int, int>, int> contact;               // (filleted edge, face) -> edge on that face, in the direction of the old edge
  std::map<int, std::vector<int>> inserted;                 // face -> end edges of blends lying on it
  struct Corner { int vc = -1; double q = 0; Expr r; std::map<int, int> at; std::vector<int> arcs; };      // ball that touches three faces: contact vertices per face, end sections
  std::map<int, Corner> corners; std::map<int, double> mitres; std::map<int, int> deg; std::vector<Blend> made;
  std::vector<FaceUse> blends; double q = 1;                // q: centre side, +1 outside the material (concave edge)

  // several radii in one call: a law for each group of edges; law is the one of the edges in work
  std::vector<Law> laws; std::map<int, int> group; int now = 0;
  const Law &law_of(int e) const { return laws.empty() ? law : laws[group.at(e)]; }
  bool alike(const std::set<int> &edges) const { for (int e : edges) if (!laws.empty() && group.at(e) != group.at(*edges.begin())) return false; return true; }
  bool cham = false; Cut cut; bool uneven_cut() const { return cut.angle || !cut.on.empty() || val(cut.d) != val(cut.other); }
  Filleter(Model &m_, const Solid &s, Law l, bool whole = true) : m(m_), S(s), law(l) {      // whole: false if only the chains are asked for
    if (whole) { Body b; b.solids = {s}; L = m.bbox(b).diag(); tol = 1e-7 * L; }
    for (auto &sh : s.shells) for (auto &u : sh) { sg[u.f] = u.sign; for (auto &lo : m.F[u.f].loops) for (auto &h : lo) { ef[h.e].push_back(u.f); ve[m.E[h.e].v0].insert(h.e); ve[m.E[h.e].v1].insert(h.e); } }
  }
  double rmax = 0;                                          // largest radius
  std::map<int, int> cont;                                  // NURBS surfaces continued past their boundary: the ball rolls on at the ends of an edge
  int sid(int f) { const int i = m.F[f].surf; if (m.surfs[i].type != ST::Nurbs) return i; if (part >= 0) { auto &c = halves[{i, now_edge, part}]; if (!c) c = 1 + one_ended(i); return c - 1; } auto it = cont.find(i); return it != cont.end() ? it->second : cont[i] = continued_surface(m, i, std::max(4 * rmax, reach_on)); }
  // One wall can run around the whole outline, as that of an aerofoil. Its continuations past both ends of the edge cross each other behind a thin trailing edge, and the nearest point is on the wrong one.
  // one_way: every end of a blend then has a surface of its own, that goes on straight past this end only. part: the end in work, by the rays of the centres past the ends; now_edge: the edge
  bool one_way = false; int part = -1, now_edge = -1; V3 ray[2][2], tip[2]; std::map<std::array<int, 3>, int> halves;
  void pick(const V3 &X) { if (now_edge < 0) return; double d[2]; for (int k = 0; k < 2; k++) { const V3 q = X - ray[k][0]; d[k] = norm(q - ray[k][1] * std::max(0.0, dot(q, ray[k][1]))); } part = d[0] <= d[1] ? 0 : 1; }
  int one_ended(int i) { const auto &S = m.ev().surf(i); const V2 a = project(S, tip[part]), b = project(S, tip[1 - part]); const double u[4] = {(*S.ku)[S.pu], (*S.ku)[S.nu], (*S.kv)[S.pv], (*S.kv)[S.nv]}; int but = 0; for (int k = 0; k < 4; k++) { const double e = 1e-6 * (u[k | 1] - u[k & ~1]); if (std::fabs((k < 2 ? b.u : b.v) - u[k]) < e && std::fabs((k < 2 ? a.u : a.v) - u[k]) > e) but |= 1 << k; } return straightened_surface(m, i, std::max(4 * rmax, reach_on), but); }
  double reach_on = 0;                                      // where the blends of a sharp corner meet: further out than 4 radii
  const Surf<double> &surf(int f) { const int i = sid(f); return m.ev().surf(i); }      // sid() may add expressions, ev() has to come after it
  V3 outward(int f, const V3 &X) { pick(X); const auto &s = surf(f); V2 c = project(s, X); return s.normal(c.u, c.v) * double(sg.at(f)); }
  bool smooth(int e) { auto it = smooth_.find(e); if (it != smooth_.end()) return it->second; auto &f = ef[e]; bool r = f.size() == 2; for (double t : {0.27, 0.64}) { V3 X = m.epoint(e, t); if (r && norm(cross(outward(f[0], X), outward(f[1], X))) > 1e-6) r = false; } return smooth_[e] = r; }
  double side(int f, const V3 &X) { pick(X); return dot(outward(f, X), away(surf(f), X)) > 0 ? 1 : -1; }
  V3 leaving(int e, int v) { bool a = m.E[e].v0 == v; return unit(m.etangent(e, a ? 0 : 1)) * (a ? 1.0 : -1.0); }
  int other(int e, int v) { return m.E[e].v0 == v ? m.E[e].v1 : m.E[e].v0; }

  // point on all surfaces nearest to X, optionally in a plane; false if there is none
  bool solve(const std::vector<Surf<double>> &su, V3 &X, const V3 *o = nullptr, const V3 *n = nullptr, V2 *foot = nullptr) {      // foot: chart positions for near_to(), one for each surface
    double d = 0, far = 0; const int k = (int)su.size() + (o ? 1 : 0); V3 N[8]; double h[8]; if (k > 8) fail("more than seven faces meet at a ball"); bool sure = true; for (auto &s : su) if (s.type == ST::Nurbs || s.type == ST::Apex) sure = false;
    for (int it = 0; it < 60; it++) {
      far = 0; for (size_t i = 0; i < su.size(); i++) { h[i] = near_to(su[i], X, N[i], foot ? foot + i : nullptr); if (!(dot(N[i], N[i]) > 0.5)) return false; far = std::max(far, std::fabs(h[i])); } if (o) N[k - 1] = *n, h[k - 1] = dot(*n, X - *o), far = std::max(far, std::fabs(h[k - 1]));
      if (it && d < 1e-15 * (L + norm(X))) break;
      V3 s; double D = 0; if (k == 3) { const V3 a = cross(N[1], N[2]); D = dot(N[0], a); if (std::fabs(D) > 0.05) s = (a * h[0] + cross(N[2], N[0]) * h[1] + cross(N[0], N[1]) * h[2]) * (1 / D); }
      if (const double c = k == 2 ? dot(N[0], N[1]) : 1; std::fabs(c) < 0.99) D = 1, s = (N[0] * (h[0] - c * h[1]) + N[1] * (h[1] - c * h[0])) * (1 / (1 - c * c));      // the shortest step to both
      if (!(std::fabs(D) > 0.05)) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; for (int c = 0; c < k; c++) { g += N[c] * h[c]; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += N[c][i] * N[c][j]; } pinv_solve(A, B); for (int i = 0; i < 3; i++) s[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z; }
      X = X - s; d = norm(s); if (!(d < 10 * L)) return false; if (sure && std::fabs(D) > 0.05 && d < 1e-9 * L) { far = 0; break; } }      // Newton: the next step would be of the order of the square of this one
    return far < 1e-3 * tol;
  }

  // surface made of the normals of the faces along a smooth edge
  Surf<Expr> wall(int e, int f) {
    const Edge E = m.E[e]; const auto &two = ef.at(e); if (E.curve < 0 || m.curves[E.curve].type == CT::Nurbs || surf(two[0]).type == ST::Nurbs || surf(two[1]).type == ST::Nurbs) { Body b; b.solids = {S}; return normal_wall(m, b, e, f, sg.at(f), 3 * rmax); } const Curve<Expr> c = m.curves[E.curve]; const Surf<Expr> s = m.surfs[m.F[f].surf]; Surf<Expr> w;
    if (c.type == CT::Line) { w.type = ST::Plane; w.o = c.o; w.ex = c.ex; w.ey = away(s, c.o + c.ex * Expr(0.5 * (E.t0 + E.t1))); return w; }
    if (c.type != CT::Ellipse || std::fabs(val(c.a) - val(c.b)) > 1e-12 * L) fail("a smooth seam that crosses the edge must be a line or a circle");
    w.o = c.o; w.ex = c.ex; w.ey = c.ey; w.ez = cross(c.ex, c.ey); E3 n = away(s, c.o + c.ex * c.a); Expr a = dot(n, w.ez), b = dot(n, w.ex);
    if (std::fabs(val(a)) < 1e-9) { w.type = ST::Plane; return w; }
    w.type = ST::Cone; w.a = c.a; w.b = std::fabs(val(b)) < 1e-9 ? Expr(0.0) : b / a; w.u0 = E.t0; w.u1 = E.t1; w.v0 = -L; w.v1 = L; return w;
  }

  std::vector<Surf<double>> centre_surfs(const std::set<int> &fs, double r, const V3 &X, const V3 *C = nullptr) { std::vector<Surf<double>> R; for (int f : fs) { const double d = cham ? 0 : side(f, X) * q * r; if (C) pick(*C); R.push_back(cham ? surf(f) : moved(surf(f), d)); const auto &s = R.back(); if ((s.type == ST::Sphere && s.a < tol) || (s.type == ST::Torus && s.b < tol)) fail("the radius is larger than the radius of a face"); } return R; }
  std::map<std::pair<int, int>, int> cache;                 // (surface, side) -> centre surface for a constant radius
  int centre_surf(int f, const Expr &r, const V3 &X, const V3 &C) { if (cham) return sid(f); double s = side(f, X) * q; pick(C); const int si = sid(f); auto key = std::make_pair(si, (s > 0 ? 1 : -1) * (now + 1)); if (law.constant) { auto it = cache.find(key); if (it != cache.end()) return it->second; } int i = m.add_surf(moved(m.surfs[si], r * Expr(s))); if (law.constant) cache[key] = i; return i; }
  // Ball that touches the faces, with the radius of the law at its own centre; more: further surfaces that hold the centre. slope: 1 - dr/d(centre) along
  // the centres of growing balls, for the exact derivative of the radius.
  bool ball(const std::set<int> &fs, const V3 &ref, V3 &X, double &r, const V3 *o = nullptr, const V3 *n = nullptr, const std::vector<Surf<double>> &more = {}, double *slope = nullptr) {
    const V3 X0 = X;     auto at = [&](double q) { auto su = centre_surfs(fs, q, ref, &X0); su.insert(su.end(), more.begin(), more.end()); return solve(su, X, o, n); };
    if (law.constant) { r = val(law.r0); return at(r); } locate_law(X); r = law.at(X);
    for (int it = 0; it < 40; it++) { if (!(r > 0)) fail("the radius must be positive along the whole edge"); if (!at(r)) return false; locate_law(X);
      double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; auto row = [&](const V3 &k, double z) { g += k * z; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += k[i] * k[j]; };
      for (int f : fs) row(away(surf(f), X), side(f, ref) * q); for (auto &s : more) { const V2 c = project(s, X); row(s.normal(c.u, c.v), 0); } if (o) row(*n, 0); pinv_solve(A, B); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z;
      const double k = 1 - dot(law.grad(X), h), e = law.at(X) - r; if (!(k > 1e-3)) fail("the radius changes too fast along the edge"); if (slope) *slope = k; if (std::fabs(e) < 1e-15 * L) return true; r += e / k; }
    return false; }
  // the reason where the ball is larger than a hollow cylinder that it has to roll in, as a floor radius in a pocket with smaller corners
  void narrow(const std::set<int> &fs, const V3 &ref) { for (int f : fs) { const auto &s = surf(f); if (cham || s.type != ST::Cone || std::fabs(s.b) > 1e-12 || side(f, ref) * q > 0) continue; const double r = law.constant ? val(law.r0) : law.at(ref); char t[200]; if (r > s.a * (1 + 1e-9)) { std::snprintf(t, sizeof t, "the radius %.6g is larger than the radius %.6g of the rounded corner at %s, where the ball does not fit in: %.6g is the largest that fits there", r, s.a, where(ref).c_str(), s.a); fail(t); } } }
  int ball_vertex(const std::set<int> &fs, const V3 &ref, V3 X, Expr &r, const std::vector<int> &more, const V3 *o = nullptr, const V3 *n = nullptr) {
    double r0, k = 1; std::vector<Surf<double>> ms; for (int i : more) ms.push_back(m.ev().surf(i)); if (!ball(fs, ref, X, r0, o, n, ms, &k)) { narrow(fs, ref); fail("no ball of this radius touches all faces, near (" + std::to_string(ref.x) + ", " + std::to_string(ref.y) + ", " + std::to_string(ref.z) + ")"); }
    auto vertex = [&](const Expr &q) { std::vector<int> id; for (int f : fs) id.push_back(centre_surf(f, q, ref, X)); id.insert(id.end(), more.begin(), more.end()); return implicit(id, {}, X); }; if (law.constant) { r = law.r0; return vertex(r); }
    r = Expr(r0) + (law.at(m.vexpr(vertex(Expr(r0)))) - Expr(r0)) / Expr(k); return vertex(r); }      // one Newton step: exact value and first derivative
  // position along the chain that carries a law through points
  int here = -1;                                            // edge of the current blend
  double place(int e, const V3 &X) { const auto &path = law.path; for (size_t i = 0; i < path.size(); i++) if (path[i].e == e) { double f; m.eproject(e, X, f); return i + (path[i].fwd ? f : 1 - f); } return 0; }
  void locate_law(const V3 &X) { if (law.P.empty() || here < 0) return; const auto &knot = law.knot; const double p = place(here, X); int k = (int)knot.size() - 1; while (k > 0 && p < knot[k]) k--; if (p < knot[0]) k = law.closed ? (int)knot.size() - 1 : 0; law.seg = law.closed ? k : std::min(k, (int)knot.size() - 2); }
  // work with the law of another edge
  template <class F> auto as_edge(int e, F f) { const Law own = law; const int h = here; law = law_of(e); here = e; auto r = f(); law = own; here = h; return r; }
  // The given points that lie on a chain, in its order. A corner where one ball touches all faces has the given radius at the centre of that ball, so that all blends there share it.
  Law through_points(const Law &given, const std::vector<Step> &ch, bool closed, std::vector<bool> &used) {
    std::vector<std::pair<double, int>> at; const double nc = (double)ch.size(); const int first = ch[0].fwd ? m.E[ch[0].e].v0 : m.E[ch[0].e].v1, last = ch.back().fwd ? m.E[ch.back().e].v1 : m.E[ch.back().e].v0;
    for (int i = 0; i < (int)given.P.size(); i++) { const V3 X = val(given.P[i]); double best = 1e300, p = 0; for (size_t k = 0; k < ch.size(); k++) { double f; const double d = m.eproject(ch[k].e, X, f); if (d < best - tol) best = d, p = k + (ch[k].fwd ? f : 1 - f); } if (best > 10 * tol) continue; used[i] = true; if (closed && p > nc - 1e-7) p = 0; at.push_back({p, i}); if (!closed && first == last && p < 1e-7) at.push_back({nc, i}); }
    const int n = (int)at.size(); std::sort(at.begin(), at.end()); for (int i = 1; i < n; i++) if (at[i].first - at[i - 1].first < 1e-6) fail("two points of the radius law coincide, near " + where(val(given.P[at[i].second])));
    const int bare = n < 1 || at[0].first > 1e-6 ? first : last; if (closed ? n < 2 : n < 1 || at[0].first > 1e-6 || at[n - 1].first < nc - 1e-6) fail(closed ? "the closed chain of edges at " + where(m.epoint(ch[0].e, 0.5)) + " needs two points of the radius law or more" : std::string(deg[bare] > 1 ? "where edges meet at a corner, the radius law needs a point" : "the first and the last point of the radius law must be the ends of the edges") + ": there is none at " + where(m.V[bare].x));
    Law l = given; l.path = ch; l.P.resize(n); l.T.resize(n); l.r.resize(n); l.m.resize(n);
    for (int i = 0; i < n; i++) { const int k = std::min((int)at[i].first, (int)ch.size() - 1), v = closed ? -1 : i == 0 ? first : i == n - 1 ? last : -1; const double f = at[i].first - k; const Step &s = ch[k]; l.P[i] = given.P[at[i].second]; l.r[i] = given.r[at[i].second]; l.knot.push_back(at[i].first); l.T[i] = tangent(s, l.P[i], m.etangent(s.e, s.fwd ? f : 1 - f) * (s.fwd ? 1.0 : -1.0)); if (auto c = corners.find(v); c != corners.end()) l.P[i] = m.vexpr(c->second.vc); }
    const int ns = closed ? n : n - 1; std::vector<Expr> len, d; for (int i = 0; i < ns; i++) { const int j = (i + 1) % n; len.push_back((dot(l.P[j] - l.P[i], l.T[i]) + dot(l.P[j] - l.P[i], l.T[j])) * Expr(0.5)); if (!(dot(val(l.P[j] - l.P[i]), val(l.T[i])) > 0 && dot(val(l.P[j] - l.P[i]), val(l.T[j])) > 0)) fail("the edges turn by more than a right angle between two points of the radius law, near " + where(val(l.P[i])) + ": give more points, or smaller radii at the corners"); d.push_back((l.r[j] - l.r[i]) / len[i]); }
    for (int i = 0; i < n; i++) { const int a = i ? i - 1 : closed ? n - 1 : 0, b = i < ns ? i : ns - 1; l.m[i] = a == b ? d[a] : (d[a] * len[b] + d[b] * len[a]) / (len[a] + len[b]); } l.closed = closed; return l; }
  // The chain with those that go on where the edge changes from convex to concave: one law holds for all of them
  std::vector<Step> whole(const std::vector<std::pair<std::vector<Step>, bool>> &chains, size_t k) {
    std::vector<Step> ch = chains[k].first; std::set<size_t> have{k}; auto start = [&](const Step &s) { return s.fwd ? m.E[s.e].v0 : m.E[s.e].v1; }; auto end = [&](const Step &s) { return s.fwd ? m.E[s.e].v1 : m.E[s.e].v0; };
    for (bool more = true; more;) { more = false; for (size_t i = 0; i < chains.size() && !more; i++) { if (have.count(i) || chains[i].second) continue; std::vector<Step> c = chains[i].first; for (int turn = 0; turn < 2 && !more; turn++) {
          if (end(ch.back()) == start(c[0]) && pointed(start(c[0]))) ch.insert(ch.end(), c.begin(), c.end()), more = true; else if (end(c.back()) == start(ch[0]) && pointed(start(ch[0]))) ch.insert(ch.begin(), c.begin(), c.end()), more = true;
          std::reverse(c.begin(), c.end()); for (auto &s : c) { const int one = s.one; s = step(s.e, !s.fwd); s.one = 1 - one; } } if (more) have.insert(i); } } return ch; }
  // a law of its own for every chain
  void share_points(const std::vector<std::pair<std::vector<Step>, bool>> &chains) {
    const Law given = law; const int n = (int)given.P.size(); std::vector<bool> used(n, false); now = (int)chains.size();
    for (auto &c : deg) { const int v = c.first; if (c.second < 3 || c.second != (int)ve[v].size() || by_patch.count(v)) continue; for (int i = 0; i < n; i++) if (norm(val(given.P[i]) - m.V[v].x) < 10 * tol) {
        std::set<int> fs; int up = 0; for (int e : ve[v]) { up += convexity(step(e, true)) < 0; for (int f : ef[e]) fs.insert(f); } if ((up && up != c.second) || (int)fs.size() != c.second) break;
        law = Law{given.r[i], E3(), true}; q = up ? -1 : 1; V3 X; double r; now++; if (common_ball(fs, m.V[v].x, X, r) && (c.second == 3 || stays(fs, X, r))) { auto &k = corners[v]; k.q = q; k.vc = ball_vertex(fs, m.V[v].x, X, k.r, {}); } break; } }
    law = given; for (size_t k = 0; k < chains.size(); k++) { for (auto &s : chains[k].first) group[s.e] = (int)k; laws.push_back(through_points(given, chains[k].second ? chains[k].first : whole(chains, k), chains[k].second, used)); }
    for (int i = 0; i < n; i++) if (!used[i]) fail("point " + std::to_string(i + 1) + " of the radius law does not lie on the edges"); }
  int implicit(const std::vector<int> &su, const std::vector<int> &cu, const V3 &X) { Vertex v; v.x = X; v.surfs = su; v.curves = cu; m.V.push_back(v); int i = (int)m.V.size() - 1; V3 Y = m.ev().vertex(i); if (norm(Y - X) > 10 * tol) fail("the ball position is not unique"); m.V[i].x = Y; return i; }
  template <class T> Vec3<T> touch(const Surf<T> &s, double sd, const Vec3<T> &C, const T &r) { return C - away(s, C) * (r * T(sd * q)); }

  // ------------------------------------------------------------------------------------------------ chains
  bool continues(int e, int v, int &g) { if (ve[v].size() < 2) return false; V3 t = leaving(e, v) * -1.0; for (int k : ve[v]) if (k != e && !smooth(k) && dot(leaving(k, v), t) > 1 - std::max(1e-8, 0.5 * joint_angle * joint_angle) && (convexity(step(k, true)) < 0) == (convexity(step(e, true)) < 0) && !joint(v, e, k)) { g = k; return true; } return false; }
  // Edges that go on in one direction, but whose faces turn a little at the third edge, as at the joints of a loft that is not quite smooth. It is a corner: every blend is that of its own
  // faces, continued, and both end at their common curve.
  bool joint(int v, int e, int k) { if (ve[v].size() != 3) return false; for (int x : ve[v]) if (x != e && x != k) return ef[x].size() == 2 && ef[x][0] != ef[x][1] && !smooth(x) && opening(x, v) > joint_angle; return false; }
  double opening(int e, int v) { return opening(e, m.V[v].x); }
  double opening(int e, const V3 &X) { const V3 a = outward(ef[e][0], X), c = outward(ef[e][1], X); return std::atan2(norm(cross(a, c)), dot(a, c)); }
  // the turn of the face g against the faces f at a vertex; large where it does not continue one of them
  double turn(int v, const int *f, int g) { const V3 X = m.V[v].x, n = outward(g, X); double r = 9; for (int z = 0; z < 2; z++) { const V3 a = outward(f[z], X); r = std::min(r, std::atan2(norm(cross(a, n)), dot(a, n))); } return r; }
  Step step(int e, bool fwd) {
    if (ef[e].size() != 2 || ef[e][0] == ef[e][1]) fail("an edge must join two different faces of the solid"); Step s{e, fwd, {-1, -1}};
    for (int f : ef[e]) for (auto &l : m.F[f].loops) for (auto &h : l) if (h.e == e) { bool along = (h.rev == (sg[f] < 0)) == fwd; s.f[along ? 0 : 1] = f; }
    if (s.f[0] < 0 || s.f[1] < 0) fail("the solid is not oriented"); return s;
  }
  // side of a step that carries the first distance; the steps of a chain agree
  void sides(std::vector<Step> &ch) { if (cut.on.empty()) return; int o = -1; for (auto &s : ch) { const bool a = cut.on.count(s.f[0]), b = cut.on.count(s.f[1]); if (a == b) continue; if (o >= 0 && o != (a ? 0 : 1)) fail("the faces for the first distance change sides along an edge chain"); o = a ? 0 : 1; } if (o < 0) fail("exactly one of the two faces at an edge must be selected for the first distance"); for (auto &s : ch) s.one = o; }
  // distance on the second face of a chamfer given by an angle, for flat faces
  double reach(int e) { const V3 X = m.epoint(e, 0.5), a = outward(ef[e][0], X), b = outward(ef[e][1], X); const double t = PI - std::acos(std::min(1.0, std::max(-1.0, dot(a, b)))), al = val(cut.other); return al + t < PI - 1e-3 ? val(cut.d) * std::sin(al) / std::sin(PI - al - t) : 0; }
  double convexity(const Step &s) { V3 X = m.epoint(s.e, 0.5), t = unit(m.etangent(s.e, 0.5)) * (s.fwd ? 1.0 : -1.0), n = outward(s.f[0], X); return dot(cross(n, t), outward(s.f[1], X)); }     // cross(n, t) points into the left face

  // the given edges and those that continue them smoothly; all: seams between tangent faces are left out
  std::set<int> chosen(const std::vector<int> &edges, bool all) {
    std::set<int> todo; for (int e : edges) { if (!ef.count(e)) continue; if (smooth(e)) { if (all) continue; fail("the faces are already tangent at the edge at " + where(m.epoint(e, 0.5)) + ": leave it out of the selection, or give min_angle to skip tangent edges and seams"); } todo.insert(e); }
    for (std::vector<int> st(todo.begin(), todo.end()); !st.empty();) { int e = st.back(), g; st.pop_back(); for (int v : {m.E[e].v0, m.E[e].v1}) if (continues(e, v, g) && todo.insert(g).second) st.push_back(g); }
    return todo; }
  // corners of three chosen edges that are not all convex or all concave
  std::set<int> mixed(const std::set<int> &todo) { std::map<int, std::array<int, 2>> n; for (int e : todo) for (int v : {m.E[e].v0, m.E[e].v1}) n[v][convexity(step(e, true)) < 0]++; std::set<int> r; for (auto &x : n) if (x.second[0] && x.second[1] && x.second[0] + x.second[1] == 3 && ve[x.first].size() == 3) r.insert(x.first); return r; }
  // Order of the edges. Where all three edges at a corner are filleted and one is convex and two are concave, or the reverse, that one comes
  // first: its end is an arc that joins the other two smoothly, and they continue along it.
  // Edges that meet elsewhere are filleted together.
  std::vector<std::vector<int>> stages(const std::set<int> &todo) {
    std::map<int, std::vector<int>> at; for (int e : todo) at[m.E[e].v0].push_back(e), at[m.E[e].v1].push_back(e); std::map<int, int> rank; std::vector<std::pair<int, int>> after, same;
    for (auto &v : at) { std::vector<int> k[2]; if (v.second.size() == 3 && ve[v.first].size() == 3 && !by_patch.count(v.first)) for (int e : v.second) k[convexity(step(e, true)) < 0 ? 0 : 1].push_back(e);
      // of three radii of one sign, a single larger one goes first: the others follow its end as a chain
      if (k[0].empty() != k[1].empty() && !laws.empty()) { int one = -1; for (int i = 0; i < 3; i++) { const int a = v.second[(i + 1) % 3], c = v.second[(i + 2) % 3]; if (group.at(a) == group.at(c) && group.at(v.second[i]) != group.at(a) && val(law_of(v.second[i]).r0) > val(law_of(a).r0) * (1 + 1e-9)) one = i; }
        // two larger ones, as at the floor of a pocket: they go first, and the ball of the small one rolls on down the edge between them
        for (int i = 0; i < 3 && one < 0; i++) { const int a = v.second[(i + 1) % 3], c = v.second[(i + 2) % 3]; if (group.at(a) == group.at(c) && val(law_of(v.second[i]).r0) < val(law_of(a).r0) * (1 - 1e-9)) { after.push_back({a, v.second[i]}); same.push_back({a, c}); one = 3; } } if (one == 3) continue; if (one >= 0) { for (int i = 0; i < 3; i++) if (i != one) after.push_back({v.second[one], v.second[i]}); same.push_back({v.second[(one + 1) % 3], v.second[(one + 2) % 3]}); continue; } }
      if (k[0].empty() || k[1].empty()) { for (int e : v.second) same.push_back({v.second[0], e}); continue; } const int one = k[0].size() == 1 ? 0 : 1; for (int e : k[1 - one]) after.push_back({k[one][0], e}); }
    for (int e : todo) rank[e] = 0; bool ch = true; for (size_t it = 0; ch; it++) { ch = false; if (it > todo.size()) fail("corners with convex and concave edges depend on each other: fillet the edges in several steps"); for (auto &x : after) if (rank[x.second] <= rank[x.first]) rank[x.second] = rank[x.first] + 1, ch = true;
      for (auto &x : same) if (rank[x.first] != rank[x.second]) rank[x.first] = rank[x.second] = std::max(rank[x.first], rank[x.second]), ch = true; }
    std::vector<std::vector<int>> r; for (auto &x : rank) { if ((int)r.size() <= x.second) r.resize(x.second + 1); r[x.second].push_back(x.first); } r.erase(std::remove_if(r.begin(), r.end(), [](const auto &x) { return x.empty(); }), r.end()); return r; }

  void run(const std::vector<int> &edges, bool all) {
    std::set<int> todo = chosen(edges, all);
    for (int e : todo) deg[m.E[e].v0]++, deg[m.E[e].v1]++;
    // blends around a sharp corner between two walls (a trailing edge) meet at r / sin(half the angle) from it: the walls have to be continued so far without a break
    for (auto &q : deg) if (q.second == 2 && ve[q.first].size() == 3) for (int e : ve[q.first]) if (!todo.count(e) && ef[e].size() == 2 && !smooth(e)) { const V3 X = m.V[q.first].x; auto n = [&](int f) { const auto &s = m.ev().surf(m.F[f].surf); const V2 c = project(s, X); return s.normal(c.u, c.v) * double(sg.at(f)); }; const double c = std::sqrt(std::max(0.0, 0.5 * (1 + dot(n(ef[e][0]), n(ef[e][1]))))); reach_on = std::max(reach_on, std::min(40.0, 1.5 / std::max(c, 1e-3)) * rmax); }
    if (reach_on > 4 * rmax) cont.clear();
    std::vector<std::pair<std::vector<Step>, bool>> chains; while (!todo.empty()) {
      int e = *todo.begin(), g; std::vector<Step> ch; int v0 = m.E[e].v0, v = v0; int cur = e; std::set<int> seen{e};           // walk back to the start of the chain
      while (continues(cur, v, g) && todo.count(g) && !seen.count(g)) { seen.insert(g); cur = g; v = other(cur, v); }
      bool closed = continues(cur, v, g) && seen.count(g); int start = v; do { ch.push_back(step(cur, m.E[cur].v0 == v)); todo.erase(cur); v = other(cur, v); if (v == start) break; } while (continues(cur, v, cur) && todo.count(cur));
      if (closed && v != start) fail("the chain of edges at " + where(m.epoint(e, 0.5)) + " runs into itself");      // a chain that is not closed can still end at the corner where it starts: a sharp trailing edge
      sides(ch); chains.push_back({ch, closed});
    }
    if (!law.P.empty()) share_points(chains); for (auto &c : chains) chain(c.first, c.second);
    for (auto &b : mitres) mitre(b.first);
    for (int v : caps) cham ? cap(v) : open_patch(v);
    for (auto &b : made) placed(b.st.e, [&] { finish(b); });
    for (auto &c : corners) ball(c.second);
  }

  // filleted edges at a vertex: two with a sharp third edge, or all edges, where one ball touches all faces or a patch joins the blends
  void corner(int v, Node &N, const Step &st) {
    const int n = (int)ve[v].size(); std::set<int> fs; bool sharp = true; for (int e : ve[v]) { if (smooth(e)) sharp = false; for (int f : ef[e]) fs.insert(f); } const bool all = deg[v] == n;
    if (!sharp || (int)fs.size() != n || n < 3 || (n > 3 && !all)) fail(!sharp ? "filleted edges meet at a vertex with a smooth edge: if it divides a plane, merge the faces with unify() first" : n > 3 && !all ? "where more than three edges meet at a corner, all of them must be filleted" : "filleted edges can only meet where as many faces as sharp edges meet");
    if (deg[v] == 2) { N.open = true; N.mitre = v; auto it = mitres.find(v); if (it == mitres.end()) mitres[v] = q; else if (it->second != q) fail(cham ? "convex and concave filleted edges meet at a corner with a sharp third edge: fillet that edge too" : "convex and concave filleted edges meet at a corner with a sharp third edge: fillet that edge too, or use several steps"); return; }
    if (cham) { N.open = N.cap = true; if (!std::count(caps.begin(), caps.end(), v)) caps.push_back(v); return; }
    if (!corners.count(v) && !back.count({v, st.e})) { bool same = !by_patch.count(v) && alike(ve[v]); for (int e : ve[v]) if (convexity(step(e, true)) * q < 0) same = false; V3 X; double r; if (same && common_ball(fs, m.V[v].x, X, r) && (n == 3 || stays(fs, X, r))) { auto &c = corners[v]; c.q = q; c.vc = ball_vertex(fs, m.V[v].x, X, c.r, {}); } else open_corner(v); }
    if (auto it = corners.find(v); it != corners.end()) { N.corner = v; N.vc = it->second.vc; N.r = it->second.r; N.C = m.V[N.vc].x; return; }
    N.open = N.cap = true; if (!std::count(caps.begin(), caps.end(), v)) caps.push_back(v); }
  bool common_ball(const std::set<int> &fs, const V3 &V, V3 &X, double &r) { V3 h; for (int f : fs) h += outward(f, V); h = unit(h); double w = 1; for (int f : fs) w = std::min(w, dot(h, outward(f, V))); X = V + h * (q * law.at(V) / std::max(0.1, w)); return ball(fs, V, X, r); }
  V3 ball_centre(const std::set<int> &fs, const V3 &V) { V3 X; double r; if (!common_ball(fs, V, X, r)) fail("no ball of this radius touches the three faces of a corner"); return X; }
  // more than three faces: does the ball touch all of them for all parameter values?
  bool stays(const std::set<int> &fs, const V3 &X, double r) { if (near.empty()) near = varied(m, L); for (auto &E : near) { std::vector<Surf<double>> su; for (int f : fs) su.push_back(moved(E->surf(m.F[f].surf), side(f, X) * q * r)); V3 Y = X; if (!solve(su, Y)) return false; } return true; }

  // ------------------------------------------------------------------------------------------------ corners without a common ball
  // Every blend ends some way before the corner. On each face a curve goes on from one contact curve to the next, tangent to both, and a patch tangent to all blends and
  // faces closes the hole.
  std::map<std::pair<int, int>, Expr> back;                 // (vertex, edge) -> distance from the vertex to the ends of the contact curves
  std::set<int> by_patch;                                   // corners of three edges where the order of stages() is not possible
  FillReport rep;                                           // largest errors of the patches
  // The contact lines at the distances a and b from two edges with the angle phi between them cross at the way a cot(phi / 2) + (b - a) / sin(phi) along the first edge. The
  // blends end behind the crossings on both faces, further away where a sharp angle would make the curve on the face tight; all is smooth in the parameters, and finite where the edges are nearly in line.
  void open_corner(int v) {
    const E3 V = m.vexpr(v); struct End { int e; Step st; E3 d, in[2]; Expr s; }; std::vector<End> E; Expr mean(0.0);
    for (int e : ve[v]) { End x; x.e = e; x.st = step(e, m.E[e].v0 == v); x.d = tangent(x.st, V, leaving(e, v)); const E3 a = outer(x.st.f[0], V), b = outer(x.st.f[1], V); const Expr c = dot(a, b); if (!(val(c) > -0.999)) fail("an edge at a corner is too sharp for a patch"); x.in[0] = into(0, a, x.d); x.in[1] = into(1, b, x.d); x.s = as_edge(e, [&] { locate_law(m.V[v].x); return law.at(V); }) * sqrt((Expr(1.0) - c) / (Expr(1.0) + c)); mean = mean + x.s; E.push_back(x); }
    mean = mean / Expr((double)E.size()); auto larger = [&](const Expr &a, const Expr &b) { const Expr d = a - b, w = mean * Expr(0.2); return (a + b + sqrt(d * d + w * w)) * Expr(0.5); };
    for (auto &x : E) { Expr on[2], more[2]; for (int z = 0; z < 2; z++) { const End *y = nullptr; int k = 0; for (auto &o : E) if (o.e != x.e && (o.st.f[0] == x.st.f[z] || o.st.f[1] == x.st.f[z])) y = &o, k++; if (k != 1) fail("a face touches a corner twice"); const Expr c = dot(x.d, y->d), sn = dot(y->d, x.in[z]); if (!(val(c) < 0.9999)) fail("two edges at a corner are nearly parallel");
        const Expr cot = sn / (Expr(1.0) - c); more[z] = mean * cot * Expr(0.6); on[z] = x.s * cot + (y->s - x.s) * sn / (sn * sn + Expr(0.01)); }
      const Expr need = larger(larger(on[0], on[1]), Expr(0.0)), free = larger(larger(more[0], more[1]), mean * Expr(0.7));
      const int w = other(x.e, v); if (w == v) fail("an edge returns to the same corner"); const Expr room = norm(V - m.vexpr(w)) * Expr(deg[w] > 1 ? 0.48 : 0.9) - need; if (!(val(room) > 0.05 * val(mean))) fail("the radius is too large: the edge at " + where(m.epoint(x.e, 0.5)) + " is too short for the corners at its ends");
      const Expr D = need + free * room / (free + room); back[{v, x.e}] = sqrt(D * D + x.s * x.s); } }
  std::string where(const V3 &x) const { char t[96]; std::snprintf(t, sizeof t, "(%.6g, %.6g, %.6g)", x.x, x.y, x.z); return t; }
  // nearest point of the surface of a face, with its exact derivatives
  E3 foot(int f, const E3 &X) {
    const Surf<Expr> S0 = m.surfs[sid(f)]; const Surf<double> s = surf(f); if (s.type != ST::Nurbs) return X - normal_distance(S0, X);
    const V2 c = project(s, val(X)); V3 d[3][3]; s.derivs(c.u, c.v, 2, d); E3 Y, a, b; S0.d1_fixed(c.u, c.v, Y, a, b); const E3 g = Y - X; const V3 g0 = val(g); const double h00 = dot(d[1][0], d[1][0]) + dot(g0, d[2][0]), h01 = dot(d[1][0], d[0][1]) + dot(g0, d[1][1]), h11 = dot(d[0][1], d[0][1]) + dot(g0, d[0][2]), D = h00 * h11 - h01 * h01; if (!(D > 0)) fail("the corner is too large for the curvature of a face");
    const Expr p = dot(g, a), t = dot(g, b); return Y + a * ((t * Expr(h01) - p * Expr(h11)) / Expr(D)) + b * ((p * Expr(h01) - t * Expr(h00)) / Expr(D)); }
  // the same as numbers
  V3 foot(int f, const V3 &X) { const Surf<double> &s = surf(f); if (s.type != ST::Nurbs) return X - normal_distance(s, X); const V2 c = project(s, X); return s.eval<double>(c.u, c.v); }
  template <class T> static Vec3<T> normal_distance(const Surf<T> &s, const Vec3<T> &X) {      // way from the surface to X, along its normal
    const Vec3<T> q = X - s.o; switch (s.type) {
      case ST::Plane: { const Vec3<T> n = unit(cross(s.ex, s.ey)); return n * dot(n, q); }
      case ST::Sphere: { const T l = norm(q); return q * ((l - s.a) / l); }
      case ST::Cone: { const T z = dot(q, s.ez); const Vec3<T> e = q - s.ez * z; const T l = norm(e), w = T(1.0) / sqrt(T(1.0) + s.b * s.b); const Vec3<T> n = (e / l - s.ez * s.b) * w; return n * ((l - s.a - s.b * z) * w); }
      case ST::Torus: { const Vec3<T> e = q - s.ez * dot(q, s.ez), c = q - e * (s.a / norm(e)); const T l = norm(c); return c * ((l - s.b) / l); }
      default: fail("a corner at this type of face is not supported"); } }
  // curve through the points X(t), 0 <= t <= 1; X0: the same as numbers, for the trials
  template <class F, class F0> int on_face(int a, int b, F &&X, F0 &&X0) { double e = 0; std::vector<double> br; br = refined({0, 0.5, 1}, HOLE_DEG, 1e-13 * L + 1e-12 * norm(m.V[a].x - m.V[b].x), 4, [&](double t) { return std::vector<V3>{X0(t)}; }, e); if (e > 1e-9 * L) fail("the border of a corner could not be represented accurately enough"); const Pieces p(br, HOLE_DEG); std::vector<E3> y; for (double t : p.t) y.push_back(X(t)); y.front() = m.vexpr(a); y.back() = m.vexpr(b);
    Curve<Expr> c; c.type = CT::Nurbs; c.p = HOLE_DEG; c.k = std::make_shared<std::vector<double>>(p.K); c.cp = p(y); return m.add_curve(c); }
  void ball(Corner &c) {
    const E3 o = m.vexpr(c.vc); const V3 O = val(o); V3 h; for (auto &p : c.at) h += m.V[p.second].x - O; h = unit(h); V3 a = unit(cross(h, std::fabs(h.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b = cross(h, a);
    Surf<Expr> s; s.type = ST::Sphere; s.o = o; s.a = c.r; s.ex = cst(a); s.ey = cst(b); s.ez = cst(h); if (c.arcs.size() != c.at.size()) fail("internal: open corner");
    const int id = m.add_surf(s), f = m.add_face(id, {ring(c.arcs)}, {"fillet"}); const V3 X = O + h * val(c.r); const auto &d = m.ev().surf(id); V2 uv = project(d, X); blends.push_back({f, dot(d.normal(uv.u, uv.v), h) * -c.q > 0 ? 1 : -1}); }

  // crossing of two contact curves on a common face, near the ends ka and kb of the blends
  static void range(const Blend &B, int end, double &x0, double &h) { h = 0.5 * (B.u[1] - B.u[0]); x0 = end ? B.u[0] + h : B.u[0]; }
  V3 crossing(const Blend &A, int ka, int za, const Blend &B, int kb, int zb) {
    const auto &c0 = m.ev().curve(A.cid[za]), &c1 = m.ev().curve(B.cid[zb]); double x0, h0, x1, h1, best = 1e300, s0 = 0, s1 = 0; range(A, ka, x0, h0); range(B, kb, x1, h1); const int NS = 160; std::vector<V3> Y; for (int j = 0; j <= NS; j++) Y.push_back(c1.eval<double>(x1 + h1 * j / NS));
    for (int i = 0; i <= NS; i++) { V3 X = c0.eval<double>(x0 + h0 * i / NS); for (int j = 0; j <= NS; j++) { double e = norm(X - Y[j]); if (e < best) best = e, s0 = x0 + h0 * i / NS, s1 = x1 + h1 * j / NS; } }
    auto meet = [&](double &s0, double &s1) { for (int it = 0; it < 50; it++) { V3 a = c0.d1(s0), b1 = c1.d1(s1), r = c1.eval<double>(s1) - c0.eval<double>(s0); double aa = dot(a, a), ab = dot(a, b1), bb = dot(b1, b1), D = aa * bb - ab * ab; if (!(D > 1e-12 * aa * bb)) break; double u = (dot(a, r) * bb - dot(b1, r) * ab) / D, w = (dot(a, r) * ab - dot(b1, r) * aa) / D; s0 = std::min(x0 + h0, std::max(x0, s0 + u)); s1 = std::min(x1 + h1, std::max(x1, s1 + w)); if (std::fabs(u) + std::fabs(w) < 1e-15) break; } };
    double t0 = s0, t1 = s1; meet(s0, s1);
    // lines that cross at a small angle, as around a thin rounded edge, can cross again close by: the blends meet at the place that is nearer to the corner
    if (const V3 a = unit(c0.d1(s0)), c = unit(c1.d1(s1)); norm(cross(a, c)) < 0.3) { const V3 V = m.V[A.N[ka].mitre >= 0 ? A.N[ka].mitre : A.N[ka].at].x; const int NF = 40; const double w0 = std::max(h0 / NS, 0.1 * rmax / norm(c0.d1(t0))), w1 = std::max(h1 / NS, 0.1 * rmax / norm(c1.d1(t1))); double d = 1e300, e[3] = {0, 0, 0}, at[3] = {0, 0, 0}; for (int j = 0; j <= NF; j++) Y[j] = c1.eval<double>(std::min(x1 + h1, std::max(x1, t1 + 3 * w1 * (2.0 * j / NF - 1))));
      for (int i = 0; i <= NF + 1; i++) { e[0] = e[1]; e[1] = e[2]; at[0] = at[1]; at[1] = at[2]; e[2] = 1e300; const double u = std::min(x0 + h0, std::max(x0, t0 + 3 * w0 * (2.0 * i / NF - 1))); if (i <= NF) { const V3 X = c0.eval<double>(u); for (int j = 0; j <= NF; j++) if (const double q = norm(X - Y[j]); q < e[2]) e[2] = q, at[2] = std::min(x1 + h1, std::max(x1, t1 + 3 * w1 * (2.0 * j / NF - 1))); }
        if (i < 2 || e[1] > e[0] || e[1] > e[2]) continue; double u0 = std::min(x0 + h0, std::max(x0, t0 + 3 * w0 * (2.0 * (i - 1) / NF - 1))), u1 = at[1]; meet(u0, u1); const V3 X = c0.eval<double>(u0); if (norm(c1.eval<double>(u1) - X) < tol && norm(X - V) < d) d = norm(X - V), s0 = u0, s1 = u1; } }
    if (norm(c1.eval<double>(s1) - c0.eval<double>(s0)) > tol) fail("the fillets that meet at a corner do not intersect on their common face (radius too large?)"); return c0.eval<double>(s0); }
  void open_patch(int v) {
    struct End { Blend *b; int k; int with[2]; }; std::vector<End> b; for (auto &x : made) for (int i = 0; i < 2; i++) if (x.N[i].cap && x.N[i].at == v) b.push_back({&x, i, {-1, -1}});
    if (b.size() != ve[v].size()) fail("internal: open corner"); struct Side { int curve, surf, a, b, half[2]; }; std::vector<Side> sides;
    auto divided = [&](int curve, int surf, int p, int w) { const int c = m.add_vertex(m.curves[curve].template eval<Expr>(Expr(0.5))); sides.push_back({curve, surf, p, w, {m.add_edge(curve, p, c, 0, 0.5), m.add_edge(curve, c, w, 0.5, 1)}}); return sides.back(); };
    auto end = [&](const End &x, int z) { return x.b->N[x.k].v[z]; }; auto onward = [&](const End &x, int z) { const Curve<Expr> &c = m.curves[x.b->cid[z]]; const E3 d = unit(c.d1(Proj<Expr>::t(c, m.ev().curve(x.b->cid[z]), m.vexpr(end(x, z)), nullptr))); return x.k ? d : -d; };      // direction in which a contact curve goes on
    for (size_t i = 0; i < b.size(); i++) { Blend &A = *b[i].b; const Expr R = back.at({v, A.st.e}); const V3 V = m.V[v].x; Node &N = A.N[b[i].k]; double a, h; range(A, b[i].k, a, h); const double from = b[i].k ? a + h : a, to = b[i].k ? a : a + h;
      for (int x = 0; x < 2; x++) { const auto &c = m.ev().curve(A.cid[x]); double lo = from, hi = to; bool in = false, out = false; for (int j = 0; j <= 200 && !out; j++) { const double t = from + (to - from) * j / 200; if (norm(c.template eval<double>(t) - V) < val(R)) in = true, lo = t; else if (in) hi = t, out = true; } if (!out) fail("the radius is too large for the edges at a corner"); for (int j = 0; j < 60; j++) { const double t = 0.5 * (lo + hi); (norm(c.template eval<double>(t) - V) < val(R) ? lo : hi) = t; }
        const V3 P = c.template eval<double>(lo); N.v[x] = implicit({m.add_surf(ball_at(m.vexpr(v), R, unit(P - V)))}, {A.cid[x]}, P); for (size_t j = 0; j < b.size(); j++) for (int y = 0; y < 2; y++) if (j != i && b[j].b->st.f[y] == A.st.f[x]) b[i].with[x] = (int)j; }
      // border on the blend, at right angles to the contact curves at its ends
      const Surf<Expr> S = m.surfs[A.fs]; SplineNet net(S); Expr u[2], du[2]; for (int z = 0; z < 2; z++) { u[z] = Proj<Expr>::t(m.curves[A.cid[z]], m.ev().curve(A.cid[z]), m.vexpr(N.v[z]), nullptr); E3 Y, a, y; S.d1(u[z], Expr(A.v[z]), Y, a, y); du[z] = -(dot(a, y) / dot(a, a)); }
      auto border = [&](double t, const auto *u, const auto *du) { using T = std::decay_t<decltype(*u)>; return u[0] + du[0] * T(t * (1 - t) * (1 - t)) - du[1] * T(t * t * (1 - t)) + (u[1] - u[0]) * T(t * t * (3 - 2 * t)); }; const double u0[2] = {val(u[0]), val(u[1])}, du0[2] = {val(du[0]), val(du[1])}; auto height = [&](double t) { return A.v[0] + (A.v[1] - A.v[0]) * t; }; const int fs = A.fs;
      const Side e = divided(on_face(N.v[0], N.v[1], [&](double t) { return S.type == ST::Nurbs && !S.hasoff ? net.at(border(t, u, du), height(t)) : S.template eval<Expr>(border(t, u, du), Expr(height(t))); }, [&](double t) { return m.ev().surf(fs).template eval<double>(border(t, u0, du0), height(t)); }), A.fs, N.v[0], N.v[1]); N.sec = e.half[0]; N.step = e.half[1]; }
    for (size_t i = 0; i < b.size(); i++) for (int x = 0; x < 2; x++) { const End &A = b[i], &B = b[A.with[x]]; if (A.with[x] < (int)i) continue; const int f = A.b->st.f[x], y = B.b->st.f[0] == f ? 0 : 1, p = end(A, x), w = end(B, y); const E3 P = m.vexpr(p), Q = m.vexpr(w), S = onward(A, x), T = onward(B, y);
      const Expr h = norm(Q - P) * Expr(2.0 / 3) / (Expr(1.0) + sqrt((Expr(1.0) - dot(S, T)) * Expr(0.5) + Expr(1e-6))); const std::vector<E3> c{P, P + S * h, Q + T * h, Q};      // cubic with the handles of a circular arc
      int k; if (m.surfs[m.F[f].surf].type == ST::Plane) { Curve<Expr> g; g.type = CT::Nurbs; g.p = 3; g.k = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 0, 0, 1, 1, 1, 1}); g.cp = c; k = m.add_curve(g); }
      else { const V3 c0[4] = {val(c[0]), val(c[1]), val(c[2]), val(c[3])}; auto cubic = [](double t, const auto *c) { using T = std::decay_t<decltype(c->x)>; const double u = 1 - t; return c[0] * T(u * u * u) + c[1] * T(3 * u * u * t) + c[2] * T(3 * u * t * t) + c[3] * T(t * t * t); }; k = on_face(p, w, [&](double t) { return foot(f, cubic(t, c.data())); }, [&](double t) { return foot(f, cubic(t, c0)); }); }
      const Side d = divided(k, sid(f), p, w); for (int e : d.half) inserted[f].push_back(e); }
    std::vector<HoleSide> rim; std::vector<bool> used(sides.size()); int at = sides[0].a; while (rim.size() < sides.size()) { bool ok = false; for (size_t i = 0; i < sides.size() && !ok; i++) if (const Side &d = sides[i]; !used[i] && (d.a == at || d.b == at)) { const bool rev = d.a != at; rim.push_back({d.curve, d.surf, rev, {d.half[rev], d.half[!rev]}}); at = rev ? d.a : d.b; used[i] = ok = true; } if (!ok) fail("internal: open corner"); }
    FillReport r; Body p; try { p = mk_hole(m, rim, r); } catch (const std::invalid_argument &x) { fail(std::string("no smooth patch at the corner ") + where(m.V[v].x) + " (at a corner of plane faces the directions of the edges decide, and a smaller radius seldom helps): " + patch_reason(x)); } rep.angle = std::max(rep.angle, r.angle); rep.inner_angle = std::max(rep.inner_angle, r.inner_angle); rep.position = std::max(rep.position, r.position);
    for (int f : p.faces) { m.F[f].tags = {"fillet"}; blends.push_back({f, 0}); } }

  // Corner of chamfered edges: the plane through the crossings of the contact curves on the faces. Where there is none for more than three edges, a
  // patch through the straight ends of the chamfers.
  void cap(int v) {
    std::vector<std::pair<Blend *, int>> b; for (auto &x : made) for (int i = 0; i < 2; i++) if (x.N[i].cap && x.N[i].at == v) b.push_back({&x, i}); const size_t n = ve[v].size(); if (b.size() != n) fail("internal: open corner"); std::map<int, int> at;
    for (size_t i = 0; i < n; i++) for (size_t j = i + 1; j < n; j++) for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) if (b[i].first->st.f[x] == b[j].first->st.f[y]) { const Blend &A = *b[i].first, &B = *b[j].first; const int f = A.st.f[x]; const V3 P = crossing(A, b[i].second, x, B, b[j].second, y); at[f] = implicit({sid(f)}, {A.cid[x], B.cid[y]}, P); }
    if (at.size() != n) fail("internal: open corner"); std::vector<int> p, es; for (auto &x : at) p.push_back(x.second); for (auto &x : b) for (int z = 0; z < 2; z++) x.first->N[x.second].v[z] = at.at(x.first->st.f[z]);
    auto flat = [&](Eval<double> &E) { const V3 o = E.vertex(p[0]); V3 w; for (size_t i = 1; i < n; i++) for (size_t j = i + 1; j < n; j++) { const V3 c = cross(E.vertex(p[i]) - o, E.vertex(p[j]) - o); if (norm(c) > norm(w)) w = c; } w = unit(w); for (int i : p) if (std::fabs(dot(E.vertex(i) - o, w)) > 1e-10 * L) return false; return true; };
    bool plane = n == 3 || flat(m.ev()); if (plane && n > 3) for (auto &E : varied(m, L)) if (!flat(*E)) { plane = false; break; }
    if (!plane) { for (auto &x : b) { Node &N = x.first->N[x.second]; const Surf<Expr> S = m.surfs[x.first->fs]; if (S.type == ST::Plane) { Curve<Expr> l; l.type = CT::Line; l.o = m.vexpr(N.v[0]); l.ex = m.vexpr(N.v[1]) - l.o; N.sec = m.add_edge(m.add_curve(l), N.v[0], N.v[1], 0, 1); } else { const Surf<double> S0 = m.ev().surf(x.first->fs); Expr u[2], w[2]; for (int z = 0; z < 2; z++) Proj<Expr>::uv(S, S0, m.vexpr(N.v[z]), nullptr, u[z], w[z]); const V2 c0{val(u[0]), val(w[0])}, c1{val(u[1]), val(w[1])}; N.sec = on_face(N.v[0], N.v[1], [&](double t) { return S.template eval<Expr>(u[0] * Expr(1 - t) + u[1] * Expr(t), w[0] * Expr(1 - t) + w[1] * Expr(t)); }, [&](double t) { const V2 c = c0 * (1 - t) + c1 * t; return S0.eval<double>(c.u, c.v); }); } es.push_back(N.sec); } holes.push_back(es); return; }
    size_t i = 1, j = 2; if (n > 3) { double best = 0; const V3 o = m.V[p[0]].x; for (size_t a = 1; a < n; a++) for (size_t c = a + 1; c < n; c++) if (const double w = norm(cross(m.V[p[a]].x - o, m.V[p[c]].x - o)); w > best * (1 + 1e-6)) best = w, i = a, j = c; }
    const E3 o = m.vexpr(p[0]), a = m.vexpr(p[i]) - o, c = m.vexpr(p[j]) - o; if (norm(cross(val(a), val(c))) < 1e-9 * norm(val(a)) * norm(val(c))) fail("the three contact points at a corner lie on a line");
    const int id = m.add_surf(plane_at(o, a, unit(c - a * (dot(a, c) / dot(a, a))))); for (auto &x : b) { Node &N = x.first->N[x.second]; N.sec = between(x.first->fs, id, N.v[0], N.v[1], "the plane at a corner of chamfers does not meet them"); es.push_back(N.sec); }
    blends.push_back({m.add_face(id, {ring(es)}, {"chamfer"}), 0}); }
  std::vector<int> caps; std::vector<std::vector<int>> holes;      // boundaries of patches at corners of chamfers
  std::vector<HE> ring(std::vector<int> left) { std::vector<HE> l; int v = m.E[left[0]].v0;
    while (!left.empty()) { bool ok = false; for (size_t i = 0; i < left.size() && !ok; i++) for (int rev = 0; rev < 2 && !ok; rev++) if ((rev ? m.E[left[i]].v1 : m.E[left[i]].v0) == v) { l.push_back({left[i], rev == 1}); v = rev ? m.E[left[i]].v0 : m.E[left[i]].v1; left.erase(left.begin() + i); ok = true; } if (!ok) fail("internal: open corner"); } return l; }

  // two blends that meet along their intersection, from the common face to the edge that stays sharp
  void mitre(int v) {
    Blend *b[2]; int k[2], n = 0; for (auto &x : made) for (int i = 0; i < 2; i++) if (x.N[i].mitre == v) { if (n < 2) b[n] = &x, k[n] = i; n++; } if (n != 2) fail("internal: open mitre");
    int z[2] = {-1, -1}; for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) if (b[0]->st.f[i] == b[1]->st.f[j]) z[0] = i, z[1] = j; if (z[0] < 0) fail("internal: open mitre");
    int e3 = -1; for (int e : ve[v]) if (e != b[0]->st.e && e != b[1]->st.e) e3 = e; const int c[2] = {b[0]->cid[z[0]], b[1]->cid[z[1]]}, d[2] = {b[0]->cid[1 - z[0]], b[1]->cid[1 - z[1]]}, g[2] = {b[0]->st.f[1 - z[0]], b[1]->st.f[1 - z[1]]};
    // ends: crossing of the contact curves on the common face, and of the others with the sharp edge
    // (two blends can meet at both of their ends: only the half next to the corner counts)
    const V3 P = crossing(*b[0], k[0], z[0], *b[1], k[1], z[1]);
    const int p = implicit({m.F[b[0]->st.f[z[0]]].surf}, {c[0], c[1]}, P); V3 Q[2]; for (int i = 0; i < 2; i++) { const auto &C = m.ev().curve(d[i]); const auto &G = surf(g[1 - i]); double a, h, near = 1e300; range(*b[i], k[i], a, h); h /= 200;
      // the crossing next to the edge that stays sharp: a thin rod is entered and left within a short way, at the same distance from the corner
      auto crossed = [&] { double y = a, fy = sdist(G, C.eval<double>(y)); for (int j = 0; j < 200; j++) { const double x = y, fx = fy; y = a + h * (j + 1); fy = sdist(G, C.eval<double>(y)); if ((fx > 0) == (fy > 0)) continue; double lo = x, hi = y, w; for (int n = 0; n < 80; n++) { const double t = 0.5 * (lo + hi); (sdist(G, C.eval<double>(t)) * fx > 0 ? lo : hi) = t; } const V3 X = C.eval<double>(0.5 * (lo + hi)); if (const double q = m.eproject(e3, X, w); q < near) near = q, Q[i] = X; } };
      crossed(); if (near > tol && G.type != ST::Plane) { double d = 1e300, at = a, w; for (int j = 0; j <= 200; j++) if (const double q = m.eproject(e3, C.eval<double>(a + h * j), w); q < d) d = q, at = a + h * j; a = std::min(std::max(a, at - h), a + 198 * h); h *= 0.01; crossed(); }
      if (near > 1e299) fail("the fillets that meet at a corner do not reach the edge that stays sharp"); }
    if (norm(Q[0] - Q[1]) > 2 * tol) { uneven(v, e3, b, k, z, d, g, p, Q); return; }
    const int w = implicit({m.F[g[1]].surf}, {d[0]}, Q[0]); shorten(e3, v, w);
    const int id = meeting(*b[0], *b[1], p, w); for (int i = 0; i < 2; i++) { Node &N = b[i]->N[k[i]]; N.v[z[i]] = p; N.v[1 - z[i]] = w; N.sec = id; } }
  // intersection edge of two surfaces between two known points; the points follow the chart of the first
  int between(int s0, int s1, int p, int w, const char *msg) {
    const auto &B0 = m.ev().surf(s0), &B1 = m.ev().surf(s1); V2 up = project(B0, m.V[p].x), uw = project(B0, m.V[w].x); std::vector<V3> poly{m.V[p].x}; for (int i = 1; i < 16; i++) { double t = i / 16.0; V2 uv = up * (1 - t) + uw * t; V3 X, a, y; B0.d1(uv.u, uv.v, X, a, y); V3 o = X, nn = unit(y); if (!solve({B0, B1}, X, &o, &nn)) fail(msg); if (dot(X - poly.back(), y) * (uw.v - up.v) <= 0) fail("the intersection of two fillets at a corner turns back"); poly.push_back(X); } poly.push_back(m.V[w].x);
    return m.add_isect(s0, s1, p, w, poly); }
  int meeting(const Blend &a, const Blend &b, int p, int w) { return between(a.fs, b.fs, p, w, "the intersection of two fillets at a corner was not found"); }
  // The blends reach the sharp edge at different points. That edge ends at the point farther from the common face. The face with the nearer
  // contact curve then ends on the other blend: its outline goes along that blend up to its own contact curve, where the two blends start to meet.
  void uneven(int v, int e3, Blend *const *b, const int *k, const int *z, const int *d, const int *g, int p, const V3 *Q) {
    const V3 V = m.V[v].x; const int i = norm(Q[0] - V) < norm(Q[1] - V) ? 0 : 1, j = 1 - i;      // i: nearer, j: farther
    const int w = implicit({sid(g[i])}, {d[j]}, Q[j]); shorten(e3, v, w);
    const auto &C = m.ev().curve(d[i]); const auto &B = m.ev().surf(b[j]->fs); double t = project(C, Q[i]); V2 c = project(B, m.V[w].x); const auto &U = b[i]->u, &bu = b[j]->u, &bv = b[j]->v; const double t0 = t, v0 = std::fabs(c.v - bv[0]) < std::fabs(c.v - bv[1]) ? bv[0] : bv[1]; c.v = v0; auto keep = [](double x, const double *r) { return std::min(std::max(r[0], r[1]), std::max(std::min(r[0], r[1]), x)); }; bool ok = false;
    for (int it = 0; it < 60; it++) { V3 X, a, y; B.d1(c.u, c.v, X, a, y); const V3 x = C.d1(t), r = X - C.eval<double>(t); const double D = dot(x, cross(a, y)); if (std::fabs(D) < 1e-12 * norm(x) * norm(a) * norm(y)) break; const double h = dot(r, cross(a, y)) / D, hu = dot(x, cross(y, r)) / D, hv = dot(x, cross(r, a)) / D; t = keep(t + h, U); c.u = keep(c.u + hu, bu); c.v = keep(c.v + hv, bv); const double e = std::fabs(h) + std::fabs(hu) + std::fabs(hv); ok = e < 1e-11; if (e < 1e-14) break; }      /* rounding can keep the steps above the smaller limit */
    const V3 P = C.eval<double>(t); if (norm(P - B.eval<double>(c.u, c.v)) > 1e-3 * tol) ok = false; if (!ok) fail("two fillets that meet at a corner reach the sharp third edge at points that are too far apart"); const int o = implicit({b[j]->fs}, {d[i]}, P);
    if ((k[i] ? t > t0 : t < t0)) grown.insert(g[i]);
    const int id = meeting(*b[i], *b[j], p, o), cap = between(b[j]->fs, sid(g[i]), o, w, "the end of a fillet on the face next to a corner was not found"); inserted[g[i]].push_back(cap);
    Node &A = b[i]->N[k[i]], &N = b[j]->N[k[j]]; A.v[z[i]] = N.v[z[j]] = p; A.v[1 - z[i]] = o; N.v[1 - z[j]] = w; A.sec = N.sec = id; N.step = cap; A.limit = t0; b[i]->short_[k[i]] = 1 - z[i]; }

  // adds the place of an edge to a message that has none
  template <class F> void placed(int e, F run) { try { run(); } catch (const std::invalid_argument &x) { std::string t = x.what(); if (t.find(" at (") != std::string::npos || t.find("near (") != std::string::npos || t.find("internal") != std::string::npos) throw; if (t.rfind("fillet: ", 0) == 0) t = t.substr(8); fail(t + ", at the edge at " + where(m.epoint(e, 0.5))); } }
  // The faces of an edge that changes from convex to concave are tangent at one of its points. The blends of both parts would have no width there, and the ball would jump to the other side
  // A chamfer given by distances has its full width there: it passes through the edge, cuts on one side and fills on the other
  // A fillet ends there in a point: the edge is divided (divided_at_turns), and the parts on both sides are blends of their own
  std::set<int> turning;                                    // such edges
  bool pointed(int v) { if (cham) return false; if (runs_out(v)) return true; if (ve[v].size() != 2) return false; const int a = *ve[v].begin(), b = *ve[v].rbegin(); return std::set<int>(ef[a].begin(), ef[a].end()) == std::set<int>(ef[b].begin(), ef[b].end()) && ef[a].size() == 2 && !smooth(a) && !smooth(b) && convexity(step(a, true)) * convexity(step(b, true)) < 0; }
  // The edge between two blends of one radius that touch a third face, as at the corner of a pocket whose floor was rounded first, ends where both become tangent to that face. The ball of a smaller radius that rolls along
  // it comes to rest there: it touches all three faces in that point
  bool runs_out(int v) { if (ve[v].size() != 3 || deg[v] != 1) return false; int n = 0; std::set<int> fs; for (int e : ve[v]) { if (ef[e].size() != 2) return false; n += smooth(e); fs.insert(ef[e].begin(), ef[e].end()); if (opening(e, v) > 1e-6) return false; } return n == 2 && fs.size() == 3; }
  // Parameters of the curve of an edge where it changes from convex to concave: numbers, and with one Newton step as expressions
  std::vector<std::pair<double, Expr>> turns(int e) {
    std::vector<std::pair<double, Expr>> R; const Edge E = m.E[e]; if (E.curve < 0 || ef[e].size() != 2 || ef[e][0] == ef[e][1] || (m.surfs[m.F[ef[e][0]].surf].type != ST::Nurbs && m.surfs[m.F[ef[e][1]].surf].type != ST::Nurbs)) return R; const int f = ef[e][0], g = ef[e][1];
    auto bend = [&](double t) { const auto &c = m.ev().curve(E.curve); const V3 X = c.eval<double>(t); return dot(cross(outward(f, X), unit(c.d1(t))), outward(g, X)); }; auto at = [&](double x) { return E.t0 + (E.t1 - E.t0) * x; };
    double a = 0.02, x = bend(at(a)); for (int i = 1; i <= 24; i++) { const double b = 0.02 + 0.04 * i, y = bend(at(b)); if (x * y < 0 && std::fabs(x) > 1e-7 && std::fabs(y) > 1e-7) { const double t = zero_of(at(a), at(b), bend), h = 1e-3 * (E.t1 - E.t0), slope = (8 * (bend(t + h) - bend(t - h)) - bend(t + 2 * h) + bend(t - 2 * h)) / (12 * h);
        const Curve<Expr> c = m.curves[E.curve]; const E3 X = c.eval<Expr>(Expr(t)), T = unit(c.d1(Expr(t))); R.push_back({t, Expr(t) - dot(cross(outer(f, X), T), outer(g, X)) / Expr(slope)}); } if (std::fabs(y) > 1e-7) a = b, x = y; } return R; }
  void one_sided(int e) {
    if (m.surfs[m.F[ef[e][0]].surf].type != ST::Nurbs && m.surfs[m.F[ef[e][1]].surf].type != ST::Nurbs) return; const Step s = step(e, true); auto bend = [&](double t) { const V3 X = m.epoint(e, t); return dot(cross(outward(s.f[0], X), unit(m.etangent(e, t))), outward(s.f[1], X)); };
    double a = 0.02, x = bend(a); for (int i = 1; i <= 24; i++) { const double b = 0.02 + 0.04 * i, y = bend(b); if (x * y < 0 && std::fabs(x) > 1e-7 && std::fabs(y) > 1e-7) { if (cham && !cut.angle && m.E[e].curve >= 0) { turning.insert(e); return; } fail("the edge changes between convex and concave at " + where(m.epoint(e, zero_of(a, b, bend))) + ", where its faces are tangent and a blend has no width"); } if (std::fabs(y) > 1e-7) a = b, x = y; } }
  void chain(const std::vector<Step> &ch, bool closed) {
    for (auto &s : ch) one_sided(s.e);
    if (!laws.empty()) { now = group.at(ch[0].e); law = laws[now]; for (auto &s : ch) if (group.at(s.e) != now) fail("edges that continue each other smoothly need one radius, near " + where(m.epoint(s.e, 0.5))); }
    q = convexity(ch[0]) < 0 ? -1 : 1; for (auto &s : ch) if ((convexity(s) < 0 ? -1 : 1) != q) fail("the edge chain changes between convex and concave");
    int n = (int)ch.size(); std::vector<Node> N(n + 1); for (int i = 0; i <= n; i++) if (!closed || i < n) node(ch, closed, i, N[i]);
    for (int i = 0; i < n; i++) placed(ch[i].e, [&] { blend(ch[i], N[i], N[closed ? (i + 1) % n : i + 1]); });
  }

  // ------------------------------------------------------------------------------------------------ sections of chamfers
  // contact points in the plane through G normal to the edge direction t; g: the faces that hold them
  bool contacts(const Step &st, const int *g, const V3 &G, const V3 &t, V3 *T) {
    const int o = st.one, p = 1 - o; auto reach = [&](int z, double d) { const V3 a = into(z, outward(st.f[z], G), t); T[z] = G + a * d; return solve({surf(g[z]), ball_at(G, d, a)}, T[z], &G, &t) && dot(T[z] - G, a) > 0; };
    if (!reach(o, val(cut.d))) return false; if (!cut.angle) return reach(p, val(cut.other));
    const double al = val(cut.other); const V3 n = outward(g[o], T[o]), w = into(o, n, t) * -std::cos(al) + unit(n - t * dot(n, t)) * (q * std::sin(al)), k = cross(w, t), a = into(p, outward(st.f[p], G), t); const double x = dot(k, T[o] - G) / dot(k, a); if (!(x > 0 && x < L)) fail("the chamfer line at this angle does not reach the other face");
    T[p] = G + a * x; return solve({surf(g[p]), plane_at(T[o], w, t)}, T[p], &G, &t); }
  E3 outer(int f, const E3 &X) { const double s = side(f, val(X)); const Surf<Expr> S0 = m.surfs[sid(f)]; return (S0.type == ST::Nurbs ? chart_normal(S0, X, &m.ev().surf(sid(f))) : away(S0, X)) * Expr(s); }
  E3 tangent(const Step &st, const E3 &G, const V3 &d) { const E3 t = unit(cross(outer(st.f[0], G), outer(st.f[1], G))); return dot(val(t), d) < 0 ? -t : t; }      // of the edge, from its two faces
  // the same with expressions; T0: the points as numbers
  void contacts(const Step &st, const int *g, const E3 &G, const E3 &t, const V3 *T0, E3 *T) {
    const int o = st.one, p = 1 - o; const E3 a = cst(across(val(t))), x = unit(a - t * dot(t, a)); int sec = -1; auto on = [&](int z, const Surf<Expr> &s) { if (sec < 0) sec = m.add_surf(plane_at(G, x, cross(t, x))); return m.vexpr(implicit({sid(g[z]), sec, m.add_surf(s)}, {}, T0[z])); };
    auto flat = [&](int z) { return g[z] == st.f[z] && m.surfs[m.F[g[z]].surf].type == ST::Plane; }; auto dir = [&](int z) { return into(z, outer(st.f[z], G), t); };
    auto reach = [&](int z, const Expr &d) { T[z] = flat(z) ? G + dir(z) * d : on(z, ball_at(G, d, unit(T0[z] - val(G)))); };
    reach(o, cut.d); if (!cut.angle) { reach(p, cut.other); return; }
    const E3 n = outer(g[o], T[o]), w = into(o, n, t) * -cos(cut.other) + unit(n - t * dot(n, t)) * (sin(cut.other) * Expr(q)); if (!flat(p)) { T[p] = on(p, plane_at(T[o], w, t)); return; } const E3 k = cross(w, t), b = dir(p); T[p] = G + b * (dot(k, T[o] - G) / dot(k, b)); }
  // faces that hold the contact points: near a node of the chain that crosses a seam it can be the face on the other side of it
  void pick(const Step &st, const Node *A, const Node *B, const V3 &G, const V3 &t, int *g, V3 *T) {
    for (int z = 0; z < 2; z++) g[z] = st.f[z]; for (int it = 0; it < 3; it++) { if (!contacts(st, g, G, t, T)) fail("the distance is too large: no point of a neighbouring face lies at this distance from the edge"); bool ch = false;
      for (int k = 0; k < 2; k++) { const Node *N = k ? B : A; if (N) for (int z = 0; z < 2; z++) { if (N->seam[z] < 0 || g[z] != st.f[z] || norm(G - N->X) > 4 * rmax) continue; const auto &W = m.ev().surf(N->wall[z]); V2 c = project(W, N->X); if (sdist(W, T[z]) * dot(W.normal(c.u, c.v), leaving(st.e, N->at)) < 0) g[z] = N->fc[k][z], ch = true; } }
      if (!ch) return; } }
  bool same_surface(int f, int h) { if (m.F[f].surf == m.F[h].surf) return true; if (surf(f).type == ST::Nurbs || surf(h).type == ST::Nurbs) return false; for (auto &l : m.F[f].loops) for (auto &e : l) for (double x : {0.0, 0.3, 0.6}) if (std::fabs(sdist(surf(h), m.epoint(e.e, x))) > 1e-10 * L) return false; return true; }
  // Exact chamfers, if they are exact for all parameter values: 1 plane (the section does not change along a straight edge), 2 cone (faces with a common axis)
  std::vector<std::unique_ptr<Eval<double>>> near;          // other parameter values
  int exact(const Step &st, E3 &o, E3 &ez) {
    const int f[2] = {m.F[st.f[0]].surf, m.F[st.f[1]].surf}; const Surf<Expr> A = m.surfs[f[0]], B = m.surfs[f[1]]; if (A.type == ST::Nurbs || B.type == ST::Nurbs) return 0; if (A.type == ST::Plane && B.type == ST::Plane) return 1;
    if (near.empty()) near = varied(m, L);
    auto always = [&](auto test) { if (!test(m.ev().surf(f[0]), m.ev().surf(f[1]))) return false; for (auto &e : near) if (!test(e->surf(f[0]), e->surf(f[1]))) return false; return true; }; auto axis = [](const auto &s) { return s.type == ST::Plane ? unit(cross(s.ex, s.ey)) : s.ez; };
    auto cyl = [](const Surf<Expr> &s) { return s.type == ST::Cone && is(s.b, 0); }; const bool pa = A.type == ST::Plane, pb = B.type == ST::Plane;
    if ((pa || cyl(A)) && (pb || cyl(B)) && always([&](const Surf<double> &a, const Surf<double> &b) { return pa || pb ? std::fabs(dot(axis(a), axis(b))) < 1e-11 : norm(cross(axis(a), axis(b))) < 1e-11; })) return 1;
    auto line = [&](const auto &a, const auto &b, auto &x, auto &z) { const bool ca = a.type != ST::Plane && a.type != ST::Sphere, cb = b.type != ST::Plane && b.type != ST::Sphere; if (ca || cb) x = ca ? a.o : b.o, z = ca ? a.ez : b.ez; else if (a.type == ST::Sphere && b.type == ST::Sphere) x = a.o, z = unit(b.o - a.o); else x = a.type == ST::Sphere ? a.o : b.o, z = axis(a.type == ST::Sphere ? b : a); };
    if (!always([&](const Surf<double> &a, const Surf<double> &b) { V3 x, z; line(a, b, x, z); for (auto *s : {&a, &b}) { if (s->type != ST::Sphere && norm(cross(axis(*s), z)) > 1e-11) return false; if (s->type != ST::Plane && norm(cross(s->o - x, z)) > 1e-10 * L) return false; } return true; })) return 0;
    line(A, B, o, ez); return 2; }

  // A joint of the chain where the faces turn by a small angle that the caller allows. Both blends end there at one arc, the mean of the sections of their own balls: on a face
  // that both have it ends at the foot of the mean centre, on the third edge at the foot there. Each blend departs from its balls by that difference, which fades out along its edge (faded()).
  // The place on the way is taken from the distances of the ball from both ends, so that it is a function of the parameters
  void soft_joint(const Step &A, const Step &B, const int *seam, Node &N) {
    const int v = N.at, y = seam[0] < 0 ? 1 : 0; Section<Expr> s[2]; E3 C; const Expr half(0.5); const E3 G = m.vexpr(v);
    for (int z = 0; z < 2; z++) if (seam[z] >= 0) { N.soft = std::max(N.soft, opening(seam[z], v)); if (N.soft > joint_angle) fail("the faces turn by more than chain_angle at " + where(N.X)); N.v[z] = -2 - seam[z]; }
    for (int i = 0; i < 2; i++) { const Step &st = i ? B : A;
      if (cham) { const E3 d = tangent(st, G, i ? leaving(B.e, v) : -leaving(A.e, v)); V3 T0[2]; E3 T[2]; if (!contacts(st, st.f, N.X, val(d), T0)) fail("the distance is too large: no point of a neighbouring face lies at this distance from the edge"); contacts(st, st.f, G, d, T0, T); s[i].l = T[0]; s[i].r = T[1]; continue; }
      here = st.e; locate_law(N.X); const std::set<int> fs{st.f[0], st.f[1]}; N.own[i] = ball_vertex(fs, N.X, guess(st, N.X, law.at(N.X)), N.ownr[i], {m.add_surf(wall(seam[y], st.f[y]))}); const E3 c = m.vexpr(N.own[i]); V3 t = unit(cross(outward(st.f[0], val(c)), outward(st.f[1], val(c)))); if (dot(t, leaving(B.e, v)) < 0) t = -t;
      E3 dc = cst(t); Expr dr(0.0); if (!law.constant) { const double h = 1e-2 * val(N.ownr[i]); const V3 a = across(t); E3 Q[2]; Expr q[2]; for (int k = 0; k < 2; k++) { const E3 at = c + cst(t) * Expr(k ? h : -h); Q[k] = m.vexpr(ball_vertex(fs, N.X, val(at), q[k], {m.add_surf(plane_at(at, cst(a), cst(cross(t, a))))})); } dc = (Q[1] - Q[0]) * Expr(0.5 / h); dr = (q[1] - q[0]) * Expr(0.5 / h); }      // the section of the blend itself, but for terms of second order
      const Surf<Expr> f0 = m.surfs[sid(st.f[0])], f1 = m.surfs[sid(st.f[1])]; s[i] = section<Expr>(c, dc, dr, N.ownr[i], touch(f0, side(st.f[0], N.X), c, N.ownr[i]), touch(f1, side(st.f[1], N.X), c, N.ownr[i])); C = C + c * half; }
    const V3 along = leaving(B.e, v);
    // the point of a third edge next to X: for balls in the plane across that edge, for chamfers at the distance of X from the blended edge
    auto on_seam = [&](int e, const E3 &X) { const Edge E = m.E[e]; double f; m.eproject(e, val(X), f); V3 d = unit(m.etangent(e, f)); if (cham) { const V3 w = val(X) - N.X; d = unit(w - along * dot(w, along)); for (int i = 0; i < 8; i++) { const double k = dot(m.etangent(e, f), d); if (std::fabs(k) < 0.1 * norm(m.etangent(e, f))) fail("the third edge at the joint at " + where(N.X) + " leans too much"); f += dot(val(X) - m.epoint(e, f), d) / k; } if (!(f > 0 && f < 1)) fail("the distance is too large at the joint at " + where(N.X)); }
      const V3 b = across(d); const int p = m.add_surf(plane_at(X, cst(b), cst(cross(d, b)))); return m.vexpr(implicit(E.curve >= 0 ? std::vector<int>{p} : std::vector<int>{p, E.s1, E.s2}, E.curve >= 0 ? std::vector<int>{E.curve} : std::vector<int>{}, m.epoint(e, f))); };
    E3 T[2], move; for (int z = 0; z < 2; z++) { const E3 mean = (z ? s[0].r + s[1].r : s[0].l + s[1].l) * half, &X = cham ? mean : C; T[z] = seam[z] < 0 ? foot(A.f[z], X) : on_seam(seam[z], X); const E3 d = T[z] - mean; move = move + d * half; const V3 w = val(d);
      if ((cham || seam[1 - z] >= 0) && norm(w - along * dot(w, along)) > 0.1 * rmax) fail("the third edge at the joint at " + where(N.X) + " leans or bends too much along the blend"); }
    if (cham) { N.s.l = T[0]; N.s.r = T[1]; return; }
    N.s = {T[0], T[1], (s[0].mid + s[1].mid) * half + move, (s[0].w + s[1].w) * half}; N.vc = N.own[0]; N.r = N.ownr[0]; N.C = m.V[N.vc].x; }
  // The sections l, r, p = mid w, w at the places u, moved by the differences at soft ends of the edge
  template <class T> struct Shift { bool on[2] = {false, false}; Vec3<T> end[2]; Vec3<T> l[2], r[2], p[2]; T w[2]; };
  template <class T> void faded(const Step &st, const Shift<T> &D, const Vec3<T> &C, Vec3<T> &l, Vec3<T> &r, Vec3<T> &p, T &w) { if (!D.on[0] && !D.on[1]) return; const T a = norm(C - D.end[0]), b = norm(C - D.end[1]), u = a / (a + b); for (int k = 0; k < 2; k++) if (D.on[k]) { const T y = k ? u : T(1.0) - u, x = y * y * y * y * y * y; l = l + D.l[k] * x; r = r + D.r[k] * x; p = p + D.p[k] * x; w = w + D.w[k] * x; } l = foot(st.f[0], l); r = foot(st.f[1], r); }
  // ball at a vertex of the chain
  void node(const std::vector<Step> &ch, bool closed, int i, Node &N) {
    int n = (int)ch.size(); const Step &B = ch[i < n ? i : n - 1]; int v = i < n ? (B.fwd ? m.E[B.e].v0 : m.E[B.e].v1) : (B.fwd ? m.E[B.e].v1 : m.E[B.e].v0); N.X = m.V[v].x; N.at = v;
    if (!closed && (i == 0 || i == n) && pointed(v)) { const E3 X = m.vexpr(v); N.point = true; N.rest = runs_out(v); N.v[0] = N.v[1] = v; here = B.e; locate_law(N.X); N.r = law.at(X); if (N.rest && !law.constant) { const V3 u = outward(B.f[0], N.X) * q; double z = val(N.r); for (int k = 0; k < 60; k++) z = law.at(N.X + u * z); N.r = Expr(z) + (law.at(X + outer(B.f[0], X) * Expr(q * z)) - Expr(z)) / Expr(1 - dot(law.grad(N.X + u * z), u)); } /* the radius belongs to the centre */ N.C = N.X + outward(B.f[0], N.X) * (q * val(N.r)); N.s = {X, X, X, Expr(1.0)}; return; }
    if (!closed && (i == 0 || i == n)) { if (deg[v] == 1) N.open = true; else corner(v, N, B); return; }
    const Step &A = ch[(i + n - 1) % n]; std::set<int> fs{A.f[0], A.f[1], B.f[0], B.f[1]}; std::vector<Surf<Expr>> W; int seam[2] = {-1, -1};
    for (int k = 0; k < 2; k++) if (A.f[k] != B.f[k]) { for (int e : ve[v]) if (e != A.e && e != B.e) { auto &g = ef[e]; if (std::count(g.begin(), g.end(), A.f[k]) && std::count(g.begin(), g.end(), B.f[k])) seam[k] = e; }
      if (seam[k] < 0 || (!smooth(seam[k]) && opening(seam[k], v) > joint_angle)) fail("the edge chain crosses a corner of the solid"); if (!smooth(seam[k])) { N.soft = std::max(N.soft, opening(seam[k], v)); } W.push_back(wall(seam[k], A.f[k])); }
    if (N.soft > 0) { soft_joint(A, B, seam, N); return; } if (cham) for (int k = 0, i = 0; k < 2; k++) if (seam[k] >= 0) N.wall[k] = m.add_surf(W[i++]), N.seam[k] = seam[k];
    if (cham) { for (int k = 0; k < 2; k++) N.fc[0][k] = A.f[k], N.fc[1][k] = B.f[k];
      const V3 G = N.X, d = leaving(B.e, v); int g[2]; V3 T[2]; E3 Te[2]; pick(B, &N, nullptr, G, d, g, T); for (int k = 0; k < 2; k++) if (seam[k] >= 0) { if (std::fabs(sdist(m.ev().surf(N.wall[k]), T[k])) < tol) g[k] = B.f[k], N.v[k] = -2 - seam[k]; else N.over[k] = g[k] == B.f[k] ? 1 : 2; }
      const E3 Ge = m.vexpr(v); contacts(B, g, Ge, tangent(B, Ge, d), T, Te); N.s.l = Te[0]; N.s.r = Te[1]; return; }
    V3 t = leaving(B.e, v); if (W.empty()) { Surf<Expr> p; p.type = ST::Plane; p.o = m.vexpr(v); V3 a = unit(cross(t, std::fabs(t.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b = cross(t, a); p.ex = {Expr(a.x), Expr(a.y), Expr(a.z)}; p.ey = {Expr(b.x), Expr(b.y), Expr(b.z)}; W.push_back(p); }
    std::vector<int> id; for (auto &w : W) id.push_back(m.add_surf(w)); here = B.e; law.seg = 0; locate_law(N.X); N.vc = ball_vertex(fs, N.X, guess(B, N.X, law.at(N.X)), N.r, id); N.C = m.V[N.vc].x;
    for (int k = 0; k < 2; k++) if (seam[k] >= 0) N.v[k] = -2 - seam[k];         // contact points on seams: registered when the section is known
  }
  V3 guess(const Step &s, const V3 &X, double r) { if (cham) return X; V3 a = outward(s.f[0], X), b = outward(s.f[1], X), h = unit(a + b); return X + h * (q * r / std::max(0.05, dot(h, a))); }

  // the narrowest bend of an edge between a plane and a wall upright on it, on the side of the ball: no larger ball fits there. Other blends can need a smaller radius still, so it is a bound only
  std::string tightest(const Step &st) {
    if (cham || (!m.flat(st.f[0]) && !m.flat(st.f[1]))) return ""; double least = 1e300; V3 at; const double h = 1e-3;
    for (int i = 1; i < 200; i++) { const double t = i / 200.0; const V3 X = m.epoint(st.e, t), a = m.epoint(st.e, t - h) - X, b = m.epoint(st.e, t + h) - X, n0 = outward(st.f[0], X), n1 = outward(st.f[1], X), k = (a + b) * (1 / (norm(a) * norm(b))); if (std::fabs(dot(n0, n1)) > 1e-6) return ""; if (dot(k, n0 + n1) * q > 0 && 1 / norm(k) < least) least = 1 / norm(k), at = X; }
    if (!(least < rmax)) return ""; char t[160]; std::snprintf(t, sizeof t, ": it bends with the radius %.4g at %s, and no larger ball fits there", least, where(at).c_str()); return t; }
  std::string length_text(int e) const { double L = 0; const auto &p = m.E[e].poly; for (size_t i = 1; i < p.size(); i++) L += norm(p[i] - p[i - 1]); if (p.size() < 2) L = norm(m.epoint(e, 1) - m.epoint(e, 0)); char t[24]; std::snprintf(t, sizeof t, "%.4g", L); return t; }
  std::string used_up(int e, const V3 &X) { return "the radius is too large: the fillet runs over the end of a neighbouring edge: the one at " + where(m.epoint(e, 0.5)) + " is " + length_text(e) + " long, and the fillet would end on it at " + where(X) + "; a smaller radius is needed"; }
  // position of X along edge e, 0 to 1; outside that range if the edge has to be continued past vertex v
  double along(int e, int v, const V3 &X) {
    double f, d = m.eproject(e, X, f); if (d <= tol) return f;
    const std::string msg = used_up(e, X); const Edge E = m.E[e]; const bool first = E.v0 == v; if (E.v0 == E.v1 || std::fabs(f - (first ? 0 : 1)) > 1e-9) fail(msg);
    if (E.curve < 0) { const V3 V = m.V[v].x; if (dot(X - V, leaving(e, v)) >= 0) fail(msg); for (int f : ef[e]) if (std::fabs(sdist(surf(f), X)) > tol) fail(msg); return first ? -norm(X - V) / E.len : 1 + norm(X - V) / E.len; }
    const auto &c = m.ev().curve(E.curve); if (c.type == CT::Nurbs) fail("the fillet ends on a face whose spline edge would have to be continued"); double t = project(c, X); if (norm(c.eval<double>(t) - X) > tol) fail(msg);
    const double t0 = first ? E.t0 : E.t1; if (c.type == CT::Ellipse) t = t0 + std::remainder(t - t0, 2 * PI); f = (t - E.t0) / (E.t1 - E.t0); if (first ? f > 0 : f < 1) fail(msg); return f; }
  std::set<int> grown;                                      // faces that continue past their old outline
  void shorten(int e, int v, int w) {                       // edge e now ends at w instead of v; it can also become longer
    const double f = along(e, v, m.V[w].x); if (m.E[e].v0 == v ? f > 1 - 1e-9 : f < 1e-9) fail(used_up(e, m.V[w].x)); if (std::fabs(f - (m.E[e].v0 == v ? 0 : 1)) < 1e-9) fail(used_up(e, m.V[w].x));
    if (f < 0 || f > 1) for (int g : ef[e]) grown.insert(g);
    newv[{e, v}] = w; }
  int face_surf(int f) { return grown.count(f) ? sid(f) : m.F[f].surf; }

  // The faces around a vertex from the first to the second face of an edge that ends there, with the edges between them
  void around(int v, const Step &st, int *ends, std::vector<int> &faces, std::vector<int> &rays) {
    int f = st.f[0], last = st.e; std::vector<int> E; while (E.size() < ve[v].size()) { int next = -1; for (int e : ve[v]) if (e != last && std::count(ef[e].begin(), ef[e].end(), f)) { if (next >= 0) fail("a face touches the end of the edge twice"); next = e; } if (next < 0 || ef[next].size() != 2) fail("the faces at the end of the edge do not form a ring"); if (next == st.e) break; E.push_back(next); last = next; f = ef[next][0] == f ? ef[next][1] : ef[next][0]; if (f != st.f[1]) faces.push_back(f); }
    if (f != st.f[0] && E.size() + 1 != ve[v].size()) fail("the faces at the end of the edge do not form a ring"); if (E.size() + 1 != ve[v].size() || faces.size() + 1 != E.size()) fail("the faces at the end of the edge do not form a ring");
    if (smooth(E[0]) || smooth(E.back())) fail("the edge ends at a face that is tangent to its neighbour"); ends[0] = E[0]; ends[1] = E.back(); rays.assign(E.begin() + 1, E.end() - 1); }
  // End of a blend at such faces: it cuts the edges between them, and its border has one curve on each
  std::vector<int> closed_fan(const Blend &b, int k, int v, int *vx, double *tx, const std::function<double(int, double)> &reach) {
    const auto &F = b.fan[k]; std::vector<int> P(F.size() + 1), caps; for (int z = 0; z < 2; z++) { const int g = z ? F.back() : F[0]; tx[z] = b.u[0] + (b.u[1] - b.u[0]) * reach(g, z); P[z ? F.size() : 0] = vx[z] = implicit({sid(g)}, {b.cid[z]}, m.ev().curve(b.cid[z]).eval<double>(tx[z])); shorten(b.ends[k][z], v, vx[z]); }
    for (size_t i = 0; i < b.rays[k].size(); i++) { const int e = b.rays[k][i]; const Edge E = m.E[e]; const auto &S = m.ev().surf(b.fs); const bool first = E.v0 == v; auto off = [&](double f) { return sdist(S, m.epoint(e, first ? f : 1 - f)); }; double lo = 0, hi = -1; const double s = off(0); const int N = 400; for (int j = 1; j < N && hi < 0; j++) { const double f = double(j) / N; if (off(f) * s <= 0) hi = f; else lo = f; } if (hi < 0) fail("the blend does not reach the edge at " + where(m.epoint(e, 0.5)) + ", which starts at its end"); for (int j = 0; j < 60; j++) { const double f = 0.5 * (lo + hi); (off(f) * s > 0 ? lo : hi) = f; }
      const V3 X = m.epoint(e, first ? lo : 1 - lo); P[i + 1] = E.curve >= 0 ? implicit({b.fs}, {E.curve}, X) : implicit({b.fs, E.s1, E.s2}, {}, X); shorten(e, v, P[i + 1]); }
    for (size_t i = 0; i < F.size(); i++) { caps.push_back(between(b.fs, sid(F[i]), P[i], P[i + 1], "the end of a blend on one of several faces was not found")); inserted[F[i]].push_back(caps.back()); } return caps; }

  // ------------------------------------------------------------------------------------------------ one blend face per edge
  void blend(const Step &st, Node &A, Node &B) {
    // Towards a point where the faces are tangent the surfaces of the centres touch each other: they do not give the path there. The edge itself is the path then, and every section lies in a plane across it
    const bool by_edge = (A.point && !A.rest) || (B.point && !B.rest), even = law.constant && !A.point && !B.point; if (by_edge) turning.insert(st.e);
    if ((A.soft > 0 || B.soft > 0) && norm(A.X - B.X) < 1e-3 * L) fail("an edge that closes at a joint which is not smooth has to be divided");
    if (!cham && A.soft > 0) A.vc = A.own[1], A.r = A.ownr[1], A.C = m.V[A.vc].x; if (!cham && B.soft > 0) B.vc = B.own[0], B.r = B.ownr[0], B.C = m.V[B.vc].x;
    // The difference at a joint fades towards the other end of the edge. The path of an open end stops anywhere beyond the edge, so the place of the ball at the vertex is taken there
    int away_end[2] = {-1, -1}; if (A.soft > 0 || B.soft > 0) for (int k = 0; k < 2; k++) if (const Node &N = k ? B : A; N.open) { if (cham) { away_end[k] = N.at; continue; } here = st.e; locate_law(N.X); Expr z; const V3 a = across(leaving(st.e, N.at)); const E3 V = m.vexpr(N.at), w = tangent(st, V, leaving(st.e, N.at)), b = unit(cst(a) - w * dot(w, cst(a))); away_end[k] = ball_vertex({st.f[0], st.f[1]}, N.X, guess(st, N.X, law.at(N.X)), z, {m.add_surf(plane_at(V, b, cross(w, b)))}); }
    here = st.e; const std::set<int> fs{st.f[0], st.f[1]}; const Edge E = m.E[st.e]; const int va = st.fwd ? E.v0 : E.v1, vb = st.fwd ? E.v1 : E.v0; V3 mid = m.epoint(st.e, 0.5), ta = leaving(st.e, va), tb = leaving(st.e, vb) * -1.0;
    const bool two = one_way && !cham && !by_edge; if (two) { for (int k = 0; k < 2; k++) { tip[k] = m.V[k ? vb : va].x; ray[k][0] = guess(st, tip[k], law.at(tip[k])); ray[k][1] = k ? tb : ta * -1.0; } now_edge = st.e; } struct Leave { Filleter &F; ~Leave() { F.now_edge = F.part = -1; } } leave{*this};
    std::array<Surf<double>, 2> sv[2]; for (int k = 0; k < 2; k++) { if (two) part = k; sv[k] = {surf(st.f[0]), surf(st.f[1])}; } auto wall_at = [&](int z, const V3 &C) -> const Surf<double> & { pick(C); return sv[two ? part : 0][z]; }; const double d0 = side(st.f[0], mid), d1 = side(st.f[1], mid); auto radius = [&](const V3 &X) { locate_law(X); return law.at(X); }; const double rb = 0.5 * (radius(m.V[va].x) + radius(m.V[vb].x)); auto size = [&](const V3 &X) { return cham ? rmax : radius(X); };      // for steps and margins
    std::vector<Surf<double>> bases[2]; for (int k = 0; k < (two ? 2 : 1); k++) { if (by_edge) for (int f : fs) bases[k].push_back(surf(f)); else bases[k] = centre_surfs(fs, rb, mid, two ? &ray[k][0] : nullptr); } auto base_at = [&](const V3 &C) -> const std::vector<Surf<double>> & { pick(C); return bases[two ? part : 0]; }; const int pos0 = st.f[0] < st.f[1] ? 0 : 1, pos1 = 1 - pos0; auto feet = [&](const V3 &C, const V3 &t, double r, V3 *T, int *g = nullptr) { if (cham) { int h[2]; pick(st, A.open ? nullptr : &A, B.open ? nullptr : &B, C, t, g ? g : h, T); return; } T[0] = touch(wall_at(0, C), d0, C, r); T[1] = touch(wall_at(1, C), d1, C, r); };
    // spine of the centres for the mean radius, marched by arc length
    auto rough = [&](const V3 &X, const V3 &t) { V3 C = by_edge ? X : guess(st, X, rb); if (!solve(base_at(C), C, &X, &t)) fail("no ball of this radius touches both faces"); return C; };
    const auto at_rest = [&](const Node &N) { return N.X + (N.C - N.X) * (rb / val(N.r)); };      // with the mean radius
    V3 Ga = A.rest ? at_rest(A) : rough(m.V[va].x, ta), Gb = B.rest ? at_rest(B) : rough(m.V[vb].x, tb);
    V2 foot0[2] = {{1e300, 0}, {1e300, 0}}; int was = -1;      // of the last centre on spline faces
    // an edge along which the faces become tangent is followed as a curve; the surfaces give its direction only beyond its ends
    const bool crosses = turning.count(st.e); auto on_edge = [&](const V3 &X, double &f) { if (!crosses) return false; m.eproject(st.e, X, f); return f > ((st.fwd ? A : B).point ? -1 : 1e-9) && f < ((st.fwd ? B : A).point ? 2 : 1 - 1e-9); };
    // where a ball comes to rest the two surfaces of the centres touch each other too, but their curve goes on through that point: next to it the direction is interpolated between two places at both sides
    struct Rest { bool on = false; V3 C, t, b; double h = 0; } rest[2];
    auto resting = [&](const V3 &X) -> const Rest * { for (auto &q : rest) if (q.on && norm(X - q.C) < q.h) return &q; return nullptr; };
    for (int k = 0; k < 2; k++) if (const Node &N = k ? B : A; N.rest) { Rest &q = rest[k]; q.C = at_rest(N); q.h = 1e-3 * std::min(rb, norm(Ga - Gb)); V3 t = unit(k ? tb : ta), P[2]; for (int it = 0; it < 8; it++) { for (int i = 0; i < 2; i++) { P[i] = q.C + t * (i ? q.h : -q.h); if (!solve(base_at(P[i]), P[i], &P[i], &t)) fail("the path of the ball ends"); } const V3 w = unit(P[1] - P[0]); const double d = norm(w - t); t = w; if (d < 1e-13) break; } q.t = t; q.b = (P[1] + P[0] - q.C * 2.0) / (q.h * q.h); q.on = true; }
    auto dir = [&](const V3 &X, const V3 &ref) { if (const Rest *q = resting(X)) { const V3 t = unit(q->t + q->b * dot(X - q->C, q->t)); return dot(t, ref) < 0 ? t * -1.0 : t; } double f; if (on_edge(X, f)) { const V3 t = unit(m.etangent(st.e, f)); return dot(t, ref) < 0 ? t * -1.0 : t; } V3 a, b; const auto &base = base_at(X); if (two && part != was) foot0[0] = foot0[1] = {1e300, 0}, was = part; near_to(base[0], X, a, foot0); near_to(base[1], X, b, foot0 + 1); const V3 t = unit(cross(a, b)); return dot(t, ref) < 0 ? t * -1.0 : t; };
    auto advance = [&](V3 &X, V3 &t, double h) { V3 k1 = dir(X, t), k2 = dir(X + k1 * (h / 2), k1), k3 = dir(X + k2 * (h / 2), k2), k4 = dir(X + k3 * h, k3); X = X + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6); if (double f; on_edge(X, f)) X = m.epoint(st.e, f); else if (resting(X)) {} else if (!solve(base_at(X), X, nullptr, nullptr, foot0)) fail("the path of the ball ends"); t = dir(X, k4); };
    // the path of the centres for the mean radius only orders the sections; it ends next to the balls of the nodes
    if (!cham) for (Node *k : {&A, &B}) if (!k->open && !k->point) { V3 X = k->C, t = k == &A ? ta : tb; if (!solve(base_at(X), X)) fail("no ball of this radius touches both faces"); if (!even) for (int i = 0; i < 20; i++) { t = dir(X, t); const double z = dot(k->C - X, t); if (std::fabs(z) < 1e-15 * L) break; advance(X, t, z); } (k == &A ? Ga : Gb) = X; }
    const double h0 = std::min(E.len, norm(Gb - Ga) + size(mid)) / 64; double len = 0;
    // the path is followed once: places at every step, kept for the sections. behind: the part before Ga, from there backwards
    struct Place { double s; V3 X, t; }; std::vector<Place> track, behind, sub; double bend = 0;      // bend: curvature at the last step. Steps turn by 0.03 or less, so that the arc length is right to 1e-11
    auto stride = [&] { return std::max(h0 / 256, std::min(h0, 0.025 / std::max(bend, 1e-300))); };
    std::function<void(V3 &, V3 &, double)> go = [&](V3 &X, V3 &t, double h) { const V3 X1 = X, t1 = t; const double b = bend; advance(X, t, h); bend = norm(t - t1) / h; if (h > h0 / 128 && (bend * h > 0.03 || std::fabs(bend - b) * h > 0.005)) { X = X1; t = t1; go(X, t, 0.5 * h); go(X, t, 0.5 * h); } else sub.push_back({h, X, t}); };      // the curvature can rise suddenly, as at the nose of an aerofoil
    auto follow = [&](V3 &X, V3 &t, double h, double y) { sub.clear(); go(X, t, h); for (auto &q : sub) track.push_back({y += q.s, q.X, q.t}); };      // keeps the parts of a divided step: place_at() makes one step from the nearest place
    { V3 X = Ga, t = dir(X, ta); { V3 Y = X, w = t; go(Y, w, 1e-3 * h0); } track.push_back({0, X, t}); for (int it = 0;; it++) { const double h = stride(), left = dot(Gb - X, t); if (norm(Gb - X) < 1.5 * h && left < h) { for (int k = 0; k < 6; k++) { double z = dot(Gb - X, t); advance(X, t, z); len += z; } if (norm(X - Gb) > 100 * tol) fail("the path of the ball misses the end of the edge"); track.push_back({len, X, t}); break; } if (it > 20000) fail("the path of the ball does not reach the end of the edge (radius too large?)"); follow(X, t, h, len); len += h; } }
    if (len <= 0) fail("the radius is too large for the edge");
    // open ends: the ball rolls on until both contact points have passed the end face
    double ext[2] = {0, 0}; int gf[2] = {-1, -1}, ends[2][2]; std::vector<int> fan[2], rays[2];
    // every edge between the faces of a fan has to leave the space of the blend before the section at X: it does so where it comes within r of the path of the centres
    auto beyond = [&](int k, const V3 &X, const V3 &t, double r) { for (int e : rays[k]) { const Edge &E = m.E[e]; const bool first = E.v0 == (k ? vb : va); double in = -1; if (cham) in = std::min(1.0, 3 * rmax / E.len); for (int i = 1; i <= 400 && in < 0; i++) { const double f = i * std::min(1.0 / 400, 0.05 * r / E.len); if (f > 1) break; const V3 d = m.epoint(e, first ? f : 1 - f) - X; if (norm(d - t * dot(d, t)) < r) in = f; } if (in < 0) continue; if (dot(X - m.epoint(e, first ? in : 1 - in), t) < 0.05 * r) return false; } return true; }; for (int k = 0; k < 2; k++) if ((k ? B : A).open) {
      int v = k ? vb : va; auto &es = ve[v]; const bool many = es.size() > 3 && (k ? B : A).cap; if (es.size() < 3) fail("the edge must end where at least three edges meet"); if (es.size() > 3 && !many) around(v, st, ends[k], fan[k], rays[k]); if (!fan[k].empty()) gf[k] = fan[k][0]; else for (int e : es) if (e != st.e) { auto &g = ef[e]; for (int z = 0; z < 2; z++) if (std::count(g.begin(), g.end(), st.f[z])) { ends[k][z] = e; if (many) continue; for (int f : g) if (f != st.f[0] && f != st.f[1]) { if (gf[k] >= 0 && gf[k] != f) fail("the edge must end on a single face"); gf[k] = f; } } if (smooth(e)) fail("the edge ends at a face that is tangent to its neighbour"); }
      if (gf[k] < 0 && !many) fail("the edge must end on a single face"); const double bent = many || !fan[k].empty() ? 9 : turn(v, st.f, gf[k]); if (bent < 0.1 && (k ? B : A).mitre < 0) { char t[200]; std::snprintf(t, sizeof t, "the edge goes on at %s, where its face turns by %.2g rad: select the next edge too, or give chain_angle", where(m.V[v].x).c_str(), bent); fail(t); }
      double thin = 1e300; for (int f : {st.f[0], st.f[1], gf[k]}) if (f >= 0 && surf(f).type == ST::Cone) thin = std::min(thin, surf(f).a); const bool tight = (k ? B : A).mitre >= 0 && !cham && one_way;      // the contact line enters a thin rod for a short way only, and meets a wall that runs around on its other side too: beyond the section through the corner is enough, as the common ball of the corner has to be passed too
      const Surf<double> g = tight || many || bent < 0.1 ? plane_at(m.V[v].x, across(leaving(st.e, v)), cross(leaving(st.e, v), across(leaving(st.e, v)))) : surf(gf[k]); const Surf<double> g1 = fan[k].empty() ? g : surf(fan[k].back()); const V3 inside = m.epoint(st.e, (k == 1) == st.fwd ? 0.98 : 0.02); const double in = sdist(g, inside) > 0 ? 1 : -1, in1 = sdist(g1, inside) > 0 ? 1 : -1; V3 X = k ? Gb : Ga, t = k ? dir(X, tb) : dir(X, ta * -1.0); const bool corner = (k ? B : A).mitre >= 0 || (k ? B : A).cap, past = (k ? B : A).mitre >= 0 && !cham; const double past_by = tight ? std::min(0.02, 0.2 * thin / rmax) : 0.02; std::vector<V3> apex; if (past) { const std::set<int> F{st.f[0], st.f[1], gf[k]}; apex.push_back(ball_centre(F, m.V[v].x)); if (!laws.empty()) for (int e : es) if (group.count(e) && group.at(e) != now) apex.push_back(as_edge(e, [&] { return ball_centre(F, m.V[v].x); })); }      // also with the radius of the blend that it meets
      double far = 0; if (cham && corner) for (int z = 0; z < 2; z++) { const V3 a = leaving(st.e, v), c = leaving(ends[k][z], v); if (dot(c, into(z, outward(st.f[z], m.V[v].x), a * (k ? -1.0 : 1.0))) < 0 || (uneven_cut() && dot(a, c) < 0)) far = std::max(far, 1.2 * rmax * (1 + dot(a, c)) / std::max(0.05, norm(cross(a, c)))); }      // at an inner corner of a face the contact curves cross behind the vertex
      for (int it = 0;; it++) { V3 T[2], P = X; double r = size(X); if (!even && !ball(fs, mid, P, r, &X, &t)) fail("no ball of this radius touches both faces"); feet(P, dir(P, k ? tb : ta), r, T); if (ext[k] >= far && sdist(g, T[0]) * in < -past_by * r && sdist(g1, T[1]) * in1 < -past_by * r && std::all_of(apex.begin(), apex.end(), [&](const V3 &c) { return dot(X - c, t) > 0.05 * r; }) && (fan[k].size() < 2 || beyond(k, X, t, r))) break; if (it > 200) fail("the fillet does not end on the face at the end of the edge; a smaller radius may end there"); const int sub_n = std::max(1, (int)std::ceil(0.1 * r / stride())); for (int i = 0; i < sub_n; i++) { sub.clear(); go(X, t, 0.1 * r / sub_n); for (auto &q : sub) { ext[k] += q.s; if (k) track.push_back({len + ext[1], q.X, q.t}); else behind.push_back({-ext[0], q.X, -q.t}); } } } }
    // number of stations from the interpolation error halfway between them
    const double total = ext[0] + len + ext[1]; track.insert(track.begin(), behind.rbegin(), behind.rend()); for (auto &q : track) q.s += ext[0]; const V3 X0 = track[0].X; const int ns = (int)track.size() - 1;
    auto place_at = [&](double y, V3 &X, V3 &t) { size_t i = std::upper_bound(track.begin(), track.end(), y, [](double x, const Place &q) { return x < q.s; }) - track.begin(); i = i ? i - 1 : 0; if (i + 1 < track.size() && track[i + 1].s - y < y - track[i].s) i++; X = track[i].X; t = track[i].t; if (std::fabs(y - track[i].s) > 1e-14 * total) advance(X, t, y - track[i].s); };
    // the path is less smooth where a contact point crosses a knot of a NURBS face: the blend gets breaks there
    std::vector<double> cuts{0, total}; for (int z = 0; z < 2; z++) { const auto &b0 = sv[0][z]; if (b0.type != ST::Nurbs) continue; for (int side = 0; side < (two ? 2 : 1); side++) { const auto &b0 = sv[side][z]; const std::vector<double> kn[2] = {::sc::rough(*b0.ku, b0.pu), ::sc::rough(*b0.kv, b0.pv)}; if (kn[0].size() + kn[1].size() < 5) continue;
      auto foot = [&](const V3 &X, const V3 &t) { V3 P = X, T[2]; double r = size(X); if (!even && !ball(fs, mid, P, r, &X, &t)) fail("no ball of this radius touches both faces"); feet(P, dir(P, ta), r, T); if (two && part != side) return V2{1e300, 1e300}; return project(b0, T[z]); };
      V2 a = foot(X0, track[0].t); for (int i = 0; i < ns; i++) { const V3 X1 = track[i].X, t1 = track[i].t; const double h = track[i + 1].s - track[i].s; const V2 b = foot(track[i + 1].X, track[i + 1].t);
        for (int c = 0; c < 2; c++) for (size_t j = 1; j + 1 < kn[c].size(); j++) { const double k = kn[c][j], ya = (c ? a.v : a.u) - k, yb = (c ? b.v : b.u) - k; if (std::max(std::fabs(ya), std::fabs(yb)) > 1e200 || (ya < 0) == (yb < 0) || std::fabs(yb - ya) > 0.3 * (kn[c].back() - kn[c].front()) || std::fabs(yb - ya) < 1e-9 * (kn[c].back() - kn[c].front())) continue;
            double lo = 0, hi = h; for (int it = 0; it < 45; it++) { const double x = 0.5 * (lo + hi); V3 Y = X1, w = t1; advance(Y, w, x); const V2 q = foot(Y, w); (((c ? q.v : q.u) - k < 0) == (ya < 0) ? lo : hi) = x; } cuts.push_back(track[i].s + 0.5 * (lo + hi)); }
        a = b; } } }
    // a law through points is smooth between them only
    std::vector<std::pair<double, int>> at_point; if (!law.P.empty()) for (size_t i = 0; i < law.P.size(); i++) { const V3 P = val(law.P[i]), T = val(law.T[i]); const double p = place(st.e, P); double d; if (std::fabs(p - std::round(p)) < 1e-6 || m.eproject(st.e, P, d) > 10 * tol) continue; auto h = [&](const V3 &X, const V3 &t) { V3 Q = X; double r; if (!ball(fs, mid, Q, r, &X, &t)) fail("no ball of this radius touches both faces"); return dot(Q - P, T); };
        for (int j = 0; j < ns; j++) { const V3 &X1 = track[j].X, &t1 = track[j].t, &X = track[j + 1].X, &t = track[j + 1].t; const double w = track[j + 1].s - track[j].s; if (norm(X - P) > 4 * w + 4 * rmax || h(X1, t1) > 0 || h(X, t) <= 0) continue; double lo = 0, hi = w; for (int it = 0; it < 45; it++) { const double x = 0.5 * (lo + hi); V3 Y = X1, q1 = t1; advance(Y, q1, x); (h(Y, q1) <= 0 ? lo : hi) = x; } cuts.push_back(track[j].s + 0.5 * (lo + hi)); at_point.push_back({cuts.back(), (int)i}); } }
    // the same where a contact point of a chamfer passes to a face with another curvature
    if (cham) { V3 T[2]; int a[2], b[2]; feet(X0, track[0].t, 0, T, a); for (int i = 0; i < ns; i++) { const V3 X1 = track[i].X, t1 = track[i].t; const double h = track[i + 1].s - track[i].s; feet(track[i + 1].X, track[i + 1].t, 0, T, b); for (int z = 0; z < 2; z++) if (a[z] != b[z] && !same_surface(a[z], b[z])) { double lo = 0, hi = h; for (int it = 0; it < 45; it++) { const double x = 0.5 * (lo + hi); V3 Y = X1, w = t1; int c[2]; advance(Y, w, x); feet(Y, w, 0, T, c); (c[z] == a[z] ? lo : hi) = x; } cuts.push_back(track[i].s + 0.5 * (lo + hi)); } a[0] = b[0]; a[1] = b[1]; } }
    std::sort(cuts.begin(), cuts.end()); { std::vector<double> q{0}; for (double x : cuts) if (x - q.back() > 1e-6 * total && total - x > 1e-6 * total) q.push_back(x); q.push_back(total); cuts = q; } int np = (int)cuts.size() - 1;
    if (np > 1) { V3 X = X0, t = track[0].t; track = {{0, X, t}}; for (int k = 0; k < np; k++) { for (double y = cuts[k];;) { const double left = cuts[k + 1] - y, h = stride(); if (left < 1.5 * h) { follow(X, t, left, y); track.back().s = cuts[k + 1]; break; } follow(X, t, h, y); y += h; } } }      // the arc length is accurate only if no step crosses a break
    E3 axo, axz; int kind = np == 1 && (cham || (even && at_point.empty())) ? exact(st, axo, axz) : 0; if (!cham) kind = kind == 1 ? 3 : 0; /* 3: along a line between two surfaces that are straight there, a ball of constant radius touches both along lines: two sections are enough */ if (A.soft > 0 || B.soft > 0) kind = 0; if (kind == 2) { V3 T[2]; feet(X0, dir(X0, ta), 0, T); if (std::fabs(dot(T[1] - T[0], val(axz))) < 1e-6 * L) kind = 0; }      // a flat ring: a cone only at other parameter values
    std::vector<std::array<int, 2>> held; std::vector<std::array<V3, 2>> at0;
    std::vector<V3> G, D; std::vector<double> U; std::vector<double> K; std::vector<std::vector<double>> inv, der; int n = 0; const int trial[] = {10, 13, 17, 23, 31, 43, 61, 87, 121};
    auto derivative = [&](int c, const std::vector<double> &u) { der.assign(c, std::vector<double>(c)); Curve<double> k; k.type = CT::Nurbs; k.p = DEG; k.k = std::make_shared<std::vector<double>>(K); k.cp.assign(c, V3()); for (int j = 0; j < c; j++) { for (int i = 0; i < c; i++) k.cp[i] = V3(inv[i][j], 0, 0); for (int i = 0; i < c; i++) der[i][j] = k.d1(u[i]).x; } };
    // one level more than the shape needs, for its derivatives
    double err = 0; bool fine = false; if (kind == 3) { G = {track.front().X, track.back().X}; D = {track.front().t, track.back().t}; U = {0, 1}; K = {0, 0, 1, 1}; inv = {{1, 0}, {0, 1}}; n = 2; }
    else if (kind) { for (const Place *q : {&track.front(), &track.back()}) { V3 T[2]; int g[2]; feet(q->X, q->t, 0, T, g); G.push_back(q->X); D.push_back(q->t); held.push_back({g[0], g[1]}); at0.push_back({T[0], T[1]}); } U = {0, 1}; n = 2; }
    else for (int level = 0; level < 9; level++) { const int cc = trial[level], c = np * (cc - 1) + 1; if (c > 1400) break;
      std::vector<V3> g(2 * c - 1), d(2 * c - 1); for (int k = 0; k < np; k++) for (int i = k ? 1 : 0; i <= 2 * (cc - 1); i++) { const double y = i % 2 ? 0.5 * (station(i / 2, cc) + station(i / 2 + 1, cc)) : station(i / 2, cc); const int j = 2 * k * (cc - 1) + i; place_at(cuts[k] + (cuts[k + 1] - cuts[k]) * y, g[j], d[j]); }
      // interpolation piece by piece; the parameter is the arc length
      std::vector<double> u(c); { std::vector<double> x(cc), k0; std::vector<std::vector<double>> i0; for (int i = 0; i < cc; i++) x[i] = station(i, cc); thread_local std::map<int, std::pair<std::vector<double>, std::vector<std::vector<double>>>> known; auto it = known.find(cc); if (it == known.end()) { interp_matrix(x, DEG, k0, i0); it = known.emplace(cc, std::make_pair(k0, i0)).first; } k0 = it->second.first; i0 = it->second.second; inv.assign(c, std::vector<double>(c, 0.0)); K.assign(DEG + 1, 0.0);
        for (int k = 0; k < np; k++) { const double a = cuts[k] / total, w = (cuts[k + 1] - cuts[k]) / total; const int o = k * (cc - 1); for (int i = 0; i < cc; i++) { u[o + i] = i == cc - 1 ? cuts[k + 1] / total : a + w * x[i]; if (k == 0 || i > 0) for (int j = 0; j < cc; j++) inv[o + i][o + j] = i0[i][j]; } for (double z : k0) if (z > 0 && z < 1) K.push_back(a + w * z); for (int i = 0; i < (k + 1 < np ? DEG : DEG + 1); i++) K.push_back(cuts[k + 1] / total); } }
      if (!even) derivative(c, u);
      std::vector<V3> Cs(g.size()); std::vector<double> rs(g.size()); for (size_t i = 0; i < g.size(); i++) { rs[i] = rb; Cs[i] = g[i]; if ((i == 0 && A.point) || (i + 1 == g.size() && B.point)) continue; if (!even && !ball(fs, mid, Cs[i], rs[i], &g[i], &d[i])) fail("no ball of this radius touches both faces"); }
      if (!even) { if (!A.open) Cs[0] = A.C, rs[0] = val(A.r); if (!B.open) Cs.back() = B.C, rs.back() = val(B.r); }
      std::vector<std::array<int, 2>> hs; std::vector<std::array<V3, 2>> hT; std::vector<V3> l, r, p; std::vector<double> w; std::vector<V3> Ce; std::vector<double> re; for (int i = 0; i < c; i++) Ce.push_back(Cs[2 * i]), re.push_back(rs[2 * i]);
      for (int i = 0; i < c; i++) { V3 T[2]; int g[2] = {-1, -1}; feet(Ce[i], d[2 * i], re[i], T, g); if (cham) { hs.push_back({g[0], g[1]}); hT.push_back({T[0], T[1]}); l.push_back(T[0]); r.push_back(T[1]); continue; } if ((i == 0 && A.point) || (i == c - 1 && B.point)) { const V3 &X = m.V[(i ? B : A).at].x; l.push_back(X); r.push_back(X); p.push_back(X); w.push_back(1); continue; } const V3 dc = even ? d[2 * i] : combine(der[i], Ce); const double dr = even ? 0 : combine(der[i], re); if (dr * dr > 0.9 * dot(dc, dc)) fail("the radius changes too fast along the edge"); auto s = section<double>(Ce[i], dc, dr, re[i], T[0], T[1]); l.push_back(s.l); r.push_back(s.r); p.push_back(s.mid * s.w); w.push_back(s.w); }
      Shift<double> move; for (int k = 0; k < 2; k++) move.end[k] = away_end[k] >= 0 ? m.V[away_end[k]].x : Ce[k ? c - 1 : 0]; for (int k = 0; k < 2; k++) if (const Node &N = k ? B : A; N.soft > 0) { const int i = k ? c - 1 : 0; move.on[k] = true; move.l[k] = val(N.s.l) - l[i]; move.r[k] = val(N.s.r) - r[i]; if (!cham) move.p[k] = val(N.s.mid) * val(N.s.w) - p[i], move.w[k] = val(N.s.w) - w[i]; const V3 &t = d[2 * i]; auto off = [&](const V3 &x) { return norm(x - t * dot(x, t)); };      // along the blend the ends may move, as where a third edge leans
        for (FillReport *q : {&rep, &joint_report}) q->angle = std::max(q->angle, N.soft), q->position = std::max({q->position, off(move.l[k]), off(move.r[k]), off(move.p[k])}); }
      if (cham && (move.on[0] || move.on[1])) for (int i = 0; i < c; i++) { V3 none; double one = 0; const Node *N = i == 0 && A.soft > 0 ? &A : i == c - 1 && B.soft > 0 ? &B : nullptr; if (N) l[i] = val(N->s.l), r[i] = val(N->s.r); else if (i && i < c - 1) faded(st, move, Ce[i], l[i], r[i], none, one); }
      for (int i = 0; i < c && !cham; i++) if (const Node *N = i == 0 && A.soft > 0 ? &A : i == c - 1 && B.soft > 0 ? &B : nullptr) l[i] = val(N->s.l), r[i] = val(N->s.r), p[i] = val(N->s.mid) * val(N->s.w), w[i] = val(N->s.w); else if (i && i < c - 1) faded(st, move, Ce[i], l[i], r[i], p[i], w[i]);
      err = 0; std::vector<double> part(np, 0.0); std::vector<V3> cl, cr, cp; for (int i = 0; i < c; i++) { cl.push_back(combine(inv[i], l)); cr.push_back(combine(inv[i], r)); if (!cham) cp.push_back(combine(inv[i], p)); }
      auto spline = [&](const std::vector<V3> &z) { Curve<double> k; k.type = CT::Nurbs; k.p = DEG; k.k = std::make_shared<std::vector<double>>(K); k.cp = z; return k; }; auto at = [&](const std::vector<V3> &z, double x) { return spline(z).eval<double>(x); };
      Curve<double> path, rad; if (!even) { std::vector<V3> z, q; for (int i = 0; i < c; i++) z.push_back(combine(inv[i], Ce)), q.push_back(V3(combine(inv[i], re), 0, 0)); path = spline(z); rad = spline(q); }
      for (int i = 0; i + 1 < c; i++) { double x = 0.5 * (u[i] + u[i + 1]); V3 a = at(cl, x), b = at(cr, x); V3 T[2]; feet(Cs[2 * i + 1], d[2 * i + 1], rs[2 * i + 1], T); double &e = part[i / (cc - 1)]; if (cham) { V3 none; double one = 0; faded(st, move, Cs[2 * i + 1], T[0], T[1], none, one); e = std::max({e, norm(a - T[0]), norm(b - T[1])}); continue; } { const V3 &Q = Cs[2 * i + 1]; e = std::max({e, std::fabs(sdist(wall_at(0, Q), a)), std::fabs(sdist(wall_at(1, Q), b))}); } auto s = even ? section<double>(Cs[2 * i + 1], d[2 * i + 1], 0.0, rb, T[0], T[1]) : section<double>(Cs[2 * i + 1], path.d1(x), rad.d1(x).x, rs[2 * i + 1], T[0], T[1]); V3 sp = s.mid * s.w; faded(st, move, Cs[2 * i + 1], s.l, s.r, sp, s.w); e = std::max({e, norm(a - s.l), norm(b - s.r), norm(at(cp, x) - sp)}); }
      for (double e : part) err = std::max(err, e);
      const bool good = err < 1e-9 * L, last = cc == 121 || np * (2 * cc) > 1400; if ((good && fine) || last) { n = c; U = u; held = hs; at0 = hT; for (int i = 0; i < c; i++) G.push_back(g[2 * i]), D.push_back(d[2 * i]); for (int i = 0; i + 1 < c; i++) for (auto *z : {&l, &r}) if (dot((*z)[i + 1] - (*z)[i], D[i]) <= 0) fail("the radius is too large for the curvature of the edge" + tightest(st)); break; } fine = good;
      // pieces that need many sections (the nose of an aerofoil) are halved, the others stay as they are
      const double need = cc * std::pow(err / (1e-9 * L), 1.0 / (DEG + 1));      // the error falls with this power of the number
      if (!good && cc >= 13 && np < 24 && (need > 26 || cc >= 23)) { std::vector<double> q{0}; for (int k = 0; k < np; k++) { if (part[k] > 1e-9 * L) q.push_back(0.5 * (cuts[k] + cuts[k + 1])); q.push_back(cuts[k + 1]); } cuts = q; np = (int)cuts.size() - 1; level = 1; continue; }
      if (!good && level < 7 && need > trial[level + 1]) level++; }      // a level that cannot be enough is left out
    if (err > 0.3 * tol) fail("the blend surface could not be represented accurately enough");
    for (int z = 0; z < 2; z++) for (int k = 0; k < (two ? 2 : 1); k++) { const auto &b0 = sv[k][z]; if (b0.type != ST::Nurbs) continue; const auto b1 = by_edge ? moved(b0, (z ? d1 : d0) * q * rb) : bases[k][z ? pos1 : pos0]; for (V3 X : G) { if (pick(X); two && part != k) continue; double rr = rb; if (by_edge && !ball(fs, mid, X, rr, &X, &ta)) continue; V2 c = project(b0, touch(b0, z ? d1 : d0, X, rb)); V3 Y, a, b, c1, c2; b0.d1(c.u, c.v, Y, a, b); b1.d1(c.u, c.v, Y, c1, c2); if (dot(cross(a, b), cross(c1, c2)) <= 0) fail("the radius is larger than a radius of curvature of a face"); } }
    // the same with expressions of the parameters
    auto drift = [&](const E3 &x) { return x - E3(Expr(val(x).x), Expr(val(x).y), Expr(val(x).z)); }; E3 dA = drift(cham || by_edge || A.open || A.point ? m.vexpr(va) : m.vexpr(A.vc)), dB = drift(cham || by_edge || B.open || B.point ? m.vexpr(vb) : m.vexpr(B.vc));
    std::vector<E3> C(n); std::vector<Expr> r(n); std::array<Surf<Expr>, 2> ee[2]; for (int k = 0; k < 2; k++) { if (two) part = k; ee[k] = {m.surfs[sid(st.f[0])], m.surfs[sid(st.f[1])]}; } auto wall_of = [&](int z, const E3 &X) -> const Surf<Expr> & { pick(val(X)); return ee[two ? part : 0][z]; };
    // planes of the sections move along with the ends of the edge; at the point of a law the section stays in the plane of that point, where the
    // surface has its break, and the others follow by linear interpolation
    std::vector<std::pair<double, Expr>> slide{{0, Expr(0.0)}}; auto carried = [&](double x) { return dA * Expr(1 - x) + dB * Expr(x); };
    auto on_curve = [&](const V3 &X, const Surf<Expr> &p) { return m.vexpr(implicit({m.add_surf(p)}, {E.curve}, X)); };
    auto edge_dir = [&](int i) { double f, g; if (!on_edge(G[i], f)) return tangent(st, C[i], D[i]); const double h = 1e-2 * rmax; const V3 a = across(D[i]), b = cross(D[i], a); E3 Q[4]; const double k[4] = {-2, -1, 1, 2}; for (int j = 0; j < 4; j++) { const V3 X = G[i] + D[i] * (h * k[j]); if (!on_edge(X, g)) return tangent(st, C[i], D[i]); V3 Y = m.epoint(st.e, g); for (int w = 0; w < 5; w++) { const V3 T = m.etangent(st.e, g); g += dot(X - Y, D[i]) / dot(T, D[i]); Y = m.epoint(st.e, g); } Q[j] = on_curve(Y, plane_at(C[i] + cst(D[i] * (h * k[j])), cst(a), cst(b))); }
      return unit((Q[2] - Q[1]) * Expr(8.0) - (Q[3] - Q[0])); };      // differences of fourth order
    auto held_in = [&](int i, const Surf<Expr> &p) { if (double f; cham && on_edge(G[i], f)) { C[i] = on_curve(G[i], p); return; } C[i] = m.vexpr(ball_vertex(fs, mid, G[i], r[i], {m.add_surf(p)})); };
    std::sort(at_point.begin(), at_point.end()); for (auto &q : at_point) for (int i = 1; i + 1 < n; i++) if (std::fabs(U[i] * total - q.first) < 1e-6 * total) { const E3 &T = law.T[q.second], w = unit(cross(T, cst(across(val(T))))); held_in(i, plane_at<Expr>(law.P[q.second], w, cross(T, w))); slide.push_back({U[i], dot(drift(C[i]) - carried(U[i]), cst(D[i]))}); }
    slide.push_back({1, Expr(0.0)});
    for (int i = 0; i < n; i++) { const Node *k = i == 0 && !A.open ? &A : i == n - 1 && !B.open ? &B : nullptr; if (k && cham) { C[i] = m.vexpr(k->at); continue; } if (k && k->point) { C[i] = m.vexpr(k->at) + outer(st.f[0], m.vexpr(k->at)) * (k->r * Expr(q)); r[i] = k->r; continue; } if (k) { C[i] = m.vexpr(k->vc); r[i] = k->r; continue; }
      const double x = U[i]; size_t j = 1; while (j + 1 < slide.size() && x > slide[j].first) j++; if (j + 1 < slide.size() && x == slide[j].first) continue;
      const double w = (x - slide[j - 1].first) / (slide[j].first - slide[j - 1].first); const V3 a = across(D[i]); held_in(i, plane_at<Expr>(cst(G[i]) + carried(x) + cst(D[i]) * (slide[j - 1].second * Expr(1 - w) + slide[j].second * Expr(w)), cst(a), cst(cross(D[i], a)))); }
    std::vector<E3> l(n), rr(n), p(n); std::vector<Expr> w(n); for (int i = 0; i < n; i++) { Node *k = i == 0 && !A.open ? &A : i == n - 1 && !B.open ? &B : nullptr; Section<Expr> s; if (k && ((k->soft == 0 && (cham || k->sec >= 0)) || k->point)) s = k->s; else if (cham) { E3 T[2]; contacts(st, held[i].data(), C[i], crosses ? edge_dir(i) : tangent(st, C[i], D[i]), at0[i].data(), T); s.l = T[0]; s.r = T[1]; } else s = section<Expr>(C[i], even ? cst(D[i]) : combine(der[i], C), even ? Expr(0.0) : combine(der[i], r), r[i], touch(wall_of(0, C[i]), d0, C[i], r[i]), touch(wall_of(1, C[i]), d1, C[i], r[i])); if (k && k->sec < 0 && !k->point) close(*k, k->soft > 0 ? k->s : s, st); l[i] = s.l; rr[i] = s.r; if (!cham) p[i] = s.mid * s.w, w[i] = s.w; }
    if (A.soft > 0 || B.soft > 0) { Shift<Expr> move; for (int k = 0; k < 2; k++) move.end[k] = away_end[k] >= 0 ? m.vexpr(away_end[k]) : C[k ? n - 1 : 0]; for (int k = 0; k < 2; k++) if (const Node &N = k ? B : A; N.soft > 0) { const int i = k ? n - 1 : 0; move.on[k] = true; move.l[k] = N.s.l - l[i]; move.r[k] = N.s.r - rr[i]; move.p[k] = N.s.mid * N.s.w - p[i]; move.w[k] = N.s.w - w[i]; }
      for (int i = 0; i < n; i++) { const Node *N = i == 0 && A.soft > 0 ? &A : i == n - 1 && B.soft > 0 ? &B : nullptr; if (N) l[i] = N->s.l, rr[i] = N->s.r, p[i] = N->s.mid * N->s.w, w[i] = N->s.w; else if (i && i < n - 1) faded(st, move, C[i], l[i], rr[i], p[i], w[i]); } }
    Blend R{st, {A, B}, -1, {-1, -1}, {gf[0], gf[1]}, {{ends[0][0], ends[0][1]}, {ends[1][0], ends[1][1]}}, va, vb, mid, cham ? -q : q}; for (int k = 0; k < 2; k++) R.fan[k] = fan[k], R.rays[k] = rays[k]; Surf<Expr> F; Curve<Expr> c[2];      // the edge lies on the other side of a chamfer than the ball of a fillet
    if (kind == 1) { F = plane_at(l[0], l[1] - l[0], rr[0] - l[0]); for (int z = 0; z < 2; z++) c[z].type = CT::Line, c[z].o = z ? rr[0] : l[0], c[z].ex = F.ex; }
    else if (kind == 2) round(F, c, R, axo, axz, l[0], rr[0], G[0], D[0], total);
    else {
      F.type = ST::Nurbs; F.pu = kind ? 1 : DEG; F.pv = cham ? 1 : 2; F.nu = n; F.nv = F.pv + 1; F.ku = std::make_shared<std::vector<double>>(K); F.kv = std::make_shared<std::vector<double>>(cham ? std::vector<double>{0, 0, 1, 1} : std::vector<double>{0, 0, 0, 1, 1, 1}); for (auto &z : c) { z.type = CT::Nurbs; z.p = DEG; z.k = F.ku; }
      for (int i = 0; i < n; i++) { c[0].cp.push_back(combine(inv[i], l)); c[1].cp.push_back(combine(inv[i], rr)); F.cp.push_back(c[0].cp.back()); if (!cham) { const Expr ww = combine(inv[i], w); F.cp.push_back(combine(inv[i], p) / ww); for (const Expr &x : {Expr(1.0), ww, Expr(1.0)}) F.w.push_back(x); } F.cp.push_back(c[1].cp.back()); }
      if (kind) for (int z = 0; z < 2; z++) c[z] = Curve<Expr>(), c[z].o = z ? rr[0] : l[0], c[z].ex = z ? rr[1] - rr[0] : l[1] - l[0]; }
    R.fs = m.add_surf(F); for (int z = 0; z < 2; z++) R.cid[z] = m.add_curve(c[z]); if (kind == 3) R.mid = (val(C[0]) + val(C[1])) * 0.5; else if (!cham) R.um = U[n / 2], R.mid = val(C[n / 2]); else { auto bend = [&](int i) { return dot(cross(outward(st.f[0], G[i]), D[i]), outward(st.f[1], G[i])); }; int far = 0; double most = 0; bool both = false; for (int i = 0; i < n; i++) if (U[i] > 0.05 && U[i] < 0.95) { const double b = bend(i); both |= b * most < 0; if (std::fabs(b) > std::fabs(most)) most = b, far = i; } if (both) R.um = U[far], R.mid = G[far], R.q = most < 0 ? 1 : -1; } made.push_back(R);      // the ball at one section: the middle one of uneven sections is not at the middle of the edge
  }
  // chamfer of a circular edge between faces with a common axis
  void round(Surf<Expr> &F, Curve<Expr> *c, Blend &R, const E3 &o, E3 ez, const E3 &l, const E3 &r, const V3 &G, const V3 &D, double total) {
    const V3 O = val(o), g = G - O - val(ez) * dot(G - O, val(ez)); if (dot(cross(val(ez), g), D) < 0) ez = -ez; const Expr h0 = dot(l - o, ez), h1 = dot(r - o, ez); const E3 c0 = o + ez * h0, c1 = o + ez * h1; const Expr r0 = norm(l - c0), r1 = norm(r - c1); for (const V3 &x : {val(l) - val(c0), val(r) - val(c1)}) if (!(dot(x, g) > 1e-9 * dot(g, g))) fail("the distance is too large: the chamfer reaches the axis of the edge");      // beyond it the radius would be negative, and its amount gives another cone
    F.type = ST::Cone; F.o = c0; F.ez = ez; F.ex = (l - c0) / r0; F.ey = cross(ez, F.ex); F.a = r0; F.b = (r1 - r0) / (h1 - h0); F.u0 = 0; F.u1 = total / norm(g); F.v0 = std::min(0.0, val(h1 - h0)); F.v1 = std::max(0.0, val(h1 - h0)); R.u[1] = F.u1; R.v[1] = val(h1 - h0);
    for (int z = 0; z < 2; z++) { c[z].type = CT::Ellipse; c[z].o = z ? c1 : c0; c[z].ex = F.ex; c[z].ey = F.ey; c[z].a = c[z].b = z ? r1 : r0; c[z].t0 = 0; c[z].t1 = F.u1; } }
  // ends, contact edges and face of a blend
  void finish(Blend &b) {
    const Step &st = b.st; const int fs_id = b.fs, *cid = b.cid, *gf = b.gf, va = b.va, vb = b.vb; const auto &ends = b.ends; int vx[2][2], cap[2]; std::vector<int> fan[2]; double tx[2][2];
    for (int k = 0; k < 2; k++) { Node &N = b.N[k]; if (N.mitre >= 0 || N.cap) { cap[k] = N.sec; for (int z = 0; z < 2; z++) { vx[k][z] = N.v[z]; const auto &C = m.ev().curve(cid[z]); tx[k][z] = project(C, m.V[N.v[z]].x); } continue; } if (!N.open) { cap[k] = N.sec; for (int z = 0; z < 2; z++) vx[k][z] = N.v[z], tx[k][z] = b.u[k]; continue; }
      if (!b.fan[k].empty()) { const Surf<double> bs = m.ev().surf(fs_id); fan[k] = closed_fan(b, k, k ? vb : va, vx[k], tx[k], [&](int f, double v) { const auto &g = surf(f); auto at = [&](double x) { return sdist(g, bs.eval<double>(b.u[0] + (b.u[1] - b.u[0]) * x, b.v[0] + (b.v[1] - b.v[0]) * v)); }; double lo = k ? 1 : 0, hi = -1; const double s = at(lo); for (int i = 1; i <= 200 && hi < 0; i++) { const double x = k ? 1 - i / 200.0 : i / 200.0; if (at(x) * s < 0) hi = x; else lo = x; } if (hi < 0) fail("the fillet does not end on the face at the end of the edge; a smaller radius may end there"); return zero_of(lo, hi, at); }); cap[k] = fan[k][0]; continue; }
      const auto &g = surf(gf[k]); const Surf<double> bs = m.ev().surf(fs_id); auto pt = [&](double x, double y) { return bs.eval<double>(b.u[0] + (b.u[1] - b.u[0]) * x, b.v[0] + (b.v[1] - b.v[0]) * y); }; auto cross_at = [&](double v) { double a = k ? 1 : 0, b = 0.5, fa = sdist(g, pt(a, v)); for (int i = 1; i <= 200; i++) { b = k ? 1 - i / 200.0 : i / 200.0; if (sdist(g, pt(b, v)) * fa < 0) break; if (i == 200) fail("the fillet does not end on the face at the end of the edge; a smaller radius may end there"); a = b; } return zero_of(a, b, [&](double x) { return sdist(g, pt(x, v)); }); };
      std::vector<V3> poly; double x[13]; for (int i = 0; i <= 12; i++) x[i] = cross_at(i / 12.0), poly.push_back(pt(x[i], i / 12.0));
      for (int z = 0; z < 2; z++) { tx[k][z] = b.u[0] + (b.u[1] - b.u[0]) * x[z ? 12 : 0]; vx[k][z] = implicit({sid(gf[k])}, {cid[z]}, poly[z ? 12 : 0]); shorten(ends[k][z], k ? vb : va, vx[k][z]); }
      poly[0] = m.V[vx[k][0]].x; poly[12] = m.V[vx[k][1]].x; cap[k] = m.add_isect(fs_id, sid(gf[k]), vx[k][0], vx[k][1], poly); inserted[gf[k]].push_back(cap[k]); }
    // where the edges are in the chart of the blend: no need to search for it
    auto known = [&](int e, double t0, double t1, auto at) { std::vector<V2> r; for (double f : m.E[e].pf) r.push_back(at(t0 + (t1 - t0) * f)); m.euv[(long long)fs_id << 32 | (unsigned)e] = r; };
    for (int k = 0; k < 2; k++) if (const Node &N = b.N[k]; N.mitre < 0 && !N.cap && !N.open && !N.point) known(cap[k], b.v[0], b.v[1], [&](double t) { return V2{b.u[k], t}; });
    int fine = 0; if (const auto &F = m.surfs[fs_id]; F.type == ST::Nurbs) fine = std::max(4, (int)std::ceil(96.0 / (F.nu - F.pu)));      // points between two knots: the knots are closer together than the shape needs
    // contact edges; that of a chamfer is divided where it crosses a seam of the neighbouring faces
    std::vector<int> ce[2]; for (int z = 0; z < 2; z++) { if (tx[1][z] <= tx[0][z]) fail("the radius is too large for the edge"); std::vector<double> x{tx[0][z], tx[1][z]}; std::vector<int> v{vx[0][z], vx[1][z]}, on{st.f[z]};
      for (int k = 0; k < 2; k++) { const Node &N = b.N[k]; if (N.over[z] != (k ? 1 : 2)) continue; const auto &C = m.ev().curve(cid[z]); const auto &W = m.ev().surf(N.wall[z]); const double w = (tx[1 - k][z] - tx[k][z]) / 400; double lo = tx[k][z], hi = lo; const double s = sdist(W, C.eval<double>(lo)); int i = 0; for (; i < 400; i++) { hi = lo + w; if (sdist(W, C.eval<double>(hi)) * s < 0) break; lo = hi; }
        if (i == 400) fail("the distance is too large: the chamfer does not reach a seam next to the edge"); for (int j = 0; j < 80; j++) { const double y = 0.5 * (lo + hi); (sdist(W, C.eval<double>(y)) * s > 0 ? lo : hi) = y; }
        const int X = implicit({N.wall[z]}, {cid[z]}, C.eval<double>(0.5 * (lo + hi))); shorten(N.seam[z], N.at, X); const int at = k ? (int)x.size() - 1 : 1; x.insert(x.begin() + at, 0.5 * (lo + hi)); v.insert(v.begin() + at, X); on.insert(k ? on.end() : on.begin(), N.fc[k][z]); }
      for (size_t i = 0; i < on.size(); i++) { if (x[i + 1] <= x[i]) fail("the radius is too large for the edge"); const int e = m.add_edge(cid[z], v[i], v[i + 1], x[i], x[i + 1], fine), f = on[i]; known(e, x[i], x[i + 1], [&](double t) { return V2{t, b.v[z]}; }); ce[z].push_back(e); if (f == st.f[z]) contact[{st.e, f}] = st.fwd ? e : -1 - e; else inserted[f].push_back(e);
        for (int j = 1; j < 16; j++) { const double y = x[i] + (x[i + 1] - x[i]) * j / 16; if (z == b.short_[0] && y < b.N[0].limit && b.N[0].limit < 1e299) continue; if (z == b.short_[1] && y > b.N[1].limit) continue; V3 X = m.epoint(e, j / 16.0); const auto &s = surf(f); V2 uv = project(s, X); if (m.locate(f, s.eval<double>(uv.u, uv.v), uv, tol) < 0) fail("the radius is too large: the fillet leaves the neighbouring face"); } } }
    std::vector<HE> loop; auto path = [&](int k, int from, int to) { std::vector<int> es = fan[k].empty() ? std::vector<int>{cap[k]} : fan[k]; if (b.N[k].step >= 0) es.push_back(b.N[k].step); while (from != to) { bool ok = false; for (size_t i = 0; i < es.size() && !ok; i++) { const Edge &e = m.E[es[i]]; if (e.v0 != from && e.v1 != from) continue; const bool rev = e.v0 != from; loop.push_back({es[i], rev}); from = rev ? e.v0 : e.v1; es.erase(es.begin() + i); ok = true; } if (!ok) fail("internal: open end of a blend"); } };
    for (int e : ce[0]) loop.push_back({e, false}); path(1, vx[1][0], vx[1][1]); for (size_t i = ce[1].size(); i--;) loop.push_back({ce[1][i], true}); path(0, vx[0][1], vx[0][0]);
    int f = m.add_face(fs_id, {loop}, {cham ? "chamfer" : "fillet"}); const auto &s = m.ev().surf(fs_id); const double um = b.u[0] + (b.u[1] - b.u[0]) * b.um, vm = 0.5 * (b.v[0] + b.v[1]); V3 Y = s.eval<double>(um, vm), o = b.mid - Y; blends.push_back({f, dot(s.normal(um, vm), o) * b.q > 0 ? 1 : -1});
  }
  // vertices and section edge at an inner vertex of the chain, shared by the two blends
  void close(Node &N, const Section<Expr> &s, const Step &st) {
    N.s = s; const E3 T[2] = {s.l, s.r}; if (N.corner >= 0) { auto &c = corners[N.corner]; for (int z = 0; z < 2; z++) { auto it = c.at.find(st.f[z]); if (it == c.at.end()) it = c.at.emplace(st.f[z], m.add_vertex(T[z])).first; N.v[z] = it->second; } } else for (int z = 0; z < 2; z++) { int seam = N.v[z] < -1 ? -2 - N.v[z] : -1; N.v[z] = m.add_vertex(T[z]); if (seam >= 0) shorten(seam, N.at, N.v[z]); }
    if (cham) { N.sec = m.add_line(N.v[0], N.v[1]); return; }
    Curve<Expr> c; c.type = CT::Nurbs; c.p = 2; c.k = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 0, 1, 1, 1}); c.cp = {s.l, s.mid, s.r}; c.w = {Expr(1.0), s.w, Expr(1.0)}; N.sec = m.add_edge(m.add_curve(c), N.v[0], N.v[1], 0, 1); if (N.corner >= 0) corners[N.corner].arcs.push_back(N.sec);
  }

  // ------------------------------------------------------------------------------------------------ the new solid
  int rebuilt(int e) {                                      // edge with its new end vertices
    const Edge E = m.E[e]; auto a = newv.find({e, E.v0}), b = newv.find({e, E.v1}); if (a == newv.end() && b == newv.end()) return e; auto it = redo.find(e); if (it != redo.end()) return it->second;
    int v0 = a == newv.end() ? E.v0 : a->second, v1 = b == newv.end() ? E.v1 : b->second; double f0 = 0, f1 = 1; if (v0 != E.v0) f0 = along(e, E.v0, m.V[v0].x); if (v1 != E.v1) f1 = along(e, E.v1, m.V[v1].x); if (f1 - f0 < 1e-9) fail("the radius is too large: fillets meet on a neighbouring edge"); int id;
    if (E.curve >= 0) id = m.add_edge(E.curve, v0, v1, E.t0 + (E.t1 - E.t0) * f0, E.t0 + (E.t1 - E.t0) * f1);
    else {
      const auto &two = ef.at(e); auto more = [&](std::vector<V3> &p, const V3 &a, const V3 &b) { const V3 n = unit(b - a); for (int i = 1; i < 4; i++) { V3 X = a + (b - a) * (i / 4.0); const V3 o = X; if (!solve({surf(two[0]), surf(two[1])}, X, &o, &n)) fail("a neighbouring edge could not be continued to the end of the fillet"); p.push_back(X); } };
      std::vector<V3> p{m.V[v0].x}; if (f0 < 0) { more(p, m.V[v0].x, m.V[E.v0].x); p.push_back(m.V[E.v0].x); } for (size_t i = 0; i < E.pf.size(); i++) if (E.pf[i] > f0 + 1e-6 && E.pf[i] < f1 - 1e-6) p.push_back(E.poly[i]); if (p.size() == 1 && E.sag > 0) p.push_back(m.epoint(e, 0.5 * (f0 + f1))); if (f1 > 1) { p.push_back(m.V[E.v1].x); more(p, m.V[E.v1].x, m.V[v1].x); } p.push_back(m.V[v1].x); auto cs = [&](int i) { auto it = cont.find(i); return (f0 < 0 || f1 > 1) && it != cont.end() ? it->second : i; }; id = m.add_isect(cs(E.s1), cs(E.s2), v0, v1, p); }
    m.E[id].tags = E.tags; return redo[e] = id;
  }
  std::map<int, int> redo;
  Solid result() {
    Solid R; for (auto &sh : S.shells) { R.shells.emplace_back(); for (auto &u : sh) { bool ch = false; std::vector<std::vector<HE>> lo; auto from = [&](const HE &h) { return h.rev ? m.E[h.e].v1 : m.E[h.e].v0; }; auto to = [&](const HE &h) { return h.rev ? m.E[h.e].v0 : m.E[h.e].v1; };
        for (auto &l : std::vector<std::vector<HE>>(m.F[u.f].loops)) { std::vector<HE> t, z; for (auto &h : l) { auto it = contact.find({h.e, u.f}); if (it != contact.end()) { int c = it->second; ch = true; t.push_back(c >= 0 ? HE{c, h.rev} : HE{-1 - c, !h.rev}); } else { int e = rebuilt(h.e); if (e != h.e || grown.count(u.f)) ch = true; t.push_back({e, h.rev}); } }
          for (size_t i = 0; i < t.size(); i++) { z.push_back(t[i]); int a = to(t[i]), b = from(t[(i + 1) % t.size()]); if (a == b) continue; bool ok = false; for (int e : inserted[u.f]) { if (m.E[e].v0 == a && m.E[e].v1 == b) z.push_back({e, false}), ok = true; else if (m.E[e].v1 == a && m.E[e].v0 == b) z.push_back({e, true}), ok = true; }
            const auto &I = inserted[u.f]; for (size_t p = 0; p < I.size() && !ok; p++) for (size_t w = 0; w < I.size() && !ok; w++) for (int d = 0; d < 4 && !ok; d++) if (p != w) { const HE g{I[p], d % 2 == 1}, h{I[w], d > 1}; if (from(g) == a && to(g) == from(h) && to(h) == b) z.push_back(g), z.push_back(h), ok = true; }      // a border in two parts
            if (!ok) fail("the neighbouring faces could not be closed"); }
          lo.push_back(z); }
        int f = u.f; if (ch) { const std::string at = " at " + where(m.ev().surf(m.F[u.f].surf).eval<double>(m.interior_uv(u.f).u, m.interior_uv(u.f).v)); const auto line = [&](int s, const std::vector<HE> &l) { std::vector<V2> p; for (auto &h : l) { const auto q = m.epoly_uv(s, h.e, h.rev); p.insert(p.end(), q.begin(), q.end()); } return p; }; const auto turn = [&](const std::vector<V2> &p) { double A = 0; for (size_t i = 0; i < p.size(); i++) A += 0.5 * cross2(p[i] - p[0], p[(i + 1) % p.size()] - p[0]); return A; };
          // the blends of different edges overlap where the outline that they leave turns the other way
          const int s = face_surf(u.f); const auto old = m.F[u.f].loops; std::vector<std::vector<V2>> P; for (size_t i = 0; i < lo.size(); i++) { P.push_back(line(s, lo[i])); if (!(turn(P[i]) * turn(line(m.F[u.f].surf, old[i])) > 0)) fail("the radius is too large: the blends of different edges overlap on the face" + at); }
          f = m.add_face(s, lo, m.F[u.f].tags); try { m.sound(f); } catch (const std::runtime_error &) { fail("the radius is too large: the outline of the neighbouring face" + at + " crosses itself"); }
          // no outline crosses another one, so one point tells if a hole left the face (its first outline) or came into another hole
          std::vector<BBox> box(P.size()); for (size_t i = 0; i < P.size(); i++) for (auto &x : P[i]) box[i].add({x.u, x.v, 0});
          const auto within = [&](const V2 &x, size_t i) { if (!box[i].has({x.u, x.v, 0})) return false; bool in = false; const auto &p = P[i]; for (size_t j = 0; j < p.size(); j++) { const V2 &a = p[j], &b = p[(j + 1) % p.size()]; if ((a.v > x.v) != (b.v > x.v) && x.u < a.u + (b.u - a.u) * (x.v - a.v) / (b.v - a.v)) in = !in; } return in; };
          for (size_t i = 1; i < P.size(); i++) for (size_t j = 0; j < P.size(); j++) if (j != i && within(P[i][0], j) != (j == 0)) fail("the radius is too large: a blend leaves the face" + at); } R.shells.back().push_back({f, u.sign}); } }
    // blends belong to the shell that contains their edge
    std::vector<FaceUse> left = blends; for (auto &h : holes) { FillReport r; Body b; try { b = mk_fill(m, h, {}, 0, {}, r); } catch (const std::exception &x) { fail(std::string("the patch at a corner is not possible (at a corner of plane faces the directions of the edges decide, and a smaller radius seldom helps): ") + patch_reason(x)); } for (int f : b.faces) m.F[f].tags = {"chamfer"}, left.push_back({f, 0}); }
    std::map<int, int> own; std::map<int, bool> along; auto put = [&](const FaceUse &u, int i) { for (auto &l : m.F[u.f].loops) for (auto &h : l) own[h.e] = i, along[h.e] = h.rev == (u.sign < 0); }; for (size_t i = 0; i < R.shells.size(); i++) for (auto &u : R.shells[i]) put(u, (int)i);
    // a face of a corner (sign 0) is seen from outside if it has its edges in the other direction than its neighbours
    while (!left.empty()) { std::vector<FaceUse> rest; for (auto &b : left) { int k = -1; for (auto &h : m.F[b.f].loops[0]) if (own.count(h.e)) { k = own[h.e]; if (!b.sign) b.sign = h.rev == along[h.e] ? 1 : -1; } if (k < 0) { rest.push_back(b); continue; } m.sound(b.f); put(b, k); R.shells[k].push_back(b); }
      if (rest.size() == left.size()) fail("internal: loose blend face"); left = rest; }
    return R;
  }
};
}  // namespace

// Point of the hull of one to four points that is nearest to the origin; only the points that carry it stay.
static V3 nearest_of(std::vector<V3> &s) {
  std::vector<V3> best{s[0]}; V3 x = s[0]; double d = dot(x, x); auto put = [&](const V3 &y, std::vector<V3> k) { if (dot(y, y) < d) x = y, d = dot(y, y), best = std::move(k); }; const int n = (int)s.size();
  for (int i = 0; i < n; i++) { put(s[i], {s[i]}); for (int j = i + 1; j < n; j++) { const V3 u = s[j] - s[i]; const double t = -dot(s[i], u), l = dot(u, u); if (t > 0 && t < l) put(s[i] + u * (t / l), {s[i], s[j]});
      for (int k = j + 1; k < n; k++) { const V3 v = s[k] - s[i], c = cross(u, v); const double a = dot(c, c); if (!(a > 1e-24 * dot(u, u) * dot(v, v))) continue; const V3 y = c * (dot(c, s[i]) / a), w = y - s[i]; const double p = dot(cross(w, v), c) / a, q = dot(cross(u, w), c) / a; if (p > 0 && q > 0 && p + q < 1) put(y, {s[i], s[j], s[k]}); } } }
  if (n == 4) { bool in = true; for (int i = 0; i < 4 && in; i++) { const V3 &a = s[(i + 1) % 4], c = cross(s[(i + 2) % 4] - a, s[(i + 3) % 4] - a); const double p = dot(c, s[i] - a), q = -dot(c, a); in = p * q > 0; } if (in) return V3(); }
  s = best; return x; }
// Is there more than e between the convex hulls of two sets of points? The point of the difference of the hulls that is nearest to 0, by the method of Gilbert, Johnson and Keerthi; every step gives a plane that may separate them.
static bool separate(const std::vector<V3> &P, const std::vector<V3> &Q, double e) {
  if (P.empty() || Q.empty()) return false; V3 a, b; for (auto &y : P) a += y; for (auto &y : Q) b += y; V3 x = a * (1.0 / P.size()) - b * (1.0 / Q.size()); std::vector<V3> s{x};      // from the middles: seldom more than two steps
    for (int it = 0; it < 60; it++) { const V3 *p = &P[0], *q = &Q[0]; double lo = 1e300, hi = -1e300; for (auto &y : P) if (const double d = dot(x, y); d < lo) lo = d, p = &y; for (auto &y : Q) if (const double d = dot(x, y); d > hi) hi = d, q = &y;
    const double now = dot(x, x); if (lo - hi > e * std::sqrt(now)) return true; const V3 w = *p - *q; if (!(dot(x, x - w) > 1e-12 * now)) return false; s.push_back(w); x = nearest_of(s); if (!(dot(x, x) < now)) return false; }
  return false; }
// Bezier points of the part of a spline surface between the chart places lo and hi, whose spans are cut into halves: closer to a face than the control points of its surface.
using Blossoms = std::map<std::vector<double>, std::vector<double>>;      // matrices of parts by their knots and ends: most patches have the same ones
static std::vector<std::vector<V3>> bezier_parts(const Surf<double> &S, const V2 &lo, const V2 &hi, Blossoms &known) {
  struct Part { int first; std::vector<double> M; }; const auto cut = [&known](const std::vector<double> &K, int p, int n, double from, double to) { std::vector<Part> r; for (int s = p; s < n; s++) if (const double x = std::max(K[s], from), h = 0.5 * (std::min(K[s + 1], to) - x); h > 0) for (int c = 0; c < 2; c++) { const double a = x + c * h, b = a + h; Part q; q.first = s - p; const int m = p + 1; std::vector<double> key(K.begin() + s - p + 1, K.begin() + s + p + 1); key.push_back(a); key.push_back(b); auto &M = known[key]; if (!M.empty()) { q.M = M; r.push_back(q); continue; } q.M.assign(m * m, 0);
      for (int i = 0; i <= p; i++) { double d[16][16] = {{0}}; for (int k = 0; k <= p; k++) d[k][k] = 1; for (int l = 1; l <= p; l++) { const double t = l <= i ? b : a; for (int j = p; j >= l; j--) { const double lo = K[s - p + j], w = (t - lo) / (K[s + 1 + j - l] - lo); for (int k = 0; k <= p; k++) d[j][k] = (1 - w) * d[j - 1][k] + w * d[j][k]; } } std::copy(d[p], d[p] + m, q.M.begin() + i * m); }      // the blossom at i times b and p - i times a
      M = q.M; r.push_back(q); } return r; };
  const auto U = cut(*S.ku, S.pu, S.nu, lo.u, hi.u), V = cut(*S.kv, S.pv, S.nv, lo.v, hi.v); const int mu = S.pu + 1, mv = S.pv + 1; std::vector<std::vector<V3>> R;
  for (auto &u : U) { std::vector<V3> X(mu * S.nv); std::vector<double> G(mu * S.nv, 0.0); for (int i = 0; i < mu; i++) for (int k = 0; k < mu; k++) for (int l = 0; l < S.nv; l++) { const int at = (u.first + k) * S.nv + l; const double w = u.M[i * mu + k] * (S.w.empty() ? 1 : S.w[at]); X[i * S.nv + l] += S.cp[at] * w; G[i * S.nv + l] += w; }      // first along u
    for (auto &v : V) { std::vector<V3> P; for (int i = 0; i < mu; i++) for (int j = 0; j < mv; j++) { V3 x; double g = 0; for (int l = 0; l < mv; l++) { const int at = i * S.nv + v.first + l; x += X[at] * v.M[j * mv + l]; g += G[at] * v.M[j * mv + l]; } P.push_back(x * (1 / g)); } R.push_back(P); } }
  return R; }
// Nothing else may come into the space of the new faces. Their neighbours are cut by them and checked on the way; here all others are, with the exact distance.
static void alone(Model &m, const Body &b, const std::set<int> &old) {
  std::vector<int> fs; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) fs.push_back(u.f); std::sort(fs.begin(), fs.end()); fs.erase(std::unique(fs.begin(), fs.end()), fs.end()); BBox all; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) all.add(m.E[h.e].box); const double tol = m.tol * all.diag();
  std::vector<BBox> box; for (int f : fs) { const auto &S = m.ev().surf(m.F[f].surf); BBox q; if (S.type == ST::Nurbs) for (auto &x : S.cp) q.add(x); else for (auto &l : m.F[f].loops) for (auto &h : l) { BBox x = m.E[h.e].box; x.grow(m.E[h.e].sag + (S.type == ST::Torus ? 2 * S.b : S.type == ST::Sphere ? 2 * S.a : 0)); q.add(x); } if (S.type == ST::Apex) q.add(S.o); q.grow(tol); box.push_back(q); }      // rulings end at the outline, splines lie in the hull of their control points, circles of a torus or sphere meet the outline
  const auto corners = [&](int f) { std::set<int> v; for (auto &l : m.F[f].loops) for (auto &h : l) v.insert(m.E[h.e].v0), v.insert(m.E[h.e].v1); return v; };
  // parts of a blend: the hulls of the control points between two knots, or the triangles
  const auto parts = [&](int f) { std::vector<std::vector<V3>> r; const auto &S = m.ev().surf(m.F[f].surf); if (S.type == ST::Nurbs) { for (int i = 0; i + S.pu < S.nu; i++) { if (!((*S.ku)[i + S.pu + 1] > (*S.ku)[i + S.pu])) continue; std::vector<V3> p; for (int k = i * S.nv; k < (i + S.pu + 1) * S.nv; k++) p.push_back(S.cp[k]); r.push_back(p); } return r; } const Facets &Q = m.facets(f); for (auto &t : Q.t) r.push_back({Q.x[t[0]], Q.x[t[1]], Q.x[t[2]]}); return r; };
  // points whose hull, grown by e, holds a face
  const auto hull = [&](int f, double &e) { const auto &S = m.ev().surf(m.F[f].surf); e = tol; if (S.type == ST::Nurbs && !S.hasoff) return S.cp; if (!m.flat(f)) { e += m.facets(f).dev; return m.facets(f).x; } std::vector<V3> r; for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &q = m.E[h.e]; e = std::max(e, tol + 1.5 * q.sag); r.insert(r.end(), q.poly.begin(), q.poly.end()); } return r; };
  std::map<int, std::vector<std::pair<BBox, std::vector<V3>>>> fine; Blossoms known; const auto apart = [&](int f, int g) {      // seen by their Bezier points
    for (int k : {f, g}) { const auto &S = m.ev().surf(m.F[k].surf); if (S.type != ST::Nurbs || S.hasoff) return false; if (fine.count(k)) continue; V2 lo{1e300, 1e300}, hi{-1e300, -1e300}; for (auto &l : m.face_uv(k)) for (auto &q : l) lo = {std::min(lo.u, q.u), std::min(lo.v, q.v)}, hi = {std::max(hi.u, q.u), std::max(hi.v, q.v)}; const V2 more = (hi - lo) * 0.02; for (auto &p : bezier_parts(S, lo - more, hi + more, known)) { BBox q; for (auto &x : p) q.add(x); q.grow(tol); fine[k].push_back({q, p}); } }
    for (auto &p : fine[f]) for (auto &q : fine[g]) if (p.first.hits(q.first) && !separate(p.second, q.second, tol)) return false; return true; };
  std::map<int, std::set<int>> ends; const auto corners_of = [&](int f) -> const std::set<int> & { auto it = ends.find(f); return it != ends.end() ? it->second : ends[f] = corners(f); };
  const auto fresh = [&](int f) { const auto &g = m.F[f].tags; return !old.count(f) && (std::count(g.begin(), g.end(), "fillet") || std::count(g.begin(), g.end(), "chamfer")); };
  for (size_t i = 0; i < fs.size(); i++) { const int f = fs[i]; if (!fresh(f)) continue; const std::set<int> &v = corners_of(f); std::vector<std::vector<V3>> P; std::vector<BBox> PB; Body A; A.faces = {f}; const bool net = m.surfs[m.F[f].surf].type == ST::Nurbs;
    for (size_t j = 0; j < fs.size(); j++) { if (!box[i].hits(box[j]) || (j < i && fresh(fs[j]))) continue; /* two new faces are compared once */ const std::set<int> &w = corners_of(fs[j]); if (std::any_of(w.begin(), w.end(), [&](int x) { return v.count(x) > 0; })) continue;
      const bool flat = m.flat(fs[j]); const auto &S = m.ev().surf(m.F[fs[j]].surf); const V3 n = flat ? S.normal(0, 0) : V3(); if (flat && net && box[i].side(S.o, n)) continue;
      if (P.empty()) { P = parts(f); for (auto &p : P) { BBox q; for (auto &x : p) q.add(x); q.grow(tol + (net ? 0 : m.facets(f).dev)); PB.push_back(q); } }
      const double e = tol + (net ? 0 : m.facets(f).dev); bool near = false; double room = 0; std::vector<V3> H;
      for (size_t ip = 0; ip < P.size(); ip++) { const auto &p = P[ip]; if (near || !PB[ip].hits(box[j])) continue; if (flat) { if (PB[ip].side(S.o, n)) continue; double lo = 1e300, hi = -1e300; for (auto &x : p) { const double d = dot(x - S.o, n); lo = std::min(lo, d); hi = std::max(hi, d); if (lo < e && hi > -e) break; } if (!(lo < e && hi > -e)) continue; } if (H.empty()) H = hull(fs[j], room); near = !separate(p, H, e + room); } if (near && !apart(f, fs[j])) A.faces.push_back(fs[j]); }
    if (A.faces.size() < 2) continue; Near N(m, A); for (auto &q : crossings(N, tol, f)) if (q.crossing) fail("the radius is too large: the fillet runs into another face near " + where(q.p.a.x)); } }

// the solids of a body with their edges, checked; run(solid, edges) gives the new solid, or false if nothing was done
template <class F> static Body on_solids(Model &m, const Body &b, const std::vector<int> &edges, F run) {
  if (b.solids.empty()) fail("a solid is needed");
  std::set<int> old; std::map<int, int> uses; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) uses[u.f]++, old.insert(u.f);
  Body R = b; std::set<int> found; bool any = false; for (auto &s : R.solids) {
    std::set<int> mine; for (auto &sh : s.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) mine.insert(h.e); std::vector<int> E; for (int e : edges) if (mine.count(e)) E.push_back(e), found.insert(e); if (E.empty()) continue;
    std::set<int> common; for (auto &sh : s.shells) for (auto &u : sh) if (uses[u.f] > 1) common.insert(u.f);
    if (run(s, E)) any = true;
    for (auto &sh : s.shells) for (auto &u : sh) common.erase(u.f); if (!common.empty()) fail("the blend changes a face that two solids share: fillet the parts before fragment()");
  }
  for (int e : edges) if (!found.count(e)) fail("an edge does not belong to the solid");
  if (!any) fail("there is no sharp edge"); alone(m, R, old);
  // where a contact line touches an edge within the tolerance, the last digits would say whether the face is still there
  std::set<int> es, seen; for (int f : old) for (auto &l : m.F[f].loops) for (auto &h : l) es.insert(h.e); const double size = m.bbox(b).diag();
  for (auto &s : R.solids) for (auto &sh : s.shells) for (auto &u : sh) if (!old.count(u.f) && seen.insert(u.f).second) for (auto &q : outline_meets(m, u.f, m.tol * size, size, &es)) fail("the radius is too large: the fillet touches another edge or fillet at " + where(q.at));
  return R;
}
JointAngle::JointAngle(double a) : old(joint_angle) { joint_angle = a; joint_report = {}; }
const FillReport &JointAngle::report() const { return joint_report; }
JointAngle::~JointAngle() { joint_angle = old; }
std::vector<int> smooth_chain(Model &m, const Body &b, std::vector<int> edges, bool sharp) {
  std::set<int> have(edges.begin(), edges.end()), all; for (auto &s : b.solids) for (int e : Filleter(m, s, Law{Expr(0.0), E3(), true}, false).chosen(edges, true)) { all.insert(e); if (have.insert(e).second) edges.push_back(e); }
  if (sharp) edges.erase(std::remove_if(edges.begin(), edges.end(), [&](int e) { return !all.count(e); }), edges.end());
  return edges; }
// Blends that are exact are made in place; rest holds the others
static InPlace exact_first(Model &m, const Body &b, const std::vector<int> &edges, bool all, const Expr *r, const ChamferSize *c) {
  const std::vector<int> todo = smooth_chain(m, b, edges, true); const std::set<int> sharp(todo.begin(), todo.end()); if (!todo.empty() && (all || std::all_of(edges.begin(), edges.end(), [&](int e) { return sharp.count(e) > 0; }))) return blend_in_place(m, b, todo, r, c);
  InPlace q; q.b = b; q.rest = edges; return q; }
// The edges that change from convex to concave are divided where their faces are tangent
static Body divided_at_turns(Model &m, const Body &b, std::vector<int> &edges, bool all, std::map<int, int> *group = nullptr) {
  std::map<int, std::vector<int>> parts; Body R = b; std::map<int, int> face; std::set<int> now(edges.begin(), edges.end());
  for (auto &s : R.solids) { Filleter A(m, s, Law{Expr(0.0), E3(), true}, false); for (auto &q : A.ef) { const int e = q.first; if ((!all && !now.count(e)) || parts.count(e) || A.smooth(e)) continue; const auto T = A.turns(e); if (T.empty()) continue;
      const Edge E = m.E[e]; const Curve<Expr> c = m.curves[E.curve]; int v = E.v0; double t = E.t0; auto part = [&](int w, double x) { const int id = m.add_edge(E.curve, v, w, t, x); m.E[id].tags = E.tags; parts[e].push_back(id); v = w; t = x; }; for (auto &x : T) part(m.add_vertex(c.eval<Expr>(x.second)), x.first); part(E.v1, E.t1); } }
  if (parts.empty()) return b;
  for (auto &s : R.solids) for (auto &sh : s.shells) for (auto &u : sh) { auto it = face.find(u.f); if (it == face.end()) { const Face F = m.F[u.f]; bool any = false; std::vector<std::vector<HE>> L; for (auto &l : F.loops) { L.emplace_back(); for (auto &h : l) { const auto p = parts.find(h.e); if (p == parts.end()) { L.back().push_back(h); continue; } any = true; const int n = (int)p->second.size(); for (int i = 0; i < n; i++) L.back().push_back({p->second[h.rev ? n - 1 - i : i], h.rev}); } } it = face.emplace(u.f, any ? m.add_face(F.surf, L, F.tags) : u.f).first; } u.f = it->second; }
  std::vector<int> r; for (int e : edges) { const auto p = parts.find(e); if (p == parts.end()) r.push_back(e); else r.insert(r.end(), p->second.begin(), p->second.end()); } edges = r;
  if (group) for (auto &p : parts) if (const auto g = group->find(p.first); g != group->end()) { const int k = g->second; group->erase(g); for (int e : p.second) (*group)[e] = k; }
  return R; }
// The walls of a corner go on past it, where the blends meet. One wall can run around to both sides of it: then every end has its own continuation (one_way)
template <class Make> static std::unique_ptr<Filleter> rolled_on(Make make, const std::vector<int> &edges, Solid &out) {
  auto F = make(); std::exception_ptr first; try { F->run(edges, false); out = F->result(); return F; } catch (const std::exception &) { if (F->mitres.empty()) throw; first = std::current_exception(); }
  F = make(); F->one_way = true; try { F->run(edges, false); out = F->result(); return F; } catch (const std::exception &) { std::rethrow_exception(first); } }
static Body fillet_once(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r0, const E3 &grad, bool constant, bool all, const std::vector<E3> &P, const std::vector<Expr> &R, FillReport *rep, bool exact) {
  Law law{r0, grad, constant && P.empty()}; law.P = P; law.r = R; law.T.resize(P.size()); law.m.resize(P.size()); if (P.size() != R.size() || P.size() == 1) fail("a radius law needs one radius for each of at least two points"); for (auto &r : R) if (!(val(r) > 0)) fail("the radius must be positive along the whole edge");
  if (exact && law.constant && val(r0) > 0) { const InPlace q = exact_first(m, b, edges, all, &r0, nullptr); if (!q.face.empty()) { if (q.rest.empty()) return q.b; try { return fillet_once(m, q.b, q.rest, r0, grad, true, false, P, R, rep, false); } catch (const std::invalid_argument &) {} } }      // else all edges together
  return clear_of_edges(m, b, edges, on_solids(m, b, edges, [&](Solid &s, const std::vector<int> &E) {
    double rmax = 0; for (auto &r : R) rmax = std::max(rmax, 1.2 * val(r)); if (P.empty()) for (int e : E) for (double t : {0.0, 0.5, 1.0}) { const double r = law.at(m.epoint(e, t)); if (!(r > 0)) fail("the radius must be positive along the whole edge"); rmax = std::max(rmax, r); }
    // Corners of three edges with both signs: one after the other, or with patches where the order is not possible
    auto run = [&](const std::set<int> &by_patch) { Solid t = s; Filleter A(m, s, law); A.by_patch = by_patch; auto order = A.stages(A.chosen(E, all)); if (order.size() > 1 && !P.empty()) fail("a radius given at points needs a patch where convex and concave edges meet at a corner"); FillReport r;
      for (size_t k = 0; k < order.size(); k++) { const Solid old = t; const auto done = rolled_on([&] { auto F = std::make_unique<Filleter>(m, old, law); F->rmax = rmax; F->by_patch = by_patch; return F; }, order[k], t); Filleter &F = *done; r.angle = std::max(r.angle, F.rep.angle); r.inner_angle = std::max(r.inner_angle, F.rep.inner_angle); r.position = std::max(r.position, F.rep.position); for (size_t j = k + 1; j < order.size(); j++) for (int &e : order[j]) e = F.rebuilt(e); }
      if (!order.empty()) { s = t; if (rep && r.position > 0) *rep = r; } return !order.empty(); };
    try { return run({}); } catch (const std::invalid_argument &) { Filleter A(m, s, law); const std::set<int> mixed = A.mixed(A.chosen(E, all)); if (mixed.empty()) throw; std::exception_ptr first = std::current_exception(); try { return run(mixed); } catch (const std::invalid_argument &) { std::rethrow_exception(first); } } })); }
// Edges of a body found again in one that was made from it: the same number, or a new edge along a part of the old one
int again(Model &m, const std::set<int> &old, const std::vector<int> &now, int e, double tol) {
  if (std::binary_search(now.begin(), now.end(), e)) return e; for (double f : {0.5, 0.35, 0.65, 0.2, 0.8, 0.1, 0.9, 0.02, 0.98}) { const V3 X = m.epoint(e, f), t = unit(m.etangent(e, f)); for (int g : now) { if (old.count(g)) continue; BBox q = m.E[g].box; q.grow(m.E[g].sag + tol); double w; if (q.has(X) && m.eproject(g, X, w) <= tol && std::fabs(dot(unit(m.etangent(g, w)), t)) > 1 - 1e-6) return g; } } return -1; }
static std::vector<int> edges_of(Model &m, const Body &b) { std::set<int> r; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) r.insert(h.e); return {r.begin(), r.end()}; }
// Several radii at once. Edges that meet at a corner go together, except where one can go first and the others follow its end (Filleter::stages): one of the other
// sign, or one with a larger radius than the two others. Groups of connected edges with one radius are made as if they were alone, so they stay exact where possible.
static Body fillet_groups(Model &m, const Body &b, std::map<int, int> group, const std::vector<Expr> &r, FillReport *rep) {
  std::vector<Law> laws; for (auto &x : r) { if (!(val(x) > 0)) fail("the radius must be positive along the whole edge"); laws.push_back({x, E3(), true}); } FillReport all; Body B = b; const double tol = 1e-6 * m.bbox(b).diag();
  while (!group.empty()) {
    std::set<int> first; for (auto &s : B.solids) { Filleter A(m, s, laws[0], false); A.laws = laws; A.group = group; std::set<int> mine; for (auto &q : group) if (A.ef.count(q.first)) mine.insert(q.first); if (mine.empty()) continue; const auto order = A.stages(mine); first.insert(order[0].begin(), order[0].end()); }
    if (first.empty()) fail("an edge does not belong to the solid"); std::map<int, int> at, par; std::function<int(int)> root = [&](int i) { return par[i] == i ? i : par[i] = root(par[i]); }; for (int e : first) par[e] = e; for (int e : first) for (int v : {m.E[e].v0, m.E[e].v1}) { const auto it = at.emplace(v, e); par[root(e)] = root(it.first->second); }
    std::map<int, std::set<int>> kinds; for (int e : first) kinds[root(e)].insert(group.at(e)); std::map<int, std::vector<int>> parts; for (int e : first) { const auto &k = kinds[root(e)]; parts[k.size() == 1 ? *k.begin() : -1].push_back(e); }      // -1: with several radii
    for (auto &p : parts) { std::vector<int> E; for (int e : p.second) if (group.count(e)) E.push_back(e); FillReport q; const std::vector<int> was = edges_of(m, B); const std::set<int> old(was.begin(), was.end());
      if (p.first >= 0) B = fillet_once(m, B, E, r[p.first], E3(), true, false, {}, {}, &q, true);
      else B = clear_of_edges(m, B, E, on_solids(m, B, E, [&](Solid &s, const std::vector<int> &mine) { Filleter F(m, s, laws[0]); F.laws = laws; F.group = group; for (int e : mine) F.rmax = std::max(F.rmax, val(r[group.at(e)])); F.run(mine, false); s = F.result(); q = F.rep; return true; }));
      all.angle = std::max(all.angle, q.angle); all.inner_angle = std::max(all.inner_angle, q.inner_angle); all.position = std::max(all.position, q.position);
      for (int e : E) group.erase(e); std::map<int, int> left; const std::vector<int> now = edges_of(m, B); for (auto &g : group) { const int e = again(m, old, now, g.first, tol); if (e < 0) fail("nothing is left of the edge at " + where(m.epoint(g.first, 0.5)) + " after the blends that go first: the radii are too large"); left[e] = g.second; }
      if (std::any_of(left.begin(), left.end(), [&](const auto &g) { return g.second != left.begin()->second; })) { const std::map<int, int> own = left; for (auto &g : own) if (!old.count(g.first)) for (int e : smooth_chain(m, B, {g.first}, true)) left.emplace(e, g.second); }      // an edge can go on between the blends that went first
      if (left != group) { for (auto &q2 : parts) for (int &e : q2.second) for (auto &g : group) if (g.first == e) { const int n = again(m, old, now, e, tol); e = n; break; } group = left; } } }
  if (rep && all.position > 0) *rep = all; return B; }
// Chamfer: d is measured on the faces in `on` (on both if it is empty), other on the other face, or as the angle at the first contact point.
[[noreturn]] static void no_contact(const V3 &X, const std::string &why) { throw std::invalid_argument("chamfer: the distance is too large: the chamfer touches another edge or chamfer at " + where(X) + ", and this contact cannot be made (" + why + ")"); }
static Body chamfer_once(Model &m, const Body &b, const std::vector<int> &edges, const Expr &d, const Expr &other, bool angle, const std::vector<int> &on, bool all) {
  if (!(val(d) > 0) || !(val(other) > 0)) throw std::invalid_argument("chamfer: distances and angles must be positive"); if (angle && !(val(other) < PI)) throw std::invalid_argument("chamfer: the angle must be below 180 degrees (it is given in radians)");
  // in place where the chamfers are planes and cones; the edges that are left go through the general method
  const ChamferSize size{d, other, angle, &on}; const InPlace q = joint_angle > 0 ? InPlace{b, edges, {}} : exact_first(m, b, edges, all, nullptr, &size); if (!q.face.empty() && q.rest.empty()) return q.b; const Body &B = q.b; const std::vector<int> &left = q.rest; std::vector<int> first = on; for (int &f : first) { auto it = q.face.find(f); if (it != q.face.end()) f = it->second; }
  // A chamfer that touches an edge or another chamfer within the tolerance leaves nothing of the face there, and rounding would say on which side it ends: the Booleans make the contact itself
  { std::vector<V3> at; const std::vector<ChamferSize> one{{d, other, angle, &first}}; touching(m, B, {left}, nullptr, &one, &at);
    if (!at.empty()) try { return chamfer_tools(m, B, smooth_chain(m, B, left, true), one[0]); } catch (const std::runtime_error &x) { no_contact(at[0], x.what()); } catch (const std::invalid_argument &x) { no_contact(at[0], x.what()); } }
  try { return clear_of_edges(m, B, left, on_solids(m, B, left, [&](Solid &s, const std::vector<int> &E) { Filleter F(m, s, Law{Expr(0.0), E3(), true}); F.cham = true; F.cut = {d, other, angle, std::set<int>(first.begin(), first.end())}; F.rmax = std::max(val(d), angle ? 0.0 : val(other)); if (angle) for (int e : E) F.rmax = std::max(F.rmax, F.reach(e)); if (!(F.rmax <= m.bbox(B).diag())) fail("the distance is larger than the part"); F.run(E, all); if (F.blends.empty()) return false; s = F.result(); return true; })); }
  catch (const std::invalid_argument &x) { if (std::string(x.what()).find("more than three edges") != std::string::npos) return chamfer_tools(m, B, left, ChamferSize{d, other, angle, &first}); std::string t = x.what(); for (auto w : {std::make_pair("fillet", "chamfer"), std::make_pair("the radius", "the distance"), std::make_pair("a smaller radius", "a smaller distance")}) { const std::string a = w.first; for (size_t i = 0; (i = t.find(a, i)) != std::string::npos; i += std::string(w.second).size()) t.replace(i, a.size(), w.second); } throw std::invalid_argument(t); } }
// Seams between faces of one surface around the edges stop many blends, as in a part fused from boxes. They are merged only if the blends fail with them.
template <class F> static Body or_merged(Model &m, const Body &b, const std::vector<int> &edges, bool all, double size, F run) {
  try { return run(b, edges, (const SeamMerge *)nullptr); }
  catch (const std::invalid_argument &) {
    const std::exception_ptr first = std::current_exception(); SeamMerge M0; std::map<int, V3> near; for (int e : edges_of(m, b)) for (int v : {m.E[e].v0, m.E[e].v1}) near[v] = m.V[v].x;      // up to 3 times the size of the blends from the edges
    for (int e : smooth_chain(m, b, edges, false)) { M0.at.insert(m.E[e].v0); M0.at.insert(m.E[e].v1); BBox q = m.E[e].box; q.grow(m.E[e].sag + 3 * size); double w; for (auto &v : near) if (q.has(v.second) && m.eproject(e, v.second, w) < 3 * size) M0.at.insert(v.first); }
    // then the seams of surfaces of revolution as well: the contact line can leave such a face past the end of its seam
    for (const bool wide : {false, true}) { SeamMerge M = M0; std::map<int, int> J; M.wide = wide; Body u = mk_unify(m, b, &M); if (wide ? !M.bent : !M.any) continue; std::set<int> E; for (int e : edges) { const auto it = M.edge.find(e); E.insert(it == M.edge.end() ? e : it->second); }
    if (wide) {      // the circles that the seams divided; not where the selection ends at such a corner
      std::map<int, int> n; for (int e : E) n[m.E[e].v0]++, n[m.E[e].v1]++; std::set<int> at = M.at; for (auto &q : n) if (q.second == 1) at.erase(q.first); const Body w = mk_joined(m, u, at, J); std::map<int, int> f; for (size_t i = 0; i < u.solids.size(); i++) for (size_t j = 0; j < u.solids[i].shells.size(); j++) for (size_t k = 0; k < u.solids[i].shells[j].size(); k++) f[u.solids[i].shells[j][k].f] = w.solids[i].shells[j][k].f;
      const auto one = [&](int e) { const auto it = J.find(e); return it == J.end() ? e : it->second; }; std::set<int> now; for (int e : E) now.insert(one(e)); E = now; for (auto &q : M.edge) q.second = one(q.second); for (auto &q : J) M.edge.insert(q); for (auto &q : M.face) if (const auto it = f.find(q.second); it != f.end()) q.second = it->second; u = w; }
    if (all) { std::set<int> left; for (auto &s : u.solids) for (auto &sh : s.shells) for (auto &w : sh) for (auto &l : m.F[w.f].loops) for (auto &h : l) left.insert(h.e); for (auto it = E.begin(); it != E.end();) it = left.count(*it) ? std::next(it) : E.erase(it); }      // all sharp edges were asked for: the seams were among them
    try { return run(u, {E.begin(), E.end()}, &M); } catch (const std::invalid_argument &) { if (wide) throw; } }      // the last reason tells of the shape, the first one only of a seam
    std::rethrow_exception(first); } }
// The solids of a body are blended on their own; where that fails and they share faces, as one
template <class F, class G> static Body or_shared(Model &m, const Body &b, const std::vector<int> &edges, F run, G blend) {
  try { return run(); } catch (const std::invalid_argument &) { if (!shares_faces(b)) throw; }
  try { return over_shared(m, b, edges, blend); } catch (const std::runtime_error &x) { fail("the solids share faces, and their blended union cannot be divided among them: " + std::string(x.what())); } }
static std::vector<int> images(const Numbers &n) { std::set<int> r; for (auto &q : n) r.insert(q.second); return {r.begin(), r.end()}; }
Body mk_fillet(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r0, const E3 &grad, bool constant, bool all, const std::vector<E3> &P, const std::vector<Expr> &R, FillReport *rep, bool exact) {
  double size = 0; if (constant) size = val(r0); for (auto &x : R) size = std::max(size, val(x)); if (!constant) for (int e : edges) size = std::max(size, val(r0) + dot(val(grad), m.epoint(e, 0.5)));
  auto plain = [&](const Body &q, const std::vector<int> &E) { return or_merged(m, q, E, all, size, [&](const Body &q0, const std::vector<int> &E0, const SeamMerge *) { std::vector<int> E = E0; const Body q = divided_at_turns(m, q0, E, all); return fillet_once(m, q, E, r0, grad, constant, all, P, R, rep, exact); }); };
  const auto usual = [&] { return all ? plain(b, edges) : or_shared(m, b, edges, [&] { return nearby(m, b, edges, size, [&](const Body &b, const Numbers &) { return over_features(m, b, edges, size, [&](const Body &q, const Numbers &to, const Numbers &) { return plain(q, renumbered(edges, to)); }); }); },
                   [&](const Body &U, const Numbers &at) { return mk_fillet(m, U, images(at), r0, grad, constant, false, P, R, rep, exact); }); };
  try { return usual(); } catch (const std::invalid_argument &) { Body q; if (!constant || !small_corners(m, b, edges, all, val(r0), [&](const Body &U, const std::vector<int> &E) { return mk_fillet(m, U, E, r0, grad, true, false, P, R, rep, exact); }, [&](const Body &U, const std::vector<int> &E, const Expr &r, const E3 &g, bool even) { return mk_fillet(m, U, E, r, g, even, false, {}, {}, rep, false); }, q)) throw; return q; } }
Body mk_chamfer(Model &m, const Body &b, const std::vector<int> &edges, const Expr &d, const Expr &other, bool angle, const std::vector<int> &on, bool all) {
  const double size = std::max(val(d), angle ? 0.0 : val(other));
  auto plain = [&](const Body &q, const std::vector<int> &E, const std::vector<int> &on) { return or_merged(m, q, E, all, size, [&](const Body &q, const std::vector<int> &E, const SeamMerge *M) { std::vector<int> f = on; if (M) for (int &x : f) if (M->face.count(x)) x = M->face.at(x); return chamfer_once(m, q, E, d, other, angle, f, all); }); };
  if (all) return plain(b, edges, on);
  return or_shared(m, b, edges, [&] { return nearby(m, b, edges, size, [&](const Body &b, const Numbers &lid) { const std::vector<int> side = renumbered(on, lid); return over_features(m, b, edges, size, [&](const Body &q, const Numbers &to, const Numbers &face) { return plain(q, renumbered(edges, to), renumbered(side, face)); }); }); },
    [&](const Body &U, const Numbers &at) { std::set<int> s; for (int f : on) s.insert(m.F[f].surf); std::vector<int> f; if (!s.empty()) for (auto &sh : U.solids[0].shells) for (auto &u : sh) if (s.count(m.F[u.f].surf)) f.push_back(u.f); return mk_chamfer(m, U, images(at), d, other, angle, f, false); }); }
// sets: edges with their radius. rest: the last set stands for all sharp edges that no other set has
static Body fillets_of(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<Expr> &r, bool rest, FillReport *rep) {
  if (b.solids.empty()) fail("a solid is needed"); std::map<int, int> group; std::vector<int> every;
  for (size_t i = 0; i < sets.size(); i++) { const bool last = rest && i + 1 == sets.size(); for (int e : smooth_chain(m, b, sets[i], last)) { const auto q = group.emplace(e, (int)i); if (!q.second && !last && q.first->second != (int)i) fail("the edge at " + where(m.epoint(e, 0.5)) + " continues others smoothly, and they were given different radii"); } }
  for (auto &q : group) every.push_back(q.first); if (every.empty()) fail("there is no sharp edge");
  double size = 0; for (auto &x : r) size = std::max(size, val(x));
  auto to = [](const std::map<int, int> &group, const Numbers &n) { std::map<int, int> g; for (auto &x : group) { const auto it = n.find(x.first); g[it == n.end() ? x.first : it->second] = x.second; } return g; };
  auto plain = [&](const Body &q, const std::vector<int> &E, const std::map<int, int> &group) { return or_merged(m, q, E, false, size, [&](const Body &q, const std::vector<int> &, const SeamMerge *M) { std::map<int, int> g = M ? to(group, M->edge) : group; std::vector<int> E; for (auto &x : g) E.push_back(x.first); const Body p = divided_at_turns(m, q, E, false, &g); return fillet_groups(m, p, g, r, rep); }); };
  return over_features(m, b, every, size, [&](const Body &q, const Numbers &edge, const Numbers &) { return plain(q, renumbered(every, edge), to(group, edge)); }); }
Body mk_fillets(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<Expr> &r, bool rest, FillReport *rep) {
  if (rest || !shares_faces(b)) return fillets_of(m, b, sets, r, rest, rep);
  std::vector<int> asked; for (auto &s : sets) asked.insert(asked.end(), s.begin(), s.end());
  return or_shared(m, b, asked, [&] { return fillets_of(m, b, sets, r, false, rep); }, [&](const Body &U, const Numbers &at) {
    std::vector<std::vector<int>> some; std::vector<Expr> q; for (size_t i = 0; i < sets.size(); i++) { std::vector<int> w; for (int e : sets[i]) if (at.count(e)) w.push_back(at.at(e)); if (!w.empty()) some.push_back(w), q.push_back(r[i]); } return mk_fillets(m, U, some, q, false, rep); }); }
// Why blends failed: the two edges of a face that are closest in proportion to what the blends of the size r (radius or distance) need there. Empty if they have room.
// On a flat face a fillet needs r tan(angle / 2) from the edge, with the angle between the normals; on a curved one this is nearly so.
std::string blend_room(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<double> &r, bool chamfer) {
  std::map<int, double> size; for (size_t i = 0; i < sets.size(); i++) for (int e : smooth_chain(m, b, sets[i], true)) size.emplace(e, r[i]);
  std::string why; double worst = 1 - 1e-9;
  for (auto &s : b.solids) { Filleter A(m, s, Law{Expr(0.0), E3(), true}, false);
    auto need = [&](int e, const V3 &X) { const auto q = size.find(e); if (q == size.end() || A.ef[e].size() != 2) return 0.0; if (chamfer) return q->second; const double c = dot(A.outward(A.ef[e][0], X), A.outward(A.ef[e][1], X)); return q->second * std::sqrt(std::max(0.0, 1 - c) / std::max(1e-9, 1 + c)); };
    // does the blend of e grow on the face f from X towards Y? Those at the feet of both sides of a rib do not
    auto towards = [&](int e, int f, const V3 &X, double w, const V3 &Y) { const Step q = A.step(e, true); return dot(into(q.f[0] == f ? 0 : 1, A.outward(f, X), m.etangent(e, w)), Y - X) > 0; };
    // at a corner where another edge of the same sense is blended too, the blend of e ends before the corner: the place moves on by what the other one needs
    auto inside = [&](int e, double w) { if (w > 1e-9 && w < 1 - 1e-9) return w; const int v = w < 0.5 ? m.E[e].v0 : m.E[e].v1; double far = 0; for (int h : A.ve[v]) if (h != e && size.count(h) && A.ef[h].size() == 2 && !A.smooth(h) && std::fabs(dot(A.leaving(h, v), A.leaving(e, v))) < 1 - 1e-9 && A.convexity(A.step(h, true)) * A.convexity(A.step(e, true)) > 0) far = std::max(far, need(h, m.V[v].x) / std::max(1e-300, m.E[e].len)); return w < 0.5 ? std::min(0.5, far) : std::max(0.5, 1 - far); };
    // the nearest place of g is where a smooth edge that begins at a corner with e goes on as g: a neighbour of e, only divided by a seam. For two blended edges
    auto neighbour = [&](const std::set<int> &all, int e, int g, double w) { if (w > 1e-9 && w < 1 - 1e-9) return false; const int v = w < 0.5 ? m.E[g].v0 : m.E[g].v1; for (int h : all) if (h != g && h != e && (m.E[h].v0 == v || m.E[h].v1 == v) && dot(A.leaving(h, v), A.leaving(g, v)) < -1 + 1e-9) for (int x : {m.E[h].v0, m.E[h].v1}) if (x == m.E[e].v0 || x == m.E[e].v1) return true; return false; };
    for (auto &sh : s.shells) for (auto &u : sh) { std::set<int> all; for (auto &l : m.F[u.f].loops) for (auto &h : l) if (size.count(h.e) || !A.smooth(h.e)) all.insert(h.e);
      for (int e : all) if (size.count(e)) { const Edge E = m.E[e]; for (int g : all) if (g != e && !(size.count(g) && g < e)) { const Edge G = m.E[g]; if (G.v0 == E.v0 || G.v0 == E.v1 || G.v1 == E.v0 || G.v1 == E.v1) continue;
          BBox near = G.box; near.grow(G.sag + 4 * size.at(e) + (size.count(g) ? 4 * size.at(g) : 0)); double d = 1e300, w = 0, z = 0; V3 P, Q; for (int i = 0; i <= 32; i++) { const V3 X = m.epoint(e, i / 32.0); if (!near.has(X)) continue; const double h = m.eproject(g, X, z); if (h < d) d = h, P = X, w = z; }
          if (d > 1e299) continue; Q = m.epoint(g, w); { m.eproject(e, Q, z); P = m.epoint(e, z); d = norm(P - Q); if (size.count(g) && (neighbour(all, e, g, w) || neighbour(all, g, e, z))) continue; if (const double z1 = inside(e, z); z1 != z) P = m.epoint(e, z1), m.eproject(g, P, w), Q = m.epoint(g, w); else if (const double w1 = inside(g, w); w1 != w) Q = m.epoint(g, w1), m.eproject(e, Q, z), P = m.epoint(e, z); d = norm(P - Q); } const double a = need(e, P), c = need(g, Q); if (!(d < worst * (a + c)) || !(d > 0)) continue; if (!towards(e, u.f, P, z, Q) || (size.count(g) && !towards(g, u.f, Q, w, P))) continue; worst = d / (a + c);
          char t[400]; if (size.count(g)) std::snprintf(t, sizeof t, "the %ss of the edges at %s and %s overlap: the edges are %.4g apart and the %ss need %.4g + %.4g there", chamfer ? "chamfer" : "fillet", where(P).c_str(), where(Q).c_str(), d, chamfer ? "chamfer" : "fillet", a, c);
          else std::snprintf(t, sizeof t, "the %s of the edge at %s runs over the edge at %s, which is only %.4g away, and the %s needs %.4g there", chamfer ? "chamfer" : "fillet", where(P).c_str(), where(Q).c_str(), d, chamfer ? "chamfer" : "fillet", a);
          why = t; const double x = size.at(e) * worst; if (sets.size() == 1) { std::snprintf(t, sizeof t, "; there is room for about %.4g", x); why += t; } } } } }
  return why; }
}  // namespace sc
