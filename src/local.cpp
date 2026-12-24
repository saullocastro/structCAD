// Fillets and chamfers with exact surfaces made in place: the neighbouring faces end at the contact curves, the blend takes the place of the edge.
// 1. classify() finds how the blends end at every vertex; 2. free_space() looks for anything that comes into their space; 3. build() makes the new
// entities. The first two steps use plain numbers. Edges that fail are left to the methods that can do more (blend.cpp, fillet.cpp).
#include <functional>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include "blend.hpp"
namespace sc {
namespace {
using Poly = std::vector<V3>;
double span(const Poly &p, const V3 &o, const V3 &n, bool high) { double r = high ? -1e300 : 1e300; for (auto &x : p) r = high ? std::max(r, dot(x - o, n)) : std::min(r, dot(x - o, n)); return r; }
// Part of the space of a blend: a convex body with its planes (point, outward normal) and faces. grow: how far the true space can lie outside.
struct Cell { Poly p; std::vector<std::pair<V3, V3>> planes; std::vector<Poly> sides; BBox box; double grow = 0;
  void side(Poly q, const V3 &a, const V3 &b) { V3 c; for (auto &x : p) c += x * (1.0 / p.size()); V3 n = cross(a, b); const double l = norm(n); if (l > 0) { n = n * (1 / l); planes.push_back({q[0], dot(c - q[0], n) > 0 ? -n : n}); } sides.push_back(std::move(q)); }
  // is a part of the polygon, or of the line, nearer than e?
  bool meets(Poly q, double e) const { e += grow; for (auto &w : planes) { Poly r; const size_t n = q.size(); for (size_t i = 0; i < n; i++) { const V3 &a = q[i], &b = q[(i + 1) % n]; const double x = dot(a - w.first, w.second) - e, y = dot(b - w.first, w.second) - e; if (x <= 0) r.push_back(a); if ((x < 0 && y > 0) || (x > 0 && y < 0)) r.push_back(a + (b - a) * (x / (x - y))); } if (r.empty()) return false; q.swap(r); } return true; } };
Cell prism(const std::array<V3, 3> &a, const std::array<V3, 3> &b) { Cell c; c.p = {a[0], a[1], a[2], b[0], b[1], b[2]}; for (auto &x : c.p) c.box.add(x); c.side({a[0], a[1], a[2]}, a[1] - a[0], a[2] - a[0]); c.side({b[0], b[1], b[2]}, b[1] - b[0], b[2] - b[0]);
  for (int i = 0; i < 3; i++) { const int j = (i + 1) % 3; c.side({a[i], a[j], b[j], b[i]}, a[j] - a[i], b[i] - a[i]); } return c; }
bool overlap(const Cell &a, const Cell &b, double e) { if (!a.box.hits(b.box)) return false; for (auto &s : a.sides) if (b.meets(s, e + a.grow)) return true; for (auto &s : b.sides) if (a.meets(s, e + b.grow)) return true; return false; }

enum class End { None, Flat, Oblique, Smooth, Mitre, Corner };      // at a face across the edge (normal to it or not), joined to a blend that runs on, at a blend of another edge, at a corner of three
struct Arm {                                                 // one edge
  Sec q; Turn u; bool ok = false, passed = false; int e = -1, f[2] = {-1, -1}, v[2], sign = 1; double s[2] = {0, 0}, x[2][2]; Expr se[2];
  V3 P[2], t[2], d[2][2], T[2][2];                           // at the two ends: point, tangent, directions into the faces, ends of the contact curves
  End end[2] = {End::None, End::None}; int g[2][2] = {{-1, -1}, {-1, -1}}, mate[2] = {-1, -1}, vx[2][2] = {{-1, -1}, {-1, -1}}, cap[2] = {-1, -1}, surf = -1; V3 out[2];      // faces across, one next to each of f (two in one plane or the same); other arm at a smooth joint or a mitre; outward normals of the planes at the ends
  std::vector<Cell> space; BBox box; E3 er[2]; };            // er: radial directions of a circular edge; passed: its failure has reached the others
struct Corner { std::array<int, 3> arm, end, face; int v; bool ok = true; Cell space; };      // face k lies across arm k
struct Shorter { std::array<V3, 2> X; std::array<double, 2> f{{0, 1}}; std::array<int, 2> v{{-1, -1}}; std::vector<int> arms; };      // edge that ends at a contact curve; at an inner corner it becomes longer
struct Always { int arm, end; std::vector<E3> x; };         // expressions that must vanish for all parameter values, else this end counts as oblique (end >= 0) or the arm fails

struct Local {
  Model &m; const Body &b; const Expr *r; const ChamferSize *ch; double L = 0, tol = 0;
  std::unordered_map<int, Uses> at; std::unordered_map<int, std::vector<int>> ve; std::unordered_map<int, FaceUse> use; std::unordered_map<int, int> uses, shell; std::vector<int> faces;
  std::vector<Arm> A; std::vector<Corner> C; std::unordered_map<int, Shorter> cut; std::vector<int> par;
  std::unordered_map<int, int> arm_of; std::vector<Always> always;
  Local(Model &m_, const Body &b_, const Expr *r_, const ChamferSize *c) : m(m_), b(b_), r(r_), ch(c) {
    int k = 0; for (auto &s : b.solids) for (auto &sh : s.shells) { for (auto &u : sh) { if (!uses[u.f]++) faces.push_back(u.f); use[u.f] = u; shell[u.f] = k; for (auto &l : m.F[u.f].loops) for (auto &h : l) at[h.e].push_back({u, h.rev}); } k++; }
    BBox all; for (auto &q : at) { const Edge &e = m.E[q.first]; ve[e.v0].push_back(q.first); if (e.v1 != e.v0) ve[e.v1].push_back(q.first); all.add(e.box); } for (auto &q : ve) std::sort(q.second.begin(), q.second.end()); L = all.diag(); tol = m.tol * L; }
  int root(int i) { while (par[i] != i) i = par[i] = par[par[i]]; return i; }
  void join(int i, int j) { par[root(i)] = root(j); }
  bool has(int e, int f) { for (auto &w : at.at(e)) if (w.first.f == f) return true; return false; }
  bool straight(int e) { if (m.E[e].sag > tol) return false; for (auto &w : at.at(e)) if (!m.flat(w.first.f)) return false; return true; }
  V3 outward(int f, const V3 &X) { const auto &S = m.ev().surf(m.F[f].surf); const V2 c = project(S, X); return S.normal(c.u, c.v) * double(use.at(f).sign); }

  // ---------------------------------------------------------------- 1. how the blends end
  void read(int e) {
    Arm a; a.e = e; const auto it = at.find(e); auto &w = it->second;
    try { if (it == at.end() || w.size() != 2 || w[0].first.f == w[1].first.f) throw std::invalid_argument("edge"); a.q = section_of(m, e, w); if (!a.q.line) a.u = turn_of(m, a.q); } catch (const std::invalid_argument &) { a.v[0] = m.E[e].v0; a.v[1] = m.E[e].v1; A.push_back(a); return; }
    const Sec &q = a.q; a.ok = uses[q.f1] == 1 && uses[q.f2] == 1; a.f[0] = q.f1; a.f[1] = q.f2; a.v[0] = q.v0; a.v[1] = q.v1; a.sign = q.convex ? 1 : -1;
    if (r) { round_of(a.q, *r); a.se[0] = a.se[1] = a.q.s; }
    else { int one = 0; if (!ch->on->empty()) { const bool x = std::count(ch->on->begin(), ch->on->end(), a.f[0]), y = std::count(ch->on->begin(), ch->on->end(), a.f[1]); if (x == y) a.ok = false; one = x ? 0 : 1; }
      a.se[one] = ch->d; if (!ch->angle) a.se[1 - one] = ch->other; else { const Expr c = dot(q.d1, q.d2), s = sqrt(Expr(1.0) - c * c), k = sin(ch->other) * c + cos(ch->other) * s; if (val(k) > 1e-2) a.se[1 - one] = ch->d * sin(ch->other) / k; else a.ok = false; } }
    const V3 d[2] = {val(q.d1), val(q.d2)}; for (int z = 0; z < 2; z++) a.s[z] = val(a.se[z]), a.ok = a.ok && a.s[z] > 1e2 * tol;
    for (int k = 0; k < 2; k++) { a.P[k] = m.V[a.v[k]].x; if (q.line) { a.t[k] = val(q.t); for (int z = 0; z < 2; z++) a.d[k][z] = d[z]; continue; }
      const V3 o = val(a.u.o), z0 = val(a.u.ax); auto er = [&](int i) { const V3 x = a.P[i] - o; return unit(x - z0 * dot(x, z0)); }; a.t[k] = cross(z0, er(k)); for (int z = 0; z < 2; z++) a.d[k][z] = er(k) * dot(d[z], er(0)) + z0 * dot(d[z], z0); }
    for (int k = 0; k < 2; k++) for (int z = 0; z < 2; z++) a.T[k][z] = a.P[k] + a.d[k][z] * a.s[z];
    if (!q.line) { const V3 x = a.P[0] - val(a.u.o), z0 = val(a.u.ax), e0 = unit(x - z0 * dot(x, z0)); const double R = dot(x, e0); if (a.u.an > PI + 1e-9) a.ok = false; for (int z = 0; z < 2; z++) if (R + dot(d[z], e0) * a.s[z] < 1e2 * tol) a.ok = false;      // the contact circles must not shrink to a point
      if (r && dot(val(a.q.C) - a.P[0], e0) + R < 1e2 * tol) a.ok = false;
      if (ch) { if (std::fabs(dot(a.T[0][0] - a.T[0][1], z0)) < 1e2 * tol) a.ok = false;      // a cone needs one axis for all parameter values
        std::vector<E3> x2; for (int f : a.f) { const Surf<Expr> &s = m.surfs[m.F[f].surf]; x2.push_back(cross(s.type == ST::Plane ? unit(cross(s.ex, s.ey)) : s.ez, a.u.ax)); if (s.type != ST::Plane) { const E3 y = s.o - a.u.o; x2.push_back((y - a.u.ax * dot(y, a.u.ax)) / Expr(L)); } } always.push_back({(int)A.size(), -1, x2}); } }
    arm_of[e] = (int)A.size(); A.push_back(a); }
  V3 away(const Arm &a, int k) { return k ? -a.t[1] : a.t[0]; }      // direction in which the edge leaves its end k
  bool shorten(int e, int v, const V3 &X, int arm) {         // edge e ends at X instead of v
    if (at.at(e).size() != 2 || arm_of.count(e)) return false; for (auto &w : at.at(e)) if (uses[w.first.f] != 1) return false; const Edge &E = m.E[e]; if (E.v0 == E.v1) return false; const int k = E.v0 == v ? 0 : 1; double f; if (straight(e)) { const V3 a = E.poly.front(), d = E.poly.back() - a; f = dot(X - a, d) / dot(d, d); if (norm(a + d * f - X) > tol) return false; } else if (m.eproject(e, X, f) > tol || (k ? 1 - f : f) * E.len < 10 * tol) return false;
    Shorter &c = cut[e]; c.X[k] = X; c.f[k] = f; c.v[k] = -2; if (!c.arms.empty()) join(c.arms[0], arm); c.arms.push_back(arm); return (c.f[1] - c.f[0]) * E.len > 10 * tol; }
  // the crossing of two contact lines on the face between them, as V + p; u: directions of the edges, d: into the face
  template <class T> static Vec3<T> crossing(const Vec3<T> &u0, const Vec3<T> &d0, const T &s0, const Vec3<T> &u1, const Vec3<T> &d1, const T &s1) { return u0 * (s1 / dot(u0, d1)) + u1 * (s0 / dot(u1, d0)); }
  int side_on(const Arm &a, int f) { return a.f[0] == f ? 0 : a.f[1] == f ? 1 : -1; }
  bool classify(int v, const std::vector<std::pair<int, int>> &w) {
    const auto &E = ve.at(v); Arm &a = A[w[0].first]; const int k = w[0].second; const V3 V = m.V[v].x; for (auto &x : w) if (!A[x.first].ok) return false;
    if (w.size() == 1) { if (E.size() != 3 && (E.size() != 4 || a.sign > 0)) return false; int h[2] = {-1, -1}, *g = a.g[k], other = -1; for (int e : E) if (e != a.e) { if (at.at(e).size() != 2) return false; bool mine = false; for (int z = 0; z < 2; z++) if (has(e, a.f[z])) { if (h[z] >= 0) return false; h[z] = e; mine = true; const auto &p = at.at(e); g[z] = p[0].first.f == a.f[z] ? p[1].first.f : p[0].first.f; if (g[z] == a.f[0] || g[z] == a.f[1]) return false; } if (!mine) other = e; }
      if (h[0] < 0 || h[1] < 0 || uses[g[0]] != 1 || uses[g[1]] != 1 || !m.flat(g[0]) || !m.flat(g[1])) return false; const auto &S = m.ev().surf(m.F[g[0]].surf); const V3 n = S.normal(0, 0); const double c = dot(n, a.t[k]); const bool flat = norm(cross(n, a.t[k])) < 1e-9; if (std::fabs(c) < 0.05 || (!a.q.line && !flat)) return false;
      if ((E.size() == 4) != (g[0] != g[1])) return false; if (g[0] != g[1]) {      // added material that ends flush with two faces in one plane gets an end face of its own
        if (!has(other, g[0]) || !has(other, g[1]) || norm(outward(g[0], V) - outward(g[1], V)) > 1e-9) return false; const Surf<Expr> &s0 = m.surfs[m.F[g[0]].surf], &s1 = m.surfs[m.F[g[1]].surf]; const E3 n0 = unit(cross(s0.ex, s0.ey)); always.push_back({w[0].first, -1, {cross(n0, unit(cross(s1.ex, s1.ey))), n0 * (dot(n0, s1.o - s0.o) / Expr(L))}}); }
      a.end[k] = flat ? End::Flat : End::Oblique; for (int z = 0; z < 2; z++) { a.T[k][z] = a.T[k][z] - a.t[k] * (dot(n, a.T[k][z] - S.o) / c); if (!shorten(h[z], v, a.T[k][z], w[0].first)) return false; }
      if (flat && a.q.line && r) { const Surf<Expr> &s = m.surfs[m.F[g[0]].surf]; always.push_back({w[0].first, k, {cross(unit(cross(s.ex, s.ey)), a.q.t)}}); }
      return true; }
    if (w.size() == 2) { Arm &c = A[w[1].first]; const int l = w[1].second; if (&a == &c || a.sign != c.sign) return false; join(w[0].first, w[1].first); size_t seams = 0;
      if (dot(away(a, k), away(c, l)) < -(1 - 1e-8)) { a.end[k] = c.end[l] = End::Smooth; a.mate[k] = w[1].first; c.mate[l] = w[0].first;
        for (int z = 0; z < 2; z++) { const int y = norm(a.T[k][z] - c.T[l][z]) <= tol ? z : 1 - z; if (norm(a.T[k][z] - c.T[l][y]) > tol) return false; if (a.f[z] == c.f[y]) continue; int h = -1; for (int e : E) if (e != a.e && e != c.e && has(e, a.f[z]) && has(e, c.f[y])) h = e; if (h < 0 || !shorten(h, v, a.T[k][z], w[0].first)) return false; seams++; }
        return E.size() == 2 + seams; }
      if (!a.q.line || !c.q.line || E.size() != 3) return false; int z = -1, y = -1, h = -1; for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) if (a.f[i] == c.f[j]) z = i, y = j; for (int e : E) if (e != a.e && e != c.e) h = e;
      if (z < 0 || a.f[1 - z] == c.f[1 - y] || !has(h, a.f[1 - z]) || !has(h, c.f[1 - y]) || !straight(h)) return false; const V3 u = unit(m.etangent(h, m.E[h].v0 == v ? 0 : 1)) * (m.E[h].v0 == v ? 1.0 : -1.0), ua = away(a, k), uc = away(c, l); const double x0 = dot(u, a.d[k][1 - z]), x1 = dot(u, c.d[l][1 - y]);
      if (x0 < 1e-3 || x1 < 1e-3 || std::fabs(dot(ua, c.d[l][y])) < 1e-3 || std::fabs(dot(uc, a.d[k][z])) < 1e-3) return false; const V3 W = V + u * (a.s[1 - z] / x0); if (norm(W - V - u * (c.s[1 - y] / x1)) > tol) return false;      // the blends reach the sharp edge at different points
      const V3 p = V + crossing(ua, a.d[k][z], a.s[z], uc, c.d[l][y], c.s[y]); if (r) { const V3 o = val(c.q.C) - V, x = W - V; if (std::fabs(norm(cross(x - o, uc)) - val(*r)) > tol) return false; }
      a.end[k] = c.end[l] = End::Mitre; a.mate[k] = w[1].first; c.mate[l] = w[0].first; a.T[k][z] = c.T[l][y] = p; a.T[k][1 - z] = c.T[l][1 - y] = W; return shorten(h, v, W, w[0].first); }
    if (w.size() != 3 || E.size() != 3) return false; Corner c; c.v = v; for (int i = 0; i < 3; i++) { const Arm &x = A[w[i].first]; if (!x.q.line || x.sign != a.sign) return false; c.arm[i] = w[i].first; c.end[i] = w[i].second; join(w[0].first, w[i].first); }
    for (int i = 0; i < 3; i++) { const Arm &x = A[c.arm[(i + 1) % 3]], &y = A[c.arm[(i + 2) % 3]]; c.face[i] = -1; for (int f : x.f) if (side_on(y, f) >= 0) c.face[i] = f; if (c.face[i] < 0 || side_on(A[c.arm[i]], c.face[i]) >= 0) return false; }
    V3 T[3]; if (r) { V3 n[3]; for (int i = 0; i < 3; i++) n[i] = outward(c.face[i], V); const double D = dot(n[0], cross(n[1], n[2])); if (std::fabs(D) < 1e-3) return false; const V3 o = V - (cross(n[1], n[2]) + cross(n[2], n[0]) + cross(n[0], n[1])) * (a.sign * val(*r) / D); for (int i = 0; i < 3; i++) T[i] = o + n[i] * (a.sign * val(*r)); }
    else for (int i = 0; i < 3; i++) { const int j = (i + 1) % 3, l = (i + 2) % 3; const Arm &x = A[c.arm[j]], &y = A[c.arm[l]]; const int zx = side_on(x, c.face[i]), zy = side_on(y, c.face[i]); const V3 ux = away(x, c.end[j]), uy = away(y, c.end[l]); if (dot(ux, y.d[0][zy]) < 1e-3 || dot(uy, x.d[0][zx]) < 1e-3) return false; T[i] = V + crossing(ux, x.d[0][zx], x.s[zx], uy, y.d[0][zy], y.s[zy]); }
    if (norm(cross(T[1] - T[0], T[2] - T[0])) < 1e-3 * dot(T[1] - T[0], T[1] - T[0])) return false; for (int i = 0; i < 3; i++) { Arm &x = A[c.arm[i]]; const int e = c.end[i]; x.end[e] = End::Corner; for (int j : {(i + 1) % 3, (i + 2) % 3}) x.T[e][side_on(x, c.face[j])] = T[j]; }
    c.space.p = {V, T[0], T[1], T[2]}; for (auto &x : c.space.p) c.space.box.add(x); for (int i = 0; i < 4; i++) { Poly p; for (int j = 0; j < 4; j++) if (j != i) p.push_back(c.space.p[j]); c.space.side(p, p[1] - p[0], p[2] - p[0]); } C.push_back(c); return true; }
  // the same for all parameter values? One evaluation for all questions
  void ask() {
    std::vector<char> yes(always.size(), 1); const auto p0 = m.pvals(); const int np = (int)p0.size(); bool open = false; for (auto &q : always) for (auto &x : q.x) for (int i = 0; i < 3; i++) open = open || !x[i].isconst(); if (open) for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev()); ExprEval<D8> f{&E.x};
      for (size_t i = 0; i < always.size(); i++) for (auto &x : always[i].x) { const Vec3<D8> y = f(x); for (int j = 0; j < 3; j++) for (int k = c; k < e; k++) if (std::fabs(y[j].d[k - c]) * std::max(std::fabs(p0[k]), 1e-3) > 1e-9) yes[i] = 0; } }
    for (size_t i = 0; i < always.size(); i++) if (!yes[i]) { Arm &a = A[always[i].arm]; if (always[i].end < 0) a.ok = false; else if (a.end[always[i].end] == End::Flat) a.end[always[i].end] = End::Oblique; } }

  // ---------------------------------------------------------------- 2. what comes into the space of the blends
  bool good(int i) { return A[root(i)].ok; }
  void fail(int i) { A[root(i)].ok = false; }
  bool space(Arm &a) {
    std::vector<std::array<V3, 3>> s; if (a.q.line) { for (int k = 0; k < 2; k++) s.push_back({a.P[k], a.T[k][0], a.T[k][1]}); for (int z = 0; z < 2; z++) if (dot(a.T[1][z] - a.T[0][z], a.t[0]) < 1e2 * tol) return false; }
    double g = 0; if (!a.q.line) { const V3 o = val(a.u.o), ax = val(a.u.ax); const int n = std::max(1, (int)std::ceil(a.u.an / (PI / 24) - 1e-9)); double R = 0; for (const V3 &x : {a.P[0], a.T[0][0], a.T[0][1]}) R = std::max(R, norm(cross(x - o, ax))); g = R * (1 - std::cos(0.5 * a.u.an / n));
      for (int i = 0; i <= n; i++) { const double w = a.u.an * i / n; auto turn = [&](const V3 &x) { const V3 y = x - o, h = ax * dot(y, ax), p = y - h; return o + h + p * std::cos(w) + cross(ax, p) * std::sin(w); }; if (i == n) s.push_back({a.P[1], a.T[1][0], a.T[1][1]}); else s.push_back({turn(a.P[0]), turn(a.T[0][0]), turn(a.T[0][1])}); } }
    for (int k = 0; k < 2; k++) { const auto &x = k ? s.back() : s[0]; V3 n = unit(cross(x[1] - x[0], x[2] - x[0])); a.out[k] = dot(n, a.t[k]) * (k ? 1 : -1) < 0 ? -n : n; }
    for (size_t i = 0; i + 1 < s.size(); i++) { a.space.push_back(prism(s[i], s[i + 1])); Cell &c = a.space.back(); c.grow = g; c.box.grow(g + 10 * tol); a.box.add(c.box); } return true; }
  bool beyond(const Arm &a, const Poly &p) { for (int k = 0; k < 2; k++) if (span(p, a.P[k], a.out[k], false) >= -tol) return true; return false; }      // past one of the ends
  bool beyond(const Arm &a, int v, const Poly &p) { for (int k = 0; k < 2; k++) if (a.v[k] == v && span(p, a.P[k], a.out[k], false) >= -tol) return true; return false; }
  // does an edge that lies in the plane of an end, or a face there, touch the end of the blend?
  bool at_end(const Arm &a, int e, const Poly &p) { const Edge &E = m.E[e]; for (int k = 0; k < 2; k++) { if (E.v0 == a.v[k] || E.v1 == a.v[k]) continue; const Cell &c = k ? a.space.back() : a.space[0]; for (size_t j = 0; j + 1 < p.size(); j++) if (std::fabs(dot(p[j] - a.P[k], a.out[k])) <= tol && std::fabs(dot(p[j + 1] - a.P[k], a.out[k])) <= tol && c.meets({p[j], p[j + 1]}, 1.5 * E.sag + 10 * tol)) return true; } return false; }
  bool at_end(const Arm &a, int f, const V3 &o, const V3 &n) { for (int k = 0; k < 2; k++) { if (f == a.g[k][0] || f == a.g[k][1]) continue; V3 X; bool in = true; for (const V3 &x : {a.P[k], a.T[k][0], a.T[k][1]}) { X += x * (1.0 / 3); in = in && std::fabs(dot(x - o, n)) <= tol; } if (in && m.locate(f, X, project(m.ev().surf(m.F[f].surf), X), tol) >= 0) return true; } return false; }
  Poly rest_of(int e) { const Edge &E = m.E[e]; const auto it = cut.find(e); if (it == cut.end() || !good(it->second.arms[0])) return E.poly; const Shorter &c = it->second; Poly p{c.v[0] == -1 ? E.poly.front() : c.X[0]}; for (size_t i = 0; i < E.pf.size(); i++) if (E.pf[i] > c.f[0] + 1e-9 && E.pf[i] < c.f[1] - 1e-9) p.push_back(E.poly[i]); p.push_back(c.v[1] == -1 ? E.poly.back() : c.X[1]); return p; }
  const Poly &corners(int f) { auto it = pts.find(f); if (it != pts.end()) return it->second; Poly &p = pts[f]; if (m.flat(f) || m.surfs[m.F[f].surf].type == ST::Cone) { for (auto &l : m.F[f].loops) for (auto &h : l) p.insert(p.end(), m.E[h.e].poly.begin(), m.E[h.e].poly.end()); } else p = m.facets(f).x; return p; }
  std::unordered_map<int, Poly> pts;
  BBox around(int f) { const ST t = m.surfs[m.F[f].surf].type; if (t != ST::Plane && t != ST::Cone) return m.fbox(f); BBox q; for (auto &l : m.F[f].loops) for (auto &h : l) { BBox x = m.E[h.e].box; x.grow(m.E[h.e].sag); q.add(x); } return q; }      // rulings end at the outline
  // Nothing but its own faces may touch the space. a: null for a corner, whose space is only bounded by faces of it and by the blends.
  bool alone(const std::vector<Cell> &space, const BBox &box, const Arm *a, const std::vector<int> &own, const std::vector<int> &edges, const BoxTree &ET, const BoxTree &FT) {
    for (int i : ET.hits(box)) { const int e = edges[i]; const auto it = arm_of.find(e); if (it != arm_of.end() && good(it->second)) continue; const Poly p = rest_of(e); if (a && at_end(*a, e, p)) return false; if (a && beyond(*a, p)) continue; for (size_t j = 0; j + 1 < p.size(); j++) { BBox q; q.add(p[j]); q.add(p[j + 1]); q.grow(1.5 * m.E[e].sag); if (!q.hits(box)) continue; for (auto &c : space) if (c.box.hits(q) && c.meets({p[j], p[j + 1]}, 1.5 * m.E[e].sag + 10 * tol)) return false; } }
    for (int i : FT.hits(box)) { const int f = faces[i]; if (std::count(own.begin(), own.end(), f)) continue; const auto &S = m.ev().surf(m.F[f].surf);
      if (m.flat(f)) { const V3 n = S.normal(0, 0); double lo = 1e300, hi = -1e300; for (auto &c : space) lo = std::min(lo, span(c.p, S.o, n, false) - c.grow), hi = std::max(hi, span(c.p, S.o, n, true) + c.grow); if (a && at_end(*a, f, S.o, n)) return false; if (lo >= -tol || hi <= tol) continue;      // on one side of the plane
        for (auto &c : space) { V3 X; int k = 0; for (size_t x = 0; x < c.p.size(); x++) for (size_t y = x + 1; y < c.p.size(); y++) { const double d = dot(c.p[x] - S.o, n), e = dot(c.p[y] - S.o, n); if ((d < 0) != (e < 0)) X += c.p[x] + (c.p[y] - c.p[x]) * (d / (d - e)), k++; } if (!k) { double z = 1e300; for (auto &x : c.p) if (std::fabs(dot(x - S.o, n)) < z) z = std::fabs(dot(x - S.o, n)), X = x; if (z > c.grow + tol) continue; k = 1; } X = X * (1.0 / k); X = X - n * dot(X - S.o, n);
          if (m.locate(f, X, project(S, X), tol) >= 0) { if (a && beyond(*a, corners(f))) break; return false; } }      // no edge comes into the space, so one point of the section decides
        continue; }
      if (a && beyond(*a, corners(f))) continue; const Facets &Q = m.facets(f); Q.grow_tree(); const double e = Q.dev + 10 * tol; for (auto &c : space) { BBox q = c.box; q.grow(e); for (int t : Q.tree.hits(q)) if (c.meets({Q.x[Q.t[t][0]], Q.x[Q.t[t][1]], Q.x[Q.t[t][2]]}, e)) return false; } }
    return true; }
  void free_space() {
    std::vector<int> edges; for (auto &q : at) edges.push_back(q.first); std::sort(edges.begin(), edges.end()); std::vector<BBox> eb, fb; for (int e : edges) { eb.push_back(m.E[e].box); eb.back().grow(1.5 * m.E[e].sag); } for (int f : faces) fb.push_back(around(f)); const BoxTree ET(eb), FT(fb);
    for (size_t i = 0; i < A.size(); i++) if (good((int)i) && !space(A[i])) fail((int)i);
    for (size_t i = 0; i < A.size(); i++) if (good((int)i) && !alone(A[i].space, A[i].box, &A[i], {A[i].f[0], A[i].f[1]}, edges, ET, FT)) fail((int)i);
    for (auto &c : C) if (good(c.arm[0]) && !alone({c.space}, c.space.box, nullptr, {c.face[0], c.face[1], c.face[2]}, edges, ET, FT)) fail(c.arm[0]);
    // the blends among each other
    const int n = (int)A.size(); struct Item { const std::vector<Cell> *s; int arm, corner; }; std::vector<std::vector<Cell>> cs; for (auto &c : C) cs.push_back({c.space}); std::vector<Item> I; std::vector<BBox> ib; for (int i = 0; i < n; i++) if (good(i)) I.push_back({&A[i].space, i, -1}), ib.push_back(A[i].box); for (size_t i = 0; i < C.size(); i++) if (good(C[i].arm[0])) I.push_back({&cs[i], C[i].arm[0], (int)i}), ib.push_back(C[i].space.box);
    const BoxTree T(ib); T.pairs([&](int i, int j) { const Item &x = I[i], &y = I[j]; if (x.corner >= 0 && y.corner < 0) { if (A[y.arm].v[0] == C[x.corner].v || A[y.arm].v[1] == C[x.corner].v) return; } else if (y.corner >= 0 && x.corner < 0) { if (A[x.arm].v[0] == C[y.corner].v || A[x.arm].v[1] == C[y.corner].v) return; }
        else if (x.corner < 0) { Poly p, q; for (auto &c : *x.s) p.insert(p.end(), c.p.begin(), c.p.end()); for (auto &c : *y.s) q.insert(q.end(), c.p.begin(), c.p.end()); for (int v : A[x.arm].v) if ((v == A[y.arm].v[0] || v == A[y.arm].v[1]) && (beyond(A[x.arm], v, q) || beyond(A[y.arm], v, p))) return; }
        for (auto &c : *x.s) for (auto &d : *y.s) if (overlap(c, d, 10 * tol)) { fail(x.arm); fail(y.arm); return; } });
    // the space of a blend that failed is not known exactly: nothing is done in place next to it
    for (bool again = true; again;) { again = false; for (int i = 0; i < n; i++) if (!good(i) && !A[i].passed) { A[i].passed = true; BBox q = m.E[A[i].e].box; const double w = r ? val(*r) : std::max(val(ch->d), ch->angle ? 0 : val(ch->other)); q.grow(m.E[A[i].e].sag + 4 * std::max(w, std::max(A[i].s[0], A[i].s[1]))); for (int j : T.hits(q)) if (good(I[j].arm)) fail(I[j].arm), again = true; } } }

  // ---------------------------------------------------------------- 3. the new entities
  E3 base(const Arm &a, int k) { return k ? m.vexpr(a.v[1]) : a.q.P; }
  std::unordered_map<int, int> redo, face; std::unordered_map<int, std::vector<int>> caps; std::unordered_map<int, std::array<int, 2>> ends;      // ends: new vertices of the edges that became shorter
  E3 dir(const Arm &a, int k, int z) { const E3 &d = z ? a.q.d2 : a.q.d1; if (a.q.line || !k) return d; return a.er[1] * dot(d, a.er[0]) + a.u.ax * dot(d, a.u.ax); }
  E3 contact(const Arm &a, int k, int z) { return base(a, k) + dir(a, k, z) * a.se[z]; }
  E3 centre(const Arm &a, int k) { const E3 c = a.q.C - a.q.P; if (a.q.line || !k) return base(a, k) + c; return base(a, k) + a.er[1] * dot(c, a.er[0]) + a.u.ax * dot(c, a.u.ax); }
  E3 leaving(const Arm &a, int k) { return k ? -a.q.t : a.q.t; }
  void set(int e, int v, int w) { auto it = ends.find(e); if (it == ends.end()) it = ends.emplace(e, std::array<int, 2>{{m.E[e].v0, m.E[e].v1}}).first; it->second[m.E[e].v0 == v ? 0 : 1] = w; }
  void set_at(int v, int f, int g, int w) { for (int e : ve.at(v)) if (cut.count(e) && has(e, f) && has(e, g)) set(e, v, w); }
  void vertices(Arm &a, int k) {
    const int v = a.v[k]; if (a.end[k] == End::Flat || a.end[k] == End::Oblique) { for (int z = 0; z < 2; z++) { E3 X = contact(a, k, z); if (a.end[k] == End::Oblique) { const Surf<Expr> &s = m.surfs[m.F[a.g[k][0]].surf]; const E3 n = cross(s.ex, s.ey); X = X + a.q.t * (dot(n, s.o - X) / dot(n, a.q.t)); } a.vx[k][z] = m.add_vertex(X); set_at(v, a.f[z], a.g[k][z], a.vx[k][z]); } return; }
    if (a.end[k] == End::Corner || a.vx[k][0] >= 0) return; Arm &c = A[a.mate[k]]; const int l = c.v[0] == v ? 0 : 1;
    if (a.end[k] == End::Smooth) { for (int z = 0; z < 2; z++) { a.vx[k][z] = m.add_vertex(contact(a, k, z)); const int y = norm(a.T[k][z] - c.T[l][z]) <= tol ? z : 1 - z; c.vx[l][y] = a.vx[k][z]; if (a.f[z] != c.f[y]) set_at(v, a.f[z], c.f[y], a.vx[k][z]); } return; }
    const int z = side_on(c, a.f[0]) >= 0 ? 0 : 1, y = side_on(c, a.f[z]); int h = -1; for (int e : ve.at(v)) if (e != a.e && e != c.e) h = e; const E3 V = m.vexpr(v); const bool f0 = m.E[h].v0 == v; const E3 u = unit(m.vexpr(f0 ? m.E[h].v1 : m.E[h].v0) - V);
    a.vx[k][z] = c.vx[l][y] = m.add_vertex(V + crossing(leaving(a, k), dir(a, k, z), a.se[z], leaving(c, l), dir(c, l, y), c.se[y])); a.vx[k][1 - z] = c.vx[l][1 - y] = m.add_vertex(V + u * (a.se[1 - z] / dot(u, dir(a, k, 1 - z)))); set(h, v, a.vx[k][1 - z]); }
  void surface(Arm &a) {
    const Sec &q = a.q; Surf<Expr> s; if (q.line) { double lo = 1e300, hi = -1e300; for (int k = 0; k < 2; k++) for (int z = 0; z < 2; z++) { const double x = dot(a.T[k][z] - a.P[0], a.t[0]); lo = std::min(lo, x); hi = std::max(hi, x); } const E3 T = contact(a, 0, 0), U = contact(a, 0, 1);
      if (ch) { a.surf = plane_through(m, T, q.t, U - T); return; } const E3 x = T - q.C, y = U - q.C; s.type = ST::Cone; s.o = q.C; s.ex = x / *r; const E3 w = y - s.ex * dot(y, s.ex); s.ey = unit(w); s.ez = cross(s.ex, s.ey); s.a = *r; s.b = Expr(0.0); s.u0 = 0; s.u1 = std::atan2(dot(val(y), val(s.ey)), dot(val(y), val(s.ex))); if (dot(val(s.ez), a.t[0]) < 0) std::swap(lo, hi), lo = -lo, hi = -hi; s.v0 = lo; s.v1 = hi; a.surf = m.add_surf(s); return; }
    const E3 &ax = a.u.ax, x = q.P - a.u.o, z0 = ax * dot(x, ax), o = a.u.o + z0; const Expr R = norm(x - z0); a.er[0] = (x - z0) / R; { const E3 y = m.vexpr(a.v[1]) - a.u.o, w = y - ax * dot(y, ax); a.er[1] = w / norm(w); } s.ex = a.er[0]; s.ey = cross(ax, s.ex); s.ez = ax; s.u0 = 0; s.u1 = a.u.an;
    if (r) { const E3 c = q.C - q.P; s.type = ST::Torus; s.o = o + ax * dot(c, ax); s.a = R + dot(c, s.ex); s.b = *r; double w[2]; const V3 C = val(q.C); for (int z = 0; z < 2; z++) { const V3 y = a.T[0][z] - C; w[z] = std::atan2(dot(y, val(ax)), dot(y, val(s.ex))); } w[1] -= 2 * PI * std::round((w[1] - w[0]) / (2 * PI)); s.v0 = std::min(w[0], w[1]); s.v1 = std::max(w[0], w[1]); }
    else { const Expr h0 = dot(q.d1, ax) * a.se[0], h1 = dot(q.d2, ax) * a.se[1], r0 = R + dot(q.d1, s.ex) * a.se[0], r1 = R + dot(q.d2, s.ex) * a.se[1]; s.type = ST::Cone; s.o = o + ax * h0; s.a = r0; s.b = (r1 - r0) / (h1 - h0); s.v0 = std::min(0.0, val(h1 - h0)); s.v1 = std::max(0.0, val(h1 - h0)); }
    a.surf = m.add_surf(s); }
  int section_arc(const Arm &a, int k) { const E3 c = centre(a, k); const int e = minor_arc(m, c, contact(a, k, 0) - c, contact(a, k, 1) - c, *r, a.vx[k][0], a.vx[k][1]); m.E[e].tags = {"blend"}; return e; }
  // the end of a fillet in the plane (o, n) across it: an ellipse, or a curve found from both surfaces if the plane is normal to the edge only now
  int plane_cut(const Arm &a, int k, const E3 &o, const E3 &normal, int g) {
    const int x = a.vx[k][0], y = a.vx[k][1]; const E3 n = unit(normal), &t = a.q.t; if (norm(cross(val(n), val(t))) < 1e-3) { const V3 c = val(a.q.C) + a.P[k] - a.P[0], u = a.P[k] + a.d[k][0] * a.s[0] - c, w = a.P[k] + a.d[k][1] * a.s[1] - c; const double R = val(*r), th = std::atan2(norm(cross(u, w)), dot(u, w)); const V3 v = unit(w - u * (dot(u, w) / (R * R))) * R; const int N = 24; Poly p{m.V[x].x}; for (int i = 1; i < N; i++) { const V3 X = c + u * std::cos(th * i / N) + v * std::sin(th * i / N); p.push_back(X - a.t[k] * (dot(X - val(o), val(n)) / dot(a.t[k], val(n)))); } p.push_back(m.V[y].x); return m.add_isect(a.surf, g, x, y, p); }
    Curve<Expr> c; c.type = CT::Ellipse; const Expr z = dot(n, t); c.o = a.q.C + t * (dot(n, o - a.q.C) / z); c.ey = unit(cross(t, n)); c.ex = cross(c.ey, n); c.b = *r; c.a = *r / (val(z) < 0 ? -z : z);
    auto angle = [&](int v) { const V3 X = m.V[v].x - val(c.o); return std::atan2(dot(X, val(c.ey)) / val(c.b), dot(X, val(c.ex)) / val(c.a)); }; const double w0 = angle(x), w1 = w0 + std::remainder(angle(y) - w0, 2 * PI); c.t0 = std::min(w0, w1); c.t1 = std::max(w0, w1); return m.add_edge(m.add_curve(c), x, y, w0, w1); }
  void close(Arm &a, int k) {                                // the edge at an end of a blend
    if (a.cap[k] >= 0) return; const int x = a.vx[k][0], y = a.vx[k][1]; Poly p{m.V[x].x, m.V[y].x};
    if (a.end[k] == End::Flat || a.end[k] == End::Oblique) { const int *g2 = a.g[k], g = m.F[g2[0]].surf; if (r && a.end[k] == End::Flat) a.cap[k] = section_arc(a, k); else if (r) { const Surf<Expr> s = m.surfs[g]; a.cap[k] = plane_cut(a, k, s.o, cross(s.ex, s.ey), g); } else a.cap[k] = m.add_isect(a.surf, g, x, y, p); if (g2[0] == g2[1]) { caps[g2[0]].push_back(a.cap[k]); return; }
      const int v = a.v[k], e0 = m.add_line(v, x), e1 = m.add_line(v, y); caps[g2[0]].push_back(e0); caps[g2[1]].push_back(e1); made.push_back({oriented(g, {{e0, false}, {a.cap[k], m.E[a.cap[k]].v0 != x}, {e1, true}}, a.P[k], outward(g2[0], a.P[k]), nullptr), a.f[0]}); return; }
    Arm &c = A[a.mate[k]]; int l = 0; for (int i = 0; i < 2; i++) if ((c.vx[i][0] == x && c.vx[i][1] == y) || (c.vx[i][0] == y && c.vx[i][1] == x)) l = i;
    if (a.end[k] == End::Smooth) a.cap[k] = r ? section_arc(a, k) : m.add_line(x, y); else if (r) { const E3 V = m.vexpr(a.v[k]); a.cap[k] = plane_cut(a, k, V, cross(m.vexpr(x) - V, m.vexpr(y) - V), c.surf); } else a.cap[k] = m.add_isect(a.surf, c.surf, x, y, p); c.cap[l] = a.cap[k]; }
  FaceUse oriented(int s, std::vector<HE> l, const V3 &X, const V3 &n, const char *tag) { const int f = m.add_face(s, {l}, tag ? std::vector<std::string>{tag} : std::vector<std::string>{}); const auto &S = m.ev().surf(s); const V2 c = project(S, X); return {f, dot(S.normal(c.u, c.v), n) > 0 ? 1 : -1}; }
  void corner(Corner &c) {                                   // vertices and arcs of a corner of three; its face is made with the others
    const int sg = A[c.arm[0]].sign; int w[3]; E3 X[3], o; if (r) { const E3 V = m.vexpr(c.v); E3 n[3]; for (int i = 0; i < 3; i++) { const Surf<Expr> &s = m.surfs[m.F[c.face[i]].surf]; n[i] = unit(cross(s.ex, s.ey)) * Expr(double(use.at(c.face[i]).sign)); } o = V - (cross(n[1], n[2]) + cross(n[2], n[0]) + cross(n[0], n[1])) * (*r * Expr(double(sg)) / dot(n[0], cross(n[1], n[2]))); for (int i = 0; i < 3; i++) X[i] = o + n[i] * (*r * Expr(double(sg))); }
    else for (int i = 0; i < 3; i++) { const int j = (i + 1) % 3, l = (i + 2) % 3; const Arm &x = A[c.arm[j]], &y = A[c.arm[l]]; const int zx = side_on(x, c.face[i]), zy = side_on(y, c.face[i]); X[i] = m.vexpr(c.v) + crossing(leaving(x, c.end[j]), dir(x, 0, zx), x.se[zx], leaving(y, c.end[l]), dir(y, 0, zy), y.se[zy]); }
    for (int i = 0; i < 3; i++) w[i] = m.add_vertex(X[i]); int s; const V3 out = (m.V[c.v].x - val(X[0])) * double(sg); if (r) { Surf<Expr> q; q.type = ST::Sphere; q.o = o; q.a = *r; q.ez = unit(m.vexpr(c.v) - o); const E3 x = X[0] - o, y = x - q.ez * dot(x, q.ez); q.ex = unit(y); q.ey = cross(q.ez, q.ex); q.u0 = q.v0 = -1; s = m.add_surf(q); } else s = plane_through(m, X[0], X[1] - X[0], X[2] - X[0]);
    std::vector<HE> l; for (int i = 0; i < 3; i++) { Arm &a = A[c.arm[i]]; const int j = (i + 1) % 3, k = (i + 2) % 3, e = c.end[i]; a.vx[e][side_on(a, c.face[j])] = w[j]; a.vx[e][side_on(a, c.face[k])] = w[k]; if (r) { a.cap[e] = minor_arc(m, o, X[j] - o, X[k] - o, *r, w[j], w[k]); m.E[a.cap[e]].tags = {"blend"}; } else a.cap[e] = m.add_isect(a.surf, s, w[j], w[k], {m.V[w[j]].x, m.V[w[k]].x}); l.push_back({a.cap[e], false}); }
    const V3 Y = r ? val(o) + unit(m.V[c.v].x - val(o)) * val(*r) : (val(X[0]) + val(X[1]) + val(X[2])) * (1 / 3.0); made.push_back({oriented(s, l, Y, out, r ? "fillet" : "chamfer"), c.face[0]}); }
  std::vector<std::pair<FaceUse, int>> made; std::unordered_map<int, std::array<int, 2>> along;      // blends with an old neighbour; contact curves of the edges
  void blend(Arm &a) {
    std::array<int, 2> c; for (int z = 0; z < 2; z++) { if (a.q.line) { c[z] = m.add_line(a.vx[0][z], a.vx[1][z]); continue; } const E3 &d = z ? a.q.d2 : a.q.d1, x = a.q.P - a.u.o; Curve<Expr> k; k.type = CT::Ellipse; k.o = a.u.o + a.u.ax * (dot(x, a.u.ax) + dot(d, a.u.ax) * a.se[z]); k.ex = a.er[0]; k.ey = cross(a.u.ax, k.ex); k.a = k.b = dot(x, k.ex) + dot(d, k.ex) * a.se[z]; k.t0 = 0; k.t1 = a.u.an; c[z] = m.add_edge(m.add_curve(k), a.vx[0][z], a.vx[1][z], 0, a.u.an); }
    along[a.e] = c; const V3 P = a.P[0], C = val(a.q.C), Y = r ? C + unit(P - C) * val(*r) : (P * 2 + a.d[0][0] * a.s[0] + a.d[0][1] * a.s[1]) * 0.5;
    made.push_back({oriented(a.surf, {{c[0], false}, {a.cap[1], m.E[a.cap[1]].v0 != a.vx[1][0]}, {c[1], true}, {a.cap[0], m.E[a.cap[0]].v0 == a.vx[0][0]}}, Y, (P - Y) * double(a.sign), r ? "fillet" : "chamfer"), a.f[0]}); }
  int shorter(int e) {
    auto it = ends.find(e); if (it == ends.end()) return e; auto r0 = redo.find(e); if (r0 != redo.end()) return r0->second; const Edge E = m.E[e]; const Shorter &c = cut.at(e); const int v0 = it->second[0], v1 = it->second[1]; int id;
    if (E.curve >= 0) id = m.add_edge(E.curve, v0, v1, E.t0 + (E.t1 - E.t0) * c.f[0], E.t0 + (E.t1 - E.t0) * c.f[1]); else { Poly p = rest_of(e); p.front() = m.V[v0].x; p.back() = m.V[v1].x; if (p.size() == 2 && E.sag > 0) p.insert(p.begin() + 1, m.epoint(e, 0.5 * (c.f[0] + c.f[1]))); id = m.add_isect(E.s1, E.s2, v0, v1, p); }
    m.E[id].tags = E.tags; return redo[e] = id; }
  int changed(int f) {
    std::vector<std::vector<HE>> L2; auto from = [&](const HE &h) { return h.rev ? m.E[h.e].v1 : m.E[h.e].v0; }; auto to = [&](const HE &h) { return h.rev ? m.E[h.e].v0 : m.E[h.e].v1; };
    for (auto &l : std::vector<std::vector<HE>>(m.F[f].loops)) { std::vector<HE> t, z; for (auto &h : l) { auto it = along.find(h.e); t.push_back({it != along.end() ? it->second[side_on(A[arm_of.at(h.e)], f)] : shorter(h.e), h.rev}); }
      for (size_t i = 0; i < t.size(); i++) { z.push_back(t[i]); const int x = to(t[i]), y = from(t[(i + 1) % t.size()]); if (x == y) continue; bool ok = false; for (int e : caps[f]) if (!ok && ((m.E[e].v0 == x && m.E[e].v1 == y) || (m.E[e].v0 == y && m.E[e].v1 == x))) z.push_back({e, m.E[e].v0 != x}), ok = true; if (!ok) throw std::logic_error("blend in place: open outline"); }
      L2.push_back(z); }
    Face n; n.surf = m.F[f].surf; n.tags = m.F[f].tags; n.loops = L2; m.F.push_back(n); return (int)m.F.size() - 1; }
  Body build(std::map<int, int> &map) {
    std::vector<int> on; for (size_t i = 0; i < A.size(); i++) if (good((int)i)) on.push_back((int)i); for (int i : on) A[i].surf = -1, surface(A[i]); for (int i : on) for (int k = 0; k < 2; k++) vertices(A[i], k); for (auto &c : C) if (good(c.arm[0])) corner(c); for (int i : on) for (int k = 0; k < 2; k++) close(A[i], k); for (int i : on) blend(A[i]);
    std::unordered_set<int> touched; for (int i : on) { for (int f : A[i].f) touched.insert(f); for (int k = 0; k < 2; k++) for (int g : A[i].g[k]) if (g >= 0) touched.insert(g); } for (auto &q : ends) for (auto &w : at.at(q.first)) touched.insert(w.first.f);
    std::vector<int> t(touched.begin(), touched.end()); std::sort(t.begin(), t.end()); for (int f : t) map[f] = changed(f);
    Body R = b; std::vector<std::vector<FaceUse> *> sh; for (auto &s : R.solids) for (auto &x : s.shells) { sh.push_back(&x); for (auto &u : x) { auto it = map.find(u.f); if (it != map.end()) u.f = it->second; } } for (auto &q : made) sh[shell.at(q.second)]->push_back(q.first); return R; }
};

// a contact curve of a blend: a line, or a circle about the axis of the edge
struct Contact { int arm, z; const Arm *a; V3 o, ax, x; BBox box;
  Contact(int i, int z_, const Arm &A) : arm(i), z(z_), a(&A), x(A.T[0][z_]) { if (!A.q.line) { ax = val(A.u.ax); o = val(A.u.o); o = o + ax * dot(x - o, ax); } for (int k = 0; k <= 32; k++) box.add(at(k / 32.0)); }
  V3 at(double w) const { if (a->q.line) return x + (a->T[1][z] - x) * w; const V3 p = x - o; return o + p * std::cos(w * a->u.an) + cross(ax, p) * std::sin(w * a->u.an); }
  double nearest(const V3 &X) const { double w; if (a->q.line) { const V3 d = a->T[1][z] - x; w = dot(X - x, d) / dot(d, d); } else { w = std::atan2(dot(X - o, cross(ax, x - o)), dot(X - o, x - o)); if (w < 0.5 * a->u.an - PI) w += 2 * PI; w /= a->u.an; } return std::min(1.0, std::max(0.0, w)); }
  V3 into(double w) const { const V3 &d = a->d[0][z]; if (a->q.line) return d; const V3 e = unit(x - o), y = at(w) - o; const double h = dot(d, ax); return unit(y) * dot(d, e) + ax * h; }      // direction in the face, away from the edge
  E3 point(Local &L, double w) const { if (a->q.line) { const E3 X = L.contact(*a, 0, z); return X + (L.contact(*a, 1, z) - X) * Expr(w); } const E3 &c = a->u.ax, p = a->q.P - a->u.o, p0 = c * dot(p, c); const E3 e = unit(p - p0), &d = z ? a->q.d2 : a->q.d1; const Expr R = dot(p, e) + dot(d, e) * a->se[z];
    return a->u.o + p0 + c * (dot(d, c) * a->se[z]) + e * (R * Expr(std::cos(w * a->u.an))) + cross(c, e) * (R * Expr(std::sin(w * a->u.an))); } };
}  // namespace

// A contact curve that touches one of another edge on their common face, or an edge of the face, so that nothing is left of the face there: the parameters that
// move them apart. The surfaces are tangent there, so the velocities of the result do not show it.
std::vector<Degenerate> touching(Model &m, const Body &b, const std::vector<int> &edges, const Expr *r, const ChamferSize *c) {
  Local w(m, b, r, c); std::vector<Degenerate> R; for (int e : smooth_chain(m, b, edges, true)) if (w.at.count(e)) w.read(e); std::vector<Contact> K; std::vector<BBox> box; for (size_t i = 0; i < w.A.size(); i++) if (w.A[i].f[0] >= 0) for (int z = 0; z < 2; z++) { K.emplace_back((int)i, z, w.A[i]); box.push_back(K.back().box); box.back().grow(1e-7 * w.L); }
  struct Touch { E3 d; V3 n, at; int e; double t; }; std::vector<Touch> T; const double tol = 1e-7 * w.L; auto place = [&](auto gap) {     const int N = 32; double g[N + 1], lo = 1e300; for (int k = 0; k <= N; k++) g[k] = gap(double(k) / N), lo = std::min(lo, g[k]); int a = -1, z = 0; for (int k = 0; k <= N; k++) if (g[k] <= lo + tol) { if (a < 0) a = k; z = k; } double t = 0.5 * (a + z) / N; if (a == z) { double p = std::max(0, a - 1) / double(N), q = std::min(N, a + 1) / double(N); for (int k = 0; k < 60; k++) { const double u = p + (q - p) / 3, v = q - (q - p) / 3; (gap(u) < gap(v) ? q : p) = gap(u) < gap(v) ? v : u; } t = 0.5 * (p + q); } return gap(t) > tol ? -1 : t; };
  const BoxTree tree(box); tree.pairs([&](int i, int j) { const Contact &x = K[i], &y = K[j]; if (x.arm == y.arm || x.a->f[x.z] != y.a->f[y.z]) return; const double t = place([&](double u) { const V3 X = x.at(u); return norm(X - y.at(y.nearest(X))); }); if (t < 0) return; const V3 X = x.at(t), n = x.into(t); const double s = y.nearest(X); if (dot(n, y.into(s)) > -1 + 1e-6) return;      // they cross at a corner, or lie one behind the other along a chain
    T.push_back({x.point(w, t) - y.point(w, s), n, X, -1, 0}); });
  for (auto &q : w.at) { if (w.arm_of.count(q.first)) continue; BBox B = m.E[q.first].box; B.grow(m.E[q.first].sag + tol); for (int i : tree.hits(B)) { const Contact &x = K[i]; if (!w.has(q.first, x.a->f[x.z])) continue; double s; const double t = place([&](double u) { return m.eproject(q.first, x.at(u), s); }); if (t < 0) continue; const V3 X = x.at(t), n = x.into(t); m.eproject(q.first, X, s); if (std::fabs(dot(unit(m.etangent(q.first, s)), n)) > 1e-3) continue; T.push_back({x.point(w, t), n, X, q.first, s}); } }
  if (T.empty()) return R; const auto p0 = m.pvals(); const int np = (int)p0.size(); for (int k0 = 0; k0 < np; k0 += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, k0 + NP); for (int k = k0; k < e; k++) pv[k].d[k - k0] = 1; Eval<D8> E(m, pv, &m.ev()); ExprEval<D8> f{&E.x};
    for (int k = k0; k < e; k++) { double worst = 0; V3 X; for (auto &q : T) { Vec3<D8> d = f(q.d); if (q.e >= 0) d = d - E.edge(q.e, q.t); const double v = std::fabs(d.x.d[k - k0] * q.n.x + d.y.d[k - k0] * q.n.y + d.z.d[k - k0] * q.n.z); if (v > worst) worst = v, X = q.at; } if (worst > 1e-6) R.push_back({k, worst, X}); } }
  return R; }

InPlace blend_in_place(Model &m, const Body &b, const std::vector<int> &edges, const Expr *r, const ChamferSize *c) {
  InPlace R; R.b = b; R.rest = edges; if (!b.faces.empty() || !b.edges.empty() || !b.verts.empty()) return R; Local w(m, b, r, c); for (int e : edges) if (!w.at.count(e)) return R; for (int e : edges) w.read(e); const int n = (int)w.A.size(); w.par.resize(n); for (int i = 0; i < n; i++) w.par[i] = i;
  std::map<int, std::vector<std::pair<int, int>>> at; for (int i = 0; i < n; i++) for (int k = 0; k < 2; k++) at[w.A[i].v[k]].push_back({i, k}); std::vector<int> bad; for (auto &q : at) { for (auto &x : q.second) w.join(q.second[0].first, x.first); if (!w.classify(q.first, q.second)) bad.push_back(q.second[0].first); }
  w.ask(); for (int i = 0; i < n; i++) if (!w.A[i].ok) bad.push_back(i); for (int i = 0; i < n; i++) w.A[i].ok = true; for (int i : bad) w.fail(i);      // from now on the root of a group carries its state
  bool any = false; for (int i = 0; i < n; i++) any = any || w.good(i); if (!any) return R; w.free_space(); R.rest.clear(); any = false; for (int i = 0; i < n; i++) { if (w.good(i)) any = true; else R.rest.push_back(edges[i]); } if (any) R.b = w.build(R.face); return R; }
}  // namespace sc
