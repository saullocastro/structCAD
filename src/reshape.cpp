// Changes of single faces of a solid or sheet: moving a group of them, and removing a group, whose neighbours are continued until they meet.
// Corners and edges are solved again on the surfaces, so they follow all parameters.
#include <functional>
#include <pybind11/stl.h>
#include "build.hpp"
#include "distance.hpp"
#include "pyconv.hpp"
#include "settle.hpp"
namespace py = pybind11;
namespace sc {
std::vector<std::unique_ptr<Eval<double>>> varied(Model &m, double L);
namespace {
std::string place(const V3 &x) { char s[90]; std::snprintf(s, sizeof s, "(%.5g, %.5g, %.5g)", x.x, x.y, x.z); return s; }
struct Reshape {
  Model &m; const Body &b; const double L; const std::string op; std::map<int, int> sign; std::map<int, std::vector<int>> ef; std::map<int, std::set<int>> vf, ve; std::vector<std::unique_ptr<Eval<double>>> near;
  Reshape(Model &m_, const Body &b_, const std::string &o) : m(m_), b(b_), L(m_.bbox(b_).diag()), op(o) {
    auto face = [&](int f, int s) { if (sign.count(f)) fail("face " + std::to_string(f) + " belongs to two solids: change the parts before fragment()"); sign[f] = s; for (auto &l : m.F[f].loops) for (auto &h : l) { ef[h.e].push_back(f); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) vf[v].insert(f), ve[v].insert(h.e); } };
    for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) face(u.f, u.sign); for (int f : b.faces) face(f, 1); }
  [[noreturn]] void fail(const std::string &s) const { throw std::invalid_argument(op + ": " + s); }
  static std::string nr(int f) { return "face " + std::to_string(f); }
  int other(int e, int f) const { const auto &q = ef.at(e); return q.size() != 2 ? -1 : q[0] == f ? q[1] : q[0]; }
  V3 outward(int f, const V3 &X) const { const auto &s = m.ev().surf(m.F[f].surf); const V2 c = project(s, X); return s.normal(c.u, c.v) * double(sign.at(f)); }
  bool smooth(int e) const { const auto &f = ef.at(e); if (f.size() != 2) return false; for (double t : {0.27, 0.64}) { const V3 X = m.epoint(e, t), a = outward(f[0], X), c = outward(f[1], X); if (norm(cross(a, c)) > 1e-5 || dot(a, c) < 0) return false; } return true; }

  int corner(const std::set<int> &sf, const V3 &start, double reach, int e = -1) {      // common point of three or more surfaces, or of the edge e too if they are not enough; -1 if there is none in reach
    int rank = 0; std::vector<int> cv; V3 x = settle(m, start, sf, cv, L, rank); if (rank < 3 && e >= 0 && m.E[e].curve >= 0) cv = {m.E[e].curve}, x = settle(m, start, sf, cv, L, rank); if (rank < 3 || !(norm(x - start) < reach)) return -1; for (int s : sf) if (!(std::fabs(sdist(m.ev().surf(s), x)) < 1e-9 * L)) return -1; Vertex v; v.x = x; v.surfs.assign(sf.begin(), sf.end()); v.curves = cv; for (int c : cv) { const auto &C = m.ev().curve(c); if (!(norm(C.eval<double>(project(C, x)) - x) < 1e-9 * L)) return -1; } m.V.push_back(v); return (int)m.V.size() - 1; }
  int meet(int s1, int s2, int v0, int v1, const std::vector<V3> &guide) { std::vector<V3> p{m.V[v0].x}; int rank; for (auto &x : guide) { const V3 y = settle(m, x, {s1, s2}, {}, L, rank); if (rank < 2 || !(std::fabs(sdist(m.ev().surf(s1), y)) + std::fabs(sdist(m.ev().surf(s2), y)) < 1e-9 * L)) return -1; if (norm(y - p.back()) > 1e-9 * L && norm(y - m.V[v1].x) > 1e-9 * L) p.push_back(y); } p.push_back(m.V[v1].x); if (p.size() == 2 && !(norm(p[0] - p[1]) > 1e-9 * L)) return -1; return m.add_isect(s1, s2, v0, v1, p); }
  // the edge e between other ends on the same curve, shorter or longer
  int stretch(int e, int v0, int v1) {
    const Edge q = m.E[e]; if (v0 == q.v0 && v1 == q.v1) return e; const V3 A = m.V[v0].x, B = m.V[v1].x; int r = -1;
    if (q.curve >= 0) { const auto &C = m.ev().curve(q.curve); double t0 = q.t0, t1 = q.t1; if (v0 != q.v0) t0 = project(C, A, &t0); if (v1 != q.v1) t1 = project(C, B, &t1); if (norm(C.eval<double>(t0) - A) + norm(C.eval<double>(t1) - B) > 1e-8 * L || (t1 - t0) * (q.t1 - q.t0) <= 0) return -1; r = m.add_edge(q.curve, v0, v1, t0, t1); }
    else { double f0 = 0, f1 = 1; const double d0 = m.eproject(e, A, f0), d1 = m.eproject(e, B, f1); if (!(f1 > f0)) return -1; std::vector<V3> p; if (d0 > 1e-8 * L) for (double z : {0.3, 0.7}) p.push_back(A + (m.epoint(e, 0) - A) * z); for (int k = d0 > 1e-8 * L ? 0 : 1; k <= (d1 > 1e-8 * L ? 8 : 7); k++) p.push_back(m.epoint(e, f0 + (f1 - f0) * k / 8)); if (d1 > 1e-8 * L) for (double z : {0.3, 0.7}) p.push_back(m.epoint(e, 1) + (B - m.epoint(e, 1)) * z); r = meet(q.s1, q.s2, v0, v1, p); }
    if (r >= 0) m.E[r].tags = q.tags; return r; }
  // the body with other faces; -1: gone
  Body with(const std::map<int, int> &nf) const { auto to = [&](int f) { auto i = nf.find(f); return i == nf.end() ? f : i->second; }; Body r = b; for (auto &s : r.solids) for (auto &sh : s.shells) { std::vector<FaceUse> q; for (auto &u : sh) if (to(u.f) >= 0) q.push_back({to(u.f), u.sign}); sh.swap(q); } std::vector<int> q; for (int f : b.faces) if (to(f) >= 0) q.push_back(to(f)); r.faces.swap(q); return r; }

  // ---------------------------------------------------------------- moving
  // Does the surface of f go into itself when it moves along n, for all parameters?
  std::map<int, bool> inv; bool slides(int f, const E3 &n) { auto it = inv.find(f); if (it != inv.end()) return it->second; if (near.empty()) near = varied(m, L); bool r = true; auto test = [&](Eval<double> &E) { E.grow(); ExprEval<double> q{&E.x}; const V3 d = q(n); const auto &S = E.surf(m.F[f].surf); for (auto &l : m.F[f].loops) for (auto &h : l) for (double t : {0.1, 0.6}) for (double z : {-0.02, 0.03}) if (!(std::fabs(sdist(S, E.edge(h.e, t) + d * (z * L))) < 2e-9 * L)) return false; return true; };
    r = test(m.ev()); for (auto &E : near) r = r && test(*E); return inv[f] = r; }
  Body move(std::set<int> G, const E3 &n, const Expr &dist, std::vector<int> &all) {
    for (int f : G) if (!sign.count(f)) fail(nr(f) + " does not belong to the shape");
    // blends that continue the moved faces go with them, unless they only become longer or shorter
    for (std::vector<int> q(G.begin(), G.end()); !q.empty();) { const int f = q.back(); q.pop_back(); for (auto &l : m.F[f].loops) for (auto &h : l) { const int g = other(h.e, f); if (g < 0 || G.count(g) || slides(g, n) || !smooth(h.e)) continue; if (m.surfs[m.F[g].surf].type == ST::Plane) fail(nr(g) + " continues " + nr(f) + " smoothly at " + place(m.epoint(h.e, 0.5)) + " and would have to move too"); G.insert(g); q.push_back(g); } }
    all.assign(G.begin(), G.end()); Body o; o.faces = all; std::map<int, int> te, tv, nv, ne, nf; { std::set<int> es; for (int f : all) for (auto &l : m.F[f].loops) for (auto &h : l) es.insert(h.e); o.edges.assign(es.begin(), es.end()); std::set<int> vs; for (int e : es) vs.insert(m.E[e].v0), vs.insert(m.E[e].v1); o.verts.assign(vs.begin(), vs.end()); }
    const E3 d = n * dist; const Body T = mk_transform(m, o, xf_translate(d)); std::map<int, int> sf; for (size_t i = 0; i < o.edges.size(); i++) te[o.edges[i]] = T.edges[i]; for (size_t i = 0; i < o.verts.size(); i++) tv[o.verts[i]] = T.verts[i]; for (auto &q : sign) sf[q.first] = m.F[q.first].surf; for (size_t i = 0; i < all.size(); i++) sf[all[i]] = m.F[T.faces[i]].surf; const V3 D = val(d);
    for (auto &q : tv) { const int v = q.first; bool rigid = true; std::set<int> on; for (int f : vf[v]) { on.insert(sf[f]); if (!G.count(f) && !slides(f, n)) rigid = false; } nv[v] = rigid ? q.second : corner(on, m.V[v].x + D, 1e3 * L); if (nv[v] < 0) nv[v] = corner(on, m.V[v].x, 1e3 * L); if (nv[v] < 0) fail("the faces around the corner at " + place(m.V[v].x) + " have no common point after the move"); }
    auto now = [&](int v) { auto i = nv.find(v); return i == nv.end() ? v : i->second; };
    for (auto &q : ef) { const int e = q.first; const Edge E = m.E[e]; const int v0 = now(E.v0), v1 = now(E.v1); int g = -1, r = -1; for (int f : q.second) if (G.count(f)) g = f; if (g < 0) { r = stretch(e, v0, v1); }
      else { bool rigid = true; int s2 = -1; for (int f : q.second) if (f != g) { if (!G.count(f) && !slides(f, n)) rigid = false; s2 = sf[f]; } if (rigid) r = stretch(te[e], v0, v1); else { std::vector<V3> p; const V3 a = m.V[v0].x - m.V[E.v0].x, c = m.V[v1].x - m.V[E.v1].x; for (int k = 1; k < 8; k++) p.push_back(m.epoint(e, k / 8.) + a * (1 - k / 8.) + c * (k / 8.)); r = meet(sf[g], s2, v0, v1, p); if (r >= 0) m.E[r].tags = E.tags; } }
      if (r < 0 || dot(m.etangent(r, 0.5), m.etangent(e, 0.5)) <= 0) fail("the edge at " + place(m.epoint(e, 0.5)) + " would vanish or turn round: the change is too large for these faces"); if (r != e) ne[e] = r; }
    for (auto &q : sign) { const Face F = m.F[q.first]; bool ch = sf[q.first] != F.surf; auto lo = F.loops; for (auto &l : lo) for (auto &h : l) { auto i = ne.find(h.e); if (i != ne.end()) h.e = i->second, ch = true; } if (!ch) continue; const int f = nf[q.first] = m.add_face(sf[q.first], lo, F.tags); try { m.facets(f); } catch (const std::runtime_error &) { fail("the outline of " + nr(q.first) + " would cross itself: the change is too large"); } }
    return with(nf); }

  // ---------------------------------------------------------------- removing
  struct Run { int f, loop, at, n, a, z; };                 // edges at..at+n-1 of a loop lie on the hole; a, z: its ends in the direction of the outside, seen from outside the solid
  int start(const HE &h) const { return h.rev ? m.E[h.e].v1 : m.E[h.e].v0; } int stop(const HE &h) const { return h.rev ? m.E[h.e].v0 : m.E[h.e].v1; }
  double area(int f) const { double A = 0; const Facets &q = m.facets(f); for (auto &t : q.t) A += 0.5 * norm(cross(q.x[t[1]] - q.x[t[0]], q.x[t[2]] - q.x[t[0]])); return A; }
  bool hole(int f, const std::set<int> &loops) { std::vector<std::vector<HE>> lo; for (size_t i = 0; i < m.F[f].loops.size(); i++) if (!loops.count((int)i)) lo.push_back(m.F[f].loops[i]); if (lo.empty()) return false; const int g = m.add_face(m.F[f].surf, lo, m.F[f].tags); try { return area(g) > area(f); } catch (const std::runtime_error &) { return false; } }
  // C: connected faces; fresh: new edges; oe: edges with new ends
  Body remove(const std::set<int> &C, std::vector<int> &fresh, std::map<int, int> &oe) {
    for (int f : C) if (!sign.count(f)) fail(nr(f) + " does not belong to the shape"); if (C.size() == sign.size()) fail("nothing would be left");
    try { return remove(C, fresh, oe, false); } catch (const std::exception &) {      // a ring in a face is the mouth of a hole, or the foot of a boss whose sides go on to this face
      const auto why = std::current_exception(); 
      fresh.clear(); oe.clear(); try { return remove(C, fresh, oe, true); } catch (const std::exception &) {}
      fresh.clear(); oe.clear(); try { return net(C, fresh, oe); } catch (const std::exception &) { std::rethrow_exception(why); } } }
  Body remove(const std::set<int> &C, std::vector<int> &fresh, std::map<int, int> &oe, bool foot) {
    std::map<int, std::vector<Run>> runs; std::map<int, std::set<int>> rings; V3 mid; BBox box; int cnt = 0; const std::string where = [&] { for (int f : C) for (auto &l : m.F[f].loops) for (auto &h : l) { box.add(m.E[h.e].box); mid += m.epoint(h.e, 0.5); cnt++; } return place(mid * (1.0 / cnt)); }(); mid = mid * (1.0 / cnt);
    std::set<int> nb; for (int f : C) for (auto &l : m.F[f].loops) for (auto &h : l) { if (ef[h.e].size() != 2) fail("the faces around " + where + " end at a free edge"); const int g = other(h.e, f); if (!C.count(g)) nb.insert(g); }
    for (int f : nb) for (size_t i = 0; i < m.F[f].loops.size(); i++) { const auto &l = m.F[f].loops[i]; const int n = (int)l.size(); std::vector<char> on(n); int k = 0; for (int j = 0; j < n; j++) k += on[j] = C.count(other(l[j].e, f)) > 0; if (!k) continue; if (k == n) { rings[f].insert((int)i); continue; }
        for (int j = 0; j < n; j++) if (on[j] && !on[(j + n - 1) % n]) { Run r{f, (int)i, j, 0, start(l[j]), 0}; while (on[(j + r.n) % n]) r.n++; r.z = stop(l[(j + r.n - 1) % n]); if (sign[f] < 0) std::swap(r.a, r.z); runs[r.a].push_back(r); } }
    std::map<int, int> nf; std::map<int, std::map<std::pair<int, int>, std::vector<HE>>> put;      // put: what replaces a run
    std::map<int, std::set<int>> drop; bool holes = true; int lid = -1;      // lid: face enclosed by the ring of the others
     for (auto &q : rings) holes = holes && hole(q.first, q.second); holes = holes && !(foot && runs.size() > 1); if (holes) drop = rings;
    else if (runs.empty() && rings.size() == 2 && rings.begin()->second.size() == 1 && rings.rbegin()->second.size() == 1) {      // a band between two faces: they meet in a closed edge
      const int f = rings.begin()->first, g = rings.rbegin()->first, sa = m.F[f].surf, sb = m.F[g].surf; const auto &l = m.F[f].loops[*rings.begin()->second.begin()]; std::vector<V3> p; for (auto &h : l) for (int k = 0; k < 8; k++) p.push_back(m.epoint(h.e, h.rev ? 1 - k / 8. : k / 8.)); const int n = (int)p.size(); int rank, v[2], e[2];
      for (auto &x : p) { x = settle(m, x, {sa, sb}, {}, L, rank); if (rank < 2 || !(std::fabs(sdist(m.ev().surf(sa), x)) + std::fabs(sdist(m.ev().surf(sb), x)) < 1e-9 * L)) fail(nr(f) + " and " + nr(g) + " do not meet beside " + where); }
      for (int k = 0; k < 2; k++) { const int i = k * n / 2; const V3 z = unit(p[(i + 1) % n] - p[(i + n - 1) % n]), x = unit(cross(z, std::fabs(z.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), y = cross(z, x); auto c = [](const V3 &a) { return E3(Expr(a.x), Expr(a.y), Expr(a.z)); }; Surf<Expr> s; s.type = ST::Plane; s.o = c(p[i]); s.ex = c(x); s.ey = c(y); Vertex w; w.x = p[i]; w.surfs = {sa, sb, m.add_surf(s)}; m.V.push_back(w); v[k] = (int)m.V.size() - 1; }      // any place on the edge will do for its ends
      for (int k = 0; k < 2; k++) { std::vector<V3> q; for (int i = 0; i <= n / 2; i++) q.push_back(p[(k * (n / 2) + i) % n]); e[k] = m.add_isect(sa, sb, v[k], v[1 - k], q); fresh.push_back(e[k]); }
      const auto &w = m.F[g].loops[*rings.rbegin()->second.begin()]; double best = 1e300; bool same = false; const V3 X = m.epoint(e[0], 0.5), t = m.etangent(e[0], 0.5); for (auto &h : w) { double z; const double d = m.eproject(h.e, X, z); if (d < best) best = d, same = (dot(m.etangent(h.e, z), t) > 0) != h.rev; }
      put[f][{*rings.begin()->second.begin(), 0}] = {{e[0], false}, {e[1], false}}; put[g][{*rings.rbegin()->second.begin(), 0}] = same ? std::vector<HE>{{e[0], false}, {e[1], false}} : std::vector<HE>{{e[1], true}, {e[0], true}}; }
    else if (runs.size() > 1 && rings.size() == 1 && rings.begin()->second.size() == 1) lid = rings.begin()->first;
    else fail("the faces around " + where + " are neither a hole nor a blend, or their neighbours have other faces to end at: select these too");
    if (!runs.empty()) { std::vector<Run> R; int at = runs.begin()->first; for (size_t k = 0; k <= runs.size(); k++) { auto i = runs.find(at); if (i == runs.end() || i->second.size() != 1) fail("the outline of the faces around " + where + " touches itself"); if (k && at == R[0].a) break; R.push_back(i->second[0]); at = R.back().z; } if (R.size() != runs.size()) fail("the faces around " + where + " leave two openings: it is not clear how their neighbours end");
      const int k = (int)R.size(); if (k > 8 && lid < 0) fail("the faces around " + where + " have " + std::to_string(k) + " neighbours, more than 8"); auto S = [&](int i) { return m.F[R[i].f].surf; }; std::vector<int> out(k, -1);      // edge that ends at the start of run i, between the faces i - 1 and i
      for (int i = 0; i < k; i++) { for (int e : ve[R[i].a]) { bool on = false; for (int f : ef[e]) on = on || C.count(f); if (on) continue; const int g = R[(i + k - 1) % k].f; if (out[i] >= 0 || ef[e].size() != 2 || other(e, g) != R[i].f) fail("more than two other faces meet at " + place(m.V[R[i].a].x)); out[i] = e; } if (out[i] < 0) fail(nr(R[i].f) + " ends at " + place(m.V[R[i].a].x) + " without an edge"); if (k > 2 && lid < 0 && smooth(out[i])) fail(nr(R[i].f) + " and " + nr(other(out[i], R[i].f)) + " continue each other smoothly at " + place(m.V[R[i].a].x) + ": remove one of them too"); }
      typedef std::array<int, 3> Tri; std::vector<std::vector<Tri>> ways; std::function<std::vector<std::vector<Tri>>(int, int)> cut = [&](int i, int j) { std::vector<std::vector<Tri>> r; if (j - i < 2) return std::vector<std::vector<Tri>>(1); for (int c = i + 1; c < j; c++) for (auto &x : cut(i, c)) for (auto &y : cut(c, j)) { auto z = x; z.insert(z.end(), y.begin(), y.end()); z.push_back({i, c, j}); r.push_back(z); } return r; };
      // The neighbours are the corners of a polygon. Its divisions into triangles are the ways to continue them: a triangle is a corner of three faces, a diagonal an edge.
      if (lid >= 0) {} else if (k > 2) ways = cut(0, k - 1); else ways.resize(1); std::map<Tri, int> at3; auto X = [&](const Tri &t) { auto i = at3.find(t); if (i != at3.end()) return i->second; const std::set<int> s{S(t[0]), S(t[1]), S(t[2])}; int v = -1; if (s.size() == 3) { v = corner(s, mid, 5 * box.diag()); for (int i = 0; v < 0 && i < k; i++) v = corner(s, m.V[R[i].a].x, 5 * box.diag()); } return at3[t] = v; };
      std::vector<std::pair<double, size_t>> order; bool done = false;
      if (lid >= 0) { const int li = *rings.begin()->second.begin(), sl = m.F[lid].surf; std::vector<int> v(k), e(k); for (int i = 0; i < k; i++) { v[i] = corner({sl, S((i + k - 1) % k), S(i)}, m.V[R[i].a].x, 3 * box.diag(), out[i]); if (v[i] < 0) fail("the faces around " + nr(lid) + " do not meet it beside " + place(m.V[R[i].a].x)); }
        for (int i = 0; i < k; i++) { const auto &l = m.F[R[i].f].loops[R[i].loop]; const V3 a = m.V[v[i]].x - m.V[R[i].a].x, z = m.V[v[(i + 1) % k]].x - m.V[R[i].z].x; std::vector<V3> p; for (int j = 0; j < R[i].n; j++) { const HE &h = l[(R[i].at + j) % l.size()]; for (int q = 0; q < 6; q++) p.push_back(m.epoint(h.e, h.rev ? 1 - (q + .5) / 6 : (q + .5) / 6)); } if (sign[R[i].f] < 0) std::reverse(p.begin(), p.end()); for (size_t j = 0; j < p.size(); j++) { const double t = (j + .5) / p.size(); p[j] = p[j] + a * (1 - t) + z * t; }
          e[i] = meet(sl, S(i), v[i], v[(i + 1) % k], p); if (e[i] < 0) fail(nr(lid) + " and " + nr(R[i].f) + " do not meet beside " + where); fresh.push_back(e[i]); put[R[i].f][{R[i].loop, R[i].at}] = {{e[i], sign[R[i].f] < 0}}; put[lid][{li, 0}].push_back({e[i], sign[lid] > 0});
          auto &q = oe[out[i]]; const int old = q ? q : out[i]; const Edge E = m.E[old]; const bool first = E.v0 == R[i].a; q = stretch(old, first ? v[i] : E.v0, first ? E.v1 : v[i]); if (q < 0 || dot(m.etangent(q, 0.5), m.etangent(out[i], 0.5)) <= 0) fail("the edge at " + place(m.epoint(out[i], 0.5)) + " cannot be continued"); }
        if (sign[lid] > 0) std::reverse(put[lid][{li, 0}].begin(), put[lid][{li, 0}].end()); try { nf = faces(C, drop, put, oe, R); done = true; } catch (const std::runtime_error &) {} }
      for (size_t w = 0; w < ways.size(); w++) { double c = 0; bool ok = true; for (auto &t : ways[w]) { const int v = X(t); if (v < 0) { ok = false; break; } for (int i : t) c += norm(m.V[v].x - m.V[R[i].a].x); } if (ok) order.push_back({c, w}); } std::sort(order.begin(), order.end());
      for (auto &o : order) { const auto &w = ways[o.second]; auto side = [&](int i, int j) { std::vector<int> r; for (auto &t : w) if (std::count(t.begin(), t.end(), i) && std::count(t.begin(), t.end(), j)) r.push_back(X(t)); return r; }; std::map<std::pair<int, int>, int> ed; bool ok = true; oe.clear();
          if (k == 2) { std::vector<V3> p; const auto &l = m.F[R[0].f].loops[R[0].loop]; for (int j = 0; j < R[0].n; j++) { const HE &h = l[(R[0].at + j) % l.size()]; for (int z = 0; z < 6; z++) p.push_back(m.epoint(h.e, h.rev ? 1 - (z + .5) / 6 : (z + .5) / 6)); } if (sign[R[0].f] < 0) std::reverse(p.begin(), p.end()); const int e = meet(S(0), S(1), R[0].a, R[0].z, p); if (e < 0) break; ed[{0, 1}] = e; }
          for (int i = 0; i < k && ok; i++) for (int j = i + 2; j < k && ok; j++) { if (i == 0 && j == k - 1) continue; const auto v = side(i, j); if (v.size() != 2) continue; const V3 a = m.V[v[0]].x, z = m.V[v[1]].x; if (!(norm(a - z) > 1e-7 * L)) { ok = false; break; } std::vector<V3> p; for (int q = 1; q < 8; q++) p.push_back(a + (z - a) * (q / 8.)); const int e = meet(S(i), S(j), v[0], v[1], p); if (e < 0) ok = false; else ed[{i, j}] = e; }
          for (int i = 0; i < k && ok && k > 2; i++) { const auto v = side((i + k - 1) % k, i); auto &q = oe[out[i]]; const Edge E = m.E[q ? q : out[i]]; const int e = q ? q : out[i]; q = v.size() == 1 ? stretch(e, E.v0 == R[i].a ? v[0] : E.v0, E.v0 == R[i].a ? E.v1 : v[0]) : -1; ok = q >= 0 && dot(m.etangent(q, 0.5), m.etangent(out[i], 0.5)) > 0; }
          if (!ok) continue; std::map<int, std::map<std::pair<int, int>, std::vector<HE>>> pt = put; std::map<int, int> fc;
          for (int i = 0; i < k; i++) { std::vector<HE> path; if (k == 2) { const int e = ed[{0, 1}]; path = {{e, i == 1}}; } else { int v = side((i + k - 1) % k, i)[0]; const int end = side(i, (i + 1) % k)[0]; std::set<int> used; while (v != end) { bool on = false; for (auto &d : ed) if ((d.first.first == i || d.first.second == i) && !used.count(d.second) && (m.E[d.second].v0 == v || m.E[d.second].v1 == v)) { const bool rev = m.E[d.second].v0 != v; path.push_back({d.second, rev}); used.insert(d.second); v = rev ? m.E[d.second].v0 : m.E[d.second].v1; on = true; break; } if (!on) break; } }
            if (sign[R[i].f] < 0) { std::reverse(path.begin(), path.end()); for (auto &h : path) h.rev = !h.rev; } pt[R[i].f][{R[i].loop, R[i].at}] = path; }
          try { fc = faces(C, drop, pt, oe, R); } catch (const std::runtime_error &) { continue; } for (auto &q : ed) fresh.push_back(q.second); nf = fc; done = true; break; }
      if (!done) fail("the neighbours of the faces around " + where + " do not meet when they are continued"); }
    else { try { nf = faces(C, drop, put, oe, {}); } catch (const std::runtime_error &) { fail("the faces around " + where + " leave no sound outline"); } }
    return with(nf); }
  // Blends of many edges that hang together. A blend joins two faces: these meet in a new edge. All that lies between two such edges, corner patches and ends of blends, becomes a corner.
  Body net(const std::set<int> &C, std::vector<int> &fresh, std::map<int, int> &oe) {
    struct Item { int e, g; bool rev, gap; std::vector<V3> p; };      // edge of a loop: kept (e) or new (-1), the face on its other side, points of the old edges; gap: something was taken away before it
    BBox box; for (int f : C) for (auto &l : m.F[f].loops) for (auto &h : l) box.add(m.E[h.e].box);
    auto across = [&](int c, int f) { std::set<int> all, soft; for (auto &l : m.F[c].loops) for (auto &h : l) { const int g = other(h.e, c); if (g < 0) fail(nr(c) + " ends at a free edge"); if (C.count(g)) continue; all.insert(g); if (smooth(h.e)) soft.insert(g); }
      if (soft.size() != 2 && all.size() > 2) fail(nr(c) + " is no blend of two faces"); const auto &q = soft.size() == 2 ? soft : all; return q.size() < 2 || !q.count(f) ? -1 : *q.begin() == f ? *q.rbegin() : *q.begin(); };
    std::map<std::pair<int, int>, std::vector<Item>> loops; std::map<int, std::set<int>> drop;
    for (auto &s : sign) { const int f = s.first; if (C.count(f)) continue;
      for (size_t i = 0; i < m.F[f].loops.size(); i++) { std::vector<Item> q; bool gap = false, any = false;
        for (auto &h : m.F[f].loops[i]) { const int c = other(h.e, f); if (c < 0 || !C.count(c)) { q.push_back({h.e, c, h.rev, gap, {}}); gap = false; continue; } any = gap = true; const int g = across(c, f); if (g < 0) continue;
          if (q.empty() || q.back().e >= 0 || q.back().g != g) q.push_back({-1, g, false, true, {}}); for (int k = 0; k < 6; k++) q.back().p.push_back(m.epoint(h.e, h.rev ? 1 - (k + .5) / 6 : (k + .5) / 6)); }
        if (!any) continue; if (q.empty()) { drop[f].insert((int)i); continue; }
        if (gap) q[0].gap = true; if (q.size() > 1 && q[0].e < 0 && q.back().e < 0 && q[0].g == q.back().g) { q.back().p.insert(q.back().p.end(), q[0].p.begin(), q[0].p.end()); q[0].p = q.back().p; q.pop_back(); }
        if (q.size() < 2) fail(nr(f) + " and " + nr(q[0].g) + " would meet in a closed edge"); loops[{f, (int)i}] = q; } }
    std::vector<int> made; std::map<int, std::array<int, 2>> ends; std::map<std::pair<int, int>, std::vector<int>> at;      // ends: of kept edges; at: the corners of a loop, before each item
    for (auto &q : loops) { const int f = q.first.first; const auto &l = q.second; const int n = (int)l.size(); auto &v = at[q.first]; v.resize(n);
      for (int i = 0; i < n; i++) { const Item &a = l[(i + n - 1) % n], &c = l[i]; if (a.e >= 0 && c.e >= 0 && !c.gap) { v[i] = start({c.e, c.rev}); continue; }
        std::set<int> sf{m.F[f].surf}; for (int g : {a.g, c.g}) if (g >= 0) sf.insert(m.F[g].surf); const V3 X = c.e >= 0 ? m.V[start({c.e, c.rev})].x : a.e >= 0 ? m.V[stop({a.e, a.rev})].x : c.p[0]; int w = corner(sf, X, 3 * box.diag(), a.e >= 0 ? a.e : c.e); if (w < 0) fail("the faces around " + place(X) + " have no common point");
        for (int o : made) if (norm(m.V[o].x - m.V[w].x) < 1e-7 * L) { w = o; break; } if (made.empty() || !std::count(made.begin(), made.end(), w)) made.push_back(w); v[i] = w;
        if (a.e >= 0) { auto z = ends.insert({a.e, {m.E[a.e].v0, m.E[a.e].v1}}).first; z->second[a.rev ? 0 : 1] = w; } if (c.e >= 0) { auto z = ends.insert({c.e, {m.E[c.e].v0, m.E[c.e].v1}}).first; z->second[c.rev ? 1 : 0] = w; } } }
    for (auto &q : ends) { const int e = stretch(q.first, q.second[0], q.second[1]); if (e < 0 || dot(m.etangent(e, 0.5), m.etangent(q.first, 0.5)) <= 0) fail("the edge at " + place(m.epoint(q.first, 0.5)) + " cannot be continued"); oe[q.first] = e; }
    std::map<int, std::map<std::pair<int, int>, std::vector<HE>>> put; std::map<std::array<int, 4>, int> ne;
    for (auto &q : loops) { const int f = q.first.first; const auto &l = q.second; const int n = (int)l.size(); std::vector<HE> r;
      for (int i = 0; i < n; i++) { const Item &c = l[i]; if (c.e >= 0) { auto z = oe.find(c.e); r.push_back({z == oe.end() ? c.e : z->second, c.rev}); continue; }
        const int a = at[q.first][i], z = at[q.first][(i + 1) % n]; const std::array<int, 4> key{std::min(f, c.g), std::max(f, c.g), std::min(a, z), std::max(a, z)}; auto k = ne.find(key);
        if (k == ne.end()) { auto p = c.p; while (p.size() > 1 && dot(m.V[a].x - p[0], p[1] - p[0]) > 0) p.erase(p.begin()); while (p.size() > 1 && dot(m.V[z].x - p.back(), p[p.size() - 2] - p.back()) > 0) p.pop_back();      // points outside the new edge
          const int e = a == z ? -1 : meet(m.F[f].surf, m.F[c.g].surf, a, z, p); if (e < 0) fail(nr(f) + " and " + nr(c.g) + " do not meet beside " + place(c.p[0])); k = ne.insert({key, e}).first; fresh.push_back(e); }
        r.push_back({k->second, m.E[k->second].v0 != a}); }
      put[f][{q.first.second, 0}] = r; }
    return with(faces(C, drop, put, oe, {})); }
  // ---------------------------------------------------------------- measuring
  enum Kind { Flat, Axis, Point }; struct Datum { Kind k; E3 o, d; };
  Datum datum(int f) const { const Surf<Expr> &s = m.surfs[m.F[f].surf]; switch (s.type) { case ST::Plane: return {Flat, s.o, unit(cross(s.ex, s.ey))}; case ST::Sphere: return {Point, s.o, s.o}; case ST::Cone: case ST::Apex: case ST::Torus: return {Axis, s.o, s.ez}; default: fail(nr(f) + " is a spline surface: it has no plane, axis or centre"); } }
  bool always(const std::function<bool(ExprEval<double> &)> &t) { if (near.empty()) near = varied(m, L); const auto &x = m.ev().x; ExprEval<double> q{&x}; bool r = t(q); for (auto &E : near) { E->grow(); ExprEval<double> p{&E->x}; r = r && t(p); } return r; }
  // direction from the plane, axis or centre of f to that of g, and their distance
  std::pair<E3, Expr> gap(int f, int g) {
    const Datum a = datum(f), c = datum(g); const std::string two = nr(f) + " and " + nr(g); auto angle = [&](bool along) { return always([&](ExprEval<double> &q) { const V3 x = q(a.d), y = q(c.d); return along ? norm(cross(x, y)) < 1e-8 : std::fabs(dot(x, y)) < 1e-8; }); }; E3 n; Expr d;
    if (a.k == Flat || c.k == Flat) { const bool A = a.k == Flat, both = A && c.k == Flat; if (a.k != Point && c.k != Point && !angle(both)) fail(two + " are not parallel" + (both ? "" : ": the axis meets the plane") + ", at least not for all parameters"); n = A ? a.d : c.d; d = dot(c.o - a.o, n); }
    else { if (a.k != Axis || c.k != Axis) fail("the distance of " + two + " is not supported: planes, axes, and a plane and a centre can be used"); if (!angle(true)) fail("the axes of " + two + " are not parallel, at least not for all parameters"); const E3 r = c.o - a.o, q = r - a.d * dot(r, a.d); d = norm(q); if (!(val(d) > 1e-9 * L)) fail(two + " have the same axis"); n = q / d; }
    if (!(std::fabs(val(d)) > 1e-9 * L)) fail(two + " lie in the same place"); if (val(d) < 0) d = -d, n = -n; return {n, d}; }
  // radius of a cylinder or sphere or of the section of a torus, and whether the outside is away from the axis or centre (1) or towards it (-1)
  std::pair<Expr, int> radius(int f) {
    const Surf<Expr> &s = m.surfs[m.F[f].surf]; const V2 c = m.interior_uv(f); const Surf<double> &S = m.ev().surf(m.F[f].surf); const V3 X = S.eval<double>(c.u, c.v), n = S.normal(c.u, c.v) * double(sign.at(f)); V3 r = X - S.o; if (s.type == ST::Cone && !always([&](ExprEval<double> &q) { return std::fabs(q(s.b)) < 1e-12; })) fail(nr(f) + " is a cone: it has no single radius"); if (s.type != ST::Cone && s.type != ST::Sphere && s.type != ST::Torus) fail(nr(f) + " has no radius");
    if (s.type != ST::Sphere) r = r - S.ez * dot(r, S.ez); if (s.type == ST::Torus) r = X - S.o - unit(r) * S.a; return {s.type == ST::Torus ? s.b : s.a, dot(n, r) > 0 ? 1 : -1}; }
  std::map<int, int> faces(const std::set<int> &C, std::map<int, std::set<int>> &drop, std::map<int, std::map<std::pair<int, int>, std::vector<HE>>> &put, const std::map<int, int> &oe, const std::vector<Run> &R) {
    std::map<int, int> nf; for (auto &q : sign) { const int f = q.first; if (C.count(f)) { nf[f] = -1; continue; } const Face F = m.F[f]; bool ch = false; std::vector<std::vector<HE>> lo; for (size_t i = 0; i < F.loops.size(); i++) { const auto &l = F.loops[i]; if (drop.count(f) && drop[f].count((int)i)) { ch = true; continue; } std::vector<HE> r; const int n = (int)l.size(); bool ring = true; std::vector<int> skip(n, 0); std::vector<int> from(n, 0); if (put.count(f)) for (auto &p : put[f]) if (p.first.first == (int)i) { for (auto &z : R) if (z.f == f && z.loop == (int)i && z.at == p.first.second) { ring = false; from[z.at] = 1; for (int j = 0; j < z.n; j++) skip[(z.at + j) % n] = 1; } if (ring) r = p.second, ch = true; }
          if (r.empty()) for (int j = 0; j < n; j++) { if (from[j]) { const auto &p = put[f][{(int)i, j}]; r.insert(r.end(), p.begin(), p.end()); ch = true; } if (skip[j]) continue; auto e = oe.find(l[j].e); if (e != oe.end() && e->second != l[j].e) ch = true; r.push_back({e == oe.end() ? l[j].e : e->second, l[j].rev}); } lo.push_back(r); }
      if (!ch) continue; const int g = nf[f] = m.add_face(F.surf, lo, F.tags); m.facets(g); }
    return nf; }
};
// the same face with its normal on the other side
int turned(Model &m, int f) {
  const Face F = m.F[f]; Surf<Expr> s = m.surfs[F.surf]; s.grid.reset(); s.bez.reset(); if (s.type != ST::Nurbs) { s.ey = -s.ey; if (s.type == ST::Cone || s.type == ST::Torus || s.type == ST::Apex) { const double u = s.u0; s.u0 = -s.u1; s.u1 = -u; } }
  else { const Surf<Expr> q = s; s.pu = q.pv; s.pv = q.pu; s.nu = q.nv; s.nv = q.nu; s.ku = q.kv; s.kv = q.ku; s.u0 = q.v0; s.u1 = q.v1; s.v0 = q.u0; s.v1 = q.u1; for (int i = 0; i < q.nu; i++) for (int j = 0; j < q.nv; j++) { s.cp[j * q.nu + i] = q.cp[i * q.nv + j]; if (!q.w.empty()) s.w[j * q.nu + i] = q.w[i * q.nv + j]; } if (s.hasoff) s.off = -s.off; }
  auto lo = F.loops; for (auto &l : lo) { std::reverse(l.begin(), l.end()); for (auto &h : l) h.rev = !h.rev; } return m.add_face(m.add_surf(s), lo, F.tags); }
}  // namespace

Body mk_without(Model &m, const Body &b, const std::set<int> &faces, std::map<int, int> &to, std::map<int, int> *edges) {
  std::vector<int> e, f, g; std::map<int, int> oe; const Body r = Reshape(m, b, "defeature").remove(faces, e, oe); auto list = [](const Body &q, std::vector<int> &l) { for (auto &s : q.solids) for (auto &sh : s.shells) for (auto &u : sh) l.push_back(u.f); };
  list(b, f); list(r, g); size_t i = 0; for (int x : f) to[x] = faces.count(x) ? -1 : g.at(i++); if (edges) *edges = oe; return r; }      // the others keep their order

void bind_reshape(py::module_ &mod) {
  mod.def("move_faces", [](Model &m, const Body &b, const std::set<int> &f, py::object n, py::object d) { std::vector<int> all; Body r = Reshape(m, b, "dimension").move(f, e3(n), ex(d), all); return py::make_tuple(r, all); });
  mod.def("remove_group", [](Model &m, const Body &b, const std::set<int> &f) { std::vector<int> e; std::map<int, int> to; Body r = Reshape(m, b, "defeature").remove(f, e, to); return py::make_tuple(r, e, to); });
  mod.def("face_gap", [](Model &m, const Body &b, int f, int g) { const auto r = Reshape(m, b, "dimension").gap(f, g); return py::make_tuple(py::make_tuple(r.first.x, r.first.y, r.first.z), r.second); });
  mod.def("face_radius", [](Model &m, const Body &b, int f) { const auto r = Reshape(m, b, "dimension").radius(f); return py::make_tuple(r.first, r.second); });
  mod.def("smooth_edges", [](Model &m, const Body &b) { Reshape r(m, b, "dimension"); std::vector<std::pair<int, int>> q; for (auto &e : r.ef) if (e.second.size() == 2 && r.smooth(e.first)) q.push_back({e.second[0], e.second[1]}); return q; });
  mod.def("turned_face", [](Model &m, int f) { return turned(m, f); });
}
}  // namespace sc
