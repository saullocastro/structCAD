// Merge neighbouring faces on the same surface and collinear edges, but only when they coincide for all parameter values.
#include "build.hpp"
#include <functional>
#include <set>
namespace sc {
Body mk_unify(Model &m, const Body &b, SeamMerge *part) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); double L = m.bbox(b).diag(), tl = 1e-9 * L;
  std::vector<std::unique_ptr<Eval<double>>> ev; std::vector<std::vector<double>> near; { auto p = m.pvals(); unsigned s = 12345; for (int k = 0; k < 2; k++) { auto q = p; for (auto &x : q) { s = s * 1103515245u + 12345u; x += (std::fabs(x) + 1e-2 * L) * 1e-4 * (0.3 + ((s >> 16) & 1023) / 1024.0); } near.push_back(q); ev.emplace_back(new Eval<double>(m, q, nullptr, Eval<double>::Needed())); } }
  auto coincide = [&](int f, int g) { int a = m.F[f].surf, c = m.F[g].surf; if (a == c) return true; const auto &A = m.ev().surf(a), &C = m.ev().surf(c); if (A.type != ST::Plane || C.type != ST::Plane) return false;
    auto same = [&](Eval<double> &E) { const auto &P = E.surf(a), &Q = E.surf(c); V3 n = P.normal(0, 0), k = Q.normal(0, 0); return norm(cross(n, k)) < 1e-11 && std::fabs(dot(n, Q.o - P.o)) < tl; }; if (!same(m.ev())) return false; for (auto &e : ev) if (!same(*e)) return false; return true; };
  std::map<int, int> sign; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) sign[u.f] = u.sign; std::map<int, int> uses; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) uses[u.f]++; for (int f : b.faces) { uses[f]++; sign[f] = 1; }
  std::map<int, std::vector<int>> at; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) at[h.e].push_back(f);
  std::map<int, int> par; for (int f : fs) par[f] = f; std::function<int(int)> fd = [&](int i) { return par[i] == i ? i : par[i] = fd(par[i]); }; std::set<int> wires(b.edges.begin(), b.edges.end());
  for (auto &q : at) { if (q.second.size() != 2 || wires.count(q.first) || (part && !part->at.count(m.E[q.first].v0) && !part->at.count(m.E[q.first].v1))) continue; int f = q.second[0], g = q.second[1]; if (f != g && uses[f] == 1 && uses[g] == 1 && coincide(f, g)) par[fd(g)] = fd(f); }
  std::map<int, std::vector<int>> grp; for (int f : fs) grp[fd(f)].push_back(f); if (part && grp.size() == fs.size()) return b; std::map<int, FaceUse> nf;            // old face -> new face with relative sign
  auto nrm = [&](int f) { const auto &S = m.ev().surf(m.F[f].surf); V2 c = m.interior_uv(f); return S.normal(c.u, c.v); };
  struct NF { std::vector<int> old; std::vector<std::vector<HE>> loops; int surf; std::vector<std::string> tags; }; std::vector<NF> out;
  for (auto &g : grp) { NF n; n.old = g.second; n.surf = m.F[g.second[0]].surf; n.tags = m.F[g.second[0]].tags; if (g.second.size() == 1) { n.loops = m.F[g.second[0]].loops; out.push_back(n); continue; }
    std::map<int, int> cnt; for (int f : g.second) for (auto &l : m.F[f].loops) for (auto &h : l) cnt[h.e]++; std::multimap<int, HE> from; V3 n0 = nrm(g.second[0]); for (int f : g.second) { bool op = m.surfs[m.F[f].surf].type == ST::Plane && dot(nrm(f), n0) < 0; for (auto &t : m.F[f].tags) if (std::find(n.tags.begin(), n.tags.end(), t) == n.tags.end()) n.tags.push_back(t); for (auto &l : m.F[f].loops) for (auto h : l) { if (cnt[h.e] > 1) continue; if (op) h.rev = !h.rev; from.insert({h.rev ? m.E[h.e].v1 : m.E[h.e].v0, h}); } }
    bool ok = !from.empty(); for (auto &q : from) if (from.count(q.first) != 1) ok = false; if (!ok) { for (int f : g.second) { NF k; k.old = {f}; k.surf = m.F[f].surf; k.tags = m.F[f].tags; k.loops = m.F[f].loops; out.push_back(k); } continue; }
    while (!from.empty()) { std::vector<HE> l; auto it = from.begin(); while (it != from.end()) { HE h = it->second; from.erase(it); l.push_back(h); it = from.find(h.rev ? m.E[h.e].v0 : m.E[h.e].v1); } n.loops.push_back(l); } out.push_back(n); }
  // chains of collinear straight edges: vertices left with exactly two edges
  std::map<int, std::set<int>> ve; for (auto &n : out) for (auto &l : n.loops) for (auto &h : l) { ve[m.E[h.e].v0].insert(h.e); ve[m.E[h.e].v1].insert(h.e); } for (int e : b.edges) { ve[m.E[e].v0].insert(e); ve[m.E[e].v0].insert(-1 - e); ve[m.E[e].v1].insert(e); ve[m.E[e].v1].insert(-1 - e); } for (int v : b.verts) ve[v].insert(-1);
  auto straight = [&](int e) { return m.E[e].sag == 0 && m.E[e].poly.size() == 2; }; std::map<int, HE> merged;           // edge -> replacement
  for (auto &q : ve) { int v = q.first; if (q.second.size() != 2 || (part && !part->at.count(v))) continue; auto res = [&](int e) { while (merged.count(e)) e = merged[e].e; return e; }; if (*q.second.begin() < 0) continue; int a = res(*q.second.begin()), c = res(*q.second.rbegin()); if (a == c || !straight(a) || !straight(c)) continue; auto oth = [&](int e) { return m.E[e].v0 == v ? m.E[e].v1 : m.E[e].v0; }; int x = oth(a), y = oth(c); auto col = [&](Eval<double> &E) { V3 p = E.vertex(v) - E.vertex(x), r = E.vertex(y) - E.vertex(v); return norm(cross(unit(p), unit(r))) < 1e-9 && dot(p, r) > 0; }; if (!col(m.ev()) || !col(*ev[0]) || !col(*ev[1])) continue;
    Curve<Expr> k; k.type = CT::Line; k.o = m.vexpr(x); k.ex = m.vexpr(y) - k.o; int e = m.add_edge(m.add_curve(k), x, y, 0, 1); m.E[e].tags = m.E[a].tags; merged[a] = {e, m.E[a].v0 != x}; merged[c] = {e, m.E[c].v1 != y}; for (size_t i = 0; i < ev.size(); i++) ev[i].reset(new Eval<double>(m, near[i], nullptr, Eval<double>::Needed())); }
  auto rep = [&](HE h) { while (true) { auto it = merged.find(h.e); if (it == merged.end()) return h; h = {it->second.e, h.rev != it->second.rev}; } };
  for (auto &n : out) { std::vector<std::vector<HE>> L; bool ch = n.old.size() > 1; for (auto &l : n.loops) { std::vector<HE> r; for (auto &h : l) { HE q = rep(h); if (q.e != h.e) ch = true; if (r.empty() || r.back().e != q.e) r.push_back(q); } while (r.size() > 1 && r.front().e == r.back().e) r.pop_back(); L.push_back(r); } int f = n.old[0]; if (ch) { f = m.add_face(n.surf, L, n.tags); } V3 n0 = nrm(n.old[0]); for (int o : n.old) nf[o] = {f, m.surfs[m.F[o].surf].type == ST::Plane && dot(nrm(o), n0) < 0 ? -1 : 1}; }
  if (part) { part->any = true; for (auto &q : nf) part->face[q.first] = q.second.f; for (auto &q : merged) part->edge[q.first] = rep({q.first, false}).e; }
  Body R; R.edges = b.edges; R.verts = b.verts; for (auto &s : b.solids) { Solid q; for (auto &sh : s.shells) { q.shells.emplace_back(); std::set<int> done; for (auto &u : sh) { auto w = nf[u.f]; if (done.insert(w.f).second) q.shells.back().push_back({w.f, u.sign * w.sign}); } } R.solids.push_back(q); } std::set<int> done; for (int f : b.faces) if (done.insert(nf[f].f).second) R.faces.push_back(nf[f].f); return R; }
}  // namespace sc
namespace sc {
// Largest velocity of a face, one component per parameter: at some points of it, and of the control points of a spline surface
static void speed(const Model &m, Eval<D8> &E, int f, std::vector<double> &big) {
  auto add = [&](const Vec3<D8> &X) { for (int k = 0; k < NP; k++) big[k] = std::max(big[k], norm(V3(X.x.d[k], X.y.d[k], X.z.d[k]))); }; const Surf<D8> &S = E.surf(m.F[f].surf);
  if (S.type == ST::Nurbs) for (auto &q : S.cp) add(q); const auto &uv = m.facets(f).uv; for (size_t i = 0, d = 1 + uv.size() / 8; i < uv.size(); i += d) add(S.eval<D8>(D8(uv[i].u), D8(uv[i].v))); }
// Derivatives below this are rounding in a shape of size L
static double noise(double p, double L) { return 1e-12 * L / std::max(std::fabs(p), 1e-3 * L); }
// Parameters for which the current topology is accidental: some vertex or edge cannot follow all surfaces that meet there,
// so the shape changes topology for any variation and no derivative with frozen topology exists.
std::vector<Degenerate> degenerate(Model &m, const Body &b) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); auto p0 = m.pvals(); int np = (int)p0.size(); const double L = m.bbox(b).diag(); std::map<int, std::set<int>> sv, se; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) { se[h.e].insert(m.F[f].surf); sv[m.E[h.e].v0].insert(m.F[f].surf); sv[m.E[h.e].v1].insert(m.F[f].surf); }
  std::vector<Degenerate> R; for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed()); std::vector<double> big(NP, 0), worst(NP, 0); std::vector<V3> where(NP);
    auto test = [&](const Vec3<D8> &X, const std::set<int> &S) { V3 x = val(X); for (int k = 0; k < NP; k++) big[k] = std::max(big[k], norm(V3(X.x.d[k], X.y.d[k], X.z.d[k]))); for (int s : S) { const auto &s0 = m.ev().surf(s); V2 uv = project(s0, x); V3 n = s0.normal(uv.u, uv.v); if (!(dot(n, n) > 0.5)) continue; Vec3<D8> Y = E.surf(s).eval<D8>(D8(uv.u), D8(uv.v)); D8 r = dot(Vec3<D8>(n), X - Y); for (int k = 0; k < NP; k++) { big[k] = std::max(big[k], norm(V3(Y.x.d[k], Y.y.d[k], Y.z.d[k]))); if (std::fabs(r.d[k]) > worst[k]) { worst[k] = std::fabs(r.d[k]); where[k] = x; } } } };
    for (auto &q : sv) test(E.vertex(q.first), q.second); for (auto &q : se) for (double f : {0.31, 0.72}) test(E.edge(q.first, f), q.second);
    // a parameter may move only the inside of the faces: what is left at the edges is rounding then
    for (int f : fs) speed(m, E, f, big);
    for (int k = c; k < e; k++) if (worst[k - c] > 1e-6 * big[k - c] && worst[k - c] > noise(p0[k], L)) R.push_back({k, worst[k - c], where[k - c]}); }
  return R; }
}  // namespace sc
namespace sc {
// Faces of different operands that lie on each other only at the current parameters. The result of an operation keeps one of the two surfaces, or
// none, so this has to be read from the operands: the common part of both faces, and the velocities of both surfaces normal to it.
std::vector<Degenerate> contacts(Model &m, const std::vector<Body> &b) {
  std::vector<Degenerate> R; const auto p0 = m.pvals(); const int np = (int)p0.size(); if (!np) return R;
  BBox all; for (auto &q : b) all.add(m.bbox(q)); const double L = all.diag(), tol = 1e-7 * L; struct Item { int f, body; }; std::vector<Item> F; std::vector<BBox> box; for (size_t i = 0; i < b.size(); i++) { std::vector<int> f, e, v; collect(m, b[i], f, e, v); for (int q : f) { F.push_back({q, (int)i}); box.push_back(m.fbox(q)); box.back().grow(tol); } }
  struct Pair { int s, t; std::vector<V3> x; }; std::vector<Pair> P; const BoxTree tree(box);
  for (size_t i = 0; i < F.size(); i++) for (int j : tree.hits(box[i])) { if (j <= (int)i || F[i].body == F[j].body || F[i].f == F[j].f) continue; const int s = m.F[F[i].f].surf, t = m.F[F[j].f].surf; if (s == t) continue;
    auto near = [&](int f, int g, const BBox &B) { const auto &S = m.ev().surf(m.F[f].surf), &T = m.ev().surf(m.F[g].surf); const Facets &q = m.facets(f); auto at = [&](const V2 &c) { const V3 X = S.eval<double>(c.u, c.v); V2 uv; bool ok = true; if (T.type == ST::Nurbs && !B.has(X)) return false; return std::fabs(sdist(T, X, &uv, &ok)) <= tol && ok && norm(cross(S.normal(c.u, c.v), T.normal(uv.u, uv.v))) < 1e-4; };
      if (S.type == ST::Plane && T.type == ST::Plane) return at(q.uv[0]); for (auto &c : q.uv) if (at(c)) return true; for (auto &c : q.t) if (at((q.uv[c[0]] + q.uv[c[1]] + q.uv[c[2]]) * (1 / 3.0))) return true; return false; };
    if (!near(F[i].f, F[j].f, box[j]) && !near(F[j].f, F[i].f, box[i])) continue; Body x, y, z; x.faces = {F[i].f}; y.faces = {F[j].f}; try { z = mk_boolean(m, x, y, BoolOp::Common); } catch (const std::exception &) { continue; }      // no common part can be told: they only touch
    Pair q{s, t, {}}; for (int f : z.faces) { const auto &S = m.ev().surf(m.F[f].surf); const V2 c = m.interior_uv(f); q.x.push_back(S.eval<double>(c.u, c.v)); for (auto &l : m.F[f].loops) for (auto &h : l) q.x.push_back(m.V[m.E[h.e].v0].x); } if (!q.x.empty()) P.push_back(q); }
  if (P.empty()) return R;
  for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed()); std::vector<double> worst(NP, 0); std::vector<V3> at(NP);
    for (auto &q : P) for (auto &X : q.x) { D8 v[2]; double big[NP] = {0}; V3 n; for (int i = 0; i < 2; i++) { const int s = i ? q.t : q.s; const auto &S = m.ev().surf(s); const V2 uv = project(S, X); if (!i) n = S.normal(uv.u, uv.v); const Vec3<D8> Y = E.surf(s).eval<D8>(D8(uv.u), D8(uv.v)); v[i] = dot(Vec3<D8>(n), Y); for (int k = 0; k < NP; k++) big[k] = std::max(big[k], norm(V3(Y.x.d[k], Y.y.d[k], Y.z.d[k]))); }
      for (int k = 0; k < e - c; k++) { const double d = std::fabs(v[0].d[k] - v[1].d[k]); if (d > 1e-6 * big[k] && d > noise(p0[c + k], L) && d > worst[k] * (1 + 1e-9)) worst[k] = d, at[k] = q.x[0]; } }
    for (int k = c; k < e; k++) if (worst[k - c] > 0) R.push_back({k, worst[k - c], at[k - c]}); }
  return R; }
}  // namespace sc
namespace sc {
// velocity (derivative with respect to every parameter) of the shape at points on it; unique components only:
// dim 2: normal velocity on the face through X whose normal is closest to dir; dim 1: part perpendicular to the edge along dir; dim 0: vertex
std::vector<Velocity> velocities(Model &m, const Body &b, int dim, const std::vector<V3> &X, const std::vector<V3> &dir) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); auto p0 = m.pvals(); int np = (int)p0.size(); double L = m.bbox(b).diag(); std::vector<Velocity> R(X.size()); std::vector<double> frac(X.size());
  for (size_t i = 0; i < X.size(); i++) { Velocity &r = R[i]; r.dist = 1e300; r.v.assign(np, V3()); r.id = -1; double bs = 1e300; if (dim == 0) { for (int v : vs) { double d = norm(m.V[v].x - X[i]); if (d < r.dist) { r.dist = d; r.id = v; } } continue; }
    if (dim == 1) { for (int e : es) { BBox q = m.E[e].box; q.grow(m.E[e].sag * 2 + 1e-3 * L); if (!q.has(X[i])) continue; double f, d = m.eproject(e, X[i], f), s = d + 1e-4 * L * (1 - std::fabs(dot(unit(m.etangent(e, f)), dir[i]))); if (std::fabs(dot(unit(m.etangent(e, f)), unit(dir[i]))) < 0.99) continue; /* another curve that only ends here */ if (s < bs) { bs = s; r.dist = d; r.id = e; frac[i] = f; } } continue; }
    for (int f : fs) { BBox q = m.fbox(f); q.grow(1e-3 * L); if (!q.has(X[i])) continue; V2 uv; bool in; const auto &S = m.ev().surf(m.F[f].surf); double d = sdist(S, X[i], &uv, &in); if (!in || std::fabs(d) > 1e-3 * L || m.locate(f, S.eval<double>(uv.u, uv.v), uv, 1e-6 * L) < 0) continue; double s = std::fabs(d) + 1e-4 * L * (1 - std::fabs(dot(S.normal(uv.u, uv.v), dir[i]))); if (s < bs) { bs = s; r.dist = std::fabs(d); r.id = f; } } }
  for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed());
    for (size_t i = 0; i < X.size(); i++) { if (R[i].id < 0) continue; Vec3<D8> x; V3 n, t; if (dim == 0) x = E.vertex(R[i].id); else if (dim == 1) { x = E.edge(R[i].id, frac[i]); t = unit(m.etangent(R[i].id, frac[i])); } else { int s = m.F[R[i].id].surf; const auto &S = m.ev().surf(s); V2 uv = project(S, X[i]); n = S.normal(uv.u, uv.v); x = E.surf(s).eval<D8>(D8(uv.u), D8(uv.v)); }
      for (int k = c; k < e; k++) { V3 v(x.x.d[k - c], x.y.d[k - c], x.z.d[k - c]); if (dim == 1) v = v - t * dot(v, t); if (dim == 2) v = n * dot(v, n); R[i].v[k] = v; } } }
  return R; }
}  // namespace sc
