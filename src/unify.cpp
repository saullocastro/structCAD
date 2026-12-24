// Merge neighbouring faces on the same surface and collinear edges, but only when they coincide for all parameter values.
#include "build.hpp"
#include <functional>
#include <set>
namespace sc {
Body mk_unify(Model &m, const Body &b) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); double L = m.bbox(b).diag(), tl = 1e-9 * L;
  std::vector<std::unique_ptr<Eval<double>>> ev; { auto p = m.pvals(); unsigned s = 12345; for (int k = 0; k < 2; k++) { auto q = p; for (auto &x : q) { s = s * 1103515245u + 12345u; x += (std::fabs(x) + 1e-2 * L) * 1e-4 * (0.3 + ((s >> 16) & 1023) / 1024.0); } ev.emplace_back(new Eval<double>(m, q, nullptr)); } }
  auto coincide = [&](int f, int g) { int a = m.F[f].surf, c = m.F[g].surf; if (a == c) return true; const auto &A = m.ev().surf(a), &C = m.ev().surf(c); if (A.type != ST::Plane || C.type != ST::Plane) return false;
    auto same = [&](Eval<double> &E) { const auto &P = E.surf(a), &Q = E.surf(c); V3 n = P.normal(0, 0), k = Q.normal(0, 0); return norm(cross(n, k)) < 1e-11 && std::fabs(dot(n, Q.o - P.o)) < tl; }; if (!same(m.ev())) return false; for (auto &e : ev) if (!same(*e)) return false; return true; };
  std::map<int, int> sign; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) sign[u.f] = u.sign; std::map<int, int> uses; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) uses[u.f]++; for (int f : b.faces) { uses[f]++; sign[f] = 1; }
  std::map<int, std::vector<int>> at; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) at[h.e].push_back(f);
  std::map<int, int> par; for (int f : fs) par[f] = f; std::function<int(int)> fd = [&](int i) { return par[i] == i ? i : par[i] = fd(par[i]); }; std::set<int> wires(b.edges.begin(), b.edges.end());
  for (auto &q : at) { if (q.second.size() != 2 || wires.count(q.first)) continue; int f = q.second[0], g = q.second[1]; if (f != g && uses[f] == 1 && uses[g] == 1 && coincide(f, g)) par[fd(g)] = fd(f); }
  std::map<int, std::vector<int>> grp; for (int f : fs) grp[fd(f)].push_back(f); std::map<int, FaceUse> nf;            // old face -> new face with relative sign
  auto nrm = [&](int f) { const auto &S = m.ev().surf(m.F[f].surf); V2 c = m.interior_uv(f); return S.normal(c.u, c.v); };
  struct NF { std::vector<int> old; std::vector<std::vector<HE>> loops; int surf; std::vector<std::string> tags; }; std::vector<NF> out;
  for (auto &g : grp) { NF n; n.old = g.second; n.surf = m.F[g.second[0]].surf; n.tags = m.F[g.second[0]].tags; if (g.second.size() == 1) { n.loops = m.F[g.second[0]].loops; out.push_back(n); continue; }
    std::map<int, int> cnt; for (int f : g.second) for (auto &l : m.F[f].loops) for (auto &h : l) cnt[h.e]++; std::multimap<int, HE> from; V3 n0 = nrm(g.second[0]); for (int f : g.second) { bool op = m.surfs[m.F[f].surf].type == ST::Plane && dot(nrm(f), n0) < 0; for (auto &t : m.F[f].tags) if (std::find(n.tags.begin(), n.tags.end(), t) == n.tags.end()) n.tags.push_back(t); for (auto &l : m.F[f].loops) for (auto h : l) { if (cnt[h.e] > 1) continue; if (op) h.rev = !h.rev; from.insert({h.rev ? m.E[h.e].v1 : m.E[h.e].v0, h}); } }
    bool ok = !from.empty(); for (auto &q : from) if (from.count(q.first) != 1) ok = false; if (!ok) { for (int f : g.second) { NF k; k.old = {f}; k.surf = m.F[f].surf; k.tags = m.F[f].tags; k.loops = m.F[f].loops; out.push_back(k); } continue; }
    while (!from.empty()) { std::vector<HE> l; auto it = from.begin(); while (it != from.end()) { HE h = it->second; from.erase(it); l.push_back(h); it = from.find(h.rev ? m.E[h.e].v0 : m.E[h.e].v1); } n.loops.push_back(l); } out.push_back(n); }
  // chains of collinear straight edges: vertices left with exactly two edges
  std::map<int, std::set<int>> ve; for (auto &n : out) for (auto &l : n.loops) for (auto &h : l) { ve[m.E[h.e].v0].insert(h.e); ve[m.E[h.e].v1].insert(h.e); } for (int e : b.edges) { ve[m.E[e].v0].insert(e); ve[m.E[e].v0].insert(-1 - e); ve[m.E[e].v1].insert(e); ve[m.E[e].v1].insert(-1 - e); } for (int v : b.verts) ve[v].insert(-1);
  auto straight = [&](int e) { return m.E[e].sag == 0 && m.E[e].poly.size() == 2; }; std::map<int, HE> merged;           // edge -> replacement
  for (auto &q : ve) { int v = q.first; if (q.second.size() != 2) continue; auto res = [&](int e) { while (merged.count(e)) e = merged[e].e; return e; }; if (*q.second.begin() < 0) continue; int a = res(*q.second.begin()), c = res(*q.second.rbegin()); if (a == c || !straight(a) || !straight(c)) continue; auto oth = [&](int e) { return m.E[e].v0 == v ? m.E[e].v1 : m.E[e].v0; }; int x = oth(a), y = oth(c); auto col = [&](Eval<double> &E) { V3 p = E.vertex(v) - E.vertex(x), r = E.vertex(y) - E.vertex(v); return norm(cross(unit(p), unit(r))) < 1e-9 && dot(p, r) > 0; }; if (!col(m.ev()) || !col(*ev[0]) || !col(*ev[1])) continue;
    Curve<Expr> k; k.type = CT::Line; k.o = m.vexpr(x); k.ex = m.vexpr(y) - k.o; int e = m.add_edge(m.add_curve(k), x, y, 0, 1); m.E[e].tags = m.E[a].tags; merged[a] = {e, m.E[a].v0 != x}; merged[c] = {e, m.E[c].v1 != y}; for (auto &e2 : ev) e2.reset(new Eval<double>(m, [&] { std::vector<double> p; for (size_t i = 0; i < m.g.params.size(); i++) p.push_back(e2->x[m.g.params[i]]); return p; }(), nullptr)); }
  auto rep = [&](HE h) { while (true) { auto it = merged.find(h.e); if (it == merged.end()) return h; h = {it->second.e, h.rev != it->second.rev}; } };
  for (auto &n : out) { std::vector<std::vector<HE>> L; bool ch = n.old.size() > 1; for (auto &l : n.loops) { std::vector<HE> r; for (auto &h : l) { HE q = rep(h); if (q.e != h.e) ch = true; if (r.empty() || r.back().e != q.e) r.push_back(q); } while (r.size() > 1 && r.front().e == r.back().e) r.pop_back(); L.push_back(r); } int f = n.old[0]; if (ch) { f = m.add_face(n.surf, L, n.tags); } V3 n0 = nrm(n.old[0]); for (int o : n.old) nf[o] = {f, m.surfs[m.F[o].surf].type == ST::Plane && dot(nrm(o), n0) < 0 ? -1 : 1}; }
  Body R; R.edges = b.edges; R.verts = b.verts; for (auto &s : b.solids) { Solid q; for (auto &sh : s.shells) { q.shells.emplace_back(); std::set<int> done; for (auto &u : sh) { auto w = nf[u.f]; if (done.insert(w.f).second) q.shells.back().push_back({w.f, u.sign * w.sign}); } } R.solids.push_back(q); } std::set<int> done; for (int f : b.faces) if (done.insert(nf[f].f).second) R.faces.push_back(nf[f].f); return R; }
}  // namespace sc
namespace sc {
// Parameters for which the current topology is accidental: some vertex or edge cannot follow all surfaces that meet there,
// so the shape changes topology for any variation and no derivative with frozen topology exists.
std::vector<Degenerate> degenerate(Model &m, const Body &b) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); auto p0 = m.pvals(); int np = (int)p0.size(); const double size = m.bbox(b).diag(); /* parameters that move nothing but the inside of faces leave rounding errors */ std::map<int, std::set<int>> sv, se; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) { se[h.e].insert(m.F[f].surf); sv[m.E[h.e].v0].insert(m.F[f].surf); sv[m.E[h.e].v1].insert(m.F[f].surf); }
  std::vector<Degenerate> R; for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev()); std::vector<double> big(NP, 0), worst(NP, 0); std::vector<V3> where(NP);
    auto test = [&](const Vec3<D8> &X, const std::set<int> &S) { V3 x = val(X); for (int k = 0; k < NP; k++) big[k] = std::max(big[k], norm(V3(X.x.d[k], X.y.d[k], X.z.d[k]))); for (int s : S) { const auto &s0 = m.ev().surf(s); V2 uv = project(s0, x); V3 n = s0.normal(uv.u, uv.v); if (!(dot(n, n) > 0.5)) continue; Vec3<D8> Y = E.surf(s).eval<D8>(D8(uv.u), D8(uv.v)); D8 r = dot(Vec3<D8>(n), X - Y); for (int k = 0; k < NP; k++) { big[k] = std::max(big[k], norm(V3(Y.x.d[k], Y.y.d[k], Y.z.d[k]))); if (std::fabs(r.d[k]) > worst[k]) { worst[k] = std::fabs(r.d[k]); where[k] = x; } } } };
    for (auto &q : sv) test(E.vertex(q.first), q.second); for (auto &q : se) for (double f : {0.31, 0.72}) test(E.edge(q.first, f), q.second);
    for (int k = c; k < e; k++) if (worst[k - c] > 1e-6 * big[k - c] && worst[k - c] * std::max(std::fabs(p0[k]), 1e-6 * size) > 1e-12 * size) R.push_back({k, worst[k - c], where[k - c]}); }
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
  for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev());
    for (size_t i = 0; i < X.size(); i++) { if (R[i].id < 0) continue; Vec3<D8> x; V3 n, t; if (dim == 0) x = E.vertex(R[i].id); else if (dim == 1) { x = E.edge(R[i].id, frac[i]); t = unit(m.etangent(R[i].id, frac[i])); } else { int s = m.F[R[i].id].surf; const auto &S = m.ev().surf(s); V2 uv = project(S, X[i]); n = S.normal(uv.u, uv.v); x = E.surf(s).eval<D8>(D8(uv.u), D8(uv.v)); }
      for (int k = c; k < e; k++) { V3 v(x.x.d[k - c], x.y.d[k - c], x.z.d[k - c]); if (dim == 1) v = v - t * dot(v, t); if (dim == 2) v = n * dot(v, n); R[i].v[k] = v; } } }
  return R; }
}  // namespace sc
