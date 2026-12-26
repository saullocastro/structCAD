// Operations that touch a small part of a large solid. What hangs on the rest only by holes in plane faces (bores, pockets, bosses) is taken off, the operation works on the small solid that is
// left, and the faces that were taken off come back with their numbers. So a cut costs what its surroundings cost.
#include <algorithm>
#include "apart.hpp"
namespace sc {
namespace {
struct Use { int e, face, loop; };                           // an edge in a loop of the faces, numbered as in the shell
std::vector<Use> uses(const Model &m, const std::vector<FaceUse> &sh) {
  std::vector<Use> r; size_t n = 0; for (auto &u : sh) for (auto &l : m.F[u.f].loops) n += l.size(); r.reserve(n);
  for (size_t i = 0; i < sh.size(); i++) { const auto &lo = m.F[sh[i].f].loops; for (size_t k = 0; k < lo.size(); k++) for (auto &h : lo[k]) r.push_back({h.e, (int)i, (int)k}); }
  by_number(r, [](const Use &u) { return u.e; }); return r; }
}  // namespace

bool Apart::take(const Body &a, BBox near) {
  if (a.solids.size() != 1 || a.solids[0].shells.size() != 1 || !a.faces.empty() || !a.edges.empty() || !a.verts.empty()) return false; const auto &sh = a.solids[0].shells[0]; const int n = (int)sh.size(); if (n < 24) return false;
  const std::vector<Use> U = uses(m, sh); if (U.size() % 2) return false; for (size_t i = 0; i < U.size(); i += 2) if (U[i].e != U[i + 1].e || (i && U[i].e == U[i - 1].e)) return false;      // every edge between two faces
  // parts of the shell that hang together other than by an outline inside a plane face
  std::vector<int> par(n); for (int i = 0; i < n; i++) par[i] = i; auto root = [&](int i) { while (par[i] != i) i = par[i] = par[par[i]]; return i; }; std::vector<char> plane(n); for (int i = 0; i < n; i++) plane[i] = m.flat(sh[i].f); auto inner = [&](const Use &u) { return u.loop > 0 && plane[u.face]; };
  std::vector<std::pair<int, int>> hangs;      // a part and the one with the plane face that it begins at
  for (size_t i = 0; i < U.size(); i += 2) { const int f = U[i].face, g = U[i + 1].face; const bool x = inner(U[i]), y = inner(U[i + 1]); if (!x && !y) { const int p = root(f), q = root(g); if (p != q) par[p] = q; } if (x && (hangs.empty() || hangs.back() != std::make_pair(g, f))) hangs.push_back({g, f}); if (y && (hangs.empty() || hangs.back() != std::make_pair(f, g))) hangs.push_back({f, g}); }
  for (int i = 0; i < n; i++) par[i] = root(i);
  std::vector<BBox> box(n); BBox all; for (int i = 0; i < n; i++) { const BBox &q = m.ebox(sh[i].f); BBox &r = box[par[i]]; r.add(q); all.add(q); if (!plane[i]) r.add(m.fbox(sh[i].f)); } size = all.diag(); near.grow(3e-5 * size);
  // what stays: the largest part, all that the operation can reach, and the faces around the outlines that these parts begin at
  std::vector<char> stays(n, 0); int top = -1; for (int i = 0; i < n; i++) if (par[i] == i) { if (top < 0 || box[i].diag() > box[top].diag()) top = i; stays[i] = box[i].hits(near); } if (top < 0) return false; stays[top] = 1;
  for (auto &q : hangs) q = {par[q.first], par[q.second]}; hangs.erase(std::unique(hangs.begin(), hangs.end()), hangs.end());
  for (bool more = true; more;) { more = false; for (auto &q : hangs) if (stays[q.first] && !stays[q.second]) stays[q.second] = 1, more = true; }
  int kept = 0; for (int i = 0; i < n; i++) kept += stays[i] = stays[par[i]]; if (2 * kept > n) return false;
  std::vector<std::vector<char>> gone(n); for (size_t i = 0; i < U.size(); i += 2) if (stays[U[i].face] != stays[U[i + 1].face]) { const Use &u = U[i + !stays[U[i].face]]; if (!inner(u)) return false; auto &g = gone[u.face]; if (g.empty()) g.assign(m.F[sh[u.face].f].loops.size(), 0); g[u.loop] = 1; }
  std::vector<FaceUse> q; for (int i = 0; i < n; i++) { const FaceUse &u = sh[i]; if (!stays[i]) { off.push_back(u); continue; } if (gone[i].empty()) { q.push_back(u); continue; }
      Lid L; Face G; const Face &F = m.F[u.f]; G.surf = F.surf; G.tags = F.tags; for (size_t k = 0; k < F.loops.size(); k++) if (gone[i][k]) L.loops.push_back((int)k); else G.loops.push_back(F.loops[k]);
      L.was = u.f; L.is = (int)m.F.size(); m.F.push_back(std::move(G)); q.push_back({L.is, u.sign}); lids.push_back(std::move(L)); }      // the outlines have their directions already
  small.solids = {Solid{{q}}}; return true; }

bool Apart::back(Body &r) {
  if (r.solids.size() != 1 || !r.faces.empty() || !r.edges.empty() || !r.verts.empty()) return false; int at = -1; auto &sh = r.solids[0].shells; std::vector<std::pair<int, int>> now; std::vector<std::vector<FaceUse>> out = sh;
  for (auto &L : lids) { std::vector<std::pair<int, int>> on; bool same = false; for (size_t s = 0; s < sh.size(); s++) for (size_t i = 0; i < sh[s].size(); i++) if (m.F[sh[s][i].f].surf == m.F[L.is].surf) { on.push_back({(int)s, (int)i}); if (sh[s][i].f == L.is) on = {on.back()}, same = true, i = sh[s].size(), s = sh.size() - 1; }
    if (on.empty()) return false; if (same) { if (at >= 0 && at != on[0].first) return false; at = on[0].first; out[at][on[0].second].f = L.was; continue; }
    std::map<std::pair<int, int>, std::vector<int>> to; if (on.size() == 1) to[on[0]] = L.loops; else for (int l : L.loops) { const V3 X = m.epoint(m.F[L.was].loops[l][0].e, 0.5); const V2 uv = project(m.ev().surf(m.F[L.is].surf), X); std::pair<int, int> p{-1, -1}; for (auto &q : on) if (m.locate(sh[q.first][q.second].f, X, uv, 1e-7 * size) > 0) p = q; if (p.first < 0) return false; to[p].push_back(l); }
    for (auto &q : to) { if (at >= 0 && at != q.first.first) return false; at = q.first.first; FaceUse &u = out[at][q.first.second]; const int S = u.f; Face G; { const Face &F = m.F[S]; G.surf = F.surf; G.tags = F.tags; G.loops.reserve(F.loops.size() + q.second.size()); G.loops = F.loops; for (int l : q.second) G.loops.push_back(m.F[L.was].loops[l]); } u.f = (int)m.F.size(); m.F.push_back(std::move(G));
      piece[S] = u.f; if (to.size() == 1 && on.size() == 1) m.heir[u.f] = {L.was, L.is, S}; const BBox a = m.ebox(S), &b = m.ebox(L.was); if (a.has(b.lo) && a.has(b.hi)) m.ebc[u.f] = a; } }
  if (at < 0) return false; std::vector<FaceUse> u = out[at]; u.insert(u.end(), off.begin(), off.end()); by_number(u, [](const FaceUse &q) { return q.f; });
  // the order in which the Boolean puts the faces of a shell
  const std::vector<Use> U = uses(m, u); if (U.size() % 2) return false; std::vector<int> from(u.size() + 1, 0), adj(U.size()); for (auto &q : U) from[q.face + 1]++; for (size_t i = 0; i < u.size(); i++) from[i + 1] += from[i]; std::vector<int> end(from.begin(), from.end() - 1); for (size_t i = 0; i < U.size(); i += 2) { if (U[i].e != U[i + 1].e || (i && U[i].e == U[i - 1].e)) return false; adj[end[U[i].face]++] = U[i + 1].face; adj[end[U[i + 1].face]++] = U[i].face; }
  std::vector<char> seen(u.size(), 0); std::vector<FaceUse> q; std::vector<int> st{0}; seen[0] = 1; while (!st.empty()) { const int k = st.back(); st.pop_back(); q.push_back(u[k]); for (int i = from[k]; i < from[k + 1]; i++) if (const int j = adj[i]; !seen[j]) seen[j] = 1, st.push_back(j); } if (q.size() != u.size()) return false;
  out[at] = q; r.solids[0].shells = out; return true; }

bool Apart::inside(const Body &r, const BBox &near) const {
  std::set<int> old, surf; for (auto &u : small.solids[0].shells[0]) old.insert(u.f), surf.insert(m.F[u.f].surf); BBox q = near; q.grow(1e-6 * size);
  for (auto &s : r.solids) for (auto &sh : s.shells) for (auto &u : sh) if (!old.count(u.f)) for (auto &l : m.F[u.f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; if (known.count(h.e)) continue; const bool a = corners.count(e.v0), z = corners.count(e.v1); BBox x; if (a || z) { if (!a) x.add(m.V[e.v0].x); if (!z) x.add(m.V[e.v1].x); if (a && z) x = e.box; } else x = e.box, x.grow(e.sag);      // an old edge that became shorter has one new end
      if (!(a && z && e.sag == 0)) for (int c = 0; c < 3; c++) if (x.lo[c] < q.lo[c] || x.hi[c] > q.hi[c]) return false; }
  return true; }
void Apart::remember() { for (auto &u : small.solids[0].shells[0]) for (auto &l : m.F[u.f].loops) for (auto &h : l) known.insert(h.e), corners.insert({m.E[h.e].v0, m.E[h.e].v1}); }

bool Apart::within(const Body &r, const BBox &near) const {
  const auto &sh = small.solids[0].shells[0]; if (r.solids.size() != 1 || r.solids[0].shells.size() != 1 || !r.faces.empty() || !r.edges.empty() || !r.verts.empty()) return false;
  { BBox a; for (auto &u : sh) a.add(m.ebox(u.f)); if (!(a.diag() > 0.99 * size)) return false; }      // the size gives the tolerances
  std::set<int> old, surf; std::map<int, std::vector<int>> at; for (auto &u : sh) { old.insert(u.f); surf.insert(m.F[u.f].surf); } for (int e : known) { at[m.E[e].v0].push_back(e); at[m.E[e].v1].push_back(e); }
  const auto in = [&](const BBox &x) { for (int c = 0; c < 3; c++) if (!(x.lo[c] >= near.lo[c] && x.hi[c] <= near.hi[c])) return false; return true; }; std::set<int> seen, now, there;
  // what is left of an old edge: from one of its corners, or between both
  const auto rest = [&](int e) { const Edge &E = m.E[e]; for (int v : {E.v0, E.v1}) { const auto it = at.find(v); if (it == at.end()) continue; for (int o : it->second) { bool on = true; double f; for (double t : {0.0, 0.25, 0.5, 0.75, 1.0}) on = on && m.eproject(o, m.epoint(e, t), f) < 1e-9 * size; if (on) return true; } } return false; };
  for (auto &u : r.solids[0].shells[0]) { now.insert(u.f); if (old.count(u.f)) continue; if (!surf.count(m.F[u.f].surf) && !in(m.fbox(u.f))) return false;
    for (auto &l : m.F[u.f].loops) for (auto &h : l) { there.insert(h.e); if (known.count(h.e) || !seen.insert(h.e).second) continue; const Edge &E = m.E[h.e]; BBox x = E.box; x.grow(E.sag); if (in(x)) continue; if (!rest(h.e)) return false; for (int v : {E.v0, E.v1}) if (BBox y; !corners.count(v)) { y.add(m.V[v].x); if (!in(y)) return false; } } }
  // an old edge that is gone was near, or a piece of it is left
  for (auto &u : sh) if (!now.count(u.f)) for (auto &l : m.F[u.f].loops) for (auto &h : l) { const Edge &E = m.E[h.e]; if (there.count(h.e)) continue; BBox x = E.box; x.grow(E.sag); if (in(x)) continue;
    bool part = false; for (int e : seen) { double f; part = part || m.eproject(h.e, m.epoint(e, 0.5), f) < 1e-9 * size; } if (!part) return false; }
  return true; }

void Apart::ordered(const Body &a, const Body &before, Body &r) const {
  std::map<int, int> face, surf, rank; for (auto &u : before.solids[0].shells[0]) rank.emplace(u.f, (int)rank.size()); for (auto &L : lids) if (const auto it = rank.find(L.is); it != rank.end()) rank.emplace(L.was, it->second); for (auto &x : piece) if (const auto it = rank.find(x.first); it != rank.end()) rank.emplace(x.second, it->second); const auto &sh = a.solids[0].shells[0]; for (size_t i = 0; i < sh.size(); i++) face[sh[i].f] = (int)i, surf.emplace(m.F[sh[i].f].surf, (int)i);
  auto &q = r.solids[0].shells[0]; const int n = (int)sh.size(); std::vector<std::pair<std::pair<int, int>, FaceUse>> k; for (auto &u : q) { const auto w = rank.find(u.f); const auto i = face.find(u.f), j = surf.find(m.F[u.f].surf); k.push_back({{i != face.end() ? i->second : j != surf.end() ? j->second : n, w == rank.end() ? n : w->second}, u}); }
  std::stable_sort(k.begin(), k.end(), [](const auto &x, const auto &y) { return x.first < y.first; }); for (size_t i = 0; i < q.size(); i++) q[i] = k[i].second;
  // the faces of a shape are listed by number: a piece that got its outlines back is younger than the pieces made after it
  std::map<int, int> made; for (auto &x : piece) made[x.second] = x.first; std::vector<std::pair<int, FaceUse *>> fresh; for (auto &u : q) if (!face.count(u.f)) { const auto w = made.find(u.f); fresh.push_back({w == made.end() ? u.f : w->second, &u}); } std::stable_sort(fresh.begin(), fresh.end(), [](const auto &x, const auto &y) { return x.first < y.first; });
  if (!std::is_sorted(fresh.begin(), fresh.end(), [](const auto &x, const auto &y) { return x.second->f < y.second->f; })) for (auto &x : fresh) { const int f = x.second->f, g = (int)m.F.size(); Face c = m.F[f]; m.F.push_back(std::move(c)); if (const auto it = m.heir.find(f); it != m.heir.end()) { const auto h = it->second; m.heir[g] = h; } x.second->f = g; } }

std::unique_ptr<Apart> part_near(Model &m, const Body &b, const std::vector<int> &edges, double size, BBox &near) {
  auto around = [&](const std::vector<int> &l) { BBox q; for (int e : l) { BBox x = m.E[e].box; x.grow(m.E[e].sag); q.add(x); } q.grow(8 * size); return q; }; near = around(edges); std::unique_ptr<Apart> A(new Apart(m)); if (!A->take(b, near)) return nullptr;
  // the edges that go on smoothly belong to the same parts, but can reach farther
  const BBox w = around(smooth_chain(m, A->small, edges)); BBox u = near; u.add(w); if (u.diag() > near.diag()) { near = u; A.reset(new Apart(m)); if (!A->take(b, near)) return nullptr; }
  A->remember(); return A; }
}  // namespace sc
