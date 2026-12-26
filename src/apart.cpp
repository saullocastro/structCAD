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

bool Apart::back(Body &r) const {
  if (r.solids.size() != 1 || !r.faces.empty() || !r.edges.empty() || !r.verts.empty()) return false; int at = -1; auto &sh = r.solids[0].shells; std::vector<std::pair<int, int>> now; std::vector<std::vector<FaceUse>> out = sh;
  for (auto &L : lids) { std::vector<std::pair<int, int>> on; bool same = false; for (size_t s = 0; s < sh.size(); s++) for (size_t i = 0; i < sh[s].size(); i++) if (m.F[sh[s][i].f].surf == m.F[L.is].surf) { on.push_back({(int)s, (int)i}); if (sh[s][i].f == L.is) on = {on.back()}, same = true, i = sh[s].size(), s = sh.size() - 1; }
    if (on.empty()) return false; if (same) { if (at >= 0 && at != on[0].first) return false; at = on[0].first; out[at][on[0].second].f = L.was; continue; }
    std::map<std::pair<int, int>, std::vector<int>> to; if (on.size() == 1) to[on[0]] = L.loops; else for (int l : L.loops) { const V3 X = m.epoint(m.F[L.was].loops[l][0].e, 0.5); const V2 uv = project(m.ev().surf(m.F[L.is].surf), X); std::pair<int, int> p{-1, -1}; for (auto &q : on) if (m.locate(sh[q.first][q.second].f, X, uv, 1e-7 * size) > 0) p = q; if (p.first < 0) return false; to[p].push_back(l); }
    for (auto &q : to) { if (at >= 0 && at != q.first.first) return false; at = q.first.first; FaceUse &u = out[at][q.first.second]; const int S = u.f; Face G; { const Face &F = m.F[S]; G.surf = F.surf; G.tags = F.tags; G.loops.reserve(F.loops.size() + q.second.size()); G.loops = F.loops; for (int l : q.second) G.loops.push_back(m.F[L.was].loops[l]); } u.f = (int)m.F.size(); m.F.push_back(std::move(G));
      if (to.size() == 1 && on.size() == 1) m.heir[u.f] = {L.was, L.is, S}; const BBox a = m.ebox(S), &b = m.ebox(L.was); if (a.has(b.lo) && a.has(b.hi)) m.ebc[u.f] = a; } }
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
}  // namespace sc
