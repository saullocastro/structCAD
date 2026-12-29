// Tags given by the user: on copies of the faces, and carried to a shape that was built again for other parameters.
#include "build.hpp"
namespace sc {
// The names that an extrusion, a revolution, a sweep or a loft gives to its faces come last: the first tag is the one of the user.
// If the user or a file gives one of these names, a second entry says so: the name after the character 1. It goes wherever the tag goes, and `shown` leaves it out of what Python sees. Sets of meshes need the difference.
static bool part_name(const std::string &s) { return s == "side" || s == "start" || s == "end"; }
void add_tag(std::vector<std::string> &t, const std::string &name, bool user) {
  auto has = [&](const std::string &s) { return std::find(t.begin(), t.end(), s) != t.end(); }; auto own = [](const std::string &s) { return part_name(s) || s[0] == GIVEN; };
  if (!name.empty() && name[0] == GIVEN) { if (!has(name)) t.push_back(name); return; }
  if (!has(name)) t.insert(part_name(name) ? std::find_if(t.begin(), t.end(), [](const std::string &s) { return s[0] == GIVEN; }) : std::find_if(t.begin(), t.end(), own), name);
  if (user && part_name(name) && !has(GIVEN + name)) t.push_back(GIVEN + name); }
std::vector<std::string> shown(const std::vector<std::string> &t) { std::vector<std::string> r; for (auto &s : t) if (s[0] != GIVEN) r.push_back(s); return r; }
std::vector<std::string> automatic(const std::vector<std::string> &t) { std::vector<std::string> r; for (auto &s : t) if (part_name(s) && std::find(t.begin(), t.end(), GIVEN + s) == t.end()) r.push_back(s); return r; }
Body tagged(Model &m, const Body &b, const std::string &name, const std::vector<int> *only) {
  Body r = b; std::map<int, int> done; auto add = [&](std::vector<std::string> &t) { add_tag(t, name); };
  auto face = [&](int f) { if (only && std::find(only->begin(), only->end(), f) == only->end()) return f; auto it = done.find(f); if (it != done.end()) return it->second; Face q = m.F[f]; add(q.tags); m.F.push_back(q); return done[f] = (int)m.F.size() - 1; };
  for (auto &s : r.solids) for (auto &sh : s.shells) for (auto &u : sh) u.f = face(u.f);
  for (int &f : r.faces) f = face(f);
  if (done.empty() && !only) for (int &e : r.edges) { Edge q = m.E[e]; add(q.tags); m.E.push_back(q); e = (int)m.E.size() - 1; }
  return r; }
// A tag belongs to an edge, and b and other shapes with this edge do not get it: so the edges are copied, and the faces whose outlines name them.
Body tagged_edges(Model &m, const Body &b, const std::string &name, const std::vector<int> &edges) {
  Body r = b; std::map<int, int> to, done; for (int e : edges) if (!to.count(e)) { Edge q = m.E.at(e); add_tag(q.tags, name); m.E.push_back(q); to[e] = (int)m.E.size() - 1; }
  auto edge = [&](int &e) { const auto it = to.find(e); if (it == to.end()) return false; e = it->second; return true; };
  auto face = [&](int f) { const auto it = done.find(f); if (it != done.end()) return it->second; Face q = m.F[f]; bool any = false; for (auto &l : q.loops) for (auto &h : l) any |= edge(h.e); if (any) { m.F.push_back(q); return done[f] = (int)m.F.size() - 1; } return done[f] = f; };
  for (auto &s : r.solids) for (auto &sh : s.shells) for (auto &u : sh) u.f = face(u.f);
  for (int &f : r.faces) f = face(f);
  for (int &e : r.edges) edge(e);
  return r; }

// The sides of a box are named by where they lie on it. In a cut they bound a recess from the other side: its floor is not the lowest face of anything. Copies, as a tool that lies wholly inside gives its own faces.
Body mk_cut_names(Model &m, const Body &r, const Body &a, const std::vector<Body> &tools) {
  static const std::set<std::string> names{"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}; auto named = [](const std::string &t) { return names.count(t) > 0; }; auto each = [](Body &b, auto f) { for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) f(u.f); for (int &i : b.faces) f(i); };
  std::set<int> from; for (auto t : tools) each(t, [&](int &f) { if (std::any_of(m.F[f].tags.begin(), m.F[f].tags.end(), named)) from.insert(m.F[f].surf); }); if (from.empty()) return r;
  Body A = a, q = r; each(A, [&](int &f) { from.erase(m.F[f].surf); }); std::map<int, int> to;
  each(q, [&](int &f) { if (!from.count(m.F[f].surf)) return; auto it = to.find(f); if (it == to.end()) { Face g = m.F[f]; g.tags.erase(std::remove_if(g.tags.begin(), g.tags.end(), named), g.tags.end()); m.F.push_back(g); const int n = (int)m.F.size() - 1; auto kept = [&](auto &c) { if (auto k = c.find(f); k != c.end()) { auto v = k->second; c.emplace(n, v); } }; kept(m.fc); kept(m.fbc); kept(m.uvc); it = to.emplace(f, n).first; } f = it->second; });
  return q; }

// The surface or curve is evaluated at the new parameters, and its points are looked for in the new shape. A face can have been divided there, so
// every entity that holds a good part of the points counts. If there is none, a single face in the same surface does.
std::vector<int> counterparts(const Model &a, bool face, int id, const std::vector<double> &p, const Model &m, const Body &b) {
  std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); const double L = m.bbox(b).diag(), tol = 1e-6 * L; Eval<double> E(a, p, nullptr, Eval<double>::Needed()); std::map<int, int> n; int most = 0; std::vector<int> r;
  auto fine = [](const V3 &x) { return std::isfinite(x.x + x.y + x.z); }; auto chosen = [&] { for (auto &q : n) most = std::max(most, q.second); for (auto &q : n) if (5 * q.second >= most) r.push_back(q.first); return r; };
  if (!face) { for (int i = 1; i < 16; i++) { V3 X; try { X = E.edge(id, i / 16.0); } catch (const std::exception &) { continue; } if (!fine(X)) continue; for (int e : es) { BBox q = m.E[e].box; q.grow(tol + 2 * m.E[e].sag); double f; if (q.has(X) && m.eproject(e, X, f) <= tol) n[e]++; } } return chosen(); }
  const Surf<double> &S = E.surf(a.F[id].surf); const Facets &q = a.facets(id); std::vector<V2> c; for (auto &t : q.t) c.push_back((q.uv[t[0]] + q.uv[t[1]] + q.uv[t[2]]) * (1 / 3.0)); auto lies = [&](const Surf<double> &G, const V3 &X, const V3 &k, V2 &uv) { bool in = true; return std::fabs(sdist(G, X, &uv, &in)) <= tol && in && norm(cross(G.normal(uv.u, uv.v), k)) < 1e-4; };
  for (size_t i = 0, d = 1 + c.size() / 60; i < c.size(); i += d) { const V3 X = S.eval<double>(c[i].u, c[i].v), k = S.normal(c[i].u, c[i].v); if (!fine(X)) continue; for (int f : fs) { BBox w = m.fbox(f); w.grow(tol); if (!w.has(X)) continue; const auto &G = m.ev().surf(m.F[f].surf); V2 uv; if (lies(G, X, k, uv) && m.locate(f, G.eval<double>(uv.u, uv.v), uv, tol) > 0) n[f]++; } }
  if (!n.empty()) return chosen();
  for (int f : fs) { const auto &G = m.ev().surf(m.F[f].surf); const Facets &w = m.facets(f); bool same = true; for (size_t i = 0, d = 1 + w.uv.size() / 8; i < w.uv.size() && same; i += d) { V2 uv; same = lies(S, w.x[i], G.normal(w.uv[i].u, w.uv[i].v), uv); } if (same) r.push_back(f); }
  if (r.size() > 1) r.clear();
  return r; }
}  // namespace sc
