// Blends of edges next to faces that two solids share. The solids are joined, the union is blended, and every solid gets its part back: a rounded convex edge takes material
// from the solids that are there, and what fills a concave edge belongs to the solid on its side of the shared face, continued. So a boss on a plate gets its foot blend, not the plate.
#include <algorithm>
#include "recess.hpp"
namespace sc {
namespace {
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("fillet: " + s); }
double content(Model &m, const Body &b) { double v = 0; for (auto &s : b.solids) for (auto &sh : s.shells) v += shell_volume(m, sh); return std::fabs(v); }
Body one(const Solid &s) { Body b; b.solids = {s}; return b; }
std::vector<Body> bodies(const std::vector<Solid> &S, const std::set<int> &which, bool in) { std::vector<Body> r; for (size_t i = 0; i < S.size(); i++) if ((which.count((int)i) > 0) == in) r.push_back(one(S[i])); return r; }
template <class F> void each_edge(Model &m, const Solid &s, F f) { for (auto &sh : s.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) f(u, h); }
std::vector<int> edges_of(Model &m, const Body &b) { std::set<int> r; for (auto &s : b.solids) each_edge(m, s, [&](const FaceUse &, const HE &h) { r.insert(h.e); }); return {r.begin(), r.end()}; }
struct Parts { std::vector<int> p; int root(int i) { while (p[i] != i) i = p[i] = p[p[i]]; return i; } explicit Parts(size_t n) : p(n) { for (size_t i = 0; i < n; i++) p[i] = (int)i; } void join(int i, int j) { p[root(i)] = root(j); } };

struct Shared {
  Model &m; const std::vector<Solid> S; const double L, tol; std::map<int, std::vector<int>> solids; std::vector<int> old;      // solids: of every face
  Shared(Model &m_, const std::vector<Solid> &s, double size) : m(m_), S(s), L(size), tol(1e-7 * size) { std::set<int> e; for (size_t i = 0; i < S.size(); i++) for (auto &sh : S[i].shells) for (auto &u : sh) { solids[u.f].push_back((int)i); for (auto &l : m.F[u.f].loops) for (auto &h : l) e.insert(h.e); } old.assign(e.begin(), e.end()); }
  V3 normal(const FaceUse &u, const V3 &X) const { const auto &s = m.ev().surf(m.F[u.f].surf); const V2 c = project(s, X); return s.normal(c.u, c.v) * double(u.sign); }
  // -1: concave, 1: convex, for an edge of the union
  int kind(const Body &U, int e) const {
    std::vector<std::pair<FaceUse, bool>> w; each_edge(m, U.solids[0], [&](const FaceUse &u, const HE &h) { if (h.e == e) w.push_back({u, h.rev}); }); if (w.size() != 2) fail("more than two faces of the joined solids meet at the edge at " + where(m.epoint(e, 0.5)));
    const V3 X = m.epoint(e, 0.5), t = m.etangent(e, 0.5) * ((w[0].second ? -1.0 : 1.0) * w[0].first.sign); return dot(cross(normal(w[0].first, X), normal(w[1].first, X)), t) > 0 ? 1 : -1; }
  // the solids that get the material which fills a concave edge of the union
  std::set<int> receivers(int e) const {
    const V3 X = m.epoint(e, 0.5); struct Use { int solid; FaceUse u; }; std::vector<Use> w; std::set<int> who, common;
    for (size_t i = 0; i < S.size(); i++) each_edge(m, S[i], [&](const FaceUse &u, const HE &h) { const Edge &E = m.E[h.e]; double z; BBox q = E.box; q.grow(E.sag + tol); if (h.e == e || (q.has(X) && m.eproject(h.e, X, z) <= tol)) { w.push_back({(int)i, u}); who.insert((int)i); if (solids.at(u.f).size() > 1) common.insert(u.f); } });
    if (who.size() < 2) return who; if (who.size() > 2 || common.size() != 1) fail("more than two solids meet at the edge at " + where(X) + ": blend the parts before fragment()");
    std::set<int> r = who; for (auto &a : w) if (common.count(a.u.f)) for (auto &c : w) if (c.solid == a.solid && !common.count(c.u.f)) { int same = 0; for (double t : {0.1, 0.5, 0.9}) { const V3 Y = m.epoint(e, t); same += dot(normal(a.u, Y), normal(c.u, Y)) > 0 && norm(cross(normal(a.u, Y), normal(c.u, Y))) < 1e-9; } if (same == 3) r.erase(a.solid); else if (same) fail("the shared face joins its neighbour smoothly at a part of the edge at " + where(X) + " only"); }      // the shared face, continued, is the other face of this solid
    return r; }
  // the material `fill` between two solids, divided by the plane of their common faces: the part on the side of b
  Body side(const Body &fill, int a, int b) const {
    int f = -1; double way = 0; for (auto &sh : S[b].shells) for (auto &u : sh) if (const auto &q = solids.at(u.f); std::count(q.begin(), q.end(), a)) { if (!m.flat(u.f)) fail("the face shared by two solids at " + where(m.epoint(m.F[u.f].loops[0][0].e, 0.5)) + " is curved and would have to be continued through the blend"); const auto &P = m.ev().surf(m.F[u.f].surf); if (f < 0) { f = u.f; way = -u.sign; continue; } const auto &Q = m.ev().surf(m.F[f].surf); if (norm(cross(P.normal(0, 0), Q.normal(0, 0))) > 1e-9 || std::fabs(sdist(Q, P.o)) > 1e-9 * L) fail("two solids that share faces in several planes both get a part of one blend, near " + where(P.o)); }
    if (f < 0) fail("one blend belongs to two solids without a common face"); const Surf<Expr> &s = m.surfs[m.F[f].surf]; const Expr R(4 * L); const E3 x = unit(s.ex), y = unit(s.ey - x * dot(s.ey, x)), n = unit(cross(s.ex, s.ey)) * Expr(way); std::vector<E3> p; const V3 c = (m.bbox(fill).lo + m.bbox(fill).hi) * 0.5; const E3 C(Expr(c.x), Expr(c.y), Expr(c.z)), o = C - n * dot(C - s.o, n);      // S[b] lies on the side of n
    for (int k = 0; k < 8; k++) p.push_back(o + x * (R * Expr(k & 1 ? 1.0 : -1.0)) + y * (R * Expr(k & 2 ? 1.0 : -1.0)) + n * (k & 4 ? R : Expr(0.0)));
    const Body H = mk_polyhedron(m, p, {{0, 2, 3, 1}, {4, 5, 7, 6}, {0, 1, 5, 4}, {2, 6, 7, 3}, {0, 4, 6, 2}, {1, 3, 7, 5}}); return mk_boolean(m, fill, H, BoolOp::Common); }

  std::vector<Solid> run(std::vector<int> chosen, const std::function<Body(const Body &, const Numbers &)> &blend) {
    std::vector<Solid> T = S; const std::set<int> was(old.begin(), old.end()); while (!chosen.empty()) {
      const Body U = mk_boolean_many(m, one(T[0]), bodies(T, {0}, false), BoolOp::Fuse); if (U.solids.size() != 1) fail("the solids that share faces cannot be joined to one"); const std::vector<int> now = edges_of(m, U); Numbers at; std::vector<int> mine;
      for (int e : chosen) { const int g = again(m, was, now, e, tol); if (g < 0) fail("the edge at " + where(m.epoint(e, 0.5)) + " vanishes when the solids that share faces are joined"); at[e] = g; mine.push_back(g); }
      const std::vector<int> chain = smooth_chain(m, U, mine, true); const std::set<int> sharp(chain.begin(), chain.end()); for (auto &q : at) if (!sharp.count(q.second)) fail("the faces of two solids continue each other at the edge at " + where(m.epoint(q.first, 0.5)) + ", so their union has nothing to blend there: for a groove blend the parts before fragment()");
      // blends that meet go together. Of the others only those whose solids do not touch: the solid that gets material is what the union has beyond the others
      Parts P(chain.size()); std::map<int, int> first; for (size_t i = 0; i < chain.size(); i++) for (int v : {m.E[chain[i]].v0, m.E[chain[i]].v1}) P.join((int)i, first.emplace(v, (int)i).first->second);
      struct Group { std::set<int> get; std::vector<int> edges; bool cuts = false; }; std::map<int, Group> groups; for (size_t i = 0; i < chain.size(); i++) { Group &g = groups[P.root((int)i)]; g.edges.push_back(chain[i]); if (kind(U, chain[i]) > 0) g.cuts = true; else for (int s : receivers(chain[i])) g.get.insert(s); }
      auto touch = [&](int a, int b) { for (auto &q : solids) if (q.second.size() > 1 && std::count(q.second.begin(), q.second.end(), a) && std::count(q.second.begin(), q.second.end(), b)) return true; return false; };
      std::set<int> get, go; bool cuts = false; for (auto &q : groups) { bool free = true; for (int a : q.second.get) for (int b : get) if (a == b || touch(a, b)) free = false; if (!free) continue; get.insert(q.second.get.begin(), q.second.get.end()); go.insert(q.second.edges.begin(), q.second.edges.end()); cuts = cuts || q.second.cuts; }
      Numbers some; std::vector<int> left; for (auto &q : at) if (go.count(q.second)) some.insert(q); else left.push_back(q.first); if (some.empty()) fail("internal: no edge of a group was chosen"); const Body R = blend(U, some); if (R.solids.size() != 1) fail("the blend divides the solid");
      if (cuts) for (size_t i = 0; i < T.size(); i++) if (!get.count((int)i)) { const Body q = mk_boolean(m, one(T[i]), R, BoolOp::Common); if (q.solids.size() != 1) fail("the blend divides or removes one of the solids, near " + where((m.bbox(one(T[i])).lo + m.bbox(one(T[i])).hi) * 0.5)); T[i] = q.solids[0]; }
      if (!get.empty()) {
        // the shared face and the one that continues it were divided by the edge, which is no border any more
        SeamMerge seam; for (auto &q : some) seam.at.insert({m.E[q.first].v0, m.E[q.first].v1, m.E[q.second].v0, m.E[q.second].v1}); for (size_t i = 0; i < T.size(); i++) if (!get.count((int)i)) { seam.any = false; const Body q = mk_unify(m, one(T[i]), &seam); if (seam.any && q.solids.size() == 1) T[i] = q.solids[0]; }
        const std::vector<Body> rest = bodies(T, get, false); const Body all = rest.empty() ? R : mk_boolean_many(m, R, rest, BoolOp::Cut); std::set<int> done;
        for (auto &c : all.solids) { std::vector<int> in; for (int i : get) { const V3 X = inner(T[i]); if (m.classify(c, X, 0) > 0) in.push_back(i); } if (in.empty() || in.size() > 2) fail("the blend belongs to " + std::string(in.empty() ? "none" : "more than two") + " of the solids that share faces, near " + where((m.bbox(one(c)).lo + m.bbox(one(c)).hi) * 0.5));
          for (int i : in) if (!done.insert(i).second) fail("internal: a solid was found twice"); if (in.size() == 1) { T[in[0]] = c; continue; }
          const int a = in[0], b = in[1]; const Body fill = mk_boolean_many(m, one(c), {one(T[a]), one(T[b])}, BoolOp::Cut), part = side(fill, a, b); std::vector<Body> off{one(T[b])}; for (auto &s : part.solids) off.push_back(one(s)); const Body A = mk_boolean_many(m, one(c), off, BoolOp::Cut); if (A.solids.size() != 1) fail("a solid would be divided by the blend"); const Body B = mk_boolean(m, one(c), A, BoolOp::Cut); if (B.solids.size() != 1) fail("a solid would be divided by the blend"); T[a] = A.solids[0]; T[b] = B.solids[0]; }
        if (done.size() != get.size()) fail("one of the solids that share faces was lost"); }
      double v = 0; for (auto &s : T) v += content(m, one(s)); if (std::fabs(v / content(m, R) - 1) > 1e-9) fail("the solids do not fill the blended union"); chosen = left; }
    return T; }
  // a point inside, a little below a face
  V3 inner(const Solid &s) const { for (double d : {1e-3, 1e-4, 1e-5}) for (auto &sh : s.shells) for (auto &u : sh) { const V2 c = m.interior_uv(u.f); const auto &q = m.ev().surf(m.F[u.f].surf); const V3 X = q.eval<double>(c.u, c.v) - q.normal(c.u, c.v) * (u.sign * d * L); if (m.classify(s, X, 0) > 0) return X; } fail("internal: no point inside a solid"); }
};
}  // namespace

bool shares_faces(const Body &b) { std::set<int> f; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) if (!f.insert(u.f).second) return true; return false; }

Body over_shared(Model &m, const Body &b, const std::vector<int> &edges, const std::function<Body(const Body &, const Numbers &)> &blend) {
  std::map<int, int> of; Parts P(b.solids.size()); std::map<int, std::set<int>> at; for (size_t i = 0; i < b.solids.size(); i++) each_edge(m, b.solids[i], [&](const FaceUse &u, const HE &h) { P.join((int)i, of.emplace(u.f, (int)i).first->second); at[h.e].insert((int)i); });
  std::map<int, std::vector<int>> sets; for (int e : edges) { const auto it = at.find(e); if (it == at.end()) fail("an edge does not belong to the solid"); const int r = P.root(*it->second.begin()); for (int i : it->second) if (P.root(i) != r) fail("solids that only touch at the edge at " + where(m.epoint(e, 0.5)) + " cannot be blended there"); sets[r].push_back(e); }
  Body R = b; for (auto &q : sets) { std::vector<int> who; std::vector<Solid> s; for (size_t i = 0; i < b.solids.size(); i++) if (P.root((int)i) == q.first) who.push_back((int)i), s.push_back(b.solids[i]); Body all; all.solids = s;
    if (s.size() == 1) { Numbers same; for (int e : q.second) same[e] = e; const Body r = blend(all, same); if (r.solids.size() != 1) fail("the blend divides the solid"); R.solids[who[0]] = r.solids[0]; continue; }
    const std::vector<Solid> t = Shared(m, s, m.bbox(all).diag()).run(q.second, blend); Body F = mk_boolean_many(m, one(t[0]), bodies(t, {0}, false), BoolOp::Fragment); if (F.solids.size() != t.size()) fail("the blended solids could not be joined at their common faces");
    // the solids in their old order, by a point inside
    std::set<int> done; for (size_t i = 0; i < t.size(); i++) { const V3 X = Shared(m, {t[i]}, m.bbox(all).diag()).inner(t[i]); for (size_t k = 0; k < F.solids.size(); k++) if (!done.count((int)k) && m.classify(F.solids[k], X, 0) > 0) { R.solids[who[i]] = F.solids[k]; done.insert((int)k); break; } } if (done.size() != t.size()) fail("internal: a solid was lost"); }
  return R; }
}  // namespace sc
