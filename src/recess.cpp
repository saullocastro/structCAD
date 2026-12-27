// Blends that run into holes, pockets, slots, bosses or ribs made before them. The feature is taken away, its neighbours are continued across it, the blend is made
// there, and the feature is cut or added again with its walls continued through the blend: the result is that of the other order, first the blend and then the feature.
#include <algorithm>
#include <unordered_set>
#include "recess.hpp"
namespace sc {
namespace {
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("fillet: " + s); }
double content(Model &m, const Body &b) { double v = 0; for (auto &s : b.solids) for (auto &sh : s.shells) v += shell_volume(m, sh); return std::fabs(v); }
struct Around {
  Model &m; const Body &b; std::map<int, int> sign; std::map<int, std::vector<int>> ef; const double L, tol;
  Around(Model &m_, const Body &b_) : m(m_), b(b_), L(m_.bbox(b_).diag()), tol(1e-9 * L) {
    for (auto &sh : b.solids[0].shells) for (auto &u : sh) { sign[u.f] = u.sign; for (auto &l : m.F[u.f].loops) for (auto &h : l) ef[h.e].push_back(u.f); } }
  int other(int e, int f) const { const auto &q = ef.at(e); return q.size() != 2 || q[0] == q[1] ? -1 : q[0] == f ? q[1] : q[0]; }
  V3 outward(int f, const V3 &X) const { const auto &s = m.ev().surf(m.F[f].surf); V2 c = project(s, X); return s.normal(c.u, c.v) * double(sign.at(f)); }
  // 1: convex, -1: concave, 0: smooth, 2: it changes on the way
  int kind(int e) const {
    const auto &q = ef.at(e); if (q.size() != 2 || q[0] == q[1]) return 0; bool rev = false; for (auto &l : m.F[q[0]].loops) for (auto &h : l) if (h.e == e) rev = h.rev; int k = 5;
    for (double t : {0.13, 0.5, 0.83}) { const V3 X = m.epoint(e, t), T = unit(m.etangent(e, t)) * (rev ? -1.0 : 1.0) * double(sign.at(q[0])), a = outward(q[0], X), c = outward(q[1], X); const double s = dot(cross(a, c), T); const int z = std::fabs(s) < 1e-6 ? 0 : s > 0 ? 1 : -1; if (k == 5) k = z; else if (k != z) k = 2; }
    return k; }
  bool ring(int f, int e) const {      // is the edge on a closed outline inside the face?
    const auto &lo = m.F[f].loops; for (size_t i = 1; i < lo.size(); i++) for (auto &h : lo[i]) if (h.e == e) { const auto uv = m.face_uv(f, false); const V2 d = uv[i].front() - uv[i].back(); double span = 0; for (auto &p : uv[i]) span = std::max(span, std::hypot(p.u - uv[i][0].u, p.v - uv[i][0].v)); return std::hypot(d.u, d.v) < 0.5 * span; }
    return false; }
  // the faces of a feature that holds h; empty if it is none. sgn: 1 for a recess, whose borders are convex, -1 for something that stands on the part
  std::set<int> grow(int h, const std::set<int> &keep, const std::set<int> &edges, int how, int &sgn) const {
    std::set<int> H{h}; std::vector<int> q{h}; std::vector<int> rim; bool shaped = how == 0; while (!q.empty()) { const int f = q.back(); q.pop_back(); if (!m.flat(f)) shaped = true; for (auto &l : m.F[f].loops) for (auto &x : l) { const int g = other(x.e, f); if (g < 0) { if (ef.at(x.e).size() == 2 && ef.at(x.e)[0] == ef.at(x.e)[1]) continue; return {}; } if (H.count(g)) continue;
        const int k = kind(x.e); if (how == 0 ? ring(g, x.e) : k != 0 && k != -how) { rim.push_back(x.e); continue; } if (keep.count(g) || H.size() > 200) return {}; H.insert(g); q.push_back(g); if (k == -how) shaped = true; } }
    if (!shaped) return {};                                 // flat faces without a corner between them: an end of the part
    sgn = 0; for (int e : rim) { if (H.count(ef.at(e)[0]) && H.count(ef.at(e)[1])) continue; const int k = kind(e); if ((k != 1 && k != -1) || (sgn && k != sgn)) return {}; sgn = k; }
    if (!sgn || H.size() >= sign.size()) return {}; for (int f : H) for (auto &l : m.F[f].loops) for (auto &x : l) if (edges.count(x.e)) return {}; return H; }
  // the feature with all features of the same kind that border on it
  bool widen(std::set<int> &H, const std::set<int> &keep, const std::set<int> &edges, int sgn) const {
    std::set<int> stop = keep, next; stop.insert(H.begin(), H.end()); for (int f : H) for (auto &l : m.F[f].loops) for (auto &x : l) if (const int g = other(x.e, f); g >= 0 && !stop.count(g)) next.insert(g);
    const size_t n = H.size(); for (int g : next) if (!H.count(g)) for (int how : {0, 1, -1}) { int s = 0; const auto G = grow(g, stop, edges, how, s); if (G.empty() || s != sgn || G.size() + H.size() + keep.size() >= sign.size()) continue; H.insert(G.begin(), G.end()); break; }
    return H.size() > n; }
};
// The volume of a feature whose borders are whole outlines of its neighbours: its own faces and a lid on every neighbour
bool lidded(Model &m, const Body &b, const std::set<int> &H, Body &r) {
  std::set<int> mine; for (int f : H) for (auto &l : m.F[f].loops) for (auto &h : l) mine.insert(h.e); std::vector<int> all(H.begin(), H.end());
  for (auto &sh : b.solids[0].shells) for (auto &u : sh) if (!H.count(u.f)) { const Face F = m.F[u.f]; for (auto &l : F.loops) { size_t n = 0; for (auto &h : l) n += mine.count(h.e); if (!n) continue; if (n < l.size()) return false; auto q = l; std::reverse(q.begin(), q.end()); for (auto &h : q) h.rev = !h.rev; all.push_back(m.add_face(F.surf, {q}, F.tags)); } }
  r = mk_solid(m, all); return r.solids.size() == 1; }
// An end of a blend in the plane of a wall is right; one that looks the other way stands below a notch that is less deep than the blend
void no_ledge(Model &m, const Body &b, const Body &R) {
  std::map<int, int> old; for (auto &sh : b.solids[0].shells) for (auto &u : sh) old[u.f] = u.sign; const double tol = 1e-8 * m.bbox(b).diag();
  for (auto &s : R.solids) for (auto &sh : s.shells) for (auto &u : sh) { if (old.count(u.f) || !m.F[u.f].tags.empty()) continue; const auto &S = m.ev().surf(m.F[u.f].surf); const V2 c = m.interior_uv(u.f); const V3 X = S.eval<double>(c.u, c.v), n = S.normal(c.u, c.v) * double(u.sign); bool flush = false;
    for (auto &q : old) if (!flush && m.flat(q.first)) { const auto &Q = m.ev().surf(m.F[q.first].surf); flush = std::fabs(sdist(Q, X)) < tol && dot(Q.normal(0, 0), n) * q.second > 1 - 1e-9; }
    // and its corners lie on the outline of that plane: behind a pocket in the middle of the blend they do not
    if (flush) for (auto &l : m.F[u.f].loops) for (auto &h : l) { const V3 Y = m.V[m.E[h.e].v0].x; bool on = false; for (auto &q : old) if (!on && m.flat(q.first) && std::fabs(sdist(m.ev().surf(m.F[q.first].surf), X)) < tol) for (auto &k : m.F[q.first].loops) for (auto &g : k) { double w; if (!on) on = m.eproject(g.e, Y, w) < tol; } flush = flush && on; }
    if (!flush) fail("the blend would leave a ledge at the end of a piece of the edge, near " + where(X)); } }
// Part of a blend that is left above the opening of a recess, or a gap below something that stands on the part, shows as a face on the surface of the opening that looks the wrong way
void overhang(Model &m, const Body &R, const std::map<int, int> &base) { for (auto &sh : R.solids[0].shells) for (auto &u : sh) { const auto i = base.find(m.F[u.f].surf); if (i != base.end() && i->second != u.sign) fail("the walls of the feature cannot be continued through the blend"); } }
// A tool that covers the mouth of a hole leaves a lid on it, and a blend that hangs over the border of a neighbour has an underside there: faces in the plane of the neighbour, but turned round
void covered(Model &m, const Body &b, const Body &R, const std::set<int> &keep) {
  std::set<int> old; for (auto &sh : b.solids[0].shells) for (auto &u : sh) old.insert(u.f); const double tol = 1e-8 * m.bbox(b).diag();
  for (auto &s : R.solids) for (auto &sh : s.shells) for (auto &u : sh) if (!old.count(u.f) && m.flat(u.f)) { const auto &S = m.ev().surf(m.F[u.f].surf); const V2 c = m.interior_uv(u.f); const V3 X = S.eval<double>(c.u, c.v), n = S.normal(c.u, c.v) * double(u.sign);
    for (auto &h : b.solids[0].shells) for (auto &q : h) if (keep.count(q.f) && m.flat(q.f)) { const auto &Q = m.ev().surf(m.F[q.f].surf); if (std::fabs(sdist(Q, X)) < tol && dot(Q.normal(0, 0), n) * q.sign < -1 + 1e-9) fail("the blend hangs over the border of a face or the mouth of a hole at " + where(X)); } } }
}  // namespace

bool interrupted(Model &m, const Body &b, const std::vector<int> &edges) {
  if (b.solids.size() != 1 || edges.empty()) return false; std::vector<int> v; v.reserve(2 * edges.size()); for (int e : edges) if (m.E[e].v0 != m.E[e].v1) v.push_back(m.E[e].v0), v.push_back(m.E[e].v1);
  std::sort(v.begin(), v.end()); bool closed = true; for (size_t i = 0; i < v.size() && closed; i++) closed = (i && v[i - 1] == v[i]) || (i + 1 < v.size() && v[i + 1] == v[i]); if (closed) return false;      // no open ends
  auto turns = [&](int x) { return std::upper_bound(v.begin(), v.end(), x) - std::lower_bound(v.begin(), v.end(), x) > 1; };      // the blend goes on along another edge of the selection
  const std::unordered_set<int> S(edges.begin(), edges.end()); const auto &shells = b.solids[0].shells;
  std::unordered_map<int, std::pair<int, int>> ef; for (auto &sh : shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) { auto q = ef.emplace(h.e, std::make_pair(u.f, -1)); if (!q.second && q.first->second.first != u.f) q.first->second.second = u.f; }
  auto key = [&](const std::pair<int, int> &q) { const long long s = m.F[q.first].surf, t = m.F[q.second].surf; return std::min(s, t) << 32 | std::max(s, t); };
  std::unordered_map<long long, std::vector<int>> on; std::vector<long long> keys; for (int e : S) { const auto it = ef.find(e); if (it != ef.end() && it->second.second >= 0 && on.emplace(key(it->second), std::vector<int>()).second) keys.push_back(key(it->second)); }
  for (auto &q : ef) if (q.second.second >= 0) { const auto it = on.find(key(q.second)); if (it != on.end()) it->second.push_back(q.first); }
  std::unordered_map<int, std::vector<int>> vf; auto at = [&](int v) -> const std::vector<int> & { if (vf.empty()) for (auto &q : ef) for (int w : {m.E[q.first].v0, m.E[q.first].v1}) for (int f : {q.second.first, q.second.second}) if (f >= 0) { auto &r = vf[w]; if (std::find(r.begin(), r.end(), f) == r.end()) r.push_back(f); } return vf[v]; };
  // a face that cuts the edge at its end, not one that goes on along it, as the other half of a cylinder
  auto across = [&](int f, int v, const std::vector<int> &q) { for (int e : q) if (m.E[e].v0 == v || m.E[e].v1 == v) { const auto &s = m.ev().surf(m.F[f].surf); const V2 c = project(s, m.V[v].x); return std::fabs(dot(s.normal(c.u, c.v), unit(m.etangent(e, m.E[e].v0 == v ? 0 : 1)))) > 1e-6; } return false; };
  std::sort(keys.begin(), keys.end()); for (long long k : keys) { std::vector<int> &P = on[k]; std::sort(P.begin(), P.end()); std::map<int, int> ends; for (int e : P) ends[m.E[e].v0]++, ends[m.E[e].v1]++; int open = 0; std::set<int> walls; std::set<int> own; for (int e : P) own.insert({ef[e].first, ef[e].second});
    for (auto &v : ends) if (v.second == 1) { open++; if (m.E[P[0]].curve < 0 || m.curves[m.E[P[0]].curve].type != CT::Line) for (int f : at(v.first)) if (!own.count(f) && across(f, v.first, P) && !walls.insert(f).second && open == 2 && ends.size() == P.size() + 1) return true; }
    if (open <= 2) continue;
    // pieces of one curve, or different edges that happen to lie on the same two surfaces, as where a plane cuts a cylinder twice
    for (int e : P) if (S.count(e)) for (int g : P) if (g != e) for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) {
      const int x = i ? m.E[e].v1 : m.E[e].v0, w = j ? m.E[g].v1 : m.E[g].v0; if (x == w || turns(x) || turns(w)) continue; const V3 z = unit(m.V[w].x - m.V[x].x); if (dot(z, m.etangent(e, i)) * (i ? 1 : -1) > 0.3 * norm(m.etangent(e, i)) && dot(z, m.etangent(g, j)) * (j ? -1 : 1) > 0.3 * norm(m.etangent(g, j))) return true; } }
  return false; }

// A curved edge that comes a little over the border of a blend made in place or with tools makes a sliver which the Boolean loses, so such an edge of
// the faces that carry the blends may not change
Body clear_of_edges(Model &m, const Body &b, const std::vector<int> &chosen, Body R) {
  std::unordered_set<int> kept, lost; for (auto &t : R.solids) for (auto &sh : t.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) if (m.E[h.e].sag > 0) kept.insert(h.e);
  for (auto &t : b.solids) for (auto &sh : t.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) if (m.E[h.e].sag > 0 && !kept.count(h.e)) lost.insert(h.e); for (int e : chosen) lost.erase(e); if (lost.empty()) return R;
  const std::vector<int> edges = smooth_chain(m, b, chosen);
  std::set<int> ends, fs, now; const std::set<int> S(edges.begin(), edges.end()); for (int e : edges) ends.insert(m.E[e].v0), ends.insert(m.E[e].v1);
  for (auto &s : R.solids) for (auto &sh : s.shells) for (auto &u : sh) fs.insert(u.f); std::vector<int> gone; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) if (!fs.count(u.f)) { bool carries = false; for (auto &l : m.F[u.f].loops) for (auto &h : l) carries = carries || S.count(h.e); if (carries) gone.push_back(u.f); }
  std::vector<int> at; for (int f : gone) for (auto &l : m.F[f].loops) for (auto &h : l) if (const Edge &E = m.E[h.e]; !S.count(h.e) && E.sag > 0 && (ends.count(E.v0) || ends.count(E.v1))) at.push_back(h.e);
  std::sort(at.begin(), at.end()); at.erase(std::unique(at.begin(), at.end()), at.end()); std::set<int> beside; if (!at.empty()) for (int e : smooth_chain(m, b, at)) beside.insert(e);      // where the blends end, also beyond a seam
  std::set<int> curved; for (int f : gone) for (auto &l : m.F[f].loops) for (auto &h : l) if (const Edge &E = m.E[h.e]; E.sag > 0 && !beside.count(h.e) && !S.count(h.e) && !ends.count(E.v0) && !ends.count(E.v1)) curved.insert(h.e); if (curved.empty()) return R;
  for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) now.insert(h.e); for (int e : curved) if (!now.count(e)) fail("the radius is too large: the blend runs over the edge at " + where(m.epoint(e, 0.5))); return R; }

// The same recess as cylinders that go on through the whole solid, or on one side of a flat floor, if it consists of holes: their walls need not be continued through corners that no offset can
// move, as where an inclined hole leaves the plate and cuts the wall beside it. Empty if such a cylinder would cut anything else of the solid, or if together they are not all of the recess
std::vector<Body> bores(Model &m, const Body &one, const std::set<int> &walls, const Body &b) {
  std::vector<Body> T; std::vector<Surf<double>> have; const BBox box = m.bbox(b); const double L = box.diag(), tol = 1e-9 * L, V = content(m, b);
  for (int i : walls) { const Surf<double> s = m.ev().surf(i); if (s.type == ST::Plane) continue; if (s.type != ST::Cone || s.b != 0 || !(s.a > 0)) return {};
    const auto same = [&](const Surf<double> &q) { const V3 d = s.o - q.o; return std::fabs(s.a - q.a) < tol && norm(cross(d, q.ez)) < tol && norm(cross(s.ez, q.ez)) < 1e-9; }; if (std::any_of(have.begin(), have.end(), same)) continue; have.push_back(s);
    const Surf<Expr> S = m.surfs[i]; const double z = dot((box.lo + box.hi) * 0.5 - s.o, s.ez), h = L + 2 * s.a; const E3 x = S.ex; bool made = false;
    const auto put = [&](const Expr &z0, const Expr &z1) { const Body t = mk_frustum(m, S.o + S.ez * z0, S.ez, &x, S.a, S.a, z1 - z0, false); made = !(content(m, mk_boolean(m, t, b, BoolOp::Common)) > 1e-9 * V); if (made) T.push_back(t); return made; };
    if (put(Expr(z - h), Expr(z + h))) continue;
    for (int k : walls) { const Surf<double> p = m.ev().surf(k); if (made || p.type != ST::Plane || norm(cross(cross(p.ex, p.ey), s.ez)) > 1e-9 * norm(cross(p.ex, p.ey)) || std::fabs(dot(p.o - s.o, s.ez) - z) > 0.9 * h) continue; const E3 o = m.surfs[k].o; const Expr f = dot(o - S.o, S.ez); if (!put(f, Expr(z + h))) put(Expr(z - h), f); }
    if (!made) return {}; }
  Body rest = one; for (auto &t : T) rest = mk_boolean(m, rest, t, BoolOp::Cut);
  if (T.empty() || content(m, rest) > 1e-9 * V) return {}; return T; }

Body over_features(Model &m, const Body &b, const std::vector<int> &edges, double size, const std::function<Body(const Body &, const Numbers &, const Numbers &)> &run, const Body *doubtful) {
  // An edge that a feature interrupts is made as one: blends of its pieces would end in the planes of the walls, also beyond them, and leave ledges there
  const bool split = doubtful || (b.solids.size() == 1 && b.faces.empty() && interrupted(m, b, edges)); if (doubtful && (b.solids.size() != 1 || !b.faces.empty())) return *doubtful; std::exception_ptr first; std::string why = split ? doubtful ? "something else comes into the space of the blend" : "the edge is interrupted" : "";
  if (!split) try { return run(b, {}, {}); } catch (const std::invalid_argument &) { if (b.solids.size() != 1 || !b.faces.empty()) throw; first = std::current_exception(); }
  const char *note = "; made without the features next to the edges, which are cut or added again: ";
  auto inner = [&] { return why.compare(0, 10, "defeature:") == 0; };      // which faces could not be continued: about the attempt, not about the part of the user
  auto last = [&]() -> Body { if (first) { try { std::rethrow_exception(first); } catch (const std::invalid_argument &x) { if (why.empty() || inner()) throw; throw std::invalid_argument(x.what() + (note + why)); } }
    if (doubtful) fail(why); Body R; try { R = run(b, {}, {}); no_ledge(m, b, R); } catch (const std::invalid_argument &x) { if (inner()) throw; throw std::invalid_argument(x.what() + (note + why)); }
    return R; };
  {
    const Around A(m, b); const std::vector<int> chain = smooth_chain(m, b, edges, true); const std::set<int> S(chain.begin(), chain.end()); std::set<int> keep; std::vector<int> concave; for (int e : chain) if (A.ef.count(e)) { for (int f : A.ef.at(e)) keep.insert(f); if (A.kind(e) != 1) concave.push_back(e); }
    // what stands next to the edges, by its distance
    struct Feature { double d; int sgn; std::set<int> faces; }; std::vector<Feature> all; std::set<std::pair<int, int>> tried;
    for (int f : keep) for (auto &l : m.F[f].loops) for (auto &x : l) { if (S.count(x.e)) continue; const int h = A.other(x.e, f); if (h < 0 || keep.count(h)) continue; double d = 1e300; const Edge &E = m.E[x.e];
          for (int e : chain) { BBox q = m.E[e].box; q.grow(m.E[e].sag + E.sag + 4 * size); if (!q.hits(E.box)) continue; double w; for (int i = 0; i <= 24; i++) { const V3 X = m.epoint(x.e, i / 24.0); if (q.has(X)) d = std::min(d, m.eproject(e, X, w)); } }
          if (d > 4 * size) continue; for (int how : {0, 1, -1}) { int s = 0; bool known = false; for (auto &q : all) if (q.faces.count(h)) q.d = std::min(q.d, d), known = true; if (known) break; if (!tried.insert({h, how}).second) continue; const auto H = A.grow(h, keep, S, how, s); if (!H.empty()) all.push_back({d, s, H}); } }
    if (doubtful && (all.empty() || all[0].d > size)) { covered(m, b, *doubtful, keep); return *doubtful; } if (all.empty()) return last(); std::sort(all.begin(), all.end(), [](const Feature &p, const Feature &q) { return p.d < q.d; });
    // first only those that the blends certainly meet, then all that they can meet
    std::vector<size_t> upto; for (double k : {1.0, 4.0}) { size_t n = 0; while (n < all.size() && all[n].d <= k * size * (1 + 1e-9)) n++; if (n && (upto.empty() || upto.back() != n)) upto.push_back(n); }
    std::string left;                                       // a feature that stays, because its neighbours cannot be continued
    for (size_t n : upto) try {
      left.clear();
      Body U = b; std::map<int, int> face, edge; for (auto &q : A.sign) face[q.first] = q.first; for (int e : edges) edge[e] = e; std::map<int, int> rest; for (auto &q : A.ef) if (!S.count(q.first)) rest[q.first] = q.first; std::vector<std::pair<int, Body>> plug; std::vector<std::set<int>> walls; std::set<int> corners;      // of the features
      for (size_t i = 0; i < n; i++) { std::set<int> H; for (int f : all[i].faces) if (face[f] >= 0) H.insert(face[f]); if (H.empty()) continue; std::map<int, int> to, te; Body V, P; const bool cut = all[i].sgn > 0; const std::string kept = left;
        bool made = false; for (int more = 0; !made; more++) { to.clear(); te.clear(); V = P = Body(); try { V = mk_without(m, U, H, to, &te); if (V.solids.size() != 1 || !((content(m, V) - content(m, U)) * all[i].sgn > 1e-12 * content(m, U))) break; if (!lidded(m, U, H, P)) P = mk_boolean(m, cut ? V : U, cut ? U : V, BoolOp::Cut); made = true; }
          catch (const std::exception &x) { if (!more) left = why = x.what(); }      // an end of the part, which only looks like the wall of a hole
          // together with what it hangs together with: the bore below a counterbore, the next of two holes that meet
          if (!made && (more > 2 || !A.widen(all[i].faces, keep, S, all[i].sgn))) break; if (!made) { H.clear(); for (int f : all[i].faces) if (face[f] >= 0) H.insert(face[f]); } else if (more) left = why = kept; }
        if (!made) continue;
        for (auto &q : face) if (q.second >= 0) q.second = to.at(q.second); for (auto *w : {&edge, &rest}) for (auto &q : *w) { const auto it = te.find(q.second); if (it != te.end()) q.second = it->second; }
        for (int f : H) for (auto &l : m.F[f].loops) for (auto &h : l) corners.insert({m.E[h.e].v0, m.E[h.e].v1}); plug.push_back({all[i].sgn, P}); walls.emplace_back(); for (int f : all[i].faces) walls.back().insert(m.F[f].surf); U = V; }
      if (plug.empty()) continue;
      { std::vector<int> f0, f1; std::map<int, int> en, fn; auto list = [&](std::vector<int> &l) { for (auto &sh : U.solids[0].shells) for (auto &u : sh) l.push_back(u.f); }; list(f0); U = mk_joined(m, U, corners, en); list(f1); if (!en.empty()) { for (size_t i = 0; i < f0.size(); i++) fn[f0[i]] = f1[i]; for (auto &q : face) if (q.second >= 0) q.second = fn.at(q.second); for (auto *w : {&edge, &rest}) for (auto &q : *w) { const auto it = en.find(q.second); if (it != en.end()) q.second = it->second; } } }
      { std::set<int> on; for (auto &q : edge) on.insert(q.second); const auto now = smooth_chain(m, U, {on.begin(), on.end()}, true); on.insert(now.begin(), now.end()); for (auto &q : rest) if (on.count(q.second)) fail("only a part of the edge was chosen, and without the feature that divides it, it would be one with the part at " + where(m.epoint(q.first, 0.5))); }
      const Body R0 = run(U, edge, face); if (!left.empty()) no_ledge(m, U, R0); std::set<int> was; std::vector<std::pair<BBox, std::array<V3, 3>>> pts; for (auto &sh : U.solids[0].shells) for (auto &u : sh) was.insert(u.f); if (R0.solids.size() != 1) fail("the blend divides the solid");
      for (auto &sh : R0.solids[0].shells) for (auto &u : sh) if (!was.count(u.f)) { const auto &t = m.F[u.f].tags; if (!std::count(t.begin(), t.end(), "fillet") && !std::count(t.begin(), t.end(), "chamfer")) continue; const auto &q = m.facets(u.f); for (auto &t : q.t) { BBox a; for (int k : t) a.add(q.x[k]); pts.push_back({a, {q.x[t[0]], q.x[t[1]], q.x[t[2]]}}); } }      // long triangles pass over the feature without a corner there
      std::map<int, int> base; for (auto &q : face) if (q.second >= 0 && keep.count(q.first)) base[m.F[q.second].surf] = A.sign.at(q.first);      // surfaces that carry the blends, with their outer side
      const auto again = [&](bool whole) { Body R = R0; for (size_t k = 0; k < plug.size(); k++) { const auto &p = plug[k]; if (whole && p.first > 0) if (const auto T = bores(m, p.second, walls[k], b); !T.empty()) { for (auto &q : T) R = mk_boolean_near(m, R, {q}, BoolOp::Cut, nullptr, false); continue; }
        Body T; for (auto &s : p.second.solids) {
          Body one; one.solids = {s}; BBox near = m.bbox(one); near.grow(2 * size); std::map<int, Expr> d; bool longer = false, need = false;
          for (auto &sh : s.shells) for (auto &u : sh) { const auto it = base.find(m.F[u.f].surf); if (it == base.end()) { d[u.f] = Expr(0.0); continue; } double h = 0; const auto &Q = m.ev().surf(m.F[u.f].surf); for (auto &X : pts) if (near.hits(X.first)) for (auto &x : X.second) h = std::max(h, sdist(Q, x) * it->second * p.first); need = need || h > A.tol; longer = true; d[u.f] = Expr(1.1 * h + 0.05 * size); }      // never flush with the face, to which the blend is tangent
          if (longer) { const double before = content(m, one); std::vector<Body> parts; try { parts = {mk_offset(m, one, d, false, false)}; }
            // lids that meet at a re-entrant edge can push each other away: then each of them is moved alone, and `overhang` tells whether that was enough
            catch (const std::exception &) { if (need) { std::set<int> on; for (auto &q : d) if (val(q.second) > 0) on.insert(m.F[q.first].surf); for (int s : on) { auto e = d; for (auto &q : e) if (m.F[q.first].surf != s) q.second = Expr(0.0); try { parts.push_back(mk_offset(m, one, e, false, false)); } catch (const std::exception &) {} } if (parts.empty()) throw; } else parts = {one}; }
            for (auto &more : parts) { if (more.solids.size() != 1 || (need && !(content(m, more) > before))) fail("the walls of the feature cannot be continued through the blend");
              // nothing but the blend may be met on the way
              const Body X = p.first > 0 ? mk_boolean(m, more, b, BoolOp::Common) : mk_boolean(m, more, one, BoolOp::Cut); if (p.first > 0 && content(m, X) > 1e-9 * content(m, b)) fail("the walls of the recess, continued through the blend, cut another part of the solid"); if (p.first < 0) { const Body Y = mk_boolean(m, X, R0, BoolOp::Cut); if (content(m, Y) > 1e-9 * content(m, b)) fail("the feature does not end in the blend"); }
              T.solids.push_back(more.solids[0]); }
            continue; }
          T.solids.push_back(one.solids[0]); }
        std::vector<Body> tools; for (auto &s : T.solids) { Body q; q.solids = {s}; tools.push_back(q); } for (auto &q : tools) R = mk_boolean_near(m, R, {q}, p.first > 0 ? BoolOp::Cut : BoolOp::Fuse, nullptr, false); }
      if (R.solids.size() != 1) fail("the feature divides the blended solid"); overhang(m, R, base); return R; };
      try { return again(false); } catch (const std::exception &) { try { return again(true); } catch (const std::exception &) {} throw; } }
    catch (const std::exception &x) { why = x.what(); if (!left.empty() && why != left) why += "; one of the features stays: " + left; }
    return last(); } }

// Corners that were rounded with a smaller radius than the blend that runs through them, as in a pocket with the corners R3 and the floor R5: no ball of the blend touches them. They are taken away, the
// blend is made with sharp corners, and the ball of every corner rolls again, now also along the edge between the blends down to the floor. That is the result of the other order, first the floor and then the corners.
// blend: of these edges with the radius that was asked for, roll: with the radius of a corner, r + g x. False if there is no such corner, or if it does not work
bool small_corners(Model &m, const Body &b, const std::vector<int> &edges, bool all, double r, const std::function<Body(const Body &, const std::vector<int> &)> &blend, const RollCorner &roll, Body &out) {
  if (b.solids.size() != 1 || !b.faces.empty()) return false; const Around A(m, b); const std::vector<int> chain = smooth_chain(m, b, edges, all); const std::set<int> S(chain.begin(), chain.end());
  struct Corner { int f, wall[2], kind; double a; Expr r; E3 g; bool even; V3 X; }; std::vector<Corner> C; std::set<int> seen; std::vector<std::unique_ptr<Eval<double>>> near;
  for (int e : chain) if (A.ef.count(e) && A.ef.at(e).size() == 2) for (int f : A.ef.at(e)) {
    const Surf<double> s = m.ev().surf(m.F[f].surf); const int k = A.kind(e); const bool spline = s.type == ST::Nurbs && s.pv == 2 && s.nv == 3 && (int)s.w.size() == 3 * s.nu; if ((s.type != ST::Cone && !spline) || std::abs(k) != 1 || m.F[f].loops.size() != 1 || !seen.insert(f).second) continue;
    std::set<int> walls; V3 X; int n = 0; bool whole = true; for (auto &h : m.F[f].loops[0]) { const int g = A.other(h.e, f), w = A.kind(h.e); if (g < 0 || w == 2) whole = false; else if (w == 0) walls.insert(g), X += m.epoint(h.e, 0.5), n++; } if (!whole || walls.size() != 2 || n < 2) continue; X = X * (1.0 / n);
    if (near.empty()) near = varied(m, A.L); const auto always = [&](const auto &test) { return test(m.ev()) && std::all_of(near.begin(), near.end(), [&](auto &E) { return test(*E); }); };
    if (spline) {      // a blend of the general method: sections that are arcs, the first and the last are rows of its points
      const int i = m.F[f].surf; const auto section = [&](Eval<double> &E, double x, double &a) { const Surf<double> &q = E.surf(i); const double u = q.ku->front() + (q.ku->back() - q.ku->front()) * x; const V3 l = q.eval<double>(u, q.kv->front()), n = q.eval<double>(u, 0.5 * (q.kv->front() + q.kv->back())) - l, w = q.eval<double>(u, q.kv->back()) - l, z = cross(n, w); const V3 o = (cross(z, n) * dot(w, w) + cross(w, z) * dot(n, n)) * (1 / (2 * dot(z, z))); a = norm(o); return l + o; };
      double a; const V3 o = section(m.ev(), 0.5, a), M = s.eval<double>(0.5 * (s.ku->front() + s.ku->back()), 0.5 * (s.kv->front() + s.kv->back())); if (!(a < r * (1 - 1e-9)) || dot(A.outward(f, M), M - o) * k <= 0) continue;
      if (!always([&](Eval<double> &E) { double one = 0; for (double x : {0.0, 0.31, 0.5, 1.0}) { double b; const V3 c = section(E, x, b); if (x == 0) one = b; if (std::fabs(b - one) > 1e-8 * A.L) return false; for (int w : walls) if (std::fabs(std::fabs(sdist(E.surf(m.F[w].surf), c)) - b) > 1e-8 * A.L) return false; } return true; })) continue;
      const Surf<Expr> q = m.surfs[i]; const Expr w = q.w[1] / sqrt(q.w[0] * q.w[2]); C.push_back({f, {*walls.begin(), *walls.rbegin()}, k, a, norm(q.cp[0] - q.cp[1]) * w / sqrt(Expr(1.0) - w * w), E3(), true, X}); continue; }
    const V3 Y = m.epoint(e, 0.5), c = s.o + s.ez * dot(Y - s.o, s.ez); if (dot(A.outward(f, Y), Y - c) * k <= 0) continue;      // bent the other way: there is room for every ball
    const double slant = std::sqrt(1 + s.b * s.b), a = (s.a + s.b * dot(c - s.o, s.ez)) / slant; if (!(a > 0) || a > 2 * r) continue;
    // a ball that rolls between both walls made this face, also at other values of the parameters
    if (!always([&](Eval<double> &E) { const Surf<double> &q = E.surf(m.F[f].surf); for (int w : walls) for (double h : {dot(Y - s.o, s.ez), dot(X - s.o, s.ez)}) if (std::fabs(std::fabs(sdist(E.surf(m.F[w].surf), q.o + q.ez * h)) - (q.a + q.b * h) / std::sqrt(1 + q.b * q.b)) > 1e-8 * A.L) return false; return true; })) continue;
    const Surf<Expr> q = m.surfs[m.F[f].surf]; Corner z{f, {*walls.begin(), *walls.rbegin()}, k, a, q.a, E3(), s.b == 0, X}; if (!z.even) { const Expr t = sqrt(Expr(1.0) + q.b * q.b); z.g = q.ez * (q.b / t); z.r = q.a / t - dot(q.o, z.g); } C.push_back(z); }
  // nearly the same radius: the way of the ball between the blends is too short to be found
  for (auto &c : C) if (c.a < r * (1 - 1e-9) && c.a >= r * (1 - 2e-3)) return false;
  const auto fewer = [&] { std::vector<Corner> q; for (auto &c : C) if (c.a < r * (1 - 2e-3)) q.push_back(c); return q; }; std::vector<std::vector<Corner>> sets{fewer()}; if (sets[0].size() < C.size()) sets.push_back(C);      // a ball can also be too large for a leaning corner of a little more than its radius
  const auto list = [&](const Body &q) { std::set<int> t; for (auto &sh : q.solids[0].shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) t.insert(h.e); return std::vector<int>(t.begin(), t.end()); };
  for (const auto &Q : sets) if (!Q.empty()) try {
    std::set<int> H; for (auto &c : Q) H.insert(c.f); std::map<int, int> to, te; Body B = mk_without(m, b, H, to, &te); if (B.solids.size() != 1) continue;
    std::vector<int> E, corner; for (int e : chain) { if (std::any_of(A.ef.at(e).begin(), A.ef.at(e).end(), [&](int f) { return H.count(f) > 0; })) continue; const auto it = te.find(e); E.push_back(it == te.end() ? e : it->second); }
    for (auto &c : Q) { int best = -1; double d = 1e300; for (auto &l : m.F[to.at(c.wall[0])].loops) for (auto &h : l) for (auto &l1 : m.F[to.at(c.wall[1])].loops) for (auto &h1 : l1) if (h.e == h1.e) { double w; const double x = m.eproject(h.e, c.X, w); if (x < d) d = x, best = h.e; } if (best < 0) fail("no corner"); corner.push_back(best); }
    const auto become = [&](const Body &R) { const auto was = list(B); if (R.solids.size() != 1) fail("the solid is divided"); const auto now = list(R); const std::set<int> old(was.begin(), was.end()); for (int &c : corner) if (c >= 0 && (c = again(m, old, now, c, 1e-6 * A.L)) < 0) fail("nothing is left of a corner"); B = R; };
    become(blend(B, E)); const auto same = [&](const Expr &x, const Expr &y) { return (x.g == y.g && x.g && x.i == y.i) || (std::fabs(x.c - y.c) <= 1e-12 * A.L && std::all_of(near.begin(), near.end(), [&](auto &E) { E->grow(); const ExprEval<double> at(&E->x); return std::fabs(at(x) - at(y)) <= 1e-12 * A.L; })); };
    for (size_t i = 0; i < Q.size(); i++) if (corner[i] >= 0) { std::vector<int> now; for (size_t j = i; j < Q.size(); j++) if (corner[j] >= 0 && same(Q[i].r, Q[j].r) && same(Q[i].g.x, Q[j].g.x) && same(Q[i].g.y, Q[j].g.y) && same(Q[i].g.z, Q[j].g.z)) now.push_back(corner[j]), corner[j] = -1; become(roll(B, now, Q[i].r, Q[i].g, Q[i].even)); }
    // only the blend may be new: the other ends of the corners are where they were
    for (auto &c : Q) for (auto &h : m.F[c.f].loops[0]) { const int g = A.other(h.e, c.f); if (S.count(h.e) || g < 0 || A.kind(h.e) == 0) continue; const V3 Y = m.epoint(h.e, 0.5); bool on = false; for (int e : list(B)) { BBox q = m.E[e].box; q.grow(m.E[e].sag + 1e-9 * A.L); double w; if (!on && q.has(Y)) on = m.eproject(e, Y, w) < 1e-8 * A.L; } if (!on) fail("the corner has changed"); }
    if (!((content(m, B) - content(m, b)) * Q[0].kind < 0)) fail("nothing was added");
    // what is left of a corner is on its old surface, not on a spline through the balls
    for (auto &sh : B.solids[0].shells) for (auto &u : sh) if (m.surfs[m.F[u.f].surf].type == ST::Nurbs && std::count(m.F[u.f].tags.begin(), m.F[u.f].tags.end(), "fillet")) for (auto &c : Q) {
      const V2 x = m.interior_uv(u.f); const int i = m.F[c.f].surf; const auto &T = m.ev().surf(m.F[u.f].surf), &O = m.ev().surf(i); std::vector<V3> P{T.eval<double>(x.u, x.v)}; for (auto &l : m.F[u.f].loops) for (auto &h : l) P.push_back(m.epoint(h.e, 0.37)); if (!std::all_of(P.begin(), P.end(), [&](const V3 &X) { return std::fabs(sdist(O, X)) < 1e-9 * A.L; })) continue;
      const V2 y = project(O, P[0]); const int turn = dot(O.normal(y.u, y.v), T.normal(x.u, x.v)) > 0 ? 1 : -1; auto l = m.F[u.f].loops; if (turn < 0) for (auto &q : l) { std::reverse(q.begin(), q.end()); for (auto &h : q) h.rev = !h.rev; } u.f = m.add_face(i, l, m.F[c.f].tags); u.sign *= turn; break; }
    out = B; return true; } catch (const std::exception &) {}
  return false; }

Body mk_chamfers(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<Expr> &d, bool rest) {
  auto no = [](const std::string &s) { throw std::invalid_argument("chamfer: " + s); }; if (b.solids.size() != 1) no("several distances in one call need a single solid");
  std::map<int, int> group; for (size_t i = 0; i < sets.size(); i++) { const bool last = rest && i + 1 == sets.size(); for (int e : smooth_chain(m, b, sets[i], last)) { const auto q = group.emplace(e, (int)i); if (!q.second && !last && q.first->second != (int)i) no("the edge at " + where(m.epoint(e, 0.5)) + " continues others smoothly, and they were given different distances"); } }
  if (group.empty()) no("there is no sharp edge");
  // Chamfers of convex edges are wedges cut from the solid. Where a corner keeps a sharp edge they only intersect, so one after the other gives the same as all at once
  const Around A(m, b); std::map<int, std::vector<int>> at; for (auto &q : A.ef) at[m.E[q.first].v0].push_back(q.first), at[m.E[q.first].v1].push_back(q.first);
  for (auto &v : at) { std::set<int> kinds; bool sharp = false, convex = true; for (int e : v.second) { const auto q = group.find(e); const int k = A.kind(e); if (q != group.end()) kinds.insert(q->second); else if (k) sharp = true; if (k && k != 1) convex = false; } if (kinds.size() > 1 && !(sharp && convex)) no("chamfers with different distances meet at the corner at " + where(m.V[v.first].x) + (convex ? ", where no edge stays sharp" : ", which has concave edges") + ": the result would depend on their order, so make them in several calls"); }
  Body B = b; const double tol = 1e-6 * m.bbox(b).diag(); auto edges = [&](const Body &q) { std::set<int> r; for (auto &s : q.solids) for (auto &sh : s.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) r.insert(h.e); return std::vector<int>(r.begin(), r.end()); };
  std::vector<size_t> order(sets.size()); for (size_t i = 0; i < order.size(); i++) order[i] = i; std::stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) { return val(d[i]) > val(d[j]); });      // a small chamfer ends within the face of a larger one, not the other way round
  for (size_t i : order) { std::vector<int> E; for (auto &q : group) if (q.second == (int)i) E.push_back(q.first); if (E.empty()) continue; const std::vector<int> was = edges(B); const Body R = mk_chamfer(m, B, E, d[i], d[i], false, {}, false); const std::vector<int> now = edges(R); const std::set<int> old(was.begin(), was.end());
    std::map<int, int> left; for (auto &q : group) if (q.second != (int)i) { const int e = again(m, old, now, q.first, tol); if (e < 0) no("nothing is left of the edge at " + where(m.epoint(q.first, 0.5)) + " beside the other chamfers: the distances are too large"); left[e] = q.second; } group = left; B = R; }
  return B; }
}  // namespace sc
