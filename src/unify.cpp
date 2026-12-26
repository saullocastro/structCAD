// Merge neighbouring faces on the same surface and collinear edges, but only when they coincide for all parameter values.
#include "build.hpp"
#include <functional>
#include <set>
#include <unordered_set>
namespace sc {
namespace {
// The same surface, for one set of parameter values. chart: also the same half of it, so that pieces of both fit into one chart
bool one_surface(const Surf<double> &A, const Surf<double> &B, double tl, bool &chart) {
  chart = true; if (A.type != B.type) return false; const V3 d = B.o - A.o; auto along = [](const V3 &a, const V3 &b) { return norm(cross(a, b)) < 1e-11; }; auto equal = [](const V3 &a, const V3 &b) { return norm(a - b) < 1e-9; };
  switch (A.type) {
    case ST::Plane: { const V3 n = A.normal(0, 0); return along(n, B.normal(0, 0)) && std::fabs(dot(n, d)) < tl; }
    case ST::Cone: { if (!along(A.ez, B.ez) || norm(cross(A.ez, d)) >= tl) return false; const double s = dot(A.ez, B.ez) > 0 ? 1 : -1; if (std::fabs(A.b - s * B.b) >= 1e-11 || std::fabs(A.a + A.b * dot(A.ez, d) - B.a) >= tl) return false;
      auto mid = [](const Surf<double> &S) { const double u = 0.5 * (S.u0 + S.u1); return S.ex * std::cos(u) + S.ey * std::sin(u); }; chart = equal(mid(A), mid(B)); return true; }
    case ST::Sphere: chart = equal(A.ez, B.ez); return norm(d) < tl && std::fabs(A.a - B.a) < tl;
    case ST::Torus: return norm(d) < tl && std::fabs(A.a - B.a) < tl && std::fabs(A.b - B.b) < tl && equal(A.ex, B.ex) && equal(A.ey, B.ey) && equal(A.ez, B.ez) && std::fabs(A.u0 + A.u1 - B.u0 - B.u1) < 1e-9 && std::fabs(A.v0 + A.v1 - B.v0 - B.v1) < 1e-9;
    default: return false; } }
// Tags that say something about the face. The names of the sides of a primitive or of an extrusion do not: every face has one.
std::set<std::string> given(const std::vector<std::string> &t) { static const std::set<std::string> own{"side", "start", "end", "xmin", "xmax", "ymin", "ymax", "zmin", "zmax"}; std::set<std::string> r; for (auto &q : t) if (!own.count(q)) r.insert(q); return r; }
}  // namespace
Body mk_unify(Model &m, const Body &b, SeamMerge *part) {
  const bool local = part && part->local; std::vector<int> fs, es, vs; if (local) fs = touching(m, b, part->at); else collect(m, b, fs, es, vs); auto passed = [&](int f) { return local && !std::binary_search(fs.begin(), fs.end(), f); }; double L = m.bbox(b).diag(), tl = 1e-9 * L;
  std::vector<std::unique_ptr<Eval<double>>> ev; std::vector<std::vector<double>> near; { auto p = m.pvals(); unsigned s = 12345; for (int k = 0; k < 2; k++) { auto q = p; for (auto &x : q) { s = s * 1103515245u + 12345u; x += (std::fabs(x) + 1e-2 * L) * 1e-4 * (0.3 + ((s >> 16) & 1023) / 1024.0); } near.push_back(q); ev.emplace_back(new Eval<double>(m, q, nullptr, Eval<double>::Needed())); } }
  const bool curved = !part || !part->seams.empty();      // the blends and offsets, which merge seams for themselves, only join planes
  auto coincide = [&](int f, int g, bool &chart) { int a = m.F[f].surf, c = m.F[g].surf; chart = true; if (a == c) return true; bool h; if (m.ev().surf(a).type != ST::Plane && !curved) return false; if (!one_surface(m.ev().surf(a), m.ev().surf(c), tl, chart)) return false; for (auto &e : ev) if (!one_surface(e->surf(a), e->surf(c), tl, h)) return false; return true; };
  std::map<int, int> sign; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) if (!passed(u.f)) sign[u.f] = u.sign; std::map<int, int> uses; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) if (!passed(u.f)) uses[u.f]++; for (int f : b.faces) { uses[f]++; sign[f] = 1; }
  std::map<int, std::vector<int>> at; for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) if (!local || part->seams.count(h.e)) at[h.e].push_back(f);
  std::map<int, int> par; for (int f : fs) par[f] = f; std::function<int(int)> fd = [&](int i) { return par[i] == i ? i : par[i] = fd(par[i]); }; std::set<int> wires(b.edges.begin(), b.edges.end());
  // A group on a cylinder or cone may take half a turn: from lo to hi in the chart of its root. Pieces of one half first, so that whole cylinders on each other give two halves again.
  std::map<int, std::array<double, 2>> arc; auto width = [&](int f) { auto it = arc.find(f); if (it != arc.end()) return it->second; std::array<double, 2> r{1e300, -1e300}; for (auto &p : m.face_uv(f)) for (auto &c : p) r[0] = std::min(r[0], c.u), r[1] = std::max(r[1], c.u); return arc[f] = r; };
  auto fits = [&](int f, int g, int e) { if (m.surfs[m.F[f].surf].type != ST::Cone) return false; const auto &A = m.ev().surf(m.F[f].surf), &B = m.ev().surf(m.F[g].surf); const std::array<double, 2> p = width(f), q = width(g); const V3 X = m.epoint(e, 0.5); const double s = dot(cross(A.ex, A.ey), cross(B.ex, B.ey)) > 0 ? 1 : -1;
    double a = project(A, X).u, b = project(B, X).u; const double T = 2 * PI; a += T * std::round((0.5 * (p[0] + p[1]) - a) / T); b += T * std::round((0.5 * (q[0] + q[1]) - b) / T); const double lo = std::min(p[0], a + std::min(s * (q[0] - b), s * (q[1] - b))), hi = std::max(p[1], a + std::max(s * (q[0] - b), s * (q[1] - b)));
    if (hi - lo > PI + 1e-7 && m.F[f].surf != m.F[g].surf) return false; arc[f] = {lo, hi}; return true; };
  for (int pass = 0; pass < 2; pass++) for (auto &q : at) { if (q.second.size() != 2 || wires.count(q.first) || (part && (part->seams.empty() ? !part->at.count(m.E[q.first].v0) && !part->at.count(m.E[q.first].v1) : !part->seams.count(q.first)))) continue; const int f = q.second[0], g = q.second[1], a = std::min(fd(f), fd(g)), c = std::max(fd(f), fd(g)); bool chart;
    if (a == c || uses[f] != 1 || uses[g] != 1 || !coincide(f, g, chart) || chart == (pass > 0)) continue; const ST t = m.surfs[m.F[f].surf].type; if (curved && t == ST::Cone ? !fits(a, c, q.first) : !chart) continue; par[c] = a; }
  std::map<int, std::vector<int>> grp; for (int f : fs) grp[fd(f)].push_back(f); if (part && grp.size() == fs.size()) return b; std::map<int, FaceUse> nf;            // old face -> new face with relative sign
  auto turned = [&](int f, int g) { const int a = m.F[f].surf, c = m.F[g].surf; if (a == c) return false; const auto &A = m.ev().surf(a), &C = m.ev().surf(c); if (A.type == ST::Plane && C.type == ST::Plane) return dot(A.normal(0, 0), C.normal(0, 0)) < 0; const V2 p = m.interior_uv(f), q = project(C, A.eval<double>(p.u, p.v)); return dot(A.normal(p.u, p.v), C.normal(q.u, q.v)) < 0; };      // the normals of the charts of f and g are opposite
  struct NF { std::vector<int> old; std::vector<std::vector<HE>> loops; int surf; std::vector<std::string> tags; }; std::vector<NF> out;
  for (auto &g : grp) { NF n; n.old = g.second; n.surf = m.F[g.second[0]].surf; n.tags = m.F[g.second[0]].tags; if (g.second.size() == 1) { n.loops = m.F[g.second[0]].loops; out.push_back(n); continue; }
    std::map<int, int> cnt; for (int f : g.second) for (auto &l : m.F[f].loops) for (auto &h : l) cnt[h.e]++; std::multimap<int, HE> from; for (int f : g.second) { const bool op = turned(f, n.old[0]); for (auto &t : m.F[f].tags) add_tag(n.tags, t); for (auto &l : m.F[f].loops) for (auto h : l) { if (cnt[h.e] > 1) continue; if (op) h.rev = !h.rev; from.insert({h.rev ? m.E[h.e].v1 : m.E[h.e].v0, h}); } }
    bool ok = !from.empty(); for (auto &q : from) if (from.count(q.first) != 1) ok = false; if (!ok) { for (int f : g.second) { NF k; k.old = {f}; k.surf = m.F[f].surf; k.tags = m.F[f].tags; k.loops = m.F[f].loops; out.push_back(k); } continue; }
    while (!from.empty()) { std::vector<HE> l; auto it = from.begin(); while (it != from.end()) { HE h = it->second; from.erase(it); l.push_back(h); it = from.find(h.rev ? m.E[h.e].v0 : m.E[h.e].v1); } n.loops.push_back(l); }
    if (auto w = arc.find(g.first); w != arc.end()) { Surf<Expr> S = m.surfs[m.F[g.first].surf]; if (w->second[0] < S.u0 - 1e-9 || w->second[1] > S.u1 + 1e-9) { S.u0 = w->second[0]; S.u1 = w->second[1]; n.surf = m.add_surf(S); } }
    out.push_back(n); }
  // chains of collinear straight edges: vertices left with exactly two edges
  std::map<int, std::set<int>> ve; for (auto &n : out) for (auto &l : n.loops) for (auto &h : l) for (int v : {m.E[h.e].v0, m.E[h.e].v1}) if (!local || part->at.count(v)) ve[v].insert(h.e); for (int e : b.edges) { ve[m.E[e].v0].insert(e); ve[m.E[e].v0].insert(-1 - e); ve[m.E[e].v1].insert(e); ve[m.E[e].v1].insert(-1 - e); } for (int v : b.verts) ve[v].insert(-1);
  auto straight = [&](int e) { return m.E[e].sag == 0 && m.E[e].poly.size() == 2; }; std::map<int, HE> merged;           // edge -> replacement
  for (auto &q : ve) { int v = q.first; if (q.second.size() != 2 || (part && !part->at.count(v))) continue; auto res = [&](int e) { while (merged.count(e)) e = merged[e].e; return e; }; if (*q.second.begin() < 0) continue; int a = res(*q.second.begin()), c = res(*q.second.rbegin()); if (a == c || !straight(a) || !straight(c) || (part && m.E[a].tags != m.E[c].tags)) continue; auto oth = [&](int e) { return m.E[e].v0 == v ? m.E[e].v1 : m.E[e].v0; }; int x = oth(a), y = oth(c); auto col = [&](Eval<double> &E) { V3 p = E.vertex(v) - E.vertex(x), r = E.vertex(y) - E.vertex(v); return norm(cross(unit(p), unit(r))) < 1e-9 && dot(p, r) > 0; }; if (!col(m.ev()) || !col(*ev[0]) || !col(*ev[1])) continue;
    Curve<Expr> k; k.type = CT::Line; k.o = m.vexpr(x); k.ex = m.vexpr(y) - k.o; int e = m.add_edge(m.add_curve(k), x, y, 0, 1); m.E[e].tags = m.E[a].tags; merged[a] = {e, m.E[a].v0 != x}; merged[c] = {e, m.E[c].v1 != y}; for (size_t i = 0; i < ev.size(); i++) ev[i].reset(new Eval<double>(m, near[i], nullptr, Eval<double>::Needed())); }
  auto rep = [&](HE h) { while (true) { auto it = merged.find(h.e); if (it == merged.end()) return h; h = {it->second.e, h.rev != it->second.rev}; } };
  for (auto &n : out) { std::vector<std::vector<HE>> L; bool ch = n.old.size() > 1; for (auto &l : n.loops) { std::vector<HE> r; for (auto &h : l) { HE q = rep(h); if (q.e != h.e) ch = true; if (r.empty() || r.back().e != q.e) r.push_back(q); } while (r.size() > 1 && r.front().e == r.back().e) r.pop_back(); L.push_back(r); } int f = n.old[0]; if (ch) { f = m.add_face(n.surf, L, n.tags); } for (int o : n.old) nf[o] = {f, turned(o, n.old[0]) ? -1 : 1}; }
  if (part) { part->any = true; for (auto &q : nf) part->face[q.first] = q.second.f; for (auto &q : merged) part->edge[q.first] = rep({q.first, false}).e; }
  Body R; R.edges = b.edges; R.verts = b.verts; for (auto &s : b.solids) { Solid q; for (auto &sh : s.shells) { q.shells.emplace_back(); std::set<int> done; for (auto &u : sh) { if (passed(u.f)) { q.shells.back().push_back(u); continue; } auto w = nf[u.f]; if (done.insert(w.f).second) q.shells.back().push_back({w.f, u.sign * w.sign}); } } R.solids.push_back(q); } std::set<int> done; for (int f : b.faces) if (done.insert(nf[f].f).second) R.faces.push_back(nf[f].f); return R; }
// An edge of the result between two faces of one surface divides nothing, if it was not there before: where an operand has it already, somebody wanted it. It stays as well if it has a tag, if the tags given to
// its faces (colours too) differ, or if the surfaces are only the same at the current parameters. Sheets keep all their edges: panels that meet there are parts of their own.
Body mk_seamless(Model &m, const Body &r, const std::vector<Body> &from) {
  if (r.solids.empty()) return r; auto each = [](const Body &b, auto f) { for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) f(u.f); };
  int last = -1; for (auto &b : from) { each(b, [&](int f) { last = std::max(last, f); }); for (int f : b.faces) last = std::max(last, f); }      // faces with higher numbers are new
  BBox box; each(r, [&](int f) { if (f > last) for (auto &h : m.F[f].loops[0]) box.add(m.E[h.e].box); }); if (box.empty()) return r; const double L = box.diag(), tl = 1e-9 * L; auto same = [&](int f, int g, bool &chart) { const int a = m.F[f].surf, c = m.F[g].surf; chart = true; return a == c || (m.surfs[a].type == m.surfs[c].type && one_surface(m.ev().surf(a), m.ev().surf(c), tl, chart)); };
  // edges between two different faces of one surface, of which one at least has a number above n. Most of the others are passed over by their surface alone: a cut in a large part must not look at all its edges
  auto pairs = [&](const Body &b, int n, const BBox *beside = nullptr) { auto reach = [&](BBox q, double by) { q.grow(by); return q.hits(*beside); }; std::vector<std::pair<int, int>> at; auto add = [&](int f) { for (auto &l : m.F[f].loops) for (auto &h : l) if (!beside || reach(m.E[h.e].box, 2 * m.E[h.e].sag)) at.push_back({h.e, f}); }; auto order = [&] { by_number(at, [](const std::pair<int, int> &q) { return q.first; }); for (size_t i = 0, k; i < at.size(); i = k) { for (k = i + 1; k < at.size() && at[k].first == at[i].first;) k++; if (k > i + 1) std::sort(at.begin() + (long)i, at.begin() + (long)k); } };
    each(b, [&](int f) { if (f > n && (!beside || reach(m.ebox(f), 0.25 * m.ebox(f).diag()))) add(f); }); order(); bool chart; std::vector<int> open;
    if (n >= 0) { for (size_t i = 0; i < at.size() && open.size() <= 8; i++) if ((!i || at[i - 1].first != at[i].first) && (i + 1 == at.size() || at[i + 1].first != at[i].first) && std::none_of(open.begin(), open.end(), [&](int f) { return m.F[f].surf == m.F[at[i].second].surf; })) open.push_back(at[i].second);
      const size_t k = at.size(); if (open.size() <= 8) each(b, [&](int f) { if (f <= n) for (int g : open) if (same(g, f, chart)) { add(f); break; } });
      else {      // many new faces: by their edges, so that the time stays proportional to the number of edges
        std::unordered_set<int> single; for (size_t i = 0; i < k; i++) if ((!i || at[i - 1].first != at[i].first) && (i + 1 == k || at[i + 1].first != at[i].first)) single.insert(at[i].first);
        each(b, [&](int f) { if (f <= n) for (auto &l : m.F[f].loops) for (auto &h : l) if (single.count(h.e)) at.push_back({h.e, f}); }); }
      if (at.size() > k) order(); }
    std::map<int, std::array<int, 2>> R; for (size_t i = 0, k; i < at.size(); i = k) { for (k = i + 1; k < at.size() && at[k].first == at[i].first;) k++; const int f = at[i].second, g = at[k - 1].second; if (k == i + 2 && f != g && std::max(f, g) > n && same(f, g, chart)) R[at[i].first] = {f, g}; } return R; };
  auto wide = [&](int f) { double a = 1e300, b = -1e300; for (auto &h : m.F[f].loops[0]) for (auto &c : m.epoly_uv(m.F[f].surf, h.e)) a = std::min(a, c.u), b = std::max(b, c.u); return b - a; };      // angle of a piece of a cylinder
  auto room = [&](int f, int g) { bool chart; same(f, g, chart); return chart || (m.surfs[m.F[f].surf].type == ST::Cone && wide(f) + wide(g) < PI + 1e-6); };      // not the two halves of every bore
  SeamMerge M; bool chart; for (auto &q : pairs(r, last)) if (m.E[q.first].tags.empty() && room(q.second[0], q.second[1]) && given(m.F[q.second[0]].tags) == given(m.F[q.second[1]].tags)) M.seams.insert(q.first); if (M.seams.empty()) return r;
  const double tol = std::max(m.tol, m.near) * L; std::vector<int> had; BBox near; for (int e : M.seams) near.add(m.epoint(e, 0.5)); near.grow(tol);      // an edge that takes the place of a seam passes there
  for (auto &b : from) for (auto &q : pairs(b, -1, &near)) if (same(q.second[0], q.second[1], chart) && chart) had.push_back(q.first);
  if (!had.empty()) for (auto it = M.seams.begin(); it != M.seams.end();) { const V3 X = m.epoint(*it, 0.5); bool was = false; for (int e : had) { BBox q = m.E[e].box; q.grow(2 * m.E[e].sag + tol); double f; if ((was = q.has(X) && m.eproject(e, X, f) <= tol)) break; } it = was ? M.seams.erase(it) : std::next(it); }
  if (M.seams.empty()) return r; for (int e : M.seams) M.at.insert({m.E[e].v0, m.E[e].v1}); M.local = true; const Body u = mk_unify(m, r, &M); if (!M.any) return r;
  std::map<int, std::set<std::vector<std::string>>> tags; std::set<int> es; for (int f : touching(m, u, M.at)) for (auto &l : m.F[f].loops) for (auto &h : l) if (M.at.count(m.E[h.e].v0) || M.at.count(m.E[h.e].v1)) es.insert(h.e); for (int e : es) for (int v : {m.E[e].v0, m.E[e].v1}) if (M.at.count(v)) tags[v].insert(m.E[e].tags); for (auto &q : tags) if (q.second.size() > 1) M.at.erase(q.first); std::map<int, int> to; return mk_joined(m, u, M.at, to, true); }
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
