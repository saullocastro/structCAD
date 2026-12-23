// Offset of solids with unchanged topology: every surface moves along its outward normal by its own distance, and vertices
// and edges are solved again on the moved surfaces, so parameter derivatives stay exact. Used for shelling.
#include <functional>
#include <set>
#include "build.hpp"
namespace sc {
namespace {
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("offset: " + s); }

// unit normal of an analytic surface at a point on it: away from the axis or centre; Su x Sv for planes
E3 axis_normal(const Surf<Expr> &s, const E3 &X) {
  E3 q = X - s.o;
  switch (s.type) {
    case ST::Plane: return unit(cross(s.ex, s.ey));
    case ST::Sphere: return unit(q);
    case ST::Cone: return (unit(q - s.ez * dot(q, s.ez)) - s.ez * s.b) * (Expr(1.0) / sqrt(Expr(1.0) + s.b * s.b));
    case ST::Apex: return unit(q - s.ez * dot(q, s.ez)) * cos(s.a) - s.ez * sin(s.a);
    case ST::Torus: return unit(q - unit(q - s.ez * dot(q, s.ez)) * s.a);
    default: fail("smooth edges between NURBS faces are not supported");
  }
}

V3 axis_normal(const Surf<double> &s, const V3 &X) {
  V3 q = X - s.o;
  switch (s.type) {
    case ST::Sphere: return unit(q);
    case ST::Cone: return unit(unit(q - s.ez * dot(q, s.ez)) - s.ez * s.b);
    case ST::Apex: { double c = std::cos(s.a), n = std::sin(s.a); return unit(unit(q - s.ez * dot(q, s.ez)) * c - s.ez * n); }
    case ST::Torus: return unit(q - unit(q - s.ez * dot(q, s.ez)) * s.a);
    default: return V3();
  }
}

struct Offset {
  Model &m; const Body &b; std::map<int, Expr> dist; double L, tol;
  std::map<std::pair<int, int>, int> smap;                  // (surface, outward side) -> moved surface
  Offset(Model &m_, const Body &b_, std::map<int, Expr> d) : m(m_), b(b_), dist(std::move(d)), L(m_.bbox(b_).diag()), tol(1e-7 * L) {}

  bool open = false;                                        // a sheet with free edges instead of a closed shell
  std::map<int, int> bc, wall; std::map<int, int> nv, ne, nf; // sheets: moved free curves and side walls; results: new vertices, edges, faces

  double d(int f) const { return val(dist.at(f)); }

  int surface(int f, int sign) {                            // sign: outward = sign * chart normal
    if (d(f) == 0) return m.F[f].surf;
    const int si = m.F[f].surf; const Surf<double> S = m.ev().surf(si); V2 uv = m.interior_uv(f); V3 X = S.eval<double>(uv.u, uv.v);
    int side = sign; if (S.type != ST::Plane && S.type != ST::Nurbs) side *= dot(S.normal(uv.u, uv.v), axis_normal(S, X)) > 0 ? 1 : -1;
    auto key = std::make_pair(si, side); auto it = smap.find(key); if (it != smap.end()) return it->second;
    Surf<Expr> s = m.surfs[si]; Expr e = dist.at(f) * double(side); double de = val(e);
    auto positive = [&](double r) { if (r < 1e-6 * L) fail("the distance is larger than a radius of curvature"); };
    switch (s.type) {
      case ST::Plane: s.o = s.o + unit(cross(s.ex, s.ey)) * e; break;
      case ST::Cone: s.a = s.a + e * sqrt(Expr(1.0) + s.b * s.b); positive(S.a + S.b * uv.v + de * std::sqrt(1 + S.b * S.b)); break;
      case ST::Sphere: s.a = s.a + e; positive(S.a + de); break;
      case ST::Torus: s.b = s.b + e; positive(S.b + de); break;
      case ST::Apex: s.o = s.o - s.ez * (e / sin(s.a)); break;
      case ST::Nurbs: s.off = s.hasoff ? s.off + e : e; s.hasoff = true; break;
    }
    s.grid.reset(); return smap[key] = m.add_surf(s);
  }

  void onto(V3 &X, const std::vector<int> &su) {            // nearest point on all the surfaces
    for (int it = 0; it < 60; it++) {
      double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g;
      for (int s : su) { const auto &S = m.ev().surf(s); V2 c = project(S, X); V3 n = S.normal(c.u, c.v), r = X - S.eval<double>(c.u, c.v); if (!(dot(n, n) > 0.5)) continue; g += n * dot(n, r); for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; }
      pinv_solve(A, B); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z;
      X = X - h; if (norm(h) < 1e-15 * (L + norm(X))) break; }
    for (int s : su) if (std::fabs(sdist(m.ev().surf(s), X)) > tol) fail("the moved faces no longer meet (distance too large, or more than three faces at a corner)");
  }

  int curve(int e, int f, int g, int sf, int sg) {          // moved curve of an edge where the faces are tangent
    const Edge &q = m.E[e]; if (q.curve < 0) fail("smooth intersection edges are not supported");
    if (std::fabs(d(f) - d(g)) > 1e-12 * L) fail("faces that join smoothly need the same distance (open or keep them together)");
    int h = m.surfs[m.F[f].surf].type == ST::Plane || m.surfs[m.F[f].surf].type == ST::Cone ? f : g;
    const Surf<Expr> s = m.surfs[m.F[h].surf]; Curve<Expr> c = m.curves[q.curve]; const V3 n0 = out[h];
    const E3 S0 = c.type == CT::Ellipse ? c.o + c.ex * c.a : c.o + c.ex * Expr(0.5 * (q.t0 + q.t1)); const double side = dot(val(axis_normal(s, S0)), n0) > 0 ? 1 : -1;
    auto move = [&](const E3 &X) -> E3 { return X + axis_normal(s, X) * (dist.at(h) * side); };
    if (c.type == CT::Line) c.o = c.o + (move(S0) - S0);     // the normal is constant along it
    else if (c.type == CT::Ellipse && std::fabs(val(c.a) - val(c.b)) < 1e-12 * L) {
      E3 p = move(c.o + c.ex * c.a), r = move(c.o - c.ex * c.a); c.o = (p + r) * Expr(0.5); c.a = dot(p - r, c.ex) * Expr(0.5); c.b = c.a; }
    else fail("smooth edges must be straight or circular");
    int k = m.add_curve(c); const bool line = c.type == CT::Line; for (int i = line ? 2 : 0; i < (line ? 3 : 5); i++) { double t = q.t0 + (q.t1 - q.t0) * i / 4; V3 X = m.ev().curve(k).eval<double>(t); if (std::fabs(sdist(m.ev().surf(sf), X)) > tol || std::fabs(sdist(m.ev().surf(sg), X)) > tol) fail("the faces at a smooth edge separate"); }
    return k;
  }
  std::map<int, V3> out;                                    // outward normal of the face whose curve is being moved, at the start of the curve

  V3 outward(int f, int sign, const V3 &X) { const auto &S = m.ev().surf(m.F[f].surf); V2 c = project(S, X); return S.normal(c.u, c.v) * double(sign); }

  // outward normal of face k where curve() starts from: the start of a circle, the middle of a line
  void side_normal(int e, int k, int sign) {
    const Edge &q = m.E[e]; const auto &S = m.ev().surf(m.F[k].surf); if (q.curve < 0 || S.type == ST::Nurbs) return; const Curve<double> &c = m.ev().curve(q.curve);
    V3 X = c.eval<double>(c.type == CT::Ellipse ? 0.0 : 0.5 * (q.t0 + q.t1)), Y = m.epoint(e, 0.5); auto n = [&](const V3 &Z) { return S.type == ST::Plane ? unit(cross(S.ex, S.ey)) : axis_normal(S, Z); };
    out[k] = dot(n(Y), outward(k, sign, Y)) > 0 ? n(X) : n(X) * -1.0; }

  int free_curve(int e, int f, int sign) {                  // moved curve of a free edge of a sheet
    const Edge &q = m.E[e]; if (q.curve < 0) fail("free edges of a sheet must be explicit curves, not intersections"); if (d(f) == 0) return q.curve;
    const Surf<Expr> &S = m.surfs[m.F[f].surf]; if (S.type == ST::Nurbs) fail("thickening of NURBS faces is not supported");
    if (S.type == ST::Plane) { E3 h = unit(cross(S.ex, S.ey)) * (dist.at(f) * double(sign)); Curve<Expr> c = m.curves[q.curve]; c.o = c.o + h; for (auto &p : c.cp) p = p + h; return m.add_curve(c); }
    side_normal(e, f, sign); return curve(e, f, f, surface(f, sign), surface(f, sign)); }

  Solid run(const Solid &s) {
    std::map<int, int> sg, sf; std::map<int, std::vector<int>> ef; std::map<int, std::set<int>> vf, ve; Body one; one.solids = {s};
    for (auto &sh : s.shells) for (auto &u : sh) { sg[u.f] = u.sign; sf[u.f] = surface(u.f, u.sign); for (auto &l : m.F[u.f].loops) for (auto &h : l) { ef[h.e].push_back(u.f); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) { vf[v].insert(u.f); ve[v].insert(h.e); } } }
    std::map<int, int> ec = bc; nv.clear(); ne.clear(); nf.clear();   // moved curves, vertices and edges
    for (auto &q : ef) { if (bc.count(q.first)) continue; if (q.second.size() != 2) fail("the solid is not manifold"); int f = q.second[0], g = q.second[1]; bool smooth = true; for (double t : {0.23, 0.61}) { V3 X = m.epoint(q.first, t), n = outward(f, sg[f], X), k = outward(g, sg[g], X); if (norm(cross(n, k)) > 1e-6) smooth = false; else if (dot(n, k) < 0) fail("faces meet at a zero angle"); }
      if (!smooth) continue; if (d(f) == 0 && d(g) == 0) { if (m.E[q.first].curve >= 0) ec[q.first] = m.E[q.first].curve; else fail("smooth intersection edges are not supported"); continue; }
      for (int k : {f, g}) side_normal(q.first, k, sg[k]);
      ec[q.first] = curve(q.first, f, g, sf[f], sf[g]); }
    for (auto &q : vf) { int v = q.first; V3 X = m.V[v].x; int apex = -1; std::set<int> su, cu; bool still = true; for (int f : q.second) { su.insert(sf[f]); if (d(f) != 0) still = false; const auto &S = m.ev().surf(m.F[f].surf); if (S.type == ST::Apex && norm(X - S.o) < tol) apex = sf[f]; }
      if (still) { nv[v] = v; continue; }
      if (apex >= 0) { nv[v] = m.add_vertex(m.surfs[apex].o); continue; }
      bool free = false; for (int e : ve[v]) if (wall.count(e)) { free = true; su.insert(wall[e]); } else if (ec.count(e)) cu.insert(ec[e]);
      if (free) { int h = -1; bool flat = true; V3 n0; for (int f : q.second) { V3 n = outward(f, sg[f], X); if (h < 0) n0 = n, h = f; else if (norm(n - n0) > 1e-6) flat = false; }
        if (flat) { E3 P = m.vexpr(v), n = axis_normal(m.surfs[m.F[h].surf], P); nv[v] = m.add_vertex(P + n * (dist.at(h) * (dot(val(n), n0) > 0 ? 1.0 : -1.0))); continue; } }
      Vertex w; w.surfs.assign(su.begin(), su.end()); w.curves.assign(cu.begin(), cu.end()); w.x = X; for (int c : cu) { const auto &C = m.ev().curve(c); w.x = C.eval<double>(project(C, w.x)); }
      m.V.push_back(w); int i = (int)m.V.size() - 1; V3 Y = m.ev().vertex(i); m.V[i].x = Y;
      for (int k : su) if (std::fabs(sdist(m.ev().surf(k), Y)) > tol) fail("more than three faces meet at a corner and cannot all be moved, or the distance is too large"); for (int c : cu) { const auto &C = m.ev().curve(c); if (norm(C.eval<double>(project(C, Y)) - Y) > tol) fail("a corner with smooth edges cannot be moved"); }
      nv[v] = i; }
    for (auto &q : ef) { int e = q.first; const Edge E = m.E[e]; int f = q.second[0], g = q.second.back(), a = nv[E.v0], c = nv[E.v1]; if (d(f) == 0 && d(g) == 0 && a == E.v0 && c == E.v1) { ne[e] = e; continue; }
      const char *small = "the distance is too large: an edge vanishes"; if (norm(m.V[a].x - m.V[c].x) < tol && norm(m.V[E.v0].x - m.V[E.v1].x) > tol) fail(small); int id;
      if (ec.count(e)) { const auto &C = m.ev().curve(ec[e]); double t0 = project(C, m.V[a].x, &E.t0), t1 = project(C, m.V[c].x, &E.t1); if ((t1 - t0) * (E.t1 - E.t0) <= 0) fail(small); id = m.add_edge(ec[e], a, c, t0, t1); }
      else { bool flat = m.surfs[sf[f]].type == ST::Plane && m.surfs[sf[g]].type == ST::Plane; std::vector<V3> p{m.V[a].x}; V3 da = m.V[a].x - m.V[E.v0].x, dc = m.V[c].x - m.V[E.v1].x;
        if (!flat) { int n = std::max(8, (int)E.poly.size() - 1); for (int i = 1; i < n; i++) { double t = double(i) / n; V3 X = m.epoint(e, t) + da * (1 - t) + dc * t; onto(X, {sf[f], sf[g]}); p.push_back(X); } }
        p.push_back(m.V[c].x); id = m.add_isect(sf[f], sf[g], a, c, p); }
      if (dot(m.etangent(id, 0.5), m.etangent(e, 0.5)) <= 0) fail(small); m.E[id].tags = E.tags; ne[e] = id; }
    Solid r; for (auto &sh : s.shells) { r.shells.emplace_back(); for (auto &u : sh) { std::vector<std::vector<HE>> lo; bool ch = sf[u.f] != m.F[u.f].surf; for (auto &l : m.F[u.f].loops) { lo.emplace_back(); for (auto h : l) { if (ne[h.e] != h.e) ch = true; lo.back().push_back({ne[h.e], h.rev}); } }
        int f = ch ? m.add_face(sf[u.f], lo, m.F[u.f].tags) : u.f; nf[u.f] = f; r.shells.back().push_back({f, u.sign}); } }
    check(s, sg); return r;
  }

  // a true offset keeps its distance from every original face; sampled at the facet nodes of the moved faces
  void check(const Solid &s, const std::map<int, int> &sg) {
    int dir = 0; for (auto &q : sg) if (d(q.first) != 0) { int k = d(q.first) > 0 ? 1 : -1; if (dir && k != dir) return; dir = k; }
    const char *msg = "the distance is too large: moved faces run into each other"; double eps = 1e-6 * L;
    for (auto &q : nf) { if (q.first == q.second) continue; const Facets &F = m.facets(q.second); std::vector<V3> P = F.x; for (auto &t : F.t) P.push_back((F.x[t[0]] + F.x[t[1]] + F.x[t[2]]) * (1 / 3.0)); if (!open && d(q.first) != 0) { V2 c = m.interior_uv(q.second); if (m.classify(s, m.ev().surf(m.F[q.second].surf).eval<double>(c.u, c.v), tol) != -dir) fail(msg); }
      for (auto &g : sg) { double t = std::fabs(d(g.first)); if (t == 0) continue; BBox B = m.fbox(g.first); B.grow(t); const auto &S = m.ev().surf(m.F[g.first].surf);
        for (auto &X : P) { if (!B.has(X)) continue; V2 uv; bool in = true; double r = std::fabs(sdist(S, X, &uv, &in)); if (r < t - eps - 2 * F.dev && in && m.locate(g.first, S.eval<double>(uv.u, uv.v), uv, tol) > 0) fail(msg); } } }
  }
};
}  // namespace

Body mk_offset(Model &m, const Body &b, const std::map<int, Expr> &d) { if (b.solids.empty()) fail("a solid is needed"); Offset o(m, b, d); Body r; for (auto &s : b.solids) r.solids.push_back(o.run(s)); return r; }

// Solids between the offsets lo and hi of connected sheets; the side walls consist of normals of the sheet.
Body mk_thicken(Model &m, const Body &b, const Expr &lo, const Expr &hi) {
  if (!b.solids.empty() || b.faces.empty()) throw std::invalid_argument("thicken: a sheet is needed (for solids use shell or offset)");
  if (!(val(hi) > val(lo))) throw std::invalid_argument("thicken: the thickness must be positive");
  std::map<int, std::vector<std::pair<int, bool>>> at; for (int f : b.faces) for (auto &l : m.F[f].loops) for (auto &h : l) at[h.e].push_back({f, h.rev});
  for (auto &q : at) if (q.second.size() > 2) throw std::invalid_argument("thicken: more than two faces share an edge; thicken the parts separately and fuse them");
  std::map<int, int> sg; Body r;
  for (int f0 : b.faces) {
    if (sg.count(f0)) continue;
    Solid s; s.shells.emplace_back(); std::vector<int> st{f0}; sg[f0] = 1; std::set<int> es;
    while (!st.empty()) { int f = st.back(); st.pop_back(); s.shells[0].push_back({f, sg[f]});
      for (auto &l : m.F[f].loops) for (auto &h : l) { es.insert(h.e); for (auto &o : at[h.e]) { if (o.first == f) continue; int k = o.second == h.rev ? -sg[f] : sg[f]; auto it = sg.find(o.first); if (it == sg.end()) sg[o.first] = k, st.push_back(o.first); else if (it->second != k) throw std::invalid_argument("thicken: the sheet is one-sided"); } } }
    std::map<int, Expr> dl, dh; for (auto &u : s.shells[0]) dl[u.f] = lo, dh[u.f] = hi;
    Offset A(m, b, dl), B(m, b, dh); A.open = B.open = true; std::vector<int> free;
    for (int e : es) if (at[e].size() == 1) { int f = at[e][0].first; free.push_back(e); A.bc[e] = A.free_curve(e, f, sg[f]); B.bc[e] = B.free_curve(e, f, sg[f]); }
    if (free.empty()) throw std::invalid_argument("thicken: the sheet is closed; make a solid and use shell");
    for (int e : free) { const Edge q = m.E[e]; const Curve<Expr> c = m.curves[A.bc[e]], k = m.curves[B.bc[e]]; Surf<Expr> w;
      if (c.type == CT::Line) { w.type = ST::Plane; w.o = c.o; w.ex = c.ex; w.ey = k.o - c.o; }
      else if (c.type == CT::Ellipse && std::fabs(val(c.a) - val(c.b)) < 1e-12 * A.L) { E3 ez = cross(c.ex, c.ey); Expr h = dot(k.o - c.o, ez); w.o = c.o; w.ex = c.ex; w.ey = c.ey;
        if (std::fabs(val(h)) < 1e-12 * A.L) w.type = ST::Plane;
        else { w.type = ST::Cone; w.ez = ez; w.a = c.a; w.b = c.a.i == k.a.i && c.a.c == k.a.c ? Expr(0.0) : (k.a - c.a) / h; w.u0 = std::min(q.t0, q.t1); w.u1 = std::max(q.t0, q.t1); w.v0 = std::min(0.0, val(h)); w.v1 = std::max(0.0, val(h)); } }
      else { Body one; one.edges = {m.add_edge(A.bc[e], m.add_vertex(c.eval<Expr>(Expr(q.t0))), m.add_vertex(c.eval<Expr>(Expr(q.t1))), q.t0, q.t1)}; E3 h = c.type == CT::Nurbs ? k.cp[0] - c.cp[0] : k.o - c.o; w = m.surfs[m.F[mk_extrude(m, one, h).faces[0]].surf]; }
      A.wall[e] = B.wall[e] = m.add_surf(w); }
    A.run(s); B.run(s);
    std::map<int, int> up; auto post = [&](int v) { auto it = up.find(v); if (it != up.end()) return it->second; int a = A.nv[v], c = B.nv[v]; Curve<Expr> k; k.type = CT::Line; k.o = m.vexpr(a); k.ex = m.vexpr(c) - k.o; return up[v] = m.add_edge(m.add_curve(k), a, c, 0, 1); };
    std::vector<int> all;
    for (auto *o : {&A, &B}) for (auto &u : s.shells[0]) { m.F.push_back(Face(m.F[o->nf[u.f]])); all.push_back((int)m.F.size() - 1); m.F.back().tags.push_back(o == &A ? "below" : "above"); }
    for (int e : free) { const Edge q = m.E[e]; int p0 = post(q.v0), p1 = post(q.v1); for (int p : {p0, p1}) if (std::fabs(sdist(m.ev().surf(A.wall[e]), m.epoint(p, 0.5))) > A.tol) fail("the side walls do not fit together at a corner");
      all.push_back(m.add_face(A.wall[e], {{{A.ne[e], false}, {p1, false}, {B.ne[e], true}, {p0, true}}}, {"side"})); }
    Body t = mk_solid(m, all); r.solids.insert(r.solids.end(), t.solids.begin(), t.solids.end());
  }
  return r;
}
}  // namespace sc
