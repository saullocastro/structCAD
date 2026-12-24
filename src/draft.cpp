// Draft: walls get a given angle to a direction d (pull), turned about their intersection with a neutral plane. A drafted wall is the surface
// of constant slope through that neutral curve: a plane stays a plane, a cylinder or cone becomes a cone, an extruded spline a ruled surface
// c(u) + h (d - tan(angle) m(u)), m being the outward normal of the wall within the neutral plane. Neighbours are trimmed or continued: vertices
// and edges are solved again on the new surfaces, so the topology stays and parameter derivatives are exact, also at the angle zero.
#include <set>
#include "build.hpp"
namespace sc {
// The model at a few other parameter values close by: tells what holds by construction from what holds only now.
std::vector<std::unique_ptr<Eval<double>>> varied(Model &m, double L) {
  std::vector<std::unique_ptr<Eval<double>>> r; unsigned s = 4711; for (int k = 0; k < 2; k++) { auto v = m.pvals(); for (auto &x : v) { s = s * 1103515245u + 12345u; x += (std::fabs(x) + 1e-2 * L) * 1e-4 * (0.3 + ((s >> 16) & 1023) / 1024.0); } r.emplace_back(new Eval<double>(m, v, nullptr)); } return r; }
namespace {
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("draft: " + s); }
E3 cst(const V3 &x) { return E3(Expr(x.x), Expr(x.y), Expr(x.z)); }

struct Drafter {
  Model &m; const Solid &S; const Expr ang; const E3 o, N, d; const double L, tol; double far = 0;      // far: how much edges can move
  std::map<int, int> sg, sf; std::map<int, std::vector<int>> ef; std::map<int, std::set<int>> vf, ve; std::set<int> walls; std::vector<std::unique_ptr<Eval<double>>> near;
  std::map<int, bool> smooth_;
  Drafter(Model &m_, const Solid &s, const Expr &a, const E3 &o_, const E3 &n, const E3 &d_, double size) : m(m_), S(s), ang(a), o(o_), N(unit(n)), d(unit(d_)), L(size), tol(1e-7 * size) {
    for (auto &sh : s.shells) for (auto &u : sh) { sg[u.f] = u.sign; sf[u.f] = m.F[u.f].surf; for (auto &l : m.F[u.f].loops) for (auto &h : l) { ef[h.e].push_back(u.f); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) vf[v].insert(u.f), ve[v].insert(h.e); } } }

  const Surf<double> &old(int f) const { return m.ev().surf(m.F[f].surf); }
  V3 outward(int f, const V3 &X) const { const auto &s = old(f); const V2 c = project(s, X); return s.normal(c.u, c.v) * double(sg.at(f)); }
  E3 outward(int f, const E3 &X) const { const Surf<Expr> s = m.surfs[m.F[f].surf]; Expr u, v; const Surf<double> s0 = old(f); Proj<Expr>::uv(s, s0, X, nullptr, u, v); return s.normal(u, v) * Expr((double)sg.at(f)); }
  // outward direction of a wall within the plane normal to d
  template <class T> static Vec3<T> level(const Vec3<T> &n, const Vec3<T> &d) { return unit(n - d * dot(n, d)); }
  bool smooth(int e) { auto it = smooth_.find(e); if (it != smooth_.end()) return it->second; const auto &f = ef[e]; bool r = f.size() == 2 && f[0] != f[1]; for (double t : {0.27, 0.64}) if (r) { const V3 X = m.epoint(e, t); if (norm(cross(outward(f[0], X), outward(f[1], X))) > 1e-6) r = false; } return smooth_[e] = r; }
  template <class F> bool always(F test) { if (near.empty()) near = varied(m, L); if (!test(m.ev())) return false; for (auto &e : near) if (!test(*e)) return false; return true; }
  // the values of the three given directions at other parameters
  struct Frame { V3 o, N, d; }; Frame frame(const Eval<double> &E) const { ExprEval<double> q{&E.x}; return {q(o), q(N), q(d)}; }
  static bool parallel(const V3 &a, const V3 &b) { return norm(cross(a, b)) < 1e-9 * norm(a) * norm(b); }
  void upright() { if (!always([&](Eval<double> &E) { const Frame q = frame(E); return parallel(q.N, q.d); })) fail("curved walls need a direction normal to the neutral plane"); }

  // -------------------------------------------------------------------------------------------------- new surfaces
  int surface(int f) {
    const Surf<Expr> s = m.surfs[m.F[f].surf]; const Surf<double> S0 = old(f); const std::string name = "face " + std::to_string(f);
    switch (s.type) {
      case ST::Plane: { const V3 n0 = unit(cross(S0.ex, S0.ey)) * double(sg[f]); E3 n = unit(cross(s.ex, s.ey)) * Expr((double)sg[f]); if (norm(cross(n0, val(N))) < 1e-6) fail(name + " is parallel to the neutral plane");
        // axis: the line in both planes. The new normal is normal to it and makes the angle with the plane normal to d
        const E3 l = unit(cross(N, n)), p = o + unit(n - N * dot(n, N)) * (dot(n, s.o - o) / norm(n - N * dot(n, N))), dp = d - l * dot(d, l); const Expr c1 = norm(dp), k = sin(ang) / c1; if (std::fabs(val(k)) > 1 - 1e-9) fail(name + " cannot have this angle: its axis in the neutral plane is too oblique to the direction");
        const E3 e1 = dp / c1; E3 e2 = cross(l, e1); if (dot(val(e2), n0) < 0) e2 = -e2; if (dot(val(e2), n0) < 1e-6) fail(name + " is normal to the direction"); const E3 t = e1 * k + e2 * sqrt(Expr(1.0) - k * k); Surf<Expr> r; r.type = ST::Plane; r.o = p; r.ex = l; r.ey = cross(t, l); return m.add_surf(r); }
      case ST::Cone: case ST::Apex: { upright(); const int si = m.F[f].surf; if (!always([&](Eval<double> &E) { return parallel(E.surf(si).ez, frame(E).d); })) fail("the axis of " + name + " (a cylinder or cone) is not parallel to the direction");
        const Expr h = dot(o - s.o, N) / dot(s.ez, N), R = s.type == ST::Cone ? s.a + s.b * h : h * tan(s.a); if (!(val(R) > tol)) fail(name + " (a cone) does not reach the neutral plane"); const V2 c = m.interior_uv(f); const V3 X = S0.eval<double>(c.u, c.v), q = X - S0.o - S0.ez * dot(X - S0.o, S0.ez);
        const double side = (dot(q, outward(f, X)) > 0 ? -1 : 1) * (dot(S0.ez, val(d)) > 0 ? 1 : -1); Surf<Expr> r; r.type = ST::Cone; r.o = s.o + s.ez * h; r.ex = s.ex; r.ey = s.ey; r.ez = s.ez; r.a = R; r.b = tan(ang) * Expr(side);
        double lo = 1e300, hi = -1e300; for (auto &e : m.F[f].loops) for (auto &g : e) for (auto &x : m.E[g.e].poly) { const double z = dot(x - val(r.o), S0.ez); lo = std::min(lo, z); hi = std::max(hi, z); if (val(R) + val(r.b) * z < tol) fail("the angle is too large: " + name + " would reach its axis"); }
        r.v0 = lo; r.v1 = hi; if (s.type == ST::Cone) r.u0 = s.u0, r.u1 = s.u1; else r.u0 = -PI, r.u1 = PI; return m.add_surf(r); }
      case ST::Nurbs: return ruled(f, name);
      default: fail(name + " (a " + (s.type == ST::Sphere ? "sphere" : "torus") + ") cannot be drafted: only planes, cylinders, cones and extruded splines"); }
  }
  // extruded spline: its profile in the neutral plane, and the slope
  int ruled(int f, const std::string &name) {
    upright(); const int s0 = m.F[f].surf; const auto line = [&](const Surf<double> &s, const V3 &dir, bool alongv) { if (s.hasoff || (alongv ? s.pv != 1 || s.nv != 2 : s.pu != 1 || s.nu != 2)) return false; const int n = alongv ? s.nu : s.nv; const V3 g = alongv ? s.cp[1] - s.cp[0] : s.cp[s.nv] - s.cp[0]; if (!parallel(g, dir)) return false;
      for (int i = 0; i < n; i++) { const int a = alongv ? 2 * i : i, b = alongv ? 2 * i + 1 : s.nv + i; if (norm(s.cp[b] - s.cp[a] - g) > 1e-9 * norm(g) + 1e-12 * L || (!s.w.empty() && std::fabs(s.w[a] - s.w[b]) > 1e-12)) return false; } return true; };
    bool v = true; if (!always([&](Eval<double> &E) { return line(E.surf(s0), frame(E).d, true); })) { v = false; if (!always([&](Eval<double> &E) { return line(E.surf(s0), frame(E).d, false); })) fail(name + " is a spline surface that is not extruded along the direction"); }
    const Surf<Expr> s = m.surfs[continued_surface(m, s0, far)]; Curve<Expr> c; c.type = CT::Nurbs; c.p = v ? s.pu : s.pv; c.k = v ? s.ku : s.kv; for (int i = 0; i < (v ? s.nu : s.nv); i++) { const int a = v ? 2 * i : i; const E3 p = s.cp[a]; c.cp.push_back(p + d * (dot(o - p, N) / dot(d, N))); if (!s.w.empty()) c.w.push_back(s.w[a]); }
    const Curve<double> C = c.map([](const auto &x) { return val(x); }); const auto br = rough(*c.k, c.p); const V3 D = val(d); const double um = 0.5 * (br.front() + br.back()), side = dot(cross(C.d1(um), D), outward(f, C.eval<double>(um))) > 0 ? 1 : -1; auto normal = [&](double u) { return unit(cross(C.d1(u), D)) * side; };
    // heights of the wall over the neutral plane, with a margin; the profile and its normals are interpolated between the knots
    double lo = 0, hi = 0; for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &x : m.E[h.e].poly) { const double z = dot(x - val(o), D); lo = std::min(lo, z); hi = std::max(hi, z); } const double pad = far + 0.01 * L; lo -= pad; hi += pad; const int P = 9;
    const double reach = std::max(-lo, hi); for (int n = 12;; n *= 2) { std::vector<double> u, K; std::vector<std::vector<double>> inv; for (int i = 0; i <= n; i++) u.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n); interp_matrix(u, P, K, inv); double err = 0;
      for (size_t k = 0; k + 1 < br.size(); k++) { Curve<double> a, b; a.type = b.type = CT::Nurbs; a.p = b.p = P; a.k = b.k = std::make_shared<std::vector<double>>(K); const double w = br[k + 1] - br[k]; std::vector<V3> x, y; for (double z : u) x.push_back(C.eval<double>(br[k] + w * z)), y.push_back(normal(br[k] + w * std::min(1 - 1e-12, std::max(1e-12, z))));
        for (auto &r : inv) { V3 p, q; for (int j = 0; j <= n; j++) p += x[j] * r[j], q += y[j] * r[j]; a.cp.push_back(p); b.cp.push_back(q); } for (int i = 0; i < n; i++) { const double z = 0.5 * (u[i] + u[i + 1]); err = std::max({err, norm(a.eval<double>(z) - C.eval<double>(br[k] + w * z)), norm(b.eval<double>(z) - normal(br[k] + w * z)) * reach}); } }
      if (err > 1e-10 * L && n < 96) continue; if (err > 1e-8 * L) fail(name + " is curved too sharply");
      Surf<Expr> r; r.type = ST::Nurbs; r.pu = P; r.pv = 1; r.nv = 2; std::vector<double> kv(P + 1, br[0]); const Expr t = tan(ang); auto row = [&](const E3 &x, const E3 &y) { const E3 g = d - y * t; r.cp.push_back(x + g * Expr(lo)); r.cp.push_back(x + g * Expr(hi)); };
      for (size_t k = 0; k + 1 < br.size(); k++) { const double w = br[k + 1] - br[k]; for (double z : K) if (z > 0 && z < 1) kv.push_back(br[k] + w * z); for (int j = 0; j < (k + 2 < br.size() ? P : P + 1); j++) kv.push_back(br[k + 1]);
        std::vector<E3> x, y; for (int i = 0; i <= n; i++) { const double q = i == n ? br[k + 1] : br[k] + w * u[i]; x.push_back(c.eval<Expr>(Expr(q))); y.push_back(unit(cross(c.d1(Expr(q)), d)) * Expr(side)); }
        for (int i = k ? 1 : 0; i <= n; i++) { if (i == 0 || i == n) { row(x[i], y[i]); continue; } E3 p, q; for (int j = 0; j <= n; j++) if (std::fabs(inv[i][j]) > 1e-16) p = p + x[j] * Expr(inv[i][j]), q = q + y[j] * Expr(inv[i][j]); row(p, q); } }
      r.nu = (int)r.cp.size() / 2; r.ku = std::make_shared<std::vector<double>>(kv); r.kv = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 1, 1}); r.u0 = br.front(); r.u1 = br.back(); return m.add_surf(r); } }

  // -------------------------------------------------------------------------------------------------- vertices and edges on them
  double off(int s, const V3 &X) const { const auto &Q = m.ev().surf(s); const V2 c = project(Q, X); return norm(X - Q.eval<double>(c.u, c.v)); }
  bool onto(V3 &X, const std::vector<int> &su, const V3 &G, const V3 &t) const {      // nearest point on the surfaces, in the plane through G normal to t
    for (int it = 0; it < 60; it++) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; auto row = [&](const V3 &n, double r) { g += n * r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; };
      for (int s : su) { const auto &Q = m.ev().surf(s); const V2 c = project(Q, X); const V3 n = Q.normal(c.u, c.v); if (dot(n, n) > 0.5) row(n, dot(n, X - Q.eval<double>(c.u, c.v))); } row(t, dot(t, X - G));
      pinv_solve(A, B); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z; X = X - h; if (norm(h) < 1e-15 * (L + norm(X))) break; }
    for (int s : su) if (!(off(s, X) < tol)) return false; return true; }

  Solid run(const std::set<int> &faces) {
    std::vector<int> todo(faces.begin(), faces.end()); walls = faces; while (!todo.empty()) { const int f = todo.back(); todo.pop_back(); for (auto &l : m.F[f].loops) for (auto &h : l) if (smooth(h.e)) for (int g : ef[h.e]) if (walls.insert(g).second) todo.push_back(g); }      // tangent neighbours follow
    double hmax = 0; for (int f : walls) for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &x : m.E[h.e].poly) { double c = 1; for (int g : ef[h.e]) if (!walls.count(g)) c = std::max(0.1, norm(cross(outward(f, m.epoint(h.e, 0.5)), outward(g, m.epoint(h.e, 0.5))))); const V3 n = level(outward(f, x), val(d)); hmax = std::max(hmax, std::fabs(dot(x - val(o), val(N))) / c * (std::fabs(std::tan(val(ang))) + std::fabs(dot(outward(f, x), val(d))) / std::max(1e-3, dot(outward(f, x), n)))); } far = 2 * hmax + 1e-3 * L;
    for (int f : walls) sf[f] = surface(f); for (auto &q : ef) for (int f : q.second) if (!walls.count(f) && old(f).type == ST::Nurbs && sf[f] == m.F[f].surf) for (int g : q.second) if (walls.count(g)) { sf[f] = continued_surface(m, m.F[f].surf, far); break; }
    // edges between tangent walls: straight lines through the neutral plane; those between other tangent faces keep their curve
    std::map<int, int> ec, nv, ne; for (auto &q : ef) { const int e = q.first; if (q.second.size() != 2) fail("the solid is not manifold"); if (!smooth(e)) continue; const Edge E = m.E[e]; const int f = q.second[0]; if (!walls.count(f)) { ec[e] = E.curve; continue; }
      const E3 a = m.vexpr(E.v0), g = m.vexpr(E.v1) - a; for (double t : {0.3, 0.7}) if (norm(cross(m.epoint(e, t) - val(a), val(g))) > 1e-9 * L * norm(val(g))) fail("a wall passes smoothly into a face that cannot be drafted (faces " + std::to_string(f) + " and " + std::to_string(q.second[1]) + "): draft before the fillet"); if (std::fabs(dot(val(g), val(N))) < 1e-6 * norm(val(g))) fail("a wall passes smoothly into a face that cannot be drafted (faces " + std::to_string(f) + " and " + std::to_string(q.second[1]) + "): draft before the fillet");
      const E3 Q = a + g * (dot(o - a, N) / dot(g, N)); int h = f; for (int k : q.second) if (m.surfs[m.F[k].surf].type != ST::Nurbs) h = k; Curve<Expr> c; c.type = CT::Line; c.o = Q; c.ex = (d - level(outward(h, Q), d) * tan(ang)) * Expr(norm(val(g))); if (dot(val(c.ex), val(g)) < 0) c.ex = -c.ex; const double t0 = dot(val(a) - val(Q), val(c.ex)) / dot(val(c.ex), val(c.ex)); c.t0 = t0; c.t1 = t0 + 1; ec[e] = m.add_curve(c); }
    for (auto &q : vf) { const int v = q.first; std::set<int> su, cu; bool still = true; const V3 X = m.V[v].x; for (int f : q.second) { su.insert(sf[f]); if (walls.count(f)) still = false; if (walls.count(f) && old(f).type == ST::Apex && norm(X - old(f).o) < tol) fail("a cone with its tip cannot be drafted (face " + std::to_string(f) + ")"); } if (still) { nv[v] = v; continue; }
      for (int e : ve[v]) if (ec.count(e) && ec[e] >= 0) cu.insert(ec[e]); Vertex w; w.surfs.assign(su.begin(), su.end()); w.curves.assign(cu.begin(), cu.end()); w.x = X; for (int c : cu) { const auto &C = m.ev().curve(c); w.x = C.eval<double>(project(C, w.x)); } m.V.push_back(w); const int i = (int)m.V.size() - 1; const V3 Y = m.ev().vertex(i); m.V[i].x = Y;
      for (int s : su) if (off(s, Y) > tol) fail("more than three faces meet at a corner of a drafted wall and have no common point any more, near (" + std::to_string(X.x) + ", " + std::to_string(X.y) + ", " + std::to_string(X.z) + ")"); for (int c : cu) { const auto &C = m.ev().curve(c); if (norm(C.eval<double>(project(C, Y)) - Y) > tol) fail("a corner with smooth edges cannot follow the drafted walls"); } nv[v] = i; }
    const char *small = "the angle is too large: an edge vanishes";
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1]; const Edge E = m.E[e]; const int a = nv[E.v0], c = nv[E.v1]; const bool same = !walls.count(f) && !walls.count(g); if (same && a == E.v0 && c == E.v1) { ne[e] = e; continue; } if (norm(m.V[a].x - m.V[c].x) < tol && norm(m.V[E.v0].x - m.V[E.v1].x) > tol) fail(small); int id;
      const int k = ec.count(e) ? ec[e] : same ? E.curve : -1; if (k < 0 && ec.count(e)) fail("a smooth edge next to a drafted wall cannot be continued");
      if (k >= 0) { const auto &C = m.ev().curve(k); const double z0 = walls.count(f) ? C.t0 : E.t0, z1 = walls.count(f) ? C.t1 : E.t1, t0 = project(C, m.V[a].x, &z0), t1 = project(C, m.V[c].x, &z1); if ((t1 - t0) * (z1 - z0) <= 0) fail(small); if (norm(C.eval<double>(t0) - m.V[a].x) > tol || norm(C.eval<double>(t1) - m.V[c].x) > tol) fail("a neighbouring spline edge would have to be continued"); id = m.add_edge(k, a, c, t0, t1); }
      else { std::vector<V3> p{m.V[a].x}; const std::vector<int> two{sf[f], sf[g]}; const bool flat = m.surfs[sf[f]].type == ST::Plane && m.surfs[sf[g]].type == ST::Plane; const int n = flat ? 1 : std::max(8, (int)E.poly.size() - 1);
        // every point moves in the plane normal to the old edge; what is missing at the ends (mitred corners) is spread along the edge
        auto moved = [&](double t, V3 &X) { X = m.epoint(e, t); const V3 G = X; return onto(X, two, G, unit(m.etangent(e, t))); }; V3 Y, da, dc; if (!flat) { da = moved(0, Y) ? m.V[a].x - Y : V3(); dc = moved(1, Y) ? m.V[c].x - Y : V3(); }
        for (int i = 1; i < n; i++) { const double t = double(i) / n; V3 X; if (!moved(t, X)) X = m.epoint(e, t); X = X + da * (1 - t) + dc * t; const V3 G = X; if (!onto(X, two, G, unit(m.etangent(e, t)))) fail("the drafted walls no longer meet their neighbours at an edge (angle too large?)"); p.push_back(X); } p.push_back(m.V[c].x); for (size_t i = 0; i + 1 < p.size(); i++) if (dot(p[i + 1] - p[i], m.etangent(e, (i + 0.5) / n)) <= 0) fail(small); id = m.add_isect(sf[f], sf[g], a, c, p); }
      if (dot(m.etangent(id, 0.5), m.etangent(e, 0.5)) <= 0) fail(small); m.E[id].tags = E.tags; ne[e] = id; }
    Solid R; std::vector<FaceUse> fresh; for (auto &sh : S.shells) { R.shells.emplace_back(); for (auto &u : sh) { bool ch = walls.count(u.f); std::vector<std::vector<HE>> lo; for (auto &l : m.F[u.f].loops) { lo.emplace_back(); for (auto &h : l) { if (ne[h.e] != h.e) ch = true; lo.back().push_back({ne[h.e], h.rev}); } } if (!ch) { R.shells.back().push_back(u); continue; }
        const int f = m.add_face(sf[u.f], lo, m.F[u.f].tags); int sign = u.sign; try { m.facets(f); } catch (const std::runtime_error &) { fail("the angle is too large: the outline of face " + std::to_string(u.f) + " would cross itself"); }
        if (walls.count(u.f)) { const auto &Q = m.ev().surf(sf[u.f]); sign = 0; for (auto &c : m.facets(f).uv) { const V3 X = Q.eval<double>(c.u, c.v); const int k = dot(Q.normal(c.u, c.v), target(u.f, X)) > 0 ? 1 : -1; if (sign && k != sign) fail("the angle is too large for the curvature of face " + std::to_string(u.f)); sign = k; } }
        fresh.push_back({f, sign}); R.shells.back().push_back({f, sign}); } }
    // the solid must lie on the inner side of all new faces and nowhere else: turns of the triangulated solid around points next to them
    auto turns = [&](const V3 &X) { double w = 0; for (auto &sh : R.shells) for (auto &u : sh) { const auto &F = m.facets(u.f); double a = 0; for (auto &t : F.t) { const V3 A = F.x[t[0]] - X, B = F.x[t[1]] - X, C = F.x[t[2]] - X; const double la = norm(A), lb = norm(B), lc = norm(C); a += 2 * std::atan2(dot(A, cross(B, C)), la * lb * lc + dot(A, B) * lc + dot(B, C) * la + dot(C, A) * lb); } w += a * u.sign; } return w / (4 * PI); };
    size_t all = 0; for (auto &u : fresh) all += m.facets(u.f).t.size(); const size_t step = std::max<size_t>(1, all / 200); size_t i = 0;
    for (auto &u : fresh) { const auto &F = m.facets(u.f); const auto &Q = m.ev().surf(m.F[u.f].surf); const double h = std::max(1e-5 * L, 3 * F.dev); for (auto &t : F.t) { if (i++ % step) continue; const V2 c = (F.uv[t[0]] + F.uv[t[1]] + F.uv[t[2]]) * (1 / 3.); const V3 X = Q.eval<double>(c.u, c.v), n = Q.normal(c.u, c.v) * double(u.sign); if (turns(X + n * h) > 0.75 || turns(X - n * h) < 0.25) fail("the angle is too large: walls run into each other"); } }
    return R; }
  // the outward normal that a drafted wall must have at X: from the old wall at the same height
  V3 target(int f, const V3 &X) const { const double a = val(ang); return level(outward(f, X), val(d)) * std::cos(a) + val(d) * std::sin(a); }
};
}  // namespace

Body mk_draft(Model &m, const Body &b, const std::vector<int> &faces, const Expr &angle, const E3 &o, const E3 &n, const E3 &d) {
  if (b.solids.empty()) fail("a solid is needed"); if (!(std::fabs(val(angle)) < 0.5 * PI - 1e-6)) fail("the angle must be between -90 and 90 degrees (it is given in radians)"); if (!(norm(val(n)) > 0) || !(norm(val(d)) > 0)) fail("the normal of the neutral plane and the direction must not be zero"); if (std::fabs(dot(unit(val(n)), unit(val(d)))) < 1e-6) fail("the direction lies in the neutral plane");
  std::map<int, int> uses; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) uses[u.f]++; Body R = b; std::set<int> left(faces.begin(), faces.end());
  for (auto &s : R.solids) { std::set<int> F; for (auto &sh : s.shells) for (auto &u : sh) if (left.count(u.f)) { F.insert(u.f); left.erase(u.f); } if (F.empty()) continue; for (auto &sh : s.shells) for (auto &u : sh) if (uses[u.f] > 1) fail("solids that share faces are not supported: draft the parts before fragment()"); const Solid old = s; Body one; one.solids = {old}; s = Drafter(m, old, angle, o, n, d, m.bbox(one).diag()).run(F); }
  if (!left.empty()) fail("face " + std::to_string(*left.begin()) + " does not belong to the solid"); return R; }
}  // namespace sc
