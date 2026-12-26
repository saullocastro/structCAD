// Draft: walls get a given angle to a direction d (pull), turned about their intersection with a neutral plane. A drafted wall is the surface
// of constant slope through that neutral curve: a plane stays a plane, a cylinder or cone becomes a cone, an extruded spline a ruled surface
// c(u) + h (d - tan(angle) m(u)), m being the outward normal of the wall within the plane normal to d. Any other wall is replaced by the same surface
// through its section with the neutral plane. Neighbours are trimmed or continued: vertices and edges are solved again on the new surfaces, so the
// topology stays and parameter derivatives are exact, also at the angle zero.
#include <set>
#include "distance.hpp"
#include "pieces.hpp"
namespace sc {
// The model at a few other parameter values close by: tells what holds by construction from what holds only now.
std::vector<std::unique_ptr<Eval<double>>> varied(Model &m, double L) {
  std::vector<std::unique_ptr<Eval<double>>> r; unsigned s = 4711; for (int k = 0; k < 2; k++) { auto v = m.pvals(); for (auto &x : v) { s = s * 1103515245u + 12345u; x += (std::fabs(x) + 1e-2 * L) * 1e-4 * (0.3 + ((s >> 16) & 1023) / 1024.0); } r.emplace_back(new Eval<double>(m, v, nullptr, Eval<double>::Needed())); } return r; }
namespace {
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("draft: " + s); }
E3 cst(const V3 &x) { return E3(Expr(x.x), Expr(x.y), Expr(x.z)); }

// How a wall is drafted: its angle to d, and the neutral surface: the plane (o, N), or the surface `sheet`, which it meets in the edges `line`
struct Rule { Expr ang; E3 o, N, d; int sheet = -1; std::vector<int> line; };
// A solid with its walls. from: the face of the user's solid that a divided face belongs to; fixed: edges between the walls of the two sides of the parting line;
// ridge: edges between two walls from a corner of the parting line
struct Job { Solid S; std::map<int, Rule> walls; std::map<int, int> from; std::set<int> fixed, ridge; int name(int f) const { auto it = from.find(f); return it == from.end() ? f : it->second; } };

struct Drafter {
  Model &m; const Solid &S; const std::map<int, Rule> &walls; const Job &job; const double L, tol; double far = 0;      // far: how much edges can move
  Expr ang; E3 o, N, d; int sheet = -1; void use(int f) { const Rule &r = walls.at(f); ang = r.ang; o = r.o; N = unit(r.N); d = unit(r.d); sheet = r.sheet; }      // the rule of the wall in work
  std::map<int, int> sg, sf; std::map<int, std::vector<int>> ef; std::map<int, std::set<int>> vf, ve; std::vector<std::unique_ptr<Eval<double>>> near;
  std::map<int, bool> smooth_;
  Drafter(Model &m_, const Job &j, double size) : m(m_), S(j.S), walls(j.walls), job(j), L(size), tol(1e-7 * size) {
    for (int e : j.fixed) smooth_[e] = false; for (int e : j.ridge) smooth_[e] = false;
    for (auto &sh : S.shells) for (auto &u : sh) { sg[u.f] = u.sign; sf[u.f] = m.F[u.f].surf; for (auto &l : m.F[u.f].loops) for (auto &h : l) { ef[h.e].push_back(u.f); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) vf[v].insert(u.f), ve[v].insert(h.e); } } }
  std::string id(int f) const { return std::to_string(job.name(f)); }

  const Surf<double> &old(int f) const { return m.ev().surf(m.F[f].surf); }
  V3 outward(int f, const V3 &X) const { const auto &s = old(f);
    if (V3 n; s.type == ST::Cone) if (double z; upright(s, X, n, z)) { const V3 q = X - s.o; const double k = dot(q, s.ez), h = norm(q - s.ez * k), v = (k + s.b * (h - s.a)) / (1 + s.b * s.b); return n * ((s.a + s.b * v > 0) == (dot(cross(s.ex, s.ey), s.ez) > 0) ? double(sg.at(f)) : -double(sg.at(f))); }      // without angles
    const V2 c = project(s, X); return s.normal(c.u, c.v) * double(sg.at(f)); }
  E3 normal(int si, const E3 &X) const { const Surf<Expr> s = m.surfs[si]; Expr u, v; const Surf<double> s0 = m.ev().surf(si); Proj<Expr>::uv(s, s0, X, nullptr, u, v); return s.normal(u, v); }
  E3 outward(int f, const E3 &X) const { return normal(m.F[f].surf, X) * Expr((double)sg.at(f)); }
  // outward direction of a wall within the plane normal to d
  template <class T> static Vec3<T> level(const Vec3<T> &n, const Vec3<T> &d) { return unit(n - d * dot(n, d)); }
  bool smooth(int e) { auto it = smooth_.find(e); if (it != smooth_.end()) return it->second; const auto &f = ef[e]; bool r = f.size() == 2 && f[0] != f[1]; for (double t : {0.27, 0.64}) if (r) { const V3 X = m.epoint(e, t); if (norm(cross(outward(f[0], X), outward(f[1], X))) > 1e-6) r = false; } return smooth_[e] = r; }
  template <class F> bool always(F test) { if (near.empty()) near = varied(m, L); if (!test(m.ev())) return false; for (auto &e : near) if (!test(*e)) return false; return true; }
  // the values of the three given directions at other parameters
  struct Frame { V3 o, N, d; }; Frame frame(Eval<double> &E) const { E.grow(); ExprEval<double> q{&E.x}; return {q(o), q(N), q(d)}; }
  static bool parallel(const V3 &a, const V3 &b) { return norm(cross(a, b)) < 1e-9 * norm(a) * norm(b); }
  bool straight_up() { return sheet < 0 && always([&](Eval<double> &E) { const Frame q = frame(E); return parallel(q.N, q.d); }); }      // direction normal to the neutral plane
  // The normal of the drafted wall is cos(angle) m + sin(angle) d with a unit vector m normal to d. It is normal to the tangent t of the neutral curve, too: with
  // t = t_h + t_d d this fixes m = k e + sqrt(1 - k^2) w, e = t_h / |t_h|, k = -tan(angle) t_d / |t_h|, w = side (e x d) on the outer side.
  template <class T> static bool level_of(const Vec3<T> &t, const Vec3<T> &d, const T &slope, double side, Vec3<T> &m) { const T td = dot(t, d); const Vec3<T> h = t - d * td; const T l = norm(h); if (!(val(l) > 1e-6 * norm(val(t)))) return false; const T k = -(slope * td) / l; if (!(std::fabs(val(k)) < 1 - 1e-6)) return false; const Vec3<T> e = h / l; m = e * k + cross(e, d) * (T(side) * sqrt(T(1.0) - k * k)); return true; }

  // -------------------------------------------------------------------------------------------------- new surfaces
  int surface(int f) {
    const Surf<Expr> s = m.surfs[m.F[f].surf]; const Surf<double> S0 = old(f); const std::string name = "face " + id(f);
    if (sheet >= 0 && !(s.type == ST::Plane && straight(f))) return section(f, name);
    switch (s.type) {
      case ST::Plane: { const V3 n0 = unit(cross(S0.ex, S0.ey)) * double(sg[f]); E3 n = unit(cross(s.ex, s.ey)) * Expr((double)sg[f]); if (norm(cross(n0, val(N))) < 1e-6) fail(name + " is parallel to the neutral plane");
        // axis: the line in both planes. The new normal is normal to it and makes the angle with the plane normal to d
        const E3 l = unit(cross(N, n)), p = o + unit(n - N * dot(n, N)) * (dot(n, s.o - o) / norm(n - N * dot(n, N))), dp = d - l * dot(d, l); const Expr c1 = norm(dp), k = sin(ang) / c1; if (std::fabs(val(k)) > 1 - 1e-9) fail(name + " cannot have this angle: its axis in the neutral plane is too oblique to the direction");
        const E3 e1 = dp / c1; E3 e2 = cross(l, e1); if (dot(val(e2), n0) < 0) e2 = -e2; if (dot(val(e2), n0) < 1e-6) fail(name + " is normal to the direction"); const E3 t = e1 * k + e2 * sqrt(Expr(1.0) - k * k); Surf<Expr> r; r.type = ST::Plane; r.o = p; r.ex = l; r.ey = cross(t, l); return m.add_surf(r); }
      case ST::Cone: case ST::Apex: { const int si = m.F[f].surf; if (!always([&](Eval<double> &E) { return parallel(E.surf(si).ez, frame(E).d); })) { const V3 D = val(d); for (auto &z : m.facets(f).uv) if (std::fabs(dot(S0.normal(z.u, z.v), D)) > 0.99) fail("the axis of " + name + " (a cylinder or cone) is not parallel to the direction, and the face is normal to the direction at one of its points; if it is the fillet at the foot of a wall, draft first and fillet afterwards"); return section(f, name); } if (!straight_up()) return oblique(f, name);
        const Expr h = dot(o - s.o, N) / dot(s.ez, N), R = s.type == ST::Cone ? s.a + s.b * h : h * tan(s.a); if (!(val(R) > tol)) fail(name + " (a cone) does not reach the neutral plane"); const V2 c = m.interior_uv(f); const V3 X = S0.eval<double>(c.u, c.v), q = X - S0.o - S0.ez * dot(X - S0.o, S0.ez);
        const double side = (dot(q, outward(f, X)) > 0 ? -1 : 1) * (dot(S0.ez, val(d)) > 0 ? 1 : -1); Surf<Expr> r; r.type = ST::Cone; r.o = s.o + s.ez * h; r.ex = s.ex; r.ey = s.ey; r.ez = s.ez; r.a = R; r.b = tan(ang) * Expr(side); if (s.type == ST::Cone) r.u0 = s.u0, r.u1 = s.u1; else r.u0 = -PI, r.u1 = PI; return cone(f, r, name); }
      case ST::Sphere: case ST::Torus: { const bool ball = s.type == ST::Sphere; const int si = m.F[f].surf; if (!straight_up() || (!ball && !always([&](Eval<double> &E) { return parallel(E.surf(si).ez, frame(E).d); }))) return section(f, name);
        // coaxial with the direction: the section with the neutral plane is a circle, the wall a cone
        const std::string kind = ball ? " (a sphere)" : " (a torus)"; const Expr h = dot(o - s.o, d), r = ball ? s.a : s.b, q = r * r - h * h; if (!(val(q) > 1e-6 * val(r) * val(r))) fail(name + kind + " does not reach the neutral plane"); const V2 c = m.interior_uv(f); const V3 X = S0.eval<double>(c.u, c.v), D = val(d), x = X - S0.o - D * dot(X - S0.o, D); if (!(norm(x) > 1e-6 * val(r))) fail(name + kind + " lies around its pole and is no wall");
        for (auto &z : m.facets(f).uv) if (std::fabs(dot(S0.normal(z.u, z.v), D)) > 0.999) fail(name + kind + " is normal to the direction at one of its points and is no wall");
        const bool inner = !ball && norm(x) < S0.a; Surf<Expr> k; k.type = ST::Cone; k.o = s.o + d * h; k.ez = d; const V3 e = unit(x), g = std::fabs(D.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0); const E3 a = unit(cross(d, cst(g))), b = cross(d, a); const double w = std::atan2(dot(e, val(b)), dot(e, val(a))); k.ex = a * Expr(std::cos(w)) + b * Expr(std::sin(w)); k.ey = cross(d, k.ex); k.a = ball ? sqrt(q) : inner ? s.a - sqrt(q) : s.a + sqrt(q); if (!(val(k.a) > tol)) fail(name + kind + " reaches the axis at the neutral plane");
        k.b = tan(ang) * Expr(dot(outward(f, X), e) > 0 ? -1.0 : 1.0); k.u0 = -PI; k.u1 = PI; return cone(f, k, name); }
      case ST::Nurbs: return ruled(f, name); }
    return -1; }
  int cone(int f, Surf<Expr> &r, const std::string &name) {      // checked over the height of the face
    const V3 O = val(r.o), Z = val(r.ez); double lo = 1e300, hi = -1e300; for (auto &e : m.F[f].loops) for (auto &g : e) for (auto &x : m.E[g.e].poly) { const double z = dot(x - O, Z); lo = std::min(lo, z); hi = std::max(hi, z); if (val(r.a) + val(r.b) * z < tol) fail("the angle is too large: " + name + " would reach its axis"); }
    r.v0 = lo; r.v1 = hi; return m.add_surf(r); }

  // Surface of constant slope through a curve, given by its point X and tangent T at the parameter u as numbers and as expressions. The breaks are the parameters
  // where the curve is not smooth.
  using CurveN = std::function<void(double, V3 &, V3 &)>; using CurveE = std::function<void(double, E3 &, E3 &)>;
  int slope(int f, const std::string &name, std::vector<double> br, const CurveN &num, const CurveE &sym) {
    const V3 D = val(d); const double t0 = std::tan(val(ang)); double lo = 1e300, hi = -1e300, cl = 1e300, ch = -1e300; for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &x : m.E[h.e].poly) { const double z = dot(x, D); lo = std::min(lo, z); hi = std::max(hi, z); }
    double side; { V3 X, T; num(0.5 * (br.front() + br.back()), X, T); side = dot(cross(T, D), outward(f, X)) > 0 ? 1 : -1; }
    auto both = [&](double u, V3 &X, V3 &M) { V3 T; num(u, X, T); if (!level_of<double>(T, D, t0, side, M)) fail(name + " cannot have this angle: the neutral curve is too steep"); };
    for (size_t i = 0; i + 1 < br.size(); i++) for (int k = 0; k <= 4; k++) { V3 X, T; num(br[i] + (br[i + 1] - br[i]) * k / 4, X, T); const double z = dot(X, D); cl = std::min(cl, z); ch = std::max(ch, z); } const double pad = far + 0.01 * L + 0.1 * (ch - cl); lo = std::min(0.0, lo - ch) - pad; hi = std::max(0.0, hi - cl) + pad; const double reach = std::max(-lo, hi);
    double worst = 0; br = refined(br, 9, 1e-10 * L, 6, [&](double u) { V3 X, M; both(u, X, M); return std::vector<V3>{X, M * reach}; }, worst); if (worst > 1e-8 * L) fail(name + " is curved too sharply");
    br = halved(br, std::max<int>(2, (24 + br.size() - 2) / (br.size() - 1)));      // fine enough for the triangles of the checks below
    const Pieces P(br, 9); const Expr t = tan(ang); std::vector<E3> x, y; for (size_t i = 0; i < P.t.size(); i++) { E3 X, T, M; sym(P.t[i], X, T); if (!level_of<Expr>(T, d, t, side, M)) fail(name + " cannot have this angle: the neutral curve is too steep"); x.push_back(X); y.push_back(M); }
    const auto cx = P(x), cy = P(y); Surf<Expr> r; r.type = ST::Nurbs; r.pu = P.p; r.pv = 1; r.nv = 2; r.nu = (int)cx.size(); for (size_t i = 0; i < cx.size(); i++) { const E3 g = d - cy[i] * t; r.cp.push_back(cx[i] + g * Expr(lo)); r.cp.push_back(cx[i] + g * Expr(hi)); }
    r.ku = std::make_shared<std::vector<double>>(P.K); r.kv = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 1, 1}); r.u0 = br.front(); r.u1 = br.back(); return m.add_surf(r); }

  // How far a wall is needed beyond its outline: not at all between smooth seams, which stay on their rulings. A long continuation may curl and come back.
  double beyond(int f) { for (auto &l : m.F[f].loops) for (auto &h : l) { if (smooth(h.e)) continue; double lo = 1e300, hi = -1e300; for (auto &x : m.E[h.e].poly) { const double z = dot(x, val(d)); lo = std::min(lo, z); hi = std::max(hi, z); } if (hi - lo > 0.2 * m.E[h.e].len) return far; } return std::min(far, 0.01 * L); }
  // extruded spline: its profile in the neutral plane
  int ruled(int f, const std::string &name) {
    const int s0 = m.F[f].surf; const auto line = [&](const Surf<double> &s, const V3 &dir, bool alongv) { if (s.hasoff || (alongv ? s.pv != 1 || s.nv != 2 : s.pu != 1 || s.nu != 2)) return false; const int n = alongv ? s.nu : s.nv; const V3 g = alongv ? s.cp[1] - s.cp[0] : s.cp[s.nv] - s.cp[0]; if (!parallel(g, dir)) return false;
      for (int i = 0; i < n; i++) { const int a = alongv ? 2 * i : i, b = alongv ? 2 * i + 1 : s.nv + i; if (norm(s.cp[b] - s.cp[a] - g) > 1e-9 * norm(g) + 1e-12 * L || (!s.w.empty() && std::fabs(s.w[a] - s.w[b]) > 1e-12)) return false; } return true; };
    bool v = true; if (!always([&](Eval<double> &E) { return line(E.surf(s0), frame(E).d, true); })) { v = false; if (!always([&](Eval<double> &E) { return line(E.surf(s0), frame(E).d, false); })) return section(f, name); }
    const Surf<Expr> s = m.surfs[continued_surface(m, s0, beyond(f))]; Curve<Expr> c; c.type = CT::Nurbs; c.p = v ? s.pu : s.pv; c.k = v ? s.ku : s.kv; for (int i = 0; i < (v ? s.nu : s.nv); i++) { const int a = v ? 2 * i : i; const E3 p = s.cp[a]; c.cp.push_back(p + d * (dot(o - p, N) / dot(d, N))); if (!s.w.empty()) c.w.push_back(s.w[a]); }
    const Curve<double> C = c.map([](const auto &x) { return val(x); }); const auto br = rough(*c.k, c.p); auto in = [&, br](double u) { return std::min(br.back(), std::max(br.front(), u)); };
    return slope(f, name, br, [&](double u, V3 &X, V3 &T) { X = C.eval<double>(in(u)); T = C.d1(in(u)); }, [&](double u, E3 &X, E3 &T) { X = c.eval<Expr>(Expr(in(u))); T = c.d1(Expr(in(u))); }); }

  // cylinder or cone about the direction and an oblique neutral plane: the neutral curve is an ellipse
  int oblique(int f, const std::string &name) {
    const Surf<Expr> s = m.surfs[m.F[f].surf]; const Surf<double> S = old(f); const bool tip = s.type == ST::Apex; double lo = 1e300, hi = -1e300, last = 0; bool any = false; const V2 c = m.interior_uv(f); { const V3 x = S.eval<double>(c.u, c.v) - S.o; last = std::atan2(dot(x, S.ey), dot(x, S.ex)); } const double mid = last;
    for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &x : m.E[h.e].poly) { const V3 q = x - S.o; const double r = std::hypot(dot(q, S.ex), dot(q, S.ey)); if (r < tol) continue; double a = std::atan2(dot(q, S.ey), dot(q, S.ex)); a -= 2 * PI * std::round((a - mid) / (2 * PI)); lo = std::min(lo, a); hi = std::max(hi, a); any = true; } const double R0 = tip ? 0.1 * L : S.a, more = std::min(0.6, beyond(f) / std::max(R0, 1e-3 * L)); if (!any || hi - lo > PI + 1e-6) fail(name + " goes around the direction by more than half a turn"); lo -= more; hi += more;
    // r = a + b z with z = (o - s.o - r e) . N / ez . N along the axis
    const Expr a = tip ? Expr(0.0) : s.a, b = tip ? tan(s.a) : s.b, zn = dot(s.ez, N), z0 = dot(o - s.o, N) / zn; const E3 oo = s.o; auto sym = [&](double u, E3 &X, E3 &T) { const E3 e = s.ex * Expr(std::cos(u)) + s.ey * Expr(std::sin(u)), g = s.ey * Expr(std::cos(u)) - s.ex * Expr(std::sin(u)); const Expr en = dot(e, N) / zn, gn = dot(g, N) / zn, D = Expr(1.0) + b * en, r = (a + b * z0) / D, dr = -(r * b * gn) / D; if (!(val(D) > 1e-3 && val(r) > tol)) fail(name + " (a cone) does not reach the neutral plane"); X = oo + e * r + s.ez * (z0 - r * en); T = e * dr + g * r - s.ez * (dr * en + r * gn); };
    return slope(f, name, {lo, 0.5 * (lo + hi), hi}, [&](double u, V3 &X, V3 &T) { E3 x, t; sym(u, x, t); X = val(x); T = val(t); }, sym); }

  int plane(const E3 &p, const E3 &n) { Surf<Expr> s; s.type = ST::Plane; s.o = p; s.ex = unit(cross(n, cst(std::fabs(val(n).x) < 0.6 * norm(val(n)) ? V3(1, 0, 0) : V3(0, 1, 0)))); s.ey = cross(unit(n), s.ex); return m.add_surf(s); }
  // A flat wall that meets a curved parting surface in a straight line is turned about it: the same as a neutral plane through the line, normal to the wall
  bool straight(int f) {
    const auto &l = walls.at(f).line; if (l.empty()) return false; const int a = m.E[l[0]].v0, c = m.E[l[0]].v1;
    if (!always([&](Eval<double> &E) { const V3 A = E.vertex(a), g = unit(E.vertex(c) - A); for (int e : l) for (double t : {0.0, 0.3, 0.6, 1.0}) if (norm(cross(E.edge(e, t) - A, g)) > 1e-11 * L) return false; return true; })) return false;
    const Surf<Expr> &s = m.surfs[m.F[f].surf]; const E3 k = cross(unit(m.vexpr(c) - m.vexpr(a)), unit(cross(s.ex, s.ey))); if (std::fabs(dot(val(k), val(d))) < 1e-6) fail("the parting line on face " + id(f) + " runs along the direction"); o = m.vexpr(a); N = k; return true; }

  // Smooth edges between two walls that stay at one height (the equator of a sphere): both walls get the same surface, and the
  // edge is its section at the old height.
  std::map<int, int> levels;                                // edge -> plane
  void level_edges() {
    for (auto &q : ef) { const int e = q.first; if (q.second.size() != 2 || !smooth(e) || !walls.count(q.second[0])) continue; use(q.second[0]); if (sheet >= 0 || !always([&](Eval<double> &E) { const V3 n = frame(E).N, X = E.vertex(m.E[e].v0); for (double t : {0.2, 0.55, 1.0}) if (std::fabs(dot(E.edge(e, t) - X, n)) > 1e-11 * L) return false; return true; })) continue; if (!straight_up()) continue;
      levels[e] = plane(m.vexpr(m.E[e].v0), N); } }

  // Any other face: its section with the neutral plane is followed over the face and a little beyond. The parameter is the position along a fixed chord, renewed where the
  // curve turns, so that it is smooth; points are vertices on the face, the neutral plane
  // and a plane normal to the curve: with planes normal to the chords their speed along the curve would jump where the chord changes, and the interpolated derivatives would be wrong.
  std::map<int, int> done; int wall(int f) { auto it = done.find(f); if (it != done.end()) return it->second; done[f] = -1; use(f); return done[f] = surface(f); }      // -1: under way
  int section(int f, const std::string &name) {
    const double past = beyond(f); const int s0 = continued_surface(m, m.F[f].surf, past); const Surf<double> S = m.ev().surf(s0); const V3 O = val(o); const Facets &T = m.facets(f); V3 X; bool hit = false; const auto &line = walls.at(f).line; if (!line.empty()) X = m.epoint(line[line.size() / 2], 0.5), hit = true;
    const int s1 = sheet < 0 ? -1 : continued_surface(m, sheet, past); const std::string what = sheet < 0 ? "the neutral plane" : "the parting surface"; auto foot = [&](const V3 &Y, V3 &F, V3 &n) { if (s1 < 0) { F = O; n = val(N); return; } const auto &Q = m.ev().surf(s1); const V2 c = project(Q, Y); F = Q.eval<double>(c.u, c.v); n = Q.normal(c.u, c.v); };      // of the neutral surface next to Y
    if (const V3 n = val(N); !hit) for (auto &t : T.t) { for (int k = 0; k < 3 && !hit; k++) { const V3 a = T.x[t[k]], b = T.x[t[(k + 1) % 3]]; const double p = dot(a - O, n), q = dot(b - O, n); if ((p > 0) == (q > 0)) continue; X = a + (b - a) * (p / (p - q)); hit = true; } if (hit) break; }
    if (!hit) for (auto &l : m.F[f].loops) for (auto &h : l) if (levels.count(h.e)) { const V3 q = m.epoint(h.e, 0.5); if (std::fabs(dot(q - O, val(N))) < tol) X = q, hit = true; }      // the neutral plane goes through a level edge
    if (!hit) for (auto &l : m.F[f].loops) for (auto &h : l) if (levels.count(h.e)) for (int g : ef[h.e]) if (const int k = g == f ? -1 : wall(g); k >= 0) return k;      // the wall continues that of the neighbour
    if (!hit) fail(name + " does not reach " + what);
    auto solve = [&](V3 &Y, const V3 &G, const V3 &t) { for (int it = 0; it < 40; it++) { const V2 c = project(S, Y); const V3 k = S.normal(c.u, c.v), F = S.eval<double>(c.u, c.v); V3 A, n; foot(Y, A, n); const double det = dot(k, cross(n, t)); if (!(std::fabs(det) > 1e-6)) return false; const V3 h = (cross(n, t) * dot(k, Y - F) + cross(t, k) * dot(n, Y - A) + cross(k, n) * dot(t, Y - G)) * (1 / det); Y = Y - h; if (norm(h) < 1e-14 * (L + norm(Y))) break; } const V2 c = project(S, Y); V3 A, n; foot(Y, A, n); return norm(S.eval<double>(c.u, c.v) - Y) < 1e-11 * (L + norm(Y)) && (s1 < 0 || norm(A - Y) < 1e-11 * (L + norm(Y))); };      // fails beyond the end of the surface
    auto dir = [&](const V3 &Y) { const V2 c = project(S, Y); V3 A, n; foot(Y, A, n); return cross(S.normal(c.u, c.v), n); }; { const V3 t = unit(dir(X)); if (!solve(X, X, t)) fail(name + " touches " + what); }
    const double step = std::max(T.box.diag() / 60, 1e-3 * L); auto close = [&](const V3 &Y) { const V2 c = project(m.ev().surf(m.F[f].surf), Y); if (m.locate(f, Y, c, tol) >= 0) return true; for (auto &l : m.F[f].loops) for (auto &h : l) { BBox b = m.E[h.e].box; b.grow(past + step); double z; if (b.has(Y) && m.eproject(h.e, Y, z) < past + step) return true; } return false; };
    std::vector<V3> path{X}; for (int way : {1, -1}) { V3 Y = X; double h = step; int outside = 0; for (int it = 0; it < 4000; it++) { const V3 t = dir(Y); if (norm(t) < 1e-3) fail(name + " is parallel to " + what + " at one of its points"); const V3 u = unit(t) * double(way), G = Y + u * h; V3 Z = G; if (!solve(Z, G, u) || dot(unit(dir(Z)) * double(way), u) < 0.99) { h *= 0.5; if (h > 1e-5 * L) continue; break; } if (it > 3 && norm(Z - X) < h) fail(name + " is met by " + what + " in a curve that closes: the angle is too large, or the face has to be divided first"); Y = Z; path.insert(way > 0 ? path.end() : path.begin(), Y); h = std::min(step, 1.5 * h); if (!close(Y) && ++outside > 1) break; } }
    if (path.size() < 3) fail(name + " is met by " + what + " in a point only");
    // breaks: turns of more than half a radian, and the knots of a spline
    std::vector<size_t> cut{0}; V3 first = path[1] - path[0]; std::vector<V3> knot; for (size_t i = 1; i + 1 < path.size(); i++) if (dot(unit(path[i + 1] - path[i]), unit(first)) < 0.87) cut.push_back(i), first = path[i + 1] - path[i]; cut.push_back(path.size() - 1);
    struct Leg { V3 a, t; double l; }; std::vector<Leg> legs; for (size_t i = 0; i + 1 < cut.size(); i++) { const V3 a = path[cut[i]], b = path[cut[i + 1]]; legs.push_back({a, unit(b - a), norm(b - a)}); }
    auto leg = [&](double u, double &w) { const size_t i = std::min(legs.size() - 1, (size_t)std::max(0.0, std::floor(u))); w = u - double(i); return i; };
    auto num = [&](double u, V3 &Y, V3 &t) { double w; const size_t i = leg(u, w); const Leg &g = legs[i]; const V3 G = g.a + g.t * (w * g.l); size_t k = cut[i]; while (k + 2 <= cut[i + 1] && dot(path[k + 1] - G, g.t) < 0) k++; const double p = dot(path[k] - G, g.t), q = dot(path[k + 1] - G, g.t); Y = path[k] + (path[k + 1] - path[k]) * (q > p ? std::min(1.0, std::max(0.0, -p / (q - p))) : 0.0); if (!solve(Y, G, g.t)) fail(name + ": its section with " + what + " cannot be followed"); t = dir(Y); if (dot(t, g.t) < 0) t = -t; };
    std::vector<double> br; for (size_t i = 0; i <= legs.size(); i++) br.push_back(double(i)); if (S.type == ST::Nurbs) { const auto ku = rough(*S.ku, S.pu), kv = rough(*S.kv, S.pv); const int M = 40 * (int)legs.size(); auto uv = [&](double u) { V3 Y, t; num(u, Y, t); return project(S, Y); }; V2 a = uv(0); for (int i = 0; i < M; i++) { const double x = double(i) * legs.size() / M, y = double(i + 1) * legs.size() / M; const V2 b = uv(y); for (int k = 0; k < 2; k++) for (double q : k ? kv : ku) { auto g = [&](const V2 &c) { return (k ? c.v : c.u) - q; }; if ((g(a) > 0) == (g(b) > 0)) continue; double l = x, r = y; const bool up = g(a) > 0; for (int z = 0; z < 45; z++) { const double c = 0.5 * (l + r); ((g(uv(c)) > 0) == up ? l : r) = c; } br.push_back(0.5 * (l + r)); } a = b; } std::sort(br.begin(), br.end()); std::vector<double> z{br[0]}; for (double x : br) if (x - z.back() > 1e-7) z.push_back(x); br = z; }
    const int neutral = s1 < 0 ? plane(o, N) : s1; const Surf<Expr> Se = m.surfs[s0], Ne = m.surfs[neutral];
    return slope(f, name, br, num, [&](double u, E3 &Y, E3 &t) { V3 y, tt; num(u, y, tt); const V3 g = unit(tt); Surf<Expr> a; a.type = ST::Plane; a.o = cst(y); const V3 e = unit(cross(g, std::fabs(g.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))); a.ex = cst(e); a.ey = cst(cross(g, e)); Vertex v; v.x = y; v.surfs = {s0, neutral, m.add_surf(a)}; m.V.push_back(v); Y = m.vexpr((int)m.V.size() - 1); Expr p, q; Proj<Expr>::uv(Se, m.ev().surf(s0), Y, nullptr, p, q); E3 k = N; const E3 r = Se.normal(p, q); if (s1 >= 0) { Proj<Expr>::uv(Ne, m.ev().surf(s1), Y, nullptr, p, q); k = Ne.normal(p, q); } t = cross(r, k); if (dot(val(t), tt) < 0) t = -t; }); }

  // -------------------------------------------------------------------------------------------------- vertices and edges on them
  double off(int s, const V3 &X) const { const auto &Q = m.ev().surf(s); const V2 c = project(Q, X); return norm(X - Q.eval<double>(c.u, c.v)); }
  bool across(V3 &X, const std::vector<int> &su, const V3 &G, const V3 &t) const {      // the same where the two surfaces are a plane and a cone with its axis normal to it
    if (su.size() == 2) for (int k = 0; k < 2; k++) { const auto &C = m.ev().surf(su[k]), &F = m.ev().surf(su[1 - k]); if (C.type != ST::Cone || F.type != ST::Plane) continue;      // a plane across the axis of a cone: a circle, found at once where t is its tangent
      const V3 n = F.normal(0, 0), q = G - C.o, c = C.o + C.ez * dot(q, C.ez), e = G - c; const double l = norm(e), z = dot(F.o - C.o, n) * (dot(n, C.ez) > 0 ? 1 : -1), r = C.a + C.b * z; if (norm(cross(n, C.ez)) > 1e-14 || !(l > 1e-6 * L) || !(r > 1e-6 * L) || std::fabs(dot(t, C.ez)) > 1e-9 || std::fabs(dot(t, e)) > 1e-9 * l) break;
      X = C.o + C.ez * z + e * (r / l); return true; }
    return false; }
  bool onto(V3 &X, const std::vector<int> &su, const V3 &G, const V3 &t) const {      // nearest point on the surfaces, in the plane through G normal to t
    if (across(X, su, G, t)) return true;
    for (int it = 0; it < 60; it++) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; auto row = [&](const V3 &n, double r) { g += n * r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; };
      for (int s : su) { const auto &Q = m.ev().surf(s); const V2 c = project(Q, X); const V3 n = Q.normal(c.u, c.v); if (dot(n, n) > 0.5) row(n, dot(n, X - Q.eval<double>(c.u, c.v))); } row(t, dot(t, X - G));
      pinv_solve(A, B); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z; X = X - h; if (norm(h) < 1e-15 * (L + norm(X))) break; }
    for (int s : su) if (!(off(s, X) < tol)) return false; return true; }

  std::vector<int> tangent() {      // the walls and those that join them smoothly
    std::set<int> r; std::vector<int> todo; for (auto &q : walls) todo.push_back(q.first), r.insert(q.first); while (!todo.empty()) { const int f = todo.back(); todo.pop_back(); for (auto &l : m.F[f].loops) for (auto &h : l) if (smooth(h.e)) for (int g : ef[h.e]) if (r.insert(g).second) todo.push_back(g); } return {r.begin(), r.end()}; }
  // distance of X from the neutral surface, for a curved one along the direction from the points of the parting line
  double height(int f, const V3 &X) const { if (sheet < 0) return std::fabs(dot(X - val(o), val(N))); double r = 0; for (int e : walls.at(f).line) for (auto &p : m.E[e].poly) r = std::max(r, std::fabs(dot(X - p, val(d)))); return r; }
  // the point in which a smooth edge between two walls meets the neutral surface
  E3 crossing(int e, const std::string &pair) {
    const Edge E = m.E[e]; for (int v : {E.v0, E.v1}) for (int g : ve[v]) if (job.fixed.count(g)) return m.vexpr(v);
    const int s = sheet < 0 ? plane(o, N) : sheet; const Surf<double> Q = m.ev().surf(s); auto side = [&](const V3 &X) { const V2 c = project(Q, X); return dot(X - Q.eval<double>(c.u, c.v), Q.normal(c.u, c.v)); };
    Vertex w; w.surfs = {s}; if (E.curve >= 0) w.curves = {E.curve}; else w.surfs.push_back(E.s1), w.surfs.push_back(E.s2); double z = -1; for (size_t i = 0; i + 1 < E.poly.size(); i++) { const double p = side(E.poly[i]), r = side(E.poly[i + 1]); if ((p > 0) != (r > 0)) z = E.pf[i] + (E.pf[i + 1] - E.pf[i]) * p / (p - r); }
    if (z < 0) fail("the edge between two walls " + pair + " does not reach " + (sheet < 0 ? "the neutral plane" : "the parting surface")); w.x = m.epoint(e, z); m.V.push_back(w); const int i = (int)m.V.size() - 1; const V3 y = m.ev().vertex(i); m.V[i].x = y; return m.vexpr(i); }

  // Model::cone6() for a part of a cone without triangles: the integral of (X - O) . (Su x Sv) over the chart, along v by a formula and around the outline by its pieces
  double cone6(int f, const V3 &O) const {
    const auto &S = m.ev().surf(m.F[f].surf); const V3 p = S.o - O; const double q = dot(p, S.ez), turn = dot(cross(S.ex, S.ey), S.ez) > 0 ? 1 : -1; double r = 0;
    for (auto &g : m.outline(f).seg) { const V2 c = (g.first + g.second) * 0.5; const double k = S.a - S.b * q + dot(p, S.ex) * std::cos(c.u) + dot(p, S.ey) * std::sin(c.u); r -= k * c.v * (S.a + 0.5 * S.b * c.v) * (g.second.u - g.first.u); } return 2 * turn * r; }
  // Proof that the boundary does not run into itself: every moved face and every other one have boxes that are apart, or one is flat and the other lies on one side of its plane and touches it in common
  // edges and corners only, or both lie on one cone beside a common ruling. A closed boundary of one piece without crossings, in which every edge is used once in both directions, is that of a
  // solid if its volume is positive. False if this does not decide.
  bool embedded(const Solid &R, const std::vector<FaceUse> &fresh) const {
    if (R.shells.size() != 1) return false; const auto &U = R.shells[0]; const double e = 1e-9 * L; std::map<int, std::pair<int, int>> use; for (auto &u : U) for (auto &l : m.F[u.f].loops) for (auto &h : l) { auto &q = use[h.e]; q.first++; q.second += (h.rev ? -1 : 1) * u.sign; } for (auto &q : use) if (q.second.first != 2 || q.second.second) return false;
    auto rims = [&](int f, auto test) { for (auto &l : m.F[f].loops) for (auto &h : l) if (!test(h.e)) return false; return true; };
    std::map<int, std::pair<std::set<int>, std::set<int>>> parts;      // edges and corners of a face, collected once: many walls stand on one plane
    auto aside = [&](int p, int w) { if (!m.flat(p)) return false; const auto &P = m.ev().surf(m.F[p].surf), &W = m.ev().surf(m.F[w].surf); if (W.type != ST::Plane && W.type != ST::Cone) return false;      // the rulings of a cone end at its outline
      const V3 n = P.normal(0, 0), o = P.o; auto &own = parts[p]; auto &es = own.first, &vs = own.second; if (es.empty()) rims(p, [&](int k) { es.insert(k); vs.insert(m.E[k].v0); vs.insert(m.E[k].v1); return true; }); int side = 0; bool off = false;
      const bool ok = rims(w, [&](int k) { const Edge &E = m.E[k]; if (es.count(k)) return true; const double bulge = 1.5 * E.sag; for (size_t i = 0; i < E.poly.size(); i++) { const double x = dot(E.poly[i] - o, n); const bool first = i == 0, last = i + 1 == E.poly.size();
          if (std::fabs(x) <= e + bulge) { if (bulge > 0 || !(first || last) || !vs.count(first ? E.v0 : E.v1)) return false; continue; } off = true; if (!side) side = x > 0 ? 1 : -1; if ((x > 0 ? 1 : -1) != side) return false; } return true; }); return ok && off; };
    auto beside = [&](int f, int g) { const auto &A = m.ev().surf(m.F[f].surf), &B = m.ev().surf(m.F[g].surf); if (A.type != ST::Cone || B.type != ST::Cone) return false; const V3 c = B.o - A.o; const double z = dot(c, A.ez), s = dot(A.ez, B.ez) > 0 ? 1 : -1; if (norm(cross(A.ez, B.ez)) > 1e-12 || norm(c - A.ez * z) > 1e-12 * L || std::fabs(A.a + A.b * z - B.a) > 1e-12 * L || std::fabs(A.b - s * B.b) > 1e-12) return false;
      auto wide = [&](int k) { double lo = 1e300, hi = -1e300; for (auto &q : m.outline(k).seg) lo = std::min(lo, q.first.u), hi = std::max(hi, q.first.u); return hi - lo; }; if (wide(f) + wide(g) > 2 * PI + 1e-9) return false;
      std::set<int> es; rims(f, [&](int k) { es.insert(k); return true; }); return !rims(g, [&](int k) { return !es.count(k) || norm(cross(m.V[m.E[k].v1].x - m.V[m.E[k].v0].x, A.ez)) > 0.999 * m.E[k].len || m.E[k].sag > 0; }); };
    std::vector<BBox> bx; for (auto &u : U) { bx.push_back(m.fbox(u.f)); bx.back().grow(e); } const BoxTree T(bx); std::set<int> moved; for (auto &u : fresh) moved.insert(u.f);
    for (size_t i = 0; i < U.size(); i++) if (moved.count(U[i].f)) for (int j : T.hits(bx[i])) { const int f = U[i].f, g = U[(size_t)j].f; if (f == g || (moved.count(g) && (size_t)j < i)) continue; if (!aside(f, g) && !aside(g, f) && !beside(f, g)) return false; }
    double v = 0; const V3 O = m.E[m.F[U[0].f].loops[0][0].e].poly[0]; for (auto &u : U) v += u.sign * (m.ev().surf(m.F[u.f].surf).type == ST::Cone ? cone6(u.f, O) : m.cone6(u.f, O)); return v > 1e-12 * L * L * L; }
  Solid run() {
    double hmax = 0; for (auto &q : walls) { const int f = q.first; use(f); const double rise = std::fabs(std::tan(val(ang))); for (auto &l : m.F[f].loops) for (auto &h : l) { double c = 1; for (int g : ef[h.e]) if (!walls.count(g)) { const V3 M = m.epoint(h.e, 0.5); c = std::max(0.1, norm(cross(outward(f, M), outward(g, M)))); }
        for (auto &x : m.E[h.e].poly) { const V3 k = outward(f, x), n = level(k, val(d)); hmax = std::max(hmax, height(f, x) / c * (rise + std::fabs(dot(k, val(d))) / std::max(1e-3, dot(k, n)))); } } } far = 2 * hmax + 1e-3 * L;
    level_edges(); for (auto &q : walls) sf[q.first] = wall(q.first); for (auto &q : ef) for (int f : q.second) if (!walls.count(f) && old(f).type == ST::Nurbs && sf[f] == m.F[f].surf) for (int g : q.second) if (walls.count(g)) { sf[f] = continued_surface(m, m.F[f].surf, far); break; }
    // Seams between faces in one plane, as on the tops of crossing ribs: where three other planes or surfaces fix the end, the seam follows it as a straight line
    std::set<int> seam; for (auto &q : ef) { const int e = q.first; if (q.second.size() != 2 || !smooth(e) || walls.count(q.second[0]) || walls.count(q.second[1]) || old(q.second[0]).type != ST::Plane || old(q.second[1]).type != ST::Plane) continue; const V3 a = m.V[m.E[e].v0].x, g = m.V[m.E[e].v1].x - a; if (norm(cross(m.epoint(e, 0.4) - a, g)) < 1e-9 * L * norm(g)) seam.insert(e); }
    auto fixed_by = [&](int v) { std::vector<V3> n; for (int f : vf[v]) n.push_back(outward(f, m.V[v].x)); for (size_t i = 0; i < n.size(); i++) for (size_t j = 0; j < i; j++) for (size_t k = 0; k < j; k++) if (std::fabs(dot(n[i], cross(n[j], n[k]))) > 1e-3) return true; return false; };
    // edges between tangent walls: straight lines through the neutral plane; those between other tangent faces keep their curve
    std::map<int, int> ec, nv, ne; for (auto &q : ef) { const int e = q.first; if (q.second.size() != 2) fail("the solid is not manifold"); if (!smooth(e)) continue; const Edge E = m.E[e]; const int f = q.second[0]; if (!walls.count(f)) { ec[e] = E.curve; continue; } use(f);
      const std::string pair = "(faces " + id(f) + " and " + id(q.second[1]) + ")"; if (levels.count(e)) continue; 
      const E3 a = m.vexpr(E.v0), g = m.vexpr(E.v1) - a; bool bent = false; for (double t : {0.3, 0.7}) if (norm(cross(m.epoint(e, t) - val(a), val(g))) > 1e-9 * L * norm(val(g))) bent = true; if (std::fabs(dot(val(g), val(sheet < 0 ? N : d))) < 1e-6 * norm(val(g))) fail("a wall passes smoothly into a face that cannot be drafted " + pair + ": draft before the fillet");
      int h = f; for (int k : q.second) if (m.surfs[m.F[k].surf].type != ST::Nurbs) h = k; use(h); E3 Q; const Surf<Expr> W = m.surfs[sf[h]];
      if (!bent && sheet < 0) Q = a + g * (dot(o - a, N) / dot(g, N)); else if (W.type == ST::Cone && straight_up()) { const E3 x = a - W.o, r = x - d * dot(x, d); Q = W.o + unit(r) * W.a; }      // seam of a surface of revolution: a line through the same angle
      else Q = crossing(e, pair);
      const E3 nq = outward(h, Q); E3 mq; if (bent && W.type == ST::Cone && straight_up()) mq = unit(Q - W.o) * Expr(dot(val(Q - W.o), val(nq)) > 0 ? 1.0 : -1.0); else if (const E3 t = cross(nq, sheet < 0 ? N : normal(sheet, Q)); !level_of<Expr>(t, d, tan(ang), dot(val(cross(t, d)), val(nq)) > 0 ? 1 : -1, mq)) fail("the walls " + pair + " cannot have this angle"); Curve<Expr> c; c.type = CT::Line; c.o = Q; c.ex = (d - mq * tan(ang)) * Expr(norm(val(g))); if (dot(val(c.ex), val(g)) < 0) c.ex = -c.ex; const double t0 = dot(val(a) - val(Q), val(c.ex)) / dot(val(c.ex), val(c.ex)); c.t0 = t0; c.t1 = t0 + 1; ec[e] = m.add_curve(c); }
    for (int e : job.fixed) { ne[e] = e; for (int v : {m.E[e].v0, m.E[e].v1}) nv[v] = v; }
    for (auto &q : vf) { const int v = q.first; if (nv.count(v)) continue; std::set<int> su, cu; bool still = true; const V3 X = m.V[v].x; for (int f : q.second) { su.insert(sf[f]); if (walls.count(f)) still = false; if (walls.count(f) && old(f).type == ST::Apex && norm(X - old(f).o) < tol) fail("a cone with its tip cannot be drafted (face " + id(f) + ")"); } if (still) { nv[v] = v; continue; }
      const bool own = fixed_by(v); for (int e : ve[v]) if (own && seam.count(e)) { const auto &g = ef[e]; if (sf[g[0]] != sf[g[1]] && su.count(sf[g[0]]) && su.count(sf[g[1]])) su.erase(sf[g[1]]); } else if (ec.count(e) && ec[e] >= 0) cu.insert(ec[e]); else if (levels.count(e)) su.insert(levels[e]); Vertex w; w.surfs.assign(su.begin(), su.end()); w.curves.assign(cu.begin(), cu.end()); w.x = X; for (int c : cu) { const auto &C = m.ev().curve(c); w.x = C.eval<double>(project(C, w.x)); } m.V.push_back(w); const int i = (int)m.V.size() - 1; const V3 Y = m.ev().vertex(i); m.V[i].x = Y;
      for (int s : su) if (off(s, Y) > tol) fail("more than three faces meet at a corner of a drafted wall and have no common point any more, near (" + std::to_string(X.x) + ", " + std::to_string(X.y) + ", " + std::to_string(X.z) + ")"); for (int c : cu) { const auto &C = m.ev().curve(c); if (norm(C.eval<double>(project(C, Y)) - Y) > tol) fail("a corner with smooth edges cannot follow the drafted walls"); } nv[v] = i; }
    const char *small = "the angle is too large: an edge vanishes";
    for (auto &q : ef) { if (ne.count(q.first)) continue; const int e = q.first, f = q.second[0], g = q.second[1]; const Edge E = m.E[e]; const int a = nv[E.v0], c = nv[E.v1]; const bool same = !walls.count(f) && !walls.count(g); if (same && a == E.v0 && c == E.v1) { ne[e] = e; continue; } if (norm(m.V[a].x - m.V[c].x) < tol && norm(m.V[E.v0].x - m.V[E.v1].x) > tol) fail(small); int id;
      if (seam.count(e)) { Curve<Expr> l; l.type = CT::Line; l.o = m.vexpr(a); l.ex = m.vexpr(c) - l.o; id = m.add_edge(m.add_curve(l), a, c, 0, 1); if (dot(m.etangent(id, 0.5), m.etangent(e, 0.5)) <= 0) fail(small); m.E[id].tags = E.tags; ne[e] = id; continue; }
      const int k = ec.count(e) ? ec[e] : same ? E.curve : -1; if (k < 0 && ec.count(e)) fail("a smooth edge next to a drafted wall cannot be continued");
      if (k >= 0) { const auto &C = m.ev().curve(k); const double z0 = walls.count(f) ? C.t0 : E.t0, z1 = walls.count(f) ? C.t1 : E.t1, t0 = project(C, m.V[a].x, &z0), t1 = project(C, m.V[c].x, &z1); if ((t1 - t0) * (z1 - z0) <= 0) fail(small); if (norm(C.eval<double>(t0) - m.V[a].x) > tol || norm(C.eval<double>(t1) - m.V[c].x) > tol) fail("a neighbouring spline edge would have to be continued"); id = m.add_edge(k, a, c, t0, t1); }
      else { std::vector<V3> p{m.V[a].x}; const int other = levels.count(e) ? levels[e] : sf[g]; const std::vector<int> two{sf[f], other}; const bool flat = m.surfs[sf[f]].type == ST::Plane && m.surfs[other].type == ST::Plane; V3 M = m.epoint(e, 0.5); const bool ring = !flat && across(M, two, M, unit(m.etangent(e, 0.5))); const int n = flat ? 1 : ring ? 4 : std::max(8, (int)E.poly.size() - 1);      // add_isect() finds the circle
        // every point moves in the plane normal to the old edge; what is missing at the ends (mitred corners) is spread along the edge
        auto moved = [&](double t, V3 &X) { X = m.epoint(e, t); const V3 G = X; return onto(X, two, G, unit(m.etangent(e, t))); }; V3 Y, da, dc; if (!flat) { da = moved(0, Y) ? m.V[a].x - Y : V3(); dc = moved(1, Y) ? m.V[c].x - Y : V3(); }
        for (int i = 1; i < n; i++) { const double t = double(i) / n; V3 X; if (!moved(t, X)) X = m.epoint(e, t); X = X + da * (1 - t) + dc * t; const V3 G = X; if (!onto(X, two, G, unit(m.etangent(e, t)))) fail("the drafted walls no longer meet their neighbours at an edge (angle too large?)"); p.push_back(X); } p.push_back(m.V[c].x); for (size_t i = 0; i + 1 < p.size(); i++) if (dot(p[i + 1] - p[i], m.etangent(e, (i + 0.5) / n)) <= 0) fail(small); id = m.add_isect(sf[f], other, a, c, p); }
      if (dot(m.etangent(id, 0.5), m.etangent(e, 0.5)) <= 0) fail(small); m.E[id].tags = E.tags; ne[e] = id; }
    Solid R; std::vector<FaceUse> fresh; for (auto &sh : S.shells) { R.shells.emplace_back(); for (auto &u : sh) { bool ch = walls.count(u.f); std::vector<std::vector<HE>> lo; for (auto &l : m.F[u.f].loops) { lo.emplace_back(); for (auto &h : l) { if (ne[h.e] != h.e) ch = true; lo.back().push_back({ne[h.e], h.rev}); } } if (!ch) { R.shells.back().push_back(u); continue; }
        const int f = m.add_face(sf[u.f], lo, m.F[u.f].tags); int sign = u.sign; const bool cone = m.surfs[sf[u.f]].type == ST::Cone && old(u.f).type == ST::Cone, plain = m.flat(f) || cone;      // the normals are the same along a ruling, so the outline shows all of them
        try { if (plain) m.sound(f); else m.facets(f); } catch (const std::runtime_error &) { fail("the angle is too large: the outline of face " + id(u.f) + " would cross itself"); }
        if (const auto q = outline_meets(m, f, m.tol * L, L); !q.empty()) fail("the angle is too large: the outline of face " + id(u.f) + " would touch itself at " + where(q[0].at));
        if (walls.count(u.f)) { use(u.f); const double ca = std::cos(val(ang)), sa = std::sin(val(ang)); const auto &Q = m.ev().surf(sf[u.f]); sign = 0; std::vector<V2> flat; const bool rays = cone && straight_up(); if (plain) for (auto &q : m.outline(f).seg) { bool seen = false; if (rays) for (auto &c : flat) if (std::fabs(c.u - q.first.u) < 1e-12) { seen = true; break; } if (!seen) flat.push_back(q.first); } /* one point on each ruling */ for (auto &c : plain ? flat : m.facets(f).uv) { const V3 X = Q.eval<double>(c.u, c.v); const int k = dot(Q.normal(c.u, c.v), target(u.f, X, ca, sa)) > 0 ? 1 : -1; if (sign && k != sign) fail("the angle is too large for the curvature of face " + id(u.f)); sign = k; } }
        fresh.push_back({f, sign}); R.shells.back().push_back({f, sign}); } }
    for (auto &u : fresh) if (!m.nested(u.f)) fail("the angle is too large: a wall passes over a hole or a boss in face " + id(u.f));      // no face crosses another one then
    if (embedded(R, fresh)) return R;
    // If all of the boundary lies on the inner side of every face, and that side is convex, the boundary is that of a convex body: no walls can run into each other.
    if (R.shells.size() == 1) { bool convex = true; double v = 0; const V3 O = m.E[m.F[R.shells[0][0].f].loops[0][0].e].poly[0]; std::vector<V3> at; for (auto &u : R.shells[0]) { v += u.sign * m.cone6(u.f, O); if (!m.flat(u.f)) { const auto &x = m.facets(u.f).x; at.insert(at.end(), x.begin(), x.end()); } else for (auto &l : m.F[u.f].loops) for (auto &h : l) at.insert(at.end(), m.E[h.e].poly.begin(), m.E[h.e].poly.end()); }
      for (auto &u : R.shells[0]) { if (!convex) break; const auto &S = m.ev().surf(m.F[u.f].surf); const double e = 1e-9 * L; if (S.type == ST::Plane) { const V3 n = S.normal(0, 0) * (double)u.sign, o = S.eval<double>(0, 0); for (auto &X : at) convex = convex && dot(X - o, n) <= e; continue; }
        if (S.type != ST::Cone) { convex = false; break; } const auto &F = m.facets(u.f); const V2 c = F.uv[F.t[0][0]]; const V3 y = S.eval<double>(c.u, c.v) - S.o; convex = dot(S.normal(c.u, c.v) * (double)u.sign, y - S.ez * dot(y, S.ez)) > 0;      /* material inside the cone, and on one side of its tip */
        for (auto &X : at) { const V3 z = X - S.o; const double k = dot(z, S.ez), r = S.a + S.b * k; convex = convex && r > -e && norm(z - S.ez * k) <= r + e; } }
      if (convex && v > 0) return R; }
    // the solid must lie on the inner side of all new faces and nowhere else: turns of the triangulated solid around points next to them
    // They are counted by the signed crossings of a line, which are the same for a closed surface; two lines have to agree, else the solid angle of all triangles is summed.
    struct Line { V3 a, b, d; std::vector<std::array<V2, 3>> t; std::vector<std::array<double, 3>> z; std::vector<int> s; BoxTree near; }; std::vector<Line> lines;      // near: of the triangles seen along the line
    for (const V3 &d0 : {V3(0.5392, 0.3517, 0.7651), V3(-0.4137, 0.8119, 0.4122)}) { Line q; q.d = unit(d0); const V3 w = cross(q.d, unit(val(d))); q.a = unit(norm(w) > 0.1 ? w : cross(q.d, V3(1, 0, 0)));      // walls rise along one axis of the boxes, which stay narrow
      q.b = cross(q.d, q.a); for (auto &sh : R.shells) for (auto &u : sh) { const auto &F = m.facets(u.f); for (auto &t : F.t) { std::array<V2, 3> p; std::array<double, 3> z; for (int k = 0; k < 3; k++) p[k] = {dot(F.x[t[k]], q.a), dot(F.x[t[k]], q.b)}, z[k] = dot(F.x[t[k]], q.d); q.t.push_back(p); q.z.push_back(z); q.s.push_back(u.sign); } } std::vector<BBox> bx(q.t.size()); for (size_t i = 0; i < bx.size(); i++) for (auto &c : q.t[i]) bx[i].add(V3(c.u, c.v, 0)); q.near = BoxTree(std::move(bx)); lines.push_back(std::move(q)); }
    auto crossings = [&](const Line &q, const V3 &X, int &n) { const V2 x{dot(X, q.a), dot(X, q.b)}; const double h = dot(X, q.d); n = 0; bool clear = true; const V3 at(x.u, x.v, 0); q.near.walk([&](const BBox &b) { return clear && b.has(at); }, [&](int i) { const auto &p = q.t[i];
        const double a = orient2(p[1], p[2], x), b = orient2(p[2], p[0], x); if ((a > 0 && b < 0) || (a < 0 && b > 0)) return; const double c = orient2(p[0], p[1], x), A = a + b + c; if (a == 0 || b == 0 || c == 0 || A == 0) { clear = false; return; } if ((a > 0) != (b > 0) || (b > 0) != (c > 0)) return; if (a * q.z[i][0] / A + b * q.z[i][1] / A + c * q.z[i][2] / A > h) n += (A > 0 ? 1 : -1) * q.s[i]; }); return clear; };
    auto turns = [&](const V3 &X) { int n0, n1; if (crossings(lines[0], X, n0) && crossings(lines[1], X, n1) && n0 == n1) return double(n0);
      double w = 0; for (auto &sh : R.shells) for (auto &u : sh) { const auto &F = m.facets(u.f); double a = 0; for (auto &t : F.t) { const V3 A = F.x[t[0]] - X, B = F.x[t[1]] - X, C = F.x[t[2]] - X; const double la = norm(A), lb = norm(B), lc = norm(C); a += 2 * std::atan2(dot(A, cross(B, C)), la * lb * lc + dot(A, B) * lc + dot(B, C) * la + dot(C, A) * lb); } w += a * u.sign; } return w / (4 * PI); };
    // (not next to an outline, where the triangles of the neighbours are too coarse to tell)
    auto rim = [&](int f, const V3 &X) { double r = 1e300; for (auto &l : m.F[f].loops) for (auto &h : l) { const auto &P = m.E[h.e].poly; for (size_t i = 0; i + 1 < P.size(); i++) { const V3 g = P[i + 1] - P[i]; const double t = dot(g, g) > 0 ? std::min(1.0, std::max(0.0, dot(X - P[i], g) / dot(g, g))) : 0; r = std::min(r, norm(X - P[i] - g * t)); } } return r; };
    size_t all = 0; for (auto &u : fresh) all += m.facets(u.f).t.size(); const size_t step = std::max<size_t>(1, all / 200); size_t i = 0;
    for (auto &u : fresh) { const auto &F = m.facets(u.f); const auto &Q = m.ev().surf(m.F[u.f].surf); const double h = std::max(1e-5 * L, 3 * F.dev); for (auto &t : F.t) { if (i++ % step) continue; const V2 c = (F.uv[t[0]] + F.uv[t[1]] + F.uv[t[2]]) * (1 / 3.); const V3 X = Q.eval<double>(c.u, c.v), n = Q.normal(c.u, c.v) * double(u.sign); if (rim(u.f, X) < 3 * h) continue; if (turns(X + n * h) > 0.75 || turns(X - n * h) < 0.25) fail("the angle is too large: walls run into each other"); } }
    Body whole; std::set<int> kept; for (auto &sh : R.shells) for (auto &u : sh) whole.faces.push_back(u.f), kept.insert(u.f); for (auto &u : fresh) kept.erase(u.f); apart(whole, kept);      // a small hole that a wall cuts can lie between those points
    return R; }
  void apart(const Body &b, const std::set<int> &kept) const { Near N(m, b); for (auto &q : crossings(N, 1e-9 * N.scale, -1, &kept)) fail("the angle is too large: a wall runs into another face near (" + std::to_string(q.p.a.x.x) + ", " + std::to_string(q.p.a.x.y) + ", " + std::to_string(q.p.a.x.z) + ")"); }
  // the outward normal that a drafted wall must have at X: from the old wall at the same height
  V3 target(int f, const V3 &X, double c, double s) const { return level(outward(f, X), val(d)) * c + val(d) * s; }      // c, s: of the angle
};

// Walls divided by a sheet. Only the walls are cut; the neighbours get the pieces of their edges.
struct Cutter {
  Model &m; Job &J; double L; struct Mark { int e, sheet; bool rev; }; std::map<int, std::vector<Mark>> marks; std::map<int, int> parent;      // of the pieces: edges on the sheet, and the wall before
  Cutter(Model &m_, Job &j, double size) : m(m_), J(j), L(size) {}
  Body square(const E3 &p, const E3 &a, const E3 &b) { const Expr s(L); const E3 x = a * s, y = b * s; return mk_face(m, {mk_polyline(m, {p - x - y, p + x - y, p + x + y, p - x + y}, true)}); }      // large enough for the solid around p
  int origin(int g, const std::vector<int> &faces) const { const V2 c = m.interior_uv(g); const V3 X = m.ev().surf(m.F[g].surf).eval<double>(c.u, c.v); for (int f : faces) if (m.F[f].surf == m.F[g].surf && m.locate(f, X, c, 1e-9 * L) >= 0) return f; return -1; }
  void cut(const std::vector<int> &faces, const Body &tool) {
    Body w; w.faces = faces; std::set<int> on; for (int f : tool.faces) on.insert(m.F[f].surf); for (int f : faces) if (on.count(m.F[f].surf)) fail("face " + std::to_string(J.name(f)) + " lies in the parting surface");
    const Body R = mk_boolean(m, w, tool, BoolOp::Fragment); std::map<int, int> sheet; std::map<int, std::vector<int>> made; for (int g : R.faces) if (on.count(m.F[g].surf)) { for (auto &l : m.F[g].loops) for (auto &h : l) sheet[h.e] = m.F[g].surf; }
    for (int g : R.faces) if (!on.count(m.F[g].surf)) { const int f = origin(g, faces); if (f < 0) fail("the walls cannot be divided at the parting line"); made[f].push_back(g); }
    std::map<int, std::vector<std::pair<double, HE>>> part; std::set<int> seen; for (int f : faces) { std::set<int> own; for (auto &l : m.F[f].loops) for (auto &h : l) own.insert(h.e);
      for (int g : made[f]) for (auto &l : m.F[g].loops) for (auto &h : l) { if (own.count(h.e) || !seen.insert(h.e).second) continue; const V3 X = m.epoint(h.e, 0.5); for (int e : own) { double z; if (m.eproject(e, X, z) < 1e-8 * L) { part[e].push_back({z, {h.e, dot(m.etangent(e, z), m.etangent(h.e, 0.5)) < 0}}); break; } } } }
    for (auto &q : part) std::sort(q.second.begin(), q.second.end(), [](auto &a, auto &b) { return a.first < b.first; });
    Solid S; std::map<int, Rule> walls; for (auto &sh : J.S.shells) { S.shells.emplace_back(); for (auto &u : sh) {
        if (auto it = made.find(u.f); it != made.end()) { for (int g : it->second) { S.shells.back().push_back({g, u.sign}); J.from[g] = J.name(u.f); parent[g] = u.f; if (J.walls.count(u.f)) walls[g] = J.walls.at(u.f); marks[g].clear(); for (auto &l : m.F[g].loops) for (auto &h : l) if (sheet.count(h.e)) marks[g].push_back({h.e, sheet[h.e], h.rev}); } continue; }
        const Face F = m.F[u.f]; std::vector<std::vector<HE>> lo; bool ch = false; for (auto &l : F.loops) { lo.emplace_back(); for (auto &h : l) { auto p = part.find(h.e); if (p == part.end()) { lo.back().push_back(h); continue; } ch = true; auto k = p->second; if (h.rev) std::reverse(k.begin(), k.end()); for (auto &x : k) lo.back().push_back({x.second.e, x.second.rev != h.rev}); } }
        const int f = ch ? m.add_face(F.surf, lo, F.tags) : u.f; if (ch) J.from[f] = J.name(u.f); if (J.walls.count(u.f)) walls[f] = J.walls.at(u.f); S.shells.back().push_back({f, u.sign}); } }
    J.S = S; J.walls = walls; }

  bool same(int a, int b) const {      // one surface: the halves of a sphere and the zones of a torus have charts of their own
    if (a == b) return true; const Surf<Expr> &p = m.surfs[a], &q = m.surfs[b]; if (p.type != q.type || (p.type != ST::Sphere && p.type != ST::Torus)) return false; auto apart = [](const E3 &x, const E3 &y) { return std::vector<Expr>{x.x - y.x, x.y - y.y, x.z - y.z}; };
    auto e = apart(p.o, q.o); e.push_back(p.a - q.a); if (p.type == ST::Torus) e.push_back(p.b - q.b); if (!vanishes(m, e, L)) return false; return p.type == ST::Sphere || (vanishes(m, apart(p.ex, q.ex), 1) && vanishes(m, apart(p.ez, q.ez), 1)); }
  int joined(int a, int b, const V3 &X) { Surf<Expr> p = m.surfs[a]; const Surf<Expr> &q = m.surfs[b]; if (a == b || p.type == ST::Sphere) return a; const double z = 2 * PI * std::round((project(m.ev().surf(a), X).v - project(m.ev().surf(b), X).v) / (2 * PI)); p.v0 = std::min(p.v0, q.v0 + z); p.v1 = std::max(p.v1, q.v1 + z); return m.add_surf(p); }
  // Zones of one surface that meet at a constant height (a sphere has a seam at its equator) become one face, so that the neutral curve can cross the seam.
  void join() {
    while (true) { std::map<int, std::vector<int>> at; std::map<int, int> sign; for (auto &sh : J.S.shells) for (auto &u : sh) sign[u.f] = u.sign; for (auto &q : J.walls) for (auto &l : m.F[q.first].loops) for (auto &h : l) at[h.e].push_back(q.first); int f = -1, g = -1; V3 X;
      for (auto &q : at) { if (q.second.size() != 2) continue; const int a = q.second[0], b = q.second[1]; if (a == b || !same(m.F[a].surf, m.F[b].surf) || sign[a] != sign[b]) continue; const V3 D = unit(val(J.walls.at(a).d)); bool level = true; for (auto &x : m.E[q.first].poly) if (std::fabs(dot(x - m.E[q.first].poly[0], D)) > 1e-9 * L) level = false; if (level) { f = a; g = b; X = m.epoint(q.first, 0.5); break; } }
      if (f < 0) return; std::map<int, int> n; for (int k : {f, g}) for (auto &l : m.F[k].loops) for (auto &h : l) n[h.e]++; std::multimap<int, HE> from; auto tail = [&](const HE &h) { return h.rev ? m.E[h.e].v1 : m.E[h.e].v0; }; auto head = [&](const HE &h) { return h.rev ? m.E[h.e].v0 : m.E[h.e].v1; };
      for (int k : {f, g}) for (auto &l : m.F[k].loops) for (auto &h : l) if (n[h.e] == 1) from.insert({tail(h), h}); for (auto &q : from) if (from.count(q.first) != 1) return; if (from.empty()) return;
      std::vector<std::vector<HE>> lo; while (!from.empty()) { lo.emplace_back(); auto it = from.begin(); while (it != from.end()) { const HE h = it->second; from.erase(it); lo.back().push_back(h); it = from.find(head(h)); } }
      std::vector<std::string> tags = m.F[f].tags; for (auto &t : m.F[g].tags) if (std::find(tags.begin(), tags.end(), t) == tags.end()) tags.push_back(t);
      const int k = m.add_face(joined(m.F[f].surf, m.F[g].surf, X), lo, tags); J.from[k] = J.name(f); J.walls[k] = J.walls.at(f); J.walls.erase(f); J.walls.erase(g); for (auto &sh : J.S.shells) { std::vector<FaceUse> r; for (auto &u : sh) if (u.f == f) r.push_back({k, u.sign}); else if (u.f != g) r.push_back(u); sh = r; } } }

  // The arcs of one circle that meet where a seam was removed become one edge: the seams between the halves of a torus.
  void arcs() {
    while (true) { std::map<int, std::set<int>> at; std::map<int, std::set<int>> of; for (auto &sh : J.S.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) { of[h.e].insert(u.f); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) at[v].insert(h.e); }
      auto circle = [&](int e) { const int c = m.E[e].curve; if (c < 0) return false; const Curve<Expr> &k = m.curves[c]; return k.type == CT::Ellipse && vanishes(m, {k.a - k.b}, L); };
      int a = -1, b = -1, mid = -1; for (auto &q : at) { if (q.second.size() != 2) continue; const int x = *q.second.begin(), y = *q.second.rbegin(); if (of[x] != of[y] || !circle(x) || !circle(y)) continue; bool ours = true; for (int f : of[x]) ours = ours && J.walls.count(f); const auto &p = m.curves[m.E[x].curve], &r = m.curves[m.E[y].curve]; const E3 g = p.o - r.o, n = cross(cross(p.ex, p.ey), cross(r.ex, r.ey));
        if (ours && vanishes(m, {g.x, g.y, g.z, p.a - r.a}, L) && vanishes(m, {n.x, n.y, n.z}, 1)) { a = x; b = y; mid = q.first; break; } }
      if (a < 0) return; const Edge A = m.E[a], B = m.E[b]; const bool front = A.v0 == mid; const int far = B.v0 == mid ? B.v1 : B.v0; if (far == (front ? A.v1 : A.v0)) return; const double t = front ? A.t0 : A.t1, w = (A.t1 > A.t0) == front ? -1 : 1, z = t + w * std::fabs(B.t1 - B.t0);
      const int e = front ? m.add_edge(A.curve, far, A.v1, z, A.t1) : m.add_edge(A.curve, A.v0, far, A.t0, z); m.E[e].tags = A.tags; const std::set<int> both = of[a];
      for (int f : both) { const Face F = m.F[f]; std::vector<std::vector<HE>> lo; for (auto &l : F.loops) { lo.emplace_back(); for (auto &h : l) if (h.e != b) lo.back().push_back(h.e == a ? HE{e, h.rev} : h); } const int k = m.add_face(F.surf, lo, F.tags); J.from[k] = J.name(f); J.walls[k] = J.walls.at(f); J.walls.erase(f); for (auto &sh : J.S.shells) for (auto &u : sh) if (u.f == f) u.f = k; } } }

  // Faces that run all the way around the direction in one piece (the zone of a sphere, a spline surface around a hole) are divided by a plane through an axis, since
  // the new wall needs a seam. They have two outlines or more along which the normal turns once.
  void rings() {
    std::map<int, V3> ring; for (auto &q : J.walls) { const int f = q.first; const auto &S = m.ev().surf(m.F[f].surf); if (S.type == ST::Plane || S.type == ST::Cone || S.type == ST::Apex) continue; const V3 D = unit(val(q.second.d)), a = unit(cross(D, std::fabs(D.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b = cross(D, a); int turns = 0; double least = 1e300;
      for (auto &l : m.F[f].loops) { double w = 0; BBox box; V3 sum; double len = 0; for (auto &h : l) { const auto &P = m.E[h.e].poly; double last = 0; for (size_t i = 0; i < P.size(); i++) { const V2 c = project(S, P[i]); const V3 n = S.normal(c.u, c.v); const double t = std::atan2(dot(n, b), dot(n, a)); if (i) { w += std::remainder(t - last, 2 * PI) * (h.rev ? -1 : 1); const double s = norm(P[i] - P[i - 1]); sum += (P[i] + P[i - 1]) * (0.5 * s); len += s; } last = t; box.add(P[i]); } } if (std::fabs(w) < PI) continue; turns++; if (box.diag() < least) least = box.diag(), ring[f] = S.type == ST::Sphere ? S.o : sum * (1 / len); }
      if (turns != 1) continue; if (S.type == ST::Sphere) fail("face " + std::to_string(J.name(f)) + " (a sphere) lies around its pole and is no wall"); ring.erase(f); }
    // rings that touch share the plane, those above one another its angle: the one farthest from the vertices
    std::map<int, std::vector<int>> at; for (auto &q : ring) for (auto &l : m.F[q.first].loops) for (auto &h : l) at[h.e].push_back(q.first);
    while (!ring.empty()) { std::vector<int> set{ring.begin()->first}; for (size_t i = 0; i < set.size(); i++) for (auto &l : m.F[set[i]].loops) for (auto &h : l) for (int g : at[h.e]) if (std::find(set.begin(), set.end(), g) == set.end()) set.push_back(g);
      const V3 c = ring[set[0]]; const E3 d = unit(J.walls.at(set[0]).d); const V3 D = val(d), g = std::fabs(D.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0), a = unit(cross(D, g)), b = cross(D, a); double best = -1, w = 0; for (int i = 0; i < 24; i++) { const double t = PI * (i + 0.5) / 24; const V3 n = b * std::cos(t) - a * std::sin(t); double z = 1e300; for (int f : set) for (auto &l : m.F[f].loops) for (auto &h : l) z = std::min(z, std::fabs(dot(m.V[m.E[h.e].v0].x - c, n))); if (z > best + 1e-9 * L) best = z, w = t; }
      const E3 A = unit(cross(d, cst(g))), B = cross(d, A); const Surf<Expr> s = m.surfs[m.F[set[0]].surf]; cut(set, square(s.type == ST::Sphere ? s.o : cst(c), d, A * Expr(std::cos(w)) + B * Expr(std::sin(w)))); for (int f : set) ring.erase(f); } }
};

// Corners of the parting line inside a wall: the wall is divided there by a plane through the direction and its own normal. The parts get their own surfaces of constant
// slope, which meet in a ridge or a valley from the corner on.
std::vector<int> corners(const Model &m, const std::vector<Cutter::Mark> &k) { std::map<int, int> at; std::vector<int> r; for (auto &x : k) for (int v : {m.E[x.e].v0, m.E[x.e].v1}) { auto it = at.find(v); if (it == at.end()) at[v] = x.sheet; else if (it->second != x.sheet) r.push_back(v); } return r; }
// Whether the parting line turns where it passes from the sheet s to t on the edge e
bool bends(Model &m, int e, int s, int t, double L) {
  const Surf<double> S = m.ev().surf(s), T = m.ev().surf(t); auto side = [&](double z) { const V3 X = m.epoint(e, z); const V2 c = project(S, X); return dot(X - S.eval<double>(c.u, c.v), S.normal(c.u, c.v)); };
  double lo = 0, hi = 1, a = side(0), b = side(1); if (std::fabs(a) < 1e-8 * L) hi = 0; else if (std::fabs(b) < 1e-8 * L) lo = 1; else if ((a > 0) == (b > 0)) return true; else for (int i = 0; i < 50; i++) { const double z = 0.5 * (lo + hi); ((side(z) > 0) == (a > 0) ? lo : hi) = z; }
  const V3 X = m.epoint(e, 0.5 * (lo + hi)); const V2 c = project(S, X), g = project(T, X); return norm(cross(S.normal(c.u, c.v), T.normal(g.u, g.v))) > 1e-9; }
bool divide(Model &m, Cutter &C, Job &J, const Job &before, double L) {
  std::map<int, std::vector<std::pair<E3, E3>>> cuts; for (auto &q : J.walls) for (int v : corners(m, C.marks[q.first])) { const int f = C.parent[q.first]; const E3 P = m.vexpr(v); bool known = false; for (auto &c : cuts[f]) if (norm(val(c.first) - val(P)) < 1e-9 * L) known = true; if (known) continue;
      const Surf<Expr> &s = m.surfs[m.F[f].surf]; Expr u, w; Proj<Expr>::uv(s, m.ev().surf(m.F[f].surf), P, nullptr, u, w); cuts[f].push_back({P, s.normal(u, w)}); }
  if (cuts.empty()) return false; J = before; std::map<int, int> root; for (auto &q : cuts) root[q.first] = q.first;
  for (auto &q : cuts) for (auto &c : q.second) { std::vector<int> now; for (auto &r : root) if (r.second == q.first && J.walls.count(r.first)) now.push_back(r.first); const E3 d = unit(J.walls.at(now[0]).d); C.cut(now, C.square(c.first, d, unit(c.second - d * dot(c.second, d)))); for (auto &w : J.walls) if (!root.count(w.first)) for (int f : now) if (C.parent.count(w.first) && C.parent[w.first] == f) root[w.first] = q.first; }
  return true; }

// The parting line on the walls, and their rules on its two sides. With one angle the walls stay whole, and only the line is needed.
void part(Model &m, Cutter &C, Job &J, const BBox &box, const Body *sheet, const Expr *other) {
  const Rule r = J.walls.begin()->second; const double L = box.diag(); Job before = J; std::vector<int> faces; for (auto &q : J.walls) faces.push_back(q.first); const E3 N = unit(r.N), c = cst((box.lo + box.hi) * 0.5), p = c - N * dot(c - r.o, N), a = unit(cross(N, cst(std::fabs(val(N).x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))));
  auto apart = [&](const Job &q) { std::vector<int> w; for (auto &x : q.walls) w.push_back(x.first); return w; }; C.cut(faces, sheet ? *sheet : C.square(p, a, cross(N, a))); if (sheet && divide(m, C, J, before, L)) { before = J; C.cut(apart(before), *sheet); } const V3 D = unit(val(r.d)), n = val(N) * (dot(val(N), D) > 0 ? 1.0 : -1.0); std::map<int, Rule> whole = before.walls;
  for (auto &q : J.walls) { const int f = q.first; const auto &k = C.marks[f]; const std::string name = "face " + std::to_string(J.name(f)); int side = 0;
    if (sheet) { if (k.empty()) fail(name + " does not reach the parting surface"); const auto &S = m.ev().surf(m.F[f].surf); std::set<int> once;
      for (auto &x : k) { if (x.sheet != k[0].sheet) fail("the parting line has a corner on " + name); if (!once.insert(x.e).second) fail("the parting surface ends inside " + name); const V3 X = m.epoint(x.e, 0.5); const V2 u = project(S, X); const double z = dot(cross(S.normal(u.u, u.v), unit(m.etangent(x.e, 0.5))), D) * (x.rev ? -1 : 1); if (std::fabs(z) < 1e-6) fail("the parting line on " + name + " runs along the direction: a step needs a slope"); const int w = z > 0 ? 1 : -1; if (side && w != side) fail(name + " meets the parting surface more than once"); side = w; }
      q.second.sheet = k[0].sheet; Rule &w = whole[C.parent[f]]; if (w.sheet >= 0 && w.sheet != k[0].sheet) fail("the parting line has a corner on " + name); w.sheet = k[0].sheet; for (auto &x : k) if (std::find(w.line.begin(), w.line.end(), x.e) == w.line.end()) w.line.push_back(x.e); }
    else { double far = 0; for (auto &x : m.facets(f).x) if (const double z = dot(x - val(r.o), n); std::fabs(z) > std::fabs(far)) far = z; side = far > 0 ? 1 : -1; }
    for (auto &x : k) q.second.line.push_back(x.e), J.fixed.insert(x.e); if (side < 0 && other) q.second.ang = *other, q.second.d = -r.d; }
  if (!other) { J = before; J.walls = whole; }
  if (sheet) { std::map<int, std::vector<int>> at; for (auto &q : J.walls) for (auto &l : m.F[q.first].loops) for (auto &h : l) at[h.e].push_back(q.first);
    for (auto &q : at) { if (q.second.size() != 2 || J.fixed.count(q.first)) continue; const int s = J.walls.at(q.second[0]).sheet, t = J.walls.at(q.second[1]).sheet; if (s == t || is(J.walls.at(q.second[0]).ang, 0) || !bends(m, q.first, s, t, L)) continue;
      if (std::fabs(val(J.walls.at(q.second[0]).ang)) < 1e-9) fail("at the angle zero the two parts of face " + std::to_string(J.name(q.second[0])) + " at a corner of the parting line have no edge in common: give the number 0 or a larger angle"); J.ridge.insert(q.first); } } }
}  // namespace

static Body draft_walls(Model &m, const Body &b, const std::vector<int> &faces, const Expr &angle, const E3 &o_, const E3 &n_, const E3 &d, const Body *sheet, const Expr *other) {
  if (b.solids.empty()) fail("a solid is needed"); for (const Expr *a : {&angle, other}) if (a && !(std::fabs(val(*a)) < 0.5 * PI - 1e-6)) fail("the angle must be between -90 and 90 degrees (it is given in radians)");
  E3 o = o_, n = n_; if (sheet) { std::set<int> s; for (int f : sheet->faces) s.insert(m.F[f].surf); if (s.empty() || !sheet->solids.empty()) fail("the parting surface must be a sheet"); if (const Surf<Expr> &p = m.surfs[*s.begin()]; s.size() == 1 && p.type == ST::Plane) o = p.o, n = cross(p.ex, p.ey), sheet = nullptr; else n = d; }
  if (!(norm(val(n)) > 0) || !(norm(val(d)) > 0)) fail("the normal of the neutral plane and the direction must not be zero"); if (std::fabs(dot(unit(val(n)), unit(val(d)))) < 1e-6) fail("the direction lies in the neutral plane");
  std::map<int, int> uses; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) uses[u.f]++; Body R = b; std::set<int> left(faces.begin(), faces.end());
  for (auto &s : R.solids) { Job J; const Rule rule{angle, o, n, d}; J.S = s; for (auto &sh : s.shells) for (auto &u : sh) if (left.count(u.f)) { J.walls[u.f] = rule; left.erase(u.f); } if (J.walls.empty()) continue; for (auto &sh : s.shells) for (auto &u : sh) if (uses[u.f] > 1) fail("solids that share faces are not supported: draft the parts before fragment()");
    Body one; one.solids = {s}; const BBox box = m.bbox(one); const double L = box.diag(); bool upright; { Drafter D(m, J, L); D.use(J.walls.begin()->first); upright = !sheet && D.straight_up(); for (int f : D.tangent()) J.walls[f] = rule; }
    Cutter C(m, J, L); if (!upright || other) C.join(), C.arcs(); C.rings(); if (sheet || other) part(m, C, J, box, sheet, other); s = Drafter(m, J, L).run(); }
  if (!left.empty()) fail("face " + std::to_string(*left.begin()) + " does not belong to the solid"); return R; }

// Blends at the foot or the top of the walls join them smoothly and would have to turn with them. They are taken away, the walls are drafted, and the edges are blended again
// with their radii: the result is that of the other order, first the draft and then the blends.
static Body draft_below_blends(Model &m, const Body &b, const std::vector<int> &faces, const E3 &d, const std::function<Body(const Body &, const std::vector<int> &)> &draft, bool merge = true) {
  const Job J{b.solids[0], {}, {}, {}, {}}; const double L = m.bbox(b).diag(); Drafter A(m, J, L); const V3 D = unit(val(d)); const std::set<int> chosen(faces.begin(), faces.end());
  auto place = [&](int f) { const V2 c = m.interior_uv(f); return where(m.ev().surf(m.F[f].surf).eval<double>(c.u, c.v)); };
  // round faces next to the walls, or to other such faces, whose slope changes; the round corners of upright edges have one slope and stay
  auto blend = [&](int f) { const Surf<double> &s = m.ev().surf(m.F[f].surf); if (s.type == ST::Plane || s.type == ST::Nurbs || s.type == ST::Apex) return false; double lo = 1, hi = -1; for (auto &z : m.facets(f).uv) { const double x = dot(s.normal(z.u, z.v), D); lo = std::min(lo, x); hi = std::max(hi, x); } return hi - lo > 0.1; };
  std::set<int> B, seen = chosen; std::vector<int> todo(faces.begin(), faces.end()); for (int f : faces) if (blend(f)) B.insert(f); while (!todo.empty()) { const int f = todo.back(); todo.pop_back(); for (auto &l : m.F[f].loops) for (auto &h : l) if (A.smooth(h.e)) for (int g : A.ef[h.e]) if (!seen.count(g)) { const bool r = blend(g); if (!r && B.count(f)) continue; seen.insert(g); if (r) B.insert(g); todo.push_back(g); } }
  if (B.empty() || std::all_of(faces.begin(), faces.end(), [&](int f) { return B.count(f) > 0; })) return Body();      // round walls, not blends
  struct Edge2 { int a, c; Expr r; }; std::vector<Edge2> E; for (int f : B) { const Surf<Expr> &s = m.surfs[m.F[f].surf]; if (s.type == ST::Sphere) continue; std::set<int> side; for (auto &l : m.F[f].loops) for (auto &h : l) if (A.smooth(h.e)) for (int g : A.ef[h.e]) if (!B.count(g)) side.insert(g);
    if (s.type == ST::Cone && !is(s.b, 0)) fail("the cone at " + place(f) + " joins a wall smoothly and is no blend of one radius"); if (side.size() != 2) fail("the blend at " + place(f) + " does not join two faces: draft first and blend afterwards"); E.push_back({*side.begin(), *side.rbegin(), s.type == ST::Torus ? s.b : s.a}); }
  // connected blends go together, as at the foot of a boss; those of its top are another opening
  std::map<int, int> to; Body V = b; for (auto &sh : b.solids[0].shells) for (auto &u : sh) to[u.f] = u.f;
  for (std::set<int> left = B; !left.empty();) { std::set<int> net{*left.begin()}; std::vector<int> q{*left.begin()}; while (!q.empty()) { const int f = q.back(); q.pop_back(); for (auto &l : m.F[f].loops) for (auto &h : l) for (int g : A.ef[h.e]) if (left.count(g) && net.insert(g).second) q.push_back(g); }
    std::set<int> now; for (int f : net) now.insert(to.at(f)), left.erase(f); std::map<int, int> step; try { V = mk_without(m, V, now, step); } catch (const std::exception &x) {
      // seams between faces in one plane, as in a part fused from boxes, can be in the way
      if (SeamMerge M; merge) { for (int f : B) for (auto &l : m.F[f].loops) for (auto &h : l) M.at.insert({m.E[h.e].v0, m.E[h.e].v1}); const Body u = mk_unify(m, b, &M); if (M.any && u.solids.size() == 1) { std::set<int> w; for (int f : faces) { const auto it = M.face.find(f); w.insert(it == M.face.end() ? f : it->second); } return draft_below_blends(m, u, {w.begin(), w.end()}, d, draft, false); } }
      fail("the blend at " + place(*net.begin()) + " cannot be taken away from the wall: " + x.what()); } if (V.solids.size() != 1) fail("the part without the blend at " + place(*net.begin()) + " is not one solid"); for (auto &x : to) if (x.second >= 0) x.second = step.at(x.second); }
  // marks find the faces again after the draft, which may divide them
  const std::string mark = "\x01"; auto marked = [&](int f) { return mark + std::to_string(f); }; std::set<int> sides; for (auto &e : E) sides.insert(e.a), sides.insert(e.c); std::map<int, std::string> name; for (int f : sides) name[to.at(f)] = marked(f);
  for (auto &sh : V.solids[0].shells) for (auto &u : sh) if (const auto it = name.find(u.f); it != name.end()) { Face F = m.F[u.f]; F.tags.push_back(it->second); const int n = m.add_face(F.surf, F.loops, F.tags); for (auto &q : to) if (q.second == u.f) q.second = n; u.f = n; }
  auto again = [&](const Body &q) { std::vector<std::vector<int>> sets; std::vector<Expr> r; std::map<int, std::set<int>> at; std::map<std::string, std::set<int>> on; for (auto &sh : q.solids[0].shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) { at[h.e].insert(u.f); for (auto &t : m.F[u.f].tags) if (t[0] == mark[0]) on[t].insert(h.e); }
    std::set<int> used; for (auto &e : E) { std::vector<int> w; const auto &p = on[marked(e.a)], &c = on[marked(e.c)]; std::set_intersection(p.begin(), p.end(), c.begin(), c.end(), std::back_inserter(w)); if (w.empty()) fail("the edge of a blend is gone after the draft"); w.erase(std::remove_if(w.begin(), w.end(), [&](int x) { return !used.insert(x).second; }), w.end()); if (w.empty()) continue;
      size_t k = 0; while (k < r.size() && !vanishes(m, {r[k] - e.r}, L)) k++; if (k == r.size()) r.push_back(e.r), sets.emplace_back(); sets[k].insert(sets[k].end(), w.begin(), w.end()); }
    Body t = r.size() == 1 ? mk_fillet(m, q, sets[0], r[0], E3(), true, false, {}, {}, nullptr, true) : mk_fillets(m, q, sets, r, false); if (t.solids.size() != 1) fail("the blends divide the solid"); return t; };
  auto volume = [&](const Body &q) { double v = 0; for (auto &sh : q.solids[0].shells) v += shell_volume(m, sh); return v; };
  try { if (std::fabs(volume(again(V)) / volume(b) - 1) > 1e-9) fail("the round faces are no blends of one radius"); } catch (const std::invalid_argument &x) { fail("the blend at " + place(*B.begin()) + " cannot be made again: " + x.what()); }
  std::vector<int> walls; for (int f : faces) if (!B.count(f)) walls.push_back(to.at(f)); const Body T = draft(V, walls); Body R; try { R = again(T); } catch (const std::invalid_argument &x) { fail("the blend at " + place(*B.begin()) + " cannot be made on the drafted wall: " + x.what()); }
  for (auto &sh : R.solids[0].shells) for (auto &u : sh) { const auto &t = m.F[u.f].tags; if (std::none_of(t.begin(), t.end(), [&](const std::string &x) { return x[0] == mark[0]; })) continue; Face F = m.F[u.f]; F.tags.erase(std::remove_if(F.tags.begin(), F.tags.end(), [&](const std::string &x) { return x[0] == mark[0]; }), F.tags.end()); u.f = m.add_face(F.surf, F.loops, F.tags); }
  return R; }

// Walls must not come into another solid of the body either, but for those that it touched before.
static void beside_others(Model &m, const Body &R, const Body &b) {
  if (R.solids.size() < 2 || R.solids.size() != b.solids.size()) return; const auto met = [&](const Body &q, const std::set<int> &kept, std::map<std::pair<int, int>, V3> &r) { Body all; std::map<int, int> of; for (size_t i = 0; i < q.solids.size(); i++) for (auto &sh : q.solids[i].shells) for (auto &u : sh) all.faces.push_back(u.f), of[u.f] = (int)i;
    Near N(m, all); for (auto &x : crossings(N, 1e-9 * N.scale, -1, &kept)) { int i = of[x.p.a.id], j = of[x.p.b.id]; if (i > j) std::swap(i, j); if (i != j) r.emplace(std::make_pair(i, j), x.p.a.x); } };
  std::set<int> kept; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) kept.insert(u.f); std::map<std::pair<int, int>, V3> now, was; met(R, kept, now); if (now.empty()) return; met(b, {}, was);
  for (auto &q : now) if (!was.count(q.first)) fail("the angle is too large: a wall runs into another solid of the shape near (" + std::to_string(q.second.x) + ", " + std::to_string(q.second.y) + ", " + std::to_string(q.second.z) + ")"); }
static Body draft_solids(Model &m, const Body &b, const std::vector<int> &faces, const Expr &angle, const E3 &o, const E3 &n, const E3 &d, const Body *sheet, const Expr *other) {
  try { return draft_walls(m, b, faces, angle, o, n, d, sheet, other); }
  catch (const std::invalid_argument &first) {
    if (b.solids.empty() || faces.empty() || !(norm(val(d)) > 0)) throw; Body R = b; const std::set<int> S(faces.begin(), faces.end()); bool any = false; std::map<int, int> uses; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) if (++uses[u.f] > 1) throw;
    for (auto &s : R.solids) { std::vector<int> mine; for (auto &sh : s.shells) for (auto &u : sh) if (S.count(u.f)) mine.push_back(u.f); if (mine.empty()) continue; Body one; one.solids = {s}; Body q; try { q = draft_below_blends(m, one, mine, d, [&](const Body &v, const std::vector<int> &w) { return draft_walls(m, v, w, angle, o, n, d, sheet, other); }); }
      catch (const std::exception &x) { const std::string t = x.what(); throw std::invalid_argument(std::string(first.what()) + "; with the blends taken away and made again: " + (t.rfind("draft: ", 0) == 0 ? t.substr(7) : t)); }
      if (q.solids.empty()) one = draft_walls(m, one, mine, angle, o, n, d, sheet, other); else one = q, any = true; s = one.solids[0]; }
    if (!any) throw; return R; } }
Body mk_draft(Model &m, const Body &b, const std::vector<int> &faces, const Expr &angle, const E3 &o, const E3 &n, const E3 &d, const Body *sheet, const Expr *other) {
  const Body R = draft_solids(m, b, faces, angle, o, n, d, sheet, other); beside_others(m, R, b); return R; }
}  // namespace sc
