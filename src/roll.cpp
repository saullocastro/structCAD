// The foot of a round boss (cylinder, or cone with its axis across the plate) near the side of its plate. The ball rolls on the plate until its contact point reaches the edge of the face, then on the
// edge itself, or on the round of that edge, and on the face behind it if the boss reaches so far. The faces passed have the direction t of the edge in common, so the profile across t is plane: in
// coordinates y (from the axis, in the plate, across the edge) and z (above the plate), the centre stays on the line at the distance r from the profile, and on the boss made larger by r:
//     y = (A + k z) cos(psi),   A = R + r sqrt(1 + k^2),   k: growth of the radius of the boss per height,   psi: angle about the axis, 0 towards the edge.
// Every support (plane, cylinder, edge) gives z at psi in closed form; the sections are interpolated as in fillet.cpp. Between the edges the blend is a torus. The faces are trimmed directly.
#include <algorithm>
#include <map>
#include <set>
#include "roll.hpp"
#include "topo.hpp"
namespace sc {
namespace {
constexpr int DEG = 9;
std::string at(const V3 &x) { char t[96]; std::snprintf(t, sizeof t, "(%.6g, %.6g, %.6g)", x.x, x.y, x.z); return t; }
struct Flat { Expr y, z; };                                  // a place or a direction across the edge

struct Support { int kind = 0; Flat p, n; Expr rad; int face = -1, joint = -1; };      // 0: plane through p with the normal n; 1: cylinder of the radius rad about p, 0 for the edge `joint`
struct Joint { Flat p, before, after; bool sharp; int near, far; std::vector<int> edges; Expr xa, xb; double a = -1, b = -1; };      // edges beside each other on one line; the ball rests on it for b < |x| < a (-1: not reached)
struct Site { E3 w, t; double angle; std::vector<Support> sup; std::vector<Joint> joint; std::vector<Expr> turn; bool tip = false; int tipv = -1, only = 0; };      // only: the side of a tip on which the plate lies, if the foot ends there; turn[i]: angle where the ball goes from support i - 1 to i (0: the plate)
struct Event { double angle; Expr psi; int site, before, after, seam = -1; bool tip = false; int vl = -1, vb = -1, sec = -1; E3 u; };      // before, after: supports (0: the plate)
struct Part { E3 C, l, r, mid; Expr w; };

struct Roll {
  Model &m; const Body &b; const Expr r; std::vector<V3> &path; double L, tol; int P = -1, ps = 1; std::set<int> foot, boss; std::map<int, std::vector<int>> ef;
  E3 O, n; Expr A, k, q; std::vector<Site> sites; V3 x0, y0; std::vector<int> ends;      // ends: of a foot that is no full circle, as where the sides of a lever are tangent to its boss
  std::map<int, std::vector<int>> added; std::map<int, std::vector<std::pair<double, int>>> cuts; std::map<int, std::vector<int>> pieces; std::vector<FaceUse> blends; std::map<int, std::pair<int, int>> shorter;
  Roll(Model &m_, const Body &b_, const Expr &r_, std::vector<V3> &p) : m(m_), b(b_), r(r_), path(p), L(m_.bbox(b_).diag()), tol(1e-7 * L) { for (auto &sh : b.solids[0].shells) for (auto &u : sh) { sign[u.f] = u.sign; for (auto &l : m.F[u.f].loops) for (auto &h : l) ef[h.e].push_back(u.f); } }
  std::map<int, int> sign;
  [[noreturn]] void fail(const std::string &s) const { throw std::invalid_argument("fillet: " + s); }
  int other(int e, int f) const { const auto &q = ef.at(e); return q.size() != 2 || q[0] == q[1] ? -1 : q[0] == f ? q[1] : q[0]; }
  V3 outward(int f, const V3 &X) const { const auto &s = m.ev().surf(m.F[f].surf); const V2 c = project(s, X); return s.normal(c.u, c.v) * double(sign.at(f)); }
  static E3 cst(const V3 &x) { return E3(Expr(x.x), Expr(x.y), Expr(x.z)); }
  E3 space(const Site &s, const Flat &p, const Expr &x) const { return O + s.w * p.y + n * p.z + s.t * x; }
  E3 turned(const Site &s, const Flat &d) const { return s.w * d.y + n * d.z; }
  Flat flat(const Site &s, const E3 &X) const { return {dot(X - O, s.w), dot(X - O, n)}; }
  bool straight(int e) const { return m.E[e].sag == 0 && norm(m.epoint(e, 0.37) - m.V[m.E[e].v0].x * 0.63 - m.V[m.E[e].v1].x * 0.37) < 1e-3 * tol; }

  // the boss and the face around it; false if the edges are not such a foot
  bool begin(const std::vector<int> &edges) {
    double turn = 0; Surf<double> c0; for (int e : edges) { const auto it = ef.find(e); if (it == ef.end() || it->second.size() != 2) return false; int p = -1, c = -1; for (int f : it->second) (m.surfs[m.F[f].surf].type == ST::Plane ? p : c) = f; if (p < 0 || c < 0 || (P >= 0 && p != P)) return false; const auto &s = m.ev().surf(m.F[c].surf); if (s.type != ST::Cone) return false;
      if (P < 0) c0 = s; else if (norm(cross(s.ez, c0.ez)) > 1e-9 || norm(cross(s.o - c0.o, c0.ez)) > tol) return false; P = p; foot.insert(e); boss.insert(c);
      const V3 X = m.epoint(e, 0.5), d = X - c0.o - c0.ez * dot(X - c0.o, c0.ez); for (int i = 0; i < 8; i++) { const V3 g = m.epoint(e, i / 8.0) - c0.o, h = m.epoint(e, (i + 1) / 8.0) - c0.o; turn += std::atan2(std::fabs(dot(cross(g, h), c0.ez)), dot(g - c0.ez * dot(g, c0.ez), h)); } if (dot(outward(c, X), d) < 0) return false; }
    if (P < 0) return false; if (std::fabs(turn - 2 * PI) > 1e-6) {
      std::map<int, int> deg; for (int e : foot) deg[m.E[e].v0]++, deg[m.E[e].v1]++; for (auto &v : deg) if (v.second == 1) ends.push_back(v.first); if (ends.size() != 2) return false;
      for (int v : ends) { bool ok = false; const V3 x = m.V[v].x, d = x - c0.o - c0.ez * dot(x - c0.o, c0.ez); for (auto &l : m.F[P].loops) for (auto &h : l) if (!foot.count(h.e) && (m.E[h.e].v0 == v || m.E[h.e].v1 == v)) ok = straight(h.e) && std::fabs(dot(unit(m.V[m.E[h.e].v1].x - m.V[m.E[h.e].v0].x), unit(d))) < 1e-9; if (!ok) return false; } }
    ps = sign.at(P); const Surf<Expr> c = m.surfs[m.F[*boss.begin()].surf], p = m.surfs[m.F[P].surf]; const V3 X = m.epoint(*foot.begin(), 0.5), np = outward(P, X); if (std::fabs(std::fabs(dot(np, c0.ez)) - 1) > 1e-12) return false;
    const bool up = dot(np, c0.ez) > 0; n = up ? c.ez : -c.ez; const Expr h = dot(p.o - c.o, c.ez); O = c.o + c.ez * h; const Expr R = c.a + c.b * h; k = up ? c.b : -c.b; q = sqrt(Expr(1.0) + k * k); A = R + r * q;
    if (dot(outward(*boss.begin(), X), np) > 0.99) return false; x0 = unit(X - val(O)); y0 = cross(val(n), x0); return val(R) > 0; }
  double angle(const V3 &d) const { return std::atan2(dot(d, y0), dot(d, x0)); }
  Expr reach(const Expr &z) const { return A + k * z; }

  // everything the ball passes beyond the edge e of the plate, until the distance to the axis is large enough
  void follow(int e) {
    Site s; const V3 E0 = m.V[m.E[e].v0].x, d0 = E0 - val(O), dn = val(n), mid = m.epoint(e, 0.5), tn = unit(m.V[m.E[e].v1].x - E0), wn = unit(d0 - dn * dot(d0, dn) - tn * dot(d0, tn)); const E3 a = m.vexpr(m.E[e].v0); s.t = unit(m.vexpr(m.E[e].v1) - a); s.w = cross(s.t, n); if (dot(val(s.w), wn) < 0) { s.w = -s.w; } if (dot(cross(dn, val(s.w)), val(s.t)) < 0) s.t = -s.t;      // psi grows with the angle about n
    s.angle = angle(val(s.w)); s.sup.push_back({0, {Expr(0.0), Expr(0.0)}, {Expr(0.0), Expr(1.0)}, Expr(0.0), P, -1}); s.turn.push_back(Expr(0.0)); int f = P, now = e; Flat nb{Expr(0.0), Expr(1.0)}; const V3 t = val(s.t); std::set<int> seen{P};
    const auto done = [&](const Flat &c) { return !(val(c.y) < val(reach(c.z)) - 1e-3 * tol); };      // the ball does not come so far
    for (;;) {
      Joint j; j.p = flat(s, m.vexpr(m.E[now].v0)); const int g = other(now, f); if (g < 0) fail("the ball rolls onto the edge at " + at(mid) + ", which has no single face behind it"); const V3 X = m.epoint(now, 0.5), N0 = outward(f, X), N1 = outward(g, X), D = m.E[now].v0 >= 0 ? cross(N0, N1) : V3(); j.near = f; j.far = g; j.before = nb;
      const V2 at0{val(j.p.y), val(j.p.z)}; for (auto &l : m.F[f].loops) for (auto &h : l) if (straight(h.e) && !foot.count(h.e)) { const V3 Y0 = m.V[m.E[h.e].v0].x - val(O), Y1 = m.V[m.E[h.e].v1].x - val(O); if (std::max({std::fabs(dot(Y0, val(s.w)) - at0.u), std::fabs(dot(Y1, val(s.w)) - at0.u), std::fabs(dot(Y0, dn) - at0.v), std::fabs(dot(Y1, dn) - at0.v)}) < tol && other(h.e, f) == g) j.edges.push_back(h.e); }
      const auto &S = m.ev().surf(m.F[g].surf); const Surf<Expr> Sx = m.surfs[m.F[g].surf]; j.sharp = norm(D) > 1e-6; if (j.sharp) { bool rev = false; for (auto &l : m.F[f].loops) for (auto &h : l) if (h.e == now) rev = h.rev; const V3 T = unit(m.etangent(now, 0.5)) * (rev ? -1.0 : 1.0) * double(sign.at(f)); if (dot(D, T) < 0) fail("the ball would run into the face behind the edge at " + at(X)); } else if (dot(N0, N1) < 0) fail("the part has no thickness at " + at(X));
      Support u; u.face = g; u.p = j.p; if (S.type == ST::Plane) { if (std::fabs(dot(N1, t)) > 1e-9) fail("the face behind the edge at " + at(X) + " does not run along it"); E3 N = unit(cross(Sx.ex, Sx.ey)); if (dot(val(N), N1) < 0) N = -N; u.n = {dot(N, s.w), dot(N, n)}; j.after = u.n; }
      else if (S.type == ST::Cone && S.b == 0 && norm(cross(S.ez, t)) < 1e-9 && dot(N1, X - S.o) > 0) { u.kind = 1; u.p = flat(s, Sx.o); u.rad = Sx.a; j.after = {(j.p.y - u.p.y) / u.rad, (j.p.z - u.p.z) / u.rad}; }
      else { if (!j.sharp) fail("the ball rolls onto the face at " + at(X) + ", which is no plane and no cylinder along the edge"); u.kind = -1; j.after = {dot(cst(N1), s.w), dot(cst(N1), n)}; }      // enough to see if the ball comes there
      const int J = (int)s.joint.size(); const Flat c0{j.p.y + r * j.before.y, j.p.z + r * j.before.z}, c1{j.p.y + r * j.after.y, j.p.z + r * j.after.z};
      const auto enter = [&](const Flat &c) { const Expr p = acos(c.y / reach(c.z)); if (s.turn.size() > 1 && !(val(p) < val(s.turn.back()))) fail("the ball does not roll on evenly beyond the edge at " + at(mid)); s.turn.push_back(p); return reach(c.z) * sin(p); };
      if (done(c0)) return end(s, e); j.xa = enter(c0); j.a = val(j.xa);
      if (j.sharp) { Support z; z.kind = 1; z.p = j.p; z.rad = Expr(0.0); z.joint = J; s.sup.push_back(z);
        if (std::fabs(val(c1.y) - val(reach(c1.z))) <= 1e-3 * tol) {      // the boss touches the face behind the edge
          const Expr h = c1.z + r * k / q; const int v = shared(j.edges); if (std::fabs(val(h) - val(j.p.z)) > tol || v < 0) fail("the boss touches the face behind the edge at " + at(mid) + ", where the blend cannot end"); s.tip = true; s.tipv = v; if (std::count(ends.begin(), ends.end(), v)) s.only = dot(mid - m.V[v].x, val(s.t)) > 0 ? 1 : -1; j.b = -1; s.joint.push_back(j); return end(s, e); }
        if (done(c1)) { j.b = -1; s.joint.push_back(j); return end(s, e); } if (u.kind < 0) fail("the ball rolls onto the face behind the edge at " + at(X) + ", which is no plane and no cylinder along the edge"); j.xb = enter(c1); j.b = val(j.xb); }
      else j.xb = j.xa, j.b = j.a;
      s.joint.push_back(j); s.sup.push_back(u);
      // the far edge of this face: the next one along the profile
      if (!seen.insert(g).second) fail("the ball comes back to the face at " + at(X)); const V2 dir{val(j.after.z), -val(j.after.y)}; int next = -1; double best = 1e300; for (auto &l : m.F[g].loops) for (auto &h : l) if (straight(h.e)) { const V3 Y0 = m.V[m.E[h.e].v0].x - val(O), Y1 = m.V[m.E[h.e].v1].x - val(O); if (norm(cross(Y1 - Y0, t)) > tol) continue; const double y = dot(Y0, val(s.w)) - at0.u, z = dot(Y0, dn) - at0.v; if (std::hypot(y, z) < tol) continue; const double x = u.kind ? std::hypot(y, z) : y * dir.u + z * dir.v; if (x > 0 && x < best) best = x, next = h.e; }
      if (next < 0) fail("the ball rolls beyond the face at " + at(X)); if (u.kind) { const Flat e = flat(s, m.vexpr(m.E[next].v0)); nb = {(e.y - u.p.y) / u.rad, (e.z - u.p.z) / u.rad}; } else nb = u.n; f = g; now = next; } }
  int shared(const std::vector<int> &edges) const { std::set<int> v; for (int e : foot) v.insert(m.E[e].v0), v.insert(m.E[e].v1); for (int e : edges) for (int x : {m.E[e].v0, m.E[e].v1}) if (v.count(x)) return x; return -1; }
  void end(Site &s, int e) { if (s.sup.size() > 1) { s.sup.resize(s.turn.size()); for (auto &q : sites) if (norm(val(q.w) - val(s.w)) < 1e-9) return; for (const Joint &j : s.joint) for (double x : {-j.a, j.a}) if (x * s.only >= 0 && edge_at(s, j, x) < 0) fail("at the edge at " + at(m.epoint(e, 0.5)) + " the ball rolls beyond the end of the edge"); sites.push_back(s); } }
  int edge_at(const Site &s, const Joint &j, double x) const { for (int e : j.edges) { const double a = dot(m.V[m.E[e].v0].x - val(O), val(s.t)), c = dot(m.V[m.E[e].v1].x - val(O), val(s.t)); if (x > std::min(a, c) + 10 * tol && x < std::max(a, c) - 10 * tol) return e; } return -1; }

  // the ball at the angle psi on a support; T: Expr or double
  template <class T, class G> void ball(const Support &u, const T &psi, G &&g, T &y, T &z, T &x) const {
    const T c = cos(psi), a = g(A), kk = g(k), R = g(r), py = g(u.p.y), pz = g(u.p.z); if (u.kind == 0) { const T ny = g(u.n.y), nz = g(u.n.z); z = (R + ny * py + nz * pz - ny * c * a) / (nz + ny * c * kk); }
    else { const T al = c * a - py, be = c * kk, d = g(u.rad) + R, h = pz - al * be, e = T(1.0) + be * be; z = (h + sqrt(h * h - e * (al * al + pz * pz - d * d))) / e; }
    const T l = a + kk * z; y = l * c; x = l * sin(psi); }
  struct Same { const Expr &operator()(const Expr &x) const { return x; } }; struct Num { double operator()(const Expr &x) const { return val(x); } };
  V3 centre(int site, int sup, double psi, V3 *l = nullptr, V3 *t = nullptr) const { const Site &s = sites[site]; const Support &u = s.sup[sup]; double y, z, x; ball<double>(u, psi, Num(), y, z, x); const V3 w = val(s.w), nn = val(n), tt = val(s.t), C = val(O) + w * y + nn * z + tt * x;
    if (l) { if (u.kind) { const double f = val(u.rad) / (val(u.rad) + val(r)), py = val(u.p.y), pz = val(u.p.z); *l = val(O) + w * (py + (y - py) * f) + nn * (pz + (z - pz) * f) + tt * x; } else *l = C - (w * val(u.n.y) + nn * val(u.n.z)) * val(r); } if (t) *t = C - (w * std::cos(psi) + tt * std::sin(psi) - nn * val(k)) * (val(r) / val(q)); return C; }
  Part part(int site, int sup, const Expr &psi) const { const Site &s = sites[site]; const Support &u = s.sup[sup]; Expr y, z, x; ball<Expr>(u, psi, Same(), y, z, x); Part p; p.C = space(s, {y, z}, x); const E3 nb = (s.w * cos(psi) + s.t * sin(psi) - n * k) / q; p.r = p.C - nb * r;
    if (u.kind == 0) p.l = p.C - turned(s, u.n) * r; else if (u.joint >= 0) p.l = space(s, u.p, x); else { const Expr f = u.rad / (u.rad + r); p.l = space(s, {u.p.y + (y - u.p.y) * f, u.p.z + (z - u.p.z) * f}, x); }
    const E3 a = p.l - p.C, c = p.r - p.C; const Expr aa = r * r, d = dot(a, c); p.mid = p.C + (a + c) * (aa / (aa + d)); p.w = sqrt((Expr(1.0) + d / aa) * Expr(0.5)); return p; }
  Part tip(const Site &s) const { Part p; const E3 V = m.vexpr(s.tipv); p.l = p.r = p.mid = V; p.C = V + s.w * r; p.w = Expr(1.0); return p; }

  int cut_edge(int e, int v0, int v1, double f0, double f1) { const Edge E = m.E[e]; const int id = E.curve >= 0 ? m.add_edge(E.curve, v0, v1, E.t0 + (E.t1 - E.t0) * f0, E.t0 + (E.t1 - E.t0) * f1) : m.add_isect(E.s1, E.s2, v0, v1, {m.V[v0].x, m.V[v1].x}); m.E[id].tags = E.tags; return id; }
  static double wrapped(double a) { while (a > PI) a -= 2 * PI; while (a <= -PI) a += 2 * PI; return a; }

  std::vector<Event> events() {
    std::vector<Event> ev; for (size_t i = 0; i < sites.size(); i++) { const Site &s = sites[i]; for (int z : {-1, 1}) if (z * s.only >= 0) for (size_t j = 1; j < s.turn.size(); j++) ev.push_back({s.angle + z * val(s.turn[j]), z < 0 ? -s.turn[j] : s.turn[j], (int)i, z < 0 ? (int)j - 1 : (int)j, z < 0 ? (int)j : (int)j - 1}); if (s.tip) { Event t{s.angle, Expr(0.0), (int)i, (int)s.sup.size() - 1, (int)s.sup.size() - 1}; t.tip = true; ev.push_back(t); } }
    for (auto &x : ev) for (auto &y : ev) if (&x != &y && sites[x.site].angle != sites[y.site].angle) { const double a = std::fabs(wrapped(x.angle - sites[y.site].angle)); if (a <= val(sites[y.site].turn[1]) + 1e-6) fail("the ball reaches two edges of the face at once, at its corner near " + at(val(O) + x0 * std::cos(x.angle) * val(A) + y0 * std::sin(x.angle) * val(A))); }
    std::set<int> vs, done; for (int e : foot) vs.insert(m.E[e].v0), vs.insert(m.E[e].v1); const auto lies = [&](double a, int &site, int &sup) { site = -1; sup = 0; for (size_t i = 0; i < sites.size(); i++) { const double p = std::fabs(wrapped(a - sites[i].angle)); for (size_t j = 1; j < sites[i].turn.size(); j++) if (p < val(sites[i].turn[j])) site = (int)i, sup = (int)j; } };
    for (int f : boss) for (auto &l : m.F[f].loops) for (auto &h : l) if (!foot.count(h.e) && done.insert(h.e).second) { const Edge &E = m.E[h.e]; const bool a = vs.count(E.v0), c = vs.count(E.v1); if (!a && !c) continue; const int v = a ? E.v0 : E.v1; bool at_tip = false; for (auto &s : sites) at_tip |= s.tip && s.tipv == v; if (at_tip) continue; for (int g : ef.at(h.e)) if (!boss.count(g)) fail("the foot of the boss meets another face at " + at(m.V[v].x)); if (a == c || !straight(h.e)) fail("the side of the boss is divided at " + at(m.V[v].x));
        const V3 d = m.V[v].x - val(O); Event q{angle(d), Expr(0.0), -1, 0, 0, h.e}; bool same = false; for (auto &x : ev) if (std::fabs(wrapped(x.angle - q.angle)) < 1e-7) { if (x.tip) fail("a seam of the boss meets the tip of the blend"); x.seam = h.e; same = true; } if (same) continue; lies(q.angle, q.site, q.after); q.before = q.after; const E3 D = m.vexpr(v) - O; q.u = unit(D - n * dot(D, n)); if (q.site >= 0) q.psi = atan2(dot(D, sites[q.site].t), dot(D, sites[q.site].w)); ev.push_back(q); }
    for (auto &x : ev) x.angle = wrapped(x.angle); std::sort(ev.begin(), ev.end(), [](const Event &x, const Event &y) { return x.angle < y.angle; }); return ev; }

  // nothing else of the faces may lie between the boss and the contact line, and the boss must be higher than the blend
  void clear() {
    std::set<int> faces{P}, joints; for (auto &s : sites) for (auto &j : s.joint) faces.insert(j.near), faces.insert(j.far), joints.insert(j.edges.begin(), j.edges.end()); const V3 o = val(O), nn = val(n);
    const auto contact = [&](double a, V3 &l, V3 &t) { int site = 0, sup = 0; double psi = 0; for (size_t i = 0; i < sites.size(); i++) { const double p = wrapped(a - sites[i].angle); if (i == 0) psi = p; for (size_t j = 1; j < sites[i].turn.size(); j++) if (std::fabs(p) < val(sites[i].turn[j])) site = (int)i, sup = (int)j, psi = p; } if (sites[site].tip && std::fabs(psi) < 1e-9) l = t = m.V[sites[site].tipv].x; else centre(site, sup, psi, &l, &t); };
    double first = -1, span = 0; for (auto &s : sites) if (s.only > 0) for (auto &e : sites) if (e.only < 0) { first = s.angle + (s.angle < 0 ? 2 * PI : 0); span = e.angle - s.angle; if (span <= 0) span += 2 * PI; }
    for (int side : {0, 1}) for (int f : side ? boss : faces) for (auto &l : m.F[f].loops) for (auto &h : l) { if (foot.count(h.e) || (!side && joints.count(h.e))) continue; bool seam = side != 0; if (seam) for (int g : ef.at(h.e)) seam = seam && boss.count(g); if (seam) continue;
      const int N = m.E[h.e].sag > 0 ? 48 : 24; for (int i = 0; i <= N; i++) { const V3 X = m.epoint(h.e, double(i) / N), d = X - o; const double z = dot(d, nn), y = norm(d - nn * z); if (y < tol) continue; if (first >= 0) { double u = angle(d) - first; while (u < 0) u += 2 * PI; if (u > span - 10 * tol / y || u < 10 * tol / y) continue; }      // at an end of the foot, or past it
        V3 a, t; contact(angle(d), a, t); const double za = dot(a - o, nn), ya = norm(a - o - nn * za);
        if (side ? z < dot(t - o, nn) + 10 * tol && !(z < tol) : y < ya + 10 * tol && z > za - 10 * tol) fail(side ? "the boss is lower than the blend at " + at(X) : "something else is in the space of the blend at " + at(X)); } } }

  void strip(Event &a, Event &c, int sup, double from, double to);
  Body run();
};

// blend between two events on one support beside an edge
void Roll::strip(Event &a, Event &c, int sup, double from, double to) {
  const int site = a.site >= 0 ? a.site : c.site; const Site &s = sites[site]; const Support &u = s.sup[sup]; const double R = val(r);
  const auto num_part = [&](double x, V3 &C, V3 &l, V3 &t, V3 &p, double &w) { const double psi = from + (to - from) * x; if ((a.tip && x == 0) || (c.tip && x == 1)) { l = t = p = m.V[s.tipv].x; C = l + val(s.w) * R; w = 1; return; } C = centre(site, sup, psi, &l, &t); const V3 d = l - C, e = t - C; const double g = dot(d, e); p = C + (d + e) * (R * R / (R * R + g)); w = std::sqrt((1 + g / (R * R)) / 2); };
  std::vector<double> K, X; std::vector<std::vector<double>> inv; int nu = 0; bool fine = false; double err = 0; const auto station = [](int i, int N) { return i == 0 ? 0 : i >= N - 1 ? 1 : 0.35 * (1 - std::cos(PI * i / (N - 1))) + 0.3 * i / (N - 1); };
  for (int N : {10, 13, 17, 23, 31, 43, 61, 87, 121}) { X.assign(N, 0); for (int i = 0; i < N; i++) X[i] = station(i, N); interp_matrix(X, DEG, K, inv); std::vector<V3> q[3]; std::vector<double> W; for (int i = 0; i < N; i++) { V3 C, l, t, p; double w; num_part(X[i], C, l, t, p, w); q[0].push_back(l); q[1].push_back(t); q[2].push_back(p * w); W.push_back(w); }
    Curve<double> cv[4]; for (int z = 0; z < 4; z++) { cv[z].type = CT::Nurbs; cv[z].p = DEG; cv[z].k = std::make_shared<std::vector<double>>(K); for (int i = 0; i < N; i++) { V3 x; for (int j = 0; j < N; j++) x = x + (z < 3 ? q[z][j] : V3(W[j] * L, 0, 0)) * inv[i][j]; cv[z].cp.push_back(x); } }
    err = 0; for (int i = 0; i + 1 < N; i++) { const double x = 0.5 * (X[i] + X[i + 1]); V3 C, l, t, p; double w; num_part(x, C, l, t, p, w); err = std::max({err, norm(cv[0].eval<double>(x) - l), norm(cv[1].eval<double>(x) - t), norm(cv[2].eval<double>(x) - p * w), std::fabs(cv[3].eval<double>(x).x - w * L)}); }
    const bool good = err < 1e-9 * L; nu = N; if (good && fine) break; fine = good; }
  if (!fine) fail("the boss nearly touches the face behind the edge at " + at(val(space(s, s.joint[0].p, Expr(0.0)))) + ": the path of the ball is too sharp there");
  std::vector<Part> p(nu); for (int i = 0; i < nu; i++) { const Event *e = i == 0 ? &a : i == nu - 1 ? &c : nullptr; p[i] = e && e->tip ? tip(s) : part(site, sup, e ? e->psi : a.psi * Expr(1 - X[i]) + c.psi * Expr(X[i])); }
  const auto sum = [&](int i, auto &&g) { auto x = g(p[0]) * Expr(inv[i][0]); for (int j = 1; j < nu; j++) if (inv[i][j] != 0) x = x + g(p[j]) * Expr(inv[i][j]); return x; };
  Surf<Expr> F; F.type = ST::Nurbs; F.pu = DEG; F.pv = 2; F.nu = nu; F.nv = 3; F.ku = std::make_shared<std::vector<double>>(K); F.kv = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 0, 1, 1, 1}); Curve<Expr> cu[2]; for (auto &z : cu) z.type = CT::Nurbs, z.p = DEG, z.k = F.ku;
  for (int i = 0; i < nu; i++) { cu[0].cp.push_back(sum(i, [](const Part &x) { return x.l; })); cu[1].cp.push_back(sum(i, [](const Part &x) { return x.r; })); const Expr w = sum(i, [](const Part &x) { return x.w; }); F.cp.push_back(cu[0].cp.back()); F.cp.push_back(sum(i, [](const Part &x) { return x.mid * x.w; }) / w); F.cp.push_back(cu[1].cp.back()); for (const Expr &x : {Expr(1.0), w, Expr(1.0)}) F.w.push_back(x); }
  const int fs = m.add_surf(F), dense = std::max(4, (int)std::ceil(96.0 / (nu - DEG))); const auto known = [&](int e, bool back, auto g) { std::vector<V2> q; for (double f : m.E[e].pf) q.push_back(g(back ? 1 - f : f)); m.euv[(long long)fs << 32 | (unsigned)e] = q; };
  int e0; bool back = false; if (u.joint >= 0) { const Joint &j = s.joint[u.joint]; const double x = 0.5 * (dot(m.V[a.vl].x - val(O), val(s.t)) + dot(m.V[c.vl].x - val(O), val(s.t))); e0 = -1; for (int e : j.edges) { const auto it = pieces.find(e); if (it != pieces.end()) for (int g : it->second) if ((m.E[g].v0 == a.vl && m.E[g].v1 == c.vl) || (m.E[g].v1 == a.vl && m.E[g].v0 == c.vl)) if (std::fabs(dot(m.epoint(g, 0.5) - val(O), val(s.t)) - x) < tol) e0 = g; } if (e0 < 0) fail("internal: no piece of the edge under the ball"); back = m.E[e0].v0 != a.vl; }
  else { e0 = m.add_edge(m.add_curve(cu[0]), a.vl, c.vl, 0, 1, dense); added[u.face].push_back(e0); }
  const int e1 = m.add_edge(m.add_curve(cu[1]), a.vb, c.vb, 0, 1, dense); added[-1].push_back(e1); known(e0, back, [](double t) { return V2{t, 0}; }); known(e1, false, [](double t) { return V2{t, 1}; }); std::vector<HE> l{{e0, back}}; if (c.sec >= 0) { l.push_back({c.sec, false}); known(c.sec, false, [](double t) { return V2{1, t}; }); } l.push_back({e1, true}); if (a.sec >= 0) { l.push_back({a.sec, true}); known(a.sec, false, [](double t) { return V2{0, t}; }); }
  const int f = m.add_face(fs, {l}, {"fillet"}); const auto &S = m.ev().surf(fs); const V3 Y = S.eval<double>(X[nu / 2], 0.5); V3 C, x, y, z; double w; num_part(X[nu / 2], C, x, y, z, w); blends.push_back({f, dot(S.normal(X[nu / 2], 0.5), C - Y) > 0 ? 1 : -1}); m.sound(f); }

Body Roll::run() {
  // the edges of the plate that the contact line would cross
  std::vector<int> beside; const V3 o = val(O), nn = val(n); const double reach0 = val(reach(r)); for (auto &l : m.F[P].loops) for (auto &h : l) if (!foot.count(h.e)) { const V3 a = m.V[m.E[h.e].v0].x - o, c = m.V[m.E[h.e].v1].x - o; if (!straight(h.e)) { for (int i = 0; i <= 48; i++) { const V3 d = m.epoint(h.e, i / 48.0) - o; if (norm(d - nn * dot(d, nn)) < reach0 + 10 * tol) fail("the ball reaches the edge at " + at(m.epoint(h.e, i / 48.0)) + ", which is not straight"); } continue; }
      const double t = std::min(1.0, std::max(0.0, -dot(a, c - a) / dot(c - a, c - a))); if (norm(a + (c - a) * t) < reach0) beside.push_back(h.e); }
  if (beside.empty()) return {}; for (int e : beside) follow(e); if (sites.empty()) return {};
  std::vector<Event> ev = events(); clear(); const size_t N = ev.size(); const auto edge_circle = [&](const E3 &c, const E3 &u, const Expr &R, int v0, int v1, double da) { Curve<Expr> k; k.type = CT::Ellipse; k.o = c; k.ex = u; k.ey = cross(n, u); k.a = k.b = R; k.t0 = 0; k.t1 = da; return m.add_edge(m.add_curve(k), v0, v1, 0, da); };
  // vertices and sections
  for (auto &e : ev) { if (e.tip) { e.vl = e.vb = sites[e.site].tipv; continue; } Part p; if (e.site >= 0) { const int z = std::max(e.before, e.after); p = part(e.site, z, e.psi); e.u = sites[e.site].w * cos(e.psi) + sites[e.site].t * sin(e.psi); } else { p.C = O + e.u * reach(r) + n * r; p.l = p.C - n * r; const E3 nb = (e.u - n * k) / q; p.r = p.C - nb * r; const E3 a = p.l - p.C, c = p.r - p.C; const Expr aa = r * r, d = dot(a, c); p.mid = p.C + (a + c) * (aa / (aa + d)); p.w = sqrt((Expr(1.0) + d / aa) * Expr(0.5)); }
    const Site *s = e.site >= 0 ? &sites[e.site] : nullptr; e.vl = m.add_vertex(p.l); e.vb = m.add_vertex(p.r); Curve<Expr> c; c.type = CT::Nurbs; c.p = 2; c.k = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 0, 1, 1, 1}); c.cp = {p.l, p.mid, p.r}; c.w = {Expr(1.0), p.w, Expr(1.0)}; e.sec = m.add_edge(m.add_curve(c), e.vl, e.vb, 0, 1);
    if (e.seam >= 0) { const Edge &E = m.E[e.seam]; double f; m.eproject(e.seam, m.V[e.vb].x, f); bool a = false; for (int g : foot) a |= m.E[g].v0 == E.v0 || m.E[g].v1 == E.v0; if (!(f > 1e-9 && f < 1 - 1e-9)) fail("the boss is lower than the blend"); shorter[e.seam] = a ? std::make_pair(e.vb, -1) : std::make_pair(-1, e.vb); const int id = a ? cut_edge(e.seam, e.vb, E.v1, f, 1) : cut_edge(e.seam, E.v0, e.vb, 0, f); pieces[e.seam] = {id}; }
    if (s) for (auto &j : s->joint) { const V3 X = m.V[e.vl].x - o; if (std::hypot(dot(X, val(s->w)) - val(j.p.y), dot(X, nn) - val(j.p.z)) > tol) continue; const int g = edge_at(*s, j, dot(X, val(s->t))); if (g < 0) fail("the ball rolls beyond the end of the edge at " + at(m.V[e.vl].x)); double f; m.eproject(g, m.V[e.vl].x, f); cuts[g].push_back({f, e.vl}); } }
  for (auto &c : cuts) { auto &q = c.second; std::sort(q.begin(), q.end()); const Edge E = m.E[c.first]; std::vector<std::pair<double, int>> all{{0, E.v0}}; all.insert(all.end(), q.begin(), q.end()); all.push_back({1, E.v1}); for (size_t i = 0; i + 1 < all.size(); i++) { if (all[i + 1].first - all[i].first < 1e-9) fail("two sections of the blend coincide at " + at(m.V[all[i].second].x)); pieces[c.first].push_back(cut_edge(c.first, all[i].second, all[i + 1].second, all[i].first, all[i + 1].first)); } }
  // blends
  std::map<int, int> on_boss; for (size_t i = 0; i < N; i++) { Event &a = ev[i], &c = ev[(i + 1) % N]; double da = c.angle - a.angle; if (da <= 0) da += 2 * PI; if (a.tip && c.tip && sites[a.site].only < 0 && sites[c.site].only > 0) continue; const size_t was = added[-1].size(); const int sup = a.after; if (sup != c.before) fail("internal: the supports of the ball do not follow each other");
    if (sup > 0) { const int site = a.site; const double from = a.tip ? 0 : val(a.psi), to = c.tip ? 0 : val(c.psi); strip(a, c, sup, from, to); for (int j = 0; j <= 60; j++) { const double x = from + (to - from) * j / 60; if (sites[site].tip && std::fabs(x) < 1e-6) continue; path.push_back(centre(site, sup, x)); } }
    else { const E3 u = a.u; const Expr Rc = reach(r); const int e0 = edge_circle(O, u, Rc, a.vl, c.vl, da); added[P].push_back(e0); const int e1 = edge_circle(O + n * (r + r * k / q), u, Rc - r / q, a.vb, c.vb, da); added[-1].push_back(e1); Surf<Expr> T; T.type = ST::Torus; T.o = O + n * r; T.ez = n; T.ex = u; T.ey = cross(n, u); T.a = Rc; T.b = r; T.u0 = 0; T.u1 = da; T.v0 = -PI - std::atan(val(k)); T.v1 = -PI / 2;
      const int fs = m.add_surf(T), f = m.add_face(fs, {{{e0, false}, {c.sec, false}, {e1, true}, {a.sec, true}}}, {"fillet"}); const auto &S = m.ev().surf(fs); const V3 C = o + nn * val(r) + (val(u) * std::cos(da / 2) + cross(nn, val(u)) * std::sin(da / 2)) * val(Rc); const double v = 0.5 * (T.v0 + T.v1); blends.push_back({f, dot(S.normal(da / 2, v), C - S.eval<double>(da / 2, v)) > 0 ? 1 : -1}); m.sound(f); for (int j = 0; j <= 60; j++) path.push_back(o + nn * val(r) + (val(u) * std::cos(da * j / 60) + cross(nn, val(u)) * std::sin(da * j / 60)) * val(Rc)); }
    for (size_t j = was; j < added[-1].size(); j++) { const V3 X = m.epoint(added[-1][j], 0.5) - o, d = unit(X - nn * dot(X, nn)); int g = -1; double best = 1e300; for (int e : foot) { double f; const V3 Y = o + d * (val(A) - val(r) * val(q)); const double z = m.eproject(e, Y, f); if (z < best) { best = z; g = -1; for (int h : ef.at(e)) if (boss.count(h)) g = h; } } on_boss[added[-1][j]] = g; } }
  for (auto &q : on_boss) added[q.second].push_back(q.first); added.erase(-1);
  // the outlines of the faces: the pieces of the old edges that stay, joined by the contact lines
  const auto stays = [&](int e, int piece, int f) { for (auto &s : sites) for (auto &j : s.joint) if (std::count(j.edges.begin(), j.edges.end(), e)) { const double x = std::fabs(dot(m.epoint(piece, 0.5) - o, val(s.t))); return x > j.a || (x > j.b && f == j.far); } return true; };
  std::map<int, std::vector<int>> now; std::set<int> touched; for (auto &q : added) touched.insert(q.first); for (auto &q : pieces) for (int f : ef.at(q.first)) touched.insert(f);
  for (int f : touched) { const Face F = m.F[f]; std::vector<std::vector<HE>> done, whole; std::vector<HE> open; std::vector<int> in = added.count(f) ? added[f] : std::vector<int>(); const auto from = [&](const HE &h) { return h.rev ? m.E[h.e].v1 : m.E[h.e].v0; }; const auto to = [&](const HE &h) { return h.rev ? m.E[h.e].v0 : m.E[h.e].v1; };
    for (auto &l : F.loops) { bool same = true; for (auto &h : l) same = same && !foot.count(h.e) && !pieces.count(h.e); if (same) { whole.push_back(l); continue; } for (auto &h : l) { if (foot.count(h.e)) continue; const auto it = pieces.find(h.e); if (it == pieces.end()) { open.push_back(h); continue; } auto q = it->second; if (h.rev) std::reverse(q.begin(), q.end()); for (int e : q) if (stays(h.e, e, f)) open.push_back({e, h.rev}); } }
    while (!open.empty()) { std::vector<HE> l{open[0]}; open.erase(open.begin()); const int start = from(l[0]); while (to(l.back()) != start) { const int v = to(l.back()); bool ok = false; for (size_t i = 0; i < open.size() && !ok; i++) if (from(open[i]) == v) l.push_back(open[i]), open.erase(open.begin() + i), ok = true; for (size_t i = 0; i < in.size() && !ok; i++) if (m.E[in[i]].v0 == v || m.E[in[i]].v1 == v) l.push_back({in[i], m.E[in[i]].v0 != v}), in.erase(in.begin() + i), ok = true; if (!ok) fail("the face at " + at(m.V[v].x) + " could not be closed"); } done.push_back(l); }
    if (!in.empty()) fail("internal: loose contact line"); if (boss.count(f) || done.size() == 1) { auto l = done; l.insert(l.end(), whole.begin(), whole.end()); if (whole.size() + done.size() > 1 && !boss.count(f)) {      // the outer outline stays the first one
        double most = -1; size_t first = 0; for (size_t i = 0; i < l.size(); i++) { BBox q; for (auto &h : l[i]) q.add(m.E[h.e].box); if (q.diag() > most) most = q.diag(), first = i; } std::swap(l[0], l[first]); } now[f] = {m.add_face(F.surf, l, F.tags)}; }
    else for (auto &l : done) { const int g = m.add_face(F.surf, {l}, F.tags); std::vector<std::vector<HE>> all{l}; for (auto &h : whole) { const V3 X = m.V[from(h[0])].x; if (m.locate(g, X, project(m.ev().surf(F.surf), X), tol) >= 0) all.push_back(h); } now[f].push_back(all.size() > 1 ? m.add_face(F.surf, all, F.tags) : g); }
    for (int g : now[f]) m.sound(g); }
  Body R = b; for (auto &sh : R.solids[0].shells) { std::vector<FaceUse> q; bool mine = false; for (auto &u : sh) { const auto it = now.find(u.f); mine |= u.f == P; if (it == now.end()) q.push_back(u); else for (int g : it->second) q.push_back({g, u.sign}); } if (mine) q.insert(q.end(), blends.begin(), blends.end()); sh = q; }
  return R; }
}  // namespace

Body mk_roll(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r, std::vector<V3> &path) {
  if (b.solids.size() != 1 || !b.faces.empty() || !(val(r) > 0)) return {}; Roll R(m, b, r, path); if (!R.begin(edges)) return {};
  try { return R.run(); } catch (const std::exception &x) {
    // the largest ball that stays on the face
    double d = 1e300; const V3 o = val(R.O); for (auto &l : m.F[R.P].loops) for (auto &h : l) if (!R.foot.count(h.e)) for (int i = 0; i <= 200; i++) d = std::min(d, norm(m.epoint(h.e, i / 200.0) - o)); const double k = val(R.k), q = val(R.q), most = (d - (val(R.A) - val(r) * q)) / (k + q); std::string t = x.what(); if (t.rfind("fillet: ", 0) == 0) t = t.substr(8);
    char s[120]; std::snprintf(s, sizeof s, "; up to the radius %.6g the fillet stays on the face around the boss", most); throw std::invalid_argument(t + (most > 10 * R.tol ? std::string(s) : "; the boss touches the edge of the face, so no smaller radius stays on it")); } }
}  // namespace sc
