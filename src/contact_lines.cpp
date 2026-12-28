// Shapes that only touch along a line or in a point with one tangent plane, as a pipe on a plate. A Boolean divides faces where they cross, and such faces do not cross: the fragment had no common
// edge there, and its mesh was not joined. Here the line of contact is found in closed form, drawn on both shapes as an edge that they have in common, and the fragment is made of these.
#include "build.hpp"
#include "distance.hpp"
#include <cstdio>
namespace sc {
namespace {
// A place where two surfaces can have one tangent plane: a line o + t ex, a circle with the radius a, or the point o. `out` is the normal of A there, away from its centre or axis.
template <class P> struct Way { enum Kind { None, Line, Circle, Point } kind = None; Vec3<P> o, ex, ey, out; P a{0.0}; };
template <class P> Vec3<P> beside(const Vec3<P> &w, const Vec3<P> &z) { return w - z * dot(w, z); }
bool cylinder(ST t, double b) { return t == ST::Cone && b == 0; }
// Axis from the tip into the cone, sine and cosine of half its angle
template <class P> struct Tip { Vec3<P> o, z; P s, c; };
template <class P> Tip<P> tip(const Surf<P> &Q) { if (Q.type == ST::Apex) return {Q.o, Q.ez, sin(Q.a), cos(Q.a)}; const P k = sqrt(P(1.0) + Q.b * Q.b); const double up = val(Q.b) > 0 ? 1 : -1; return {Q.o - Q.ez * (Q.a / Q.b), Q.ez * P(up), Q.b * P(up) / k, P(1.0) / k}; }
// The order in which two surfaces are asked: the first one gives the place
int rank(const Surf<double> &S) { switch (S.type) { case ST::Plane: return 0; case ST::Cone: return S.b == 0 ? 2 : 1; case ST::Apex: return 1; case ST::Sphere: return 3; case ST::Torus: return 4; default: return 9; } }
// Candidate k of the surfaces A and B, with rank(A) >= rank(B). The formulas hold where the surfaces touch and follow A elsewhere; which candidates touch is decided afterwards, from numbers.
template <class P> Way<P> way(const Surf<P> &A, const Surf<P> &B, int k) {
  using V = Vec3<P>; Way<P> w; const P s(k & 1 ? -1.0 : 1.0); auto small = [](const auto &x, double l) { return norm(val(x)) <= l; }; const double L = std::fabs(val(A.a)) + std::fabs(val(B.a)) + norm(val(A.o) - val(B.o)), zero = 1e-9 * L; const bool plane = B.type == ST::Plane; const V n = plane ? unit(cross(B.ex, B.ey)) : V();
  if (A.type == ST::Cone && val(A.b) == 0) {                // a cylinder: a straight line, or a point if the other one is a cylinder across
    if (plane) { if (std::fabs(dot(val(n), val(A.ez))) > 1e-3) return w; w.out = unit(beside(n, A.ez)) * s; }
    else if (cylinder(B.type, val(B.b))) { const V u = cross(A.ez, B.ez); const double q = norm(val(u)); if (q > 1e-3) { const V r = B.o - A.o; w.out = unit(u) * s; w.o = A.o + A.ez * (dot(cross(r, B.ez), u) / dot(u, u)) + w.out * A.a; w.kind = Way<P>::Point; return w; }
      const V r = beside(B.o - A.o, A.ez); if (small(r, zero)) return w; w.out = unit(r) * s; }
    else { const V r = beside(tip(B).o - A.o, A.ez); if (small(r, zero)) return w; w.out = unit(r) * s; }
    w.o = A.o + w.out * A.a; w.ex = A.ez; w.kind = Way<P>::Line; return w; }
  if (A.type == ST::Cone || A.type == ST::Apex) {
    const Tip<P> a = tip(A); V r; if (plane) r = beside(n, a.z); else { r = beside(tip(B).o - a.o, a.z); if (small(r, zero)) r = beside(tip(B).z, a.z); } if (small(r, 1e-9 * (plane ? 1 : L))) return w;
    const V u = unit(r) * s; w.o = a.o; w.ex = a.z * a.c + u * a.s; w.out = u * a.c - a.z * a.s; w.kind = Way<P>::Line; return w; }
  const bool ring = A.type == ST::Torus; const P t = ring ? A.b : A.a; V z = A.ez, e = A.ex, c = A.o;      // the round section: radius t about c
  if (!ring) { if (B.type == ST::Cone || B.type == ST::Apex) z = B.ez, e = B.ex; if (plane || B.type == ST::Sphere || !small(beside(B.o - A.o, z), zero)) {      // a ball beside everything else: the way from its centre to the surface
      if (plane) w.out = n; else if (B.type == ST::Sphere) { if (small(B.o - A.o, zero)) return w; w.out = unit(B.o - A.o); } else { if (small(beside(B.o - A.o, B.ez), zero)) return w; w.out = unit(beside(A.o - B.o, B.ez)); if (!cylinder(B.type, val(B.b))) { const Tip<P> b = tip(B); w.out = w.out * b.c - b.z * b.s; } }
      w.out = w.out * s; w.o = A.o + w.out * t; w.kind = Way<P>::Point; return w; } }
  else if (plane ? norm(cross(val(n), val(z))) > 1e-3 : norm(beside(val(B.o) - val(A.o), val(z))) > zero || (B.type != ST::Sphere && norm(cross(val(B.ez), val(z))) > 1e-3)) {
    if (B.type == ST::Sphere) { const V r = beside(B.o - A.o, z); const V q = A.o + unit(r) * A.a; w.out = unit(B.o - q) * s; w.o = q + w.out * t; w.kind = Way<P>::Point; }      // a ball beside a ring
    else if (plane) { e = unit(beside(n, z)) * P(k & 2 ? -1.0 : 1.0); w.out = n * s; w.o = A.o + e * A.a + w.out * t; w.kind = Way<P>::Point; } return w; }
  // Both have one axis: a circle
  if (ring) c = A.o + e * A.a; V d; if (plane) d = n; else if (cylinder(B.type, val(B.b))) d = e; else if (B.type == ST::Cone || B.type == ST::Apex) { const Tip<P> b = tip(B); d = e * b.c - b.z * b.s; } else { const V q = B.type == ST::Torus ? B.o + e * B.a : B.o; if (small(q - c, zero)) return w; d = unit(q - c); }
  w.out = d * s; const V r = c + w.out * t - A.o; const P h = dot(r, z); w.a = dot(r, e); if (!(val(w.a) > zero)) return w; w.o = A.o + z * h; w.ex = e; w.ey = cross(z, e); w.kind = Way<P>::Circle; return w; }

struct Place { int i, j, k, sa, sb; Way<double> w; std::vector<int> fi, fj; double gap = 0, lo = 0, hi = 0; std::vector<Body> wire; };      // bodies, candidate and surfaces that make it, their faces, distance there (0: rounding), part of the line

V3 spot(const Way<double> &w, double t, V3 *out = nullptr, V3 *along = nullptr) {
  if (w.kind != Way<double>::Circle) { if (out) *out = w.out; if (along) *along = w.ex; return w.kind == Way<double>::Line ? w.o + w.ex * t : w.o; }
  const V3 e = w.ex * std::cos(t) + w.ey * std::sin(t), z = cross(w.ex, w.ey); if (out) *out = e * dot(w.out, w.ex) + z * dot(w.out, z); if (along) *along = cross(z, e); return w.o + e * w.a; }
// Do the surfaces touch at the point P of A, without crossing each other there? gap: distance, positive if they are apart
bool touching(const Surf<double> &A, const Surf<double> &B, const V3 &P, const V3 &out, const V3 *along, double near, double h, double noise, double &gap) {
  const V2 q = project(B, P); const V3 n = B.normal(q.u, q.v); if (!(dot(n, n) > 0.5) || norm(cross(n, out)) > 1e-3) return false; const double d = sdist(B, P); if (!(std::fabs(d) <= near)) return false;
  const V3 x = along ? unit(cross(out, *along)) : unit(cross(out, std::fabs(out.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), y = cross(out, x); double up = 0, down = 0; const V2 a = project(A, P);
  for (int i = 0; i < (along ? 2 : 16); i++) { const double t = along ? PI * i : PI * i / 8; const V2 c = project(A, P + (x * std::cos(t) + y * std::sin(t)) * h, &a); const double r = sdist(B, A.eval<double>(c.u, c.v), nullptr, nullptr, &q) - d; up = std::max(up, r); down = std::min(down, r); }
  if (std::max(up, -down) <= 4 * noise || std::min(up, -down) > 1e-3 * std::max(up, -down)) return false; gap = up > -down ? d : -d; if (std::fabs(d) <= 10 * noise) gap = 0; return true; }
// A spline face or torus f and another face g without a common edge: the place where their distance is least, if they touch there or nearly do. The best corner of the triangles, then Newton for the slopes of the
// distance; along a line of contact its second derivative vanishes, so only the steep direction counts.
void closest(const Model &m, int f, int g, double near, double noise, std::vector<Kiss> &out, std::set<size_t> &lines) {
  V2 weak{0, 0}; const auto &A = m.ev().surf(m.F[f].surf), &B = m.ev().surf(m.F[g].surf); const Facets &T = m.facets(f); BBox b = m.fbox(g); b.grow(T.dev + near); double least = 1e300, step = 0; V2 c; auto look = [&](const V2 &uv, const V3 &X) { if (!b.has(X)) return; bool in; const double d = std::fabs(sdist(B, X, nullptr, &in)); if (in && d < least) least = d, c = uv; };
  for (size_t i = 0; i < T.x.size(); i++) look(T.uv[i], T.x[i]); for (auto &t : T.t) { look((T.uv[t[0]] + T.uv[t[1]] + T.uv[t[2]]) * (1 / 3.), (T.x[t[0]] + T.x[t[1]] + T.x[t[2]]) * (1 / 3.)); step = std::max({step, norm(T.x[t[0]] - T.x[t[1]]), norm(T.x[t[1]] - T.x[t[2]])}); } if (!(least <= 0.2 * step + T.dev + near)) return;
  for (int it = 0; it < 12; it++) { V3 X, a, e; A.d1(c.u, c.v, X, a, e); const double la = norm(a), le = norm(e), h = 1e-4 * step; if (!(la > 0 && le > 0)) return; auto slope = [&](double u, double v) { V3 Y, p, q; A.d1(c.u + u * h / la, c.v + v * h / le, Y, p, q); const V2 z = project(B, Y); const V3 n = B.normal(z.u, z.v); return V2{dot(n, p) / la, dot(n, q) / le}; };
    const V2 s = slope(0, 0), p = (slope(1, 0) - slope(-1, 0)) * (0.5 / h), q = (slope(0, 1) - slope(0, -1)) * (0.5 / h); const double z = 0.5 * (p.v + q.u), mean = 0.5 * (p.u + q.v), r = std::hypot(0.5 * (p.u - q.v), z), t = 0.5 * std::atan2(z, 0.5 * (p.u - q.v)); const V2 w[2] = {{std::cos(t), std::sin(t)}, {-std::sin(t), std::cos(t)}}; const double l[2] = {mean + r, mean - r}, top = std::max(std::fabs(l[0]), std::fabs(l[1])); V2 go{0, 0};
    const int flat = std::fabs(l[0]) < std::fabs(l[1]) ? 0 : 1; weak = std::fabs(l[flat]) <= 1e-4 * top ? V2{w[flat].u / la, w[flat].v / le} : V2{0, 0}; for (int k = 0; k < 2; k++) if (std::fabs(l[k]) > 1e-4 * top) { double x = -(s.u * w[k].u + s.v * w[k].v) / l[k]; x = std::max(-step, std::min(step, x)); go = go + w[k] * x; } c.u += go.u / la; c.v += go.v / le; if (!std::isfinite(c.u + c.v)) return; if (std::hypot(go.u, go.v) < 1e-9 * step) break; }
  const V3 X = A.eval<double>(c.u, c.v), n = A.normal(c.u, c.v); V2 q; bool in; const double d = std::fabs(sdist(B, X, &q, &in)); if (!in || !(d <= near) || norm(cross(n, B.normal(q.u, q.v))) > 1e-4 || m.locate(f, X, c, near) < 0 || m.locate(g, B.eval<double>(q.u, q.v), q, near) < 0) return; // a line if the contact goes on inside of both faces; at a corner of both it may only pass from one to the next
  for (double r : {0.05 * step, -0.05 * step}) if (weak.u != 0 || weak.v != 0) { const V2 k{c.u + weak.u * r, c.v + weak.v * r}; const V3 Y = A.eval<double>(k.u, k.v); V2 z; bool ok; if (std::fabs(sdist(B, Y, &z, &ok)) <= near && ok && m.locate(f, Y, k, 0) > 0 && m.locate(g, B.eval<double>(z.u, z.v), z, 0) > 0) lines.insert(out.size()); }
  out.push_back({m.F[f].surf, m.F[g].surf, X, d <= 10 * noise ? 0 : d}); }
Body only(const std::vector<int> &f) { Body b; b.faces = f; return b; }
}  // namespace

// Pieces of the fragment of a and t, whose faces also share the lines and points where they only touch. said: what was not joined, or only within the tolerance.
Body mk_fragment(Model &m, const Body &a, const std::vector<Body> &t, std::vector<int> *groups, std::vector<std::string> &said, Origins *origins) {
  // flat faces alone never touch along a line within both
  const auto flat = [&](const Body &b) { auto plane = [&](int f) { return m.surfs[m.F[f].surf].type == ST::Plane; }; for (auto &s : b.solids) for (auto &h : s.shells) for (auto &u : h) if (!plane(u.f)) return false; return std::all_of(b.faces.begin(), b.faces.end(), plane); };
  if (flat(a) && std::all_of(t.begin(), t.end(), flat)) return mk_boolean_near(m, a, t, BoolOp::Fragment, groups, true, origins);
  struct Item { int f, body; }; std::vector<Item> F; std::vector<BBox> box; std::vector<Body> B{a}; B.insert(B.end(), t.begin(), t.end()); BBox all;
  for (size_t i = 0; i < B.size(); i++) { std::vector<int> f, e, v; collect(m, B[i], f, e, v); for (int q : f) F.push_back({q, (int)i}), box.push_back(m.fbox(q)), all.add(box.back()); }
  const double D = m.bbox(a).diag() > 0 || !F.empty() ? all.diag() : 0, tol = m.tol * D, near = 100 * tol; double far = 0; for (int k = 0; k < 3; k++) far = std::max({far, std::fabs(all.lo[k]), std::fabs(all.hi[k])}); const double noise = 1e-12 * D + 1e-15 * far; for (auto &b : box) b.grow(near);
  std::vector<Place> P; const BoxTree T(box); std::vector<int> kind(F.size()); for (size_t i = 0; i < F.size(); i++) kind[i] = rank(m.ev().surf(m.F[F[i].f].surf));
  const auto spots = [](const Place &p, int n) { std::vector<double> r; if (p.w.kind == Way<double>::Point) return std::vector<double>{0.}; for (int i = 0; i < n; i++) r.push_back(p.lo + (p.hi - p.lo) * (i + 0.5) / n); return r; };
  for (size_t x = 0; x < F.size(); x++) for (int y : T.hits(box[x])) { if (F[y].body <= F[x].body || F[x].f == F[y].f) continue; const bool swap = kind[y] > kind[x]; const Item &p = F[swap ? y : x], &q = F[swap ? x : y]; const int sa = m.F[p.f].surf, sb = m.F[q.f].surf, ka = std::max(kind[x], kind[y]), kb = std::min(kind[x], kind[y]);
    if (sa == sb || !ka || ka == 9) continue; const auto &A = m.ev().surf(sa), &C = m.ev().surf(sb);
    for (int k = 0; k < (ka == 4 && !kb ? 4 : 2); k++) { Place z; z.i = F[x].body; z.j = F[y].body; z.k = k; z.sa = sa; z.sb = sb; z.w = way(A, C, k); if (z.w.kind == Way<double>::None) continue;
      if (z.w.kind == Way<double>::Circle) z.hi = 2 * PI; else if (z.w.kind == Way<double>::Line) { z.lo = 1e300; z.hi = -1e300; const BBox &b = box[x], &c = box[y]; for (int i = 0; i < 8; i++) { V3 X; for (int d = 0; d < 3; d++) X[d] = i >> d & 1 ? std::min(b.hi[d], c.hi[d]) : std::max(b.lo[d], c.lo[d]); const double r = dot(X - z.w.o, z.w.ex); z.lo = std::min(z.lo, r); z.hi = std::max(z.hi, r); }
        for (const Surf<double> *S : {&A, &C}) if (S->type == ST::Apex || (S->type == ST::Cone && S->b != 0)) { const Tip<double> t = tip(*S); const double r = dot(t.o - z.w.o, z.w.ex); if (dot(t.z, z.w.ex) > 0) z.lo = std::max(z.lo, r); else z.hi = std::min(z.hi, r); }      // the line ends at the tip of a cone
        if (!(z.lo < z.hi)) continue; }
      const double h = 1e-3 * std::min(m.fbox(p.f).diag(), m.fbox(q.f).diag()); bool ok = true; for (double r : spots(z, 5)) { V3 out, along; const V3 X = spot(z.w, r, &out, &along); double g = 0; if (!(ok = touching(A, C, X, out, z.w.kind == Way<double>::Point ? nullptr : &along, near, h, noise, g) && g >= 0)) break; z.gap = std::max(z.gap, g); }
      if (!ok) continue;      // surfaces that run into each other have a common curve, which the Boolean finds
      z.fi = {F[x].f}; z.fj = {F[y].f}; bool old = false; for (auto &o : P) if (o.i == z.i && o.j == z.j && o.w.kind == z.w.kind) { const V3 d = z.w.o - o.w.o; const bool same = z.w.kind == Way<double>::Line ? norm(cross(o.w.ex, z.w.ex)) < 1e-6 && norm(cross(d, o.w.ex)) <= 10 * near : norm(d) + std::fabs(z.w.a - o.w.a) <= 10 * near; if (!same) continue;      // the halves of a cylinder touch along one line
          old = true; for (int s = 0; s < 2; s++) { auto &l = s ? o.fj : o.fi; const int f = F[s ? y : x].f; if (std::find(l.begin(), l.end(), f) == l.end()) l.push_back(f); } if (z.w.kind == Way<double>::Line) { const double sg = dot(o.w.ex, z.w.ex) > 0 ? 1 : -1, s0 = dot(d, o.w.ex); for (double r : {z.lo, z.hi}) o.lo = std::min(o.lo, s0 + sg * r), o.hi = std::max(o.hi, s0 + sg * r); } o.gap = std::max(o.gap, z.gap); break; }
      if (!old) P.push_back(z); } }
  struct Kisses { Model &m; std::vector<Kiss> l; explicit Kisses(Model &x) : m(x) { m.kisses = &l; } ~Kisses() { m.kisses = nullptr; } } K(m);
  const auto on = [&](const std::vector<int> &l, const V3 &X) { for (int f : l) { const auto &S = m.ev().surf(m.F[f].surf); V2 c; bool in; if (std::fabs(sdist(S, X, &c, &in)) <= 2 * near && in && m.locate(f, S.eval<double>(c.u, c.v), c, near) >= 0) return true; } return false; };
  std::vector<std::vector<Body>> marks(B.size()); const std::string rest = ": there they have no common edge or vertex, and a mesh is not joined";
  for (auto &p : P) { V3 X = p.w.o; bool both = false; for (double r : spots(p, 64)) if (const V3 Y = spot(p.w, r); on(p.fi, Y) && on(p.fj, Y)) { X = Y; both = true; break; } if (!both) continue;
    char w[64]; std::snprintf(w, sizeof w, "%.2g", p.gap); const std::string who = "shapes " + std::to_string(p.i) + " and " + std::to_string(p.j) + " nearly touch at " + where(X) + ", " + w + " apart";
    if (p.gap > tol) { said.push_back(who + rest); continue; }
    try { m.merged = 0; const Way<Expr> e = way(m.surfs[p.sa], m.surfs[p.sb], p.k);
      if (e.kind == Way<Expr>::Point) { Body b; b.verts = {m.add_vertex(e.o)}; p.wire = {b}; }
      else { Curve<Expr> c; const bool line = e.kind == Way<Expr>::Line; c.type = line ? CT::Line : CT::Ellipse; c.o = e.o; c.ex = e.ex; c.ey = e.ey; c.a = c.b = e.a; const double out = 0.1 * (p.hi - p.lo) + 1e-2 * D; const std::vector<double> r = line ? std::vector<double>{p.lo - out, p.hi + out} : std::vector<double>{0, PI, 2 * PI}; const int id = m.add_curve(c); std::vector<int> v; for (size_t i = 0; i + (line ? 0 : 1) < r.size(); i++) v.push_back(m.add_vertex(c.eval<Expr>(Expr(r[i]))));
        Body l; for (size_t i = 0; i + 1 < r.size(); i++) l.edges.push_back(m.add_edge(id, v[i], v[(i + 1) % v.size()], r[i], r[i + 1])); l = mk_boolean(m, mk_boolean(m, l, only(p.fi), BoolOp::Common), only(p.fj), BoolOp::Common); if (l.edges.empty()) continue; p.wire = {l}; }
      for (int s : {p.i, p.j}) marks[s].insert(marks[s].end(), p.wire.begin(), p.wire.end()); if (p.gap != 0) said.push_back(who + ": closer than the tolerance, so they were joined there"); }
    catch (const std::runtime_error &x) { said.push_back("shapes " + std::to_string(p.i) + " and " + std::to_string(p.j) + " touch at " + where(X) + rest + " (" + x.what() + ")"); } }
  for (size_t i = 0; i < B.size(); i++) if (!marks[i].empty()) { Origins o; Body r = mk_boolean_many(m, B[i], marks[i], BoolOp::Fragment, nullptr, &o); std::vector<std::pair<int, size_t>> order; for (size_t k = 0; k < r.solids.size(); k++) order.push_back({o.of[k].empty() ? 0 : o.of[k][0], k}); std::sort(order.begin(), order.end());      // the solids stay in their order
      Body n = r; n.solids.clear(); for (auto &q : order) n.solids.push_back(r.solids[q.second]); B[i] = n; }
  K.l.clear(); Body R = mk_boolean_near(m, B[0], {B.begin() + 1, B.end()}, BoolOp::Fragment, groups, true, origins);
  // A common point can be a corner of one of the shapes, as on the seam of a torus. It is kept as a point of the result too, which tells that the faces have to stay together there.
  std::vector<int> fs, es, vs; collect(m, R, fs, es, vs); for (auto &p : P) if (p.w.kind == Way<double>::Point && !p.wire.empty()) for (int v : vs) if (norm(m.V[v].x - p.w.o) <= 10 * tol) { if (std::find(R.verts.begin(), R.verts.end(), v) == R.verts.end()) R.verts.push_back(v); break; }
  // what the Boolean itself saw: other surfaces that touch, where the result has nothing in common
  std::map<int, std::set<int>> se; std::set<size_t> lines; if (!K.l.empty() || std::any_of(kind.begin(), kind.end(), [](int k) { return k >= 4; })) for (int f : fs) for (auto &l : m.F[f].loops) for (auto &h : l) se[h.e].insert(m.F[f].surf);
  for (size_t x = 0; x < F.size(); x++) for (int y : T.hits(box[x])) { if (F[y].body <= F[x].body || F[x].f == F[y].f || std::max(kind[x], kind[y]) < 4) continue; const bool swap = kind[y] > kind[x]; const int f = F[swap ? y : x].f, g = F[swap ? x : y].f, sf = m.F[f].surf, sg = m.F[g].surf;
    if (sf != sg && std::none_of(se.begin(), se.end(), [&](auto &q) { return q.second.count(sf) && q.second.count(sg); })) closest(m, f, g, near, noise, K.l, lines); }
  std::vector<V3> told; for (size_t i = 0; i < K.l.size(); i++) { const Kiss &k = K.l[i]; bool ok = false; for (auto &x : told) ok = ok || norm(x - k.x) <= 10 * near; auto has = [&](const std::set<int> &s) { return s.count(k.s) && s.count(k.t); };
    if (!lines.count(i)) for (int v : vs) ok = ok || norm(m.V[v].x - k.x) <= (k.gap > tol ? 0 : 10 * tol);      /* a mesh joins faces in every vertex that lies on them */ for (auto &q : se) if (!ok && has(q.second)) { double f; ok = m.eproject(q.first, k.x, f, 2 * near) <= near; } if (ok) continue; told.push_back(k.x);
    if (told.size() > 3) continue; char w[64]; std::snprintf(w, sizeof w, "nearly touch, %.2g apart, at ", k.gap); said.push_back(std::string("two faces ") + (k.gap > tol ? w : "only touch at ") + where(k.x) + rest + (k.gap > tol ? "" : "; such contacts are joined between planes, cylinders, cones, spheres and tori of revolution about one axis")); }
  return R; }
}  // namespace sc
