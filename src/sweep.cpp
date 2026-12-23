// Sweep of a planar section or a wire along a path. Lines are extruded and circular arcs revolved, both exactly; splines are
// lofted through sections in rotation-minimising frames. Smooth joints share their edges. At kinks both parts are extended along their
// tangents and end on the surface of equal distance from both paths (a plane between lines, a conic cylinder next to an arc): the two
// trajectories of every section point meet there, in closed form, so both parts share the same mitre edges and no Boolean is needed.
#include "build.hpp"
#include <set>
namespace sc {
namespace {
Xform mul(const Xform &a, const Xform &b) { Xform q; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) q.r[i][j] = a.r[i][0] * b.r[0][j] + a.r[i][1] * b.r[1][j] + a.r[i][2] * b.r[2][j]; q.t = a.pt(b.t); return q; }
E3 cvec(const V3 &a) { return E3(Expr(a.x), Expr(a.y), Expr(a.z)); }
Xform identity() { return xf_translate(E3(0, 0, 0)); }
Xform about(Xform q, const E3 &p0, const E3 &p1) { q.t = p1 - q.vec(p0); return q; }                       // rotation q, p0 -> p1
Xform reflect(const E3 &v) { Xform q = identity(); Expr k = Expr(2.0) / dot(v, v); for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) q.r[i][j] = Expr(i == j ? 1.0 : 0.0) - k * v[i] * v[j]; return q; }
struct Num { V3 r[3], t; V3 operator()(const V3 &x) const { return V3(dot(r[0], x), dot(r[1], x), dot(r[2], x)) + t; } };
Num num(const Xform &x) { return {{val(x.r[0]), val(x.r[1]), val(x.r[2])}, val(x.t)}; }
struct Seg { enum { Line, Arc, Spline } kind; E3 p0, p1, t0, t1; E3 c, ax; Expr ang; std::vector<Curve<Expr>> C;     // polynomial or rational pieces of a spline
  Xform q0; std::vector<Xform> q; int n = 0; };                                              // placement of the section before the segment and at the n + 1 stations of every piece
// Corner at p: n mean tangent, a towards the inner side, b normal of the plane of the corner; ext: length of the extensions.
// Mitre curve: x(u) = p + point at the distance u from both paths; straight for u < 0, spline K, cp for 0 <= u <= um if curved.
struct Corner { E3 p, n, a, b; Xform Q; double tanh, W, ext; std::vector<double> K; std::vector<E3> cp;
  E3 n1, n2, e, f; Expr C, A; Expr k1, k2; bool curved = false; std::vector<double> u; std::vector<int> v, ed;       // per section vertex: distance and mitre vertex; mitre edges
  bool at(const Expr &u, E3 &x) const { Expr q = Expr(1.0) - Expr(2.0) * u * dot(e, f), c = u * u * C, D = q * q - Expr(4.0) * A * c; if (q.c <= 0 || D.c <= 1e-6 * q.c * q.c) return false; x = e * u + f * (Expr(2.0) * c / (q + sqrt(D))); return true; }
  bool point(const E3 &x, E3 &y) const { E3 d = Q.pt(x) - p; Expr u = dot(d, n1); E3 z; if (curved && u.c > 0) { if (!at(u, z)) return false; } else z = e * u; y = p + z + b * dot(d, b); return true; } };
struct Level { std::vector<int> e, v; };                                            // section edges and vertices at one place of the path
struct Sides { std::vector<int> s; struct L { int c; double t0, t1; }; std::vector<L> l; };   // swept surfaces of the section edges, curves of the section vertices

constexpr int DEG = 9;                                                        // degree along a spline path; stations are denser at the ends of a piece
std::vector<double> stations(int n) { std::vector<double> u; for (int i = 0; i <= n; i++) u.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n); return u; }

struct Sweeper {
  Model &m; const Body &sec; std::vector<Seg> S; std::vector<int> se, sv; std::vector<std::array<int, 2>> ends; std::vector<std::vector<HE>> loops;   // section edges and vertices; ends of the edges; loops of the face
  std::vector<V3> pts; double size = 0; bool face = false;
  struct Joint { E3 a, b, p; const char *what, *then; }; std::vector<Joint> joints;
  std::map<int, Corner> kink;                                                                                 // corner before segment i
  Sweeper(Model &m_, const Body &s) : m(m_), sec(s) {}

  void section() {
    if (!sec.solids.empty()) throw std::invalid_argument("cannot sweep a solid"); if (sec.faces.size() > 1 || (sec.faces.size() == 1 && !sec.edges.empty())) throw std::invalid_argument("sweep one face or one wire at a time");
    face = sec.faces.size() == 1; if (face) { for (auto &l : m.F[sec.faces[0]].loops) for (auto &h : l) se.push_back(h.e); }
    else se = sec.edges;
    if (se.empty()) throw std::invalid_argument("the section of a sweep must be a face or a wire");
    for (int e : se) for (auto &x : m.E[e].poly) pts.push_back(x); }

  void path(const Body &b, bool &closed) {
    if (b.edges.empty()) throw std::invalid_argument("the path of a sweep must be a wire"); std::vector<bool> rv; auto o = order_wire(m, b.edges, rv, closed);
    for (size_t j = 0; j < o.size(); j++) { const Edge e = m.E[o[j]]; Seg s; s.p0 = m.vexpr(rv[j] ? e.v1 : e.v0); s.p1 = m.vexpr(rv[j] ? e.v0 : e.v1); size += e.len;
      const Curve<Expr> *k = e.curve >= 0 ? &m.curves[e.curve] : nullptr;
      if (k && k->type == CT::Line) { s.kind = Seg::Line; s.t0 = s.t1 = unit(s.p1 - s.p0); }
      else if (k && k->type == CT::Ellipse && k->a.c == k->b.c && k->a.i == k->b.i) { s.kind = Seg::Arc; s.c = k->o; double D = (e.t1 - e.t0) * (rv[j] ? -1 : 1); s.ax = cross(k->ex, k->ey) * Expr(D > 0 ? 1.0 : -1.0); E3 a = (s.p0 - s.c) / k->a, z = (s.p1 - s.c) / k->a;
        Expr th = atan2(dot(cross(a, z), s.ax), dot(a, z)); s.ang = th + Expr(2 * PI * std::round((std::fabs(D) - th.c) / (2 * PI))); s.t0 = cross(s.ax, a); s.t1 = cross(s.ax, z); }
      else { s.kind = Seg::Spline; NC c = nurbs_of_edge(m, o[j]); if (rv[j]) nc_reverse(c); to_bezier(c); int np = ((int)c.cp.size() - 1) / c.p;
        for (int i = 0; i < np; i++) { Curve<Expr> q; q.type = CT::Nurbs; q.p = c.p; std::vector<double> k(c.p + 1, 0.0); k.resize(2 * c.p + 2, 1.0); q.k = std::make_shared<std::vector<double>>(k); q.cp.assign(c.cp.begin() + i * c.p, c.cp.begin() + (i + 1) * c.p + 1); if (!c.w.empty()) q.w.assign(c.w.begin() + i * c.p, c.w.begin() + (i + 1) * c.p + 1);
          Seg z = s; if (i) z.p0 = q.cp.front(); if (i + 1 < np) z.p1 = q.cp.back(); q.cp.front() = z.p0; q.cp.back() = z.p1; z.C = {q}; z.t0 = unit(q.d1(Expr(0.0))); z.t1 = unit(q.d1(Expr(1.0)));
          if (!S.empty() && S.back().kind == Seg::Spline && norm(val(S.back().t1) - val(z.t0)) < 1e-6) { smooth(S.back().t1, z.t0, z.p0); Seg &a = S.back(); a.C.push_back(q); a.p1 = z.p1; a.t1 = z.t1; } else S.push_back(z); }
        continue; }
      S.push_back(s); } }

  // tangents that agree now must agree for all parameters: with frozen topology there is no kink to open
  void smooth(const E3 &a, const E3 &b, const E3 &p, const char *what = "smooth", const char *then = "opens a kink; define the path so that it stays tangent") {
    joints.push_back({a, b, p, what, then}); }
  void verify() {
    auto p0 = m.pvals(); int np = (int)p0.size(); for (int c = 0; c < np && !joints.empty(); c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); for (int k = c; k < std::min(np, c + NP); k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev()); ExprEval<D8> f{&E.x};
      for (auto &j : joints) { Vec3<D8> A = f(j.a), B = f(j.b); for (int k = c; k < std::min(np, c + NP); k++) { V3 x, y; for (int i = 0; i < 3; i++) { x[i] = A[i].d[k - c]; y[i] = B[i].d[k - c]; } if (norm(x - y) > 1e-7 * std::max(norm(x), norm(y)) && norm(x - y) * std::max(std::fabs(p0[k]), 1e-3) > 1e-10) { V3 q = val(j.p); char t[256];
        std::snprintf(t, sizeof t, "the sweep path is %s at (%.6g, %.6g, %.6g) only for the current value of parameter %d: any change %s", j.what, q.x, q.y, q.z, k + 1, j.then); throw std::invalid_argument(t); } } } } }

  void frames(bool closed) {
    const E3 P0 = S[0].p0; double axial = 0, rho = 0; V3 o = val(P0), t0 = val(S[0].t0); for (auto &x : pts) { double a = dot(x - o, t0); axial = std::max(axial, std::fabs(a)); rho = std::max(rho, norm(x - o - t0 * a)); }
    Xform Q = identity(); int n = (int)S.size();
    for (int i = 0; i < n + (closed ? 1 : 0); i++) { const E3 t1 = S[i % n].t0; if (i) { const E3 tp = S[i - 1].t1; V3 a = val(tp), b = val(t1);
        if (norm(a - b) < 1e-6) smooth(tp, t1, S[i % n].p0);
        else { double c = dot(a, b); if (c < -0.985) throw std::invalid_argument("the sweep path turns by more than 170 degrees at a kink"); Corner k; k.p = S[i % n].p0; k.n = unit(tp + t1); k.b = unit(cross(tp, t1)); k.a = cross(k.b, k.n); k.tanh = std::sqrt((1 - c) / (1 + c));
          k.ext = 1.05 * (rho * k.tanh + axial) + 0.05 * rho; k.W = 1.1 * (k.ext + axial + rho); k.Q = Q; mitre(k, S[i - 1], S[i % n], Q, tp, t1, axial); kink[i % n] = k; Q = mul(about(mul(reflect(tp + t1), reflect(tp)), k.p, k.p), Q); } }     // smallest rotation from tp to t1
      if (i == n) break;
      Seg &s = S[i]; s.q0 = Q;
      if (s.kind == Seg::Line) Q = mul(xf_translate(s.p1 - s.p0), Q);
      else if (s.kind == Seg::Arc) { V3 c = val(s.c), u = unit(val(s.p0) - c); Num q = num(Q); for (auto &x : pts) if (dot(q(x) - c, u) < 1e-9 * size) throw std::invalid_argument("a bend of the sweep path is too tight for the section: the radius must be larger than the section on the inner side"); Q = mul(xf_rotate(s.c, s.ax, s.ang), Q); }
      else for (s.n = 12;; s.n *= 2) {                          // sections at n + 1 stations per piece, frames also halfway to check the interpolation
        Xform z = Q; s.q = {z}; const std::vector<double> u = stations(s.n); std::vector<double> K; std::vector<std::vector<double>> inv; interp_matrix(u, DEG, K, inv); double err = 0; const int M = 2 * s.n; auto grid = [&](int j) { return j % 2 ? 0.5 * (u[j / 2] + u[j / 2 + 1]) : u[j / 2]; }; E3 p = s.p0, t = s.t0;
        for (auto &c : s.C) { std::vector<Num> g{num(z)}; for (int j = 1; j <= M; j++) { Expr w(grid(j)); E3 p2 = j == M ? c.cp.back() : c.eval<Expr>(w), t2 = unit(c.d1(w)); Xform h = reflect(p2 - p); z = mul(about(mul(reflect(t2 - h.vec(t)), h), p, p2), z); g.push_back(num(z)); if (j % 2 == 0) s.q.push_back(z);      // double reflection
            V3 a = val(t) + val(t2); for (auto &x : pts) if (dot(g[j](x) - g[j - 1](x), a) <= 0) throw std::invalid_argument("a bend of the sweep path is too tight for the section: sections cross each other"); p = p2; t = t2; }
          Curve<double> y; y.type = CT::Nurbs; y.p = DEG; y.k = std::make_shared<std::vector<double>>(K); for (auto &x : pts) { y.cp.clear(); for (auto &r : inv) { V3 v; for (int j = 0; j <= s.n; j++) v += g[2 * j](x) * r[j]; y.cp.push_back(v); } for (int j = 1; j < M; j += 2) err = std::max(err, norm(y.eval<double>(grid(j)) - g[j](x))); } }
        if (err < 1e-11 * size) { Q = z; break; } if (s.n >= 48) { if (err > 1e-6 * size) throw std::invalid_argument("the sweep path bends too sharply for its spline"); Q = z; break; } } }
    if (closed) { Num q = num(Q); double e = 0; for (auto &x : pts) e = std::max(e, norm(q(x) - x)); if (e > 1e-8 * (rho + axial)) throw std::invalid_argument("the section does not return to its start along this closed path (the path is not planar and twists the section)"); } }

  // fraction of a segment, from its end at the corner, that the mitre takes from the fibre through p + x (negative: extension)
  double used(const Seg &s, bool after, const V3 &p, const V3 &x) {
    V3 t = val(after ? s.t0 : s.t1) * (after ? 1.0 : -1.0); if (s.kind != Seg::Arc) return dot(x, t) / (s.kind == Seg::Line ? norm(val(s.p1) - val(s.p0)) : size); if (dot(x, t) <= 0) return -1e-9 + dot(x, t) / size;
    V3 c = val(s.c), r0 = unit(p - c), r = p + x - c; return std::atan2(dot(r, t), dot(r, r0)) / s.ang.c; }

  void mitre(Corner &k, const Seg &s1, const Seg &s2, const Xform &Q, const E3 &t1, const E3 &t2, double axial) {
    const char *msg = "a kink of the sweep path between curved parts needs circular arcs in the plane of the kink, or straight lines on both sides that are at least as long as the mitre"; Num q = num(Q); V3 p = val(k.p); double um = 0; k.n1 = cross(k.b, t1); k.n2 = cross(k.b, t2);
    for (auto &x : pts) um = std::max(um, dot(q(x) - p, val(k.n1)));
    auto kappa = [&](const Seg &s) { if (s.kind == Seg::Line) return Expr(0.0); if (s.kind == Seg::Spline) throw std::invalid_argument(msg); double d = dot(val(s.ax), val(k.b)); if (std::fabs(d) < 1 - 1e-9) throw std::invalid_argument(msg); double sg = d > 0 ? 1 : -1; smooth(s.ax * Expr(sg), k.b, k.p, "planar", "turns the arc out of the plane of the kink"); k.curved = true; return Expr(sg) / norm(k.p - s.c); };
    k.k1 = kappa(s1); k.k2 = kappa(s2); Expr c = dot(k.n1, k.n2), d = Expr(1.0) - c * c, h(0.5); k.e = (k.n1 + k.n2) / (Expr(1.0) + c); k.f = k.n1 * (h * (k.k1 - c * k.k2) / d) + k.n2 * (h * (k.k2 - c * k.k1) / d); k.C = dot(k.e, k.e) - Expr(1.0); k.A = dot(k.f, k.f);
    if (!k.curved) return; if (axial > 1e-9 * size) throw std::invalid_argument("next to a kink between curved parts the section must be perpendicular to the path"); um = std::max(um, 0.01 * k.ext); const char *tight = "an arc next to a kink of the sweep path is too tight for the mitre of this section"; um *= 1.05; std::vector<E3> x;
    for (int n = 9;; n = 2 * n - 1) { std::vector<double> u; x.clear(); for (int i = 0; i < n; i++) { u.push_back(double(i) / (n - 1)); E3 y; if (!k.at(Expr(um * u.back()), y)) throw std::invalid_argument(tight); x.push_back(y); }
      std::vector<std::vector<double>> inv; interp_matrix(u, 5, k.K, inv); Curve<double> z; z.type = CT::Nurbs; z.p = 5; z.k = std::make_shared<std::vector<double>>(k.K); for (auto &r : inv) { V3 v; for (int j = 0; j < n; j++) v += val(x[j]) * r[j]; z.cp.push_back(v); }
      double err = 0; for (int i = 0; i + 1 < n; i++) { double w = 0.5 * (u[i] + u[i + 1]); E3 y; k.at(Expr(um * w), y); err = std::max(err, norm(z.eval<double>(w) - val(y))); }
      if (err < 1e-11 * size) { for (auto &r : inv) { E3 v(0, 0, 0); for (int j = 0; j < n; j++) if (r[j] != 0) v = v + x[j] * Expr(r[j]); k.cp.push_back(k.p + v); } k.cp.front() = k.p; k.cp.back() = k.p + x.back(); break; }
      if (n > 60) throw std::invalid_argument(tight); } }

  // every fibre must keep a positive length
  void check(const std::vector<int> &run, const Corner *A, const Corner *B) {
    auto bad = [] { throw std::invalid_argument("a part of the sweep path between two kinks is too short or too curved for the mitre of this section"); };
    for (auto &x : pts) { double c[2] = {0, 0}; for (int e : {0, 1}) { const Corner *k = e ? B : A; if (!k) continue; const Seg &s = S[e ? run.back() : run[0]]; V3 p = val(k->p); Num q = num(e ? after(s) : s.q0); double u = dot(q(x) - p, val(e ? k->n1 : k->n2)); E3 y; if (!k->curved || u <= 0) y = k->e * Expr(u); else if (!k->at(Expr(u), y)) bad(); c[e] = used(s, !e, p, val(y)); if (c[e] > 1 - 1e-9) bad(); } if (run.size() == 1 && c[0] + c[1] > 1 - 1e-9) bad(); } }
  Xform after(const Seg &s) { return s.kind == Seg::Line ? mul(xf_translate(s.p1 - s.p0), s.q0) : s.kind == Seg::Arc ? mul(xf_rotate(s.c, s.ax, s.ang), s.q0) : s.q.back(); }

  Sides loft(const Seg &s) {
    int np = (int)s.C.size(), n = s.n; std::vector<double> K; std::vector<std::vector<double>> inv; interp_matrix(stations(n), DEG, K, inv);
    std::vector<double> br{0}; for (auto &c : s.C) br.push_back(br.back() + norm(val(c.cp.back()) - val(c.cp.front())) + 1e-3 * size); for (auto &b : br) b /= br.back();
    std::vector<double> kv; for (int j = 0; j <= DEG; j++) kv.push_back(0); for (int i = 0; i < np; i++) { for (double k : K) if (k > 0 && k < 1) kv.push_back(br[i] + (br[i + 1] - br[i]) * k); for (int j = 0; j < (i + 1 < np ? DEG : DEG + 1); j++) kv.push_back(i + 1 < np ? br[i + 1] : 1.0); }
    auto along = [&](const E3 &x) { std::vector<E3> r, y; for (auto &q : s.q) y.push_back(q.pt(x)); for (int i = 0; i < np; i++) for (int k = i ? 1 : 0; k <= n; k++) { if (k == 0 || k == n) { r.push_back(y[i * n + k]); continue; } E3 v(0, 0, 0); for (int j = 0; j <= n; j++) if (std::fabs(inv[k][j]) > 1e-15) v = v + y[i * n + j] * Expr(inv[k][j]); r.push_back(v); } return r; };
    auto kp = std::make_shared<std::vector<double>>(kv); Sides r;
    for (int v : sv) { Curve<Expr> c; c.type = CT::Nurbs; c.p = DEG; c.k = kp; c.cp = along(m.vexpr(v)); r.l.push_back({m.add_curve(c), 0, 1}); }
    for (int e : se) { NC c = nurbs_of_edge(m, e); Surf<Expr> f; f.type = ST::Nurbs; f.pu = c.p; f.pv = DEG; f.nu = (int)c.cp.size(); f.nv = np * n + 1; f.ku = std::make_shared<std::vector<double>>(c.k); f.kv = kp; for (size_t k = 0; k < c.cp.size(); k++) for (auto &x : along(c.cp[k])) { f.cp.push_back(x); if (!c.w.empty()) f.w.push_back(c.w[k]); } r.s.push_back(m.add_surf(f)); }
    return r; }

  // section vertices, and section edges split where they cross the middle plane (distance 0) of a corner next to an arc
  void split() {
    if (face) loops.resize(m.F[sec.faces[0]].loops.size()); std::vector<std::vector<int>> piece; std::vector<int> old = se; se.clear();
    std::vector<std::pair<const Corner *, int>> cut; for (auto &k : kink) if (k.second.curved) { const Xform &q = k.second.Q; auto back = [&](const E3 &d) { return E3(q.r[0][0] * d.x + q.r[1][0] * d.y + q.r[2][0] * d.z, q.r[0][1] * d.x + q.r[1][1] * d.y + q.r[2][1] * d.z, q.r[0][2] * d.x + q.r[1][2] * d.y + q.r[2][2] * d.z); };
      Surf<Expr> s; s.type = ST::Plane; s.o = S[0].p0; s.ez = back(k.second.n1); s.ex = back(k.second.b); s.ey = cross(s.ez, s.ex); cut.push_back({&k.second, m.add_surf(s)}); }
    std::map<int, int> done; for (int e : old) { auto it = done.find(e); if (it != done.end()) { piece.push_back(piece[it->second]); continue; } done[e] = (int)piece.size(); std::vector<std::pair<double, int>> at;
      for (auto &c : cut) { Num q = num(c.first->Q); V3 p = val(c.first->p), n = val(c.first->n1); auto u = [&](double f) { return dot(q(m.epoint(e, f)) - p, n); }; const int M = 64; const double z = 1e-9 * size; double f0 = 0, u0 = u(0);
        for (int i = 1; i <= M; i++) { double f1 = double(i) / M, u1 = u(f1); if (std::fabs(u1) <= z) { if (i == M) break; f1 += 0.37 / M; u1 = u(f1); } if (std::fabs(u0) > z && u0 * u1 < 0) { double a = f0, b = f1; for (int it = 0; it < 60; it++) { double h = 0.5 * (a + b); (u(h) * u0 > 0 ? a : b) = h; } bool dup = false; for (auto &y : at) dup |= std::fabs(y.first - a) < 1e-7; if (!dup) at.push_back({a, c.second}); } f0 = f1; u0 = u1; } }
      std::sort(at.begin(), at.end()); const Edge E = m.E[e]; int v0 = E.v0; double f0 = 0; piece.emplace_back(); at.push_back({1, -1});
      for (auto &c : at) { int v1 = E.v1; if (c.second >= 0) { Vertex w; w.x = m.epoint(e, c.first); if (E.curve >= 0) w.curves = {E.curve}; else w.surfs = {E.s1, E.s2}; w.surfs.push_back(c.second); m.V.push_back(w); v1 = (int)m.V.size() - 1; }
        if (at.size() == 1) piece.back().push_back((int)se.size()), se.push_back(e);
        else { int g; if (E.curve >= 0) g = m.add_edge(E.curve, v0, v1, E.t0 + (E.t1 - E.t0) * f0, E.t0 + (E.t1 - E.t0) * c.first); else { std::vector<V3> p; for (int i = 0; i <= 8; i++) p.push_back(i == 0 ? m.V[v0].x : i == 8 ? m.V[v1].x : m.epoint(e, f0 + (c.first - f0) * i / 8)); g = m.add_isect(E.s1, E.s2, v0, v1, p); } m.E[g].tags = E.tags; piece.back().push_back((int)se.size()); se.push_back(g); }
        v0 = v1; f0 = c.first; } }
    if (face) { size_t i = 0, l = 0; for (auto &q : m.F[sec.faces[0]].loops) { for (auto &h : q) { auto z = piece[i++]; if (h.rev) std::reverse(z.begin(), z.end()); for (int k : z) loops[l].push_back({k, h.rev}); } l++; } }
    std::map<int, int> id; auto get = [&](int v) { auto it = id.find(v); if (it != id.end()) return it->second; sv.push_back(v); return id[v] = (int)sv.size() - 1; }; for (int e : se) { int a = get(m.E[e].v0), b = get(m.E[e].v1); ends.push_back({a, b}); }
    for (auto &k : kink) { Corner &c = k.second; Num q = num(c.Q); for (int v : sv) { double u = dot(q(m.V[v].x) - val(c.p), val(c.n1)); c.u.push_back(c.curved && std::fabs(u) <= 1e-9 * size ? 0 : u); E3 y; if (!c.point(m.vexpr(v), y)) throw std::invalid_argument("an arc next to a kink of the sweep path is too tight for the mitre of this section"); c.v.push_back(m.add_vertex(y)); } } }
  bool inner(const Corner &c, int i) const { return c.u[ends[i][0]] > 0 || c.u[ends[i][1]] > 0; }
  bool flat(const Corner &c, int i) const { return c.curved && c.u[ends[i][0]] == 0 && c.u[ends[i][1]] == 0; }

  // the section placed by q; next to a corner the vertices at distance 0 and the edges between them are those of the mitre
  Level level(const Xform &q, const Corner *c = nullptr) {
    Body o; o.edges = se; const Body t = mk_transform(m, o, q); Level r; r.v.assign(sv.size(), -1);
    for (size_t i = 0; i < se.size(); i++) { Edge e = m.E[t.edges[i]]; bool ch = false; int k = 0; for (int *v : {&e.v0, &e.v1}) { int w = ends[i][k++]; if (c && c->u[w] == 0) { *v = c->v[w]; ch = true; } r.v[w] = *v; } if (c && flat(*c, (int)i)) r.e.push_back(c->ed[i]); else if (ch) { m.E.push_back(e); r.e.push_back((int)m.E.size() - 1); } else r.e.push_back(t.edges[i]); }
    return r; }
  Sides sides(const Body &b, const std::vector<int> &from) {                          // from: the edges that were swept; add_face may have reversed the loops
    Sides r; r.l.assign(sv.size(), {-1, 0, 0}); if (b.faces.size() != se.size()) throw std::runtime_error("sweep: unexpected faces");
    for (size_t i = 0; i < se.size(); i++) { const Face &f = m.F[b.faces[i]]; r.s.push_back(f.surf); for (int k : {0, 1}) { int v = k ? m.E[from[i]].v1 : m.E[from[i]].v0; for (auto &h : f.loops[0]) if (h.e != from[i] && m.E[h.e].v0 == v) r.l[ends[i][k]] = {m.E[h.e].curve, m.E[h.e].t0, m.E[h.e].t1}; } }
    for (auto &l : r.l) if (l.c < 0) throw std::runtime_error("sweep: lost the path of a section vertex"); return r; }
  Sides prism(const Xform &q, const E3 &d) { Body o; o.edges = se; Body w; w.edges = mk_transform(m, o, q).edges; return sides(mk_extrude(m, w, d), w.edges); }

  void mitre_edges(Corner &c, const Sides &in, const Sides &out) {                   // in, out: surfaces of the part before the corner for the inner and the outer side
    Surf<Expr> pl; pl.type = ST::Plane; pl.o = c.p; pl.ex = c.a; pl.ey = c.b; pl.ez = c.n; int s0 = m.add_surf(pl), s1 = -1; if (c.curved) { std::vector<E3> cp; for (auto &q : c.cp) cp.push_back(q - c.b * Expr(c.W)); s1 = m.F[mk_extrude(m, mk_bspline(m, cp, 5, c.K, {}), c.b * Expr(2 * c.W)).faces[0]].surf; }
    for (size_t i = 0; i < se.size(); i++) { int a = c.v[ends[i][0]], b = c.v[ends[i][1]]; const Edge e = m.E[se[i]]; bool line = e.curve >= 0 && m.curves[e.curve].type == CT::Line, up = inner(c, (int)i); if (line && (!c.curved || !up || std::fabs(c.u[ends[i][0]] - c.u[ends[i][1]]) < 1e-12 * size)) { c.ed.push_back(m.add_line(a, b)); continue; }
      int n = std::max(c.curved ? 8 : 4, (int)e.pf.size() - 1); std::vector<V3> p{m.V[a].x}; for (int k = 1; k < n; k++) { V3 x = m.epoint(se[i], double(k) / n); E3 y; if (!c.point(cvec(x), y)) throw std::runtime_error("sweep: mitre point"); p.push_back(val(y)); } p.push_back(m.V[b].x); c.ed.push_back(m.add_isect(up ? in.s[i] : out.s[i], c.curved && up ? s1 : s0, a, b, p)); } }

  // one end of the swept faces: edges and vertices per section edge and vertex
  struct End { std::vector<int> e, v; }; 
  void faces(const Sides &q, const End &a, const End &b, std::vector<int> &all, const Corner *outer = nullptr) {
    std::vector<int> lat(sv.size(), -2); auto L = [&](int v) { if (lat[v] != -2) return lat[v]; int x = a.v[v], y = b.v[v]; if (x == y) return lat[v] = -1; const auto &l = q.l[v]; const Curve<double> &c = m.ev().curve(l.c);
      auto par = [&](int w, double nom) { V3 X = m.V[w].x; if (c.type == CT::Line) return dot(X - c.o, c.ex) / dot(c.ex, c.ex); if (c.type == CT::Ellipse) { V3 d = X - c.o; double t = std::atan2(dot(d, c.ey), dot(d, c.ex)), mid = 0.5 * (l.t0 + l.t1); return t + 2 * PI * std::round((mid - t) / (2 * PI)); } return nom; }; return lat[v] = m.add_edge(l.c, x, y, par(x, l.t0), par(y, l.t1)); };
    for (size_t i = 0; i < se.size(); i++) { if (outer && (inner(*outer, (int)i) || flat(*outer, (int)i))) continue; std::vector<HE> h{{a.e[i], false}}; int p = L(ends[i][1]), r = L(ends[i][0]); if (p >= 0) h.push_back({p, false}); h.push_back({b.e[i], true}); if (r >= 0) h.push_back({r, true}); int f = m.add_face(q.s[i], {h}); m.F[f].tags = {"side"}; all.push_back(f); } }

  // faces that do not touch each other must not cross: a path may come back to itself
  void clash(const std::vector<int> &all) {
    std::vector<std::set<int>> vs; for (int f : all) { vs.emplace_back(); for (auto &l : m.F[f].loops) for (auto &h : l) { vs.back().insert(m.E[h.e].v0); vs.back().insert(m.E[h.e].v1); } }
    auto hit = [](const Facets &A, const Facets &B) { for (auto &t : A.t) for (int k = 0; k < 3; k++) { V3 p = A.x[t[k]], d = A.x[t[(k + 1) % 3]] - p; for (auto &q : B.t) { V3 o = B.x[q[0]], a = B.x[q[1]] - o, b = B.x[q[2]] - o, n = cross(a, b); double z = dot(d, n), nn = dot(n, n); if (std::fabs(z) < 1e-14 * std::sqrt(nn * dot(d, d)) || nn == 0) continue; double s = dot(o - p, n) / z; if (s < 0 || s > 1) continue; V3 x = p + d * s - o; double u = dot(cross(x, b), n) / nn, v = dot(cross(a, x), n) / nn; if (u >= 0 && v >= 0 && u + v <= 1) return true; } } return false; };
    for (size_t i = 0; i < all.size(); i++) for (size_t j = i + 1; j < all.size(); j++) { bool sh = false; for (int v : vs[j]) if (vs[i].count(v)) { sh = true; break; } if (sh) continue; const Facets &A = m.facets(all[i]), &B = m.facets(all[j]); bool far = false; for (int k = 0; k < 3; k++) far |= A.box.lo[k] > B.box.hi[k] || B.box.lo[k] > A.box.hi[k]; if (!far && (hit(A, B) || hit(B, A))) throw std::invalid_argument("the swept body crosses itself: sweep the parts of the path separately and fuse them"); } }

  Body build(bool closed) {
    int n = (int)S.size(); std::vector<int> all; auto corner = [&](int j) -> Corner * { if (!closed && (j == 0 || j == n)) return nullptr; auto it = kink.find(j % n); return it == kink.end() ? nullptr : &it->second; };
    for (int j = 0; j < n; j++) { std::vector<int> r{j}; check(r, corner(j), corner(j + 1)); }
    split(); std::vector<Sides> main(n), exa(n), exb(n); auto isline = [&](int j) { return S[j].kind == Seg::Line; };
    for (int j = 0; j < n; j++) { const Seg &s = S[j]; Corner *A = corner(j), *B = corner(j + 1);
      if (isline(j)) { Xform q = s.q0; E3 d = s.p1 - s.p0; if (A) { q = mul(xf_translate(s.t0 * Expr(-A->ext)), q); d = d + s.t0 * Expr(A->ext); } if (B) d = d + s.t0 * Expr(B->ext); main[j] = prism(q, d); continue; }
      if (s.kind == Seg::Arc) { Body o; o.edges = se; Body w; w.edges = mk_transform(m, o, s.q0).edges; main[j] = sides(mk_revolve(m, w, s.c, s.ax, s.ang, false), w.edges); } else main[j] = loft(s);
      if (A) exa[j] = prism(mul(xf_translate(s.t0 * Expr(-A->ext)), s.q0), s.t0 * Expr(A->ext)); if (B) exb[j] = prism(after(s), s.t1 * Expr(B->ext)); }
    for (auto &k : kink) { int j = (k.first + n - 1) % n; mitre_edges(k.second, main[j], isline(j) ? main[j] : exb[j]); }
    std::vector<End> joint(n + 1); for (int j = 0; j <= n; j++) if (!corner(j)) { if (j == n && closed) { joint[n] = joint[0]; continue; } Level l = level(j < n ? S[j].q0 : after(S[n - 1])); joint[j] = {l.e, l.v}; }
    for (int j = 0; j < n; j++) { const Seg &s = S[j]; End e[2]; for (int k : {0, 1}) { Corner *c = corner(j + k); if (!c) { e[k] = joint[j + k]; continue; } End mi{c->ed, c->v}; if (isline(j)) { e[k] = mi; continue; }
        Level l = level(k ? after(s) : s.q0, c); End x; for (size_t i = 0; i < se.size(); i++) x.e.push_back(c->curved && inner(*c, (int)i) ? c->ed[i] : l.e[i]); for (size_t v = 0; v < sv.size(); v++) x.v.push_back(c->u[v] >= 0 ? c->v[v] : l.v[v]); e[k] = x; End lv{l.e, l.v}; if (k) faces(exb[j], lv, mi, all, c); else faces(exa[j], mi, lv, all, c); }
      faces(main[j], e[0], e[1], all); }
    clash(all); Body r; if (!face) { r.faces = all; return r; }
    if (!closed) for (int k : {0, 1}) { Body o; o.faces = sec.faces; int f0 = k ? mk_transform(m, o, after(S[n - 1])).faces[0] : sec.faces[0]; std::vector<std::vector<HE>> L; for (auto &l : loops) { L.emplace_back(); for (auto &h : l) L.back().push_back({joint[k ? n : 0].e[h.e], h.rev}); } int f = m.add_face(m.F[f0].surf, L); m.F[f].tags = {k ? "end" : "start"}; all.push_back(f); }
    return mk_solid(m, all); }

  Body run(const Body &pathb) {
    bool closed; section(); path(pathb, closed); if (S.size() == 1 && S[0].kind == Seg::Line) return mk_extrude(m, sec, S[0].p1 - S[0].p0);
    if (closed && S.size() < 2) throw std::invalid_argument("a closed sweep path needs at least two edges"); frames(closed); verify(); return build(closed); }
};
}  // namespace
Body mk_sweep(Model &m, const Body &sec, const Body &path) { Sweeper s(m, sec); return s.run(path); }
}  // namespace sc
