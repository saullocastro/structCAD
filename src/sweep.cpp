// Sweep of a planar section or a wire along a path. Lines are extruded and circular arcs revolved, both exactly; splines are
// lofted through sections in rotation-minimising frames. Smooth joints share their edges; at kinks both parts are extended along
// their tangents, cut by the surface of equal distance from both paths (a plane between lines, a conic cylinder next to an arc)
// and fused: the two trajectories of every section point meet on that surface, so the outlines of both parts agree (mitre). Closed paths are supported if the section returns to its start.
#include "build.hpp"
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
// Corner at p: n mean tangent, a towards the inner side, b normal of the plane of the corner. W, H: size of the cutting box, ext: length of the
// extensions. Inner part of the mitre curve: x(u) = p + points at the distance u from both paths, u = 0..um; empty if it is straight.
struct Corner { E3 p, n, a, b; double tanh, W, H, ext; std::vector<double> K; std::vector<E3> cp; std::vector<V2> g; double slope = 0;
  E3 n1, n2, e, f; Expr C, A; Expr k1, k2; bool curved = false;
  bool at(const Expr &u, E3 &x) const { Expr q = Expr(1.0) - Expr(2.0) * u * dot(e, f), c = u * u * C, D = q * q - Expr(4.0) * A * c; if (q.c <= 0 || D.c <= 1e-6 * q.c * q.c) return false; x = e * u + f * (Expr(2.0) * c / (q + sqrt(D))); return true; }
  double off(double y) const { if (!curved || y <= 0) return 0; for (size_t i = 1; i < g.size(); i++) if (y <= g[i].u) return g[i - 1].v + (g[i].v - g[i - 1].v) * (y - g[i - 1].u) / (g[i].u - g[i - 1].u); return g.back().v + slope * (y - g.back().u); } };

struct Sweeper {
  Model &m; const Body &sec; std::vector<Seg> S; std::vector<int> se; std::vector<V3> pts; double size = 0; bool face = false;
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
          k.ext = 1.05 * (rho * k.tanh + axial) + 0.05 * rho; k.W = 1.1 * (k.ext + axial + rho); k.H = k.W; mitre(k, S[i - 1], S[i % n], Q, tp, t1); kink[i % n] = k; Q = mul(about(mul(reflect(tp + t1), reflect(tp)), k.p, k.p), Q); } }     // smallest rotation from tp to t1
      if (i == n) break;
      Seg &s = S[i]; s.q0 = Q;
      if (s.kind == Seg::Line) Q = mul(xf_translate(s.p1 - s.p0), Q);
      else if (s.kind == Seg::Arc) { V3 c = val(s.c), u = unit(val(s.p0) - c); Num q = num(Q); for (auto &x : pts) if (dot(q(x) - c, u) < 1e-9 * size) throw std::invalid_argument("a bend of the sweep path is too tight for the section: the radius must be larger than the section on the inner side"); Q = mul(xf_rotate(s.c, s.ax, s.ang), Q); }
      else for (s.n = 6;; s.n *= 2) {                          // sections at n + 1 stations per piece, frames also halfway to check the interpolation of degree 5
        Xform z = Q; s.q = {z}; std::vector<double> u, K; std::vector<std::vector<double>> inv; for (int j = 0; j <= s.n; j++) u.push_back(double(j) / s.n); interp_matrix(u, 5, K, inv); double err = 0; const int M = 2 * s.n; E3 p = s.p0, t = s.t0;
        for (auto &c : s.C) { std::vector<Num> g{num(z)}; for (int j = 1; j <= M; j++) { Expr w(double(j) / M); E3 p2 = j == M ? c.cp.back() : c.eval<Expr>(w), t2 = unit(c.d1(w)); Xform h = reflect(p2 - p); z = mul(about(mul(reflect(t2 - h.vec(t)), h), p, p2), z); g.push_back(num(z)); if (j % 2 == 0) s.q.push_back(z);      // double reflection
            V3 a = val(t) + val(t2); for (auto &x : pts) if (dot(g[j](x) - g[j - 1](x), a) <= 0) throw std::invalid_argument("a bend of the sweep path is too tight for the section: sections cross each other"); p = p2; t = t2; }
          Curve<double> y; y.type = CT::Nurbs; y.p = 5; y.k = std::make_shared<std::vector<double>>(K); for (auto &x : pts) { y.cp.clear(); for (auto &r : inv) { V3 v; for (int j = 0; j <= s.n; j++) v += g[2 * j](x) * r[j]; y.cp.push_back(v); } for (int j = 1; j < M; j += 2) err = std::max(err, norm(y.eval<double>(double(j) / M) - g[j](x))); } }
        if (err < 1e-9 * size) { Q = z; break; } if (s.n >= 48) { if (err > 1e-6 * size) throw std::invalid_argument("the sweep path bends too sharply for its spline"); Q = z; break; } } }
    if (closed) { Num q = num(Q); double e = 0; for (auto &x : pts) e = std::max(e, norm(q(x) - x)); if (e > 1e-8 * (rho + axial)) throw std::invalid_argument("the section does not return to its start along this closed path (the path is not planar and twists the section)"); } }

  // fraction of a segment, from its end at the corner, that the mitre takes from the fibre through p + x (negative: extension)
  double used(const Seg &s, bool after, const V3 &p, const V3 &x) {
    V3 t = val(after ? s.t0 : s.t1) * (after ? 1.0 : -1.0); if (s.kind != Seg::Arc) return dot(x, t) / (s.kind == Seg::Line ? norm(val(s.p1) - val(s.p0)) : size); if (dot(x, t) <= 0) return -1e-9 + dot(x, t) / size;
    V3 c = val(s.c), r0 = unit(p - c), r = p + x - c; return std::atan2(dot(r, t), dot(r, r0)) / s.ang.c; }

  void mitre(Corner &k, const Seg &s1, const Seg &s2, const Xform &Q, const E3 &t1, const E3 &t2) {
    const char *msg = "a kink of the sweep path between curved parts needs circular arcs in the plane of the kink, or straight lines on both sides that are at least as long as the mitre"; Num q = num(Q); V3 p = val(k.p); double um = 0; k.n1 = cross(k.b, t1); k.n2 = cross(k.b, t2);
    for (auto &x : pts) um = std::max(um, dot(q(x) - p, val(k.n1)));
    auto kappa = [&](const Seg &s) { if (s.kind == Seg::Line) return Expr(0.0); if (s.kind == Seg::Spline) throw std::invalid_argument(msg); double d = dot(val(s.ax), val(k.b)); if (std::fabs(d) < 1 - 1e-9) throw std::invalid_argument(msg); double sg = d > 0 ? 1 : -1; smooth(s.ax * Expr(sg), k.b, k.p, "planar", "turns the arc out of the plane of the kink"); k.curved = true; return Expr(sg) / norm(k.p - s.c); };
    k.k1 = kappa(s1); k.k2 = kappa(s2); Expr c = dot(k.n1, k.n2), d = Expr(1.0) - c * c, h(0.5); k.e = (k.n1 + k.n2) / (Expr(1.0) + c); k.f = k.n1 * (h * (k.k1 - c * k.k2) / d) + k.n2 * (h * (k.k2 - c * k.k1) / d); k.C = dot(k.e, k.e) - Expr(1.0); k.A = dot(k.f, k.f);
    if (um <= 1e-9 * size) k.curved = false; if (!k.curved) return; const char *tight = "an arc next to a kink of the sweep path is too tight for the mitre of this section"; um *= 1.05; std::vector<E3> x;
    for (int n = 9;; n = 2 * n - 1) { std::vector<double> u; x.clear(); for (int i = 0; i < n; i++) { u.push_back(double(i) / (n - 1)); E3 y; if (!k.at(Expr(um * u.back()), y)) throw std::invalid_argument(tight); x.push_back(y); }
      std::vector<std::vector<double>> inv; interp_matrix(u, 5, k.K, inv); Curve<double> z; z.type = CT::Nurbs; z.p = 5; z.k = std::make_shared<std::vector<double>>(k.K); for (auto &r : inv) { V3 v; for (int j = 0; j < n; j++) v += val(x[j]) * r[j]; z.cp.push_back(v); }
      double err = 0; for (int i = 0; i + 1 < n; i++) { double w = 0.5 * (u[i] + u[i + 1]); E3 y; k.at(Expr(um * w), y); err = std::max(err, norm(z.eval<double>(w) - val(y))); }
      if (err < 1e-11 * size) { for (auto &r : inv) { E3 v(0, 0, 0); for (int j = 0; j < n; j++) if (r[j] != 0) v = v + x[j] * Expr(r[j]); k.cp.push_back(k.p + v); } k.cp.front() = k.p; k.cp.back() = k.p + x.back(); break; }
      if (n > 60) throw std::invalid_argument(tight); }
    V3 a = val(k.a), nn = val(k.n); for (auto &y : x) { V2 v; v.u = dot(val(y), a); v.v = dot(val(y), nn); if (!k.g.empty() && v.u <= k.g.back().u) throw std::invalid_argument(tight); k.g.push_back(v); } size_t l = k.g.size() - 1; k.slope = std::max(-1.0, std::min(1.0, (k.g[l].v - k.g[l - 1].v) / (k.g[l].u - k.g[l - 1].u)));
    k.W = std::max(k.W, 1.1 * k.g[l].u); k.H = k.W * (1 + std::fabs(k.slope)) + std::fabs(k.g[l].v); }

  // every fibre must keep a positive length, and the cutting box must hold only the end of the run next to the corner
  void check(const std::vector<int> &run, const Corner *A, const Corner *B) {
    auto bad = [] { throw std::invalid_argument("a part of the sweep path between two kinks is too short or too curved for the mitre of this section"); };
    for (auto &x : pts) { double c[2] = {0, 0}; for (int e : {0, 1}) { const Corner *k = e ? B : A; if (!k) continue; const Seg &s = S[e ? run.back() : run[0]]; V3 p = val(k->p); Num q = num(e ? after(s) : s.q0); double u = dot(q(x) - p, val(e ? k->n1 : k->n2)); E3 y; if (!k->curved || u <= 0) y = k->e * Expr(u); else if (!k->at(Expr(u), y)) bad(); c[e] = used(s, !e, p, val(y)); if (c[e] > 1 - 1e-9) bad(); } if (run.size() == 1 && c[0] + c[1] > 1 - 1e-9) bad(); }
    if (run.size() == 1 && S[run[0]].kind == Seg::Line) return;
    auto in = [](const Corner &k, int side, const V3 &x) { V3 d = x - val(k.p); double y = dot(d, val(k.a)), h = dot(d, val(k.n)); return side * (h - k.off(y)) > 1e-3 * k.W && side * h < k.H && std::fabs(y) < k.W && std::fabs(dot(d, val(k.b))) < k.W; };
    std::vector<Num> Q; for (int i : run) { const Seg &s = S[i]; const int n = 32; if (s.kind == Seg::Spline) for (auto &q : s.q) Q.push_back(num(q)); else for (int j = 0; j <= n; j++) { double f = double(j) / n; if (s.kind == Seg::Line) { Num q = num(s.q0); q.t = q.t + (val(s.p1) - val(s.p0)) * f; Q.push_back(q); } else Q.push_back(num(mul(xf_rotate(cvec(val(s.c)), cvec(val(s.ax)), Expr(s.ang.c * f)), s.q0))); } }
    for (auto &x : pts) { int k = 0, n = (int)Q.size(); auto a = [&](int i) { return A && in(*A, -1, Q[i](x)); }; auto b = [&](int i) { return B && in(*B, 1, Q[i](x)); }; while (k < n && a(k) && !b(k)) k++; while (k < n && !a(k) && !b(k)) k++; while (k < n && b(k) && !a(k)) k++; if (k < n) bad(); } }

  Body box(const Corner &k, int side) {
    Expr w(k.W); E3 o = k.p - k.b * w, l = o - k.a * w; double h = k.H * side; if (!k.curved) { E3 r = o + k.a * w; return mk_extrude(m, mk_face(m, {mk_polyline(m, {l, r, r + k.n * Expr(h), l + k.n * Expr(h)}, true)}), k.b * Expr(2 * k.W)); }
    // one spline surface with the straight outer part, the curved inner part and its straight continuation: no edge of the box touches the part
    const V2 g = k.g.back(); E3 e = k.cp.back() - k.b * w, r = e + k.a * Expr(k.W * 1.01 - g.u) + k.n * Expr(k.slope * (k.W * 1.01 - g.u)), top = o + k.a * Expr(k.W * 1.01) + k.n * Expr(h); std::vector<E3> cp; std::vector<double> K(6, 0.0);
    for (int i = 0; i < 5; i++) cp.push_back(l + (o - l) * Expr(i / 5.0)); for (int i = 0; i < 5; i++) K.push_back(1.0 / 3); for (auto &q : k.cp) cp.push_back(q - k.b * w); for (double q : k.K) if (q > 0 && q < 1) K.push_back((1 + q) / 3); for (int i = 0; i < 5; i++) K.push_back(2.0 / 3); for (int i = 1; i <= 5; i++) cp.push_back(e + (r - e) * Expr(i / 5.0)); for (int i = 0; i < 6; i++) K.push_back(1.0);
    Body c = mk_bspline(m, cp, 5, K, {}), q = mk_polyline(m, {r, top, l + k.n * Expr(h), l}, false); return mk_extrude(m, mk_face(m, {mk_wire(m, {c, q}, 1e-9 * size)}), k.b * Expr(2 * k.W)); }
  Xform after(const Seg &s) { return s.kind == Seg::Line ? mul(xf_translate(s.p1 - s.p0), s.q0) : s.kind == Seg::Arc ? mul(xf_rotate(s.c, s.ax, s.ang), s.q0) : s.q.back(); }

  void loft(const Seg &s, std::vector<int> &ce, std::vector<int> &all) {
    int np = (int)s.C.size(), n = s.n; std::vector<double> u, K; std::vector<std::vector<double>> inv; for (int j = 0; j <= n; j++) u.push_back(double(j) / n); interp_matrix(u, 5, K, inv);
    std::vector<double> br{0}; for (auto &c : s.C) br.push_back(br.back() + norm(val(c.cp.back()) - val(c.cp.front())) + 1e-3 * size); for (auto &b : br) b /= br.back();
    std::vector<double> kv; for (int j = 0; j < 6; j++) kv.push_back(0); for (int i = 0; i < np; i++) { for (double k : K) if (k > 0 && k < 1) kv.push_back(br[i] + (br[i + 1] - br[i]) * k); for (int j = 0; j < (i + 1 < np ? 5 : 6); j++) kv.push_back(i + 1 < np ? br[i + 1] : 1.0); }
    auto along = [&](const E3 &x) { std::vector<E3> r, y; for (auto &q : s.q) y.push_back(q.pt(x)); for (int i = 0; i < np; i++) for (int k = i ? 1 : 0; k <= n; k++) { if (k == 0 || k == n) { r.push_back(y[i * n + k]); continue; } E3 v(0, 0, 0); for (int j = 0; j <= n; j++) if (std::fabs(inv[k][j]) > 1e-15) v = v + y[i * n + j] * Expr(inv[k][j]); r.push_back(v); } return r; };
    Body o; o.edges = se; const Body end = mk_transform(m, o, s.q.back()); std::map<int, int> lat; auto kp = std::make_shared<std::vector<double>>(kv);
    for (size_t i = 0; i < se.size(); i++) { const Edge e = m.E[se[i]], e0 = m.E[ce[i]], e1 = m.E[end.edges[i]]; auto L = [&](int v, int a, int b) { auto it = lat.find(v); if (it != lat.end()) return it->second; Curve<Expr> c; c.type = CT::Nurbs; c.p = 5; c.k = kp; c.cp = along(m.vexpr(v)); return lat[v] = m.add_edge(m.add_curve(c), a, b, 0, 1); };
      NC c = nurbs_of_edge(m, se[i]); Surf<Expr> f; f.type = ST::Nurbs; f.pu = c.p; f.pv = 5; f.nu = (int)c.cp.size(); f.nv = np * n + 1; f.ku = std::make_shared<std::vector<double>>(c.k); f.kv = kp; for (size_t k = 0; k < c.cp.size(); k++) for (auto &x : along(c.cp[k])) { f.cp.push_back(x); if (!c.w.empty()) f.w.push_back(c.w[k]); }
      int a = L(e.v0, e0.v0, e1.v0), b = L(e.v1, e0.v1, e1.v1), g = m.add_face(m.add_surf(f), {{{ce[i], false}, {b, false}, {end.edges[i], true}, {a, true}}}); m.F[g].tags = {"side"}; all.push_back(g); }
    ce = end.edges; }

  Body part(const std::vector<int> &run, const Corner *A, const Corner *B) {
    check(run, A, B); std::vector<int> all, ce; std::vector<std::vector<HE>> cap; int f0 = -1; Xform Q = S[run[0]].q0; const Seg &first = S[run[0]], &last = S[run.back()]; if (A) Q = mul(xf_translate(first.t0 * Expr(-A->ext)), Q);
    Body w = sec; if (A || run[0] != 0) w = mk_transform(m, sec, Q); if (face) { f0 = w.faces[0]; for (auto &l : m.F[f0].loops) for (auto &h : l) ce.push_back(h.e); } else ce = w.edges; const std::vector<int> cs = ce;
    auto take = [&](const Body &r) { int n = (int)(r.faces.size() / ce.size()); if (r.faces.size() != n * ce.size()) throw std::runtime_error("sweep: unexpected faces"); for (size_t i = 0; i < ce.size(); i++) ce[i] = m.F[r.faces[i * n + n - 1]].loops[0][2].e; all.insert(all.end(), r.faces.begin(), r.faces.end()); };
    auto extrude = [&](const E3 &d) { Body b; b.edges = ce; Body r = mk_extrude(m, b, d); take(r); };
    if (A && first.kind != Seg::Line) extrude(first.t0 * Expr(A->ext));
    for (size_t j = 0; j < run.size(); j++) { const Seg &s = S[run[j]];
      if (s.kind == Seg::Line) { E3 d = s.p1 - s.p0; if (j == 0 && A) d = d + s.t0 * Expr(A->ext); if (j + 1 == run.size() && B) d = d + s.t0 * Expr(B->ext); extrude(d); }
      else if (s.kind == Seg::Arc) { Body b; b.edges = ce; take(mk_revolve(m, b, s.c, s.ax, s.ang, false)); }
      else loft(s, ce, all); }
    if (B && last.kind != Seg::Line) extrude(last.t1 * Expr(B->ext));
    Body r; if (!face) r.faces = all; else { Body o; o.faces = sec.faces; Xform z = after(last); if (B) z = mul(xf_translate(last.t1 * Expr(B->ext)), z); int f1 = mk_transform(m, o, z).faces[0];
      for (int e : {0, 1}) { const auto &c = e ? ce : cs; auto L = m.F[f0].loops; size_t i = 0; for (auto &l : L) for (auto &h : l) h.e = c[i++]; int f = m.add_face(m.F[e ? f1 : f0].surf, L); m.F[f].tags = {e ? "end" : "start"}; all.push_back(f); } r = mk_solid(m, all); }
    if (A) r = mk_boolean(m, r, box(*A, -1), BoolOp::Cut); if (B) r = mk_boolean(m, r, box(*B, 1), BoolOp::Cut);
    if (face && r.solids.size() != 1) throw std::runtime_error("sweep: the mitre cut the part into pieces"); return r; }

  Body run(const Body &pathb) {
    bool closed; section(); path(pathb, closed); if (S.size() == 1 && S[0].kind == Seg::Line) return mk_extrude(m, sec, S[0].p1 - S[0].p0);
    frames(closed); verify(); int n = (int)S.size(), st = 0; if (closed && !kink.empty()) st = kink.begin()->first; std::vector<std::vector<int>> R; for (int i = 0; i < n; i++) { int j = (st + i) % n; if (R.empty() || kink.count(j)) R.emplace_back(); R.back().push_back(j); }
    if (closed && R.size() == 1) { if (n < 2) throw std::invalid_argument("a closed sweep path needs at least two edges"); R.push_back(std::vector<int>(R[0].begin() + (n + 1) / 2, R[0].end())); R[0].resize((n + 1) / 2); }     // two halves
    auto cor = [&](int j) -> const Corner * { auto it = kink.find(j % n); return it == kink.end() || (!closed && j % n == 0) ? nullptr : &it->second; };
    Body r; for (size_t i = 0; i < R.size(); i++) { Body p = part(R[i], cor(R[i][0]), closed || i + 1 < R.size() ? cor(R[i].back() + 1) : nullptr); r = i ? mk_boolean(m, r, p, BoolOp::Fuse) : p; } return r; }
};
}  // namespace
Body mk_sweep(Model &m, const Body &sec, const Body &path) { Sweeper s(m, sec); return s.run(path); }
}  // namespace sc
