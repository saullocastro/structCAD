// Faces for isogeometric analysis (see docs/DESIGN.md, "Spline faces").
//   patch       the surface over the box of the outline as one rational spline whose control points carry the derivatives
//   outline     the edges in the chart of the patch, as short polynomial arcs with the velocity of the outline for every parameter
//   rule        elements between given knot lines: outside, inside or cut; points with positive weights on the cut ones
//   edge_rule   points along an edge, divided where it crosses the knot lines of any of its faces
#include "spline_face.hpp"
#include <functional>
#include <map>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "build.hpp"
namespace sc {
namespace {
constexpr int M = Arc::M;
struct Nodes { double x[M], C[M][M];                           // Chebyshev points of the first kind (never the ends: a pole has no place in the chart) and coefficients = C * values
  Nodes() { for (int j = 0; j < M; j++) { const double a = PI * (j + 0.5) / M; x[j] = -std::cos(a); for (int k = 0; k < M; k++) C[k][j] = (k ? 2.0 : 1.0) / M * std::cos(k * (PI - a)); } } };
const Nodes &nodes() { static const Nodes n; return n; }
double at2(const V2 &q, int d) { return d ? q.v : q.u; }
double &at2(V2 &q, int d) { return d ? q.v : q.u; }
std::vector<std::unique_ptr<Eval<D8>>> passes(const Model &m) {      // evaluations with derivatives, NP parameters at a time
  std::vector<std::unique_ptr<Eval<D8>>> r; const auto p = m.pvals(); for (size_t c = 0; c < p.size(); c += NP) { std::vector<D8> v(p.begin(), p.end()); for (size_t k = c; k < std::min(p.size(), c + NP); k++) v[k].d[k - c] = 1; r.emplace_back(new Eval<D8>(m, v, &m.ev())); } return r; }

// ---------------------------------------------------------------- construction of the patch
template <class P> struct Conic { std::vector<std::array<P, 3>> h; std::vector<double> k; int p; };      // homogeneous points (cos, sin, 1) of an arc of the unit circle
// up to 120 degrees one quadratic piece, up to 200 one cubic piece (smooth inside, positive weights), then equal quadratic pieces
struct Turn { int p, n; explicit Turn(double a = 0) { a = std::fabs(a); p = a > 2 * PI / 3 + 1e-9 && a < 10 * PI / 9 ? 3 : 2; n = p == 3 ? 1 : std::max(1, (int)std::ceil(a / (2 * PI / 3) - 1e-9)); } };
std::vector<double> knots_of(int p, int n) { std::vector<double> k(p + 1, 0.0); for (int i = 1; i < n; i++) for (int j = 0; j < p; j++) k.push_back(double(i) / n); k.insert(k.end(), p + 1, 1.0); return k; }
template <class P> Conic<P> conic(const P &a, const P &b, Turn t) {
  Conic<P> r; r.p = t.p; r.k = knots_of(t.p, t.n); const P h = (b - a) * P(0.5 / t.n), w = cos(h); for (int i = 0; i <= 2 * t.n; i++) { const P q = a + h * P((double)i); r.h.push_back({cos(q), sin(q), i % 2 ? w : P(1.0)}); }
  if (t.p == 3) { auto mix = [&](int i, int j) { std::array<P, 3> z; for (int c = 0; c < 3; c++) z[c] = (r.h[i][c] + r.h[j][c] * P(2.0)) * P(1 / 3.0); return z; }; r.h = {r.h[0], mix(0, 1), mix(2, 1), r.h[2]}; }
  return r; }
template <class P> struct Net { int nu, nv; std::vector<Vec3<P>> x; std::vector<P> w; Net(int a, int b) : nu(a), nv(b), x(a * b), w(a * b, P(1.0)) {} };      // homogeneous
template <class P> Surf<P> patch(const Net<P> &n, int pu, int pv, std::vector<double> ku, std::vector<double> kv) {
  Surf<P> s; s.type = ST::Nurbs; s.pu = pu; s.pv = pv; s.nu = n.nu; s.nv = n.nv; s.ku = std::make_shared<std::vector<double>>(std::move(ku)); s.kv = std::make_shared<std::vector<double>>(std::move(kv)); bool rational = false; for (auto &w : n.w) { rational |= val(w) != 1; if constexpr (!std::is_same<P, double>::value) for (double d : w.d) rational |= d != 0; }
  for (size_t i = 0; i < n.x.size(); i++) s.cp.push_back(n.x[i] / n.w[i]); if (rational) s.w = n.w; return s; }
template <class P> Surf<P> transposed(const Surf<P> &s) { Surf<P> r = s; r.grid.reset(); r.bez.reset(); std::swap(r.pu, r.pv); std::swap(r.nu, r.nv); std::swap(r.ku, r.kv); for (int i = 0; i < s.nu; i++) for (int j = 0; j < s.nv; j++) { r.cp[j * s.nu + i] = s.cp[i * s.nv + j]; if (!s.w.empty()) r.w[j * s.nu + i] = s.w[i * s.nv + j]; } return r; }

template <class P> struct Axis { Vec3<P> o, x, y, z; };
struct Extreme { int e = -1; double f = 0, a = 0; V2 g; bool fixed = false; };      // where the outline reaches the end of the box: edge, fraction, coordinate a (before its turn k), or a constant
// Coordinates in which the box is taken: chart of the surface, lengths along and across a straight edge of a plane face, or angle and height (slant length, latitude, tube angle) about an axis.
struct Frame { enum { Chart, Flat, Turned } kind = Chart; int axis = -1; bool sphere = false, apex = false, torus = false; };      // axis: edge that gives the axes, a circle on a sphere or a line in a plane
template <class P> Axis<P> axis_of(const Frame &F, const Surf<P> &S, Eval<P> &E) {
  if (F.kind == Frame::Flat) { const Vec3<P> A = E.vertex(E.m.E[F.axis].v0), x = unit(E.vertex(E.m.E[F.axis].v1) - A), z = unit(cross(S.ex, S.ey)); return {A, x, cross(z, x), z}; }
  if (F.axis < 0) return {S.o, S.ex, S.ey, S.ez}; const Vec3<P> A = E.edge(F.axis, 0), C = E.edge(F.axis, 0.5), B = E.edge(F.axis, 1); const Vec3<P> z = unit(cross(C - A, B - C)), r = A - S.o, x = unit(r - z * dot(r, z)); return {S.o, x, cross(z, x), z}; }
template <class P> void place(const Frame &F, const Axis<P> &A, const Surf<P> &S, const Surf<double> &S0, const Vec3<P> &X, const V2 *g, P &a, P &b) {
  if (F.kind == Frame::Chart) { Proj<P>::uv(S, S0, X, g, a, b); return; }
  if (F.kind == Frame::Flat) { a = dot(X - A.o, A.x); b = dot(X - A.o, A.y); return; }
  const Vec3<P> r = X - A.o; const P x = dot(r, A.x), y = dot(r, A.y), z = dot(r, A.z), h = sqrt(x * x + y * y); a = atan2(y, x); b = F.sphere ? atan2(z, h) : F.torus ? atan2(z, h - S.a) : F.apex ? h * sin(S.a) + z * cos(S.a) : z;
  if (g) { a = a + P(2 * PI * std::round((g->u - val(a)) / (2 * PI))); if (F.torus) b = b + P(2 * PI * std::round((g->v - val(b)) / (2 * PI))); } }
struct Range { Extreme end[2][2]; bool ok = true; double lo(int d) const { return end[d][0].a; } double hi(int d) const { return end[d][1].a; } };

// Box of the outline: extremes of both coordinates, found on the points of the edges and refined between them.
Range range_of(const Model &m, int f, const Frame &F) {
  Eval<double> &E = m.ev(); const int si = m.F[f].surf; const Surf<double> &S = E.surf(si); const Axis<double> A = F.kind != Frame::Chart ? axis_of<double>(F, S, E) : Axis<double>(); Range R; double L = 0; for (auto &l : m.F[f].loops) for (auto &h : l) L = std::max(L, m.E[h.e].len);
  struct Pt { int e; double f; V2 q; bool axis; }; std::vector<Pt> all; double lo = 1e300, hi = -1e300;
  auto on_axis = [&](const V3 &X) { if (F.kind != Frame::Turned) return false; const V3 r = X - A.o; return norm(r - A.z * dot(r, A.z)) < 1e-9 * L; };
  for (auto &l : m.F[f].loops) { std::vector<std::vector<Pt>> chain(1); size_t start = 0;
    // points along the loop, cut where it passes the axis: the angle is continuous only between such places
    std::vector<Pt> q; for (auto &h : l) { const Edge &e = m.E[h.e]; if (F.kind == Frame::Chart) { const auto uv = m.epoly_uv(si, h.e, h.rev); const int n = (int)uv.size(); for (int k = 0; k < n; k++) { const int j = h.rev ? n - 1 - k : k; q.push_back({h.e, n == 2 ? double(j) : e.pf[j], uv[k], false}); } continue; }
      const int n = (int)e.poly.size(); for (int k = 0; k < n; k++) { const int j = h.rev ? n - 1 - k : k; const V3 X = E.edge(h.e, e.pf[j]); double a, b; place(F, A, S, S, X, nullptr, a, b); q.push_back({h.e, e.pf[j], {a, b}, on_axis(X)}); } }
    if (F.kind != Frame::Turned) { all.insert(all.end(), q.begin(), q.end()); continue; }
    while (start < q.size() && !q[start].axis) start++; if (start == q.size()) start = 0;
    const V2 *last = nullptr; for (size_t i = 0; i < q.size(); i++) { Pt p = q[(start + i) % q.size()]; if (p.axis) { p.q.v = F.sphere ? (p.q.v > 0 ? PI / 2 : -PI / 2) : 0; all.push_back(p); if (!chain.back().empty()) chain.emplace_back(); last = nullptr; continue; }
      if (last) { p.q.u += 2 * PI * std::round((last->u - p.q.u) / (2 * PI)); if (F.torus) p.q.v += 2 * PI * std::round((last->v - p.q.v) / (2 * PI)); } chain.back().push_back(p); last = &chain.back().back().q; }
    std::stable_sort(chain.begin(), chain.end(), [](const std::vector<Pt> &a, const std::vector<Pt> &b) { auto w = [](const std::vector<Pt> &c) { double x = 1e300, y = -1e300; for (auto &p : c) x = std::min(x, p.q.u), y = std::max(y, p.q.u); return y - x; }; return w(a) > w(b); });
    for (auto &c : chain) { if (c.empty()) continue; double x = 1e300, y = -1e300, x2 = 1e300, y2 = -1e300; for (auto &p : c) x = std::min(x, p.q.u), y = std::max(y, p.q.u), x2 = std::min(x2, p.q.v), y2 = std::max(y2, p.q.v);
      if (y - x > 2 * PI - 1e-6) R.ok = false; double k = 0, k2 = 0; if (lo < hi) { k = 2 * PI * std::round((0.5 * (lo + hi) - 0.5 * (x + y)) / (2 * PI)); if (F.torus) { double l2 = 1e300, h2 = -1e300; for (auto &p : all) if (!p.axis) l2 = std::min(l2, p.q.v), h2 = std::max(h2, p.q.v); k2 = 2 * PI * std::round((0.5 * (l2 + h2) - 0.5 * (x2 + y2)) / (2 * PI)); } }
      for (auto p : c) { p.q.u += k; p.q.v += k2; all.push_back(p); } lo = std::min(lo, x + k); hi = std::max(hi, y + k); } }
  if (F.kind == Frame::Turned && !(hi - lo < 2 * PI - 1e-6)) { R.ok = false; return R; }
  for (int d = 0; d < 2; d++) for (int s = 0; s < 2; s++) { const double sg = s ? 1 : -1; double best = -1e300; size_t at = 0; auto usable = [&](const Pt &p) { return !p.axis || d == 1; };
      for (size_t i = 0; i < all.size(); i++) if (usable(all[i])) best = std::max(best, sg * at2(all[i].q, d)); double w = 0; for (auto &p : all) if (usable(p)) w = std::max(w, best - sg * at2(p.q, d));
      bool found = false; for (int end = 1; end >= 0 && !found; end--) for (size_t i = 0; i < all.size() && !found; i++) if (usable(all[i]) && best - sg * at2(all[i].q, d) <= 1e-10 * w && (!end || all[i].f <= 0 || all[i].f >= 1)) at = i, found = true;      // a vertex if one is as far
      Extreme x; { const Pt &p = all[at]; x.e = p.e; x.f = p.f; x.g = p.q; x.a = at2(p.q, d); x.fixed = p.axis; }
      // between the points a curved edge can reach farther: golden section around every highest point of an edge that is nearly as far
      for (size_t i = 0; i < all.size(); i++) { const Pt &p = all[i]; const double h = sg * at2(p.q, d); if (!usable(p) || p.axis || best - h > 2e-2 * w || m.E[p.e].poly.size() < 3) continue; const Pt *n[2] = {nullptr, nullptr}; for (size_t k : {i - 1, i + 1}) if (k < all.size() && all[k].e == p.e && !all[k].axis) n[all[k].f > p.f] = &all[k];
        const double l = n[0] ? sg * at2(n[0]->q, d) : h, u = n[1] ? sg * at2(n[1]->q, d) : h, z = h - 1e-10 * w; if (l > h || u > h || (l > z && u > z)) continue;
        double a = n[0] ? n[0]->f : p.f, b = n[1] ? n[1]->f : p.f; const double r = 0.6180339887498949; auto val_at = [&](double t, V2 &g) { double u, v; place(F, A, S, S, E.edge(p.e, t), &p.q, u, v); g = {u, v}; return sg * at2(g, d); }; V2 g1, g2; double c = b - r * (b - a), e = a + r * (b - a), fc = val_at(c, g1), fe = val_at(e, g2);
        for (int it = 0; it < 60 && b - a > 1e-9; it++) { if (fc > fe) { b = e; e = c; fe = fc; g2 = g1; c = b - r * (b - a); fc = val_at(c, g1); } else { a = c; c = e; fc = fe; g1 = g2; e = a + r * (b - a); fe = val_at(e, g2); } }
        if (std::max(fc, fe) > sg * x.a + 1e-14 * w) { x.e = p.e; x.fixed = false; x.f = fc > fe ? c : e; x.g = fc > fe ? g1 : g2; x.a = at2(x.g, d); } }
      R.end[d][s] = x; }
  return R; }
template <class P> P bound(const Extreme &x, int d, const Frame &F, const Axis<P> &A, const Surf<P> &S, const Surf<double> &S0, Eval<P> &E) { if (x.fixed || x.e < 0) return P(x.a); P a, b; place(F, A, S, S0, E.edge(x.e, x.f), &x.g, a, b); return d ? b : a; }

// Spline over a part a .. b of its domain, by blossoming. Interior knots are plain numbers, so the ends may only move where there are none in between; then the new domain is 0 .. 1.
struct Part { std::vector<double> K; std::vector<int> span; bool same = false, unit = false; std::vector<char> kind; std::vector<double> t; };      // new knots; span of the old spline for every new point; its arguments: 0 lower end, 1 upper end, 2 the knot t
Part part_of(const std::vector<double> &K, int p, int n, double a, double b, bool unit) {
  Part r; r.unit = unit; const double z = 1e-12 * (K[n] - K[p]); if (std::fabs(a - K[p]) < z && std::fabs(b - K[n]) < z && !unit) { r.same = true; r.K = K; return r; }
  std::vector<double> in; for (int i = p + 1; i < n; i++) if (K[i] > a + z && K[i] < b - z) in.push_back(K[i]); r.K.assign(p + 1, a); r.K.insert(r.K.end(), in.begin(), in.end()); r.K.insert(r.K.end(), p + 1, b);
  for (size_t i = 0; i + p + 1 < r.K.size(); i++) { size_t j = i; while (!(r.K[j + 1] > r.K[j])) j++; r.span.push_back(find_span(K, p, n, 0.5 * (r.K[j] + r.K[j + 1]))); for (int k = 1; k <= p; k++) { const size_t q = i + k; r.kind.push_back(q <= (size_t)p ? 0 : q + p + 1 >= r.K.size() ? 1 : 2); r.t.push_back(r.K[q]); } }
  if (unit) for (auto &x : r.K) x = x == a ? 0 : 1; return r; }
template <class P> Net<P> cut_u(const Net<P> &N, const std::vector<double> &K, int p, const Part &q, const P &a, const P &b) {
  if (q.same) return N; const int n = (int)q.span.size(); Net<P> R(n, N.nv); for (int i = 0; i < n; i++) for (int j = 0; j < N.nv; j++) { const int s = q.span[i]; std::vector<Vec3<P>> d(p + 1); std::vector<P> w(p + 1); for (int k = 0; k <= p; k++) d[k] = N.x[(s - p + k) * N.nv + j], w[k] = N.w[(s - p + k) * N.nv + j];
      for (int r = 1; r <= p; r++) { const int z = i * p + r - 1; const P t = q.kind[z] == 0 ? a : q.kind[z] == 1 ? b : P(q.t[z]); for (int k = p; k >= r; k--) { const double l = K[s - p + k]; const P c = (t - P(l)) * P(1 / (K[k + 1 + s - r] - l)); d[k] = d[k - 1] * (P(1.0) - c) + d[k] * c; w[k] = w[k - 1] * (P(1.0) - c) + w[k] * c; } }
      R.x[i * N.nv + j] = d[p]; R.w[i * N.nv + j] = w[p]; } return R; }
template <class P> Net<P> flip(const Net<P> &N) { Net<P> R(N.nv, N.nu); for (int i = 0; i < N.nu; i++) for (int j = 0; j < N.nv; j++) R.x[j * N.nu + i] = N.x[i * N.nv + j], R.w[j * N.nu + i] = N.w[i * N.nv + j]; return R; }

// Interpolation in a spline space at its Greville points.
struct Space { int p; std::vector<double> K, x; std::vector<std::vector<double>> inv;
  Space(int p_, const std::vector<double> &br, const std::vector<int> &mult) : p(p_) { K.assign(p + 1, br[0]); for (size_t i = 1; i + 1 < br.size(); i++) K.insert(K.end(), mult[i], br[i]); K.insert(K.end(), p + 1, br.back()); const int n = (int)K.size() - p - 1;
    for (int i = 0; i < n; i++) { double s = 0; for (int k = 1; k <= p; k++) s += K[i + k]; x.push_back(i == 0 ? br[0] : i == n - 1 ? br.back() : s / p); }
    std::vector<std::vector<double>> A(n, std::vector<double>(n, 0)); inv.assign(n, std::vector<double>(n, 0)); for (int i = 0; i < n; i++) { inv[i][i] = 1; const int s = find_span(K, p, n, x[i]); double N[16]; basis(K, p, s, x[i], N); for (int k = 0; k <= p; k++) A[i][s - p + k] = N[k]; }
    for (int c = 0; c < n; c++) { int q = c; for (int i = c + 1; i < std::min(n, c + p + 1); i++) if (std::fabs(A[i][c]) > std::fabs(A[q][c])) q = i; std::swap(A[c], A[q]); std::swap(inv[c], inv[q]); const double d = 1 / A[c][c]; for (auto &v : A[c]) v *= d; for (auto &v : inv[c]) v *= d; for (int i = 0; i < n; i++) { const double g = A[i][c]; if (i == c || g == 0) continue; for (int k = c; k < std::min(n, c + 2 * p + 1); k++) A[i][k] -= g * A[c][k]; for (int k = 0; k < n; k++) inv[i][k] -= g * inv[c][k]; } } }
  int n() const { return (int)x.size(); } };
template <class P> std::vector<Vec3<P>> solve(const Space &U, const Space &V, const std::vector<Vec3<P>> &Y) {      // control points from the values at the points
  const int n = U.n(), m = V.n(); std::vector<Vec3<P>> A(n * m), B(n * m); for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) { const double c = U.inv[i][k]; if (c != 0) for (int j = 0; j < m; j++) axpy(A[i * m + j], Y[k * m + j], c); }
  for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) for (int k = 0; k < m; k++) if (V.inv[j][k] != 0) axpy(B[i * m + j], A[i * m + k], V.inv[j][k]); return B; }

struct Plan {
  enum { Quad, Box, Stereo, Turned, Cut, Fit } kind = Box; Frame F; Range R; Turn tu, tv; std::array<std::vector<HE>, 4> q; bool swap = false; Part U, V; std::shared_ptr<Space> fu, fv; const char *name = ""; double err = 0; };
// centre and angle of the arc A, C, B
template <class P> void circle3(const Vec3<P> &A, const Vec3<P> &C, const Vec3<P> &B, Axis<P> &X, P &ang) {
  const Vec3<P> a = C - A, b = B - A, n = cross(a, b); const P d = dot(n, n) * P(2.0); X.o = A + (cross(n, a) * dot(b, b) + cross(b, n) * dot(a, a)) / d; X.z = unit(n); const Vec3<P> r = A - X.o; X.x = r; X.y = cross(X.z, r); const Vec3<P> s = B - X.o; ang = atan2(dot(s, X.y), dot(s, X.x)); if (val(ang) <= 0) ang = ang + P(2 * PI); }
template <class P> Surf<P> build(const Plan &Q, const Model &m, int f, Eval<P> &E) {
  const int si = m.F[f].surf; const Surf<P> &S = E.surf(si); const Surf<double> &S0 = E.b0().surf(si); const P one(1.0), half(0.5); Surf<P> R;
  if (Q.kind == Plan::Quad) {      // ruled between the first and the third side, which may be arcs
    auto end = [&](const HE &h, bool b) { return E.vertex((h.rev != b) ? m.E[h.e].v1 : m.E[h.e].v0); };
    auto line = [&](int k, bool back) { const auto &s = Q.q[k]; const Vec3<P> A = end(s.front(), false), B = end(s.back(), true); std::vector<Vec3<P>> x; std::vector<P> w; if (Q.tu.p == 1) x = {A, B}, w = {one, one};
      else { bool arc = s.size() == 1 && m.E[s[0].e].poly.size() > 2; if (arc) { const Vec3<P> C = E.edge(s[0].e, 0.5); Axis<P> X; P a; circle3(A, C, B, X, a); const auto c = conic<P>(P(0.0), a, Q.tu); for (auto &h : c.h) x.push_back(X.o * h[2] + X.x * h[0] + X.y * h[1]), w.push_back(h[2]); }
        else { const int n = Q.tu.p * Q.tu.n; for (int i = 0; i <= n; i++) x.push_back(A + (B - A) * P(double(i) / n)), w.push_back(one); } } if (back) std::reverse(x.begin(), x.end()), std::reverse(w.begin(), w.end()); return std::make_pair(x, w); };
    const auto a = line(0, false), b = line(2, true); Net<P> N((int)a.first.size(), 2); for (int i = 0; i < N.nu; i++) N.x[2 * i] = a.first[i], N.w[2 * i] = a.second[i], N.x[2 * i + 1] = b.first[i], N.w[2 * i + 1] = b.second[i];
    R = patch(N, Q.tu.p, 1, knots_of(Q.tu.p, Q.tu.n), knots_of(1, 1)); }
  else { const Axis<P> A = Q.F.kind != Frame::Chart ? axis_of(Q.F, S, E) : Axis<P>(); P a[2][2]; for (int d = 0; d < 2; d++) for (int s = 0; s < 2; s++) a[d][s] = bound(Q.R.end[d][s], d, Q.F, A, S, S0, E); const P &u0 = a[0][0], &u1 = a[0][1], &v0 = a[1][0], &v1 = a[1][1];
    if (Q.kind == Plan::Box) { Net<P> N(2, 2); for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) N.x[2 * i + j] = Q.F.kind == Frame::Flat ? A.o + A.x * a[0][i] + A.y * a[1][j] : S.o + S.ex * a[0][i] + S.ey * a[1][j]; R = patch(N, 1, 1, knots_of(1, 1), knots_of(1, 1)); }
    else if (Q.kind == Plan::Stereo) {      // control points are the polar forms of 1, u, v, u² + v² at consecutive knots; a middle knot where the weight of a single piece would be small or negative
      const bool two = val(one + u0 * u1 + v0 * v1) < 0.4; const int n = two ? 4 : 3; const std::vector<double> k = two ? std::vector<double>{0, 0, 0, 0.5, 1, 1, 1} : knots_of(2, 1); Net<P> N(n, n);
      auto polar = [&](int d, int i) { const P a0 = a[d][0], L = a[d][1] - a[d][0], x = a0 + L * P(k[i + 1]), y = a0 + L * P(k[i + 2]); return std::array<P, 2>{(x + y) * half, x * y}; };
      for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { const auto x = polar(0, i), y = polar(1, j); const P q = x[1] + y[1], w = one + q; N.w[n * i + j] = w; N.x[n * i + j] = S.o * w + (S.ex * x[0] + S.ey * y[0]) * (S.a * P(2.0)) + S.ez * (S.a * (one - q)); } R = patch(N, 2, 2, k, k); }
    else if (Q.kind == Plan::Turned) { const auto c = conic(u0, u1, Q.tu); std::vector<std::array<P, 3>> q; std::vector<double> kv = knots_of(1, 1); int pv = 1;      // meridian: distance from the axis, height, weight
      if (Q.F.sphere || Q.F.torus) { const auto d = conic(v0, v1, Q.tv); kv = d.k; pv = d.p; const P r = Q.F.sphere ? S.a : S.b, c0 = Q.F.sphere ? P(0.0) : S.a; for (auto &h : d.h) q.push_back({c0 * h[2] + r * h[0], r * h[1], h[2]}); } else for (const P &v : {v0, v1}) { if (Q.F.apex) q.push_back({v * sin(S.a), v * cos(S.a), one}); else q.push_back({S.a + S.b * v, v, one}); }
      Net<P> N((int)c.h.size(), (int)q.size()); for (int i = 0; i < N.nu; i++) for (int j = 0; j < N.nv; j++) { const P w = c.h[i][2] * q[j][2]; N.w[i * N.nv + j] = w; N.x[i * N.nv + j] = A.o * w + A.x * (q[j][0] * c.h[i][0]) + A.y * (q[j][0] * c.h[i][1]) + A.z * (q[j][1] * c.h[i][2]); } R = patch(N, c.p, pv, c.k, kv); }
    else if (Q.kind == Plan::Cut) { Net<P> N(S.nu, S.nv); for (size_t i = 0; i < S.cp.size(); i++) { if (!S.w.empty()) N.w[i] = S.w[i]; N.x[i] = S.w.empty() ? S.cp[i] : S.cp[i] * S.w[i]; } N = cut_u(N, *S.ku, S.pu, Q.U, u0, u1); N = flip(cut_u(flip(N), *S.kv, S.pv, Q.V, v0, v1)); R = patch(N, S.pu, S.pv, Q.U.K, Q.V.K); }
    else { const Space &U = *Q.fu, &V = *Q.fv; std::vector<Vec3<P>> Y; auto x = [&](int d, double t) { return a[d][0] + (a[d][1] - a[d][0]) * P(t); }; for (double s : U.x) for (double t : V.x) { const P u = x(0, s), v = x(1, t); Y.push_back(S.template nurbs<P>(u, v) + S.normal(u, v) * S.off); }
      Net<P> N(U.n(), V.n()); N.x = solve(U, V, Y); R = patch(N, U.p, V.p, U.K, V.K); } }
  return Q.swap ? transposed(R) : R; }

bool is_line(const Model &m, int e) { const Edge &q = m.E[e]; return q.fit ? q.fit->type == CT::Line : q.curve >= 0 && m.curves[q.curve].type == CT::Line; }
bool is_circle(const Model &m, int e) { const Edge &q = m.E[e]; if (q.fit) return q.fit->type == CT::Ellipse; if (q.curve < 0) return false; const auto &c = m.ev().curve(q.curve); return c.type == CT::Ellipse && std::fabs(c.a - c.b) < 1e-12 * c.a; }
// Four sides of a plane face of which two opposite ones are straight; the others are lines or arcs of circles.
bool quad(const Model &m, int f, Plan &Q) {
  std::vector<HE> l; { std::map<int, int> n; for (auto &q : m.F[f].loops) for (auto &h : q) n[h.e]++; int used = 0; for (auto &q : m.F[f].loops) { std::vector<HE> r; for (auto &h : q) if (n[h.e] == 1) r.push_back(h); if (!r.empty()) l = r, used++; } if (used != 1) return false; }
  auto dir = [&](const HE &h, double t) { return unit(m.etangent(h.e, h.rev ? 1 - t : t)) * (h.rev ? -1.0 : 1.0); }; std::vector<std::vector<HE>> s; std::vector<bool> line; for (auto &h : l) { const bool a = is_line(m, h.e); if (!a && !is_circle(m, h.e)) return false; if (!s.empty() && a && line.back() && norm(cross(dir(s.back().back(), 1), dir(h, 0))) < 1e-9) s.back().push_back(h); else s.push_back({h}), line.push_back(a); }
  if (s.size() == 5 && line[0] && line[4] && norm(cross(dir(s[4].back(), 1), dir(s[0].front(), 0))) < 1e-9) { s[4].insert(s[4].end(), s[0].begin(), s[0].end()); s.erase(s.begin()); line.erase(line.begin()); }
  if (s.size() != 4) return false; const int r = line[1] && line[3] ? 0 : line[0] && line[2] ? 1 : -1; if (r < 0) return false; double turn = 0; Q.tu.p = 1; Q.tu.n = 1;
  for (int k = 0; k < 4; k++) { Q.q[k] = s[(k + r) % 4]; if (!line[(k + r) % 4]) { const HE h = Q.q[k][0]; Axis<double> X; double a; circle3(m.V[m.E[h.e].v0].x, m.epoint(h.e, 0.5), m.V[m.E[h.e].v1].x, X, a); turn = std::max(turn, a); } } if (turn > 0) Q.tu = Turn(turn);
  Q.kind = Plan::Quad; Q.name = "ruled"; const Surf<double> R = build<double>(Q, m, f, m.ev()); const V3 n = m.ev().surf(m.F[f].surf).normal(0, 0); double lo = 1e300, hi = 0; for (int i = 0; i <= 8; i++) for (int j = 0; j <= 8; j++) { V3 x, a, b; R.d1(i / 8., j / 8., x, a, b); const double d = dot(cross(a, b), n); lo = std::min(lo, d); hi = std::max(hi, d); } return lo > 1e-3 * hi; }
double size_of_face(const Model &m, int f) { BBox b; for (auto &l : m.F[f].loops) for (auto &h : l) b.add(m.E[h.e].box); return b.diag(); }
std::string named(const Model &m, int f) { return "face " + std::to_string(f) + " (near " + where(m.E[m.F[f].loops[0][0].e].poly[0]) + ")"; }
}  // namespace

void Arc::basis(double x, int o, double (*T)[M]) {
  T[0][0] = 1; T[0][1] = x; for (int k = 1; k + 1 < M; k++) T[0][k + 1] = 2 * x * T[0][k] - T[0][k - 1]; if (o < 1) return;
  T[1][0] = 0; T[1][1] = 1; for (int k = 1; k + 1 < M; k++) T[1][k + 1] = 2 * T[0][k] + 2 * x * T[1][k] - T[1][k - 1]; if (o < 2) return;
  T[2][0] = T[2][1] = 0; for (int k = 1; k + 1 < M; k++) T[2][k + 1] = 4 * T[1][k] + 2 * x * T[2][k] - T[2][k - 1]; }
const std::vector<std::pair<double, double>> &legendre(int n) {
  static std::map<int, std::vector<std::pair<double, double>>> K; auto &r = K[n]; if (!r.empty()) return r; r.resize(n);
  for (int i = 0; i < n; i++) { double z = std::cos(PI * (i + 0.75) / (n + 0.5)), d = 1; for (int it = 0; it < 100; it++) { double a = 1, b = 0; for (int j = 0; j < n; j++) { const double c = b; b = a; a = ((2 * j + 1) * z * b - j * c) / (j + 1); } d = n * (z * a - b) / (z * z - 1); const double s = a / d; z -= s; if (std::fabs(s) < 1e-16) break; } r[n - 1 - i] = {0.5 * (1 + z), 1 / ((1 - z * z) * d * d)}; }
  return r; }

// ---------------------------------------------------------------- outline
namespace {
using Fun = std::function<void(double, double *)>;           // values of all channels at a fraction of an edge
// Arcs over the pieces between breaks, halved until the last coefficients vanish.
void fit(const std::vector<double> &br, int nv, const Fun &at, const std::vector<double> &tol, std::vector<Arc> &out, int depth = 9) {
  const Nodes &G = nodes(); std::function<void(double, double, int)> go = [&](double a, double b, int left) {
    Arc q; q.nv = nv; q.fa = a; q.fb = b; q.c.assign(nv * M, 0); std::vector<double> y(nv); double Y[8][M]; for (int j = 0; j < M; j++) { at(a + (b - a) * 0.5 * (1 + G.x[j]), y.data()); for (int c = 0; c < nv; c++) Y[c][j] = y[c]; }
    bool ok = true; q.straight = true; for (int c = 0; c < nv; c++) { for (int k = 0; k < M; k++) for (int j = 0; j < M; j++) q.c[c * M + k] += G.C[k][j] * Y[c][j]; double t = 0, z = 0; for (int k = M - 3; k < M; k++) t = std::max(t, std::fabs(q.c[c * M + k])); for (int k = 2; k < M; k++) z += std::fabs(q.c[c * M + k]); ok = ok && t < tol[c]; if (z > tol[c]) q.straight = false; }
    if (!ok && left > 0) { go(a, 0.5 * (a + b), left - 1); go(0.5 * (a + b), b, left - 1); return; }
    if (q.straight) for (int c = 0; c < nv; c++) for (int k = 2; k < M; k++) q.c[c * M + k] = 0; out.push_back(std::move(q)); };
  for (size_t i = 0; i + 1 < br.size(); i++) go(br[i], br[i + 1], depth); }
void mirror(Arc &q) { std::swap(q.fa, q.fb); for (size_t c = 0; c < q.c.size(); c++) if (c % M % 2) q.c[c] = -q.c[c]; }
// Places of an edge in the chart of a spline surface, every one found from its neighbour.
struct Track { const Surf<double> &S; const SplineFace::Fitted *base; Eval<double> &E; int e; std::map<double, V2> known;
  V2 foot(double f, const V2 *g) const { if (!base) return project(S, E.edge(e, f), g); const Surf<double> &B = E.surf(base->si); if (!g) return base->from(project(B, E.edge(e, f))); const V2 h = base->to(*g); return base->from(project(B, E.edge(e, f), &h)); }
  Track(const Surf<double> &S_, const Model &m, int e_, const SplineFace::Fitted *b = nullptr) : S(S_), base(b), E(m.ev()), e(e_) { known[0.5] = foot(0.5, nullptr); const auto &pf = m.E[e].pf; std::vector<double> t{1e-9, 1e-5, 1e-3, 1 - 1e-3, 1 - 1e-5, 1 - 1e-9}; for (int i = 1; i < 16; i++) t.push_back(i / 16.); if (pf.size() > 3) t.insert(t.end(), pf.begin() + 1, pf.end() - 1); std::sort(t.begin(), t.end()); const size_t c = std::lower_bound(t.begin(), t.end(), 0.5) - t.begin(); for (size_t i = c; i < t.size(); i++) (*this)(t[i]); for (size_t i = c; i-- > 0;) (*this)(t[i]); }
  V2 operator()(double f) { auto i = known.lower_bound(f); if (i != known.end() && i->first == f) return i->second; if (i == known.end() || (i != known.begin() && f - std::prev(i)->first < i->first - f)) --i; const V2 g = i->second; return known[f] = foot(f, &g); } };
void knots_met(Track &T, std::vector<double> &br) {            // fractions where the edge meets inner knot lines
  const Surf<double> &S = T.S; std::vector<std::pair<double, V2>> q(T.known.begin(), T.known.end()); for (int d = 0; d < 2; d++) { const auto kn = rough(d ? *S.kv : *S.ku, d ? S.pv : S.pu, 99); const double z = 1e-12 * (kn.back() - kn[0]);
    for (size_t j = 1; j + 1 < kn.size(); j++) for (size_t i = 0; i + 1 < q.size(); i++) { double a = q[i].first, b = q[i + 1].first, fa = at2(q[i].second, d) - kn[j], fb = at2(q[i + 1].second, d) - kn[j]; if (std::fabs(fa) < z && std::fabs(fb) < z) continue; if (std::fabs(fa) < z) { br.push_back(a); continue; } if (std::fabs(fb) < z || (fa > 0) == (fb > 0)) continue; int side = 0;
        for (int it = 0; it < 60 && b - a > 1e-13; it++) { double t = (a * fb - b * fa) / (fb - fa); if (!(t > a && t < b)) t = 0.5 * (a + b); const double y = at2(T(t), d) - kn[j]; if (std::fabs(y) < 0.01 * z) { a = b = t; break; } if ((y > 0) == (fa > 0)) { a = t; fa = y; if (side == 1) fb *= 0.5; side = 1; } else { b = t; fb = y; if (side == 2) fa *= 0.5; side = 2; } } br.push_back(0.5 * (a + b)); } } }
std::vector<double> tidy(std::vector<double> b) { std::sort(b.begin(), b.end()); std::vector<double> r{0}; for (double x : b) if (x > r.back() + 1e-9 && x < 1 - 1e-9) r.push_back(x); r.push_back(1); return r; }
// fractions where the map from the fraction to the point is not smooth
std::vector<double> breaks(const Model &m, int e) {
  const Edge &q = m.E[e]; std::vector<double> r; if (q.fit) return {0, 1}; if (q.curve >= 0) { const auto &c = m.curves[q.curve]; if (c.type == CT::Nurbs) for (double k : rough(*c.k, c.p, 99)) r.push_back((k - q.t0) / (q.t1 - q.t0)); return tidy(r); }
  if (q.pf.size() > 2) r.assign(q.pf.begin() + 1, q.pf.end() - 1); for (int s : {q.s1, q.s2}) if (m.ev().surf(s).type == ST::Nurbs) { Track T(m.ev().surf(s), m, e); knots_met(T, r); } return tidy(r); }

// Roots of coordinate d of an arc minus g for x in a .. b, without places where it only touches.
void roots(const Arc &q, int d, double g, double a, double b, std::vector<double> &out, int depth = 0) {
  const Nodes &G = nodes(); double C[M]; double T[1][M]; const double *c = &q.c[d * M]; if (a == -1 && b == 1) std::copy(c, c + M, C); else { double y[M]; for (int j = 0; j < M; j++) { Arc::basis(a + (b - a) * 0.5 * (1 + G.x[j]), 0, T); y[j] = q.get(d, T[0]); } for (int k = 0; k < M; k++) { C[k] = 0; for (int j = 0; j < M; j++) C[k] += G.C[k][j] * y[j]; } }
  C[0] -= g; double s = 0, s2 = 0; for (int k = 1; k < M; k++) { s += std::fabs(C[k]); if (k > 1) s2 += k * k * std::fabs(C[k]); } if (std::fabs(C[0]) > s || std::fabs(C[0]) + s < 1e-14 * (std::fabs(g) + std::fabs(c[0]) + std::fabs(c[1]))) return; auto F = [&](double x) { double r = 0; Arc::basis(x, 0, T); for (int k = M; k-- > 0;) r += C[k] * T[0][k]; return r; };
  if (s2 < std::fabs(C[1]) || depth > 40) { double lo = -1, hi = 1, fl = F(-1), fh = F(1); if (fl == 0 || (fl > 0) != (fh > 0)) { double x = fl == 0 ? -1 : fh == 0 ? 1 : lo - fl * (hi - lo) / (fh - fl); for (int it = 0; it < 60 && fl != 0 && fh != 0; it++) { double D[2][M]; Arc::basis(x, 1, D); double y = 0, dy = 0; for (int k = M; k-- > 0;) y += C[k] * D[0][k], dy += C[k] * D[1][k]; if (y == 0) break; if ((y > 0) == (fl > 0)) lo = x; else hi = x; double n = x - y / dy; if (!(n > lo && n < hi)) n = 0.5 * (lo + hi); const bool stop = std::fabs(n - x) < 2e-16; x = n; if (stop) break; } out.push_back(a + (b - a) * 0.5 * (1 + x)); } return; }
  const double c2 = 0.5 * (a + b) + 0.0137 * (b - a); roots(q, d, g, a, c2, out, depth + 1); roots(q, d, g, c2, b, out, depth + 1); }
}  // namespace

// Arcs of all edges in the chart of S; true if the edges are the sides of the patch.
bool SplineFace::outline(double size) {
  uses.clear(); arcs.clear(); loops.clear(); side.clear(); const double L[2] = {hi(0) - lo(0), hi(1) - lo(1)}; const auto &FL = m.F[f].loops;
  for (size_t l = 0; l < FL.size(); l++) for (auto &h : FL[l]) { Track T(S, m, h.e, base.si < 0 ? nullptr : &base); std::vector<double> br = breaks(m, h.e); knots_met(T, br); br = tidy(br);
      // an edge along a side is that side: rounding, or the tolerance of an imported file, must not make it wander
      double on[2] = {NAN, NAN}; for (int k = 0; k < 4; k++) { const double g = k % 2 ? hi(k / 2) : lo(k / 2); bool all = true; for (auto &q : T.known) all = all && std::fabs(at2(q.second, k / 2) - g) < 1e-8 * L[k / 2]; if (all) on[k / 2] = g; } Use u{h.e, h.rev, (int)l, false, (int)arcs.size(), 0}; std::vector<Arc> a;
    fit(br, 2, [&](double t, double *y) { const V2 q = T(t); y[0] = std::isnan(on[0]) ? q.u : on[0]; y[1] = std::isnan(on[1]) ? q.v : on[1]; }, {1e-13 * L[0], 1e-13 * L[1]}, a); if (h.rev) { std::reverse(a.begin(), a.end()); for (auto &q : a) mirror(q); } for (auto &q : a) q.he = (int)uses.size(); u.count = (int)a.size(); arcs.insert(arcs.end(), a.begin(), a.end()); uses.push_back(u); }
  auto mid = [&](const Use &u) { for (int k = u.first; k < u.first + u.count; k++) { const Arc &q = arcs[k]; if ((0.5 - q.fa) * (0.5 - q.fb) <= 0) return q.uv(q.x_of(0.5)); } return arcs[u.first].uv(0); };
  for (size_t i = 0; i < uses.size(); i++) for (size_t j = 0; j < i; j++) if (uses[i].e == uses[j].e) { const V2 a = mid(uses[i]), b = mid(uses[j]); if (std::fabs(a.u - b.u) < 1e-7 * L[0] && std::fabs(a.v - b.v) < 1e-7 * L[1]) uses[i].slit = uses[j].slit = true; }
  const size_t n = uses.size(); size_t i = 0; bool all = true; for (size_t l = 0; l < FL.size(); l++) { std::vector<int> q; for (; i < n && uses[i].loop == (int)l; i++) if (!uses[i].slit) for (int k = 0; k < uses[i].count; k++) q.push_back(uses[i].first + k); if (q.empty()) continue;
    std::vector<int> r; for (size_t k = 0; k < q.size(); k++) { r.push_back(q[k]); const V2 a = arcs[q[k]].uv(1), b = arcs[q[(k + 1) % q.size()]].uv(-1); if (std::fabs(a.u - b.u) < 1e-9 * L[0] && std::fabs(a.v - b.v) < 1e-9 * L[1]) continue;      // the side of a pole closes the outline, or a small gap of an imported file
        const V3 A = S.eval<double>(a.u, a.v), B = S.eval<double>(b.u, b.v), C = S.eval<double>(0.5 * (a.u + b.u), 0.5 * (a.v + b.v)); if (norm(A - B) > 1e-3 * size || norm(C - A) > 1e-3 * size) throw std::runtime_error(named(m, f) + ": the outline is not closed in the chart of the spline"); Arc z; z.straight = true; z.c.assign(2 * M, 0); z.c[0] = 0.5 * (a.u + b.u); z.c[1] = 0.5 * (b.u - a.u); z.c[M] = 0.5 * (a.v + b.v); z.c[M + 1] = 0.5 * (b.v - a.v); r.push_back((int)arcs.size()); arcs.push_back(z); }
    loops.push_back(r); }
  for (auto &u : uses) { int s = -1; if (!u.slit) for (int k = 0; k < 4 && s < 0; k++) { const double g = k % 2 ? hi(k / 2) : lo(k / 2); bool on = true; for (int a = u.first; a < u.first + u.count && on; a++) { double w = std::fabs(arcs[a].c[k / 2 * M] - g); for (int j = 1; j < M; j++) w += std::fabs(arcs[a].c[k / 2 * M + j]); on = w < 1e-9 * L[k / 2]; } if (on) s = k; } side.push_back(s); all = all && (s >= 0 || u.slit); }
  return all && loops.size() == 1; }

// Velocity of the outline in the chart, and what leaves the sides.
void SplineFace::rates() {
  const auto E = passes(m); const Nodes &G = nodes(); np = (int)m.g.params.size(); leaving.clear(); std::vector<char> off(np, 0); if (!np) return; const auto pv = m.pvals(); std::vector<double> still; for (double p : pv) still.push_back(1e-13 * size_of_face(m, f) / (p != 0 ? std::fabs(p) : 1));
  std::vector<Arc> all; std::vector<std::vector<int>> now(arcs.size());      // arcs are halved where the velocities need it
  for (auto &u : uses) { Track T(S, m, u.e, base.si < 0 ? nullptr : &base); const int s = side[&u - uses.data()], start = (int)all.size();
    std::function<void(Arc, int, int)> go = [&](Arc q, int from, int left) { q.c.resize(2 * M * (1 + np), 0.0); std::vector<double> y(2 * np * M, 0.0);
      for (int j = 0; j < M; j++) { const double t = q.fa + (q.fb - q.fa) * 0.5 * (1 + G.x[j]); const V2 g = T(t); V3 X, Su, Sv; S.d1(g.u, g.v, X, Su, Sv); for (size_t p = 0; p < E.size(); p++) { const Vec3<D8> Y = E[p]->edge(u.e, t); D8 a, b;
          if (base.si < 0) Proj<D8>::uv(dS[p], S, Y, &g, a, b); else { const V2 h = base.to(g); D8 c[2], w[2]; Proj<D8>::uv(E[p]->surf(base.si), m.ev().surf(base.si), Y, &h, c[0], c[1]); for (int d = 0; d < 2; d++) w[d] = (c[d] - base.dlo[p][d]) / (base.dhi[p][d] - base.dlo[p][d]); a = w[base.swap]; b = w[!base.swap]; }
          const Vec3<D8> Z = Proj<D8>::fixed(dS[p], g); for (int k = 0; k < NP && (int)p * NP + k < np; k++) { const int i = (int)p * NP + k; double &yu = y[2 * i * M + j], &yv = y[(2 * i + 1) * M + j]; yu = a.d[k]; yv = b.d[k];
              // motion below the rounding of the motion of the points is none
              const double w = norm(V3(Y.x.d[k], Y.y.d[k], Y.z.d[k])) + norm(V3(Z.x.d[k], Z.y.d[k], Z.z.d[k])), noise = 1e-11 * w + still[i]; if (std::fabs(yu) * norm(Su) <= noise) yu = 0; if (std::fabs(yv) * norm(Sv) <= noise) yv = 0;
              if (s >= 0 && std::fabs(s / 2 ? yv : yu) * norm(s / 2 ? Sv : Su) > 1e-9 * w + 100 * still[i]) off[i] = 1; } } }
      bool ok = true; for (int c = 0; c < 2 * np; c++) { double *z = &q.c[(2 + c) * M], big = 0; for (int k = 0; k < M; k++) { for (int j = 0; j < M; j++) z[k] += G.C[k][j] * y[c * M + j]; big = std::max(big, std::fabs(z[k])); } const double pv1 = std::max(std::fabs(pv[c / 2]), 1e-300), floor = 1e-10 * (hi(c % 2) - lo(c % 2)) / (pv[c / 2] != 0 ? pv1 : 1); for (int k = M - 3; k < M; k++) ok = ok && std::fabs(z[k]) <= 1e-10 * big + floor; }
      if (!ok && left > 0) { for (int h = 0; h < 2; h++) { Arc z = q; z.c.assign(2 * M, 0.0); (h ? z.fa : z.fb) = 0.5 * (q.fa + q.fb); for (int j = 0; j < M; j++) { const V2 g = q.uv(0.5 * (G.x[j] + (h ? 1 : -1))); for (int k = 0; k < M; k++) z.c[k] += G.C[k][j] * g.u, z.c[M + k] += G.C[k][j] * g.v; } if (q.straight) for (int k = 2; k < M; k++) z.c[k] = z.c[M + k] = 0; go(z, from, left - 1); } return; }
      now[from].push_back((int)all.size()); all.push_back(std::move(q)); };
    for (int a = u.first; a < u.first + u.count; a++) go(arcs[a], a, 6); u.first = start; u.count = (int)all.size() - start; }
  for (auto &l : loops) { std::vector<int> r; for (int a : l) { if (arcs[a].he < 0) { now[a] = {(int)all.size()}; all.push_back(arcs[a]); all.back().c.resize(2 * M * (1 + np), 0.0); } r.insert(r.end(), now[a].begin(), now[a].end()); } l = r; }
  arcs = std::move(all); for (int i = 0; i < np; i++) if (off[i]) leaving.push_back(i); }

SplineFace::SplineFace(const Model &m_, int f_, double tol, bool box) : m(m_), f(f_), np((int)m_.g.params.size()) {
  Eval<double> &E = m.ev(); const int si = m.F.at(f).surf; const Surf<double> &S0 = E.surf(si); const double size = size_of_face(m, f); std::vector<Plan> plans; const auto Ed = passes(m);
  auto still = [&](const Plan &Q, int d) { for (auto &e : Ed) { const Surf<D8> &s = e->surf(si); for (int k = 0; k < 2; k++) { const D8 a = bound(Q.R.end[d][k], d, Q.F, Axis<D8>(), s, S0, *e); for (double x : a.d) if (std::fabs(x) > 1e-10 * (Q.R.hi(d) - Q.R.lo(d))) return false; } } return true; };
  if (S0.type == ST::Plane) { Plan Q; if (!box && quad(m, f, Q)) plans.push_back(Q); Plan B; B.name = "plane"; if (!box) { double len = 0; for (auto &l : m.F[f].loops) for (auto &h : l) if (is_line(m, h.e) && m.E[h.e].len > len * (1 + 1e-6)) len = m.E[h.e].len, B.F.axis = h.e; if (len > 0) B.F.kind = Frame::Flat; } B.R = range_of(m, f, B.F); plans.push_back(B); }
  else if (S0.type != ST::Nurbs) { Plan T; T.kind = Plan::Turned; T.F.kind = Frame::Turned; T.F.sphere = S0.type == ST::Sphere; T.F.torus = S0.type == ST::Torus; T.F.apex = S0.type == ST::Apex; T.name = T.F.torus ? "torus" : T.F.apex || !is(m.surfs[si].b, 0) ? "cone" : "cylinder";
    auto add = [&](Plan Q) { Q.R = range_of(m, f, Q.F); if (!Q.R.ok) return; Q.tu = Turn(Q.R.hi(0) - Q.R.lo(0)); Q.tv = Turn(Q.R.hi(1) - Q.R.lo(1)); plans.push_back(Q); };
    if (T.F.sphere) { T.name = "sphere"; if (!box) { std::vector<V3> seen; for (auto &l : m.F[f].loops) for (auto &h : l) if (is_circle(m, h.e)) { T.F.axis = h.e; const V3 z = axis_of<double>(T.F, S0, E).z; bool had = false; for (auto &y : seen) had |= norm(cross(y, z)) < 1e-9; if (!had) seen.push_back(z), add(T); } }
      Plan B; B.kind = Plan::Stereo; B.name = "sphere"; B.R = range_of(m, f, B.F); plans.push_back(B); }
    else { add(T); if (plans.empty()) throw std::invalid_argument(named(m, f) + ": the outline goes all the way around the axis, so the face has no box in one chart; split it by a plane through the axis"); } }
  else { Plan Q; Q.kind = S0.hasoff ? Plan::Fit : Plan::Cut; Q.name = S0.hasoff ? "offset" : "nurbs"; Q.R = range_of(m, f, Q.F); const std::vector<double> kn[2] = {rough(*S0.ku, S0.pu, 99), rough(*S0.kv, S0.pv, 99)};
    // To the box where the control points can follow it, else to the knot lines around it: those do not move.
    bool on = true; for (auto &l : m.F[f].loops) for (auto &h : l) { bool any = false; const auto uv = m.epoly_uv(si, h.e, false); for (int k = 0; k < 4 && !any; k++) { any = true; for (auto &q : uv) any = any && std::fabs(at2(q, k / 2) - Q.R.end[k / 2][k % 2].a) < 1e-8 * (kn[k / 2].back() - kn[k / 2][0]); } on = on && any; }
    for (int whole = on; whole >= 0; whole--) { Plan P = Q; bool unit[2]; for (int d = 0; d < 2; d++) { const auto &k = kn[d]; const double z = 1e-9 * (k.back() - k[0]); int in = 0; for (double x : k) in += x > P.R.lo(d) + z && x < P.R.hi(d) - z; const bool fixed = still(P, d); unit[d] = whole && !fixed && !in;
          for (int e = 0; e < 2; e++) { Extreme &x = P.R.end[d][e]; double at = e ? k.back() : k[0]; for (double y : k) if (e ? y >= x.a - z && y < at : y <= x.a + z && y > at) at = y; if (std::fabs(at - x.a) <= z || !(whole && (fixed || unit[d]))) x.a = at, x.fixed = true; else if (fixed) x.fixed = true; } unit[d] = unit[d] && !(P.R.end[d][0].fixed && P.R.end[d][1].fixed); }
      if (P.kind == Plan::Cut) { P.U = part_of(*S0.ku, S0.pu, S0.nu, P.R.lo(0), P.R.hi(0), unit[0]); P.V = part_of(*S0.kv, S0.pv, S0.nv, P.R.lo(1), P.R.hi(1), unit[1]); plans.push_back(P); continue; }
      // Offsets: interpolation in splines of degree 5 that are one time less differentiable than the base surface at its knots.
      const double tl = tol > 0 ? tol : 1e-9 * size; std::vector<double> br[2]; std::vector<int> mu[2]; for (int d = 0; d < 2; d++) { const auto &K = d ? *S0.kv : *S0.ku; const int p = d ? S0.pv : S0.pu; const double a = P.R.lo(d), b = P.R.hi(d), z = 1e-9 * (b - a); br[d] = {0}; mu[d] = {0}; for (double x : kn[d]) if (x > a + z && x < b - z) { const int c = p - (int)std::count(K.begin(), K.end(), x) - 1; br[d].push_back((x - a) / (b - a)); mu[d].push_back(std::min(5, std::max(1, 5 - std::max(0, c)))); } br[d].push_back(1); mu[d].push_back(0); }
      for (;;) { P.fu = std::make_shared<Space>(5, br[0], mu[0]); P.fv = std::make_shared<Space>(5, br[1], mu[1]); const Surf<double> T = build<double>(P, m, f, E); double e[2] = {0, 0}; P.err = 0; auto exact_at = [&](double s, double t) { const double u = P.R.lo(0) + (P.R.hi(0) - P.R.lo(0)) * s, v = P.R.lo(1) + (P.R.hi(1) - P.R.lo(1)) * t; return S0.nurbs<double>(u, v) + S0.normal(u, v) * S0.off; };
        // between the points in one direction and on them in the other the error is that of one direction
        for (int d = 0; d < 2; d++) { const auto &x = d ? P.fv->x : P.fu->x, &y = d ? P.fu->x : P.fv->x; for (size_t i = 0; i + 1 < x.size(); i++) for (double q : y) { const double c = 0.5 * (x[i] + x[i + 1]); const double g = d ? norm(T.eval<double>(q, c) - exact_at(q, c)) : norm(T.eval<double>(c, q) - exact_at(c, q)); e[d] = std::isfinite(g) ? std::max(e[d], g) : 1e300; } }
        for (size_t i = 0; i + 1 < P.fu->x.size(); i++) for (size_t j = 0; j + 1 < P.fv->x.size(); j++) { const double a = 0.5 * (P.fu->x[i] + P.fu->x[i + 1]), b = 0.5 * (P.fv->x[j] + P.fv->x[j + 1]); P.err = std::max(P.err, norm(T.eval<double>(a, b) - exact_at(a, b))); } P.err = std::max({P.err, e[0], e[1]});
        if (P.err <= tl) break; bool more = false; for (int d = 0; d < 2; d++) if (e[d] > 0.3 * tl && br[d].size() < 90) { std::vector<double> b{0}; std::vector<int> c{0}; for (size_t i = 1; i < br[d].size(); i++) { b.push_back(0.5 * (br[d][i - 1] + br[d][i])); c.push_back(1); b.push_back(br[d][i]); c.push_back(mu[d][i]); } br[d] = b; mu[d] = c; more = true; }
        if (!more) { char s[160]; snprintf(s, sizeof s, ": the offset surface is approximated to %.3g only, the tolerance is %.3g; give a larger tol", P.err, tl); throw std::runtime_error(named(m, f) + s); } }
      exact = false; plans.push_back(P); } }
  const V3 X = [&] { const V2 c = m.interior_uv(f); return S0.eval<double>(c.u, c.v); }(), N = [&] { const V2 c = m.interior_uv(f); return S0.normal(c.u, c.v); }(); std::vector<int> left;
  for (size_t k = 0; k < plans.size() && !whole; k++) { Plan &Q = plans[k]; S = build<double>(Q, m, f, E); const V2 c = project(S, X); if (dot(S.normal(c.u, c.v), N) < 0) Q.swap = true, S = transposed(S); kind = Q.name; error = Q.err; base = Fitted(); if (Q.kind == Plan::Fit) { base.si = si; base.swap = Q.swap; for (int d = 0; d < 2; d++) base.lo[d] = Q.R.lo(d), base.hi[d] = Q.R.hi(d); for (auto &e : Ed) { std::array<D8, 2> a, b; for (int d = 0; d < 2; d++) a[d] = bound(Q.R.end[d][0], d, Q.F, Axis<D8>(), e->surf(si), S0, *e), b[d] = bound(Q.R.end[d][1], d, Q.F, Axis<D8>(), e->surf(si), S0, *e); base.dlo.push_back(a); base.dhi.push_back(b); } }
    const bool sides = outline(size); if (!sides && k + 1 < plans.size()) continue;
    dS.clear(); for (auto &e : Ed) dS.push_back(build<D8>(Q, m, f, *e)); rates(); whole = sides && leaving.empty(); if (sides && left.empty()) left = leaving; }
  leaving = whole ? std::vector<int>() : left;
  for (int k = 0; k < 4; k++) { pole[k] = true; const V2 a{k == 1 ? hi(0) : lo(0), k == 3 ? hi(1) : lo(1)}; const V3 A = S.eval<double>(a.u, a.v); for (double t : {0.3, 0.7, 1.0}) { V2 b = a; at2(b, 1 - k / 2) += t * (hi(1 - k / 2) - lo(1 - k / 2)); if (norm(S.eval<double>(b.u, b.v) - A) > 1e-9 * size) pole[k] = false; } } }

std::vector<double> SplineFace::crossings(int i, int d, double g) const {
  std::vector<double> r; const Use &u = uses[i]; for (int a = u.first; a < u.first + u.count; a++) { const Arc &q = arcs[a]; double w = 0; for (int k = 1; k < M; k++) w += std::fabs(q.c[d * M + k]); if (w + std::fabs(q.c[d * M] - g) < 2e-12 * (hi(d) - lo(d))) continue; std::vector<double> x; roots(q, d, g, -1, 1, x); for (double y : x) r.push_back(q.fa + (q.fb - q.fa) * 0.5 * (1 + y)); } return r; }

// ---------------------------------------------------------------- cut elements
namespace {
struct Item { const Arc *q; double xa, xb; V2 A, B;            // part of an arc, or a straight line; the region is on its left
  void at(double t, V2 &X, V2 *D = nullptr) const { if (!q) { X = A + (B - A) * t; if (D) *D = B - A; return; } double T[2][M]; Arc::basis(xa + (xb - xa) * t, D ? 1 : 0, T); X = {q->get(0, T[0]), q->get(1, T[0])}; if (D) *D = V2{q->get(0, T[1]), q->get(1, T[1])} * (xb - xa); } };
struct Cell { double lo[2], hi[2]; };
struct Points { std::vector<V2> x; std::vector<double> w; };
Item item(const Arc &q, double a, double b) { Item i{&q, a, b, q.uv(a), q.uv(b)}; if (q.straight) i.q = nullptr; return i; }
// Rules for one element. Regions between graphs over u or v, or seen as a star from one point, else the element is divided.
struct Cutter {
  int deg; double tol, unit_area; const Cell &full; int nm;
  Cutter(int d, double t, const Cell &c) : deg(d), tol(t), unit_area((c.hi[0] - c.lo[0]) * (c.hi[1] - c.lo[1])), full(c), nm((d + 1) * (d + 2) / 2) {}
  // products of Legendre polynomials of the whole element up to the total degree; prim: integrated along u
  void moments(const V2 &X, double w, double *r, bool prim) const { double P[2][34]; for (int d = 0; d < 2; d++) { const double z = (2 * at2(X, d) - full.lo[d] - full.hi[d]) / (full.hi[d] - full.lo[d]); P[d][0] = 1; P[d][1] = z; for (int k = 1; k <= deg; k++) P[d][k + 1] = ((2 * k + 1) * z * P[d][k] - k * P[d][k - 1]) / (k + 1); }
    if (prim) { double Q[34]; Q[0] = P[0][1] + 1; for (int k = 1; k <= deg; k++) Q[k] = (P[0][k + 1] - P[0][k - 1]) / (2 * k + 1); for (int k = 0; k <= deg; k++) P[0][k] = Q[k]; w *= 0.5 * (full.hi[0] - full.lo[0]); } int c = 0; for (int i = 0; i <= deg; i++) for (int j = 0; i + j <= deg; j++) r[c++] += w * P[0][i] * P[1][j]; }
  std::vector<double> exact(const std::vector<Item> &I) const { std::vector<double> r(nm, 0.0); for (auto &i : I) for (auto &g : legendre(i.q ? 20 : deg / 2 + 1)) { V2 X, D; i.at(g.first, X, &D); if (D.v != 0) moments(X, g.second * D.v, r.data(), true); } return r; }
  double miss(const Points &p, const std::vector<double> &ref) const { std::vector<double> r(nm, 0.0); for (size_t i = 0; i < p.x.size(); i++) moments(p.x[i], p.w[i], r.data(), false); double e = 0; for (int i = 0; i < nm; i++) e = std::max(e, std::fabs(r[i] - ref[i])); return e / unit_area; }
  // largest slope |dy/dx| of the curved items over x = coordinate d; -1 if one of them turns back
  static double slope(const std::vector<Item> &I, int d) { double s = 0; for (auto &i : I) if (i.q) { double sg = 0; for (int k = 0; k <= 6; k++) { V2 X, D; i.at(k / 6., X, &D); const double a = at2(D, d), b = at2(D, 1 - d); if (a == 0 || a * sg < 0) return -1; sg = a; s = std::max(s, std::fabs(b / a)); } } return s; }
  bool strips(const std::vector<Item> &I, const Cell &c, int d, int n, Points &out) const {
    const double L = c.hi[d] - c.lo[d]; std::vector<double> s; for (auto &i : I) s.push_back(at2(i.A, d)), s.push_back(at2(i.B, d)); std::sort(s.begin(), s.end()); std::vector<double> z{s[0]}; for (double x : s) if (x > z.back() + 1e-13 * L) z.push_back(x);
    auto height = [&](const Item &i, double x) { const double a = at2(i.A, d), b = at2(i.B, d); double t = (x - a) / (b - a); if (i.q) { double lo = 0, hi = 1; for (int it = 0; it < 50; it++) { V2 X, D; i.at(t, X, &D); const double y = at2(X, d) - x; if ((y > 0) == (b > a)) hi = t; else lo = t; double q = t - y / at2(D, d); if (!(q >= lo && q <= hi)) q = 0.5 * (lo + hi); const bool stop = std::fabs(q - t) < 1e-15; t = q; if (stop) break; } } V2 X; i.at(t, X); return at2(X, 1 - d); };
    for (size_t k = 0; k + 1 < z.size(); k++) { const double a = z[k], b = z[k + 1], x = 0.5 * (a + b); std::vector<std::pair<double, const Item *>> h; for (auto &i : I) if (std::min(at2(i.A, d), at2(i.B, d)) < x && std::max(at2(i.A, d), at2(i.B, d)) > x) h.push_back({height(i, x), &i}); if (h.size() % 2) return false; std::sort(h.begin(), h.end(), [](const std::pair<double, const Item *> &p, const std::pair<double, const Item *> &q) { return p.first < q.first; });
      for (size_t j = 0; j < h.size(); j += 2) { const Item &l = *h[j].second, &u = *h[j + 1].second; auto forward = [&](const Item &i) { return (at2(i.B, d) > at2(i.A, d)) == (d == 0); }; if (!forward(l) || forward(u)) return false;      // region above the lower one
        for (auto &g : legendre(l.q || u.q ? n : (deg + 3) / 2)) { const double y = a + (b - a) * g.first, p = height(l, y), q = height(u, y); if (!(q > p)) { if (p - q > 1e-12 * L) return false; continue; } for (auto &e : legendre(deg / 2 + 1)) { V2 X; at2(X, d) = y; at2(X, 1 - d) = p + (q - p) * e.first; out.x.push_back(X); out.w.push_back(g.second * e.second * (b - a) * (q - p)); } } } }
    return true; }
  // a point that sees the whole outline from its left: centroid of the part of the cell on the left of all tangents
  bool centre(const std::vector<Item> &I, const Cell &c, V2 &O) const { std::vector<V2> p{{c.lo[0], c.lo[1]}, {c.hi[0], c.lo[1]}, {c.hi[0], c.hi[1]}, {c.lo[0], c.hi[1]}};
    for (auto &i : I) for (int k = 0; k <= (i.q ? 10 : 0); k++) { V2 X, D; i.at(k / 10., X, &D); std::vector<V2> r; for (size_t j = 0; j < p.size(); j++) { const V2 a = p[j], b = p[(j + 1) % p.size()]; const double x = cross2(D, a - X), y = cross2(D, b - X); if (x >= 0) r.push_back(a); if ((x > 0 && y < 0) || (x < 0 && y > 0)) r.push_back(a + (b - a) * (x / (x - y))); } p = r; if (p.size() < 3) return false; }
    double a = 0; V2 m; for (size_t j = 1; j + 1 < p.size(); j++) { const double t = cross2(p[j] - p[0], p[j + 1] - p[0]); a += t; m = m + (p[0] + p[j] + p[j + 1]) * (t / 3); } if (!(a > 2e-4 * (c.hi[0] - c.lo[0]) * (c.hi[1] - c.lo[1]))) return false; O = m * (1 / a); return true; }
  bool star(const std::vector<Item> &I, const V2 &O, int n, Points &out) const { const int nr = (deg + 3) / 2; for (auto &i : I) for (auto &g : legendre(i.q ? n : deg / 2 + 1)) { V2 X, D; i.at(g.first, X, &D); const double w = cross2(X - O, D) * g.second; if (!(w > 0)) { if (w < -1e-13 * unit_area) return false; continue; } for (auto &r : legendre(nr)) { out.x.push_back(O + (X - O) * r.first); out.w.push_back(w * r.first * r.second); } } return true; }
  bool divide(const std::vector<Item> &I, const Cell &c, int d, double g, std::vector<Item> (&P)[2]) const {
    struct Ev { double y; int s; }; std::vector<Ev> ev; for (auto &i : I) { std::vector<double> x; const double a = at2(i.A, d), b = at2(i.B, d); if (i.q) { roots(*i.q, d, g, std::min(i.xa, i.xb), std::max(i.xa, i.xb), x); for (auto &y : x) y = (y - i.xa) / (i.xb - i.xa); std::sort(x.begin(), x.end()); } else if ((a > g) != (b > g)) x.push_back((g - a) / (b - a));
      double from = 0; int before = 0; x.push_back(1); for (double t : x) { if (!(t > from + 1e-15)) continue; V2 X; i.at(0.5 * (from + t), X); const int s = at2(X, d) > g ? 1 : 0; Item q = i; if (i.q) { q.xa = i.xa + (i.xb - i.xa) * from; q.xb = i.xa + (i.xb - i.xa) * t; } i.at(from, q.A); i.at(t, q.B); if (from > 0) at2(q.A, d) = g; if (t < 1) at2(q.B, d) = g; P[s].push_back(q); if (from > 0 && s != before) ev.push_back({at2(q.A, 1 - d), (s > before) == (d == 0) ? 1 : -1}); before = s; from = t; } }
    std::sort(ev.begin(), ev.end(), [](const Ev &a, const Ev &b) { return a.y < b.y; }); bool in; if (!ev.empty()) in = ev[0].s < 0; else { in = false; for (auto &i : I) if (!i.q && at2(i.A, 1 - d) == c.lo[1 - d] && at2(i.B, 1 - d) == c.lo[1 - d] && (at2(i.A, d) - g) * (at2(i.B, d) - g) < 0) in = true; }
    double y = c.lo[1 - d]; ev.push_back({c.hi[1 - d], in ? -1 : 1}); for (size_t k = 0; k < ev.size(); k++) { if (k + 1 == ev.size()) ev[k].s = in ? -1 : 1; if ((ev[k].s < 0) != in) return false; if (in && ev[k].y > y) { V2 a, b; at2(a, d) = at2(b, d) = g; at2(a, 1 - d) = y; at2(b, 1 - d) = ev[k].y; const bool up = d == 0; P[0].push_back(up ? Item{nullptr, 0, 0, a, b} : Item{nullptr, 0, 0, b, a}); P[1].push_back(up ? Item{nullptr, 0, 0, b, a} : Item{nullptr, 0, 0, a, b}); } y = ev[k].y; in = !in; }
    return true; }
  double run(const std::vector<Item> &I, const Cell &c, int depth, Points &out) const {      // returns the error
    const auto ref = exact(I); if (!(ref[0] > 1e-15 * unit_area)) return std::fabs(ref[0]) / unit_area; const double s0 = slope(I, 0), s1 = slope(I, 1); const int first = s0 >= 0 && (s1 < 0 || s0 <= s1) ? 0 : 1; V2 O; int seen = -1; double best = 1e300; Points keep;
    for (int n : {deg / 2 + 3, deg / 2 + 6, deg / 2 + 10, deg / 2 + 16}) { for (int way = 0; way < 3; way++) { const int d = way == 0 ? first : 1 - first; const double s = d ? s1 : s0; if (way < 2 && !(s >= 0 && s < (depth < 3 ? 2.5 : 100))) continue;      // steep graphs cost points, but two parts that touch at a corner have no other rule
      Points p; if (way < 2 ? !strips(I, c, d, n, p) : ((seen < 0 ? seen = centre(I, c, O) : seen), !seen || !star(I, O, n, p))) continue; const double e = miss(p, ref); if (e < best) best = e, keep = std::move(p); if (best < tol) break; } if (best < tol || best > 1e200) break; }
    if (best >= tol && depth < 16) { const int d = (c.hi[0] - c.lo[0]) / (full.hi[0] - full.lo[0]) >= (c.hi[1] - c.lo[1]) / (full.hi[1] - full.lo[1]) * 0.999 ? 0 : 1;      // away from the ends of the items
      std::vector<std::pair<double, double>> q; for (double t : {0.5, 0.43, 0.57, 0.36, 0.64}) { const double g = c.lo[d] + t * (c.hi[d] - c.lo[d]); double r = 0.03 * (c.hi[d] - c.lo[d]); for (auto &i : I) r = std::min({r, std::fabs(at2(i.A, d) - g), std::fabs(at2(i.B, d) - g)}); q.push_back({-r, g}); } std::stable_sort(q.begin(), q.end(), [](const std::pair<double, double> &a, const std::pair<double, double> &b) { return a.first < b.first; });
      for (auto &z : q) { std::vector<Item> P[2]; if (!divide(I, c, d, z.second, P)) continue; Cell a = c, b = c; a.hi[d] = b.lo[d] = z.second; Points p; const double e = run(P[0], a, depth + 1, p) + run(P[1], b, depth + 1, p); if (e < best) best = e, keep = std::move(p); break; } }
    if (best > 1e200) { keep = Points(); const double A = ref[0]; keep.w = {A}; V2 X; if (deg > 0) X = {0.5 * (full.lo[0] + full.hi[0]) + 0.5 * (full.hi[0] - full.lo[0]) * ref[deg + 1] / A, 0.5 * (full.lo[1] + full.hi[1]) + 0.5 * (full.hi[1] - full.lo[1]) * ref[1] / A}; else X = {0.5 * (c.lo[0] + c.hi[0]), 0.5 * (c.lo[1] + c.hi[1])}; keep.x = {X}; best = miss(keep, ref); }      // too small to be divided: the point with the right area and centroid
    out.x.insert(out.x.end(), keep.x.begin(), keep.x.end()); out.w.insert(out.w.end(), keep.w.begin(), keep.w.end()); return best; } };
}  // namespace

CutRule SplineFace::rule(const std::vector<double> &u, const std::vector<double> &v, int deg, double tol, bool points) const {
  const std::vector<double> *K[2] = {&u, &v}; const int n[2] = {(int)u.size() - 1, (int)v.size() - 1}; CutRule R; R.nu = n[0]; R.nv = n[1]; R.status.assign(n[0] * n[1], 0); const double eps[2] = {2e-12 * (hi(0) - lo(0)), 2e-12 * (hi(1) - lo(1))};
  auto cell = [&](int d, double x) { return std::min(n[d] - 1, std::max(0, int(std::upper_bound(K[d]->begin(), K[d]->end(), x) - K[d]->begin()) - 1)); };
  // Runs of the outline on one side of a knot line (or on it), in the order of the loops; where the side changes the outline crosses.
  struct Run { int loop, sign; double y; }; std::vector<std::vector<Run>> runs[2] = {std::vector<std::vector<Run>>(u.size()), std::vector<std::vector<Run>>(v.size())}; struct Seg { int a; double xa, xb; }; std::map<int, std::vector<Seg>> cut; struct Edge1 { int a, el; double xa, xb; }; std::vector<Edge1> outer;
  for (size_t l = 0; l < loops.size(); l++) for (int a : loops[l]) { const Arc &q = arcs[a]; std::vector<double> x{-1, 1}; int on[2] = {-1, -1}; const V2 from = q.uv(-1);
      for (int d = 0; d < 2; d++) { double w = 0; for (int k = 1; k < M; k++) w += std::fabs(q.c[d * M + k]); const double c = q.c[d * M]; auto i = std::lower_bound(K[d]->begin(), K[d]->end(), c - w - eps[d]) - K[d]->begin(); for (; i < (long)K[d]->size() && (*K[d])[i] <= c + w + eps[d]; i++) { const double g = (*K[d])[i]; auto &r = runs[d][i]; if (w + std::fabs(c - g) <= eps[d]) { r.push_back({(int)l, 0, at2(from, 1 - d)}); on[d] = (int)i; continue; }
          std::vector<double> z; roots(q, d, g, -1, 1, z); std::sort(z.begin(), z.end()); z.push_back(1); double s = -1; int last = 0; for (double t : z) { if (!(t > s)) continue; const double h = at2(q.uv(0.5 * (s + t)), d) - g; const int sg = h > 0 ? 1 : -1; if (sg != last && (std::fabs(h) > eps[d] || (!last && z.size() == 1))) { r.push_back({(int)l, sg, at2(q.uv(last ? s : -1), 1 - d)}); if (last) x.push_back(s); last = sg; } s = t; } } }      // an arc that only touches the line does not cross it
      std::sort(x.begin(), x.end()); double s = -1; for (double t : x) { if (!(t > s + 1e-13)) continue; int i[2]; for (int d = 0; d < 2; d++) { double far = -1; for (double w : {0.5, 0.2, 0.8, 0.05, 0.95}) { const double y = at2(q.uv(s + (t - s) * w), d); const int k = cell(d, y); const double z = std::min(std::fabs(y - (*K[d])[k]), std::fabs((*K[d])[k + 1] - y)); if (z > 1.5 * far) far = z, i[d] = k; } } const V2 D = q.uv(1) - q.uv(-1); if (on[0] >= 0) i[0] = D.v > 0 ? on[0] - 1 : on[0]; if (on[1] >= 0) i[1] = D.u > 0 ? on[1] : on[1] - 1;
        if (i[0] >= 0 && i[0] < n[0] && i[1] >= 0 && i[1] < n[1]) { const int e = i[0] * n[1] + i[1]; if (on[0] < 0 && on[1] < 0) cut[e].push_back({a, s, t}); if (np && q.he >= 0) outer.push_back({a, e, s, t}); } s = t; } }
  // Parts of the knot lines inside the face, seen from their lower and upper side.
  std::vector<std::vector<std::pair<double, double>>> in[2][2]; for (int d = 0; d < 2; d++) for (int s = 0; s < 2; s++) { in[d][s].resize(K[d]->size()); for (size_t i = 0; i < K[d]->size(); i++) { const auto &r = runs[d][i]; std::vector<std::pair<double, int>> ev; auto sg = [&](const Run &q) { return q.sign ? q.sign : s ? -1 : 1; };
        for (size_t a = 0; a < r.size();) { size_t b = a; while (b < r.size() && r[b].loop == r[a].loop) b++; for (size_t k = a; k < b; k++) { const int p = sg(r[k == a ? b - 1 : k - 1]), c = sg(r[k]); if (p != c) ev.push_back({r[k].y, (c > p) == (d == 0) ? 1 : -1}); } a = b; }
        std::sort(ev.begin(), ev.end()); int w = 0; double y = 0; auto &z = in[d][s][i]; for (auto &e : ev) { if (w == 0) y = e.first; w += e.second; if (w == 0 && e.first > y) z.push_back({y, e.first}); } if (w != 0) throw std::runtime_error(named(m, f) + ": the outline is not closed in the chart of the spline"); std::sort(z.begin(), z.end()); std::vector<std::pair<double, double>> t; for (auto &q : z) { if (!t.empty() && q.first <= t.back().second) t.back().second = std::max(t.back().second, q.second); else t.push_back(q); } z = t; } }
  for (int i = 0; i < n[0]; i++) for (int j = 0; j < n[1]; j++) { const double y = 0.5 * (v[j] + v[j + 1]); for (auto &q : in[0][1][i]) if (q.first < y && q.second > y) R.status[i * n[1] + j] = 1; }
  auto pts = [&](const Points &p) { for (size_t k = 0; k < p.x.size(); k++) R.uv.push_back(p.x[k].u), R.uv.push_back(p.x[k].v), R.w.push_back(p.w[k]); }; auto next = cut.begin();
  for (int e = 0; e < n[0] * n[1]; e++) { const int i = e / n[1], j = e % n[1]; if (points) R.start.push_back((int)R.w.size()); double er = 0; const Cell c{{u[i], v[j]}, {u[i + 1], v[j + 1]}};
    if (next != cut.end() && next->first == e) { std::vector<Item> I; for (auto &s : next->second) I.push_back(item(arcs[s.a], s.xa, s.xb)); ++next;
      auto add = [&](int d, int s, int line, int k) { for (auto &q : in[d][s][line]) { const double a = std::max(q.first, c.lo[1 - d]), b = std::min(q.second, c.hi[1 - d]); if (!(b > a)) continue; V2 A, B; at2(A, d) = at2(B, d) = (*K[d])[line]; at2(A, 1 - d) = a; at2(B, 1 - d) = b; if (k) std::swap(A, B); I.push_back({nullptr, 0, 0, A, B}); } }; add(0, 1, i, 1); add(0, 0, i + 1, 0); add(1, 1, j, 0); add(1, 0, j + 1, 1);
      V2 gap; for (auto &q : I) gap = gap + (q.B - q.A); if (std::fabs(gap.u) > 1e-8 * (hi(0) - lo(0)) || std::fabs(gap.v) > 1e-8 * (hi(1) - lo(1))) throw std::runtime_error(named(m, f) + ": the part of the face in element (" + std::to_string(i) + ", " + std::to_string(j) + ") has no closed outline");
      const Cutter C(points ? deg : 0, tol, c); const double part = C.exact(I)[0] / C.unit_area; R.status[e] = part < 1e-14 ? 0 : part > 1 - 1e-13 ? 1 : 2; if (points && R.status[e] == 2) { Points p; er = C.run(I, c, 0, p); pts(p); } }
    if (points && R.status[e] == 1) { Points p; for (auto &a : legendre(deg / 2 + 1)) for (auto &b : legendre(deg / 2 + 1)) p.x.push_back({c.lo[0] + (c.hi[0] - c.lo[0]) * a.first, c.lo[1] + (c.hi[1] - c.lo[1]) * b.first}), p.w.push_back((c.hi[0] - c.lo[0]) * (c.hi[1] - c.lo[1]) * a.second * b.second); pts(p); }
    if (points) R.err.push_back(er); }
  if (!points) return R; R.start.push_back((int)R.w.size());
  // Transport theorem: at fixed points of the chart the domain changes at the rate u' dv - v' du along the outline.
  for (auto &o : outer) { const Arc &q = arcs[o.a]; bool moves = false; for (size_t k = 2 * M; k < q.c.size() && !moves; k++) moves = q.c[k] != 0; if (!moves) continue; for (auto &g : legendre(std::min(24, deg / 2 + 7))) { double T[2][M]; Arc::basis(o.xa + (o.xb - o.xa) * g.first, 1, T); const double h = g.second * (o.xb - o.xa), du = q.get(0, T[1]) * h, dv = q.get(1, T[1]) * h; R.buv.push_back(q.get(0, T[0])); R.buv.push_back(q.get(1, T[0])); R.bel.push_back(o.el); for (int k = 0; k < np; k++) R.rate.push_back(q.get(2 + 2 * k, T[0]) * dv - q.get(3 + 2 * k, T[0]) * du); } }
  return R; }

// ---------------------------------------------------------------- edges
EdgeRule edge_rule(const Model &m, int e, const std::vector<EdgeSide> &s, int n) {
  const auto E = passes(m); const int np = (int)m.g.params.size(); struct Cut { double f; std::vector<double> d; int rank; }; std::vector<Cut> cuts; const std::vector<double> none(np, 0.0);
  std::vector<double> br = breaks(m, e); std::vector<Arc> X; Eval<double> &E0 = m.ev(); const double size = m.E[e].box.diag(); fit(br, 3, [&](double f, double *y) { const V3 p = E0.edge(e, f); for (int k = 0; k < 3; k++) y[k] = p[k]; }, std::vector<double>(3, 1e-13 * size), X); const Nodes &G = nodes();
  for (auto &q : X) { q.c.resize(3 * M * (1 + np), 0.0); for (int j = 0; j < M; j++) for (size_t p = 0; p < E.size(); p++) { const Vec3<D8> y = E[p]->edge(e, q.fa + (q.fb - q.fa) * 0.5 * (1 + G.x[j])); for (int c = 0; c < 3; c++) for (int k = 0; k < NP && (int)p * NP + k < np; k++) for (int i = 0; i < M; i++) q.c[(3 + 3 * (p * NP + k) + c) * M + i] += G.C[i][j] * y[c].d[k]; } cuts.push_back({q.fa, none, 1}); }
  cuts.push_back({1, none, 2}); auto arc_at = [&](const EdgeSide &q, double f) -> const Arc & { const Use &u = q.f->uses.at(q.use); for (int a = u.first; a < u.first + u.count; a++) if (f >= std::min(q.f->arcs[a].fa, q.f->arcs[a].fb) && f <= std::max(q.f->arcs[a].fa, q.f->arcs[a].fb)) return q.f->arcs[a]; return q.f->arcs[u.first]; };
  for (auto &q : s) { const Use &u = q.f->uses.at(q.use); for (int a = u.first; a < u.first + u.count; a++) for (double f : {q.f->arcs[a].fa, q.f->arcs[a].fb}) cuts.push_back({f, none, 1});
    // a crossing moves with the parameters: u(f, p) = g
    for (int d = 0; d < 2; d++) for (double g : d ? q.v : q.u) for (double f : q.f->crossings(q.use, d, g)) { const Arc &a = arc_at(q, f); double T[2][M]; Arc::basis(a.x_of(f), 1, T); const double c = a.get(d, T[1]) * 2 / (a.fb - a.fa); std::vector<double> r(np, 0.0); if (std::fabs(c) > 1e-7 * (q.f->hi(d) - q.f->lo(d))) for (int k = 0; k < np; k++) r[k] = -a.get(2 + 2 * k + d, T[0]) / c; cuts.push_back({f, r, 0}); } }
  std::stable_sort(cuts.begin(), cuts.end(), [](const Cut &a, const Cut &b) { return a.f < b.f; }); std::vector<Cut> c; for (auto &x : cuts) { if (x.f < 1e-10) x = {0, none, 2}; if (x.f > 1 - 1e-10) x = {1, none, 2}; if (!c.empty() && x.f - c.back().f < 1e-10) { if (x.rank == 2 || (x.rank < c.back().rank && c.back().rank != 2)) c.back() = x; } else c.push_back(x); }
  EdgeRule R; R.side.resize(s.size()); const auto &g = legendre(n); for (size_t i = 0; i + 1 < c.size(); i++) { const double h = c[i + 1].f - c[i].f, mid = c[i].f + 0.5 * h; const Arc *q = &X[0]; for (auto &x : X) if (mid >= x.fa && mid <= x.fb) q = &x;
    std::vector<int> el; for (auto &z : s) { const Arc &a = arc_at(z, mid); const V2 p = a.uv(a.x_of(mid)), D = a.uv(1) - a.uv(-1); int id[2]; for (int d = 0; d < 2; d++) { const auto &K = d ? z.v : z.u; const double y = at2(p, d), eps = 2e-12 * (z.f->hi(d) - z.f->lo(d)); int k = int(std::upper_bound(K.begin(), K.end(), y) - K.begin()) - 1; for (size_t j = 0; j < K.size(); j++) if (std::fabs(K[j] - y) <= eps && std::fabs(at2(D, d)) <= 1e3 * eps) k = d == 0 ? (D.v > 0 ? (int)j - 1 : (int)j) : (D.u > 0 ? (int)j : (int)j - 1); id[d] = std::min((int)K.size() - 2, std::max(0, k)); } el.push_back(id[0]); el.push_back(id[1]); }      // on a knot line: the element on the side of the face
    for (auto &z : g) { const double f = c[i].f + h * z.first, sc = 2 / (q->fb - q->fa); double T[3][M]; Arc::basis(q->x_of(f), 2, T); auto vec = [&](int k, int o) { return V3(q->get(3 * k, T[o]), q->get(3 * k + 1, T[o]), q->get(3 * k + 2, T[o])) * (o == 0 ? 1.0 : o == 1 ? sc : sc * sc); };
      const V3 x = vec(0, 0), t = vec(0, 1), tt = vec(0, 2); const double l = norm(t); const V3 tn = t * (1 / l); std::vector<double> df(np); std::vector<V3> dtn(np); R.f.push_back(f); R.interval.push_back((int)i); R.w.push_back(z.second * h * l); for (int k = 0; k < 3; k++) R.x.push_back(x[k]), R.t.push_back(tn[k]);
      for (int k = 0; k < np; k++) { df[k] = c[i].d[k] + (c[i + 1].d[k] - c[i].d[k]) * z.first; const V3 dt = vec(1 + k, 1) + tt * df[k], dx = vec(1 + k, 0) + t * df[k]; dtn[k] = (dt - tn * dot(tn, dt)) * (1 / l); R.dw.push_back(z.second * ((c[i + 1].d[k] - c[i].d[k]) * l + h * dot(tn, dt))); for (int j = 0; j < 3; j++) R.dx.push_back(dx[j]), R.dt.push_back(dtn[k][j]); }
      std::vector<Vec3<D8>> first; for (size_t b = 0; b < s.size(); b++) { const EdgeSide &y = s[b]; auto &O = R.side[b]; const Arc &a = arc_at(y, f); const double sg = y.f->uses[y.use].rev ? -1 : 1, sa = 2 / (a.fb - a.fa); double A[2][M]; Arc::basis(a.x_of(f), 1, A); const V2 p{a.get(0, A[0]), a.get(1, A[0])}; O.uv.push_back(p.u); O.uv.push_back(p.v); O.el.push_back(el[2 * b]); O.el.push_back(el[2 * b + 1]);
        const size_t P = std::max<size_t>(1, E.size()); for (size_t ps = 0; ps < P; ps++) { D8 U(p.u), V(p.v); Vec3<D8> t8 = Vec3<D8>(tn); const int k0 = (int)ps * NP, nk = std::min(NP, np - k0); for (int k = 0; k < nk; k++) { U.d[k] = a.get(2 + 2 * (k0 + k), A[0]) + a.get(0, A[1]) * sa * df[k0 + k]; V.d[k] = a.get(3 + 2 * (k0 + k), A[0]) + a.get(1, A[1]) * sa * df[k0 + k]; for (int j = 0; j < 3; j++) t8[j].d[k] = dtn[k0 + k][j]; O.duv.push_back(U.d[k]); O.duv.push_back(V.d[k]); }
          Vec3<D8> N8; if (E.empty()) N8 = Vec3<D8>(y.f->S.normal(p.u, p.v)); else N8 = y.f->dS[ps].normal(U, V); const Vec3<D8> co = unit(cross(t8, N8)) * D8(sg); if (b == 0) first.push_back(co); D8 an(0.0); if (b) { an = atan2(dot(t8, cross(first[ps], co)), dot(first[ps], co)); if (an.v < -1e-9) an = an + D8(2 * PI); }
          if (ps == 0) { for (int j = 0; j < 3; j++) O.nor.push_back(N8[j].v), O.con.push_back(co[j].v); O.ang.push_back(an.v); } for (int k = 0; k < nk; k++) { for (int j = 0; j < 3; j++) O.dnor.push_back(N8[j].d[k]), O.dcon.push_back(co[j].d[k]); O.dang.push_back(an.d[k]); } } } } }
  R.n = (int)R.f.size(); return R; }

// ---------------------------------------------------------------- Python
namespace py = pybind11;
namespace {
template <class T> py::array_t<T> array(const std::vector<T> &v, std::vector<py::ssize_t> shape) { py::array_t<T> a(shape); if ((size_t)a.size() != v.size()) throw std::logic_error("shape of an array"); std::copy(v.begin(), v.end(), a.mutable_data()); return a; }
py::array_t<double> rates_last(const std::vector<double> &v, py::ssize_t n, py::ssize_t np, py::ssize_t c) {      // [point][parameter][component] to parameters last
  std::vector<py::ssize_t> s{n}; if (c > 1) s.push_back(c); s.push_back(np); py::array_t<double> a(s); double *r = a.mutable_data(); for (py::ssize_t i = 0; i < n; i++) for (py::ssize_t k = 0; k < np; k++) for (py::ssize_t j = 0; j < c; j++) r[(i * c + j) * np + k] = v[(i * np + k) * c + j]; return a; }
}  // namespace
void bind_spline_face(py::module_ &mod) {
  using A = py::array_t<double, py::array::c_style | py::array::forcecast>;
  py::class_<SplineFace>(mod, "SplineFace").def(py::init<const Model &, int, double, bool>(), py::keep_alive<1, 2>())
    .def_readonly("kind", &SplineFace::kind).def_readonly("error", &SplineFace::error).def_readonly("exact", &SplineFace::exact).def_readonly("whole", &SplineFace::whole).def_readonly("leaving", &SplineFace::leaving)
    .def_property_readonly("degrees", [](const SplineFace &s) { return py::make_tuple(s.S.pu, s.S.pv); }).def_property_readonly("knots", [](const SplineFace &s) { return py::make_tuple(array(*s.S.ku, {(py::ssize_t)s.S.ku->size()}), array(*s.S.kv, {(py::ssize_t)s.S.kv->size()})); })
    .def_property_readonly("net", [](const SplineFace &s) { const py::ssize_t a = s.S.nu, b = s.S.nv, np = s.np; py::array_t<double> P({a, b, (py::ssize_t)3}), W({a, b}), dP({a, b, (py::ssize_t)3, np}), dW({a, b, np}); std::fill(dW.mutable_data(), dW.mutable_data() + dW.size(), 0.0);
        for (py::ssize_t i = 0; i < a * b; i++) { W.mutable_data()[i] = s.S.w.empty() ? 1 : s.S.w[i]; for (int j = 0; j < 3; j++) { P.mutable_data()[3 * i + j] = s.S.cp[i][j]; for (int k = 0; k < np; k++) dP.mutable_data()[(3 * i + j) * np + k] = s.dS[k / NP].cp[i][j].d[k % NP]; } for (int k = 0; k < np; k++) if (!s.dS[k / NP].w.empty()) dW.mutable_data()[i * np + k] = s.dS[k / NP].w[i].d[k % NP]; } return py::make_tuple(P, W, dP, dW); })
    .def_property_readonly("poles", [](const SplineFace &s) { return std::vector<bool>(s.pole, s.pole + 4); }).def_property_readonly("uses", [](const SplineFace &s) { py::list r; for (size_t i = 0; i < s.uses.size(); i++) r.append(py::make_tuple(s.uses[i].e, s.uses[i].rev, s.uses[i].loop, s.side[i], s.uses[i].slit)); return r; })
    .def("evaluate", [](const SplineFace &s, A uv, int o, bool rates) { const py::ssize_t n = uv.shape(0), c = o == 0 ? 1 : o == 1 ? 3 : 6, np = rates ? s.np : 0; const double *q = uv.data(); py::array_t<double> X({n, c, (py::ssize_t)3}), D({n, c, (py::ssize_t)3, np}); static const int id[6][2] = {{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}};
        for (py::ssize_t i = 0; i < n; i++) { V3 A[3][3]; s.S.derivs(q[2 * i], q[2 * i + 1], o, A); for (int a = 0; a < c; a++) for (int j = 0; j < 3; j++) X.mutable_data()[(i * c + a) * 3 + j] = A[id[a][0]][id[a][1]][j];
          for (int p = 0; p * NP < np; p++) { Vec3<D8> B[3][3]; s.dS[p].derivs(q[2 * i], q[2 * i + 1], o, B); for (int a = 0; a < c; a++) for (int j = 0; j < 3; j++) for (int k = 0; k < NP && p * NP + k < np; k++) D.mutable_data()[((i * c + a) * 3 + j) * np + p * NP + k] = B[id[a][0]][id[a][1]][j].d[k]; } } return py::make_tuple(X, D); })
    .def("along", [](const SplineFace &s, int use, A f) { const py::ssize_t n = f.size(), np = s.np; std::vector<double> uv, t, r; const Use &u = s.uses.at(use); for (py::ssize_t i = 0; i < n; i++) { const double x = f.data()[i]; const Arc *a = &s.arcs[u.first]; for (int k = u.first; k < u.first + u.count; k++) if ((x - s.arcs[k].fa) * (x - s.arcs[k].fb) <= 0) a = &s.arcs[k]; double T[2][M]; Arc::basis(a->x_of(x), 1, T); const double sc = 2 / (a->fb - a->fa); for (int d = 0; d < 2; d++) uv.push_back(a->get(d, T[0])), t.push_back(a->get(d, T[1]) * sc); for (int k = 0; k < np; k++) for (int d = 0; d < 2; d++) r.push_back(a->get(2 + 2 * k + d, T[0])); } return py::make_tuple(array(uv, {n, 2}), array(t, {n, 2}), rates_last(r, n, np, 2)); })
    .def("rule", [](const SplineFace &s, const std::vector<double> &u, const std::vector<double> &v, int deg, double tol, bool points) { CutRule R; { py::gil_scoped_release g; R = s.rule(u, v, deg, tol, points); } const py::ssize_t n = (py::ssize_t)R.w.size(), b = (py::ssize_t)R.bel.size(); py::dict d; d["status"] = array(R.status, {R.nu, R.nv}); if (points) { d["uv"] = array(R.uv, {n, 2}); d["w"] = array(R.w, {n}); d["start"] = array(R.start, {(py::ssize_t)R.start.size()}); d["error"] = array(R.err, {R.nu, R.nv}); d["outline_uv"] = array(R.buv, {b, 2}); d["outline_rate"] = array(R.rate, {b, s.np}); d["outline_element"] = array(R.bel, {b}); } return d; });
  mod.def("edge_rule", [](const Model &m, int e, const py::list &sides, int n) { std::vector<EdgeSide> s; for (auto h : sides) { auto t = h.cast<py::tuple>(); s.push_back({t[0].cast<const SplineFace *>(), t[1].cast<int>(), t[2].cast<std::vector<double>>(), t[3].cast<std::vector<double>>()}); } const EdgeRule R = edge_rule(m, e, s, n); const py::ssize_t N = R.n, np = (py::ssize_t)m.g.params.size(); py::dict d; d["f"] = array(R.f, {N}); d["interval"] = array(R.interval, {N}); d["w"] = array(R.w, {N}); d["x"] = array(R.x, {N, 3}); d["t"] = array(R.t, {N, 3}); d["d_w"] = rates_last(R.dw, N, np, 1); d["d_x"] = rates_last(R.dx, N, np, 3); d["d_t"] = rates_last(R.dt, N, np, 3);
      py::list l; for (auto &q : R.side) { py::dict z; z["uv"] = array(q.uv, {N, 2}); z["element"] = array(q.el, {N, 2}); z["normal"] = array(q.nor, {N, 3}); z["conormal"] = array(q.con, {N, 3}); z["angle"] = array(q.ang, {N}); z["d_uv"] = rates_last(q.duv, N, np, 2); z["d_normal"] = rates_last(q.dnor, N, np, 3); z["d_conormal"] = rates_last(q.dcon, N, np, 3); z["d_angle"] = rates_last(q.dang, N, np, 1); l.append(z); } d["sides"] = l; return d; }); }
}  // namespace sc
