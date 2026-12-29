#include <functional>
#include "topo.hpp"
#include <set>
namespace sc {
// ---------------------------------------------------------------- small symmetric pseudo-inverse (Jacobi)
void pinv_solve(double A[3][3], double B[3][3], double cut) {
  { const double c0 = A[1][1] * A[2][2] - A[1][2] * A[1][2], c1 = A[0][2] * A[1][2] - A[0][1] * A[2][2], c2 = A[0][1] * A[1][2] - A[0][2] * A[1][1], D = A[0][0] * c0 + A[0][1] * c1 + A[0][2] * c2, tr = A[0][0] + A[1][1] + A[2][2];
    if (D > 1e-4 * tr * tr * tr) {                          // well conditioned (all eigenvalues above 1e-4 of the largest): the plain inverse
      const double q = 1 / D; B[0][0] = c0 * q; B[0][1] = B[1][0] = c1 * q; B[0][2] = B[2][0] = c2 * q; B[1][1] = (A[0][0] * A[2][2] - A[0][2] * A[0][2]) * q; B[1][2] = B[2][1] = (A[0][1] * A[0][2] - A[0][0] * A[1][2]) * q; B[2][2] = (A[0][0] * A[1][1] - A[0][1] * A[0][1]) * q; return; } }
  // Rank 2 up to rounding, as for a point of an edge between two surfaces that cross at a clear angle: with the unit vector w that A maps to 0 the pseudoinverse is (A + s w w^T)^-1 - w w^T / s.
  { double C[3][3] = {{A[1][1] * A[2][2] - A[1][2] * A[1][2], A[0][2] * A[1][2] - A[0][1] * A[2][2], A[0][1] * A[1][2] - A[0][2] * A[1][1]}, {0, A[0][0] * A[2][2] - A[0][2] * A[0][2], A[0][1] * A[0][2] - A[0][0] * A[1][2]}, {0, 0, A[0][0] * A[1][1] - A[0][1] * A[0][1]}}; C[1][0] = C[0][1]; C[2][0] = C[0][2]; C[2][1] = C[1][2];
    const double D = A[0][0] * C[0][0] + A[0][1] * C[0][1] + A[0][2] * C[0][2], M = C[0][0] + C[1][1] + C[2][2], tr = A[0][0] + A[1][1] + A[2][2];
    if (M > 1e-2 * tr * tr && std::fabs(D) <= 1e-15 * tr * M) {
      const int k = C[0][0] >= C[1][1] && C[0][0] >= C[2][2] ? 0 : C[1][1] >= C[2][2] ? 1 : 2; const double l = 1 / std::sqrt(C[k][0] * C[k][0] + C[k][1] * C[k][1] + C[k][2] * C[k][2]), w[3] = {C[k][0] * l, C[k][1] * l, C[k][2] * l}, h = 0.5 * tr; double a[3][3]; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) a[i][j] = A[i][j] + h * w[i] * w[j];
      const double c0 = a[1][1] * a[2][2] - a[1][2] * a[1][2], c1 = a[0][2] * a[1][2] - a[0][1] * a[2][2], c2 = a[0][1] * a[1][2] - a[0][2] * a[1][1], q = 1 / (a[0][0] * c0 + a[0][1] * c1 + a[0][2] * c2), z = 1 / h;
      B[0][0] = c0 * q - w[0] * w[0] * z; B[0][1] = B[1][0] = c1 * q - w[0] * w[1] * z; B[0][2] = B[2][0] = c2 * q - w[0] * w[2] * z; B[1][1] = (a[0][0] * a[2][2] - a[0][2] * a[0][2]) * q - w[1] * w[1] * z; B[1][2] = B[2][1] = (a[0][1] * a[0][2] - a[0][0] * a[1][2]) * q - w[1] * w[2] * z; B[2][2] = (a[0][0] * a[1][1] - a[0][1] * a[0][1]) * q - w[2] * w[2] * z; return; } }
  double a[3][3], q[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) a[i][j] = A[i][j];
  for (int sw = 0; sw < 30; sw++) { double off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2]; if (off < 1e-300) break;
    for (int i = 0; i < 2; i++) for (int j = i + 1; j < 3; j++) { if (std::fabs(a[i][j]) < 1e-300) continue;
      double th = (a[j][j] - a[i][i]) / (2 * a[i][j]), t = (th >= 0 ? 1 : -1) / (std::fabs(th) + std::sqrt(th * th + 1)), c = 1 / std::sqrt(t * t + 1), s = t * c;
      for (int k = 0; k < 3; k++) { double x = a[k][i], y = a[k][j]; a[k][i] = c * x - s * y; a[k][j] = s * x + c * y; }
      for (int k = 0; k < 3; k++) { double x = a[i][k], y = a[j][k]; a[i][k] = c * x - s * y; a[j][k] = s * x + c * y; }
      for (int k = 0; k < 3; k++) { double x = q[k][i], y = q[k][j]; q[k][i] = c * x - s * y; q[k][j] = s * x + c * y; } } }
  double mx = std::max({a[0][0], a[1][1], a[2][2]});
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { B[i][j] = 0; for (int k = 0; k < 3; k++) if (a[k][k] > cut * mx) B[i][j] += q[i][k] * q[j][k] / a[k][k]; } }
template <class P> static Vec3<P> apply(const double B[3][3], const Vec3<P> &g) {
  Vec3<P> r; for (int i = 0; i < 3; i++) r[i] = g.x * P(B[i][0]) + g.y * P(B[i][1]) + g.z * P(B[i][2]); return r; }

// ---------------------------------------------------------------- Eval
template <class P> Eval<P>::Eval(const Model &m_, const std::vector<P> &pv, Eval<double> *b) : m(m_), base(b) {
  x.reserve(m.g.n.size()); grow(pv); }
template <class P> void Eval<P>::grow(const std::vector<P> &pv) {
  if (now || growing) return; growing = true;      // geometry only refers to nodes created before it, so x can be used while it grows
  while (x.size() < m.g.n.size()) { const auto q = m.g.n[x.size()]; switch (q.op) {
      case Op::Param: x.push_back(np < pv.size() ? pv[np] : P(m.g.x[x.size()])); np++; break;      /* parameters newer than a mesh keep their value */ case Op::Const: x.push_back(P(q.c)); break;
      case Op::VCoord: { P r = vertex(q.a)[q.b]; x.push_back(r); break; } case Op::ECoord: { P r = edge(q.a, q.c)[q.b]; x.push_back(r); break; }
      case Op::Sum: x.push_back(m.g.total<P>(q, [&](int i) -> const P & { return x[i]; })); break;
      default: x.push_back(Graph::apply<P>(q.op, x[q.a], q.b >= 0 ? x[q.b] : P(q.c))); } }
  growing = false; }
template <> Eval<double> &Eval<double>::b0() { return *this; }
template <class P> Eval<double> &Eval<P>::b0() { return *base; }
template <class P> const Surf<P> &Eval<P>::surf(int i) {
  auto it = cs.find(i); if (it != cs.end()) return it->second; grow();
  return cs.emplace(i, m.surfs[i].map(ExprEval<P>{&x})).first->second; }
template <class P> const Curve<P> &Eval<P>::curve(int i) {
  auto it = cc.find(i); if (it != cc.end()) return it->second; grow();
  return cc.emplace(i, m.curves[i].map(ExprEval<P>{&x})).first->second; }

struct Normal3 { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}; void add(const V3 &n) { for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; } };
template <class P> static void surf_row(Eval<P> &E, int s, const V3 &X, Normal3 &N, Vec3<P> &g, V2 *guess = nullptr, bool *has = nullptr) {
  const Surf<double> &s0 = E.b0().surf(s); if constexpr (std::is_same<P, double>::value) { V3 n; double d; if (upright(s0, X, n, d)) { N.add(n); g += n * d; return; } }
  V2 c = project(s0, X, has && *has && s0.type == ST::Nurbs ? guess : nullptr); if (has) *guess = c, *has = true; V3 n = s0.normal(c.u, c.v); if (!(dot(n, n) > 0.5)) return;
  Vec3<P> r = Vec3<P>(X) - Proj<P>::fixed(E.surf(s), c); N.add(n); g += Vec3<P>(n) * dot(Vec3<P>(n), r); }
template <class P> static void curve_row(Eval<P> &E, int k, const V3 &X, Normal3 &N, Vec3<P> &g) {
  const Curve<double> &c0 = E.b0().curve(k); double t = project(c0, X); V3 d = unit(c0.d1(t)), a = unit(std::fabs(d.x) < 0.6 ? cross(d, V3(1, 0, 0)) : cross(d, V3(0, 1, 0))), b = cross(d, a);
  Vec3<P> r = Vec3<P>(X) - E.curve(k).template eval<P>(P(t)); for (V3 n : {a, b}) { N.add(n); g += Vec3<P>(n) * dot(Vec3<P>(n), r); } }
// Newton iteration until the next step would be below rounding: with quadratic convergence that step is d (d / d_before)^2.
// Surfaces that meet at an angle of 1e-2 to 1e-3 blur their curve by rounding divided by this angle: steps of this size that get no smaller are noise (at a double root they still halve). Beside a contact, at
// smaller angles, all steps are done: the result decides there whether the surfaces cross.
static thread_local long steps = 0, lost = 0;      // made by settle(), and points that still moved by more than 1e-6 at the end (beside a contact rounding moves them, by less): work that does not depend on the computer
long points_lost() { return lost; }
template <class F> static V3 settle(V3 X, F step) { const double sc = 1e-15 * (1 + norm(X)); double before = 1e300; for (int k = 0; k < 40; k++) { steps++; const V3 Y = step(X); const double d = norm(Y - X); X = Y; if (d < sc || (k && d * (d / before) * (d / before) < 0.01 * sc) || (k > 1 && d > 0.9 * before && d < 300 * sc)) return X; before = d; } lost += before > 1e9 * sc; return X; }
template <class P> const Vec3<P> &Eval<P>::vertex(int i) {
  auto it = cv.find(i); if (it != cv.end()) return it->second; grow(); const Vertex &q = m.V[i]; Vec3<P> R;
  if (q.pt >= 0) R = ExprEval<P>{&x}(m.points[q.pt]);
  else if (q.curves.empty() && q.surfs.empty()) R = Vec3<P>(q.x);
  else {
    auto step = [&](const V3 &X) { Normal3 N; Vec3<P> g; for (int s : q.surfs) surf_row(*this, s, X, N, g); for (int c : q.curves) curve_row(*this, c, X, N, g);
      double B[3][3]; pinv_solve(N.A, B); return Vec3<P>(X) - apply(B, g); };
    if constexpr (std::is_same<P, double>::value) R = settle(q.x, step);
    else R = step(base->vertex(i)); }
  return cv.emplace(i, R).first->second; }
static void guide(const Edge &e, double f, V3 &X, V3 &t) {
  int n = (int)e.poly.size(), k = int(std::upper_bound(e.pf.begin(), e.pf.end(), f) - e.pf.begin()) - 1; k = std::max(0, std::min(n - 2, k));
  double w = (f - e.pf[k]) / (e.pf[k + 1] - e.pf[k]); X = e.poly[k] * (1 - w) + e.poly[k + 1] * w;
  auto tg = [&](int i) { return i == 0 ? unit(e.poly[1] - e.poly[0]) : i == n - 1 ? unit(e.poly[n - 1] - e.poly[n - 2]) : [&] { const V3 a = unit(e.poly[i] - e.poly[i - 1]), b = unit(e.poly[i + 1] - e.poly[i]); return dot(a, b) < 0.3 && std::min(e.pf[i] - e.pf[i - 1], e.pf[i + 1] - e.pf[i]) < 1e-3 ? (i == k ? b : a) : unit(a + b); }(); };      // at a hairpin turn, with a short piece across, each piece has its own direction
  t = unit(tg(k) * (1 - w) + tg(k + 1) * w); }
// Where two surfaces have the same normal in a point inside an edge, as at a contact of third order, they do not say where their curve is: it is interpolated in the plane through G across t
// from the points of the polyline nearby, three on either side, that lie where the surfaces do say it.
// Sine of the angle between two surfaces below which rounding moves a point of their curve sideways by more than 1e-9 of the edge, far from the origin.
static double blurred(const Edge &e, const V3 &X) { return 2e-7 * norm(X) / (e.len + 1e-300); }
// det: square of this sine. Is a place this far from the interpolated one farther away than rounding could move it? Then the surfaces are right.
static bool clear(double det, const V3 &d, const V3 &X) { return norm(d) * std::sqrt(det) > 1e-15 * norm(X); }
// Surfaces that are nearly the same have a small angle along the whole of their curve: top, the largest one, is the measure then.
static bool between(const Model &m, const Edge &e, std::vector<char> &apart, double &top, int k, const V3 &G, const V3 &t, V3 &X) {      // apart: is the angle between the surfaces at a corner large enough? (0: not known yet)
  const auto &A = m.ev().surf(e.s1), &B = m.ev().surf(e.s2); std::vector<int> at; if (apart.size() != e.poly.size()) apart.assign(e.poly.size(), 0); auto angle = [&](int i) { const V2 a = project(A, e.poly[i]), b = project(B, e.poly[i]); return norm(cross(A.normal(a.u, a.v), B.normal(b.u, b.v))); };
  double least = std::max(3e-5, blurred(e, G)); if (top < 0) { top = 0; for (int i = 1; i + 1 < (int)e.poly.size() && top <= 10 * least; i++) top = std::max(top, angle(i)); } least = std::min(least, 0.1 * top); auto good = [&](int i) { if (!apart[i]) apart[i] = angle(i) > least ? 2 : 1; return apart[i] == 2; };
  const int last = (int)e.poly.size() - 1; int c = 0; for (int i = k; i >= std::max(0, k - 9) && c < 3; i--) if (good(i) || i == 0) at.push_back(i), c++;      /* a curve is smooth up to its vertex */
  const size_t below = at.size(); c = 0; for (int i = k + 1; i <= std::min(last, k + 10) && c < 3; i++) if (good(i) || i == last) at.push_back(i), c++;
  if (at.size() < 4 || below < 1 || at.size() == below || (below < 2 && at[0] != 0) || (at.size() < below + 2 && at[below] != last)) return false;
  auto P = [&](double f) { V3 r(0, 0, 0); for (int i : at) { double w = 1; for (int j : at) if (j != i) w *= (f - e.pf[j]) / (e.pf[i] - e.pf[j]); r = r + e.poly[i] * w; } return r; };
  double f0 = e.pf[k], f1 = e.pf[k + 1], d0 = dot(P(f0) - G, t), d1 = dot(P(f1) - G, t); for (int it = 0; it < 20 && d1 != d0 && std::fabs(d1) > 1e-15 * e.len; it++) { const double f = f1 - d1 * (f1 - f0) / (d1 - d0); f0 = f1; d0 = d1; f1 = f; d1 = dot(P(f) - G, t); }
  X = P(f1); return norm(X - G) < norm(e.poly[k + 1] - e.poly[k]); }
// The point in the plane through G across t of the curve through the points P, which are given over their places u along the direction T.
static V3 through(const std::vector<double> &u, const std::vector<V3> &P, const V3 &T, const V3 &G, const V3 &t) {
  auto at = [&](double x) { V3 r(0, 0, 0); for (size_t i = 0; i < u.size(); i++) { double w = 1; for (size_t j = 0; j < u.size(); j++) if (j != i) w *= (x - u[j]) / (u[i] - u[j]); r = r + (P[i] - P[0]) * w; } return P[0] + r; };
  const double L = u.back(); double x0 = dot(G - P[0], T), x1 = x0 + 1e-3 * L, d0 = dot(at(x0) - G, t), d1 = dot(at(x1) - G, t); for (int it = 0; it < 20 && d1 != d0 && std::fabs(d1) > 1e-15 * L; it++) { const double x = x1 - d1 * (x1 - x0) / (d1 - d0); if (!(std::fabs(x) < 3 * L)) break; x0 = x1; d0 = d1; x1 = x; d1 = dot(at(x) - G, t); }
  return at(x1); }
template <class P> Vec3<P> Eval<P>::edge(int i, double f, bool limit) {
  const Edge &e = m.E[i]; if (!limit || e.curve < 0) { if (f <= 0) return vertex(e.v0); if (f >= 1) return vertex(e.v1); }
  if (e.curve >= 0) { auto it = ce.find(i);
    if (it == ce.end()) { const Vec3<P> &A = vertex(e.v0), &B = vertex(e.v1); const Curve<double> &c0 = b0().curve(e.curve); Ends q; q.a = Proj<P>::t(curve(e.curve), c0, A, &e.t0); q.b = Proj<P>::t(curve(e.curve), c0, B, &e.t1); it = ce.emplace(i, q).first; }
    const Ends &q = it->second; return curve(e.curve).template eval<P>(q.a + (q.b - q.a) * P(f)); }
  auto it = cx.find(i); if (it == cx.end()) { const Vec3<P> A = vertex(e.v0), B = vertex(e.v1); it = cx.emplace(i, Cross()).first; it->second.da = A - Vec3<P>(m.V[e.v0].x); it->second.db = B - Vec3<P>(m.V[e.v1].x); }
  Cross &q = it->second;
  V3 X0, t; if (e.fit) { const double w = e.fit->t0 + (e.fit->t1 - e.fit->t0) * f; X0 = e.fit->template eval<double>(w); if (std::is_same<P, double>::value && now) return Vec3<P>(X0); t = unit(e.fit->d1(w)); } else guide(e, f, X0, t);
  Vec3<P> G = Vec3<P>(X0) + q.da * P(1 - f) + q.db * P(f);
  const bool exact = !std::is_same<P, double>::value && m.surfs[e.s1].type != ST::Nurbs && m.surfs[e.s2].type != ST::Nurbs;
  double cut = exact ? 1e-11 : 1e-9, det = 1; auto step = [&](const V3 &X) { Normal3 N; Vec3<P> g; surf_row(*this, e.s1, X, N, g, &q.g[0], &q.has[0]); surf_row(*this, e.s2, X, N, g, &q.g[1], &q.has[1]); N.add(t); g += Vec3<P>(t) * dot(Vec3<P>(t), Vec3<P>(X) - G);
    // Next to a point where the surfaces touch, as at the end of a shallow mitre of two fillets, they nearly have a common normal. Derivatives need the weak direction there; positions
    // and spline surfaces, which are tangent to their neighbours only up to 1e-6, do without it.
    double B[3][3]; pinv_solve(N.A, B, cut); if ((std::is_same<P, double>::value)) { const auto &A = N.A; det = A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]); } return Vec3<P>(X) - apply(B, g); };
  if constexpr (std::is_same<P, double>::value) {
    const bool free = m.surfs[e.s1].type != ST::Nurbs && m.surfs[e.s2].type != ST::Nurbs; const int n = (int)e.pf.size(), k = std::max(0, std::min(n - 2, int(std::upper_bound(e.pf.begin(), e.pf.end(), f) - e.pf.begin()) - 1));
    const double h = 0.25 * (e.pf[k + 1] - e.pf[k]) * e.len; const Surf<double> &A = surf(e.s1), &B = surf(e.s2);
    auto cross_at = [&](const V3 &Y, V3 &a, V3 &b, double &da, double &db) { if (!upright(A, Y, a, da)) { const V2 c = project(A, Y); a = A.normal(c.u, c.v); da = dot(Y - A.eval<double>(c.u, c.v), a); } if (!upright(B, Y, b, db)) { const V2 c = project(B, Y); b = B.normal(c.u, c.v); db = dot(Y - B.eval<double>(c.u, c.v), b); } return norm(cross(a, b)); };
    auto sine = [&](const V3 &Y) { V3 a, b; double x, y; return cross_at(Y, a, b, x, y); };
    // Spline surfaces tangent to each other by construction are so up to 1e-6 only: the weak direction counts above that, or everywhere if they have a real angle somewhere on the curve.
    // Asked where the angle is small for the first time.
    bool real = free || q.real > 0; double weak = real ? 1e-13 : 2e-11;
    auto differ = [&] { if (q.real < 0) { q.real = 0; for (int j = 1; j < 6 && !q.real; j++) q.real = sine(e.poly[std::max(1, std::min(n - 2, j * (n - 1) / 6))]) > 1e-4; } real = q.real > 0; weak = real ? 1e-13 : 2e-11; return real; };
    auto in = [&](const typename Cross::Zone &z) { cut = z.cut; const V3 X = settle(through(z.u, z.at, z.T, G, t), step); cut = weak; return X; };
    auto zone = [&](V3 &Z) { for (auto &z : q.zones) if (!z.u.empty() && f > z.a && f < z.b) { Z = in(z); return true; } return false; };
    auto sure = [&] { return std::any_of(q.zones.begin(), q.zones.end(), [&](const typename Cross::Zone &z) { return z.u.empty() && f >= z.a && f <= z.b; }); };
    auto stretch = [&](const V3 &X, V3 &Z) { double least = std::max(1e-5, blurred(e, G));
      if (real && det < 2 * least * least && !q.busy && f > 1e-6 && f < 1 - 1e-6 && sine(X) < least && std::none_of(q.zones.begin(), q.zones.end(), [&](const typename Cross::Zone &z) { return f >= z.a && f <= z.b; })) {
        // The whole stretch around f where the angle is too small, and three points of the curve on either side of it: a smooth curve through these joins the ends of the stretch without
        // a step, whatever rounding does in between. If the surfaces contradict it where they can, the curve turns inside of the stretch, and a shorter one is tried, around the place
      // with the smallest angle. Where none does it the curve turns sharply, and the points of the surfaces hold.
        q.busy = true; if (q.top < 0) { q.top = 0; for (int i = 1; i + 1 < n && q.top <= 10 * least; i++) q.top = std::max(q.top, sine(e.poly[i])); } least = std::min(least, 0.1 * q.top); 
        auto raw = [&](double g) { return edge(i, g); }; typename Cross::Zone best, fits; best.a = best.b = f; best.cut = 0; double c = f, low = sine(X); int kc = k;
        for (int turn = 0; turn < 4; turn++, least *= 0.3) { best.cut = least; if (low >= least) break; typename Cross::Zone z; double ends[2]; bool open[2] = {false, false};
          for (int s = 0; s < 2; s++) { double in = c, out = c; bool found = false; for (int j = s ? kc + 1 : kc; j >= 0 && j < n; j += s ? 1 : -1) { out = e.pf[j]; if (j > 0 && j < n - 1 && sine(e.poly[j]) >= least) { found = true; break; } if (j > 0 && j < n - 1) in = out; }
            if (!found) for (double w : {0.5, 0.25, 0.1}) { const double g = in + (out - in) * (1 - w); if (sine(raw(g)) >= least) { out = g; found = true; break; } }
            if (found) for (int it = 0; it < 7 && std::fabs(out - in) > 1e-2 * std::fabs(out - c); it++) { const double g = 0.5 * (in + out); (sine(raw(g)) >= least ? out : in) = g; } else open[s] = true; ends[s] = out; }
          z.a = ends[0]; z.b = ends[1]; best.a = std::min(best.a, z.a); best.b = std::max(best.b, z.b); if (!(z.b > z.a)) break; std::vector<double> at;
          for (int s = 0; s < 2; s++) { const double r = s ? 1 - z.b : z.a, d = std::min(0.4 * (z.b - z.a), 0.45 * r); if (open[s]) at.push_back(ends[s]); else for (int j = 0; j < 3; j++) at.push_back(ends[s] + (s ? d : -d) * j); }
          std::sort(at.begin(), at.end()); if (at.size() < 4) break; for (double g : at) z.at.push_back(raw(g)); z.T = z.at.back() - z.at[0]; if (!(norm(z.T) > 0)) break; z.T = unit(z.T); for (auto &Y : z.at) z.u.push_back(dot(Y - z.at[0], z.T)); z.cut = std::min(1e-3, std::max(1e-9, 4 * least * least));
          bool good = true; for (size_t j = 0; j + 1 < z.u.size(); j++) good = good && z.u[j + 1] - z.u[j] > 0.3 * norm(z.at[j + 1] - z.at[j]);
          const double keep = z.cut; low = 1e300; for (int j = 1; j < 8; j++) { const V3 Y = raw(z.a + (z.b - z.a) * j / 8), I = through(z.u, z.at, z.T, Y, z.T); const double si = sine(Y); if (si < low) low = si, c = z.a + (z.b - z.a) * j / 8; const V3 d = I - Y; V3 a, b; double x, y; cross_at(I, a, b, x, y); if (si > 0.1 * least && norm(d) * si > 1e-14 * (norm(Y) + e.len) && norm(d) > 1e-9 * e.len) good = false; } z.cut = keep;
          kc = std::max(0, std::min(n - 2, int(std::upper_bound(e.pf.begin(), e.pf.end(), c) - e.pf.begin()) - 1)); if (good) { z.cut = keep; fits = z; break; } }
        if (fits.u.empty()) best.a = std::min(best.a, e.pf[k]), best.b = std::max(best.b, e.pf[k + 1]); q.zones.push_back(best); if (!fits.u.empty()) q.zones.push_back(fits); q.busy = false; return zone(Z); }
        return false; };
    // Where the surfaces cross at a clear angle: Newton's method for the point and its places on spline surfaces at once. A step meets the plane through G and two tangent planes and needs no
    // projection; settle() projects in every step. False if the place is not known well enough before, or if anything is unusual.
    auto direct = [&](V3 &X) {
      const Surf<double> *S[2] = {&A, &B}; V2 c[2]; const double w = (f - e.pf[k]) / (e.pf[k + 1] - e.pf[k]), w2 = w * (1 - w);
      if (q.piece != k) {      // height of the curve above the chord over w (1 - w), from second differences of the points: the start must not depend on what was asked before
        q.piece = k; V3 sum; int count = 0; for (int j = std::max(1, k); j <= std::min(n - 2, k + 1); j++, count++) sum += ((e.poly[j + 1] - e.poly[j]) * (1 / (e.pf[j + 1] - e.pf[j])) - (e.poly[j] - e.poly[j - 1]) * (1 / (e.pf[j] - e.pf[j - 1]))) * (1 / (e.pf[j + 1] - e.pf[j - 1])); const double z = e.pf[k + 1] - e.pf[k]; q.bulge = count ? sum * (-z * z / count) : V3(); if (!(norm(q.bulge) <= norm(e.poly[k + 1] - e.poly[k]))) q.bulge = V3(); }
      X = G + q.bulge * w2; for (int j = 0; j < 2; j++) { if (S[j]->type != ST::Nurbs) continue; const auto it = m.euv.find((long long)(j ? e.s2 : e.s1) << 32 | (unsigned)i);
        if (it != m.euv.end() && (int)it->second.size() == n) c[j] = it->second[k] * (1 - w) + it->second[k + 1] * w; else if (q.has[j]) c[j] = q.g[j]; else return false; }
      const double sc = 1e-15 * (1 + norm(G)); double before = 1e300; for (int it = 0; it < 12; it++) { V3 o[2], Y[2], u[2], v[2]; double r[2]; for (int j = 0; j < 2; j++) { if (S[j]->type != ST::Nurbs) { if (!upright(*S[j], X, o[j], r[j])) return false; continue; }
          S[j]->d1(c[j].u, c[j].v, Y[j], u[j], v[j]); const V3 w = cross(u[j], v[j]); const double l = norm(w); if (!(l > 1e-6 * norm(u[j]) * norm(v[j]))) return false; o[j] = w * (1 / l); r[j] = dot(o[j], X - Y[j]); }
        const V3 a = cross(o[0], o[1]); const double D = dot(t, a); if (!(std::fabs(D) > 0.1)) return false; const V3 d = (cross(o[1], t) * r[0] + cross(t, o[0]) * r[1] + a * dot(t, X - G)) * (1 / D); X = X - d; double l = norm(d); if (!(norm(X - G) <= h)) return false;
        for (int j = 0; j < 2; j++) if (S[j]->type == ST::Nurbs) { const V3 z = X - Y[j]; const double far = norm(z), uu = dot(u[j], u[j]), uv = dot(u[j], v[j]), vv = dot(v[j], v[j]), x = dot(z, u[j]), y = dot(z, v[j]), g = uu * vv - uv * uv; if (far > h) return false; l = std::max(l, far);
          c[j] = {c[j].u + (x * vv - y * uv) / g, c[j].v + (y * uu - x * uv) / g}; if (!(c[j].u >= (*S[j]->ku)[S[j]->pu] && c[j].u <= (*S[j]->ku)[S[j]->nu] && c[j].v >= (*S[j]->kv)[S[j]->pv] && c[j].v <= (*S[j]->kv)[S[j]->nv])) return false; }
        if (l < sc || (it && l * (l / before) * (l / before) < 0.01 * sc)) { det = D * D; for (int j = 0; j < 2; j++) if (S[j]->type == ST::Nurbs) q.g[j] = c[j], q.has[j] = true; return true; }
        if (it > 1 && l > 0.5 * before) return false;
        before = l; }
      return false; };
    // Between two exact surfaces the weak direction counts as well, if it leads to a place beside the guide: else the points would jump from the curve to the chord where the angle becomes small.
    if (free) { cut = weak; det = 1;
      // Between surfaces that nearly touch along a line a curve turns back beside itself. The short piece that joins both branches is a chord, else the points would jump from one to the other.
      if (k > 0 && k + 2 < n && (e.pf[k + 1] - e.pf[k]) < 1e-2) { const V3 a = e.poly[k] - e.poly[k - 1], b = e.poly[k + 2] - e.poly[k + 1], c = e.poly[k + 1] - e.poly[k]; if (((e.pf[k + 1] - e.pf[k]) < 1e-4 || norm(cross(c, unit(a))) < 1e-5 * e.len) && dot(a, b) < -0.9 * norm(a) * norm(b)) return G; }
      // A vertex that lies on more than these two surfaces is on their curve up to the tolerance only: the first piece leads from one to the other, so that the outline stays closed.
      // Where the surfaces touch there the way to their curve is not defined at the vertex: a short first piece stays straight.
      // The surfaces nearly touch there and the vertex lies beside the curve, no farther from both than the tolerance: the piece stays on the surfaces, above the chord. The way to the
      // curve is then the distance of the surfaces divided by their angle. All this is asked once for the piece and before its points are sought: these can lie anywhere there.
      auto end = [&](int s) { if (q.seen[s]) return; q.seen[s] = true; const V3 Z = vertex(s ? e.v1 : e.v0), G1 = G; G = Z; V3 d = settle(Z, step) - Z; const double z = sine(Z); q.straight[s] = 4 * h < 2e-3 * e.len && z < 2e-5; q.off[s] = norm(d) > 1e-14 * e.len && norm(d) <= h ? d : V3(0, 0, 0);
        if (!q.straight[s] && z < 1e-6) for (double w : {0.15, 0.3, 0.6}) { const V3 W = Z + (e.poly[s ? k : k + 1] - Z) * w; G = W; cut = 1e-3; const V3 on = settle(W, step); cut = 1e-13; V3 a, b; double x, y; const double si = cross_at(on, a, b, x, y); q.beside[s] = q.beside[s] || std::fabs(x - (dot(a, b) < 0 ? -y : y)) > 0.02 * si * norm(W - Z); } G = G1; };
      if (k == 0) end(0); if (k == n - 2) end(1); for (int s = 0; s < 2; s++) if (k == (s ? n - 2 : 0)) { if (q.beside[s]) { cut = 1e-3; return settle(G, step); } if (q.straight[s]) return G; }
      if (V3 Z; zone(Z)) return Z;
      det = 1; V3 X; if (!direct(X)) det = 1, X = settle(G, step); if (V3 Z; stretch(X, Z)) return Z;
      const double blur = 0.3 * blurred(e, G); if (!q.busy && det < std::max(1e-11, blur * blur) && !sure()) if (V3 Z; between(m, e, q.apart, q.top, k, G, t, Z) && !(det >= 1e-11 && clear(det, Z - X, G))) cut = 1e-9, X = settle(Z, step);
      if (norm(X - G) <= h) { const double w = (f - e.pf[k]) / (e.pf[k + 1] - e.pf[k]); if (k == 0) X = X - q.off[0] * (1 - w); if (k == n - 2) X = X - q.off[1] * w; return X; }
      cut = 1e-9; }
    // Beside a point of contact of spline surfaces the smooth curve through the points around replaces the chord as well.
    if (!free && n > 2) { cut = weak; if (V3 Z; zone(Z)) return Z;
      det = 1; V3 X; if (!direct(X)) det = 1, X = settle(G, step); if (!real && det < 1e-9 && q.real < 0 && differ()) cut = weak, det = 1, X = settle(G, step);
      if (V3 Z; stretch(X, Z)) return Z;
      const double blur = 0.3 * blurred(e, G); const double few = real ? 1e-11 : 1e-10; const bool faint = det < std::max(few, blur * blur) && !sure();
      // As for the exact ones the first piece leads from the vertex to the curve, if the vertex is on it up to the tolerance only.
      if (!faint && norm(X - G) <= h) { const double w = (f - e.pf[k]) / (e.pf[k + 1] - e.pf[k]); for (int s = 0; s < 2; s++) if (k == (s ? n - 2 : 0)) { if (!q.seen[s]) { q.seen[s] = true; const V3 Z = vertex(s ? e.v1 : e.v0), G1 = G; G = Z; const V3 d = settle(Z, step) - Z; G = G1; q.off[s] = norm(d) > 1e-12 * e.len && norm(d) <= h ? d : V3(0, 0, 0); } X = X - q.off[s] * (s ? w : 1 - w); } return X; }
      if (V3 Z; faint && !q.busy && between(m, e, q.apart, q.top, k, G, t, Z)) { if (det >= few && clear(det, Z - X, G) && norm(X - G) <= 0.25 * (e.pf[k + 1] - e.pf[k]) * e.len) return X; cut = 1e-9; return settle(Z, step); }
      cut = 1e-9; }
    return settle(G, step); }
  else { const V3 X = e.fit && b0().now ? X0 : b0().edge(i, f, limit);
    // A first piece that is straight moves with its ends: in between, the way of the curve would stop to count at the place where the angle falls below cut, and a jump there spoils the integrals.
    if (exact && !e.fit) { const Eval<double>::Cross &z = b0().cx.at(i); const int n = (int)e.poly.size(); for (int s = 0; s < 2; s++) if ((z.straight[s] || z.beside[s]) && n > 2 && (s ? f > e.pf[n - 2] : f < e.pf[1])) {
      const double fk = e.pf[s ? n - 2 : 1], w = s ? (1 - f) / (1 - fk) : f / fk; if (!q.known[s]) { const Vec3<P> Y = edge(i, fk); q.first[s] = Y; q.known[s] = true; }
      const Vec3<P> D = (vertex(s ? e.v1 : e.v0) * P(1 - w)) + q.first[s] * P(w); return D + Vec3<P>(X - V3(val(D.x), val(D.y), val(D.z))); } }
    return step(X); } }      // the closed form holds at the parameters of the model only
template struct Eval<double>;
template struct Eval<D8>;

// ---------------------------------------------------------------- Model
Model::Model() {}
Model::~Model() {}
std::vector<double> Model::pvals() const { std::vector<double> r; for (int i : g.params) r.push_back(g.x[i]); return r; }
Eval<double> &Model::ev() const {
  if (!ev_) ev_.reset(new Eval<double>(*this, pvals(), nullptr)), ev_->now = true;
  if (ev_->x.size() < g.n.size()) ev_->x.insert(ev_->x.end(), g.x.begin() + (long)ev_->x.size(), g.x.end());      // only what is new
  return *ev_; }
Expr Model::param(const std::string &nm, double v) { int i = g.add(Op::Param, -1, -1, v); g.params.push_back(i); g.names.push_back(nm); return Expr(&g, i); }
E3 Model::vexpr(int v) {
  if (V[v].pt >= 0) return points[V[v].pt];
  E3 r; for (int k = 0; k < 3; k++) { g.n.push_back({Op::VCoord, v, k, 0}); g.x.push_back(V[v].x[k]); r[k] = Expr(&g, (int)g.n.size() - 1); } return r; }
E3 Model::eexpr(int e, double f) {
  V3 X = epoint(e, f); E3 r; for (int k = 0; k < 3; k++) { g.n.push_back({Op::ECoord, e, k, f}); g.x.push_back(X[k]); r[k] = Expr(&g, (int)g.n.size() - 1); } return r; }
int Model::add_point(const E3 &p) { points.push_back(p); return (int)points.size() - 1; }
int Model::add_vertex(const E3 &p) { Vertex v; v.pt = add_point(p); v.x = val(p); V.push_back(v); return (int)V.size() - 1; }
int Model::add_surf(const Surf<Expr> &s) { surfs.push_back(s); return (int)surfs.size() - 1; }
int Model::add_curve(const Curve<Expr> &c) { curves.push_back(c); return (int)curves.size() - 1; }
void Model::finish_edge(Edge &e) const {
  int n = (int)e.poly.size(); e.pf.assign(n, 0); for (int i = 1; i < n; i++) e.pf[i] = e.pf[i - 1] + norm(e.poly[i] - e.poly[i - 1]); e.len = e.pf[n - 1];
  for (auto &f : e.pf) f /= e.len > 0 ? e.len : 1;
  e.pf[n - 1] = 1;
  for (auto &p : e.poly) e.box.add(p); }
// Cosine and sine at the points of an arc. Most arcs of a model are the same half or quarter turns, so the last ones are kept.
using Turns = std::vector<std::pair<double, double>>;
static const Turns &turns_of(const std::vector<double> &t) {
  struct Kept { std::vector<double> t; Turns q; }; static thread_local std::array<Kept, 8> last; static thread_local size_t next = 0; for (auto &k : last) if (k.t == t) return k.q;
  Kept &k = last[next++ % last.size()]; k.t = t; k.q.clear(); for (double x : t) k.q.push_back({std::cos(x), std::sin(x)}); return k.q; }
int Model::add_edge(int c, int v0, int v1, double t0, double t1, int fine) {
  Edge e; e.v0 = v0; e.v1 = v1; e.curve = c; e.t0 = t0; e.t1 = t1; const Curve<double> &k = ev().curve(c); std::vector<double> ts{t0}; const Turns *turns = nullptr;
  if (k.type == CT::Ellipse) { int n = std::max(2, (int)std::ceil(std::fabs(t1 - t0) / (PI / 24) - 1e-9)); ts.reserve(n + 1); for (int i = 1; i <= n; i++) ts.push_back(t0 + (t1 - t0) * i / n); turns = &turns_of(ts); }
  else if (k.type == CT::Nurbs && k.p > 1) { std::vector<double> br{t0, t1}; for (double q : *k.k) if (q > std::min(t0, t1) + 1e-12 && q < std::max(t0, t1) - 1e-12) br.push_back(q);
    std::sort(br.begin(), br.end()); br.erase(std::unique(br.begin(), br.end()), br.end()); if (t1 < t0) std::reverse(br.begin(), br.end());
    int n = fine ? fine : 3 * k.p; for (size_t i = 0; i + 1 < br.size(); i++) for (int j = 1; j <= n; j++) ts.push_back(br[i] + (br[i + 1] - br[i]) * j / n); }
  else if (k.type == CT::Nurbs) { std::vector<double> br; for (double q : *k.k) if (q > std::min(t0, t1) + 1e-12 && q < std::max(t0, t1) - 1e-12) br.push_back(q);
    if (t1 < t0) std::reverse(br.begin(), br.end()); 
    for (double q : br) if (q != ts.back()) ts.push_back(q);
    ts.push_back(t1); }
  else ts.push_back(t1);
  if (k.type == CT::Nurbs && k.p > 1) {                      // unevenly parametrised curves: halves until the pieces are nearly straight
    struct End { double t; int lv; V3 X; }; std::vector<double> r{ts[0]}; std::vector<End> st; e.poly.push_back(k.eval<double>(ts[0]));      // every point is evaluated once
    for (size_t i = 0; i + 1 < ts.size(); i++) { st.push_back({ts[i + 1], 0, k.eval<double>(ts[i + 1])}); while (!st.empty()) { const End b = st.back(); const V3 A = e.poly.back(), M = k.eval<double>(0.5 * (r.back() + b.t)); const double bulge = norm(M - (A + b.X) * 0.5); if (b.lv < 8 && bulge > 0.06 * norm(b.X - A)) { st.back().lv++; st.push_back({0.5 * (r.back() + b.t), b.lv + 1, M}); } else { r.push_back(b.t); e.poly.push_back(b.X); e.sag = std::max(e.sag, bulge); st.pop_back(); } } }
    ts = r; }
  const bool done = !e.poly.empty(); e.poly.reserve(ts.size()); if (turns) for (auto &q : *turns) e.poly.push_back(k.o + k.ex * (k.a * q.first) + k.ey * (k.b * q.second)); else if (!done) for (double t : ts) e.poly.push_back(k.eval<double>(t));
  finish_edge(e); for (size_t i = 0; i < ts.size(); i++) e.pf[i] = (ts[i] - t0) / (t1 - t0);      // fraction = curve parameter
  if (k.type == CT::Ellipse && k.a == k.b) e.sag = k.a * (1 - std::cos(0.5 * (t1 - t0) / double(ts.size() - 1))); else if (k.type != CT::Line && !done) for (size_t i = 0; i + 1 < ts.size(); i++) { V3 q = k.eval<double>(0.5 * (ts[i] + ts[i + 1])); e.sag = std::max(e.sag, norm(q - (e.poly[i] + e.poly[i + 1]) * 0.5)); }
  E.push_back(std::move(e)); return (int)E.size() - 1; }
int Model::add_line(int a, int b) {
  if (V[a].pt < 0 || V[b].pt < 0) throw std::logic_error("add_line needs explicit vertices");
  Curve<Expr> c; c.type = CT::Line; c.o = points[V[a].pt]; c.ex = points[V[b].pt] - points[V[a].pt]; return add_edge(add_curve(c), a, b, 0, 1); }
// Straight and circular intersections of planes and surfaces of revolution. Two such surfaces share a whole circle or line if they share a few points of
// it, so the points decide; the derivatives still come from the two surfaces.
void Model::closed_form(Edge &e) const {
  const Surf<double> S[2] = {ev().surf(e.s1), ev().surf(e.s2)}; for (auto &s : S) if (s.type == ST::Nurbs) return;
  const V3 A = V[e.v0].x, B = V[e.v1].x; const double L = e.len; if (!(L > 0)) return; double size = std::max(L, std::max(norm(A), norm(B))); for (auto &s : S) if (s.type != ST::Plane) size = std::max(size, norm(s.o));
  auto good = [&](const Curve<double> &c) { for (double f : {0.0, 0.13, 0.31, 0.5, 0.66, 0.85, 1.0}) { const V3 X = c.eval<double>(c.t0 + (c.t1 - c.t0) * f); for (auto &s : S) if (!(std::fabs(sdist(s, X)) <= 8e-15 * size)) return false; } return true; };
  auto keep = [&](const Curve<double> &c, int n) { e.fit = std::make_shared<Curve<double>>(c); e.poly.clear(); e.box = BBox(); e.poly.push_back(A); for (int i = 1; i < n; i++) e.poly.push_back(c.eval<double>(c.t0 + (c.t1 - c.t0) * i / n)); e.poly.push_back(B); finish_edge(e); for (int i = 0; i <= n; i++) e.pf[i] = double(i) / n; e.sag = c.type == CT::Line ? 0 : c.a * (1 - std::cos(0.5 * std::fabs(c.t1 - c.t0) / n)); };
  double off = 0; const V3 d = B - A; if (dot(d, d) > 0) { for (auto &p : e.poly) off = std::max(off, norm(cross(p - A, d)) / norm(d)); if (off < 1e-9 * L) { Curve<double> c; c.type = CT::Line; c.o = A; c.ex = d; c.t0 = 0; c.t1 = 1; if (good(c)) keep(c, 1); return; } }
  std::vector<std::pair<V3, V3>> ax; for (int k = 0; k < 2; k++) if (S[k].type == ST::Cone || S[k].type == ST::Apex || S[k].type == ST::Torus) ax.push_back({S[k].o, S[k].ez});
  if (S[0].type == ST::Sphere && S[1].type == ST::Sphere) { const V3 q = S[1].o - S[0].o; if (norm(q) > 1e-6 * L) ax.push_back({S[0].o, unit(q)}); } for (int k = 0; k < 2; k++) if (S[k].type == ST::Sphere && S[1 - k].type == ST::Plane) ax.push_back({S[k].o, S[1 - k].normal(0, 0)});
  for (auto &q : ax) { const V3 o = q.first, z = unit(q.second); Curve<double> c; c.type = CT::Ellipse; c.o = o + z * dot(A - o, z); const double r = norm(A - c.o); if (!(r > 1e-9 * L)) continue; c.a = c.b = r; c.ex = (A - c.o) * (1 / r); c.ey = cross(z, c.ex);
    double w = 0; for (size_t i = 1; i < e.poly.size(); i++) { const V3 p = (i + 1 == e.poly.size() ? B : e.poly[i]) - c.o; const double a = std::atan2(dot(p, c.ey), dot(p, c.ex)); w = a - 2 * PI * std::round((a - w) / (2 * PI)); }
    if (!(std::fabs(w) > 1e-9 && std::fabs(w) < 6.4)) continue; c.t0 = 0; c.t1 = w; if (norm(c.eval<double>(w) - B) > 1e-13 * size || !good(c)) continue;
    bool near = true; for (auto &p : e.poly) { const double a = std::atan2(dot(p - c.o, c.ey), dot(p - c.o, c.ex)); if (norm(c.o + (c.ex * std::cos(a) + c.ey * std::sin(a)) * r - p) > 1e-6 * r) near = false; }
    if (near) { keep(c, std::max(2, (int)std::ceil(std::fabs(w) / (PI / 24) - 1e-9))); return; } } }
// Name of the curve of an edge. An intersection is a line or a circle if the position of the two surfaces says so (a plane across the axis of a cylinder, a
// sphere on the axis of a cone, ...). The points of the edge have no part in it, and directions and places count as equal up to 1e-9, a million times
// the rounding: the same design has the same names after a rebuild. closed_form() is stricter, as it replaces the curve.
const char *Model::edge_type(int i) const {
  const Edge &e = E.at(i); const double eps = 1e-9;
  if (e.curve >= 0) { const Curve<double> &c = ev().curve(e.curve); return c.type == CT::Line ? "line" : c.type != CT::Ellipse ? "nurbs" : std::fabs(c.a - c.b) <= eps * std::max(std::fabs(c.a), std::fabs(c.b)) ? "circle" : "ellipse"; }
  const Surf<double> *a = &ev().surf(e.s1), *b = &ev().surf(e.s2); const char *other = "intersection"; if (a->type == ST::Nurbs || b->type == ST::Nurbs) return other;
  auto turned = [](const Surf<double> &s) { return s.type == ST::Cone || s.type == ST::Apex || s.type == ST::Torus; };       // has an axis
  auto along = [&](const V3 &u, const V3 &v) { return norm(cross(u, v)) <= eps; }; auto across = [&](const V3 &u, const V3 &v) { return std::fabs(dot(u, v)) <= eps; };
  auto off = [](const V3 &p, const V3 &o, const V3 &z) { return norm(cross(p - o, z)); };                                    // distance of a point from an axis
  if (b->type == ST::Plane) std::swap(a, b);
  if (a->type == ST::Plane) {
    if (b->type == ST::Plane) return "line";
    if (b->type == ST::Sphere) return "circle";
    const V3 n = a->normal(0, 0), z = unit(b->ez); if (along(n, z)) return "circle";
    const double d = std::fabs(dot(b->o - a->o, n));                                                                       // of the plane from the point on the axis
    if (b->type == ST::Torus) return across(n, z) && d <= eps * b->a ? "circle" : other;                                     // along the axis: a section of the tube
    if (b->type == ST::Cone && std::fabs(b->b) <= eps) return across(n, z) ? "line" : other;
    const V3 tip = b->type == ST::Apex ? b->o : b->o - z * (b->a / b->b); return std::fabs(dot(tip - a->o, n)) <= eps * std::max(e.len, d) ? "line" : other; }
  const double size = std::max(e.len, std::max(std::fabs(a->a), std::fabs(b->a)));
  if (a->type == ST::Sphere && b->type == ST::Sphere) return "circle";
  if (b->type == ST::Sphere) std::swap(a, b);
  if (a->type == ST::Sphere) return off(a->o, b->o, unit(b->ez)) <= eps * size ? "circle" : other;
  if (!turned(*a) || !turned(*b)) return other;
  const V3 z = unit(a->ez), w = unit(b->ez); if (!along(z, w)) return other;
  if (off(b->o, a->o, z) <= eps * size) return "circle";
  return a->type == ST::Cone && b->type == ST::Cone && std::fabs(a->b) <= eps && std::fabs(b->b) <= eps ? "line" : other; }
int Model::add_isect(int s1, int s2, int v0, int v1, std::vector<V3> poly, double most) {
  // The same point twice, as where an edge is continued beyond its end, has no direction between
  if (poly.size() > 2) { BBox b; for (auto &x : poly) b.add(x); const double same = 1e-13 * b.diag(); std::vector<V3> p{poly[0]}; for (size_t i = 1; i + 1 < poly.size(); i++) if (norm(poly[i] - p.back()) > same && norm(poly[i] - poly.back()) > same) p.push_back(poly[i]); p.push_back(poly.back()); poly = std::move(p); }
  Edge e; e.v0 = v0; e.v1 = v1; e.s1 = s1; e.s2 = s2; e.poly = std::move(poly); finish_edge(e); closed_form(e); E.push_back(e); int id = (int)E.size() - 1; if (e.fit) return id;
  std::vector<V3> mid; std::vector<char> known(E[id].poly.size(), 0); mid.resize(known.size()); const auto half = [&](size_t i) -> const V3 & { if (!known[i]) known[i] = 1, mid[i] = ev().edge(id, 0.5 * (E[id].pf[i] + E[id].pf[i + 1])); return mid[i]; };      // points halfway along the pieces
  const long lost0 = lost; const auto astray = [&] { return lost - lost0 > 200; };      // surfaces that do not meet here, as in a damaged file: more points help nothing, and each takes 40 steps
  for (int it = 0; it < 6 && !astray(); it++) {              // also nearly straight in the charts of splines and cone tips, where a curve can turn quickly
    std::vector<char> cut(E[id].poly.size(), 0); bool any = false; for (int sf : {s1, s2}) { const Surf<double> &S = ev().surf(sf); if (S.type != ST::Nurbs && S.type != ST::Apex) continue; const double su = S.type == ST::Nurbs ? 1 / ((*S.ku)[S.nu] - (*S.ku)[S.pu]) : 1, sv = S.type == ST::Nurbs ? 1 / ((*S.kv)[S.nv] - (*S.kv)[S.pv]) : 1; const auto uv = epoly_uv(sf, id, false);
      double ext = 0; for (auto &q : uv) ext = std::max(ext, std::hypot((q.u - uv[0].u) * su, (q.v - uv[0].v) * sv));
      for (size_t i = 0; i + 1 < uv.size(); i++) { const V2 d = uv[i + 1] - uv[i], g = (uv[i] + uv[i + 1]) * 0.5; const double L = std::hypot(d.u * su, d.v * sv); if (cut[i] || L < 0.02 * ext) continue; const V3 &X = half(i);
        if (S.type == ST::Nurbs) { V3 Y, a, b; S.d1(g.u, g.v, Y, a, b); const V3 z = X - Y; const double aa = dot(a, a), ab = dot(a, b), bb = dot(b, b), x = dot(z, a), y = dot(z, b), D = aa * bb - ab * ab; if (D > 1e-6 * aa * bb && std::hypot((x * bb - y * ab) / D * su, (y * aa - x * ab) / D * sv) < 0.03 * L) continue; }      // the tangent plane says that it is far less
        const V2 m = project(S, X, &g); if (std::hypot((m.u - g.u) * su, (m.v - g.v) * sv) > 0.1 * L) cut[i] = 1, any = true; } }
    if (E[id].len > most) return -1; if (!any) break; Edge q = E[id]; std::vector<V3> p; for (size_t i = 0; i < q.poly.size(); i++) { p.push_back(q.poly[i]); if (cut[i]) p.push_back(half(i)); } q.poly = p; finish_edge(q); E[id] = q; known.assign(p.size(), 0); mid.resize(p.size()); for (int sf : {s1, s2}) euv.erase((long long)sf << 32 | (unsigned)id); }
  // A piece that turns by more than some 35 degrees, alone or with its neighbour, is halved: guide points in equal steps, as from an older edge, miss the narrow tip of an ellipse, and integrals along
  // the edge do not see it. At the ends the tangent tells it: halfway along a parabola from its vertex the curve is still close to the chord.
  const auto crossing = [&](const V3 &X) { const auto &A = ev().surf(s1), &B = ev().surf(s2); const V2 a = project(A, X), b = project(B, X); return norm(cross(A.normal(a.u, a.v), B.normal(b.u, b.v))) > 1e-3; };      // beside a contact the Boolean has set the points, and rounding would move new ones
  size_t turned = 0; V3 ends[2]; for (int it = 0; it < 14 && !astray(); it++) {
    const Edge &q = E[id]; const size_t n = q.poly.size() - 1; for (size_t i = 0; i < n; i++) half(i); if (!it) for (int k = 0; k < 2; k++) if (crossing(k ? q.poly[n] : q.poly[0])) ends[k] = etangent(id, k);
    if (q.len > most) return -1; std::vector<char> cut(n, 0); bool any = false; auto turns = [](const V3 &a, const V3 &b) { const double c = dot(a, b), l = norm(a) * norm(b); return c < 0.94 * l && c > -0.7 * l; };
    for (size_t i = 0; i < n; i++) { const V3 a = mid[i] - q.poly[i], b = q.poly[i + 1] - mid[i]; const double la = norm(a), lb = norm(b); if (std::min(la, lb) < std::max(0.2 * std::max(la, lb), 1e-5 * q.len)) continue;
      cut[i] = turns(a, b) || (i ? turns(q.poly[i] - mid[i - 1], a) : turns(ends[0], a)) || (i + 1 < n ? turns(b, mid[i + 1] - q.poly[i + 1]) : turns(b, ends[1])); cut[i] = cut[i] && crossing(mid[i]) && crossing(q.poly[i]) && crossing(q.poly[i + 1]); any = any || cut[i]; }
    // the turning of a curve is finite, so ever fewer pieces are too long; where their number grows the points are rounding, as those of two faces that hardly cross
    const size_t now = std::count(cut.begin(), cut.end(), 1); if (it > 2 && now > 64 && now > turned) break; turned = now;
    if (!any || n > 2000) break; Edge z = q; z.poly.clear(); for (size_t i = 0; i <= n; i++) { z.poly.push_back(q.poly[i]); if (i < n && cut[i]) z.poly.push_back(mid[i]); } finish_edge(z); E[id] = z; known.assign(z.poly.size(), 0); mid.resize(z.poly.size()); for (int sf : {s1, s2}) euv.erase((long long)sf << 32 | (unsigned)id); }
  Edge &q = E.back(); for (size_t i = 0; i + 1 < q.poly.size(); i++) half(i);
  for (size_t i = 0; i + 1 < q.poly.size(); i++) q.sag = std::max(q.sag, norm(mid[i] - (q.poly[i] + q.poly[i + 1]) * 0.5));
  return id; }
V3 Model::etangent(int i, double f) const {
  const Edge &e = E[i]; if (e.curve >= 0) { const Curve<double> &c = ev().curve(e.curve); double t = e.t0 + (e.t1 - e.t0) * f; return c.d1(t) * (e.t1 - e.t0); }
  if (e.fit) return e.fit->d1(e.fit->t0 + (e.fit->t1 - e.fit->t0) * f) * (e.fit->t1 - e.fit->t0);
  V3 X = epoint(i, f), G, t; guide(e, f, G, t); const auto &a = ev().surf(e.s1), &b = ev().surf(e.s2); double z; V3 na, nb; const bool ka = upright(a, X, na, z), kb = upright(b, X, nb, z); V2 p, q; if (!ka) p = project(a, X); if (!kb) q = project(b, X);
  auto tip = [&](const Surf<double> &S, const V2 &c) { return S.type == ST::Apex ? std::hypot(c.u, c.v) < 1e-9 * e.len : S.type == ST::Nurbs && pole_side(S, c, X); };
  if ((f < 1e-9 || f > 1 - 1e-9) && (tip(a, p) || tip(b, q))) { const double z = f < 0.5 ? 1e-4 : -1e-4; return etangent(i, f + z) * 2 - etangent(i, f + 2 * z); }      // no normal at a tip: the limit along the edge
  V3 d = cross(ka ? na : a.normal(p.u, p.v), kb ? nb : b.normal(q.u, q.v)); double n = norm(d); if (!(n >= 1e-7)) return t * e.len; d = d * (1 / n); return d * (dot(d, t) < 0 ? -e.len : e.len); }
// More points on some edges, at the given fractions. What was made from the old points is forgotten, but stays alive for those who use it now.
void Model::refine(const std::map<int, std::set<double>> &at) const {
  for (auto &w : at) { const int e = w.first; Edge q = E[e]; std::vector<V3> p; std::vector<double> t; auto z = w.second.begin(); for (size_t i = 0; i < q.poly.size(); i++) { for (; i && z != w.second.end() && *z < q.pf[i]; ++z) if (*z > t.back() + 1e-7 * (q.pf[i] - q.pf[i - 1])) { p.push_back(epoint(e, *z)); t.push_back(*z); } p.push_back(q.poly[i]); t.push_back(q.pf[i]); }
    q.poly = p; q.pf = t; for (auto &x : p) q.box.add(x);      // the fractions stay: expressions may refer to them
    const_cast<Model *>(this)->E[e] = q; double sag = 0; for (size_t i = 0; i + 1 < q.poly.size(); i++) sag = std::max(sag, norm(epoint(e, 0.5 * (q.pf[i] + q.pf[i + 1])) - (q.poly[i] + q.poly[i + 1]) * 0.5)); const_cast<Model *>(this)->E[e].sag = sag; }
  auto drop = [&](auto &c, auto &keep) { for (auto it = c.begin(); it != c.end();) { bool on = false; for (auto &l : F[it->first].loops) for (auto &h : l) on = on || at.count(h.e); if (on) keep.push_back(it->second), it = c.erase(it); else ++it; } };
  drop(fc, oldf); drop(uvc, oldo); for (auto it = euv.begin(); it != euv.end();) if (at.count((int)(it->first & 0xffffffff))) it = euv.erase(it); else ++it;
  for (auto it = eknots.begin(); it != eknots.end();) if (at.count((int)(it->first & 0xffffffff))) it = eknots.erase(it); else ++it; }
// A hole close to a curved outline can lie between the outline and its polygon: the polygon gets more points there.
static void enclose(const Model &m, int f) {
  const int sf = m.F[f].surf;
  bool curved = false; if (m.F[f].loops.size() > 1) for (auto &h : m.F[f].loops[0]) curved = curved || m.E[h.e].sag > 1e-13 * m.E[h.e].len;
  if (curved) for (size_t l = 1; l < m.F[f].loops.size(); l++) for (int round = 0; round < 60; round++) { const HE &z = m.F[f].loops[l][0]; const auto zv = m.epoly_uv(sf, z.e, false); const size_t zk = (zv.size() - 1) / 2; const V2 p = (zv[zk] + zv[zk + 1]) * 0.5; int w = 0;      /* the ends may lie on the outline */ double best = 1e300; std::pair<int, double> at{-1, 0}; V2 foot; const auto side = [&](const V2 &a, const V2 &b) { if ((a.v > p.v) != (b.v > p.v)) { const double o = orient2(a, b, p); if ((b.v > a.v) ? o > 0 : o < 0) w++; } };
      const HE &z0 = m.F[f].loops[0].back(); V2 last = m.epoly_uv(sf, z0.e, z0.rev).back();
      for (auto &h : m.F[f].loops[0]) { const auto uv = m.epoly_uv(sf, h.e, false); side(last, h.rev ? uv.back() : uv[0]); last = h.rev ? uv[0] : uv.back();      /* the ends of two edges differ by rounding, and p can be level with them */ for (size_t k = 0; k + 1 < uv.size(); k++) { const V2 a = uv[k], b = uv[k + 1], d = b - a; side(a, b); const double t = std::min(1.0, std::max(0.0, dot2(p - a, d) / (dot2(d, d) + 1e-300))), r = len2(p - a - d * t); if (r < best && m.E[h.e].sag > 0) best = r, at = {h.e, 0.5 * (m.E[h.e].pf[k] + m.E[h.e].pf[k + 1])}, foot = a + d * t; } }
      if (w % 2 || at.first < 0) break;
      { const Edge &q = m.E[at.first]; const auto &S = m.ev().surf(sf); size_t k = 0; while (k + 2 < q.pf.size() && q.pf[k + 1] < at.second) k++;      // farther away than the piece from its edge: the loop does lie outside, as in a face that is still to be judged
        if (norm(S.eval<double>(p.u, p.v) - S.eval<double>(foot.u, foot.v)) > 2 * norm(m.epoint(at.first, at.second) - (q.poly[k] + q.poly[k + 1]) * 0.5) + 1e-12 * q.len) break; }
      m.refine({{at.first, {at.second}}}); } }
// The outline of a face in its chart is a polygon. Beside a point where two edges touch, or where one of them comes close to another, polygons can cross although the edges
// do not. Two polygons with corners side by side cannot cross, however high the order of the contact is: each piece that crosses another gets the feet of its corners. Where that
// does not end it, pieces get a point in the middle, those with the larger distance from their edge first. Dividing all pieces alike would not help: near a common tangent the
// crossing depends on the ratio of their lengths. New points in the middle have no partner: the feet are taken again from time to time. False if edges cross: by more than their pieces are away from them.
// a, b: factors of the chart coordinates in the triangulation. Beside a contact the last digit decides whether two pieces cross, so they are compared in the same numbers.
bool Model::untangle(int f, double a, double b) const {
  const int sf = F[f].surf; const auto &S = ev().surf(sf);
  const long start = steps, lost0 = lost; size_t last = 0, all = 0; for (int round = 0; round < 60; round++) {
    struct Side { V2 a, b; int e, k; }; std::vector<Side> s; std::vector<BBox> bx; std::map<int, std::vector<V2>> ends; std::set<int> done;
    for (auto &l : F[f].loops) for (auto &h : l) { if (!done.insert(h.e).second) continue; auto uv = epoly_uv(sf, h.e, false); const int n = (int)uv.size();
      for (int k : {0, n - 1}) { auto &w = ends[k ? E[h.e].v1 : E[h.e].v0]; bool old = false; for (auto &q : w) if (len2(q - uv[k]) <= 1e-9 * (len2(q) + len2(uv[n / 2] - q))) { uv[k] = q; old = true; break; } if (!old) w.push_back(uv[k]); }      // edges that meet share a place
      for (int k = 0; k + 1 < n; k++) { s.push_back({uv[k], uv[k + 1], h.e, k}); BBox c; c.add({uv[k].u * a, uv[k].v * b, 0}); c.add({uv[k + 1].u * a, uv[k + 1].v * b, 0}); bx.push_back(c); } }
    std::map<int, std::set<double>> cut; bool bad = false;
    const auto cross4 = [a, b](const Side &s, const Side &t, double &x, double &y, double &z, double &w) { const auto as = [a, b](const V2 &g) { return V2{g.u * a, g.v * b}; }; const struct { V2 a, b; } p{as(s.a), as(s.b)}, q{as(t.a), as(t.b)}; x = orient2(p.a, p.b, q.a), y = orient2(p.a, p.b, q.b); if (!((x > 0 && y < 0) || (x < 0 && y > 0))) return false; z = orient2(q.a, q.b, p.a), w = orient2(q.a, q.b, p.b); return (z > 0 && w < 0) || (z < 0 && w > 0); };
    std::vector<std::pair<int, int>> met; std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> two; double x, y, z, w; BoxTree(bx).pairs([&](int i, int j) { if (!cross4(s[i], s[j], x, y, z, w)) return; met.push_back({i, j}); two[std::minmax(s[i].e, s[j].e)].push_back({i, j}); });
    // Edges that lie on each other for a while, or one that comes back on its own way, cross wherever one looks, and dividing them makes more crossings: that is no outline
    for (auto &c : two) if (const size_t n = c.second.size(); n > 50) { int on = 0; for (int k = 1; k < 8; k++) { const Side &p = s[c.second[n * k / 8].first], &q = s[c.second[n * k / 8].second]; if (p.e == q.e) { on += dot2(p.b - p.a, q.b - q.a) < 0; continue; } double g; const Edge &e = E[p.e]; on += eproject(q.e, epoint(p.e, 0.5 * (e.pf[p.k] + e.pf[p.k + 1])), g) < 1e-9 * e.len; } if (on > 4) return false; }
    // Sound outlines needed at most 600 crossings and 7000 steps. Edges that miss their surfaces, as in a damaged file, can need millions, most without an end: that is no outline either
    all += met.size(); for (auto &ij : met) { if (lost - lost0 > 300 || steps - start > 100000 || all > 10000) return false; if (bad) break; const int i = ij.first, j = ij.second; const Side &p = s[i], &q = s[j]; cross4(p, q, x, y, z, w);
      V3 X, su, sv; S.d1(p.a.u, p.a.v, X, su, sv); double gu = norm(su), gv = norm(sv); if (!(gu > 0 && gv > 0)) gu = gv = 1; auto len = [&](const V2 &d) { return std::hypot(d.u * gu, d.v * gv); };
      auto off = [&](const Side &t) { const Edge &e = E[t.e]; const V2 g = (t.a + t.b) * 0.5; return len(project(S, epoint(t.e, 0.5 * (e.pf[t.k] + e.pf[t.k + 1])), &g) - g); }; const double di = off(p), dj = off(q), lp = len(p.b - p.a), lq = len(q.b - q.a), J = gu * gv / (a * b);
      const double depth = std::min(std::min(std::fabs(x), std::fabs(y)) * J / lp, std::min(std::fabs(z), std::fabs(w)) * J / lq); if (depth > 3 * (di + dj) + 1e-15 * (lp + lq + norm(X))) { bad = true; break; }
      auto feet = [&](const Side &t, const Side &o) { const Edge &e = E[t.e]; const double lo = e.pf[t.k], hi = e.pf[t.k + 1]; bool any = false; for (int k : {o.k, o.k + 1}) { double g; eproject(t.e, E[o.e].poly[k], g); const double least = std::max(1e-6 * (hi - lo), 1e-9); if (g > lo + least && g < hi - least) cut[t.e].insert(g), any = true; } return any; };
      if (round < 4 || round % 3 == 0) { const bool l = feet(p, q), r = feet(q, p); if (l || r) continue; }
      auto middle = [&](const Side &t) { const Edge &e = E[t.e]; cut[t.e].insert(0.5 * (e.pf[t.k] + e.pf[t.k + 1])); };
      if (di >= 0.25 * dj) middle(p);
      if (dj >= 0.25 * di) middle(q); }
    size_t now = 0; for (auto &c : cut) now += c.second.size(); if (round && now > 200 && now > last) return false; last = now;      // edges that lie on each other: every division makes more crossings
    if (bad) return false; if (cut.empty()) return true; for (auto &c : cut) if (E[c.first].poly.size() > 5000) return false; refine(cut); }
  return false; }
size_t Edge::nearest(const V3 &X, double &r2, double &w) const {
  r2 = 1e300; w = 0; size_t at = 0; const size_t n = poly.size() - 1; const auto look = [&](size_t a, size_t b) { for (size_t k = a; k < b; k++) { const V3 o = poly[k], d = poly[k + 1] - o; const double v = std::min(1.0, std::max(0.0, dot(X - o, d) / dot(d, d))); const V3 q = o + d * v - X; const double r = dot(q, q); if (r < r2 || (r == r2 && k < at)) r2 = r, at = k, w = v; } };
  if (n < 64) { look(0, n); return at; }
  std::shared_ptr<const Near> T = std::atomic_load(&near); const auto same = [&](const V3 &a, const V3 &b) { return a.x == b.x && a.y == b.y && a.z == b.z; };      // several threads may ask; a copy of the edge can have got other points
  if (!T || T->n != n || T->of != poly.data() || !same(T->at[0], poly[0]) || !same(T->at[1], poly[n / 2]) || !same(T->at[2], poly[n])) {
    std::vector<BBox> b((n + 7) / 8); for (size_t k = 0; k < n; k++) b[k / 8].add(poly[k]), b[k / 8].add(poly[k + 1]); auto N = std::make_shared<Near>(); N->t = BoxTree(std::move(b)); N->of = poly.data(); N->n = n; N->at[0] = poly[0]; N->at[1] = poly[n / 2]; N->at[2] = poly[n]; T = N; std::atomic_store(&near, T); }
  const auto away = [&](const BBox &b) { double s = 0; for (int c = 0; c < 3; c++) { const double d = std::max({0.0, b.lo[c] - X[c], X[c] - b.hi[c]}); s += d * d; } return s * (1 - 1e-9); };
  const auto &N = T->t.n; std::pair<double, int> st[128]; int k = 0; st[k++] = {away(N[0].box), 0};
  while (k) { const auto q = st[--k]; if (q.first > r2) continue; const auto &p = N[q.second]; if (p.kid < 0) { for (int i = p.lo; i < p.hi; i++) { const size_t g = 8 * (size_t)T->t.item[i]; if (away(T->t.b[T->t.item[i]]) <= r2) look(g, std::min(n, g + 8)); } continue; }
    const double a = away(N[p.kid].box), b = away(N[p.kid + 1].box); st[k++] = a < b ? std::make_pair(b, p.kid + 1) : std::make_pair(a, p.kid); st[k++] = a < b ? std::make_pair(a, p.kid) : std::make_pair(b, p.kid + 1); }      // the nearer one first
  return at; }
// The piece of the polyline with the fraction f, a point between two pieces belongs to the first
static size_t piece_of(const std::vector<double> &pf, double f) { return size_t(std::lower_bound(pf.begin() + 1, pf.end() - 1, f) - pf.begin()) - 1; }
double Model::eproject(int i, const V3 &X, double &f, double far) const {
  const Edge &e = E[i]; double best = 1e300; f = 0;
  if (e.curve >= 0) { const Curve<double> &c = ev().curve(e.curve); if (c.type == CT::Ellipse && c.a == c.b && std::fabs(e.t1 - e.t0) < 2 * PI) { const double g = 0.5 * (e.t0 + e.t1); f = std::min(1.0, std::max(0.0, (project(c, X, &g) - e.t0) / (e.t1 - e.t0))); return norm(c.eval<double>(e.t0 + (e.t1 - e.t0) * f) - X); } }
  if (e.poly.size() > 1) { double w; const size_t k = e.nearest(X, best, w); f = e.pf[k] + w * (e.pf[k + 1] - e.pf[k]); }
  if ((e.poly.size() == 2 && e.sag == 0) || std::sqrt(best) > far + 3 * e.sag + 1e-9 * e.len) return std::sqrt(best);
  if (e.curve >= 0) { const Curve<double> &c = ev().curve(e.curve); double g = e.t0 + (e.t1 - e.t0) * f, t = project(c, X, &g); f = std::min(1.0, std::max(0.0, (t - e.t0) / (e.t1 - e.t0))); return norm(c.eval<double>(e.t0 + (e.t1 - e.t0) * f) - X); }
  if (e.fit) { const Curve<double> &c = *e.fit; const double g = c.t0 + (c.t1 - c.t0) * f; f = std::min(1.0, std::max(0.0, (project(c, X, &g) - c.t0) / (c.t1 - c.t0))); return norm(epoint(i, f) - X); }
  // Points on the edge first, which are most: the direction is taken from the polyline and its speed corrected by the last step (secant), without exact tangents.
  const double start = f; { V3 X0, t; guide(e, f, X0, t); double sp = 0, f0 = f, r0 = 0; { const size_t k = piece_of(e.pf, f); sp = dot(e.poly[k + 1] - e.poly[k], t) / (e.pf[k + 1] - e.pf[k]); } double g = f; bool on = false;
    for (int it = 0; it < 8 && std::fabs(sp) > 0; it++) { const V3 D = X - epoint(i, g); const double r = dot(D, t); if (it && std::fabs(g - f0) > 1e-9 && std::fabs(r - r0) > 0) { const double z = (r0 - r) / (g - f0); if (z / sp > 0.5 && z / sp < 2) sp = z; }
      f0 = g; r0 = r; const double n = std::min(1.0, std::max(0.0, g + r / sp)); const bool stop = std::fabs(n - g) < 1e-13; if (norm(D) < 1e-12 * e.len || (stop && norm(D) < 1e-9 * e.len)) { on = true; g = stop ? n : g; break; } if (stop) break; g = n; }
    f = std::min(1.0, std::max(0.0, g)); if (on) return norm(epoint(i, f) - X); }
  // Other points: root of the slope of the distance by secants, kept between the ends of the neighbouring pieces of the polyline. A plain step along the tangent would
  // diverge for points farther away than the radius of curvature.
  auto slope = [&](double g) { const V3 t = etangent(i, g); return dot(X - epoint(i, g), t) / dot(t, t); };      // > 0: the nearest point lies ahead
  const size_t n = e.pf.size(), k = piece_of(e.pf, start);
  double lo = e.pf[k ? k - 1 : 0], hi = e.pf[std::min(n - 1, k + 2)], x = std::min(hi, std::max(lo, f)), y = slope(x), xo = x, yo = y; bool sl = false, sh = false;      // sl, sh: the slope at this end is known to point inwards
  for (int it = 0; it < 80 && y != 0; it++) {
    if (y > 0) { if (x >= hi && !sh) { if (hi >= 1) break; hi = std::min(1.0, hi + (hi - lo)); } lo = x; sl = true; } else { if (x <= lo && !sl) { if (lo <= 0) break; lo = std::max(0.0, lo - (hi - lo)); } hi = x; sh = true; }
    const double c = x != xo ? (y - yo) / (x - xo) : -1; double z = x - y / (c < 0 ? c : -1); if (z <= lo) z = sl ? 0.5 * (lo + hi) : lo; if (z >= hi) z = sh ? 0.5 * (lo + hi) : hi; if (it % 6 == 5 && sl && sh) z = 0.5 * (lo + hi);
    const bool stop = std::fabs(z - x) < 1e-13; xo = x; yo = y; x = z; if (stop) break; y = slope(x); }
  f = x;
  return norm(epoint(i, f) - X); }
// A circle about the axis of a surface of revolution, or a meridian of a torus, runs along a line of the chart with its own angle: the place of one point gives the others.
static bool along_circle(const Surf<double> &S, const Edge &e, const Curve<double> *c, std::vector<V2> &r) {
  if (!c || c->type != CT::Ellipse || c->a != c->b || (S.type != ST::Cone && S.type != ST::Torus)) return false; const V3 z = cross(c->ex, c->ey), q = c->o - S.o; const double h = dot(q, S.ez), tl = 1e-14 * (c->a + norm(q)), s = dot(z, S.ez); const V3 out = q - S.ez * h; const int n = (int)e.poly.size(), mid = n / 2;
  const bool round = std::fabs(std::fabs(s) - 1) < 1e-15 && norm(out) <= tl && norm(cross(z, S.ez)) < 1e-14; if (!round && (S.type != ST::Torus || std::fabs(s) > 1e-14 || std::fabs(h) > tl || std::fabs(c->a - S.b) > tl || std::fabs(norm(out) - S.a) > tl || std::fabs(dot(z, out)) > 1e-14 * S.a)) return false;
  const V2 g = project(S, e.poly[mid]); const double w = (e.t1 - e.t0) * (round ? (s > 0 ? 1 : -1) : (dot(cross(out, S.ez), z) > 0 ? 1 : -1)); if (round && S.type == ST::Cone && S.a + S.b * g.v < 0) return false; r.resize(n); for (int k = 0; k < n; k++) { const double d = w * (e.pf[k] - e.pf[mid]); r[k] = round ? V2{g.u + d, g.v} : V2{g.u, g.v + d}; }
  return norm(S.eval<double>(r[0].u, r[0].v) - e.poly[0]) <= 4 * tl; }
// Edges of lofts and sweeps run along a side of the patch with its parameter: then the places in the chart are known and only compared with the points, not searched.
// A patch whose opposite sides coincide is left to the search.
static bool along_side(const Surf<double> &S, const Edge &e, const Curve<double> *c, std::vector<V2> &r) {
  if (S.type != ST::Nurbs || S.cp.empty() || e.pf.size() != e.poly.size()) return false; const double u0 = (*S.ku)[S.pu], u1 = (*S.ku)[S.nu], v0 = (*S.kv)[S.pv], v1 = (*S.kv)[S.nv]; const V3 &a = S.cp.front(); const double tl = 1e-14 * (norm(S.cp.back() - a) + norm(S.cp[S.nv - 1] - S.cp[S.cp.size() - S.nv]) + norm(a));
  const size_t n = e.poly.size();
  if (c && c->type == CT::Nurbs && !S.hasoff) for (int side = 0; side < 4; side++) {      // the same control points: the same curve
    const bool alongu = side & 2; const int m = alongu ? S.nu : S.nv, step = alongu ? S.nv : 1, first = side & 1 ? (alongu ? S.nv - 1 : (S.nu - 1) * S.nv) : 0; const auto &K = alongu ? S.ku : S.kv, &O = alongu ? S.kv : S.ku; const int q = alongu ? S.pv : S.pu, no = alongu ? S.nv : S.nu;
    if (c->p != (alongu ? S.pu : S.pv) || (int)c->cp.size() != m || (side & 1 ? (*O)[no] != (*O)[no + q] : (*O)[0] != (*O)[q]) || (c->k != K && *c->k != *K)) continue;
    auto weight = [](const std::vector<double> &w, int i) { return w.empty() ? 1 : w[i]; }; bool same = true;
    for (int i = 0; i < m && same; i++) same = norm(c->cp[i] - S.cp[first + i * step]) <= tl && std::fabs(weight(c->w, i) / weight(c->w, 0) * weight(S.w, first) / weight(S.w, first + i * step) - 1) <= 1e-14;
    if (!same) continue; const double w = side & 1 ? (*O)[no] : (*O)[q]; r.resize(n); for (size_t k = 0; k < n; k++) { const double t = e.t0 + (e.t1 - e.t0) * e.pf[k]; r[k] = alongu ? V2{t, w} : V2{w, t}; }
    return norm(S.eval<double>(r[n / 3].u, r[n / 3].v) - e.poly[n / 3]) <= 2 * tl; }
  auto at = [&](int side, size_t k) { const double t = side & 1 ? 1 - e.pf[k] : e.pf[k]; return side & 4 ? V2{u0 + t * (u1 - u0), side & 2 ? v1 : v0} : V2{side & 2 ? u1 : u0, v0 + t * (v1 - v0)}; }; auto on = [&](int side, size_t k) { const V2 c = at(side, k); return norm(S.eval<double>(c.u, c.v) - e.poly[k]) <= tl; };
  int found = -1; for (int side = 0; side < 8; side++) if (on(side, n / 3)) { if (found >= 0) return false; found = side; } if (found < 0) return false;
  r.resize(n); for (size_t k = 0; k < n; k++) { if (!on(found, k)) return false; r[k] = at(found, k); } return true; }
// Middle of the side of the patch whose corners are the ends of the edge: a first guess for its middle.
static bool beside(const Surf<double> &S, const Edge &e, V2 &c) {
  if (S.type != ST::Nurbs || S.cp.empty()) return false; const V3 q[4] = {S.cp.front(), S.cp[S.nv - 1], S.cp[S.cp.size() - S.nv], S.cp.back()}; const double tl = 1e-12 * (norm(q[3] - q[0]) + norm(q[2] - q[1]) + norm(q[0]));
  int k[2] = {-1, -1}; for (int j = 0; j < 2; j++) for (int i = 0; i < 4; i++) if (norm(q[i] - (j ? e.poly.back() : e.poly.front())) <= tl) { if (k[j] >= 0) return false; k[j] = i; }
  if (k[0] < 0 || k[1] < 0 || (k[0] ^ k[1]) % 3 == 0) return false; const double u[2] = {(*S.ku)[S.pu], (*S.ku)[S.nu]}, v[2] = {(*S.kv)[S.pv], (*S.kv)[S.nv]}; c = {0.5 * (u[k[0] / 2] + u[k[1] / 2]), 0.5 * (v[k[0] % 2] + v[k[1] % 2])}; return true; }
std::vector<V2> Model::epoly_uv(int s, int i, bool rev) const { std::vector<V2> r = epoly_uv(s, i); if (rev) std::reverse(r.begin(), r.end()); return r; }
static bool cusp(const Surf<double> &S, int side, const V2 &near);
static std::array<double, 4> near_cusp(const Surf<double> &S, const Model &m, int e, int end, int side, const V2 &g);
const std::vector<V2> &Model::epoly_uv(int s, int i) const {
  const long long key = (long long)s << 32 | (unsigned)i; { auto it = euv.find(key); if (it != euv.end()) return it->second; }
  const Edge &e = E[i]; const Surf<double> &S = ev().surf(s); std::vector<V2> r; int n = (int)e.poly.size();
  if (n == 2) { const V2 g = project(S, epoint(i, 0.5)); r = {project(S, e.poly[0], &g), project(S, e.poly[1], &g)}; }
  else if (const Curve<double> *c = e.curve >= 0 ? &ev().curve(e.curve) : nullptr; along_side(S, e, c, r) || along_circle(S, e, c, r)) {}
  else { int mid = n / 2; r.resize(n); V2 near; r[mid] = project(S, e.poly[mid], beside(S, e, near) ? &near : nullptr);       // start in the middle, away from chart singularities
    const bool ahead = S.type == ST::Nurbs; auto guess = [&](int k, int d) { V2 g = r[k - d]; if (ahead && std::abs(k - d - mid) >= 1) { const double w = std::fabs(e.pf[k] - e.pf[k - d]) / std::max(1e-300, std::fabs(e.pf[k - d] - e.pf[k - 2 * d])); if (w < 3) g = g + (r[k - d] - r[k - 2 * d]) * w; } return g; };      // continued from the last two points
    for (int k = mid + 1; k < n; k++) { const V2 g = guess(k, 1); r[k] = project(S, e.poly[k], &g); }
    for (int k = mid - 1; k >= 0; k--) { const V2 g = guess(k, -1); r[k] = project(S, e.poly[k], &g); } }
  if (S.type == ST::Nurbs) for (int end : {0, 1}) { V2 &c = r[end ? n - 1 : 0]; if (const int k = pole_side(S, c, e.poly[end ? n - 1 : 0])) {
    const V2 g = project(S, epoint(i, end ? 1 - 1e-4 : 1e-4), &r[end ? n - 2 : 1]); if (!cusp(S, k, g)) { c = pole_limit(S, k, c, g, etangent(i, end)); continue; }
    c = {k == 1 ? (*S.ku)[S.pu] : k == 2 ? (*S.ku)[S.nu] : g.u, k == 3 ? (*S.kv)[S.pv] : k == 4 ? (*S.kv)[S.nv] : g.v};
    const double lo = k < 3 ? (*S.kv)[S.pv] : (*S.ku)[S.pu], hi = k < 3 ? (*S.kv)[S.nv] : (*S.ku)[S.nu]; double w = near_cusp(S, *this, i, end, k, r[end ? n - 2 : 1])[0];
    for (double x : {lo, hi}) if (std::fabs(w - x) < 1e-9 * (hi - lo)) w = x; w = std::min(hi, std::max(lo, w)); if (std::fabs(w - (k < 3 ? g.v : g.u)) < 0.02 * (hi - lo)) (k < 3 ? c.v : c.u) = w; } }
  return euv[key] = std::move(r); }
// Side of a NURBS patch that is a single point (pole) and holds X: 0 none, 1 u0, 2 u1, 3 v0, 4 v1.
int pole_side(const Surf<double> &S, const V2 &uv, const V3 &X) {
  if (S.type != ST::Nurbs) return 0; const double u0 = (*S.ku)[S.pu], u1 = (*S.ku)[S.nu], v0 = (*S.kv)[S.pv], v1 = (*S.kv)[S.nv], e = 1e-6; double tl = 0; if (S.cp.empty()) return 0; for (auto &q : S.cp) tl = std::max(tl, norm(q - S.cp[0])); tl *= 1e-7;
  for (int k = 1; k <= 4; k++) { if (k < 3 ? std::fabs(uv.u - (k == 1 ? u0 : u1)) > e * (u1 - u0) : std::fabs(uv.v - (k == 3 ? v0 : v1)) > e * (v1 - v0)) continue; bool point = true; for (double t : {0.0, 0.21, 0.5, 0.83, 1.0}) { const V3 Y = k < 3 ? S.eval<double>(k == 1 ? u0 : u1, v0 + t * (v1 - v0)) : S.eval<double>(u0 + t * (u1 - u0), k == 3 ? v0 : v1); if (norm(Y - X) > tl) { point = false; break; } } if (point) return k; }
  return 0; }
// Place in the chart where a curve with tangent T reaches a pole: along the pole the free coordinate w is that of the chart line with this direction,
// t(w) parallel to T, or t'(w) . T = 0 for the unit vector t. near: chart place of a point of the curve close to the pole.
V2 pole_limit(const Surf<double> &S, int side, const V2 &c, const V2 &near, const V3 &T) {
  const bool u = side < 3; const double lo = u ? (*S.kv)[S.pv] : (*S.ku)[S.pu], hi = u ? (*S.kv)[S.nv] : (*S.ku)[S.nu], fix = u ? (side == 1 ? (*S.ku)[S.pu] : (*S.ku)[S.nu]) : (side == 3 ? (*S.kv)[S.pv] : (*S.kv)[S.nv]), h = hi - lo;
  auto at = [&](double w) { return u ? V2{fix, w} : V2{w, fix}; }; const V3 d = unit(T);
  auto F = [&](double w) { V3 A[3][3]; const V2 q = at(w); S.derivs(q.u, q.v, 2, A); const V3 a = u ? A[1][0] : A[0][1], t = unit(a); return dot(A[1][1] - t * dot(t, A[1][1]), d) / norm(a); };
  const double w0 = u ? near.v : near.u; double a = w0, fa = F(a), b = w0 + (w0 < lo + 0.5 * h ? 1e-4 : -1e-4) * h, fb = F(b);
  for (int it = 0; it < 30 && std::fabs(fb - fa) > 1e-300; it++) { const double x = std::min(hi, std::max(lo, b - fb * (b - a) / (fb - fa))); a = b; fa = fb; b = x; fb = F(b); if (std::fabs(b - a) < 1e-15 * h) break; }
  (void)c; return at(std::isfinite(b) && std::fabs(b - w0) < 0.02 * h ? b : w0); }
// A pole where all lines of the chart leave in one direction, as where a turned circle touches its axis: the direction of a curve does not tell where it arrives.
static bool cusp(const Surf<double> &S, int side, const V2 &near) {
  const bool u = side < 3; const double h = u ? (*S.kv)[S.nv] - (*S.kv)[S.pv] : (*S.ku)[S.nu] - (*S.ku)[S.pu]; V3 A[3][3]; S.derivs(u ? (side == 1 ? (*S.ku)[S.pu] : (*S.ku)[S.nu]) : near.u, u ? near.v : (side == 3 ? (*S.kv)[S.pv] : (*S.kv)[S.nv]), 2, A);
  const V3 a = u ? A[1][0] : A[0][1], t = unit(a); return norm(A[1][1] - t * dot(t, A[1][1])) * h < 1e-5 * norm(a); }
// The free coordinate of an edge that arrives there, over the fraction of the edge from this end in units of 0.005: a cubic through four places at 1, 2, 3 and 4. Closer to the pole rounding moves the coordinate.
static std::array<double, 4> near_cusp(const Surf<double> &S, const Model &m, int e, int end, int side, const V2 &g) {
  double y[4]; for (int j = 0; j < 4; j++) { const double f = 5e-3 * (j + 1); const V2 q = project(S, m.epoint(e, end ? 1 - f : f), &g); y[j] = side < 3 ? q.v : q.u; }
  const double a = y[1] - y[0], b = y[2] - 2 * y[1] + y[0], c = y[3] - 3 * y[2] + 3 * y[1] - y[0];      // Newton's form about 1, then in powers
  return {y[0] - a + b - c, a - 1.5 * b + 11 / 6. * c, 0.5 * b - c, c / 6}; }
// The same for the integrals (props.cpp): 0 if the edge does not arrive at a cusp of the surface s, else the side of the patch
int course_at_cusp(const Model &m, int s, int e, int end, std::array<double, 4> &w) {
  const auto &S = m.ev().surf(s); const auto &r = m.epoly_uv(s, e); const size_t n = r.size(); if (S.type != ST::Nurbs || n < 3) return 0; const V2 &c = r[end ? n - 1 : 0]; if (c.u != (*S.ku)[S.pu] && c.u != (*S.ku)[S.nu] && c.v != (*S.kv)[S.pv] && c.v != (*S.kv)[S.nv]) return 0;
  const int k = pole_side(S, c, m.E[e].poly[end ? n - 1 : 0]); if (!k || !cusp(S, k, c)) return 0; w = near_cusp(S, m, e, end, k, r[end ? n - 2 : 1]); return k; }
// Outlines in the chart. poles: with both places of a corner at a pole, where the outline runs along the side of the patch.
std::vector<std::vector<V2>> Model::face_uv(int f, bool poles) const {
  const bool nurbs = poles && ev().surf(F[f].surf).type == ST::Nurbs; std::vector<std::vector<V2>> R; R.reserve(F[f].loops.size()); for (auto &l : F[f].loops) { if (!nurbs) {      // every edge without its last point
      std::vector<const std::vector<V2> *> P; size_t n = 0; P.reserve(l.size()); for (auto &h : l) P.push_back(&epoly_uv(F[f].surf, h.e)), n += P.back()->size() - 1; R.emplace_back(); auto &q = R.back(); q.reserve(n);
      for (size_t i = 0; i < P.size(); i++) if (l[i].rev) q.insert(q.end(), P[i]->rbegin(), P[i]->rend() - 1); else q.insert(q.end(), P[i]->begin(), P[i]->end() - 1); continue; }
    std::vector<std::vector<V2>> P; for (auto &h : l) P.push_back(epoly_uv(F[f].surf, h.e, h.rev)); std::vector<V2> q; for (size_t i = 0; i < P.size(); i++) { q.insert(q.end(), P[i].begin(), P[i].end() - 1); pole_corner(ev().surf(F[f].surf), P[i].back(), P[(i + 1) % P.size()][0], q); } R.push_back(std::move(q)); } return R; }
void pole_corner(const Surf<double> &S, const V2 &a, const V2 &b, std::vector<V2> &q) { if (S.type != ST::Nurbs) return; const double du = (*S.ku)[S.nu] - (*S.ku)[S.pu], dv = (*S.kv)[S.nv] - (*S.kv)[S.pv]; if (!(std::fabs(a.u - b.u) > 1e-6 * du || std::fabs(a.v - b.v) > 1e-6 * dv)) return;
  // both on one side of the patch, and that side is a point; edges of an inaccurate file may just miss each other
  auto side = [](double x, double y, double lo, double hi) { const double e = 1e-4 * (hi - lo); return (std::fabs(x - lo) < e && std::fabs(y - lo) < e) || (std::fabs(x - hi) < e && std::fabs(y - hi) < e); };
  const bool su = side(a.u, b.u, (*S.ku)[S.pu], (*S.ku)[S.nu]), sv = side(a.v, b.v, (*S.kv)[S.pv], (*S.kv)[S.nv]); if (!su && !sv) return;
  V3 lo = S.eval<double>(a.u, a.v), x = S.eval<double>(b.u, b.v), y = S.eval<double>(0.5 * (a.u + b.u), 0.5 * (a.v + b.v)); double L = 0; for (auto &z : S.cp) L = std::max(L, norm(z - S.cp[0]));
  if (norm(x - lo) < 1e-6 * L && norm(y - lo) < 1e-6 * L) q.push_back(a); }
static double area2(const std::vector<V2> &p) { double a = 0; for (size_t i = 0; i < p.size(); i++) a += cross2(p[i] - p[0], p[(i + 1) % p.size()] - p[0]); return a / 2; }
int Model::add_face(int s, std::vector<std::vector<HE>> loops, std::vector<std::string> tags) {
  if (loops.empty() || std::any_of(loops.begin(), loops.end(), [](const auto &l) { return l.empty(); })) throw std::runtime_error("a face would be left without an outline");
  Face f; f.surf = s; f.loops = std::move(loops); f.tags = std::move(tags); F.push_back(std::move(f)); int id = (int)F.size() - 1; auto uv = face_uv(id); Face &q = F.back();
  std::vector<double> a; int o = 0; for (auto &p : uv) a.push_back(area2(p)); for (size_t i = 1; i < a.size(); i++) if (std::fabs(a[i]) > std::fabs(a[o])) o = (int)i;
  for (size_t i = 0; i < a.size(); i++) if (((int)i == o) != (a[i] > 0) && std::fabs(a[i]) > 1e-12 * std::fabs(a[o])) { std::reverse(q.loops[i].begin(), q.loops[i].end()); for (auto &h : q.loops[i]) h.rev = !h.rev; }
  std::swap(q.loops[0], q.loops[o]); return id; }
const Model::Outline &Model::outline(int f) const {
  auto it = uvc.find(f); if (it == uvc.end()) { auto O = std::make_shared<Outline>(); std::vector<BBox> b; const auto uv = face_uv(f); size_t nc = 0; for (auto &p : uv) nc += p.size(); b.reserve(nc); O->seg.reserve(nc);
    for (auto &p : uv) for (size_t i = 0; i < p.size(); i++) { O->seg.push_back({p[i], p[(i + 1) % p.size()]}); O->a2 += cross2(p[i] - p[0], p[(i + 1) % p.size()] - p[0]); BBox q; q.add({p[i].u, p[i].v, 0}); q.add({O->seg.back().second.u, O->seg.back().second.v, 0}); b.push_back(q); } O->segs = BoxTree(std::move(b), 8);
    it = uvc.emplace(f, O).first; }
  return *it->second; }
// The edges of the outline with the distance up to which each decides about the side of a point. Only locate() needs it, and on spline faces it evaluates every piece.
void Model::reaches(int f, const Outline &O) const {
  std::vector<BBox> b; for (auto &l : F[f].loops) for (auto &h : l) { const Edge &e = E[h.e]; BBox q = e.box; b.push_back(q); O.he.push_back(h);
      // how far the polygon in the chart is away from the edge: a straight edge is not straight in the chart of a curved surface, unless it is a line of the chart
      double off = e.sag; const Surf<double> &S = ev().surf(F[f].surf); if (S.type != ST::Plane) { const auto p = epoly_uv(F[f].surf, h.e, false); if (p.size() == e.poly.size()) for (size_t k = 0; k + 1 < p.size(); k++) { const bool line = std::min(std::fabs(p[k].u - p[k + 1].u), std::fabs(p[k].v - p[k + 1].v)) <= 1e-12; if (line && S.type != ST::Nurbs) continue; const V3 z = e.poly[k + 1] - e.poly[k], w = S.eval<double>(0.5 * (p[k].u + p[k + 1].u), 0.5 * (p[k].v + p[k + 1].v)) - (e.poly[k] + e.poly[k + 1]) * 0.5; off = std::max(off, norm(line ? w - z * (dot(w, z) / dot(z, z)) : w)); } }      /* the chord of a straight edge can lie on a line of the chart although the edge does not */ O.reach.push_back(10 * off); b.back().grow(10 * off + 1e-3 * e.len); } O.edges = BoxTree(b); }
int Model::locate(int f, const V3 &X, const V2 &uv, double tl) const {
  double best = 1e300, bs = 0; bool side = false; int w = 0, be = -1; const Outline &O = outline(f); if (O.he.empty()) reaches(f, O); O.segs.walk([&](const BBox &b) { return b.hi.x >= uv.u && b.lo.y <= uv.v && b.hi.y >= uv.v; }, [&](int i) { const V2 &a = O.seg[i].first, &b = O.seg[i].second; if ((a.v > uv.v) != (b.v > uv.v)) { double o = orient2(a, b, uv); if ((b.v > a.v) ? o > 0 : o < 0) w++; } });
  BBox XB; XB.add(X); XB.grow(tl); for (int ih : O.edges.hits(XB)) { const HE &h = O.he[ih]; const Edge &e = E[h.e];
    double t, d = eproject(h.e, X, t, std::max(tl, O.reach[ih])); if (d <= tl) return 0;      // farther away a rough value will do
    if (d < best && d < O.reach[ih]) { V3 T = etangent(h.e, t) * (h.rev ? -1.0 : 1.0), n = ev().surf(F[f].surf).normal(uv.u, uv.v); best = d; be = h.e; bs = dot(X - epoint(h.e, t), cross(n, T)); const double z = std::max(1e-9, 0.05 * d / e.len); side = t > z && t < 1 - z; } }      /* in front of a corner, as that of a cusp, one edge says nothing */
  // next to a curved edge its polygon may be on the wrong side of the point: the edge decides, unless another one (a straight edge as well) is nearer
  int uses = 0; if (best < 1e300 && side) { BBox near; near.add(X); near.grow(best); for (int ih : O.edges.hits(near)) { const HE &h = O.he[ih]; if (h.e == be) { uses++; continue; } BBox b = E[h.e].box; b.grow(best + E[h.e].sag); double t; if (!b.has(X)) continue; const double d = eproject(h.e, X, t); if (d < best * (1 - 1e-9)) { side = false; break; }
        if (d <= best * (1 + 1e-6) && t > 1e-9 && t < 1 - 1e-9) { const V3 T = etangent(h.e, t) * (h.rev ? -1.0 : 1.0), n = ev().surf(F[f].surf).normal(uv.u, uv.v); if (dot(X - epoint(h.e, t), cross(n, T)) * bs < 0) { side = false; break; } } }      /* two edges that touch, equally near */ }
  if (best < 1e300 && side) return bs > 0 || uses > 1 ? 1 : -1;      // a slit, where the face goes on behind the edge
  return w % 2 ? 1 : -1; }

const Facets &Model::facets(int f) const {
  auto it = fc.find(f); if (it != fc.end()) return *it->second;
  enclose(*this, f);
  auto R = std::make_shared<Facets>(); const Surf<double> &S = ev().surf(F[f].surf);
  std::map<std::pair<int, int>, int> id; std::map<int, int> inner; std::vector<V2> P; std::vector<V3> X; std::vector<std::pair<int, int>> seg;      // id: points at the ends of edges, inner: first of the others of an edge
  double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
  // at a pole of a NURBS patch the outline has two corners in the chart, joined by the side that is one point
  std::vector<std::vector<char>> open; bool poles = false; for (auto &l : F[f].loops) { open.emplace_back(l.size(), 0); if (S.type == ST::Nurbs) for (size_t i = 0; i < l.size(); i++) { const HE &g = l[(i + 1) % l.size()]; std::vector<V2> q; pole_corner(S, epoly_uv(F[f].surf, l[i].e, l[i].rev).back(), epoly_uv(F[f].surf, g.e, g.rev)[0], q); if (!q.empty()) open.back()[i] = 1, poles = true; } }
  for (size_t il = 0; il < F[f].loops.size(); il++) { const auto &l = F[f].loops[il]; const size_t nl = l.size(); for (size_t ih = 0; ih < nl; ih++) { const HE &h = l[ih]; auto uv = epoly_uv(F[f].surf, h.e, false); const Edge &e = E[h.e]; int n = (int)uv.size(), prev = -1;
    auto fresh = [&](int k) { P.push_back(uv[k]); X.push_back(e.poly[k]); lo[0] = std::min(lo[0], uv[k].u); hi[0] = std::max(hi[0], uv[k].u); lo[1] = std::min(lo[1], uv[k].v); hi[1] = std::max(hi[1], uv[k].v); return (int)P.size() - 1; }; const auto old = inner.find(h.e); int from = old == inner.end() ? -1 : old->second;
    for (int k = 0; k < n; k++) { int z; if (k && k < n - 1) { if (old != inner.end()) z = from + k - 1; else { z = fresh(k); if (k == 1) from = z; } }
      else { auto key = std::make_pair(-1, k ? e.v1 : e.v0); if (poles) { const bool start = (k == 0) != h.rev; const size_t c = start ? (ih + nl - 1) % nl : ih; if (open[il][c]) key = {-2 - (int)(1000 * il + c), start}; } const auto it = id.find(key); if (it != id.end()) z = it->second; else z = id[key] = fresh(k); }
      if (prev >= 0) seg.push_back({std::min(prev, z), std::max(prev, z)});
      prev = z; }
    if (n > 2) inner.emplace(h.e, from); } }
  if (poles) for (size_t il = 0; il < open.size(); il++) for (size_t c = 0; c < open[il].size(); c++) if (open[il][c]) { const int k = -2 - (int)(1000 * il + c), A = id.at({k, 0}), B = id.at({k, 1}); seg.push_back({std::min(A, B), std::max(A, B)}); }
  std::sort(seg.begin(), seg.end());
  size_t nb = P.size(); V3 x, su, sv; double du = hi[0] - lo[0], dv = hi[1] - lo[1]; S.d1((lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2, x, su, sv); double a = norm(su), b = norm(sv);
  if (!(a > 0)) a = 1; 
  if (!(b > 0)) b = 1;
  if (S.type != ST::Plane) {
    auto turn = [&](bool alongu) { double mx = 0; for (int j = 1; j < 6; j++) { V3 pn; double s = 0; for (int i = 0; i <= 12; i++) { double p = lo[0] + du * (alongu ? (i + 0.01) / 12.02 : j / 6.0), q = lo[1] + dv * (alongu ? j / 6.0 : (i + 0.01) / 12.02); V3 n = S.normal(p, q);
        if (!(dot(n, n) > 0.5)) continue; 
        if (i) s += std::acos(std::min(1.0, std::max(-1.0, dot(n, pn)))); 
        pn = n; } mx = std::max(mx, s); } return mx; };
    int nu = std::min(80, (int)std::ceil(turn(true) / 0.2)), nv = std::min(80, (int)std::ceil(turn(false) / 0.2));
    nu = std::max(1, nu); nv = std::max(1, nv); double hu = du / nu, hv = dv / nv; auto loops = face_uv(f);
    // points of a grid inside the outline and at least 0.3 of its width away from it. Its rows need only the sides next to them
    struct Side { V2 A, B, s; double l; }; std::vector<Side> sides; auto scaled = [&](double hu, double hv) { sides.clear(); for (auto &l : loops) for (size_t k = 0; k < l.size(); k++) { const V2 A = l[k], B = l[(k + 1) % l.size()], s{(B.u - A.u) / hu, (B.v - A.v) / hv}; sides.push_back({A, B, s, dot2(s, s) + 1e-300}); } };
    auto place = [&](const std::vector<Side> &near, const V2 &q, double hu, double hv) { int w = 0; double dm = 1e300; for (auto &z : near) { const V2 &A = z.A, &B = z.B; if ((A.v > q.v) != (B.v > q.v)) { double o = orient2(A, B, q); if ((B.v > A.v) ? o > 0 : o < 0) w++; }
        const V2 r{(q.u - A.u) / hu, (q.v - A.v) / hv}; const double t = std::min(1.0, std::max(0.0, dot2(r, z.s) / z.l)); const V2 d = r - z.s * t; dm = std::min(dm, dot2(d, d)); if (dm < 0.08) return; }
      if (w % 2 && std::sqrt(dm) > 0.3) { P.push_back(q); X.push_back(S.eval<double>(q.u, q.v)); } };
    if (S.type == ST::Sphere) {                               // rings around the pole of the chart: even on the sphere, not in the chart
      const double st = 0.2, r1 = std::max({std::hypot(lo[0], lo[1]), std::hypot(lo[0], hi[1]), std::hypot(hi[0], lo[1]), std::hypot(hi[0], hi[1])}); const V2 one = project(S, S.o + S.ez * std::cos(st) * S.a + S.ex * std::sin(st) * S.a); const double c = len2(one) / std::tan(st / 2);
      for (int i = 0; i * st < PI - 0.5 * st; i++) { const double th = i * st, r = c * std::tan(th / 2); if (r > r1) break; const double h = 0.5 * c * st / (std::cos(th / 2) * std::cos(th / 2)); scaled(h, h); const int n = i ? std::max(6, (int)std::ceil(2 * PI * std::sin(th) / st)) : 1; for (int j = 0; j < n; j++) { const double a = 2 * PI * (j + 0.5 * (i % 2)) / n + 0.01 * i; place(sides, {r * std::cos(a), r * std::sin(a)}, h, h); } } }
    else if (nu > 1 || nv > 1) { scaled(hu, hv); std::vector<std::vector<Side>> rows(nv > 1 ? nv + 1 : 1); auto height = [&](int j) { return nv > 1 ? lo[1] + hv * j : lo[1] + dv * 0.5; }; for (size_t j = 0; j < rows.size(); j++) { const double v = height((int)j), z = 0.31 * hv; for (auto &q : sides) if (std::min(q.A.v, q.B.v) <= v + z && std::max(q.A.v, q.B.v) >= v - z) rows[j].push_back(q); }
      for (int i = 0; i <= (nu > 1 ? nu : 0); i++) for (size_t j = 0; j < rows.size(); j++) place(rows[j], {nu > 1 ? lo[0] + hu * i : lo[0] + du * 0.5, height((int)j)}, hu, hv); } }
  std::vector<V2> Q = P; for (auto &q : Q) { q.u *= a; q.v *= b; }
  Tri2 T; try { T.build(Q); } catch (const std::runtime_error &e) { char z[120]; const V3 x = E[F[f].loops[0][0].e].poly[0]; std::snprintf(z, sizeof z, " in its chart, near (%.6g, %.6g, %.6g)", x.x, x.y, x.z); throw std::runtime_error("face " + std::to_string(f) + ": " + e.what() + z); }
  for (size_t i = 0, j; i < seg.size(); i = j) { for (j = i; j < seg.size() && seg[j] == seg[i]; j++) {} if (T.constrain(seg[i].first, seg[i].second, (j - i) % 2)) continue;
    size_t before = 0, after = 0; auto count = [&](size_t &n) { for (auto &l : F[f].loops) for (auto &h : l) n += E[h.e].poly.size(); }; count(before); const bool ok = untangle(f, a, b); count(after); if (ok && after > before) return facets(f);
    throw std::runtime_error("face " + std::to_string(f) + ": boundary recovery failed in its chart (self-intersecting loops?)"); }
  std::vector<int> in(T.t.size(), -1); std::vector<int> st{T.v2t[nb == 0 ? 0 : (int)P.size()]}; in[st[0]] = 0;
  while (!st.empty()) { int q = st.back(); st.pop_back(); for (int k = 0; k < 3; k++) { int r = T.n[q][k]; if (r >= 0 && in[r] < 0) { in[r] = in[q] ^ (T.c[q][k] == 1); st.push_back(r); } } }
  bool whole = true; for (size_t q = 0; q < T.t.size(); q++) if (in[q] == 1) { R->t.push_back(T.t[q]); whole = whole && *std::max_element(T.t[q].begin(), T.t[q].end()) < (int)P.size(); }
  if (R->t.empty() || !whole) {      // the polygon has no inside: a straight edge is a chord in the chart of a spline, and can lie on another edge there. Its pieces are divided where they are off the edge
    std::map<int, std::set<double>> cut; for (auto &l : F[f].loops) for (auto &h : l) { const auto uv = epoly_uv(F[f].surf, h.e, false); const auto &t = E[h.e].pf; for (size_t k = 0; k + 1 < uv.size() && uv.size() < 300; k++) { const V2 g = (uv[k] + uv[k + 1]) * 0.5; const double z = 0.5 * (t[k] + t[k + 1]); if (norm(S.eval<double>(g.u, g.v) - epoint(h.e, z)) > 1e-9 * E[h.e].len) cut[h.e].insert(z); } }
    if (!cut.empty()) { refine(cut); return facets(f); } }
  R->uv = P; R->x = X; if (!whole) throw std::runtime_error("face " + std::to_string(f) + ": its outline is not closed"); if (R->t.empty()) throw std::runtime_error("face " + std::to_string(f) + ": empty triangulation");
  for (auto &p : X) R->box.add(p);
  if (S.type != ST::Plane) { struct Far { double d; V3 c; V2 g; }; std::vector<Far> later; for (auto &t : R->t) { V3 c = (X[t[0]] + X[t[1]] + X[t[2]]) * (1 / 3.); V2 g = (P[t[0]] + P[t[1]] + P[t[2]]) * (1 / 3.); V3 x, su, sv; S.d1(g.u, g.v, x, su, sv); const V3 m = cross(su, sv), w = c - x; const double l = norm(m), h = std::fabs(dot(m, w)) / l, t2 = std::max(0.0, dot(w, w) - h * h);      // the distance along the normal at the place in the chart, unless that is far from the foot
      if (l > 0 && t2 <= 4 * h * h) R->dev = std::max(R->dev, h); else later.push_back({norm(w), c, g}); }
    // The foot is no farther away than the place in the chart: most of these triangles cannot change the largest distance.
    std::sort(later.begin(), later.end(), [](const Far &a, const Far &b) { return a.d > b.d; }); for (auto &q : later) { if (q.d <= R->dev) break; R->dev = std::max(R->dev, std::fabs(sdist(S, q.c, nullptr, nullptr, &q.g))); } }
  else for (auto &l : F[f].loops) for (auto &h : l) R->dev = std::max(R->dev, E[h.e].sag);
  R->dev *= 1.5; return *(fc[f] = R); }
double Model::fdev(int f) const { if (!flat(f)) return facets(f).dev; double r = 0; for (auto &l : F[f].loops) for (auto &h : l) r = std::max(r, E[h.e].sag); return 1.5 * r; }
void Model::sound(int f) const {
  if (double a; heir.count(f) && inherited(f, a)) return; if (outline(f).sound) return; enclose(*this, f);
  { const Outline &O = outline(f); if (O.sound) return; bool bad = false;
    O.segs.pairs([&](int i, int j) { if (bad) return; const V2 &a = O.seg[i].first, &b = O.seg[i].second, &c = O.seg[j].first, &d = O.seg[j].second; auto same = [](const V2 &x, const V2 &y) { return x.u == y.u && x.v == y.v; }; if (same(b, c) || same(a, d) || same(a, c) || same(b, d)) return; /* no crossing inside of both */ const double s = orient2(a, b, c), t = orient2(a, b, d); if (!((s > 0 && t < 0) || (s < 0 && t > 0))) return; const double x = orient2(c, d, a), y = orient2(c, d, b); bad = (x > 0 && y < 0) || (x < 0 && y > 0); });
    if (bad && !untangle(f)) throw std::runtime_error("face " + std::to_string(f) + ": the outline crosses itself"); }
  outline(f).sound = true; }
bool Model::nested(int f) const {      // for outlines that do not cross, but may touch: most of some points of each tell it
  if (F[f].loops.size() < 2) return true; const auto P = face_uv(f); std::vector<BBox> box(P.size()); for (size_t i = 0; i < P.size(); i++) for (auto &x : P[i]) box[i].add({x.u, x.v, 0});
  const auto within = [&](const V2 &x, size_t i) { if (!box[i].has({x.u, x.v, 0})) return false; bool in = false; const auto &p = P[i]; for (size_t j = 0; j < p.size(); j++) { const V2 &a = p[j], &b = p[(j + 1) % p.size()]; if ((a.v > x.v) != (b.v > x.v) && x.u < a.u + (b.u - a.u) * (x.v - a.v) / (b.v - a.v)) in = !in; } return in; };
  for (size_t i = 1; i < P.size(); i++) for (size_t j = 0; j < P.size(); j++) if (j != i && (j == 0 || box[i].hits(box[j]))) { int in = 0; const size_t n = std::min<size_t>(P[i].size(), 9); for (size_t k = 0; k < n; k++) in += within(P[i][k * P[i].size() / n], j) ? 1 : -1; if (n && (j == 0 ? in < 0 : in > 0)) return false; }
  return true; }
double Model::cone6(int f, const V3 &O, double *area2) const {
  double v = 0, a = 0; if (flat(f)) { sound(f); const auto &S = ev().surf(F[f].surf); const V3 n = cross(S.ex, S.ey); if (!heir.count(f) || !inherited(f, a)) a = outline(f).a2; v = dot(S.o - O, n) * a; a *= norm(n); }      // the axes of the chart need not be unit vectors
  else { auto &q = facets(f); if (!q.summed && !q.x.empty()) { for (auto &t : q.t) { const V3 n = cross(q.x[t[1]] - q.x[t[0]], q.x[t[2]] - q.x[t[0]]); q.about += dot(q.x[t[0]] - q.x[0], n); q.turn = q.turn + n; q.area2 += norm(n); } q.summed = true; } if (!q.x.empty()) v = q.about + dot(q.x[0] - O, q.turn), a = q.area2; }
  if (area2) *area2 = std::fabs(a); return v; }
// Box of a face. A coordinate is largest on the outline or where the normal of the surface has the direction of the axis. On planes, cylinders and cones it is then
// constant along a whole line, which ends at the outline; spheres and tori have a few such points. No triangles are needed, except for splines.
BBox Model::fbox(int f) const {
  auto it = fbc.find(f); if (it != fbc.end()) return it->second; const auto &S = ev().surf(F[f].surf); BBox b; if (S.type == ST::Nurbs) { auto &q = facets(f); b = q.box; b.grow(q.dev); }      // the edges bulge out of the triangles as well
  for (auto &l : F[f].loops) for (auto &h : l) { BBox q = E[h.e].box; q.grow(E[h.e].sag); b.add(q); }
  auto top = [&](const V3 &X) { bool in = true; for (int k = 0; k < 3; k++) in = in && X[k] >= b.lo[k] && X[k] <= b.hi[k]; if (in) return; const V2 c = project(S, X);
    if (norm(S.eval<double>(c.u, c.v) - X) < 1e-9 * (std::fabs(S.a) + std::fabs(S.b)) + 1e-300 && locate(f, X, c, 0) >= 0) b.add(X); };      // the point opposite the pole of a sphere has no place in the chart
  if (S.type == ST::Apex) top(S.o);
  if (S.type == ST::Sphere) for (int k = 0; k < 3; k++) for (double s : {-1., 1.}) { V3 e; e[k] = s; top(S.o + e * S.a); }
  if (S.type == ST::Torus) for (int k = 0; k < 3; k++) { V3 e; e[k] = 1; const double z = dot(e, S.ez); const V3 r = e - S.ez * z; const double q = norm(r); if (q < 1e-12) continue;      // a whole circle, which ends at the outline
    for (double s : {-1., 1.}) for (double g : {-1., 1.}) top(S.o + r * (g * S.a / q) + e * (s * S.b)); }
  return fbc[f] = b; }
void collect(const Model &m, const Body &b, std::vector<int> &fs, std::vector<int> &es, std::vector<int> &vs) {
  auto once = [](std::vector<int> &v) { by_number(v, [](int i) { return i; }); v.erase(std::unique(v.begin(), v.end()), v.end()); };
  fs = b.faces; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) fs.push_back(u.f);
  once(fs); es = b.edges; for (int i : fs) for (auto &l : m.F[i].loops) for (auto &h : l) es.push_back(h.e);
  once(es); vs = b.verts; for (int i : es) { vs.push_back(m.E[i].v0); vs.push_back(m.E[i].v1); } once(vs); }
std::array<std::vector<int>, 2> thin_contacts(const Model &m, const Body &b) {
  std::vector<int> faces; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) faces.push_back(u.f);
  std::sort(faces.begin(), faces.end()); std::set<int> joint; for (size_t i = 1; i < faces.size(); i++) if (faces[i] == faces[i - 1]) joint.insert(faces[i]);      // between two solids
  faces.erase(std::unique(faces.begin(), faces.end()), faces.end()); std::unordered_map<int, std::vector<int>> at; for (int i = 0; i < (int)faces.size(); i++) for (auto &l : m.F[faces[i]].loops) for (auto &h : l) at[h.e].push_back(i);
  // The faces around a vertex form one fan where the solid is sound: they hang together by the edges that end there.
  std::set<int> on, shared; std::array<std::vector<int>, 2> r; std::unordered_map<int, std::vector<std::pair<int, int>>> fans; for (int f : joint) for (auto &l : m.F[f].loops) for (auto &h : l) for (int v : {m.E[h.e].v0, m.E[h.e].v1}) shared.insert(v);
  for (auto &q : at) { const Edge &e = m.E[q.first]; if (q.second.size() > 2) { bool two = false; for (int i : q.second) two = two || joint.count(faces[i]); if (!two) r[0].push_back(q.first), on.insert(e.v0), on.insert(e.v1); }
    for (int v : {e.v0, e.v1}) { auto &w = fans[v]; for (int i : q.second) w.push_back({q.second[0], i}); if (e.v0 == e.v1) break; } }
  for (auto &q : fans) { if (on.count(q.first) || shared.count(q.first)) continue; std::map<int, int> up; std::function<int(int)> root = [&](int i) { auto it = up.find(i); if (it == up.end()) { up[i] = i; return i; } return it->second == i ? i : it->second = root(it->second); };
    for (auto &p : q.second) { const int a = root(p.first), c = root(p.second); up[a] = c; } int n = 0; for (auto &p : up) n += p.first == p.second; if (n > 1) r[1].push_back(q.first); }
  for (auto &v : r) std::sort(v.begin(), v.end()); return r; }
std::vector<int> touching(const Model &m, const Body &b, const std::set<int> &at) {
  std::vector<int> r; if (at.empty()) return r; const bool few = at.size() <= 16; const int lo = *at.begin(), hi = *at.rbegin(); std::vector<char> is; if ((size_t)(hi - (long long)lo) <= 64 * at.size() + 4096) { is.assign((size_t)(hi - lo) + 1, 0); for (int v : at) is[v - lo] = 1; }
  auto one = [&](int v) { return v >= lo && v <= hi && (is.empty() ? at.count(v) > 0 : is[v - lo] != 0); };
  auto ends = [&](int f) { if (few) { const BBox &q = m.ebox(f); if (std::none_of(at.begin(), at.end(), [&](int v) { return q.has(m.V[v].x); })) return false; } for (auto &l : m.F[f].loops) for (auto &h : l) if (one(m.E[h.e].v0) || one(m.E[h.e].v1)) return true; return false; };
  for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) if (ends(u.f)) r.push_back(u.f); std::sort(r.begin(), r.end()); r.erase(std::unique(r.begin(), r.end()), r.end()); return r; }
const BBox &Model::ebox(int f) const {
  const auto it = ebc.find(f); if (it != ebc.end()) return it->second; BBox r; for (auto &l : F[f].loops) for (auto &h : l) { const Edge &e = E[h.e]; BBox q = e.box; q.grow(e.sag); r.add(q); r.add(V[e.v0].x); r.add(V[e.v1].x); } return ebc[f] = r; }
BBox Model::bbox(const Body &b) const {
  BBox r; auto face = [&](int f) { r.add(fbox(f)); r.add(ebox(f)); }; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) face(u.f); for (int f : b.faces) face(f);
  for (int i : b.edges) { BBox q = E[i].box; q.grow(E[i].sag); r.add(q); r.add(V[E[i].v0].x); r.add(V[E[i].v1].x); } for (int i : b.verts) r.add(V[i].x); return r; }
bool Model::inherited(int f, double &a2) const {
  std::vector<int> way; for (int i = f;; i = heir.at(i).was) { if (auto k = plain2.find(i); k != plain2.end()) { a2 = k->second; break; } if (auto o = uvc.find(i); o != uvc.end() && o->second->sound) { a2 = o->second->a2; break; } if (!heir.count(i)) { if (way.empty()) return false; try { sound(i); } catch (const std::runtime_error &) { return false; } a2 = outline(i).a2; break; } way.push_back(i); }
  for (size_t k = way.size(); k-- > 0;) { const Heir &h = heir.at(way[k]); try { sound(h.after); } catch (const std::runtime_error &) { return false; } const double x = outline(h.before).a2; a2 += outline(h.after).a2 - x; } if (!way.empty()) plain2[f] = a2; return true; }
V2 Model::interior_uv(int f) const {
  if (flat(f)) {      // middle of the widest gap between the outlines on a few lines, then the same across it
    const Outline &O = outline(f); const auto &S = ev().surf(F[f].surf); BBox B; for (auto &q : O.segs.b) B.add(q);
    auto gaps = [&](bool alongu, double at) { std::vector<double> x; O.segs.walk([&](const BBox &b) { return alongu ? b.lo.y <= at && b.hi.y >= at : b.lo.x <= at && b.hi.x >= at; }, [&](int i) { V2 a = O.seg[i].first, b = O.seg[i].second; if (!alongu) std::swap(a.u, a.v), std::swap(b.u, b.v); if ((a.v > at) != (b.v > at)) x.push_back(a.u + (b.u - a.u) * ((at - a.v) / (b.v - a.v))); }); std::sort(x.begin(), x.end()); return x; };
    std::vector<std::pair<double, V2>> c; for (double w : {0.5, 0.31, 0.72, 0.13, 0.9, 0.04, 0.97}) { const double v = B.lo.y + w * (B.hi.y - B.lo.y); const auto x = gaps(true, v); for (size_t i = 0; i + 1 < x.size(); i += 2) c.push_back({x[i] - x[i + 1], V2{0.5 * (x[i] + x[i + 1]), v}}); }
    std::stable_sort(c.begin(), c.end(), [](const std::pair<double, V2> &a, const std::pair<double, V2> &b) { return a.first < b.first; }); if (c.size() > 6) c.resize(6);
    for (auto &q : c) { V2 p = q.second; const auto y = gaps(false, p.u); for (size_t i = 0; i + 1 < y.size(); i += 2) if (y[i] <= p.v && p.v <= y[i + 1]) p.v = 0.5 * (y[i] + y[i + 1]); if (locate(f, S.eval<double>(p.u, p.v), p, 0) == 1) return p; } }
  auto &q = facets(f); std::vector<std::pair<double, int>> o;
  for (size_t i = 0; i < q.t.size(); i++) { V3 a = q.x[q.t[i][0]], b = q.x[q.t[i][1]], c = q.x[q.t[i][2]]; double A = norm(cross(b - a, c - a)); o.push_back({-A / (norm(b - a) + norm(c - b) + norm(a - c) + 1e-300), (int)i}); }
  std::sort(o.begin(), o.end()); const Surf<double> &S = ev().surf(F[f].surf);
  for (auto &z : o) { auto &t = q.t[z.second]; V2 c = (q.uv[t[0]] + q.uv[t[1]] + q.uv[t[2]]) * (1 / 3.); if (locate(f, S.eval<double>(c.u, c.v), c, 0) == 1) return c; }
  // Narrower than the triangles are away from the surface: beside the middle of an edge, as far as the face reaches there.
  V2 best; double far = 0; for (auto &l : F[f].loops) for (auto &h : l) for (double w : {0.5, 0.23, 0.81}) { const V3 P = epoint(h.e, w), T = etangent(h.e, w) * (h.rev ? -1.0 : 1.0); const V2 a = project(S, P); const V3 in = unit(cross(S.normal(a.u, a.v), T)); for (double r = 0.25 * E[h.e].len; r > std::max(far, 1e-9 * E[h.e].len); r *= 0.5) { const V2 c = project(S, P + in * r, &a); if (locate(f, S.eval<double>(c.u, c.v), c, 0) == 1) { best = c; far = r; break; } } }
  if (far > 0) return best;
  auto &t = q.t[o[0].second]; return (q.uv[t[0]] + q.uv[t[1]] + q.uv[t[2]]) * (1 / 3.); }
void Inside::build() {
  ready = true; size_t n = 0; for (auto &sh : s.shells) n += sh.size(); u.reserve(n); fb.reserve(n); for (auto &sh : s.shells) for (auto &q : sh) { u.push_back(q); BBox b = m.fbox(q.f); b.grow(3 * m.fdev(q.f)); fb.push_back(b); box.add(b); } }
// Signed crossings of a ray with the triangles, or with the polygons of flat faces; ok is false if it passes so close to an edge or a point that rounding could decide.
double Inside::turns(const V3 &X, bool &ok) {
  static const V3 D[4] = {unit(V3(0.9123, 0.2871, 0.3517)), unit(V3(-0.3311, 0.8877, 0.2713)), unit(V3(0.1973, -0.4177, 0.8619)), unit(V3(-0.6127, -0.5519, -0.5011))};
  for (auto &d : D) { ok = true; int w = 0; const V3 q(1 / d.x, 1 / d.y, 1 / d.z); auto hit = [&](const BBox &b) { double lo = 0, hi = 1e300; for (int k = 0; k < 3; k++) { double a = (b.lo[k] - X[k]) * q[k], c = (b.hi[k] - X[k]) * q[k]; if (a > c) std::swap(a, c); const double e = 1e-12 * (std::fabs(a) + std::fabs(c)); lo = std::max(lo, a - e); hi = std::min(hi, c + e); } return lo <= hi; };
    faces.walk(hit, [&](int i) { if (!ok) return;
      const int f = u[i].f; if (m.flat(f)) { const auto &S = m.ev().surf(m.F[f].surf); const V3 n = unit(cross(S.ex, S.ey)), r = S.o - X; const double c = dot(d, n), h = dot(r, n); if (std::fabs(c) < 1e-9 || std::fabs(h) <= 1e-14 * (norm(S.o) + norm(X))) { ok = false; return; } if (h / c < 0) return;
        const V2 p = project(S, X + d * (h / c)); int k = 0; const auto &O = m.outline(f); O.segs.walk([&](const BBox &b) { const double e = 1e-12 * (std::fabs(p.v) + std::fabs(b.hi.y - b.lo.y)); return b.hi.x >= p.u - e && b.lo.y <= p.v + e && b.hi.y >= p.v - e; }, [&](int j) { const V2 a = O.seg[j].first - p, b = O.seg[j].second - p; const double z = cross2(a, b), la = len2(a), lb = len2(b); if (std::fabs(z) <= 1e-12 * la * lb && dot2(a, b) <= 1e-12 * la * lb) ok = false; if ((a.v > 0) != (b.v > 0) && ((b.v > a.v) ? z > 0 : z < 0)) k++; }); if (k % 2) w++; return; }
      const Facets &Q = m.facets(f); Q.grow_tree();
      Q.tree.walk(hit, [&](int k) { if (!ok) return; const auto &t3 = Q.t[k]; const V3 a = Q.x[t3[0]] - X, b = Q.x[t3[1]] - X, c = Q.x[t3[2]] - X; const double x = dot(d, cross(a, b)), y = dot(d, cross(b, c)), z = dot(d, cross(c, a)), la = norm(a), lb = norm(b), lc = norm(c), e = 1e-12 * std::max(la * lb, std::max(lb * lc, la * lc));
      if ((x > e || y > e || z > e) && (x < -e || y < -e || z < -e)) return; if (std::fabs(x) <= e || std::fabs(y) <= e || std::fabs(z) <= e) { ok = false; return; } const double t = dot(a, cross(b, c)); if (std::fabs(t) <= 1e-12 * la * lb * lc) { ok = false; return; } if ((t > 0) == (x > 0)) w += x > 0 ? 1 : -1; }); });
    if (ok) return w; }
  return 0; }
// Side of the points near a place without thickness, on edge e or at its vertex v: -1 if the solid is thin there, 1 if a gap in it is, 0 if unknown. A step from the
// edge into one of its two faces ends behind the other face if the solid lies between them.
int Inside::cusp(int e, int v, double f) {
  const double least = 100 * m.tol * box.diag(); double best = 0; int r = 0; std::vector<int> es; if (v < 0) es.push_back(e); else for (auto &z : u) for (auto &l : m.F[z.f].loops) for (auto &h : l) if (m.E[h.e].v0 == v || m.E[h.e].v1 == v) if (std::find(es.begin(), es.end(), h.e) == es.end()) es.push_back(h.e);
  for (int k : es) { const double t = v < 0 ? f : m.E[k].v0 == v ? 0.05 : 0.95, h = 0.01 * m.E[k].len; const V3 Q = m.epoint(k, t), T = m.etangent(k, t); struct Side { int f, sign; V3 in; }; std::vector<Side> w;
    for (auto &z : u) for (auto &l : m.F[z.f].loops) for (auto &a : l) if (a.e == k) { const auto &S = m.ev().surf(m.F[z.f].surf); const V2 c = project(S, Q); w.push_back({z.f, z.sign, unit(cross(S.normal(c.u, c.v), T)) * (a.rev ? -1. : 1.)}); }
    if (w.size() != 2 || dot(w[0].in, w[1].in) <= 0) continue;      // faces that leave the edge to opposite sides, as a wall and its rounding: neither thin nor a gap
    double g = h; auto at = [&](int i) { const auto &A = m.ev().surf(m.F[w[i].f].surf); const V2 c = project(A, Q + w[i].in * g); return std::make_pair(A.eval<double>(c.u, c.v), c); };      // as far as both faces reach
    auto both = [&] { const auto a = at(0), b = at(1); return m.locate(w[0].f, a.first, a.second, 0) == 1 && m.locate(w[1].f, b.first, b.second, 0) == 1; }; while (g > 1e-5 * h && !both()) g *= 0.5; if (g <= 1e-5 * h) continue;
    for (;;) { for (int i = 0; i < 2; i++) { const double d = sdist(m.ev().surf(m.F[w[1 - i].f].surf), at(i).first) * w[1 - i].sign; if (std::fabs(d) > best) best = std::fabs(d), r = d < 0 ? -1 : 1; }
      if (best > least || g > 20 * h) break; g *= 2; if (!both()) break; } }      /* faces with a contact of higher order: farther away */
  return best > least ? r : 0; }      // a Boolean operation of a larger part may not have distinguished thinner ones: their sign means nothing
// Away from the faces the triangles decide (parity of a ray). Closer to a face than its triangles are to the surface, the nearest point of the exact
// boundary decides, on whatever it lies: in a face by the normal, on an edge or a vertex by the sum of the normals of the faces there, weighted with
// their angles (Baerentzen and Aanaes, 2005).
// A closed shell whose faces all lie on one sphere or one torus is the whole of it: the distance from the surface tells the side, without triangles.
static bool round_shell(const Model &m, const Solid &s) {
  if (s.shells.size() != 1) return false; const Surf<double> *A = nullptr; for (auto &q : s.shells[0]) { const auto &S = m.ev().surf(m.F[q.f].surf); if (S.type != ST::Sphere && !(S.type == ST::Torus && S.b > 0 && S.b < S.a)) return false; if (!A) { A = &S; continue; }
    const double e = 1e-14 * (std::fabs(S.a) + norm(S.o)); if (S.type != A->type || norm(S.o - A->o) > e || std::fabs(S.a - A->a) > e || std::fabs(S.b - A->b) > e || (S.type == ST::Torus && norm(cross(S.ez, A->ez)) > 1e-14)) return false; }
  return A; }
// A closed shell whose faces lie on one cylinder and on two planes across its axis is the rod between the planes: these surfaces bound no other finite part of space. One face for each end;
// the side must look away from the axis.
static bool rod_shell(const Model &m, const Solid &s, Inside::Rod &R) {
  if (s.shells.size() != 1 || s.shells[0].size() < 3 || s.shells[0].size() > 6) return false; int side = -1, ends = 0; std::vector<double> low, top; for (auto &q : s.shells[0]) if (const auto &S = m.ev().surf(m.F[q.f].surf); S.type == ST::Cone) { if (side < 0) side = m.F[q.f].surf; if (!one_cylinder(S, m.ev().surf(side))) return false; }
  if (side < 0) return false; const Surf<double> &C = m.ev().surf(side); if (!(C.a > 0) || std::fabs(norm(C.ez) - 1) > 1e-14) return false; std::map<int, std::pair<int, int>> uses;
  for (auto &q : s.shells[0]) { const Face &F = m.F[q.f]; for (auto &l : F.loops) for (auto &h : l) (h.rev != (q.sign < 0) ? uses[h.e].first : uses[h.e].second)++; const V3 X = m.epoint(F.loops[0][0].e, 0.5); const auto &S = m.ev().surf(F.surf); const V2 c = project(S, X); const V3 n = S.normal(c.u, c.v) * double(q.sign), x = X - C.o; const double h = dot(x, C.ez);
    if (S.type == ST::Cone) { if (!(dot(n, x - C.ez * h) > 0)) return false; continue; } if (S.type != ST::Plane || F.loops.size() != 1 || ends == 2 || norm(cross(n, C.ez)) > 1e-14) return false; (dot(n, C.ez) > 0 ? top : low).push_back(h); ends++; }
  if (low.size() != 1 || top.size() != 1 || !(top[0] > low[0])) return false; for (auto &q : uses) if (q.second.first != 1 || q.second.second != 1) return false; R.o = C.o; R.axis = C.ez; R.r = C.a; R.lo = low[0]; R.hi = top[0]; return true; }
int Inside::classify(const V3 &X, double tl) {
  if (round < 0) round = round_shell(m, s) ? 1 : rod_shell(m, s, rod) ? 2 : 0;
  if (round == 2) { const V3 x = X - rod.o; const double z = dot(x, rod.axis), a = norm(x - rod.axis * z) - rod.r, b = std::max(rod.lo - z, z - rod.hi), d = a > 0 && b > 0 ? std::hypot(a, b) : std::max(a, b); return std::fabs(d) <= tl ? 0 : d < 0 ? 1 : -1; }
  if (round) { const FaceUse &q = s.shells[0][0]; const auto &S = m.ev().surf(m.F[q.f].surf); V2 c; double d = sdist(S, X, &c); if (S.type == ST::Sphere) { const V2 z = c; d = (norm(X - S.o) - S.a) * (dot(S.normal(z.u, z.v), S.eval<double>(z.u, z.v) - S.o) > 0 ? 1 : -1); } return std::fabs(d) <= tl ? 0 : d * q.sign < 0 ? 1 : -1; }
  if (!ready) build(); BBox b = box; b.grow(tl); if (!b.has(X)) return -1; if (!fb.empty()) faces = BoxTree(std::move(fb)), fb.clear(); /* many points are outside of the box */ double best = 1e300, wall[2] = {1e300, 1e300}, dev = 0; int sg = 0; bool near = false; std::vector<int> seen; V3 foot; const double thin = 2 * m.tol * box.diag(); BBox q; q.add(X); q.grow(tl);
  auto face = [&](int i, bool all) -> bool {      // true: on the face
    const auto &S = m.ev().surf(m.F[u[i].f].surf); V2 uv; bool in; const double d = sdist(S, X, &uv, &in), a = std::fabs(d); if (!all) { const double w = 4 * m.fdev(u[i].f); if (a > w + tl) return false; near = true; dev = std::max(dev, w); } seen.push_back(i);
    if (a >= best + thin || !in) return false; const V3 Q = S.eval<double>(uv.u, uv.v); const int l = m.locate(u[i].f, Q, uv, tl); if (l < 0) return false; if (a <= tl) return true; const int o = d * u[i].sign < 0 ? 1 : -1; double &w = wall[o > 0]; w = std::min(w, a); if (l > 0 && a < best) best = a, sg = o, foot = Q; return false; };
  for (int i : faces.hits(q)) if (face(i, false)) return 0;
  if (near) {
    double R = best; auto edges = [&](int i, auto f) { for (auto &l : m.F[u[i].f].loops) for (auto &h : l) f(h.e); }; double t; for (int i : seen) edges(i, [&](int e) { BBox c = m.E[e].box; c.grow(std::min(R, 1e100) + m.E[e].sag); if (c.has(X)) R = std::min(R, m.eproject(e, X, t, R)); });
    BBox r; r.add(X); r.grow(R + thin); const std::vector<int> old = seen, hit = faces.hits(r); for (int i : hit) if (std::find(old.begin(), old.end(), i) == old.end() && face(i, true)) return 0;
    int e = -1; double f = 0; for (int i : hit) edges(i, [&](int k) { if (k == e) return; BBox c = m.E[k].box; c.grow(std::min(best, R) * (1 + 1e-9) + m.E[k].sag); double g; if (!c.has(X)) return; const double d = m.eproject(k, X, g, best); if (d < best * (1 - 1e-9)) best = d, e = k, f = g, sg = 0; });
    if (e >= 0 && best <= tl) return 0;
    // Two opposite walls closer together than the tolerance, as beside surfaces that touch: they may lie in the wrong order, so the nearest one alone means nothing. The ball
    // around X is empty, and a point in it away from the walls is on the same side: farther away they count together. The same holds for two edges, as beside a cusp.
    bool twins = false; if (e >= 0 && f > 1e-9 && f < 1 - 1e-9) for (int i : hit) edges(i, [&](int k) { if (twins || k == e) return; BBox c = m.E[k].box; c.grow(best + thin + m.E[k].sag); double g; twins = c.has(X) && m.eproject(k, X, g) <= best + thin; });
    if (best < 1e300 && best > thin && (twins || std::max(wall[0], wall[1]) <= best + thin)) { static thread_local int depth = 0; struct Deeper { Deeper() { depth++; } ~Deeper() { depth--; } } deeper; const V3 n = X - (e < 0 ? foot : m.epoint(e, f)), t = cross(n, V3(0.61, 0.53, 0.59)); if (depth < 40) return classify(X + n * 0.85 + t * (0.4 * best / (norm(t) + 1e-300)), 0); }      /* not straight on, where opposite walls can be as far away as these */
    if (e >= 0) { const V3 P = m.epoint(e, f); const int v = f < 1e-9 ? m.E[e].v0 : f > 1 - 1e-9 ? m.E[e].v1 : -1; V3 n; bool ok = true, sector = false; double all = 0; const V3 D = X - P; struct Wall { double a, s; }; std::vector<Wall> walls; std::vector<std::array<int, 2>> fan;      // walls: angle at the edge between X and a face, side of it; fan: the two edges of each corner at the vertex
      for (auto &z : u) { const auto &S = m.ev().surf(m.F[z.f].surf); for (auto &l : m.F[z.f].loops) for (size_t k = 0; k < l.size() && ok; k++) { const HE &a = l[k], &c = l[(k + 1) % l.size()]; if (v < 0 ? a.e != e : (a.rev ? m.E[a.e].v0 : m.E[a.e].v1) != v) continue;
          const V2 w = project(S, P); if (S.type == ST::Apex && std::hypot(w.u, w.v) < 1e-9 * m.E[e].len) { ok = false; break; } const V3 N = S.normal(w.u, w.v); double g = 1;
          // where a face runs through its own axis, as a ring around a rim narrower than its tube, the normal depends on the side from which one comes: no more use than at the tip of a cone
          if (v >= 0 && S.type != ST::Plane && S.type != ST::Sphere) for (const auto &q : {std::make_pair(a, !a.rev), std::make_pair(c, (bool)c.rev)}) { const V2 b = project(S, m.epoint(q.first.e, q.second ? 1 - 1e-4 : 1e-4), &w); if (dot(S.normal(b.u, b.v), N) < 1 - 1e-3) ok = false; } if (!ok) break; if (v < 0) { const V3 o = cross(N, m.etangent(e, f) * (a.rev ? -1. : 1.)); walls.push_back({std::atan2(norm(cross(o, D)), dot(o, D)), dot(N, D) * z.sign}); } else fan.push_back({a.e, c.e});
          if (v >= 0) { const V3 p = m.etangent(c.e, c.rev ? 1 : 0) * (c.rev ? -1 : 1), o = m.etangent(a.e, a.rev ? 0 : 1) * (a.rev ? 1 : -1); g = std::atan2(dot(N, cross(p, o)), dot(p, o)); if (g <= 0) g += 2 * PI; if (g < 1e-4 || g > 2 * PI - 1e-4) { ok = false; sector = true; } }      /* edges with one tangent: no angle or all of it */ n = n + N * (g * z.sign); all += g; } }
      // Where a solid touches itself along the edge the face next to X in the angle around the edge decides; at such a vertex, or one with a cusp, the mean normal means nothing.
      if (ok && walls.size() > 2) { std::sort(walls.begin(), walls.end(), [](const Wall &x, const Wall &y) { return x.a < y.a; }); if (walls[1].a - walls[0].a > 1e-6 || walls[0].s * walls[1].s > 0) return walls[0].s < 0 ? 1 : -1; ok = false; sector = true; }
      if (ok && v >= 0) { std::vector<int> open{fan[0][0]}, seen; for (size_t k = 0; k < open.size(); k++) for (auto &c : fan) for (int q : {0, 1}) if (c[q] == open[k] && std::find(open.begin(), open.end(), c[1 - q]) == open.end()) open.push_back(c[1 - q]); std::map<int, int> uses; for (auto &c : fan) for (int q : c) uses[q]++; for (auto &q : uses) sector = sector || q.second > 2 || std::find(open.begin(), open.end(), q.first) == open.end(); if (sector) ok = false; }
      // The normals cancel where the solid ends in a cusp or a crack does, as beside surfaces that touch: no thickness is left there. No other point is nearest to X in
      // such a place than one outside of the cusp, or in the solid beside the crack.
      if (ok && norm(n) < (v < 0 ? 3e-3 : 1e-4) * all) { const int c = cusp(e, v, f); if (c) return c; ok = false; }      /* the edge itself is only as exact as the tolerance: its small angle means as little */
      const double d = dot(X - P, n); if (ok && std::fabs(d) > 1e-6 * best * norm(n)) sg = d < 0 ? 1 : -1; 
      // No normal tells the side here: at the tip of a cone, where a face runs through its own axis, where a solid touches itself. A ray does if the boundary is farther away than its triangles are
      // from it. Else: nothing of the boundary is closer to X than `best`, so a point in this ball is on the same side, and another place is the nearest one to it. Away from P first, which doubles
      // the distance from it; not straight on, for the reason above. Inside of such a walk 0 says that the side is not known.
      if (!sg && (sector || best <= dev)) { static thread_local int depth = 0, left = 0; struct Deeper { Deeper() { if (!depth++) left = 60; } ~Deeper() { depth--; } }; const V3 t = cross(D, V3(0.61, 0.53, 0.59)), away = D * (0.85 / best) + t * (0.4 / (norm(t) + 1e-300));
        { Deeper deeper; for (const V3 &k : {away, V3(0.43, 0.37, 0.41), V3(-0.5, 0.3, -0.39), V3(0.26, -0.57, 0.32), V3(-0.2, -0.33, -0.58)}) if (left-- > 0) if (const int c = classify(X + k * best, 0)) return c; } if (depth && best <= dev) return 0; } }
    if (sg) return sg; }
  bool ok; const double w = turns(X, ok); if (ok) return std::fabs(std::fmod(w, 2)) > 0.5 ? 1 : -1;      // the orientation of the triangles does not matter for the parity
  double a = 0; for (auto &q : u) { const Facets &f = m.facets(q.f); for (auto &t : f.t) { const V3 A = f.x[t[0]] - X, B = f.x[t[1]] - X, C = f.x[t[2]] - X; const double la = norm(A), lb = norm(B), lc = norm(C); a += q.sign * 2 * std::atan2(dot(A, cross(B, C)), la * lb * lc + dot(A, B) * lc + dot(B, C) * la + dot(C, A) * lb); } }
  return a > 2 * PI ? 1 : -1; }
int Model::classify(const Solid &s, const V3 &X, double tl) const { return Inside(*this, s).classify(X, tl); }
}  // namespace sc
