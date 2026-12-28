// Edges for the writers of STEP and IGES. The kernel keeps an edge as the intersection of two surfaces; a file needs a curve. Most of these curves are
// known exactly: conics (a plane and a quadric), circles about the axis of a surface of revolution, curves u = const or v = const of a spline surface, plane
// sections of extruded splines. A candidate is taken only if it lies on both surfaces to rounding. Everything else is fitted, with a measured error.
#include "exchange.hpp"
#include <functional>
#include "build.hpp"
#include "text.hpp"
namespace sc {
namespace {
constexpr double FIT = 1e-9;                                 // wanted distance of a fitted curve, relative to the length of the edge
constexpr double EXACT = 1e-12;                              // distance from the surfaces that counts as rounding, relative to the size of the numbers

// ---------------------------------------------------------------- splines as plain numbers
using Rows = std::vector<double>;                            // control points one after the other, m numbers each
void insert_knot(int p, std::vector<double> &K, Rows &H, int m, double x) {
  const int n = (int)H.size() / m, s = std::min(n - 1, int(std::upper_bound(K.begin(), K.end(), x) - K.begin()) - 1); Rows G(H.size() + m);
  for (int i = 0; i <= n; i++) { const double a = i <= s - p ? 1 : i > s ? 0 : (x - K[i]) / (K[i + p] - K[i]); for (int c = 0; c < m; c++) G[i * m + c] = (a > 0 ? a * H[i * m + c] : 0) + (a < 1 ? (1 - a) * H[(i - 1) * m + c] : 0); }
  K.insert(K.begin() + s + 1, x); H.swap(G); }
// the part from a to b
void cut(int p, std::vector<double> &K, Rows &H, int m, double a, double b) {
  const double z = 1e-13 * (K.back() - K[0]); const int n0 = (int)H.size() / m; if (a <= K[p] + z) a = K[p]; if (b >= K[n0] - z) b = K[n0]; for (double &k : K) { if (std::fabs(k - a) <= z) k = a; if (std::fabs(k - b) <= z) k = b; }
  for (double x : {a, b}) if (x > K[p] && x < K[H.size() / m]) for (int k = (int)std::count(K.begin(), K.end(), x); k < p; k++) insert_knot(p, K, H, m, x);
  const int i = int(std::upper_bound(K.begin(), K.end(), a) - K.begin()) - 1 - p, j = b >= K[H.size() / m] ? (int)H.size() / m - 1 : int(std::lower_bound(K.begin(), K.end(), b) - K.begin()) - 1;
  H = Rows(H.begin() + i * m, H.begin() + (j + 1) * m); std::vector<double> k(p + 1, a); for (int q = i + p + 1; q <= j; q++) k.push_back(K[q]); k.insert(k.end(), p + 1, b); K = k; }
Curve<double> spline(int p, std::vector<double> K, const Rows &H, bool rational) {
  Curve<double> c; c.type = CT::Nurbs; c.p = p; for (size_t i = 0; i < H.size(); i += 4) { const double w = rational ? H[i + 3] : 1; c.cp.push_back(V3(H[i], H[i + 1], H[i + 2]) * (1 / w)); if (rational) c.w.push_back(w); }
  c.k = std::make_shared<std::vector<double>>(std::move(K)); return c; }
Rows homogeneous(const std::vector<V3> &P, const std::vector<double> &w) { Rows H; for (size_t i = 0; i < P.size(); i++) { const double g = w.empty() ? 1 : w[i]; for (int c = 0; c < 3; c++) H.push_back(P[i][c] * g); H.push_back(g); } return H; }
// A spline between two of its parameters: only that part, without joints that the shape does not need.
Curve<double> part(const Curve<double> &c, double t0, double t1) {
  std::vector<double> K = *c.k; Rows H = homogeneous(c.cp, c.w); cut(c.p, K, H, 4, std::min(t0, t1), std::max(t0, t1)); remove_knots(c.p, K, H, 4);
  Curve<double> r = spline(c.p, K, H, !c.w.empty()); r.t0 = K[0]; r.t1 = K.back(); if (t1 < t0) std::swap(r.t0, r.t1); return r; }

// Interpolation at the sites x: band matrix, totally positive, so no pivoting.
std::vector<V3> interpolate(const std::vector<double> &K, int p, const std::vector<double> &x, std::vector<V3> P) {
  const int n = (int)x.size(), w = 2 * p + 1; std::vector<double> A(n * w, 0.0); auto at = [&](int i, int j) -> double & { return A[i * w + j - i + p]; };
  for (int i = 0; i < n; i++) { const int s = find_span(K, p, n, x[i]); double N[16]; basis(K, p, s, x[i], N); for (int j = 0; j <= p; j++) if (N[j] != 0) at(i, s - p + j) = N[j]; }
  for (int c = 0; c < n; c++) for (int i = c + 1; i < std::min(n, c + p + 1); i++) { const double f = at(i, c) / at(c, c); if (f == 0) continue; for (int j = c + 1; j < std::min(n, c + p + 1); j++) at(i, j) -= f * at(c, j); P[i] += P[c] * -f; }
  for (int c = n - 1; c >= 0; c--) { for (int j = c + 1; j < std::min(n, c + p + 1); j++) P[c] += P[j] * -at(c, j); P[c] = P[c] * (1 / at(c, c)); }
  return P; }

// ---------------------------------------------------------------- adaptive fit
struct Knot { double t; int mult; };
void add_break(std::vector<Knot> &b, double t, int mult) { if (t < 1e-7 || t > 1 - 1e-7) return; for (auto &k : b) if (std::fabs(k.t - t) < 1e-7) { k.mult = std::max(k.mult, mult); return; } b.push_back({t, mult}); }
// Spline of degree 5 over [0, 1] through exact points at the averages of its knots; spans are divided where it is more than tol away. site(t, current curve): exact point for
// the parameter t; miss(t, X): distance of the point X of the spline from the exact curve. b: knots to start with; multiple ones where the curve is less smooth.
template <class Site, class Miss> OutCurve fit(std::vector<Knot> b, Curve<double> c, double tol, Site site, Miss miss) {
  constexpr int p = 5; OutCurve r; r.fitted = true; std::vector<std::pair<double, V3>> had; struct Span { double a, b, e; }; std::vector<Span> old;      // had: exact points of the round before; old: its spans with their distances
  for (int round = 0;; round++) {
    std::sort(b.begin(), b.end(), [](const Knot &x, const Knot &y) { return x.t < y.t; }); std::vector<double> K(p + 1, 0.0), x, at{0}; for (auto &k : b) { K.insert(K.end(), k.mult, k.t); at.push_back(k.t); } K.insert(K.end(), p + 1, 1.0); at.push_back(1);
    const int n = (int)K.size() - p - 1; std::vector<V3> P; for (int i = 0; i < n; i++) { double s = 0; for (int j = 1; j <= p; j++) s += K[i + j]; x.push_back(i == 0 ? 0 : i == n - 1 ? 1 : s / p); } for (double t : x) { const auto q = std::lower_bound(had.begin(), had.end(), t, [](const std::pair<double, V3> &a, double b) { return a.first < b; }); P.push_back(q != had.end() && q->first == t ? q->second : site(t, c)); } had.clear(); for (int i = 0; i < n; i++) had.push_back({x[i], P[i]});
    const V3 A = P.front(), B = P.back(); c = Curve<double>(); c.type = CT::Nurbs; c.p = p; c.cp = interpolate(K, p, x, std::move(P)); c.cp.front() = A; c.cp.back() = B; c.k = std::make_shared<std::vector<double>>(K);
    // What a new knot changes fades quickly along the spline: a span that has three old ones on both sides and was good keeps its distance.
    std::vector<Knot> more; r.err = 0; const int ns = (int)at.size() - 1; std::vector<double> kept(ns, -1); { size_t j = 0; for (int i = 0; i < ns; i++) { while (j < old.size() && old[j].a < at[i]) j++; if (j < old.size() && old[j].a == at[i] && old[j].b == at[i + 1]) kept[i] = old[j].e; } }
    std::vector<Span> now; auto still = [&](int i) { if (!(kept[i] >= 0 && kept[i] < 0.5 * tol)) return false; for (int j = std::max(0, i - 3); j <= std::min(ns - 1, i + 3); j++) if (kept[j] < 0) return false; return true; };
    for (size_t i = 0; i + 1 < at.size(); i++) { const double h = at[i + 1] - at[i]; double e = 0; if (still((int)i)) e = kept[i]; else for (double w : {0.1, 0.35, 0.65, 0.9}) { const double t = at[i] + w * h; e = std::max(e, miss(t, c)); } now.push_back({at[i], at[i + 1], e}); r.err = std::max(r.err, e);
      if (e > tol && h > 1e-6) { const int k = std::max(2, std::min(round ? 4 : 6, (int)std::ceil((round ? 1.05 : 1.5) * std::pow(e / tol, 1.0 / (p + 1)))));      /* the first spans are too long for the rule of the error */ for (int j = 1; j < k; j++) more.push_back({at[i] + h * j / k, 1}); } }
    if (more.empty() || round == 24 || n > 1500) break; b.insert(b.end(), more.begin(), more.end()); old.swap(now); }
  c.t0 = 0; c.t1 = 1; r.c = c; return r; }

// Knot lines of a spline surface that a curve crosses, as knots of the fit. at(t): place in the chart; q: places at the parameters x.
template <class F> void crossings(const Surf<double> &S, const std::vector<double> &x, const std::vector<V2> &q, F at, std::vector<Knot> &b) {
  if (S.type != ST::Nurbs) return;
  for (int d = 0; d < 2; d++) { const auto &K = d ? *S.kv : *S.ku; const int p = d ? S.pv : S.pu; const auto kn = rough(K, p, 5); const double z = 1e-9 * (kn.back() - kn[0]); auto c = [&](const V2 &a) { return d ? a.v : a.u; };
    for (size_t j = 1; j + 1 < kn.size(); j++) { const double k = kn[j]; const int smooth = p - (int)std::count(K.begin(), K.end(), k) - (S.hasoff ? 1 : 0), mult = std::min(5, 5 - std::max(0, smooth));
      for (size_t i = 0; i + 1 < x.size(); i++) { double lo = x[i], hi = x[i + 1], fl = c(q[i]) - k, fh = c(q[i + 1]) - k; if (std::fabs(fl) < z && std::fabs(fh) < z) continue; if (std::fabs(fl) < z || std::fabs(fh) < z) { add_break(b, std::fabs(fl) < z ? lo : hi, mult); continue; } if ((fl > 0) == (fh > 0)) continue;
        V2 g = q[i]; for (int it = 0; it < 40 && hi - lo > 1e-7; it++) { double t = it % 3 == 2 ? 0.5 * (lo + hi) : lo + (hi - lo) * fl / (fl - fh); g = at(t, g); const double y = c(g) - k; if (std::fabs(y) < z) { lo = hi = t; break; } if ((y > 0) == (fl > 0)) lo = t, fl = y; else hi = t, fh = y; }
        add_break(b, 0.5 * (lo + hi), mult); } } } }

// ---------------------------------------------------------------- the edge as intersection of two surfaces
struct Meet {
  Model &m; int id; const Edge &e; const Surf<double> &A, &B; double size; V2 g[2]; bool have = false; struct Tangent { V2 c; V3 Y, u, v; V2 at(const V3 &X) const { const V3 h = X - Y; const double uu = dot(u, u), uv = dot(u, v), vv = dot(v, v), p = dot(h, u), q = dot(h, v), z = uu * vv - uv * uv; return {c.u + (p * vv - q * uv) / z, c.v + (q * uu - p * uv) / z}; } } last[2]; bool known = false;      // last: tangent planes at the last point found
  Meet(Model &m_, int i) : m(m_), id(i), e(m_.E[i]), A(m_.ev().surf(e.s1)), B(m_.ev().surf(e.s2)), size(std::max({e.len, norm(m_.V[e.v0].x), norm(m_.V[e.v1].x)})) { for (auto *s : {&A, &B}) if (s->type != ST::Plane && s->type != ST::Nurbs) size = std::max(size, norm(s->o)); V3 n; double d; for (int i = 0; i < 2; i++) chart[i] = !upright(i ? B : A, e.poly[e.poly.size() / 2], n, d); }
  struct Feet { double t; V2 c[2]; }; std::vector<Feet> feet; double bend = 0; bool chart[2] = {true, true};      // places in both charts of points of the edge, by a parameter; bend: largest error after a step over the square of the one before; chart: false if the normal at a point needs no place
  mutable int window = -1; mutable double over[6];      // over: weights of the polynomial through the places from this one on, without the factors that depend on t
  void keep(double t) {
    window = -1;
    auto i = std::lower_bound(feet.begin(), feet.end(), t, [](const Feet &a, double b) { return a.t < b; }); if (i != feet.begin() && (i == feet.end() || t - (i - 1)->t < i->t - t)) --i; const Feet f{t, {g[0], g[1]}};      // i: the nearest one
    if (i != feet.end() && std::fabs(i->t - t) < 1e-3) *i = f; else feet.insert(i != feet.end() && i->t < t ? i + 1 : i, f); }      // a polynomial through two places side by side magnifies their errors
  // The places at t from six neighbours, by the polynomial through them. False if there are too few.
  bool foresee(double t, V2 *c) const {
    const int n = (int)feet.size(), w = 6; if (n < w) return false; const int i = int(std::lower_bound(feet.begin(), feet.end(), t, [](const Feet &a, double b) { return a.t < b; }) - feet.begin()), a = std::min(n - w, std::max(0, i - w / 2)); c[0] = c[1] = V2{0, 0};
    const Feet *const F = &feet[a]; if (window != a) { window = a; for (int j = 0; j < w; j++) { double d = 1; for (int k = 0; k < w; k++) if (k != j) d *= F[j].t - F[k].t; over[j] = 1 / d; } }
    double left[6], l = 1; for (int j = 0; j < w; j++) left[j] = l, l *= t - F[j].t; l = 1; for (int j = w; j-- > 0; l *= t - F[j].t) { const double g = left[j] * l * over[j]; for (int q = 0; q < 2; q++) if (chart[q]) c[q] = c[q] + F[j].c[q] * g; }
    return true; }
  V3 end(int k) const { return m.V[k ? e.v1 : e.v0].x; }
  // Newton iteration for the point and its places in both charts at once: each step meets the plane and two tangent planes and needs no projection. Planes and surfaces of revolution give the normal at X itself, without a place. False if it does not settle.
  // far: start from the last tangent planes although they belong to a point farther away, and take only a result close to X0; otherwise the place is projected.
  // enough: error of X that does not matter. guess: the places, if they are known well.
  bool tangents(const V3 &X0, const V3 &t, V3 &X, bool far, double enough, const V2 *guess = nullptr) {
    Tangent T[2]; double before = 1e300, first = 0; V2 c[2]; if (far && !(known && norm(last[0].Y - X0) < 0.1 * e.len && norm(last[1].Y - X0) >= 0.02 * e.len)) return false; auto inside = [&](int i) { const Surf<double> &S = i ? B : A; return S.type != ST::Nurbs ? c[i] : V2{std::min((*S.ku)[S.nu], std::max((*S.ku)[S.pu], c[i].u)), std::min((*S.kv)[S.nv], std::max((*S.kv)[S.pv], c[i].v))}; };
    for (int i = 0; i < 2; i++) if (!chart[i]) continue; else if (guess) c[i] = guess[i], c[i] = inside(i); else if (known && (far || norm(last[i].Y - X0) < 0.02 * e.len)) c[i] = last[i].at(X0), c[i] = inside(i); else c[i] = project(i ? B : A, X0, have ? &g[i] : nullptr);      // from far away it could find another branch
    X = X0; for (int k = 0; k < 10; k++) { V3 n[2]; double r[2]; for (int i = 0; i < 2; i++) { Tangent &q = T[i]; if (!chart[i]) { q.Y = X; if (!upright(i ? B : A, X, n[i], r[i])) return false; continue; } q.c = c[i]; (i ? B : A).d1(c[i].u, c[i].v, q.Y, q.u, q.v); const V3 w = cross(q.u, q.v); const double l = norm(w); if (!(l > 1e-9 * norm(q.u) * norm(q.v))) return false; n[i] = w * (1 / l); r[i] = dot(n[i], X - q.Y); if (!k && guess && !(norm(X - q.Y) < 1e-3 * e.len)) return false; }
      const V3 a = cross(n[0], n[1]); const double D = dot(t, a); if (!(std::fabs(D) > 0.02)) return false; const V3 d = (cross(n[1], t) * r[0] + cross(t, n[0]) * r[1] + a * dot(t, X - X0)) * (1 / D); X = X - d; double l = norm(d); if (!k) first = l;
      for (int i = 0; i < 2; i++) if (chart[i]) { l = std::max(l, norm(X - T[i].Y)); c[i] = T[i].at(X); const V2 w = inside(i); if (std::fabs(w.u - c[i].u) > 1e-9 || std::fabs(w.v - c[i].v) > 1e-9) return false; c[i] = w; }
      if (k && before > 1e-5 * e.len && l > 1e-13 * size) bend = std::max(bend, l / (before * before));
      if (l < 1e-15 * size || (!k && guess && bend > 0 && 10 * bend * l * l < enough) || (k && l < 1e-4 * before && l * (l / before) < enough) || (k > 1 && l > 0.3 * before && l < 1e-14 * size)) { if (norm(X - X0) > (far ? 0.002 * e.len : 3 * first + 1e-12 * size)) return false; for (int i = 0; i < 2; i++) { if (chart[i]) g[i] = c[i]; last[i] = T[i]; } return have = known = true; } before = l; }
    return false; }
  // The point of the edge in the plane through X with normal t. Where the surfaces touch, their normals do not give it, and the edge itself is used.
  V3 operator()(const V3 &X0, V3 t, double enough = 0, const V2 *guess = nullptr) {
    t = unit(t); V3 X; enough = std::max(enough, 1e-17 * size); if ((guess && tangents(X0, t, X, false, enough, guess)) || tangents(X0, t, X, true, enough) || tangents(X0, t, X, false, enough)) return X; X = X0; double before = 1e300; V2 *G[2] = {have ? &g[0] : nullptr, have ? &g[1] : nullptr};
    for (int k = 0; k < 12; k++) { V3 n[2]; double r[2]; for (int i = 0; i < 2; i++) { const Surf<double> &s = i ? B : A; g[i] = project(s, X, G[i]); G[i] = &g[i]; n[i] = s.normal(g[i].u, g[i].v); r[i] = dot(n[i], X - s.eval<double>(g[i].u, g[i].v)); } have = true;
      const V3 a = cross(n[0], n[1]); const double D = dot(t, a); if (!(std::fabs(D) > 0.02)) break; const V3 d = (cross(n[1], t) * r[0] + cross(t, n[0]) * r[1] + a * dot(t, X - X0)) * (1 / D); X = X - d; const double l = norm(d);
      if (l < 1e-15 * size || (k && l * (l / before) < 1e-16 * size) || (k > 1 && l > 0.3 * before && l < 1e-12 * size)) return X; before = l; }
    have = false; double f; m.eproject(id, X0, f); return m.epoint(id, f); }
  double off(const V3 &X, V2 *a, V2 *b) const { return std::max(std::fabs(sdist(A, X, a, nullptr, A.type == ST::Nurbs && have ? a : nullptr)), std::fabs(sdist(B, X, b, nullptr, B.type == ST::Nurbs && have ? b : nullptr))); }
  // Is this curve the edge? It must lie on both surfaces, and between the ends on the same branch as the edge.
  bool accept(OutCurve &r, int n = 9) {
    const Curve<double> &c = r.c; auto X = [&](double w) { return c.eval<double>(c.t0 + (c.t1 - c.t0) * w); }; const double z = EXACT * size, gap = std::max(norm(X(0) - end(0)), norm(X(1) - end(1))); if (!(gap <= 10 * z + 5e-8 * e.len)) return false; r.err = gap;      // a vertex where the surfaces touch is itself known to the root of rounding only
    V2 a, b; for (int i = 0; i <= n; i++) { const double d = off(X(double(i) / n), &a, &b); have = true; if (!(d <= z)) { have = false; return false; } r.err = std::max(r.err, d); } have = false;
    for (double w : {0.21, 0.5, 0.83}) { double f; if (!(m.eproject(id, X(w), f) <= 1e-7 * e.len)) return false; } return true; }
  // Angles of an ellipse at the ends of the edge, followed along its points.
  bool turn(Curve<double> &c) const {
    auto angle = [&](const V3 &X) { return std::atan2(dot(X - c.o, c.ey) / c.b, dot(X - c.o, c.ex) / c.a); }; c.t0 = angle(end(0)); double t = c.t0; for (size_t i = 1; i < e.poly.size(); i++) { const double a = angle(i + 1 == e.poly.size() ? end(1) : e.poly[i]); t = a - 2 * PI * std::round((a - t) / (2 * PI)); } c.t1 = t;
    return std::fabs(c.t1 - c.t0) > 1e-9 && std::fabs(c.t1 - c.t0) < 2 * PI + 1e-9; }
};
V3 across(const V3 &z) { return unit(std::fabs(z.x) < 0.6 * norm(z) ? cross(z, V3(1, 0, 0)) : cross(z, V3(0, 1, 0))); }

bool circle_about(Meet &E, const V3 &o, const V3 &axis, OutCurve &r) {
  const V3 z = unit(axis), A = E.end(0); Curve<double> c; c.type = CT::Ellipse; c.o = o + z * dot(A - o, z); c.a = c.b = norm(A - c.o); if (!(c.a > 1e-9 * E.e.len)) return false;
  c.ex = (A - c.o) * (1 / c.a); c.ex = unit(c.ex - z * dot(c.ex, z)); c.ey = cross(z, c.ex); if (!E.turn(c)) return false; r.c = c; return E.accept(r); }
// Section of a cylinder, cone or sphere by the plane through p with unit normal n: an ellipse, or an arc of a parabola, hyperbola or slender ellipse as a rational spline of degree 2.
bool plane_section(Meet &E, const Surf<double> &Q, V3 p, const V3 &n, OutCurve &r) {
  const V3 A = E.end(0), B = E.end(1), z = unit(Q.ez); const bool ball = Q.type == ST::Sphere; const double a = Q.type == ST::Apex ? 0 : Q.a, b = Q.type == ST::Apex ? std::tan(Q.a) : ball ? 0 : Q.b;
  auto M = [&](const V3 &v) { return ball ? v : v - z * ((1 + b * b) * dot(v, z)); }; const V3 lin = ball ? V3() : z * (-a * b); auto f = [&](const V3 &X) { const V3 q = X - Q.o; return dot(q, M(q)) + 2 * dot(lin, q) - a * a; }; auto grad = [&](const V3 &X) { return M(X - Q.o) + lin; };      // f = 0 on the surface
  const V3 x = across(n), y = cross(n, x); const double xx = dot(x, M(x)), xy = dot(x, M(y)), yy = dot(y, M(y)), D = xx * yy - xy * xy, s = 0.5 * (xx + yy), h = std::hypot(0.5 * (xx - yy), xy), big = s + h, small = s - h;
  if (small > 1e-6 * big) { for (int it = 0; it < 2; it++) { const V3 g = grad(p); const double u = dot(g, x), v = dot(g, y); p = p + x * ((xy * v - yy * u) / D) + y * ((xy * u - xx * v) / D); }
    const double F = -f(p); if (!(F > 0)) return false; Curve<double> c; c.type = CT::Ellipse; c.o = p; c.a = std::sqrt(F / small); c.b = std::sqrt(F / big); const double w = 0.5 * std::atan2(2 * xy, xx - yy); c.ey = x * std::cos(w) + y * std::sin(w); c.ex = cross(c.ey, n);      // the large eigenvalue belongs to the short axis
    if (c.a - c.b < 1e-13 * c.a) { c.b = c.a; const V3 q = A - c.o; c.ex = unit(q - n * dot(q, n)); c.ey = cross(n, c.ex); } if (!E.turn(c)) return false; r.c = c; return E.accept(r); }
  // tangents at the ends meet in the middle control point; its weight follows from the point of the conic on the line to the middle of the chord
  const V3 ta = cross(n, grad(A)), tb = cross(n, grad(B)), w = cross(ta, tb); const double ww = dot(w, w); if (!(ww > 1e-20 * dot(ta, ta) * dot(tb, tb))) return false;
  const V3 P = A + ta * (dot(cross(B - A, tb), w) / ww), C = (A + B) * 0.5, d = P - C; const double q2 = dot(d, M(d)), q1 = dot(d, grad(C)), q0 = f(C), disc = q1 * q1 - q2 * q0; if (!(disc >= 0)) return false; const double root = std::sqrt(disc);
  for (double s1 : {q0 / (-q1 - root), q0 / (-q1 + root)}) if (s1 > 0 && s1 < 1 - 1e-6) { Curve<double> c; c.type = CT::Nurbs; c.p = 2; c.k = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 0, 1, 1, 1}); c.cp = {A, P, B}; c.w = {1, s1 / (1 - s1), 1}; r.c = c; if (E.accept(r)) return true; }
  return false; }
bool conic(Meet &E, OutCurve &r) {
  const Surf<double> *S[2] = {&E.A, &E.B}; if (S[0]->type == ST::Nurbs || S[1]->type == ST::Nurbs) return false; const bool flat[2] = {S[0]->type == ST::Plane, S[1]->type == ST::Plane};
  const V3 A = E.end(0), B = E.end(1), d = B - A; if (norm(d) > 1e-3 * E.e.len) { Curve<double> c; c.type = CT::Line; c.o = A; c.ex = d; r.c = c; if (E.accept(r, 5)) return true; if (flat[0] && flat[1]) return false; }
  auto quadric = [](const Surf<double> &s) { return s.type == ST::Cone || s.type == ST::Apex || s.type == ST::Sphere; };
  for (int k = 0; k < 2; k++) if (flat[k] && quadric(*S[1 - k]) && plane_section(E, *S[1 - k], S[k]->o, S[k]->normal(0, 0), r)) return true;
  for (int k = 0; k < 2; k++) { const auto &s = *S[k], &o = *S[1 - k]; if (flat[k]) continue; if (s.type != ST::Sphere && circle_about(E, s.o, s.ez, r)) return true; if (s.type == ST::Sphere && o.type == ST::Sphere && norm(o.o - s.o) > 1e-6 * E.e.len && circle_about(E, s.o, o.o - s.o, r)) return true;
    if (s.type == ST::Torus && flat[1 - k]) { const V3 e = cross(s.ez, o.normal(0, 0)); if (norm(e) > 0.9) for (double q : {s.a, -s.a}) if (circle_about(E, s.o + unit(e) * q, o.normal(0, 0), r)) return true; } }      // meridian
  // two curved surfaces that meet in a plane curve (equal cylinders at a mitre), or a plane that touches a torus twice
  const V3 X = E.m.epoint(E.id, 0.15), Y = E.m.epoint(E.id, 0.5), Z = E.m.epoint(E.id, 0.85), u = Y - X, v = Z - X, n0 = cross(u, v); if (!(norm(n0) > 1e-6 * E.e.len * E.e.len)) return false; const V3 n = unit(n0);      // not the ends, see accept()
  for (auto &q : E.e.poly) if (std::fabs(dot(q - X, n)) > 1e-7 * E.e.len) return false;
  for (int k = 0; k < 2; k++) if (!flat[1 - k] && quadric(*S[k]) && plane_section(E, *S[k], X, n, r)) return true;
  return circle_about(E, X + (cross(n0, u) * dot(v, v) + cross(v, n0) * dot(u, u)) * (0.5 / dot(n0, n0)), n, r); }

// Curves along u or v of a spline surface, and plane sections of extruded splines (projections of the profile along the direction of extrusion).
bool on_spline(Meet &E, OutCurve &r) {
  for (int k = 0; k < 2; k++) { const Surf<double> &S = k ? E.B : E.A, &O = k ? E.A : E.B; if (S.type != ST::Nurbs || S.hasoff) continue; const auto uv = E.m.epoly_uv(k ? E.e.s2 : E.e.s1, E.id, false); if (uv.size() < 2) continue; const Rows H = homogeneous(S.cp, S.w);
    for (int d = 0; d < 2; d++) {                           // d = 0: u is constant and v runs
      const auto &K = d ? *S.kv : *S.ku, &L = d ? *S.ku : *S.kv; const int p = d ? S.pv : S.pu, q = d ? S.pu : S.pv, n = d ? S.nv : S.nu, l = d ? S.nu : S.nv; auto fix = [&](const V2 &x) { return d ? x.v : x.u; }; auto run = [&](const V2 &x) { return d ? x.u : x.v; }; auto H4 = [&](int i, int j) { return &H[4 * (d ? j * S.nv + i : i * S.nv + j)]; };      // i counts across, j along the curve
      double lo = 1e300, hi = -1e300; for (auto &x : uv) lo = std::min(lo, fix(x)), hi = std::max(hi, fix(x)); const double range = K[n] - K[p], t0 = run(uv.front()), t1 = run(uv.back()); if (!(std::fabs(t1 - t0) > 1e-9 * (L[l] - L[q]))) continue; Rows G(4 * l, 0.0); bool rat = !S.w.empty();
      if (hi - lo < 1e-7 * range) { double c = fix(uv[uv.size() / 2]); for (double x : K) if (std::fabs(x - c) < 1e-9 * range) { c = x; break; } const int s = find_span(K, p, n, c); double N[16]; basis(K, p, s, c, N); for (int j = 0; j < l; j++) for (int i = 0; i <= p; i++) for (int a = 0; a < 4; a++) G[4 * j + a] += N[i] * H4(s - p + i, j)[a]; }
      else if (p == 1 && n == 2 && O.type == ST::Plane) { const V3 m = O.normal(0, 0); auto P = [&](int i, int j) { const double *h = H4(i, j); return V3(h[0], h[1], h[2]) * (1 / h[3]); }; const V3 D = P(1, 0) - P(0, 0); const double z = 1e-14 * E.size, Dm = dot(D, m); bool same = std::fabs(Dm) > 1e-6 * norm(D);
        for (int j = 0; same && j < l; j++) { same = norm(P(1, j) - P(0, j) - D) <= z && std::fabs(H4(0, j)[3] - H4(1, j)[3]) <= 1e-15 * H4(0, j)[3]; const V3 X = P(0, j) + D * (dot(m, O.o - P(0, j)) / Dm); const double g = H4(0, j)[3]; G[4 * j] = X.x * g; G[4 * j + 1] = X.y * g; G[4 * j + 2] = X.z * g; G[4 * j + 3] = g; } if (!same) continue; }
      else continue;
      r.c = part(spline(q, L, G, rat), t0, t1); if (E.accept(r, std::min(200, 3 * (int)r.c.cp.size()))) return true; } }
  return false; }

OutCurve fitted(Meet &E) {
  // a first curve through the points of the edge gives the parameter: chord length
  std::vector<V3> P{E.end(0)}; const Edge &e = E.e; if (e.poly.size() >= 6) for (size_t i = 1; i + 1 < e.poly.size(); i++) P.push_back(e.poly[i]); else for (int i = 1; i < 12; i++) P.push_back(E.m.epoint(E.id, i / 12.0)); P.push_back(E.end(1));
  std::vector<double> x{0}; { std::vector<V3> Q{P[0]}; for (size_t i = 1; i < P.size(); i++) { const double d = norm(P[i] - Q.back()); if (d > 1e-9 * e.len || (i + 1 == P.size() && Q.size() > 1)) { Q.push_back(P[i]); x.push_back(x.back() + d); } } P = Q; } for (double &t : x) t /= x.back(); const int n = (int)x.size();
  Curve<double> c; c.type = CT::Nurbs; c.p = 3; std::vector<double> K(4, 0.0); for (int j = 1; j < n - 3; j++) K.push_back((x[j] + x[j + 1] + x[j + 2]) / 3); K.insert(K.end(), 4, 1.0); c.cp = interpolate(K, 3, x, P); c.k = std::make_shared<std::vector<double>>(K);
  std::vector<Knot> b; for (auto *S : {&E.A, &E.B}) if (S->type == ST::Nurbs) { std::vector<V2> q; if (P.size() == e.poly.size()) q = E.m.epoly_uv(S == &E.A ? e.s1 : e.s2, E.id, false); else for (auto &X : P) { const V2 g = q.empty() ? V2() : q.back(); q.push_back(project(*S, X, q.empty() ? nullptr : &g)); } crossings(*S, x, q, [&](double t, const V2 &g) { return project(*S, c.eval<double>(t), &g); }, b); }
  // one span for about 50 degrees of turning
  std::vector<double> at{0}; for (auto &k : b) at.push_back(k.t); at.push_back(1); std::sort(at.begin(), at.end()); for (size_t i = 0; i + 1 < at.size(); i++) { double w = 0; V3 t = unit(c.d1(at[i])); for (int j = 1; j <= 16; j++) { const V3 s = unit(c.d1(at[i] + (at[i + 1] - at[i]) * j / 16)); w += std::acos(std::min(1.0, std::max(-1.0, dot(s, t)))); t = s; } const int k = std::max(1, std::min(64, (int)std::ceil(w / 0.9))); for (int j = 1; j < k; j++) b.push_back({at[i] + (at[i + 1] - at[i]) * j / k, 1}); }
  const double tol = std::max(FIT * e.len, 4e-15 * E.size); auto exact = [&](double t, const Curve<double> &g, V3 *start = nullptr) { V3 X, d; g.point_d1(t, X, d); if (start) *start = X; V2 c[2]; const bool near = E.foresee(t, c); const V3 Y = E(X, d, start ? 1e-3 * tol : 1e-5 * tol, near ? c : nullptr); if (!start && E.have) E.keep(t); return Y; };      // whether the curve is close enough needs few digits
  return fit(b, c, tol, [&](double t, const Curve<double> &g) { return t <= 0 ? E.end(0) : t >= 1 ? E.end(1) : exact(t, g); }, [&](double t, const Curve<double> &g) { V3 X; const V3 Y = exact(t, g, &X); return norm(Y - X); }); }
}  // namespace

void remove_knots(int p, std::vector<double> &K, std::vector<double> &H, int m, double tol) {
  double size = 0; for (double h : H) size = std::max(size, std::fabs(h)); std::vector<double> inner; for (size_t i = p + 1; i + p + 1 < K.size(); i++) if (K[i] == K[i - 1] && (inner.empty() || inner.back() != K[i])) inner.push_back(K[i]);
  for (double x : inner) while (std::count(K.begin(), K.end(), x) > 1) {
      const int n = (int)H.size() / m, last = int(std::upper_bound(K.begin(), K.end(), x) - K.begin()) - 1, s = last - 1; std::vector<double> t = K; t.erase(t.begin() + last);      // inserting x into t gives K: H_i = a_i G_i + (1 - a_i) G_(i-1)
      auto a = [&](int i) { return (x - t[i]) / (t[i + p] - t[i]); }; Rows G((n - 1) * m); for (int i = 0; i <= s - p; i++) std::copy_n(&H[i * m], m, &G[i * m]); for (int i = s + 1; i < n; i++) std::copy_n(&H[i * m], m, &G[(i - 1) * m]);
      int i = s - p + 1, j = s; while (i < j) { if (a(i) > 1 - a(j)) { const double w = a(i); for (int c = 0; c < m; c++) G[i * m + c] = (H[i * m + c] - (1 - w) * G[(i - 1) * m + c]) / w; i++; } else { const double w = a(j); for (int c = 0; c < m; c++) G[(j - 1) * m + c] = (H[j * m + c] - (w != 0 ? w * G[j * m + c] : 0)) / (1 - w); j--; } }
      double e = 0; for (int c = 0; c < m; c++) e = std::max(e, std::fabs(a(i) * G[i * m + c] + (1 - a(i)) * G[(i - 1) * m + c] - H[i * m + c])); if (!(e <= tol * size)) break; K.swap(t); H.swap(G); } }

OutCurve edge_curve(Model &m, int id) {
  const Edge &e = m.E.at(id); OutCurve r;
  if (e.curve >= 0) { r.c = m.ev().curve(e.curve); if (r.c.type == CT::Nurbs) r.c = part(r.c, e.t0, e.t1); else r.c.t0 = e.t0, r.c.t1 = e.t1; return r; }
  if (e.fit) { r.c = *e.fit; return r; }
  Meet E(m, id); if (conic(E, r) || on_spline(E, r)) return r; return fitted(E); }

OutCurve edge_in_chart(Model &m, int id, int f, const OutCurve &space) {
  const int si = m.F.at(f).surf; const Surf<double> &S = m.ev().surf(si); const Edge &e = m.E.at(id); const Curve<double> &c = space.c; const bool tip = S.type == ST::Apex; const double sa = tip ? std::sin(S.a) : 1;
  auto X = [&](double t) { return t <= 0 ? m.V[e.v0].x : t >= 1 ? m.V[e.v1].x : c.eval<double>(c.t0 + (c.t1 - c.t0) * t); }; const auto uv = m.epoly_uv(si, id, false);
  auto out = [&](const V2 &q, double near) { if (!tip) return V3(q.u, q.v, 0); const double a = std::atan2(q.v, q.u) / sa, T = 2 * PI / sa; return V3(a - T * std::round((a - near) / T), len2(q), 0); }; auto in = [&](const V3 &q) { return tip ? V2{q.y * std::cos(q.x * sa), q.y * std::sin(q.x * sa)} : V2{q.x, q.y}; };
  V2 g; V3 last; auto start = [&] { g = uv.front(); last = out(g, 0); };
  auto place = [&](double t) { V2 q = project(S, X(t), &g); if ((t <= 0 || t >= 1) && pole_side(S, q, X(t))) q = t <= 0 ? uv.front() : uv.back(); g = q; return last = out(q, last.x); };
  // straight in the chart?
  const int n = 12; std::vector<double> x; std::vector<V3> q; std::vector<V2> flat; start(); for (int i = 0; i <= n; i++) { x.push_back(double(i) / n); q.push_back(place(x.back())); flat.push_back(g); } const V3 d = q.back() - q[0]; const double dd = dot(d, d); bool line = dd > 0;
  for (int i = 1; line && i <= n; i++) line = norm(cross(q[i] - q[0], d)) < 1e-10 * dd && dot(q[i] - q[i - 1], d) > 0; if (line) { OutCurve r; r.c.o = q[0]; r.c.ex = d; return r; }
  std::vector<Knot> b; crossings(S, x, flat, [&](double t, const V2 &h) { return project(S, X(t), &h); }, b); if (c.type == CT::Nurbs) for (double k : rough(*c.k, c.p, 5)) add_break(b, (k - c.t0) / (c.t1 - c.t0), std::min(5, 5 - std::max(0, c.p - (int)std::count(c.k->begin(), c.k->end(), k))));
  double before = 2; return fit(b, Curve<double>(), FIT * e.len, [&](double t, const Curve<double> &) { if (t < before) start(); before = t; return place(t); },
    [&](double t, const Curve<double> &k) { const V3 y = k.eval<double>(t); const V2 w = in(y), z = project(S, X(t), &w); return norm(S.eval<double>(w.u, w.v) - S.eval<double>(z.u, z.v)); }); }

// ---------------------------------------------------------------- surfaces for a file
// Offset of a NURBS surface as a B-spline of degree 7 for other programs: many cannot offset a surface with repeated knots.
static Surf<double> plain_spline(const Surf<double> &s) {
  const int p = 7; V3 a = s.cp[0], b = a; for (auto &q : s.cp) for (int i = 0; i < 3; i++) a[i] = std::min(a[i], q[i]), b[i] = std::max(b[i], q[i]); const double size = norm(b - a); const auto bu = rough(*s.ku, s.pu), bv = rough(*s.kv, s.pv);
  for (int n = 8;; n *= 2) {
    std::vector<double> t, K; std::vector<std::vector<double>> inv; for (int i = 0; i <= n; i++) t.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n); interp_matrix(t, p, K, inv);
    auto grid = [&](const std::vector<double> &br, std::vector<double> &x, std::vector<double> &k) { x.clear(); k.assign(p + 1, br[0]); for (size_t c = 0; c + 1 < br.size(); c++) { double w = br[c + 1] - br[c]; for (int i = c ? 1 : 0; i <= n; i++) x.push_back(i == n ? br[c + 1] : br[c] + w * t[i]); for (double q : K) if (q > 0 && q < 1) k.push_back(br[c] + w * q); for (int i = 0; i < (c + 2 < br.size() ? p : p + 1); i++) k.push_back(br[c + 1]); } };
    std::vector<double> x, y, ku, kv; grid(bu, x, ku); grid(bv, y, kv); const int N = (int)x.size(), M = (int)y.size(); std::vector<V3> P(N * M), Q(N * M), R(N * M); for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) P[i * M + j] = s.eval<double>(x[i], y[j]);
    for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) { int c = std::min(i / n, N / n - 1), r = i - c * n; if (r == 0 || r == n) Q[i * M + j] = P[i * M + j]; else for (int k = 0; k <= n; k++) Q[i * M + j] += P[(c * n + k) * M + j] * inv[r][k]; }
    for (int i = 0; i < N; i++) for (int j = 0; j < M; j++) { int c = std::min(j / n, M / n - 1), r = j - c * n; if (r == 0 || r == n) R[i * M + j] = Q[i * M + j]; else for (int k = 0; k <= n; k++) R[i * M + j] += Q[i * M + c * n + k] * inv[r][k]; }
    Surf<double> f; f.type = ST::Nurbs; f.pu = f.pv = p; f.nu = N; f.nv = M; f.ku = std::make_shared<std::vector<double>>(ku); f.kv = std::make_shared<std::vector<double>>(kv); f.cp = R; double err = 0;
    for (int i = 0; i + 1 < N; i++) for (int j = 0; j + 1 < M; j++) { double u = 0.5 * (x[i] + x[i + 1]), v = 0.5 * (y[j] + y[j + 1]); err = std::max(err, norm(f.eval<double>(u, v) - s.eval<double>(u, v))); }
    if (err < 1e-9 * size || n >= 64) return f; } }
Surf<double> surface_out(Model &m, int f) { const auto &s = m.ev().surf(m.F[f].surf); return s.hasoff ? plain_spline(s) : s; }
// Splines whose knots move with the design are stored in Bezier form; other programs would take their joints for kinks.
Net plain_net(const Surf<double> &s) {
  Net n{s.pu, s.pv, s.nu, s.nv, *s.ku, *s.kv, homogeneous(s.cp, s.w), !s.w.empty()}; auto turn = [&](int rows, int cols) { Rows T(n.H.size()); for (int i = 0; i < rows; i++) for (int j = 0; j < cols; j++) std::copy_n(&n.H[4 * (i * cols + j)], 4, &T[4 * (j * rows + i)]); n.H.swap(T); };
  remove_knots(n.pu, n.ku, n.H, 4 * n.nv); n.nu = (int)n.H.size() / (4 * n.nv); turn(n.nu, n.nv); remove_knots(n.pv, n.kv, n.H, 4 * n.nu); n.nv = (int)n.H.size() / (4 * n.nu); turn(n.nv, n.nu); return n; }
Spot inner_point(Model &m, int f) { const V2 c = m.interior_uv(f); const auto &S = m.ev().surf(m.F[f].surf); return {S.eval<double>(c.u, c.v), S.normal(c.u, c.v)}; }
void EdgeReport::add(int e, const OutCurve &q, double len) {
  const auto &c = q.c; (c.type == CT::Line ? lines : c.type == CT::Nurbs ? splines : c.a == c.b ? circles : ellipses)++; fitted += q.fitted; if (q.err > err) err = q.err, edge = e; if (q.err > 1e-7 * len) far.push_back({e, q.err, len}); }
}  // namespace sc
