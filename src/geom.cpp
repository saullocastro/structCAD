#include "geom.hpp"
// Functions with a second version for processors with 256 bit registers, chosen when the program starts. The results are the same to the last bit: no fused operations.
#if defined(__x86_64__) && defined(__gnu_linux__) && !defined(__clang__)
#define SC_WIDE __attribute__((target_clones("avx", "default")))
#else
#define SC_WIDE
#endif
namespace sc {
typedef Patches::Q4 Q4;
// a function for every order keeps the sums in registers
template <int o> static inline __attribute__((always_inline)) void patch_sum(const double *c, int pu, int m, const double (*N)[16], const double (*M)[16], Q4 (*R)[3]) {
  const Q4 zero = {0, 0, 0, 0}; Q4 R00 = zero, R01 = zero, R10 = zero, R02 = zero, R11 = zero, R20 = zero;
  for (int i = 0; i <= pu; i++) { Q4 r0 = zero, r1 = zero, r2 = zero; for (int j = 0; j < m; j++, c += 4) { const Q4 x = {c[0], c[1], c[2], c[3]}; r0 += x * M[0][j]; if (o > 0) r1 += x * M[1][j]; if (o > 1) r2 += x * M[2][j]; }
    R00 += r0 * N[0][i]; if (o > 0) R01 += r1 * N[0][i], R10 += r0 * N[1][i]; if (o > 1) R02 += r2 * N[0][i], R11 += r1 * N[1][i], R20 += r0 * N[2][i]; }
  R[0][0] = R00; if (o > 0) R[0][1] = R01, R[1][0] = R10; if (o > 1) R[0][2] = R02, R[1][1] = R11, R[2][0] = R20; }
SC_WIDE void patch_sums(const double *c, int pu, int m, int o, const double (*N)[16], const double (*M)[16], Q4 (*R)[3]) { if (o == 0) patch_sum<0>(c, pu, m, N, M, R); else if (o == 1) patch_sum<1>(c, pu, m, N, M, R); else patch_sum<2>(c, pu, m, N, M, R); }
void Patches::sum(const double *c, int pu, int m, int o, const double (*N)[16], const double (*M)[16], Q4 (*R)[3]) { patch_sums(c, pu, m, o, N, M, R); }
static double near_period(double u, double mid) { return u - 2 * PI * std::round((u - mid) / (2 * PI)); }

static double curve_newton(const Curve<double> &c, const V3 &X, double t, double lo, double hi) {
  using J = Jet<Jet<double, 1>, 1>;
  for (int it = 0; it < 60; it++) {
    J q; q.v = Jet<double, 1>(t, 0); q.d[0] = Jet<double, 1>(1.0); auto r = c.eval<J>(q);
    V3 x(r.x.v.v, r.y.v.v, r.z.v.v), d(r.x.d[0].v, r.y.d[0].v, r.z.d[0].v), dd(r.x.d[0].d[0], r.y.d[0].d[0], r.z.d[0].d[0]);
    V3 e = x - X; double g = dot(e, d), h = dot(d, d) + dot(e, dd); if (h <= 0.1 * dot(d, d)) h = dot(d, d); if (h == 0) break;
    double s = -g / h, tn = std::min(hi, std::max(lo, t + s)); double f0 = dot(e, e);
    for (int k = 0; k < 12; k++) { V3 en = c.eval<double>(tn) - X; if (dot(en, en) <= f0 * (1 + 1e-14) + 1e-300) break; tn = t + 0.5 * (tn - t); }
    double dt = tn - t; t = tn; if (std::fabs(dt) <= 1e-15 * (std::fabs(t) + hi - lo)) break; }
  return t; }

double project(const Curve<double> &c, const V3 &X, const double *guess) {
  if (c.type == CT::Line) return dot(X - c.o, c.ex) / dot(c.ex, c.ex);
  if (c.type == CT::Ellipse) {
    V3 r = X - c.o; double mid = guess ? *guess : 0.5 * (c.t0 + c.t1), t = std::atan2(dot(r, c.ey) / c.b, dot(r, c.ex) / c.a);
    t = near_period(t, mid); return c.a == c.b ? t : curve_newton(c, X, t, t - PI, t + PI); }
  const auto &K = *c.k; double lo = K[c.p], hi = K[c.cp.size()];
  std::vector<std::pair<double, double>> cand;
  if (guess) cand.push_back({0, *guess});
  else { int n = 6 * (int)c.cp.size() + 2; std::vector<double> d(n + 1);
    for (int i = 0; i <= n; i++) { V3 e = c.eval<double>(lo + (hi - lo) * i / n) - X; d[i] = dot(e, e); }
    for (int i = 0; i <= n; i++) if ((i == 0 || d[i] <= d[i - 1]) && (i == n || d[i] <= d[i + 1])) cand.push_back({d[i], lo + (hi - lo) * i / n});
    std::sort(cand.begin(), cand.end()); if (cand.size() > 3) cand.resize(3); }
  double best = 1e300, tb = lo;
  for (auto &q : cand) { double t = curve_newton(c, X, q.second, lo, hi); V3 e = c.eval<double>(t) - X; if (dot(e, e) < best) { best = dot(e, e); tb = t; } }
  return tb; }

// foot point on a NURBS surface; an offset has the same normals as its base, hence the same chart coordinates: the base is used for both
static V2 surf_newton1(const Surf<double> &s, const V3 &X, V2 c, double lo_u, double hi_u, double lo_v, double hi_v) {
  for (int it = 0; it < 60; it++) {
    V3 d[3][3]; s.derivs(c.u, c.v, 2, d); const V3 &x = d[0][0], &a = d[1][0], &b = d[0][1], &uu = d[2][0], &uv = d[1][1], &vv = d[0][2];
    V3 e = x - X; double g0 = dot(e, a), g1 = dot(e, b), aa = dot(a, a), ab = dot(a, b), bb = dot(b, b);
    double h00 = aa + dot(e, uu), h01 = ab + dot(e, uv), h11 = bb + dot(e, vv), D = h00 * h11 - h01 * h01;
    const bool sure = h00 > 0 && D > 1e-3 * aa * bb; if (!(h00 > 0 && D > 1e-6 * aa * bb)) { h00 = aa; h01 = ab; h11 = bb; D = aa * bb - ab * ab; if (!(D > 1e-20 * aa * bb)) { h00 += 1e-6 * aa + 1e-30; h11 += 1e-6 * bb + 1e-30; D = h00 * h11 - h01 * h01; } }
    // active bounds
    bool fu = (c.u <= lo_u && g0 > 0) || (c.u >= hi_u && g0 < 0), fv = (c.v <= lo_v && g1 > 0) || (c.v >= hi_v && g1 < 0);
    { const double la = std::sqrt(aa) * (hi_u - lo_u), lb = std::sqrt(bb) * (hi_v - lo_v); if (la < 1e-11 * lb) fu = true; else if (lb < 1e-11 * la) fv = true; }      // at a pole one direction means nothing: rounding must not move it
    double du = fu ? 0 : fv ? -g0 / h00 : -(g0 * h11 - g1 * h01) / D, dv = fv ? 0 : fu ? -g1 / h11 : -(g1 * h00 - g0 * h01) / D;
    V2 n{std::min(hi_u, std::max(lo_u, c.u + du)), std::min(hi_v, std::max(lo_v, c.v + dv))}; double f0 = dot(e, e);
    const double rel = std::max(std::fabs(n.u - c.u) / (hi_u - lo_u), std::fabs(n.v - c.v) / (hi_v - lo_v)); if (sure && rel < 1e-9) { c = n; break; }      // the error after a Newton step is of the order of its square
    for (int k = 0; k < 12 && !(sure && rel < 1e-5); k++) { V3 z[3][3]; s.derivs(n.u, n.v, 0, z); V3 en = z[0][0] - X; if (dot(en, en) <= f0 * (1 + 1e-14) + 1e-300) break; n = c + (n - c) * 0.5; }
    V2 st = n - c; c = n;
    if (std::fabs(st.u) <= 1e-15 * (hi_u - lo_u + std::fabs(c.u)) && std::fabs(st.v) <= 1e-15 * (hi_v - lo_v + std::fabs(c.v))) break; }
  return c; }

// At a pole (a side of the patch that is one point) the search has no direction along that side and can stop although the surface comes closer
// elsewhere: it starts again along the most promising line that leaves the pole.
static V2 surf_newton(const Surf<double> &s, const V3 &X, V2 c, double lo_u, double hi_u, double lo_v, double hi_v) {
  c = surf_newton1(s, X, c, lo_u, hi_u, lo_v, hi_v); const double L[2] = {hi_u - lo_u, hi_v - lo_v};
  for (int side = 0; side < 4; side++) { const int k = side / 2; const double edge = side == 0 ? lo_u : side == 1 ? hi_u : side == 2 ? lo_v : hi_v; if ((k ? c.v : c.u) != edge) continue; V3 d[3][3]; s.derivs(c.u, c.v, 1, d); const V3 e = X - d[0][0]; if (norm(d[k][1 - k]) * L[1 - k] > 1e-8 * norm(d[1 - k][k]) * L[k] || norm(e) < 1e-11 * norm(d[1 - k][k]) * L[k]) continue;
    const double sg = side % 2 ? -1 : 1; double best = 1e-9 * norm(e); V2 g = c; for (int i = 0; i <= 24; i++) { const double w = (k ? lo_u : lo_v) + L[1 - k] * i / 24; V3 z[3][3]; const V2 q = k ? V2{w, edge} : V2{edge, w}; s.derivs(q.u, q.v, 1, z); const V3 t = z[1 - k][k] * sg; const double a = dot(e, t) / std::max(norm(t), 1e-300); if (a > best) { best = a; const double st = std::min(0.25 * L[k], a / norm(t)); g = q; (k ? g.v : g.u) += sg * st; } }
    if (g.u == c.u && g.v == c.v) continue; const V2 n = surf_newton1(s, X, g, lo_u, hi_u, lo_v, hi_v); if (norm(s.eval<double>(n.u, n.v) - X) < norm(s.eval<double>(c.u, c.v) - X)) return n; }
  return c; }

V2 project(const Surf<double> &s, const V3 &X, const V2 *guess, bool *inside) {
  if (inside) *inside = true;
  V3 r = X - s.o; double um = guess ? guess->u : 0.5 * (s.u0 + s.u1), vm = guess ? guess->v : 0.5 * (s.v0 + s.v1);
  switch (s.type) {
    case ST::Plane: { double aa = dot(s.ex, s.ex), ab = dot(s.ex, s.ey), bb = dot(s.ey, s.ey), p = dot(r, s.ex), q = dot(r, s.ey), D = aa * bb - ab * ab;
      return {(p * bb - q * ab) / D, (q * aa - p * ab) / D}; }
    case ST::Cone: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), h = std::hypot(x, y);
      return {near_period(std::atan2(y, x), um), (z + s.b * (h - s.a)) / (1 + s.b * s.b)}; }
    case ST::Apex: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), h = std::hypot(x, y), sa = std::sin(s.a), ca = std::cos(s.a);
      double q = h * sa + z * ca; if (q <= 0 || (h == 0 && z == 0)) return {0, 0};
      double th = near_period(std::atan2(y, x), std::atan2(vm, um) / sa) * sa; return {q * std::cos(th), q * std::sin(th)}; }
    case ST::Sphere: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), n = std::sqrt(x * x + y * y + z * z); if (n == 0) return {0, 0};
      double d = std::max(n + z, 1e-12 * n); return {x / d, y / d}; }
    case ST::Torus: { double x = dot(r, s.ex), y = dot(r, s.ey), z = dot(r, s.ez), h = std::hypot(x, y);
      return {near_period(std::atan2(y, x), um), near_period(std::atan2(z, h - s.a), vm)}; }
    case ST::Nurbs: {
      const auto &U = *s.ku, &V = *s.kv; double a = U[s.pu], b = U[s.nu], c = V[s.pv], d = V[s.nv]; V2 best; double fb = 1e300;
      if (guess) { V2 g{std::min(b, std::max(a, guess->u)), std::min(d, std::max(c, guess->v))}; best = surf_newton(s, X, g, a, b, c, d); V3 e = s.eval<double>(best.u, best.v) - X; fb = dot(e, e); }
      bool foot = false; const V3 d0 = s.cp.back() - s.cp.front(), d1 = s.cp[s.nv - 1] - s.cp[(s.nu - 1) * s.nv]; const double sz = std::max(dot(d0, d0), dot(d1, d1)); if (guess) {
        if (fb > 1e-16 * sz && fb < 1e-8 * sz) { V3 x, su, sv; s.d1(best.u, best.v, x, su, sv); const V3 e = X - x; const double n = 1e-6 * std::sqrt(fb); foot = std::fabs(dot(e, unit(su))) < n && std::fabs(dot(e, unit(sv))) < n; } }      // near the surface and right above the point found
      if (!guess || (fb > 1e-16 * sz && !foot)) {                      // no guess, or it did not lead to the point: search globally and keep the closest
        if (!s.grid) { auto g = std::make_shared<std::vector<std::pair<V2, V3>>>();
          int n = std::min(60, 4 * (s.nu - s.pu) + 4), m = std::min(60, 4 * (s.nv - s.pv) + 4);
          for (int i = 0; i <= n; i++) for (int j = 0; j <= m; j++) { V2 p{a + (b - a) * i / n, c + (d - c) * j / m}; g->push_back({p, s.nurbs<double>(p.u, p.v)}); }
          s.grid = g; }
        std::vector<std::pair<double, int>> q; for (size_t i = 0; i < s.grid->size(); i++) { V3 e = (*s.grid)[i].second - X; q.push_back({dot(e, e), (int)i}); }
        size_t m = std::min<size_t>(3, q.size()); std::partial_sort(q.begin(), q.begin() + m, q.end());
        for (size_t i = 0; i < m; i++) { V2 z = surf_newton(s, X, (*s.grid)[q[i].second].first, a, b, c, d); V3 e = s.eval<double>(z.u, z.v) - X;
          if (dot(e, e) < fb * (1 - 1e-9)) { fb = dot(e, e); best = z; } if (fb < 1e-22 * sz) break; } }
      if (inside) { V3 x, su, sv; s.d1(best.u, best.v, x, su, sv); V3 e = X - x; double n = norm(e);
        const double size = std::sqrt(std::max({sz, dot(su, su) * (b - a) * (b - a), dot(sv, sv) * (d - c) * (d - c)})); *inside = n < 1e-9 * size || (std::fabs(dot(e, unit(su))) < 1e-6 * n && std::fabs(dot(e, unit(sv))) < 1e-6 * n); }
      return best; } }
  return {}; }

double sdist(const Surf<double> &s, const V3 &X, V2 *uv, bool *inside, const V2 *guess) {
  V2 c = project(s, X, guess, inside); if (uv) *uv = c;
  if (s.type == ST::Apex && c.u == 0 && c.v == 0) return norm(X - s.o) * (dot(cross(s.ex, s.ey), s.ez) > 0 ? -1 : 1);   // the chart normal points to the axis in a right-handed frame
  return dot(s.normal(c.u, c.v), X - s.eval<double>(c.u, c.v)); }
}  // namespace sc
