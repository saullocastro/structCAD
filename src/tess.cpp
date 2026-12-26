// Display triangulation. Edges are divided once; every face is triangulated in a chart that is stretched by its curvature, where a Delaunay
// triangulation is the one of least deviation. Every triangle has a bound of its distance from the surface:
//   cylinder, cone  exact, from the angle it spans       sphere  exact, from the distance of its plane from the centre
//   torus, spline   the height g over the plane of the triangle vanishes at the corners, so |g| <= max |sum_{i<j} l_i l_j H(e_ij, e_ij)| / 2 with the
//                   second derivatives H of g; their ranges come from intervals (torus) or from control points of the second derivatives (spline)
//   offset spline   measured at the middles of the sides and of the triangle
// Triangles that miss the tolerance get a point; if their side on an edge is to blame, the edge is divided further, for both faces.
#include "pyconv.hpp"
#include "tess.hpp"
#include <pybind11/numpy.h>
namespace sc {
namespace {
using T3 = std::array<int, 3>;
constexpr double SIDE = 4.2, ROW = 0.8660254037844386;                 // lattice of equilateral triangles: H side^2 = SIDE d leaves a third of the tolerance for what the lattice does not know
constexpr double BALL = 6, MORE = 1.1;                                 // the same on spheres, where all is known (6: exact); edges of tori and splines are divided a little finer than the lattice
constexpr double MOST = 1e7;                                           // points of an edge or of the lattice of a face: more is a mistake in the deflection, and would fill the memory
constexpr double STEEP = 0.05;                                         // least cosine between a triangle and the normals at its corners
struct Cut { int e, k; double w; bool exact = false; };                // divide segment k of edge e at the fraction w; exact: there, however close to an end
double swing(double c, double s, double h) { return h > 1.57 ? 1 + std::fabs(c) : std::fabs(c) * (1 - std::cos(h)) + std::fabs(s) * std::sin(h); }      // bound of |c cos x + s sin x - c| for |x| <= h
// largest |l1 l2 q12 + l2 l3 q23 + l3 l1 q31| / 2 over the triangle: on a side, or where the gradient vanishes inside
double peak(double q12, double q23, double q31) {
  double r = std::max({std::fabs(q12), std::fabs(q23), std::fabs(q31)}) / 8; const double a = q23 * (q12 + q31 - q23), b = q31 * (q12 + q23 - q31), c = q12 * (q23 + q31 - q12), s = a + b + c;
  if (s != 0 && a / s > 0 && b / s > 0 && c / s > 0) r = std::max(r, std::fabs(q12 * q23 * q31 / s) / 2);
  return r; }
double from_segment(const V2 &q, const V2 &a, const V2 &b) { const V2 d = b - a; const double l = dot2(d, d), t = l > 0 ? std::min(1.0, std::max(0.0, dot2(q - a, d) / l)) : 0; return len2(q - a - d * t); }
double from_segment(const V3 &q, const V3 &a, const V3 &b) { const V3 d = b - a; const double l = dot(d, d), t = l > 0 ? std::min(1.0, std::max(0.0, dot(q - a, d) / l)) : 0; return norm(q - a - d * t); }

// Monotone, piecewise linear map of a chart coordinate.
struct Map1 { std::vector<double> x, y; double to(double a) const { return at(x, y, a); } double from(double b) const { return at(y, x, b); }
  static double at(const std::vector<double> &x, const std::vector<double> &y, double a) { size_t k = std::upper_bound(x.begin(), x.end(), a) - x.begin(); k = std::min(x.size() - 1, std::max<size_t>(1, k)); const double h = x[k] - x[k - 1]; return h > 0 ? y[k - 1] + (y[k] - y[k - 1]) * (a - x[k - 1]) / h : y[k]; } };      // the last two can be equal

// Second derivatives of a spline surface over the box of a triangle: their values at the middle, from the Bezier points of the patch, and how far they can
// go from there, from bounds of the third derivatives over cells of the patch. In homogeneous coordinates about o, so that rational surfaces are polynomials.
struct Cells {
  using Q4 = Patches::Q4; struct Cell { bool ready = false; Q4 t[4]; };      // largest third derivatives: uuu, uuv, uvv, vvv
  struct Span { double a, b; int s, first; };                          // knot span s from a to b; number of its first cell
  const Surf<double> &S; V3 o; std::vector<Span> su, sv; std::vector<double> cu, cv, Mu, Mv; std::vector<Cell> C; std::vector<std::vector<double>> net; const bool rational;
  static Q4 q4(const double *c) { return Q4{c[0], c[1], c[2], c[3]}; } static Q4 abs4(Q4 x) { return x < 0 ? -x : x; } static Q4 max4(Q4 a, Q4 b) { return a > b ? a : b; }
  // cells: every span in parts over which the stretched chart grows by a few sides of triangles
  static void lines(const std::vector<double> &K, int p, int n, const Map1 &m, std::vector<Span> &sp, std::vector<double> &c) { const double lo = m.x[0], hi = m.x.back(); for (int s = p; s < n; s++) { const double a = K[s], b = K[s + 1]; if (!(b > a) || b <= lo || a >= hi) continue; const double y = m.to(std::max(a, lo)), z = m.to(std::min(b, hi)); const int k = std::min(32, std::max(1, (int)std::ceil((z - y) * 0.4 * (b - a) / (std::min(b, hi) - std::max(a, lo))))); sp.push_back({a, b, s, (int)c.size()}); for (int i = 0; i < k; i++) c.push_back(a + (b - a) * i / k); } c.push_back(sp.back().b); }
  // matrices that give the Bezier points over each cell from those of its span: point k is the polar form with k arguments at the end
  static std::vector<double> parts(int p, const std::vector<Span> &sp, const std::vector<double> &c) { const int m = p + 1; std::vector<double> M((c.size() - 1) * m * m); size_t z = 0; for (size_t i = 0; i + 1 < c.size(); i++) { while (z + 1 < sp.size() && sp[z + 1].first <= (int)i) z++; const double h = sp[z].b - sp[z].a, a = (c[i] - sp[z].a) / h, b = (c[i + 1] - sp[z].a) / h;
      for (int k = 0; k < m; k++) for (int j = 0; j < m; j++) { double q[16]; for (int l = 0; l < m; l++) q[l] = l == j; for (int r = 0; r < p; r++) { const double t = r < k ? b : a; for (int l = 0; l < p - r; l++) q[l] = (1 - t) * q[l] + t * q[l + 1]; } M[(i * m + k) * m + j] = q[0]; } } return M; }
  Cells(const Surf<double> &S_, const Map1 &a, const Map1 &b) : S(S_), rational(!S_.w.empty()) { lines(*S.ku, S.pu, S.nu, a, su, cu); lines(*S.kv, S.pv, S.nv, b, sv, cv); Mu = parts(S.pu, su, cu); Mv = parts(S.pv, sv, cv); C.resize((cu.size() - 1) * (cv.size() - 1)); net.resize(su.size() * sv.size()); V3 A[3][3]; S.fast(0.5 * (a.x[0] + a.x.back()), 0.5 * (b.x[0] + b.x.back()), 0, A); o = A[0][0]; }
  const double *points(int i, int j) { auto &N = net[i * sv.size() + j]; if (N.empty()) { V3 A[3][3]; S.fast(0.5 * (su[i].a + su[i].b), 0.5 * (sv[j].a + sv[j].b), 0, A); const Patches &B = *S.bez; N = B.net[B.U.at[su[i].s] * B.V.a.size() + B.V.at[sv[j].s]]; for (size_t k = 0; k < N.size(); k += 4) { N[k] -= o.x * N[k + 3]; N[k + 1] -= o.y * N[k + 3]; N[k + 2] -= o.z * N[k + 3]; } } return N.data(); }      // S.fast makes the Bezier points of the patch
  const Cell &cell(int i, int j, const double *b) {
    Cell &q = C[i * (cv.size() - 1) + j]; if (q.ready) return q; q.ready = true; const int n = S.pu + 1, m = S.pv + 1; const double hu = 1 / (cu[i + 1] - cu[i]), hv = 1 / (cv[j + 1] - cv[j]), *eu = &Mu[i * n * n], *ev = &Mv[j * m * m]; const Q4 zero = {0, 0, 0, 0}; Q4 T[16][16], R[16][16];
    for (int a = 0; a < n; a++) for (int l = 0; l < m; l++) { Q4 r = zero; for (int k = 0; k < m; k++) r += q4(b + 4 * (a * m + k)) * ev[l * m + k]; T[a][l] = r; }
    for (int a = 0; a < n; a++) for (int l = 0; l < m; l++) { Q4 r = zero; for (int k = 0; k < n; k++) r += T[k][l] * eu[a * n + k]; R[a][l] = r; }
    for (Q4 &t : q.t) t = zero; const double pu = S.pu, pv = S.pv, f[4] = {pu * (pu - 1) * (pu - 2) * hu * hu * hu, pu * (pu - 1) * pv * hu * hu * hv, pu * pv * (pv - 1) * hu * hv * hv, pv * (pv - 1) * (pv - 2) * hv * hv * hv};
    auto uu = [&](int a, int l) { return R[a + 2][l] - 2.0 * R[a + 1][l] + R[a][l]; }; auto vv = [&](int a, int l) { return R[a][l + 2] - 2.0 * R[a][l + 1] + R[a][l]; };
    for (int a = 0; a < n; a++) for (int l = 0; l < m; l++) { if (a + 3 < n) q.t[0] = max4(q.t[0], abs4(uu(a + 1, l) - uu(a, l))); if (a + 2 < n && l + 1 < m) q.t[1] = max4(q.t[1], abs4(uu(a, l + 1) - uu(a, l))); if (a + 1 < n && l + 2 < m) q.t[2] = max4(q.t[2], abs4(vv(a + 1, l) - vv(a, l))); if (l + 3 < m) q.t[3] = max4(q.t[3], abs4(vv(a, l + 1) - vv(a, l))); }
    for (int k = 0; k < 4; k++) q.t[k] *= f[k];
    return q; }
  // Middles c and radii r of the ranges of d2/du2, d2/dudv, d2/dv2 of w (N . S - N . x) over a box; returns the least weight w.
  // vec: middles of the ranges of the derivatives themselves, spread: how far they go from there
  // For a box within one span: mid gets value and slopes at the middle, cubic a bound of what the parabola with these and c misses, and the ranges are not needed.
  double range(const V2 &lo, const V2 &hi, const V3 &N, const V3 &x, double c[3], double r[3], V3 vec[3], double spread[3], double mid[3], double &cubic) {
    auto find = [](const std::vector<Span> &s, double a) { int i = 0; while (i + 1 < (int)s.size() && s[i + 1].a <= a) i++; return i; }; auto at = [](const std::vector<double> &k, double a, int i, int end) { while (i + 1 < end && k[i + 1] <= a) i++; return i; };
    const V3 y0 = x - o; const double e = -dot(N, y0), ly = norm(y0); double a[3], b[3], wm = 1e300; V3 va[3], vb[3]; for (int k = 0; k < 3; k++) a[k] = 1e300, b[k] = -1e300, va[k] = V3(1e300, 1e300, 1e300), vb[k] = -va[k], spread[k] = 0; const int n = S.pu + 1, m = S.pv + 1; bool one = false; cubic = -1;
    for (int i = find(su, lo.u); i < (int)su.size() && (su[i].a < hi.u || su[i].a <= lo.u); i++) for (int j = find(sv, lo.v); j < (int)sv.size() && (sv[j].a < hi.v || sv[j].a <= lo.v); j++) {
      const double *P = points(i, j), u0 = std::max(lo.u, su[i].a), u1 = std::min(hi.u, su[i].b), v0 = std::max(lo.v, sv[j].a), v1 = std::min(hi.v, sv[j].b), hu = 0.5 * (u1 - u0), hv = 0.5 * (v1 - v0); double U[3][16], V[3][16]; S.bez->U.basis(S.bez->U.at[su[i].s], 0.5 * (u0 + u1), 2, U); S.bez->V.basis(S.bez->V.at[sv[j].s], 0.5 * (v0 + v1), 2, V); const Q4 zero = {0, 0, 0, 0}; const bool alone = u0 <= lo.u && u1 >= hi.u && v0 <= lo.v && v1 >= hi.v; Q4 D[3] = {zero, zero, zero}, w0 = zero, wu = zero, wv = zero;
      for (int k = 0; k < n; k++) { Q4 g[3] = {zero, zero, zero}; for (int l = 0; l < m; l++) { const Q4 p = q4(P + 4 * (k * m + l)); g[0] += p * V[0][l]; g[1] += p * V[1][l]; g[2] += p * V[2][l]; } D[0] += g[0] * U[2][k]; D[1] += g[1] * U[1][k]; D[2] += g[2] * U[0][k]; if (rational || alone) w0 += g[0] * U[0][k], wu += g[0] * U[1][k], wv += g[1] * U[0][k]; }
      Q4 t[4] = {zero, zero, zero, zero}; const int i1 = i + 1 < (int)su.size() ? su[i + 1].first : (int)cu.size() - 1, j1 = j + 1 < (int)sv.size() ? sv[j + 1].first : (int)cv.size() - 1; for (int p = at(cu, u0, su[i].first, i1); p < i1 && (cu[p] < u1 || cu[p] <= u0); p++) for (int q = at(cv, v0, sv[j].first, j1); q < j1 && (cv[q] < v1 || cv[q] <= v0); q++) { const Cell &z = cell(p, q, P); for (int k = 0; k < 4; k++) t[k] = max4(t[k], z.t[k]); }
      for (int k = 0; k < 3; k++) { const Q4 g = t[k] * hu + t[k + 1] * hv; const double z = N.x * D[k][0] + N.y * D[k][1] + N.z * D[k][2] + e * D[k][3], y = std::fabs(N.x) * g[0] + std::fabs(N.y) * g[1] + std::fabs(N.z) * g[2] + std::fabs(e) * g[3]; a[k] = std::min(a[k], z - y); b[k] = std::max(b[k], z + y); const V3 q = V3(D[k][0], D[k][1], D[k][2]) - y0 * D[k][3]; for (int l = 0; l < 3; l++) va[k][l] = std::min(va[k][l], q[l]), vb[k][l] = std::max(vb[k][l], q[l]); spread[k] = std::max(spread[k], norm(V3(g[0], g[1], g[2])) + ly * g[3]); }
      if (alone) { auto pr = [&](Q4 q) { return N.x * q[0] + N.y * q[1] + N.z * q[2] + e * q[3]; }; auto mx = [&](Q4 q) { return std::fabs(N.x) * q[0] + std::fabs(N.y) * q[1] + std::fabs(N.z) * q[2] + std::fabs(e) * q[3]; }; for (int k = 0; k < 3; k++) c[k] = pr(D[k]), r[k] = 0; mid[0] = pr(w0); mid[1] = pr(wu); mid[2] = pr(wv); cubic = (mx(t[0]) * hu * hu * hu + 3 * mx(t[1]) * hu * hu * hv + 3 * mx(t[2]) * hu * hv * hv + mx(t[3]) * hv * hv * hv) / 6; one = true; }
      wm = std::min(wm, rational ? w0[3] - std::fabs(wu[3]) * hu - std::fabs(wv[3]) * hv - 0.5 * ((std::fabs(D[0][3]) + t[0][3] * hu + t[1][3] * hv) * hu * hu + 2 * (std::fabs(D[1][3]) + t[1][3] * hu + t[2][3] * hv) * hu * hv + (std::fabs(D[2][3]) + t[2][3] * hu + t[3][3] * hv) * hv * hv) : 1.0); }
    for (int k = 0; k < 3; k++) { if (!one) c[k] = 0.5 * (a[k] + b[k]), r[k] = 0.5 * (b[k] - a[k]); vec[k] = (va[k] + vb[k]) * 0.5; spread[k] += 0.5 * norm(vb[k] - va[k]); }
    return wm; }
};

struct Tesser {
  const Model &m; const double d, angle; Tess &R; Eval<double> &ev;
  struct Div { std::vector<double> f, sag; std::vector<int> id; size_t most = 0; };     // fractions and nodes along an edge, deviation of every segment; most: number of nodes that it may get
  struct Pt { V2 w, c; V3 x, n; int node; };                           // place in the stretched chart, in the chart, point, normal, node (-1: inner point)
  struct Seg { int a, b, e, k, uses; bool rev; };                      // side of the outline between two points: segment k of edge e, or e = -1 along a pole
  struct Out { std::vector<Pt> p; std::vector<T3> t; double dev = 0; bool done = false; size_t first = 0; int specks = 0, forced = 0; std::vector<std::array<int, 2>> inner, extra; };      // first: points of the outline when the face was made first; forced: divisions without a pair of chords that cross; specks: triangles seen that stand on the surface but are too narrow to be seen; inner: sides that are no edge, between two nodes of the outline; extra: such sides that must get a point
  std::unordered_map<int, Div> ed; std::unordered_map<int, std::vector<int>> e2f; std::unordered_map<int, Out> out; std::vector<Cut> cuts; int round = 0;
  Tesser(const Model &m_, double d_, double a, Tess &R_) : m(m_), d(d_), angle(std::min(a, PI / 3)), R(R_), ev(m_.ev()) {}
  const Surf<double> &surf(int f) { return ev.surf(m.F[f].surf); }
  // Every loop below ends after a number of points that follows from the input; what is beyond it is told with the face or edge and the place.
  static std::string near(const V3 &x) { char z[120]; std::snprintf(z, sizeof z, " near (%.6g, %.6g, %.6g)", x.x, x.y, x.z); return z; }
  [[noreturn]] void fail(int f, const V3 &x, size_t n) const { char z[160]; std::snprintf(z, sizeof z, "tessellate: face %d does not reach a deflection of %.3g with %zu points", f, d, n); throw std::runtime_error(z + near(x)); }
  [[noreturn]] void many(const char *what, int i, const V3 &x) const { char z[120]; std::snprintf(z, sizeof z, "tessellate: %s %d needs more than %.0e points for a deflection of %.3g", what, i, MOST, d); throw std::runtime_error(z + near(x)); }
  int add(const V3 &x, NodeOwner w) { R.x.push_back(x); R.own.push_back(w); return (int)R.x.size() - 1; }
  double arc(double r) const { return r > 0 && d < r ? std::min(angle, 2 * std::acos(1 - d / r)) : angle; }      // angle of a chord that is d off a circle

  // ---------------------------------------------------------------- how fine a curved face has to be
  static double slope(const Surf<double> &S) { return S.type == ST::Apex ? std::cos(S.a) : 1 / std::sqrt(1 + S.b * S.b); }      // distance from a cone over distance from its axis
  static double radius(const Surf<double> &S, const V2 &c) { return S.type == ST::Apex ? len2(c) * std::sin(S.a) : std::fabs(S.a + S.b * c.v); }
  double ball(const Surf<double> &S) const { const double r = d < S.a ? std::sqrt(0.5 * BALL * (2 * S.a * d - d * d)) : 2 * S.a; return std::min(r, 2 * S.a * std::sin(0.5 * angle)); }
  // squares of the reciprocal sides of the lattice along u and v; hu, hv: extent of the face
  V2 metric(const Surf<double> &S, V2 c, double hu, double hv) const {
    if (S.type == ST::Torus) { const double b = std::fabs(S.b), rr = std::fabs(S.a + b * std::cos(c.v)), qv = std::max(b / (SIDE * d), 1 / (angle * angle)), h = std::min(1 / std::sqrt(qv), hv), k = std::min(1.0, std::max(std::fabs(std::cos(c.v)), std::fabs(std::cos(std::fabs(c.v) + 0.5 * h)) + 0.0)), g = std::fabs(std::sin(c.v)); return {std::max({rr * k / (SIDE * d), k * k / (angle * angle), rr * g / (2 * h * b)}), qv}; }
    const auto &K = *S.ku, &L = *S.kv; const double u0 = K[S.pu], u1 = K[S.nu], v0 = L[S.pv], v1 = L[S.nv], z = 2e-3; c.u = std::min(u1 - z * (u1 - u0), std::max(u0 + z * (u1 - u0), c.u)); c.v = std::min(v1 - z * (v1 - v0), std::max(v0 + z * (v1 - v0), c.v));      // not at a pole
    V3 A[3][3]; S.fast(c.u, c.v, 2, A); V3 a = A[1][0], b = A[0][1], n = cross(a, b); const double J = norm(n); if (!(J > 0)) return {1 / (hu * hu), 1 / (hv * hv)}; n = n * (1 / J);
    double p = dot(A[2][0], n), q = dot(A[1][1], n), r = dot(A[0][2], n); const double E = dot(a, a), F = dot(a, b), G = dot(b, b), D = J * J; const V3 nu = (a * (q * F - p * G) + b * (p * F - q * E)) * (1 / D), nv = (a * (r * F - q * G) + b * (q * F - r * E)) * (1 / D);      // Weingarten
    if (S.hasoff) { p -= S.off * dot(nu, nu); q -= S.off * dot(nu, nv); r -= S.off * dot(nv, nv); a = a + nu * S.off; b = b + nv * S.off; }
    const double aa = dot(a, a), bb = dot(b, b), e = 0.05 * std::fabs(q) + 1e-12, s = std::sqrt((std::fabs(p) + e * std::sqrt(aa / bb)) / (std::fabs(r) + e * std::sqrt(bb / aa))), t = std::isfinite(s) && s > 0 ? s : std::sqrt(aa / bb);      // 2 |q| du dv <= |q| (t du^2 + dv^2 / t)
    double x = std::max((std::fabs(p) + std::fabs(q) * t) / (SIDE * d), dot(nu, nu) / (angle * angle)), y = std::max((std::fabs(r) + std::fabs(q) / t) / (SIDE * d), dot(nv, nv) / (angle * angle));
    // iso-lines curved within the surface must not bend by more than a part of the distance to the next row
    const double la = std::sqrt(aa), lb = std::sqrt(bb), sn = J / std::sqrt(E * G), gu = norm(cross(A[2][0], a)) / la, gv = norm(cross(A[0][2], b)) / lb, tu = std::sqrt(std::max(0.0, gu * gu - p * p)), tv = std::sqrt(std::max(0.0, gv * gv - r * r)), ru = std::min(hu, 1 / std::sqrt(x + 1e-300)), rv = std::min(hv, 1 / std::sqrt(y + 1e-300));      // rows closer than a part of the tolerance need no more: at the tip of a fold of an offset their distance goes to zero
    return {std::max(x, tu / (2 * std::max(rv * lb * sn, 0.1 * d))), std::max(y, tv / (2 * std::max(ru * la * sn, 0.1 * d)))}; }
  // number of lattice sides along a small step on the face
  double load(int f, const V2 &a, const V2 &b, const V3 &A, const V3 &B) {
    const Surf<double> &S = surf(f); switch (S.type) { case ST::Plane: return 0;
      case ST::Cone: return std::fabs(b.u - a.u) / arc(std::max(radius(S, a), radius(S, b)) * slope(S));
      case ST::Apex: { const double la = len2(a), lb = len2(b); if (std::min(la, lb) < 1e-9 * std::max(la, lb)) return 0; return std::fabs(std::atan2(cross2(a, b), dot2(a, b))) / std::sin(S.a) / arc(std::max(la, lb) * std::sin(S.a) * slope(S)); }
      case ST::Sphere: return norm(B - A) / ball(S);
      default: { const V2 e = b - a, q = metric(S, (a + b) * 0.5, S.type == ST::Torus ? PI : (*S.ku)[S.nu] - (*S.ku)[S.pu], S.type == ST::Torus ? PI : (*S.kv)[S.nv] - (*S.kv)[S.pv]); return MORE * std::sqrt(q.u * e.u * e.u + q.v * e.v * e.v); } } }

  // ---------------------------------------------------------------- edges
  void divide(int e) {
    const Edge &E = m.E[e]; Div &D = ed[e]; const std::vector<int> &fs = e2f[e]; const Curve<double> *c = E.fit ? E.fit.get() : E.curve >= 0 ? &ev.curve(E.curve) : nullptr; const bool line = c && (c->type == CT::Line || (c->type == CT::Nurbs && E.poly.size() == 2 && E.sag == 0)); bool spline = false; for (int f : fs) if (surf(f).type == ST::Nurbs) spline = true;
    auto even = [&](int n, double s) { for (int i = 0; i <= n; i++) D.f.push_back(double(i) / n); D.sag.assign(n, s); };
    auto uvs = [&](int f) { return m.epoly_uv(m.F[f].surf, e, false); };
    const bool loop = E.v0 == E.v1;
    if (line && !spline) even(1, 0);
    else if (c && c->type == CT::Nurbs && c->p == 1 && c->w.empty() && !spline) { D.f = E.pf; D.sag.assign(E.pf.size() - 1, 0); }
    else if (c && c->type == CT::Ellipse && c->a == c->b && !spline) { const double w = E.fit ? std::fabs(c->t1 - c->t0) : std::fabs(E.t1 - E.t0); double n = w / arc(c->a);
      for (int f : fs) { const Surf<double> &S = surf(f); if (S.type != ST::Sphere && S.type != ST::Torus) continue; const auto q = uvs(f); double s = 0; for (size_t i = 0; i + 1 < q.size(); i++) s = std::max(s, load(f, q[i], q[i + 1], E.poly[i], E.poly[i + 1])); n = std::max(n, s * (double)(q.size() - 1)); }
      if (!(n < MOST)) many("edge", e, E.poly[0]);
      const int k = std::max(loop ? 3 : 1, (int)std::ceil(n - 1e-6)); even(k, c->a * (1 - std::cos(0.5 * w / k))); }
    else {
      // samples: the guide points; density of the nodes from the curvature between them and from the faces
      std::vector<double> f = E.pf; std::vector<V3> P = E.poly; std::vector<std::vector<V2>> U; std::vector<int> uf; for (int g : fs) if (surf(g).type != ST::Plane) { uf.push_back(g); U.push_back(uvs(g)); }
      // At the tip of a fold a pipe stands still, so places in its chart are uncertain there, and the search for crossing chords can have divided the edge down to rounding: pieces that short say nothing.
      if (f.size() > 2) { const double least = 1e-4 * d; std::vector<size_t> on{0}; for (size_t i = 1; i + 1 < P.size(); i++) if (norm(P[i] - P[on.back()]) > least && norm(P[i] - P.back()) > least) on.push_back(i); on.push_back(P.size() - 1); if (on.size() < P.size()) { auto keep = [&](auto &v) { for (size_t i = 0; i < on.size(); i++) v[i] = v[on[i]]; v.resize(on.size()); }; keep(f); keep(P); for (auto &u : U) keep(u); } }
      while (f.size() < 7) { std::vector<double> g{f[0]}; std::vector<V3> Q{P[0]}; std::vector<std::vector<V2>> W; for (auto &u : U) W.push_back({u[0]}); for (size_t i = 0; i + 1 < f.size(); i++) { const double z = 0.5 * (f[i] + f[i + 1]); const V3 X = m.epoint(e, z); g.push_back(z); g.push_back(f[i + 1]); Q.push_back(X); Q.push_back(P[i + 1]); for (size_t k = 0; k < U.size(); k++) { const V2 h = (U[k][i] + U[k][i + 1]) * 0.5; W[k].push_back(project(surf(uf[k]), X, &h)); W[k].push_back(U[k][i + 1]); } } f = g; P = Q; U = W; }
      const size_t n = f.size(); std::vector<double> k(n, 0), I(n, 0); if (!line) for (size_t i = 1; i + 1 < n; i++) { const V3 a = P[i] - P[i - 1], b = P[i + 1] - P[i], g = P[i + 1] - P[i - 1]; const double l = norm(a) * norm(b) * norm(g); k[i] = l > 0 ? 2 * norm(cross(a, b)) / l : 0; }
      k[0] = k[1]; k[n - 1] = k[n - 2];
      for (size_t i = 0; i + 1 < n; i++) { const double l = norm(P[i + 1] - P[i]), z = std::max(k[i], k[i + 1]); double q = std::max(l * std::sqrt(z / (7.5 * d)), l * z / angle); for (size_t j = 0; j < U.size(); j++) q = std::max(q, load(uf[j], U[j][i], U[j][i + 1], P[i], P[i + 1])); I[i + 1] = I[i] + q; }
      if (!(I[n - 1] < MOST)) many("edge", e, P[n / 2]);
      const int N = std::max(loop ? 3 : 1, (int)std::ceil(I[n - 1] - 0.02)); std::vector<std::pair<double, V3>> q{{0, P[0]}}; for (int i = 1; i < N; i++) { const double z = I[n - 1] * i / N; size_t j = std::upper_bound(I.begin(), I.end(), z) - I.begin(); j = std::min(n - 1, std::max<size_t>(1, j)); const double t = f[j - 1] + (f[j] - f[j - 1]) * (z - I[j - 1]) / (I[j] - I[j - 1]); q.push_back({t, m.epoint(e, t)}); } q.push_back({1, P[n - 1]});
      // measured: at the samples and the middle of every chord; halved where it is too much
      D.f = {0}; std::vector<std::pair<double, V3>> st; std::pair<double, V3> a = q[0]; for (size_t i = 1; i < q.size(); i++) { st.push_back(q[i]); int depth = 0; while (!st.empty()) { const auto b = st.back(); double s = 0; std::pair<double, V3> h{0.5 * (a.first + b.first), V3()}; if (!line) { size_t j = std::upper_bound(f.begin(), f.end(), a.first) - f.begin(); int in = 0; for (; j < n && f[j] < b.first; j++, in++) s = std::max(s, from_segment(P[j], a.second, b.second)); if (in < 6) { h.second = m.epoint(e, h.first); s = std::max(s, 1.02 * from_segment(h.second, a.second, b.second)); if (s > d && depth++ < 40) { st.push_back(h); continue; } } else if (s > d && depth++ < 40) { h.second = m.epoint(e, h.first); st.push_back(h); continue; } } D.f.push_back(b.first); D.sag.push_back(s); a = b; st.pop_back(); } } }
    nodes(e); }
  void nodes(int e) { const Edge &E = m.E[e]; Div &D = ed[e]; const size_t n = D.f.size(); D.most = 200 + 30 * n; D.id.assign(n, -1); D.id[0] = vn.at(E.v0); D.id[n - 1] = vn.at(E.v1); for (size_t i = 1; i + 1 < n; i++) D.id[i] = add(m.epoint(e, D.f[i]), {1, e, D.f[i], 0}); }
  std::unordered_map<int, int> vn;
  // a new node on segment k of an edge; the faces there have to be made again, except the one that has taken it in already
  int cut(const Cut &q, int but) {
    Div &D = ed[q.e]; const double w = q.exact ? q.w : std::min(0.8, std::max(0.2, q.w)), f = D.f[q.k] + (D.f[q.k + 1] - D.f[q.k]) * w, s = D.sag[q.k] * std::max(w, 1 - w); const V3 x = m.epoint(q.e, f);
    if (D.f.size() >= D.most) throw std::runtime_error("tessellate: edge " + std::to_string(q.e) + " would have to be divided without end" + near(x) + ", for face " + std::to_string(but >= 0 ? but : e2f[q.e][0]));
    const int id = add(x, {1, q.e, f, 0}); D.f.insert(D.f.begin() + q.k + 1, f); D.id.insert(D.id.begin() + q.k + 1, id); const double most0 = 0.6 * norm(x - R.x[D.id[q.k]]), most1 = 0.6 * norm(R.x[D.id[q.k + 2]] - x);      // an arc is not farther from its chord than half its length: else the short pieces would seem the worst ones
    D.sag[q.k] = std::min(s, most0); D.sag.insert(D.sag.begin() + q.k + 1, std::min(s, most1));
    for (int g : e2f[q.e]) if (g != but) out[g].done = false;
    return id; }
  // carry out the requests of the faces; one node per segment and round
  void cut() {
    std::sort(cuts.begin(), cuts.end(), [](const Cut &a, const Cut &b) { return a.e != b.e ? a.e < b.e : a.k != b.k ? a.k > b.k : a.w < b.w; });
    for (size_t i = 0; i < cuts.size(); i++) if (!i || cuts[i - 1].e != cuts[i].e || cuts[i - 1].k != cuts[i].k) cut(cuts[i], -1);
    cuts.clear(); }

  // ---------------------------------------------------------------- faces
  struct Face1;
  void face(int f);
};

struct Tesser::Face1 {
  Tesser &G; const Model &m; const int f; const Surf<double> &S; Out &O; const double d; std::vector<Pt> &P; const bool dev; const double ca; double K = 1, step = 1, side = 1; V2 dir{1, 0};
  std::vector<Seg> seg; std::vector<int> start; Map1 mu, mv; std::vector<double> xs, ys, tab; std::unique_ptr<Cells> cells;      // tab: reciprocal sides of the lattice along u over the density of mu
  Tri2 T; std::vector<char> in; std::vector<double> te; int nb = 0;
  Face1(Tesser &g, int f_) : G(g), m(g.m), f(f_), S(g.surf(f_)), O(g.out[f_]), d(g.d), P(O.p), dev(S.type == ST::Cone || S.type == ST::Apex), ca(dev ? slope(S) : 1) {}

  // ---------------------------------------------- the stretched chart: cones (height, angle times K), torus and splines (integrals of the density of the lattice), others the chart itself
  V2 polar(const V2 &c) const { return {len2(c), std::atan2(cross2(dir, c), dot2(dir, c)) / std::sin(S.a)}; }
  double turn(const V2 &c) const { return S.type == ST::Cone ? c.u : polar(c).v; }
  V2 to(const V2 &c) const { switch (S.type) { case ST::Cone: return {c.u * K, c.v}; case ST::Apex: { const V2 q = polar(c); return {q.u, q.v * K}; } case ST::Torus: case ST::Nurbs: return {mu.to(c.u), mv.to(c.v)}; default: return c; } }
  V2 from(const V2 &w) const { switch (S.type) { case ST::Cone: return {w.u / K, w.v}; case ST::Apex: { const double a = w.v / K * std::sin(S.a); return {w.u * (dir.u * std::cos(a) - dir.v * std::sin(a)), w.u * (dir.v * std::cos(a) + dir.u * std::sin(a))}; } case ST::Torus: case ST::Nurbs: return {mu.from(w.u), mv.from(w.v)}; default: return w; } }
  void eval(const V2 &c, V3 &x, V3 &n) const {
    if (S.type != ST::Nurbs) { x = S.eval<double>(c.u, c.v); n = S.normal(c.u, c.v); return; }
    if (!S.spine.empty()) { x = S.eval<double>(c.u, c.v); n = S.normal(c.u, c.v); return; }
    V3 A[3][3]; S.fast(c.u, c.v, 1, A); x = A[0][0]; const V3 g = cross(A[1][0], A[0][1]); const double l = norm(g); n = l > 1e-6 * norm(A[1][0]) * norm(A[0][1]) && l > 0 ? g * (1 / l) : S.normal(c.u, c.v); if (S.hasoff) x = x + n * S.off; }

  // ---------------------------------------------- the outline as points and sides; a pole or tip has a place in the chart for each edge that ends there, joined by a side e = -1
  void outline() {
    const Face &F = m.F[f]; const int sf = F.surf; std::unordered_map<int, int> at; size_t total = 16; for (auto &l : F.loops) for (auto &h : l) total += G.ed[h.e].f.size(); at.reserve(2 * total); P.reserve(2 * total); seg.reserve(total); const V3 flat = S.type == ST::Plane ? S.normal(0, 0) : V3();
    auto point = [&](int node, const V2 &c, bool tip) { P.push_back({V2(), c, G.R.x[node], S.type == ST::Plane ? flat : tip ? V3() : S.normal(c.u, c.v), node}); return (int)P.size() - 1; };
    for (auto &l : F.loops) { const size_t n = l.size(), s0 = seg.size(); std::vector<std::vector<V2>> U(n);
      for (size_t i = 0; i < n; i++) { const HE &h = l[i]; const Div &D = G.ed[h.e]; const Edge &E = m.E[h.e]; const size_t k = D.f.size(); auto &u = U[i]; u.resize(k); const std::vector<V2> q = m.epoly_uv(sf, h.e, false); u[0] = q[0]; u[k - 1] = q.back(); size_t j = 0;
        for (size_t z = 1; z + 1 < k; z++) { while (j + 2 < E.pf.size() && E.pf[j + 1] <= D.f[z]) j++; const double w = (D.f[z] - E.pf[j]) / (E.pf[j + 1] - E.pf[j]); const V2 g = q[j] * (1 - w) + q[j + 1] * w; u[z] = project(S, G.R.x[D.id[z]], &g); }
        if (h.rev) std::reverse(u.begin(), u.end()); }
      std::vector<int> c;                                              // points where the sides of this loop start
      for (size_t i = 0; i < n; i++) { const HE &h = l[i]; const Div &D = G.ed[h.e]; const int k = (int)U[i].size(), id = h.rev ? D.id[k - 1] : D.id[0]; const auto &V = U[(i + n - 1) % n]; const V2 a = V.back(), b = U[i][0]; bool open = false;
        if (S.type == ST::Nurbs) { std::vector<V2> q; pole_corner(S, a, b, q); open = !q.empty(); } else if (S.type == ST::Apex) { double r = 0; for (auto &u : U[i]) r = std::max(r, len2(u)); open = len2(b) < 1e-9 * r; }
        start.push_back((int)seg.size());
        if (open) { const bool tip = S.type == ST::Apex; c.push_back(point(id, tip ? V[V.size() - 2] * 1e-30 : a, tip)); seg.push_back({c.back(), -1, -1, 0, 1, false}); c.push_back(point(id, tip ? U[i][1] * 1e-30 : b, tip)); start.back()++; }
        else { auto q = at.find(id); c.push_back(q != at.end() ? q->second : (at[id] = point(id, b, false))); }
        for (int z = 0; z + 1 < k; z++) { if (z) { const int g = h.rev ? D.id[k - 1 - z] : D.id[z]; auto q = at.find(g); c.push_back(q != at.end() ? q->second : (at[g] = point(g, U[i][z], false))); } seg.push_back({c.back(), -1, h.e, h.rev ? k - 2 - z : z, 1, h.rev}); } }
      for (size_t i = 0; i < c.size(); i++) seg[s0 + i].b = c[(i + 1) % c.size()]; }
    if (S.type == ST::Plane || S.type == ST::Sphere || S.type == ST::Apex) return; double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; auto co = [](V2 &c, int i) -> double & { return i ? c.v : c.u; };      // edges along the lines of the chart are exactly straight there: rounding would make slivers
    for (auto &p : P) for (int i : {0, 1}) lo[i] = std::min(lo[i], co(p.c, i)), hi[i] = std::max(hi[i], co(p.c, i));
    for (int i : {0, 1}) { const double e = 1e-9 * (hi[i] - lo[i]); std::vector<double> known; for (size_t a = 0, b; a < seg.size(); a = b) { double x = co(P[seg[a].a].c, i), l = x, h = x; for (b = a; b < seg.size() && seg[b].e == seg[a].e && (b == a || seg[b].a == seg[b - 1].b); b++) { const double y = co(P[seg[b].b].c, i); l = std::min(l, y); h = std::max(h, y); } if (h - l > e) continue; for (double y : known) if (std::fabs(x - y) <= e) x = y; known.push_back(x); for (size_t q = a; q < b; q++) co(P[seg[q].a].c, i) = co(P[seg[q].b].c, i) = x; } } }
  // more places of a pole along its side
  void poles() { for (size_t i = 0, n = seg.size(); i < n; i++) if (seg[i].e < 0) { const V2 a = P[seg[i].a].c, b = P[seg[i].b].c; const V2 x = to(a), y = to(b); const double l = dev ? std::fabs(y.v - x.v) / (K * step) : std::max(std::fabs(y.u - x.u), std::fabs(y.v - x.v)); const int k = std::min(200, std::max(1, (int)std::ceil(l))), last = seg[i].b; int prev = seg[i].a;
      for (int j = 1; j < k; j++) { const V2 c = from(x + (y - x) * (double(j) / k)); Pt p = P[prev]; p.c = c; if (!dev) p.n = S.normal(c.u, c.v); P.push_back(p); const int q = (int)P.size() - 1; if (j == 1) seg[i].b = q; else seg.push_back({prev, q, -1, 0, 1, false}); prev = q; }
      if (k > 1) seg.push_back({prev, last, -1, 0, 1, false}); } }
  double sag(const Seg &s) const { return s.e < 0 ? 0 : G.ed[s.e].sag[s.k]; }
  void request(const Seg &s, double w) { G.cuts.push_back({s.e, s.k, s.rev ? 1 - w : w}); }

  void maps() {
    V2 lo{1e300, 1e300}, hi{-1e300, -1e300}; for (auto &p : P) { lo.u = std::min(lo.u, p.c.u); lo.v = std::min(lo.v, p.c.v); hi.u = std::max(hi.u, p.c.u); hi.v = std::max(hi.v, p.c.v); }
    if (S.type == ST::Apex) { V2 z; for (auto &p : P) { const double l = len2(p.c); if (l > 0) z = z + p.c * (1 / l); } if (len2(z) > 0) dir = z * (1 / len2(z)); }
    if (dev) { double r = 0, a = 1e300, b = -1e300; for (auto &p : P) { r = std::max(r, radius(S, p.c)); const double h = S.type == ST::Cone ? p.c.v : len2(p.c); a = std::min(a, h); b = std::max(b, h); } step = G.arc(r * ca); K = 30 * (b - a) / step; return; }      // so much that only the angles count
    if (S.type == ST::Sphere) { side = 0.97 * G.ball(S); return; } if (S.type == ST::Plane) return;
    // A lens beside a line of the chart has no width as long as its edges are not divided: any width will do until the triangulation asks for that.
    auto wide = [](double &a, double &b, const std::vector<double> *k, int p, int n) { if (b > a) return; const double x = k ? (*k)[p] : a - 1, y = k ? (*k)[n] : a + 1, h = 1e-3 * (y - x); a = std::max(x, a - h); b = std::min(y, b + h); };
    if (S.type == ST::Torus) wide(lo.v, hi.v, nullptr, 0, 0), wide(lo.u, hi.u, nullptr, 0, 0); else wide(lo.u, hi.u, S.ku.get(), S.pu, S.nu), wide(lo.v, hi.v, S.kv.get(), S.pv, S.nv);
    auto grid = [&](const std::vector<double> *k, int p, int n, double a, double b, std::vector<double> &g) { g = {a}; int spans = 0; if (k) for (int s = p; s < n; s++) if ((*k)[s + 1] > (*k)[s] && (*k)[s + 1] > a && (*k)[s] < b) spans++; const int per = !k ? 12 : spans > 8 ? 2 : spans > 3 ? 3 : spans > 1 ? 4 : p > 3 ? 10 : 6;
      if (!k) for (int i = 1; i <= per; i++) g.push_back(a + (b - a) * i / per); else for (int s = p; s < n; s++) { const double x = std::max(a, (*k)[s]), y = std::min(b, (*k)[s + 1]); if (y > x) for (int i = 1; i <= per; i++) g.push_back(i == per ? y : x + (y - x) * i / per); } g.back() = b; };
    if (S.type == ST::Torus) { mu.x = {lo.u, hi.u}; grid(nullptr, 0, 0, lo.v, hi.v, mv.x); } else { grid(S.ku.get(), S.pu, S.nu, lo.u, hi.u, mu.x); grid(S.kv.get(), S.pv, S.nv, lo.v, hi.v, mv.x); }
    const size_t nu = mu.x.size() - 1, nv = mv.x.size() - 1; tab.resize(nu * nv); std::vector<double> Du(nu, 0), Dv(nv, 0);
    for (size_t i = 0; i < nu; i++) for (size_t j = 0; j < nv; j++) { const V2 q = G.metric(S, {0.5 * (mu.x[i] + mu.x[i + 1]), 0.5 * (mv.x[j] + mv.x[j + 1])}, hi.u - lo.u, hi.v - lo.v); tab[i * nv + j] = std::sqrt(q.u); Du[i] += q.u * q.u * q.u / nv; Dv[j] += q.v * q.v * q.v / nu; }
    auto sum = [](Map1 &m, std::vector<double> &D) { const double L = m.x.back() - m.x[0]; double s = 0; for (size_t i = 0; i < D.size(); i++) { D[i] = std::sqrt(std::cbrt(D[i])); s += D[i] * (m.x[i + 1] - m.x[i]); } const double z = (std::max(0.0, 0.3 - s) + 1e-3 * (s + 0.3)) / L; m.y = {0}; for (size_t i = 0; i < D.size(); i++) { D[i] += z; m.y.push_back(m.y.back() + D[i] * (m.x[i + 1] - m.x[i])); } }; sum(mu, Du); sum(mv, Dv);
    for (size_t i = 0; i < nu; i++) for (size_t j = 0; j < nv; j++) tab[i * nv + j] /= Du[i];
    if (S.type == ST::Nurbs && !S.hasoff) cells.reset(new Cells(S, mu, mv)); }

  // ---------------------------------------------- deviation of a triangle
  struct Res { double e = 0, s[3] = {0, 0, 0}; int worst = -1; bool steep = false; };             // of the triangle, of its sides; side where the normal turns too far
  bool flat(const T3 &v) const { const int a = P[v[0]].node, b = P[v[1]].node, c = P[v[2]].node; return (a >= 0 && (a == b || a == c)) || (b >= 0 && b == c); }      // two places of one pole
  Res check(const T3 &v) {      // no point of a triangle is farther from the surface than from the nearest corner
    Res r = bound(v); if (r.e <= d && r.s[0] <= d && r.s[1] <= d && r.s[2] <= d) return r; double top = 0; for (int k = 0; k < 3; k++) { const double l = norm(P[v[(k + 1) % 3]].x - P[v[(k + 2) % 3]].x); r.s[k] = std::min(r.s[k], 0.5 * l); top = std::max(top, l); } r.e = std::min(r.e, 0.57736 * top); return r; }
  Res bound(const T3 &v) {
    Res r; if (S.type == ST::Plane) return r; const Pt &a = P[v[0]], &b = P[v[1]], &c = P[v[2]];
    if (dev) {      // the distance from a cone is ca (radius of the cone - distance from the axis), a concave function without a stationary point in the plane of the triangle: it is largest on a side
      double lo = 1e300, hi = -1e300, q[3], z[3]; const Pt *p[3] = {&a, &b, &c}; for (int k = 0; k < 3; k++) { q[k] = radius(S, p[k]->c); z[k] = dot(p[k]->n, p[k]->n) > 0 ? turn(p[k]->c) : 1e300; if (z[k] < 1e300) lo = std::min(lo, z[k]), hi = std::max(hi, z[k]); }
      for (int k = 0; k < 3; k++) { const int i = (k + 1) % 3, j = (k + 2) % 3; if (z[i] == z[j] || z[i] == 1e300 || z[j] == 1e300) continue; const double w = z[j] - z[i], px = q[i], qx = q[j] * std::cos(w) - q[i], qy = q[j] * std::sin(w), l = std::hypot(qx, qy), g = (q[j] - q[i]) / l, h = std::fabs(px * qy) / l; if (!(g * g < 1)) continue;
        const double t = (g * h / std::sqrt(1 - g * g) - px * qx / l) / l; if (t > 0 && t < 1) r.s[k] = ca * (q[i] + (q[j] - q[i]) * t - std::hypot(px + qx * t, qy * t)); if (std::fabs(w) > 3) r.s[k] = 1e300; r.e = std::max(r.e, r.s[k]); }
      if (hi - lo > G.angle * (1 + 1e-9)) r.worst = 0;
      // The chart does not see the bend of circles on a cone: a point between a chord and its arc is on the wrong side of the chord in space. What is much narrower than the tolerance may stay.
      const V3 N = cross(b.x - a.x, c.x - a.x); if (std::min({dot(N, a.n), dot(N, b.n), dot(N, c.n)}) < 0 && norm(N) > 0.25 * d * std::max({norm(b.x - a.x), norm(c.x - b.x), norm(a.x - c.x)})) r.steep = true;
      return r; }
    const V3 e0 = c.x - b.x, e1 = a.x - c.x, e2 = b.x - a.x; V3 N = cross(e2, c.x - a.x); const double A = norm(N); if (!(A > 1e-14 * (dot(e0, e0) + dot(e1, e1) + dot(e2, e2)))) { r.steep = true; r.e = 1e300; return r; } N = N * (1 / A);
    const double cn = std::min({dot(N, a.n), dot(N, b.n), dot(N, c.n)}); if (cn < STEEP) r.steep = true;
    // The surface point over a point p of the plane belongs to another place in the chart when the surface is also shifted by s along the plane; with the slope t of
    // the surface against the plane this adds s t to the height, and never more than s to the distance.
    V3 tilt[3]; for (int k = 0; k < 3; k++) { const V3 &g = (k == 0 ? a : k == 1 ? b : c).n; const double q = std::max(dot(N, g), STEEP); tilt[k] = (g - N * dot(N, g)) * (1 / q); } double steepest = 0; for (auto &g : tilt) steepest = std::max(steepest, norm(g));
    const V3 along[3] = {e0, e1, e2}; auto shifted = [&](const V3 *s, double more) { double p = 0, q = 0; for (int k = 0; k < 3; k++) { const V3 g = s[k] - N * dot(N, s[k]), h = g - along[k] * (dot(g, along[k]) / dot(along[k], along[k])); const double l = norm(h), t = 0.5 * std::fabs(dot(tilt[(k + 1) % 3] + tilt[(k + 2) % 3], g)); r.s[k] = std::min(r.s[k] + t, std::hypot(r.s[k], l)); p = std::max(p, t); q = std::max(q, l); }
      r.e = std::min(r.e + 4. / 3 * p + steepest * more, std::hypot(r.e, 4. / 3 * q + more)); };      // s: shift at the middle of side k, where moves along the side do not count; inside at most 4/3 of the largest
    const double t[3] = {dot(b.n, c.n), dot(c.n, a.n), dot(a.n, b.n)}, ct = std::cos(G.angle); double least = ct; for (int k = 0; k < 3; k++) if (t[k] < least && dot(along[k], along[k]) > 1e-6 * d * d) least = t[k], r.worst = k;      // a turn over a side that cannot be seen does not count
    if (S.type == ST::Sphere) { const double R = S.a, h = std::fabs(dot(N, a.x - S.o)), l[3] = {dot(e0, e0), dot(e1, e1), dot(e2, e2)}, mx = std::max({l[0], l[1], l[2]}); for (int k = 0; k < 3; k++) r.s[k] = R - std::sqrt(std::max(0.0, R * R - 0.25 * l[k])); r.e = 2 * mx < l[0] + l[1] + l[2] ? R - h : *std::max_element(r.s, r.s + 3); return r; }
    const V2 d0 = c.c - b.c, d1 = a.c - c.c, d2 = b.c - a.c; const V2 lo{std::min({a.c.u, b.c.u, c.c.u}), std::min({a.c.v, b.c.v, c.c.v})}, hi{std::max({a.c.u, b.c.u, c.c.u}), std::max({a.c.v, b.c.v, c.c.v})}; const double lu = hi.u - lo.u, lv = hi.v - lo.v; double z[3], y[3], w = 1, cubic = -1, mid[3]; V3 vec[3]; double far[3];
    if (cross2(d2, c.c - a.c) <= 0) r.steep = true;                    // turned over in the chart, which the stretching can do
    if (S.type == ST::Nurbs && S.hasoff) { double q[3]; const V2 mid[3] = {(b.c + c.c) * 0.5, (c.c + a.c) * 0.5, (a.c + b.c) * 0.5}; const V3 sm[3] = {(b.x + c.x) * 0.5, (c.x + a.x) * 0.5, (a.x + b.x) * 0.5}; V3 s[3], x, n; for (int k = 0; k < 3; k++) { eval(mid[k], x, n); q[k] = 8 * dot(N, x - a.x); r.s[k] = 0.13 * std::fabs(q[k]); s[k] = x - sm[k]; } eval((a.c + b.c + c.c) * (1 / 3.), x, n); r.e = 1.02 * peak(q[0], q[1], q[2]) + 2 * std::fabs(dot(N, x - a.x) - (q[0] + q[1] + q[2]) / 18); shifted(s, 0); return r; }
    if (S.type == ST::Torus) { const double um = 0.5 * (lo.u + hi.u), vm = 0.5 * (lo.v + hi.v), cu = std::cos(um), su = std::sin(um), cv = std::cos(vm), sv = std::sin(vm), hu = 0.5 * lu, hv = 0.5 * lv, p = dot(N, S.ex) * cu + dot(N, S.ey) * su, q = dot(N, S.ey) * cu - dot(N, S.ex) * su, g = dot(N, S.ez), rp = swing(p, q, hu), rq = swing(q, p, hu), rc = swing(cv, sv, hv), rs = swing(sv, cv, hv), R = S.a + S.b * cv, rR = std::fabs(S.b) * rc;
      const double b1 = std::fabs(S.b), P1 = std::fabs(p) + rp, Q1 = std::fabs(q) + rq, C1 = std::fabs(cv) + rc, S1 = std::fabs(sv) + rs;      // as for splines: the parabola at the middle and a bound of the third derivatives
      mid[0] = R * p + S.b * sv * g - dot(N, a.x - S.o); mid[1] = R * q; mid[2] = S.b * (cv * g - sv * p); z[0] = -R * p; z[1] = -S.b * sv * q; z[2] = -S.b * (cv * p + sv * g); y[0] = y[1] = y[2] = 0;
      cubic = ((std::fabs(R) + rR) * Q1 * hu * hu * hu + 3 * b1 * S1 * P1 * hu * hu * hv + 3 * b1 * C1 * Q1 * hu * hv * hv + b1 * (S1 * P1 + C1 * std::fabs(g)) * hv * hv * hv) / 6;
      const V3 er = S.ex * cu + S.ey * su, et = S.ey * cu - S.ex * su; vec[0] = er * -R; vec[1] = et * (-S.b * sv); vec[2] = er * (-S.b * cv) - S.ez * (S.b * sv); far[0] = std::fabs(R) * hu + rR; far[1] = std::fabs(S.b) * (hu + hv); far[2] = std::fabs(S.b) * (hu + hv); }
    else w = cells->range(lo, hi, N, a.x, z, y, vec, far, mid, cubic);
    if (!(w > 0)) w = 1e-12; auto form = [&](const V2 &e) { return z[0] * e.u * e.u + 2 * z[1] * e.u * e.v + z[2] * e.v * e.v; }; auto rest = [&](double u, double v) { return (y[0] * u * u + 2 * y[1] * u * v + y[2] * v * v) / 8; };
    const V2 D[3] = {d0, d1, d2}; double q[3]; for (int k = 0; k < 3; k++) q[k] = form(D[k]);
    if (cubic >= 0) {                                                  // largest value of the parabola: on a side, at a corner, or where its slope vanishes inside
      double g[3], top = 0; const V2 o = (lo + hi) * 0.5, at[3] = {a.c - o, b.c - o, c.c - o}; for (int k = 0; k < 3; k++) g[k] = mid[0] + mid[1] * at[k].u + mid[2] * at[k].v + 0.5 * form(at[k]);
      for (int k = 0; k < 3; k++) { const double x = g[(k + 1) % 3], y = g[(k + 2) % 3], t = q[k] != 0 ? 0.5 - (y - x) / q[k] : -1; r.s[k] = std::max(std::fabs(x), std::fabs(y)); if (t > 0 && t < 1) r.s[k] = std::max(r.s[k], std::fabs(x + (y - x) * t - 0.5 * t * (1 - t) * q[k])); top = std::max(top, r.s[k]); const double o = std::max(std::fabs(D[k].u) / lu, std::fabs(D[k].v) / lv); r.s[k] = std::min(r.s[k] + cubic, std::fabs(q[k]) / 8 + 3 * cubic * o * o) / w; }      // or from the second derivative along the side alone, better for a short one
      const double J = z[0] * z[2] - z[1] * z[1]; if (J != 0) { const V2 x{(z[1] * mid[2] - z[2] * mid[1]) / J, (z[1] * mid[1] - z[0] * mid[2]) / J}; if (cross2(d0, x - at[1]) > 0 && cross2(d1, x - at[2]) > 0 && cross2(d2, x - at[0]) > 0) top = std::max(top, std::fabs(mid[0] + 0.5 * (mid[1] * x.u + mid[2] * x.v))); }
      r.e = (top + cubic) / w; }
    else { for (int k = 0; k < 3; k++) r.s[k] = (std::fabs(q[k]) / 8 + rest(std::fabs(D[k].u), std::fabs(D[k].v))) / w; r.e = (peak(q[0], q[1], q[2]) + rest(lu, lv)) / w; }
    V3 s[3]; for (int k = 0; k < 3; k++) { const V2 &e = D[k]; s[k] = (vec[0] * (e.u * e.u) + vec[1] * (2 * e.u * e.v) + vec[2] * (e.v * e.v)) * (0.125 / w); } shifted(s, (far[0] * lu * lu + 2 * far[1] * lu * lv + far[2] * lv * lv) / (8 * w)); return r; }

  // ---------------------------------------------- cones between two parallel circles, or a circle and the tip: a strip. False if the face is something else
  bool strip() {
    const auto &L = m.F[f].loops; if (!dev || L.size() != 1 || !O.extra.empty() || (L[0].size() != 4 && L[0].size() != 3)) return false; const int n = (int)L[0].size(); int lev = -1; double H = 0; for (auto &p : P) H = std::max(H, std::fabs(S.type == ST::Cone ? p.c.v - P[0].c.v : len2(p.c)));
    auto chain = [&](int i) { std::vector<int> r{seg[start[i]].a}; for (size_t k = start[i]; k < seg.size() && seg[k].e == L[0][i].e; k++) r.push_back(seg[k].b); return r; };
    for (int i = 0; i < n; i++) { const auto c = chain(i); double a = 1e300, b = -1e300; for (int p : c) { const double h = S.type == ST::Cone ? P[p].c.v : len2(P[p].c); a = std::min(a, h); b = std::max(b, h); } if (b - a < 1e-9 * H) { if (n == 4 && lev >= 0 && i != lev + 2) return false; if (lev < 0) lev = i; else if (n == 3) return false; } else if (c.size() != 2 || std::fabs(turn(P[c[0]].c) - turn(P[c[1]].c)) > 1e-9) return false; }
    if (lev < 0 || (n == 4 && lev > 1)) return false; const std::vector<int> A = chain(lev); std::vector<int> B; if (n == 4) { B = chain(lev + 2); std::reverse(B.begin(), B.end()); } else { for (auto &s : seg) if (s.e < 0) B = {s.a}; if (B.empty()) return false; }
    const double t0 = turn(P[A[0]].c); auto at = [&](int p) { return std::fabs(turn(P[p].c) - t0); }; size_t i = 0, j = 0; bool good = true;
    while (good && (i + 1 < A.size() || j + 1 < B.size())) { T3 t; if (j + 1 >= B.size() || (i + 1 < A.size() && at(A[i + 1]) <= at(B[j + 1]) + 1e-9)) t = {A[i], A[i + 1], B[j]}, i++; else t = {A[i], B[j + 1], B[j]}, j++; const Res r = check(t); good = !r.steep && r.worst < 0 && r.e <= d * (1 + 1e-9); O.t.push_back(t); O.dev = std::max(O.dev, r.e); if (i + 1 < A.size() || j + 1 < B.size()) { const int a = P[A[i]].node, b = P[B[j]].node; O.inner.push_back({std::min(a, b), std::max(a, b)}); } }
    if (!good) { O.t.clear(); O.inner.clear(); O.dev = 0; } return good; }
  // ---------------------------------------------- constrained Delaunay triangulation of the outline in the stretched chart. False if chords cross: then cuts were requested
  bool triangulate() {
    nb = (int)P.size(); const int ns = (int)seg.size(); std::vector<V2> Q(nb); for (int i = 0; i < nb; i++) Q[i] = P[i].w = to(P[i].c); std::vector<int> head(nb, -1), nxt(ns, -1); std::vector<char> found(ns, 0); for (int i = ns; i-- > 0;) nxt[i] = head[seg[i].a], head[seg[i].a] = i;
    auto side = [&](int a, int b) { for (int i = head[a]; i >= 0; i = nxt[i]) if (seg[i].b == b) return i; return -1; }; bool ok = true;
    for (int i = 0; i < ns; i++) { const int j = side(seg[i].b, seg[i].a), k = side(seg[i].a, seg[i].b); if (k != i) { ok = false; request(sag(seg[i]) > sag(seg[k]) ? seg[i] : seg[k], 0.5); } if (j >= 0) { if (seg[j].e == seg[i].e) seg[i].uses = 2; else { ok = false; if (i < j) request(sag(seg[i]) > sag(seg[j]) ? seg[i] : seg[j], 0.5); } } }      // an edge used twice is a slit; two edges with the same chord are a lens
    if (!ok) return false;
    if (G.round >= 2) { part(); for (int i = 0; i < nb; i++) Q[i] = P[i].w; }
    double area = 0, round = 0; bool slit = nb < 3; for (auto &s : seg) { const V2 a = P[s.a].c - P[0].c, b = P[s.b].c - P[0].c; area += cross2(a, b); round += len2(b - a); slit = slit || s.uses != 1 || s.e < 0; } if (!slit && std::fabs(area) <= 1e-14 * round * round) { crossing(); return false; }      // a lens whose chords lie on each other
    T.build(Q); for (size_t t = 0; t < T.t.size(); t++) for (int k = 0; k < 3; k++) { const int a = T.t[t][(k + 1) % 3], b = T.t[t][(k + 2) % 3]; if (a >= nb || b >= nb) continue; int s = side(a, b); if (s < 0) s = side(b, a); if (s >= 0) T.c[t][k] = s, found[s] = 1; }
    for (int i = 0; i < ns; i++) if (!found[i] && seg[i].uses == 1) { int k; if (!T.constrain(seg[i].a, seg[i].b, i) || (T.find_edge(seg[i].a, seg[i].b, k) < 0 && T.find_edge(seg[i].b, seg[i].a, k) < 0)) { crossing(); return false; } }
    in.assign(T.t.size(), 2); std::vector<int> st{T.v2t[nb]}; in[st[0]] = 0; while (!st.empty()) { const int t = st.back(); st.pop_back(); for (int k = 0; k < 3; k++) { const int r = T.n[t][k]; if (r >= 0 && in[r] == 2) { in[r] = in[t] ^ (T.c[t][k] >= 0 && seg[T.c[t][k]].uses == 1); st.push_back(r); } } }
    for (size_t t = 0; t < T.t.size(); t++) for (int k = 0; k < 3; k++) if (T.c[t][k] >= 0) { const Seg &s = seg[T.c[t][k]]; if (s.uses == 1 && (T.t[t][(k + 1) % 3] == s.a) != (in[t] == 1)) { crossing(); return false; } }      // a small hole can lie between an arc and its chord
    P.resize(nb + 3); te.assign(T.t.size(), 0); return true; }
  // Where two edges touch with a high order, their nodes are equal up to rounding some way from the tip, and so is the order of their chords: it changes with every cut. The outline knows the sides:
  // such nodes go outwards by a little more than rounding, in the chart only.
  void part() {
    double size = 0; for (int i = 0; i < nb; i++) size = std::max(size, std::max(std::fabs(P[i].w.u), std::fabs(P[i].w.v))); const double eps = 1e-13 * size; std::vector<int> o(nb); std::iota(o.begin(), o.end(), 0); std::sort(o.begin(), o.end(), [&](int a, int b) { return P[a].w.u != P[b].w.u ? P[a].w.u < P[b].w.u : a < b; });
    std::vector<char> twin(nb, 0); bool any = false; for (int i = 0; i < nb; i++) for (int j = i + 1; j < nb && P[o[j]].w.u - P[o[i]].w.u <= 4 * eps; j++) if (std::fabs(P[o[j]].w.v - P[o[i]].w.v) <= 4 * eps) twin[o[i]] = twin[o[j]] = 1, any = true;
    if (!any) return; std::vector<V2> along(nb); for (auto &s : seg) if (s.uses == 1) { const V2 e = P[s.b].w - P[s.a].w; if (twin[s.a]) along[s.a] = along[s.a] + e; if (twin[s.b]) along[s.b] = along[s.b] + e; }
    for (int i = 0; i < nb; i++) if (const double l = len2(along[i]); l > 0) P[i].w = P[i].w + V2{along[i].v, -along[i].u} * (eps / l); }
  // Two edges much closer to each other than their chords are to them: halves of the chords would cross until these are as close. Nodes at opposite places make the chords parallel instead.
  bool opposite(const Seg &s, const Seg &t) {
    if (s.e < 0 || t.e < 0 || s.e == t.e) return false; const V3 a = P[s.b].x - P[s.a].x, b = P[t.b].x - P[t.a].x; if (norm(cross(a, b)) > 0.3 * norm(a) * norm(b)) return false; bool any = false;
    auto on = [&](const Seg &g, int i) { const V3 &X = P[i].x, u = P[g.b].x - P[g.a].x; const double l = dot(u, u), z = dot(X - P[g.a].x, u); if (i == g.a || i == g.b || !(z > 0 && z < l)) return; const auto &D = G.ed[g.e]; const double f0 = D.f[g.k], f1 = D.f[g.k + 1], turn = g.rev ? -1 : 1; double lo = 0, hi = 1; for (int it = 0; it < 48; it++) { const double w = 0.5 * (lo + hi); (dot(m.epoint(g.e, f0 + (f1 - f0) * w) - X, u) * turn < 0 ? lo : hi) = w; }
      const double len = std::sqrt(l), gap = norm(m.epoint(g.e, f0 + (f1 - f0) * lo) - X), match = std::max(1e-6 * len, 0.5 * gap); if (gap > 0.05 * len || std::min(lo, 1 - lo) * len < match) return;      // not close, or opposite already: there and back the place differs by a part of the gap
      G.cuts.push_back({g.e, g.k, lo, true}); any = true; };
    on(s, t.a); on(s, t.b); on(t, s.a); on(t, s.b); return any; }
  // Chords that cross, or are as close as their distance from their edges: the one farther from its edge is divided.
  void crossing() {
    const size_t before = G.cuts.size(), n = seg.size(); auto run = [&](double grow, bool pairs) {      // pairs: only nodes opposite each other
      std::vector<BBox> b(n); for (size_t i = 0; i < n; i++) { b[i].add(P[seg[i].a].x); b[i].add(P[seg[i].b].x); b[i].grow(grow * sag(seg[i]) + (grow > 0 && S.type != ST::Plane ? 0.1 * norm(P[seg[i].a].x - P[seg[i].b].x) : 0)); } BoxTree tr(b); std::vector<char> done(n, 0);
      for (size_t i = 0; i < n; i++) for (int j : tr.hits(b[i])) { if (j <= (int)i) continue; const Seg &s = seg[i], &t = seg[j]; const bool touch = s.a == t.a || s.a == t.b || s.b == t.a || s.b == t.b; if (grow > 0 && s.e == t.e && dot(P[s.b].x - P[s.a].x, P[t.b].x - P[t.a].x) > 0) continue;      /* pieces that follow each other */ if (grow > 0) { if (pairs) opposite(s, t); if (touch) continue; } else { const V2 a = P[s.a].w, b2 = P[s.b].w, c = P[t.a].w, e = P[t.b].w; const double o1 = orient2(a, b2, c), o2 = orient2(a, b2, e), o3 = orient2(c, e, a), o4 = orient2(c, e, b2); if (touch) { const V2 g = P[s.b].c - P[s.a].c, h = P[t.b].c - P[t.a].c; if (std::fabs(cross2(g, h)) > 1e-12 * len2(g) * len2(h) && !((o1 == 0 && o2 == 0) || (o3 == 0 && o4 == 0))) continue;      /* in the chart itself: a face as flat as rounding is stretched without measure */ const int z = s.a == t.a || s.a == t.b ? s.a : s.b, x = s.a == z ? s.b : s.a, y = t.a == z ? t.b : t.a; if (dot2(P[x].c - P[z].c, P[y].c - P[z].c) <= 0) continue; } else if ((o1 > 0 && o2 > 0) || (o1 < 0 && o2 < 0) || (o3 > 0 && o4 > 0) || (o3 < 0 && o4 < 0)) continue; }
          if (pairs) { if (!(grow > 0)) opposite(s, t); continue; }
          const double si = sag(s), sj = sag(t), li = S.type == ST::Plane ? 0 : 1e-3 * norm(P[s.a].x - P[s.b].x), lj = S.type == ST::Plane ? 0 : 1e-3 * norm(P[t.a].x - P[t.b].x); const int z = si + li >= sj + lj ? (int)i : j; if (seg[z].e < 0 || !(std::max(si + li, sj + lj) > 0) || done[z]) continue; done[z] = 1; request(seg[z], 0.5); } };
    if (G.round >= 2) { run(0, true); if (G.cuts.size() == before) run(2, true); if (G.cuts.size() > before) return; }
    run(0, false); if (G.cuts.size() == before) run(2, false);
    if (G.cuts.size() == before && O.forced++ < 8) { size_t z = 0; for (size_t i = 1; i < n; i++) if (sag(seg[i]) > sag(seg[z])) z = i; if (sag(seg[z]) > 0) request(seg[z], 0.5); }      // a lens where a node of one edge lies on the chord of the other
    if (G.cuts.size() == before) throw std::runtime_error("tessellate: the outline of face " + std::to_string(f) + " crosses itself" + where()); }
  const Pt &twin() const { std::vector<int> o(P.size()); std::iota(o.begin(), o.end(), 0); auto key = [&](int i) { return std::make_pair(P[i].w.u, P[i].w.v); }; std::sort(o.begin(), o.end(), [&](int a, int b) { return key(a) < key(b); }); for (size_t i = 1; i < o.size(); i++) if (key(o[i]) == key(o[i - 1])) return P[o[i]]; return P.back(); }      // a point that shares its place in the chart with another one; the last one if none does
  std::string where() const { for (size_t i = 0; i < seg.size(); i++) if (seg[i].uses == 1 && seg[i].e >= 0) { const V2 a = P[seg[i].a].w, b = P[seg[i].b].w; for (size_t j = i + 1; j < seg.size(); j++) { const Seg &t = seg[j]; if (t.a == seg[i].a || t.a == seg[i].b || t.b == seg[i].a || t.b == seg[i].b) continue; const V2 c = P[t.a].w, e = P[t.b].w; if (orient2(a, b, c) * orient2(a, b, e) <= 0 && orient2(c, e, a) * orient2(c, e, b) <= 0) return Tesser::near((P[seg[i].a].x + P[seg[i].b].x) * 0.5); } } return Tesser::near(P[0].x); }

  // ---------------------------------------------- inner points
  int add(const V2 &w, int hint) { Pt p; p.w = w; p.c = from(w); p.node = -1; eval(p.c, p.x, p.n); return add(p, hint); }
  int add(const Pt &p, int hint) { const int i = (int)T.p.size(); T.p.push_back(p.w); T.v2t.push_back(-1); P.push_back(p); T.insert(i, hint); in.resize(T.t.size(), 1); te.resize(T.t.size(), 0); return i; }
  bool offer(const V2 &w, int &hint) {      // a point of the lattice, unless it is outside or too close to the outline
    const int t = T.locate(w, hint); if (t < 0) return false; hint = t; if (in[t] != 1) return false; Pt p; p.w = w; p.c = from(w); p.node = -1; eval(p.c, p.x, p.n); const bool ball = S.type == ST::Sphere; auto near = [&](int q) { for (int k = 0; k < 3; k++) { const int v = T.t[q][k]; if ((v < nb || v >= nb + 3) && (ball ? norm(P[v].x - p.x) / side : len2(P[v].w - w)) < 0.55) return true; if (T.c[q][k] >= 0) { const int a = T.t[q][(k + 1) % 3], b = T.t[q][(k + 2) % 3]; if ((ball ? from_segment(p.x, P[a].x, P[b].x) / side : from_segment(w, P[a].w, P[b].w)) < 0.4) return true; } } return false; };
    if (near(t)) return false; for (int k = 0; k < 3; k++) { if (T.c[t][k] < 0 && T.n[t][k] >= 0 && in[T.n[t][k]] == 1 && near(T.n[t][k])) return false; if (orient2(T.p[T.t[t][(k + 1) % 3]], T.p[T.t[t][(k + 2) % 3]], w) == 0 && T.c[t][k] >= 0) return false; }
    hint = T.v2t[add(p, t)]; return true; }
  int rows(double q, double each) const { if (!(q * std::max(1.0, each) < MOST)) G.many("face", f, P[0].x); return (int)std::ceil(q); }      // told before any point is made
  void lattice() {
    int hint = -1; for (size_t t = 0; t < in.size() && hint < 0; t++) if (in[t] == 1) hint = (int)t; if (hint < 0) return;
    if (S.type == ST::Sphere) {                                        // rings about the pole of the chart; circles of the chart are circles on the sphere, so its Delaunay triangles are those of the sphere
      const int c0 = T.locate({0, 0}, hint); const bool pole = c0 >= 0 && in[c0] == 1; double r0 = 1e300, r1 = 0; for (int i = 0; i < nb; i++) { const double r = 2 * std::atan(len2(P[i].c)); r0 = std::min(r0, r); r1 = std::max(r1, r); } double a0 = 0, a1 = 2 * PI;
      if (pole) r0 = 0; else { double a = 0, lo = 0, hi = 0, s = 0; bool closed = true; const int o = seg[0].a; const double b = std::atan2(P[o].c.v, P[o].c.u); for (size_t i = 0; i < seg.size() && (i == 0 || seg[i].a != o); i++) { const V2 x = P[seg[i].a].c, y = P[seg[i].b].c; if (!(len2(x) > 1e-12) || !(len2(y) > 1e-12)) { closed = false; break; } s += std::atan2(cross2(x, y), dot2(x, y)); a = s; lo = std::min(lo, a); hi = std::max(hi, a); } if (closed && hi - lo < 2 * PI - 0.1) a0 = b + lo, a1 = b + hi; }
      const double h = 2 * std::asin(std::min(1.0, 0.5 * side / S.a)); const int n = std::max(1, rows((r1 - r0) / (ROW * h) - 0.05, (a1 - a0) * (r1 - r0 > 0 ? std::cos(r0) - std::cos(r1) : 0) / ((r1 - r0) * h + 1e-300))); if (pole) offer({0, 0}, hint);
      for (int j = 1; j < n; j++) { const double r = r0 + (r1 - r0) * j / n, t = std::tan(0.5 * r), w = a1 - a0; const int k = std::max(3, (int)std::ceil(w * std::sin(r) / h - 0.05)); for (int i = 0; i < k; i++) { const double a = a0 + w * (i + 0.5 * (j % 2)) / k; offer({t * std::cos(a), t * std::sin(a)}, hint); } }
      return; }
    const double q1 = mv.y.back(); const int n = rows(q1 / ROW - 0.05, mu.y.back()); const size_t nu = mu.x.size() - 1, nv = mv.x.size() - 1; std::vector<double> I(nu + 1, 0);
    for (int j = 1; j < n; j++) { const double q = q1 * j / n, v = mv.from(q); size_t k = std::upper_bound(mv.x.begin(), mv.x.end(), v) - mv.x.begin(); k = std::min(nv, std::max<size_t>(1, k)) - 1;
      // between the middles of the intervals the density is interpolated
      const double z = (v - mv.x[k]) / (mv.x[k + 1] - mv.x[k]) - 0.5; const size_t l = z < 0 ? (k ? k - 1 : k) : std::min(nv - 1, k + 1); const double g = std::fabs(z); for (size_t i = 0; i < nu; i++) I[i + 1] = I[i] + (tab[i * nv + k] * (1 - g) + tab[i * nv + l] * g + 1e-9) * (mu.y[i + 1] - mu.y[i]);
      if (I[nu] < 0.9) continue; const int c = std::max(1, rows(I[nu] - 0.05, 1)); for (int i = 0; i < c; i++) { const double s = I[nu] * (i + 0.5 * (j % 2)) / c; if (s > 0) offer({Map1::at(I, mu.y, s), q}, hint); } } }

  // Divide the edge at side k of triangle t, here at once; the other face has to follow. In narrow places the whole face is made again instead.
  void share(int t, int k, double w, std::vector<int> &st) {
    const int is = T.c[t][k]; const Seg s = seg[is]; if (s.rev) w = 1 - w;
    const int o = T.n[t][k]; const auto &D = G.ed[s.e]; if (s.uses == 1 && o >= 0 && G.cuts.empty()) { const double z = std::min(0.8, std::max(0.2, w)); Pt p; p.x = m.epoint(s.e, D.f[s.k] + (D.f[s.k + 1] - D.f[s.k]) * z); const V2 g = P[s.a].c + (P[s.b].c - P[s.a].c) * (s.rev ? 1 - z : z); p.c = project(S, p.x, &g); p.w = to(p.c); p.n = S.normal(p.c.u, p.c.v); int j = 0; while (T.n[o][j] != t) j++;
      const V2 a = T.p[T.t[t][k]], x = T.p[T.t[t][(k + 1) % 3]], y = T.p[T.t[t][(k + 2) % 3]], b = T.p[T.t[o][j]]; if (orient2(a, x, p.w) > 0 && orient2(a, p.w, y) > 0 && orient2(b, y, p.w) > 0 && orient2(b, p.w, x) > 0) {
        p.node = G.cut({s.e, s.k, w}, f); const int i = (int)T.p.size(), n = (int)seg.size(); for (auto &q : seg) if (q.e == s.e && q.k > s.k) q.k++; Seg r = s; r.a = i; seg[is].b = i; (s.rev ? seg[is].k : r.k)++; seg.push_back(r);
        T.p.push_back(p.w); T.v2t.push_back(-1); P.push_back(p); T.split_edge(t, k, i); in.push_back(in[t]); in.push_back(in[o]); te.resize(T.t.size(), 0); std::vector<std::pair<int, int>> flips; for (int q : T.star(i)) { flips.push_back({q, i}); for (int l = 0; l < 3; l++) if (T.c[q][l] == is && (T.t[q][(l + 1) % 3] == s.b || T.t[q][(l + 2) % 3] == s.b)) T.c[q][l] = n; }
        T.legalize(flips); for (int q : T.star(i)) if (in[q] == 1) st.push_back(q); return; } }
    G.cuts.push_back({s.e, s.k, w}); }
  // Points that the face may have: many times those of its first outline and of its lattice. The nodes that neighbours add on the edges count once, or the limit would grow with every round.
  size_t most() const { return 200 + 30 * (O.first + P.size() - nb) + nb; }
  V3 middle(const T3 &v) const { return (P[v[0]].x + P[v[1]].x + P[v[2]].x) * (1 / 3.); }
  // Triangles that miss the tolerance: a point at the centre of the circle through the corners, or in the middle of the longest side of an obtuse one.
  void refine() {
    std::vector<int> st; for (size_t t = 0; t < T.t.size(); t++) if (in[t] == 1) st.push_back((int)t); std::reverse(st.begin(), st.end()); std::stable_partition(st.begin(), st.end(), [&](int t) { return T.c[t][0] < 0 && T.c[t][1] < 0 && T.c[t][2] < 0; });      // first those at the edges: they may ask for more points there
    const size_t limit = most(), before = G.cuts.size(); int hint = 0;
    while (!st.empty()) { const int t = st.back(); st.pop_back(); const T3 v = T.t[t]; te[t] = 0; if (flat(v)) continue; const Res r = check(v); te[t] = r.e; if (!r.steep && r.worst < 0 && r.e <= d * (1 + 1e-9)) continue;
      if (G.cuts.size() > before) continue;                            // the face will be made again
      // So small that it cannot be seen. At the tip of a fold of an offset the normal depends on the way to it: triangles stay steep there however small they are.
      const double wide = std::sqrt(std::max({dot2(T.p[v[1]] - T.p[v[0]], T.p[v[1]] - T.p[v[0]]), dot2(T.p[v[2]] - T.p[v[1]], T.p[v[2]] - T.p[v[1]]), dot2(T.p[v[0]] - T.p[v[2]], T.p[v[0]] - T.p[v[2]])}));
      // The same for a sliver between two edges that touch, whose three points lie on nearly one curve. Elsewhere a few more points are enough, so this counts only after many of them.
      if (r.e <= d && r.steep) { const V3 a = P[v[1]].x - P[v[0]].x, b = P[v[2]].x - P[v[1]].x, c = P[v[0]].x - P[v[2]].x; const double top = std::max({norm(a), norm(b), norm(c)}); if (top <= 1e-3 * d || (norm(cross(a, b)) <= 0.1 * d * top && ++O.specks > 100)) continue; }
      if (P.size() > limit) G.fail(f, middle(v), limit);
      int side = -1; for (int k = 0; k < 3; k++) if (T.c[t][k] >= 0 && seg[T.c[t][k]].e >= 0 && (r.s[k] > (r.e > d ? 0.9 : 1) * d || (r.worst >= 0 && dot(P[v[(k + 1) % 3]].n, P[v[(k + 2) % 3]].n) < std::cos(1.1 * G.angle) && norm(P[v[(k + 1) % 3]].x - P[v[(k + 2) % 3]].x) > 1e-3 * d))) side = k;
      const V2 a = T.p[v[0]], b = T.p[v[1]], c = T.p[v[2]], e[3] = {c - b, a - c, b - a}; const double l[3] = {dot2(e[0], e[0]), dot2(e[1], e[1]), dot2(e[2], e[2])}; int k = l[0] > l[1] ? (l[0] > l[2] ? 0 : 2) : (l[1] > l[2] ? 1 : 2); V2 q = (a + b + c) * (1 / 3.);
      // closer to an edge than the chord is, a triangle would stand on the surface: the edge is divided instead
      if (side < 0) for (int i = 0; i < 3; i++) if (T.c[t][i] >= 0 && seg[T.c[t][i]].e >= 0 && cross2(e[2], c - a) < 0.2 * l[i]) side = i;
      if (side >= 0) { share(t, side, 0.5, st); continue; }
      if (r.e <= d && wide < (S.type == ST::Sphere ? 1e-3 * this->side / S.a : 1e-3)) continue;
      if (!r.steep && r.e <= d && T.c[t][r.worst] < 0) q = (T.p[v[(r.worst + 1) % 3]] + T.p[v[(r.worst + 2) % 3]]) * 0.5;
      else if (2 * l[k] < 0.98 * (l[0] + l[1] + l[2])) { const double D = 2 * cross2(e[2], c - a), y = l[2], z = l[1]; const V2 B = b - a, C = c - a; if (D > 0) q = a + V2{(C.v * y - B.v * z) / D, (B.u * z - C.u * y) / D}; }
      else if (T.c[t][k] < 0) q = (T.p[v[(k + 1) % 3]] + T.p[v[(k + 2) % 3]]) * 0.5;
      hint = t; for (int s : T.star(add(q, hint))) st.push_back(s); } }
  // cones: a triangle that spans too much gets points where the generator through the middle of its widest side meets the outline
  void widen() {
    const size_t limit = most(); std::vector<int> st; for (size_t t = 0; t < T.t.size(); t++) if (in[t] == 1) st.push_back((int)t); const bool turnu = S.type == ST::Cone; auto tip = [&](int p) { return !(dot(P[p].n, P[p].n) > 0); };      // the tip has no angle of its own
    auto ang = [&](const V2 &w) { return turnu ? w.u : w.v; }; auto hgt = [&](const V2 &w) { return turnu ? w.v : w.u; };
    while (!st.empty()) { const int t = st.back(); st.pop_back(); const T3 v = T.t[t]; te[t] = 0; if (flat(v)) continue; const Res r = check(v); te[t] = r.e; if (!r.steep && r.worst < 0 && r.e <= d * (1 + 1e-9)) continue;
      if (P.size() > limit) G.fail(f, middle(v), limit);
      int k = -1; double wide = 0; for (int i = 0; i < 3; i++) { if (tip(v[(i + 1) % 3]) || tip(v[(i + 2) % 3])) continue; const double g = std::fabs(ang(T.p[v[(i + 1) % 3]]) - ang(T.p[v[(i + 2) % 3]])); if (g > wide) wide = g, k = i; }
      const V2 M = (T.p[v[(k + 1) % 3]] + T.p[v[(k + 2) % 3]]) * 0.5; const double A = ang(M); struct Hit { int a, b; double w; }; std::vector<Hit> hits;
      if (G.round < 8) for (int up : {1, -1}) { int cur = t, prev = -1; double far = hgt(M);      // from triangle to triangle along the generator
          for (size_t it = 0; it < T.t.size(); it++) { int best = -1; double hb = -1e300; for (int i = 0; i < 3; i++) { if (T.n[cur][i] == prev && prev >= 0) continue; const V2 a = T.p[T.t[cur][(i + 1) % 3]], b = T.p[T.t[cur][(i + 2) % 3]]; const double x = ang(a) - A, y = ang(b) - A; if ((x > 0) == (y > 0) || x == y) continue; const double h = up * (hgt(a) + (hgt(b) - hgt(a)) * x / (x - y)); if (h > hb) hb = h, best = i; }
            if (best < 0 || hb < up * far - 1e-9 * std::fabs(far)) break; far = up * hb; if (T.c[cur][best] >= 0) { const Seg &s = seg[T.c[cur][best]]; if (s.e < 0) break; const double x = ang(P[s.a].w), y = ang(P[s.b].w), w = (A - x) / (y - x); if (std::min(w, 1 - w) * std::fabs(y - x) > 0.1 * wide) hits.push_back({s.a, s.b, w}); break; } prev = cur; cur = T.n[cur][best]; if (cur < 0) break; } }
      for (auto &h : hits) { int k = -1; const int q = T.find_edge(h.a, h.b, k); if (q >= 0 && T.c[q][k] >= 0) share(q, k, h.w, st); }
      if (!hits.empty()) { if (G.cuts.empty()) st.push_back(t); continue; }
      const int i = add(M, t); for (int s : T.star(i)) st.push_back(s); } }
  // points that keep this face from having an inner side in common with another one
  void separate() { for (auto &q : O.extra) for (int i = 0; i < nb; i++) if (P[i].node == q[0]) { int k = -1, t = -1; for (int j = 0; j < nb && t < 0; j++) if (P[j].node == q[1]) t = T.find_edge(i, j, k); if (t < 0 || in[t] != 1 || T.c[t][k] >= 0) continue; const V2 a = T.p[T.t[t][(k + 1) % 3]], b = T.p[T.t[t][(k + 2) % 3]]; V2 w = (a + b) * 0.5; if (S.type == ST::Apex) { const Pt &p = P[i], &r = P[T.t[t][(k + 1) % 3] == i ? T.t[t][(k + 2) % 3] : T.t[t][(k + 1) % 3]]; const V2 mid = w; if (!(dot(p.n, p.n) > 0)) w.v = r.w.v; else if (!(dot(r.n, r.n) > 0)) w.v = p.w.v; for (size_t j = nb; j < P.size(); j++) if (P[j].w.u == w.u && P[j].w.v == w.v) { w = mid; break; } } add(w, t); } }      // to a tip: on the generator, unless another place of the tip has put its point there

  void run() {
    P.clear(); O.t.clear(); O.dev = 0; O.inner.clear(); outline(); if (!O.first) O.first = P.size(); maps(); if (strip()) { tips(); return; }
    poles(); if (!triangulate()) return; const size_t before = G.cuts.size(); if (S.type == ST::Sphere || S.type == ST::Torus || S.type == ST::Nurbs) lattice(); separate(); if (dev) widen(); else if (S.type != ST::Plane) refine(); if (G.cuts.size() > before) return;
    std::vector<int> id(P.size(), -1); std::vector<Pt> Q; Q.reserve(P.size()); for (size_t t = 0; t < T.t.size(); t++) if (in[t] == 1 && !flat(T.t[t])) { T3 r; for (int k = 0; k < 3; k++) { int &z = id[T.t[t][k]]; if (z < 0) { z = (int)Q.size(); Q.push_back(P[T.t[t][k]]); } r[k] = z; } O.t.push_back(r); O.dev = std::max(O.dev, te[t]); }
    for (size_t t = 0; t < T.t.size(); t++) if (in[t] == 1) for (int k = 0; k < 3; k++) if (T.n[t][k] > (int)t && T.c[t][k] < 0) { const int a = P[T.t[t][(k + 1) % 3]].node, b = P[T.t[t][(k + 2) % 3]].node; if (a >= 0 && b >= 0 && a != b) O.inner.push_back({std::min(a, b), std::max(a, b)}); }
    for (size_t t = 0; t < T.t.size(); t++) if (in[t] == 1 && flat(T.t[t])) for (int k = 0; k < 3; k++) { const int a = P[T.t[t][k]].node, b = P[T.t[t][(k + 1) % 3]].node, c = P[T.t[t][(k + 2) % 3]].node; if (b != c || a == b) continue; const auto q = std::find(O.inner.begin(), O.inner.end(), std::array<int, 2>{std::min(a, b), std::max(a, b)}); if (q != O.inner.end()) O.inner.erase(q); }      // sides to two places of one pole are one side
    P.swap(Q); if (O.t.empty()) throw std::runtime_error("tessellate: face " + std::to_string(f) + " has no triangles"); tips(); }
  // the tip of a cone has no normal: every triangle there gets a point of its own, with the mean of the normals at its other corners
  void tips() {
    if (S.type != ST::Apex) return;
    std::vector<Pt> Q; std::vector<int> id(P.size(), -1); for (auto &t : O.t) { const T3 v = t; for (int k = 0; k < 3; k++) { const Pt &p = P[v[k]]; const bool tip = !(dot(p.n, p.n) > 0); if (tip || id[v[k]] < 0) { id[v[k]] = (int)Q.size(); Q.push_back(p); if (tip) Q.back().n = unit(P[v[(k + 1) % 3]].n + P[v[(k + 2) % 3]].n); } t[k] = id[v[k]]; } }
    P.swap(Q); }
};
void Tesser::face(int f) {
  Face1 q(*this, f); try { q.run(); } catch (const std::runtime_error &e) { const std::string w = e.what(); if (w.compare(0, 5, "cdt: ")) throw; throw std::runtime_error("tessellate: face " + std::to_string(f) + ": " + w.substr(5) + " in its chart" + (q.P.empty() ? "" : near(q.twin().x))); }
  out[f].done = true; }

struct Pairs {                                                         // set of pairs of nodes, open addressing
  std::vector<unsigned long long> k; size_t mask; explicit Pairs(size_t n) { size_t c = 16; while (c < 2 * n) c *= 2; k.assign(c, ~0ull); mask = c - 1; }
  size_t at(int a, int b) const { const unsigned long long q = (unsigned long long)std::min(a, b) << 32 | (unsigned)std::max(a, b); size_t i = (q * 0x9E3779B97F4A7C15ull >> 20) & mask; while (k[i] != ~0ull && k[i] != q) i = (i + 1) & mask; return i; }
  bool has(int a, int b) const { return k[at(a, b)] != ~0ull; } bool put(int a, int b) { const size_t i = at(a, b); if (k[i] != ~0ull) return false; k[i] = (unsigned long long)std::min(a, b) << 32 | (unsigned)std::max(a, b); return true; } };
}  // namespace

double tess_size(const Model &m, const Body &b) {      // faces on planes and cones lie in the convex hull of their edges
  std::vector<int> F, E, V; collect(m, b, F, E, V); BBox r; for (int e : E) { BBox q = m.E[e].box; q.grow(m.E[e].sag); r.add(q); } for (int v : V) r.add(m.V[v].x); for (int f : F) { const ST t = m.ev().surf(m.F[f].surf).type; if (t != ST::Plane && t != ST::Cone && t != ST::Apex) r.add(m.fbox(f)); } return r.diag(); }

Tess tessellate(const Model &m, const Body &b, double d, double angle) {
  if (!(d > 0) || !(angle > 0)) throw std::invalid_argument("deflection and angle must be positive");
  Tess R; std::vector<int> F, E, V; collect(m, b, F, E, V); Tesser G(m, d, angle, R); if (F.empty()) throw std::invalid_argument("the shape has neither solids nor sheets");
  for (int f : F) for (auto &l : m.F[f].loops) for (auto &h : l) { auto &q = G.e2f[h.e]; if (q.empty() || q.back() != f) q.push_back(f); }
  for (int v : V) G.vn[v] = G.add(m.V[v].x, {0, v, 0, 0}); for (int e : E) G.divide(e);
  { std::unordered_map<long long, int> one; for (int e : E) { const Edge &q = m.E[e]; if (G.ed[e].f.size() != 2 || q.v0 == q.v1) continue; auto z = one.emplace((long long)std::min(q.v0, q.v1) << 32 | (unsigned)std::max(q.v0, q.v1), e); if (z.second) continue; int &o = z.first->second; const bool mine = q.sag > m.E[o].sag; if (std::max(q.sag, m.E[o].sag) > 0) { G.cuts.push_back({mine ? e : o, 0, 0.5}); if (!mine) o = e; } } G.cut(); }      // two edges with the same ends must not have the same chord
  std::vector<int> group[3]; for (int f : F) { const ST t = G.surf(f).type; group[t == ST::Plane ? 2 : t == ST::Cone || t == ST::Apex ? 0 : 1].push_back(f); }
  for (;; G.round++) {                                     // faces that may ask for more points on edges first
    bool again = false; for (auto &g : group) { for (int f : g) if (!G.out[f].done) G.face(f); if (!G.cuts.empty()) G.cut(), again = true; for (auto &h : group) for (int f : h) if (&h <= &g && !G.out[f].done) again = true; if (again) break; }
    if (again) { if (G.round > 60) { std::string w; for (int f : F) if (!G.out[f].done) { const auto &l = m.F[f].loops[0][0]; w = " around face " + std::to_string(f) + Tesser::near(m.epoint(l.e, 0.5)); break; } throw std::runtime_error("tessellate: the edges" + w + " would have to be divided without end"); } continue; }
    // no segment may be a side of triangles in more than one face, unless it belongs to an edge
    size_t n = 0; for (int f : F) n += G.out[f].inner.size(); for (int e : E) n += G.ed[e].id.size(); Pairs H(n); for (int e : E) { const auto &q = G.ed[e].id; for (size_t i = 0; i + 1 < q.size(); i++) H.put(q[i], q[i + 1]); }
    for (int k : {0, 1, 2}) for (int f : group[k]) { auto &O = G.out[f]; for (auto &q : O.inner) if (k == 2 ? H.has(q[0], q[1]) : !H.put(q[0], q[1])) { O.extra.push_back(q); O.done = false; again = true; if (G.round > 60) throw std::runtime_error("tessellate: face " + std::to_string(f) + " and another one keep a side in common" + Tesser::near((R.x[q[0]] + R.x[q[1]]) * 0.5)); } }
    if (!again) break; }
  // the result, with the nodes numbered in the order of vertices, edges and faces
  std::vector<V3> x; std::vector<NodeOwner> own; std::vector<int> id(R.x.size(), -1); auto num = [&](int i) { if (id[i] < 0) { id[i] = (int)x.size(); x.push_back(R.x[i]); own.push_back(R.own[i]); } return id[i]; };
  for (int v : V) num(G.vn[v]);
  R.edges = E; for (int e : E) { const auto &D = G.ed[e]; for (int i : D.id) R.en.push_back(num(i)); for (double s : D.sag) R.edev = std::max(R.edev, s); R.e0.push_back((int)R.en.size()); }
  R.faces = F; for (int f : F) { const auto &O = G.out[f]; for (auto &p : O.p) { if (p.node >= 0) R.pn.push_back(num(p.node)); else { R.pn.push_back((int)x.size()); x.push_back(p.x); own.push_back({2, f, p.c.u, p.c.v}); } R.nor.push_back(p.n); } R.t.insert(R.t.end(), O.t.begin(), O.t.end()); R.p0.push_back((int)R.pn.size()); R.t0.push_back((int)R.t.size()); R.dev.push_back(O.dev); }
  R.x.swap(x); R.own.swap(own); return R; }

namespace py = pybind11;
template <class T, class S> static py::array_t<T> table(const std::vector<S> &v, int c) { py::array_t<T> a({(py::ssize_t)(v.size() * sizeof(S) / sizeof(T) / c), (py::ssize_t)c}); std::copy((const T *)v.data(), (const T *)(v.data() + v.size()), a.mutable_data()); return a; }
template <class T> static py::array_t<T> list(const std::vector<T> &v) { return py::array_t<T>((py::ssize_t)v.size(), v.data()); }
void bind_tess(py::module_ &mod) {
  static_assert(sizeof(V3) == 3 * sizeof(double) && sizeof(T3) == 3 * sizeof(int), "packed");
  py::class_<Tess>(mod, "Tess").def_property_readonly("nodes", [](const Tess &T) { return table<double>(T.x, 3); }).def_property_readonly("normals", [](const Tess &T) { return table<double>(T.nor, 3); }).def_property_readonly("triangles", [](const Tess &T) { return table<int>(T.t, 3); })
    .def_property_readonly("points", [](const Tess &T) { return list(T.pn); }).def_property_readonly("point_start", [](const Tess &T) { return list(T.p0); }).def_property_readonly("triangle_start", [](const Tess &T) { return list(T.t0); }).def_property_readonly("faces", [](const Tess &T) { return list(T.faces); })
    .def_property_readonly("edges", [](const Tess &T) { return list(T.edges); }).def_property_readonly("edge_nodes", [](const Tess &T) { return list(T.en); }).def_property_readonly("edge_start", [](const Tess &T) { return list(T.e0); }).def_property_readonly("deviations", [](const Tess &T) { return list(T.dev); }).def_readonly("edge_deviation", &Tess::edev)
    .def("mesh", [](const Tess &T, const py::object &m, const Body &b) { return held(mesh_of(m.cast<Model &>(), b, T.x, T.own, T.faces, T.t0, T.p0, T.pn, T.t, T.edges, T.e0, T.en), m); });
  mod.def("tessellate", [](const Model &m, const Body &b, double d, double a) { return tessellate(m, b, d, a); }); mod.def("tess_size", &tess_size); }
}  // namespace sc
