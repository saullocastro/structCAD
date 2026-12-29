// Surfaces through boundary curves. An N-sided patch is a ring of N faces around a centre point, one per boundary edge, so that every edge is
// a side of its face. In polar coordinates (r, t), t along edge i, the faces are
//   S(r, t) = F(r B(t)) + H0(r) (C - F) + H1(r) (D - F_r) + H2(r) (E - F_rr)
// F: polynomial of two variables on a domain with the outline B, which minimises a bending energy close to the boundary data: smooth inside.
// C: the edges, D: derivative across them in the tangent plane of the neighbour, E: with its curvature. H0 .. H2 (Hermite) vanish with r^3
// at the centre. The domain is a polygon with one side between two corners of the boundary (a circle if there is none), and the arc length along such
// a side is mapped evenly. The domain and the matrices of the fit therefore depend on the number of corners only, and the control points are
// expressions of the boundary.
#include "fill.hpp"
#include <algorithm>
#include <set>
#include "arclen.hpp"
#include "pieces.hpp"
namespace sc {
namespace {
constexpr int DT = 9;                                       // degree along the edges
constexpr int MOST = 128;                                   // corners
using Mat = std::vector<std::vector<double>>;
E3 lit(const V3 &v) { return E3(Expr(v.x), Expr(v.y), Expr(v.z)); }
double choose(int n, int k) { double r = 1; for (int i = 1; i <= k; i++) r = r * (n - k + i) / i; return r; }
void gauss(int n, std::vector<double> &x, std::vector<double> &w) {      // on 0 .. 1
  x.resize(n); w.resize(n); for (int i = 0; i < n; i++) { double z = std::cos(PI * (i + 0.75) / (n + 0.5)), d = 1; for (int it = 0; it < 50; it++) { double a = 1, b = 0; for (int k = 1; k <= n; k++) { const double c = ((2 * k - 1) * z * a - (k - 1) * b) / k; b = a; a = c; } d = n * (z * a - b) / (z * z - 1); const double s = a / d; z -= s; if (std::fabs(s) < 1e-16) break; } x[i] = 0.5 * (1 - z); w[i] = 1 / ((1 - z * z) * d * d); } }
Mat solve(Mat A, Mat B) {                                   // Gauss with pivoting; rows are scaled
  const int n = (int)A.size(), k = (int)B[0].size(); for (int i = 0; i < n; i++) { double s = 0; for (double v : A[i]) s = std::max(s, std::fabs(v)); if (!(s > 0)) throw std::runtime_error("fill: singular system"); for (double &v : A[i]) v /= s; for (double &v : B[i]) v /= s; }
  for (int c = 0; c < n; c++) { int p = c; for (int r = c + 1; r < n; r++) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r; if (std::fabs(A[p][c]) < 1e-14) throw std::runtime_error("fill: singular system"); std::swap(A[p], A[c]); std::swap(B[p], B[c]);
    for (int r = c + 1; r < n; r++) { const double f = A[r][c] / A[c][c]; if (f == 0) continue; for (int j = c; j < n; j++) A[r][j] -= f * A[c][j]; for (int j = 0; j < k; j++) B[r][j] -= f * B[c][j]; } }
  for (int c = n - 1; c >= 0; c--) for (int j = 0; j < k; j++) { double v = B[c][j]; for (int q = c + 1; q < n; q++) v -= A[c][q] * B[q][j]; B[c][j] = v / A[c][c]; }
  return B; }
int nc_curve(Model &m, int p, const std::vector<double> &K, const std::vector<E3> &cp) { Curve<Expr> c; c.type = CT::Nurbs; c.p = p; c.k = std::make_shared<std::vector<double>>(K); c.cp = cp; return m.add_curve(c); }
std::vector<double> power_to_bernstein(const std::vector<double> &c, int n) { std::vector<double> b(n + 1, 0.0); for (int k = 0; k <= n; k++) for (int a = 0; a <= k && a < (int)c.size(); a++) b[k] += c[a] * choose(k, a) / choose(n, a); return b; }

// r^3 times a polynomial; at r = 1 the derivative of order h is one and the others up to order c are zero
const std::vector<double> &hermite(int c, int h) { static const std::vector<double> H[3][3] = {{{0, 0, 0, 1}}, {{0, 0, 0, 4, -3}, {0, 0, 0, -1, 1}}, {{0, 0, 0, 10, -15, 6}, {0, 0, 0, -4, 7, -3}, {0, 0, 0, 0.5, -1, 0.5}}}; return H[c][h]; }

// The same with r^m: r^m p(r), where p is the Taylor polynomial of r^-m (r - 1)^h / h! at 1
std::vector<double> hermite(int m, int c, int h) {
  std::vector<double> p(c + 1, 0.0), q(m, 0.0); for (int l = 0; h + l <= c; l++) { double a = 1; for (int j = 0; j < l; j++) a *= -(m + j) / (j + 1.0); for (int j = 2; j <= h; j++) a /= j; for (int j = 0; j <= h + l; j++) p[j] += a * choose(h + l, j) * ((h + l - j) % 2 ? -1 : 1); } q.insert(q.end(), p.begin(), p.end()); return q; }

struct Filler {
  Model &m; int N; std::vector<HE> he; std::vector<int> face, cont; std::vector<Arclen> arc; std::vector<char> kink; double size = 0; FillReport rep;
  std::vector<E3> T0, T1, K0, K1;                             // unit tangents and curvature vectors at the ends of the edges
  struct Seg { int side; Expr from, len; int a, b; bool ka, kb; }; std::vector<Seg> seg;      // parts of equal length of the sides: start and length along the side; first and last edge of the side; corner at the start, at the end
  struct Side { int first, n, seg0, ns; Expr L; }; std::vector<Side> side; std::vector<int> side_of; std::vector<Expr> start;      // edges first .. first + n - 1; place of the edges on their side
  std::vector<std::array<double, 12>> dom;                    // outline of the domain over the parts, power coefficients of x and y
  bool many = false, loose = false;                           // more corners than F can follow exactly, or F shall not: see mend()
  int near0 = 3;                                            // with many corners the correction vanishes with this power of r at the centre
  int deg = 8, nb = 0, dr = 8; std::vector<std::pair<int, int>> ij; std::vector<std::vector<double>> mono;      // basis T_i(x) T_j(y); mono[k]: its monomials x^a y^b at (a, b)
  std::vector<E3> G;                                          // F: coefficients of the monomials
  double err_t = 0; std::vector<Pieces> pc; std::vector<std::vector<std::vector<E3>>> val_;      // [edge][node of t][Bernstein coefficient of r]
  std::string where(const V3 &x) const { char t[96]; std::snprintf(t, sizeof t, "(%.6g, %.6g, %.6g)", x.x, x.y, x.z); return t; }

  // Along a side the domain has the parameter v, 0 .. 1, and the boundary the fraction w of its length. With many corners the outline turns so little at each that sides of different length would need a large
  // gradient there: so w(v) is a rational function (Gregory and Delbourgo), monotone and with a closed inverse, that gives the two sides at a corner one speed, the harmonic mean of their lengths. sp: its slopes at the ends
  std::vector<std::array<Expr, 2>> sp;
  Expr length_at(int d, const Expr &v) const { if (!many) return v; const Expr &a = sp[d][0], &b = sp[d][1], q = v * (Expr(1.0) - v); return (v * v + a * q) / (Expr(1.0) + (a + b - Expr(2.0)) * q); }
  Expr speed_at(int d, double t) const { if (!many) return Expr(1.0); const Expr &a = sp[d][0], &b = sp[d][1], v(t), u(1 - t), n = Expr(1.0) + (a + b - Expr(2.0)) * v * u; return (b * v * v + Expr(2 * t * (1 - t)) + a * u * u) / (n * n); }
  Expr place_of(int d, const Expr &w) const { if (!many) return w; const Expr &a = sp[d][0], q = (a + sp[d][1] - Expr(2.0)) * w, b = a - q; return Expr(2.0) * w / (b + sqrt(b * b + Expr(4.0) * w * (Expr(1.0) - b))); }
  int top() const { return *std::max_element(cont.begin(), cont.end()); }
  int id(int a, int b) const { return a * (deg + 1) + b; }
  void outline(int i, double t, int o, double &x, double &y) const { x = y = 0; for (int k = 5; k >= o; k--) { double f = 1; for (int q = 0; q < o; q++) f *= k - q; x = x * t + f * dom[i][k]; y = y * t + f * dom[i][6 + k]; } }

  void read(const std::vector<int> &edges, const std::vector<int> &support, int continuity) {
    std::vector<bool> rv; bool closed; const auto o = order_wire(m, edges, rv, closed); if (!closed) throw std::invalid_argument("fill: the boundary is not closed"); N = (int)o.size();
    if (N < 2) throw std::invalid_argument("fill: the boundary needs at least 2 edges");
    std::map<int, int> fc; for (int f : support) for (auto &l : m.F[f].loops) for (auto &h : l) if (!fc.emplace(h.e, f).second) fc[h.e] = -2;
    for (int i = 0; i < N; i++) { he.push_back({o[i], (bool)rv[i]}); const auto it = fc.find(o[i]); if (it != fc.end() && it->second == -2) throw std::invalid_argument("fill: edge " + std::to_string(o[i]) + " already has two faces"); face.push_back(it == fc.end() ? -1 : it->second); cont.push_back(it == fc.end() ? 0 : continuity); arc.emplace_back(m, o[i], (bool)rv[i]); size += arc.back().L; }
    if (continuity > 0) for (int i = 0; i < N; i++) if (face[i] < 0) throw std::invalid_argument("fill: edge " + std::to_string(o[i]) + " of the boundary has no neighbouring face to be tangent to");
    size /= PI;
    for (int i = 0; i < N; i++) { E3 t, k; arc[i].at(Expr(0.0), &t, &k); T0.push_back(t); K0.push_back(k); arc[i].at(Expr(1.0), &t, &k); T1.push_back(t); K1.push_back(k); }
    kink.resize(N); std::vector<std::pair<E3, E3>> par; std::vector<int> at; for (int i = 0; i < N; i++) { const int h = (i + N - 1) % N; const V3 a = val(T1[h]), b = val(T0[i]); kink[i] = norm(a - b) > 1e-6; if (!kink[i]) par.push_back({T1[h], T0[i]}), at.push_back(i); }
    int p; const int bad = parting(m, par, p); if (bad >= 0) throw std::invalid_argument("fill: the boundary is smooth at " + where(val(arc[at[bad]].A)) + " only for the current value of parameter " + m.g.names[p] + ": any change opens a corner");
    int k = 0, first = 0; for (int i = N - 1; i >= 0; i--) if (kink[i]) k++, first = i; if (k > MOST) throw std::invalid_argument("fill: the boundary has " + std::to_string(k) + " corners; at most " + std::to_string(MOST) + " are possible");
    const int ns = k == 0 ? 4 : k == 1 ? 3 : k == 2 ? 2 : 1; side_of.resize(N); start.resize(N); for (int q = 0; q < N; q++) { const int i = (first + q) % N; if (q == 0 || kink[i]) side.push_back({i, 0, 0, ns, Expr(0.0)}); Side &d = side.back(); side_of[i] = (int)side.size() - 1; start[i] = d.L; d.L = d.L + arc[i].length(); d.n++; }
    for (size_t d = 0; d < side.size(); d++) { Side &q = side[d]; q.seg0 = (int)seg.size(); const Expr l = q.L / Expr((double)ns); for (int z = 0; z < ns; z++) seg.push_back({(int)d, l * Expr((double)z), l, q.first, (q.first + q.n - 1) % N, k > 0 && z == 0, k > 0 && z + 1 == ns}); } }

  // Outline through points of the unit circle, one per part: straight between corners, circular where the boundary is smooth
  void domain() {
    const int M = (int)seg.size(); const double D = 2 * PI / M, chord = 2 * std::sin(D / 2); for (int i = 0; i < M; i++) { std::array<double, 12> c; double P[2][2], V[2][2], W[2][2]; for (int e = 0; e < 2; e++) { const double a = (i + e) * D; const bool k = e ? seg[i].kb : seg[i].ka; const double phi = D / 2 - (k ? std::min(PI / 4, D / 2) : 0.0), l = phi > 1e-12 ? chord * phi / std::sin(phi) : chord, dir = a + PI / 2 + (e ? -1 : 1) * (D / 2 - phi);
        P[e][0] = std::cos(a); P[e][1] = std::sin(a); V[e][0] = l * std::cos(dir); V[e][1] = l * std::sin(dir); W[e][0] = -2 * phi * l * std::sin(dir); W[e][1] = 2 * phi * l * std::cos(dir); }
      for (int d = 0; d < 2; d++) { const double p0 = P[0][d], v0 = V[0][d], w0 = W[0][d], dp = P[1][d] - p0 - v0 - w0 / 2, dv = V[1][d] - v0 - w0, dw = W[1][d] - w0; double *q = &c[6 * d]; q[0] = p0; q[1] = v0; q[2] = w0 / 2; q[3] = 10 * dp - 4 * dv + dw / 2; q[4] = -15 * dp + 7 * dv - dw; q[5] = 6 * dp - 3 * dv + dw / 2; }
      dom.push_back(c); } }

  void basis_of_f() {
    int k = 0, top = 0; for (char q : kink) k += q; for (int c : cont) top = std::max(top, c); if (top == 2 && k > 8) throw std::invalid_argument("fill: the boundary has " + std::to_string(k) + " corners; at most 8 are possible with continuity 2, " + std::to_string(MOST) + " with continuity 1");
    many = loose || k > (top ? 10 : 11); if (many) for (size_t d = 0; d < side.size(); d++) { const Expr &l = side[d].L, &a = side[(d + side.size() - 1) % side.size()].L, &b = side[(d + 1) % side.size()].L; sp.push_back({Expr(2.0) * a / (a + l), Expr(2.0) * b / (b + l)}); }
                                // F and its gradient at k points of the circle: 2 k conditions for the 2 deg + 1 freedoms of F on it. With curvature 3 k for these, and 2 k for the 2 deg - 7 freedoms of F_rr: 8 corners need degree 12
    deg = top == 2 ? std::max(9, k + 4) : std::min(11, std::max(8, k + 3)); if (many) deg = 8; if (top == 1 && !many) deg = std::min(15, std::max(deg, 3 * k / 2));      // second derivatives at k points of the circle: 3 k conditions for the 2 deg + 1 freedoms of F on it
    if (many) near0 = std::min(8, std::max(4, k / 3)); dr = std::max(deg, near0 + 4); std::vector<std::vector<double>> C(deg + 1, std::vector<double>(deg + 1, 0.0)); C[0][0] = 1; C[1][1] = 1; for (int n = 2; n <= deg; n++) for (int a = 0; a <= deg; a++) C[n][a] = (a ? 2 * C[n - 1][a - 1] : 0) - C[n - 2][a];
    for (int i = 0; i <= deg; i++) for (int j = 0; i + j <= deg; j++) { ij.push_back({i, j}); std::vector<double> q((deg + 1) * (deg + 1), 0.0); for (int a = 0; a <= i; a++) for (int b = 0; b <= j; b++) q[id(a, b)] = C[i][a] * C[j][b]; mono.push_back(q); } nb = (int)ij.size(); }
  // d^(p + q) F / dx^p dy^q of all basis functions
  std::vector<double> row(double x, double y, int p, int q) const { double X[16] = {1}, Y[16] = {1}; for (int i = 1; i <= deg; i++) X[i] = X[i - 1] * x, Y[i] = Y[i - 1] * y; auto ff = [](int a, int d) { double f = 1; for (int i = 0; i < d; i++) f *= a - i; return f; }; std::vector<double> r(nb, 0.0);
    for (int k = 0; k < nb; k++) for (int a = p; a <= ij[k].first; a++) { double s = 0; for (int b = q; b <= ij[k].second; b++) if (mono[k][id(a, b)] != 0) s += mono[k][id(a, b)] * ff(b, q) * Y[b - q]; r[k] += s * ff(a, p) * X[a - p]; } return r; }
  // derivatives of F at the outline of side i: first by the direction (ax, ay), then by (bx, by); order 0, 1 or 2
  std::vector<double> along(double x, double y, double ax, double ay) const { auto p = row(x, y, 1, 0), q = row(x, y, 0, 1); for (int k = 0; k < nb; k++) p[k] = p[k] * ax + q[k] * ay; return p; }
  std::vector<double> along2(double x, double y, double ax, double ay, double bx, double by) const { auto p = row(x, y, 2, 0), q = row(x, y, 1, 1), s = row(x, y, 0, 2); for (int k = 0; k < nb; k++) p[k] = p[k] * ax * bx + q[k] * (ax * by + ay * bx) + s[k] * ay * by; return p; }

  E3 value(double x, double y, int p, int q) const { std::vector<double> w; std::vector<E3> g; for (int a = p; a <= deg; a++) for (int b = q; a + b <= deg; b++) { double v = std::pow(x, a - p) * std::pow(y, b - q); for (int s = 0; s < p; s++) v *= a - s; for (int s = 0; s < q; s++) v *= b - s; w.push_back(v); g.push_back(G[id(a, b)]); } return comb(w, g); }      // of the fitted F
  // change of F_rr along the outline, tangent (a, b): weights of the derivatives (p, q) of F
  static std::vector<std::array<double, 3>> turning(double x, double y, double a, double b) { return {{x * x * a, 3, 0}, {x * x * b + 2 * x * y * a, 2, 1}, {2 * x * y * b + y * y * a, 1, 2}, {y * y * b, 0, 3}, {2 * x * a, 2, 0}, {2 * (x * b + y * a), 1, 1}, {2 * y * b, 0, 2}}; }

  struct Fit { Mat A, K; std::vector<double> w; std::vector<E3> b, k; void near(const std::vector<double> &r, double wt, const E3 &t) { A.push_back(r); w.push_back(wt); b.push_back(t); } void exact(const std::vector<double> &r, const E3 &t) { K.push_back(r); k.push_back(t); } };
  Mat energy(int o) const { Mat E(nb, std::vector<double>(nb, 0.0)); std::vector<double> x, w; gauss(std::max(12, deg), x, w); for (size_t i = 0; i < dom.size(); i++) for (size_t a = 0; a < x.size(); a++) { double bx, by, tx, ty; outline(i, x[a], 0, bx, by); outline(i, x[a], 1, tx, ty); for (size_t c = 0; c < x.size(); c++) { const double J = w[a] * w[c] * x[c] * std::fabs(bx * ty - by * tx);
          for (int p = 0; p <= o; p++) { const auto r = row(x[c] * bx, x[c] * by, o - p, p); const double f = J * choose(o, p); for (int s = 0; s < nb; s++) if (r[s] != 0) for (int t = 0; t < nb; t++) E[s][t] += f * r[s] * r[t]; } } } return E; }
  Mat flex;                                                   // displacement of the monomials by a unit force on another, at a held boundary
  bool inner = false;                                         // inner points will follow: flex is needed
  std::vector<E3> fit(const Fit &f, int o) {           // minimum of the energy of order o + 1e5 (weighted squares), subject to the exact rows
    const double heavy = 1e5; const int nk = (int)f.K.size(), nd = (int)f.A.size(), n = nb + nk, ne = inner ? nb : 0; struct Known { int o, ne; Mat A, K; std::vector<double> w; Mat X; }; thread_local std::vector<Known> known;      // the matrices are the same for all patches with this number of corners
    auto at = std::find_if(known.begin(), known.end(), [&](const Known &q) { return q.o == o && q.ne == ne && q.w == f.w && q.A == f.A && q.K == f.K; });
    if (at == known.end()) { Mat M(n, std::vector<double>(n, 0.0)), R(n, std::vector<double>(nd + nk + ne, 0.0)); const Mat E = energy(o);
    for (int i = 0; i < nb; i++) { for (int j = 0; j < nb; j++) M[i][j] = E[i][j]; } for (int d = 0; d < nd; d++) for (int i = 0; i < nb; i++) { const double g = heavy * f.w[d] * f.A[d][i]; R[i][d] = g; for (int j = 0; j < nb; j++) M[i][j] += g * f.A[d][j]; }
    for (int c = 0; c < nk; c++) { for (int j = 0; j < nb; j++) M[nb + c][j] = M[j][nb + c] = f.K[c][j]; R[nb + c][nd + c] = 1; } for (int k = 0; k < ne; k++) for (int i = 0; i < nb; i++) R[i][nd + nk + k] = mono[i][id(ij[k].first, ij[k].second)];
    if (known.size() > 11) known.erase(known.begin()); Mat X; try { X = solve(M, R); } catch (const std::runtime_error &) { throw std::invalid_argument("fill: the conditions at the " + std::to_string(side.size()) + " corners of the boundary leave no single patch; divide the hole or ask for a lower continuity"); }
    known.push_back({o, ne, f.A, f.K, f.w, X}); at = known.end() - 1; }
    const Mat &X = at->X; if (inner) flex.assign(nb, std::vector<double>(nb, 0.0)); for (int k = 0; inner && k < nb; k++) for (int i = 0; i < nb; i++) { const double a = mono[i][id(ij[k].first, ij[k].second)]; if (a != 0) for (int l = 0; l < nb; l++) flex[k][l] += a * X[i][nd + nk + l]; } std::vector<E3> data = f.b; data.insert(data.end(), f.k.begin(), f.k.end()); std::vector<E3> g; for (int a = 0; a <= deg; a++) for (int b = 0; b <= deg; b++) { std::vector<double> r(nd + nk, 0.0); if (a + b <= deg) for (int k = 0; k < nb; k++) if (mono[k][id(a, b)] != 0) for (int d = 0; d < nd + nk; d++) r[d] += mono[k][id(a, b)] * X[k][d]; double big = 0; for (double v : r) big = std::max(big, std::fabs(v)); for (double &v : r) if (std::fabs(v) < 1e-17 * big) v = 0; g.push_back(a + b <= deg ? comb(r, data) : E3(0, 0, 0)); }
    return g; }
  // place of the fraction t of edge i on the outline of the domain; a number if the edge is a whole side
  void place(int i, const Expr &t, Expr &x, Expr &y) const { const Side &d = side[side_of[i]]; const Expr w = place_of(side_of[i], d.n == 1 ? t : (start[i] + t * arc[i].length()) / d.L) * Expr((double)d.ns); const int q = std::min(d.ns - 1, std::max(0, (int)std::floor(w.c + 1e-12))); const Expr v = w - Expr((double)q); const auto &c = dom[d.seg0 + q]; x = y = Expr(0.0); for (int k = 5; k >= 0; k--) { x = x * v + Expr(c[k]); y = y * v + Expr(c[6 + k]); } }
  static std::vector<E3> by_degree(const Expr &x, const Expr &y, const std::vector<std::pair<int, int>> &e, const std::vector<E3> &c, int n) {      // sums of c x^a y^b over a + b = 0 .. n
    std::vector<Expr> X{Expr(1.0)}, Y{Expr(1.0)}; for (int k = 0; k < n; k++) X.push_back(X.back() * x), Y.push_back(Y.back() * y); std::vector<E3> r(n + 1, E3(0, 0, 0)); for (size_t k = 0; k < e.size(); k++) { const Expr w = X[e[k].first] * Y[e[k].second]; if (!(w.isconst() && std::fabs(w.c) < 1e-16)) r[e[k].first + e[k].second] = r[e[k].first + e[k].second] + c[k] * w; } return r; }
  // F(r B(t)): coefficients of r^a
  std::vector<E3> radial(const Expr &x, const Expr &y) const { std::vector<E3> g; for (auto &k : ij) g.push_back(G[id(k.first, k.second)]); return by_degree(x, y, ij, g, deg); }
  static E3 slope(const std::vector<E3> &g, int o) { std::vector<double> w; for (size_t a = 0; a < g.size(); a++) w.push_back(o == 1 ? double(a) : double(a) * (double(a) - 1)); return comb(w, g); }

  struct Node { int i; E3 C, T; SurfAt s; };
  Node node(int i, const Expr &t) { Node q; q.i = i; q.C = arc[i].at(t, &q.T); if (cont[i]) q.s = surface_at(m, m.F[face[i]].surf, q.C, nullptr, cont[i] == 2); return q; }
  Node on_part(int z, double t) { const Seg &g = seg[z]; const Side &d = side[g.side]; const Expr v = length_at(g.side, Expr(t)), s = g.from + g.len * v; int i = d.first; for (int k = 1; k < d.n; k++) { const int j = (d.first + k) % N; if (s.c > start[j].c) i = j; } return node(i, d.n == 1 ? (many ? v : Expr((z - d.seg0 + t) / d.ns)) : (s - start[i]) / arc[i].length()); }
  // direction in the neighbour's tangent plane that leaves the hole
  E3 conormal(const Node &q) const { const int i = q.i; const E3 w = cross(q.s.n, q.T); const auto &S = m.ev().surf(m.F[face[i]].surf); const V2 c = project(S, val(q.C)); bool same = false; for (auto &l : m.F[face[i]].loops) for (auto &h : l) if (h.e == he[i].e) same = h.rev == he[i].rev; const double sg = (dot(S.normal(c.u, c.v), val(q.s.n)) > 0 ? 1 : -1) * (same ? 1 : -1); return w * Expr(sg); }
  E3 across(int z, double t, const Node &q) const {          // as if the map from the domain kept angles at the boundary
    double x, y, a, b; outline(z, t, 0, x, y); outline(z, t, 1, a, b); const double l2 = a * a + b * b; return (q.T * Expr((x * a + y * b) / l2) + conormal(q) * Expr((x * b - y * a) / l2)) * (many ? seg[z].len * speed_at(seg[z].side, t) : seg[z].len); }

  struct Corner { double x, y, p[2], q[2]; int h, j; E3 P, Q; };      // place in the domain; derivatives along the parts before and after, of the outline and of the boundary; edges
  Corner corner(int z) const { const int M = (int)seg.size(), o = (z + M - 1) % M; Corner c; outline(z, 0, 0, c.x, c.y); outline(o, 1, 1, c.p[0], c.p[1]); outline(z, 0, 1, c.q[0], c.q[1]); c.j = seg[z].a; c.h = seg[o].b; c.P = T1[c.h] * (many ? seg[o].len * sp[seg[o].side][1] : seg[o].len); c.Q = T0[c.j] * (many ? seg[z].len * sp[seg[z].side][0] : seg[z].len); return c; }

  void solve_f() {
    const int M = (int)seg.size(), ng = M == 3 ? 14 : M == 4 ? 12 : many ? std::max(4, 120 / M) : 10; std::vector<double> x, w; gauss(ng, x, w); int top = 0, nk = 0; for (int c : cont) top = std::max(top, c); for (char c : kink) nk += c; Fit f; std::vector<std::vector<Node>> nd(M);
    for (int z = 0; z < M; z++) if (seg[z].ka && !many) { const Corner c = corner(z); f.exact(row(c.x, c.y, 0, 0), arc[c.j].A); f.exact(along(c.x, c.y, c.p[0], c.p[1]), c.P); f.exact(along(c.x, c.y, c.q[0], c.q[1]), c.Q); }
    for (int z = 0; z < M; z++) { E3 d[2]; bool dk[2] = {false, false}; for (int e = 0; e < 2; e++) { if (!(e ? seg[z].kb : seg[z].ka) || !cont[e ? seg[z].b : seg[z].a]) continue; const Corner c = corner((z + e) % M); const double D = c.p[0] * c.q[1] - c.p[1] * c.q[0]; dk[e] = true; d[e] = c.P * Expr((c.x * c.q[1] - c.y * c.q[0]) / D) + c.Q * Expr((c.p[0] * c.y - c.p[1] * c.x) / D) - across(z, e, on_part(z, e)); }      // at a corner the edges decide
      for (int g = 0; g < ng; g++) { double bx, by; outline(z, x[g], 0, bx, by); Node q = on_part(z, x[g]); f.near(row(bx, by, 0, 0), w[g], q.C); if (cont[q.i]) { E3 D = across(z, x[g], q); for (int e = 0; e < 2; e++) if (dk[e]) { const double v = e ? x[g] : 1 - x[g]; const E3 c = d[e] * Expr(v * v * (3 - 2 * v)); D = D + c - q.s.n * dot(q.s.n, c); } f.near(along(bx, by, bx, by), w[g] * (many ? 1e-3 : 1), D); } nd[z].push_back(q); } }
    G = fit(f, 2); if (many) return mend(); if (top == 0 || (top == 1 && nk == 0)) return;
    // second pass: curvature across the edges, and at corners those along the edges and the change of the tangent plane of the neighbours (twist)
    auto lack = [&](const Node &q, const std::vector<E3> &r) { const E3 Fr = slope(r, 1), D = Fr - q.s.n * dot(q.s.n, Fr); return q.s.II(D) - dot(q.s.n, slope(r, 2)); };      // of normal curvature
    auto bent = [&](Fit f) { for (int z = 0; z < M; z++) for (int g = 0; g < ng; g++) { const Node &q = nd[z][g]; if (cont[q.i] != 2) continue; double bx, by; outline(z, x[g], 0, bx, by); const auto r = radial(Expr(bx), Expr(by)); f.near(along2(bx, by, bx, by, bx, by), w[g] * 0.1, slope(r, 2) + q.s.n * lack(q, r)); } return fit(f, top == 2 ? 3 : 2); };
    for (int z = 0; z < M; z++) { if (!seg[z].ka) continue; const Corner c = corner(z); if (!cont[c.j] || !cont[c.h]) continue; const double x = c.x, y = c.y; E3 tw(0, 0, 0); const int k = 12;
      const E3 F12 = value(x, y, 2, 0) * Expr(c.p[0] * c.q[0]) + value(x, y, 1, 1) * Expr(c.p[0] * c.q[1] + c.p[1] * c.q[0]) + value(x, y, 0, 2) * Expr(c.p[1] * c.q[1]);
      for (int e = 0; e < 2; e++) { const int i = e ? c.h : c.j, o = e ? (z + M - 1) % M : z; std::vector<E3> n; for (int s = 0; s <= k; s++) n.push_back(node(i, Expr(0.5 * (1 + cheb_point(k, s)))).s.n); auto r = cheb_row(k, e ? 1 : -1, 1); for (double &v : r) v *= 2; const E3 dn = comb(r, n) * (seg[o].len / arc[i].length()), &n0 = e ? n.back() : n.front(); tw = tw + F12 + n0 * (-dot(dn, e ? c.Q : c.P) - dot(n0, F12)); }
      f.exact(along2(x, y, c.p[0], c.p[1], c.q[0], c.q[1]), tw * Expr(0.5));
      for (int e = 0; e < 2; e++) { const int i = e ? c.h : c.j, o = e ? (z + M - 1) % M : z; double ax, ay, bx, by; outline(o, e, 1, ax, ay); outline(o, e, 2, bx, by); auto r = along2(x, y, ax, ay, ax, ay); const auto g = along(x, y, bx, by); for (int k = 0; k < nb; k++) r[k] += g[k]; f.exact(r, (e ? K1[i] : K0[i]) * (seg[o].len * seg[o].len)); } }
    G = bent(f); if (top < 2 || nk == 0) return;
    // third pass: at corners the curvature across the edges starts to change as the neighbour's does
    for (int z = 0; z < M; z++) { if (!seg[z].ka) continue; const Corner c = corner(z); if (cont[c.j] != 2 || cont[c.h] != 2) continue; const int k = 12; for (int e = 0; e < 2; e++) { const int i = e ? c.h : c.j, o = e ? (z + M - 1) % M : z; std::vector<Expr> l; E3 n; for (int s = 0; s <= k; s++) { const Expr t(0.5 * (1 + cheb_point(k, s))); const Node q = node(i, t); Expr x, y; place(i, t, x, y); l.push_back(lack(q, radial(x, y))); if (s == (e ? k : 0)) n = q.s.n; }
        const auto r = cheb_row(k, e ? 1 : -1, 1); Expr d(0.0); for (int s = 0; s <= k; s++) d = d + l[s] * Expr(2 * r[s]); const double *v = e ? c.p : c.q; std::vector<double> a(nb, 0.0); E3 now(0, 0, 0); for (auto &q : turning(c.x, c.y, v[0], v[1])) { const auto b = row(c.x, c.y, (int)q[1], (int)q[2]); for (int k = 0; k < nb; k++) a[k] += q[0] * b[k]; now = now + value(c.x, c.y, (int)q[1], (int)q[2]) * Expr(q[0]); } f.exact(a, now + n * (d * seg[o].len / arc[i].length())); } }
    G = bent(f); }

  // With many corners F misses them a little, and so C - F has a kink there. The faces still join smoothly along the line to the corner if the correction K has one gradient on both sides of it:
  //   K_t = r (a K_r + b g) ,   B' = a B + b B^ (B^: B turned by 90 degrees; a, b differ from side to side)
  // with one function g(r) for both. At the corner the two edges give the gradient. On the line K = H0 (C - F) + H1 V + H2 k and g = H0 W + H1 c; with tangent planes k and c follow from the
  // derivative of the prescribed Q = S_r - F_r along the two edges. What K_t still misses is added with functions of t that have the slope one at one end, and no value there.
  struct End { E3 V, X, N, k, z; std::vector<E3> slope; }; std::vector<std::array<End, 2>> ends;      // of every side. V: K_r at the corner; X, N: its parts in and normal to the tangent plane, without what Q has already; z: derivative of Q in the tangent plane that is added; slope: Bernstein coefficients of what K_t misses
  static Expr ease(const Expr &w) { return Expr(1.0) - w * w * w * (Expr(10.0) - w * (Expr(15.0) - w * Expr(6.0))); }      // from 1 to 0, and with the slope 1 at 0: flat otherwise, up to second derivatives
  static Expr lift(const Expr &w) { return w * (Expr(1.0) - w * w * (Expr(6.0) - w * (Expr(8.0) - w * Expr(3.0)))); }
  Expr along_side(int i, const Expr &t) const { const Side &d = side[side_of[i]]; return place_of(side_of[i], d.n == 1 ? t : (start[i] + t * arc[i].length()) / d.L); }
  E3 pull(const Node &q, const E3 &Fr, const Expr &w) const { E3 Q(0, 0, 0); const E3 &n = q.s.n; if (cont[q.i]) Q = n * (-dot(n, Fr)); for (int e = 0; e < 2; e++) { const End &c = ends[side_of[q.i]][e]; const Expr h = ease(e ? Expr(1.0) - w : w); if (!cont[q.i]) { Q = Q + c.V * h; continue; } const E3 T = c.X * h + c.z * (e ? -lift(Expr(1.0) - w) : lift(w)); Q = Q + T - n * dot(n, T) + c.N * (h * h * h * h); } return Q; }
  void mend() {
    const int M = (int)seg.size(), c = cont[0]; ends.resize(M); struct At { Corner c; E3 R, W, Rp, Rq; double a[2], b[2]; }; std::vector<At> at(M);      // here every side is one part; a[0], b[0]: of the side after the corner, a[1], b[1]: before it
    for (int z = 0; z < M; z++) { At &k = at[z]; k.c = corner(z); const Corner &q = k.c; const double x = q.x, y = q.y, D = q.p[0] * q.q[1] - q.p[1] * q.q[0]; const E3 Fx = value(x, y, 1, 0), Fy = value(x, y, 0, 1); k.R = arc[q.j].A - value(x, y, 0, 0); k.Rp = q.P - (Fx * Expr(q.p[0]) + Fy * Expr(q.p[1])); k.Rq = q.Q - (Fx * Expr(q.q[0]) + Fy * Expr(q.q[1]));
      const E3 V = k.Rp * Expr((x * q.q[1] - y * q.q[0]) / D) + k.Rq * Expr((q.p[0] * y - q.p[1] * x) / D), Fr = Fx * Expr(x) + Fy * Expr(y); k.W = k.Rp * Expr((-y * q.q[1] - x * q.q[0]) / D) + k.Rq * Expr((q.p[0] * x + q.p[1] * y) / D);
      for (int e = 0; e < 2; e++) { const double *v = e ? q.p : q.q; k.a[e] = v[0] * x + v[1] * y; k.b[e] = v[1] * x - v[0] * y; End &d = ends[e ? (z + M - 1) % M : z][e]; d.V = V; d.k = d.z = E3(0, 0, 0); if (!c) continue; const E3 n = node(e ? q.h : q.j, Expr(e ? 1.0 : 0.0)).s.n, X = V + n * dot(n, Fr); d.N = n * dot(n, X); d.X = X - d.N; } }
    for (int z = 0; z < M; z++) { const At &k = at[z]; E3 dQ[2] = {E3(0, 0, 0), E3(0, 0, 0)}, g(0, 0, 0); End *d[2] = {&ends[z][0], &ends[(z + M - 1) % M][1]};
      if (c) { for (int e = 0; e < 2; e++) { const int i = e ? k.c.h : k.c.j, n = 12; std::vector<E3> v; double far = 0.25; for (double b : breaks_of(i)) far = std::min(far, std::max(0.01, e ? 1 - b : b)); for (int s = 0; s <= n; s++) { const double u = 0.5 * far * (1 + cheb_point(n, s)); const Expr t(e ? 1 - far + u : u); Expr x, y; place(i, t, x, y); v.push_back(pull(node(i, t), slope(radial(x, y), 1), along_side(i, t))); } auto r = cheb_row(n, e ? 1 : -1, 1); for (double &x : r) x *= 2 / far; dQ[e] = comb(r, v) * (side[side_of[i]].L * sp[side_of[i]][e] / arc[i].length());
          const E3 n0 = node(i, Expr(e ? 1.0 : 0.0)).s.n, D = (e ? k.Rp : k.Rq) - dQ[e]; d[e]->z = D - n0 * dot(n0, D); dQ[e] = dQ[e] + d[e]->z; }      // k and c would grow with the number of corners: they only serve the normal part
        const E3 Zq = dQ[0] - k.Rq, Zp = dQ[1] - k.Rp; const double D = k.a[1] * k.b[0] - k.a[0] * k.b[1]; d[0]->k = d[1]->k = Zp * Expr(k.b[0] / D) - Zq * Expr(k.b[1] / D); g = Zq * Expr(k.a[1] / D) - Zp * Expr(k.a[0] / D); }
      for (int e = 0; e < 2; e++) { std::vector<E3> &s = d[e]->slope; for (int l = 0; l <= dr; l++) { std::vector<double> w(6, 0.0); auto add = [&](int j, int h, double f, int by) { const auto H = hermite(near0, c + 1, h); for (int p = 0; p < (int)H.size(); p++) { const int n = by > 0 ? p + 1 : p; if (n <= l) w[j] += f * H[p] * (by < 0 ? p : 1) * choose(l, n) / choose(dr, n); } };      // by = -1: r times the derivative, 1: times r
          add(0, 0, k.a[e], -1); add(1, 1, k.a[e], -1); add(3, 0, k.b[e], 1); add(4, 0, -1, 0); if (c) add(2, 2, k.a[e], -1), add(5, 1, k.b[e], 1); E3 v = k.R * Expr(w[0]) + d[e]->V * Expr(w[1]) + k.W * Expr(w[3]) + (e ? k.Rp : k.Rq) * Expr(w[4]); if (c) { double u = 0; std::swap(u, w[1]); add(1, 1, 1, 0); v = v + d[e]->k * Expr(w[2]) + g * Expr(w[5]) - dQ[e] * Expr(w[1]); } s.push_back(v); } } } }

  // Bernstein coefficients in r at one place of edge i
  std::vector<E3> column(int i, double t) {
    const Expr s(t); const Node q = node(i, s); Expr x, y; place(i, s, x, y); const auto g = radial(x, y); std::vector<E3> b; Mat pw(deg + 1); for (int a = 0; a <= deg; a++) { std::vector<double> c(a + 1, 0.0); c[a] = 1; pw[a] = power_to_bernstein(c, dr); } for (int k = 0; k <= dr; k++) { std::vector<double> w; for (int a = 0; a <= deg; a++) w.push_back(pw[a][k]); b.push_back(k ? comb(w, g) : g[0]); }
    const int c = cont[i];
    E3 one(0, 0, 0); for (auto &v : g) one = one + v; std::vector<E3> R{q.C - one};
    if (many) { const Expr u = along_side(i, s), v = Expr(1.0) - u; const auto &d = ends[side_of[i]]; R.push_back(pull(q, slope(g, 1), u)); if (c) R.push_back(d[0].k * ease(u) + d[1].k * ease(v)); for (int h = 0; h <= c + 1; h++) { const auto w = power_to_bernstein(hermite(near0, c + 1, h), dr); for (int k = 1; k <= dr; k++) if (std::fabs(w[k]) > 1e-15) b[k] = b[k] + R[h] * Expr(w[k]); }
      const Expr lu = lift(u), lv = lift(v); for (int k = 3; k <= dr; k++) b[k] = b[k] + d[0].slope[k] * lu - d[1].slope[k] * lv; b[dr] = q.C; return b; }
    if (c >= 1) { const E3 Fr = slope(g, 1); R.push_back(q.s.n * (-dot(q.s.n, Fr))); if (c == 2) { const E3 D = Fr + R[1]; R.push_back(q.s.n * (q.s.II(D) - dot(q.s.n, slope(g, 2)))); } }
    for (int h = 0; h <= c; h++) { const auto w = power_to_bernstein(hermite(c, h), dr); for (int k = 1; k <= dr; k++) if (std::fabs(w[k]) > 1e-15) b[k] = b[k] + R[h] * Expr(w[k]); } b[dr] = q.C; return b; }

  void columns() {
    for (int i = 0; i < N; i++) { std::vector<double> br{0}; for (double s : breaks_of(i)) br.push_back(s); { const Side &d = side[side_of[i]]; for (int z = 1; z < d.ns; z++) { const double t = (d.L.c * z / d.ns - start[i].c) / arc[i].L; if (t > 0 && t < 1) br.push_back(t); } } br.push_back(1); std::sort(br.begin(), br.end()); std::vector<double> z{0}; for (double t : br) if (t - z.back() > 5e-4) z.push_back(t);      // the curves are twice differentiable at breaks: one much closer to another changes nothing
      if (z.size() > 1 && z.back() > 1 - 5e-4) z.back() = 1; else z.push_back(1);
      std::vector<std::vector<E3>> v; double last = 1e300; for (int n = 1;; n *= 2) { Scratch s(m); const Pieces p(halved(z, n), DT); v.clear(); for (double t : p.t) v.push_back(column(i, t)); double e = 0; { Scratch trial(m); for (size_t k = 0; k + 1 < p.b.size(); k++) for (double u : {0.05, 0.37, 0.8}) { const double t = p.b[k] + (p.b[k + 1] - p.b[k]) * u; const auto c = column(i, t); const auto w = p.row(t); for (int j : {dr, dr - 1, dr - 2, dr / 2}) { V3 y; for (size_t a = 0; a < w.size(); a++) y += val(v[a][j]) * w[a]; e = std::max(e, norm(y - val(c[j])) / size); } } }
          if (e < 1e-11 || n >= 16 || (e < 1e-9 && e > 0.2 * last)) { err_t = std::max(err_t, e); s.keep(); pc.push_back(p); break; } last = e; }
      val_.push_back(v); val_[i].front()[dr] = arc[i].A; val_[i].back()[dr] = arc[i].B; }
    share(); }
  // neighbours use the same control points along the line between them
  void share() { for (int i = 0; i < N; i++) { auto &a = val_[(i + N - 1) % N].back(), &b = val_[i].front(); for (int k = 1; k <= dr; k++) { if (norm(val(a[k]) - val(b[k])) > 1e-9 * size) b[k] = (a[k] + b[k]) * Expr(0.5); a[k] = b[k]; } } }
  std::map<int, std::vector<double>> breaks_; const std::vector<double> &breaks_of(int i) { auto it = breaks_.find(i); if (it == breaks_.end()) { std::vector<double> b(arc[i].breaks.begin(), arc[i].breaks.end()); if (cont[i]) for (double t : knots_of_neighbour(i)) b.push_back(t); it = breaks_.emplace(i, b).first; } return it->second; }
  std::vector<double> knots_of_neighbour(int i) {
    std::vector<double> r; const Surf<double> S = m.ev().surf(m.F[face[i]].surf); if (S.type != ST::Nurbs) return r; Scratch sc(m); const int M = 48; auto uv = [&](double t, const V2 *g) { return project(S, val(arc[i].at(Expr(t))), g); }; V2 a = uv(0, nullptr);
    for (int k = 1; k <= M; k++) { const V2 b = uv(double(k) / M, &a); for (int d = 0; d < 2; d++) for (double q : rough(d ? *S.kv : *S.ku, d ? S.pv : S.pu)) { auto h = [&](const V2 &w) { return (d ? w.v : w.u) - q; }; if (!(h(a) * h(b) <= 0) || std::fabs(h(a) - h(b)) < 1e-9) continue; double lo = double(k - 1) / M, hi = double(k) / M; V2 g = a; const double sg = h(a) == 0 ? -h(b) : h(a); for (int it = 0; it < 45; it++) { const double x = 0.5 * (lo + hi); g = uv(x, &g); (h(g) * sg > 0 ? lo : hi) = x; } if (lo > 1e-6 && lo < 1 - 1e-6) r.push_back(lo); } a = b; }
    return r; }

  Surf<Expr> patch(int i) const {                             // chart: u along the edge, v = r
    Surf<Expr> s; s.type = ST::Nurbs; s.pv = dr; s.nv = dr + 1; s.pu = DT; std::vector<double> kv(dr + 1, 0.0); kv.resize(2 * dr + 2, 1.0); s.kv = std::make_shared<std::vector<double>>(kv); s.ku = std::make_shared<std::vector<double>>(pc[i].K); s.nu = (int)pc[i].t.size(); s.cp.resize(s.nu * s.nv);
    for (int k = 0; k <= dr; k++) { std::vector<E3> y; for (auto &v : val_[i]) y.push_back(v[k]); if (k) y = pc[i](y); for (int j = 0; j < s.nu; j++) s.cp[j * s.nv + k] = y[j]; } return s; }
  template <class P> static void derivs(const Surf<P> &s, double r, double t, int o, Vec3<P> d[3][3]) { Vec3<P> e[3][3]; s.derivs(t, r, o, e); for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) d[k][l] = e[l][k]; }      // d[k][l]: k times by r, l times by t
  static Surf<double> number(const Surf<Expr> &s) { return s.map([](const auto &v) { return val(v); }); }

  // Inner points. A force on the surface without them bends F by dF with the smallest energy; with the terms H0, H1, H2 of dF taken off, position and derivatives
  // at the boundary stay as they are. One force per point, so that the surface passes through all. The place of a point is its foot on the
  // surface without it, which moves with the design.
  void points(const std::vector<E3> &P) {
    const int q = deg, n = nb, np = (int)P.size(); const auto &e = ij; int top = 0; for (int c : cont) top = std::max(top, c); if (np > 20) throw std::invalid_argument("fill: at most 20 inner points are possible"); std::vector<Surf<double>> S; for (int i = 0; i < N; i++) S.push_back(number(patch(i)));
    Mat psi; for (int s = 0; s <= q; s++) { std::vector<double> c(std::max(s + 1, 6), 0.0); c[s] = 1; double f = 1; for (int h = 0; h <= top; h++) { const auto &t = hermite(top, h); for (size_t k = 0; k < t.size(); k++) c[k] -= f * t[k]; f *= s - h; } psi.push_back(c); }      // what r^s becomes
    std::vector<std::vector<Expr>> B; std::vector<E3> gap; for (int k = 0; k < np; k++) { const V3 X = val(P[k]); double best = 1e300; int f = 0; V2 at; for (int i = 0; i < N; i++) { const V2 c = project(S[i], X); const double d = norm(S[i].eval<double>(c.u, c.v) - X); if (d < best) best = d, f = i, at = c; }
      std::swap(at.u, at.v); const bool centre = at.u < 1e-4; Surf<Expr> E; V3 d[3][3]; E3 A[3][3]; Expr xy[2]; std::vector<Expr> bump(q + 1, Expr(1.0));
      if (centre) for (int a = 0; a <= 2; a++) for (int b = 0; a + b <= 2; b++) { A[a][b] = value(0, 0, a, b); d[a][b] = val(A[a][b]); }      // the surface is F there up to r^3: by x and y
      else { E = patch(f); derivs(S[f], at.u, at.v, 2, d); derivs(E, at.u, at.v, 1, A); }
      auto bad = [&](const char *t) { throw std::invalid_argument("fill: inner point " + std::to_string(k) + " at " + where(X) + t); }; if (at.u > 0.97 || (!centre && std::fabs(dot(unit(d[1][0]), d[0][0] - X)) > 1e-6 * size)) bad(" does not lie above the inside of the patch");
      const E3 g = A[0][0] - P[k]; const V3 r0 = val(g); const double h00 = dot(d[1][0], d[1][0]) + dot(r0, d[2][0]), h01 = dot(d[1][0], d[0][1]) + dot(r0, d[1][1]), h11 = dot(d[0][1], d[0][1]) + dot(r0, d[0][2]), D = h00 * h11 - h01 * h01; if (!(D > 1e-6 * dot(d[1][0], d[1][0]) * dot(d[0][1], d[0][1]))) bad(" is too far from the patch without it");
      const Expr g0 = dot(g, A[1][0]), g1 = dot(g, A[0][1]), a0 = (g1 * Expr(h01) - g0 * Expr(h11)) / Expr(D), a1 = (g0 * Expr(h01) - g1 * Expr(h00)) / Expr(D);      // way to the foot: zero now, or tiny at the centre
      if (centre) xy[0] = a0, xy[1] = a1; else { const Expr r = Expr(at.u) + a0; place(f, Expr(at.v) + a1, xy[0], xy[1]); for (int s = 0; s <= q; s++) { Expr v(0.0); for (int k = (int)psi[s].size() - 1; k >= 0; k--) v = v * r + Expr(psi[s][k]); bump[s] = v; } }
      std::vector<Expr> px{Expr(1.0)}, py{Expr(1.0)}, b; for (int z = 0; z < q; z++) px.push_back(px.back() * xy[0]), py.push_back(py.back() * xy[1]); for (auto &z : e) b.push_back(bump[z.first + z.second] * px[z.first] * py[z.second]); B.push_back(b);
      gap.push_back(-(g + A[1][0] * a0 + A[0][1] * a1 + lit(d[2][0]) * (a0 * a0 * Expr(0.5)) + lit(d[1][1]) * (a0 * a1) + lit(d[0][2]) * (a1 * a1 * Expr(0.5)))); }
    std::vector<std::vector<Expr>> Y(np), Q(np, std::vector<Expr>(np)); for (int k = 0; k < np; k++) for (int s = 0; s < n; s++) { Expr v(0.0); for (int t = 0; t < n; t++) v = v + B[k][t] * Expr(flex[s][t]); Y[k].push_back(v); } for (int a = 0; a < np; a++) for (int b = 0; b < np; b++) { Expr v(0.0); for (int s = 0; s < n; s++) v = v + B[a][s] * Y[b][s]; Q[a][b] = v; }
    double big = 0; for (int a = 0; a < np; a++) big = std::max(big, Q[a][a].c); for (int c = 0; c < np; c++) { if (!(Q[c][c].c > 1e-9 * big)) throw std::invalid_argument("fill: inner point " + std::to_string(c) + " is too close to another one"); for (int r = c + 1; r < np; r++) { const Expr f = Q[r][c] / Q[c][c]; for (int k = c + 1; k < np; k++) Q[r][k] = Q[r][k] - f * Q[c][k]; gap[r] = gap[r] - gap[c] * f; } }
    for (int c = np - 1; c >= 0; c--) { for (int k = c + 1; k < np; k++) gap[c] = gap[c] - gap[k] * Q[c][k]; gap[c] = gap[c] / Q[c][c]; }
    std::vector<E3> co; for (int s = 0; s < n; s++) { E3 v(0, 0, 0); for (int k = 0; k < np; k++) v = v + gap[k] * Y[k][s]; co.push_back(v); }
    Mat H; for (int s = 0; s <= q; s++) H.push_back(power_to_bernstein(psi[s], dr));
    const E3 mid = val_[0][0][0] + co[0]; for (int i = 0; i < N; i++) for (size_t j = 0; j < pc[i].t.size(); j++) { Expr x, y; place(i, Expr(pc[i].t[j]), x, y); const auto z = by_degree(x, y, e, co, q);
        val_[i][j][0] = mid; for (int k = 1; k < dr - top; k++) { std::vector<double> w; for (int s = 0; s <= q; s++) w.push_back(H[s][k]); val_[i][j][k] = val_[i][j][k] + comb(w, z); } }
    share(); }

  // turns to the inside, folds
  void corners() {
    V3 area; V3 O = val(arc[0].A); for (int i = 0; i < N; i++) { V3 p = O - O; for (int k = 0; k <= 16; k++) { Scratch s(m); const V3 x = val(arc[i].at(k == 0 ? Expr(0.0) : k == 16 ? Expr(1.0) : Expr(k / 16.0))) - O; if (k) area += cross(p, x); p = x; } }
    for (int j = 0; j < N; j++) { if (!kink[j]) continue; const int h = (j + N - 1) % N; V3 up = area; Scratch s(m); if (cont[j]) { const Node q = node(j, Expr(0.0)); up = cross(val(conormal(q)), val(q.T)); } const V3 a = val(T1[h]), b = val(T0[j]); const double sn = dot(cross(a, b), unit(up)); if (sn < 1e-6) throw std::invalid_argument("fill: the boundary turns inwards at " + where(val(arc[j].A)) + " (a corner of more than 180 degrees); divide the hole there"); } }

  Body build(const std::vector<int> &edges, const std::vector<int> &support, int continuity, const std::vector<E3> &P) {
    inner = !P.empty(); read(edges, support, continuity); corners(); domain(); basis_of_f(); if (many && inner) throw std::invalid_argument("fill: inner points are possible for at most " + std::string(cont[0] ? "10" : "11") + " corners; the boundary has " + std::to_string(side.size())); solve_f(); columns(); if (!P.empty()) points(P);
    std::vector<Surf<Expr>> S; for (int i = 0; i < N; i++) S.push_back(patch(i)); report(S, P);
    const E3 mid = val_[0][0][0]; const int c = m.add_vertex(mid); std::vector<int> sp; std::vector<double> ku(dr + 1, 0.0); ku.resize(2 * dr + 2, 1.0); for (int i = 0; i < N; i++) { auto cp = val_[i].front(); cp[0] = mid; const Edge &e = m.E[he[i].e]; sp.push_back(m.add_edge(nc_curve(m, dr, ku, cp), c, he[i].rev ? e.v1 : e.v0, 0, 1)); }
    Body b; for (int i = 0; i < N; i++) b.faces.push_back(m.add_face(m.add_surf(S[i]), {{{sp[i], false}, he[i], {sp[(i + 1) % N], true}}}, {"fill"})); return b; }

  void report(const std::vector<Surf<Expr>> &SE, const std::vector<E3> &P) {
    std::vector<Surf<double>> S; for (auto &s : SE) S.push_back(number(s)); auto normal = [&](const V3 d[3][3]) { return unit(cross(d[1][0], d[0][1])); }; auto bend = [&](const V3 d[3][3], const V3 &D) { const V3 &a = d[1][0], &b = d[0][1]; const double E = dot(a, a), F = dot(a, b), G = dot(b, b), k = E * G - F * F, x = (dot(D, a) * G - dot(D, b) * F) / k, y = (dot(D, b) * E - dot(D, a) * F) / k; const V3 n = normal(d); return dot(n, d[2][0]) * x * x + 2 * dot(n, d[1][1]) * x * y + dot(n, d[0][2]) * y * y; };
    auto angle = [](const V3 &a, const V3 &b) { return std::asin(std::min(1.0, norm(cross(a, b)))); };
    for (int i = 0; i < N; i++) { for (int k = 0; k <= 40; k++) { const double t = (k + 0.5) / 41, r = std::max(1e-3, k / 40.0); const V3 X = m.epoint(he[i].e, t), dir = unit(m.etangent(he[i].e, t)); V2 c = project(S[i], X); V3 d[3][3]; derivs(S[i], 1, c.u, 2, d); rep.position = std::max(rep.position, norm(d[0][0] - X));
        if (cont[i]) { const auto &Q = m.ev().surf(m.F[face[i]].surf); const V2 q = project(Q, X); const V3 n = Q.normal(q.u, q.v), n1 = normal(d); rep.angle = std::max(rep.angle, angle(n, n1)); if (cont[i] == 2) { Scratch s(m); const SurfAt A = surface_at(m, m.F[face[i]].surf, lit(X), nullptr, true); const V3 D = unit(cross(n1, dir)); rep.curvature = std::max(rep.curvature, std::fabs(A.II(lit(D)).c * (dot(val(A.n), n1) > 0 ? 1 : -1) - bend(d, D))); } }
        const int h = (i + N - 1) % N; V3 a[3][3], b[3][3]; derivs(S[h], r, 1, 2, a); derivs(S[i], r, 0, 2, b); const V3 n1 = normal(a), n2 = normal(b), D = unit(cross(n1, unit(b[1][0]))); if (k < 40 || !kink[i]) { rep.inner_angle = std::max(rep.inner_angle, angle(n1, n2)); rep.inner_curvature = std::max(rep.inner_curvature, std::fabs(bend(a, D) - bend(b, D) * (dot(n1, n2) > 0 ? 1 : -1))); } }
      // the normal must not flip between neighbouring places
      std::vector<V3> last; for (int a = 1; a <= 12; a++) { std::vector<V3> now; for (int b = 0; b <= 12; b++) { V3 d[3][3]; derivs(S[i], a == 12 ? 1 : a / 12.0, b / 12.0, 1, d); const V3 n = cross(d[1][0], d[0][1]); const double l = norm(n); if (!(l > 1e-7 * norm(d[1][0]) * norm(d[0][1])) || (b && dot(n, now.back()) <= 0) || (a > 1 && dot(n, last[b]) <= 0)) throw std::invalid_argument("fill: the patch folds near " + where(d[0][0]) + "; the boundary is too uneven for one patch, or its neighbours point the wrong way"); now.push_back(n * (1 / l)); } last = now; } }
    for (auto &p : P) { double d = 1e300; for (auto &s : S) { const V2 c = project(s, val(p)); d = std::min(d, norm(s.eval<double>(c.u, c.v) - val(p))); } rep.points = std::max(rep.points, d); } }
};
}  // namespace

Body mk_fill(Model &m, const std::vector<int> &edges, const std::vector<int> &support, int continuity, const std::vector<E3> &points, FillReport &r) {
  if (continuity < 0 || continuity > 2) throw std::invalid_argument("fill: the continuity must be 0 (position), 1 (tangent) or 2 (curvature)"); Filler f{m}; std::string why;
  try { Body b = f.build(edges, support, continuity, points); r = f.rep; return b; } catch (const std::invalid_argument &e) { why = e.what(); if (f.many || f.side.size() < 4 || f.top() == 2 || !points.empty() || why.find("the patch folds") == std::string::npos) throw; }
  // F that has to follow uneven corners exactly swings: a calmer one can do without folds
  Filler g{m}; g.loose = true; try { Body b = g.build(edges, support, continuity, points); r = g.rep; return b; } catch (const std::exception &) { throw std::invalid_argument(why); } }
}  // namespace sc
