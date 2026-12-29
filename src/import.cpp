// Boundary representations from other programs (STEP, IGES): curves, surfaces, vertices, edges and faces given by loops of edges.
// structCAD needs edges with two different ends and faces that are simply laid out in one chart. Faces that go around a cylinder, cone,
// torus or closed spline surface, contain its pole or have a crease inside are therefore cut along lines of constant u or v.
#include <algorithm>
#include <map>
#include <set>
#include "import.hpp"
namespace sc {
namespace {
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("import: " + s); }
const double INF = 1e300;
double at(const V2 &p, int d) { return d ? p.v : p.u; }
V2 mk2(int d, double x, double w) { return d ? V2{w, x} : V2{x, w}; }     // x along direction d, w along the other

struct Piece { int c; double t0, t1; int v0, v1; };        // part of a curve; t1 < t0: against the curve
struct Half { int e; bool fw; };
struct FaceIn { int s; std::vector<std::vector<Half>> loops; int id; bool cutv = false; };      // loops keep the face on the left in the chart

// ------------------------------------------------------------------------------------------------ splines
// inserts the knot x until its multiplicity is p, on rows of homogeneous points
void insert_knot(std::vector<double> &K, int p, std::vector<std::vector<std::array<double, 4>>> &P, double x) {
  int m = 0; for (double k : K) if (k == x) m++;
  for (; m < p; m++) {
    const int n = (int)P.size(), s = int(std::upper_bound(K.begin(), K.end(), x) - K.begin()) - 1; std::vector<std::vector<std::array<double, 4>>> Q(n + 1);
    for (int i = 0; i <= n; i++) { if (i <= s - p) { Q[i] = P[i]; continue; } if (i > s - m) { Q[i] = P[i - 1]; continue; } const double a = (x - K[i]) / (K[i + p] - K[i]); Q[i] = P[i]; for (size_t j = 0; j < Q[i].size(); j++) for (int k = 0; k < 4; k++) Q[i][j][k] = a * P[i][j][k] + (1 - a) * P[i - 1][j][k]; }
    K.insert(K.begin() + s + 1, x); P.swap(Q); } }
// the part of a spline between two parameters
void cut_rows(std::vector<double> &K, int p, std::vector<std::vector<std::array<double, 4>>> &P, double a, double b) {
  if (a > K[p]) insert_knot(K, p, P, a);
  if (b < K[P.size()]) insert_knot(K, p, P, b);
  std::vector<double> k(p + 1, a); std::vector<std::vector<std::array<double, 4>>> Q; const int first = int(std::upper_bound(K.begin(), K.end() - p - 1, a) - K.begin()) - 1 - p;      // span that starts at a
  int last = (int)P.size() - 1; if (b < K[P.size()]) last = int(std::lower_bound(K.begin(), K.end(), b) - K.begin()) - 1;
  for (int i = first; i <= last; i++) Q.push_back(P[i]);
  for (double x : K) if (x > a && x < b) k.push_back(x);
  for (int i = 0; i <= p; i++) k.push_back(b);
  if (k.size() != Q.size() + p + 1) fail("internal: part of a spline"); K = k; P = Q; }
Surf<double> clip(const Surf<double> &s, int d, double a, double b) {
  { const auto &K = d ? *s.kv : *s.ku; const double e = 1e-9 * (K.back() - K[0]); for (double *x : {&a, &b}) for (double k : K) if (std::fabs(*x - k) < e) *x = k; }      // no sliver of a span next to a knot
  Surf<double> r = s; const int nu = s.nu, nv = s.nv; std::vector<std::vector<std::array<double, 4>>> P(d ? nv : nu, std::vector<std::array<double, 4>>(d ? nu : nv)); bool rat = !s.w.empty();
  for (int i = 0; i < nu; i++) for (int j = 0; j < nv; j++) { const double w = rat ? s.w[i * nv + j] : 1; const V3 q = s.cp[i * nv + j] * w; (d ? P[j][i] : P[i][j]) = {q.x, q.y, q.z, w}; }
  std::vector<double> K = d ? *s.kv : *s.ku; cut_rows(K, d ? s.pv : s.pu, P, a, b); (d ? r.nv : r.nu) = (int)P.size(); (d ? r.kv : r.ku) = std::make_shared<std::vector<double>>(K); r.cp.assign(r.nu * r.nv, V3()); if (rat) r.w.assign(r.nu * r.nv, 1);
  for (int i = 0; i < r.nu; i++) for (int j = 0; j < r.nv; j++) { const auto &q = d ? P[j][i] : P[i][j]; r.cp[i * r.nv + j] = V3(q[0], q[1], q[2]) * (1 / q[3]); if (rat) r.w[i * r.nv + j] = q[3]; }
  r.grid.reset(); r.bez.reset(); (d ? r.v0 : r.u0) = a; (d ? r.v1 : r.u1) = b; return r; }

// ------------------------------------------------------------------------------------------------ charts
struct Chart {                                              // chart of a surface with its periods and poles
  Surf<double> S; double P[2] = {0, 0}, lo[2] = {-INF, -INF}, hi[2] = {INF, INF}; bool pole[2][2] = {{false, false}, {false, false}}; V3 at_pole[2][2]; double scale[2] = {1, 1};      // pole[d][k]: the line of constant coordinate 1 - d at its lower/upper end is a point
  std::vector<double> crease[2]; int id = -1;              // id: number of the surface
  Chart(const Surf<double> &s, double tol) : S(s) {
    if (s.type == ST::Cone) { P[0] = 2 * PI; scale[0] = std::max(std::fabs(s.a), tol); if (s.b != 0) { const int k = s.b > 0 ? 0 : 1; const double v = -s.a / s.b; (k ? hi : lo)[1] = v; pole[0][k] = true; at_pole[0][k] = s.o + s.ez * v; } }
    if (s.type == ST::Torus) { P[0] = P[1] = 2 * PI; scale[0] = s.a; scale[1] = s.b; }
    if (s.type != ST::Nurbs) return;
    const auto &U = *s.ku, &W = *s.kv; lo[0] = U[s.pu]; hi[0] = U[s.nu]; lo[1] = W[s.pv]; hi[1] = W[s.nv];
    for (int d = 0; d < 2; d++) { double gap = 0, len = 0; double run[2] = {0, 0}; V3 first[2], q0[2]; const int n = 4 * (d ? s.nu : s.nv) + 9;
      for (int i = 0; i <= n; i++) { const double w = lo[1 - d] + (hi[1 - d] - lo[1 - d]) * i / n; V3 a = X(mk2(d, lo[d], w)), b = X(mk2(d, hi[d], w)); gap = std::max(gap, norm(a - b)); V3 c = X(mk2(d, lo[d] + 0.37 * (hi[d] - lo[d]), w)); len = std::max({len, norm(c - a), norm(c - b)}); const V3 e[2] = {a, b}; for (int k = 0; k < 2; k++) { if (i == 0) first[k] = e[k]; run[k] = std::max(run[k], norm(e[k] - first[k])); } (void)q0; }
      if (gap < tol && len > 10 * tol) P[d] = hi[d] - lo[d];
      for (int k = 0; k < 2; k++) if (run[k] < tol) pole[1 - d][k] = true, at_pole[1 - d][k] = first[k];
      scale[d] = std::max(len, tol) / (hi[d] - lo[d]); }
    // creases: knots of full multiplicity where the normal jumps
    for (int d = 0; d < 2; d++) { const auto &K = d ? W : U; const int p = d ? s.pv : s.pu, n = d ? s.nv : s.nu; for (int i = p + 1; i < n;) { int j = i; while (j < n && K[j] == K[i]) j++; if (j - i >= p) { double mx = 0; const double h = 1e-7 * (hi[d] - lo[d]); for (int k = 1; k < 6; k++) { const double w = lo[1 - d] + (hi[1 - d] - lo[1 - d]) * (k / 6.1); const V2 a = mk2(d, K[i] - h, w), b = mk2(d, K[i] + h, w); mx = std::max(mx, norm(cross(S.normal(a.u, a.v), S.normal(b.u, b.v)))); } if (mx > 1e-4) crease[d].push_back(K[i]); } i = j; } } }
  V3 X(const V2 &c) const { return S.eval<double>(c.u, c.v); }
  bool is_pole(const V3 &x, double tol) const { for (auto &a : {0, 1}) for (int k = 0; k < 2; k++) if (pole[a][k] && norm(x - at_pole[a][k]) < tol) return true; return false; }
  V2 uv(const V3 &x, const V2 *g) const {
    V2 q; if (g) { q = *g; if (S.type == ST::Nurbs) for (int d = 0; d < 2; d++) { double &z = d ? q.v : q.u; if (P[d] > 0) z -= P[d] * std::floor((z - lo[d]) / P[d]); z = std::min(hi[d], std::max(lo[d], z)); } }
    V2 c = project(S, x, g ? &q : nullptr); if (g) for (int d = 0; d < 2; d++) if (P[d] > 0) { double &z = d ? c.v : c.u; z -= P[d] * std::round((z - at(*g, d)) / P[d]); }
    return c; }
  Curve<double> offset_line(int d, double c) const {        // the line on an offset surface is no spline: cubic pieces through exact points and tangents
    struct N { double t; V3 x, s; }; auto node = [&](double t) { N r{t, {}, {}}; V3 a, b; const V2 q = mk2(d, c, t); S.d1(q.u, q.v, r.x, a, b); r.s = d ? a : b; return r; };
    const auto &K = d ? *S.ku : *S.kv; const int p = d ? S.pu : S.pv, m = d ? S.nu : S.nv; double size = 0; for (auto &x : S.cp) size = std::max(size, norm(x - S.cp[0])); std::vector<N> R{node(K[p])};
    std::function<void(const N &, const N &, int)> add = [&](const N &a, const N &b, int depth) { const double h = b.t - a.t; const N z = node(0.5 * (a.t + b.t)); if (depth > 1 && (depth > 11 || norm(z.x - ((a.x + b.x) * 0.5 + (a.s - b.s) * (h / 8))) < 1e-12 * size)) { R.push_back(b); return; } add(a, z, depth + 1); add(z, b, depth + 1); };
    for (int i = p; i < m; i++) if (K[i + 1] > K[i]) add(N(R.back()), node(K[i + 1]), 0);
    Curve<double> r; r.type = CT::Nurbs; r.p = 3; std::vector<double> k(4, R[0].t); r.cp.push_back(R[0].x);
    for (size_t i = 0; i + 1 < R.size(); i++) { const double h = (R[i + 1].t - R[i].t) / 3; r.cp.push_back(R[i].x + R[i].s * h); r.cp.push_back(R[i + 1].x - R[i + 1].s * h); if (i + 2 < R.size()) k.insert(k.end(), 2, R[i + 1].t); }
    r.cp.push_back(R.back().x); k.insert(k.end(), 4, R.back().t); r.k = std::make_shared<std::vector<double>>(k); r.t0 = R[0].t; r.t1 = R.back().t; return r; }
  Curve<double> iso(int d, double c) const {                // line of constant coordinate d; its parameter is the other coordinate
    Curve<double> r; if (S.type == ST::Cone) { r.type = CT::Line; r.o = X({c, 0}); r.ex = X({c, 1}) - r.o; return r; }
    if (S.type == ST::Torus) { r.type = CT::Ellipse; if (d == 0) { V3 e = S.ex * std::cos(c) + S.ey * std::sin(c); r.o = S.o + e * S.a; r.ex = e; r.ey = S.ez; r.a = r.b = S.b; } else { r.o = S.o + S.ez * (S.b * std::sin(c)); r.ex = S.ex; r.ey = S.ey; r.a = r.b = S.a + S.b * std::cos(c); } return r; }
    if (S.type != ST::Nurbs) fail("internal: line of a chart");
    if (S.hasoff) return offset_line(d, c);
    const auto &K = d ? *S.kv : *S.ku; const int p = d ? S.pv : S.pu, n = d ? S.nv : S.nu, m = d ? S.nu : S.nv, sp = find_span(K, p, n, c); double N[16]; basis(K, p, sp, c, N); r.type = CT::Nurbs; r.p = d ? S.pu : S.pv; r.k = d ? S.ku : S.kv; const bool rat = !S.w.empty();
    for (int j = 0; j < m; j++) { V3 q; double w = 0; for (int i = 0; i <= p; i++) { const int k = sp - p + i, id = d ? j * S.nv + k : k * S.nv + j; const double z = N[i] * (rat ? S.w[id] : 1); q += S.cp[id] * z; w += z; } r.cp.push_back(q * (1 / w)); if (rat) r.w.push_back(w); }
    r.t0 = (*r.k)[r.p]; r.t1 = (*r.k)[m]; return r; }
};

double cross_(const V2 &a, const V2 &b) { return a.u * b.v - a.v * b.u; }
double area(const std::vector<V2> &p) { double a = 0; for (size_t i = 1; i + 1 < p.size(); i++) a += cross_(p[i] - p[0], p[i + 1] - p[0]); return a / 2; }
bool in_polygon(const std::vector<V2> &p, const V2 &q) { bool in = false; for (size_t i = 0; i < p.size(); i++) { const V2 &a = p[i], &b = p[(i + 1) % p.size()]; if ((a.v > q.v) != (b.v > q.v) && q.u < a.u + (b.u - a.u) * (q.v - a.v) / (b.v - a.v)) in = !in; } return in; }

struct Importer {
  Model &m; std::vector<Curve<double>> C; std::vector<Surf<double>> S; std::vector<V3> V; std::vector<Piece> E; std::vector<FaceIn> F; double tol;
  std::vector<std::unique_ptr<Chart>> ch;
  Importer(Model &m_, double t) : m(m_), tol(t) {}
  const Chart &chart(int s) { if (ch.size() < S.size()) ch.resize(S.size()); if (!ch[s]) ch[s].reset(new Chart(S[s], tol)), ch[s]->id = s; return *ch[s]; }
  V3 X(const Piece &p, double f) const { return C[p.c].eval<double>(p.t0 + (p.t1 - p.t0) * f); }
  int from(const Half &h) const { return h.fw ? E[h.e].v0 : E[h.e].v1; }
  int to(const Half &h) const { return h.fw ? E[h.e].v1 : E[h.e].v0; }

  // -------------------------------------------------------------------------------------------- edges
  // parameters of the ends; edges that pass the seam of a closed spline, that are closed or have a corner become several pieces
  std::vector<std::vector<Half>> parts;
  int vertex(const V3 &x) { V.push_back(x); return (int)V.size() - 1; }
  // An edge no longer than the distance within which a vertex counts as on a line: its ends become one vertex. Programs write such edges between seams of two faces that were meant to be the same.
  std::vector<char> shorten(std::vector<EdgeIn> &in) {
    std::vector<char> gone(in.size(), 0); std::vector<int> one(V.size()); for (size_t i = 0; i < one.size(); i++) one[i] = (int)i; auto root = [&](int v) { while (one[v] != v) v = one[v]; return v; }; bool any = false;
    for (size_t i = 0; i < in.size(); i++) { const EdgeIn &e = in[i]; if (e.v0 == e.v1 || !(norm(V[e.v0] - V[e.v1]) <= 10 * tol)) continue; const Curve<double> &c = C[e.curve]; const double s = e.same ? 1 : -1, t0 = project(c, V[e.v0]); double w = (project(c, V[e.v1]) - t0) * s; if (c.type == CT::Ellipse) w -= 2 * PI * std::floor(w / (2 * PI)); if (!(w > 0)) continue;
      bool is = true; for (double f : {0.25, 0.5, 0.75}) is = is && norm(c.eval<double>(t0 + s * w * f) - V[e.v0]) <= 20 * tol; if (is && norm(V[root(e.v0)] - V[root(e.v1)]) <= 10 * tol) gone[i] = 1, any = true, one[root(e.v1)] = root(e.v0); }
    if (any) for (auto &e : in) e.v0 = root(e.v0), e.v1 = root(e.v1); return gone; }
  void edges(std::vector<EdgeIn> in) {
    const std::vector<char> gone = shorten(in); for (size_t ie = 0; ie < in.size(); ie++) { const EdgeIn &e = in[ie]; if (gone[ie]) { parts.push_back({}); continue; }
      const Curve<double> &c = C[e.curve]; std::vector<double> t; const V3 a = V[e.v0], b = V[e.v1]; const bool closed = e.v0 == e.v1; const double s = e.same ? 1 : -1;
      if (c.type == CT::Line) t = {project(c, a), project(c, b)};
      else if (c.type == CT::Ellipse) { double t0 = project(c, a), t1 = project(c, b); while ((t1 - t0) * s <= (closed ? 1e-9 : 0)) t1 += s * 2 * PI; while ((t1 - t0) * s > 2 * PI + 1e-9) t1 -= s * 2 * PI; t = {t0, t1}; if (!closed && norm(a - b) > 0 && std::fabs(t1 - t0) > 2 * PI - 1e-12) t[1] = t0; }
      else { const double lo = (*c.k)[c.p], hi = (*c.k)[c.cp.size()], h = 1e-9 * (hi - lo); const bool ring = norm(c.eval<double>(lo) - c.eval<double>(hi)) < tol; double t0 = project(c, a), t1 = project(c, b);
        auto isend = [&](double x) { return ring && (norm(c.eval<double>(x) - c.eval<double>(lo)) < 0.1 * tol || x < lo + h || x > hi - h) && (x < lo + 0.05 * (hi - lo) || x > hi - 0.05 * (hi - lo)); };
        if (isend(t0)) t0 = e.same ? lo : hi;
        if (isend(t1)) t1 = e.same ? hi : lo;
        if ((t1 - t0) * s > h) t = {t0, t1}; else if (ring) t = {t0, e.same ? hi : lo, e.same ? lo : hi, t1}; else if (closed) t = {t0, t0}; else t = {t0, t1};      // a curve given against its sense: the vertices decide
        std::vector<double> q; for (size_t i = 0; i + 1 < t.size(); i += 2) { std::vector<double> br{t[i]}; std::vector<double> in; const auto &K = *c.k; for (size_t k = c.p + 1; k < c.cp.size();) { size_t j = k; while (j < c.cp.size() && K[j] == K[k]) j++; if ((int)(j - k) >= c.p && (K[k] - t[i]) * (K[k] - t[i + 1]) < 0) { V3 x = c.d1(K[k] - h), y = c.d1(K[k] + h); if (norm(cross(x, y)) > 1e-4 * norm(x) * norm(y) || dot(x, y) < 0) in.push_back(K[k]); } k = j; } if (t[i + 1] < t[i]) std::reverse(in.begin(), in.end()); for (double x : in) br.push_back(x), br.push_back(x); br.push_back(t[i + 1]); q.insert(q.end(), br.begin(), br.end()); } t = q; }
      double len = 0; for (size_t i = 0; i + 1 < t.size(); i += 2) { V3 p = c.eval<double>(t[i]); for (int k = 1; k <= 16; k++) { V3 q = c.eval<double>(t[i] + (t[i + 1] - t[i]) * k / 16); len += norm(q - p); p = q; } }
      std::vector<Half> r; if (closed && len < tol) { parts.push_back(r); continue; }      // a pole written as an edge
      if (closed && t.size() == 2) { const double x = 0.5 * (t[0] + t[1]); t = {t[0], x, x, t[1]}; }
      int v = e.v0; for (size_t i = 0; i + 1 < t.size(); i += 2) { const int w = i + 2 == t.size() ? e.v1 : vertex(c.eval<double>(t[i + 1])); E.push_back({e.curve, t[i], t[i + 1], v, w}); r.push_back({(int)E.size() - 1, true}); v = w; }
      parts.push_back(r); } }
  std::vector<Half> expand(const std::vector<Half> &l, const std::vector<std::vector<Half>> &p) const { std::vector<Half> r; for (auto &h : l) { const auto &q = p[h.e]; if (h.fw) r.insert(r.end(), q.begin(), q.end()); else for (size_t i = q.size(); i-- > 0;) r.push_back({q[i].e, !q[i].fw}); } return r; }

  // chart polyline of a half-edge, unwrapped; a pole takes the coordinate of its neighbour
  mutable std::map<std::tuple<int, int, bool>, std::vector<V2>> known;      // by surface, edge and direction: the same ones are needed for the sense of the outline, the cuts and the window
  std::vector<V2> line(const Chart &c, const Half &h, const V2 *guess) const {
    auto it = known.find(std::make_tuple(c.id, h.e, h.fw)); if (it == known.end()) it = known.emplace(std::make_tuple(c.id, h.e, h.fw), sampled(c, h)).first; std::vector<V2> r = it->second;
    if (guess) { V2 sh{0, 0}; for (int d = 0; d < 2; d++) if (c.P[d] > 0) (d ? sh.v : sh.u) = -c.P[d] * std::round((at(r[0], d) - at(*guess, d)) / c.P[d]); for (auto &q : r) q = q + sh; }
    return r; }
  std::vector<V2> sampled(const Chart &c, const Half &h) const {
    const Piece &p = E[h.e]; const auto &k = C[p.c]; int n = 8; if (k.type == CT::Ellipse) n = std::max(8, (int)std::ceil(std::fabs(p.t1 - p.t0) / 0.15)); if (k.type == CT::Nurbs) n = std::min(200, 8 + 3 * (int)k.cp.size());
    std::vector<V2> r(n + 1); std::vector<char> ok(n + 1, 1); const int mid = n / 2; auto P = [&](int i) { return X(p, h.fw ? double(i) / n : 1 - double(i) / n); };
    auto one = [&](int i, const V2 *z) { const V3 x = P(i); if (c.is_pole(x, 10 * tol)) { ok[i] = 0; r[i] = c.uv(x, z); return; } r[i] = c.uv(x, z); };
    one(mid, nullptr); for (int i = mid + 1; i <= n; i++) one(i, &r[i - 1]); for (int i = mid - 1; i >= 0; i--) one(i, &r[i + 1]);
    for (int i : {0, n}) if (!ok[i]) { const V2 &q = r[i ? n - 1 : 1]; for (int d = 0; d < 2; d++) for (int s = 0; s < 2; s++) if (c.pole[d][s] && norm(P(i) - c.at_pole[d][s]) < 10 * tol) (d ? r[i].v : r[i].u) = at(q, d); }
    return r; }
  // polylines of a loop, continuous; the start is an edge away from the seam of a spline
  std::vector<std::vector<V2>> lines(const Chart &c, const std::vector<Half> &l) const {
    const int n = (int)l.size(); std::vector<std::vector<V2>> r(n); int s = 0; if (c.S.type == ST::Cone) for (int i = 0; i < n; i++) if (c.is_pole(V[from(l[i])], 10 * tol)) s = i;      // the jump at a tip comes last
    if (c.S.type == ST::Nurbs && (c.P[0] > 0 || c.P[1] > 0)) { double best = -1; for (int i = 0; i < n; i++) { auto q = line(c, l[i], nullptr); const V2 &x = q[q.size() / 2]; double z = INF; for (int d = 0; d < 2; d++) if (c.P[d] > 0) z = std::min({z, (at(x, d) - c.lo[d]) / c.P[d], (c.hi[d] - at(x, d)) / c.P[d]}); if (z > best) best = z, s = i; } }
    for (int k = 0; k < n; k++) { const int i = (s + k) % n; if (k == 0) r[i] = line(c, l[i], nullptr); else { const auto &q = r[(i + n - 1) % n]; const bool pole = c.is_pole(V[from(l[i])], 10 * tol); V2 g = q.back(); r[i] = line(c, l[i], pole ? nullptr : &g); if (pole) { auto z = line(c, l[i], nullptr); V2 sh{0, 0}; for (int d = 0; d < 2; d++) if (c.P[d] > 0) (d ? sh.v : sh.u) = -c.P[d] * std::round((at(z[z.size() / 2], d) - at(g, d)) / c.P[d]); for (auto &x : z) x = x + sh; r[i] = z; } } }
    return r; }

  // -------------------------------------------------------------------------------------------- cutting faces along chart lines
  struct Cut { std::vector<double> c; bool wrap = false; std::set<std::pair<int, int>> made; };      // made: vertices put on a line; edges that miss a face with a kink have them elsewhere in the chart
  double onl(const Chart &c, int d, double x, double y) const { double z = x - y; if (c.P[d] > 0) z -= c.P[d] * std::round(z / c.P[d]); return std::fabs(z) * c.scale[d]; }
  // lines at which the face has to be cut in direction d
  Cut plan(const FaceIn &f, int d) {
    Cut r; const Chart &c = chart(f.s); r.c = c.crease[d]; const double P = c.P[d]; double lo = INF, hi = -INF; std::vector<double> seam, vs; bool need = f.loops.empty(); double A = 0; bool wind_other = false; std::map<int, int> twice; for (auto &l : f.loops) for (auto &h : l) twice[h.e]++;
    if (P > 0) { for (auto &l : f.loops) { auto q = lines(c, l); double w = at(q.back().back(), d) - at(q[0][0], d); std::vector<V2> all; double turn = 0, other = 0; for (size_t i = 0; i < q.size(); i++) { const auto &a = q[i]; turn += at(a.back(), d) - at(a[0], d); other += at(a.back(), 1 - d) - at(a[0], 1 - d); for (auto &x : a) lo = std::min(lo, at(x, d)), hi = std::max(hi, at(x, d)); all.insert(all.end(), a.begin(), a.end() - 1); vs.push_back(at(a[0], d)); if (twice[l[i].e] > 1) { double s = 0; for (auto &x : a) s = std::max(s, onl(c, d, at(x, d), at(a[a.size() / 2], d))); if (s < 10 * tol) seam.push_back(at(a[a.size() / 2], d)), need = true; } } (void)w;
          if (std::fabs(turn) > 0.5 * P) need = true; if (c.P[1 - d] > 0 && std::fabs(other) > 0.5 * c.P[1 - d]) wind_other = true; A += area(all); }
      if (!need && !wind_other && A < 0) need = true;       // the outside of its outline
      if (hi - lo > P * (1 - 1e-6)) need = true;
      if (!need && c.S.type == ST::Nurbs) { const double e = 10 * tol / c.scale[d]; const double k = std::floor((0.5 * (lo + hi) - c.lo[d]) / P); if (lo - k * P < c.lo[d] - e || hi - k * P > c.hi[d] + e) need = true; }
      if (need) { r.wrap = true; double c0 = c.S.type == ST::Nurbs ? c.lo[d] : !seam.empty() ? seam[0] : 0;
        auto room = [&](double x) { double z = INF; for (double y : vs) { double q = onl(c, d, x, y); if (q > tol) z = std::min(z, q); } return z; };
        if (c.S.type != ST::Nurbs && seam.empty()) { double best = -1; std::vector<double> cand = vs; for (int i = 0; i < 24; i++) cand.push_back(P * (i + 0.37) / 24); for (size_t i = 0; i < cand.size(); i++) { double z = room(cand[i]) * (i < vs.size() ? 2 : 1); if (z > best) best = z, c0 = cand[i]; } }
        double best = -1, c1 = c0 + P / 2; for (double x : vs) { double z = x - c0; z -= P * std::floor(z / P); if (z > 0.35 * P && z < 0.65 * P && room(x) > best) best = room(x), c1 = c0 + z; }
        if (best < 1e-3 * P * c.scale[d]) { best = -1; for (double z : {0.5, 0.46, 0.54, 0.42, 0.58}) if (room(c0 + z * P) > best * 1.5) best = room(c0 + z * P), c1 = c0 + z * P; }
        r.c.push_back(c0); r.c.push_back(c1); std::sort(r.c.begin(), r.c.end()); std::vector<double> u; for (double x : r.c) if (u.empty() || x - u.back() > 1e-9 * P) u.push_back(x); r.c = u;
        if (c.S.type == ST::Nurbs) for (double &x : r.c) for (double k : d ? *c.S.kv : *c.S.ku) if (std::fabs(x - k) * c.scale[d] < 0.1 * tol && std::fabs(x - k) < 1e-6 * P) { x = k; break; } } }      // files round their knots: no line next to one
    return r; }

  // which side of its outline a chart point is on: nearest segment, all periods
  bool inside(const Chart &c, const std::vector<std::vector<V2>> &L, const V2 &q) const {
    if (L.empty()) return true; double best = INF; V2 n{0, 0}, r{0, 0};
    for (auto &l : L) for (size_t i = 0; i + 1 < l.size(); i++) { V2 a = l[i] - q, b = l[i + 1] - q; for (int d = 0; d < 2; d++) if (c.P[d] > 0) { const double s = -c.P[d] * std::round(0.5 * (at(a, d) + at(b, d)) / c.P[d]); (d ? a.v : a.u) += s; (d ? b.v : b.u) += s; }
        a = {a.u * c.scale[0], a.v * c.scale[1]}; b = {b.u * c.scale[0], b.v * c.scale[1]}; const V2 e = b - a; const double ee = e.u * e.u + e.v * e.v; if (!(ee > 0)) continue; const double t = std::min(1.0, std::max(0.0, -(a.u * e.u + a.v * e.v) / ee)); const V2 p = a + e * t; const double z = std::sqrt(p.u * p.u + p.v * p.v); const V2 nn = V2{-e.v, e.u} * (1 / std::sqrt(ee));
        if (z < best * (1 - 1e-9)) best = z, n = nn, r = p; else if (z < best * (1 + 1e-9) && std::hypot(p.u - r.u, p.v - r.v) < 1e-6 * z) n = n + nn; }      // a corner
    return r.u * n.u + r.v * n.v < 0; }                     // the foot lies to the right of the point: the point is on the left

  // a seam lies inside its face: if it does not, the outline runs the wrong way
  void seams(FaceIn &f) {
    const Chart &c = chart(f.s);
    if (!(c.P[0] > 0 || c.P[1] > 0)) { if (c.S.type != ST::Nurbs) return;      // the outer outline goes counterclockwise, whatever the file says
      double A = 0; for (auto &l : f.loops) { std::vector<V2> q; for (auto &x : lines(c, l)) q.insert(q.end(), x.begin(), x.end() - 1); const double a = area(q); if (std::fabs(a) > std::fabs(A)) A = a; }
      if (A < 0) for (auto &l : f.loops) { std::reverse(l.begin(), l.end()); for (auto &h : l) h.fw = !h.fw; }
      return; }
    std::map<int, int> n; for (auto &l : f.loops) for (auto &h : l) n[h.e]++;
    std::vector<std::vector<V2>> all, seam; for (auto &l : f.loops) { auto L = lines(c, l); for (size_t i = 0; i < l.size(); i++) (n[l[i].e] == 1 ? all : seam).push_back(L[i]); }
    if (all.empty() || seam.empty()) return; int in = 0, out = 0; for (auto &q : seam) (inside(c, all, q[q.size() / 2]) ? in : out)++;
    if (out > in) for (auto &l : f.loops) { std::reverse(l.begin(), l.end()); for (auto &h : l) h.fw = !h.fw; } }

  void round(int d) {
    const int nf = (int)F.size(); std::vector<Cut> cut(nf); std::vector<std::vector<std::pair<double, int>>> sp(E.size());      // (fraction, vertex)
    for (int i = 0; i < nf; i++) cut[i] = plan(F[i], d);
    // apart() counts every vertex within 10 tol of a line as on it, so a crossing gets no vertex of its own that close to another one: two on one line, a few tol apart, would not close the outline
    auto split = [&](int e, double f, const V3 &x) { for (auto &q : sp[e]) if (norm(V[q.second] - x) <= 10 * tol) return q.second; for (int v : {E[e].v0, E[e].v1}) if (norm(x - V[v]) <= 10 * tol) return v; sp[e].push_back({f, vertex(x)}); return sp[e].back().second; };
    for (int i = 0; i < nf; i++) if (!cut[i].c.empty()) { const Chart &c = chart(F[i].s); std::set<int> es; for (auto &l : F[i].loops) for (auto &h : l) es.insert(h.e);
        for (int e : es) { auto q = line(c, {e, true}, nullptr); const int n = (int)q.size() - 1; double lo = INF, hi = -INF; for (auto &x : q) lo = std::min(lo, at(x, d)), hi = std::max(hi, at(x, d));
          for (size_t ic = 0; ic < cut[i].c.size(); ic++) { const double c0 = cut[i].c[ic]; const double P = c.P[d]; int k0 = 0, k1 = 0; if (P > 0) k0 = (int)std::floor((lo - c0) / P), k1 = (int)std::ceil((hi - c0) / P); bool along = true; for (auto &x : q) if (onl(c, d, at(x, d), c0) > 10 * tol) along = false; if (along) continue;
            for (int k = k0; k <= k1; k++) { const double y = c0 + k * P; for (int j = 0; j < n; j++) { const double a = at(q[j], d) - y, b = at(q[j + 1], d) - y; if ((a > 0) == (b > 0) || std::max(std::fabs(a), std::fabs(b)) > (P > 0 ? 0.4 * P : INF)) continue;
                double f0 = double(j) / n, f1 = double(j + 1) / n; V2 g = q[j]; for (int it = 0; it < 60 && f1 - f0 > 1e-16; it++) { const double f = 0.5 * (f0 + f1); g = c.uv(X(E[e], f), &g); ((at(g, d) - y > 0) == (a > 0) ? f0 : f1) = f; } const double f = 0.5 * (f0 + f1);
                // the same where the edge runs along the line up to its end, however far that is
                int v = -1; for (int end : {0, n}) if (onl(c, d, at(q[end], d), c0) <= 10 * tol && !c.is_pole(V[end ? E[e].v1 : E[e].v0], 10 * tol)) { bool all = true; for (int z = end ? j + 1 : 0; z <= (end ? n : j); z++) all = all && onl(c, d, at(q[z], d), c0) <= 10 * tol; if (all) v = end ? E[e].v1 : E[e].v0; }
                cut[i].made.insert({v >= 0 ? v : split(e, f, X(E[e], f)), (int)ic}); } } } } }
    std::vector<std::vector<Half>> p(E.size()); std::vector<Piece> old; old.swap(E); known.clear(); for (size_t i = 0; i < old.size(); i++) { auto &q = sp[i]; std::sort(q.begin(), q.end()); const Piece o = old[i]; double t = o.t0; int v = o.v0; for (auto &z : q) { const double x = o.t0 + (o.t1 - o.t0) * z.first; E.push_back({o.c, t, x, v, z.second}); p[i].push_back({(int)E.size() - 1, true}); t = x; v = z.second; } E.push_back({o.c, t, o.t1, v, o.v1}); p[i].push_back({(int)E.size() - 1, true}); }
    std::vector<FaceIn> in; in.swap(F); for (int i = 0; i < nf; i++) { for (auto &l : in[i].loops) l = expand(l, p); if (cut[i].c.empty()) F.push_back(in[i]); else apart(in[i], cut[i], d); } }

  // one face cut along the lines
  void apart(const FaceIn &f, const Cut &cut, int d) {
    const Chart c = chart(f.s); const double P = c.P[d]; const auto &cs = cut.c; const int nc = (int)cs.size(); const bool ring = c.P[1 - d] > 0; const int up = d == 0 ? -1 : 1;      // strip on the left of a line walked in its positive direction
    const int ns = cut.wrap ? nc : nc + 1; auto below = [&](int k) { return cut.wrap ? (k + nc - 1) % nc : k; }; auto above = [&](int k) { return cut.wrap ? k : k + 1; };
    auto strip = [&](double x) { if (cut.wrap) x -= P * std::floor((x - cs[0]) / P); int k = int(std::upper_bound(cs.begin(), cs.end(), x) - cs.begin()); return cut.wrap ? std::max(k - 1, 0) : k; };
    auto middle = [&](int k) { if (cut.wrap) return k + 1 < nc ? 0.5 * (cs[k] + cs[k + 1]) : 0.5 * (cs[k] + cs[0] + P); return k == 0 ? cs[0] - 1e-3 / c.scale[d] : k == nc ? cs[nc - 1] + 1e-3 / c.scale[d] : 0.5 * (cs[k - 1] + cs[k]); };
    struct H { Half h; std::vector<V2> q; }; std::vector<std::vector<H>> st(ns); std::vector<std::vector<V2>> all; std::vector<std::vector<std::pair<double, int>>> on(nc); std::vector<std::set<std::pair<int, int>>> have(nc); std::map<int, int> uses; for (auto &l : f.loops) for (auto &h : l) uses[h.e]++;      // an edge used twice has the face on both sides
    for (auto &l : f.loops) { auto L = lines(c, l); for (size_t i = 0; i < l.size(); i++) { const auto &q = L[i]; int al = -1; for (int k = 0; k < nc; k++) { bool a = true; for (auto &x : q) if (onl(c, d, at(x, d), cs[k]) > 10 * tol) a = false; if (a) al = k; const int e[2] = {from(l[i]), to(l[i])}; const V2 z[2] = {q[0], q.back()}; for (int j = 0; j < 2; j++) if (!c.is_pole(V[e[j]], 10 * tol) && (onl(c, d, at(z[j], d), cs[k]) <= 10 * tol || cut.made.count({e[j], k}))) on[k].push_back({at(z[j], 1 - d), e[j]}); }
        if (uses[l[i].e] == 1) all.push_back(q);
        int s; if (al >= 0) { const double w = at(q.back(), 1 - d) - at(q[0], 1 - d); s = (w > 0) == (up > 0) ? above(al) : below(al); have[al].insert({std::min(from(l[i]), to(l[i])), std::max(from(l[i]), to(l[i]))}); } else s = strip(at(q[q.size() / 2], d));
        st[s].push_back({l[i], q}); } }
    int pv[2] = {-1, -1}; auto pole = [&](int k) { if (pv[k] < 0) { for (auto &l : f.loops) for (auto &h : l) for (int v : {from(h), to(h)}) if (norm(V[v] - c.at_pole[d][k]) < 10 * tol) pv[k] = v; if (pv[k] < 0) { for (auto &q : poles) if (norm(V[q] - c.at_pole[d][k]) < 10 * tol) pv[k] = q; } if (pv[k] < 0) poles.push_back(pv[k] = vertex(c.at_pole[d][k])); } return pv[k]; };
    for (int k = 0; k < nc; k++) { auto &o = on[k]; if (ring) for (auto &x : o) x.first -= c.P[1 - d] * std::floor((x.first - (c.lo[1 - d] > -INF ? c.lo[1 - d] : 0)) / c.P[1 - d]); std::sort(o.begin(), o.end()); std::vector<std::pair<double, int>> u; std::set<int> seen; for (auto &x : o) if (seen.insert(x.second).second) u.push_back(x);
      struct Seg { double a, b; int v0, v1; }; std::vector<Seg> sg; if (ring) { for (size_t i = 0; i < u.size(); i++) { const auto &x = u[i], &y = u[(i + 1) % u.size()]; sg.push_back({x.first, y.first + (i + 1 == u.size() ? c.P[1 - d] : 0), x.second, y.second}); } if (u.empty()) sg.push_back({0, 0, -1, -1}); }
      else { double wl = c.lo[1 - d], wh = c.hi[1 - d]; for (size_t i = 0; i + 1 < u.size(); i++) sg.push_back({u[i].first, u[i + 1].first, u[i].second, u[i + 1].second}); if (c.pole[d][0]) sg.push_back({wl, u.empty() ? wh : u[0].first, -2, u.empty() ? (c.pole[d][1] ? -3 : -1) : u[0].second}); if (c.pole[d][1] && !u.empty()) sg.push_back({u.back().first, wh, u.back().second, -3}); }
      for (auto &s : sg) { if (s.v0 == -1 || s.v1 == -1) { if (!ring || !inside(c, all, mk2(d, cs[k], 0.123 * c.P[1 - d]))) continue; const double w = c.lo[1 - d] > -INF ? c.lo[1 - d] : 0; s = {w, w + c.P[1 - d], 0, 0}; s.v0 = s.v1 = vertex(c.X(mk2(d, cs[k], w))); }
        else { if (std::fabs(s.b - s.a) * c.scale[1 - d] < 0.1 * tol && s.v0 >= 0 && s.v1 >= 0) continue; if (!have[k].empty() && covered(c, d, cs[k], 0.5 * (s.a + s.b), f)) continue; if (!inside(c, all, mk2(d, cs[k], 0.5 * (s.a + s.b)))) continue; if (s.v0 == -2) s.v0 = pole(0); if (s.v1 == -3) s.v1 = pole(1); }
        double x = cs[k]; if (c.S.type == ST::Nurbs && P > 0) x = std::min(c.hi[d], std::max(c.lo[d], x)); C.push_back(c.iso(d, x));
        std::vector<double> t{s.a, s.b}; if (ring) { const double top = c.hi[1 - d]; if (top < INF && s.b > top + 1e-9) t = s.a >= top - 1e-9 ? std::vector<double>{s.a - c.P[1 - d], s.b - c.P[1 - d]} : std::vector<double>{s.a, top, c.lo[1 - d], s.b - c.P[1 - d]}; } if (s.v0 == s.v1 && t.size() == 2) { const double z = 0.5 * (t[0] + t[1]); t = {t[0], z, z, t[1]}; }
        int v = s.v0; for (size_t i = 0; i + 1 < t.size(); i += 2) { const int w = i + 2 == t.size() ? s.v1 : vertex(C.back().eval<double>(t[i + 1])); E.push_back({(int)C.size() - 1, t[i], t[i + 1], v, w}); v = w; for (bool fw : {true, false}) { std::vector<V2> q; for (int j = 0; j <= 8; j++) { const double z = t[i] + (t[i + 1] - t[i]) * (fw ? j : 8 - j) / 8; q.push_back(mk2(d, cs[k], z)); } st[fw == (up > 0) ? above(k) : below(k)].push_back({{(int)E.size() - 1, fw}, q}); } } } }
    // outlines in every strip
    for (int s = 0; s < ns; s++) { auto &h = st[s]; if (h.empty()) continue; const double mid = middle(s); for (auto &x : h) if (P > 0 && cut.wrap) { const double sh = -P * std::round((at(x.q[x.q.size() / 2], d) - mid) / P); for (auto &z : x.q) (d ? z.v : z.u) += sh; }
      std::vector<char> used(h.size(), 0); std::vector<std::vector<int>> loops; for (size_t i = 0; i < h.size(); i++) { if (used[i]) continue; std::vector<int> l{(int)i}; used[i] = 1; const int start = from(h[i].h); while (to(h[l.back()].h) != start || (int)l.size() > (int)h.size()) { const auto &a = h[l.back()]; const int v = to(a.h); int best = -1; double ba = INF; const int na = (int)a.q.size(); const V2 r{(a.q[na - 2].u - a.q[na - 1].u) * c.scale[0], (a.q[na - 2].v - a.q[na - 1].v) * c.scale[1]};
            for (size_t j = 0; j < h.size(); j++) if (!used[j] && from(h[j].h) == v) { const V2 o{(h[j].q[1].u - h[j].q[0].u) * c.scale[0], (h[j].q[1].v - h[j].q[0].v) * c.scale[1]}; double an = std::atan2(r.v, r.u) - std::atan2(o.v, o.u); while (an <= 1e-9) an += 2 * PI; while (an > 2 * PI + 1e-9) an -= 2 * PI; if (an < ba) ba = an, best = (int)j; }
            if (best < 0) fail("the outline of a face is not closed"); used[best] = 1; l.push_back(best); }
          loops.push_back(l); }
      std::vector<FaceIn> out; if (ring && d == 0) { FaceIn g{f.s, {}, f.id, true}; for (auto &l : loops) { g.loops.emplace_back(); for (int i : l) g.loops.back().push_back(h[i].h); } out.push_back(g); }
      else { std::vector<std::vector<V2>> poly; std::vector<int> outer, hole; for (auto &l : loops) { poly.emplace_back(); double sh = 0; for (size_t i = 0; i < l.size(); i++) { auto q = h[l[i]].q; if (ring) { if (i) sh = -c.P[1 - d] * std::round((at(q[0], 1 - d) - at(poly.back().back(), 1 - d)) / c.P[1 - d]); for (auto &z : q) (d ? z.u : z.v) += sh; } poly.back().insert(poly.back().end(), q.begin(), q.end()); } (area(poly.back()) > 0 ? outer : hole).push_back((int)poly.size() - 1); }
        std::map<int, int> id; for (int i : outer) { id[i] = (int)out.size(); FaceIn g{f.s, {{}}, f.id}; for (int j : loops[i]) g.loops[0].push_back(h[j].h); out.push_back(g); }
        for (int i : hole) { int o = -1; for (int j : outer) if (in_polygon(poly[j], poly[i][poly[i].size() / 3]) && (o < 0 || std::fabs(area(poly[j])) < std::fabs(area(poly[o])))) o = j; if (o < 0) { if (outer.size() == 1) o = outer[0]; else fail("a hole lies outside its face"); } std::vector<Half> l; for (int j : loops[i]) l.push_back(h[j].h); out[id[o]].loops.push_back(l); } }
      for (auto &g : out) F.push_back(piece(g, c, d, cut, s)); } }
  std::vector<int> poles;
  bool covered(const Chart &c, int d, double x, double w, const FaceIn &f) const { const V3 q = c.X(mk2(d, x, w)); for (auto &l : f.loops) for (auto &h : l) { const Piece &p = E[h.e]; const double t = project(C[p.c], q), g = (t - p.t0) / (p.t1 - p.t0); if (g > -1e-6 && g < 1 + 1e-6 && norm(C[p.c].eval<double>(t) - q) < 20 * tol) return true; if (C[p.c].type == CT::Ellipse) for (double k : {-2 * PI, 2 * PI}) { const double y = (t + k - p.t0) / (p.t1 - p.t0); if (y > 0 && y < 1 && norm(C[p.c].eval<double>(t) - q) < 20 * tol) return true; } } return false; }
  FaceIn piece(FaceIn g, const Chart &c, int d, const Cut &cut, int s) {      // closed or creased splines: a surface of its own for every strip
    if (c.S.type != ST::Nurbs) return g; const auto &cs = cut.c; const int nc = (int)cs.size(); double a, b; if (cut.wrap) a = cs[s], b = s + 1 < nc ? cs[s + 1] : c.hi[d]; else a = s ? cs[s - 1] : c.lo[d], b = s < nc ? cs[s] : c.hi[d];
    auto key = std::make_tuple(g.s, d, s, a, b); auto it = strips.find(key); if (it == strips.end()) { S.push_back(clip(c.S, d, std::max(a, c.lo[d]), std::min(b, c.hi[d]))); it = strips.emplace(key, (int)S.size() - 1).first; } g.s = it->second; return g; }
  std::map<std::tuple<int, int, int, double, double>, int> strips;

  // -------------------------------------------------------------------------------------------- spheres: chart whose far pole is not on the face
  void sphere(FaceIn &f, std::vector<FaceIn> &out) {
    const Surf<double> s = S[f.s]; std::vector<std::vector<Half>> L = f.loops;
    for (bool again = true; again;) { again = false; for (size_t a = 0; a < L.size() && !again; a++) for (size_t i = 0; i < L[a].size() && !again; i++) for (size_t b = a; b < L.size() && !again; b++) for (size_t j = b == a ? i + 1 : 0; j < L[b].size() && !again; j++) if (L[a][i].e == L[b][j].e && L[a][i].fw != L[b][j].fw) { std::vector<Half> x, y; if (a == b) { x.assign(L[a].begin() + i + 1, L[a].begin() + j); y.assign(L[a].begin() + j + 1, L[a].end()); y.insert(y.end(), L[a].begin(), L[a].begin() + i); L.erase(L.begin() + a); } else { x.assign(L[a].begin() + i + 1, L[a].end()); x.insert(x.end(), L[a].begin(), L[a].begin() + i); x.insert(x.end(), L[b].begin() + j + 1, L[b].end()); x.insert(x.end(), L[b].begin(), L[b].begin() + j); L.erase(L.begin() + b); L.erase(L.begin() + a); } if (!x.empty()) L.push_back(x); if (!y.empty()) L.push_back(y); again = true; } }
    auto frame = [&](const V3 &z) { Surf<double> r = s; r.ez = unit(z); r.ex = unit(cross(r.ez, std::fabs(r.ez.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))); r.ey = cross(r.ez, r.ex); r.u0 = r.v0 = -1; r.u1 = r.v1 = 1; S.push_back(r); return (int)S.size() - 1; };
    if (L.empty()) { Curve<double> c; c.type = CT::Ellipse; c.o = s.o; c.ex = s.ex; c.ey = s.ey; c.a = c.b = s.a; C.push_back(c); const int a = vertex(c.eval<double>(0.0)), b = vertex(c.eval<double>(PI)), k = (int)C.size() - 1; E.push_back({k, 0, PI, a, b}); E.push_back({k, PI, 2 * PI, b, a}); const int e = (int)E.size() - 2; for (int z : {1, -1}) out.push_back({frame(cross(s.ex, s.ey) * z), {{{e, true}, {e + 1, true}}}, f.id}); return; }
    // the point outside the face that is farthest from its outline
    std::vector<std::pair<V3, V3>> seg; for (auto &l : L) for (auto &h : l) { V3 p = X(E[h.e], h.fw ? 0 : 1); for (int i = 1; i <= 24; i++) { V3 q = X(E[h.e], h.fw ? i / 24.0 : 1 - i / 24.0); seg.push_back({p - s.o, q - s.o}); p = q; } }
    auto far = [&](const V3 &x, double &dist) { dist = INF; V3 n; for (auto &q : seg) { const V3 e = q.second - q.first; const double t = std::min(1.0, std::max(0.0, dot(x - q.first, e) / std::max(dot(e, e), 1e-300))); const V3 r = x - (q.first + e * t); const double z = norm(r); const V3 k = unit(cross(x, e)); if (z < dist * (1 - 1e-9)) dist = z, n = k; else if (z < dist * (1 + 1e-9) && norm(r - near_) < 1e-6 * z) n += k; if (z == dist) near_ = r; } return dot(n, near_) < 0; };      // cross(outward, along) points into the face
    double best = -1; V3 Z; const int N = 400; for (int i = 0; i < N; i++) { const double z = 1 - (2 * i + 1.0) / N, a = i * 2.399963229728653, r = std::sqrt(1 - z * z); const V3 x = V3(r * std::cos(a), r * std::sin(a), z) * s.a; double dist; if (far(x, dist) && dist > best) best = dist, Z = x; }
    if (best < 0) for (auto &l : L) { V3 z; for (auto &h : l) for (int i = 0; i < 24; i++) z += X(E[h.e], i / 24.0) - s.o; z = unit(z) * s.a; double dist; if (far(z, dist) && dist > best) best = dist, Z = z; }
    if (best < 0) fail("no chart for a spherical face"); f.loops = L; f.s = frame(-Z); out.push_back(f); }
  V3 near_;

  // -------------------------------------------------------------------------------------------- final surfaces
  std::set<int> tips;
  int window(const FaceIn &f) {                             // surface with a chart window that fits the face
    const Chart &c = chart(f.s); Surf<double> s = c.S; if (s.type == ST::Plane || s.type == ST::Sphere) return f.s; if (s.type == ST::Nurbs && c.P[0] == 0 && c.P[1] == 0) return f.s;
    double lo[2] = {INF, INF}, hi[2] = {-INF, -INF}; bool apex = false; int tip = -1; double shift[2] = {0, 0}; bool first = true;
    for (auto &l : f.loops) { auto L = lines(c, l); for (int d = 0; d < 2; d++) if (!first && c.P[d] > 0) shift[d] = -c.P[d] * std::round((at(L[0][0], d) - 0.5 * (lo[d] + hi[d])) / c.P[d]); for (auto &q : L) for (auto &x : q) for (int d = 0; d < 2; d++) lo[d] = std::min(lo[d], at(x, d) + (first ? 0 : shift[d])), hi[d] = std::max(hi[d], at(x, d) + (first ? 0 : shift[d])); first = false; for (auto &h : l) if (s.type == ST::Cone && s.b != 0 && norm(V[from(h)] - (s.o - s.ez * (s.a / s.b))) < 10 * tol) apex = true, tip = from(h); }
    if (s.type == ST::Nurbs) { for (int d = 0; d < 2; d++) if (c.P[d] > 0) { const double k = c.P[d] * std::floor((0.5 * (lo[d] + hi[d]) - c.lo[d]) / c.P[d]), a = std::max(c.lo[d], lo[d] - k - 0.02 * c.P[d]), b = std::min(c.hi[d], hi[d] - k + 0.02 * c.P[d]); if (b - a < c.P[d] * (1 - 1e-9)) s = clip(s, d, a, b); } S.push_back(s); return (int)S.size() - 1; }
    if (apex) { const double mid = 0.5 * (lo[0] + hi[0]), sg = s.b > 0 ? 1 : -1; Surf<double> r; r.type = ST::Apex; r.o = V[tip]; tips.insert(tip);      // exactly the vertex, or the outline can fold there
      r.ez = s.ez * sg; r.ex = s.ex * std::cos(mid) + s.ey * std::sin(mid); r.ey = s.ey * std::cos(mid) - s.ex * std::sin(mid); r.a = std::atan(std::fabs(s.b)); r.u0 = 0; r.u1 = 1; r.v0 = -1; r.v1 = 1; S.push_back(r); return (int)S.size() - 1; }
    s.u0 = lo[0]; s.u1 = hi[0]; s.v0 = lo[1]; s.v1 = hi[1]; if (s.type == ST::Cone && s.v1 - s.v0 < tol) s.v1 = s.v0 + 1; S.push_back(s); return (int)S.size() - 1; }
};

// Foot of a moving point on a surface: the search starts at the last one
struct Foot {
  const Surf<double> &S; V2 c; V3 Y, n; bool have = false; explicit Foot(const Surf<double> &s) : S(s) {}
  const Foot &move(const V3 &X) {
    if (double d; upright(S, X, n, d)) { Y = X - n * d; return *this; }
    const V2 g = c; c = project(S, X, have ? &g : nullptr); V3 u, v; S.d1(c.u, c.v, Y, u, v); const V3 w = cross(u, v); n = S.type == ST::Nurbs && norm(w) > 1e-6 * norm(u) * norm(v) ? unit(w) : S.normal(c.u, c.v); have = true; return *this; } };
}  // namespace

// Faces whose outline runs the wrong way compared with their neighbours: two faces must use their common edge in opposite directions. Some programs
// write such faces, and on a cylinder or torus the direction decides which side of the outline is the face.
static std::vector<char> turned(const BRep &b) {
  std::vector<char> flip(b.faces.size(), 0), seen(b.faces.size(), 0);
  for (auto &g : b.groups) { std::map<int, std::vector<std::pair<int, bool>>> use; for (int f : g.faces) for (auto &l : b.faces[f].loops) for (auto &h : l) use[h.first].push_back({f, h.second});
    std::map<int, std::vector<std::pair<int, bool>>> nb; for (auto &u : use) if (u.second.size() == 2 && u.second[0].first != u.second[1].first) { const auto &x = u.second[0], &y = u.second[1]; nb[x.first].push_back({y.first, x.second == y.second}); nb[y.first].push_back({x.first, x.second == y.second}); }
    for (int f0 : g.faces) if (!seen[f0]) { std::vector<int> part{f0}; seen[f0] = 1; size_t n = 0; for (size_t i = 0; i < part.size(); i++) for (auto &q : nb[part[i]]) if (!seen[q.first]) { seen[q.first] = 1; flip[q.first] = flip[part[i]] ^ (q.second ? 1 : 0); part.push_back(q.first); }
        for (int f : part) n += flip[f]; if (2 * n > part.size()) for (int f : part) flip[f] ^= 1; } }
  return flip; }

// Numbers with which the evaluation of a curve or surface would leave its tables or never end. Every reader comes through here.
static void sound(const BRep &b) {
  auto num = [](double x) { return std::fabs(x) < 1e50; }; auto vec = [&](const V3 &x) { return num(x.x) && num(x.y) && num(x.z); };      // squares and cubes stay finite; false for NaN
  auto knots = [&](const std::vector<double> &K, int p, size_t n, const char *what) {
    bool ok = K[p] < K[n]; for (size_t i = 0; i < K.size() && ok; i++) ok = num(K[i]) && (!i || K[i - 1] <= K[i]); for (size_t i = p; i + p + 1 < n + 1 && ok; i++) ok = K[i] < K[i + p + 1];
    if (!ok) fail(std::string("the knots of a spline ") + what + " do not increase, or one is repeated too often"); };
  auto net = [&](const std::vector<V3> &cp, const std::vector<double> &w, const char *what) { for (auto &x : cp) if (!vec(x)) fail(std::string("a control point of a ") + what + " is too large or not a number"); for (double x : w) if (!(x > 0) || !num(x)) fail(std::string("a weight of a ") + what + " is not positive"); };
  auto wide = [&](const V3 &x, const V3 &y, const char *what) { if (!(norm(cross(x, y)) > 1e-6 * norm(x) * norm(y))) fail(std::string("an axis of a ") + what + " has no direction, or two have the same"); };
  for (auto &x : b.verts) if (!vec(x)) fail("a coordinate of a vertex is too large or not a number");
  for (auto &c : b.curves) { if (c.type == CT::Nurbs) { knots(*c.k, c.p, c.cp.size(), "curve"); net(c.cp, c.w, "curve"); continue; } if (!vec(c.o) || !vec(c.ex) || !vec(c.ey)) fail("a coordinate of a curve is too large or not a number"); if (c.type == CT::Ellipse) wide(c.ex, c.ey, "circle or ellipse"); else if (!(norm(c.ex) > 0)) fail("a line has no direction"); if (c.type == CT::Ellipse && !(num(c.a) && num(c.b) && c.a > 0 && c.b > 0)) fail("the radius of a circle or ellipse is not positive"); }
  for (auto &s : b.surfs) { if (s.type == ST::Nurbs) { knots(*s.ku, s.pu, s.nu, "surface"); knots(*s.kv, s.pv, s.nv, "surface"); net(s.cp, s.w, "surface"); if (!num(s.off)) fail("the distance of an offset surface is too large"); continue; }
    if (!vec(s.o) || !vec(s.ex) || !vec(s.ey) || !vec(s.ez) || !num(s.a) || !num(s.b)) fail("a coordinate or radius of a surface is too large or not a number"); wide(s.ex, s.ey, "surface"); if (s.type != ST::Plane) wide(s.ey, s.ez, "surface"), wide(s.ez, s.ex, "surface"); if ((s.type == ST::Sphere || (s.type == ST::Cone && s.b == 0)) ? !(s.a > 0) : s.type == ST::Torus && !(s.b > 0)) fail("the radius of a cylinder, sphere or torus is not positive"); } }

static Body import(Model &m, const BRep &b, double tol, std::vector<std::string> &notes, bool careful) {
  Importer I(m, tol); I.C = b.curves; I.S = b.surfs; I.V = b.verts; I.edges(b.edges);
  const std::vector<char> turn = turned(b);
  for (size_t i = 0; i < b.faces.size(); i++) { FaceIn f{b.faces[i].surf, {}, (int)i}; for (auto &l : b.faces[i].loops) { std::vector<Half> h; for (auto &q : l) h.push_back({q.first, q.second}); h = I.expand(h, I.parts); if (h.empty()) continue; if (b.faces[i].sense == (turn[i] != 0)) { std::reverse(h.begin(), h.end()); for (auto &q : h) q.fw = !q.fw; } f.loops.push_back(h); }
    if (I.S[f.s].type == ST::Cone && I.S[f.s].b != 0) {     // origin at the widest place of the outline: files can have it at the tip, where the radius says nothing about the size
      Surf<double> &s = I.S[f.s]; double v = 0, r = std::fabs(s.a); for (auto &l : f.loops) for (auto &h : l) for (double t : {0.0, 0.5}) { const double z = dot(I.X(I.E[h.e], t) - s.o, s.ez); if (std::fabs(s.a + s.b * z) > r) r = std::fabs(s.a + s.b * z), v = z; } s.o = s.o + s.ez * v; s.a += s.b * v; if (s.a < 0) { s.a = -s.a; s.b = -s.b; s.ex = s.ex * -1.0; s.ey = s.ey * -1.0; } }
    if (I.S[f.s].type == ST::Sphere) { std::vector<FaceIn> out; I.sphere(f, out); for (auto &g : out) I.F.push_back(g); } else { I.seams(f); I.F.push_back(f); } }
  I.round(0); I.round(1);
  for (auto &f : I.F) if (f.loops.empty()) fail("face " + std::to_string(f.id) + " has no outline and its surface is not closed");
  // the model
  auto cst = [](const V3 &x) { return E3(Expr(x.x), Expr(x.y), Expr(x.z)); }; auto num = [](double x) { return Expr(x); }; struct Lift { E3 operator()(const V3 &x) const { return E3(Expr(x.x), Expr(x.y), Expr(x.z)); } Expr operator()(double x) const { return Expr(x); } } lift; (void)num;
  std::map<int, int> mv, mc, me, ms; auto MV = [&](int v) { auto it = mv.find(v); return it != mv.end() ? it->second : mv[v] = m.add_vertex(cst(I.V[v])); }; auto MC = [&](int c) { auto it = mc.find(c); return it != mc.end() ? it->second : mc[c] = m.add_curve(I.C[c].map(lift)); };
  // Files often give edges that miss the faces by more than rounding. Where two faces cross at an angle their exact intersection is used instead, and
  // the vertices are moved to the common point of the faces around them.
  std::vector<int> fs(I.F.size()); std::vector<std::vector<int>> at(I.E.size()); std::vector<std::set<int>> av(I.V.size()); BBox bb; for (auto &x : I.V) bb.add(x); const double size = bb.diag() + 1e-300;
  for (size_t i = 0; i < I.F.size(); i++) { fs[i] = I.window(I.F[i]); for (auto &l : I.F[i].loops) for (auto &h : l) at[h.e].push_back(fs[i]); }
  auto MS = [&](int s) { auto it = ms.find(s); return it != ms.end() ? it->second : ms[s] = m.add_surf(I.S[s].map(lift)); };
  std::vector<char> cross_edge(I.E.size(), 0); std::vector<char> moved(I.V.size(), 0); double worst = 0; int count = 0;
  for (size_t e = 0; e < I.E.size(); e++) if (at[e].size() == 2 && at[e][0] != at[e][1]) { const Surf<double> &a = I.S[at[e][0]], &q = I.S[at[e][1]]; double dev = 0, sn = 1; V2 u, w; for (int i = 0; i <= 12; i++) { const V3 X = I.X(I.E[e], i / 12.0); const V2 u0 = u, w0 = w; u = project(a, X, i ? &u0 : nullptr); w = project(q, X, i ? &w0 : nullptr); dev = std::max({dev, norm(X - a.eval<double>(u.u, u.v)), norm(X - q.eval<double>(w.u, w.v))}); V3 n0 = a.normal(u.u, u.v), n1 = q.normal(w.u, w.v); const double z = norm(cross(n0, n1)); if (z < sn) sn = z; }
      worst = std::max(worst, dev); if (dev > 1e-10 * size && sn > 0.02 && ((sn > 0.3 && !careful) || dev < 1e-4 * size * sn)) { cross_edge[e] = 1; count++; } }      // the intersection is about dev / sn away: if that is far, the curve of the file is better
  for (size_t e = 0; e < I.E.size(); e++) for (int v : {I.E[e].v0, I.E[e].v1}) { av[v].insert(at[e].begin(), at[e].end()); if (cross_edge[e]) moved[v] = 1; }
  auto settle = [&](int v) {                                // nearest point on all faces around the vertex
    V3 X = I.V[v]; for (int it = 0; it < 30; it++) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; for (int s : av[v]) { const auto &S = I.S[s]; V2 c = project(S, X); V3 n = S.normal(c.u, c.v); if (!(dot(n, n) > 0.5)) return; const double r = dot(n, X - S.eval<double>(c.u, c.v)); g += n * r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; }
      pinv_solve(A, B, 1e-6); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z; X = X - h; if (norm(h) < 1e-15 * size) break; }
    if (norm(X - I.V[v]) < 20 * tol + 5 * worst) I.V[v] = X; };
  if (worst < 1e-2 * size) for (size_t v = 0; v < I.V.size(); v++) if (moved[v] && !I.tips.count((int)v)) settle((int)v);
  auto ME = [&](int e) { auto it = me.find(e); if (it != me.end()) return it->second; const Piece &p = I.E[e];
    if (cross_edge[e]) { std::vector<V3> poly{I.V[p.v0]}; const auto &k = I.C[p.c]; const int n = k.type == CT::Line ? 4 : k.type == CT::Ellipse ? std::max(4, (int)std::ceil(std::fabs(p.t1 - p.t0) / 0.13)) : std::min(400, 4 + 3 * (int)k.cp.size()); const Surf<double> &a = I.S[at[e][0]], &q = I.S[at[e][1]]; bool ok = true; Foot fa(a), fq(q);      // each point is sought next to the one before
      for (int i = 1; i < n && ok; i++) { V3 X = I.X(p, double(i) / n); const V3 X0 = X; double before = 1e300; for (int it = 0; it < 20; it++) { const Foot &A = fa.move(X), &B = fq.move(X); const double r0 = dot(A.n, X - A.Y), r1 = dot(B.n, X - B.Y), c = dot(A.n, B.n), D = 1 - c * c; const V3 h = A.n * ((r0 - c * r1) / D) + B.n * ((r1 - c * r0) / D); X = X - h; const double l = norm(h); if (l < 1e-15 * size || (it && l * (l / before) < 1e-17 * size)) break; before = l; } if (norm(X - X0) > 20 * tol + 60 * worst) ok = false; if (dot(X - poly.back(), I.X(p, (i + 0.5) / n) - I.X(p, (i - 0.5) / n)) > 0) poly.push_back(X); }
      if (ok) { poly.push_back(I.V[p.v1]); return me[e] = m.add_isect(MS(at[e][0]), MS(at[e][1]), MV(p.v0), MV(p.v1), poly); } } const int c = MC(p.c), v0 = MV(p.v0), v1 = MV(p.v1); return me[e] = m.add_edge(c, v0, v1, p.t0, p.t1); };
  std::vector<std::vector<std::string>> named(b.faces.size()); for (size_t i = 0; i < named.size(); i++) for (auto &t : b.faces[i].tags) if (!t.empty()) add_tag(named[i], t);      // a name in a file was given by somebody, also "side"
  std::vector<std::vector<int>> made(b.faces.size()); for (size_t i = 0; i < I.F.size(); i++) { const FaceIn &f = I.F[i]; const int s = MS(fs[i]); std::vector<std::vector<HE>> l; for (auto &q : f.loops) { l.emplace_back(); for (auto &h : q) l.back().push_back({ME(h.e), !h.fw}); } made[f.id].push_back(m.add_face(s, l, named[f.id])); }
  if (!careful && worst > 1e-6 * size) for (auto &q : made) for (int f : q) try { m.facets(f); } catch (const std::runtime_error &) { return import(m, b, tol, notes, true); }      // new edges of an inaccurate file can cross each other: use fewer
  if (worst > 20 * tol) { char t[200]; std::snprintf(t, sizeof t, "edges in the file miss their faces by up to %.1e (%.0e of the size)", worst, worst / size); notes.push_back(t); }
  Body R; for (auto &g : b.groups) { std::vector<int> f; for (int i : g.faces) f.insert(f.end(), made[i].begin(), made[i].end()); if (!g.solid) { R.faces.insert(R.faces.end(), f.begin(), f.end()); continue; }
    try { Body q = mk_solid(m, f);
      // the shells lie beside each other: a cavity outside of its solid, or several bodies written as one
      for (size_t i = 1; i < q.solids.size(); i++) { Body a, c; a.solids = {q.solids[0]}; c.solids = {q.solids[i]}; const BBox x = m.bbox(a), y = m.bbox(c); notes.push_back("one solid of the file has shells outside of each other: the shell around " + where((y.lo + y.hi) * 0.5) + " is not a cavity of the solid around " + where((x.lo + x.hi) * 0.5) + " and became a solid of its own"); }
      R.solids.insert(R.solids.end(), q.solids.begin(), q.solids.end()); } catch (const std::runtime_error &e) { notes.push_back(std::string("a solid was imported as sheets: ") + e.what()); R.faces.insert(R.faces.end(), f.begin(), f.end()); } }
  return R; }
Body mk_import(Model &m, const BRep &b, double tol, std::vector<std::string> &notes) { sound(b); return import(m, b, tol, notes, false); }
}  // namespace sc
