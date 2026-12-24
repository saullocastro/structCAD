// Length, area, volume, first and second moments with derivatives: Gauss quadrature on exact geometry.
// Face integrals are reduced to boundary integrals in the chart; edges are differentiated spectrally on their Gauss nodes.
#include "build.hpp"
#include <map>
#include <set>
namespace sc {
namespace {
constexpr int NG = 10;
struct Gauss { double x[NG], w[NG], D[NG][NG]; Gauss() {               // on [0,1]
    for (int i = 0; i < NG; i++) { double z = std::cos(PI * (i + 0.75) / (NG + 0.5)), pp = 1; for (int it = 0; it < 100; it++) { double p1 = 1, p2 = 0; for (int j = 0; j < NG; j++) { double p3 = p2; p2 = p1; p1 = ((2 * j + 1) * z * p2 - j * p3) / (j + 1); } pp = NG * (z * p1 - p2) / (z * z - 1); double z1 = z; z = z1 - p1 / pp; if (std::fabs(z - z1) < 1e-16) break; } x[NG - 1 - i] = 0.5 * (1 + z); w[NG - 1 - i] = 1 / ((1 - z * z) * pp * pp); }
    double b[NG]; for (int i = 0; i < NG; i++) { b[i] = 1; for (int j = 0; j < NG; j++) if (j != i) b[i] /= x[i] - x[j]; } for (int i = 0; i < NG; i++) { D[i][i] = 0; for (int j = 0; j < NG; j++) if (j != i) { D[i][j] = b[j] / b[i] / (x[i] - x[j]); D[i][i] -= D[i][j]; } } } };
const Gauss &gs() { static Gauss g; return g; }
std::vector<double> panels(const Model &m, int ei) {
  const Edge &e = m.E[ei]; std::vector<double> r{0}; if (e.fit) { const int n = e.fit->type == CT::Line ? 2 : std::max(1, (int)std::ceil(std::fabs(e.fit->t1 - e.fit->t0) / 1.2)); for (int i = 1; i < n; i++) r.push_back(double(i) / n); }
  else if (e.curve >= 0) { const auto &c = m.curves[e.curve]; if (c.type == CT::Ellipse) { int n = std::max(1, (int)std::ceil(std::fabs(e.t1 - e.t0) / 1.2)); for (int i = 1; i < n; i++) r.push_back(double(i) / n); }
    else if (c.type == CT::Nurbs) { std::set<double> s; for (double k : rough(*c.k, c.p)) { double f = (k - e.t0) / (e.t1 - e.t0); if (f > 1e-9 && f < 1 - 1e-9) s.insert(f); } std::vector<double> q{0}; q.insert(q.end(), s.begin(), s.end()); q.push_back(1); r.clear(); for (size_t i = 0; i + 1 < q.size(); i++) { int n = q.size() < 5 ? 2 : 1; for (int j = 0; j < n; j++) r.push_back(q[i] + (q[i + 1] - q[i]) * j / n); } }
    else r.push_back(0.5); }
  else if (e.poly.size() > 2) for (size_t i = 1; i + 1 < e.pf.size(); i++) r.push_back(e.pf[i]);          // the map is smooth between guide points only
  r.push_back(1); return r; }
// every interval cut into k equal parts
std::vector<double> finer(const std::vector<double> &p, int k) { std::vector<double> r{p[0]}; for (size_t i = 0; i + 1 < p.size(); i++) for (int j = 1; j <= k; j++) r.push_back(j == k ? p[i + 1] : p[i] + (p[i + 1] - p[i]) * j / k); return r; }
double size_of(double a) { return std::fabs(a); }
double size_of(const D8 &a) { double r = std::fabs(a.v); for (double x : a.d) r = std::max(r, std::fabs(x)); return r; }
double varies(double) { return 0; }
double varies(const D8 &a) { double r = 0; for (double x : a.d) r = std::max(r, std::fabs(x)); return r; }
// Points of the edges at the Gauss nodes, used by both faces at an edge.
template <class P> struct Nodes { std::vector<double> pn; std::vector<Vec3<P>> X; };
template <class P> using Cache = std::map<std::pair<int, int>, Nodes<P>>;
template <class P> const Nodes<P> &nodes(Cache<P> &C, Eval<P> &E, int e, int fine) {
  auto it = C.find({e, fine}); if (it != C.end()) return it->second; Nodes<P> &q = C[{e, fine}]; const Gauss &G = gs(); q.pn = finer(panels(E.m, e), fine);
  for (size_t k = 0; k + 1 < q.pn.size(); k++) for (int i = 0; i < NG; i++) q.X.push_back(E.edge(e, q.pn[k] + (q.pn[k + 1] - q.pn[k]) * G.x[i]));
  return q; }
// Faces whose integrals are products of polynomials and sines: the plain rule is exact to rounding, nothing has to be refined.
bool plain(const Model &m, int f) {
  const int si = m.F[f].surf; const auto &S = m.ev().surf(si); if (S.type == ST::Nurbs || S.type == ST::Sphere) return false;
  for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; if (e.curve < 0 && !e.fit) return false; const auto &c = e.fit ? *e.fit : m.ev().curve(e.curve); if (c.type == CT::Line) continue; if (c.type != CT::Ellipse) return false; if (S.type == ST::Plane) continue; if (c.a != c.b) return false;
    const auto uv = m.epoly_uv(si, h.e, false); double du = 0, dv = 0, ds = 0, s = 0; for (auto &q : uv) { du = std::max(du, std::fabs(q.u - uv[0].u)); dv = std::max(dv, std::fabs(q.v - uv[0].v)); s = std::max(s, len2(q)); ds = std::max(ds, std::fabs(len2(q) - len2(uv[0]))); }
    const double z = 1e-11, L = S.type == ST::Cone ? e.box.diag() : 1; if (S.type == ST::Apex ? ds > z * s : du > z && dv > z * L) return false; }
  return true; }
template <class P> void face_int(Cache<P> &C, Eval<P> &E, int f, int sign, int dim, P *out, int fine, int fineu) {      // panels along the edges, and along u in the chart
  const Model &m = E.m; const Gauss &G = gs(); int si = m.F[f].surf; const Surf<P> &S = E.surf(si); const Surf<double> &S0 = E.b0().surf(si); bool apex = S0.type == ST::Apex, plane = S0.type == ST::Plane; std::vector<double> brk; double ur = 0.5 * (S0.u0 + S0.u1);
  if (S0.type == ST::Nurbs) { brk = finer(rough(*S0.ku, S0.pu), fineu); ur = brk[0]; } if (plane) ur = val(project(S0, m.V[m.E[m.F[f].loops[0][0].e].v0].x).u);
  auto integrand = [&](const P &u, const P &v, P *q) { Vec3<P> X, a, b; if (!brk.empty() && varies(u) < 1e-12 && varies(v) < 1e-12) S.d1_fixed(val(u), val(v), X, a, b); else if (!brk.empty()) d1_vary(S, S0, u, v, X, a, b); else S.d1(u, v, X, a, b); Vec3<P> N = cross(a, b); if (dim == 3) { P sg = P((double)sign), h(0.5), t(1 / 3.); N = N * sg; q[0] = dot(X, N) * t; for (int k = 0; k < 3; k++) { P x2 = X[k] * X[k] * N[k]; q[1 + k] = x2 * h; q[4 + k] = x2 * X[k] * t; } P xx = X.x * X.x * N.x * h; q[7] = xx * X.y; q[8] = xx * X.z; q[9] = X.y * X.y * N.y * h * X.z; } else { P A = norm(N); q[0] = A; for (int k = 0; k < 3; k++) { q[1 + k] = A * X[k]; q[4 + k] = A * X[k] * X[k]; } q[7] = A * X.x * X.y; q[8] = A * X.x * X.z; q[9] = A * X.y * X.z; } };
  for (auto &l : m.F[f].loops) for (auto &h : l) { const Nodes<P> &nd = nodes(C, E, h.e, fine); const auto &pn = nd.pn; V2 g0; double fm = 0.5; { int n = (int)m.E[h.e].poly.size(); if (n > 2) fm = m.E[h.e].pf[n / 2]; g0 = project(S0, E.b0().edge(h.e, fm)); }
    // chart coordinates from the middle outwards, each guided by its neighbour: an edge can go more than half around
    const int np = (int)pn.size() - 1; int km = 0; while (km + 1 < np && pn[km + 1] <= fm) km++;
    std::vector<std::array<P, NG>> U(np), W(np); auto place = [&](int k, int i, V2 &g) { const Vec3<P> &X = nd.X[k * NG + i]; Proj<P>::uv(S, S0, X, &g, U[k][i], W[k][i]); g = {val(U[k][i]), val(W[k][i])}; };
    { V2 g = g0; for (int k = km; k < np; k++) for (int i = 0; i < NG; i++) place(k, i, g); g = {val(U[km][0]), val(W[km][0])}; for (int k = km - 1; k >= 0; k--) for (int i = NG - 1; i >= 0; i--) place(k, i, g); }
    for (int k = 0; k < np; k++) { const auto &u = U[k], &v = W[k];
      if (!apex) { double z = 0; for (int i = 0; i < NG; i++) z = std::max(z, size_of(v[i] - v[0])); if (z < (!brk.empty() ? 1e-12 : S0.type == ST::Plane || S0.type == ST::Cone ? 1e-14 * m.E[h.e].len : 1e-14)) continue; }      // along a chart line v = const nothing is added
      for (int i = 0; i < NG; i++) { P du(0.0), dv(0.0); for (int j = 0; j < NG; j++) { du += u[j] * P(G.D[i][j]); dv += v[j] * P(G.D[i][j]); } P I[10], q[10]; for (auto &z : I) z = P(0.0);
        if (apex) { for (int j = 0; j < NG; j++) { P la(G.x[j]); integrand(u[i] * la, v[i] * la, q); for (int c = 0; c < 10; c++) I[c] += q[c] * P(G.x[j] * G.w[j]); } P w = (u[i] * dv - v[i] * du) * P(G.w[i] * (h.rev ? -1 : 1)); for (int c = 0; c < 10; c++) out[c] += I[c] * w; continue; }
        std::vector<P> b{P(ur)}; double ue = val(u[i]); if (!brk.empty()) { for (double z : brk) if (z > ur + 1e-12 && z < ue - 1e-12) b.push_back(P(z)); } else if (!plane) { const int n = S0.type == ST::Sphere ? 2 * fineu : fineu * std::max(1, (int)std::ceil(std::fabs(ue - ur) / 1.3)); for (int z = 1; z < n; z++) b.push_back(P(ur) + (u[i] - P(ur)) * P(double(z) / n)); } b.push_back(u[i]);
        for (size_t s = 0; s + 1 < b.size(); s++) { P L = b[s + 1] - b[s]; if (plane) { for (double x : {0.5 - 0.5 / std::sqrt(3.), 0.5 + 0.5 / std::sqrt(3.)}) { integrand(b[s] + L * P(x), v[i], q); P w = L * P(0.5); for (int c = 0; c < 10; c++) I[c] += q[c] * w; } continue; }      /* a cubic along the line */
          for (int j = 0; j < NG; j++) { integrand(b[s] + L * P(G.x[j]), v[i], q); P w = L * P(G.w[j]); for (int c = 0; c < 10; c++) I[c] += q[c] * w; } }
        P w = dv * P(G.w[i] * (h.rev ? -1 : 1)); for (int c = 0; c < 10; c++) out[c] += I[c] * w; } } }
  // sides of a NURBS patch that are one point (poles) belong to the outline in the chart
  if (S0.type == ST::Nurbs) for (auto &l : m.F[f].loops) for (size_t i = 0; i < l.size(); i++) {
    const HE &g = l[i], &n = l[(i + 1) % l.size()]; const V2 a = m.epoly_uv(si, g.e, g.rev).back(), b = m.epoly_uv(si, n.e, n.rev)[0]; std::vector<V2> q0; pole_corner(S0, a, b, q0); if (q0.empty() || std::fabs(b.v - a.v) < 1e-12) continue;
    const double lo = std::min(a.v, b.v), hi = std::max(a.v, b.v); std::vector<double> pv{lo}; for (double k : rough(*S0.kv, S0.pv)) if (k > lo + 1e-12 && k < hi - 1e-12) pv.push_back(k); pv.push_back(hi); pv = finer(pv, 2 * fine); std::vector<double> z{ur}; for (double k : brk) if (k > ur + 1e-12 && k < a.u - 1e-12) z.push_back(k); z.push_back(a.u);
    for (size_t c = 0; c + 1 < pv.size(); c++) for (int y = 0; y < NG; y++) { const double v = pv[c] + (pv[c + 1] - pv[c]) * G.x[y], w = (pv[c + 1] - pv[c]) * G.w[y] * (b.v > a.v ? 1 : -1); for (size_t k = 0; k + 1 < z.size(); k++) for (int j = 0; j < NG; j++) { P q[10]; integrand(P(z[k] + (z[k + 1] - z[k]) * G.x[j]), P(v), q); for (int e = 0; e < 10; e++) out[e] += q[e] * P(w * (z[k + 1] - z[k]) * G.w[j]); } } }
  // The ends of consecutive edges can move apart to first order where two edges end at one vertex by coincidence (two fillets that reach a sharp
  // edge at the same point). The faces move consistently there, but the outline has to be closed for the derivative.
  if constexpr (!std::is_same<P, double>::value) for (auto &l : m.F[f].loops) for (size_t i = 0; i < l.size(); i++) {
    const HE &a = l[i], &b = l[(i + 1) % l.size()]; const Vec3<P> A = E.edge(a.e, a.rev ? 0 : 1, true), B = E.edge(b.e, b.rev ? 1 : 0, true); if (varies(B.x - A.x) + varies(B.y - A.y) + varies(B.z - A.z) < 1e-9) continue;
    V2 g = project(S0, E.b0().edge(a.e, a.rev ? 0.02 : 0.98)); P u0, v0, u1, v1; Proj<P>::uv(S, S0, A, &g, u0, v0); g = {val(u0), val(v0)}; Proj<P>::uv(S, S0, B, &g, u1, v1); const double uu = val(u0), vv = val(v0); P du = u1 - u0, dv = v1 - v0; du = du - P(val(du)); dv = dv - P(val(dv)); P I[10], q[10]; for (auto &z : I) z = P(0.0);
    if (apex) { for (int j = 0; j < NG; j++) { integrand(P(uu * G.x[j]), P(vv * G.x[j]), q); for (int c = 0; c < 10; c++) I[c] += q[c] * P(G.x[j] * G.w[j]); } const P w = dv * P(uu) - du * P(vv); for (int c = 0; c < 10; c++) out[c] += I[c] * w; continue; }
    std::vector<double> z{ur}; for (double k : brk) if (k > ur + 1e-12 && k < uu - 1e-12) z.push_back(k); if (brk.empty() && !plane) for (int j = 1; j < 2 * fineu; j++) z.push_back(ur + (uu - ur) * 0.5 * j / fineu); z.push_back(uu);
    for (size_t k = 0; k + 1 < z.size(); k++) for (int j = 0; j < NG; j++) { integrand(P(z[k] + (z[k + 1] - z[k]) * G.x[j]), P(vv), q); for (int c = 0; c < 10; c++) I[c] += q[c] * P((z[k + 1] - z[k]) * G.w[j]); }
    for (int c = 0; c < 10; c++) out[c] += I[c] * dv; } }
template <class P> void edge_int(Cache<P> &C, Eval<P> &E, int e, P *out, int fine) { const Gauss &G = gs(); const Nodes<P> &nd = nodes(C, E, e, fine); for (size_t k = 0; k + 1 < nd.pn.size(); k++) { const Vec3<P> *X = &nd.X[k * NG]; for (int i = 0; i < NG; i++) { Vec3<P> d; for (int j = 0; j < NG; j++) d += X[j] * P(G.D[i][j]); P w = norm(d) * P(G.w[i]); out[0] += w; for (int c = 0; c < 3; c++) { out[1 + c] += w * X[i][c]; out[4 + c] += w * X[i][c] * X[i][c]; } out[7] += w * X[i].x * X[i].y; out[8] += w * X[i].x * X[i].z; out[9] += w * X[i].y * X[i].z; } } }
// Refinement per face (along its edges, along u) or edge: each direction is doubled until the integrals agree, on plain numbers;
// the derivatives use the result.
template <class F> std::array<int, 2> converge(F integrate, double L, int dim, int nd, double tol) {
  std::array<int, 2> k{1, 1}; bool done[2] = {false, nd < 2}; double before[2] = {0, 0}; const double p0 = std::pow(L, dim); auto at = [&](std::array<int, 2> q) { std::array<double, 10> a; a.fill(0); integrate(q, a.data()); return a; }; auto a = at(k);
  while (!done[0] || !done[1]) { std::array<int, 2> next = k; std::array<double, 10> last = a; for (int d = 0; d < 2; d++) { if (done[d]) continue; auto q = k; q[d] *= 2; const auto b = at(q); double e = 0; for (int c = 0; c < 10; c++) e = std::max(e, std::fabs(a[c] - b[c]) / (p0 * (c == 0 ? 1 : c < 4 ? L : L * L)));
      if (e < 1e-13) { done[d] = true; continue; } if (e < 1e-10 && e > before[d] / 10 && before[d] > 0) done[d] = true;      // edges with kinks converge slowly: not worth more
      before[d] = e; next[d] *= 2; last = b; if (e < tol || next[d] >= 32) done[d] = true; }      // the error falls by orders of magnitude at each doubling
    const bool both = next[0] != k[0] && next[1] != k[1]; k = next; if (!done[0] || !done[1]) a = both ? at(k) : last; }
  return k; }
const Model::Integral &known(const Model &m, int i, int dim, double L, Cache<double> &C) {      // dim: 1 edge, 2 area, 3 volume (outward = chart normal)
  auto &K = m.fint[dim - 1]; auto it = K.find(i); if (it != K.end() && L >= 0.5 * it->second.L) return it->second;      // the accuracy asked for is relative to the size of the body
  Eval<double> &E = m.ev(); Model::Integral r; r.fine = {1, 1}; r.L = L;
  if (dim == 1) r.fine = converge([&](const std::array<int, 2> &k, double *o) { edge_int(C, E, i, o, k[0]); }, L, 1, 1, 1e-12);
  else if (!plain(m, i)) { const ST t = m.surfs[m.F[i].surf].type; r.fine = converge([&](const std::array<int, 2> &k, double *o) { face_int(C, E, i, 1, dim, o, k[0], k[1]); }, L, dim, t != ST::Plane && t != ST::Apex ? 2 : 1, 1e-11); }
  r.q.fill(0); if (dim == 1) edge_int(C, E, i, r.q.data(), r.fine[0]); else face_int(C, E, i, 1, dim, r.q.data(), r.fine[0], r.fine[1]);
  return K[i] = r; }
template <class P> std::array<P, 10> all(Eval<P> &E, const Body &b, int dim) {
  std::array<P, 10> q; q.fill(P(0.0)); std::vector<int> f, e, v; collect(E.m, b, f, e, v); const Model &m = E.m; double L = m.bbox(b).diag(); static thread_local Cache<double> C0; C0.clear(); Cache<P> C;
  auto add = [&](int i, int sign) { const auto &k = known(m, i, dim, L, C0); if constexpr (std::is_same<P, double>::value) { for (int c = 0; c < 10; c++) q[c] += sign * k.q[c]; } else if (dim == 1) edge_int(C, E, i, q.data(), k.fine[0]); else face_int(C, E, i, sign, dim, q.data(), k.fine[0], k.fine[1]); };
  if (dim == 3) { for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) add(u.f, u.sign); }
  else for (int i : dim == 2 ? f : e) add(i, 1);
  if constexpr (std::is_same<P, double>::value) if (dim == 3) {      // the triangulated faces enclose the same volume up to their distance from the surfaces
    double w = 0, room = 0; V3 O; bool first = true; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) { const Facets &T = E.m.facets(u.f); if (first) O = T.x[0], first = false; double A = 0; for (auto &t : T.t) { const V3 n = cross(T.x[t[1]] - T.x[t[0]], T.x[t[2]] - T.x[t[0]]); A += 0.5 * norm(n); w += u.sign * dot(T.x[t[0]] - O, n) / 6; } double sag = T.dev; for (auto &l : E.m.F[u.f].loops) for (auto &h : l) sag = std::max(sag, E.m.E[h.e].sag); room += 3 * A * sag; }
    if (!(std::fabs(w - q[0]) <= room + 1e-6 * std::fabs(w) + 1e-9 * L * L * L)) throw std::runtime_error("the volume integral (" + std::to_string(q[0]) + ") disagrees with the triangulated faces (" + std::to_string(w) + "): a face is not described consistently"); }
  if (val(q[0]) != 0) for (int k = 1; k < 4; k++) q[k] = q[k] / q[0];
  return q; }
}  // namespace
Props props(Model &m, const Body &b, int dim) {
  Props R; auto a = all<double>(m.ev(), b, dim); R.v.assign(a.begin(), a.end()); auto p0 = m.pvals(); int np = (int)p0.size(); R.d.assign(10, std::vector<double>(np, 0));
  for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); for (int k = c; k < std::min(np, c + NP); k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev()); auto q = all<D8>(E, b, dim); for (int i = 0; i < 10; i++) for (int k = c; k < std::min(np, c + NP); k++) R.d[i][k] = q[i].d[k - c]; }
  return R; }
double shell_volume(Model &m, const std::vector<FaceUse> &sh) { double q[10] = {0}; Cache<double> C; for (auto &u : sh) face_int(C, m.ev(), u.f, u.sign, 3, q, 2, 2); return q[0]; }
}  // namespace sc
