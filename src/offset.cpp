// Offset of solids with unchanged topology: every surface moves along its outward normal by its own distance, and vertices
// and edges are solved again on the moved surfaces, so parameter derivatives stay exact. Used for shelling.
#include <functional>
#include <set>
#include "build.hpp"
namespace sc {
namespace {
E3 cvec(const V3 &a) { return E3(Expr(a.x), Expr(a.y), Expr(a.z)); }
[[noreturn]] void fail(const std::string &s) { throw std::invalid_argument("offset: " + s); }

// unit normal of an analytic surface at a point on it: away from the axis or centre; Su x Sv for planes
E3 axis_normal(const Surf<Expr> &s, const E3 &X) {
  E3 q = X - s.o;
  switch (s.type) {
    case ST::Plane: return unit(cross(s.ex, s.ey));
    case ST::Sphere: return unit(q);
    case ST::Cone: return (unit(q - s.ez * dot(q, s.ez)) - s.ez * s.b) * (Expr(1.0) / sqrt(Expr(1.0) + s.b * s.b));
    case ST::Apex: return unit(q - s.ez * dot(q, s.ez)) * cos(s.a) - s.ez * sin(s.a);
    case ST::Torus: return unit(q - unit(q - s.ez * dot(q, s.ez)) * s.a);
    default: fail("no axis normal for this face");
  }
}

V3 axis_normal(const Surf<double> &s, const V3 &X) {
  V3 q = X - s.o;
  switch (s.type) {
    case ST::Sphere: return unit(q);
    case ST::Cone: return unit(unit(q - s.ez * dot(q, s.ez)) - s.ez * s.b);
    case ST::Apex: { double c = std::cos(s.a), n = std::sin(s.a); return unit(unit(q - s.ez * dot(q, s.ez)) * c - s.ez * n); }
    case ST::Torus: return unit(q - unit(q - s.ez * dot(q, s.ez)) * s.a);
    default: return V3();
  }
}

// Continuation of clamped splines past their ends: the end knots move to a0 and b0 and every segment keeps its polynomial. The rows of
// the result are the weights of the old control points for the new ones (blossoms); inside the old range nothing changes.
std::vector<std::vector<double>> continued(int p, std::vector<double> &K, double a0, double b0) {
  const int n = (int)K.size() - p - 1; std::vector<std::vector<double>> W(n, std::vector<double>(n, 0.0)); for (int i = 0; i < n; i++) W[i][i] = 1;
  for (int end = 0; end < 2; end++) {
    std::vector<double> t = K; if (end) { std::reverse(t.begin(), t.end()); for (double &x : t) x = -x; } const double a = end ? -b0 : a0; if (!(a < t[p])) continue;
    std::vector<double> z = t; for (int i = 0; i <= p; i++) z[i] = a; auto V = W; auto at = [&](int i) { return end ? n - 1 - i : i; };
    for (int i = 0; i < p; i++) { std::vector<std::vector<double>> d; for (int j = 0; j <= p; j++) d.push_back(W[at(j)]); for (int q = 1; q <= p; q++) for (int j = p; j >= q; j--) { double f = (z[i + q] - t[j]) / (t[j + p + 1 - q] - t[j]); for (int c = 0; c < n; c++) d[j][c] = (1 - f) * d[j - 1][c] + f * d[j][c]; } V[at(i)] = d[p]; }
    W = V; if (end) { std::reverse(z.begin(), z.end()); for (double &x : z) x = -x; } K = z; }
  return W; }
// the same for given lengths past the ends; at most half an end segment for curved splines
void ends(int p, const std::vector<double> &K, double da, double db, double &a, double &b) { const int n = (int)K.size() - p - 1; if (p > 1) da = std::min(da, 0.5 * (K[p + 1] - K[p])), db = std::min(db, 0.5 * (K[n] - K[n - 1])); a = K[p] - da; b = K[n] + db; }
std::vector<E3> combine(const std::vector<std::vector<double>> &W, const std::vector<E3> &P, int off, int step) { std::vector<E3> r; for (auto &w : W) { E3 v(0, 0, 0); for (size_t j = 0; j < w.size(); j++) if (w[j] != 0) v = v + P[off + j * step] * Expr(w[j]); r.push_back(v); } return r; }
void extend(Curve<Expr> &c, const Curve<double> &C, double len) {                             // len at both ends
  auto K = *C.k; double a, b, sa = norm(C.d1(K[c.p])), sb = norm(C.d1(K[C.cp.size()])); if (!(sa > 0 && sb > 0) || !c.w.empty()) return; ends(c.p, K, len / sa, len / sb, a, b); auto W = continued(c.p, K, a, b); c.cp = combine(W, c.cp, 0, 1); c.k = std::make_shared<std::vector<double>>(K); }
void extend(Surf<Expr> &s, const Surf<double> &S, const std::array<double, 4> &len) {        // u0, u1, v0, v1
  const double u0 = (*S.ku)[S.pu], u1 = (*S.ku)[S.nu], v0 = (*S.kv)[S.pv], v1 = (*S.kv)[S.nv]; std::array<double, 4> d{0, 0, 0, 0};
  for (int k = 0; k < 4; k++) { if (!(len[k] > 0)) continue; double slow = 1e300; for (int i = 0; i <= 16; i++) { double z = i / 16.0; V3 X, a, b; S.d1(k == 0 ? u0 : k == 1 ? u1 : u0 + (u1 - u0) * z, k == 2 ? v0 : k == 3 ? v1 : v0 + (v1 - v0) * z, X, a, b); slow = std::min(slow, norm(k < 2 ? a : b)); } if (slow > 0) d[k] = len[k] / slow; }
  if (d[0] + d[1] + d[2] + d[3] == 0) return; const bool rat = !s.w.empty(); std::vector<E3> P = s.cp, Q; if (rat) for (size_t i = 0; i < P.size(); i++) { P[i] = P[i] * s.w[i]; Q.push_back(E3(s.w[i], Expr(0.0), Expr(0.0))); }
  auto Ku = *S.ku, Kv = *S.kv; double a, b; ends(s.pu, Ku, d[0], d[1], a, b); auto U = continued(s.pu, Ku, a, b); ends(s.pv, Kv, d[2], d[3], a, b); auto V = continued(s.pv, Kv, a, b);
  auto both = [&](std::vector<E3> &p) { for (int j = 0; j < s.nv; j++) { auto r = combine(U, p, j, s.nv); for (int i = 0; i < s.nu; i++) p[i * s.nv + j] = r[i]; } for (int i = 0; i < s.nu; i++) { auto r = combine(V, p, i * s.nv, 1); for (int j = 0; j < s.nv; j++) p[i * s.nv + j] = r[j]; } };
  both(P); if (rat) { both(Q); for (size_t i = 0; i < P.size(); i++) { if (!(val(Q[i].x) > 0)) return; s.w[i] = Q[i].x; P[i] = P[i] / Q[i].x; } }
  s.cp = P; s.ku = std::make_shared<std::vector<double>>(Ku); s.kv = std::make_shared<std::vector<double>>(Kv); s.grid.reset(); s.bez.reset(); }

struct Offset {
  Model &m; const Body &b; std::map<int, Expr> dist; double L, tol;
  std::map<std::pair<int, int>, int> smap;                  // (surface, outward side) -> moved surface
  Offset(Model &m_, const Body &b_, std::map<int, Expr> d) : m(m_), b(b_), dist(std::move(d)), L(m_.bbox(b_).diag()), tol(1e-7 * L) { for (auto &q : dist) dmax = std::max(dmax, std::fabs(val(q.second))); }

  bool open = false;                                        // a sheet with free edges instead of a closed shell
  std::map<int, int> bc, wall; std::map<int, int> nv, ne, nf; // sheets: moved free curves and side walls; results: new vertices, edges, faces

  double d(int f) const { return val(dist.at(f)); }

  // NURBS faces have to reach the moved sharp edges on their boundary: lengths past the four sides of the surfaces, and the largest
  std::map<int, std::array<bool, 4>> sides; std::map<int, std::array<double, 4>> grow; double longest = 0;
  void plan(const std::vector<FaceUse> &sh) {
    std::map<int, std::vector<FaceUse>> at; for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) at[h.e].push_back(u);
    for (auto &q : at) { if (q.second.size() != 2) continue; for (int k = 0; k < 2; k++) { const FaceUse f = q.second[k], g = q.second[1 - k]; const int si = m.F[f.f].surf; const auto &S = m.ev().surf(si); if (S.type != ST::Nurbs) continue;
        double len = 0; std::array<bool, 4> on{true, true, true, true}; const double u0 = (*S.ku)[S.pu], u1 = (*S.ku)[S.nu], v0 = (*S.kv)[S.pv], v1 = (*S.kv)[S.nv];
        for (double t : {0.0, 0.25, 0.5, 0.75, 1.0}) { V3 X = m.epoint(q.first, t); if (t > 0 && t < 1) { V2 c = project(S, X); on[0] &= c.u - u0 < 1e-7 * (u1 - u0); on[1] &= u1 - c.u < 1e-7 * (u1 - u0); on[2] &= c.v - v0 < 1e-7 * (v1 - v0); on[3] &= v1 - c.v < 1e-7 * (v1 - v0); }
          V3 a = outward(f.f, f.sign, X), b = outward(g.f, g.sign, X); double w = norm(cross(a, b)); if (w > 1e-6) len = std::max(len, 1.3 * std::fabs(d(g.f) - d(f.f) * dot(a, b)) / w + 0.1 * dmax); }
        longest = std::max(longest, len); for (int i = 0; i < 4; i++) if (on[i]) sides[si][i] = true; } }
    reach(longest); }
  void reach(double len) { longest = len; for (auto &q : sides) for (int i = 0; i < 4; i++) grow[q.first][i] = q.second[i] ? len : 0; }
  std::map<int, int> cont;                                  // surface -> the same continued past its boundary, without offset
  int base(int f) { const int si = m.F[f].surf; if (!grow.count(si)) return si; auto it = cont.find(si); if (it != cont.end()) return it->second; Surf<Expr> s = m.surfs[si]; const Surf<double> S = m.ev().surf(si); extend(s, S, grow[si]); return cont[si] = m.add_surf(s); }

  int surface(int f, int sign) {                            // sign: outward = sign * chart normal
    if (d(f) == 0) return m.F[f].surf;
    const int si = m.F[f].surf; const Surf<double> S = m.ev().surf(si); V2 uv = m.interior_uv(f); V3 X = S.eval<double>(uv.u, uv.v);
    int side = sign; if (S.type != ST::Plane && S.type != ST::Nurbs) side *= dot(S.normal(uv.u, uv.v), axis_normal(S, X)) > 0 ? 1 : -1;
    auto key = std::make_pair(si, side); auto it = smap.find(key); if (it != smap.end()) return it->second;
    Surf<Expr> s = m.surfs[si]; Expr e = dist.at(f) * double(side); double de = val(e);
    auto positive = [&](double r) { if (r < 1e-6 * L) fail("the distance is larger than a radius of curvature"); };
    switch (s.type) {
      case ST::Plane: s.o = s.o + unit(cross(s.ex, s.ey)) * e; break;
      case ST::Cone: s.a = s.a + e * sqrt(Expr(1.0) + s.b * s.b); positive(S.a + S.b * uv.v + de * std::sqrt(1 + S.b * S.b)); break;
      case ST::Sphere: s.a = s.a + e; positive(S.a + de); break;
      case ST::Torus: s.b = s.b + e; positive(S.b + de); break;
      case ST::Apex: s.o = s.o - s.ez * (e / sin(s.a)); break;
      case ST::Nurbs: regular(f, si, de); if (grow.count(si)) extend(s, S, grow[si]); s.off = s.hasoff ? s.off + e : e; s.hasoff = true; break;
    }
    s.grid.reset(); s.bez.reset(); return smap[key] = m.add_surf(s);
  }

  // distance to a surface; NURBS faces end at their boundary and are not continued along the tangent plane
  void meets(int s, const V3 &X, const char *msg) { const auto &S = m.ev().surf(s); if (S.type != ST::Nurbs) { if (std::fabs(sdist(S, X)) > tol) fail(msg); return; } V2 c = project(S, X); if (std::fabs(dot(S.normal(c.u, c.v), X - S.eval<double>(c.u, c.v))) > tol) fail(msg); if (norm(X - S.eval<double>(c.u, c.v)) > 3 * tol) fail("a NURBS face or a side wall ends before it reaches the moved sharp edge (it would have to be extended)"); }

  void onto(V3 &X, const std::vector<int> &su) {            // nearest point on all the surfaces
    for (int it = 0; it < 60; it++) {
      double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g;
      for (int s : su) { const auto &S = m.ev().surf(s); V2 c = project(S, X); V3 n = S.normal(c.u, c.v), r = X - S.eval<double>(c.u, c.v); if (!(dot(n, n) > 0.5)) continue; g += n * dot(n, r); for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; }
      pinv_solve(A, B); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z;
      X = X - h; if (norm(h) < 1e-15 * (L + norm(X))) break; }
    for (int s : su) meets(s, X, "the moved faces no longer meet (distance too large, or more than three faces at a corner)");
  }

  // Points X and outward unit normals N along an edge, interpolated with degree 9: X + d N is the edge moved by d and the surface
  // between two such curves is the wall of normals. Used for NURBS faces and for edges that are neither straight nor circular.
  struct Strip { int p; std::shared_ptr<std::vector<double>> K; std::vector<E3> X, N; };
  std::map<int, Strip> strips;
  bool general(int e, int f) const { const Edge &q = m.E[e]; const ST t = m.surfs[m.F[f].surf].type; if (q.curve < 0 || t == ST::Nurbs) return true; if (t == ST::Plane) return false; const auto &c = m.curves[q.curve]; return !(c.type == CT::Line || (c.type == CT::Ellipse && std::fabs(val(c.a) - val(c.b)) < 1e-12 * L)); }
  E3 normal(int f, int sign, const E3 &X) {                 // outward unit normal at a point on the face
    const int i = base(f); const Surf<double> S0 = m.ev().surf(i); if (S0.type != ST::Nurbs) { E3 n = axis_normal(m.surfs[i], X); return n * Expr(dot(val(n), outward(f, sign, val(X))) > 0 ? 1.0 : -1.0); }
    const Surf<Expr> S = m.surfs[i]; Expr u, v; Proj<Expr>::uv(S, S0, X, nullptr, u, v); return S.normal(u, v) * Expr((double)sign); }
  const Strip &strip(int e, int f, int sign) {
    auto it = strips.find(e); if (it != strips.end()) return it->second; const Edge q = m.E[e]; std::vector<double> br{0, 1}; const bool isect = q.curve < 0; const int p = 9; Curve<Expr> cx; double za = 0, zb = 1;
    if (!isect) { const Curve<double> c = m.ev().curve(q.curve); if (c.type == CT::Nurbs) { std::map<double, int> mu; for (double k : *c.k) mu[k]++; for (auto &k : mu) { double z = (k.first - q.t0) / (q.t1 - q.t0); if (z > 1e-9 && z < 1 - 1e-9 && c.p - k.second < 4) br.push_back(z); } } std::sort(br.begin(), br.end());
      if (longest > 0) { cx = m.curves[q.curve]; const double D = q.t1 - q.t0; if (c.type == CT::Nurbs) { extend(cx, c, longest); const auto &K = *cx.k; const double x = (K[cx.p] - q.t0) / D, y = (K[cx.cp.size()] - q.t0) / D; za = std::min(x, y); zb = std::max(x, y); } else { za = -longest / (norm(c.d1(q.t0)) * std::fabs(D)); zb = 1 + longest / (norm(c.d1(q.t1)) * std::fabs(D)); } } }
    const Curve<double> cd = cx.map([](const auto &v) { return val(v); }); const int bs = base(f);
    auto reached = [&](double z) { const auto &S = m.ev().surf(bs); const V3 X = cd.eval<double>(q.t0 + (q.t1 - q.t0) * z); V2 c = project(S, X); return norm(S.eval<double>(c.u, c.v) - X) < 1e-9 * L; };      // only where the face is continued too
    if (za < -1e-12 && reached(za)) br.insert(br.begin(), za); if (zb > 1 + 1e-12 && reached(zb)) br.push_back(zb); auto part = [&](double z) { return z < 0 || z > 1; };      // continued like the faces
    auto knots = [&](int n, std::vector<double> &u, std::vector<double> &K, std::vector<std::vector<double>> &inv) { u.clear(); for (int i = 0; i <= n; i++) u.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n); interp_matrix(u, p, K, inv); };
    // the fractions of an intersection edge are smooth between its guide points only: parameter z = the plane normal to a polynomial close to the edge
    Curve<double> g; if (isect) { std::vector<double> u, K; std::vector<std::vector<double>> inv; knots(p, u, K, inv); g.type = CT::Nurbs; g.p = p; g.k = std::make_shared<std::vector<double>>(K); for (auto &r : inv) { V3 v; for (int k = 0; k <= p; k++) v += m.epoint(e, u[k]) * r[k]; g.cp.push_back(v); } }
    auto frac = [&](double z) { if (!isect || z <= 0 || z >= 1) return z; V3 G = g.eval<double>(z), t = unit(g.d1(z)); auto h = [&](double x) { return dot(m.epoint(e, x) - G, t); }; double w = 0.05, a = std::max(0.0, z - w), b = std::min(1.0, z + w); while (h(a) > 0 && a > 0) a = std::max(0.0, a - (w *= 1.5)); while (h(b) < 0 && b < 1) b = std::min(1.0, b + (w *= 1.5));
      double ha = h(a), hb = h(b); if (!(ha <= 0 && hb >= 0)) fail("an edge bends too sharply to be moved"); int side = 0; for (int k = 0; k < 100 && b - a > 1e-15; k++) { double x = hb > ha ? (a * hb - b * ha) / (hb - ha) : 0.5 * (a + b); if (k % 8 == 7) x = 0.5 * (a + b); double hx = h(x); if (std::fabs(hx) < 1e-15 * L) return x; if (hx < 0) { a = x; ha = hx; if (side == -1) hb *= 0.5; side = -1; } else { b = x; hb = hx; if (side == 1) ha *= 0.5; side = 1; } } return 0.5 * (a + b); };
    int np = (int)br.size() - 1; auto at = [&](double z, V3 &X, V3 &N) { X = part(z) ? cd.eval<double>(q.t0 + (q.t1 - q.t0) * z) : m.epoint(e, frac(z)); const auto &S = m.ev().surf(bs); V2 c = project(S, X); N = S.normal(c.u, c.v) * double(sign); };
    std::vector<V3> nx; double last = 1e300; for (int n = 12;; n *= 2) { nx.clear(); std::vector<double> u, K; std::vector<std::vector<double>> inv; knots(n, u, K, inv); double err = 0;
      for (int k = 0; k < np; k++) { std::vector<V3> x(n + 1), y(n + 1); for (int i = 0; i <= n; i++) { at(br[k] + (br[k + 1] - br[k]) * u[i], x[i], y[i]); if (i || !k) nx.push_back(y[i]); } Curve<double> a; a.type = CT::Nurbs; a.p = p; a.k = std::make_shared<std::vector<double>>(K); Curve<double> b = a;
        for (auto &r : inv) { V3 v, w; for (int j = 0; j <= n; j++) v += x[j] * r[j], w += y[j] * r[j]; a.cp.push_back(v); b.cp.push_back(w); } for (int i = 0; i < n; i++) { double z = 0.5 * (u[i] + u[i + 1]); V3 X, N; at(br[k] + (br[k + 1] - br[k]) * z, X, N); err = std::max(err, norm(a.eval<double>(z) - X) / L); err = std::max(err, norm(b.eval<double>(z) - N) * dmax / L); } }
      const bool floor = err < 1e-8 && err > 0.1 * last; last = err; if (err > 1e-10 && !floor && n < 96) continue; if (err > 1e-8) fail("an edge bends too sharply to be moved");
      Strip r; r.p = p; std::vector<double> kv(p + 1, br[0]); for (int k = 0; k < np; k++) { for (double z : K) if (z > 0 && z < 1) kv.push_back(br[k] + (br[k + 1] - br[k]) * z); for (int j = 0; j < (k + 1 < np ? p : p + 1); j++) kv.push_back(br[k + 1]); } r.K = std::make_shared<std::vector<double>>(kv);
      std::vector<E3> x, y; std::vector<V3> T, D; for (int k = 0; k < np; k++) for (int i = k ? 1 : 0; i <= n; i++) { double z = i == 0 ? br[k] : i == n ? br[k + 1] : br[k] + (br[k + 1] - br[k]) * u[i], w = frac(z); x.push_back(z == 0 ? m.vexpr(q.v0) : z == 1 ? m.vexpr(q.v1) : part(z) ? cx.eval<Expr>(Expr(q.t0 + (q.t1 - q.t0) * z)) : m.eexpr(e, w)); if (isect) { V3 t = unit(g.d1(z)), c = m.etangent(e, w); T.push_back(t); D.push_back(c * (1 / dot(c, t))); } }
      if (isect) { auto drift = [&](size_t i) { E3 d = x[i] - cvec(val(x[i])); return dot(d, cvec(T[i])); }; const Expr a = drift(0), b = drift(n); for (int i = 1; i < n; i++) x[i] = x[i] + cvec(D[i]) * (a * Expr(1 - u[i]) + b * Expr(u[i]) - drift(i)); }     // variation along the edge: linear, not that of the guide points
      for (auto &X : x) y.push_back(normal(f, sign, X));
      for (size_t i = 0; i < x.size(); i++) if (!(norm(val(y[i]) - nx[i]) * dmax < 1e-8 * L)) fail("an edge cannot be moved: its normals are not consistent");
      for (auto *o : {&x, &y}) for (int k = 0; k < np; k++) for (int i = k ? 1 : 0; i <= n; i++) { auto &w = o == &x ? r.X : r.N; if (i == 0 || i == n) { w.push_back((*o)[k * n + i]); continue; } E3 v(0, 0, 0); for (int j = 0; j <= n; j++) if (std::fabs(inv[i][j]) > 1e-15) v = v + (*o)[k * n + j] * Expr(inv[i][j]); w.push_back(v); }
      return strips[e] = r; } }
  int gsign = 1;                                            // side of the second face in curve()
  double dmax = 0;                                          // largest distance
  int moved(const Strip &r, const Expr &h) { Curve<Expr> c; c.type = CT::Nurbs; c.p = r.p; c.k = r.K; for (size_t i = 0; i < r.X.size(); i++) c.cp.push_back(r.X[i] + r.N[i] * h); return m.add_curve(c); }

  // the offset of a NURBS face is regular while 1 + d k stays positive for both principal curvatures k
  void same_side(const Facets &F, const Surf<double> &S, const Surf<double> &O) {
    for (auto &c : F.uv) { V3 X, a, b, Y, p, q; S.d1(c.u, c.v, X, a, b); O.d1(c.u, c.v, Y, p, q); double aa = dot(a, a), ab = dot(a, b), bb = dot(b, b), D = aa * bb - ab * ab; if (!(D > 1e-12 * aa * bb)) continue; auto co = [&](const V3 &z, double &x, double &y) { double r = dot(z, a), t = dot(z, b); x = (r * bb - t * ab) / D; y = (t * aa - r * ab) / D; }; double A, B, C, E; co(p, A, B); co(q, C, E);
      double det = A * E - B * C, tr = A + E; if (det < 1e-3 || tr <= 0) fail("the distance is larger than the radius of curvature at " + where(X)); } }
  void regular(int f, int si, double de) { Surf<double> S = m.ev().surf(si), O = S; O.hasoff = true; O.off = S.off + de; O.grid.reset(); same_side(m.facets(f), S, O); }
  void regular_new(int f, const FaceUse &u) { double de = d(u.f) * u.sign; const Surf<double> S = m.ev().surf(m.F[f].surf); if (S.type != ST::Nurbs) return; Surf<double> B = S; B.off = S.off - de; B.hasoff = B.off != 0; B.grid.reset(); same_side(m.facets(f), B, S); }

  int curve(int e, int f, int g, int sf, int sg, int sign) {          // moved curve of an edge where the faces are tangent
    const Edge q = m.E[e]; if (std::fabs(d(f) - d(g)) > 1e-12 * L) fail("faces that join smoothly need the same distance (open or keep them together)");
    if (general(e, f) || general(e, g)) { int h = m.surfs[m.F[f].surf].type == ST::Nurbs ? g : f; int k = moved(strip(e, h, h == f ? sign : gsign), dist.at(h)); for (int i = 0; i < 5; i++) { V3 X = m.ev().curve(k).eval<double>(i / 4.0); if (std::fabs(sdist(m.ev().surf(sf), X)) > tol || std::fabs(sdist(m.ev().surf(sg), X)) > tol) fail("the faces at a smooth edge separate"); } return k; }
    int h = m.surfs[m.F[f].surf].type == ST::Plane || m.surfs[m.F[f].surf].type == ST::Cone ? f : g;
    const Surf<Expr> s = m.surfs[m.F[h].surf]; Curve<Expr> c = m.curves[q.curve]; const V3 n0 = out[h];
    const E3 S0 = c.type == CT::Ellipse ? c.o + c.ex * c.a : c.o + c.ex * Expr(0.5 * (q.t0 + q.t1)); const double side = dot(val(axis_normal(s, S0)), n0) > 0 ? 1 : -1;
    auto move = [&](const E3 &X) -> E3 { return X + axis_normal(s, X) * (dist.at(h) * side); };
    if (c.type == CT::Line) c.o = c.o + (move(S0) - S0);     // the normal is constant along it
    else if (c.type == CT::Ellipse && std::fabs(val(c.a) - val(c.b)) < 1e-12 * L) {
      E3 p = move(c.o + c.ex * c.a), r = move(c.o - c.ex * c.a); c.o = (p + r) * Expr(0.5); c.a = dot(p - r, c.ex) * Expr(0.5); c.b = c.a; }
    else fail("smooth edges must be straight or circular");
    int k = m.add_curve(c); const bool line = c.type == CT::Line; for (int i = line ? 2 : 0; i < (line ? 3 : 5); i++) { double t = q.t0 + (q.t1 - q.t0) * i / 4; V3 X = m.ev().curve(k).eval<double>(t); if (std::fabs(sdist(m.ev().surf(sf), X)) > tol || std::fabs(sdist(m.ev().surf(sg), X)) > tol) fail("the faces at a smooth edge separate"); }
    return k;
  }
  std::map<int, V3> out;                                    // outward normal of the face whose curve is being moved, at the start of the curve

  V3 outward(int f, int sign, const V3 &X) { const auto &S = m.ev().surf(m.F[f].surf); V2 c = project(S, X); return S.normal(c.u, c.v) * double(sign); }

  // outward normal of face k where curve() starts from: the start of a circle, the middle of a line
  void side_normal(int e, int k, int sign) {
    const Edge &q = m.E[e]; const auto &S = m.ev().surf(m.F[k].surf); if (q.curve < 0 || S.type == ST::Nurbs) return; const Curve<double> &c = m.ev().curve(q.curve);
    V3 X = c.eval<double>(c.type == CT::Ellipse ? 0.0 : 0.5 * (q.t0 + q.t1)), Y = m.epoint(e, 0.5); auto n = [&](const V3 &Z) { return S.type == ST::Plane ? unit(cross(S.ex, S.ey)) : axis_normal(S, Z); };
    out[k] = dot(n(Y), outward(k, sign, Y)) > 0 ? n(X) : n(X) * -1.0; }

  int free_curve(int e, int f, int sign) {                  // moved curve of a free edge of a sheet
    const Edge q = m.E[e]; if (general(e, f)) { const Strip &r = strip(e, f, sign); return d(f) == 0 && q.curve >= 0 ? q.curve : moved(r, dist.at(f)); } if (d(f) == 0) return q.curve;
    const Surf<Expr> S = m.surfs[m.F[f].surf];
    if (S.type == ST::Plane) { E3 h = unit(cross(S.ex, S.ey)) * (dist.at(f) * double(sign)); Curve<Expr> c = m.curves[q.curve]; c.o = c.o + h; for (auto &p : c.cp) p = p + h; return m.add_curve(c); }
    side_normal(e, f, sign); return curve(e, f, f, surface(f, sign), surface(f, sign), sign); }

  Solid run(const Solid &s) {
    std::map<int, int> sg, sf; std::map<int, std::vector<int>> ef; std::map<int, std::set<int>> vf, ve; Body one; one.solids = {s};
    for (auto &sh : s.shells) for (auto &u : sh) { sg[u.f] = u.sign; sf[u.f] = surface(u.f, u.sign); for (auto &l : m.F[u.f].loops) for (auto &h : l) { ef[h.e].push_back(u.f); for (int v : {m.E[h.e].v0, m.E[h.e].v1}) { vf[v].insert(u.f); ve[v].insert(h.e); } } }
    std::map<int, int> ec = bc; nv.clear(); ne.clear(); nf.clear();   // moved curves, vertices and edges
    for (auto &q : ef) { if (bc.count(q.first)) continue; if (q.second.size() != 2) fail("the solid is not manifold"); int f = q.second[0], g = q.second[1]; bool smooth = true; for (double t : {0.23, 0.61}) { V3 X = m.epoint(q.first, t), n = outward(f, sg[f], X), k = outward(g, sg[g], X); if (norm(cross(n, k)) > 1e-6) smooth = false; else if (dot(n, k) < 0) fail("faces meet at a zero angle"); }
      if (!smooth) continue; if (d(f) == 0 && d(g) == 0) { if (m.E[q.first].curve >= 0) ec[q.first] = m.E[q.first].curve; continue; }
      for (int k : {f, g}) side_normal(q.first, k, sg[k]);
      gsign = sg[g]; ec[q.first] = curve(q.first, f, g, sf[f], sf[g], sg[f]); }
    for (auto &q : vf) { int v = q.first; V3 X = m.V[v].x; int apex = -1; std::set<int> su, cu; bool still = true; for (int f : q.second) { su.insert(sf[f]); if (d(f) != 0) still = false; const auto &S = m.ev().surf(m.F[f].surf); if (S.type == ST::Apex && norm(X - S.o) < tol) apex = sf[f]; }
      if (still) { nv[v] = v; continue; }
      if (apex >= 0) { nv[v] = m.add_vertex(m.surfs[apex].o); continue; }
      bool free = false; for (int e : ve[v]) if (wall.count(e)) { free = true; su.insert(wall[e]); } else if (ec.count(e)) cu.insert(ec[e]);
      for (int e : ve[v]) if (strips.count(e)) free = true;
      if (free) { int h = -1; bool flat = true; V3 n0; for (int f : q.second) { V3 n = outward(f, sg[f], X); if (h < 0) n0 = n, h = f; else if (norm(n - n0) > 1e-6) flat = false; }
        if (flat) { E3 P = m.vexpr(v); for (int f : q.second) if (m.surfs[m.F[f].surf].type != ST::Nurbs) h = f; nv[v] = m.add_vertex(P + normal(h, sg[h], P) * dist.at(h)); continue; } }
      Vertex w; w.surfs.assign(su.begin(), su.end()); w.curves.assign(cu.begin(), cu.end()); w.x = X; for (int c : cu) { const auto &C = m.ev().curve(c); w.x = C.eval<double>(project(C, w.x)); }
      m.V.push_back(w); int i = (int)m.V.size() - 1; V3 Y = m.ev().vertex(i); m.V[i].x = Y;
      for (int k : su) meets(k, Y, "more than three faces meet at a corner and cannot all be moved, or the distance is too large"); for (int c : cu) { const auto &C = m.ev().curve(c); if (norm(C.eval<double>(project(C, Y)) - Y) > tol) fail("a corner with smooth edges cannot be moved"); }
      nv[v] = i; }
    for (auto &q : ef) { int e = q.first; const Edge E = m.E[e]; int f = q.second[0], g = q.second.back(), a = nv[E.v0], c = nv[E.v1]; if (d(f) == 0 && d(g) == 0 && a == E.v0 && c == E.v1) { ne[e] = e; continue; }
      const std::string small = "the distance is too large: the edge at " + where(m.epoint(e, 0.5)) + " vanishes"; if (norm(m.V[a].x - m.V[c].x) < tol && norm(m.V[E.v0].x - m.V[E.v1].x) > tol) fail(small); int id;
      if (ec.count(e)) { const auto &C = m.ev().curve(ec[e]); const bool gen = strips.count(e); double z0 = gen ? 0 : E.t0, z1 = gen ? 1 : E.t1, t0 = project(C, m.V[a].x, &z0), t1 = project(C, m.V[c].x, &z1); if ((t1 - t0) * (z1 - z0) <= 0) fail(small); id = m.add_edge(ec[e], a, c, t0, t1); }
      else { bool flat = m.surfs[sf[f]].type == ST::Plane && m.surfs[sf[g]].type == ST::Plane; std::vector<V3> p{m.V[a].x}; V3 da = m.V[a].x - m.V[E.v0].x, dc = m.V[c].x - m.V[E.v1].x;
        if (!flat) { int n = std::max(8, (int)E.poly.size() - 1); for (int i = 1; i < n; i++) { double t = double(i) / n; V3 X = m.epoint(e, t) + da * (1 - t) + dc * t; onto(X, {sf[f], sf[g]}); p.push_back(X); } }
        p.push_back(m.V[c].x); id = m.add_isect(sf[f], sf[g], a, c, p); }
      if (dot(m.etangent(id, 0.5), m.etangent(e, 0.5)) <= 0) fail(small); m.E[id].tags = E.tags; ne[e] = id; }
    Solid r; for (auto &sh : s.shells) { r.shells.emplace_back(); for (auto &u : sh) { std::vector<std::vector<HE>> lo; bool ch = sf[u.f] != m.F[u.f].surf; for (auto &l : m.F[u.f].loops) { lo.emplace_back(); for (auto h : l) { if (ne[h.e] != h.e) ch = true; lo.back().push_back({ne[h.e], h.rev}); } }
        int f = ch ? m.add_face(sf[u.f], lo, m.F[u.f].tags) : u.f; nf[u.f] = f; if (ch) uncrossed(f, u.f); if (ch && grow.count(m.F[u.f].surf) && d(u.f) != 0) regular_new(f, u); r.shells.back().push_back({f, u.sign}); } }
    check(s, sg); return r;
  }

  // in the middle of a narrow face the moved edges can run over each other, although all its corners are still in order
  void uncrossed(int f, int old) {
    try { m.facets(f); return; } catch (const std::runtime_error &) {}
    std::vector<std::vector<V2>> P; for (auto &l : m.F[f].loops) for (auto &h : l) P.push_back(m.epoly_uv(m.F[f].surf, h.e, h.rev));
    for (size_t a = 0; a < P.size(); a++) for (size_t b = 0; b < a; b++) for (size_t i = 0; i + 1 < P[a].size(); i++) for (size_t j = 0; j + 1 < P[b].size(); j++) {
      const V2 p = P[a][i], r = P[a][i + 1] - p, q = P[b][j], s = P[b][j + 1] - q; const double D = cross2(r, s), t = cross2(q - p, s) / D, u = cross2(q - p, r) / D;
      if (t > 1e-9 && t < 1 - 1e-9 && u > 1e-9 && u < 1 - 1e-9) { const V2 c = p + r * t; fail("the distance is too large: the edges of a narrow face run over each other at " + where(m.ev().surf(m.F[f].surf).eval<double>(c.u, c.v))); } }
    const V2 c = m.interior_uv(old); fail("the distance is too large for the face at " + where(m.ev().surf(m.F[old].surf).eval<double>(c.u, c.v))); }

  // a true offset keeps its distance from every original face; sampled at the facet nodes of the moved faces
  void check(const Solid &s, const std::map<int, int> &sg) {
    int dir = 0; for (auto &q : sg) if (d(q.first) != 0) { int k = d(q.first) > 0 ? 1 : -1; if (dir && k != dir) return; dir = k; }
    auto collide = [](const V3 &X) { fail("the distance is too large: moved faces run into each other at " + where(X)); }; double eps = 1e-6 * L;
    for (auto &q : nf) { if (q.first == q.second) continue; const Facets &F = m.facets(q.second); std::vector<V3> P = F.x; for (auto &t : F.t) P.push_back((F.x[t[0]] + F.x[t[1]] + F.x[t[2]]) * (1 / 3.0)); if (!open && d(q.first) != 0) { V2 c = m.interior_uv(q.second); const V3 X = m.ev().surf(m.F[q.second].surf).eval<double>(c.u, c.v); if (m.classify(s, X, tol) != -dir) collide(X); }
      for (auto &g : sg) { double t = std::fabs(d(g.first)); if (t == 0) continue; BBox B = m.fbox(g.first); B.grow(t); const auto &S = m.ev().surf(m.F[g.first].surf);
        for (auto &X : P) { if (!B.has(X)) continue; V2 uv; bool in = true; double r = std::fabs(sdist(S, X, &uv, &in)); if (r < t - eps - 2 * F.dev && in && m.locate(g.first, S.eval<double>(uv.u, uv.v), uv, tol) > 0) collide(X); } } }
  }
};
}  // namespace

Body mk_offset(Model &m, const Body &b, const std::map<int, Expr> &d) { if (b.solids.empty()) fail("a solid is needed"); Offset o(m, b, d); Body r; for (auto &s : b.solids) for (auto &h : s.shells) o.plan(h); for (auto &s : b.solids) r.solids.push_back(o.run(s)); return r; }

// Wall between a solid and its offset by h (< 0: inwards). At every open face the wall ends in rings between the loops of the face
// and the moved ones, so no Boolean is needed as long as the open faces are flat and do not touch each other; else has = false.
Body mk_shell(Model &m, const Body &b, const Expr &h, const std::vector<int> &open, bool &has) {
  std::set<int> op(open.begin(), open.end()), seen; has = !open.empty() && !b.solids.empty(); Body r; if (!has) return r;
  for (auto &s : b.solids) { bool any = false; for (auto &sh : s.shells) for (auto &u : sh) { if (!op.count(u.f)) continue; any = true; if (m.surfs[m.F[u.f].surf].type != ST::Plane) has = false; for (auto &l : m.F[u.f].loops) { std::set<int> v; for (auto &q : l) v.insert(m.E[q.e].v0), v.insert(m.E[q.e].v1); for (int i : v) if (!seen.insert(i).second) has = false; } } if (!any) has = false; }
  if (!has) return r; std::map<int, Expr> d; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) d[u.f] = op.count(u.f) ? Expr(0.0) : h;
  Offset o(m, b, d); for (auto &s : b.solids) for (auto &sh : s.shells) o.plan(sh);
  for (auto &s : b.solids) { o.run(s); std::vector<int> all;
    for (auto &sh : s.shells) for (auto &u : sh) { if (!op.count(u.f)) { all.push_back(u.f); all.push_back(o.nf[u.f]); continue; }
      const Face F = m.F[u.f]; for (auto &l : F.loops) { std::vector<HE> k; for (auto &q : l) k.push_back({o.ne[q.e], q.rev}); all.push_back(m.add_face(F.surf, {l, k}, F.tags)); } }
    Body t = mk_solid(m, all); r.solids.insert(r.solids.end(), t.solids.begin(), t.solids.end()); }
  return r; }

// The same surface continued by len past every side that is neither closed nor degenerate.
int continued_surface(Model &m, int si, double len) {
  Surf<Expr> s = m.surfs[si]; const Surf<double> S = m.ev().surf(si); if (S.type != ST::Nurbs) return si; const double u0 = (*S.ku)[S.pu], u1 = (*S.ku)[S.nu], v0 = (*S.kv)[S.pv], v1 = (*S.kv)[S.nv]; double size = 0, gu = 0, gv = 0, l[4] = {0, 0, 0, 0}; const V3 O = S.eval<double>(u0, v0);
  for (int i = 0; i <= 8; i++) { const double u = u0 + (u1 - u0) * i / 8, v = v0 + (v1 - v0) * i / 8; const V3 q[4] = {S.eval<double>(u0, v), S.eval<double>(u1, v), S.eval<double>(u, v0), S.eval<double>(u, v1)}; const V3 q0[4] = {S.eval<double>(u0, v0), S.eval<double>(u1, v0), S.eval<double>(u0, v0), S.eval<double>(u0, v1)}; for (int k = 0; k < 4; k++) l[k] = std::max(l[k], norm(q[k] - q0[k])), size = std::max(size, norm(q[k] - O)); gu = std::max(gu, norm(q[0] - q[1])); gv = std::max(gv, norm(q[2] - q[3])); }
  std::array<double, 4> x; for (int k = 0; k < 4; k++) x[k] = l[k] > 1e-6 * size && (k < 2 ? gu : gv) > 1e-6 * size ? len : 0;
  extend(s, S, x); return m.add_surf(s); }
// Surface of the normals along a smooth edge, from -h to h.
Surf<Expr> normal_wall(Model &m, const Body &b, int e, int f, int sign, double h) {
  std::map<int, Expr> d; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) d[u.f] = Expr(0.0); Offset o(m, b, d); o.dmax = h; const auto &r = o.strip(e, f, sign);
  Surf<Expr> w; w.type = ST::Nurbs; w.pu = r.p; w.pv = 1; w.nu = (int)r.X.size(); w.nv = 2; w.ku = r.K; w.kv = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 1, 1}); for (size_t i = 0; i < r.X.size(); i++) for (double z : {-h, h}) w.cp.push_back(r.X[i] + r.N[i] * Expr(z)); return w; }

// Solids between the offsets lo and hi of connected sheets; the side walls consist of normals of the sheet.
Body mk_thicken(Model &m, const Body &b, const Expr &lo, const Expr &hi) {
  if (!b.solids.empty() || b.faces.empty()) throw std::invalid_argument("thicken: a sheet is needed (for solids use shell or offset)");
  if (!(val(hi) > val(lo))) throw std::invalid_argument("thicken: the thickness must be positive");
  std::map<int, std::vector<std::pair<int, bool>>> at; for (int f : b.faces) for (auto &l : m.F[f].loops) for (auto &h : l) at[h.e].push_back({f, h.rev});
  for (auto &q : at) if (q.second.size() > 2) throw std::invalid_argument("thicken: more than two faces share an edge; thicken the parts separately and fuse them");
  std::map<int, int> sg; Body r;
  for (int f0 : b.faces) {
    if (sg.count(f0)) continue;
    Solid s; s.shells.emplace_back(); std::vector<int> st{f0}; sg[f0] = 1; std::set<int> es;
    while (!st.empty()) { int f = st.back(); st.pop_back(); s.shells[0].push_back({f, sg[f]});
      for (auto &l : m.F[f].loops) for (auto &h : l) { es.insert(h.e); for (auto &o : at[h.e]) { if (o.first == f) continue; int k = o.second == h.rev ? -sg[f] : sg[f]; auto it = sg.find(o.first); if (it == sg.end()) sg[o.first] = k, st.push_back(o.first); else if (it->second != k) throw std::invalid_argument("thicken: the sheet is one-sided"); } } }
    std::map<int, Expr> dl, dh; for (auto &u : s.shells[0]) dl[u.f] = lo, dh[u.f] = hi;
    Offset A(m, b, dl), B(m, b, dh); A.open = B.open = true; for (auto *o : {&A, &B}) o->plan(s.shells[0]); { const double reach = std::max(A.longest, B.longest); A.reach(reach); B.reach(reach); } std::vector<int> free; for (auto &u : s.shells[0]) A.surface(u.f, u.sign), B.surface(u.f, u.sign); for (int e : es) if (at[e].size() == 1) free.push_back(e);
    if (free.empty()) throw std::invalid_argument("thicken: the sheet is closed; make a solid and use shell");
    for (int e : es) if (at[e].size() == 1) { int f = at[e][0].first; A.dmax = B.dmax = std::max(A.dmax, B.dmax); A.bc[e] = A.free_curve(e, f, sg[f]); B.strips = A.strips; B.bc[e] = B.free_curve(e, f, sg[f]); }
    for (int e : free) { const Edge q = m.E[e]; const Curve<Expr> c = m.curves[A.bc[e]], k = m.curves[B.bc[e]]; Surf<Expr> w;
      if (A.strips.count(e)) { const auto &r = A.strips[e]; w.type = ST::Nurbs; w.pu = r.p; w.pv = 1; w.nu = (int)r.X.size(); w.nv = 2; w.ku = r.K; w.kv = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 1, 1}); for (size_t i = 0; i < r.X.size(); i++) for (const Expr *h : {&lo, &hi}) w.cp.push_back(r.X[i] + r.N[i] * *h); }
      else if (c.type == CT::Line) { w.type = ST::Plane; w.o = c.o; w.ex = c.ex; w.ey = k.o - c.o; }
      else if (c.type == CT::Ellipse && std::fabs(val(c.a) - val(c.b)) < 1e-12 * A.L) { E3 ez = cross(c.ex, c.ey); Expr h = dot(k.o - c.o, ez); w.o = c.o; w.ex = c.ex; w.ey = c.ey;
        if (std::fabs(val(h)) < 1e-12 * A.L) w.type = ST::Plane;
        else { w.type = ST::Cone; w.ez = ez; w.a = c.a; w.b = c.a.i == k.a.i && c.a.c == k.a.c ? Expr(0.0) : (k.a - c.a) / h; w.u0 = std::min(q.t0, q.t1); w.u1 = std::max(q.t0, q.t1); w.v0 = std::min(0.0, val(h)); w.v1 = std::max(0.0, val(h)); } }
      else { Body one; one.edges = {m.add_edge(A.bc[e], m.add_vertex(c.eval<Expr>(Expr(q.t0))), m.add_vertex(c.eval<Expr>(Expr(q.t1))), q.t0, q.t1)}; E3 h = c.type == CT::Nurbs ? k.cp[0] - c.cp[0] : k.o - c.o; w = m.surfs[m.F[mk_extrude(m, one, h).faces[0]].surf]; }
      A.wall[e] = B.wall[e] = m.add_surf(w); }
    A.run(s); B.run(s);
    std::map<int, int> up; auto post = [&](int v) { auto it = up.find(v); if (it != up.end()) return it->second; int a = A.nv[v], c = B.nv[v]; Curve<Expr> k; k.type = CT::Line; k.o = m.vexpr(a); k.ex = m.vexpr(c) - k.o; return up[v] = m.add_edge(m.add_curve(k), a, c, 0, 1); };
    std::vector<int> all;
    for (auto *o : {&A, &B}) for (auto &u : s.shells[0]) { m.F.push_back(Face(m.F[o->nf[u.f]])); all.push_back((int)m.F.size() - 1); m.F.back().tags.push_back(o == &A ? "below" : "above"); }
    for (int e : free) { const Edge q = m.E[e]; int p0 = post(q.v0), p1 = post(q.v1); for (int p : {p0, p1}) if (std::fabs(sdist(m.ev().surf(A.wall[e]), m.epoint(p, 0.5))) > A.tol) fail("the side walls do not fit together at a corner");
      all.push_back(m.add_face(A.wall[e], {{{A.ne[e], false}, {p1, false}, {B.ne[e], true}, {p0, true}}}, {"side"})); }
    Body t = mk_solid(m, all); r.solids.insert(r.solids.end(), t.solids.begin(), t.solids.end());
  }
  return r;
}
}  // namespace sc
