// Booleans by general fuse: all interferences -> split edges -> section edges -> split faces -> cells -> selection.
#include "distance.hpp"
#include "build.hpp"
#include <functional>
#include <iterator>
#include <set>
#include <unordered_set>
namespace sc {
namespace {
struct Piece { int e; bool rev; };
struct GF {
  Model &m; double tol, diag; std::vector<Solid> solids; std::vector<int> sarg;       // all solids with their argument
  std::vector<int> F[2], E[2], V[2]; std::vector<int> sheets[2], wires[2];
  std::map<int, int> rep;                                                              // merged vertices
  std::map<int, std::map<int, double>> ev;                                             // edge -> vertex -> fraction
  std::map<int, std::set<int>> onF;                                                    // face -> vertices on it (interior or boundary)
  std::map<int, std::vector<Piece>> split; std::vector<int> pieces; std::map<std::pair<int, int>, std::vector<int>> pkey;
  std::map<int, std::set<int>> inner;                                                  // face -> pieces inside it
  std::map<int, std::vector<int>> fsplit; std::map<int, std::pair<int, int>> sd;       // face -> split faces; split face -> (representative, relative sign)
  double noise = 0, fine = 0;                                                          // rounding of a distance; half widths below this are no width: the surfaces touch
  BoxTree ET[2]; std::map<int, std::set<int>> border;                                  // edges of an argument with their tolerance; face -> pieces on its outline
  std::map<int, V3> sample;                                                            // a point inside each face
  explicit GF(Model &m_) : m(m_) {}
  void trees() { for (int a = 0; a < 2; a++) { std::vector<BBox> b; for (int e : E[a]) { b.push_back(m.E[e].box); b.back().grow(m.E[e].sag * 2 + tol); } ET[a] = BoxTree(b); } }
  int R(int v) { auto it = rep.find(v); return it == rep.end() ? v : it->second; }
  const Surf<double> &S(int f) { return m.ev().surf(m.F[f].surf); }

  int new_vertex(const V3 &X, const std::vector<int> &cu, const std::vector<int> &su) { Vertex v; v.x = X; v.curves = cu; v.surfs = su; m.V.push_back(v); int i = (int)m.V.size() - 1; m.ev(); return i; }
  void constraints(int e, std::vector<int> &c, std::vector<int> &s) { const Edge &q = m.E[e]; if (q.curve >= 0) c.push_back(q.curve); else { s.push_back(q.s1); s.push_back(q.s2); } }

  void vertices() {
    std::vector<int> all; for (int a = 0; a < 2; a++) for (int v : V[a]) all.push_back(v); std::sort(all.begin(), all.end()); all.erase(std::unique(all.begin(), all.end()), all.end());
    std::sort(all.begin(), all.end(), [&](int a, int b) { return m.V[a].x.x < m.V[b].x.x; }); std::vector<int> par(all.size()); for (size_t i = 0; i < par.size(); i++) par[i] = (int)i;
    std::function<int(int)> fd = [&](int i) { return par[i] == i ? i : par[i] = fd(par[i]); };
    for (size_t i = 0; i < all.size(); i++) for (size_t j = i + 1; j < all.size() && m.V[all[j]].x.x - m.V[all[i]].x.x <= tol; j++) if (norm(m.V[all[i]].x - m.V[all[j]].x) <= tol) par[fd((int)j)] = fd((int)i);
    std::map<int, std::vector<int>> g; for (size_t i = 0; i < all.size(); i++) g[fd((int)i)].push_back(all[i]);
    for (auto &q : g) { if (q.second.size() < 2) continue; int r = -1; for (int v : q.second) if (m.V[v].pt >= 0 && (r < 0 || v < r)) r = v;
      if (r < 0) { std::set<int> c, s; for (int v : q.second) { c.insert(m.V[v].curves.begin(), m.V[v].curves.end()); s.insert(m.V[v].surfs.begin(), m.V[v].surfs.end()); } r = new_vertex(m.V[q.second[0]].x, {c.begin(), c.end()}, {s.begin(), s.end()}); }
      for (int v : q.second) rep[v] = r; } }
  bool has_end(int e, int v) { return R(m.E[e].v0) == v || R(m.E[e].v1) == v; }
  void vertex_on_edges(int v, int arg) {       // register v on every edge of the argument passing through it
    const V3 X = m.V[v].x; for (int ie : ET[arg].at(X)) { const int e = E[arg][ie]; if (has_end(e, v)) continue; double f, d = m.eproject(e, X, f); if (d <= tol && f > 0 && f < 1) ev[e][v] = f; } }
  int known_near(int e, const V3 &X, double t) { for (int v : {R(m.E[e].v0), R(m.E[e].v1)}) if (norm(m.V[v].x - X) <= t) return v; auto it = ev.find(e); if (it != ev.end()) for (auto &q : it->second) if (norm(m.V[q.first].x - X) <= t) return q.first; return -1; }
  // Does a point of the faces fs, closer than the tolerance to the surface of g, lie on g? Where g is nearly parallel to one of the faces, their common curve is far away from the
  // point although g is near: the point is then above or below g. It lies on g if the curve is near, or if the two faces are the same within the tolerance wherever they overlap.
  std::map<std::pair<int, int>, bool> same_; std::unordered_map<int, std::vector<int>> ef_[2], vf_[2]; bool adj_ = false;
  void adjacency() { if (adj_) return; adj_ = true; for (int a = 0; a < 2; a++) { for (int f : F[a]) for (auto &l : m.F[f].loops) for (auto &h : l) { auto &q = ef_[a][h.e]; if (std::find(q.begin(), q.end(), f) == q.end()) q.push_back(f); }
      for (auto &q : ef_[a]) { auto put = [&](int v) { auto &w = vf_[a][v]; for (int f : q.second) if (std::find(w.begin(), w.end(), f) == w.end()) w.push_back(f); }; put(R(m.E[q.first].v0)); put(R(m.E[q.first].v1)); auto it = ev.find(q.first); if (it != ev.end()) for (auto &z : it->second) put(z.first); } } }
  bool coincide(int f, int g) {
    if (f > g) std::swap(f, g); auto it = same_.find({f, g}); if (it != same_.end()) return it->second; int n = 0; bool ok = true;
    auto look = [&](int p, int q, const V3 &X) { V2 c; bool in; const double d = sdist(S(q), X, &c, &in); if (!in || std::fabs(d) > 0.1 * diag || m.locate(q, S(q).eval<double>(c.u, c.v), c, tol) < 0) return; n++; if (std::fabs(d) > 2 * tol) { ok = false; return; } const V2 e = project(S(p), X); if (norm(cross(S(p).normal(e.u, e.v), S(q).normal(c.u, c.v))) > 1e-2) ok = false; };
    for (int k = 0; k < 2 && ok; k++) { const int p = k ? g : f, q = k ? f : g; for (auto &l : m.F[p].loops) for (auto &h : l) for (double t : {0.0, 0.25, 0.5, 0.75}) if (ok) look(p, q, m.epoint(h.e, t)); if (ok) look(p, q, smp(p)); if (ok && !m.flat(p)) for (auto &X : m.facets(p).x) { if (!ok) break; look(p, q, X); } }
    return same_[{f, g}] = ok && n > 0; }
  // any: one common curve beside the place is enough. An edge with both ends on g that runs beside the curve of one of its faces with g takes the place of this curve.
  bool lies(const V3 &X, const std::vector<int> &fs, int g, double d, const V2 &uv, bool any = false) {
    if (std::fabs(d) <= noise) return true; const V3 n = S(g).normal(uv.u, uv.v); for (int f : fs) { const V2 c = project(S(f), X); const V3 k = S(f).normal(c.u, c.v); if (!(dot(k, k) > 0.5) || !(dot(n, n) > 0.5)) continue; const bool on = std::fabs(d) <= 10 * tol * norm(cross(n, k)) || coincide(f, g); if (on == any) return any; } return !any; }
  void add_vertex_everywhere(int v) { vertex_on_edges(v, 0); vertex_on_edges(v, 1); }

  // Points where two curved faces touch and still cross each other, as equal cylinders do or a cylinder that touches a sphere from inside: two curves meet there, so the
  // point has to be a vertex. It is a stationary point of the distance of one surface from the other, where the distance is zero. The four ways out are the directions
  // in which both surfaces have the same curvature.
  bool crossing_touch(int f, int g, const V3 &X, std::vector<V3> &ways) {
    ways.clear(); const auto &A = S(f), &B = S(g); const V2 p = project(A, X), q = project(B, X); const V3 n = A.normal(p.u, p.v), k = B.normal(q.u, q.v); if (!(dot(n, n) > 0.5 && dot(k, k) > 0.5) || norm(cross(n, k)) > 1e-5) return false;
    const V3 a = unit(cross(n, std::fabs(n.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b = cross(n, a); const double h = 1e-3 * std::min(m.fbox(f).diag(), m.fbox(g).diag());
    auto H = [&](const V3 &t) { double r = 0; for (double z : {-h, h}) { const V3 Y = X + t * z; const V2 c = project(A, Y, &p); r += sdist(B, A.eval<double>(c.u, c.v), nullptr, nullptr, &q); } return r / (h * h); };      // second derivative of the distance
    const double x = H(a), y = H(b), z = H((a + b) * std::sqrt(0.5)) - 0.5 * (x + y), mean = 0.5 * (x + y), d = std::hypot(0.5 * (x - y), z), l1 = mean + d, l2 = mean - d; if (!(l1 > 1e-3 * d && l2 < -1e-3 * d) || !(d * h * h > 1e-12 * diag)) return false;
    const double w = 0.5 * std::atan2(z, 0.5 * (x - y)), c = std::sqrt(-l2 / (l1 - l2)), e = std::sqrt(l1 / (l1 - l2)); const V3 u = a * std::cos(w) + b * std::sin(w), v = b * std::cos(w) - a * std::sin(w); for (double i : {-1., 1.}) for (double j : {-1., 1.}) ways.push_back(u * (i * c) + v * (j * e)); return true; }
  // Stationary points of the distance of a surface A from another one B, inside of both faces. Where the distance is zero the surfaces touch, or cross in a vertex (crossing_touch).
  // Where it is not, but the surfaces bend back through each other, a closed curve surrounds the point: `loops` keeps a point of it. Every closed curve inside a face surrounds
  // such a point, so none is missed however small it is.
  std::map<std::pair<int, int>, std::vector<std::pair<V3, double>>> loops, necks; std::vector<int> made;      // necks: places where two branches of a curve nearly meet and turn away from each other
  void stationary(int f, int g, const V3 &X, double limit) {
    const auto &A = S(f), &B = S(g); const V2 c = project(A, X); V2 q; bool in; const double d = sdist(B, X, &q, &in); if (!in || !(std::fabs(d) <= limit) || m.locate(f, X, c, tol) < 0 || m.locate(g, B.eval<double>(q.u, q.v), q, tol) < 0) return;
    const V3 n = A.normal(c.u, c.v), k = B.normal(q.u, q.v);
 if (!(dot(n, n) > 0.5 && dot(k, k) > 0.5) || norm(cross(n, k)) > 1e-5) return;
    const V3 a = unit(cross(n, std::fabs(n.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b = cross(n, a); auto D = [&](const V3 &t, double r) { const V3 Y = X + t * r; const V2 z = project(A, Y, &c); return sdist(B, A.eval<double>(z.u, z.v), nullptr, nullptr, &q); };
    const double h = 1e-3 * std::min(m.fbox(f).diag(), m.fbox(g).diag()); auto H = [&](const V3 &t) { return (D(t, h) + D(t, -h) - 2 * d) / (h * h); }; const double x = H(a), y = H(b), z = H((a + b) * std::sqrt(0.5)) - 0.5 * (x + y), mean = 0.5 * (x + y), e = std::hypot(0.5 * (x - y), z), l1 = mean + e, l2 = mean - e, top = std::max(std::fabs(l1), std::fabs(l2));
    if (!(top * h * h > 1e-13 * diag)) return; const double w = std::sqrt(2 * std::fabs(d) / top);
    if (l1 * l2 < 0) { if (w > fine) { if (w < 0.1 * std::sqrt(std::min(std::fabs(l1), std::fabs(l2)) / top) / top) necks[{std::min(f, g), std::max(f, g)}].push_back({X, w}); return; } int v = -1; for (int i : made) if (norm(m.V[i].x - X) <= 10 * tol) v = i; for (int s = 0; s < 2 && v < 0; s++) for (int i : V[s]) if (norm(m.V[R(i)].x - X) <= 10 * tol) { v = R(i); break; }
      if (v < 0) { std::vector<V3> ways; if (!crossing_touch(f, g, X, ways)) return; v = new_vertex(X, {}, {m.F[f].surf, m.F[g].surf}); made.push_back(v); add_vertex_everywhere(v); } onF[f].insert(v); onF[g].insert(v); return; }
    if (w <= fine || d * l1 >= 0 || std::min(std::fabs(l1), std::fabs(l2)) < 1e-6 * top) return;
    const double t = 0.5 * std::atan2(z, 0.5 * (x - y)); const V3 u = std::fabs(l1) >= std::fabs(l2) ? a * std::cos(t) + b * std::sin(t) : b * std::cos(t) - a * std::sin(t);      // the shortest way to the curve
    for (double s : {1., -1.}) { double lo = 0, hi = 1.2 * w; int k = 0; while (k < 12 && (D(u, s * hi) > 0) == (d > 0)) hi *= 1.5, k++; if (k == 12) continue; for (k = 0; k < 60; k++) { const double r = 0.5 * (lo + hi); ((D(u, s * r) > 0) == (d > 0) ? lo : hi) = r; } const V2 e2 = project(A, X + u * (s * hi), &c); auto &l = loops[{std::min(f, g), std::max(f, g)}]; l.push_back({A.eval<double>(e2.u, e2.v), w}); break; } }
  // Points of A with a common normal, in closed form for planes, cylinders, cones, spheres and tori with a centre or one common perpendicular; false if there is none.
  bool common_normals(const Surf<double> &A, const Surf<double> &B, std::vector<V3> &P) const {
    auto pipe = [](const Surf<double> &Q) { return Q.type == ST::Cone && Q.b == 0; }; if (A.type == ST::Sphere || B.type == ST::Sphere) {
      const bool ball = A.type == ST::Sphere; const Surf<double> &K = ball ? A : B, &Q = ball ? B : A; const V3 c = K.o; std::vector<V3> n;      // directions from the centre to the feet on Q
      if (Q.type == ST::Plane) n.push_back(Q.normal(0, 0)); else if (Q.type == ST::Sphere) { if (norm(Q.o - c) < noise) return true; n.push_back(unit(Q.o - c)); } else if (Q.type == ST::Nurbs) return false;
      else { const V3 z = unit(Q.ez), r = c - Q.o, o = r - z * dot(r, z); if (norm(o) < noise) return true; const V3 e = unit(o); if (Q.type == ST::Torus) for (double s : {-1., 1.}) { const V3 k = Q.o + e * (s * Q.a); if (norm(c - k) > noise) n.push_back(unit(c - k)); } else { const double t = Q.type == ST::Apex ? std::tan(Q.a) : Q.b, l = 1 / std::sqrt(1 + t * t); n.push_back((e - z * t) * l); n.push_back((e + z * t) * l); } }
      for (auto &k : n) for (double s : {-1., 1.}) { if (ball) P.push_back(c + k * (s * K.a)); else if (Q.type == ST::Sphere) P.push_back(Q.o + k * (s * Q.a)); else { const V2 w = project(Q, c + k * (s * K.a)); P.push_back(Q.eval<double>(w.u, w.v)); } } return true; }
    if (A.type == ST::Plane || B.type == ST::Plane) { const Surf<double> &Q = A.type == ST::Plane ? B : A, &K = A.type == ST::Plane ? A : B; if (Q.type != ST::Torus) return Q.type != ST::Nurbs; const V3 n = K.normal(0, 0), z = unit(Q.ez), o = n - z * dot(n, z); if (norm(o) < 1e-9) return true; const V3 e = unit(o);
      for (double s : {-1., 1.}) for (double t : {-1., 1.}) { const V3 X = Q.o + e * (s * Q.a) + n * (t * Q.b); if (&Q == &A) P.push_back(X); else { const V2 w = project(K, X); P.push_back(K.eval<double>(w.u, w.v)); } } return true; }
    if (pipe(A) && pipe(B)) { const V3 x = unit(A.ez), y = unit(B.ez), n = cross(x, y), r = B.o - A.o; const double q = dot(n, n); if (q < 1e-20) return true; const V3 p = A.o + x * (dot(cross(r, y), n) / q), u = n * (1 / std::sqrt(q)); for (double s : {-1., 1.}) P.push_back(p + u * (s * std::fabs(A.a))); return true; }
    return false; }
  // The others are searched: places in the chart where the normals are nearly parallel, then Newton for the slopes of the distance.
  std::map<std::pair<int, int>, std::vector<V3>> places_;
  void search(int f, int g, double limit) {
    if (auto it = places_.find({f, m.F[g].surf}); it != places_.end()) { for (auto &X : it->second) stationary(f, g, X, limit); return; }
    const auto &A = S(f), &B = S(g); std::vector<V2> at; BBox gb; for (int k = 0; k < 2; k++) if (std::find(F[k].begin(), F[k].end(), g) != F[k].end()) for (int q : F[k]) if (m.F[q].surf == m.F[g].surf) gb.add(m.fbox(q)); double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300}; for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &q : m.epoly_uv(m.F[f].surf, h.e, h.rev)) { lo[0] = std::min(lo[0], q.u); hi[0] = std::max(hi[0], q.u); lo[1] = std::min(lo[1], q.v); hi[1] = std::max(hi[1], q.v); }
    const bool angles = A.type == ST::Cone || A.type == ST::Torus; double Rm = std::fabs(A.a); if (B.type == ST::Cone || B.type == ST::Sphere) Rm = std::min(Rm, std::fabs(B.a)); if (B.type == ST::Torus) Rm = std::min(Rm, B.b);
    auto slant = [&](const V2 &c) { const V3 X = A.eval<double>(c.u, c.v); const V2 q = project(B, X); const V3 n = A.normal(c.u, c.v), k = B.normal(q.u, q.v); return norm(cross(n, k)) + (dot(n, n) > 0.5 && dot(k, k) > 0.5 ? 0 : 2); };
    if (A.type == ST::Nurbs) { const Facets &T = m.facets(f); BBox gx = gb; gx.grow(limit); std::vector<double> w(T.x.size(), 3); for (size_t i = 0; i < w.size(); i++) if (gx.has(T.x[i])) w[i] = slant(T.uv[i]); std::vector<char> low(w.size(), 1); for (auto &t : T.t) for (int i : t) for (int j : t) if (w[j] < w[i]) low[i] = 0; for (size_t i = 0; i < w.size(); i++) if (low[i] && w[i] < 0.5) at.push_back(T.uv[i]);
      // triangles that are long along a straight direction of the patch: places inside of them, as dense as the other surface is curved
      const double size = std::min(0.2 * gb.diag(), B.type == ST::Torus ? 0.4 * B.b : B.type == ST::Sphere || (B.type == ST::Cone && B.b == 0) ? 0.4 * std::fabs(B.a) : 1e300); for (auto &t : T.t) { const double len = std::max({norm(T.x[t[0]] - T.x[t[1]]), norm(T.x[t[1]] - T.x[t[2]]), norm(T.x[t[2]] - T.x[t[0]])}); const int n = std::min(16, (int)std::ceil(len / size)); if (n < 2) continue; BBox bt; for (int i : t) bt.add(T.x[i]); if (!bt.hits(gx)) continue;
        auto pt = [&](int i, int j) { return (T.uv[t[0]] * (n - i - j) + T.uv[t[1]] * i + T.uv[t[2]] * j) * (1. / n); }; std::vector<double> v((n + 1) * (n + 1), 3); for (int i = 0; i <= n; i++) for (int j = 0; i + j <= n; j++) { const V2 c = pt(i, j); if (gx.has(A.eval<double>(c.u, c.v))) v[i * (n + 1) + j] = slant(c); }
        for (int i = 0; i <= n; i++) for (int j = 0; i + j <= n; j++) { const double v0 = v[i * (n + 1) + j]; if (!(v0 < 0.5) || i == n || j == n || i + j == 0) continue; bool low = true; for (int a = std::max(0, i - 1); a <= std::min(n, i + 1); a++) for (int b = std::max(0, j - 1); b <= std::min(n, j + 1); b++) if (v[a * (n + 1) + b] < v0) low = false; if (low) at.push_back(pt(i, j)); } } }
    else { BBox gx = gb; gx.grow(tol); if (A.type == ST::Cone) { double a = 1e300, b = -1e300; for (int c = 0; c < 8; c++) { const double z = dot(V3(c & 1 ? gx.hi.x : gx.lo.x, c & 2 ? gx.hi.y : gx.lo.y, c & 4 ? gx.hi.z : gx.lo.z) - A.o, A.ez); a = std::min(a, z); b = std::max(b, z); } lo[1] = std::max(lo[1], a); hi[1] = std::min(hi[1], b); if (lo[1] > hi[1]) return; }
      const int nu = angles ? std::max(4, (int)std::ceil((hi[0] - lo[0]) / 0.25)) : 14, nv = A.type == ST::Torus ? std::max(4, (int)std::ceil((hi[1] - lo[1]) / 0.25)) : A.type == ST::Cone ? std::min(80, std::max(6, (int)std::ceil((hi[1] - lo[1]) / (0.25 * Rm + 1e-300)))) : 14;
      std::vector<double> w((nu + 1) * (nv + 1), 2); auto pt = [&](int i, int j) { return V2{lo[0] + (hi[0] - lo[0]) * i / nu, lo[1] + (hi[1] - lo[1]) * j / nv}; }; for (int i = 0; i <= nu; i++) for (int j = 0; j <= nv; j++) w[i * (nv + 1) + j] = slant(pt(i, j));
      for (int i = 0; i <= nu; i++) for (int j = 0; j <= nv; j++) { const double w0 = w[i * (nv + 1) + j]; if (!(w0 < 0.5)) continue; bool low = true; for (int a = std::max(0, i - 1); a <= std::min(nu, i + 1); a++) for (int b = std::max(0, j - 1); b <= std::min(nv, j + 1); b++) if (w[a * (nv + 1) + b] < w0) low = false; if (low) at.push_back(pt(i, j)); } }
    std::vector<V3> &found = places_[{f, m.F[g].surf}]; for (size_t ia = 0; ia < at.size() && ia < 1000; ia++) { V2 c = at[ia]; V2 q0 = project(B, A.eval<double>(c.u, c.v)); double hu = angles ? 1 : hi[0] - lo[0], hv = A.type == ST::Torus ? 1 : A.type == ST::Cone ? Rm : hi[1] - lo[1]; { V3 X, a, b; A.d1(c.u, c.v, X, a, b); const double lu = norm(a) * hu, lv = norm(b) * hv, l = std::min(lu, lv); if (l > 1e-3 * std::max(lu, lv)) hu *= l / lu, hv *= l / lv; hu *= 1e-5; hv *= 1e-5; }      /* steps of one length in both directions */ auto slope = [&](double u, double v) { V3 X, a, b; A.d1(u, v, X, a, b); const V2 q = project(B, X, &q0); const V3 n = B.normal(q.u, q.v); return V2{dot(n, a), dot(n, b)}; };
      bool ok = false; V2 a, b; for (int it = 0; it < 30 && !ok; it++) { const V2 F0 = slope(c.u, c.v); a = (slope(c.u + hu, c.v) - slope(c.u - hu, c.v)) * (0.5 / hu); b = (slope(c.u, c.v + hv) - slope(c.u, c.v - hv)) * (0.5 / hv); const double D = a.u * b.v - a.v * b.u; if (!(std::fabs(D) > 0)) break; double du = -(F0.u * b.v - F0.v * b.u) / D, dv = -(a.u * F0.v - a.v * F0.u) / D; if (!std::isfinite(du + dv)) break;
        auto size = [&](const V2 &F) { return std::hypot(F.u * hu, F.v * hv); }; if (std::hypot(du / hu, dv / hv) > 1e3) for (int k = 0; k < 6 && !(size(slope(c.u + du, c.v + dv)) < size(F0)); k++) du *= 0.5, dv *= 0.5;      /* far away shorter steps, so that the place next to the start is found */ c.u += du; c.v += dv; if (c.u < 2 * lo[0] - hi[0] || c.u > 2 * hi[0] - lo[0] || c.v < 2 * lo[1] - hi[1] || c.v > 2 * hi[1] - lo[1]) break; ok = std::fabs(du) < 1e-6 * hu && std::fabs(dv) < 1e-6 * hv;
 }
      if (!ok) continue; const V3 X = A.eval<double>(c.u, c.v); bool old = false; for (auto &z : found) old = old || norm(z - X) <= 10 * tol; if (old) continue;
      
found.push_back(X); stationary(f, g, X, limit);
      // Such places come in pairs that are born together: along the weak direction w of the second derivatives the slope is l t + m t^2 / 2, and its other zero is one more start.
      const double x = a.u * hu * hu, y = b.v * hv * hv, z = 0.5 * (a.v + b.u) * hu * hv, t = 0.5 * std::atan2(2 * z, x - y), e = std::hypot(0.5 * (x - y), z); const V2 w = 0.5 * (x + y) > 0 ? V2{-std::sin(t), std::cos(t)} : V2{std::cos(t), std::sin(t)}; if (!(e > 0)) continue;
      auto along = [&](double r) { const V2 F = slope(c.u + r * w.u * hu, c.v + r * w.v * hv); return F.u * w.u * hu + F.v * w.v * hv; }; const double r = 1e3, p = along(r), q = along(-r), o = -r * (p - q) / (p + q); if (std::fabs(o) < 3e4) at.push_back({c.u + o * w.u * hu, c.v + o * w.v * hv});
      // The other one of a pair may be too far for that and still lie where Newton comes back to this one: the bottom of the valley, or the ridge, along w is followed until its slope turns round.
      const double strong = 0.5 * (x + y) + (x + y > 0 ? e : -e); for (double sg : {1., -1.}) { V2 P{0, 0}, d = w * sg; double first = 0, st = 3e3; V2 qq = project(B, X); auto grad = [&](const V2 &z) { const V2 F = slope(c.u + z.u * hu, c.v + z.v * hv); return V2{F.u * hu, F.v * hv}; };
        for (int k = 0; k < 24; k++, st = std::min(1.2e4, 1.5 * st)) { V2 Q = P + d * st, T{-d.v, d.u}, g; double cu = strong, last = 0, was = 0; for (int i = 0; i < 3; i++) { g = grad(Q); const double z = dot2(g, T); if (i && was != 0 && (z - last) / was * strong > 0) cu = (z - last) / was; last = z; was = -z / cu; if (std::fabs(was) > st) was = was > 0 ? st : -st; Q = Q + T * was; if (std::fabs(was) < 1e-3 * st) break; }
          const V2 u{c.u + Q.u * hu, c.v + Q.v * hv}; if (u.u < 1.5 * lo[0] - 0.5 * hi[0] || u.u > 1.5 * hi[0] - 0.5 * lo[0] || u.v < 1.5 * lo[1] - 0.5 * hi[1] || u.v > 1.5 * hi[1] - 0.5 * lo[1] || !(std::fabs(sdist(B, A.eval<double>(u.u, u.v), nullptr, nullptr, &qq)) <= limit)) break;
          const V2 way = Q - P; const double len = std::sqrt(dot2(way, way)); if (!(len > 0.5 * st)) break; d = way * (1 / len); const double z = dot2(grad(Q), d); if (k == 0) first = z; else if ((z > 0) != (first > 0)) { at.push_back({c.u + 0.5 * (P.u + Q.u) * hu, c.v + 0.5 * (P.v + Q.v) * hv}); break; } P = Q; } } } }
  // Is a place where the surfaces have nearly the same normal closer to X than the resolution? s: sine of the angle between the normals at X.
  bool meets(int f, int g, const V3 &X, double s) {
    if (m.flat(f) && m.flat(g)) return false; const auto &A = S(f), &B = S(g); const V2 a = project(A, X), b = project(B, X); const V3 n = A.normal(a.u, a.v), k = B.normal(b.u, b.v), u = unit(k - n * dot(n, k)); const double h = 1e-3 * std::min(m.fbox(f).diag(), m.fbox(g).diag());
    auto D = [&](double r) { const V2 z = project(A, X + u * r, &a); return sdist(B, A.eval<double>(z.u, z.v), nullptr, nullptr, &b); }; return s < fine * std::fabs(D(h) + D(-h) - 2 * D(0)) / (h * h); }
  void touches() {
    std::vector<BBox> gb; for (int g : F[1]) gb.push_back(m.fbox(g)); const BoxTree GT(gb);
    for (int f0 : F[0]) { BBox fb = m.fbox(f0); fb.grow(tol); for (int ig : GT.hits(fb)) { const int g0 = F[1][ig]; if (f0 == g0 || m.F[f0].surf == m.F[g0].surf) continue; auto rank = [&](int f) { const ST t = S(f).type; return t == ST::Nurbs ? 3 : t == ST::Torus ? 2 : t == ST::Plane ? 0 : 1; }; const int r = rank(f0), k = rank(g0); if (!r && !k) continue;
        const bool sw = k > r; const int f = sw ? g0 : f0, g = sw ? f0 : g0; const double limit = 0.1 * std::min(m.fbox(f).diag(), m.fbox(g).diag()); std::vector<V3> P; if (common_normals(S(f), S(g), P)) for (auto &X : P) stationary(f, g, X, limit); else search(f, g, limit); } } }

  void edge_edge() {
    for (int a = 0; a < 2; a++) for (int v : V[a]) vertex_on_edges(R(v), 1 - a);
    for (size_t i1 = 0; i1 < E[0].size(); i1++) for (int i2 : ET[1].hits(ET[0].b[i1])) { const int e1 = E[0][i1], e2 = E[1][i2]; if (e1 == e2) continue;
      size_t n1 = m.E[e1].poly.size(), n2 = m.E[e2].poly.size(); double thr = 2 * (m.E[e1].sag + m.E[e2].sag) + tol;
      for (size_t i = 0; i + 1 < n1; i++) for (size_t j = 0; j + 1 < n2; j++) {
          V3 p = m.E[e1].poly[i], u = m.E[e1].poly[i + 1] - p, q = m.E[e2].poly[j], w = m.E[e2].poly[j + 1] - q, r = p - q; double a = dot(u, u), b = dot(u, w), c = dot(w, w), d = dot(u, r), e = dot(w, r), D = a * c - b * b; if (D < 1e-12 * a * c) continue;
          double s = std::min(1.0, std::max(0.0, (b * e - c * d) / D)), t = std::min(1.0, std::max(0.0, (b * s + e) / c)); s = std::min(1.0, std::max(0.0, (b * t - d) / a)); if (norm(p + u * s - q - w * t) > thr) continue;
          double f = m.E[e1].pf[i] + s * (m.E[e1].pf[i + 1] - m.E[e1].pf[i]), g = m.E[e2].pf[j] + t * (m.E[e2].pf[j + 1] - m.E[e2].pf[j]); V3 X, Y; bool ok = true;
          for (int it = 0; it < 30; it++) { X = m.epoint(e1, f); Y = m.epoint(e2, g); V3 T1 = m.etangent(e1, f), T2 = m.etangent(e2, g), z = X - Y; double A = dot(T1, T1), B = -dot(T1, T2), C = dot(T2, T2), g1 = dot(T1, z), g2 = -dot(T2, z), Dt = A * C - B * B; if (Dt < 1e-12 * A * C) { ok = false; break; }
            double df = -(C * g1 - B * g2) / Dt, dg = -(A * g2 - B * g1) / Dt, nf = std::min(1.0, std::max(0.0, f + df)), ng = std::min(1.0, std::max(0.0, g + dg)); bool st = std::fabs(nf - f) + std::fabs(ng - g) < 1e-15; f = nf; g = ng; if (st) break; }
          if (!ok) continue; X = m.epoint(e1, f); Y = m.epoint(e2, g); if (norm(X - Y) > tol) continue; int k1 = known_near(e1, X, 10 * tol), k2 = known_near(e2, X, 10 * tol); if (k1 >= 0 && k1 == k2) continue;
          if (k1 >= 0 && !has_end(e2, k1)) { ev[e2][k1] = g; continue; }
          if (k2 >= 0 && !has_end(e1, k2)) { ev[e1][k2] = f; continue; }
          std::vector<int> cu, su; constraints(e1, cu, su); constraints(e2, cu, su); int v = new_vertex(X, cu, su); ev[e1][v] = f; ev[e2][v] = g; add_vertex_everywhere(v); }
      if (m.E[e1].sag + m.E[e2].sag > 0) { if (m.E[e1].sag > 0) touch(e1, e2); else touch(e2, e1); } } }
  void touch(int e1, int e2) {                  // tangential contact without crossing: local minima of the distance that vanish
    std::vector<double> fs; const auto pf = m.E[e1].pf; for (size_t i = 0; i + 1 < pf.size(); i++) { fs.push_back(pf[i]); fs.push_back(0.5 * (pf[i] + pf[i + 1])); } fs.push_back(1); double thr = 4 * (m.E[e1].sag + m.E[e2].sag) + tol, g; BBox far = m.E[e2].box; far.grow(thr); auto H = [&](double f) { const V3 X = m.epoint(e1, f); return far.has(X) ? m.eproject(e2, X, g) : 2 * thr; };
    std::vector<double> h; for (double f : fs) h.push_back(H(f)); if (*std::max_element(h.begin(), h.end()) <= tol) return;      // one lies on the other
    for (size_t i = 1; i + 1 < fs.size(); i++) { if (h[i] > thr || h[i] > h[i - 1] || h[i] > h[i + 1]) continue; double a = fs[i - 1], b = fs[i + 1]; for (int k = 0; k < 46; k++) { double x = a + (b - a) / 3, y = b - (b - a) / 3; if (H(x) < H(y)) b = y; else a = x; } double f = 0.5 * (a + b); if (H(f) > tol || g <= 0 || g >= 1) continue; double gg = g; V3 X = m.epoint(e1, f);
      if (H(std::max(0.0, f - 0.02)) <= tol || H(std::min(1.0, f + 0.02)) <= tol) continue;      // overlap, not a touch
      if (known_near(e1, X, 1e-4 * diag) >= 0 || known_near(e2, X, 1e-4 * diag) >= 0) continue; std::vector<int> cu, su; constraints(e1, cu, su); constraints(e2, cu, su); int v = new_vertex(X, cu, su); ev[e1][v] = f; ev[e2][v] = gg; add_vertex_everywhere(v); } }
  // Smallest value between a and c, starting from b with the value fb (Brent: parabolas and golden sections); stops when it is below `enough`.
  template <class F> static double least(const F &f, double a, double b, double c, double fb, double enough, double &at) {
    double x = b, w = b, v = b, fx = fb, fw = fb, fv = fb, d = 0, e = c - a; for (int it = 0; it < 80 && fx >= enough; it++) { const double mid = 0.5 * (a + c), t = 1e-9 * std::fabs(x) + 1e-13; if (std::fabs(x - mid) <= 2 * t - 0.5 * (c - a)) break;
      double r = (x - w) * (fx - fv), q = (x - v) * (fx - fw), p = (x - v) * q - (x - w) * r; q = 2 * (q - r); if (q > 0) p = -p; q = std::fabs(q); const double old = e; e = d; if (std::fabs(p) >= std::fabs(0.5 * q * old) || p <= q * (a - x) || p >= q * (c - x)) { e = x >= mid ? a - x : c - x; d = 0.381966 * e; } else { d = p / q; if (x + d - a < 2 * t || c - x - d < 2 * t) d = mid > x ? t : -t; }
      const double u = x + (std::fabs(d) >= t ? d : d > 0 ? t : -t), fu = f(u); if (fu <= fx) { (u >= x ? a : c) = x; v = w; fv = fw; w = x; fw = fx; x = u; fx = fu; } else { (u < x ? a : c) = u; if (fu <= fw || w == x) { v = w; fv = fw; w = u; fw = fu; } else if (fu <= fv || v == x || v == w) { v = u; fv = fu; } } }
    at = x; return fx; }
  void edge_face() {
    for (int a = 0; a < 2; a++) for (int f : F[1 - a]) { BBox fb = m.fbox(f); fb.grow(tol);
      for (int ie : ET[a].hits(fb)) { const int e = E[a][ie]; const Edge &q = m.E[e]; if (q.s1 == m.F[f].surf || q.s2 == m.F[f].surf) continue;
        bool plane = S(f).type == ST::Plane; std::vector<double> fs; { const auto &pf = q.pf; int sub = plane && q.sag == 0 ? 1 : std::max(1, (int)std::ceil(24.0 / (pf.size() - 1))); 
          if (!plane && q.sag == 0) { double lo = 0, hi = 1; V3 A = q.poly.front(), D = q.poly.back() - A; for (int k = 0; k < 3; k++) if (std::fabs(D[k]) > 1e-14 * q.len) { double x = (fb.lo[k] - 4 * tol - A[k]) / D[k], y = (fb.hi[k] + 4 * tol - A[k]) / D[k];      // past the tolerance: an edge through a flat face must not look as if it lay on it
               if (x > y) std::swap(x, y); lo = std::max(lo, x); hi = std::min(hi, y); } if (lo > hi) continue; for (int i = 0; i <= 32; i++) fs.push_back(lo + (hi - lo) * i / 32); }
          else for (size_t i = 0; i + 1 < pf.size(); i++) for (int k = 0; k < sub; k++) fs.push_back(pf[i] + (pf[i + 1] - pf[i]) * k / sub);
          if (fs.back() < 1 && !( !plane && q.sag == 0)) fs.push_back(1); }
        std::vector<double> g(fs.size()); std::vector<char> in(fs.size()); bool allon = true; auto G = [&](double t, bool &i) { V2 uv; V3 X = m.epoint(e, t); double d = sdist(S(f), X, &uv, &i); return d; };
        for (size_t i = 0; i < fs.size(); i++) { bool z; g[i] = G(fs[i], z); in[i] = z; if (!(z && std::fabs(g[i]) <= tol)) allon = false; }
        if (allon) continue;
        // At a vertex or a sample that lies on the surface the sign is a matter of rounding, and the edge may come back close to it: other places in geometric progression instead.
        if (!plane || q.sag > 0) { std::vector<double> kn{0, 1}; if (auto it = ev.find(e); it != ev.end()) for (auto &v : it->second) kn.push_back(v.second); const size_t n = fs.size(); for (size_t i = 1; i + 1 < n; i++) if (std::fabs(g[i]) <= noise && std::fabs(g[i - 1]) > tol && std::fabs(g[i + 1]) > tol) kn.push_back(fs[i]); std::vector<double> more; const double least = 20 * tol / q.len; bool z;
          for (double k : kn) { if (k < fs.front() - least || k > fs.back() + least || std::fabs(G(k, z)) > tol) continue; for (size_t i = 0; i < fs.size();) if (std::fabs(fs[i] - k) < least) { fs.erase(fs.begin() + i); g.erase(g.begin() + i); in.erase(in.begin() + i); } else i++;
            for (double r = least; r < 0.04; r *= 3.7) for (double t : {k - r, k + r}) if (t > 0 && t < 1) more.push_back(t); }
          if (!more.empty()) { std::vector<std::pair<double, std::pair<double, char>>> all; for (size_t i = 0; i < fs.size(); i++) all.push_back({fs[i], {g[i], in[i]}}); for (double t : more) { const double r = G(t, z); all.push_back({t, {r, z}}); } std::sort(all.begin(), all.end()); fs.clear(); g.clear(); in.clear(); for (auto &a : all) if (fs.empty() || a.first > fs.back()) { fs.push_back(a.first); g.push_back(a.second.first); in.push_back(a.second.second); } } }
        // Where the edge comes into the region of the surface or leaves it: the last place inside. Behind it, and behind the ends of the edge, it may come closer again.
        if (!plane) for (size_t i = 0; i + 1 < fs.size(); i++) if (in[i] != in[i + 1]) { double x = fs[i], y = fs[i + 1]; bool w; for (int k = 0; k < 40; k++) { const double z = 0.5 * (x + y); G(z, w); ((w != 0) == (in[i] != 0) ? x : y) = z; } const double t = in[i] ? x : y, r = G(t, w); if (w && t > fs[i] && t < fs[i + 1]) { fs.insert(fs.begin() + i + 1, t); g.insert(g.begin() + i + 1, r); in.insert(in.begin() + i + 1, 1); i++; } }
        if (!plane || q.sag > 0) for (size_t i = 0; i < fs.size(); i++) for (int back = 0; back < 2; back++) { if (!in[i] || (back ? i > 0 && in[i - 1] : i + 1 < fs.size() && in[i + 1])) continue; if (back ? i + 1 >= fs.size() || !in[i + 1] : i == 0 || !in[i - 1]) continue;      // the last one on this side
            const size_t j = back ? i + 1 : i - 1; if ((g[i] > 0) != (g[j] > 0) || std::fabs(g[i]) > std::fabs(g[j]) || std::fabs(fs[j] - fs[i]) < 4e-6) continue; const double t = fs[i] + (back ? 1e-6 : -1e-6); bool z; const double r = G(t, z); if (!z || std::fabs(r) >= std::fabs(g[i])) continue; const size_t k = back ? i + 1 : i; fs.insert(fs.begin() + k, t); g.insert(g.begin() + k, r); in.insert(in.begin() + k, 1); i = k + (back ? 0 : 1); break; }
        std::vector<double> kiss; std::vector<std::pair<double, double>> br; for (size_t i = 0; i + 1 < fs.size(); i++) { if (in[i] && in[i + 1] && ((g[i] <= 0) != (g[i + 1] <= 0))) br.push_back({fs[i], fs[i + 1]});
          if (!in[i] && !in[i + 1] && (g[i] <= 0) != (g[i + 1] <= 0)) {      // both beside the surface, with a corner of it between them perhaps
            double x = fs[i], y = fs[i + 1]; const V3 A = m.epoint(e, x), B = m.epoint(e, y); const double l = norm(B - A); BBox b; b.add(A); b.add(B); if (std::min(std::fabs(g[i]), std::fabs(g[i + 1])) > l || !b.hits(fb)) continue;
            bool ix = false, iy = false; for (int k = 0; k < 50 && !(ix && iy); k++) { const double t = 0.5 * (x + y); bool w; const double r = G(t, w); if ((r <= 0) == (g[i] <= 0)) x = t, ix = w; else y = t, iy = w; if (k > 12 && !ix && !iy) break; } if (ix && iy) br.push_back({x, y}); continue; }
          if (i && in[i - 1] && in[i] && in[i + 1] && (g[i] > 0) == (g[i - 1] > 0) && (g[i] > 0) == (g[i + 1] > 0) && std::fabs(g[i]) <= std::fabs(g[i - 1]) && std::fabs(g[i]) <= std::fabs(g[i + 1])) { const double sg = g[i] > 0 ? 1 : -1, g0 = sg * g[i]; const double l = fs[i] - fs[i - 1], r = fs[i + 1] - fs[i]; if (std::min(l, r) > 0.1 * std::max(l, r) && g0 > 2 * std::max(sg * g[i - 1], sg * g[i + 1]) - 2 * g0 + tol) continue;      // too far above the surface
              double z, v = least([&](double t) { bool w; return sg * G(t, w); }, fs[i - 1], fs[i], fs[i + 1], g0, -noise, z); if (v < -noise) { br.push_back({fs[i - 1], z}); br.push_back({z, fs[i + 1]}); } else if (v <= noise) kiss.push_back(z); }
          // Beside a crossing the edge can come back to the surface: between the crossing and the next place it is farther away than there.
          for (int side = 0; side < 2; side++) { const size_t a = side ? i + 1 : i - 1, b = side ? i - 1 : i + 1; if (!i || !in[a] || !in[i] || !in[b] || (g[i] > 0) == (g[a] > 0) || (g[i] > 0) != (g[b] > 0) || std::fabs(g[i]) > 0.25 * std::fabs(g[b]) || std::fabs(g[i]) <= noise) continue;
              double x = fs[a], y = fs[i]; bool w; const double sg = g[i] > 0 ? 1 : -1; for (int k = 0; k < 24 && std::fabs(y - x) > 1e-9; k++) { const double t = 0.5 * (x + y); (sg * G(t, w) > 0 ? y : x) = t; } const double m = 0.5 * (y + fs[i]), gm = sg * G(m, w); if (!w || gm <= sg * g[i]) continue;
              double z, v = side ? least([&](double t) { bool w; return sg * G(t, w); }, fs[b], fs[i], m, sg * g[i], -noise, z) : least([&](double t) { bool w; return sg * G(t, w); }, m, fs[i], fs[b], sg * g[i], -noise, z);
              if (v < -noise) { br.push_back({std::min(m, z), std::max(m, z)}); br.push_back({std::min(fs[b], z), std::max(fs[b], z)}); for (auto &q : br) if (q.first == std::min(fs[a], fs[i]) && q.second == std::max(fs[a], fs[i])) (side ? q.first : q.second) = m; } else if (v <= noise) kiss.push_back(z); } }
        // Two crossings close to each other: the edge only touches the surface. The point between them is a vertex, as another edge or a common curve can pass there.
        struct Root { double t; bool touch; }; std::vector<Root> rt;
        for (auto &z : br) { double x = z.first, y = z.second; bool w; double gx = G(x, w), gy = G(y, w);
          for (int k = 0; k < 100 && y - x > 1e-16; k++) { double t = k % 3 == 2 || gx == gy ? 0.5 * (x + y) : x - gx * (y - x) / (gy - gx); if (!(t > x && t < y)) t = 0.5 * (x + y); double gt = G(t, w); if ((gt <= 0) == (gx <= 0)) { x = t; gx = gt; } else { y = t; gy = gt; } if (gt == 0) { x = y = t; break; } }
          rt.push_back({std::fabs(gx) < std::fabs(gy) ? x : y, false}); }
        for (double t : kiss) rt.push_back({t, true});
        std::sort(rt.begin(), rt.end(), [](const Root &a, const Root &b) { return a.t < b.t; });
        for (size_t i = 0; i + 1 < rt.size();) { if ((rt[i + 1].t - rt[i].t) * q.len < 2 * fine) { rt[i] = {0.5 * (rt[i].t + rt[i + 1].t), true}; rt.erase(rt.begin() + i + 1); } else i++; }
        for (auto &z : rt) { const double t = z.t; const V3 X = m.epoint(e, t); V2 uv; const double d = sdist(S(f), X, &uv); if (std::fabs(d) > tol) continue; if (known_near(e, X, tol) >= 0) continue; if (const int v = known_near(e, X, 10 * tol); v >= 0 && std::fabs(sdist(S(f), m.V[v].x)) <= tol) continue;
          bool near = false; { std::vector<std::pair<double, int>> kn{{0, R(q.v0)}, {1, R(q.v1)}}; for (auto &z2 : ev[e]) kn.push_back({z2.second, z2.first}); bool w; for (auto &v : kn) if (!near && std::fabs(sdist(S(f), m.V[v.second].x)) <= noise) { near = true; for (double c : {0.15, 0.35, 0.5, 0.65, 0.85}) if (std::fabs(G(v.first + (t - v.first) * c, w)) > noise) near = false; } }
          if (near) continue;      // only rounding separates the edge from the surface between a vertex and this place
          if (m.locate(f, X, uv, tol) != 1) continue; std::vector<int> cu, su; constraints(e, cu, su); su.push_back(m.F[f].surf); int v = new_vertex(X, cu, su); ev[e][v] = t; onF[f].insert(v); add_vertex_everywhere(v); } } } }

  int add_piece(int e) {                        // returns the representative of a coincident piece
    int a = m.E[e].v0, b = m.E[e].v1; auto &l = pkey[{std::min(a, b), std::max(a, b)}]; V3 X = m.epoint(e, 0.5); double f; for (int q : l) if (m.eproject(q, X, f) <= 20 * tol) return q; l.push_back(e); pieces.push_back(e); return e; }
  void split_edges() {
    for (int a = 0; a < 2; a++) for (int e : E[a]) { if (split.count(e)) continue; const Edge q = m.E[e]; std::vector<std::pair<double, int>> s; for (auto &z : ev[e]) s.push_back({z.second, z.first}); std::sort(s.begin(), s.end()); int v0 = R(q.v0), v1 = R(q.v1); auto &out = split[e];
      if (s.empty() && v0 == q.v0 && v1 == q.v1) { int r = add_piece(e); out.push_back({r, m.E[r].v0 != v0}); continue; }
      s.insert(s.begin(), {0.0, v0}); s.push_back({1.0, v1});
      for (size_t i = 0; i + 1 < s.size(); i++) { double f0 = s[i].first, f1 = s[i + 1].first; int va = s[i].second, vb = s[i + 1].second, n; if (va == vb) continue;
        if (q.curve >= 0) n = m.add_edge(q.curve, va, vb, q.t0 + (q.t1 - q.t0) * f0, q.t0 + (q.t1 - q.t0) * f1);
        else { std::vector<V3> p{m.V[va].x}; for (size_t k = 0; k < q.pf.size(); k++) if (q.pf[k] > f0 + 1e-6 && q.pf[k] < f1 - 1e-6) p.push_back(q.poly[k]); if (p.size() == 1 && q.sag > 0) p.push_back(m.epoint(e, 0.5 * (f0 + f1))); p.push_back(m.V[vb].x); n = m.add_isect(q.s1, q.s2, va, vb, p); }
        m.E[n].tags = q.tags; int r = add_piece(n); out.push_back({r, m.E[r].v0 != va}); } } }

  void in_face() {
    std::vector<int> vs[2]; BoxTree VT[2]; for (int a = 0; a < 2; a++) { std::set<int> q; for (int v : V[a]) q.insert(R(v)); for (int e : E[a]) { auto it = ev.find(e); if (it != ev.end()) for (auto &z : it->second) q.insert(z.first); } vs[a].assign(q.begin(), q.end()); std::vector<BBox> b(vs[a].size()); for (size_t i = 0; i < b.size(); i++) b[i].add(m.V[vs[a][i]].x); VT[a] = BoxTree(b); }
    for (int a = 0; a < 2; a++) for (int f : F[a]) { auto &on = onF[f]; for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &p : split[h.e]) { on.insert(m.E[p.e].v0); on.insert(m.E[p.e].v1); }
      BBox fb = m.fbox(f); fb.grow(tol); std::vector<int> near; for (int i : VT[1 - a].hits(fb)) near.push_back(vs[1 - a][i]);
      for (int v : near) { if (on.count(v)) continue; V2 uv; bool in; double d = sdist(S(f), m.V[v].x, &uv, &in); if (!in || std::fabs(d) > tol || m.locate(f, m.V[v].x, uv, tol) < 0) continue; if (std::fabs(d) > noise) { adjacency(); if (!lies(m.V[v].x, vf_[1 - a][v], f, d, uv)) continue; } on.insert(v); }
      // An operand can touch itself: a vertex of its own on this face divides a curve through it, else the outline of a piece would run through its own corner.
      for (int i : VT[a].hits(fb)) { const int v = vs[a][i]; if (on.count(v)) continue; V2 uv; bool in; const double d = sdist(S(f), m.V[v].x, &uv, &in); if (in && std::fabs(d) <= 10 * noise && m.locate(f, m.V[v].x, uv, tol) >= 0) on.insert(v); }
      auto &bd = border[f]; for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &p : split[h.e]) bd.insert(p.e); std::map<int, int> cand; for (int i : ET[1 - a].hits(fb)) for (auto &p : split[E[1 - a][i]]) cand.emplace(p.e, E[1 - a][i]);
      for (auto &ce : cand) { const int e = ce.first; if (bd.count(e) || !on.count(m.E[e].v0) || !on.count(m.E[e].v1)) continue;
 bool ok = true; for (double t : {0.5, 0.23, 0.77}) { V3 X = m.epoint(e, t); V2 uv; bool in; double d = sdist(S(f), X, &uv, &in); if (!in || std::fabs(d) > 5 * tol || m.locate(f, X, uv, std::min(tol, 0.1 * m.E[e].len)) != 1) { ok = false; break; } if (std::fabs(d) > noise) { adjacency(); if (!lies(X, ef_[1 - a][ce.second], f, d, uv, true)) { ok = false; break; } } } if (ok) inner[f].insert(e); } } }

  struct Feet { V2 a, b; bool known = false; };      // places in both charts, to start the next search from
  bool correct(const Surf<double> &A, const Surf<double> &B, V3 &X, const V3 &t, const V3 &P0, V3 &d, Feet *feet = nullptr, int *side = nullptr) {      // side: does the curve run along n1 x n2 or against it?
    Feet own; Feet &q = feet ? *feet : own;
    for (int it = 0; it < 30; it++) { const V2 a = project(A, X, q.known ? &q.a : nullptr), b = project(B, X, q.known ? &q.b : nullptr); q = {a, b, true}; V3 n1 = A.normal(a.u, a.v), n2 = B.normal(b.u, b.v); double r1 = dot(n1, X - A.eval<double>(a.u, a.v)), r2 = dot(n2, X - B.eval<double>(b.u, b.v)), r3 = dot(t, X - P0); d = cross(n1, n2); double D = dot(d, t); if (!(std::fabs(D) >= 1e-9)) return false;      /* also when a normal is undefined, past the tip of a cone */
      V3 dx = (cross(n2, t) * r1 + cross(t, n1) * r2 + d * r3) * (1 / D); X = X - dx; if (!std::isfinite(norm(X))) return false; if (norm(dx) < 1e-14 * diag) break; if (it == 29 && norm(dx) > 1e-9 * diag) return false; }
    double n = norm(d); if (n < 1e-8) return false; d = d * (1 / n); const bool back = dot(d, t) < 0; if (back) d = -d; if (side) *side = back ? -1 : 1; return true; }
  bool inside_both(int f, int g, const V3 &X, double t = -1, bool *on = nullptr) { V2 uv; bool in; if (t < 0) t = tol; for (int k : {f, g}) { sdist(S(k), X, &uv, &in); if (!in && norm(X - S(k).eval<double>(uv.u, uv.v)) > tol) return false;      /* past the end of a NURBS face */ if (const int r = m.locate(k, X, uv, t); r != 1) { if (on) *on = !r; return false; } } return true; }
  // march from X along d until a candidate vertex (or the start, for loops); returns the vertex index, -1 on failure
  // Along a curve the direction n1 x n2 keeps its sense. It turns round on the other side of a place where the surfaces touch or nearly do: a step that changes it went to another branch.
  int side_at(const Surf<double> &A, const Surf<double> &B, const V3 &X, const V3 &t) { const V2 p = project(A, X), q = project(B, X); const V3 c = cross(A.normal(p.u, p.v), B.normal(q.u, q.v)); const double n = norm(c), k = dot(c, t); return n > 1e-7 && std::fabs(k) > 0.5 * n ? (k > 0 ? 1 : -1) : 0; }
  int march(int f, int g, const V3 &X0, V3 d, const std::vector<int> &cand, int start, std::vector<V3> &poly, double h, int side) {
    const auto &A = S(f), &B = S(g); V3 X = X0; Feet feet; poly = {X0}; double trav = 0, hmax = diag / 8; bool flat = A.type == ST::Plane && B.type == ST::Plane; if (flat) h = hmax = diag;
    std::vector<int> flips; if (!flat) for (int v : cand) if (!side_at(A, B, m.V[v].x, d)) { const V2 p = project(A, m.V[v].x), q = project(B, m.V[v].x); if (!(norm(cross(A.normal(p.u, p.v), B.normal(q.u, q.v))) > 1e-5)) flips.push_back(v); }
    std::vector<std::pair<V3, double>> bends; if (auto q = necks.find({std::min(f, g), std::max(f, g)}); q != necks.end()) bends = q->second;
    bool aimed = false, thin = !flat; const auto lost = [&] {
return thin ? -4 : -1; };      // thin: the surfaces have only touched so far
    for (int it = 0; it < 20000; it++) { for (auto &z : bends) h = std::min(h, std::max(0.5 * norm(z.first - X), 0.3 * z.second)); V3 Y = X + d * h, dn; Feet next = feet; int sd1 = side; bool ok = correct(A, B, Y, d, X + d * h, dn, &next, &sd1) && sd1 == side && norm(Y - X - d * h) < 0.5 * h; double ca = ok ? dot(d, dn) : -1;
      // Past the end of a spline surface the points mean nothing: the step goes to the vertex before it.
      if (ok && !aimed && (A.type == ST::Nurbs || B.type == ST::Nurbs)) { auto past = [&](const Surf<double> &Q) { V2 c; bool in; if (Q.type != ST::Nurbs) return false; sdist(Q, Y, &c, &in); return !in; }; if (past(A) || past(B)) { double l = h; for (int v : cand) { const V3 e = m.V[v].x - X; const double r = norm(e); if (r > 1e-9 * diag && r < l && dot(e, d) > 0.9 * r && !(v == start && trav < 1e-3 * diag)) l = r; } aimed = true; if (l < h) { h = l; continue; } } }
      if (!ok) for (int v : flips) { const V3 e = m.V[v].x - X; const double l = norm(e); if (l <= 1.05 * h && dot(e, d) > 0.97 * l && l > 0 && trav > (v == start ? 1e-3 * diag : 0)) { poly.push_back(m.V[v].x); return v; } }      /* the sense changes there */
      if ((!ok || ca < std::cos(0.16)) && h > 1e-7 * diag) { h *= 0.5; continue; }
      if (!ok) { for (int v : cand) if (v != start && norm(m.V[v].x - X) < 1e-5 * diag && (singular(f, m.V[v].x) || singular(g, m.V[v].x) || !side_at(A, B, m.V[v].x, d))) { poly.push_back(m.V[v].x); return v; }
return lost(); }
      V3 s = Y - X; double L = norm(s); int hit = -2; double best = 1e300; auto test = [&](int id, const V3 &P) { double t = dot(P - X, s) / (L * L); if (t < -1e-9 || t > 1.02) return; if (trav + t * L < (id == start || id == -3 ? 1e-6 * diag + 0.9 * L : 0.5 * tol)) return; double dd = norm(P - (X + s * t)); if (dd > std::max(20 * tol, 0.1 * L * std::sqrt(std::max(0.0, 2 - 2 * ca)) + 0.02 * L * (flat ? 0 : 1) * (ca < 1 - 1e-12))) return; if (t >= best) return; if (!flat && id >= 0) { const int z = side_at(A, B, P, s * (1 / L)); if (z && z != side) return; if (z && dd > 20 * tol) { V3 Z = X + s * t, e; const bool on = correct(A, B, Z, s * (1 / L), P, e); if (!on || norm(Z - P) > 20 * tol) return; } } best = t; hit = id; };      /* the vertex lies on this branch */
      for (int v : cand) test(v, m.V[v].x);
      if (start < 0) test(-3, X0);
      if (hit != -2) { if (best > 0.02 || poly.size() < 2) {} else if (poly.size() > 1) poly.pop_back(); poly.push_back(hit == -3 ? X0 : m.V[hit].x); return hit == -3 ? -3 : hit; }
      aimed = false; X = Y; d = dn; feet = next; trav += L; poly.push_back(X); if (thin) { const V2 p = project(A, X), r = project(B, X); if (norm(cross(A.normal(p.u, p.v), B.normal(r.u, r.v))) > 1e-6) thin = false; else if (trav > 0.05 * std::min(m.fbox(f).diag(), m.fbox(g).diag())) return -4; } if (trav > 200 * diag) { return lost(); } BBox b1 = m.fbox(f), b2 = m.fbox(g); b1.grow(0.01 * diag); b2.grow(0.01 * diag); if (!b1.has(X) || !b2.has(X)) { return lost(); } h = std::min(hmax, h * (ca > std::cos(0.06) ? 1.6 : 1.0)); }
    return -1; }
  void refine_poly(int f, int g, std::vector<V3> &p) {               // at least one interior point, points on both surfaces
    if (p.size() > 2 || (S(f).type == ST::Plane && S(g).type == ST::Plane)) return; V3 a = p[0], b = p.back(), t = unit(b - a), X = (a + b) * 0.5, d; if (correct(S(f), S(g), X, t, X, d)) p.insert(p.begin() + 1, X); }
  // Next to a vertex where the surfaces touch, or almost touch, the curve cannot be found again from a point of a long chord, and it may turn quickly: points in geometric progression.
  // The last step to a vertex is not controlled by the march: where the curve turns before the vertex, the piece is halved towards it.
  void grade(int f, int g, std::vector<V3> &p) {
    const auto &A = S(f), &B = S(g); if (A.type == ST::Plane && B.type == ST::Plane) return; for (int end = 0; end < 2; end++) { const V3 X = p[0]; const V2 a = project(A, X), b = project(B, X); const V3 n = cross(A.normal(a.u, a.v), B.normal(b.u, b.v)); if (dot(n, n) < 1e-8 && p.size() > 2) { const V3 e = p[1] - X, t = unit(e); std::vector<V3> q; for (double r = 0.3 * norm(e); r > 3e-6 * diag && q.size() < 20; r *= 0.3) { V3 Y = X + t * r, d; if (!correct(A, B, Y, t, X + t * r, d) || norm(Y - X - t * r) > 0.5 * r) break; q.push_back(Y); } p.insert(p.begin() + 1, q.rbegin(), q.rend()); }
      else if (const double l = norm(n); l > 1e-6) for (int k = 0; k < 40; k++) { const V3 e = p[1] - X; if (std::fabs(dot(n, e)) > 0.98 * l * norm(e) || norm(e) < 1e-7 * diag) break; V3 Y = X + e * 0.5, d; if (!correct(A, B, Y, unit(e), Y, d)) break; p.insert(p.begin() + 1, Y); }
      std::reverse(p.begin(), p.end()); } }
  void add_section(int f, int g, int v, int w, std::vector<V3> p) {
    refine_poly(f, g, p); grade(f, g, p);
 int e = add_piece(m.add_isect(m.F[f].surf, m.F[g].surf, v, w, p)); auto bnd = [&](int k) { return border[k].count(e) > 0; };
    if (!bnd(f)) inner[f].insert(e);
    if (!bnd(g)) inner[g].insert(e); }
  // Tip of a cone or pole of a spline: no normal, but a small ring around it on the surface f. A curve leaves the point where the ring crosses the surface g.
  double sine(int a, int b, const V3 &X) const { const auto &A = m.ev().surf(a), &B = m.ev().surf(b); const V2 p = project(A, X), q = project(B, X); return norm(cross(A.normal(p.u, p.v), B.normal(q.u, q.v))); }
  int singular(int f, const V3 &X) { const auto &A = S(f); if (A.type == ST::Apex) return norm(X - A.eval<double>(0, 0)) <= tol ? 5 : 0; return A.type == ST::Nurbs ? pole_side(A, project(A, X), X) : 0; }
  std::vector<V3> leave(int f, int g, int side, const V3 &X, double eps) {
    const auto &A = S(f), &B = S(g); auto at = [&](double w) { if (side == 5) { const double c = PI * std::sin(A.a) * (2 * w - 1); return A.eval<double>(eps * std::cos(c), eps * std::sin(c)); }
      const auto &Ku = *A.ku, &Kv = *A.kv; const double u0 = Ku[A.pu], u1 = Ku[A.nu], v0 = Kv[A.pv], v1 = Kv[A.nv], z = eps / diag; return side < 3 ? A.eval<double>(side == 1 ? u0 + z * (u1 - u0) : u1 - z * (u1 - u0), v0 + w * (v1 - v0)) : A.eval<double>(u0 + w * (u1 - u0), side == 3 ? v0 + z * (v1 - v0) : v1 - z * (v1 - v0)); };
    auto D = [&](double w) { return sdist(B, at(w)); }; std::vector<V3> r; const int n = 96; std::vector<double> d(n + 1); for (int i = 0; i <= n; i++) d[i] = D(double(i) / n); const double small = 1e-9 * eps;
    auto put = [&](double w) { const V3 t = unit(at(w) - X); for (auto &q : r) if (norm(q - t) < 1e-6) return; r.push_back(t); };
    std::vector<double> places; for (int i = 0; i <= n; i++) places.push_back(double(i) / n);
    for (int i = n - 1; i > 0; i--) { const double sg = d[i] > 0 ? 1 : -1; if ((d[i] > 0) != (d[i - 1] > 0) || (d[i] > 0) != (d[i + 1] > 0) || std::fabs(d[i]) > std::fabs(d[i - 1]) || std::fabs(d[i]) > std::fabs(d[i + 1])) continue; double w; least([&](double x) { return sg * D(x); }, places[i - 1], places[i], places[i + 1], sg * d[i], -small, w); if (sg * D(w) <= small) { places.insert(places.begin() + i + (w > places[i]), w); d.insert(d.begin() + i + (w > double(i) / n), D(w)); } }      // a narrow dip between two places
    for (size_t i = 0; i < d.size(); i++) { if (std::fabs(d[i]) <= small) { put(places[i]); continue; } if (i + 1 == d.size() || std::fabs(d[i + 1]) <= small || (d[i] > 0) == (d[i + 1] > 0)) continue; double a = places[i], b = places[i + 1]; for (int k = 0; k < 50; k++) { const double c = 0.5 * (a + b); ((D(c) > 0) == (d[i] > 0) ? a : b) = c; } put(0.5 * (a + b)); }
    return (int)r.size() > n / 2 ? std::vector<V3>() : r; }
  void face_face() {
    std::vector<BBox> gb; for (int g : F[1]) gb.push_back(m.fbox(g)); const BoxTree GT(gb);
    for (int f : F[0]) { BBox a = m.fbox(f); a.grow(tol); for (int ig : GT.hits(a)) { const int g = F[1][ig]; if (f == g || m.F[f].surf == m.F[g].surf) continue;
      std::vector<int> cand; std::set_intersection(onF[f].begin(), onF[f].end(), onF[g].begin(), onF[g].end(), std::back_inserter(cand)); std::vector<int> mine; const auto &A = S(f), &B = S(g);
      // Close to a place where the surfaces touch a vertex can be within the tolerance of both and still be far from their common curve: it is not on it.
      if (A.type != ST::Plane || B.type != ST::Plane) cand.erase(std::remove_if(cand.begin(), cand.end(), [&](int v) { const V3 X = m.V[v].x; const double d = std::fabs(sdist(A, X)) + std::fabs(sdist(B, X)); if (d <= noise) return false; const double s = sine(m.F[f].surf, m.F[g].surf, X); return s < 1e-3 && s > 1e-7 && d > 3 * tol * s && !coincide(f, g) && !meets(f, g, X, s); }), cand.end());
      double scale = std::min(m.fbox(f).diag(), m.fbox(g).diag());
      std::map<int, std::vector<V3>> go; for (int v : cand) { const V3 X = m.V[v].x; const int s1 = singular(f, X), s2 = s1 ? 0 : singular(g, X); if (s1 || s2) go[v] = s1 ? leave(f, g, s1, X, 1e-4 * scale) : leave(g, f, s2, X, 1e-4 * scale); else if (A.type != ST::Plane || B.type != ST::Plane) { std::vector<V3> w; if (crossing_touch(f, g, X, w)) go[v] = w; } }
      std::stable_partition(cand.begin(), cand.end(), [&](int v) { return go.count(v) > 0; });
      for (int v : cand) { V3 X = m.V[v].x; std::vector<V3> ways; if (go.count(v)) ways = go[v]; else { V2 p = project(A, X), q = project(B, X); V3 d = cross(A.normal(p.u, p.v), B.normal(q.u, q.v)); double n = norm(d); if (!(n > (A.type == ST::Plane && B.type == ST::Plane ? 1e-9 : 1e-7)) || (n < 1e-3 && (coincide(f, g) || meets(f, g, X, n)))) continue; d = d * (1 / n); ways = {-d, d}; }
        for (const V3 &t : ways) { V3 Y, dn; double h = 1e-3 * scale; for (int w : cand) if (w != v) h = std::min(h, std::max(0.5 * norm(m.V[w].x - X), 0.4 * tol));      /* the test point must not pass a narrow gap */ bool in = false, on = false, on0 = false; int side = 1, z = 0; const double h0 = h; for (int k = 0; k < 3 && !in; k++, h *= 0.1) { Y = X + t * h; if (correct(A, B, Y, t, X + t * h, dn, nullptr, &side) && (go.count(v) || !(z = side_at(A, B, X, t)) || z == side) && inside_both(f, g, Y, std::min(tol, 0.2 * h), k ? nullptr : &on0)) { in = true; break; } }
          // a branch that runs along an edge first, closer to it than the tolerance: farther away it is clear on which side of the edge it is
          if (!in && on0) { double top = 0.2 * scale; for (int w : cand) if (w != v && dot(m.V[w].x - X, t) > 0) top = std::min(top, 0.5 * norm(m.V[w].x - X)); on = true; for (h = 2 * h0; on && h < top; h *= 2) { on = false; if (correct(A, B, Y, t, X + t * h, dn, nullptr, &side) && (go.count(v) || !z || z == side) && inside_both(f, g, Y, tol, &on)) { in = true; break; } } } 
if (!in) continue;
          bool dup = false; double fr; for (int e : mine) if ((m.E[e].v0 == v || m.E[e].v1 == v) && m.eproject(e, Y, fr, std::max(tol, 1e-6 * scale)) <= std::max(tol, 1e-6 * scale)) dup = true; if (dup) continue;
          std::vector<V3> poly; int w = march(f, g, X, t, cand, v, poly, h, side); if (w == -4) continue;
 if (w < 0) throw std::runtime_error("boolean: intersection curve between faces " + std::to_string(f) + " and " + std::to_string(g) + " leaves the faces without crossing an edge (tolerance or tangency problem)");
          size_t np = pieces.size(); if (w == v) { split_loop(f, g, v, poly); } else add_section(f, g, v, w, poly); for (size_t k = np; k < pieces.size(); k++) mine.push_back(pieces[k]); } }
      if (A.type == ST::Plane && B.type == ST::Plane) continue;
      auto known_edge = [&](const V3 &X) { double fr; auto at = [&](int k) { BBox bb = m.E[k].box; bb.grow(2 * m.E[k].sag + 1e-6 * scale); return bb.has(X) && m.eproject(k, X, fr, 1e-6 * scale) <= 1e-6 * scale; }; for (int k : mine) if (at(k)) return true; for (int k : inner[f]) if (at(k)) return true; for (int q : {f, g}) for (int k : border[q]) if (at(k)) return true; return false; };
      auto closed = [&](const V3 &X, const V3 &t, double h) { std::vector<V3> poly; int w = march(f, g, X, t, cand, -1, poly, h, 1);
 if (w == -4) return; if (w != -3) throw std::runtime_error("boolean: open intersection curve between faces " + std::to_string(f) + " and " + std::to_string(g) + " was not closed by edges (tolerance or tangency problem)");
        int v = new_vertex(X, {}, {m.F[f].surf, m.F[g].surf}); size_t np = pieces.size(); split_loop(f, g, v, poly); for (size_t k = np; k < pieces.size(); k++) mine.push_back(pieces[k]); };
      if (auto it = loops.find({std::min(f, g), std::max(f, g)}); it != loops.end()) for (auto &z : it->second) { const V3 &X = z.first; if (!inside_both(f, g, X) || known_edge(X)) continue; const V2 a2 = project(A, X), b2 = project(B, X); closed(X, unit(cross(A.normal(a2.u, a2.v), B.normal(b2.u, b2.v))), std::min(1e-2 * scale, 0.3 * z.second)); }
      for (int sw = 0; sw < 2; sw++) { int p = sw ? g : f, q = sw ? f : g; if (m.flat(p) && S(q).type == ST::Cone) continue;      /* a closed curve goes around the cylinder or cone and meets the triangles there */ const Facets &T = m.facets(p); const auto &P = S(p), &Q = S(q); BBox qb = m.fbox(q); qb.grow(0.05 * scale + T.dev); std::map<int, std::pair<double, char>> dist; auto look = [&](int i) -> const std::pair<double, char> & { auto it = dist.find(i); if (it != dist.end()) return it->second; bool z = false; const double r = sdist(Q, T.x[i], nullptr, &z); return dist[i] = {r, z}; };
        const Wire &W = wire(p); const Facets *near = Q.type == ST::Nurbs ? &m.facets(q) : nullptr;      // the distance to a spline surface takes a search: only for edges that come near its triangles
        for (int ie : W.tree.hits(qb)) { const int i = W.ed[ie].first, j = W.ed[ie].second; if (near) { BBox eb; eb.add(T.x[i]); eb.add(T.x[j]); eb.grow(2 * (T.dev + near->dev) + 0.25 * norm(T.x[j] - T.x[i]) + 10 * tol); if (!near->grow_tree().touches(eb)) continue; } const double d[2] = {look(i).first, look(j).first}; const char in[2] = {look(i).second, look(j).second}; if (!in[0] || !in[1] || (d[0] > 0) == (d[1] > 0) || std::fabs(d[0]) <= noise || std::fabs(d[1]) <= noise) continue; if (std::fabs(d[0]) <= tol && std::fabs(d[1]) <= tol && coincide(f, g)) continue; V2 x = T.uv[i], y = T.uv[j]; double gx = d[0]; bool ok = true; double gy = d[1]; int last = 0; V2 c; bool have = false; for (int k = 0; k < 60; k++) { const V2 z = x + (y - x) * (gx / (gx - gy)); bool w; const double gz = sdist(Q, P.eval<double>(z.u, z.v), &c, &w, have ? &c : nullptr); have = true; if (!w) { ok = false; break; } if (std::fabs(gz) < 1e-13 * diag) { x = z; break; } if ((gz > 0) == (gx > 0)) { x = z; gx = gz; if (last == 1) gy *= 0.5; last = 1; } else { y = z; gy = gz; if (last == 2) gx *= 0.5; last = 2; } } if (!ok) continue;      /* regula falsi, Illinois rule */
          V3 X = P.eval<double>(x.u, x.v); if (std::fabs(sdist(Q, X)) > tol || !inside_both(f, g, X, 100 * tol)) continue;      /* the distance jumps where the nearest point does */ V2 a2 = project(A, X), b2 = project(B, X); V3 dr = cross(A.normal(a2.u, a2.v), B.normal(b2.u, b2.v)); double n = norm(dr); if (n < 1e-6) continue; dr = dr * (1 / n);
          if (known_edge(X)) continue;
          closed(X, dr, 1e-2 * scale); } } } } }
  struct Wire { std::vector<std::pair<int, int>> ed; BoxTree tree; }; std::map<int, Wire> wires_;      // edges of the triangles of a face
  const Wire &wire(int f) { auto it = wires_.find(f); if (it != wires_.end()) return it->second; Wire &w = wires_[f]; const Facets &T = m.facets(f); for (auto &t : T.t) for (int k = 0; k < 3; k++) w.ed.push_back({std::min(t[k], t[(k + 1) % 3]), std::max(t[k], t[(k + 1) % 3])}); std::sort(w.ed.begin(), w.ed.end()); w.ed.erase(std::unique(w.ed.begin(), w.ed.end()), w.ed.end());
    std::vector<BBox> b(w.ed.size()); for (size_t i = 0; i < b.size(); i++) { b[i].add(T.x[w.ed[i].first]); b[i].add(T.x[w.ed[i].second]); } w.tree = BoxTree(b); return w; }
  void split_loop(int f, int g, int v, const std::vector<V3> &p) { size_t h = p.size() / 2; if (p.size() < 4) throw std::runtime_error("boolean: degenerate intersection loop"); int w = new_vertex(p[h], {}, {m.F[f].surf, m.F[g].surf}); add_section(f, g, v, w, std::vector<V3>(p.begin(), p.begin() + h + 1)); add_section(f, g, w, v, std::vector<V3>(p.begin() + h, p.end())); }

  std::vector<V2> hpoly(int f, const HE &h) { return m.epoly_uv(m.F[f].surf, h.e, h.rev); }
  void split_faces() {
    for (int a = 0; a < 2; a++) for (int f : F[a]) { if (fsplit.count(f)) continue; std::vector<std::vector<HE>> L; bool same = true; std::map<int, std::array<int, 2>> whose; for (auto &l : m.F[f].loops) { L.emplace_back(); for (auto &h : l) { auto &s = split[h.e]; if (s.size() != 1 || s[0].e != h.e) same = false; if (!h.rev) for (auto &p : s) L.back().push_back({p.e, p.rev}); else for (size_t k = s.size(); k-- > 0;) L.back().push_back({s[k].e, !s[k].rev}); for (auto &p : s) { auto it = whose.emplace(p.e, std::array<int, 2>{h.e, -1}).first; if (it->second[0] != h.e) it->second[1] = h.e; } } }
      // Two edges of the outline that became one: the narrow part of the face between them is gone, and the outline does not go there and back.
      bool gone = false; for (auto &q : whose) if (q.second[1] >= 0) { gone = true; for (auto &l : L) l.erase(std::remove_if(l.begin(), l.end(), [&](const HE &h) { return h.e == q.first; }), l.end()); }
      auto &in = inner[f]; if (in.empty() && !gone) { if (same) { fsplit[f] = {f}; continue; } Face n = m.F[f]; n.loops = L; m.F.push_back(n); fsplit[f] = {(int)m.F.size() - 1}; continue; }
      std::vector<HE> H; for (auto &l : L) H.insert(H.end(), l.begin(), l.end()); if (H.empty() && gone) { fsplit[f] = {}; continue; } for (int e : in) { H.push_back({e, false}); H.push_back({e, true}); }
      auto from = [&](const HE &h) { return h.rev ? m.E[h.e].v1 : m.E[h.e].v0; }; auto to = [&](const HE &h) { return h.rev ? m.E[h.e].v0 : m.E[h.e].v1; }; const auto &Sf = S(f);
      // outgoing directions at each vertex: half-edge i (from its start) and the reverse of each half-edge arriving there
      std::map<int, int> pole; struct Out { double ang; int h; bool arriving; }; std::map<int, std::vector<Out>> at; auto dir = [&](int e, bool rev, double secant) { int v = rev ? m.E[e].v1 : m.E[e].v0; V3 X = m.V[v].x; V2 uv = project(Sf, X);
        if (Sf.type == ST::Nurbs) { auto po = pole.find(v); if (po == pole.end()) po = pole.emplace(v, pole_side(Sf, uv, X)).first; if (po->second) {      // edges leave a pole in the order of the other coordinate
            const int k = po->second; const double fr = secant > 0 ? std::min(0.5, secant / m.E[e].len) : 1e-3; const V2 q = project(Sf, m.epoint(e, rev ? 1 - fr : fr)); const double u0 = (*Sf.ku)[Sf.pu], u1 = (*Sf.ku)[Sf.nu], v0 = (*Sf.kv)[Sf.pv], v1 = (*Sf.kv)[Sf.nv], a = (q.u - u0) / (u1 - u0) - 0.5, b = (q.v - v0) / (v1 - v0) - 0.5; return k == 1 ? b : k == 2 ? PI - b : k == 3 ? PI / 2 - a : -PI / 2 + a; } }
        if (Sf.type == ST::Apex && len2(uv) < 1e-12 * diag * diag) { V3 Y = m.epoint(e, rev ? 1 - 1e-3 : 1e-3); V2 q = project(Sf, Y); V2 d = q - uv; return std::atan2(d.v, d.u); }
        V3 x, su, sv; Sf.d1(uv.u, uv.v, x, su, sv); V3 n = unit(cross(su, sv)), e1 = unit(su), e2 = cross(n, e1), T; if (secant > 0) { double fr = std::min(0.5, secant / m.E[e].len); T = m.epoint(e, rev ? 1 - fr : fr) - m.epoint(e, rev ? 1 : 0); } else { T = m.etangent(e, rev ? 1 : 0) * (rev ? -1.0 : 1.0); const Edge &q = m.E[e]; if (q.curve < 0 && !q.fit && sine(q.s1, q.s2, X) < 1e-4) for (size_t k = 1; k < q.poly.size(); k++) { T = q.poly[rev ? q.poly.size() - 1 - k : k] - X; if (norm(T) > 1e-5 * diag) break; } }      /* no direction from the normals where the surfaces touch */ return std::atan2(dot(T, e2), dot(T, e1)); };
      for (size_t i = 0; i < H.size(); i++) { at[from(H[i])].push_back({dir(H[i].e, H[i].rev, 0), (int)i, false}); at[to(H[i])].push_back({dir(H[i].e, !H[i].rev, 0), (int)i, true}); }
      auto angdiff = [](double x, double y) { double d = std::fabs(x - y); return std::min(d, 2 * PI - d); };
      for (auto &q : at) { auto &o = q.second; double ml = 1e300; for (auto &z : o) ml = std::min(ml, m.E[H[z.h].e].len); std::vector<char> tie(o.size(), 0); std::vector<double> with(o.size()); for (size_t i = 0; i < o.size(); i++) { with[i] = o[i].ang; for (size_t j = o.size(); j-- > 0;) if (angdiff(o[i].ang, o[j].ang) < 1e-4) { if (H[o[i].h].e != H[o[j].h].e) tie[i] = 1; with[i] = o[j].ang; } }      /* one tangent for all of them: that of a vertex beside the curve is not exact */
        // then the directions to points a little farther decide, still farther for curves with a contact of higher order
        std::vector<double> sec(o.size(), 0); bool open = std::count(tie.begin(), tie.end(), 1) > 0; for (double far : {0.02, 0.1, 0.3, 0.5}) { if (!open) break; open = false; for (size_t i = 0; i < o.size(); i++) if (tie[i]) { const double d = dir(H[o[i].h].e, H[o[i].h].rev != o[i].arriving, far * ml) - with[i]; sec[i] = d - 2 * PI * std::round(d / (2 * PI)); }
          for (size_t i = 0; i < o.size(); i++) for (size_t j = 0; j < i; j++) if (tie[i] && tie[j] && with[i] == with[j] && H[o[i].h].e != H[o[j].h].e && std::fabs(sec[i] - sec[j]) < 1e-6) open = true; }
        for (size_t i = 0; i < o.size(); i++) if (tie[i]) o[i].ang = with[i] + 1e-3 * sec[i]; }
      std::vector<int> nx(H.size(), -1); for (auto &q : at) for (auto &i : q.second) if (i.arriving) { double best = 1e300; for (auto &o : q.second) if (!o.arriving) { double d = i.ang - o.ang; bool self = H[o.h].e == H[i.h].e; if (self) d = 2 * PI; else { while (d <= 1e-12) d += 2 * PI; while (d > 2 * PI) d -= 2 * PI; } if (d < best) { best = d; nx[i.h] = o.h; } } }
      std::vector<char> used(H.size(), 0); struct Lp { std::vector<HE> h; std::vector<V2> p; double a; }; std::vector<Lp> outer, hole; double amax = 0;
      for (size_t i = 0; i < H.size(); i++) { if (used[i]) continue; Lp l; size_t j = i; while (!used[j]) { used[j] = 1; l.h.push_back(H[j]); auto p = hpoly(f, H[j]); l.p.insert(l.p.end(), p.begin(), p.end() - 1); if (nx[j] < 0) throw std::runtime_error("boolean: open loop in face splitting"); j = nx[j]; pole_corner(Sf, p.back(), hpoly(f, H[j])[0], l.p); } 
if (j != i) throw std::runtime_error("boolean: inconsistent loops in face splitting"); l.a = 0; for (size_t k = 0; k < l.p.size(); k++) l.a += 0.5 * cross2(l.p[k] - l.p[0], l.p[(k + 1) % l.p.size()] - l.p[0]);
        // The sign of a narrow region is not that of its polygon: the segments between the pieces and their curves are added, as parabolas.
        double round = 0; for (size_t k = 0; k < l.p.size(); k++) round += std::sqrt(len2(l.p[(k + 1) % l.p.size()] - l.p[k])); if (std::fabs(l.a) < 3e-3 * round * round) for (auto &h : l.h) { const Edge &e = m.E[h.e]; if (e.sag == 0 && Sf.type == ST::Plane) continue; const auto q = m.epoly_uv(m.F[f].surf, h.e, false); for (size_t k = 0; k + 1 < q.size(); k++) { const V2 g = (q[k] + q[k + 1]) * 0.5, c = project(Sf, m.epoint(h.e, 0.5 * (e.pf[k] + e.pf[k + 1])), &g); l.a += (h.rev ? -2. : 2.) / 3 * cross2(c - q[k], q[k + 1] - q[k]); } }
        amax = std::max(amax, std::fabs(l.a)); outer.push_back(l); }
      for (size_t i = 0; i < outer.size();) if (outer[i].a <= 1e-12 * amax) { hole.push_back(outer[i]); outer.erase(outer.begin() + i); } else i++;
      std::vector<Face> nf; for (auto &l : outer) { Face n; n.surf = m.F[f].surf; n.tags = m.F[f].tags; n.loops = {l.h}; nf.push_back(n); }
      // Between a curved outline and its polygon the exact edges have to decide: a face with this outline alone, for a moment.
      auto within = [&](size_t i, const V3 &X, const V2 &q) { m.F.push_back(nf[i]); Face &t = m.F.back(); t.loops.resize(1); const int id = (int)m.F.size() - 1, r = m.locate(id, X, q, 0); m.uvc.erase(id); m.F.pop_back(); return r > 0; };
      for (auto &h : hole) { const V3 X = m.epoint(h.h[0].e, 0.5); auto pp = hpoly(f, h.h[0]); const V2 g = pp.size() > 2 ? pp[pp.size() / 2] : (pp[0] + pp[1]) * 0.5, q = project(Sf, X, &g); int b = -1; for (size_t i = 0; i < outer.size(); i++) {
          bool twin = false; for (auto &x : h.h) for (auto &y : outer[i].h) if (x.e == y.e) twin = true;      // the region on the other side of the hole's border
          if (!twin && (b < 0 || outer[i].a < outer[b].a) && within(i, X, q)) b = (int)i; } 
if (b < 0) throw std::runtime_error("boolean: hole outside of every outline in face splitting"); nf[b].loops.push_back(h.h); }
      for (auto &n : nf) { m.F.push_back(n); fsplit[f].push_back((int)m.F.size() - 1); } } }
  V3 smp(int f) { auto it = sample.find(f); if (it != sample.end()) return it->second; V2 c = m.interior_uv(f); return sample[f] = S(f).eval<double>(c.u, c.v); }
  void same_domain() {
    std::map<std::vector<int>, std::vector<int>> g; for (int a = 0; a < 2; a++) for (int f : F[a]) for (int s : fsplit[f]) { if (sd.count(s)) continue; std::vector<int> k; for (auto &l : m.F[s].loops) for (auto &h : l) k.push_back(h.e); std::sort(k.begin(), k.end()); bool hit = false;
          for (int r : g[k]) { V3 X = smp(s); V2 uv; bool in; double d = sdist(S(r), X, &uv, &in); if (in && std::fabs(d) <= 20 * tol && m.locate(r, X, uv, tol) >= 0) { V2 c = project(S(s), X); sd[s] = {r, dot(S(s).normal(c.u, c.v), S(r).normal(uv.u, uv.v)) > 0 ? 1 : -1}; for (auto &t : m.F[s].tags) if (std::find(m.F[r].tags.begin(), m.F[r].tags.end(), t) == m.F[r].tags.end()) m.F[r].tags.push_back(t); hit = true; break; } } if (!hit) { g[k].push_back(s); sd[s] = {s, 1}; } } }

  std::vector<std::vector<FaceUse>> shells(const std::vector<FaceUse> &u) {
    std::map<int, std::vector<std::pair<int, bool>>> at; for (size_t i = 0; i < u.size(); i++) for (auto &l : m.F[u[i].f].loops) for (auto &h : l) at[h.e].push_back({(int)i, h.rev}); std::vector<std::vector<int>> adj(u.size());
    for (auto &q : at) { auto &w = q.second; if (w.size() == 2) { adj[w[0].first].push_back(w[1].first); adj[w[1].first].push_back(w[0].first); continue; } 
if (w.size() % 2) throw std::runtime_error("boolean: result shell is not closed at an edge");
      V3 X = m.epoint(q.first, 0.5), T = unit(m.etangent(q.first, 0.5)), a, b; std::vector<double> th(w.size()); std::vector<int> ccw(w.size()); for (size_t i = 0; i < w.size(); i++) { int f = u[w[i].first].f; V2 uv = project(S(f), X); V3 n = S(f).normal(uv.u, uv.v), in = cross(n, T * (w[i].second ? -1.0 : 1.0)); if (i == 0) { a = in; b = cross(T, a); } th[i] = std::atan2(dot(in, b), dot(in, a)); ccw[i] = dot(cross(T, in), n * (double)-u[w[i].first].sign) > 0; }
      for (size_t i = 0; i < w.size(); i++) { double best = 1e300; int p = -1; for (size_t j = 0; j < w.size(); j++) if (j != i) { double d = ccw[i] ? th[j] - th[i] : th[i] - th[j]; while (d <= 1e-9) d += 2 * PI; if (d < best) { best = d; p = (int)j; } } adj[w[i].first].push_back(w[p].first); adj[w[p].first].push_back(w[i].first); } }
    std::vector<char> seen(u.size(), 0); std::vector<std::vector<FaceUse>> R; for (size_t i = 0; i < u.size(); i++) { if (seen[i]) continue; R.emplace_back(); std::vector<int> st{(int)i}; seen[i] = 1; while (!st.empty()) { int k = st.back(); st.pop_back(); R.back().push_back(u[k]); for (int j : adj[k]) if (!seen[j]) { seen[j] = 1; st.push_back(j); } } } return R; }
  std::vector<Solid> assemble(const std::vector<FaceUse> &u) {
    std::vector<Solid> R; auto sh = shells(u); std::vector<std::vector<FaceUse>> cav; for (auto &s : sh) { double v = 0, slack = 0, a = 0; const V3 O = m.E[m.F[s[0].f].loops[0][0].e].poly[0]; for (auto &q : s) v += q.sign * m.cone6(q.f, O, &a), slack += 3 * a * m.fdev(q.f); if (std::fabs(v) <= slack) v = shell_volume(m, s);      /* thinner than the triangles are exact */ 
if (v > 0) R.push_back({{s}}); else cav.push_back(s); }
    for (auto &c : cav) { V3 X = smp(c[0].f); int b = -1; double bd = 1e300; for (size_t i = 0; i < R.size(); i++) { BBox bb; for (auto &q : R[i].shells[0]) bb.add(m.fbox(q.f)); if (bb.diag() < bd && m.classify(Solid{{R[i].shells[0]}}, X, noise) > 0) { b = (int)i; bd = bb.diag(); } } if (b < 0) throw std::runtime_error("boolean: cavity outside of every solid"); R[b].shells.push_back(c); }
    return R; }
  Body run(const Body &a, const Body &b, BoolOp op) {
    const Body *B[2] = {&a, &b}; BBox bb; for (int k = 0; k < 2; k++) { collect(m, *B[k], F[k], E[k], V[k]); bb.add(m.bbox(*B[k])); for (auto &s : B[k]->solids) { solids.push_back(s); sarg.push_back(k); } sheets[k] = B[k]->faces; wires[k] = B[k]->edges; } diag = bb.diag(); tol = m.tol * diag; fine = 20 * tol; { double c = 0; for (int k = 0; k < 3; k++) c = std::max({c, std::fabs(bb.lo[k]), std::fabs(bb.hi[k])}); noise = 1e-12 * diag + 1e-15 * c; }
    trees(); vertices(); touches(); edge_edge(); edge_face();
 split_edges(); in_face(); face_face(); split_faces(); same_domain();
    // sides of every representative face with respect to every solid
    size_t ns = solids.size(); std::map<int, std::vector<std::pair<int, int>>> own; for (size_t s = 0; s < ns; s++) for (auto &sh : solids[s].shells) for (auto &u : sh) for (int q : fsplit[u.f]) own[sd[q].first].push_back({(int)s, u.sign * sd[q].second});
    std::map<int, std::pair<std::vector<char>, std::vector<char>>> side; std::set<int> reps; for (auto &q : sd) reps.insert(q.second.first);
    // Faces joined by an edge that does not belong to a solid are on the same side of it: one point decides for all of them.
    const std::vector<int> rf(reps.begin(), reps.end()); std::unordered_map<int, std::vector<int>> ef; std::vector<std::vector<int>> eds(rf.size()), mine(ns); std::vector<std::vector<char>> P(rf.size(), std::vector<char>(ns, 0)), N = P, own_ = P;
    for (size_t i = 0; i < rf.size(); i++) { for (auto &l : m.F[rf[i]].loops) for (auto &h : l) { eds[i].push_back(h.e); ef[h.e].push_back((int)i); } for (auto &o : own[rf[i]]) { (o.second > 0 ? N : P)[i][o.first] = 1; if (!own_[i][o.first]) mine[o.first].push_back((int)i); own_[i][o.first] = 1; } }
    for (size_t s = 0; s < ns; s++) { Inside I(m, solids[s]); std::unordered_set<int> wall; for (int i : mine[s]) wall.insert(eds[i].begin(), eds[i].end()); std::vector<char> seen(rf.size(), 0);
      for (size_t i0 = 0; i0 < rf.size(); i0++) { if (seen[i0] || own_[i0][s]) continue; std::vector<int> part{(int)i0}; seen[i0] = 1; for (size_t k = 0; k < part.size(); k++) for (int e : eds[part[k]]) if (!wall.count(e)) for (int j : ef[e]) if (!seen[j] && !own_[j][s]) { seen[j] = 1; part.push_back(j); }
        int c = 0; for (int i : part) if ((c = I.classify(smp(rf[i]), tol))) break; for (int i : part) if (c || (c = I.classify(smp(rf[i]), noise))) break;      /* between surfaces that nearly touch the exact side counts */
        // The point can lie on a line along which the faces touch: others of the same faces.
        if (!c) for (int i : part) { const Facets &T = m.facets(rf[i]); const size_t step = std::max<size_t>(1, T.t.size() / 12); for (size_t k = 0; k < T.t.size() && !c; k += step) { const V2 g = (T.uv[T.t[k][0]] * 0.47 + T.uv[T.t[k][1]] * 0.31 + T.uv[T.t[k][2]] * 0.22); const V3 X = S(rf[i]).eval<double>(g.u, g.v); if (m.locate(rf[i], X, g, tol) > 0) c = I.classify(X, tol); } if (c) break; }
        if (c) { for (int i : part) P[i][s] = N[i][s] = c > 0; continue; }
        for (int i : part) { const V3 X = smp(rf[i]); const V2 uv = project(S(rf[i]), X); const V3 n = S(rf[i]).normal(uv.u, uv.v) * (1e-4 * diag); P[i][s] = I.classify(X + n, 0) > 0; N[i][s] = I.classify(X - n, 0) > 0; } } }
    for (size_t i = 0; i < rf.size(); i++) side[rf[i]] = {P[i], N[i]};
    Body R; auto any = [&](const std::vector<char> &v, int arg) { for (size_t s = 0; s < ns; s++) if (v[s] && sarg[s] == arg) return true; return false; };
    std::set<int> onshell; if (op == BoolOp::Fragment) { std::map<std::vector<char>, std::vector<FaceUse>> cell; for (auto &q : side) { auto &p = q.second.first, &n = q.second.second; if (p == n) continue; if (std::count(n.begin(), n.end(), 1)) cell[n].push_back({q.first, 1}); if (std::count(p.begin(), p.end(), 1)) cell[p].push_back({q.first, -1}); onshell.insert(q.first); }
      for (auto it = cell.rbegin(); it != cell.rend(); ++it) for (auto &s : assemble(it->second)) R.solids.push_back(s); }
    else { std::vector<FaceUse> u; auto pred = [&](const std::vector<char> &v) { bool x = any(v, 0), y = any(v, 1); return op == BoolOp::Fuse ? x || y : op == BoolOp::Cut ? x && !y : x && y; }; for (auto &q : side) { bool p = pred(q.second.first), n = pred(q.second.second); if (p != n) { u.push_back({q.first, n ? 1 : -1}); onshell.insert(q.first); } } if (!u.empty()) R.solids = assemble(u); }
    // sheets
    std::set<int> sh[2]; for (int k = 0; k < 2; k++) for (int f : sheets[k]) for (int q : fsplit[f]) sh[k].insert(sd[q].first); std::set<int> bf[2]; for (auto &o : own) for (auto &s : o.second) bf[sarg[s.first]].insert(o.first); std::set<int> keep;
    for (int k = 0; k < 2; k++) for (int f : sh[k]) { if (onshell.count(f)) continue; auto &p = side[f]; auto within = [&](int arg) { return any(p.first, arg) || any(p.second, arg); }; bool other = within(1 - k) || sh[1 - k].count(f); if (op == BoolOp::Fragment) keep.insert(f); else if (op == BoolOp::Fuse) { if (!within(0) && !within(1)) keep.insert(f); } else if (op == BoolOp::Cut) { if (k == 0 && !other) keep.insert(f); } else if (other) keep.insert(f); }
    R.faces.assign(keep.begin(), keep.end());
    std::set<int> fe; { std::vector<int> x, y, z; collect(m, R, x, y, z); fe.insert(y.begin(), y.end()); } std::set<int> ke;
    for (int k = 0; k < 2; k++) for (int e : wires[k]) for (auto &p : split[e]) { if (fe.count(p.e) && op != BoolOp::Cut) continue; V3 X = m.epoint(p.e, 0.5); bool in = false; for (size_t s = 0; s < ns; s++) if (sarg[s] == 1 - k && m.classify(solids[s], X, tol) >= 0) in = true; for (int g : sheets[1 - k]) { V2 uv; bool w; if (std::fabs(sdist(S(g), X, &uv, &w)) <= tol && w && m.locate(g, X, uv, tol) >= 0) in = true; } for (int g : wires[1 - k]) for (auto &z : split[g]) if (z.e == p.e) in = true;
        if (op == BoolOp::Fragment || op == BoolOp::Fuse || (op == BoolOp::Cut && k == 0 && !in) || (op == BoolOp::Common && in)) ke.insert(p.e); }
    R.edges.assign(ke.begin(), ke.end());
    // free points
    std::set<int> kv, has; { std::vector<int> x, y, z; collect(m, R, x, y, z); has.insert(z.begin(), z.end()); }
    for (int k = 0; k < 2; k++) for (int v0 : B[k]->verts) { const int v = this->R(v0); const V3 X = m.V[v].x; bool in = false; const int o = 1 - k; for (size_t s = 0; s < ns && !in; s++) in = sarg[s] == o && m.classify(solids[s], X, tol) >= 0; for (int g : sheets[o]) { V2 uv; bool w; if (!in && std::fabs(sdist(S(g), X, &uv, &w)) <= tol && w && m.locate(g, X, uv, tol) >= 0) in = true; }
        for (int e : wires[o]) { double t; if (!in && m.eproject(e, X, t) <= tol) in = true; } bool twin = false; for (int w : B[o]->verts) twin = twin || this->R(w) == v;
        if (!has.count(v) && (op == BoolOp::Fragment || (op == BoolOp::Fuse ? !in : op == BoolOp::Cut ? k == 0 && !in && !twin : in || twin))) kv.insert(v); }
    R.verts.assign(kv.begin(), kv.end()); return R; }
};
}  // namespace
Body mk_boolean(Model &m, const Body &a, const Body &b, BoolOp op) { GF g(m); return g.run(a, b, op); }
// Shapes whose boxes are apart do not interfere: together they are one operand, so many tools cost little more than one.
// The order of the new faces follows from the groups. A rebuild with other parameters therefore keeps those of the original as long as the tools are apart.
Body mk_boolean_many(Model &m, const Body &a, const std::vector<Body> &t, BoolOp op, std::vector<int> *groups) {
  std::vector<BBox> b; for (auto &q : t) b.push_back(m.bbox(q)); BBox all = m.bbox(a); for (auto &q : b) all.add(q); for (auto &q : b) q.grow(10 * m.tol * all.diag()); const BoxTree T(b); std::vector<int> group(t.size(), -1); std::vector<Body> parts;
  bool keep = groups && groups->size() == t.size(); if (keep) for (size_t i = 0; i < t.size() && keep; i++) for (int j : T.hits(b[i])) if (j < (int)i && (*groups)[i] == (*groups)[j]) { Near A(m, t[i]), B(m, t[j]); Pair p; if (contact(A, B, 10 * m.tol * all.diag(), p) != Contact::None) { keep = false; break; } }
  for (size_t i = 0; i < t.size(); i++) { int g = 0; if (keep) g = (*groups)[i]; else { std::set<int> taken; for (int j : T.hits(b[i])) if (j != (int)i && group[j] >= 0) taken.insert(group[j]); while (taken.count(g)) g++; } group[i] = g; if (g >= (int)parts.size()) parts.resize(g + 1); Body &p = parts[g]; p.solids.insert(p.solids.end(), t[i].solids.begin(), t[i].solids.end()); p.faces.insert(p.faces.end(), t[i].faces.begin(), t[i].faces.end()); p.edges.insert(p.edges.end(), t[i].edges.begin(), t[i].edges.end()); p.verts.insert(p.verts.end(), t[i].verts.begin(), t[i].verts.end()); }
  if (groups) *groups = group; Body r = a; for (auto &p : parts) r = mk_boolean(m, r, p, op); return r; }
}  // namespace sc
