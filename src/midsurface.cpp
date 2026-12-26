// Queries for structural models: derivatives of expressions and of points on edges, and the mid-surfaces of thin walls.
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <set>
#include "build.hpp"
#include "pyconv.hpp"
namespace py = pybind11;
namespace sc {
namespace {
// f(E, c, e) for the parameters c to e of every forward pass
template <class F> void passes(Model &m, F f) {
  const auto p0 = m.pvals(); const int np = (int)p0.size();
  for (int c = 0; c < np; c += NP) { std::vector<D8> pv(p0.begin(), p0.end()); const int e = std::min(np, c + NP); for (int k = c; k < e; k++) pv[k].d[k - c] = 1; Eval<D8> E(m, pv, &m.ev(), Eval<D8>::Needed()); f(E, c, e); } }

// Mid-surfaces. Two faces of a solid with material between them, facing away from each other, are the two sides of a wall. The wall gets the surface halfway
// between them, with the outline of one side in which every neighbouring face is replaced: by itself if it is a side wall, by the mid-surface of the wall
// it belongs to at a joint, and by the normals of the wall where it passes smoothly into the next one. Faces between, e.g. fillets, are skipped. All vertices are
// intersections of these surfaces, so they follow the parameters exactly.
struct Plates;
struct Walls {
  struct Wall { int base; std::vector<int> other; int mid = -1; double t = 0, area = 0; int ref = -1, t0 = -1, t1 = -1; };      // ref: surface of the sheet if it is not mid; t0, t1: sides of a strip, which has no other face
  struct Term { int kind = 0, surf = -1, wall = -1, face = -1; };                // side, joint, smooth
  struct Pair { int f, g; double t, a; };
  Model &m; const Solid &S; Body body; const double L, tol; Inside in; std::map<int, int> sg; std::map<int, std::vector<int>> ef; std::vector<Wall> W; std::map<int, std::vector<int>> of; std::vector<int> single; bool steps; Plates *all = nullptr; int id = 0;
  struct Cut { int a, b, surf; }; std::vector<Cut> cuts;
  static std::string nm(int f) { return "face " + std::to_string(f); }
  [[noreturn]] static void fail(const std::string &s) { throw std::invalid_argument("midsurface: " + s); }
  static std::string at(const V3 &x) { char b[96]; std::snprintf(b, sizeof b, "(%.6g, %.6g, %.6g)", x.x, x.y, x.z); return b; }
  Walls(Model &m_, const Solid &s, double size, bool st) : m(m_), S(s), L(size), tol(1e-7 * size), in(m_, s), steps(st) { body.solids.push_back(s); for (auto &sh : s.shells) for (auto &u : sh) { sg[u.f] = u.sign; for (auto &l : m.F[u.f].loops) for (auto &h : l) ef[h.e].push_back(u.f); } }
  const Surf<double> &su(int s) const { return m.ev().surf(s); }
  const Surf<double> &sf(int f) const { return su(m.F[f].surf); }
  V3 normal(int s, const V3 &X) const { const auto &q = su(s); const V2 c = project(q, X); return q.normal(c.u, c.v); }
  V3 outward(int f, const V3 &X) const { return normal(m.F[f].surf, X) * double(sg.at(f)); }
  double perimeter(int f) const { double p = 0; for (auto &l : m.F[f].loops) for (auto &h : l) p += m.E[h.e].len; return p; }
  bool smooth(int e, int f, int g) const { for (double t : {0.27, 0.64}) { const V3 X = m.epoint(e, t); if (norm(outward(f, X) - outward(g, X)) > 1e-6) return false; } return true; }
  // nearest point on some surfaces, by Newton steps of least length
  bool onto(V3 &X, const std::vector<int> &s, const V3 *t = nullptr) const { const V3 G = X; for (int it = 0; it < 60; it++) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; auto row = [&](const V3 &n, double r) { g += n * r; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] += n[i] * n[j]; };
      for (int k : s) { const auto &Q = su(k); const V2 c = project(Q, X); const V3 n = Q.normal(c.u, c.v); row(n, dot(n, X - Q.eval<double>(c.u, c.v))); } if (t) row(*t, dot(*t, X - G)); pinv_solve(A, B); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z; X = X - h; if (!(norm(X - G) < 100 * L)) return false; if (norm(h) < 1e-15 * (L + norm(X))) break; }
    for (int k : s) { const auto &Q = su(k); const V2 c = project(Q, X); if (!(norm(X - Q.eval<double>(c.u, c.v)) < tol)) return false; } return true; }

  // ---------------------------------------------------------------------------------------------- pairs
  std::vector<std::pair<V3, double>> samples(int f) const { const Facets &q = m.facets(f); std::vector<std::pair<V3, double>> r; double A = 0; auto ar = [](const V3 &a, const V3 &b, const V3 &c) { return 0.5 * norm(cross(b - a, c - a)); }; for (auto &t : q.t) A += ar(q.x[t[0]], q.x[t[1]], q.x[t[2]]);
    for (auto &t : q.t) { std::vector<std::array<V3, 3>> st{{q.x[t[0]], q.x[t[1]], q.x[t[2]]}}; while (!st.empty()) { const auto z = st.back(); st.pop_back(); const double a = ar(z[0], z[1], z[2]); if (a < 1e-9 * A) continue; if (a <= A / 40) { r.push_back({(z[0] + z[1] + z[2]) * (1.0 / 3), a}); continue; }
        int k = 0; for (int i = 1; i < 3; i++) if (norm(z[(i + 1) % 3] - z[i]) > norm(z[(k + 1) % 3] - z[k])) k = i; const V3 h = (z[k] + z[(k + 1) % 3]) * 0.5; st.push_back({z[k], h, z[(k + 2) % 3]}); st.push_back({h, z[(k + 1) % 3], z[(k + 2) % 3]}); } } return r; }
  static bool same(const E3 &a, const E3 &b) { for (int k = 0; k < 3; k++) if (a[k].g != b[k].g || a[k].i != b[k].i || (!a[k].g && a[k].c != b[k].c)) return false; return true; }
  bool family(int f, int g) const { const auto &a = m.surfs[m.F[f].surf], &b = m.surfs[m.F[g].surf]; if (a.type != b.type) return false; const auto &A = sf(f), &B = sf(g); const double e = 1e-9;
    switch (a.type) { case ST::Plane: return dot(unit(cross(A.ex, A.ey)), unit(cross(B.ex, B.ey))) * sg.at(f) * sg.at(g) < -0.85;
      case ST::Cone: { const V3 z = unit(A.ez), d = B.o - A.o; return norm(cross(z, unit(B.ez))) < e && norm(d - z * dot(d, z)) < tol; } case ST::Sphere: return norm(A.o - B.o) < tol;
      case ST::Torus: return norm(A.o - B.o) < tol && norm(cross(unit(A.ez), unit(B.ez))) < e && std::fabs(A.a - B.a) < tol;
      case ST::Nurbs: { if (a.cp.size() != b.cp.size() || a.ku != b.ku || a.kv != b.kv) return false; for (size_t i = 0; i < a.cp.size(); i++) if (!same(a.cp[i], b.cp[i])) return false; return true; } default: return false; } }
  // part of f that lies over g through material, and the mean distance; -1 if the space between is not filled
  double cover(int f, int g, const std::vector<std::pair<V3, double>> &P, double &t) { double A = 0, C = 0, T = 0; const auto &G = sf(g); for (auto &p : P) { A += p.second; const V2 c = project(G, p.first); const V3 q = G.eval<double>(c.u, c.v), d = p.first - q; const double h = norm(d); if (h < tol || dot(outward(f, p.first), d) < 0.8 * h || dot(outward(g, q), d) > -0.8 * h || m.locate(g, q, c, tol) <= 0) continue;      // a point above the border of g says nothing: the line can run along a side wall
      for (double z : {0.25, 0.5, 0.75}) if (in.classify(q + d * z, tol) <= 0) return -1; C += p.second; T += h * p.second; } if (!(C > 0)) return 0; t = T / C; return C / A; }
  // The common part of two faces that are much larger than it can fall between the samples, or be narrow. It has a border on an edge of one of the faces, so points beside all edges find it,
  // and steps from there across it measure its width. The result is twice the area over the perimeter of a rectangle of this width, as for whole faces; t: distance, A: area at least
  double narrow(int f, int g, double &t, double &A) { double r = 0, len = 0; t = 0; auto rim = [&](int k, const V3 &x) { double d = 1e300; for (auto &l : m.F[k].loops) for (auto &h : l) { const auto &e = m.E[h.e].poly; for (size_t i = 0; i + 1 < e.size(); i++) { const V3 a = e[i + 1] - e[i]; const double z = std::min(1.0, std::max(0.0, dot(x - e[i], a) / dot(a, a))); d = std::min(d, norm(e[i] + a * z - x)); } } return d; };
    for (int s : {0, 1}) { const int a = s ? g : f, b = s ? f : g; const auto &F = sf(a), &G = sf(b); for (auto &l : m.F[a].loops) for (auto &h : l) { int hits = 0; for (double u : {0.04, 0.17, 0.33, 0.5, 0.67, 0.83, 0.96}) { const V3 X = m.epoint(h.e, u); const V3 v = unit(cross(normal(m.F[a].surf, X), m.etangent(h.e, u) * (h.rev ? -1.0 : 1.0))); bool any = false; const double q0 = 1e-4 * L;
            // other: foot of a point of a on b, if both are inside
            auto other = [&](double z, V3 &x, V3 &y) { const V2 c = project(F, X + v * z); x = F.eval<double>(c.u, c.v); if (m.locate(a, x, c, tol) <= 0) return false; const V2 k = project(G, x); y = G.eval<double>(k.u, k.v); const V3 d = x - y; const double n = norm(d); return n > tol && dot(outward(a, x), d) > 0.8 * n && dot(outward(b, y), d) < -0.8 * n && m.locate(b, y, k, tol) > 0; };
            V3 x, y; if (!other(q0, x, y)) continue; const double n = norm(x - y); bool full = true; for (double z : {0.25, 0.5, 0.75}) if (in.classify(y + (x - y) * z, tol) <= 0) full = false; if (!full) continue;
            for (double z : {0.55, 0.8, 1.2, 1.8, 2.7, 4.0}) { if (!other(z * n, x, y)) break; const double d = std::min(rim(a, x), rim(b, y)); if (d > r) r = d, t = n; any = true; } hits += any; }
          len = std::max(len, m.E[h.e].len * hits / 7); } }
    A = std::max(A, 2 * r * len); return r > 0 && A > 0 ? A / (A / (2 * r) + 2 * r) : 0; }
  void pairs(double limit) {
    std::vector<int> fs; std::map<int, double> width, area; for (auto &q : sg) fs.push_back(q.first); std::map<int, std::vector<std::pair<V3, double>>> P; for (int f : fs) { P[f] = samples(f); double a = 0; for (auto &p : P[f]) a += p.second; area[f] = a; width[f] = 2 * a / perimeter(f); }
    std::vector<Pair> R; for (size_t i = 0; i < fs.size(); i++) for (size_t j = 0; j < i; j++) { int f = fs[i], g = fs[j]; if (!family(f, g)) continue; if (area[f] > area[g]) std::swap(f, g); double t = 0, u = 0; { const auto &G = sf(g); const V2 c = m.interior_uv(f); const V3 X = sf(f).eval<double>(c.u, c.v); const V2 k = project(G, X); if (sf(f).type != ST::Plane && norm(X - G.eval<double>(k.u, k.v)) > (limit > 0 ? 1.5 * limit : 2 * width[f])) continue; if (sf(f).type == ST::Plane && std::fabs(sdist(G, X)) > (limit > 0 ? 4 * limit : 4 * width[f])) continue; }
      double c = cover(f, g, P[f], t); if (c < 0) continue; const double d = cover(g, f, P[g], u); if (d < 0) continue; double A = std::max(c * area[f], d * area[g]); if (!(c > 0)) t = u;
      const bool most = std::max(c, d) >= 0.05; bool edge = false; if (all && std::max(c, d) < 0.75) for (auto &l : m.F[f].loops) for (auto &h : l) for (int q : ef[h.e]) edge |= q == g; if (edge) continue; if (!all && !most) continue; const double w = 2 * A / perimeter(f); if (!most || (limit > 0 ? t > limit : t > w)) { if (!all || (limit > 0 && most)) continue; const double k = narrow(f, g, t, A); if (!(k > 0) || t > (limit > 0 ? limit : k)) continue; }
      R.push_back({f, g, t, A}); }      // edge: faces with a common edge and a smaller common part are a bevelled end, whose bevel is a side
    std::sort(R.begin(), R.end(), [](const Pair &a, const Pair &b) { return a.t < b.t; });
    // faces that lie on the same mid-surface with the same partner form one wall
    std::map<int, std::vector<int>> adj; for (size_t i = 0; i < R.size(); i++) adj[R[i].f].push_back((int)i), adj[R[i].g].push_back((int)i);
    std::vector<int> mid(R.size()), grp(R.size(), -1); for (size_t i = 0; i < R.size(); i++) mid[i] = halfway(R[i].f, R[i].g);
    auto alike = [&](int a, int b) { const int f = R[a].f == R[b].f || R[a].f == R[b].g ? R[a].f : R[a].g; for (int k : {0, 1, 2}) { const auto &p = P[f][k * (P[f].size() - 1) / 2].first; const auto &q = su(mid[a]); const V2 c = project(q, p); if (std::fabs(sdist(su(mid[b]), q.eval<double>(c.u, c.v))) > tol) return false; } return true; };
    for (size_t i = 0; i < R.size(); i++) { if (grp[i] >= 0) continue; std::vector<int> st{(int)i}, all; grp[i] = (int)i; std::map<int, int> n; while (!st.empty()) { const int k = st.back(); st.pop_back(); all.push_back(k); for (int f : {R[k].f, R[k].g}) { n[f]++; for (int j : adj[f]) if (grp[j] < 0 && alike(k, j)) grp[j] = (int)i, st.push_back(j); } }
      auto shared = [&](int f) { for (int j : adj[f]) if (std::find(all.begin(), all.end(), j) == all.end()) return true; return false; };
      int base = -1; for (auto &q : n) if (q.second == (int)all.size() && !shared(q.first) && (base < 0 || area[q.first] > area[base])) base = q.first;
      auto add = [&](int b, const std::vector<int> &ks) { Wall w; w.base = b; for (int k : ks) w.other.push_back(R[k].f == b ? R[k].g : R[k].f), w.t = R[k].t, w.area += R[k].a; w.mid = wide(mid[all[0]], 4 * w.t); const int id = (int)W.size(); W.push_back(w); of[b].push_back(id); for (int o : w.other) of[o].push_back(id); };
      // no side is whole: every pair of faces is a wall of its own, whose sheet is the common part of the outlines of both
      if (base < 0) for (int k : all) add(R[k].f, {k}); else add(base, all); }
    if (W.empty()) fail("no wall found: the solid has no two faces that face away from each other at a distance below " + (limit > 0 ? "max_thickness = " + std::to_string(limit) : std::string("their width; give max_thickness if it is thick")));
    for (int f : fs) if (!of.count(f)) single.push_back(f); }
  int halfway(int f, int g) { const auto a = m.surfs[m.F[f].surf], b = m.surfs[m.F[g].surf]; Surf<Expr> r = a; const Expr half(0.5);
    switch (a.type) { case ST::Plane: { const E3 n = unit(cross(a.ex, a.ey)) * Expr((double)sg[f]), k = unit(cross(b.ex, b.ey)) * Expr((double)sg[g]), N = n - k; const Expr c = dot(n, a.o) - dot(k, b.o); r.o = a.o + N * ((c - dot(N, a.o)) / dot(N, N)); const E3 z = unit(N); r.ex = unit(a.ex - z * dot(z, a.ex)); r.ey = cross(z, r.ex); break; }
      case ST::Cone: { const double s = dot(val(a.ez), val(b.ez)) > 0 ? 1 : -1; r.a = (a.a + b.a + b.b * dot(a.o - b.o, b.ez)) * half; r.b = (a.b + b.b * Expr(s)) * half; break; }
      case ST::Sphere: r.a = (a.a + b.a) * half; break; case ST::Torus: r.b = (a.b + b.b) * half; break;
      default: r.hasoff = true; r.off = ((a.hasoff ? a.off : Expr(0.0)) + (b.hasoff ? b.off : Expr(0.0))) * half; }
    return m.add_surf(r); }

  // ---------------------------------------------------------------------------------------------- outlines
  // the wall of face g at the point X of its border: the one whose other side lies behind the points of g beside X
  int partner(int g, const V3 &X) const { const std::vector<int> &w = of.at(g); int r = w[0]; if (w.size() > 1) { const auto &G = sf(g); const V2 c = project(G, X); const V3 n = G.normal(c.u, c.v), a = unit(cross(n, std::fabs(n.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0))), b2 = cross(n, a); std::map<int, int> votes;
      for (int k = 0; k < 12; k++) { const double z = (k + 0.37) * 3.14159265358979 / 6; const V3 y = X + (a * std::cos(z) + b2 * std::sin(z)) * (1e-4 * L); const V2 p = project(G, y); const V3 x = G.eval<double>(p.u, p.v); if (m.locate(g, x, p, tol) <= 0) continue;
        for (int i : w) { std::vector<int> fs = W[i].other; fs.push_back(W[i].base); for (int f : fs) if (f != g && f >= 0) { const auto &F = sf(f); const V2 q = project(F, x); if (m.locate(f, F.eval<double>(q.u, q.v), q, tol) > 0) { votes[i]++; break; } } } }
      int most = 0; for (auto &v : votes) if (v.second > most) most = v.second, r = v.first; if (most) return r; double b = 1e300; for (int k : w) for (int f : {W[k].base, W[k].other[0]}) { if (std::count(w.begin(), w.end(), k) && of.at(f).size() > 1) continue; const auto &q = m.facets(f); for (auto &x : q.x) if (norm(x - X) < b) b = norm(x - X), r = k; } } return r; }
  int ref(int i) const { return W[i].ref >= 0 ? W[i].ref : W[i].mid; }
  // true if the sheets o lie in the sheet f; with equal areas they are then the same
  bool within(int f, const std::vector<int> &o) const { for (int g : o) for (auto &l : m.F[g].loops) for (auto &h : l) for (double t : {0.0, 0.137, 0.31, 0.5, 0.73, 0.89}) { const V3 x = m.epoint(h.e, t); const auto &q = sf(f); if (m.locate(f, x, project(q, x), 10 * tol) < 0) return false; } return true; }
  // surface of the normals of wall i (or j) along an edge between them
  int across(int i, int j, int e, int f) { if (i > j) std::swap(i, j); const V3 X = m.epoint(e, 0.5); for (auto &c : cuts) if (c.a == i && c.b == j && std::fabs(sdist(su(c.surf), X)) < tol) return c.surf; const Edge E = m.E[e]; Surf<Expr> r; const double h = 4 * std::max(W[i].t, W[j].t); bool done = false;
    if (E.curve >= 0) { const Curve<Expr> c = m.curves[E.curve]; const Curve<double> C = m.ev().curve(E.curve); const V3 n = outward(f, X);
      if (c.type == CT::Line) { const Surf<Expr> s = m.surfs[m.F[f].surf]; Expr u, v; Proj<Expr>::uv(s, sf(f), c.o, nullptr, u, v); r.type = ST::Plane; r.o = c.o; r.ex = unit(c.ex); r.ey = s.normal(u, v); done = true; }
      else if (c.type == CT::Ellipse && is(c.a - c.b, 0)) { const V3 z = unit(cross(C.ex, C.ey)); if (std::fabs(dot(z, n)) < 1e-9) { r.type = ST::Plane; r.o = c.o; r.ex = c.ex; r.ey = c.ey; done = true; } } }
    if (!done) r = normal_wall(m, body, e, f, sg[f], h);
    cuts.push_back({i, j, m.add_surf(r)}); return cuts.back().surf; }
  Term beyond(int i, int f, int e) { if (all) { Term r; if (flush(i, f, e, r)) return r; } int from = f, cur = e; const V3 T = unit(m.etangent(e, 0.5)); V3 X = m.epoint(e, 0.5); const int mid = ref(i); std::vector<int> passed; for (int step = 0; step < 8; step++) { const auto &q = ef[cur]; if (q.size() != 2) fail("edge " + std::to_string(cur) + " does not belong to exactly two faces"); const int w = q[0] == from ? q[1] : q[0]; auto it = of.find(w); Term r; r.face = w;
      if (it != of.end()) { if (std::count(it->second.begin(), it->second.end(), i)) { r.surf = m.F[w].surf; if (step && all) return rim(i, f, e, w, cur, passed, r); if (step) fail("the wall of " + nm(f) + " has a rounded end that its mid-surface does not meet, near " + at(X)); return r; }
        const int j = partner(w, X); r.wall = j; if (all && stepped(i, f, e, j, w, cur, passed, r)) return r; if (!step && smooth(e, f, w)) { r.kind = 2; r.surf = across(i, j, e, f); return r; }
        if (all && lost(i, j, m.epoint(e, 0.5), X, passed)) return ended(i, passed, m.epoint(e, 0.5)); if (norm(cross(normal(mid, X), normal(ref(j), X))) < 1e-3) { if (!steps) fail("the mid-surfaces of " + nm(f) + " and " + nm(w) + " are parallel and do not meet, near " + at(X) + " (a step of the thickness or an offset joint); steps='open' leaves them apart"); r.kind = 0; r.surf = step ? m.F[from].surf : m.F[w].surf; return r; }
        r.kind = 1; r.surf = ref(j); if (all) far(i, f, e, r); return r; }
      if (all) { Term r; r.face = w; if (touching(i, w, X, r)) return r; }
      V3 Y = X; const int s = m.F[w].surf; if (onto(Y, {mid, s}, &T)) { const V2 c = project(su(s), Y); if (norm(Y - X) < 4 * W[i].t && m.locate(w, Y, c, tol) >= 0) { r.surf = s; return r; } }
      if (all && !step) { Term r; r.face = w; if (riser(i, w, e, r)) return r; }
      // through this face to the opposite side, in the plane normal to the edge
      passed.push_back(w);
      int next = -1; double best = 1e300; V3 Z; for (auto &l : m.F[w].loops) for (auto &h : l) { if (h.e == cur) continue; const auto &p = m.E[h.e].poly; for (size_t k = 0; k + 1 < p.size(); k++) { const double a = dot(p[k] - X, T), b = dot(p[k + 1] - X, T); if (a * b > 0 || a == b) continue; const V3 y = p[k] + (p[k + 1] - p[k]) * (a / (a - b)); if (norm(y - X) < best) best = norm(y - X), next = h.e, Z = y; } }
      if (next < 0 && all) return ended(i, passed, X);
      if (next < 0) fail("the end of the wall of " + nm(f) + " near " + at(X) + " is not understood: " + nm(w) + " lies between"); from = w; cur = next; X = Z; }
    if (all) return ended(i, passed, X);
    fail("the end of the wall of " + nm(f) + " near " + at(X) + " is not understood"); }
  int number(int i) const; bool looking = false, lost(int i, int j, const V3 &X, const V3 &Y, const std::vector<int> &passed) const; void far(int i, int f, int e, Term &r); int strip(int w, int a, int b); bool flush(int i, int f, int e, Term &r), stepped(int i, int f, int e, int j, int w, int last, std::vector<int> passed, Term &r), touching(int i, int w, const V3 &X, Term &r), riser(int i, int w, int e, Term &r); Term rim(int i, int f, int e, int w, int last, const std::vector<int> &passed, Term &r), ended(int i, const std::vector<int> &passed, const V3 &X);
  // spline surfaces end where the wall ends; a little longer, their own border does not disturb the corners there
  std::map<int, int> longer; int wide(int s, double h) { if (m.surfs[s].type != ST::Nurbs) return s; auto it = longer.find(s); if (it != longer.end()) return it->second; return longer[s] = continued_surface(m, s, h); }
  bool inner(int f, const std::vector<HE> &l) const { const auto size = [&](const std::vector<HE> &q) { BBox b; for (auto &h : q) b.add(m.E[h.e].box); return b.diag(); }; for (auto &q : m.F[f].loops) if (size(q) > size(l) * (1 + 1e-9)) return true; return false; }
  int outline(int i, int f) { const int mid = ref(i); auto loops = m.F[f].loops; std::vector<std::vector<HE>> out;
    for (auto &l : loops) { std::vector<Term> t; for (auto &h : l) { t.push_back(beyond(i, f, h.e)); if (t.back().kind == 0) t.back().surf = wide(t.back().surf, 2 * W[i].t); }
      bool gone = false; for (bool again = true; again;) { again = false; const size_t n = l.size(); if (!n) { gone = true; break; } auto start = [&](size_t k) { const HE &h = l[k % n]; return h.rev ? m.E[h.e].v1 : m.E[h.e].v0; };
      auto one = [&](size_t a, size_t b) { return t[a].surf == t[b].surf; }; std::vector<size_t> cut; for (size_t k = 0; k < n; k++) if (!one((k + n - 1) % n, k)) cut.push_back(k); const bool ring = cut.empty(); if (ring) cut = {0, n / 2};
      if (n < 2) fail("an outline of " + nm(f) + " has a single edge");
      std::vector<int> v; for (size_t k : cut) { const Term &a = t[(k + n - 1) % n], &b = t[k]; const int v0 = start(k); Vertex q; q.x = m.V[v0].x; q.surfs = {mid, a.surf, b.surf}; if (ring) { q.surfs = {mid, a.surf}; }
        int seam = -1; if (!ring) for (auto &z : ef) if ((m.E[z.first].v0 == v0 || m.E[z.first].v1 == v0) && z.second.size() == 2 && ((z.second[0] == a.face && z.second[1] == b.face) || (z.second[0] == b.face && z.second[1] == a.face))) seam = z.first;
        if (seam >= 0 && (smooth(seam, a.face, b.face))) { if (a.kind == 0 && b.kind == 0 && m.E[seam].curve >= 0) q.surfs = {mid}, q.curves = {m.E[seam].curve}; else if (a.kind == 1 && b.kind == 1) q.surfs = {mid, a.surf, across(a.wall, b.wall, seam, a.face)}; }
        if (ring) { const V3 T = m.etangent(l[k].e, l[k].rev ? 1 : 0); Surf<Expr> p; p.type = ST::Plane; V3 y = q.x; onto(y, {mid, a.surf}); const V3 z = unit(T), x = unit(std::fabs(z.x) < 0.9 ? cross(z, V3(1, 0, 0)) : cross(z, V3(0, 1, 0))), w = cross(z, x); p.o = E3(Expr(y.x), Expr(y.y), Expr(y.z)); p.ex = E3(Expr(x.x), Expr(x.y), Expr(x.z)); p.ey = E3(Expr(w.x), Expr(w.y), Expr(w.z)); q.surfs.push_back(m.add_surf(p)); q.x = y; }      // the plane only places the ends on the closed curve
        if (q.curves.empty()) { if (!onto(q.x, q.surfs)) fail("the mid-surface of " + nm(f) + " has no corner with its neighbours near " + at(q.x)); } else { const auto &C = m.ev().curve(q.curves[0]); q.x = C.eval<double>(project(C, q.x)); }
        m.V.push_back(q); const int id = (int)m.V.size() - 1; const V3 Y = m.ev().vertex(id); m.V[id].x = Y; for (int s : q.surfs) if (std::fabs(sdist(su(s), Y)) > tol) fail("the mid-surface of " + nm(f) + " has no corner with its neighbours near " + at(Y)); v.push_back(id); }
      std::vector<HE> r; for (size_t c = 0; c < cut.size(); c++) { const size_t k0 = cut[c]; size_t k1 = cut[(c + 1) % cut.size()]; if (k1 <= k0) k1 += n; const int a = v[c], b = v[(c + 1) % cut.size()], s = t[k0].surf; const V3 A = m.V[a].x, B = m.V[b].x; if (norm(B - A) < tol) {
          // both sides of a lower wall that crosses this one collapse to one line, up and down again: the sheet goes through
          if (cut.size() > 2 && one((k0 + n - 1) % n, k1 % n)) { std::vector<HE> h; std::vector<Term> z; for (size_t k = 0; k < n; k++) if (!((k >= k0 && k < k1) || k + n < k1)) h.push_back(l[k]), z.push_back(t[k]); l = h; t = z; again = true; break; }
          // a web that ends on all sides within the face leaves a slit in it, which needs no border
          if (cut.size() < 3) { if (l.size() && inner(f, l)) { l.clear(); again = true; break; } fail("the outline of " + nm(f) + " vanishes"); } fail("an edge of the mid-surface of " + nm(f) + " vanishes near " + at(A)); }
        std::vector<V3> p{A}; V3 dir; if (!(su(mid).type == ST::Plane && su(s).type == ST::Plane)) { std::vector<std::pair<V3, V3>> old; for (size_t k = k0; k < k1; k++) { const HE &h = l[k % n]; const int z = std::max(8, (int)m.E[h.e].poly.size() - 1); for (int j = k == k0 ? 1 : 0; j < z; j++) { const double u = h.rev ? 1 - double(j) / z : double(j) / z; old.push_back({m.epoint(h.e, u), m.etangent(h.e, u) * (h.rev ? -1.0 : 1.0)}); } }
          for (size_t j = 0; j < old.size(); j++) { V3 y = old[j].first; if (!onto(y, {mid, s})) fail("the mid-surface of " + nm(f) + " does not reach its neighbour near " + at(old[j].first)); if (2 * j < old.size() ? dot(y - A, old[j].second) > 1e-3 * norm(old[j].second) * norm(B - A) : dot(B - y, old[j].second) > 1e-3 * norm(old[j].second) * norm(B - A)) p.push_back(y); } }
        p.push_back(B); { V3 o; for (size_t k = k0; k < k1; k++) { const HE &h = l[k % n]; o = o + (m.V[m.E[h.e].v1].x - m.V[m.E[h.e].v0].x) * (h.rev ? -1.0 : 1.0); } if (p.size() == 2 && dot(o, B - A) <= 0) fail("the wall of " + nm(f) + " is shorter than its joints, near " + at(A)); }
        r.push_back({m.add_isect(mid, s, a, b, p), false}); }
      if (!again && !gone) out.push_back(r); } }
    const int o = W[i].other[0], sa = o < 0 ? W[i].t0 : m.F[W[i].base].surf, sb = o < 0 ? W[i].t1 : m.F[o].surf; std::vector<std::string> tags{"wall:" + std::to_string(mid) + ":" + std::to_string(sa) + ":" + std::to_string(sb) + ":" + std::to_string(id) + ":" + std::to_string(number(i))}; for (auto &q : m.F[f].tags) if (q.rfind("wall:", 0) != 0) tags.push_back(q);
    return m.add_face(mid, out, tags); }
};
#include "plates.inl"

// thickness along the normal of the mid-surface at points x(p) next to it
template <class P> P reach(const Surf<P> &s, const Surf<double> &s0, const Vec3<P> &x, const Vec3<P> &n) { const V3 X = val(x), N = val(n); double h = 0; V2 c; bool ok = false; { c = project(s0, X); h = dot(s0.eval<double>(c.u, c.v) - X, N); }
  for (int it = 0; it < 50; it++) { const V3 Y = X + N * h; c = project(s0, Y); const V3 k = s0.normal(c.u, c.v); const double d = dot(k, s0.eval<double>(c.u, c.v) - Y) / dot(k, N); if (!std::isfinite(d)) break; h += d; if (std::fabs(d) <= 1e-15 * (std::fabs(h) + norm(X))) { ok = true; break; } ok = std::fabs(d) <= 1e-9 * std::fabs(h); }
  if (!ok) throw std::invalid_argument("wall_thickness: the normal at a node does not meet the side of the wall"); const V3 k = s0.normal(c.u, c.v); const Vec3<P> y = x + n * P(h); return P(h) + dot(Vec3<P>(k), Proj<P>::fixed(s, c) - y) * P(1 / dot(k, N)); }
// normal n at the point next to X, and trace and determinant of dn/dx: an area grows by 1 + z tr + z^2 det at the height z
std::array<double, 5> shape(const Surf<double> &s, const V3 &X) { const V2 c = project(s, X); const V3 n = s.normal(c.u, c.v); std::array<double, 5> r{n.x, n.y, n.z, 0, 0}; if (s.type == ST::Plane) return r; V3 p, a, b; s.d1(c.u, c.v, p, a, b); V3 dn[2]; const double h[2] = {1e-5, s.type == ST::Cone ? 1e-5 * std::fabs(s.a) : 1e-5};
  for (int k = 0; k < 2; k++) { const double u = k ? 0 : h[0], v = k ? h[1] : 0; dn[k] = (s.normal(c.u + u, c.v + v) - s.normal(c.u - u, c.v - v)) * (0.5 / h[k]); }
  const double E = dot(a, a), F = dot(a, b), G = dot(b, b), D = E * G - F * F, l = dot(dn[0], a), m = dot(dn[0], b), m2 = dot(dn[1], a), q = dot(dn[1], b); r[3] = (l * G - (m + m2) * F + q * E) / D; r[4] = (l * q - m * m2) / D; return r; }
}  // namespace
void bind_structural(py::module_ &mod) {
  mod.def("expr_gradient", [](Model &M, py::sequence s) { const auto x = exs(s); const size_t n = x.size(), np = M.g.params.size(); py::array_t<double> v((py::ssize_t)n), d({(py::ssize_t)n, (py::ssize_t)np}); for (size_t i = 0; i < n; i++) { if (x[i].g && x[i].g != &M.g) throw std::invalid_argument("an expression belongs to another model"); v.mutable_data()[i] = x[i].c; }
    passes(M, [&](Eval<D8> &E, int c, int e) { ExprEval<D8> f{&E.x}; for (size_t i = 0; i < n; i++) { const D8 q = f(x[i]); for (int k = c; k < e; k++) d.mutable_data()[i * np + k] = q.d[k - c]; } }); return py::make_tuple(v, d); });
  // the same for expressions alone, whose graph knows the parameters
  mod.def("expr_gradient_of", [](py::sequence s) { const auto x = exs(s); const Graph *g = nullptr; for (auto &e : x) if (e.g) { if (g && g != e.g) throw std::invalid_argument("expressions of different models cannot be combined"); g = e.g; } const size_t n = x.size(), np = g ? g->params.size() : 0;
    py::array_t<double> v((py::ssize_t)n), d({(py::ssize_t)n, (py::ssize_t)np}); for (size_t i = 0; i < n; i++) v.mutable_data()[i] = x[i].c;
    for (size_t c = 0; c < np; c += NP) { std::vector<D8> pv; for (size_t k = 0; k < np; k++) { D8 q(g->x[g->params[k]]); if (k >= c && k < c + NP) q.d[k - c] = 1; pv.push_back(q); } Values<D8> r; r.lazy.reset(new Lazy<D8>); r.lazy->g = g; r.lazy->pv = pv; r.lazy->measured = [](const Graph::Node &) -> D8 { throw std::invalid_argument("coordinates measured on a shape (.expr) need the model"); }; ExprEval<D8> f{&r}; for (size_t i = 0; i < n; i++) { const D8 q = f(x[i]); for (size_t k = c; k < std::min(np, c + NP); k++) d.mutable_data()[i * np + k] = q.d[k - c]; } }
    return py::make_tuple(v, d); });
  mod.def("edge_motion", [](Model &M, int id, const std::vector<double> &f) { const size_t n = f.size(), np = M.g.params.size(); (void)M.E.at(id); py::array_t<double> x({(py::ssize_t)n, (py::ssize_t)3}), d({(py::ssize_t)n, (py::ssize_t)3, (py::ssize_t)np}); for (size_t i = 0; i < n; i++) { const V3 X = M.epoint(id, f[i]); for (int j = 0; j < 3; j++) x.mutable_data()[3 * i + j] = X[j]; }
    passes(M, [&](Eval<D8> &E, int c, int e) { for (size_t i = 0; i < n; i++) { const Vec3<D8> q = E.edge(id, f[i]); for (int j = 0; j < 3; j++) for (int k = c; k < e; k++) d.mutable_data()[(3 * i + j) * np + k] = q[j].d[k - c]; } }); return py::make_tuple(x, d); });
  // walls of all solids of a body: for each the sheet of one side and those of the other; the second list is empty if the first sheet is the whole wall
  mod.def("midsurface", [](Model &M, const Body &b, double limit, bool open) { const double L = M.bbox(b).diag(); std::vector<std::pair<int, std::vector<int>>> r; for (size_t k = 0; k < b.solids.size(); k++) { Walls w(M, b.solids[k], L, open); w.id = (int)k; w.pairs(limit); for (size_t i = 0; i < w.W.size(); i++) { std::vector<int> o; if (w.of[w.W[i].base].size() > 1 && w.of[w.W[i].other[0]].size() > 1) o.push_back(w.outline((int)i, w.W[i].other[0])); r.push_back({w.outline((int)i, w.W[i].base), o}); } } return r; });
  mod.def("plates", &plates);
  // distance of points from a surface of any kind
  mod.def("surface_distance", [](Model &M, int k, py::array_t<double, py::array::c_style | py::array::forcecast> X) { const size_t n = X.shape(0); py::array_t<double> r((py::ssize_t)n); const auto &S = M.ev().surf(k); for (size_t i = 0; i < n; i++) r.mutable_data()[i] = sdist(S, V3(X.data()[3 * i], X.data()[3 * i + 1], X.data()[3 * i + 2])); return r; });
  // points spread over the faces of a solid
  mod.def("face_samples", [](Model &M, const Body &b, int k) { Walls w(M, b.solids.at(k), M.bbox(b).diag(), true); std::vector<V3> x; std::vector<int> f; for (auto &q : w.sg) for (auto &p : w.samples(q.first)) x.push_back(p.first), f.push_back(q.first); py::array_t<double> r({(py::ssize_t)x.size(), (py::ssize_t)3}); for (size_t i = 0; i < x.size(); i++) for (int j = 0; j < 3; j++) r.mutable_data()[3 * i + j] = x[i][j]; return py::make_tuple(r, f); });
  mod.def("wall_reach", [](Model &M, int mid, int a, int b, py::array_t<double, py::array::c_style | py::array::forcecast> X, py::object D, bool curved) { const size_t n = X.shape(0); const size_t np = D.is_none() ? 0 : M.g.params.size(); py::array_t<double> t({(py::ssize_t)n, (py::ssize_t)2}), g({(py::ssize_t)n, (py::ssize_t)5}), d({(py::ssize_t)n, (py::ssize_t)2, (py::ssize_t)np}); const double *x = X.data(); auto side = [&](auto &E, const auto &p, auto &r0, auto &r1) { using P = std::decay_t<decltype(p.x)>; const auto &q = E.surf(mid), &sa = E.surf(a), &sb = E.surf(b); const auto &q0 = M.ev().surf(mid); P u, v; Proj<P>::uv(q, q0, p, nullptr, u, v); const Vec3<P> k = q.normal(u, v); r0 = reach<P>(sa, M.ev().surf(a), p, k); r1 = reach<P>(sb, M.ev().surf(b), p, k); };
    for (size_t i = 0; i < n; i++) { double r[2]; side(M.ev(), V3(x[3 * i], x[3 * i + 1], x[3 * i + 2]), r[0], r[1]); t.mutable_data()[2 * i] = r[0]; t.mutable_data()[2 * i + 1] = r[1]; if (!curved) continue; const auto k = shape(M.ev().surf(mid), V3(x[3 * i], x[3 * i + 1], x[3 * i + 2])); std::copy(k.begin(), k.end(), g.mutable_data() + 5 * i); }
    if (np) { auto A = D.cast<py::array_t<double, py::array::c_style | py::array::forcecast>>(); const double *q = A.data(); passes(M, [&](Eval<D8> &E, int c, int e) { for (size_t i = 0; i < n; i++) { Vec3<D8> p; for (int j = 0; j < 3; j++) { p[j] = D8(x[3 * i + j]); for (int k = c; k < e; k++) p[j].d[k - c] = q[(3 * i + j) * np + k]; } D8 r[2]; side(E, p, r[0], r[1]); for (int j = 0; j < 2; j++) for (int k = c; k < e; k++) d.mutable_data()[(2 * i + j) * np + k] = r[j].d[k - c]; } }); }
    return py::make_tuple(t, d, g); }, py::arg("model"), py::arg("mid"), py::arg("a"), py::arg("b"), py::arg("X"), py::arg("D"), py::arg("curved") = false);      // curved: also the normal of the sheet and its curvatures
  // unit tangent along u of a face, and the chart normal, at points on it
  mod.def("chart_directions", [](Model &M, int f, py::array_t<double, py::array::c_style | py::array::forcecast> X) { const size_t n = X.shape(0); py::array_t<double> r({(py::ssize_t)n, (py::ssize_t)2, (py::ssize_t)3}); const auto &S = M.ev().surf(M.F.at(f).surf); for (size_t i = 0; i < n; i++) { const double *x = X.data() + 3 * i; const V2 c = project(S, V3(x[0], x[1], x[2])); V3 p, a, b; S.d1(c.u, c.v, p, a, b); a = unit(a); const V3 k = S.normal(c.u, c.v); for (int j = 0; j < 3; j++) r.mutable_data()[6 * i + j] = a[j], r.mutable_data()[6 * i + 3 + j] = k[j]; } return r; });
  // fractions between which a point of the edge is a smooth function of the fraction
  mod.def("edge_breaks", [](const Model &M, int id) { const Edge &e = M.E.at(id); const bool one = e.fit || (e.curve >= 0 && M.curves[e.curve].type != CT::Nurbs); return one ? std::vector<double>{0, 1} : e.pf; });
}
}  // namespace sc
