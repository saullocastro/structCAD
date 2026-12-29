// Offset of solids with unchanged topology: every surface moves along its outward normal by its own distance, and vertices
// and edges are solved again on the moved surfaces, so parameter derivatives stay exact. Used for shelling.
#include <cstdio>
#include <deque>
#include <functional>
#include <set>
#include "build.hpp"
#include "distance.hpp"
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
std::vector<E3> combine(const std::vector<std::vector<double>> &W, const std::vector<E3> &P, int off, int step) { std::vector<E3> r; for (auto &w : W) r.push_back(weighted(w, [&](size_t j) -> const E3 & { return P[off + j * step]; })); return r; }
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

// Is the outline of a face in order: does no edge cross another one, do the holes lie inside the first loop and outside of each other? add_face() turns loops until this looks right, so the
// moved face is compared with the old one: from, to are the old and the moved loops, edge by edge. A ring that is thinner than the way of its two loops turns over without any crossing.
int turned(const std::vector<std::vector<HE>> &loops, const std::vector<HE> &l) {      // 0: goes the same way in the loops of the face, 1: the other way, -1: not seen
  for (auto &h : l) { int n = 0, same = 0; for (auto &q : loops) for (auto &k : q) if (k.e == h.e) n++, same += k.rev == h.rev; if (n == 1) return !same; } return -1; }
bool in_order(const Model &m, int f, int old = -1, const std::vector<std::vector<HE>> &from = {}, const std::vector<std::vector<HE>> &to = {}) {
  const auto &F = m.F[f]; if (old >= 0) for (size_t i = 0; i < to.size(); i++) { const int a = turned(m.F[old].loops, from[i]), b = turned(F.loops, to[i]); if (a >= 0 && b >= 0 && a != b) return false; }
  try { m.sound(f); } catch (const std::runtime_error &) { return false; } const size_t n = F.loops.size(); if (n < 2) return true;
  const auto uv = m.face_uv(f); const auto &O = m.outline(f); std::vector<size_t> end; size_t c = 0; for (auto &l : uv) end.push_back(c += l.size()); if (c != O.seg.size()) return true;      // a face that was refined meanwhile
  for (size_t i = 0; i < n; i++) { const V2 x = (uv[i][0] + uv[i][1]) * 0.5; std::map<size_t, int> in; O.segs.walk([&](const BBox &b) { return b.hi.x >= x.u && b.lo.y <= x.v && b.hi.y >= x.v; }, [&](int k) { const size_t j = std::upper_bound(end.begin(), end.end(), (size_t)k) - end.begin(); const V2 &a = O.seg[k].first, &b = O.seg[k].second; if (j != i && (a.v > x.v) != (b.v > x.v)) { const double o = orient2(a, b, x); if ((b.v > a.v) ? o > 0 : o < 0) in[j]++; } });
    if (i) { if (in[0] % 2 == 0) return false; in.erase(0); } for (auto &q : in) if (q.second % 2) return false; }
  return true; }
// Two edges of one outline can cross by less than their chords are exact, which in_order() does not see. Where two chords come closer than that the exact curves decide.
bool meets_itself(const Model &m, int f, V3 &at) {
  std::vector<int> le; for (auto &l : m.F[f].loops) for (auto &h : l) le.push_back(h.e); std::vector<BBox> bx; bool bent = false; for (int e : le) { BBox b = m.E[e].box; b.grow(m.E[e].sag); bx.push_back(b); bent = bent || m.E[e].sag > 0; } if (!bent) return false;
  // A long edge has one sagitta for all of it. Where chords are closer than that, both are halved with exact points, each with the sagitta measured at three places of its own, half of it added; what is not apart after eight steps is near.
  const auto gap = [](const V3 &a, const V3 &b, const V3 &c, const V3 &d) { const V3 u = b - a, v = d - c, r = a - c; const double A = dot(u, u), B = dot(u, v), C = dot(v, v), D = dot(u, r), F = dot(v, r), z = A * C - B * B; if (!(A > 0) || !(C > 0)) return 0.; const auto cut = [](double x) { return std::min(1.0, std::max(0.0, x)); }; double best = 1e300;
    const auto from = [&](double x) { x = cut(x); const double y = cut((B * x + F) / C); x = cut((B * y - D) / A); best = std::min(best, norm(r + u * x - v * cut((B * x + F) / C))); }; if (z > 1e-14 * A * C) from((B * F - C * D) / z); from(0); from(1); return best; };
  struct Piece { double a, b; V3 A, B; double w; }; const auto piece = [&](int e, double a, double b, const V3 &A, const V3 &B) { Piece q{a, b, A, B, 0}; if (m.E[e].sag > 0) { const V3 u = B - A; const double l = norm(u); for (double x : {0.25, 0.5, 0.75}) { const V3 d = m.epoint(e, a + (b - a) * x) - A; q.w = std::max(q.w, l > 0 ? norm(cross(d, u)) / l : norm(d)); } q.w = 1.5 * q.w + 1e-12 * norm(A); } return q; };
  std::map<std::tuple<int, double, double>, std::array<Piece, 2>> known_halves; const auto halves_of = [&](int e, const Piece &p) -> const std::array<Piece, 2> & { const auto r = known_halves.emplace(std::make_tuple(e, p.a, p.b), std::array<Piece, 2>()); if (r.second) { const double t = 0.5 * (p.a + p.b); const V3 M = m.epoint(e, t); r.first->second = {piece(e, p.a, t, p.A, M), piece(e, t, p.b, M, p.B)}; } return r.first->second; };      // a long chord comes near many short ones
  std::function<bool(int, const Piece &, int, const Piece &, int)> joined = [&](int e, const Piece &p, int g, const Piece &q, int depth) { if (gap(p.A, p.B, q.A, q.B) > p.w + q.w) return false; if (depth == 8) return true; const bool first = p.w > q.w || (p.w == q.w && norm(p.B - p.A) > norm(q.B - q.A)); const Piece &c = first ? p : q; const int k = first ? e : g;
    for (const Piece &x : halves_of(k, c)) if (first ? joined(e, x, g, q, depth + 1) : joined(e, p, g, x, depth + 1)) return true; return false; };
  const auto turned = [](const Piece &p) { return Piece{p.b, p.a, p.B, p.A, p.w}; };
  // Two pieces that begin at a common corner. An arc leaves its chord by an angle of four times its sagitta over its length, so each lies in a cone about its chord: cones that are apart have only the corner in common.
  // Else both are halved: the outer halves have to be apart from the other edge, and the inner ones are asked again.
  std::function<bool(int, const Piece &, int, const Piece &, int)> beside = [&](int e, const Piece &p, int g, const Piece &q, int depth) { const V3 u = p.B - p.A, v = q.B - q.A; const double l = norm(u), k = norm(v); if (!(l > 0) || !(k > 0)) return true; if (std::atan2(norm(cross(u, v)), dot(u, v)) > 4 * (p.w / l + q.w / k) + 1e-6) return false; if (depth == 8) return true;
    const auto &ph = halves_of(e, p), &qh = halves_of(g, q); const Piece &p0 = ph[0], &p1 = ph[1], &q0 = qh[0], &q1 = qh[1]; return joined(e, p1, g, q0, 0) || joined(e, p0, g, q1, 0) || joined(e, p1, g, q1, 0) || beside(e, p0, g, q0, depth + 1); };
  const double size = m.fbox(f).diag(); const auto close = [&](int ep, int eq, const Edge &p, const Edge &q) { const double w = p.sag + q.sag; BBox Q = q.box; Q.grow(w); std::vector<BBox> side; for (size_t j = 0; j + 1 < q.poly.size(); j++) { BBox k; k.add(q.poly[j]); k.add(q.poly[j + 1]); side.push_back(k); } const BoxTree sides(std::move(side));
    std::vector<Piece> qs(q.poly.size()); std::vector<char> have(q.poly.size(), 0); const auto of_q = [&](int j) -> const Piece & { if (!have[j]) have[j] = 1, qs[j] = piece(eq, q.pf[j], q.pf[j + 1], q.poly[j], q.poly[j + 1]); return qs[j]; };      // measured once for all chords that come near
    for (size_t i = 0; i + 1 < p.poly.size(); i++) { BBox b; b.add(p.poly[i]); b.add(p.poly[i + 1]); if (!b.hits(Q)) continue; b.grow(w); const V3 &a = p.poly[i], u = p.poly[i + 1] - a; Piece mine; bool known = false; const auto of_p = [&]() -> const Piece & { if (!known) known = true, mine = piece(ep, p.pf[i], p.pf[i + 1], a, p.poly[i + 1]); return mine; };
      bool met = false; sides.walk([&](const BBox &k) { return !met && b.hits(k); }, [&](int j) { const V3 &c = q.poly[j], v = q.poly[j + 1] - c, r = a - c;
        int shared = 0, x0 = 0, y0 = 0; for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) if ((x ? i + 2 == p.poly.size() : i == 0) && (y ? j + 2 == (int)q.poly.size() : j == 0) && (x ? p.v1 : p.v0) == (y ? q.v1 : q.v0)) shared++, x0 = x, y0 = y;
        if (shared) { met = shared > 1 || beside(ep, x0 ? turned(of_p()) : of_p(), eq, y0 ? turned(of_q(j)) : of_q(j), 0); return; }
        const double A = dot(u, u), B = dot(u, v), C = dot(v, v), D = dot(u, r), F = dot(v, r), z = A * C - B * B;
        auto cut = [](double x) { return std::min(1.0, std::max(0.0, x)); }; double x = z > 1e-14 * A * C ? cut((B * F - C * D) / z) : 0, y = cut((B * x + F) / C); x = cut((B * y - D) / A); y = cut((B * x + F) / C); if (!met && norm(r + u * x - v * y) <= w) met = joined(ep, of_p(), eq, of_q(j), 0); }); if (met) return true; }
    return false; };
  const auto look = [&](int i, int j) { const Edge &p = m.E[le[i]], &q = m.E[le[j]]; return le[i] != le[j] && (p.sag > 0 || q.sag > 0) && close(le[i], le[j], p, q); }; bool near = false; const int n = (int)le.size();
  if (n < 12) { for (int i = 0; i < n && !near; i++) for (int j = 0; j < i && !near; j++) near = bx[i].hits(bx[j]) && look(i, j); } else { const BoxTree t(bx); for (int i = 0; i < n && !near; i++) for (int j : t.hits(bx[i])) if (j < i && look(i, j)) { near = true; break; } }
  if (!near) return false; const auto d = outline_meets(m, f, 1e-9 * size, size); if (d.empty()) return false; at = d[0].at; return true; }
// Two rings over open faces in one plane: the layers of two loops, as those of a boss and of a hole beside it, can reach over each other there although no moved face comes
// near an old one. The rings touch if their outlines come closer than the chords are exact, or if one lies in the other.
bool apart(const Model &m, int a, int b) {
  if (!m.fbox(a).hits(m.fbox(b))) return true; const auto &A = m.ev().surf(m.F[a].surf), &B = m.ev().surf(m.F[b].surf); const auto &O = m.outline(a), &Q = m.outline(b); double tol = 0; for (int f : {a, b}) for (auto &l : m.F[f].loops) for (auto &h : l) tol = std::max(tol, m.E[h.e].sag);
  const V3 x = B.eval<double>(Q.seg[0].first.u, Q.seg[0].first.v), n = A.normal(0, 0); const double size = m.fbox(a).diag(); if (std::fabs(sdist(A, x)) > 1e-9 * size || norm(cross(n, B.normal(0, 0))) > 1e-9) return true;
  auto over = [&](const V2 &q) { return project(A, B.eval<double>(q.u, q.v)); }; tol += 1e-9 * size;
  auto far = [](const V2 &p, const V2 &a, const V2 &b) { const V2 d = b - a; const double L = d.u * d.u + d.v * d.v, t = L > 0 ? std::min(1.0, std::max(0.0, ((p.u - a.u) * d.u + (p.v - a.v) * d.v) / L)) : 0; return std::hypot(p.u - a.u - d.u * t, p.v - a.v - d.v * t); };
  for (auto &s : Q.seg) { const V2 p = over(s.first), q = over(s.second); bool hit = false;
    O.segs.walk([&](const BBox &k) { return k.lo.x <= std::max(p.u, q.u) + tol && k.hi.x >= std::min(p.u, q.u) - tol && k.lo.y <= std::max(p.v, q.v) + tol && k.hi.y >= std::min(p.v, q.v) - tol; }, [&](int k) { const V2 &c = O.seg[k].first, &d = O.seg[k].second;
      hit = hit || std::min({far(p, c, d), far(q, c, d), far(c, p, q), far(d, p, q)}) <= tol || ((orient2(p, q, c) > 0) != (orient2(p, q, d) > 0) && (orient2(c, d, p) > 0) != (orient2(c, d, q) > 0)); });
    if (hit) return false; }
  auto in = [&](int f, const V3 &y) { return m.locate(f, y, project(m.ev().surf(m.F[f].surf), y), tol) > 0; };
  return !in(a, x) && !in(b, A.eval<double>(O.seg[0].first.u, O.seg[0].first.v)); }
// Do two faces of a closed shell run through each other? The triangles show where to look, which costs little as they are needed anyway; the exact faces decide wherever triangles come closer
// than both are exact: a ball can reach through a plane by less than its triangles show. Faces with a common corner are always close there, so their triangles have to cross. Triangles
// that share a node belong to neighbours; faces with a common edge are left out, as the outlines and distances tell when these run over each other.
bool pierced(const V3 *T, const V3 &p, const V3 &q) {
  const V3 n = cross(T[1] - T[0], T[2] - T[0]); const double a = dot(p - T[0], n), b = dot(q - T[0], n); if (!((a > 0 && b < 0) || (a < 0 && b > 0))) return false; const V3 x = p + (q - p) * (a / (a - b));
  for (int k = 0; k < 3; k++) if (dot(cross(T[(k + 1) % 3] - T[k], x - T[k]), n) < 0) return false; return true; }
bool parted(const V3 *T, const V3 *Q, double gap) {        // does the plane of T keep Q farther away than the gap?
  const V3 n = cross(T[1] - T[0], T[2] - T[0]); const double a = dot(Q[0] - T[0], n), b = dot(Q[1] - T[0], n), c = dot(Q[2] - T[0], n), g = gap * norm(n); return (a > g && b > g && c > g) || (a < -g && b < -g && c < -g); }
bool aside(const V3 *T, const V3 *Q, double gap) {        // does a plane along an edge of each, or upright on an edge of one, keep them farther apart than the gap?
  const V3 n[2] = {cross(T[1] - T[0], T[2] - T[0]), cross(Q[1] - Q[0], Q[2] - Q[0])}; const auto keeps = [&](const V3 &d) { const double l = norm(d); if (!(l > 0)) return false; double a = 1e300, b = -1e300, c = 1e300, e = -1e300; for (int k = 0; k < 3; k++) { const double x = dot(d, T[k] - Q[0]), y = dot(d, Q[k] - Q[0]); a = std::min(a, x); b = std::max(b, x); c = std::min(c, y); e = std::max(e, y); } return std::max(a - e, c - b) > gap * l; };
  for (int i = 0; i < 3; i++) { const V3 u = T[(i + 1) % 3] - T[i], v = Q[(i + 1) % 3] - Q[i]; if (keeps(cross(n[0], u)) || keeps(cross(n[1], v))) return true; for (int j = 0; j < 3; j++) if (keeps(cross(u, Q[(j + 1) % 3] - Q[j]))) return true; } return false; }
// Where a face lies in the chart of its surface, a little wider, as its outline is known by points only
Rect chart_of(const Model &m, int f) {
  const auto &S = m.ev().surf(m.F[f].surf); Rect r{{1e300, 1e300}, {-1e300, -1e300}}; for (auto &s : m.outline(f).seg) for (auto &q : {s.first, s.second}) r.lo = {std::min(r.lo.u, q.u), std::min(r.lo.v, q.v)}, r.hi = {std::max(r.hi.u, q.u), std::max(r.hi.v, q.v)};
  double sag = 0; for (auto &l : m.F[f].loops) for (auto &h : l) sag = std::max(sag, m.E[h.e].sag); if (S.type == ST::Plane) { r.lo = r.lo - V2{sag, sag}; r.hi = r.hi + V2{sag, sag}; return r; } if (S.type != ST::Nurbs) { const V2 g = sag > 0 ? (r.hi - r.lo) * 0.05 : V2{0, 0}; return {r.lo - g, r.hi + g}; }
  const V2 lo{(*S.ku)[S.pu], (*S.kv)[S.pv]}, hi{(*S.ku)[S.nu], (*S.kv)[S.nv]}; const V2 g = (r.hi - r.lo) * 0.1; return {{std::max(lo.u, r.lo.u - g.u), std::max(lo.v, r.lo.v - g.v)}, {std::min(hi.u, r.hi.u + g.u), std::min(hi.v, r.hi.v + g.v)}}; }
// Does a block of the chart lie outside of the outline? The outline is known by points: how far the edges leave the lines between them in the chart is measured in the middle.
struct Trim {
  const Model &m; const int f; const Model::Outline &O; V2 g{0, 0};
  Trim(const Model &m_, int f_, const Rect &r) : m(m_), f(f_), O(m_.outline(f_)) {
    const auto &S = m.ev().surf(m.F[f].surf); const double su = 1 / std::max(1e-300, r.hi.u - r.lo.u), sv = 1 / std::max(1e-300, r.hi.v - r.lo.v); g = {1e-6 / su, 1e-6 / sv};
    for (auto &l : m.F[f].loops) for (auto &h : l) { const Edge &e = m.E[h.e]; const size_t step = 1 + e.pf.size() / 100; for (size_t i = 0; i + 1 < e.pf.size(); i += step) { const V2 c = project(S, m.epoint(h.e, 0.5 * (e.pf[i] + e.pf[i + 1]))); double best = 1e300; V2 d{0, 0}; if (touches({c, c})) continue;
          for (auto &s : O.seg) { const double x = (s.second.u - s.first.u) * su, y = (s.second.v - s.first.v) * sv, p = (c.u - s.first.u) * su, q = (c.v - s.first.v) * sv, n = x * x + y * y, k = n > 0 ? std::min(1.0, std::max(0.0, (p * x + q * y) / n)) : 0, z = std::hypot(p - k * x, q - k * y); if (z < best) best = z, d = {std::fabs(p - k * x) / su, std::fabs(q - k * y) / sv}; }
          g = {std::max(g.u, 2 * d.u), std::max(g.v, 2 * d.v)}; } } }
  bool touches(const Rect &r) const {
    const V2 lo = r.lo - g, hi = r.hi + g; bool met = false; O.segs.walk([&](const BBox &b) { return !met && b.lo.x <= hi.u && b.hi.x >= lo.u && b.lo.y <= hi.v && b.hi.y >= lo.v; }, [&](int k) { const V2 &a = O.seg[k].first, d = O.seg[k].second - a; int up = 0, down = 0; for (double u : {lo.u, hi.u}) for (double v : {lo.v, hi.v}) { const double c = d.u * (v - a.v) - d.v * (u - a.u); up += c > 0; down += c < 0; } met = met || (up < 4 && down < 4); }); return met; }
  bool out(const Rect &r) const {
    if (touches(r)) return false; const V2 x = (r.lo + r.hi) * 0.5; int left = 0; O.segs.walk([&](const BBox &b) { return b.hi.x >= x.u && b.lo.y <= x.v && b.hi.y >= x.v; }, [&](int k) { const V2 &a = O.seg[k].first, &b = O.seg[k].second; if ((a.v > x.v) != (b.v > x.v)) { const double o = orient2(a, b, x); left += (b.v > a.v) ? o > 0 : o < 0; } }); return left % 2 == 0; } };
bool crossed(Model &m, const std::vector<int> &faces, V3 &at, const std::vector<int> *some = nullptr) {      // some: only these against all
  std::vector<BBox> box; for (int f : faces) box.push_back(m.fbox(f)), box.back().grow(m.fdev(f)); const BoxTree all(box); BBox whole; for (auto &q : box) whole.add(q); const double tol = 1e-9 * whole.diag(); std::map<int, std::vector<int>> of, corner; std::unique_ptr<Separate> proof; std::map<int, std::unique_ptr<Trim>> trims;
  for (size_t i = 0; i < faces.size(); i++) for (auto &l : m.F[faces[i]].loops) for (auto &h : l) { of[h.e].push_back((int)i); auto &c = corner[h.rev ? m.E[h.e].v1 : m.E[h.e].v0]; if (c.empty() || c.back() != (int)i) c.push_back((int)i); }
  auto flat = [&](int i) { return m.surfs[m.F[faces[i]].surf].type == ST::Plane; }; std::vector<int> near(faces.size(), -1), touch = near;
  auto beside = [&](const Facets &P, const Facets &Q, double bulge) { const auto &t = P.t[0]; const V3 &o = P.x[t[0]], n = unit(cross(P.x[t[1]] - o, P.x[t[2]] - o)); double lo = 0, hi = 0; for (auto &x : Q.x) { const double d = dot(x - o, n); lo = std::min(lo, d - bulge); hi = std::max(hi, d + bulge); if (lo < -tol && hi > tol) return false; } return true; };      // all of Q on one side of the flat face P
  for (int i = 0; i < (int)faces.size(); i++) { if (some && std::find(some->begin(), some->end(), faces[i]) == some->end()) continue; for (auto &l : m.F[faces[i]].loops) for (auto &h : l) { for (int j : of[h.e]) near[j] = i; for (int j : corner[h.rev ? m.E[h.e].v1 : m.E[h.e].v0]) touch[j] = i; }
    for (int j : all.hits(box[i])) { if (j == i || (!some && j < i) || near[j] == i || (flat(i) && flat(j) && m.F[faces[i]].surf == m.F[faces[j]].surf)) continue;
      const Facets &A = m.facets(faces[i]), &B = m.facets(faces[j]); const bool met = touch[j] == i; const double da = met || flat(i) ? 0 : A.dev, db = met || flat(j) ? 0 : B.dev, gap = da + db; if ((flat(i) && beside(A, B, db)) || (flat(j) && beside(B, A, da))) continue; if (!proof) proof.reset(new Separate(m, tol, whole.diag())); const auto search = [&](const BlockPairs *only) { Body two; two.faces = {faces[i], faces[j]}; Near N(m, two); for (auto &q : crossings(N, 1e-9 * N.scale, -1, nullptr, only)) { at = q.p.a.x; return true; } return false; };
      // Splines by blocks: their triangles would have to be as exact as the sheet is thick. At a common corner, where no plane is between them, the triangles there have to cross.
      const auto &S = m.ev().surf(m.F[faces[i]].surf), &T = m.ev().surf(m.F[faces[j]].surf); BlockPairs open; bool hit = false; const double small = 1e-4 * whole.diag(); FacePair p; bool spline = S.type == ST::Nurbs || T.type == ST::Nurbs;
      if (spline) { const Rect r[2] = {chart_of(m, faces[i]), chart_of(m, faces[j])}; for (int k = 0; k < 2; k++) { const int f = faces[k ? j : i]; p.out[k] = [&, f, k](const Rect &q) { auto &t = trims[f]; if (!t) t.reset(new Trim(m, f, r[k])); return t->out(q); }; }
        if (met) { std::set<int> v; for (auto &l : m.F[faces[i]].loops) for (auto &h : l) v.insert(m.E[h.e].v0), v.insert(m.E[h.e].v1); for (auto &l : m.F[faces[j]].loops) for (auto &h : l) for (int x : {m.E[h.e].v0, m.E[h.e].v1}) if (v.erase(x)) p.common.push_back(m.V[x].x); p.small = small; }
        spline = blocks_apart(S, r[0], T, r[1], 10 * tol, open, &p); if (spline && (open.empty() || (!met && (*proof)(faces[i], faces[j])))) continue; if (spline && p.aside) { if (search(&open)) return true; continue; } }
      const auto corner = [&](const BBox &q) { return !spline || std::any_of(p.common.begin(), p.common.end(), [&](const V3 &x) { BBox c; c.add(x); c.grow(small); return c.hits(q); }); };
      const BoxTree &R = B.grow_tree(); for (auto &t : A.t) { const V3 P[3] = {A.x[t[0]], A.x[t[1]], A.x[t[2]]}; BBox b; for (auto &p : P) b.add(p); b.grow(gap); if (!b.hits(box[j])) continue; if (!corner(b)) continue;
        R.walk([&](const BBox &q) { return !hit && q.hits(b) && corner(q); }, [&](int k) { const V3 Q[3] = {B.x[B.t[k][0]], B.x[B.t[k][1]], B.x[B.t[k][2]]}; for (auto &p : P) for (auto &q : Q) if (norm(p - q) <= tol) return; if (gap > 0) hit = hit || (!parted(P, Q, gap) && !parted(Q, P, gap) && !aside(P, Q, gap)); else for (int e = 0; e < 3; e++) hit = hit || pierced(P, Q[e], Q[(e + 1) % 3]) || pierced(Q, P[e], P[(e + 1) % 3]); }); if (hit) break; }
      if (hit && (spline || !(*proof)(faces[i], faces[j])) && search(spline ? &open : nullptr)) return true; } }
  return false; }
struct Offset {
  Model &m; const Body &b; std::map<int, Expr> dist; double L, tol;
  std::map<std::tuple<int, int, int, double>, int> smap;    // (surface, outward side, distance) -> moved surface
  Offset(Model &m_, const Body &b_, std::map<int, Expr> d) : m(m_), b(b_), dist(std::move(d)), L(m_.bbox(b_).diag()), tol(1e-7 * L) { for (auto &q : dist) dmax = std::max(dmax, std::fabs(val(q.second))); }

  bool open = false;                                        // a sheet with free edges instead of a closed shell
  std::map<int, int> wall, nv, ne, nf;                      // side walls at the free edges of sheets; results: new vertices, edges, faces

  double d(int f) const { return val(dist.at(f)); }
  bool still(int f) const { return d(f) == 0 && dist.at(f).isconst(); }      // not for a parameter that is zero now: its derivative counts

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
    if (still(f)) return m.F[f].surf;
    const int si = m.F[f].surf; const Surf<double> S = m.ev().surf(si); V2 uv = m.interior_uv(f); V3 X = S.eval<double>(uv.u, uv.v);
    int side = sign; if (S.type != ST::Plane && S.type != ST::Nurbs) side *= dot(S.normal(uv.u, uv.v), axis_normal(S, X)) > 0 ? 1 : -1;
    const Expr h = dist.at(f); const auto key = std::make_tuple(si, side, h.i, val(h)); auto it = smap.find(key); if (it != smap.end()) return it->second;
    Surf<Expr> s = m.surfs[si]; Expr e = dist.at(f) * double(side); double de = val(e);
    auto positive = [&](double r) { if (r < 1e-6 * L) fail("the distance is larger than a radius of curvature " + where(X)); };
    switch (s.type) {
      case ST::Plane: s.o = s.o + unit(cross(s.ex, s.ey)) * e; break;
      case ST::Cone: { s.a = s.a + e * sqrt(Expr(1.0) + s.b * s.b); double r = S.a + S.b * uv.v; if (whole && S.b != 0) for (const V2 &c : m.facets(f).uv) r = std::max(r, S.a + S.b * c.v);      // with pieces that end at a tip the wide end counts
        positive(r + de / std::sqrt(1 + S.b * S.b)); break; }      // the radius where the point has gone: it moves along the axis too, in a flat cone nearly only there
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
  // With a second face g the strip holds its normals too, and the inner control points M and weights W of the arcs of a pipe of radius rad about the edge.
  struct Strip { int p; std::shared_ptr<std::vector<double>> K; std::vector<E3> X, N, G, M[3], W[2]; };
  std::map<int, Strip> strips; std::map<int, std::vector<double>> stops; std::set<int> wide; std::map<int, int> again;      // stops: parameters where a strip gets a break; wide: edges whose pipe gets two arcs per section; again: how often a strip was divided because its edge bends sharply
  bool general(int e, int f) const { const Edge &q = m.E[e]; const ST t = m.surfs[m.F[f].surf].type; if (q.curve < 0 || t == ST::Nurbs) return true; if (t == ST::Plane) return false; const auto &c = m.curves[q.curve]; return !(c.type == CT::Line || (c.type == CT::Ellipse && std::fabs(val(c.a) - val(c.b)) < 1e-12 * L)); }
  E3 normal(int f, int sign, const E3 &X) {                 // outward unit normal at a point on the face
    const int i = base(f); const Surf<double> S0 = m.ev().surf(i); if (S0.type != ST::Nurbs) { E3 n = axis_normal(m.surfs[i], X); return n * Expr(dot(val(n), outward(f, sign, val(X))) > 0 ? 1.0 : -1.0); }
    const Surf<Expr> S = m.surfs[i]; Expr u, v; Proj<Expr>::uv(S, S0, X, nullptr, u, v); return S.normal(u, v) * Expr((double)sign); }
  const Strip &strip(int e, int f, int sign, int f2 = -1, int s2 = 0, const Expr &rad = Expr(0.0)) {
    auto it = strips.find(e); if (it != strips.end()) return it->second; const Edge q = m.E[e]; std::vector<double> br{0, 1}; if (auto k = stops.find(e); k != stops.end()) br.insert(br.begin() + 1, k->second.begin(), k->second.end()); const bool isect = q.curve < 0; const int p = 9; Curve<Expr> cx; double za = 0, zb = 1;
    if (!isect) { const Curve<double> c = m.ev().curve(q.curve); if (c.type == CT::Nurbs) { std::map<double, int> mu; for (double k : *c.k) mu[k]++; for (auto &k : mu) { double z = (k.first - q.t0) / (q.t1 - q.t0); if (z > 1e-9 && z < 1 - 1e-9 && c.p - k.second < 4) br.push_back(z); } } std::sort(br.begin(), br.end());
      if (longest > 0) { cx = m.curves[q.curve]; const double D = q.t1 - q.t0; if (c.type == CT::Nurbs) { extend(cx, c, longest); const auto &K = *cx.k; const double x = (K[cx.p] - q.t0) / D, y = (K[cx.cp.size()] - q.t0) / D; za = std::min(x, y); zb = std::max(x, y); } else { za = -longest / (norm(c.d1(q.t0)) * std::fabs(D)); zb = 1 + longest / (norm(c.d1(q.t1)) * std::fabs(D)); } } }
    const Curve<double> cd = cx.map([](const auto &v) { return val(v); }); const int bs = base(f);
    const int bg = f2 < 0 ? -1 : base(f2); auto reached = [&](double z) { const auto &S = m.ev().surf(bs); const V3 X = cd.eval<double>(q.t0 + (q.t1 - q.t0) * z); V2 c = project(S, X); return norm(S.eval<double>(c.u, c.v) - X) < 1e-9 * L; };      // only where the face is continued too
    if (za < -1e-12 && reached(za)) br.insert(br.begin(), za); if (zb > 1 + 1e-12 && reached(zb)) br.push_back(zb); auto part = [&](double z) { return z < 0 || z > 1; };      // continued like the faces
    auto knots = [&](int n, std::vector<double> &u, std::vector<double> &K, std::vector<std::vector<double>> &inv) { u.clear(); for (int i = 0; i <= n; i++) u.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n); interp_matrix(u, p, K, inv); };
    // the fractions of an intersection edge are smooth between its guide points only: parameter z = the plane normal to a polynomial close to the edge
    Curve<double> g; if (isect) { std::vector<double> u, K; std::vector<std::vector<double>> inv; knots(p + 12 * again[e], u, K, inv); g.type = CT::Nurbs; g.p = p; g.k = std::make_shared<std::vector<double>>(K); for (auto &r : inv) { V3 v; for (size_t k = 0; k < u.size(); k++) v += m.epoint(e, u[k]) * r[k]; g.cp.push_back(v); } }
    // where the edge bends too sharply for one polynomial, the strip gets breaks around the worst place, closer ones each time
    struct Sharp_ {}; double worst = 0.5; auto divided = [&]() -> const Strip & { int &k = again[e]; if (k == 4) fail("an edge bends too sharply to be moved " + where(q)); std::vector<double> x = stops[e]; for (double w : {-0.12, 0.0, 0.12}) { const double z = worst + w * std::pow(0.4, k); if (z > 1e-3 && z < 1 - 1e-3 && std::none_of(x.begin(), x.end(), [&](double o) { return std::fabs(o - z) < 4e-3; })) x.push_back(z); } std::sort(x.begin(), x.end()); stops[e] = x; k++; return strip(e, f, sign, f2, s2, rad); };
    try {
    auto frac = [&](double z) { if (!isect || z <= 0 || z >= 1) return z; V3 G = g.eval<double>(z), t = unit(g.d1(z)); auto h = [&](double x) { return dot(m.epoint(e, x) - G, t); }; double w = 0.05, a = std::max(0.0, z - w), b = std::min(1.0, z + w); while (h(a) > 0 && a > 0) a = std::max(0.0, a - (w *= 1.5)); while (h(b) < 0 && b < 1) b = std::min(1.0, b + (w *= 1.5));
      double ha = h(a), hb = h(b); if (!(ha <= 0 && hb >= 0)) { worst = z; throw Sharp_(); } int side = 0; for (int k = 0; k < 100 && b - a > 1e-15; k++) { double x = hb > ha ? (a * hb - b * ha) / (hb - ha) : 0.5 * (a + b); if (k % 8 == 7) x = 0.5 * (a + b); double hx = h(x); if (std::fabs(hx) < 1e-15 * L) return x; if (hx < 0) { a = x; ha = hx; if (side == -1) hb *= 0.5; side = -1; } else { b = x; hb = hx; if (side == 1) ha *= 0.5; side = 1; } } return 0.5 * (a + b); };
    int np = (int)br.size() - 1; auto at = [&](double z, V3 &X, V3 &N, V3 *G = nullptr) { X = part(z) ? cd.eval<double>(q.t0 + (q.t1 - q.t0) * z) : m.epoint(e, frac(z)); const auto &S = m.ev().surf(bs); V2 c = project(S, X); N = S.normal(c.u, c.v) * double(sign); if (G && bg >= 0) { const auto &Q = m.ev().surf(bg); c = project(Q, X); *G = Q.normal(c.u, c.v) * double(s2); } };
    std::vector<V3> nx; double last = 1e300; for (int n = 12;; n *= 2) { nx.clear(); std::vector<double> u, K; std::vector<std::vector<double>> inv; knots(n, u, K, inv); double err = 0, most = 0;
      for (int k = 0; k < np; k++) { std::vector<V3> x(n + 1), y(n + 1), o(n + 1); for (int i = 0; i <= n; i++) { at(br[k] + (br[k + 1] - br[k]) * u[i], x[i], y[i], &o[i]); if (i || !k) nx.push_back(y[i]); } Curve<double> a; a.type = CT::Nurbs; a.p = p; a.k = std::make_shared<std::vector<double>>(K); Curve<double> b = a, d = a;
        for (auto &r : inv) { V3 v, w, q; for (int j = 0; j <= n; j++) v += x[j] * r[j], w += y[j] * r[j], q += o[j] * r[j]; a.cp.push_back(v); b.cp.push_back(w); d.cp.push_back(q); } for (int i = 0; i < n; i++) { double z = 0.5 * (u[i] + u[i + 1]); V3 X, N, G; at(br[k] + (br[k + 1] - br[k]) * z, X, N, &G); err = std::max(err, norm(a.eval<double>(z) - X) / L); err = std::max(err, norm(b.eval<double>(z) - N) * dmax / L); err = std::max(err, norm(d.eval<double>(z) - G) * dmax / L); if (err > most) most = err, worst = br[k] + (br[k + 1] - br[k]) * z; } }
      const bool floor = err < 1e-8 && err > 0.1 * last; last = err; if (err > 1e-10 && !floor && n < 96) continue; if (err > 1e-8) throw Sharp_();
      Strip r; r.p = p; std::vector<double> kv(p + 1, br[0]); for (int k = 0; k < np; k++) { for (double z : K) if (z > 0 && z < 1) kv.push_back(br[k] + (br[k + 1] - br[k]) * z); for (int j = 0; j < (k + 1 < np ? p : p + 1); j++) kv.push_back(br[k + 1]); } r.K = std::make_shared<std::vector<double>>(kv);
      std::vector<E3> x, y, y2, mid[3], wt[2]; std::vector<V3> T, D; for (int k = 0; k < np; k++) for (int i = k ? 1 : 0; i <= n; i++) { double z = i == 0 ? br[k] : i == n ? br[k + 1] : br[k] + (br[k + 1] - br[k]) * u[i], w = frac(z); x.push_back(z == 0 ? m.vexpr(q.v0) : z == 1 ? m.vexpr(q.v1) : part(z) ? cx.eval<Expr>(Expr(q.t0 + (q.t1 - q.t0) * z)) : m.eexpr(e, w)); if (isect) { V3 t = unit(g.d1(z)), c = m.etangent(e, w); T.push_back(t); D.push_back(c * (1 / dot(c, t))); } }
      if (isect) { auto drift = [&](size_t i) { E3 d = x[i] - cvec(val(x[i])); return dot(d, cvec(T[i])); }; const Expr a = drift(0), b = drift(n); for (int i = 1; i < n; i++) x[i] = x[i] + cvec(D[i]) * (a * Expr(1 - u[i]) + b * Expr(u[i]) - drift(i)); }     // variation along the edge: linear, not that of the guide points
      for (auto &X : x) y.push_back(normal(f, sign, X));
      // sections of a pipe: one arc, or two of half the angle where the normals differ by more than about 130 degrees
      if (f2 >= 0) { double lo = 1; for (size_t i = 0; i < x.size(); i++) { y2.push_back(normal(f2, s2, x[i])); lo = std::min(lo, dot(val(y[i]), val(y2[i]))); } if (lo < -1 + 1e-6) fail("an edge " + where(q) + " is too sharp for a round joint"); const bool two = lo < -0.65 || wide.count(e);
        for (size_t i = 0; i < x.size(); i++) { const E3 B = unit(y[i] + y2[i]); for (int h = 0; h < (two ? 2 : 1); h++) { const E3 a = two && h ? B : y[i], b = two && !h ? B : y2[i]; const Expr w = sqrt((Expr(1.0) + dot(a, b)) * Expr(0.5)); wt[h].push_back(E3(w, Expr(0.0), Expr(0.0))); mid[h].push_back(x[i] * w + (a + b) * (rad / (w * Expr(2.0)))); } if (two) mid[2].push_back(x[i] + B * rad); } }
      for (size_t i = 0; i < x.size(); i++) if (!(norm(val(y[i]) - nx[i]) * dmax < 1e-8 * L)) fail("an edge cannot be moved: its normals are not consistent");
      for (auto &pr : std::vector<std::pair<std::vector<E3> *, std::vector<E3> *>>{{&x, &r.X}, {&y, &r.N}, {&y2, &r.G}, {&mid[0], &r.M[0]}, {&mid[1], &r.M[1]}, {&mid[2], &r.M[2]}, {&wt[0], &r.W[0]}, {&wt[1], &r.W[1]}}) if (auto *o = pr.first; !o->empty()) for (int k = 0; k < np; k++) for (int i = k ? 1 : 0; i <= n; i++) { auto &w = *pr.second; if (i == 0 || i == n) { w.push_back((*o)[k * n + i]); continue; } E3 v(0, 0, 0); for (int j = 0; j <= n; j++) if (std::fabs(inv[i][j]) > 1e-15) v = v + (*o)[k * n + j] * Expr(inv[i][j]); w.push_back(v); }
      return strips[e] = r; }
    } catch (const Sharp_ &) { return divided(); } }
  int gsign = 1;                                            // side of the second face in curve()
  double dmax = 0;                                          // largest distance
  std::string where(const V3 &X) const { char b[96]; std::snprintf(b, sizeof b, "near (%.4g, %.4g, %.4g)", X.x + 0.0, X.y + 0.0, X.z + 0.0); return b; }
  std::string where(const Edge &q) const { return where(q.poly[q.poly.size() / 2] * 0.5 + q.poly[(q.poly.size() - 1) / 2] * 0.5); }
  int moved(const Strip &r, const Expr &h, bool second = false) { Curve<Expr> c; c.type = CT::Nurbs; c.p = r.p; c.k = r.K; for (size_t i = 0; i < r.X.size(); i++) c.cp.push_back(r.X[i] + (second ? r.G : r.N)[i] * h); return m.add_curve(c); }

  // the offset of a NURBS face is regular while 1 + d k stays positive for both principal curvatures k
  void same_side(const Facets &F, const Surf<double> &S, const Surf<double> &O) {
    for (auto &c : F.uv) { V3 X, a, b, Y, p, q; S.d1(c.u, c.v, X, a, b); O.d1(c.u, c.v, Y, p, q); double aa = dot(a, a), ab = dot(a, b), bb = dot(b, b), D = aa * bb - ab * ab; if (!(D > 1e-12 * aa * bb)) continue; auto co = [&](const V3 &z, double &x, double &y) { double r = dot(z, a), t = dot(z, b); x = (r * bb - t * ab) / D; y = (t * aa - r * ab) / D; }; double A, B, C, E; co(p, A, B); co(q, C, E);
      double det = A * E - B * C, tr = A + E; if (det < 1e-3 || tr <= 0) fail("the distance is larger than the radius of curvature at " + where(X)); } }
  void regular(int f, int si, double de) { Surf<double> S = m.ev().surf(si), O = S; O.hasoff = true; O.off = S.off + de; O.grid.reset(); same_side(m.facets(f), S, O); }
  void regular_new(int f, const FaceUse &u) { double de = d(u.f) * u.sign; const Surf<double> S = m.ev().surf(m.F[f].surf); if (S.type != ST::Nurbs) return; Surf<double> B = S; B.off = S.off - de; B.hasoff = B.off != 0; B.grid.reset(); same_side(m.facets(f), B, S); }

  // straight edge moved along the normal of a face, which is constant along it but undefined at the tip of a cone; parameter 0 to 1
  Curve<Expr> ruling(int e, int f, int sign) {
    const Edge q = m.E[e]; const auto &S = m.ev().surf(m.F[f].surf); const bool tip = S.type == ST::Apex && norm(m.V[q.v0].x - S.o) < tol; const E3 A = m.vexpr(q.v0), n = normal(f, sign, tip ? m.vexpr(q.v1) : A); Curve<Expr> c; c.type = CT::Line; c.o = A + n * dist.at(f); c.ex = m.vexpr(q.v1) - A; return c; }
  int curve(int e, int f, int g, int sf, int sg, int sign) {          // moved curve of an edge where the faces are tangent
    const Edge q = m.E[e]; if (std::fabs(d(f) - d(g)) > 1e-12 * L) fail("faces that join smoothly need the same distance (open or keep them together)");
    auto near_both = [&](const V3 &X) { if (std::fabs(sdist(m.ev().surf(sf), X)) > tol || std::fabs(sdist(m.ev().surf(sg), X)) > tol) fail("the faces at a smooth edge separate " + where(q)); };
    if (straight(e) && m.surfs[m.F[f].surf].type != ST::Nurbs && m.surfs[m.F[g].surf].type != ST::Nurbs) { const int h = m.surfs[m.F[f].surf].type == ST::Plane ? f : g; const int k = m.add_curve(ruling(e, h, h == f ? sign : gsign)); const bool far = m.surfs[m.F[h].surf].type == ST::Apex && norm(m.V[q.v0].x - m.ev().surf(m.F[h].surf).o) < tol; for (double t : {0.0, 0.3}) near_both(m.ev().curve(k).eval<double>(far ? 1 - t : t)); return k; }
    if (general(e, f) || general(e, g)) { int h = m.surfs[m.F[f].surf].type == ST::Nurbs ? g : f; int k = moved(strip(e, h, h == f ? sign : gsign), dist.at(h)); for (int i = 0; i < 5; i++) near_both(m.ev().curve(k).eval<double>(i / 4.0)); return k; }
    int h = m.surfs[m.F[f].surf].type == ST::Plane || m.surfs[m.F[f].surf].type == ST::Cone ? f : g;
    const Surf<Expr> s = m.surfs[m.F[h].surf]; Curve<Expr> c = m.curves[q.curve]; const V3 n0 = out[h];
    const E3 S0 = c.type == CT::Ellipse ? c.o + c.ex * c.a : c.o + c.ex * Expr(0.5 * (q.t0 + q.t1)); const double side = dot(val(axis_normal(s, S0)), n0) > 0 ? 1 : -1;
    auto move = [&](const E3 &X) -> E3 { return X + axis_normal(s, X) * (dist.at(h) * side); };
    if (c.type == CT::Line) c.o = c.o + (move(S0) - S0);     // the normal is constant along it
    else if (c.type == CT::Ellipse && std::fabs(val(c.a) - val(c.b)) < 1e-12 * L) {
      E3 p = move(c.o + c.ex * c.a), r = move(c.o - c.ex * c.a); c.o = (p + r) * Expr(0.5); c.a = dot(p - r, c.ex) * Expr(0.5); c.b = c.a; }
    else fail("smooth edges must be straight or circular");
    int k = m.add_curve(c); const bool line = c.type == CT::Line; for (int i = line ? 2 : 0; i < (line ? 3 : 5); i++) { double t = q.t0 + (q.t1 - q.t0) * i / 4; near_both(m.ev().curve(k).eval<double>(t)); }
    return k;
  }
  std::map<int, V3> out;                                    // outward normal of the face whose curve is being moved, at the start of the curve

  V3 outward(int f, int sign, const V3 &X) { const auto &S = m.ev().surf(m.F[f].surf); V2 c = project(S, X); return S.normal(c.u, c.v) * double(sign); }

  // outward normal of face k where curve() starts from: the start of a circle, the middle of a line
  void side_normal(int e, int k, int sign) {
    const Edge &q = m.E[e]; const auto &S = m.ev().surf(m.F[k].surf); if (q.curve < 0 || S.type == ST::Nurbs) return; const Curve<double> &c = m.ev().curve(q.curve);
    V3 X = c.eval<double>(c.type == CT::Ellipse ? 0.0 : 0.5 * (q.t0 + q.t1)), Y = m.epoint(e, 0.5); auto n = [&](const V3 &Z) { return S.type == ST::Plane ? unit(cross(S.ex, S.ey)) : axis_normal(S, Z); };
    out[k] = dot(n(Y), outward(k, sign, Y)) > 0 ? n(X) : n(X) * -1.0; }

  int free_curve(int e, int f, int sign) {                  // edge of a face moved along the normals of this face
    const Edge q = m.E[e]; if (still(f) && q.curve >= 0) return q.curve;
    if (straight(e) && m.surfs[m.F[f].surf].type != ST::Nurbs) { return m.add_curve(ruling(e, f, sign)); }
    if (general(e, f)) return moved(strip(e, f, sign), dist.at(f));
    const Surf<Expr> S = m.surfs[m.F[f].surf];
    if (S.type == ST::Plane) { E3 h = unit(cross(S.ex, S.ey)) * (dist.at(f) * double(sign)); Curve<Expr> c = m.curves[q.curve]; c.o = c.o + h; for (auto &p : c.cp) p = p + h; return m.add_curve(c); }
    side_normal(e, f, sign); return curve(e, f, f, surface(f, sign), surface(f, sign), sign); }

  V3 at(int v) const { return m.V[v].x; }
  // surfaces of normals along an edge between the distances c and a
  Surf<Expr> normal_strip(const Strip &r, const Expr &c, const Expr &a, bool second = false) const { Surf<Expr> w; w.type = ST::Nurbs; w.pu = r.p; w.pv = 1; w.nu = (int)r.X.size(); w.nv = 2; w.ku = r.K; w.kv = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 1, 1}); for (size_t i = 0; i < r.X.size(); i++) for (const Expr *h : {&c, &a}) w.cp.push_back(r.X[i] + (second ? r.G : r.N)[i] * *h); return w; }
  Surf<Expr> normal_plane(int e, int f, int sign, const Expr &h) { const Edge q = m.E[e]; const auto &S = m.ev().surf(m.F[f].surf); const E3 A = m.vexpr(q.v0), B = m.vexpr(q.v1); Surf<Expr> w; w.type = ST::Plane; w.o = A; w.ex = B - A; w.ey = normal(f, sign, S.type == ST::Apex && norm(at(q.v0) - S.o) < tol ? B : A) * h; return w; }
  Surf<Expr> between_curves(const Curve<Expr> &C, const Curve<Expr> &K, double t0, double t1) {      // the same curve twice, translated or (circles) scaled
    Surf<Expr> w; if (C.type == CT::Ellipse && std::fabs(val(C.a) - val(C.b)) < 1e-12 * L) { E3 ez = cross(C.ex, C.ey); Expr h = dot(K.o - C.o, ez); w.o = C.o; w.ex = C.ex; w.ey = C.ey; if (std::fabs(val(h)) < 1e-12 * L) return w; w.type = ST::Cone; w.ez = ez; w.a = C.a; w.b = C.a.i == K.a.i && C.a.c == K.a.c ? Expr(0.0) : (K.a - C.a) / h; w.u0 = std::min(t0, t1); w.u1 = std::max(t0, t1); w.v0 = std::min(0.0, val(h)); w.v1 = std::max(0.0, val(h)); return w; }
    Body one; one.edges = {m.add_edge(m.add_curve(C), m.add_vertex(C.eval<Expr>(Expr(t0))), m.add_vertex(C.eval<Expr>(Expr(t1))), t0, t1)}; const E3 h = C.type == CT::Nurbs ? K.cp[0] - C.cp[0] : K.o - C.o; return m.surfs[m.F[mk_extrude(m, one, h).faces[0]].surf]; }

  // ---- edges and corners of one shell
  // Seen from outside every face lies on the left of its outline. A corner is a face between the edge that arrives at a vertex and the one that
  // leaves it; the corners around a vertex form a closed fan. Each kind of edge ends differently at the moved vertex.
  enum Kind { Smooth, Sharp, Round, Free };                 // Free: border of a sheet, between its two sides
  struct Corner { int f, e, g; }; using Chain = std::vector<HE>;
  bool joints = false;                                      // round joints
  std::map<int, int> sg, sf; std::map<int, std::vector<int>> ef; std::map<int, std::vector<std::vector<HE>>> lo, nl;      // sides, moved surfaces, faces of an edge, outlines seen from outside: old, new
  std::map<int, Kind> kind; std::map<std::pair<int, int>, int> ec; std::map<int, int> pipe;      // (edge, face) -> moved curve; round edge -> surface
  std::map<std::array<int, 3>, int> endv; std::map<std::array<int, 3>, Chain> ins; std::map<std::pair<int, int>, Chain> cap;      // (edge, vertex, face) -> end; (face, vertex, arriving edge) -> further edges at the corner; (round or free edge, vertex) -> closing edges from its first face to its second
  std::vector<int> more; std::set<int> dead;                // new faces that belong to no old one; faces that vanish
  std::vector<std::unique_ptr<Eval<double>>> near;
  template <class F> bool always(F test) { if (near.empty()) near = varied(m, L); if (!test(m.ev())) return false; for (auto &e : near) if (!test(*e)) return false; return true; }
  std::map<int, bool> straight_;
  bool straight(int e) {                                    // for all parameter values
    auto it = straight_.find(e); if (it != straight_.end()) return it->second; const Edge &q = m.E[e]; bool r = q.curve >= 0 && m.curves[q.curve].type == CT::Line;
    if (!r && q.curve < 0) r = m.surfs[q.s1].type == ST::Plane && m.surfs[q.s2].type == ST::Plane;
    if (!r) r = always([&](Eval<double> &E) { const V3 a = E.vertex(q.v0), b = E.vertex(q.v1) - a; for (double t : {0.21, 0.5, 0.83}) if (!(norm(cross(E.edge(e, t) - a, b)) < 1e-11 * L * norm(b))) return false; return true; });
    return straight_[e] = r; }
  int other(int e, int v) const { return m.E[e].v0 == v ? m.E[e].v1 : m.E[e].v0; }
  V3 away(int e, int v) const { return unit(m.E[e].v0 == v ? m.etangent(e, 0) : -m.etangent(e, 1)); }      // direction of an edge from its end v

  // vertex on surfaces and curves next to X; false if they have no common point there
  bool common(const std::vector<int> &su, const std::vector<int> &cu, const V3 &X, int &id) {
    Vertex w; w.surfs = su; w.curves = cu; w.x = X; for (int c : cu) { const auto &C = m.ev().curve(c); w.x = C.eval<double>(project(C, w.x)); } m.V.push_back(w); id = (int)m.V.size() - 1; const V3 Y = m.ev().vertex(id); m.V[id].x = Y; if (!std::isfinite(norm(Y))) return false;
    for (int s : su) { const auto &S = m.ev().surf(s); if (S.type != ST::Nurbs) { if (std::fabs(sdist(S, Y)) > tol) return false; continue; } const V2 c = project(S, Y); const V3 r = Y - S.eval<double>(c.u, c.v); if (std::fabs(dot(S.normal(c.u, c.v), r)) > tol) return false; if (norm(r) > 3 * tol) fail("a NURBS face or a side wall ends before it reaches the moved sharp edge (it would have to be extended)"); }
    for (int c : cu) { const auto &C = m.ev().curve(c); if (norm(C.eval<double>(project(C, Y)) - Y) > tol) return false; } return true; }
  int vertex(const std::vector<int> &su, const std::vector<int> &cu, const V3 &X, const std::string &msg) { int i; if (!common(su, cu, X, i)) fail(msg); return i; }

  // Points on two surfaces between the vertices a and b: about the centre C, from a over the direction M (if any) to b.
  std::vector<V3> between(int s1, int s2, int a, int b, const V3 *C, const V3 *M = nullptr) {
    const V3 A = at(a), B = at(b); std::vector<V3> p{A}; if (m.surfs[s1].type == ST::Plane && m.surfs[s2].type == ST::Plane) return {A, B}; const int n = 8;
    for (int i = 1; i < n; i++) { const double t = double(i) / n; V3 X = A * (1 - t) + B * t; if (C) { const double r = norm(A - *C) * (1 - t) + norm(B - *C) * t; V3 u = unit(A - *C), w = unit(B - *C); double z = t; if (M) { if (t < 0.5) w = unit(*M), z = 2 * t; else u = unit(*M), z = 2 * t - 1; } const double q = std::acos(std::max(-1.0, std::min(1.0, dot(u, w)))); X = *C + (q < 1e-9 ? u : (u * std::sin((1 - z) * q) + w * std::sin(z * q)) * (1 / std::sin(q))) * r; }
      onto(X, {s1, s2}); p.push_back(X); }
    p.push_back(B); return p; }
  int line(int a, int b) { Curve<Expr> k; k.type = CT::Line; k.o = m.vexpr(a); k.ex = m.vexpr(b) - k.o; return m.add_edge(m.add_curve(k), a, b, 0, 1); }

  // ---- pipes of round joints: the edge moved to all directions between the normals of its two faces
  // side curves go with the parameter of the edge; the surfaces are cylinders, tori or rational splines
  int sense = 1; Expr rad{0.0};                             // sign and size of the distance at the edge or vertex looked at
  void radius(int f) { sense = d(f) > 0 ? 1 : -1; rad = dist.at(f) * double(sense); }
  E3 towards(int f, const E3 &X) { return normal(f, sg[f], X) * Expr((double)sense); }
  // Curves of the edge moved along the normals of both faces by their distances: lines, circles or splines; `rim` is the circle itself.
  std::map<int, Curve<Expr>> rim; bool whole = false; std::set<std::pair<int, int>> lost;      // whole: the pieces are chosen later (Rounded); lost: the moved cone (second) ends at its tip before it reaches this narrow rim
  void side_curves(int e) {
    if (span.count(e)) return; const Edge q = m.E[e]; const int f = ef[e][0], g = ef[e][1]; if (q.v0 == q.v1) fail("a closed edge with one vertex cannot be moved " + where(q));
    auto same = [&](int k) { const V3 n = outward(k, sg[k], m.epoint(e, 0.5)); for (double t : {0.1, 0.9}) if (norm(outward(k, sg[k], m.epoint(e, t)) - n) > 1e-9) return false; return m.surfs[m.F[k].surf].type != ST::Nurbs; };
    E3 o, z; if (straight(e) && same(f) && same(g)) { for (int k : {f, g}) ec[{e, k}] = m.add_curve(ruling(e, k, sg[k])); span[e] = {0, 1}; return; }
    if (coaxial(f, g, o, z)) { const E3 A = m.vexpr(q.v0), h = A - o, c = o + z * dot(h, z); Curve<Expr> k; k.type = CT::Ellipse; k.o = c; k.a = k.b = norm(A - c); k.ex = (A - c) / k.a; k.ey = cross(z, k.ex); double w = 0; V3 last = m.epoint(e, 0.0) - val(c); for (int i = 1; i <= 8; i++) { const V3 x = m.epoint(e, i / 8.0) - val(c); w += std::atan2(dot(cross(last, x), val(z)), dot(last, x)); last = x; } k.t1 = w; rim[e] = k; span[e] = {0, w};
      for (int j : {f, g}) { const E3 n = normal(j, sg[j], A); Curve<Expr> r = k; r.o = c + z * (dot(n, z) * dist.at(j)); r.a = r.b = k.a + dot(n, k.ex) * dist.at(j); if (val(r.a) < 1e-6 * L) { if (dead.count(j)) continue; if (const auto &C = m.surfs[m.F[j].surf]; whole && (C.type == ST::Apex || (val(C.b) != 0 && C.type == ST::Cone))) { lost.insert({e, j}); continue; } fail("the distance is larger than the radius of curvature at the edge " + where(q)); } ec[{e, j}] = m.add_curve(r); } return; }
    radius(f); const Strip &w = strip(e, f, sg[f], g, sg[g], rad * double(sense)); ec[{e, f}] = moved(w, dist.at(f)); ec[{e, g}] = moved(w, dist.at(g), true); span[e] = {0, 1}; }
  int pipe_surface(const Strip &w) {
    Surf<Expr> s; const bool two = !w.M[1].empty(); s.type = ST::Nurbs; s.pu = w.p; s.pv = 2; s.nu = (int)w.X.size(); s.nv = two ? 5 : 3; s.ku = w.K; s.kv = std::make_shared<std::vector<double>>(two ? std::vector<double>{0, 0, 0, .5, .5, 1, 1, 1} : std::vector<double>{0, 0, 0, 1, 1, 1}); const Expr h = rad * double(sense);
      auto put = [&](const E3 &p, const Expr &v) { s.cp.push_back(p); s.w.push_back(v); }; for (size_t i = 0; i < w.X.size(); i++) { put(w.X[i] + w.N[i] * h, Expr(1.0)); put(w.M[0][i] / w.W[0][i].x, w.W[0][i].x); if (two) { put(w.M[2][i], Expr(1.0)); put(w.M[1][i] / w.W[1][i].x, w.W[1][i].x); } put(w.X[i] + w.G[i] * h, Expr(1.0)); }
    return m.add_surf(s); }
  // ---- A pipe around an edge that bends more sharply than its radius runs through itself. In front of the bend lies a lens between two tips, the centres of the balls with this radius that osculate
  // the edge to third order: there r = X - C(u) fulfils r.C' = 0, r.C" = C'.C', r.C"' = 3 C'.C". From tip to tip runs the curve whose points have two feet on the edge at the distance of the radius. What lies
  // behind it on the pipe is nearer to the edge than the radius and is left out: the pipe becomes a row of faces, which share this curve and, before and after it, the sections through the tips.
  struct Fold { double z[2], v[2], from = 0, to = 0; std::vector<V3> X; std::vector<double> w; int tip[2] = {-1, -1}, cross = -1; std::array<int, 2> arc{{-1, -1}}; };      // z, v: the tips on the pipe; X at w: the curve between them
  // A row of edges that go on at vertices which are no corners, as at the seam of a cylinder: rev against the direction of the edge, flip with its faces exchanged. strip: all of them, a unit of its parameter for each.
  // half: surfaces of the faces of the pipe; low, high: their borders on the moved faces, along the row
  struct Link { int e; bool rev, flip; }; struct Row { std::vector<Link> of; std::vector<Fold> folds; std::vector<int> half; std::vector<std::vector<HE>> low, high; };
  std::vector<Row> rows; std::map<int, int> row_of; std::set<int> bent; std::map<int, std::vector<int>> split;      // bent: edges whose pipe is folded; split: side edge -> its parts
  Strip joined(const std::vector<Link> &l) {
    for (auto &q : l) if (!strips.at(q.e).M[1].empty()) for (auto &k : l) if (strips.at(k.e).M[1].empty()) wide.insert(k.e), strips.erase(k.e), strip(k.e, ef[k.e][0], sg[ef[k.e][0]], ef[k.e][1], sg[ef[k.e][1]], rad * double(sense));
    Strip r; r.K = std::make_shared<std::vector<double>>(); auto &K = *r.K; for (size_t i = 0; i < l.size(); i++) { const int f = ef[l[i].e][0], g = ef[l[i].e][1]; Strip q = strip(l[i].e, f, sg[f], g, sg[g], rad * double(sense)); std::vector<double> k = *q.K; auto lists = [](Strip &w) { return std::vector<std::vector<E3> *>{&w.X, &w.N, &w.G, &w.M[0], &w.M[1], &w.M[2], &w.W[0], &w.W[1]}; };
      if ((i && k.front() != 0) || (i + 1 < l.size() && k.back() != 1)) fail("the faces beside a folded round joint are continued " + where(m.E[l[i].e])); if (l[i].rev) { std::reverse(k.begin(), k.end()); for (double &x : k) x = 1 - x; for (auto *x : lists(q)) std::reverse(x->begin(), x->end()); } if (l[i].flip) { std::swap(q.N, q.G); if (!q.M[1].empty()) std::swap(q.M[0], q.M[1]), std::swap(q.W[0], q.W[1]); }
      if (!i) { r = q; r.K = std::make_shared<std::vector<double>>(k); continue; } auto &R = *r.K; R.pop_back(); for (size_t j = q.p + 1; j < k.size(); j++) R.push_back(k[j] + double(i)); auto a = lists(r), b = lists(q); for (size_t j = 0; j < a.size(); j++) if (!b[j]->empty()) a[j]->insert(a[j]->end(), b[j]->begin() + 1, b[j]->end()); }
    return r; }
  // The row of edges around a folded pipe, and the faces of its pipe. The neighbours belong to it if they go on smoothly, with the same faces or with faces that join these smoothly
  void unfold(int e) {
    Row R; R.of = {{e, false, false}}; auto next = [&](const Link &l, bool fore) { const Edge E = m.E[l.e]; const int v = fore != l.rev ? E.v1 : E.v0; if (fans[v].size() != 1) return false; int o = -1, n = 0; for (auto &c : fans[v][0]) if (bend(c.e)) { n++; if (c.e != l.e) o = c.e; } if (n != 2 || o < 0 || !strips.count(o) || row_of.count(o)) return false; for (auto &q : R.of) if (q.e == o) return false;
      const bool rev = (m.E[o].v0 == v) != fore; const V3 X = at(v); auto side = [&](int e_, bool flip) { const int f = ef[e_][flip ? 1 : 0]; return outward(f, sg[f], X); }; bool flip = false, ok = false; for (bool k : {false, true}) if (norm(side(l.e, l.flip) - side(o, k)) < 1e-6 && norm(side(l.e, !l.flip) - side(o, !k)) < 1e-6) flip = k, ok = true; if (!ok) return false; const Link x{o, rev, flip}; if (fore) R.of.push_back(x); else R.of.insert(R.of.begin(), x); return true; };
    // no more edges than the fold needs
    radius(ef[e][0]); bool ok = false; const Row one = R; for (int k = 0; k < 4 && !ok; k++) { R = one; const bool a = k % 2 == 1 && next(R.of.back(), true), b = k > 1 && next(R.of.front(), false); if (k && a + b < 1 + (k == 3)) continue; ok = fold(R); }
    if (!ok) fail("the distance is larger than the radius of curvature at the edge " + where(m.E[e])); for (auto &q : R.of) row_of[q.e] = (int)rows.size(); rows.push_back(R); }
  void unfold() { for (int e : bent) if (!row_of.count(e)) unfold(e); }
  // derivatives of a spline of the edge, up to the fourth
  struct Bends { Curve<double> d[5]; Bends(const Curve<double> &c) { d[0] = c; for (int k = 1; k < 5; k++) { const Curve<double> &a = d[k - 1]; Curve<double> &b = d[k]; b.type = CT::Nurbs; b.p = a.p - 1; const auto &K = *a.k; b.k = std::make_shared<std::vector<double>>(K.begin() + 1, K.end() - 1); for (size_t i = 0; i + 1 < a.cp.size(); i++) { const double h = K[i + a.p + 1] - K[i + 1]; b.cp.push_back(h > 0 ? (a.cp[i + 1] - a.cp[i]) * (a.p / h) : V3(0, 0, 0)); } } }
    V3 operator()(int k, double u) const { return d[k].eval<double>(u); } };
  // Does the pipe S around the curve c turn back anywhere? With r from the centre to a point of the section it does where r.K >= 1, K the vector of curvature. The largest value on the arc between the
  // two borders is known: radius times curvature if K points into the arc, else that of a border. Along the edge the highest places of 24 steps are followed to their top.
  static bool folded(const Surf<double> &S, const Curve<double> &c) {
    const Bends C(c); auto most = [&](double u) { const V3 X = C(0, u), T = C(1, u), a = S.eval<double>(u, 0) - X, b = S.eval<double>(u, 1) - X; const double q = dot(T, T); const V3 D = C(2, u), K = (D - T * (dot(D, T) / q)) * (1 / q); const double s = dot(cross(a, b), T) > 0 ? 1 : -1;
      return s * dot(cross(a, K), T) > 0 && s * dot(cross(K, b), T) > 0 ? norm(a) * norm(K) : std::max(dot(a, K), dot(b, K)); };
    const int n = 24; double h[n + 1]; for (int i = 0; i <= n; i++) if (!((h[i] = most(i / double(n))) < 1)) return true;
    for (int i = 0; i <= n; i++) { if (h[i] < 0.7 || (i && h[i - 1] > h[i]) || (i < n && h[i + 1] > h[i])) continue; double lo = std::max(0, i - 1) / double(n), hi = std::min(n, i + 1) / double(n);
      for (int k = 0; k < 16; k++) { const double x = lo + 0.382 * (hi - lo), y = hi - 0.382 * (hi - lo), f = most(x), g = most(y); if (!(std::max(f, g) < 1)) return true; if (f > g) hi = y; else lo = x; } }
    return false; }
  // the point with the coordinate x along k and the feet a, b on the edge, at the distance t from both
  static bool two_feet(const Bends &C, double len, const V3 &k, double x, double t, double &a, double &b, V3 &X) {
    auto at_ = [&](double u, double w, V3 &Y, double *r) { const V3 p = C(0, u), q = C(0, w), n = unit(C(1, u)), o = unit(C(1, w)); const V3 no = cross(n, o); const double D = dot(no, k); if (std::fabs(D) < 1e-14) return false; Y = (cross(o, k) * dot(n, p) + cross(k, n) * dot(o, q) + no * x) / D; r[0] = norm(Y - p) - t; r[1] = norm(Y - q) - t; return std::isfinite(r[0] + r[1]); };
    double r[2]; if (!at_(a, b, X, r)) return false;
    for (int turn = 0; turn < 40; turn++) { const double h = 1e-3 * (b - a); double p[2], q[2], p1[2], q1[2]; V3 Y; if (!at_(a + h, b, Y, p) || !at_(a - h, b, Y, p1) || !at_(a, b + h, Y, q) || !at_(a, b - h, Y, q1)) return false; const double A = (p[0] - p1[0]) / (2 * h), B = (q[0] - q1[0]) / (2 * h), c = (p[1] - p1[1]) / (2 * h), E = (q[1] - q1[1]) / (2 * h), D = A * E - B * c; if (!(std::fabs(D) > 0)) return false;
      double da = -(r[0] * E - r[1] * B) / D, db = -(A * r[1] - c * r[0]) / D; const double most = 0.3 * (b - a), step = std::max(std::fabs(da), std::fabs(db)); const double g = step > most ? most / step : 1; double f = g; const double was = std::hypot(r[0], r[1]); V3 Z; double z[2]; bool ok = false;
      for (int i = 0; i < 12 && !ok; i++, f *= 0.5) { const double u = a + da * f, w = b + db * f; if (u >= 0 && w <= len && w - u > 0.2 * (b - a) && at_(u, w, Z, z) && (std::hypot(z[0], z[1]) < was || was < 1e-14 * t)) ok = true, a = u, b = w, X = Z, r[0] = z[0], r[1] = z[1]; }
      if (!ok || step * f < 1e-14) return was < 1e-11 * t; }
    return std::hypot(r[0], r[1]) < 1e-11 * t; }

  // finds the folds of the pipe of a row and makes its parts; false if a fold is open: it reaches a moved face or an end of the row
  bool fold(Row &R) {
    const Strip w0 = joined(R.of); const int si = pipe_surface(w0), ci = moved(w0, Expr(0.0)); const Surf<double> S = m.ev().surf(si); const Bends C(m.ev().curve(ci)); const double t = val(rad), len = double(R.of.size()); auto F = [&](double u, double v, double *f) { const V3 r = S.eval<double>(u, v) - C(0, u), a = C(1, u), b = C(2, u); const double q = dot(a, a); f[0] = 1 - dot(r, b) / q; f[1] = (3 * dot(a, b) - dot(r, C(3, u))) / (q * std::sqrt(q)) * t; };
    const int per = 400, n = per * int(R.of.size()), k = 48; struct Tip { double z, v; }; std::vector<Tip> tips; std::vector<std::vector<std::array<double, 2>>> G(n + 1, std::vector<std::array<double, 2>>(k + 1)); for (int i = 0; i <= n; i++) for (int j = 0; j <= k; j++) { F(double(i) / per, double(j) / k, G[i][j].data()); if (G[i][j][0] <= 0 && (i == 0 || i == n || j == 0 || j == k)) return false; }
    for (int i = 0; i < n; i++) for (int j = 0; j < k; j++) { bool s[2][2] = {{false, false}, {false, false}}; for (int c = 0; c < 4; c++) for (int l : {0, 1}) s[l][G[i + c % 2][j + c / 2][l] > 0] = true; if (!s[0][0] || !s[0][1] || !s[1][0] || !s[1][1]) continue;
      double u = (i + 0.5) / per, v = (j + 0.5) / k, f[2]; bool ok = false; for (int turn = 0; turn < 30; turn++) { F(u, v, f); double a[2], b[2], a1[2], b1[2]; const double h = 1e-6; F(u + h, v, a); F(u - h, v, a1); F(u, v + h, b); F(u, v - h, b1); const double A = (a[0] - a1[0]) / (2 * h), B = (b[0] - b1[0]) / (2 * h), c = (a[1] - a1[1]) / (2 * h), E = (b[1] - b1[1]) / (2 * h), D = A * E - B * c; if (!(std::fabs(D) > 0)) break; const double du = -(f[0] * E - f[1] * B) / D, dv = -(A * f[1] - c * f[0]) / D; u += du; v += dv; if (!(u > 0 && u < len && v > 0 && v < 1)) break; if (std::fabs(du) + std::fabs(dv) < (std::fabs(u - std::round(u)) < 1e-4 ? 1e-5 : 1e-9)) { ok = true; break; } }
      // At a seam the parameter has a kink, which can stop the search: the tip is there if the second condition changes its sign. A part of a millionth is not wanted either
      if (const double c = std::round(u); c > 0 && c < len && std::fabs(u - c) < (ok ? 1e-4 : 2e-3) && v > 0 && v < 1) { double a[2], b[2], w = v; for (int turn = 0; turn < 12; turn++) { F(c, w, f); F(c, w + 1e-6, a); F(c, w - 1e-6, b); w -= f[0] * 2e-6 / (a[0] - b[0]); } F(c - 1e-7, w, a); F(c + 1e-7, w, b); if (w > 0 && w < 1 && (ok || a[1] * b[1] <= 0 || std::fabs(a[1]) + std::fabs(b[1]) < 1e-4)) ok = true, u = c, v = w; }
      if (!ok || std::any_of(tips.begin(), tips.end(), [&](const Tip &q) { return std::fabs(q.z - u) + std::fabs(q.v - v) < 1e-5; })) continue; const V3 r = S.eval<double>(u, v) - C(0, u); if (3 * dot(C(2, u), C(2, u)) + 4 * dot(C(1, u), C(3, u)) - dot(r, C(4, u)) > 0) tips.push_back({u, v}); }
    std::sort(tips.begin(), tips.end(), [](const Tip &a, const Tip &b) { return a.v < b.v; }); std::vector<Fold> all; std::vector<char> used(tips.size(), 0);
    for (size_t i = 0; i < tips.size(); i++) { if (used[i]) continue; for (size_t j = i + 1; j < tips.size() && !used[i]; j++) { if (used[j]) continue; bool in = true; for (int c = 1; c < 20; c++) { double f[2]; const double w = c / 20.0; F(tips[i].z * (1 - w) + tips[j].z * w, tips[i].v * (1 - w) + tips[j].v * w, f); in = in && f[0] < 0; } if (!in) continue;
        Fold q; q.z[0] = tips[i].z; q.z[1] = tips[j].z; q.v[0] = tips[i].v; q.v[1] = tips[j].v; if (std::fabs(q.z[0] - q.z[1]) < 1e-6) q.z[0] = q.z[1] = 0.5 * (q.z[0] + q.z[1]); used[i] = used[j] = 1; all.push_back(q); } if (!used[i]) return false; }
    if (all.empty()) return false; std::sort(all.begin(), all.end(), [](const Fold &a, const Fold &b) { return a.z[0] < b.z[0]; });
    double free = 0; for (Fold &q : all) if (!between_tips(C, S, t, q, free, len)) return false;
    // breaks at the tips: there the strip has a row of control points, which is the section
    for (Fold &q : all) for (double z : {q.from, q.z[0], q.z[1], q.to}) { if (std::fabs(z - std::round(z)) < 1e-6) continue; const Link &l = R.of[size_t(z)]; auto &br = stops[l.e]; br.push_back(l.rev ? 1 - (z - std::floor(z)) : z - std::floor(z)); std::sort(br.begin(), br.end()); br.erase(std::unique(br.begin(), br.end()), br.end()); }
    for (auto &l : R.of) if (stops.count(l.e)) { strips.erase(l.e); const int f = ef[l.e][0], g = ef[l.e][1]; const Strip &w = strip(l.e, f, sg[f], g, sg[g], rad * double(sense)); ec[{l.e, f}] = moved(w, dist.at(f)); ec[{l.e, g}] = moved(w, dist.at(g), true); }
    const Strip W = joined(R.of); const Surf<Expr> P = m.surfs[pipe_surface(W)]; const auto &K = *P.ku; auto row = [&](double z) { return int(std::lower_bound(K.begin(), K.end(), z - 1e-13) - K.begin()) - 1; };
    for (size_t i = 0; i <= all.size(); i++) {               // each part ends at the later tip of its fold: no more of the pipe than it needs, so that points have one foot on it
      const double a = i ? std::min(all[i - 1].z[0], all[i - 1].z[1]) : K[0], b = i < all.size() ? std::max(all[i].z[0], all[i].z[1]) : K.back(); const int r0 = i ? row(a) : 0, r1 = i < all.size() ? row(b) : P.nu - 1; Surf<Expr> s = P; s.grid.reset(); s.bez.reset(); s.nu = r1 - r0 + 1; auto kn = std::make_shared<std::vector<double>>(P.pu + 1, a); for (double z : K) if (z > a + 1e-13 && z < b - 1e-13) kn->push_back(z); kn->insert(kn->end(), P.pu + 1, b); s.ku = kn; s.spine.assign(W.X.begin() + r0, W.X.begin() + r1 + 1);
      s.cp.assign(P.cp.begin() + r0 * P.nv, P.cp.begin() + (r1 + 1) * P.nv); s.w.assign(P.w.begin() + r0 * P.nv, P.w.begin() + (r1 + 1) * P.nv); R.half.push_back(m.add_surf(s)); }
    for (size_t i = 0; i < all.size(); i++) { Fold &q = all[i]; Curve<Expr> sec[2]; int cs[2]; for (int l : {0, 1}) { Curve<Expr> &c = sec[l]; c.type = CT::Nurbs; c.p = 2; c.k = P.kv; const int r = row(q.z[l]); c.cp.assign(P.cp.begin() + r * P.nv, P.cp.begin() + (r + 1) * P.nv); c.w.assign(P.w.begin() + r * P.nv, P.w.begin() + (r + 1) * P.nv); cs[l] = m.add_curve(c); q.tip[l] = m.add_vertex(c.eval<Expr>(Expr(q.v[l]))); q.arc[l] = cs[l]; }
      const V3 A = at(q.tip[0]), B = at(q.tip[1]), d = unit(B - A); const int n = (int)q.X.size() - 1; std::vector<E3> x{m.vexpr(q.tip[0])}; std::vector<std::vector<double>> inv; std::vector<double> kn; interp_matrix(q.w, 9, kn, inv); Curve<double> c0; c0.type = CT::Nurbs; c0.p = 9; c0.k = std::make_shared<std::vector<double>>(kn); for (auto &r : inv) { V3 v; for (int j = 0; j <= n; j++) v += q.X[j] * r[j]; c0.cp.push_back(v); }
      auto drift = [&](int l) { const E3 T = m.vexpr(q.tip[l]); return dot(T - cvec(val(T)), cvec(d)); }; const Expr a = drift(0), b = drift(1); Surf<Expr> pl; pl.type = ST::Plane; pl.ex = cvec(unit(cross(d, std::fabs(d.x) < 0.6 ? V3(1, 0, 0) : V3(0, 1, 0)))); pl.ey = cvec(cross(d, val(pl.ex)));
      for (int j = 1; j < n; j++) { pl.o = cvec(q.X[j]); int id; if (!common({R.half[i], R.half[i + 1], m.add_surf(pl)}, {}, q.X[j], id) || norm(at(id) - q.X[j]) > tol) return false; const V3 D = c0.d1(q.w[j]); x.push_back(m.vexpr(id) + cvec(D * (1 / dot(D, d))) * (a * Expr(1 - q.w[j]) + b * Expr(q.w[j]))); }      // the ends move along the curve, and the points between them in proportion
      x.push_back(m.vexpr(q.tip[1])); Curve<Expr> c; c.type = CT::Nurbs; c.p = 9; c.k = c0.k; for (int r = 0; r <= n; r++) { if (r == 0 || r == n) { c.cp.push_back(x[r]); continue; } E3 v(0, 0, 0); for (int j = 0; j <= n; j++) if (std::fabs(inv[r][j]) > 1e-15) v = v + x[j] * Expr(inv[r][j]); c.cp.push_back(v); }
      q.cross = m.add_edge(m.add_curve(c), q.tip[0], q.tip[1], 0, 1); }
    R.folds = all; return true; }

  // the curve between two tips, from its middle to both ends; the coordinate along the chord goes with the cosine, which makes the feet smooth at the tips. Folds must not run into each other
  bool between_tips(const Bends &C, const Surf<double> &S, double t, Fold &q, double &free, double len) {
    const V3 A = S.eval<double>(q.z[0], q.v[0]), B = S.eval<double>(q.z[1], q.v[1]), d = unit(B - A); const double H = norm(B - A); if (H < 100 * tol) return false; const double zm = 0.5 * (q.z[0] + q.z[1]), vm = 0.5 * (q.v[0] + q.v[1]); auto turned = [&](double u) { const V3 a = C(1, u); return dot(S.eval<double>(u, vm) - C(0, u), C(2, u)) > dot(a, a); };
    double lo_ = zm, hi_ = zm; const double st = 1.0 / 4000; while (lo_ > 0 && turned(lo_)) lo_ -= st; while (hi_ < len && turned(hi_)) hi_ += st; double a0 = 0, b0 = 0; V3 X0; bool ok = false; auto x = [&](double w) { return dot(A, d) + 0.5 * H * (1 - std::cos(PI * w)); };
    for (double g : {1.73, 1.4, 2.1, 2.6, 1.15, 3.3, 4.5}) { const double c = 0.5 * (lo_ + hi_), h = 0.5 * (hi_ - lo_) * g; a0 = std::max(0.0, c - h); b0 = std::min(len, c + h); if (two_feet(C, len, d, x(0.5), t, a0, b0, X0) && a0 < lo_ && b0 > hi_) { ok = true; break; } } if (!ok) return false;
    auto feet = [&](double w, double s, double z, V3 &X, double &a, double &b) { a = z - s; b = z + s; return two_feet(C, len, d, x(w), t, a, b, X); };
    // half the way between the feet over the sine, and their middle, at w = i / 64
    const int N = 64; std::vector<double> hs(N + 1), hz(N + 1); hs[N / 2] = 0.5 * (b0 - a0); hz[N / 2] = 0.5 * (a0 + b0); double first = a0, last = b0;
    for (int sg_ : {-1, 1}) { double s = hs[N / 2], z = hz[N / 2], ps = s, pz = z; for (int i = N / 2 + sg_; i > 0 && i < N; i += sg_) { V3 X; double a, b; const double w = double(i) / N, c = std::sin(PI * w); if (!feet(w, (2 * s - ps) * c, 2 * z - pz, X, a, b) && !feet(w, s * c, z, X, a, b)) return false; ps = s; pz = z; s = 0.5 * (b - a) / c; z = 0.5 * (a + b); hs[i] = s; hz[i] = z; first = std::min(first, a); last = std::max(last, b); } hs[sg_ < 0 ? 0 : N] = s; hz[sg_ < 0 ? 0 : N] = q.z[sg_ < 0 ? 0 : 1]; }
    if (first <= free || last >= len) return false; q.from = first; q.to = last; free = last; auto point = [&](double w) { if (w <= 0) return A; if (w >= 1) return B; const int i = std::min(N - 1, int(w * N)); const double f = w * N - i; V3 X; double a, b; if (!feet(w, (hs[i] * (1 - f) + hs[i + 1] * f) * std::sin(PI * w), hz[i] * (1 - f) + hz[i + 1] * f, X, a, b)) return V3(1e300, 0, 0); return X; };
    double was = 1e300; for (int n = 12; n <= 48; n *= 2) { q.w.clear(); q.X.clear(); for (int i = 0; i <= n; i++) q.w.push_back(0.35 * (1 - std::cos(PI * i / n)) + 0.3 * i / n), q.X.push_back(point(q.w.back())); std::vector<double> K; std::vector<std::vector<double>> inv; interp_matrix(q.w, 9, K, inv); Curve<double> c; c.type = CT::Nurbs; c.p = 9; c.k = std::make_shared<std::vector<double>>(K); for (auto &r : inv) { V3 v; for (int j = 0; j <= n; j++) v += q.X[j] * r[j]; c.cp.push_back(v); }
      double err = 0; for (int i = 0; i < n; i++) { const double w = 0.5 * (q.w[i] + q.w[i + 1]); err = std::max(err, norm(c.eval<double>(w) - point(w)) / L); } if (err < 1e-10 || (err < 1e-8 && err > 0.1 * was)) return true; was = err; } return false; }

  // the side edges of a row, divided where the folds divide the pipe; side(e, f): the moved edge
  void divide(Row &R, const std::function<int(int, int)> &side) {
    for (int k : {0, 1}) { auto &out_ = k ? R.high : R.low; out_.assign(R.folds.size() + 1, {}); for (size_t i = 0, n = 0; i < R.of.size(); i++) { const Link l = R.of[i]; const int id = side(l.e, ef[l.e][(k == 1) != l.flip]); const Edge E = m.E[id]; const Curve<Expr> c = m.curves[E.curve]; const auto &K = *c.k; auto turn = [&](double z) { return l.rev ? 1 - z : z; };
        double t = l.rev ? E.t1 : E.t0; const double last = l.rev ? E.t0 : E.t1; int from = l.rev ? E.v1 : E.v0; std::vector<int> r; auto part = [&](int v, double z) { r.push_back(l.rev ? m.add_edge(E.curve, v, from, z, t) : m.add_edge(E.curve, from, v, t, z)); m.E[r.back()].tags = E.tags; out_[n].push_back({r.back(), l.rev}); from = v; t = z; };
        for (; n < R.folds.size() && R.folds[n].z[k] < i + 1 - 1e-13; n++) { Fold &q = R.folds[n]; const double z = turn(q.z[k] - double(i)); int v = from; if (q.z[k] > i) { if ((z - t) * (last - z) <= 0) fail("a fold of a round joint reaches the end of its edge " + where(m.E[l.e])); v = m.add_vertex(c.cp[std::lower_bound(K.begin(), K.end(), z - 1e-13) - K.begin() - 1]); part(v, z); }
          q.arc[k] = m.add_edge(q.arc[k], k ? q.tip[1] : v, k ? v : q.tip[0], k ? q.v[1] : 0, k ? 1 : q.v[0]); }
        if (r.empty()) { out_[n].push_back({id, l.rev}); continue; } part(l.rev ? E.v0 : E.v1, last); if (l.rev) std::reverse(r.begin(), r.end()); split[id] = r; } } }
  void put_side(std::vector<HE> &l, const HE &h) const { const auto it = split.find(h.e); if (it == split.end()) { l.push_back(h); return; } const auto &p = it->second; for (size_t i = 0; i < p.size(); i++) l.push_back({p[h.rev ? p.size() - 1 - i : i], h.rev}); }
  // the faces of a folded pipe; they end at the caps of the first and the last edge
  std::vector<int> pipe_faces(const Row &R) {
    auto end = [&](std::vector<HE> &l, const Link &k, bool last) { const Chain &c = cap.at({k.e, last != k.rev ? m.E[k.e].v1 : m.E[k.e].v0}); if (last != k.flip) l.insert(l.end(), c.begin(), c.end()); else for (size_t i = c.size(); i-- > 0;) l.push_back({c[i].e, !c[i].rev}); };
    std::vector<int> r; const size_t n = R.folds.size(); for (size_t i = 0; i <= n; i++) { std::vector<HE> l = R.low[i]; if (i < n) for (int s : {R.folds[i].arc[0], R.folds[i].cross, R.folds[i].arc[1]}) l.push_back({s, false}); else end(l, R.of.back(), true); for (size_t j = R.high[i].size(); j-- > 0;) l.push_back({R.high[i][j].e, !R.high[i][j].rev}); if (i) for (int s : {R.folds[i - 1].arc[1], R.folds[i - 1].cross, R.folds[i - 1].arc[0]}) l.push_back({s, true}); else end(l, R.of.front(), false); r.push_back(m.add_face(R.half[i], {l}, {"joint"})); } return r; }
  void make_pipe(int e) {
    if (pipe.count(e)) return;
    side_curves(e); const Edge q = m.E[e]; const int f = ef[e][0], g = ef[e][1]; radius(f); const std::string place = " at the edge " + where(q); const E3 A = m.vexpr(m.surfs[m.F[f].surf].type == ST::Apex && norm(at(q.v0) - m.ev().surf(m.F[f].surf).o) < tol ? q.v1 : q.v0); Surf<Expr> s;
    for (double t : {0.0, 1.0}) if (const V3 X = m.epoint(e, t); norm(outward(f, sg[f], X) - outward(g, sg[g], X)) < 1e-6) fail("a round joint closes to a point at an end, where the faces become tangent," + place);
    if (strips.count(e)) { const Strip &w = strips[e]; const int centre = moved(w, Expr(0.0)); pipe[e] = pipe_surface(w); const Surf<double> S = m.ev().surf(pipe[e]); if (folded(S, m.ev().curve(centre))) bent.insert(e); return; }
    const E3 a = towards(f, A), b = towards(g, A); const double r = val(rad), c = dot(val(a), val(b)), half = 0.5 * std::acos(std::max(-1.0, std::min(1.0, c))); if (c < -1 + 1e-9) fail("an edge is too sharp for a round joint" + place);
    if (!rim.count(e)) { const E3 t = m.vexpr(q.v1) - m.vexpr(q.v0); s.type = ST::Cone; s.o = m.vexpr(q.v0); s.ex = unit(a + b); s.ez = unit(t); s.ey = cross(s.ez, s.ex); s.a = rad; s.u0 = -half; s.u1 = half; s.v1 = norm(val(t)); }
    else { const Curve<Expr> k = rim[e]; s.type = ST::Torus; s.o = k.o; s.ex = k.ex; s.ey = k.ey; s.ez = cross(k.ex, k.ey); s.a = k.a; s.b = rad; s.u0 = std::min(0.0, k.t1); s.u1 = std::max(0.0, k.t1); const V3 n = unit(val(a) + val(b)); const double v = std::atan2(dot(n, val(s.ez)), dot(n, val(s.ex))); s.v0 = v - half; s.v1 = v + half; for (int i = 0; i <= 8; i++) if (val(k.a) + r * std::cos(v + half * (i / 4.0 - 1)) < 1e-6 * L) fail("the distance is larger than the radius of curvature" + place); }
    pipe[e] = m.add_surf(s); }
  std::map<int, std::pair<double, double>> span; std::map<std::pair<int, int>, std::pair<double, double>> span2;      // parameters of the moved curves at both ends of the edge; the same for one face
  // two surfaces of revolution (planes, spheres) with one axis (o, z), for all parameter values: they meet in circles
  bool coaxial(int f, int g, E3 &o, E3 &z) {
    const int a = m.F[f].surf, b = m.F[g].surf; const ST t[2] = {m.surfs[a].type, m.surfs[b].type}; if (t[0] == ST::Nurbs || t[1] == ST::Nurbs) return false; auto round = [](ST q) { return q == ST::Cone || q == ST::Apex || q == ST::Torus; };
    const Surf<Expr> A = m.surfs[a], B = m.surfs[b]; if (round(t[0])) o = A.o, z = unit(A.ez); else if (round(t[1])) o = B.o, z = unit(B.ez); else if (t[0] == ST::Sphere && t[1] == ST::Sphere) { if (norm(val(B.o - A.o)) < tol) return false; o = A.o; z = unit(B.o - A.o); } else if (t[0] == ST::Sphere) o = A.o, z = unit(cross(B.ex, B.ey)); else if (t[1] == ST::Sphere) o = B.o, z = unit(cross(A.ex, A.ey)); else return false;
    return always([&](Eval<double> &E) { const Surf<double> S[2] = {E.surf(a), E.surf(b)}; V3 O, Z; if (round(t[0])) O = S[0].o, Z = S[0].ez; else if (round(t[1])) O = S[1].o, Z = S[1].ez; else if (t[0] == ST::Sphere && t[1] == ST::Sphere) O = S[0].o, Z = S[1].o - O; else { const int k = t[0] == ST::Sphere ? 0 : 1; O = S[k].o; Z = cross(S[1 - k].ex, S[1 - k].ey); } Z = unit(Z);
      for (auto &s : S) { if (s.type != ST::Sphere && norm(cross(s.type == ST::Plane ? unit(cross(s.ex, s.ey)) : unit(s.ez), Z)) > 1e-12) return false; if (s.type != ST::Plane && norm(cross(s.o - O, Z)) > 1e-12 * L) return false; } return true; }); }

  void setend(const Corner &c, const Corner &n, int v, int p) { endv[{c.g, v, c.f}] = p; endv[{n.e, v, n.f}] = p; }
  void setcap(int e, int v, int from, Chain c) { if (ef[e][0] != from) { std::reverse(c.begin(), c.end()); for (auto &h : c) h.rev = !h.rev; } cap[{e, v}] = c; }

  // vertex about which all faces turn round joints: a point for every normal, arcs between them, and a sphere if there are three or more
  void ball(int v, const std::vector<Corner> &fan, const std::vector<int> &first) {
    const int k = (int)first.size(), n = (int)fan.size(); const std::string place = " " + where(at(v)); if (k < 2) fail("an edge that ends smoothly cannot get a round joint" + place); radius(fan[0].f); const E3 P = m.vexpr(v); std::vector<E3> N; std::vector<int> p;
    for (int i = 0; i < k; i++) { N.push_back(towards(fan[first[i]].f, P)); p.push_back(m.add_vertex(P + N[i] * rad)); for (int j = first[i]; j != first[(i + 1) % k]; j = (j + 1) % n) endv[{fan[j].e, v, fan[j].f}] = endv[{fan[j].g, v, fan[j].f}] = p[i]; }
    std::vector<HE> arc; for (int i = 0; i < k; i++) { const int j = (i + 1) % k; if (k == 2 && i) { arc.push_back({arc[0].e, true}); continue; } Curve<Expr> c; c.type = CT::Ellipse; c.o = P; c.ex = N[i]; c.ey = unit(N[j] - N[i] * dot(N[i], N[j])); c.a = c.b = rad; c.t1 = std::acos(std::max(-1.0, std::min(1.0, dot(val(N[i]), val(N[j]))))); arc.push_back({m.add_edge(m.add_curve(c), p[i], p[j], 0, c.t1), false}); }
    for (int i = 0; i < k; i++) { const Corner &c = fan[(first[(i + 1) % k] + n - 1) % n]; setcap(c.g, v, c.f, {arc[i]}); }
    if (k > 2) { E3 z = N[0]; for (int i = 1; i < k; i++) z = z + N[i]; if (norm(val(z)) < 1e-6) fail("the corner is too sharp for a round joint" + place); patch(P, unit(z), N[0], {arc}); } }
  void patch(const E3 &P, const E3 &z, const E3 &x, const Chain &arcs) { Surf<Expr> s; s.type = ST::Sphere; s.o = P; s.a = rad; s.ez = z; s.ex = unit(x - z * dot(x, z)); s.ey = cross(z, s.ex); s.u0 = s.v0 = -1; more.push_back(m.add_face(m.add_surf(s), {arcs}, {"joint"})); }

  // tip of a cone from which the moved cone goes away: it ends at a circle, closed by a sphere about the tip
  bool tip(int v, const std::vector<Corner> &fan) {
    for (auto &c : fan) { const auto &S = m.ev().surf(m.F[c.f].surf); if (S.type != ST::Apex || norm(S.o - at(v)) > tol || kind[c.g] != Smooth) return false; } const Surf<Expr> s = m.surfs[m.F[fan[0].f].surf]; const V3 X = m.epoint(fan[0].e, 0.5), q = X - at(v), z = val(s.ez); const bool out = dot(outward(fan[0].f, sg[fan[0].f], X), q - z * dot(q, z)) > 0; if (d(fan[0].f) == 0 || out != (d(fan[0].f) > 0)) return false;
    radius(fan[0].f); const E3 P = m.vexpr(v), ax = unit(s.ez); std::vector<E3> N; std::vector<int> p; for (auto &c : fan) { const E3 Y = m.vexpr(other(c.e, v)); N.push_back(towards(c.f, Y)); p.push_back(m.add_vertex(P + N.back() * rad)); } Chain arcs; const int n = (int)fan.size();
    for (int i = 0; i < n; i++) { const int j = (i + 1) % n; const E3 h = ax * dot(N[i], ax), r = N[i] - h; Curve<Expr> c; c.type = CT::Ellipse; c.o = P + h * rad; c.a = c.b = norm(r) * rad; c.ex = unit(r); c.ey = cross(ax, c.ex); const auto &S = m.ev().surf(m.F[fan[i].f].surf); const V2 uv = m.interior_uv(fan[i].f); const V3 Q = S.eval<double>(uv.u, uv.v) - S.o, ex = val(c.ex), ey = val(c.ey), b = val(N[j]); const double w = 2 * PI, mid = std::atan2(dot(Q, ey), dot(Q, ex)); double t = std::atan2(dot(b, ey), dot(b, ex)); const double fw = std::fmod(t + 2 * w, w), fm = std::fmod(mid + 2 * w, w); t = fm < fw ? fw : fw - w;
      const int e = m.add_edge(m.add_curve(c), p[i], p[j], 0, t); arcs.push_back({e, false}); endv[{fan[i].e, v, fan[i].f}] = p[i]; endv[{fan[i].g, v, fan[i].f}] = p[j]; ins[{fan[i].f, v, fan[i].e}] = {{e, false}}; }
    patch(P, dot(val(N[0]), z) > 0 ? ax : -ax, N[0], arcs); return true; }

  // one round edge between two sharp ones: the third face cuts the pipe
  void cut(int v, const std::vector<Corner> &fan, int i) {
    const Corner &A = fan[i], &B = fan[(i + 1) % 3], &C = fan[(i + 2) % 3]; const int e = A.g; radius(A.f); const std::string msg = "a round joint does not end at the third face of the corner " + where(at(v)); const V3 na = outward(A.f, sg[A.f], at(v)) * double(sense), nb = outward(B.f, sg[B.f], at(v)) * double(sense);
    const int a = vertex({sf[C.f]}, {ec[{e, A.f}]}, at(v) + na * val(rad), msg), b = vertex({sf[C.f]}, {ec[{e, B.f}]}, at(v) + nb * val(rad), msg); const V3 O = (at(a) + at(b) - (na + nb) * val(rad)) * 0.5, M = na + nb;
    const int J = m.add_isect(pipe[e], sf[C.f], a, b, between(pipe[e], sf[C.f], a, b, &O, &M)); setcap(e, v, A.f, {{J, false}}); endv[{e, v, A.f}] = a; endv[{e, v, B.f}] = b; setend(B, C, v, b); setend(C, A, v, a); ins[{C.f, v, C.e}] = {{J, true}}; }

  // Two round edges and a sharp one between A and B: the pipes cross in a curve that ends at the top face T. If they reach the sharp edge at different places, it
  // ends at the farther one, and from there the other face and the pipe meet.
  void cross_pipes(int v, const std::vector<Corner> &fan, int i) {
    const Corner &A = fan[i], &B = fan[(i + 1) % 3], &T = fan[(i + 2) % 3]; const int h = A.g, e1 = T.g, e2 = B.g; radius(T.f); const E3 P = m.vexpr(v), n = towards(T.f, P); const V3 O = at(v), u = away(h, v); const double r = val(rad); const std::string msg = "the round joints do not meet at the corner " + where(O);
    const int q = m.add_vertex(P + n * rad); int c1 = vertex({sf[B.f]}, {ec[{e1, A.f}]}, O + outward(A.f, sg[A.f], O) * (r * sense), msg), c2 = vertex({sf[A.f]}, {ec[{e2, B.f}]}, O + outward(B.f, sg[B.f], O) * (r * sense), msg), c3 = c1, end = c1; Chain J;
    const double s1 = dot(at(c1) - O, u), s2 = dot(at(c2) - O, u); if (norm(at(c1) - at(c2)) < tol) { for (auto &E : varied(m, L)) if (norm(E->vertex(c1) - E->vertex(c2)) > 1e-3 * tol) fail("two round joints reach the sharp edge at one point, but only for the current parameters, " + where(O)); }
    else if (s1 > s2) { c3 = vertex({pipe[e1]}, {ec[{e2, B.f}]}, at(c2), msg); J = {{m.add_isect(sf[B.f], pipe[e1], c1, c3, between(sf[B.f], pipe[e1], c1, c3, nullptr)), false}}; ins[{B.f, v, h}] = J; }
    else { end = c2; c3 = vertex({pipe[e2]}, {ec[{e1, A.f}]}, at(c1), msg); J = {{m.add_isect(sf[A.f], pipe[e2], c2, c3, between(sf[A.f], pipe[e2], c2, c3, nullptr)), false}}; ins[{A.f, v, e1}] = {{J[0].e, true}}; }
    int K; if (straight(e1) && straight(e2) && m.surfs[pipe[e1]].type == ST::Cone && m.surfs[pipe[e2]].type == ST::Cone) { const E3 a = unit(m.vexpr(other(e1, v)) - P), b = unit(m.vexpr(other(e2, v)) - P); Curve<Expr> c; c.type = CT::Ellipse; c.o = P; c.ex = n; c.ey = unit(a + b); if (dot(val(c.ey), at(c3) - O) < 0) c.ey = -c.ey; c.a = rad; c.b = rad / norm(cross(c.ey, a)); const double t = std::atan2(dot(at(c3) - O, val(c.ey)) / val(c.b), dot(at(c3) - O, val(n)) / r); K = m.add_edge(m.add_curve(c), c3, q, t, 0); }
    else K = m.add_isect(pipe[e1], pipe[e2], c3, q, between(pipe[e1], pipe[e2], c3, q, &O));
    Chain k1{{K, false}}, k2 = k1; if (!J.empty()) (end == c1 ? k1 : k2).insert((end == c1 ? k1 : k2).begin(), J[0]); setcap(e1, v, A.f, k1); setcap(e2, v, B.f, k2); setend(A, B, v, end); endv[{e1, v, T.f}] = endv[{e2, v, T.f}] = q; endv[{e1, v, A.f}] = end == c1 ? c1 : c3; endv[{e2, v, B.f}] = end == c1 ? c3 : c2; }

  // More than three faces at a sharp corner have no common point once they are moved: the corner opens into several, joined by new edges between faces
  // that did not touch. The possible patterns are the triangulations of the polygon of faces; the outlines of the moved faces must not cross in the right one.
  void open_corner(int v, const std::vector<Corner> &fan, const std::vector<int> &first) {
    const int k = (int)first.size(), n = (int)fan.size(); const std::string place = " " + where(at(v)); const V3 O = at(v); if (n != k) fail("more than three faces meet at a corner with smooth edges and cannot all be moved" + place); if (k > 8) fail("more than eight faces meet at a corner and cannot all be moved" + place);
    std::vector<V3> N, U; std::vector<double> D; for (auto &c : fan) N.push_back(outward(c.f, sg[c.f], O)), D.push_back(d(c.f)), U.push_back(away(c.g, v)); auto point = [&](int a, int b, int c, V3 &X) { const double det = dot(N[a], cross(N[b], N[c])); if (std::fabs(det) < 1e-7) return false; X = (cross(N[b], N[c]) * D[a] + cross(N[c], N[a]) * D[b] + cross(N[a], N[b]) * D[c]) * (1 / det); return true; };
    using Tri = std::array<int, 3>; std::vector<std::vector<Tri>> all; std::function<std::vector<std::vector<Tri>>(int, int)> cuts = [&](int a, int b) { std::vector<std::vector<Tri>> r; if (b - a < 2) return std::vector<std::vector<Tri>>{{}}; for (int c = a + 1; c < b; c++) for (auto &x : cuts(a, c)) for (auto &y : cuts(c, b)) { r.push_back(x); r.back().insert(r.back().end(), y.begin(), y.end()); r.back().push_back({a, c, b}); } return r; }; all = cuts(0, k - 1);
    auto cross_ = [](const V2 &a, const V2 &b, const V2 &c, const V2 &d) { auto o = [](const V2 &x, const V2 &y, const V2 &z) { return cross2(y - x, z - x); }; return (o(a, b, c) > 0) != (o(a, b, d) > 0) && (o(c, d, a) > 0) != (o(c, d, b) > 0); };
    // corner points of face i in the order of its outline: the triangles that contain i, from the arriving edge (to i - 1) to the leaving one
    auto points = [&](const std::vector<Tri> &T, int i) { std::vector<std::pair<int, int>> q; for (size_t t = 0; t < T.size(); t++) for (int j = 0; j < 3; j++) if (T[t][j] == i) q.push_back({(T[t][(j + 2) % 3] - i + k) % k, (int)t}); std::sort(q.begin(), q.end()); std::reverse(q.begin(), q.end()); std::vector<int> r; for (auto &x : q) r.push_back(x.second); return r; };
    std::vector<Tri> best; int found = 0; for (auto &T : all) { std::vector<V3> X(T.size()); bool ok = true; for (size_t t = 0; ok && t < T.size(); t++) ok = point(T[t][0], T[t][1], T[t][2], X[t]); if (!ok) continue; double far = 0; for (auto &x : X) far = std::max(far, norm(x));
      for (int i = 0; ok && i < k; i++) { const V3 e1 = U[(i + k - 1) % k], e2 = cross(N[i], e1); auto flat = [&](const V3 &x) { return V2{dot(x, e1), dot(x, e2)}; }; std::vector<V2> p; const auto q = points(T, i); p.push_back(flat(X[q[0]] + e1 * (1e3 * far))); for (int t : q) p.push_back(flat(X[t])); p.push_back(flat(X[q.back()] + U[i] * (1e3 * far))); for (size_t a = 0; a + 1 < p.size(); a++) for (size_t b = a + 2; b + 1 < p.size(); b++) if (cross_(p[a], p[a + 1], p[b], p[b + 1])) ok = false; for (size_t a = 1; a + 2 < p.size(); a++) if (len2(p[a + 1] - p[a]) < tol) ok = false; }
      if (ok) found++, best = T; }
    if (found != 1) fail(std::string("the ") + std::to_string(k) + " faces at a corner cannot all be moved: " + (found ? "the new corners are ambiguous" : "no arrangement of them is possible") + place);
    std::vector<int> id; for (auto &t : best) { V3 X; point(t[0], t[1], t[2], X); id.push_back(vertex({sf[fan[t[0]].f], sf[fan[t[1]].f], sf[fan[t[2]].f]}, {}, O + X, "a corner of " + std::to_string(k) + " faces cannot be opened" + place)); }
    std::map<std::pair<int, int>, int> joint; for (int i = 0; i < k; i++) { const auto q = points(best, i); endv[{fan[i].e, v, fan[i].f}] = id[q[0]]; endv[{fan[i].g, v, fan[i].f}] = id[q.back()]; for (size_t t = 0; t + 1 < q.size(); t++) { const auto key = std::minmax(q[t], q[t + 1]); auto it = joint.find(key); if (it == joint.end()) { int o = -1; for (int j : best[key.first]) if (j != i) for (int l : best[key.second]) if (l == j) o = j; const int s1 = sf[fan[i].f], s2 = sf[fan[o].f]; it = joint.emplace(key, m.add_isect(s1, s2, id[key.first], id[key.second], between(s1, s2, id[key.first], id[key.second], nullptr))).first; } ins[{fan[i].f, v, fan[i].e}].push_back({it->second, q[t] != key.first}); } } }

  // corner whose edges are sharp or smooth: a common point of all moved faces
  void sharp(int v, const std::vector<Corner> &fan, const std::vector<int> &first) {
    const V3 X = at(v); bool still = true; std::set<int> su, cu; int id = -1; for (auto &c : fan) { su.insert(sf[c.f]); if (!this->still(c.f)) still = false; const auto &S = m.ev().surf(m.F[c.f].surf); if (S.type == ST::Apex && norm(X - S.o) < tol) id = c.f; if (ec.count({c.g, c.f})) cu.insert(ec[{c.g, c.f}]); }
    if (still) id = v; else if (id >= 0) id = m.add_vertex(m.surfs[sf[id]].o); else if (first.size() < 2) { const int f = plain(fan, 0, (int)fan.size()); const E3 P = m.vexpr(v); id = m.add_vertex(P + normal(f, sg[f], P) * dist.at(f)); }
    else if (!common({su.begin(), su.end()}, {cu.begin(), cu.end()}, X, id)) { if (first.size() > 3) return open_corner(v, fan, first); fail("a corner cannot be moved, or the distance is too large, " + where(X)); }
    for (auto &c : fan) endv[{c.e, v, c.f}] = endv[{c.g, v, c.f}] = id; nv[v] = id; }
  int plain(const std::vector<Corner> &fan, int a, int b) const { for (int i = a; i < b; i++) if (m.surfs[m.F[fan[i].f].surf].type != ST::Nurbs) return fan[i].f; return fan[a].f; }      // of faces with one normal: the simplest

  // Corner of a sheet with free edges. Between two of them the sheet has one side (flat or folded) with one point; the side walls end along the lines from v to
  // these points. If the walls of a fold are not symmetric, they cut the moved fold at two points: a triangle in the plane of the mitre closes the step.
  std::map<std::pair<int, int>, int> posts; int post(int a, int b, int w1, int w2) {
    const auto key = std::minmax(a, b); auto it = posts.find(key); if (it != posts.end()) return it->second; const V3 M = (at(a) + at(b)) * 0.5; bool on = true; for (int w : {w1, w2}) if (std::fabs(sdist(m.ev().surf(w), M)) > 1e-10 * L) on = false; if (on) return posts[key] = line(key.first, key.second); if (w1 == w2) fail("a side wall cannot be closed at a corner " + where(M)); return posts[key] = m.add_isect(w1, w2, key.first, key.second, between(w1, w2, key.first, key.second, nullptr)); }
  HE leg(int a, int b, int w1, int w2) { const int e = post(a, b, w1, w2); return {e, m.E[e].v0 != a}; }
  void border_corner(int v, std::vector<Corner> fan) {
    const V3 O = at(v); const std::string place = " " + where(O); const int n = (int)fan.size(); int s = 0; while (kind[fan[s].e] != Free) s++; std::rotate(fan.begin(), fan.begin() + s, fan.end()); struct Part { int a, b, p0, p1, e0, e1; bool split; }; std::vector<Part> parts; for (int i = 0; i < n; i++) { if (kind[fan[i].e] == Free) parts.push_back({i, i, -1, -1, -1, -1, false}); parts.back().b = i + 1; }
    if (parts.size() == 1) return web_end(v, fan);
    for (auto &q : parts) { const int wa = wall[fan[q.a].e], wb = wall[fan[q.b - 1].g]; std::vector<int> folds; bool still = true; std::set<int> su{wa, wb}, cu; for (int i = q.a; i < q.b; i++) { if (!this->still(fan[i].f)) still = false; su.insert(sf[fan[i].f]); if (i + 1 < q.b) { if (kind[fan[i].g] == Sharp) folds.push_back(i); else if (ec.count({fan[i].g, fan[i].f})) cu.insert(ec[{fan[i].g, fan[i].f}]); } }
      if (still) q.p0 = v; else if (folds.empty()) { const int f = plain(fan, q.a, q.b); const E3 P = m.vexpr(v); q.p0 = m.add_vertex(P + normal(f, sg[f], P) * dist.at(f)); }
      else if (!common({su.begin(), su.end()}, {cu.begin(), cu.end()}, O, q.p0)) {
        if (q.b - q.a != 2) fail("the side walls do not fit together at a corner with " + std::to_string(folds.size() + 1) + " faces" + place); const Corner &F = fan[q.a], &G = fan[q.a + 1]; q.split = true; const std::string msg = "a side wall does not reach the moved fold" + place; q.p0 = vertex({sf[F.f], sf[G.f], wa}, {}, O, msg); q.p1 = vertex({sf[F.f], sf[G.f], wb}, {}, O, msg); const V3 u = away(F.g, v);
        const E3 P = m.vexpr(v), x = m.vexpr(q.p0) - P, y = m.vexpr(q.p1) - P; if (norm(cross(val(x), val(y))) < 1e-4 * norm(val(x)) * norm(val(y))) fail("the side walls almost fit together at a corner: this cannot be resolved" + place); Surf<Expr> M; M.type = ST::Plane; M.o = P; M.ex = unit(x); M.ey = unit(y - M.ex * dot(y, M.ex)); const int pl = m.add_surf(M);
        const bool far = dot(at(q.p0) - O, u) < dot(at(q.p1) - O, u); const int near_ = far ? q.p1 : q.p0, end = far ? q.p0 : q.p1, f = far ? F.f : G.f; const int K = m.add_isect(sf[f], pl, near_, end, between(sf[f], pl, near_, end, nullptr)); setend(F, G, v, near_); ins[{f, v, far ? F.e : G.e}] = {{K, far}}; endv[{F.e, v, F.f}] = q.p0; endv[{G.g, v, G.f}] = q.p1;
        auto rib = [&](int p, int w) { return m.add_isect(w, pl, p, v, between(w, pl, p, v, nullptr)); }; q.e0 = rib(q.p0, wa); q.e1 = rib(q.p1, wb); more.push_back(m.add_face(pl, {{{K, false}, {far ? q.e0 : q.e1, false}, {far ? q.e1 : q.e0, true}}}, {"side"})); continue; }
      q.p1 = q.p0; for (int i = q.a; i < q.b; i++) endv[{fan[i].e, v, fan[i].f}] = endv[{fan[i].g, v, fan[i].f}] = q.p0; }
    const int k = (int)parts.size(); bool through = k > 2; for (auto &q : parts) if (q.split) through = true; if (k == 2 && !through && norm(cross(at(parts[0].p0) - O, at(parts[1].p0) - O)) > 1e-9 * L * L) through = true;
    for (int i = 0; i < k; i++) { const Part &q = parts[i], &r = parts[(i + 1) % k]; const Corner &c = fan[q.b - 1]; const int w = wall[c.g]; Chain h; if (!through) h = {leg(q.p1, r.p0, w, wall[fan[q.a].e])}; else { if (q.split) h.push_back({q.e1, false}); else if (q.p1 != v) h.push_back(leg(q.p1, v, w, wall[fan[q.a].e])); if (r.split) h.push_back({r.e0, true}); else if (r.p0 != v) h.push_back(leg(v, r.p0, w, wall[fan[r.b - 1].g])); } setcap(c.g, v, c.f, h); } }
  // a web that ends within the face it stands on: its side wall meets the moved face
  void web_end(int v, const std::vector<Corner> &fan) {
    const int n = (int)fan.size(); const Corner &a = fan[0], &b = fan[n - 1]; const std::string place = " " + where(at(v)); if (n < 3 || kind[a.g] != Sharp || kind[b.e] != Sharp) fail("a free edge ends inside the sheet" + place); for (int i = 1; i + 2 < n; i++) if (kind[fan[i].g] != Smooth) fail("a web ends at a fold of the sheet" + place);
    const int w = wall[a.e]; const std::string msg = "the side wall of a web does not reach the moved face" + place; std::vector<int> p; Chain J; for (int i = 0; i + 1 < n; i++) p.push_back(i == 0 ? vertex({sf[a.f], sf[fan[1].f], w}, {}, at(v), msg) : i + 2 == n ? vertex({sf[b.f], sf[fan[n - 2].f], w}, {}, at(v), msg) : vertex({w}, {ec[{fan[i].g, fan[i].f}]}, at(v), msg));
    for (int i = 0; i + 1 < n; i++) setend(fan[i], fan[i + 1], v, p[i]); endv[{a.e, v, a.f}] = p[0]; endv[{b.g, v, b.f}] = p[n - 2]; for (int i = 1; i + 1 < n; i++) { const int s = sf[fan[i].f], e = m.add_isect(s, w, p[i - 1], p[i], between(s, w, p[i - 1], p[i], nullptr)); J.push_back({e, false}); ins[{fan[i].f, v, fan[i].e}] = {{e, false}}; } setcap(a.e, v, a.f, J); }

  std::map<int, std::vector<std::vector<Corner>>> fans;     // corners around every vertex
  void read(const Solid &s) {
    bends.clear(); ef.clear(); sg.clear(); sf.clear(); lo.clear(); nl.clear(); nv.clear(); ne.clear(); nf.clear(); kind.clear(); endv.clear(); ins.clear(); cap.clear(); more.clear(); fans.clear(); std::map<int, std::vector<Corner>> at_;
    for (auto &sh : s.shells) for (auto &u : sh) { sg[u.f] = u.sign; for (auto &l : m.F[u.f].loops) { std::vector<HE> q = l; if (u.sign < 0) { std::reverse(q.begin(), q.end()); for (auto &h : q) h.rev = !h.rev; } for (size_t i = 0; i < q.size(); i++) { const HE &h = q[i]; ef[h.e].push_back(u.f); at_[h.rev ? m.E[h.e].v0 : m.E[h.e].v1].push_back({u.f, h.e, q[(i + 1) % q.size()].e}); } lo[u.f].push_back(q); } }
    for (auto &q : ef) if (q.second.size() != 2) fail("the solid is not manifold at the edge " + where(m.E[q.first]));
    for (auto &q : at_) { auto &all = q.second; std::vector<char> used(all.size(), 0); for (size_t i = 0; i < all.size(); i++) { if (used[i]) continue; std::vector<Corner> fan; size_t j = i; while (!used[j]) { used[j] = 1; fan.push_back(all[j]); size_t k = 0; while (k < all.size() && (all[k].e != all[j].g || all[k].f == all[j].f)) k++; if (k == all.size()) fail("the faces do not close around a vertex " + where(at(q.first))); j = k; } fans[q.first].push_back(fan); } } }
  // smooth: 0; convex: 1, concave: -1, both: 2
  std::map<int, int> bends;                                // answers of bend
  int bend(int e) {
    if (const auto i = bends.find(e); i != bends.end()) return i->second; const int f = ef[e][0], g = ef[e][1]; bool smooth = true; int convex = 0; HE he{e, false}; for (auto &l : lo[f]) for (auto &h : l) if (h.e == e) he = h; for (double t : {0.23, 0.61}) { const V3 X = m.epoint(e, t), n = outward(f, sg[f], X), k = outward(g, sg[g], X); if (norm(cross(n, k)) > 1e-6) smooth = false; else if (dot(n, k) < 0) fail("faces meet at a zero angle at the edge " + where(m.E[e])); convex += dot(cross(n, m.etangent(e, t) * (he.rev ? -1.0 : 1.0)), k) < 0 ? 1 : -1; }
    return bends[e] = smooth ? 0 : convex ? convex / 2 : 2; }

  Solid run(const Solid &s) {
    read(s); for (auto &q : sg) sf[q.first] = surface(q.first, q.second);
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1]; if (wall.count(e)) { kind[e] = Free; continue; }
      if (const int c = bend(e)) { kind[e] = Sharp; if (joints && d(f) != 0 && std::fabs(d(f) - d(g)) < 1e-12 * L) { if (c == 2) fail("an edge that is convex and concave cannot get a round joint " + where(m.E[e])); if ((c > 0) == (d(f) > 0)) { kind[e] = Round; make_pipe(e); } } continue; }
      kind[e] = Smooth; const Edge &E = m.E[e]; if (still(f) && still(g)) { if (E.curve >= 0) ec[{e, f}] = ec[{e, g}] = E.curve, span[e] = {E.t0, E.t1}; continue; }
      for (int k : {f, g}) side_normal(e, k, sg[k]); gsign = sg[g]; const bool gen = straight(e) || general(e, f) || general(e, g); ec[{e, f}] = ec[{e, g}] = curve(e, f, g, sf[f], sf[g], sg[f]); const Edge &Q = m.E[e]; span[e] = gen ? std::make_pair(0.0, 1.0) : std::make_pair(Q.t0, Q.t1); }
    unfold();
    for (auto &q : fans) { const int v = q.first; for (auto &fan : q.second) {
        if (joints && tip(v, fan)) continue; int nr = 0, ns = 0, free = 0; std::vector<int> first; const int n = (int)fan.size(); for (int k = 0; k < n; k++) { const Kind w = kind[fan[k].e]; nr += w == Round; ns += w == Sharp; free += w == Free; if (w != Smooth) first.push_back(k); }
        if (free) border_corner(v, fan); else if (!nr) sharp(v, fan, first); else if (!ns) ball(v, fan, first); else if (n == 3 && nr + ns == 3) { int k = 0; while (kind[fan[k].g] != (nr == 1 ? Round : Sharp)) k++; if (nr == 1) cut(v, fan, k); else cross_pipes(v, fan, k); }
        else fail("round joints next to sharp ones are possible at corners of three faces only, not at the corner of " + std::to_string(n) + " faces " + where(at(v))); } }
    const std::string small = "the distance is too large: an edge vanishes, "; std::map<std::pair<int, int>, int> side;      // edges of pipes and walls on each face
    auto on_curve = [&](int e, int f) { const Edge E = m.E[e]; const int a = endv[{e, E.v0, f}], b = endv[{e, E.v1, f}], c = ec.at({e, f}); if (a == E.v0 && b == E.v1 && c == E.curve) return e; const auto &C = m.ev().curve(c); const auto z = span2.count({e, f}) ? span2[{e, f}] : span[e]; const double z0 = z.first, z1 = z.second; const double t0 = project(C, at(a), &z0), t1 = project(C, at(b), &z1); if ((t1 - t0) * (z1 - z0) <= 0) fail(small + where(E)); for (auto &p : {std::make_pair(t0, a), std::make_pair(t1, b)}) if (norm(C.eval<double>(p.first) - at(p.second)) > tol) fail("the corners of a moved edge are not on it " + where(E)); return m.add_edge(c, a, b, t0, t1); };
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1]; const Edge E = m.E[e]; auto turned = [&](int id) { if (id != e && dot(m.etangent(id, 0.5), m.etangent(e, 0.5)) <= 0) fail(small + where(E)); if (id != e) m.E[id].tags = E.tags; return id; };
      if (kind[e] == Round || kind[e] == Free) { for (int k : {f, g}) side[{e, k}] = turned(on_curve(e, k)); continue; }
      const int a = endv[{e, E.v0, f}], c = endv[{e, E.v1, f}]; if (still(f) && still(g) && a == E.v0 && c == E.v1) { ne[e] = e; continue; } if (norm(at(a) - at(c)) < tol && norm(at(E.v0) - at(E.v1)) > tol) fail(small + where(E)); int id;
      if (ec.count({e, f})) id = on_curve(e, f);
      else { bool flat = m.surfs[sf[f]].type == ST::Plane && m.surfs[sf[g]].type == ST::Plane; std::vector<V3> p{at(a)}; V3 da = at(a) - at(E.v0), dc = at(c) - at(E.v1);
        if (!flat) { int n = std::max(8, (int)E.poly.size() - 1); for (int i = 1; i < n; i++) { double t = double(i) / n; V3 X = m.epoint(e, t) + da * (1 - t) + dc * t; onto(X, {sf[f], sf[g]}); p.push_back(X); } }
        p.push_back(at(c)); id = m.add_isect(sf[f], sf[g], a, c, p); }
      ne[e] = turned(id); }
    for (Row &R : rows) divide(R, [&](int e, int f) { return side.at({e, f}); });
    Solid r; std::map<int, int> own; auto edge = [&](int e, int f) { auto it = ne.find(e); return it != ne.end() ? it->second : side.at({e, f}); };
    for (auto &sh : s.shells) { r.shells.emplace_back(); for (auto &u : sh) { bool ch = sf[u.f] != m.F[u.f].surf; for (auto &l : lo[u.f]) { std::vector<HE> k; for (auto &h : l) { const int e = edge(h.e, u.f), v = h.rev ? m.E[h.e].v0 : m.E[h.e].v1; if (e != h.e) ch = true; put_side(k, {e, h.rev}); auto it = ins.find({u.f, v, h.e}); if (it != ins.end()) ch = true, k.insert(k.end(), it->second.begin(), it->second.end()); } nl[u.f].push_back(k); }
        const int f = ch ? m.add_face(sf[u.f], nl[u.f], m.F[u.f].tags) : u.f; nf[u.f] = f; if (ch) uncrossed(f, u.f, nl[u.f]); if (ch && grow.count(m.F[u.f].surf) && d(u.f) != 0) regular_new(f, u); r.shells.back().push_back({f, u.sign}); } }
    for (auto &q : ef) { const int e = q.first; if (kind[e] != Round && kind[e] != Free) continue; const Edge E = m.E[e]; const Chain &c0 = cap.at({e, E.v0}), &c1 = cap.at({e, E.v1}); if (row_of.count(e)) continue; std::vector<HE> l{{side[{e, q.second[0]}], false}}; l.insert(l.end(), c1.begin(), c1.end()); l.push_back({side[{e, q.second[1]}], true}); for (size_t i = c0.size(); i-- > 0;) l.push_back({c0[i].e, !c0[i].rev}); more.push_back(m.add_face(kind[e] == Round ? pipe[e] : wall[e], {l}, {kind[e] == Round ? "joint" : "side"})); }
    for (Row &R : rows) for (int f : pipe_faces(R)) more.push_back(f);
    if (!open && !more.empty()) r = sewn(r);
    check(s); std::vector<int> fs; for (auto &h : r.shells) for (auto &u : h) fs.push_back(u.f); for (auto &q : nf) if (V3 x; q.first != q.second && meets_itself(m, q.second, x)) fail(small + "or two of a face cross " + where(x)); if (V3 x; !open && crossed(m, fs, x)) fail("the distance is too large: moved faces run into each other " + where(x)); return r;
  }
  // The new faces get their side from their neighbours.
  Solid sewn(Solid r) {
    std::map<int, std::vector<std::pair<int, bool>>> at_; std::map<int, int> sign, shell; for (size_t i = 0; i < r.shells.size(); i++) for (auto &u : r.shells[i]) sign[u.f] = u.sign, shell[u.f] = (int)i; std::vector<int> all, todo; for (auto &q : sign) all.push_back(q.first), todo.push_back(q.first); all.insert(all.end(), more.begin(), more.end()); for (int f : all) for (auto &l : m.F[f].loops) for (auto &h : l) at_[h.e].push_back({f, h.rev});
    for (auto &q : at_) if (q.second.size() != 2) fail("the moved faces do not close at the edge " + where(m.E[q.first])); while (!todo.empty()) { const int f = todo.back(); todo.pop_back(); for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &o : at_[h.e]) { if (o.first == f) continue; const int k = o.second == h.rev ? -sign[f] : sign[f]; auto it = sign.find(o.first); if (it == sign.end()) { sign[o.first] = k; shell[o.first] = shell[f]; r.shells[shell[f]].push_back({o.first, k}); todo.push_back(o.first); } else if (it->second != k) fail("the moved faces do not fit together at the edge " + where(m.E[h.e])); } }
    return r; }

  // in the middle of a narrow face the moved edges can run over each other, although all its corners are still in order
  void uncrossed(int f, int old, const std::vector<std::vector<HE>> &given) {
    if (in_order(m, f, old, lo[old], given)) try { m.facets(f); return; } catch (const std::runtime_error &) {}
    std::vector<std::vector<V2>> P; for (auto &l : m.F[f].loops) for (auto &h : l) P.push_back(m.epoly_uv(m.F[f].surf, h.e, h.rev));
    for (size_t a = 0; a < P.size(); a++) for (size_t b = 0; b < a; b++) for (size_t i = 0; i + 1 < P[a].size(); i++) for (size_t j = 0; j + 1 < P[b].size(); j++) {
      const V2 p = P[a][i], r = P[a][i + 1] - p, q = P[b][j], s = P[b][j + 1] - q; const double D = cross2(r, s), t = cross2(q - p, s) / D, u = cross2(q - p, r) / D;
      if (t > 1e-9 && t < 1 - 1e-9 && u > 1e-9 && u < 1 - 1e-9) { const V2 c = p + r * t; fail("the distance is too large: the edges of a narrow face run over each other " + where(m.ev().surf(m.F[f].surf).eval<double>(c.u, c.v))); } }
    const V2 c = m.interior_uv(old); fail("the distance is too large for the face " + where(m.ev().surf(m.F[old].surf).eval<double>(c.u, c.v))); }
  // A true offset keeps its distance from every original face; sampled at the facet nodes of the moved faces. In a sheet every face has two sides, and only
  // the parts in front of a side count: what lies behind it belongs to the other one.
  // The straight way from the old face to X crosses no face if no point of the solid is closer to X than the distance: X is then on the right side, whatever classify()
  // finds from coarse triangles.
  // X on the moved face of f does not collide with g, which goes further than f: next to an edge with g it lies past the outline of f (the strip by which f grows)
  // or on the side from which g goes away (swept = false), where all points of a face that stays are harmless.
  bool harmless(int f, int g, const V3 &X, double r, bool swept) {
    const auto &A = m.ev().surf(m.F[f].surf), &B = m.ev().surf(m.F[g].surf); V2 uv; sdist(A, X, &uv); const bool past = m.locate(f, A.eval<double>(uv.u, uv.v), uv, tol) <= 0; if (!past && swept) return false;
    if (!past && d(f) == 0) return true;
    for (auto &l : m.F[f].loops) for (auto &h : l) { bool both = false; for (auto &k : m.F[g].loops) for (auto &q : k) both = both || q.e == h.e; if (!both) continue;
      double w; const double D = m.eproject(h.e, X, w); const V3 P = m.epoint(h.e, w); const V2 a = project(A, P), b = project(B, P); if (D * norm(cross(A.normal(a.u, a.v), B.normal(b.u, b.v))) <= 2 * (r + std::fabs(d(f))) + tol) return true; }
    return false; }
  bool clear(const Solid &s, int f, const V3 &X) { const double t = std::fabs(d(f)); const auto &S = m.ev().surf(m.F[f].surf); V2 uv; const double h = sdist(S, X, &uv); if (std::fabs(h * sg[f] - d(f)) > tol || m.locate(f, S.eval<double>(uv.u, uv.v), uv, tol) < 0) return false; Body b; b.solids = {s}; Near N(m, b); return N.nearest(X).d > t - 1e-6 * L; }
  void check(const Solid &s) {
    int dir = 0; for (auto &q : sg) if (d(q.first) != 0) { int k = d(q.first) > 0 ? 1 : -1; if (dir && k != dir) return; dir = k; }
    const std::string msg = "the distance is too large: moved faces run into each other "; const double eps = 1e-6 * L; std::vector<std::pair<int, int>> fresh; for (auto &q : nf) if (q.first != q.second) fresh.push_back(q); if (!open) for (int f : more) fresh.push_back({-1, f});
    std::map<int, BBox> box; for (auto &g : sg) { box[g.first] = m.fbox(g.first); box[g.first].grow(std::fabs(d(g.first))); }
    for (auto &q : fresh) { const Facets &F = m.facets(q.second); const auto &Q = m.ev().surf(m.F[q.second].surf); std::vector<V3> P = F.x; std::vector<V2> uv0 = F.uv; for (auto &t : F.t) { uv0.push_back((F.uv[t[0]] + F.uv[t[1]] + F.uv[t[2]]) * (1 / 3.0)); P.push_back(F.dev > 0 ? Q.eval<double>(uv0.back().u, uv0.back().v) : (F.x[t[0]] + F.x[t[1]] + F.x[t[2]]) * (1 / 3.0)); }
      if (!open && q.first >= 0 && d(q.first) != 0) { V2 c = m.interior_uv(q.second); const V3 X = Q.eval<double>(c.u, c.v); if (m.classify(s, X, tol) != -dir && !clear(s, q.first, X)) fail(msg + where(X)); }
      for (auto &g : sg) { const double t = std::fabs(d(g.first)); if (t == 0) continue; const BBox &B = box[g.first]; const auto &S = m.ev().surf(m.F[g.first].surf);
        for (size_t i = 0; i < P.size(); i++) { const V3 &X = P[i]; if (!B.has(X)) continue; V2 uv; bool in = true; const double h = sdist(S, X, &uv, &in), r = std::fabs(h); if (!(r < t - eps - 2 * F.dev && in)) continue;
          if (open && h * g.second < eps) { const V3 X0 = X - Q.normal(uv0[i].u, uv0[i].v) * (d(q.first) * sg[q.first]); if (sdist(S, X0) * g.second < eps) continue; }      // the way from the sheet does not cross the face
          if (m.locate(g.first, S.eval<double>(uv.u, uv.v), uv, tol) > 0 && !(q.first >= 0 && q.first != g.first && std::fabs(d(q.first)) < t && harmless(q.first, g.first, X, r, h * g.second * d(g.first) > 0))) fail(msg + where(X)); } } }
  }
};
// Offsets that change the topology. The space swept by the faces is divided into cells that depend on one face, edge or corner only: the layer between a face and the
// moved face with walls of normals, and at edges and corners from which the moved faces go away the part between these layers (round or sharp). The Booleans add
// the cells to the solid or cut them off and find where moved faces meet and which of them vanish. A face whose radius of curvature is smaller than the distance
// has no layer; it vanishes. What it leaves behind lies closer to the old faces than the distance, by which all parts of the result are checked.
struct Cells : Offset {
  Body raw;                                                 // the result before its faces are united
  using Offset::Offset; std::map<std::pair<int, int>, int> pt, me, wl, sec, kite; std::map<int, int> stem_; std::set<int> grows; std::vector<Body> cells; int dir = 0;
  HE stem(int v, int p) { auto it = stem_.find(p); if (it == stem_.end()) it = stem_.emplace(p, line(v, p)).first; return {it->second, false}; }
  static HE back(const HE &h) { return {h.e, !h.rev}; }
  int one(int e, int f) { const int g = ef[e][0]; return kind[e] == Smooth && !dead.count(g) && d(g) == d(f) ? g : f; }      // smooth neighbours share their wall
  int edge(int e, int f) {                                  // edge moved along the normals of f
    f = one(e, f); auto it = me.find({e, f}); if (it != me.end()) return it->second; side_curves(e); const Edge E = m.E[e]; const int c = ec.at({e, f}); auto end = [&](int v) { const auto i = crown.find({e, v}); return i != crown.end() ? i->second : pt.at({v, f}); }; const int a = end(E.v0), b = end(E.v1); const auto &C = m.ev().curve(c); const double z0 = span[e].first, z1 = span[e].second, t0 = project(C, at(a), &z0), t1 = project(C, at(b), &z1); for (auto &p : {std::make_pair(t0, a), std::make_pair(t1, b)}) if (norm(C.eval<double>(p.first) - at(p.second)) > tol) fail("the corners of a moved edge are not on it " + where(E));
    if ((t1 - t0) * (z1 - z0) <= 0) fail("a moved edge is reversed " + where(E)); return me[{e, f}] = m.add_edge(c, a, b, t0, t1); }
  int wall_of(int e, int f) {                               // normals of f along e
    f = one(e, f); auto it = wl.find({e, f}); if (it != wl.end()) return it->second; const Edge E = m.E[e]; const int k = edge(e, f), a = pt.at({E.v0, f}), b = pt.at({E.v1, f}); const Expr h = dist.at(f);
    const int s = m.add_surf(strips.count(e) ? normal_strip(strips[e], Expr(0.0), h, f != ef[e][0]) : rim.count(e) ? between_curves(rim[e], m.curves[ec.at({e, f})], 0, rim[e].t1) : normal_plane(e, f, sg[f], h)); return wl[{e, f}] = m.add_face(s, {{{e, false}, stem(E.v1, b), {k, true}, back(stem(E.v0, a))}}); }
  int plane(const E3 &o, const E3 &a, const E3 &b) { Surf<Expr> s; s.type = ST::Plane; s.o = o; s.ex = unit(a); s.ey = unit(b - s.ex * dot(b, s.ex)); return m.add_surf(s); }
  void add(const std::vector<int> &f) { try { const Body b = mk_solid(m, f); if (b.solids.size() == 1) { cells.push_back(b); return; } } catch (const std::runtime_error &) {} fail("a layer around the solid cannot be closed " + where(m.E[m.F[f[0]].loops[0][0].e])); }

  // the flat end of the part at a growing edge: a sector between two normals, or a kite with the corner of the moved faces
  int section(int e, int v) {
    auto it = sec.find({e, v}); if (it != sec.end()) return it->second; const int f = ef[e][0], g = ef[e][1], a = pt.at({v, f}), b = pt.at({v, g}); if (norm(at(a) - at(b)) < 10 * tol) fail("an edge ends where its faces become tangent " + where(at(v))); const E3 P = m.vexpr(v); auto c = cap.find({e, v}); const int pl = plane(P, m.vexpr(a) - P, m.vexpr(b) - P);
    if (joints) { if (c == cap.end()) { radius(f); const E3 x = towards(f, P), y = towards(g, P); Curve<Expr> k; k.type = CT::Ellipse; k.o = P; k.ex = x; k.ey = unit(y - x * dot(x, y)); k.a = k.b = rad; k.t1 = std::acos(std::max(-1.0, std::min(1.0, dot(val(x), val(y))))); cap[{e, v}] = {{m.add_edge(m.add_curve(k), a, b, 0, k.t1), false}}; } }
    else { const int M = vertex({sf[f], sf[g], pl}, {}, (at(a) + at(b)) * 0.5, "the moved faces do not meet " + where(at(v))); kite[{e, v}] = M; cap[{e, v}] = {{m.add_isect(sf[f], pl, a, M, between(sf[f], pl, a, M, nullptr)), false}, {m.add_isect(sf[g], pl, M, b, between(sf[g], pl, M, b, nullptr)), false}}; }
    std::vector<HE> l{stem(v, a)}; const Chain &k = cap.at({e, v}); l.insert(l.end(), k.begin(), k.end()); l.push_back(back(stem(v, b))); return sec[{e, v}] = m.add_face(pl, {l}); }
  // Hole in a flat face at whose edges only vanishing faces stand (the foot of a slender boss): with sharp joints the moved face goes on below it.
  // A cone that widens downwards may still have room there: the point of its axis on the moved face tells.
  std::set<int> gone; bool filled(const std::vector<HE> &l, int f) { if (joints || lo[f].size() < 2 || m.surfs[m.F[f].surf].type != ST::Plane) return false; for (auto &h : l) if (!grows.count(h.e) || !dead.count(ef[h.e][0] == f ? ef[h.e][1] : ef[h.e][0])) return false;
    const auto &P = m.ev().surf(sf[f]); for (auto &h : l) { const int g = ef[h.e][0] == f ? ef[h.e][1] : ef[h.e][0]; const auto &S = m.ev().surf(m.F[g].surf); if (S.type != ST::Cone || S.b == 0) continue; const V3 n = P.normal(0, 0); const double c = dot(S.ez, n); if (std::fabs(c) < 1e-9) return false; if (std::fabs(sdist(S, S.o + S.ez * (dot(P.o - S.o, n) / c))) > std::fabs(d(g))) return false; }
    for (auto &h : l) gone.insert(h.e); return true; }
  void edge_cell(int e) {
    const Edge E = m.E[e]; const int f = ef[e][0], g = ef[e][1]; if (dead.count(f) || dead.count(g)) fail("a face with a smaller radius of curvature than the distance ends at a sharp edge " + where(E)); std::vector<int> all{wall_of(e, f), wall_of(e, g), section(e, E.v0), section(e, E.v1)}; const Chain c0 = cap.at({e, E.v0}), c1 = cap.at({e, E.v1}); const int a = edge(e, f), b = edge(e, g);
    if (joints) { make_pipe(e); if (bent.count(e)) fail("a round joint runs through itself " + where(E)); all.push_back(m.add_face(pipe[e], {{{a, false}, c1[0], {b, true}, back(c0[0])}}, {"joint"})); }
    else { const int x = kite.at({e, E.v0}), y = kite.at({e, E.v1}); std::vector<V3> p{at(x)}; if (!straight(e)) for (int i = 1; i < 16; i++) { const double t = i / 16.0; const V3 Q = m.epoint(e, t); V3 X = Q + (at(x) - at(E.v0)) * (1 - t) + (at(y) - at(E.v1)) * t; X = (m.epoint(a, t) + m.epoint(b, t)) * 0.5; onto(X, {sf[f], sf[g]}); p.push_back(X); } p.push_back(at(y));
      const int k = m.add_isect(sf[f], sf[g], x, y, p); all.push_back(m.add_face(sf[f], {{{a, false}, c1[0], {k, true}, back(c0[0])}}, m.F[f].tags)); all.push_back(m.add_face(sf[g], {{{k, false}, c1[1], {b, true}, back(c0[1])}}, m.F[g].tags)); }
    add(all); }
  // corner with growing edges only: a part of a ball, or the part up to the common point of the moved faces
  void corner_cell(int v, const std::vector<Corner> &fan, const std::vector<int> &first) {
    const int k = (int)first.size(); std::vector<int> all; for (int i : first) all.push_back(section(fan[i].e, v)); if (joints) { all.push_back(ball_.at(v)); add(all); return; }
    std::set<int> su; for (int i : first) su.insert(sf[fan[i].f]); int C; if (!common({su.begin(), su.end()}, {}, at(v), C)) fail("a corner with more than three faces cannot be moved here " + where(at(v))); std::vector<int> up; for (int i : first) { const int e = fan[i].e, a = sf[ef[e][0]], b = sf[ef[e][1]], M = kite.at({e, v}); up.push_back(m.add_isect(a, b, M, C, between(a, b, M, C, nullptr))); }
    for (int i = 0; i < k; i++) { const int j = (i + 1) % k, f = fan[first[i]].f, e = fan[first[i]].e, g = fan[first[j]].e; auto part = [&](int q) { const Chain &c = cap.at({q, v}); return pt.at({v, ef[q][0]}) == pt.at({v, f}) ? c[0] : back(c[1]); }; all.push_back(m.add_face(sf[f], {{part(e), {up[i], false}, {up[j], true}, back(part(g))}}, m.F[f].tags)); }
    add(all); }
  std::map<int, int> ball_; std::map<std::pair<int, int>, int> crown; std::vector<int> caps;      // ends of smooth edges (edge, vertex) at the tip of a cone, and the balls there
  bool tip(int f, int v) { const auto &S = m.ev().surf(m.F[f].surf); return S.type == ST::Apex && norm(S.o - at(v)) < tol; }
  // The layer of a cone goes from its tip to the tip of the moved cone, along the axis. So it does not where sharp edges end at the tip, or with round joints
  // where the tip moves away from the cone: that would be a part of a ball.
  bool tips(const std::vector<Corner> &fan, int v) { for (auto &c : fan) { if (kind[c.e] != Smooth || !tip(c.f, v) || !sf.count(c.f)) return false; const Edge E = m.E[c.e]; if (joints && !still(c.f) && dot(m.ev().surf(sf.at(c.f)).o - at(v), at(E.v0 == v ? E.v1 : E.v0) - at(v)) <= 0) return false; } return true; }
  // the kinds of edges and the moved corners; false if no face moves
  bool prepare(const Solid &s) {
    read(s); for (auto &q : dist) if (val(q.second) != 0) { const int k = val(q.second) > 0 ? 1 : -1; if (dir && dir != k) fail("faces that move in and out cannot be combined when the topology changes"); dir = k; } if (!dir) return false;
    for (auto &q : sg) { try { sf[q.first] = surface(q.first, q.second); } catch (const std::invalid_argument &) { dead.insert(q.first); } }
    for (auto &q : ef) { const int e = q.first, f = q.second[0], g = q.second[1], c = bend(e); kind[e] = c ? Sharp : Smooth; if (!c && d(f) != d(g)) fail("faces that join smoothly need the same distance " + where(m.E[e])); if (c == 2) fail("an edge is convex and concave " + where(m.E[e])); if (c == dir) grows.insert(e); }
    for (auto &q : fans) { const int v = q.first; for (auto &fan : q.second) { const int n = (int)fan.size(); std::vector<int> first; bool all = true, round = false; for (int i = 0; i < n; i++) { if (tip(fan[i].f, v) && !tips(fan, v)) { if (whole && !round && Offset::tip(v, fan)) { round = true; caps.push_back(more.back()); for (auto &c : fan) crown[{c.e, v}] = endv.at({c.e, v, c.f}); } if (!round) fail("the tip of a cone cannot be moved when the topology changes " + where(at(v))); } if (kind[fan[i].e] != Smooth) { first.push_back(i); if (!grows.count(fan[i].e)) all = false; } }
        if (round) continue;
        if (joints && all && first.size() > 2) { const size_t k = more.size(); ball(v, fan, first); for (auto &c : fan) pt[{v, c.f}] = endv.at({c.e, v, c.f}); if (more.size() > k) ball_[v] = more.back(); }
        else { const E3 P = m.vexpr(v); auto put = [&](int a, int b) { const int f = plain(fan, a, b); const int p = still(f) ? v : m.add_vertex(tip(f, v) ? m.surfs[sf.at(f)].o : P + normal(f, sg[f], P) * dist.at(f)); for (int i = a; i < b; i++) pt[{v, fan[i % n].f}] = p; }; if (first.empty()) put(0, n); else { std::vector<Corner> r = fan; std::rotate(r.begin(), r.begin() + first[0], r.end()); for (size_t i = 0; i < first.size(); i++) { const int a = first[i] - first[0], b = i + 1 < first.size() ? first[i + 1] - first[0] : n; const int f = plain(r, a, b), p = still(f) ? v : m.add_vertex(P + normal(f, sg[f], P) * dist.at(f)); for (int j = a; j < b; j++) pt[{v, r[j].f}] = p; } } } } }
    return true; }
  Body make(const Solid &s) {
    if (!prepare(s)) { Body b; b.solids = {s}; return b; }
    for (auto &q : sg) { const int f = q.first; if (dead.count(f) || still(f)) continue; std::vector<int> all; std::vector<std::vector<HE>> l, l0; for (auto &k : lo[f]) if (!filled(k, f)) l0.push_back(k); all.push_back(l0.size() == lo[f].size() ? f : m.add_face(m.F[f].surf, l0)); for (auto &k : lo[f]) { if (filled(k, f)) continue; l.emplace_back(); for (auto &h : k) l.back().push_back({edge(h.e, f), h.rev}), all.push_back(wall_of(h.e, f)); } all.push_back(m.add_face(sf[f], l, m.F[f].tags)); add(all); }
    for (int e : grows) if (!gone.count(e)) edge_cell(e);
    // closed cells around such an edge cost long Booleans that rarely hold; the patches of Rounded do without walls
    for (auto &q : again) if (q.second) fail("a round joint bends too sharply for a closed layer " + where(m.E[q.first]));
    for (auto &q : fans) for (auto &fan : q.second) { std::vector<int> first; bool all = true; for (size_t i = 0; i < fan.size(); i++) if (kind[fan[i].e] != Smooth) { first.push_back((int)i); if (!grows.count(fan[i].e)) all = false; } if (all && first.size() > 2) corner_cell(q.first, fan, first); }
    Body b; b.solids = {s}; b = mk_boolean_near(m, b, cells, dir > 0 ? BoolOp::Fuse : BoolOp::Cut); raw = keep(b); return intact(mk_unify(m, raw)); }

  // Moved faces that all but touch leave slivers in the Boolean: outlines that run over each other, or a crossing of two faces that was missed. Everything is looked
  // at here, as by check(); it costs less than the Booleans did.
  Body intact(Body b) {
    const std::vector<Defect> R = defects(m, b, 1e-6 * m.bbox(b).diag()); if (R.empty()) return b;
    fail("the distance is too large: moved faces meet in a way that cannot be resolved " + where(R[0].at)); }

  // Shells whose faces all keep the distance from the old faces stay; those that lie closer everywhere are left over from faces that vanish.
  Body keep(const Body &b) {
    std::vector<std::pair<double, std::vector<int>>> by; for (auto &q : sg) { const double t = std::fabs(d(q.first)); if (t == 0) continue; size_t i = 0; while (i < by.size() && std::fabs(by[i].first - t) > 1e-12 * L) i++; if (i == by.size()) by.push_back({t, {}}); by[i].second.push_back(q.first); } std::vector<std::unique_ptr<Near>> N; for (auto &q : by) { Body f; f.faces = q.second; N.emplace_back(new Near(m, f)); }
    Body r; for (auto &q : b.solids) { Solid k; for (auto &sh : q.shells) { int good = 0; V3 bad; bool any = false; for (auto &u : sh) { const Facets &F = m.facets(u.f); const auto &S = m.ev().surf(m.F[u.f].surf); std::vector<V3> P; { const V2 c = m.interior_uv(u.f); P.push_back(S.eval<double>(c.u, c.v)); } const size_t step = std::max<size_t>(1, F.t.size() / 6); for (size_t i = 0; i < F.t.size(); i += step) { const V2 c = (F.uv[F.t[i][0]] + F.uv[F.t[i][1]] + F.uv[F.t[i][2]]) * (1 / 3.0); P.push_back(S.eval<double>(c.u, c.v)); }
          for (auto &X : P) { bool ok = true; for (size_t i = 0; i < N.size(); i++) if (N[i]->nearest(X, by[i].first).d < by[i].first - 1e-6 * L) ok = false; if (ok) good = 1; else any = true, bad = X; } }
        if (good && any) fail("the distance is too large: moved faces meet in a way that cannot be resolved " + where(bad)); if (good) k.shells.push_back(sh); else if (k.shells.empty()) break; } if (!k.shells.empty()) r.solids.push_back(k); }
    if (r.solids.empty()) fail("the distance is too large: nothing is left"); return r; }
};
#include "arrange.inl"
bool alike(const Expr &a, const Expr &b, int depth = 6) {        // the same expression, made twice perhaps; false if that is not seen at once
  if (a.c != b.c || a.isconst() != b.isconst()) return false; if (a.isconst() || a.i == b.i) return true; const auto &p = a.g->n[a.i], &q = b.g->n[b.i]; if (p.op != q.op || p.op == Op::Param || p.c != q.c || !depth) return false;
  auto arg = [&](int i, int j) { return i == j || (i >= 0 && j >= 0 && alike(Expr(a.g, i), Expr(a.g, j), depth - 1)); }; if (p.op != Op::Sum) return arg(p.a, q.a) && arg(p.b, q.b);
  std::vector<std::pair<int, double>> s, t; a.g->terms(p, [&](int i, double w) { s.emplace_back(i, w); }); b.g->terms(q, [&](int i, double w) { t.emplace_back(i, w); });
  return s.size() == t.size() && std::equal(s.begin(), s.end(), t.begin(), [&](auto &x, auto &y) { return x.second == y.second && arg(x.first, y.first); }); }
// The same solid with fewer faces, for an offset that cannot keep the topology; what is moved then needs no Boolean operation:
// - without blends that vanish because their radius is not larger than the distance: a ball of this size that fits into the solid with the sharp edge fits into the one with the blend;
// - without seams between coplanar faces, as in a part fused from boxes: they put more faces at a corner than can be moved together.
struct Simpler {
  Body b; std::map<int, Expr> d; std::map<int, int> to, parts; bool any = false, less = false;      // to: new face or -1; parts: how many old faces became one; less: blends are gone
  Simpler(Model &m, const Solid &s, Offset &o) {      // o: the attempt that failed
    b.solids = {s}; std::set<int> dead; for (auto &q : o.sg) { to[q.first] = q.first; if (!o.sf.count(q.first)) try { o.surface(q.first, q.second); } catch (const std::invalid_argument &) { dead.insert(q.first); } }
    if (!dead.empty()) {
      // It holds for a blend that joins its two neighbours smoothly, also where a third face cuts it off, and for a patch with smooth borders
      // Not at a round joint: next to the end of the blend the ball touches the rounded rim, not the sharp corner
      if (o.joints) for (auto &q : o.ef) if (dead.count(q.second[0]) || dead.count(q.second[1])) if (const int c = o.bend(q.first); c && (c > 0) == (o.d(q.second[0]) > 0)) return;
      std::map<int, std::set<int>> beside; std::set<int> ends; for (auto &q : o.ef) for (int i : {0, 1}) { const int f = q.second[i], g = q.second[1 - i]; if (!dead.count(f) || dead.count(g)) continue; if (o.bend(q.first)) ends.insert(f); else if (alike(o.dist.at(f), o.dist.at(g))) beside[f].insert(g); else return; }
      for (int f : ends) if (beside[f].size() < 2) return;
      std::map<int, int> nf; try { b = mk_without(m, b, dead, nf); } catch (const std::exception &) { return; } for (auto &q : nf) to[q.first] = q.second; any = less = true; }
    SeamMerge M; for (auto &sh : b.solids[0].shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) M.at.insert(m.E[h.e].v0), M.at.insert(m.E[h.e].v1);
    b = mk_unify(m, b, &M); if (M.any) { any = true; for (auto &q : to) if (q.second >= 0) q.second = M.face.at(q.second); }
    for (auto &q : to) if (q.second >= 0) { const Expr &x = o.dist.at(q.first), &y = d.insert({q.second, x}).first->second; if (parts[q.second]++ && !alike(x, y)) any = false; } }
  // the moved solid; an exception if this does not work either
  std::unique_ptr<Offset> moved(Model &m, const Solid &s, const Offset &o, Solid &r) {
    if (!any) fail("no simpler solid"); std::unique_ptr<Offset> p(new Offset(m, b, d)); p->joints = o.joints; for (auto &h : b.solids.at(0).shells) p->plan(h); r = p->run(b.solids[0]);
    if (less) { Cells c(m, o.b, o.dist); c.read(s); Body q; q.solids = {r}; q = c.keep(q); if (q.solids[0].shells.size() != r.shells.size()) fail("a part of the moved solid is too close to the old faces"); } return p; }
};
}  // namespace

// One sentence for the user from the reasons of the three ways, the most general one last: what stops the offset, where, and what helps. How the kernel failed inside is no help, the place is.
static std::string refusal(const std::vector<std::string> &why, bool round) {
  const std::string head = "the distance is too large: "; std::string place, s; for (size_t i = why.size(); i-- && place.empty();) { const size_t a = why[i].find("near ("); if (a != std::string::npos) place = why[i].substr(a, why[i].find(')', a) - a + 1); }
  s = why.back(); if (s.rfind("offset: ", 0) == 0) s = s.substr(8); if (s.rfind(head, 0) == 0) s = s.substr(head.size()); if (s.find("nothing is left") != std::string::npos) return "offset: " + head + "nothing is left";
  if (s.find("boolean") != std::string::npos || s.find("not closed") != std::string::npos || s.find("do not close") != std::string::npos) s = "the moved faces do not close"; else if (s.find("cannot be resolved") != std::string::npos) s = "the moved faces run into each other";
  if (const size_t a = s.find("near ("); a != std::string::npos) s = s.substr(0, a); while (!s.empty() && (s.back() == ' ' || s.back() == ',')) s.pop_back(); if (s.size() > 3 && s.compare(s.size() - 3, 3, " at") == 0) s.resize(s.size() - 3);
  const bool asked = s.find("same distance") != std::string::npos || s.find("in and out") != std::string::npos || s.find("zero angle") != std::string::npos; if (!place.empty()) s += " " + place;      // these are no question of the size
  return "offset: " + (asked ? s : (s.rfind("the distance is", 0) == 0 ? "" : head) + s + (round ? "; a smaller distance, sharp joints or a part without its small faces there may work" : "; a smaller distance or a part without its small faces there may work")); }

// Is r the offset of the solid b? Its faces are compared with the definition, which knows nothing of how r was made; `at`: a place that is wrong
static bool holds(Model &m, const Body &b, const std::map<int, Expr> &d, bool round, const Body &r, V3 &at) { Arranged g(m, b, d); g.joints = round; g.read_all(b.solids.at(0)); return g.honest(r, at) && g.complete(r, at, 16); }

// A pipe around an edge that bends as sharply as the distance can miss its neighbours: every edge has to lie on its faces
static void on_faces(Model &m, const Solid &s, double tol) {
  for (auto &h : s.shells) for (auto &u : h) { const auto &F = m.ev().surf(m.F[u.f].surf); if (F.type != ST::Nurbs) continue; for (auto &l : m.F[u.f].loops) for (auto &q : l) for (double w : {0.11, 0.37, 0.52, 0.86}) { const V3 X = m.epoint(q.e, w); if (std::fabs(sdist(F, X)) > tol) fail("the joint does not meet its neighbour near " + where(X)); } } }

Body mk_offset(Model &m, const Body &b, const std::map<int, Expr> &d, bool round, bool change) {
  if (b.solids.empty()) fail("a solid is needed"); Body r; for (auto &s : b.solids) { Body one; one.solids = {s}; std::map<int, Expr> D; for (auto &h : s.shells) for (auto &u : h) D[u.f] = d.at(u.f); std::string why;
    // Every point that is left is farther than the smallest distance from all faces: a solid thinner than twice this has none. This spares the search for a new topology.
    double least = 1e300; for (auto &q : D) least = std::min(least, -val(q.second)); if (least > 0) { const BBox q = m.bbox(one); for (int c = 0; c < 3; c++) if (q.hi[c] - q.lo[c] < 2 * least * (1 - 1e-9)) throw std::invalid_argument("offset: the distance is too large: nothing is left"); }
    Offset o(m, one, D); o.joints = round; try { for (auto &h : s.shells) o.plan(h); const Solid t = o.run(s); if (round) on_faces(m, t, 100 * o.tol); r.solids.push_back(t); continue; } catch (const std::exception &e) { why = e.what(); if (why.rfind("offset: ", 0)) why = "offset: " + why; if (!change) throw std::invalid_argument(why); }
    try { if (o.sg.empty()) o.read(s); Solid t; Simpler(m, s, o).moved(m, s, o, t); Body q; q.solids = {t}; if (V3 at; !holds(m, one, D, round, q, at)) { fail("wrong"); } r.solids.push_back(t); continue; } catch (const std::exception &) {}
    // the faces do not keep their neighbours: a new topology
    try { Cells c(m, one, D); c.joints = round; if (!round) for (auto &h : s.shells) c.plan(h); const Body q = c.make(s); if (V3 at; !holds(m, one, D, round, c.raw, at)) { fail("the moved faces do not close " + where(at)); } r.solids.insert(r.solids.end(), q.solids.begin(), q.solids.end()); } catch (const std::exception &e) { const std::string w = e.what();
      try { Body q; if (round) { Rounded g(m, one, D); g.joints = true; q = g.run_all(s); if (V3 at; !holds(m, one, D, true, g.raw, at)) { fail("the moved faces do not close " + where(at)); } } else { Arranged g(m, one, D); q = g.run_all(s); } r.solids.insert(r.solids.end(), q.solids.begin(), q.solids.end()); }
      catch (const std::exception &x) { throw std::invalid_argument(refusal({why, w, x.what()}, round)); } } }
  // Where a face is moved past something that stands on the part, as an end face past a boss, this is left without connection: a piece none of whose faces was moved, beside one that has such a face.
  if (r.solids.size() > b.solids.size()) { std::vector<int> still; bool moves = false; for (auto &q : d) if (val(q.second) == 0) still.push_back(q.first); else moves = true; std::vector<V3> loose; const double tol = 1e-7 * m.bbox(b).diag();
    if (moves && !still.empty()) for (auto &s : r.solids) { bool own = false; for (auto &h : s.shells) for (auto &u : h) { if (own) break; const Facets &F = m.facets(u.f); own = std::none_of(still.begin(), still.end(), [&](int f) { const auto &S = m.ev().surf(m.F[f].surf); return std::all_of(F.x.begin(), F.x.end(), [&](const V3 &X) { return std::fabs(sdist(S, X)) < tol; }); }); } if (!own) { Body one; one.solids = {s}; const BBox q = m.bbox(one); loose.push_back((q.lo + q.hi) * 0.5); } }
    if (!loose.empty() && loose.size() < r.solids.size()) fail("a moved face passes what the part around " + where(loose[0]) + " stands on, which is left without connection: take it off before, or move its faces as well"); }
  // solids that grow into each other become one
  bool grows = false; for (auto &q : d) if (val(q.second) > 0) grows = true;
  if (grows) for (size_t i = 0; i < r.solids.size(); i++) for (size_t j = i + 1; j < r.solids.size(); j++) { Body x, y; x.solids = {r.solids[i]}; y.solids = {r.solids[j]}; const BBox p = m.bbox(x), q = m.bbox(y); if (!p.hits(q)) continue; const Body z = mk_boolean_near(m, x, {y}, BoolOp::Fuse); if (z.solids.size() != 1) continue; r.solids[i] = mk_unify(m, z).solids[0]; r.solids.erase(r.solids.begin() + j); j = i; }
  return r; }

// Wall between a solid and its offset by d (< 0: inwards), which is zero for the open faces. At every open face the wall ends in rings between the loops of the face
// and the moved ones, so no Boolean is needed as long as the open faces are flat and do not touch each other; else has = false.
Body mk_shell(Model &m, const Body &b, const std::map<int, Expr> &d, const std::vector<int> &open, bool &has) {
  std::set<int> op(open.begin(), open.end()), seen; has = !open.empty() && !b.solids.empty(); Body r; if (!has) return r;
  for (auto &s : b.solids) { bool any = false; for (auto &sh : s.shells) for (auto &u : sh) { if (!op.count(u.f)) continue; any = true; if (m.surfs[m.F[u.f].surf].type != ST::Plane) has = false; for (auto &l : m.F[u.f].loops) { std::set<int> v; for (auto &q : l) v.insert(m.E[q.e].v0), v.insert(m.E[q.e].v1); for (int i : v) if (!seen.insert(i).second) has = false; } } if (!any) has = false; }
  if (!has) return r;
  for (auto &s : b.solids) {
    Body one; one.solids = {s}; std::map<int, Expr> D; for (auto &sh : s.shells) for (auto &u : sh) D[u.f] = d.at(u.f);
    Offset o(m, one, D), *moved = &o; std::unique_ptr<Simpler> q; std::unique_ptr<Offset> p; for (auto &sh : s.shells) o.plan(sh);
    try { o.run(s); }
    catch (const std::exception &) {      // The old side of the wall keeps all its faces. If this fails too, mk_offset() finds the new topology or says what is wrong
      Solid t; try { q.reset(new Simpler(m, s, o)); p = q->moved(m, s, o, t); moved = p.get(); } catch (const std::exception &) { has = false; return Body(); }
      for (int f : op) if (D.count(f)) { const int w = q->to.at(f); if (w < 0 || q->parts.at(w) > 1 || moved->nl[w].size() != m.F[f].loops.size()) { has = false; return Body(); } } }
    std::vector<int> all, rings; std::set<int> put; auto now = [&](int f) { return q ? q->to.at(f) : f; };
    for (auto &sh : s.shells) for (auto &u : sh) { const int w = now(u.f); if (!op.count(u.f)) { all.push_back(u.f); if (w >= 0 && put.insert(w).second) all.push_back(moved->nf[w]); continue; }
      const Face F = m.F[u.f]; for (size_t i = 0; i < F.loops.size(); i++) { all.push_back(m.add_face(F.surf, {o.lo[u.f][i], moved->nl[w][i]}, F.tags)); bool good = in_order(m, all.back());
        for (int g : rings) good = good && apart(m, g, all.back()); if (!good) { has = false; return Body(); } rings.push_back(all.back()); } }      // the moved face does not cover the open one all around, or two rings meet: with a Boolean
    if (V3 x; crossed(m, all, x, &rings)) { has = false; return Body(); }
    FaceUse side{-1, 0}; if (s.shells.size() == 1) for (auto &u : s.shells[0]) if (side.f < 0 && !op.count(u.f) && d.at(u.f).c != 0) side = {u.f, d.at(u.f).c < 0 ? u.sign : -u.sign};      // the old faces are the outside of a wall that grows inwards
    Body t = mk_solid(m, all, {}, side.f < 0 ? nullptr : &side); r.solids.insert(r.solids.end(), t.solids.begin(), t.solids.end()); }
  return r; }

// Openings of a shell that end at a blend. The open faces cannot stay in place while the blend moves, so the wall is closed first and then cut along its thickness: over
// the open faces of the smaller of the two solids (the offset of b by -d, or b itself for a wall outside) lie slabs that reach to the larger one, with walls made of the
// normals along the outline. Where the outline is sharp the walls of the neighbour have to go the same way, which is so if it is perpendicular.
// least and largest cosine between the outward normals of two faces along an edge; unless all points are asked for, the first one that is not smooth ends it
std::pair<double, double> cosines(Model &m, int e, const std::vector<FaceUse> &w, bool all) {
  double lo = 1, hi = -1; for (double t : {0.5, 0.0, 0.21, 0.83, 1.0}) { const V3 X = m.epoint(e, t); V3 n[2]; for (int k : {0, 1}) { const auto &S = m.ev().surf(m.F[w[k].f].surf); const V2 c = project(S, X); n[k] = S.normal(c.u, c.v) * double(w[k].sign); }
    const double c = dot(n[0], n[1]); lo = std::min(lo, c); hi = std::max(hi, c); if (!all && lo < 1 - 1e-12) break; } return {lo, hi}; }
std::vector<int> ends_at_blend(Model &m, const Body &b, const std::vector<int> &open) {
  std::map<int, std::vector<FaceUse>> at; for (int f : open) for (auto &l : m.F[f].loops) for (auto &h : l) at[h.e]; const std::set<int> in(open.begin(), open.end()); std::vector<std::pair<int, int>> smooth; std::set<int> r;
  for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) if (auto it = at.find(h.e); it != at.end()) it->second.push_back(u);
  for (auto &q : at) if (q.second.size() == 2 && cosines(m, q.first, q.second, false).first > 1 - 1e-12) { const int f = q.second[0].f, g = q.second[1].f; smooth.push_back({f, g}); smooth.push_back({g, f}); }
  for (bool more = true; more;) { more = false; for (auto &q : smooth) if (in.count(q.first) && !r.count(q.first) && (!in.count(q.second) || r.count(q.second))) r.insert(q.first), more = true; }
  return {r.begin(), r.end()}; }
// The space between a face f of the cavity and the open surface top over it, where f meets a neighbour at any angle: the wall there is the neighbour itself, continued. Along
// smooth edges it is made of normals, as in mk_thicken(). At the tip of a cone both walls end at the line between the tips of f and of the open face.
Solid slab(Model &m, int f, int sign, int top, const Expr &h, const std::map<int, std::vector<FaceUse>> &at) {
  Body one; one.faces = {f}; Offset o(m, one, {{f, Expr(0.0)}}); const Face F = m.F[f]; const Surf<Expr> S = m.surfs[F.surf], T = m.surfs[top]; auto bad = [&](const V3 &X, const char *w) { throw std::invalid_argument("shell: the wall beside the open face cannot be made " + o.where(X) + ": " + w); };
  auto tip = [](const auto &s) { return s.type == ST::Apex ? s.o : s.o - s.ez * (s.a / s.b); }; const bool cone = (S.type == ST::Cone && val(S.b) != 0) || S.type == ST::Apex;
  auto line = [&](int a, int b) { Curve<Expr> c; c.type = CT::Line; c.o = m.vexpr(a); c.ex = m.vexpr(b) - c.o; return m.add_edge(m.add_curve(c), a, b, 0, 1); };
  std::map<int, int> up, post; std::map<int, std::vector<int>> walls; std::map<int, bool> soft; std::vector<int> all{f}; std::vector<std::vector<HE>> loops;
  auto wall = [&](int e) { const Edge E = m.E[e]; const FaceUse *g = nullptr; for (auto &u : at.at(e)) if (u.f != f) g = &u; if (!g) bad(m.epoint(e, 0.5), "the face meets itself"); soft[e] = cosines(m, e, at.at(e), true).first > 1 - 1e-12; if (!soft[e]) return m.F[g->f].surf;
    const E3 a = m.vexpr(E.v0), b = m.vexpr(E.v1); Surf<Expr> w; if (o.straight(e)) { w.type = ST::Plane; w.o = a; w.ex = unit(b - a); w.ey = o.normal(f, sign, cone && norm(val(a) - val(tip(S))) < 1e-7 * o.L ? b : a); return m.add_surf(w); }
    Body c; Solid s; s.shells = {{{f, sign}}}; c.solids = {s}; w = normal_wall(m, c, e, f, sign, 1.5 * std::fabs(val(h))); return m.add_surf(w); };
  std::map<int, int> of; for (auto &l : F.loops) for (auto &q : l) { of[q.e] = wall(q.e); for (int v : {m.E[q.e].v0, m.E[q.e].v1}) walls[v].push_back(q.e); }
  for (auto &w : walls) { const int v = w.first; const E3 X = m.vexpr(v); if (w.second.size() != 2) bad(val(X), "more than two of its edges meet there"); const int a = w.second[0], b = w.second[1]; const bool peak = cone && norm(val(X) - val(tip(S))) < 1e-7 * o.L;
    if (peak) { if (!soft[a] || !soft[b]) bad(val(X), "the tip of a cone lies beside another face"); up[v] = m.add_vertex(tip(T)); } else { const E3 Y = X + o.normal(f, sign, X) * h; if (soft[a] && soft[b]) up[v] = m.add_vertex(Y); else { int k = -1; if (!o.common({top, of[a], of[b]}, {}, val(Y), k)) bad(val(X), "its corner does not reach the open face"); if (norm(m.V[k].x - val(Y)) > 20 * std::fabs(val(h))) bad(val(X), "the angle is too sharp"); up[v] = k; } }
    post[v] = soft[a] && soft[b] ? line(v, up[v]) : m.add_isect(of[a], of[b], v, up[v], o.between(of[a], of[b], v, up[v], nullptr)); }
  for (auto &l : F.loops) { loops.emplace_back(); for (auto &q : l) { const Edge E = m.E[q.e]; const int a = up[E.v0], b = up[E.v1]; int e;
      if (o.straight(q.e)) e = line(a, b); else { std::vector<V3> p{m.V[a].x}; const int n = std::max(8, (int)E.poly.size() - 1); const V3 da = m.V[a].x - m.V[E.v0].x, db = m.V[b].x - m.V[E.v1].x; for (int i = 1; i < n; i++) { const double x = double(i) / n; V3 X = m.epoint(q.e, x) + da * (1 - x) + db * x; o.onto(X, {top, of[q.e]}); p.push_back(X); } p.push_back(m.V[b].x); e = m.add_isect(top, of[q.e], a, b, p); }
      all.push_back(m.add_face(of[q.e], {{{q.e, false}, {post[E.v1], false}, {e, true}, {post[E.v0], true}}})); loops.back().push_back({e, q.rev}); } }
  all.push_back(m.add_face(top, loops)); for (size_t i = 1; i < all.size(); i++) m.sound(all[i]); return mk_solid(m, all).solids.at(0); }
Body mk_openings(Model &m, const Body &b, const Body &inner, const std::vector<int> &open, const std::map<int, Expr> &d, const Body *outer) {
  auto bad = [](const std::string &s) { throw std::invalid_argument("shell: " + s); }; std::map<int, int> from; std::map<int, std::vector<FaceUse>> at; std::map<int, int> sign, was; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) was[u.f] = u.sign; for (auto &s : inner.solids) for (auto &sh : s.shells) for (auto &u : sh) { sign[u.f] = u.sign; for (auto &l : m.F[u.f].loops) for (auto &h : l) at[h.e].push_back(u); }
  const double tol = 1e-8 * m.bbox(b).diag(); auto over = [&](int f, int sf, double h, int g, int sg) { const V2 c = m.interior_uv(f); const auto &S = m.ev().surf(m.F[f].surf), &T = m.ev().surf(m.F[g].surf); const V3 n = S.normal(c.u, c.v) * double(sf), X = S.eval<double>(c.u, c.v) + n * h; const V2 q = project(T, X); return norm(T.eval<double>(q.u, q.v) - X) < tol && dot(T.normal(q.u, q.v) * double(sg), n) > 1 - 1e-9 && m.locate(g, X, q, tol) >= 0; };
  for (int f : open) { const double t = val(d.at(f)); bool any = false; for (auto &q : sign) if (q.first == f || over(q.first, q.second, t, f, was.at(f)) || over(f, was.at(f), -t, q.first, q.second)) from[q.first] = f, any = true; if (!any) bad("the cavity does not reach the open face " + std::to_string(f)); }
  // A wall outside of b: in a hollow whose blends are smaller than the thickness, the walls of the neighbours reach over the open face. Only what the moved face still covers is open
  std::map<int, int> over_b; if (outer) for (auto &s : outer->solids) for (auto &sh : s.shells) for (auto &u : sh) over_b[u.f] = u.sign;
  auto covered = [&](const std::set<int> &in, const Expr &t, bool sharp, Body s) { Body top; int sg = 0; for (auto &g : over_b) for (int f : in) if (over(f, was.at(f), val(t), g.first, g.second) || over(g.first, g.second, -val(t), f, was.at(f))) { top.faces.push_back(g.first); sg = g.second; break; }
    if (top.faces.empty()) bad("the walls beside the open face " + std::to_string(*in.begin()) + " meet above it, so nothing is left to open"); if (!sharp) { Body a; a.faces.assign(in.begin(), in.end()); const double A = props(m, a, 2, V3(0, 0, 0), false).v[0]; if (std::fabs(props(m, top, 2, V3(0, 0, 0), false).v[0] - A) < 1e-9 * A) return s; }
    const Expr zero(0.0); return mk_boolean_near(m, s, {sg > 0 ? mk_thicken(m, top, -t, zero) : mk_thicken(m, top, zero, t)}, BoolOp::Common); };
  Body all; while (!from.empty()) { const int f0 = from.begin()->first, open0 = from.begin()->second; const Expr t = d.at(open0); Body sheet; std::vector<int> todo{f0}; std::set<int> in{f0}; bool sharp = false, slant = false;      // open faces that touch each other share a slab
    while (!todo.empty()) { const int f = todo.back(); todo.pop_back(); sheet.faces.push_back(f); for (auto &l : m.F[f].loops) for (auto &h : l) for (auto &u : at.at(h.e)) { if (u.f == f || in.count(u.f)) continue; if (from.count(u.f)) { if (!vanishes(m, {d.at(from[u.f]) - t}, m.bbox(b).diag())) bad("the open faces " + std::to_string(open0) + " and " + std::to_string(from[u.f]) + " touch each other and need the same thickness"); in.insert(u.f); todo.push_back(u.f); continue; }
        const auto c = cosines(m, h.e, at.at(h.e), true); if (c.first < 1 - 1e-12) sharp = true; slant = slant || (c.first < 1 - 1e-12 && std::max(-c.first, c.second) > 1e-9); } }
    if (slant) { if (in.size() > 1) bad("the open faces at face " + std::to_string(open0) + " join a blend smoothly and meet another face at an angle that is neither 0 nor 90 degrees: open one of them, or cut the opening afterwards");
      int top = outer ? -1 : m.F[open0].surf; if (outer) for (auto &g : over_b) if (over(open0, was.at(open0), val(t), g.first, g.second) || over(g.first, g.second, -val(t), open0, was.at(open0))) top = m.F[g.first].surf; if (top < 0) bad("the walls beside the open face " + std::to_string(open0) + " meet above it, so nothing is left to open");
      from.erase(f0); all.solids.push_back(slab(m, f0, sign[f0], top, t, at)); continue; }
    if (sharp && !outer && in.size() == 1) try { const Solid s = slab(m, f0, sign[f0], m.F[open0].surf, t, at); from.erase(f0); all.solids.push_back(s); continue; } catch (const std::exception &) {}      // walls on the surfaces of the neighbours themselves; those of mk_thicken() can miss them by rounding
    for (int f : in) from.erase(f); const Expr zero(0.0); Body s = sign[f0] > 0 ? mk_thicken(m, sheet, zero, t) : mk_thicken(m, sheet, -t, zero); if (outer) s = covered(in, t, sharp, s); all.solids.insert(all.solids.end(), s.solids.begin(), s.solids.end()); }
  Body r = inner; for (auto &s : all.solids) { Body q; q.solids = {s}; r = mk_boolean_near(m, r, {q}, BoolOp::Fuse); }
  const double small = 1e-5 * m.bbox(b).diag(); for (auto &s : r.solids) for (auto &sh : s.shells) for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) if (m.E[h.e].len < small) bad("the walls of the opening all but touch their neighbours near " + where(m.epoint(h.e, 0.5)) + ": cut the opening afterwards");
  return r; }

// The same surface continued by len past every side that is neither closed nor degenerate.
int continued_surface(Model &m, int si, double len) {
  Surf<Expr> s = m.surfs[si]; const Surf<double> S = m.ev().surf(si); if (S.type != ST::Nurbs) return si; const double u0 = (*S.ku)[S.pu], u1 = (*S.ku)[S.nu], v0 = (*S.kv)[S.pv], v1 = (*S.kv)[S.nv]; double size = 0, gu = 0, gv = 0, l[4] = {0, 0, 0, 0}; const V3 O = S.eval<double>(u0, v0);
  for (int i = 0; i <= 8; i++) { const double u = u0 + (u1 - u0) * i / 8, v = v0 + (v1 - v0) * i / 8; const V3 q[4] = {S.eval<double>(u0, v), S.eval<double>(u1, v), S.eval<double>(u, v0), S.eval<double>(u, v1)}; const V3 q0[4] = {S.eval<double>(u0, v0), S.eval<double>(u1, v0), S.eval<double>(u0, v0), S.eval<double>(u0, v1)}; for (int k = 0; k < 4; k++) l[k] = std::max(l[k], norm(q[k] - q0[k])), size = std::max(size, norm(q[k] - O)); gu = std::max(gu, norm(q[0] - q[1])); gv = std::max(gv, norm(q[2] - q[3])); }
  std::array<double, 4> x; for (int k = 0; k < 4; k++) x[k] = l[k] > 1e-6 * size && (k < 2 ? gu : gv) > 1e-6 * size ? len : 0;
  extend(s, S, x); return m.add_surf(s); }
// The same, but straight on: every section goes on along its tangent. The surface has a break in the curvature at the old end, and does not wind up behind the end of a spline that is still curved there. but: bits of sides that stay as they are (u0, u1, v0, v1)
int straightened_surface(Model &m, int si, double len, int but) {
  Surf<Expr> s = m.surfs[si]; const Surf<double> S = m.ev().surf(si); if (S.type != ST::Nurbs || !s.w.empty()) return continued_surface(m, si, len); const double u0 = (*S.ku)[S.pu], u1 = (*S.ku)[S.nu], v0 = (*S.kv)[S.pv], v1 = (*S.kv)[S.nv];
  std::array<double, 4> d; double gap[2] = {0, 0}, slow[4] = {1e300, 1e300, 1e300, 1e300}, fast[4] = {0, 0, 0, 0}; for (int i = 0; i <= 16; i++) { const double z = i / 16.0, u = u0 + (u1 - u0) * z, v = v0 + (v1 - v0) * z; gap[0] = std::max(gap[0], norm(S.eval<double>(u0, v) - S.eval<double>(u1, v))); gap[1] = std::max(gap[1], norm(S.eval<double>(u, v0) - S.eval<double>(u, v1))); for (int k = 0; k < 4; k++) { V3 X, a, b; S.d1(k == 0 ? u0 : k == 1 ? u1 : u, k == 2 ? v0 : k == 3 ? v1 : v, X, a, b); const double q = norm(k < 2 ? a : b); slow[k] = std::min(slow[k], q); fast[k] = std::max(fast[k], q); } }
  const double size = std::max(gap[0], gap[1]); for (int k = 0; k < 4; k++) d[k] = !(but >> k & 1) && gap[k / 2] > 1e-6 * size && slow[k] > 1e-6 * fast[k] ? len / slow[k] : 0;
  for (int k = 0; k < 4; k++) { if (!(d[k] > 0)) continue; const bool v = k > 1, end = k % 2; const int p = v ? s.pv : s.pu, n = v ? s.nv : s.nu, o = v ? s.nu : s.nv; std::vector<double> K = v ? *s.kv : *s.ku; const double x = end ? K[n] : K[p]; bool clamped = true; for (int i = 0; i <= p; i++) clamped = clamped && K[end ? n + i : i] == x; if (!clamped) return continued_surface(m, si, len);
    auto at = [&](int i, int j) -> const E3 & { return s.cp[v ? j * n + i : i * o + j]; }; const int last = end ? n - 1 : 0, next = end ? n - 2 : 1; const double span = end ? x - K[n - 1] : K[p + 1] - x; std::vector<E3> q((size_t)(n + p) * o);
    for (int j = 0; j < o; j++) { const E3 a = at(last, j), t = (a - at(next, j)) * Expr(d[k] / span); for (int i = 0; i < n + p; i++) { const int was = end ? i : i - p; const int far = end ? i - n + 1 : p - i; q[v ? (size_t)j * (n + p) + i : (size_t)i * o + j] = was >= 0 && was < n ? at(was, j) : a + t * Expr((double)far); } }
    if (end) { K.pop_back(); for (int i = 0; i <= p; i++) K.push_back(x + d[k]); } else { K.erase(K.begin()); K.insert(K.begin(), p + 1, x - d[k]); }
    s.cp = q; auto kk = std::make_shared<std::vector<double>>(K); if (v) s.nv += p, s.kv = kk; else s.nu += p, s.ku = kk; }
  s.grid.reset(); s.bez.reset(); return m.add_surf(s); }
// Surface of the normals along a smooth edge, from -h to h.
Surf<Expr> normal_wall(Model &m, const Body &b, int e, int f, int sign, double h) {
  std::map<int, Expr> d; for (auto &s : b.solids) for (auto &sh : s.shells) for (auto &u : sh) d[u.f] = Expr(0.0); Offset o(m, b, d); o.dmax = h; const auto r = o.strip(e, f, sign);
  Surf<Expr> w; w.type = ST::Nurbs; w.pu = r.p; w.pv = 1; w.nu = (int)r.X.size(); w.nv = 2; w.ku = r.K; w.kv = std::make_shared<std::vector<double>>(std::vector<double>{0, 0, 1, 1}); for (size_t i = 0; i < r.X.size(); i++) for (double z : {-h, h}) w.cp.push_back(r.X[i] + r.N[i] * Expr(z)); return w; }

// Solids between the offsets lo and hi of sheets. A sheet is taken as a solid without volume: every face gets two sides, and at an edge the sides that face each other
// are neighbours, whatever the number of faces. The sides are moved like the faces of a solid; walls made of normals close the free edges.
Body mk_thicken(Model &m, const Body &b, const Expr &lo, const Expr &hi, bool whole) {
  auto bad = [](const std::string &s) { throw std::invalid_argument("thicken: " + s); }; if (!b.solids.empty() || b.faces.empty()) bad("a sheet is needed (for solids use shell or offset)"); if (!(val(hi) > val(lo))) bad("the thickness must be positive");
  std::map<int, std::vector<std::pair<int, HE>>> at; for (int f : b.faces) for (auto &l : m.F[f].loops) for (auto &h : l) at[h.e].push_back({f, h});
  // which side is above: faces follow each other over the edges of two faces, and over smooth ones
  std::map<int, int> up; std::map<int, std::vector<std::pair<int, int>>> next; for (auto &q : at) { auto &w = q.second; const V3 X = m.epoint(q.first, 0.5); auto normal = [&](int f) { const auto &S = m.ev().surf(m.F[f].surf); const V2 c = project(S, X); return S.normal(c.u, c.v); }; for (size_t i = 0; i < w.size(); i++) for (size_t j = i + 1; j < w.size(); j++) { if (w[i].first == w[j].first) continue; if (w.size() > 2 && (norm(cross(normal(w[i].first), normal(w[j].first))) > 1e-6 || w[i].second.rev == (w[j].second.rev != (dot(normal(w[i].first), normal(w[j].first)) < 0)))) continue; const int k = w[i].second.rev == w[j].second.rev ? -1 : 1; next[w[i].first].push_back({w[j].first, k}); next[w[j].first].push_back({w[i].first, k}); } }
  const bool centred = std::fabs(val(hi) + val(lo)) < 1e-12 * (val(hi) - val(lo)) && vanishes(m, {hi + lo}, m.bbox(b).diag()); for (int f0 : b.faces) { if (up.count(f0)) continue; std::vector<int> st{f0}; up[f0] = 1; while (!st.empty()) { const int f = st.back(); st.pop_back(); for (auto &n : next[f]) { auto it = up.find(n.first); if (it == up.end()) up[n.first] = up[f] * n.second, st.push_back(n.first); else if (it->second != up[f] * n.second && !centred) { const V2 c = m.interior_uv(n.first); const V3 X = m.ev().surf(m.F[n.first].surf).eval<double>(c.u, c.v); char w[96]; std::snprintf(w, sizeof w, "near (%.4g, %.4g, %.4g)", X.x + 0.0, X.y + 0.0, X.z + 0.0); bad(std::string("the sheet has no two sides: going around, the face ") + w + " is met from above and from below (a T joint or a Moebius strip). Use side=\"mid\", or thicken its parts one by one, each on the side wanted, and fuse them"); } } } }
  // two copies of every face, the second one with copies of the edges where another pair of sides meets
  std::map<int, Expr> D; std::map<int, int> twin; Body v; std::map<std::array<int, 3>, int> ed; std::set<int> border, self;      // (face, edge, direction) -> edge of its side in front of the chart normal, of the other with key -face - 1; self: a side that meets itself, where a web stands on the other side
  for (auto &q : at) { auto &w = q.second; const int e = q.first; const V3 X = m.epoint(e, 0.5), T = unit(m.etangent(e, 0.5)); struct Leaf { double a; int f; bool front, rev; }; std::vector<Leaf> l; V3 x, y; for (size_t i = 0; i < w.size(); i++) { const auto &S = m.ev().surf(m.F[w[i].first].surf); const V2 c = project(S, X); const V3 n = S.normal(c.u, c.v), in = cross(n, T * (w[i].second.rev ? -1.0 : 1.0)); if (!i) x = in, y = cross(T, x); double a = std::atan2(dot(in, y), dot(in, x)); if (a < -1e-9) a += 2 * PI; l.push_back({a, w[i].first, dot(cross(T, in), n) > 0, w[i].second.rev}); }
    std::sort(l.begin(), l.end(), [](const Leaf &a, const Leaf &b) { return a.a < b.a; }); for (size_t i = 0; i < l.size(); i++) { const Leaf &p = l[i], &n = l[(i + 1) % l.size()]; if (l.size() > 1 && std::fabs(n.a - p.a) < 1e-6) bad("two faces of the sheet lie on each other"); int id = e; if (i) { m.E.push_back(Edge(m.E[e])); id = (int)m.E.size() - 1; } const int a = p.front ? p.f : -p.f - 1, c = n.front ? -n.f - 1 : n.f; ed[{a, e, p.rev}] = id; ed[{c, e, n.rev}] = id; if (l.size() == 1) border.insert(e); else if (a == c) self.insert(id); } }
  auto side = [&](int f, bool front) { Face F = m.F[f]; for (auto &l : F.loops) for (auto &h : l) h.e = ed.at({front ? f : -f - 1, h.e, h.rev}); std::vector<std::vector<HE>> todo = F.loops, done; while (!todo.empty()) { const std::vector<HE> l = todo.back(); todo.pop_back(); size_t i = 0; while (i < l.size() && !self.count(l[i].e)) i++; if (i == l.size()) { if (!l.empty()) done.push_back(l); continue; } size_t j = i + 1; while (j < l.size() && l[j].e != l[i].e) j++; if (j == l.size()) bad("an edge inside a face is not used by one outline"); std::vector<HE> x(l.begin() + i + 1, l.begin() + j), y(l.begin() + j + 1, l.end()); y.insert(y.end(), l.begin(), l.begin() + i); todo.push_back(x); todo.push_back(y); } std::reverse(done.begin(), done.end()); F.loops = done; F.tags.push_back(front == (up[f] > 0) ? "above" : "below"); m.F.push_back(F); const int g = (int)m.F.size() - 1; D[g] = front == (up[f] > 0) ? hi : -lo; v.faces.push_back(g); return FaceUse{g, front ? 1 : -1}; };
  Solid s; s.shells.emplace_back(); for (int f : b.faces) { const FaceUse p = side(f, true), q = side(f, false); s.shells[0].push_back(p); s.shells[0].push_back(q); twin[p.f] = q.f; }
  Offset o(m, v, D); o.open = true; o.plan(s.shells[0]); std::map<int, FaceUse> of; for (auto &u : s.shells[0]) if (u.sign > 0) for (auto &l : m.F[u.f].loops) for (auto &h : l) if (border.count(h.e)) of[h.e] = u;
  for (auto &u : s.shells[0]) o.surface(u.f, u.sign);
  for (int e : border) { const int f = of[e].f, g = twin[f]; const Expr a = D[f], c = -D[g]; o.sg[f] = 1; o.sg[g] = -1; const Edge q = m.E[e]; const bool line = o.straight(e) && m.surfs[m.F[f].surf].type != ST::Nurbs, gen = !line && o.general(e, f); int ka, kc;
    if (gen) { const auto r = o.strip(e, f, 1); ka = val(a) == 0 && a.isconst() && q.curve >= 0 ? q.curve : o.moved(r, a); kc = val(c) == 0 && c.isconst() && q.curve >= 0 ? q.curve : o.moved(r, c); } else ka = o.free_curve(e, f, 1), kc = o.free_curve(e, g, -1);
    o.ec[{e, f}] = ka; o.ec[{e, g}] = kc; const auto old = std::make_pair(q.t0, q.t1), unit_ = std::make_pair(0.0, 1.0); o.span2[{e, f}] = ka == q.curve ? old : line || gen ? unit_ : old; o.span2[{e, g}] = kc == q.curve ? old : line || gen ? unit_ : old;
    o.wall[e] = m.add_surf(gen ? o.normal_strip(o.strip(e, f, 1), c, a) : line ? o.normal_plane(e, f, 1, a - c) : o.between_curves(m.curves[kc], m.curves[ka], q.t0, q.t1)); }
  o.run(s); std::vector<int> all; for (auto &u : s.shells[0]) all.push_back(o.nf[u.f]); all.insert(all.end(), o.more.begin(), o.more.end());
  if (whole) for (int f : o.more) if (V3 x; meets_itself(m, f, x)) bad("parts of the sheet are nearer to each other than the thickness and run into each other " + where(x));
  // A sheet can come back to its own end, as a spiral, and run through the wall there. crossed() leaves out faces with a common edge; the wall is made of straight lines along the normals, and each is asked by itself.
  if (whole) for (int e : border) { const int f = of[e].f; if (m.surfs[m.F[f].surf].type == ST::Plane) continue; const Surf<double> &S = m.ev().surf(m.F[f].surf); const double a = val(D[f]), c = -val(D[twin[f]]), eps = 1e-7 * o.L; if (S.type == ST::Cone && S.b == 0 && S.a > 1.01 * std::max(std::fabs(a), std::fabs(c))) continue;      /* radial lines that stay on one side of the axis meet cylinders about it at their ends only */ const Edge q = m.E[e]; const int n = (int)q.pf.size();
    for (int g : {o.nf[f], o.nf[twin[f]]}) { const Facets &T = m.facets(g); const BoxTree &tree = T.grow_tree(); const Surf<double> &G = m.ev().surf(m.F[g].surf); for (int i = 0; i + 1 < 2 * n; i++) { const V3 X = m.epoint(e, i % 2 ? 0.5 * (q.pf[i / 2] + q.pf[i / 2 + 1]) : q.pf[i / 2]); const V2 at = project(S, X); const V3 N = S.normal(at.u, at.v), P = X + N * std::min(a, c), Q = X + N * std::max(a, c); const double l = std::fabs(a - c); BBox b; const double past = 2 * T.dev + eps; b.add(P - N * past); b.add(Q + N * past); b.grow(eps);
        // a triangle counts to a fifth beyond its corners, so to 0.4 of its size beyond its box
        const auto reached = [&](const BBox &z) { for (int c = 0; c < 3; c++) { const double w = 0.4 * (z.hi[c] - z.lo[c]); if (z.lo[c] - w > b.hi[c] || z.hi[c] + w < b.lo[c]) return false; } return true; };
        V3 hit; bool found = false; tree.walk([&](const BBox &z) { return !found && reached(z); }, [&](int k) { const auto &t = T.t[k]; const V3 A = T.x[t[0]], U = T.x[t[1]] - A, V = T.x[t[2]] - A, w = cross(U, V); const double h = dot(w, N), ww = dot(w, w); if (std::fabs(h) < 1e-3 * std::sqrt(ww)) return; double z = dot(w, A - P) / h; const V3 Y = P + N * z - A; const double y = dot(cross(U, Y), w) / ww, x = dot(cross(Y, V), w) / ww; if (x < -0.2 || y < -0.2 || x + y > 1.2 || z < -2 * T.dev - eps || z > l + 2 * T.dev + eps) return;
          V2 uv = T.uv[t[0]] + (T.uv[t[1]] - T.uv[t[0]]) * x + (T.uv[t[2]] - T.uv[t[0]]) * y; V3 R, Su, Sv; for (int turn = 0; turn < 20; turn++) { G.d1(uv.u, uv.v, R, Su, Sv); const V3 d = P + N * z - R, m1 = cross(Su, Sv); const double det = dot(m1, N); if (std::fabs(det) < 1e-9 * norm(m1)) return; const double dz = -dot(m1, d) / det; const V3 r = d + N * dz; const double mm = dot(m1, m1), du = dot(cross(r, Sv), m1) / mm, dv = dot(cross(Su, r), m1) / mm; z += dz; uv.u += du; uv.v += dv; if (std::fabs(dz) + norm(Su * du + Sv * dv) < 1e-12 * o.L) break; }
          R = G.eval<double>(uv.u, uv.v); if (norm(P + N * z - R) < 1e-9 * o.L && z > eps && z < l - eps && m.locate(g, R, uv, eps) >= 0) found = true, hit = R; });
        if (found) bad("the sheet comes back to its own end and runs into it " + where(hit)); } } }
  if (V3 x; whole && crossed(m, all, x)) bad("parts of the sheet are nearer to each other than the thickness and run into each other " + where(x) + "; the gap of a sheet is not that of the metal: flange(gap=.., thickness=..) gives the latter"); return mk_solid(m, all); }
}  // namespace sc
