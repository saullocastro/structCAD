// Defects of a shape, and the topology of sewn faces.
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <array>
#include <set>
#include "build.hpp"
#include "distance.hpp"
#include "settle.hpp"
namespace py = pybind11;
namespace sc {
namespace {
struct Use { int f; bool rev; };                             // rev: the face, seen from outside, has the edge against its direction
std::map<int, std::vector<Use>> uses(const Model &m, const std::vector<FaceUse> &sh) { std::map<int, std::vector<Use>> r; for (auto &u : sh) for (auto &l : m.F[u.f].loops) for (auto &h : l) r[h.e].push_back({u.f, h.rev != (u.sign < 0)}); return r; }
double facet_volume(const Model &m, const std::vector<FaceUse> &sh, double &slack) { double v = 0; slack = 0; V3 O; bool any = false; for (auto &u : sh) { const Facets &q = m.facets(u.f); if (q.x.empty()) { slack = 1e300; return 0; }      /* an outline without an inside: the sign is not known */ if (!any) O = q.x[0], any = true; for (auto &t : q.t) { v += u.sign * dot(q.x[t[0]] - O, cross(q.x[t[1]] - O, q.x[t[2]] - O)) / 6; slack += q.dev * norm(cross(q.x[t[1]] - q.x[t[0]], q.x[t[2]] - q.x[t[0]])); } } return v; }
}  // namespace

// Cavities of a solid that are not inside its outer shell, or are inside another cavity: (solid, shell). Their faces touch nothing, so no search for crossing faces finds them.
std::vector<std::pair<int, int>> lost_cavities(const Model &m, const Body &b) {
  std::vector<std::pair<int, int>> r;
  for (size_t k = 0; k < b.solids.size(); k++) { const auto &sh = b.solids[k].shells; const int n = (int)sh.size(); if (n < 2) continue;
    std::vector<BBox> box(n); BBox all; for (int i = 0; i < n; i++) { for (auto &u : sh[i]) box[i].add(m.fbox(u.f)); all.add(box[i]); } const double tol = m.tol * all.diag();
    const Solid outer{{sh[0]}}; Inside in(m, outer); std::vector<BBox> wide(box.begin() + 1, box.end()); for (auto &w : wide) w.grow(tol); const BoxTree tree(wide);
    for (int i = 1; i < n; i++) { if (sh[i].empty()) continue; const V3 X = m.epoint(m.F[sh[i][0].f].loops[0][0].e, 0.5); bool out = in.classify(X, tol) < 0;
      for (int j0 : tree.hits(box[i])) { const int j = j0 + 1; if (out || j == i || !wide[j0].has(box[i].lo) || !wide[j0].has(box[i].hi)) continue; out = m.classify(Solid{{sh[0], sh[j]}}, X, tol) < 0; }
      if (out) r.push_back({(int)k, i}); } }
  return r; }
// Solids of a body that lie inside another one
static std::vector<int> swallowed(const Model &m, const Body &b) {
  std::vector<int> r; const int n = (int)b.solids.size(); if (n < 2) return r; std::vector<BBox> box(n); BBox all; for (int i = 0; i < n; i++) { for (auto &u : b.solids[i].shells[0]) box[i].add(m.fbox(u.f)); all.add(box[i]); }
  const double tol = m.tol * all.diag(); std::vector<BBox> wide = box; for (auto &w : wide) w.grow(tol); const BoxTree tree(wide); std::vector<std::unique_ptr<Inside>> in(n);
  for (int i = 0; i < n; i++) for (int j : tree.hits(box[i])) { if (j == i || !wide[j].has(box[i].lo) || !wide[j].has(box[i].hi)) continue; if (!in[j]) in[j].reset(new Inside(m, b.solids[j])); if (in[j]->classify(m.epoint(m.F[b.solids[i].shells[0][0].f].loops[0][0].e, 0.5), tol) > 0) { r.push_back(i); break; } }
  return r; }
// Blends, drafts and offsets move the boundary. Where it passes over a whole cavity, the shell of the cavity stays behind outside; where it passes over a whole solid beside it, that solid is now part of
// the other one. Both have nothing left to bound. Solids that were inside of others before stay as they were given.
Body settled(const Model &m, Body b, const Body &before) {
  const auto l = lost_cavities(m, b);
  for (size_t i = l.size(); i-- > 0;) { auto &s = b.solids[l[i].first].shells; const int k = l[i].second; Solid rest; for (int j = 0; j < (int)s.size(); j++) if (j != k) rest.shells.push_back(s[j]); Inside in(m, rest); const double tol = m.tol * m.bbox(b).diag();      // all of it, or the boundary runs through it
    for (auto &u : s[k]) for (auto &w : m.F[u.f].loops) for (auto &h : w) for (double f : {0.0, 0.5}) if (const V3 X = m.epoint(h.e, f); in.classify(X, tol) > 0) throw std::invalid_argument("the change is too large: it runs into the cavity near (" + std::to_string(X.x) + ", " + std::to_string(X.y) + ", " + std::to_string(X.z) + ")");
    s.erase(s.begin() + k); }
  const auto w = swallowed(m, b); if (!w.empty() && swallowed(m, before).empty()) for (size_t i = w.size(); i-- > 0;) b.solids.erase(b.solids.begin() + w[i]);
  return b; }
// Two arcs of one ellipse that follow each other: it does not cross itself, so they meet only in the corners at which both end. False if the ellipses differ by a digit, or if the arcs come close without a corner.
static bool same_circle(const Model &m, const Edge &p, const Edge &q, int corners, double far) {
  if (p.curve < 0 || q.curve < 0) return false; const auto &A = m.ev().curve(p.curve), &B = m.ev().curve(q.curve); if (A.type != CT::Ellipse || B.type != CT::Ellipse) return false;
  if (p.curve != q.curve) { const auto same = [](const V3 &x, const V3 &y) { return x.x == y.x && x.y == y.y && x.z == y.z; }; if (A.a != B.a || A.b != B.b || !same(A.o, B.o) || !same(A.ex, B.ex) || !same(A.ey, B.ey)) return false; }
  const double a0 = std::min(p.t0, p.t1), a1 = std::max(p.t0, p.t1), k = 2 * PI * std::round((0.5 * (a0 + a1) + PI - 0.5 * (q.t0 + q.t1)) / (2 * PI)), b0 = std::min(q.t0, q.t1) + k, b1 = std::max(q.t0, q.t1) + k, r = std::min(std::fabs(A.a), std::fabs(A.b)); int touch = 0;
  for (double gap : {b0 - a1, a0 + 2 * PI - b1}) if (std::fabs(gap) < 1e-9) touch++; else if (!(std::min(gap, PI) * 2 / PI * r > far)) return false;
  return touch == corners; }
// Distance of two segments
static double chords(const V3 &p, const V3 &q, const V3 &u, const V3 &v) {
  const V3 a = q - p, b = v - u, r = p - u; const double A = dot(a, a), B = dot(b, b), C = dot(a, b), D = dot(a, r), E = dot(b, r), W = A * B - C * C; const auto in = [](double x) { return std::min(1.0, std::max(0.0, x)); }; double s = W > 1e-12 * A * B ? in((C * E - B * D) / W) : 0, t = B > 0 ? (C * s + E) / B : 0;
  if (t < 0 || t > 1) { t = in(t); s = A > 0 ? in((C * t - D) / A) : 0; } return norm(r + a * s - b * t); }
// Proof that two edges of an outline come within tol of each other only within `end` of their common corners. Every edge lies within 1.5 sagittas of its polyline, the bound of the search below; no
// curve is evaluated but for a tangent. At a common corner c a direction d with dot(x - c, d) >= S |x - c| on one edge and <= -S |x - c| on the other keeps points at more than `end` >= 10 tol from c
// apart: were two of them within tol, both would be at more than 9 tol from c, and so S 19 tol from each other. Both sets are convex cones: positive weights make the control points enough. All other pieces are kept apart by boxes and by the distance of their chords. False: not known.
// Tips narrower than some 12 degrees, and edges that leave c in one direction and part by their curvature: both edges are halved towards c until their gap is some 30 tol. The pieces up to there
// are kept apart by the same bounds. For what is left the distance has to grow from the corner on, asked at the places where the search below would ask; then it is no contact.
class Clear {
  struct Way { const Edge *e; int id; double dev; const std::vector<V3> *x; V3 tangent[2] = {}; const std::vector<double> *own = nullptr;      // the bound of each piece, if they differ
    int n() const { return (int)x->size() - 1; } double bound(int k) const { return own ? (*own)[k] : dev; } };
  struct Run { int p = 0, q = 0; bool pback = false, qback = false; };      // pieces of both edges in the cones of a corner, from the beginning or from the end
  struct Runs { Run r[4]; int n = 0; const Run *begin() const { return r; } const Run *end() const { return r + n; } };
  const Model &m; const double tol; std::vector<Way> w; int steps = 0;
  static V3 at(const Way &a, bool back, int k) { return (*a.x)[back ? a.x->size() - 1 - k : k]; }
  // unit tangent at an end, into the edge
  const V3 &tangent(Way &a, bool back) const {
    V3 &t = a.tangent[back]; if (dot(t, t) > 0) return t; const Edge &e = *a.e; const V3 y = at(a, back, 1) - at(a, back, 0); if (e.sag == 0) return t = unit(y);
    if (e.curve < 0 && !e.fit) { V3 N[2]; bool ok = true; for (int k = 0; k < 2 && ok; k++) { const int sf = k ? e.s2 : e.s1; const auto &S = m.ev().surf(sf); V2 c; if (S.type == ST::Apex) { ok = false; break; } if (S.type == ST::Nurbs) { const auto it = m.euv.find((long long)sf << 32 | (unsigned)a.id); if (it == m.euv.end() || it->second.size() != e.poly.size()) { ok = false; break; } c = back ? it->second.back() : it->second[0]; } else c = project(S, at(a, back, 0));
        V3 X, u, v; S.d1(c.u, c.v, X, u, v); N[k] = cross(u, v); const double l = norm(N[k]); ok = l > 1e-6 * norm(u) * norm(v) && norm(X - at(a, back, 0)) <= tol; N[k] = N[k] * (1 / l); }
      if (ok) if (const V3 z = cross(N[0], N[1]); norm(z) > 1e-3) return t = unit(z) * (dot(z, y) < 0 ? -1. : 1.); }
    return t = unit(m.etangent(a.id, back ? 1 : 0)) * (back ? -1. : 1.); }
  bool hull(const Way &a, const V3 &c, const V3 &d, double S) const { if (a.e->curve < 0) return false; const auto &C = m.ev().curve(a.e->curve); if (C.type != CT::Nurbs) return false; for (double z : C.w) if (!(z > 0)) return false;
    for (auto &x : C.cp) { const V3 y = x - c; const double l = dot(y, y), z = dot(y, d); if (l > 1e-6 * tol * tol && !(z > 0 && z * z >= S * S * l)) return false; } return true; }
  // dot(x - c, d) - S |x - c| is concave, so its least value on a chord is at an end. In the first piece the curve leaves the chord at most at the angle of a parabola with this sagitta
  int run(Way &a, bool back, const V3 &c, const V3 &d, double S) const {
    const int n = a.n(), step = back ? -1 : 1; const V3 *x = a.x->data() + (back ? n : 0) + step; const double D = a.dev, z = D * (1 + S), S2 = S * S; { const V3 y = *x - c; const double g = dot(y, d) - 4 * z; if (!(g > 0 && g * g > S2 * dot(y, y))) return 0;
      if (D > 0 && a.e->curve < 0 && !a.e->fit) { const V3 &t = tangent(a, back); if (!(dot(t, y) > 0) || !(norm(cross(t, y)) <= 4 * D + 1e-6 * norm(y))) return 0; } }
    int k = 1; for (x += step; k < n; k++, x += step) { const V3 y = *x - c; const double g = dot(y, d) - z; if (!(g > 0 && g * g > S2 * dot(y, y))) break; }
    return k; }
  int all(Way &a, bool back, const V3 &c, const V3 &d, double S, bool one) const { return one && a.n() > 4 && hull(a, c, d, S) ? a.n() : run(a, back, c, d, S); }      // few control points before many pieces
  static BBox around(const Way &a, int i, int j) { BBox b; for (; i <= j; i++) b.add((*a.x)[i]); b.grow(a.dev); return b; }
  bool apart(const Way &p, const Way &q, const Runs &R, int i0, int i1, int j0, int j1) {      // pieces i0 to i1 - 1 against j0 to j1 - 1
    const int n = p.n(), k = q.n(); for (auto &r : R) if ((r.pback ? i0 >= n - r.p : i1 <= r.p) && (r.qback ? j0 >= k - r.q : j1 <= r.q)) return true;
    if (++steps > 400) return false; BBox a = around(p, i0, i1); a.grow(tol); if (!a.hits(around(q, j0, j1))) return true;
    if (i1 - i0 == 1 && j1 - j0 == 1) return chords((*p.x)[i0], (*p.x)[i1], (*q.x)[j0], (*q.x)[j1]) > (p.bound(i0) + q.bound(j0) + tol) * (1 + 1e-9);
    if (i1 - i0 >= j1 - j0) { const int h = (i0 + i1) / 2; return apart(p, q, R, i0, h, j0, j1) && apart(p, q, R, h, i1, j0, j1); } const int h = (j0 + j1) / 2; return apart(p, q, R, i0, i1, j0, h) && apart(p, q, R, i0, i1, h, j1); }
  // All pieces, without the rectangles that lie in the cones: what is left is one or two rectangles if there is one corner, or two corners whose runs overlap on both edges
  bool rest(const Way &p, const Way &q, const Runs &R) {
    const int n = p.n(), k = q.n(); const auto free = [](bool back, int run, int all) { return back ? std::make_pair(0, all - run) : std::make_pair(run, all); }; const auto ask = [&](std::pair<int, int> a, std::pair<int, int> b) { return a.first >= a.second || b.first >= b.second || apart(p, q, R, a.first, a.second, b.first, b.second); };
    if (R.n == 1) { const Run &r = R.r[0]; const auto a = free(r.pback, r.p, n); return ask(a, {0, k}) && ask(r.pback ? std::make_pair(a.second, n) : std::make_pair(0, a.first), free(r.qback, r.q, k)); }
    if (R.n == 2) { const Run &r = R.r[0], &s = R.r[1]; if (r.pback != s.pback && r.qback != s.qback && r.p + s.p >= n && r.q + s.q >= k) return ask(free(r.pback, r.p, n), free(s.qback, s.q, k)) && ask(free(s.pback, s.p, n), free(r.qback, r.q, k)); }
    return apart(p, q, R, 0, n, 0, k); }
  // the first piece of an edge, halved towards the corner
  struct Fine { const Way &a; const bool back; double f, to; std::vector<V3> x; std::vector<double> d; V3 c, X, mid;
    Fine(const Way &a_, bool b) : a(a_), back(b), f(b ? a_.e->pf[a_.n() - 1] : a_.e->pf[1]), to(b ? 1 : 0), x{at(a_, b, 1)}, c(at(a_, b, 0)), X(x[0]) {}
    V3 half(const Model &m, double w) const { return a.e->sag == 0 ? c + (X - c) * w : m.epoint(a.id, to + (f - to) * w); }
    double bound(const V3 &p, const V3 &q, const V3 &mid) const { return a.e->sag == 0 ? 0 : 1.5 * norm(mid - (p + q) * 0.5) + 1e-15 * (norm(p) + norm(q)); }
    void step(const Model &m) { const V3 Y = half(m, 0.5); d.push_back(bound(Y, X, half(m, 0.75))); x.push_back(Y); X = Y; f = to + (f - to) * 0.5; }
    void end(const Model &m) { mid = half(m, 0.5); d.push_back(bound(c, X, mid)); x.push_back(c); }
    Way way(std::vector<V3> &y, std::vector<double> &own) const { const auto &P = a.e->poly; const int n = a.n(); if (back) { y.assign(P.begin(), P.end() - 2); own.assign(n - 1, a.dev); y.insert(y.end(), x.begin(), x.end()); own.insert(own.end(), d.begin(), d.end()); } else { y.assign(x.rbegin(), x.rend()); own.assign(d.rbegin(), d.rend()); y.insert(y.end(), P.begin() + 2, P.end()); own.insert(own.end(), n - 1, a.dev); }
      Way r = a; r.x = &y; r.own = &own; for (double z : own) r.dev = std::max(r.dev, z); return r; } };
  bool tip(Way &p, Way &q, bool x, bool y) {
    Fine P(p, x), Q(q, y); const V3 c = P.c; for (int k = 0;; k++) { const V3 a = P.X - c, b = Q.X - c; const double A = norm(a), B = norm(b), gap = norm(cross(a, b)) / std::max(A, B); if (!(A > 0 && B > 0) || !(dot(a, b) > 0) || (k == 0 && gap < 100 * tol)) return false; if (gap < 30 * tol) break; if (k > 24) return false; if (A >= B) P.step(m); if (B >= A || B > 0.75 * norm(P.X - c)) Q.step(m); }
    // Gap g(s) at the distance s from c, g(0) = 0: with g'(0) < 0 the edges cross again, after a hump of about g'(0)^2 s^2 / (4 g). It has to stay below what the search below calls farther apart
    { const V3 u = unit(P.X - c), b = Q.X - c, h = b - u * dot(b, u); const double g = norm(h), s = std::max(norm(P.X - c), norm(b)); const V3 dt = tangent(q, y) - tangent(p, x), e = h * (1 / g); const double z = dot(dt, e) * s; if (z < 0 && !(z * z < 1e-3 * tol * g)) return false; if (!(norm(dt - e * dot(dt, e) - u * dot(dt, u)) * s <= g)) return false; }
    P.end(m); Q.end(m); const bool swap = p.e->sag == 0 && q.e->sag > 0; const Fine &U0 = swap ? Q : P, &V0 = swap ? P : Q; double last = 0;      // against the straight edge, if there is one
    for (double w : {0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0}) { double f; const V3 Y = w == 1 ? U0.X : w == 0.5 ? U0.mid : U0.half(m, w); const double d = V0.a.e->sag == 0 ? chords(Y, Y, V0.a.e->poly[0], V0.a.e->poly.back()) : m.eproject(V0.a.id, Y, f); if (!(d > last * (1 + 1e-6) + 1e-6 * tol)) return false; last = d; }
    std::vector<V3> px, qx; std::vector<double> po, qo; const Way U = P.way(px, po), V = Q.way(qx, qo); Runs R; R.r[R.n++] = {1, 1, x, y}; steps = 0; return rest(U, V, R); }
 public:
  Clear(const Model &m_, double tol_, const std::vector<int> &edges) : m(m_), tol(tol_) { w.reserve(edges.size()); for (int i : edges) { const Edge &e = m.E[i]; w.push_back(Way{&e, i, 1.5 * e.sag, &e.poly}); } }
  bool operator()(int i, int j) {
    Way &p = w[i], &q = w[j]; const Edge &P = *p.e, &Q = *q.e; const double S = 0.1; const int n = p.n(), k = q.n(); if (P.v0 == P.v1 || Q.v0 == Q.v1) return false; Runs R; int corners = 0; for (bool x : {false, true}) for (bool y : {false, true}) corners += (x ? P.v1 : P.v0) == (y ? Q.v1 : Q.v0);
    for (bool x : {false, true}) for (bool y : {false, true}) { const int v = x ? P.v1 : P.v0; if (v != (y ? Q.v1 : Q.v0)) continue; const V3 c = m.V[v].x, d = unit(at(p, x, 1) - c) - unit(at(q, y, 1) - c); const double l = norm(d); Run r; r.pback = x; r.qback = y;
        if (l > 2 * S) { const V3 u = d * (1 / l); r.p = all(p, x, c, u, S, corners == 1); if (r.p) r.q = all(q, y, c, -u, S, corners == 1); } if (!r.p || !r.q) return corners == 1 && tip(p, q, x, y); if (r.p == n && r.q == k) return true; R.r[R.n++] = r; }
    steps = 0; return rest(p, q, R); }
};
// The other point of a line and a circle, or of two circles, that lie in one plane and meet at the corner v. 1: it is X, on both edges; -2: they do not meet again; -1: not such a pair, or the end of an edge comes near the other one
static int second_crossing(const Model &m, int i, int j, int v, double end, double tol, V3 &X) {
  const Edge *p = &m.E[i], *q = &m.E[j]; if (p->sag == 0) std::swap(p, q), std::swap(i, j); if (p->sag == 0 || p->curve < 0 || (q->sag > 0 && q->curve < 0)) return -1; const V3 V = m.V[v].x; const auto &c = m.ev().curve(p->curve); if (c.type != CT::Ellipse || c.a != c.b) return -1; const V3 z = cross(c.ex, c.ey), r = V - c.o;
  if (q->sag == 0) { const V3 t = unit(m.V[q->v0 == v ? q->v1 : q->v0].x - V); if (std::fabs(dot(t, z)) > 1e-12) return -1; X = V - t * (2 * dot(r, t)); }
  else { const auto &d = m.ev().curve(q->curve); if (d.type != CT::Ellipse || d.a != d.b || norm(cross(z, cross(d.ex, d.ey))) > 1e-12 || std::fabs(dot(d.o - c.o, z)) > 1e-12 * c.a) return -1; const V3 u = d.o - c.o; const double l = norm(u); if (!(l > 1e-6 * c.a)) return -1; const V3 e = u * (1 / l); X = V - (r - e * dot(r, e)) * 2; }
  const double away = norm(X - V); double f, g; if (away <= end) return -1; const bool on = m.eproject(i, X, f) <= tol && m.eproject(j, X, g) <= tol; if (on) { m.eproject(i, (V + X) * 0.5, f); return m.eproject(j, m.epoint(i, f), g) > 1e-3 * tol ? 1 : -2; }      // between the two points they are farthest apart in the middle: less than that is rounding
  for (int k = 0; k < 2; k++) { const Edge &e = k ? *q : *p; if (!(m.eproject(k ? i : j, m.V[e.v0 == v ? e.v1 : e.v0].x, f) > 10 * tol)) return -1; } return -2; }
// Do two edges cross again after their corner v? The way from one to its foot on the other changes its side there. Followed in steps that grow with the distance from the corner; edges that lie on each other but for the rounding do not cross
static bool other_side(const Model &m, int i, int j, int v, double end, double tol, V3 &X) {
  const Edge &p = m.E[i]; const bool back = p.v1 == v; if (p.v0 == p.v1 || !(p.len > end)) return false; auto way = [&](double s, bool &on) { X = m.epoint(i, back ? 1 - s : s); double f; m.eproject(j, X, f); on = f > 1e-12 && f < 1 - 1e-12; return X - m.epoint(j, f); };
  V3 D; double a = 0, most = 0; bool have = false; for (double s = end / p.len;; s = std::min(1.0, 1.4 * s)) { bool on; const V3 d = way(s, on); if (have) most = std::max(most, norm(D)); if (on && have && dot(d, D) < 0 && most > 1e-3 * tol) { const V3 e = unit(D); double lo = a, hi = s; for (int k = 0; k < 60 && hi - lo > 1e-16 * hi; k++) { const double w = 0.5 * (lo + hi); (dot(way(w, on), e) > 0 ? lo : hi) = w; } if (norm(way(0.5 * (lo + hi), on)) <= tol && norm(X - m.V[v].x) > end) return true; }
    have = on; D = d; a = s; if (s >= 1) return false; } }
// Places where the outline of a face meets itself between its corners. old: edges known to be apart from each other.
// proofs: false asks every pair of pieces, for the tests.
static std::vector<Defect> meets(const Model &m, int f, const std::vector<int> &le, double tol, double size, const std::set<int> *old, bool proofs) {
  std::vector<Defect> R; const auto box = [&](int e) { BBox z = m.E[e].box; z.grow(m.E[e].sag * 2 + 1e-3 * tol); return z; }; const int n = (int)le.size(); std::vector<BBox> b; b.reserve(n); for (int e : le) b.push_back(box(e)); std::unique_ptr<BoxTree> t; if (n > 64) t.reset(new BoxTree(b)); const double end = std::max(10 * tol, 1e-6 * size); Clear clear(m, tol, le); std::map<int, std::unique_ptr<Near>> near; auto wire = [&](int e) -> Near & { auto &q = near[e]; if (!q) { Body w; w.edges = {e}; q.reset(new Near(m, w)); } return *q; };
  const auto pair = [&](int i, int j) { if (le[i] == le[j] || (old && old->count(le[i]) && old->count(le[j]))) return; const Edge &p = m.E[le[i]], &q = m.E[le[j]]; std::array<int, 4> cv; int nc = 0; for (int u : {p.v0, p.v1}) for (int v : {q.v0, q.v1}) if (u == v) cv[nc++] = u; if ((p.sag == 0 && q.sag == 0 && nc == 1) || (proofs && (same_circle(m, p, q, nc, 100 * end) || clear(i, j)))) return; std::vector<V3> c; for (int k = 0; k < nc; k++) c.push_back(m.V[cv[k]].x); Near &A = wire(le[i]), &B = wire(le[j]);
      if (c.empty()) { Search s = distance(A, B, tol, false);
        // An edge shorter than the tolerance between the two: they are as near to each other as it is long. Where they cross, the distance is 0.
        if (!s.all.empty()) { double l = 0; for (int e : le) { const Edge &k = m.E[e]; auto joins = [&](int u, int v) { return (u == p.v0 || u == p.v1) && (v == q.v0 || v == q.v1); }; if (k.len <= 2 * tol && (joins(k.v0, k.v1) || joins(k.v1, k.v0))) l = l > 0 ? std::min(l, k.len) : k.len; } if (l > 0) s = distance(A, B, 0.1 * l, false); }
        if (!s.all.empty()) R.push_back({"outline crosses itself", {f}, {le[i], le[j]}, {}, s.all[0].d, s.all[0].a.x}); return; }
      if (V3 X; const int k = nc == 1 ? second_crossing(m, le[i], le[j], cv[0], end, tol, X) : -1) { if (k > 0) R.push_back({"outline crosses itself", {f}, {le[i], le[j]}, {}, 0, X}); if (k > 0 || k == -2) return; }
      bool hit = false; for (int x = 0; x < (int)A.c.size() && !hit; x++) for (int y = 0; y < (int)B.c.size() && !hit; y++) { if (A.c[x].kid >= 0 || B.c[y].kid >= 0) continue; BBox u = A.box(x), w = B.box(y); if (!u.hits(w)) continue; double third[3] = {0.5, 0.5, 0}; const Pair r = local(A, B, A.foot(x, third), B.foot(y, third)); if (r.d > tol) continue; double away = 1e300; for (auto &z : c) away = std::min(away, norm(r.a.x - z)); if (away <= end) continue;
        // Edges that leave their common corner at a small angle are close for a while: they meet again only if they were farther apart on the way from the corner to here
        bool again = false; double w0, w1; m.eproject(le[i], r.a.x, w1); for (int k = 0; k < 2; k++) if (const int v = k ? p.v1 : p.v0; (v == q.v0 || v == q.v1) && norm(m.V[v].x - r.a.x) <= away * (1 + 1e-9)) for (int n = 1; n < 8; n++) again = again || m.eproject(le[j], m.epoint(le[i], k + (w1 - k) * n / 8), w0) > r.d * (1 + 1e-6) + 1e-3 * tol;
        if (again) { hit = true; R.push_back({"outline crosses itself", {f}, {le[i], le[j]}, {}, r.d, r.a.x}); } }
      // the search can run into the corner from everywhere near a crossing beside it: there the way between the edges changes its side
      if (V3 X; !hit && nc == 1 && other_side(m, le[i], le[j], cv[0], end, tol, X)) R.push_back({"outline crosses itself", {f}, {le[i], le[j]}, {}, 0, X}); };
  for (int i = 0; i < n; i++) if (t) { for (int j : t->hits(b[i])) if (j > i) pair(i, j); } else for (int j = i + 1; j < n; j++) if (b[i].hits(b[j])) pair(i, j);
  return R; }
std::vector<Defect> outline_meets(const Model &m, int f, double tol, double size, const std::set<int> *old) {
  std::vector<int> le; size_t n = 0; for (auto &l : m.F[f].loops) n += l.size(); le.reserve(n); for (auto &l : m.F[f].loops) for (auto &h : l) le.push_back(h.e); return meets(m, f, le, tol, size, old, true); }

// Two solids of a shape may touch, as parts that stand on each other do. They run into each other only where a point is inside of both.
struct Contacts { const Model &m; const Body &b; double L; std::map<int, std::vector<int>> of; std::map<int, std::unique_ptr<Inside>> in;
  Contacts(const Model &m, const Body &b, double eps) : m(m), b(b), L(eps * 1e9) { if (b.solids.size() > 1) for (int i = 0; i < (int)b.solids.size(); i++) for (auto &sh : b.solids[i].shells) for (auto &u : sh) { auto &q = of[u.f]; if (q.empty() || q.back() != i) q.push_back(i); } }
  // outer normals of the faces of a solid at a point
  std::vector<V3> normals(int i, const V3 &X, double tol) { std::vector<V3> r; for (auto &sh : b.solids[i].shells) for (auto &u : sh) { BBox q = m.fbox(u.f); q.grow(tol); if (!q.has(X)) continue; const auto &S = m.ev().surf(m.F[u.f].surf); V2 c; if (!(std::fabs(sdist(S, X, &c)) <= tol) || m.locate(u.f, X, c, tol) < 0) continue; const V3 n = S.normal(c.u, c.v) * (double)u.sign; if (dot(n, n) > 0.5) r.push_back(n); } return r; }
  bool only(int f, int g, const V3 &X, double tol) { const auto p = of.find(f), q = of.find(g); if (p == of.end() || q == of.end()) return false;
    for (int i : p->second) for (int j : q->second) { if (i == j) return false; auto n = normals(i, X, tol); const auto k = normals(j, X, tol); if (n.empty() || k.empty()) return false; n.insert(n.end(), k.begin(), k.end());
      for (int s : {i, j}) if (!in[s]) in[s].reset(new Inside(m, b.solids[s])); const auto both = [&](V3 d) { const double l = norm(d); if (!(l > 1e-7)) return false; d = d * (1 / l); for (double h : {1e-3, 1e-4, 1e-5, 1e-6, 1e-7}) { const V3 Y = X + d * (h * L); if (in[i]->classify(Y, tol) > 0 && in[j]->classify(Y, tol) > 0) return true; } return false; };
      // a direction into the material of all these faces, by turning away from the worst of them; at re-entrant corners two faces are enough
      V3 d; for (auto &x : n) d += -x; if (both(d)) return false; for (int it = 0; it < 60; it++) { size_t w = 0; for (size_t z = 1; z < n.size(); z++) if (dot(n[z], d) > dot(n[w], d)) w = z; if (dot(n[w], d) < -1e-3 * norm(d)) break; d += -n[w]; } if (both(d)) return false;
      for (size_t x = 0; x < n.size() - k.size(); x++) for (auto &y : k) if (both(-(n[x] + y))) return false; }
    return true; } };

// Two faces of sheets with one tangent plane at X, where the first one stays on one side of the other: they touch there, along a line or in a point, and do not cross
static bool touch(const Model &m, int f, int g, const V3 &X, double eps, bool &point) {      // point: only in X, not along a line
  const auto &S = m.ev().surf(m.F[f].surf), &T = m.ev().surf(m.F[g].surf); const V2 a = project(S, X), b = project(T, X); const V3 n = S.normal(a.u, a.v), k = T.normal(b.u, b.v); if (!(norm(cross(n, k)) < 1e-4)) return false;
  const V3 x = unit(std::fabs(n.x) < 0.6 ? cross(n, V3(1, 0, 0)) : cross(n, V3(0, 1, 0))), y = cross(n, x); const double L = eps * 1e9; bool up = false, down = false; point = true;
  for (double r : {1e-3, 1e-2}) for (int i = 0; i < 24; i++) { const V2 c = project(S, X + (x * std::cos(PI * i / 12) + y * std::sin(PI * i / 12)) * (r * L)); const V3 P = S.eval<double>(c.u, c.v), Q = [&] { const V2 q = project(T, P); return T.eval<double>(q.u, q.v); }(); const double d = dot(P - Q, k); up = up || d > 10 * eps; down = down || d < -10 * eps; if (r > 5e-3 && std::fabs(d) <= 10 * eps) point = false; }
  return up != down; }

std::vector<Defect> defects(const Model &m, const Body &b, double tol, const std::set<int> *kept) {
  std::vector<Defect> R; std::vector<int> fs, es, vs; collect(m, b, fs, es, vs); auto mid = [&](int e) { return m.epoint(e, 0.5); }; std::set<int> bad;      // faces that cannot be triangulated
  auto held = [&](int f) { return kept && kept->count(f) > 0; }; for (int f : fs) if (!held(f)) try { m.facets(f); } catch (const std::runtime_error &) { bad.insert(f); }
  double size = 0; { BBox q; for (int e : es) q.add(m.E[e].box); for (int v : vs) q.add(m.V[v].x); size = q.diag(); }
  // shells: every edge joins two faces that use it in opposite directions
  auto turned = [&](const std::map<int, std::vector<Use>> &at) { for (auto &q : at) if (q.second.size() == 2 && q.second[0].f != q.second[1].f && q.second[0].rev == q.second[1].rev) R.push_back({"orientation", {q.second[0].f, q.second[1].f}, {q.first}, {}, 0, mid(q.first)}); };
  for (auto &s : b.solids) for (size_t i = 0; i < s.shells.size(); i++) { const auto &sh = s.shells[i]; const auto at = uses(m, sh); bool closed = true;
      for (auto &q : at) if (q.second.size() != 2) { closed = false; std::vector<int> f; for (auto &u : q.second) f.push_back(u.f); R.push_back({q.second.size() == 1 ? "open shell" : "crowded edge", f, {q.first}, {}, (double)q.second.size(), mid(q.first)}); }
      const size_t n = R.size(); turned(at); if (!closed || R.size() > n || std::any_of(sh.begin(), sh.end(), [&](const FaceUse &u) { return held(u.f) || bad.count(u.f) > 0; })) continue; /* a face that was kept tells the side */ double slack; const double v = facet_volume(m, sh, slack); if (std::fabs(v) > slack && (v > 0) != (i == 0)) { std::vector<int> f; for (auto &u : sh) f.push_back(u.f); R.push_back({"inside out", f, {}, {}, v, m.V[m.E[m.F[f[0]].loops[0][0].e].v0].x}); } }
  if (R.empty() && bad.empty()) for (auto &q : lost_cavities(m, b)) { const auto &sh = b.solids[q.first].shells[q.second]; std::vector<int> f; for (auto &u : sh) f.push_back(u.f); double slack; R.push_back({"lost cavity", f, {}, {}, std::fabs(facet_volume(m, sh, slack)), mid(m.F[f[0]].loops[0][0].e)}); }
  std::vector<FaceUse> sheet; for (int f : b.faces) sheet.push_back({f, 1}); const auto at = uses(m, sheet); turned(at);
  { std::vector<int> fr; std::vector<BBox> bx; for (auto &q : at) if (q.second.size() == 1) { fr.push_back(q.first); BBox z = m.E[q.first].box; z.grow(m.E[q.first].sag + tol); bx.push_back(z); } const BoxTree t(bx);      // free edges of sheets that lie on each other without being joined
    for (size_t i = 0; i < fr.size(); i++) for (int j : t.hits(bx[i])) { if (j == (int)i || m.E[fr[i]].len < tol) continue; double d = 0, f, lo = 1, hi = 0; for (int k = 0; k <= 8; k++) { d = std::max(d, m.eproject(fr[j], m.epoint(fr[i], 0.05 + 0.9 * k / 8), f)); lo = std::min(lo, f); hi = std::max(hi, f); } if (d > tol || (hi - lo) * m.E[fr[j]].len < 0.5 * m.E[fr[i]].len) continue; double back = 0; for (double k : {0.1, 0.5, 0.9}) back = std::max(back, m.eproject(fr[i], m.epoint(fr[j], k), f)); if (back <= tol && j < (int)i) continue;      // both ways: once
        R.push_back({"unsewn edge", {at.at(fr[i])[0].f, at.at(fr[j])[0].f}, {fr[i], fr[j]}, {}, d, mid(fr[i])}); } }
  // edges and vertices
  for (int e : es) { const Edge &q = m.E[e]; if (q.len < tol) R.push_back({"tiny edge", {}, {e}, {}, q.len, mid(e)}); if (q.curve >= 0) for (int k = 0; k < 2; k++) { const V3 x = m.V[k ? q.v1 : q.v0].x; const double d = norm(m.ev().curve(q.curve).eval<double>(k ? q.t1 : q.t0) - x); if (d > tol) R.push_back({"vertex off its edge", {}, {e}, {k ? q.v1 : q.v0}, d, x}); } }
  for (int f : fs) { if (held(f)) continue; const Surf<double> &S = m.ev().surf(m.F[f].surf); double P = 0; BBox ext;
    for (auto &l : m.F[f].loops) for (size_t i = 0; i < l.size(); i++) { const Edge &e = m.E[l[i].e]; P += e.len; ext.add(e.box); const HE &n = l[(i + 1) % l.size()]; const int u = l[i].rev ? e.v0 : e.v1, w = n.rev ? m.E[n.e].v1 : m.E[n.e].v0; if (u != w) R.push_back({"open outline", {f}, {l[i].e, n.e}, {u, w}, norm(m.V[u].x - m.V[w].x), m.V[u].x});
        double worst = 0; V3 x; V2 g; const V2 mid0 = project(S, mid(l[i].e)); g = mid0; for (int k = 0; k <= 12; k++) { const V3 y = m.epoint(l[i].e, k / 12.0); g = project(S, y, S.type == ST::Nurbs && k ? &g : &mid0); const double d = norm(y - S.eval<double>(g.u, g.v)); if (d > worst) worst = d, x = y; } if (worst > tol) R.push_back({"edge off its face", {f}, {l[i].e}, {}, worst, x}); }
    const V3 x = mid(m.F[f].loops[0][0].e); if (bad.count(f)) R.push_back({"no triangulation", {f}, {}, {}, 0, x}); else { double A = 0; const Facets &q = m.facets(f); for (auto &t : q.t) A += 0.5 * norm(cross(q.x[t[1]] - q.x[t[0]], q.x[t[2]] - q.x[t[0]])); if (ext.diag() < 2 * tol) R.push_back({"tiny face", {f}, {}, {}, ext.diag(), x}); else if (2 * A < tol * P) R.push_back({"sliver face", {f}, {}, {}, 2 * A / P, x}); }
    if (!bad.count(f) && !m.nested(f)) R.push_back({"loose outline", {f}, {}, {}, 0, x});
    for (auto &q : outline_meets(m, f, tol, size)) R.push_back(q); }
  // faces that run through each other
  Body ok; for (int f : fs) if (!bad.count(f)) ok.faces.push_back(f); if (!ok.faces.empty()) { Near N(m, ok, true); N.covers(); const double eps = 1e-9 * N.scale; std::unique_ptr<Contacts> C;
    for (auto &q : crossings(N, eps, -1, kept)) { if (!C) C.reset(new Contacts(m, b, eps)); if (!C->only(q.p.a.id, q.p.b.id, q.p.a.x, eps + q.p.d)) { bool point = false; const bool only = b.solids.empty() && touch(m, q.p.a.id, q.p.b.id, q.p.a.x, eps, point); if (only && point && std::any_of(vs.begin(), vs.end(), [&](int v) { const V3 &X = m.V[v].x; return norm(X - q.p.a.x) <= 1e-3 * size && std::fabs(sdist(m.ev().surf(m.F[q.p.a.id].surf), X)) <= tol && std::fabs(sdist(m.ev().surf(m.F[q.p.b.id].surf), X)) <= tol; })) continue;      // a vertex there, as fragment() makes it, belongs to both, also in a mesh
      R.push_back({only ? "faces touch" : "faces cross", {q.p.a.id, q.p.b.id}, {}, {}, q.p.d, q.p.a.x}); } } }
  return R; }

namespace {
struct Part { int e; double f0, f1; int v0, v1; };           // of an old edge, between two vertices
// The faces with new outlines: loops of parts, with true for a part followed in its direction. Everything keeps its expressions.
// An edge that misses one of its two faces, now or for other parameter values, is replaced by the intersection of the faces if they cross at an angle,
// and a vertex by the common point of the surfaces around it: the result is closed exactly and follows both faces.
std::vector<int> resew(Model &m, const std::vector<int> &faces, std::vector<Part> parts, const std::vector<std::vector<std::vector<std::pair<int, bool>>>> &loops, double tol) {
  const int n = (int)parts.size(); double size = 0; { BBox q; for (auto &p : parts) q.add(m.E[p.e].box); size = q.diag(); } const double off = 1e-9 * size;
  std::vector<std::unique_ptr<Eval<double>>> ev; { unsigned r = 12345; for (int k = 0; k < 2; k++) { auto q = m.pvals(); for (auto &x : q) { r = r * 1103515245u + 12345u; x += (std::fabs(x) + 1e-2 * size) * 1e-4 * (0.3 + ((r >> 16) & 1023) / 1024.0); } ev.emplace_back(new Eval<double>(m, q, nullptr)); } }
  auto misses = [&](int sf, const V3 &x, const V3 &y, const V3 &z) { double d = std::fabs(sdist(m.ev().surf(sf), x)); d = std::max(d, std::fabs(sdist(ev[0]->surf(sf), y))); return std::max(d, std::fabs(sdist(ev[1]->surf(sf), z))); };
  std::vector<std::vector<int>> side(n); std::map<int, std::set<int>> around; for (size_t i = 0; i < faces.size(); i++) for (auto &l : loops[i]) for (auto &h : l) { const int sf = m.F[faces[i]].surf; side[h.first].push_back(sf); around[parts[h.first].v0].insert(sf); around[parts[h.first].v1].insert(sf); }
  std::vector<char> meet(n, 0); std::vector<double> miss(n, 0); std::map<int, std::vector<int>> at;
  for (int i = 0; i < n; i++) { const Part &p = parts[i]; at[p.v0].push_back(i); at[p.v1].push_back(i); for (int sf : side[i]) for (double t : {0.07, 0.5, 0.88}) { const double f = p.f0 + (p.f1 - p.f0) * t; const V3 x = m.epoint(p.e, f); miss[i] = std::max(miss[i], misses(sf, x, ev[0]->edge(p.e, f), ev[1]->edge(p.e, f))); }
    if (miss[i] <= off || side[i].size() != 2 || side[i][0] == side[i][1]) continue; double sn = 1; for (double t : {0.0, 0.25, 0.5, 0.75, 1.0}) { const V3 x = m.epoint(p.e, p.f0 + (p.f1 - p.f0) * t); const auto &A = m.ev().surf(side[i][0]), &B = m.ev().surf(side[i][1]); const V2 a = project(A, x), b = project(B, x); sn = std::min(sn, norm(cross(A.normal(a.u, a.v), B.normal(b.u, b.v)))); } meet[i] = sn > 0.05; }
  auto settle = [&](const V3 &x, const std::set<int> &sf, const std::vector<int> &cv, int &rank) { return sc::settle(m, x, sf, cv, size, rank); };
  std::map<int, int> nv; for (auto &q : at) { const int v = q.first; bool need = false; std::vector<int> cv; for (int i : q.second) { need |= meet[i] != 0; if (!meet[i] && m.E[parts[i].e].curve >= 0) cv.push_back(m.E[parts[i].e].curve); } for (int sf : around[v]) need |= misses(sf, m.V[v].x, ev[0]->vertex(v), ev[1]->vertex(v)) > off; nv[v] = v; if (!need) continue;
    int rank = 0; std::vector<int> none; V3 x = settle(m.V[v].x, around[v], none, rank); if (rank < 3) x = settle(m.V[v].x, around[v], cv, rank); else cv.clear(); if (rank < 3 || norm(x - m.V[v].x) > 20 * tol) { for (int i : q.second) meet[i] = 0; continue; } Vertex w; w.x = x; w.surfs.assign(around[v].begin(), around[v].end()); w.curves = cv; m.V.push_back(w); nv[v] = (int)m.V.size() - 1; }
  std::vector<int> ed; for (int i = 0; i < n; i++) { const Part &p = parts[i]; const Edge q = m.E[p.e]; const int v0 = nv[p.v0], v1 = nv[p.v1]; if (!meet[i] && p.f0 == 0 && p.f1 == 1 && v0 == q.v0 && v1 == q.v1 && miss[i] <= off) { ed.push_back(p.e); continue; } int e;
    std::vector<double> f; for (double z : q.pf) if (z > p.f0 + 1e-9 && z < p.f1 - 1e-9) f.push_back(z); if (f.size() < 3) { f.clear(); for (int k = 1; k < 4; k++) f.push_back(p.f0 + (p.f1 - p.f0) * k / 4); }
    if (meet[i] || q.curve < 0) { const std::set<int> two = meet[i] ? std::set<int>{side[i][0], side[i][1]} : std::set<int>{q.s1, q.s2}; std::vector<V3> x{m.V[v0].x}; int rank; for (double z : f) x.push_back(settle(m.epoint(p.e, z), two, {}, rank)); x.push_back(m.V[v1].x); e = m.add_isect(*two.begin(), *two.rbegin(), v0, v1, x); }
    else { double t0 = q.t0 + (q.t1 - q.t0) * p.f0, t1 = q.t0 + (q.t1 - q.t0) * p.f1; const auto &C = m.ev().curve(q.curve); if (v0 != q.v0 || p.f0 != 0) t0 = project(C, m.V[v0].x, &t0); if (v1 != q.v1 || p.f1 != 1) t1 = project(C, m.V[v1].x, &t1); e = m.add_edge(q.curve, v0, v1, t0, t1); double now = 0; for (int sf : side[i]) for (double z : {0.0, 0.07, 0.5, 0.88, 1.0}) now = std::max(now, std::fabs(sdist(m.ev().surf(sf), m.epoint(e, z)))); if (now > off) m.E[e].sag = std::max(m.E[e].sag, now); }      // the polygon of the edge is at least as far from the face as the edge itself
    m.E[e].tags = q.tags; ed.push_back(e); }
  std::vector<int> R; for (size_t i = 0; i < faces.size(); i++) { const Face q = m.F[faces[i]]; std::vector<std::vector<HE>> L; for (auto &l : loops[i]) { std::vector<HE> r; for (auto &h : l) r.push_back({ed[h.first], !h.second}); if (!r.empty()) L.push_back(r); }
    bool same = L.size() == q.loops.size(); for (size_t k = 0; same && k < L.size(); k++) { same = L[k].size() == q.loops[k].size(); for (size_t j = 0; same && j < L[k].size(); j++) same = L[k][j].e == q.loops[k][j].e && L[k][j].rev == q.loops[k][j].rev; }
    R.push_back(L.empty() ? -1 : same ? faces[i] : m.add_face(q.surf, L, q.tags)); }
  return R; }
}  // namespace
void bind_reshape(py::module_ &mod);
void bind_heal(py::module_ &mod) {
  bind_reshape(mod);
  // Where the walls of a hole about o + z n end beside each other: edges along the axis that bound one of its cylinders (radii R) and are no seam, as (number of the radius, z, angle); and if its
  // widest circle, of the radius `rim` at z = 0, is not whole, the arcs that are left, as (-1, first, middle and last angle).
  mod.def("hole_borders", [](const Model &m, const Body &b, std::array<double, 3> o_, std::array<double, 3> n_, std::array<double, 3> x_, std::array<double, 3> y_, const std::vector<double> &R, double rim) {
    auto v3 = [](const std::array<double, 3> &q) { return V3(q[0], q[1], q[2]); }; const V3 o = v3(o_), n = v3(n_), x = v3(x_), y = v3(y_); std::map<int, std::pair<int, int>> use; std::set<int> arcs; double whole = 0, top = 0; for (double r : R) top = std::max(top, r); const double far = std::max(top, rim), eps = 1e-9 * (far + norm(o));
    auto angle = [&](int e, double t) { const V3 d = m.epoint(e, t) - o; return std::atan2(dot(d, y), dot(d, x)); };
    for (auto &s : b.solids) for (auto &h : s.shells) for (auto &q : h) { const auto &S = m.ev().surf(m.F[q.f].surf); if (S.type != ST::Cone || norm(cross(S.ez, n)) > 1e-9 || norm(cross(S.o - o, n)) > eps) continue; int k = -1; for (size_t i = 0; i < R.size(); i++) if (S.b == 0 && std::fabs(S.a - R[i]) <= eps) k = (int)i;
      if (k < 0 && (S.b == 0 || !(rim > 0))) continue; for (auto &l : m.F[q.f].loops) for (auto &e : l) { if (k >= 0) { auto &u = use.emplace(e.e, std::make_pair(k, 0)).first->second; u.second++; continue; }
          bool on = true; for (double t : {0., 0.5, 1.}) { const V3 d = m.epoint(e.e, t) - o; const double z = dot(d, n); on = on && std::fabs(z) <= eps && std::fabs(norm(d) - rim) <= eps; } if (on && arcs.insert(e.e).second) whole += 2 * std::fabs(std::remainder(angle(e.e, 0.5) - angle(e.e, 0), 2 * PI)); } }
    py::list r; for (auto &q : use) if (q.second.second == 1 && std::fabs(dot(unit(m.etangent(q.first, 0.5)), n)) > 0.9) r.append(py::make_tuple(q.second.first, dot(m.epoint(q.first, 0.5) - o, n), angle(q.first, 0.5)));
    if (!arcs.empty() && whole < 2 * PI - 1e-9) for (int e : arcs) r.append(py::make_tuple(-1, angle(e, 0), angle(e, 0.5), angle(e, 1)));
    return r; });
  mod.def("defects", [](const Model &m, const Body &b, double tol, const std::set<int> &kept) { py::list r; for (auto &d : defects(m, b, tol, kept.empty() ? nullptr : &kept)) r.append(py::make_tuple(d.kind, d.f, d.e, d.v, d.value, py::make_tuple(d.at.x, d.at.y, d.at.z))); return r; }, py::arg("model"), py::arg("b"), py::arg("tol"), py::arg("kept") = std::set<int>());
  // pairs of faces of open sheets with their normals on different sides, joined by an edge that no shape before had with this fault: (face, face, a place on the edge)
  mod.def("turned_sheets", [](const Model &m, const Body &b, const std::vector<Body> &before) {
    auto turned = [&](const Body &q) { std::vector<FaceUse> sh; for (int f : q.faces) sh.push_back({f, 1}); std::vector<std::array<int, 3>> r; for (auto &u : uses(m, sh)) if (u.second.size() == 2 && u.second[0].f != u.second[1].f && u.second[0].rev == u.second[1].rev) r.push_back({u.second[0].f, u.second[1].f, u.first}); return r; };
    std::vector<std::tuple<int, int, std::array<double, 3>>> R; const auto now = turned(b); if (now.empty()) return R; std::vector<int> old; for (auto &q : before) for (auto &t : turned(q)) old.push_back(t[2]);
    for (auto &t : now) { const V3 X = m.epoint(t[2], 0.5); if (std::any_of(old.begin(), old.end(), [&](int e) { double r2, w; m.E[e].nearest(X, r2, w); return e == t[2] || std::sqrt(r2) <= 2 * m.E[e].sag + 1e-7 * m.E[e].len; })) continue; R.push_back({t[0], t[1], {X.x, X.y, X.z}}); }
    return R; });
  mod.def("resew", [](Model &m, const std::vector<int> &f, const std::vector<std::tuple<int, double, double, int, int>> &p, const std::vector<std::vector<std::vector<std::pair<int, bool>>>> &l, double tol) { std::vector<Part> q; for (auto &z : p) q.push_back({std::get<0>(z), std::get<1>(z), std::get<2>(z), std::get<3>(z), std::get<4>(z)}); return resew(m, f, q, l, tol); });
  mod.def("edges_meet", [](const Model &m, const std::vector<int> &e, double tol, double size, bool proofs) { std::vector<std::pair<int, int>> r; for (auto &d : meets(m, -1, e, tol, size, nullptr, proofs)) r.push_back({d.e[0], d.e[1]}); return r; }, "Pairs of these edges that meet away from their common corners, as check() finds them in an outline; proofs=False compares all pieces");
  mod.def("shell_volume", [](const Model &m, const std::vector<std::pair<int, int>> &s) { std::vector<FaceUse> q; for (auto &u : s) q.push_back({u.first, u.second}); double slack; const double v = facet_volume(m, q, slack); return std::fabs(v) > slack ? v : 0; }, "Volume in the shell from its facets, 0 if they are too coarse to know the sign.");
  mod.def("edge_points", [](const Model &m, int e, const std::vector<double> &f) { py::array_t<double> a({(py::ssize_t)f.size(), (py::ssize_t)3}); double *d = a.mutable_data(); for (double x : f) { const V3 y = m.epoint(e, x); *d++ = y.x; *d++ = y.y; *d++ = y.z; } return a; });
  mod.def("body", [](const std::vector<std::vector<std::vector<std::pair<int, int>>>> &s, const std::vector<int> &f, const std::vector<int> &e, const std::vector<int> &v) { Body b; for (auto &q : s) { Solid z; for (auto &sh : q) { z.shells.emplace_back(); for (auto &u : sh) z.shells.back().push_back({u.first, u.second}); } b.solids.push_back(z); } b.faces = f; b.edges = e; b.verts = v; return b; });
}
}  // namespace sc
