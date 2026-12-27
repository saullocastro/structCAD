// Proofs that two surfaces are apart, by blocks of their charts. A block of a spline lies in the hull of its control points, cut out of the Bezier patches, and its normals in a cone that the control
// vectors of both derivatives give; so an offset surface has bounds as good as the spline itself, and a block of the size h is flat to h^2 / 8R. Two sides of a sheet of the thickness t need blocks of
// about sqrt(8 R t) where they are searched for by planes, while triangles would have to be as exact as t everywhere.
#include <algorithm>
#include "blocks.hpp"
namespace sc {
namespace {
struct Net { std::vector<V3> x, u, v; double ru = 0, rv = 0, wu = 1, wv = 1; bool fine = true; };      // points; derivatives, each times a positive number and exact to ru, rv; wu, wv: how much this number changes in the block
struct Block {
  Rect r; std::vector<V3> x; V3 mid, n, e[3]; double c = -1, s = 0, off = 0, lo[3], hi[3], bend[2] = {0, 0}, len[2] = {0, 0}, turn = 1e300; V3 way[2]; double from[2], to[2]; BBox box; int kid[2] = {-1, -1}; bool cone = false; signed char out = -1;      // cone: all normals within the angle with cosine c and sine s of n; turn: change of the derivatives, relative
  // How much a cut across a direction of the chart promises: less bend, or a half that lies beside the other block
  double cut(int i, const Block &o) const { if (!(len[i] > 0)) return 0; double a, b; o.slab(way[i], a, b); const double both = std::min(b, to[i]) - std::max(a, from[i]); return 4 * bend[i] + len[i] * (0.005 + 0.5 * (1 - std::min(1.0, std::max(0.0, both / (to[i] - from[i]))))); }
  void slab(const V3 &d, double &a, double &b) const {      // for a unit vector d
    a = 1e300; b = -1e300; for (auto &p : x) { const double h = dot(p, d); a = std::min(a, h); b = std::max(b, h); } if (off == 0) return;
    double p = -1, q = 1; if (cone) { const double k = std::min(1.0, std::max(-1.0, dot(n, d))), l = std::sqrt(1 - k * k); q = k >= c ? 1 : k * c + l * s; p = -k >= c ? -1 : k * c - l * s; } a += std::min(off * p, off * q); b += std::max(off * p, off * q); } };
// All directions lie within an angle of their mean: its sine, or more than 1
double spread(const std::vector<V3> &d, double slack, V3 &mean) {
  double big = 0; for (auto &q : d) big = std::max(big, norm(q)); if (!(big > 0)) return 2; const double least = 1e-12 * big; mean = V3(); for (auto &q : d) if (const double l = norm(q); l > least) mean += q * (1 / l); if (!(norm(mean) > 0)) return 2; mean = unit(mean);
  double sine = 0, low = 1e300; for (auto &q : d) { const double l = norm(q); if (l <= least && slack == 0) continue; if (!(l > slack) || !(dot(q, mean) > 0)) return 2; low = std::min(low, l); sine = std::max(sine, norm(cross(q, mean)) / l); }
  if (!(sine < 0.99)) return 2; if (slack == 0) return sine; low *= std::sqrt(1 - sine * sine); const double a = std::asin(sine) + (slack < low ? std::asin(slack / low) : 9); return a < 1.4 ? std::sin(a) : 2; }      // a control vector of the length zero, as at a pole, has no part in the direction
struct Chart {
  const Surf<double> &S; const bool nurbs; bool can = true; const std::function<bool(const Rect &)> *out = nullptr; std::vector<Block> b; std::vector<double> T; Net N;
  Chart(const Surf<double> &s, const Rect &r) : S(s), nurbs(s.type == ST::Nurbs) {
    if (nurbs) { for (double w : S.w) can = can && w > 0; can = can && S.pu < 10 && S.pv < 10; if (can) S.nurbs<double>(r.lo.u, r.lo.v); } else can = S.type == ST::Plane || S.type == ST::Cone;
    if (can) { b.reserve(256); b.push_back(make(r)); } }
  // Bezier points from the part f0 to f1 of n rows of p + 1 homogeneous points, `step` apart
  static void cut(double *P, int p, int step, int n, int next, double f0, double f1) {
    for (int k = 0; k < n; k++, P += next) { const auto mix = [&](int i, int j, double t, int to) { for (int c = 0; c < 4; c++) P[to * step + c] = (1 - t) * P[i * step + c] + t * P[j * step + c]; };
      if (f1 < 1) for (int r = 1; r <= p; r++) for (int i = p; i >= r; i--) mix(i - 1, i, f1, i);      // to the left of f1
      if (f0 > 0) { const double t = f0 / f1; for (int r = 1; r <= p; r++) for (int i = 0; i <= p - r; i++) mix(i, i + 1, t, i); } } }
  void gather(const Rect &r, Net &N) {
    Patches &B = *S.bez; const int p = S.pu, q = S.pv, m = q + 1; double w0 = 1e300, w1 = 0;
    for (size_t i = 0; i < B.U.a.size(); i++) { const double a = B.U.a[i], c = B.U.b[i], a0 = std::max(a, r.lo.u), a1 = std::min(c, r.hi.u); if (!(a1 > a0)) continue;
      for (size_t j = 0; j < B.V.a.size(); j++) { const double d = B.V.a[j], e = B.V.b[j], d0 = std::max(d, r.lo.v), d1 = std::min(e, r.hi.v); if (!(d1 > d0)) continue; if (B.net[i * B.V.a.size() + j].empty()) S.nurbs<double>(0.5 * (a + c), 0.5 * (d + e));
        T = B.net[i * B.V.a.size() + j]; cut(T.data(), p, 4 * m, m, 4, (a0 - a) / (c - a), (a1 - a) / (c - a)); cut(T.data(), q, 4, p + 1, 4 * m, (d0 - d) / (e - d), (d1 - d) / (e - d));
        const auto at = [&](int k, int l) { const double *t = &T[4 * (k * m + l)]; return V3(t[0] / t[3], t[1] / t[3], t[2] / t[3]); }; const auto w = [&](int k, int l) { return T[4 * (k * m + l) + 3]; }; const double fu = p / (a1 - a0), fv = q / (d1 - d0);
        const V3 o = at(p / 2, q / 2); double far = 0; for (int k = 0; k <= p; k++) for (int l = 0; l <= q; l++) { N.x.push_back(at(k, l)); far = std::max(far, norm(N.x.back() - o)); w0 = std::min(w0, w(k, l)); w1 = std::max(w1, w(k, l)); }
        // w dS = d(w S) - S dw, with S no farther than `far` from o: exact to far |dw|
        for (int k = 0; k <= p; k++) for (int l = 0; l <= q; l++) { const V3 x = (at(k, l) - o) * w(k, l); if (k < p) { N.u.push_back(((at(k + 1, l) - o) * w(k + 1, l) - x) * fu); N.ru = std::max(N.ru, far * std::fabs(w(k + 1, l) - w(k, l)) * fu); } if (l < q) { N.v.push_back(((at(k, l + 1) - o) * w(k, l + 1) - x) * fv); N.rv = std::max(N.rv, far * std::fabs(w(k, l + 1) - w(k, l)) * fv); } } } }
    if (S.w.empty()) N.ru = N.rv = 0; else N.wu = N.wv = w1 / w0; }
  Block make(const Rect &r, bool shape = true) {      // shape: with the axes, not only the change of the derivatives
    Block k; k.r = r; N.x.clear(); N.u.clear(); N.v.clear(); N.ru = N.rv = 0; N.wu = N.wv = 1; N.fine = true;
    if (nurbs) gather(r, N); else if (S.type == ST::Plane) { for (double u : {r.lo.u, r.hi.u}) for (double v : {r.lo.v, r.hi.v}) N.x.push_back(S.o + S.ex * u + S.ey * v); N.u = {S.ex}; N.v = {S.ey}; }
    else { const int m = std::max(1, (int)std::ceil((r.hi.u - r.lo.u) / 1.6)); const double h = (r.hi.u - r.lo.u) / m; for (double v : {r.lo.v, r.hi.v}) { const double R = S.a + S.b * v; for (int i = 0; i <= 2 * m; i++) { const double a = r.lo.u + 0.5 * h * i, l = i % 2 ? R / std::cos(0.5 * h) : R; N.x.push_back(S.o + S.ez * v + S.ex * (l * std::cos(a)) + S.ey * (l * std::sin(a))); } }      // arcs in the triangles of their tangents
      N.fine = m == 1; if (N.fine) { for (double a : {r.lo.u, r.hi.u}) N.u.push_back(S.ey * std::cos(a) - S.ex * std::sin(a)), N.v.push_back(S.ez + (S.ex * std::cos(a) + S.ey * std::sin(a)) * S.b); N.v.push_back(S.ez + (S.ex * std::cos(0.5 * (r.lo.u + r.hi.u)) + S.ey * std::sin(0.5 * (r.lo.u + r.hi.u))) * (S.b / std::cos(0.5 * h))); } }
    k.off = S.hasoff ? S.off : 0; for (auto &p : N.x) k.box.add(p); k.mid = (k.box.lo + k.box.hi) * 0.5; k.box.grow(std::fabs(k.off)); V3 U, V; const double a = N.fine ? spread(N.u, N.ru, U) : 2, b = N.fine ? spread(N.v, N.rv, V) : 2;
    if (a < 1 && b < 1) { const double g = dot(U, V), l = std::sqrt(std::max(0.0, 1 - g * g)); if (l > 1e-6) { const double s = std::sqrt(a * a + b * b + 2 * a * b * std::fabs(g)) / l; if (s < 0.99) { k.cone = true; k.n = cross(U, V) * (1 / l); k.s = s + 1e-12; k.c = std::sqrt(1 - k.s * k.s);
      V3 u, v; for (auto &q : N.u) u += q * (1.0 / N.u.size()); for (auto &q : N.v) v += q * (1.0 / N.v.size()); double x = 0, y = 0; for (auto &q : N.u) x = std::max(x, norm(q - u)); for (auto &q : N.v) y = std::max(y, norm(q - v)); x = (x + N.ru) / norm(u); y = (y + N.rv) / norm(v); x += (1 + x) * (N.wu - 1); y += (1 + y) * (N.wv - 1);
      const double h = std::fabs(dot(u, v)) / (norm(u) * norm(v)); if (h < 1) k.turn = std::sqrt((x * x + y * y) / (1 - h)); } } }
    if (!shape) return k;
    // axes of the block, the size of its bends: for the choice of planes and of the cut only
    const V3 P[4] = {at(r.lo.u, r.lo.v), at(r.hi.u, r.lo.v), at(r.lo.u, r.hi.v), at(r.hi.u, r.hi.v)}, M = at(0.5 * (r.lo.u + r.hi.u), 0.5 * (r.lo.v + r.hi.v)); const V3 c0 = at(0.5 * (r.lo.u + r.hi.u), r.lo.v), c1 = at(0.5 * (r.lo.u + r.hi.u), r.hi.v), d0 = at(r.lo.u, 0.5 * (r.lo.v + r.hi.v)), d1 = at(r.hi.u, 0.5 * (r.lo.v + r.hi.v));
    k.bend[0] = std::max({norm((P[0] + P[1]) * 0.5 - c0), norm((P[2] + P[3]) * 0.5 - c1), norm((d0 + d1) * 0.5 - M)}); k.bend[1] = std::max({norm((P[0] + P[2]) * 0.5 - d0), norm((P[1] + P[3]) * 0.5 - d1), norm((c0 + c1) * 0.5 - M)}); k.len[0] = std::max({norm(P[1] - P[0]), norm(P[3] - P[2]), norm(d1 - d0)}); k.len[1] = std::max({norm(P[2] - P[0]), norm(P[3] - P[1]), norm(c1 - c0)});
    V3 z = k.cone ? k.n : cross(d1 - d0, c1 - c0), w = k.len[0] > k.len[1] ? d1 - d0 : c1 - c0; if (!(norm(z) > 0)) z = V3(0, 0, 1); z = unit(z); w = w - z * dot(w, z); if (!(norm(w) > 1e-9 * (k.len[0] + k.len[1]))) w = cross(z, std::fabs(z.x) < 0.7 ? V3(1, 0, 0) : V3(0, 1, 0)); k.e[0] = z; k.e[1] = unit(w); k.e[2] = cross(z, k.e[1]);
    if (N.x.size() > 40) { double lo[3], hi[3]; for (int i = 0; i < 3; i++) { lo[i] = 1e300; hi[i] = -1e300; for (auto &p : N.x) { const double h = dot(p, k.e[i]); lo[i] = std::min(lo[i], h); hi[i] = std::max(hi[i], h); } } for (int i = 0; i < 8; i++) k.x.push_back(k.e[0] * (i & 1 ? hi[0] : lo[0]) + k.e[1] * (i & 2 ? hi[1] : lo[1]) + k.e[2] * (i & 4 ? hi[2] : lo[2])); } else k.x = N.x;
    const V3 c[2] = {d1 - d0, c1 - c0}; for (int i = 0; i < 2; i++) { k.way[i] = norm(c[i]) > 0 ? unit(c[i]) : k.e[0]; k.slab(k.way[i], k.from[i], k.to[i]); if (!(k.to[i] > k.from[i])) k.len[i] = 0; }
    for (int i = 0; i < 3; i++) k.slab(k.e[i], k.lo[i], k.hi[i]); return k; }
  V3 at(double u, double v) const { return nurbs ? S.nurbs<double>(u, v) : S.eval<double>(u, v); }
  bool outside(int i) { if (!out || !*out) return false; if (b[i].out < 0) b[i].out = (*out)(b[i].r); return b[i].out > 0; }
  // halves of a block, cut at a knot if there is one inside
  int kids(int i, bool u) {
    if (b[i].kid[!u] >= 0) return b[i].kid[!u]; const Rect r = b[i].r; const double x0 = u ? r.lo.u : r.lo.v, x1 = u ? r.hi.u : r.hi.v; double x = 0.5 * (x0 + x1);
    if (nurbs) { const auto &K = u ? S.bez->U.a : S.bez->V.a; double best = 0.35 * (x1 - x0); const double m = x; for (auto it = std::lower_bound(K.begin(), K.end(), m - best); it != K.end() && *it < m + best; ++it) if (const double d = std::fabs(*it - m); d < best) best = d, x = *it; }
    Rect p = r, q = r; (u ? p.hi.u : p.hi.v) = x; (u ? q.lo.u : q.lo.v) = x; Block c = make(p), d = make(q); const int at = (int)b.size(); b.push_back(std::move(c)); b.push_back(std::move(d)); return b[i].kid[!u] = at; }
};
bool plane_between(const Block &A, const Block &B, double gap) {
  double a, b; for (int i = 0; i < 3; i++) { B.slab(A.e[i], a, b); if (a - A.hi[i] > gap || A.lo[i] - b > gap) return true; A.slab(B.e[i], a, b); if (a - B.hi[i] > gap || B.lo[i] - b > gap) return true; }
  const V3 d = B.mid - A.mid; if (!(norm(d) > 0)) return false; double e, f; const V3 z = unit(d); A.slab(z, a, b); B.slab(z, e, f); return e - b > gap; }
}  // namespace
bool blocks_apart(const Surf<double> &A, const Rect &a, const Surf<double> &B, const Rect &b, double gap, BlockPairs &open, FacePair *faces, int most) {
  // Two sides of one sheet: x + p n(x) = y + q n(y) with p and q on different sides means that the way from x to y goes along the normals, by more than cos f of its length, if they all lie within f of
  // one direction. But as a sum of tangents it rises by no more than sin f of the length of the path in the chart, and that is at most (1 + e) / (1 - e) of the distance, if the derivatives
  // change by the part e. So nothing meets within a block with tan f < (1 - e) / (1 + e).
  const bool twins = A.type == ST::Nurbs && B.type == ST::Nurbs && &A != &B && A.pu == B.pu && A.pv == B.pv && A.nu == B.nu && A.nv == B.nv && *A.ku == *B.ku && *A.kv == *B.kv && A.w == B.w && std::equal(A.cp.begin(), A.cp.end(), B.cp.begin(), B.cp.end(), [](const V3 &x, const V3 &y) { return x.x == y.x && x.y == y.y && x.z == y.z; });
  const double p = A.hasoff ? A.off : 0, q = B.hasoff ? B.off : 0; const bool sheet = twins && p * q <= 0 && std::fabs(p - q) > gap; Chart P(A, a), Q(B, b); if (!P.can || !Q.can) return false; if (faces) P.out = &faces->out[0], Q.out = &faces->out[1]; std::unique_ptr<Chart> all; if (sheet) all.reset(new Chart(A, a));
  const auto gentle = [&](const Rect &x, const Rect &y) { const Rect r{{std::min(x.lo.u, y.lo.u), std::min(x.lo.v, y.lo.v)}, {std::max(x.hi.u, y.hi.u), std::max(x.hi.v, y.hi.v)}}; const Block k = all->make(r, false); return k.cone && k.turn < 1 && k.s * (1 + k.turn) < 0.99 * k.c * (1 - k.turn); };
  std::vector<std::pair<int, int>> todo{{0, 0}}; for (size_t i = 0; i < todo.size(); i++) {
    const int x = todo[i].first, y = todo[i].second; const Block &X = P.b[x], &Y = Q.b[y]; BBox g = X.box; g.grow(gap); if (!g.hits(Y.box) || plane_between(X, Y, gap)) continue;
    if (sheet && gentle(X.r, Y.r)) continue;
    if (i > 1000 && (P.outside(x) || Q.outside(y))) continue;
    const auto corner = [&] { if (!faces || X.len[0] + X.len[1] + Y.len[0] + Y.len[1] > faces->small) return false; for (auto &v : faces->common) { BBox z; z.add(v); z.grow(faces->small); if (z.hits(X.box) && z.hits(Y.box)) return true; } return false; };
    const bool at = corner(); if ((int)todo.size() >= most || at) { if (P.outside(x) || Q.outside(y)) continue; if (faces && !at) faces->aside = true; open.push_back({X.r, Y.r}); continue; }
    const double c[4] = {X.cut(0, Y), X.cut(1, Y), Y.cut(0, X), Y.cut(1, X)}; const int best = (int)(std::max_element(c, c + 4) - c); if (best < 2) { const int k = P.kids(x, best == 0); todo.push_back({k, y}); todo.push_back({k + 1, y}); } else { const int k = Q.kids(y, best == 2); todo.push_back({x, k}); todo.push_back({x, k + 1}); } }
  return true; }
}  // namespace sc
