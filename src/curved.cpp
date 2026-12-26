// A quadratic tetrahedron with straight inner edges has the nodes x_i at its corners and (x_i + x_j) / 2 + b_ij on its edges, where the bend b_ij
// is zero except on curved surfaces. The derivatives of its mapping at the barycentric point L are the edges of the straight tetrahedron with the
// corners x_i + 4 sum_j L_j b_ij. The measure of the element is the smallest sine of a dihedral angle in these tangent tetrahedra at the ten nodes
// and the centre. It is negative for an inverted element, zero where three curved edges leave a corner in one plane, and the usual measure
// where the sides are straight. Long elements with good angles, which a slim tip needs, are not punished.
//
// Every operation must lower the sum of (1 - q/T)^3 over the elements with q < T that it changes, and must not lower their smallest measure q. The operations
// are removal of an inner edge (the best triangulation of its ring) [Klincsek 1980], removal of a face, motion of inner nodes, and a new node on
// an inner edge or face.
#include "curved.hpp"
#include "wide.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace sc::curved {
namespace {

using T3 = std::array<int, 3>;
using T4 = std::array<int, 4>;
constexpr double GOOD = 0.42, BAD = 0.31;                // T above, sin 25; elements below BAD, sin 18 degrees, are treated
constexpr double SLIM = 0.20;                             // shapes below this count a little: they decide between elements with equal angles
constexpr double SOUND = 0.34;                            // sin 20: straight angles of the elements in cusps are not lowered below this
constexpr int EDGE[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}, FACE[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};

// Square of the smallest sine of the dihedral angles, negative for an inverted tetrahedron: sin = 3 V l / (2 A B) at an edge l between faces A, B.
double sine2(const V3 &a, const V3 &b, const V3 &c, const V3 &d) {
  const V3 u = b - a, v = c - a, w = d - a, p = c - b, r = d - b, z = d - c, D = cross(u, v), C = cross(u, w), B = cross(v, w), A = cross(p, r);
  const double vol = dot(D, w), aa = dot(A, A), bb = dot(B, B), cc = dot(C, C), dd = dot(D, D);
  // the smallest l^2 / (product of the squares of its two areas); u lies in C and D, and so on
  const double least = std::min({dot(u, u) * (aa * bb), dot(v, v) * (aa * cc), dot(w, w) * (aa * dd), dot(p, p) * (bb * cc), dot(r, r) * (bb * dd), dot(z, z) * (cc * dd)});
  const double all = aa * bb * cc * dd;
  return all > 0 ? vol * std::fabs(vol) * (least / all) : vol < 0 ? -1.0 : 0.0;
}

// The same for four tetrahedra: p holds corner k, coordinate c of number i at 4 (3 k + c) + i.
SC_WIDE void sine2_four(const double *p, double *r) {
  const D4 *q = reinterpret_cast<const D4 *>(p), *a = q, *b = q + 3, *c = q + 6, *d = q + 9;
  D4 u[3], v[3], w[3], e[3], f[3], z[3], D[3], C[3], B[3], A[3], vol, aa, bb, cc, dd, l, least;
  for (int k = 0; k < 3; k++) u[k] = b[k] - a[k], v[k] = c[k] - a[k], w[k] = d[k] - a[k], e[k] = c[k] - b[k], f[k] = d[k] - b[k], z[k] = d[k] - c[k];
  cross4(u, v, D), cross4(u, w, C), cross4(v, w, B), cross4(e, f, A);
  dot4(D, w, vol), dot4(A, A, aa), dot4(B, B, bb), dot4(C, C, cc), dot4(D, D, dd);
  dot4(u, u, l), least = l * (aa * bb);
  dot4(v, v, l), least4(l * (aa * cc), least);
  dot4(w, w, l), least4(l * (aa * dd), least);
  dot4(e, e, l), least4(l * (bb * cc), least);
  dot4(f, f, l), least4(l * (bb * dd), least);
  dot4(z, z, l), least4(l * (cc * dd), least);
  const D4 all = aa * bb * cc * dd, zero = {0, 0, 0, 0}, one = {1, 1, 1, 1}, size = vol < zero ? -vol : vol, s = vol * size * (least / all);
  const D4 out = all > zero ? s : (vol < zero ? -one : zero);
  for (int i = 0; i < 4; i++) r[i] = out[i];
}

// Shape 6 sqrt(2) V / l^3 with the root mean square l of the edges, 1 for a regular tetrahedron.
double shape(const V3 &a, const V3 &b, const V3 &c, const V3 &d) {
  const V3 u = b - a, v = c - a, w = d - a, p = c - b, r = d - b, z = d - c;
  const double l = (dot(u, u) + dot(v, v) + dot(w, w) + dot(p, p) + dot(r, r) + dot(z, z)) / 6;
  return l > 0 ? std::sqrt(2.0) * dot(cross(u, v), w) / (l * std::sqrt(l)) : 0;
}

struct Quality {
  double q = NAN, extra = 0, straight = 1;               // smallest sine; what a small shape adds to the sum; smallest sine with straight sides, in a cusp
};
struct Value {                                           // of a group of elements
  double sum = 0, least = 1e300, straight = 1e300;
  void add(const Quality &m) {
    const double s = std::max(0.0, 1 - m.q / GOOD);
    sum += s * s * s + m.extra, least = std::min(least, m.q), straight = std::min(straight, m.straight);
  }
  bool better(const Value &o) const {                    // some mediocre elements are better than a very flat one
    if (straight < std::min(o.straight, SOUND) && o.least > 0) return false;      // only for the sake of an inverted one
    return least >= std::min(o.least, GOOD) && (sum < 0.98 * o.sum || (sum < 2 * o.sum && least > 1.5 * o.least && least > 0.4 * GOOD));
  }
};

struct Improver {
  std::vector<V3> &x;
  std::vector<T4> &tets;
  std::vector<char> &inner;
  const Bends &bends;
  const std::set<T3> &sheets;
  std::vector<std::vector<int>> at;                      // tetrahedra around each node
  std::vector<Quality> q;
  std::vector<char> dead;
  std::vector<int> ring_t, ring_p, star;
  std::vector<int> changed, tried;                       // time of the last change at a node, of the last vain attempt at an element
  int clock = 1;
  struct Curve {                                         // the bends of an element; they stay while a node moves
    const V3 *B[6];
    int n = 0;
  };
  std::vector<T4> fresh, best;
  std::vector<Curve> curves;                             // of the elements whose node moves

  const V3 *bend(int a, int b) const {
    if (inner[a] || inner[b]) return nullptr;
    auto z = bends.find(edge_key(a, b));
    return z == bends.end() ? nullptr : &z->second;
  }
  bool on(int a, int b) const { return bend(a, b) != nullptr; }
  static double root(double s) { return s < 0 ? -std::sqrt(-s) : std::sqrt(s); }
  Curve curve(const T4 &t) const {
    Curve c;
    for (int e = 0; e < 6; e++) {
      const V3 *b = bend(t[EDGE[e][0]], t[EDGE[e][1]]);
      if (b && b->x == 0 && b->y == 0 && b->z == 0) b = nullptr;
      c.B[e] = b;
      c.n += b != nullptr;
    }
    return c;
  }
  Quality measure(const T4 &t) const { return measure(t, curve(t)); }
  Quality measure(const T4 &t, const Curve &curve) const {
    const V3 *const *B = curve.B;
    const int n = curve.n;
    const V3 X[4] = {x[t[0]], x[t[1]], x[t[2]], x[t[3]]};
    double s = sine2(X[0], X[1], X[2], X[3]);
    const double f = std::max(0.0, 1 - shape(X[0], X[1], X[2], X[3]) / SLIM), extra = 0.25 * f * f * f;
    if (!n || s <= 0) return {root(s), extra};
    const double straight = s;
    static constexpr int NO[4][4] = {{-1, 0, 1, 2}, {0, -1, 3, 4}, {1, 3, -1, 5}, {2, 4, 5, -1}};
    V3 C[4][4], M[4] = {X[0], X[1], X[2], X[3]};         // C[k][i]: way of corner i in the tangent tetrahedron at corner k
    for (int k = 0; k < 4; k++)
      for (int i = 0; i < 4; i++)
        if (i != k && B[NO[k][i]]) C[k][i] = *B[NO[k][i]] * 4.0, M[i] = M[i] + *B[NO[k][i]];
    double p[3][48], z12[12];                            // the middles, the corners and the edges, four at a time
    int m = 0;
    auto put = [&](const V3 &a, const V3 &b, const V3 &c, const V3 &d) {
      double *g = p[m / 4] + m % 4;
      for (const V3 *y : {&a, &b, &c, &d})
        for (int k = 0; k < 3; k++, g += 4) *g = (*y)[k];
      m++;
    };
    put(M[0], M[1], M[2], M[3]);
    for (int k = 0; k < 4; k++) put(X[0] + C[k][0], X[1] + C[k][1], X[2] + C[k][2], X[3] + C[k][3]);
    for (auto &e : EDGE) {
      const V3 *c = C[e[0]], *d = C[e[1]];
      put(X[0] + (c[0] + d[0]) * 0.5, X[1] + (c[1] + d[1]) * 0.5, X[2] + (c[2] + d[2]) * 0.5, X[3] + (c[3] + d[3]) * 0.5);
    }
    put(X[0], X[1], X[2], X[3]);
    for (int k = 0; k < 3; k++) sine2_four(p[k], z12 + 4 * k);
    s = std::min(s, z12[0]);
    bool cusp = false;
    for (int k = 0; k < 4; k++) {
      const double z = z12[1 + k];
      if (z >= s) continue;
      const bool c = !cusps.empty() && in_cusp(t, k);
      cusp = cusp || c;
      if (z <= 0 || !c) s = z;
    }
    for (int k = 5; k < 11; k++) s = std::min(s, z12[k]);
    const double z = std::max(0.0, 1 - root(straight) / GOOD);
    if (!cusp) return {root(s), extra};
    return {root(s), extra + z * z * z, root(straight)};      // in a cusp the straight sides have a say as well, or the element could lose its angles unnoticed
  }
  // In a cusp two sides of a triangle on the surface have one tangent at their common corner. No place of the other nodes changes that, so this corner says nothing about the
  // element unless it is inverted there. Such corners are found once, as the surface stays.
  std::set<T3> cusps;                                    // the corner, and the other two nodes in order
  bool in_cusp(const T4 &t, int k) const {
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        if (i != k && j != k && t[i] < t[j] && cusps.count({t[k], t[i], t[j]})) return true;
    return false;
  }
  void find_cusps(int t) {
    const T4 w = tets[t];
    for (auto &f : FACE)
      for (int c = 0; c < 3; c++) {
        const int k = w[f[c]], i = w[f[(c + 1) % 3]], j = w[f[(c + 2) % 3]];
        const V3 *bi = bend(k, i), *bj = bend(k, j);
        if (!bi || !bj || !(across(t, {k, i, j}) < 0 || locked({k, i, j}))) continue;
        const V3 u = x[i] - x[k] + *bi * 4.0, v = x[j] - x[k] + *bj * 4.0, n = cross(u, v);
        if (dot(u, v) > 0 && dot(n, n) < 4e-4 * dot(u, u) * dot(v, v)) cusps.insert({k, std::min(i, j), std::max(i, j)});      // 1.1 degrees
      }
  }
  const Quality &kept(int t) {
    if (std::isnan(q[t].q)) q[t] = measure(tets[t]);
    return q[t];
  }
  // Whether the bends make the element worse. One that is as flat with straight sides has been treated in the linear mesh already: only the worst of them are tried again, since a wall
  // thinner than its elements can have thousands.
  bool bent(int t) const {
    const T4 &w = tets[t];
    return q[t].q < 0.9 * root(sine2(x[w[0]], x[w[1]], x[w[2]], x[w[3]]));
  }
  bool has(int t, int a) const { return std::find(tets[t].begin(), tets[t].end(), a) != tets[t].end(); }

  void replace(const std::vector<int> &old, const std::vector<T4> &now) {
    for (int t : old) {
      for (int a : tets[t]) at[a].erase(std::find(at[a].begin(), at[a].end(), t));
      dead[t] = 1;
    }
    for (size_t i = 0; i < now.size(); i++) {
      int t;
      if (i < old.size()) t = old[i], tets[t] = now[i], dead[t] = 0;
      else t = int(tets.size()), tets.push_back(now[i]), dead.push_back(0), q.emplace_back(), tried.push_back(0);
      q[t] = measure(now[i]);
      tried[t] = 0;
      for (int a : now[i]) at[a].push_back(t), changed[a] = clock;
    }
  }
  Value value(const std::vector<int> &ts) {
    Value v;
    for (int t : ts) v.add(kept(t));
    return v;
  }

  // The tetrahedra around the inner edge uv, and the closed ring of their other nodes, positive about u -> v.
  bool ring(int u, int v) {
    ring_t.clear(), ring_p.clear();
    std::vector<std::pair<int, int>> S;
    for (int t : at[u]) {
      if (!has(t, v)) continue;
      const T4 &w = tets[t];
      int a = -1, b = -1;
      for (int c : w)
        if (c != u && c != v) (a < 0 ? a : b) = c;
      if (dot(cross(x[a] - x[u], x[b] - x[u]), x[v] - x[u]) < 0) std::swap(a, b);
      S.push_back({a, b}), ring_t.push_back(t);
    }
    if (S.size() < 3 || S.size() > 12) return false;
    ring_p.push_back(S[0].first);
    for (int c = S[0].second; c != S[0].first;) {
      ring_p.push_back(c);
      auto z = std::find_if(S.begin(), S.end(), [&](auto &s) { return s.first == c; });
      if (z == S.end() || ring_p.size() > S.size()) return false;
      c = z->second;
    }
    return ring_p.size() == S.size();
  }
  // Without the edge uv: every triangle of a triangulation of the ring gets one tetrahedron with u and one with v.
  bool without_edge(int u, int v) {
    if (on(u, v) || !ring(u, v)) return false;
    const int n = int(ring_p.size());
    const Value old = value(ring_t);
    double cost[12][12], least[12][12], sound[12][12];
    int pick[12][12];
    for (int i = 0; i + 1 < n; i++) cost[i][i + 1] = 0, least[i][i + 1] = sound[i][i + 1] = 1e300;
    for (int len = 2; len < n; len++)
      for (int i = 0; i + len < n; i++) {
        const int j = i + len;
        cost[i][j] = 1e300, least[i][j] = -1e300;
        for (int k = i + 1; k < j; k++) {
          if (cost[i][k] + cost[k][j] >= cost[i][j]) continue;
          Value w;
          w.add(measure({ring_p[i], ring_p[k], ring_p[j], v}));
          if (w.least < std::min(old.least, GOOD) || w.least <= 0) continue;
          w.add(measure({ring_p[i], ring_p[j], ring_p[k], u}));
          if (w.least < std::min(old.least, GOOD) || w.least <= 0) continue;
          const double c = cost[i][k] + cost[k][j] + w.sum;
          if (c < cost[i][j]) cost[i][j] = c, least[i][j] = std::min({least[i][k], least[k][j], w.least}), sound[i][j] = std::min({sound[i][k], sound[k][j], w.straight}), pick[i][j] = k;
        }
      }
    if (cost[0][n - 1] >= 1e300) return false;
    Value now;
    now.sum = cost[0][n - 1], now.least = least[0][n - 1], now.straight = sound[0][n - 1];
    if (!now.better(old)) return false;
    fresh.clear();
    std::vector<std::array<int, 2>> todo{{0, n - 1}};
    while (!todo.empty()) {
      auto [i, j] = todo.back();
      todo.pop_back();
      if (j - i < 2) continue;
      const int k = pick[i][j];
      fresh.push_back({ring_p[i], ring_p[k], ring_p[j], v}), fresh.push_back({ring_p[i], ring_p[j], ring_p[k], u});
      todo.push_back({i, k}), todo.push_back({k, j});
    }
    replace(ring_t, fresh);
    return true;
  }
  int across(int t, const T3 &f) const {
    for (int s : at[f[0]])
      if (s != t && has(s, f[1]) && has(s, f[2])) return s;
    return -1;
  }
  bool locked(T3 f) const {
    if (sheets.empty()) return false;
    std::sort(f.begin(), f.end());
    return sheets.count(f) > 0;
  }
  bool without_face(int t, int i) {
    const T4 w = tets[t];
    const T3 f{w[FACE[i][0]], w[FACE[i][1]], w[FACE[i][2]]};
    const int s = across(t, f);
    if (s < 0 || locked(f)) return false;
    int e = 0;
    for (int a : tets[s])
      if (a != f[0] && a != f[1] && a != f[2]) e = a;
    Value old, now;
    old.add(kept(t)), old.add(kept(s));
    fresh.clear();
    for (int k = 0; k < 3; k++) {
      fresh.push_back({w[i], e, f[k], f[(k + 1) % 3]});
      const Quality m = measure(fresh.back());
      if (m.q <= 0) return false;
      now.add(m);
    }
    if (!now.better(old)) return false;
    ring_t = {t, s};
    replace(ring_t, fresh);
    return true;
  }

  // Descent of the sum over the elements F, which hold node a, by numerical gradients.
  template <class All>
  Value descend(int a, double h, int steps, All &&all) {   // all(bound): may stop above the bound
    Value now = all(1e300);
    for (int it = 0; it < steps && now.sum > 0; it++) {
      const V3 x0 = x[a];
      V3 g;
      const double eps = 1e-4 * h;
      for (int k = 0; k < 3; k++) {
        double d = 0;
        for (int s = -1; s <= 1; s += 2) {
          x[a] = x0, x[a][k] += s * eps;
          d += s * all(1e300).sum;
        }
        g[k] = d;
      }
      const double l = norm(g);
      x[a] = x0;
      if (!(l > 0) || !std::isfinite(l)) break;
      Value to = now;
      V3 xb = x0;
      double step = h;
      for (int k = 0; k < 9; k++, step *= 0.5) {
        x[a] = x0 - g * (step / l);
        const Value v = all(to.sum);
        if (v.sum < to.sum && v.least > 0 && v.least >= std::min(now.least, GOOD)) to = v, xb = x[a];
        else if (to.sum < now.sum) break;
      }
      x[a] = xb;
      const bool slow = to.sum > 0.95 * now.sum;
      now = to;
      if (slow) break;
    }
    return now;
  }
  double reach(int a) const {                            // half of the way to the next node
    double d = 1e300;
    for (int t : at[a])
      for (int b : tets[t])
        if (b != a) d = std::min(d, dot(x[b] - x[a], x[b] - x[a]));
    return 0.5 * std::sqrt(d);
  }
  bool move(int a, int steps) {
    if (!inner[a] || at[a].empty()) return false;
    star = at[a];
    const Value old = value(star);
    if (old.sum == 0) return false;
    const V3 x0 = x[a];
    curves.clear();
    for (int t : star) curves.push_back(curve(tets[t]));
    const Value now = descend(a, std::max(reach(a), 1e-300), steps, [&](double bound) {
      Value v;
      for (size_t i = 0; i < star.size() && v.sum < bound; i++) v.add(measure(tets[star[i]], curves[i]));
      return v;
    });
    if (!now.better(old)) {
      x[a] = x0;
      return false;
    }
    for (int t : star) {
      q[t] = measure(tets[t]);
      for (int b : tets[t]) changed[b] = clock;
    }
    return true;
  }
  // A new node on an inner edge or face of the element t. The three places that are best at the start are improved, and the best of them is taken.
  bool split(int t) {
    const T4 w = tets[t];
    double gain = -1e300;
    V3 place;
    std::vector<int> from;
    const int id = int(x.size());
    x.push_back(V3()), inner.push_back(1), at.emplace_back(), changed.push_back(0);
    struct Place {
      double sum;
      int n;
      T3 f;
    };
    std::vector<Place> places;
    double h = 0;
    auto start = [&](const T3 &f, int n) {               // the elements around the edge or face, divided at its middle
      ring_t.clear(), fresh.clear();
      for (int s : at[f[0]])
        if (has(s, f[1]) && (n < 3 || has(s, f[2]))) ring_t.push_back(s);
      for (int s : ring_t)
        for (int k = 0; k < n; k++) fresh.push_back(tets[s]), std::replace(fresh.back().begin(), fresh.back().end(), f[k], id);
      curves.clear();
      for (const T4 &s : fresh) curves.push_back(curve(s));
      x[id] = V3(), h = 0;
      for (int k = 0; k < n; k++) x[id] = x[id] + x[f[k]] * (1.0 / n), h = std::max(h, 0.25 * norm(x[f[k]] - x[f[(k + 1) % n]]));
    };
    auto all = [&](double bound) {
      Value v;
      for (size_t i = 0; i < fresh.size() && v.sum < bound; i++) v.add(measure(fresh[i], curves[i]));
      return v;
    };
    auto look = [&](const T3 &f, int n) {
      start(f, n);
      places.push_back({all(1e300).sum - value(ring_t).sum, n, f});
    };
    for (auto &e : EDGE)
      if (!on(w[e[0]], w[e[1]])) look({w[e[0]], w[e[1]], -1}, 2);
    for (auto &c : FACE) {
      const T3 f{w[c[0]], w[c[1]], w[c[2]]};
      if (across(t, f) >= 0 && !locked(f)) look(f, 3);
    }
    std::stable_sort(places.begin(), places.end(), [](const Place &a, const Place &b) { return a.sum < b.sum; });
    for (size_t i = 0; i < places.size() && i < 3; i++) {
      start(places[i].f, places[i].n);
      const Value old = value(ring_t), now = descend(id, h, 8, all);
      if (now.least > 0 && now.better(old) && old.sum - now.sum > gain) gain = old.sum - now.sum, place = x[id], from = ring_t, best = fresh;
    }
    if (from.empty()) {
      x.pop_back(), inner.pop_back(), at.pop_back(), changed.pop_back();
      return false;
    }
    x[id] = place;
    replace(from, best);
    return true;
  }

  int run(int verbose) {
    q.assign(tets.size(), Quality()), dead.assign(tets.size(), 0);
    std::vector<int> bad;
    auto collect = [&](bool all) {
      bad.clear();
      for (int t = 0; t < int(tets.size()); t++) {
        if (dead[t]) continue;
        if (all) {                                       // elements without a curved edge are those of the linear mesh, which has been improved
          int n = 0, c = 0;
          for (int a : tets[t]) n += !inner[a];
          if (n >= 2)
            for (auto &e : EDGE) {
              const V3 *b = bend(tets[t][e[0]], tets[t][e[1]]);
              c += b && dot(*b, *b) > 0;
            }
          if (!c) continue;
          kept(t);
        }
        if (q[t].q < BAD) bad.push_back(t);                // not a number: never touched
      }
      std::sort(bad.begin(), bad.end(), [&](int a, int b) { return q[a].q != q[b].q ? q[a].q < q[b].q : a < b; });
      size_t n = 0, others = 200 + tets.size() / 200;
      for (int t : bad)
        if (bent(t) || (others && others--)) bad[n++] = t;
      bad.resize(n);
    };
    collect(true);
    if (bad.empty()) return 0;
    at.resize(x.size()), changed.assign(x.size(), 1), tried.assign(tets.size(), 0);
    for (int t = 0; t < int(tets.size()); t++)
      for (int a : tets[t]) at[a].push_back(t);
    for (int t : bad)
      if (std::fabs(q[t].q) < 0.05) find_cusps(t);
    if (!cusps.empty())
      for (int t : bad) q[t] = measure(tets[t]);
    int total = 0;
    for (int round = 0; round < 8 && !bad.empty(); round++) {
      int done = 0;
      const size_t before = bad.size();
      const double worst = q[bad[0]].q;
      for (int t : bad) {
        if (dead[t] || kept(t).q >= BAD) continue;
        const T4 w = tets[t];
        if (std::all_of(w.begin(), w.end(), [&](int a) { return changed[a] <= tried[t]; })) continue;
        clock++;
        bool ok = false;
        for (int e = 0; e < 6 && !ok; e++) ok = without_edge(w[EDGE[e][0]], w[EDGE[e][1]]);
        for (int i = 0; i < 4 && !ok; i++) ok = without_face(t, i);
        for (int i = 0; i < 4 && !ok; i++) ok = move(w[i], 4);
        const size_t n = x.size();
        if (!ok) ok = split(t);
        if (!ok) {
          tried[t] = clock;
          continue;
        }
        done++;
        for (int a : w) move(a, 4);
        if (x.size() > n) move(int(n), 4);
      }
      total += done;
      if (verbose) std::fprintf(stderr, "    curved elements, round %d: %zu below %.2f, worst %.3f, %d improved\n", round, before, BAD, worst, done);
      if (!done) break;
      collect(false);
    }
    size_t n = 0;
    for (size_t t = 0; t < tets.size(); t++)
      if (!dead[t]) tets[n++] = tets[t];
    tets.resize(n);
    return total;
  }
};

}  // namespace

int improve(std::vector<V3> &x, std::vector<T4> &tets, std::vector<char> &inner, const Bends &bends, const std::set<T3> &sheets, int verbose) {
  Improver I{x, tets, inner, bends, sheets};
  return I.run(verbose);
}

}  // namespace sc::curved
