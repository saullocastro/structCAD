// Constrained tetrahedral mesher. Phases:
//  1. Bowyer-Watson insertion of the surface nodes in a large box [Bowyer 1981, Watson 1981], points in biased
//     random + Morton order [Amenta, Choi, Rote 2003]. The in-sphere test is floating point with a tolerance, so ties
//     (cospherical nodes) mean "no conflict"; validity does not depend on it, because every cavity is trimmed until
//     it is strictly star-shaped from the new point according to an exact orient3d [Shewchuk 1997].
//  2. Recovery of the surface edges, then triangles, by edge removal (dynamic programming over the ring) and 2-3
//     flips; where these are stuck, a Steiner point is put on the crossing and the surface is subdivided there.
//  3. Colouring, removal of the outside. The mesh is then cut open along the sheets: a node gets one copy for each
//     part of its star, so that all later phases see the two sides of a sheet as ordinary boundary.
//  4. The Steiner points on the surface are pushed into the volume and the original triangles are restored
//     [George, Borouchaki, Saltel 2003]. Only the inner side has to be repaired since the outside is gone.
//  5. Refinement with circumcentres controlled by the size field.
//  6. Optimisation of the minimum dihedral sine: edge removal [Klincsek 1980, Shewchuk 2002], 2-3 flips, max-min
//     smoothing [Freitag, Ollivier-Gooch 1997], vertex contraction and insertion [Klingner, Shewchuk 2007].
// Large solids: phases 1, 5 and 6 work on boxes of the mesh side by side, with fixed borders that change from turn to turn (in_parts).
// Nearly coplanar nodes (rotated planar faces) give almost flat tets. They are replaced by the star of a new vertex off
// the plane (dig), and a run that fails because of them is repeated with another insertion order. The result is a
// deterministic function of the input for a given binary, for any number of threads.
// All changes of connectivity go through Mesh::replace(), which refuses any non-conforming replacement.
#include "tetmesh.hpp"
#include "parallel.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <queue>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#ifdef __FAST_MATH__
#error "tetmesh.cpp needs IEEE arithmetic: do not compile it with -ffast-math"
#endif

namespace sc::tet {
namespace {

// ------------------------------------------------------------------------------------------------ exact orient3d
using P3 = std::array<double, 3>;

inline void two_sum(double a, double b, double& x, double& y) {
  x = a + b;
  double bv = x - a, av = x - bv;
  y = (a - av) + (b - bv);
}
inline void two_prod(double a, double b, double& x, double& y) {
  x = a * b;
#ifdef __FMA__
  y = __builtin_fma(a, b, -x);
#else
  double c = 134217729.0 * a, ah = c - (c - a), al = a - ah;
  double d = 134217729.0 * b, bh = d - (d - b), bl = b - bh;
  y = al * bl - (((x - ah * bh) - al * bh) - ah * bl);
#endif
}

// Nonoverlapping expansion, increasing magnitude, zero-free (n == 0 is zero).
template <int N>
struct Exp {
  double c[N];
  int n = 0;
  void grow(double b) {
    double q = b;
    int m = 0;
    for (int i = 0; i < n; i++) {
      double s, e;
      two_sum(q, c[i], s, e);
      q = s;
      if (e != 0) c[m++] = e;
    }
    if (q != 0) c[m++] = q;
    n = m;
  }
};
inline Exp<2> diff(double a, double b) {
  Exp<2> r;
  double x, y;
  two_sum(a, -b, x, y);
  if (y != 0) r.c[r.n++] = y;
  if (x != 0) r.c[r.n++] = x;
  return r;
}
template <int A, int B, int R>
void add_prod(Exp<R>& r, const Exp<A>& a, const Exp<B>& b, double sign) {
  for (int i = 0; i < a.n; i++)
    for (int j = 0; j < b.n; j++) {
      double x, y;
      two_prod(a.c[i], sign * b.c[j], x, y);
      if (y != 0) r.grow(y);
      if (x != 0) r.grow(x);
    }
}

int orient_exact(const double* a, const double* b, const double* c, const double* d) {
  Exp<2> u[3], v[3], w[3];
  for (int k = 0; k < 3; k++) u[k] = diff(b[k], a[k]), v[k] = diff(c[k], a[k]), w[k] = diff(d[k], a[k]);
  Exp<200> s;
  for (int k = 0; k < 3; k++) {
    int i = (k + 1) % 3, j = (k + 2) % 3;
    Exp<20> m;
    add_prod(m, u[i], v[j], 1.0);
    add_prod(m, u[j], v[i], -1.0);
    add_prod(s, m, w[k], 1.0);
  }
  return s.n == 0 ? 0 : (s.c[s.n - 1] > 0 ? 1 : -1);
}

inline int orient(const double* a, const double* b, const double* c, const double* d) {
  double bx = b[0] - a[0], by = b[1] - a[1], bz = b[2] - a[2];
  double cx = c[0] - a[0], cy = c[1] - a[1], cz = c[2] - a[2];
  double dx = d[0] - a[0], dy = d[1] - a[1], dz = d[2] - a[2];
  double p1 = by * cz, p2 = bz * cy, p3 = bz * cx, p4 = bx * cz, p5 = bx * cy, p6 = by * cx;
  double det = (p1 - p2) * dx + (p3 - p4) * dy + (p5 - p6) * dz;
  double perm = (std::fabs(p1) + std::fabs(p2)) * std::fabs(dx) + (std::fabs(p3) + std::fabs(p4)) * std::fabs(dy) +
                (std::fabs(p5) + std::fabs(p6)) * std::fabs(dz);
  double err = 8.0e-16 * perm;  // Shewchuk's bound (7+56e)e, e = 2^-53, is 7.8e-16
  if (det > err) return 1;
  if (det < -err) return -1;
  if (perm == 0) return 0;
  return orient_exact(a, b, c, d);
}

// ------------------------------------------------------------------------------------------------ small vector ops
inline P3 operator+(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline P3 operator-(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline P3 operator*(double s, const P3& a) { return {s * a[0], s * a[1], s * a[2]}; }
inline double dot(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline P3 cross(const P3& a, const P3& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline double norm(const P3& a) { return std::sqrt(dot(a, a)); }

// Squared minimum sine of the six dihedral angles; negative for inverted tets.
inline double quality(const P3& a, const P3& b, const P3& c, const P3& d) {
  P3 ab = b - a, ac = c - a, ad = d - a, bc = c - b, bd = d - b, cd = d - c;
  P3 nd = cross(ab, ac), nc = cross(ab, ad), nb = cross(ac, ad), na = cross(bc, bd);
  double v = dot(nd, ad);
  double A = dot(na, na), B = dot(nb, nb), C = dot(nc, nc), D = dot(nd, nd);
  // edge length^2 / (product of the squared areas of its two faces); compare as fractions to avoid divisions
  double m = dot(ab, ab) * (A * B);
  m = std::min(m, dot(ac, ac) * (A * C));
  m = std::min(m, dot(ad, ad) * (A * D));
  m = std::min(m, dot(bc, bc) * (B * C));
  m = std::min(m, dot(bd, bd) * (B * D));
  m = std::min(m, dot(cd, cd) * (C * D));
  double den = A * B * C * D;
  if (!(den > 0)) return v > 0 ? 0 : -1;
  double q = v * v * m / den;
  return v > 0 ? q : -q;
}

// The same for many tets with a common vertex, four at a time. A block of 36 numbers holds four triangles: numbers 4 (3 k + c) to
// 4 (3 k + c) + 3 are the coordinate c of the corner k of each.
#if defined(__x86_64__) && defined(__gnu_linux__) && !defined(__clang__)
#define SC_WIDE __attribute__((target_clones("avx", "default")))
#else
#define SC_WIDE
#endif
typedef double D4 __attribute__((vector_size(32), aligned(8), may_alias));
typedef long long L4 __attribute__((vector_size(32), aligned(8), may_alias));
#define SC_IN static inline __attribute__((always_inline))
SC_IN void cross4(const D4* a, const D4* b, D4* r) {
  r[0] = a[1] * b[2] - a[2] * b[1];
  r[1] = a[2] * b[0] - a[0] * b[2];
  r[2] = a[0] * b[1] - a[1] * b[0];
}
SC_IN void dot4(const D4* a, const D4* b, D4& r) { r = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
SC_IN void least4(const D4& a, D4& m) { m = a < m ? a : m; }
// Smallest quality of the tets (triangle, p); the search ends after a block with one that is not above `stop`. q, if given, gets the
// qualities. `sure` is set if rounding cannot have changed the sign of a volume: v against its error, which is below 5e-15 |ab| |ac| |ad|.
SC_WIDE double least_quality(const double* d, int blocks, const double* p, double stop, double* q, bool* sure) {
  double least = 1e300;
  L4 doubt = {0, 0, 0, 0};
  for (int k = 0; k < blocks; k++, d += 36) {
    const D4* f = reinterpret_cast<const D4*>(d);
    D4 ab[3], ac[3], ad[3], bc[3], bd[3], cd[3], na[3], nb[3], nc[3], nd[3], v, A, B, C, D, l, m;
    for (int c = 0; c < 3; c++) {
      ab[c] = f[3 + c] - f[c], ac[c] = f[6 + c] - f[c], bc[c] = f[6 + c] - f[3 + c];
      ad[c] = p[c] - f[c], bd[c] = p[c] - f[3 + c], cd[c] = p[c] - f[6 + c];
    }
    cross4(ab, ac, nd), cross4(ab, ad, nc), cross4(ac, ad, nb), cross4(bc, bd, na);
    dot4(nd, ad, v), dot4(na, na, A), dot4(nb, nb, B), dot4(nc, nc, C), dot4(nd, nd, D);
    D4 e;
    dot4(ab, ab, l), e = l, m = l * (A * B);
    dot4(ac, ac, l), e = e * l, least4(l * (A * C), m);
    dot4(ad, ad, l), e = e * l, least4(l * (A * D), m);
    dot4(bc, bc, l), least4(l * (B * C), m);
    dot4(bd, bd, l), least4(l * (B * D), m);
    dot4(cd, cd, l), least4(l * (C * D), m);
    const D4 den = A * B * C * D, zero = {0, 0, 0, 0}, one = {1, 1, 1, 1};
    D4 r = v * v * m / den;
    r = den > zero ? r : (v > zero ? zero : one);
    r = v > zero ? r : -r;
    doubt |= ~(v * v > 1e-20 * e) | (v <= zero);
    if (q)
      for (int i = 0; i < 4; i++) q[4 * k + i] = r[i];
    for (int i = 0; i < 4; i++) least = std::min(least, r[i]);
    if (least <= stop) break;
  }
  if (sure) *sure = !(doubt[0] | doubt[1] | doubt[2] | doubt[3]);
  return least;
}
// Circumspheres of the tets (triangle, p): centre and squared radius, four numbers each in `ball`; the radius is NaN where the tet is too flat for it. False if a tet
// is not surely positive (the bound of orient, a little larger as the differences are taken from p).
SC_WIDE bool spheres(const double* d, int blocks, const double* p, double* ball) {
  L4 doubt = {0, 0, 0, 0};
  for (int k = 0; k < blocks; k++, d += 36, ball += 16) {
    const D4* f = reinterpret_cast<const D4*>(d);
    D4 u[3], v[3], w[3], vw[3], wu[3], uv[3], det, uu, vv, ww, o[3], rr;
    for (int c = 0; c < 3; c++) u[c] = f[c] - p[c], v[c] = f[3 + c] - p[c], w[c] = f[6 + c] - p[c];
    cross4(v, w, vw), cross4(w, u, wu), cross4(u, v, uv);
    dot4(u, vw, det), dot4(u, u, uu), dot4(v, v, vv), dot4(w, w, ww);
    det = -det;  // (a, b, c, p) is positive when p sees a, b, c the other way round
    const D4 e = uu * vv * ww, zero = {0, 0, 0, 0}, nan = zero / zero;
    doubt |= ~(det > zero) | ~(det * det > 1e-28 * e);
    const D4 g = -0.5 / det;
    for (int c = 0; c < 3; c++) o[c] = g * (uu * vw[c] + vv * wu[c] + ww * uv[c]);
    dot4(o, o, rr);
    rr = det * det > 1e-12 * e ? rr : nan;  // the error of the centre is about 1e-16 / this ratio
    for (int i = 0; i < 4; i++) {
      for (int c = 0; c < 3; c++) ball[4 * i + c] = p[c] + o[c][i];
      ball[4 * i + 3] = rr[i];
    }
  }
  return !(doubt[0] | doubt[1] | doubt[2] | doubt[3]);
}
// Sum of the volumes of the tets (triangle, x) times six, and of their products with the sum of the corners of the triangle; n triangles
SC_WIDE double moments(const double* d, int n, const double* x, const double* weight, double* sum) {
  D4 all = {0, 0, 0, 0}, m[3] = {all, all, all};
  for (int k = 0; k < n; k += 4, d += 36) {
    const D4* f = reinterpret_cast<const D4*>(d);
    D4 u[3], v[3], w[3], c[3], q;
    for (int i = 0; i < 3; i++) u[i] = f[3 + i] - f[i], v[i] = f[6 + i] - f[i], w[i] = x[i] - f[i];
    cross4(u, v, c), dot4(c, w, q);
    q = q < 0.0 ? -q : q;
    for (int i = 0; i < 4; i++) q[i] = i < n - k ? q[i] * weight[k + i] : 0;
    all += q;
    for (int i = 0; i < 3; i++) m[i] += q * (f[i] + f[3 + i] + f[6 + i]);
  }
  for (int i = 0; i < 3; i++) sum[i] = (m[i][0] + m[i][1]) + (m[i][2] + m[i][3]);
  return (all[0] + all[1]) + (all[2] + all[3]);
}

// p inside the circumsphere of the positively oriented tet abcd (floating point, ties give false)
inline bool in_sphere(const P3& a, const P3& b, const P3& c, const P3& d, const P3& p) {
  P3 A = a - p, B = b - p, C = c - p, D = d - p;
  double a2 = dot(A, A), b2 = dot(B, B), c2 = dot(C, C), d2 = dot(D, D);
  auto m2 = [](double x, double y, double z, double w, double& perm) {
    double s = x * w, t = y * z;
    perm = std::fabs(s) + std::fabs(t);
    return s - t;
  };
  double pab, pbc, pcd, pda, pac, pbd;
  double ab = m2(A[0], A[1], B[0], B[1], pab), bc = m2(B[0], B[1], C[0], C[1], pbc);
  double cd = m2(C[0], C[1], D[0], D[1], pcd), da = m2(D[0], D[1], A[0], A[1], pda);
  double ac = m2(A[0], A[1], C[0], C[1], pac), bd = m2(B[0], B[1], D[0], D[1], pbd);
  double abc = A[2] * bc - B[2] * ac + C[2] * ab, bcd = B[2] * cd - C[2] * bd + D[2] * bc;
  double cda = C[2] * da + D[2] * ac + A[2] * cd, dab = D[2] * ab + A[2] * bd + B[2] * da;
  double det = (d2 * abc - c2 * dab) + (b2 * cda - a2 * bcd);
  double az = std::fabs(A[2]), bz = std::fabs(B[2]), cz = std::fabs(C[2]), dz = std::fabs(D[2]);
  double perm = d2 * (az * pbc + bz * pac + cz * pab) + c2 * (dz * pab + az * pbd + bz * pda) +
                b2 * (cz * pda + dz * pac + az * pcd) + a2 * (bz * pcd + cz * pbd + dz * pbc);
  return det < -1e-13 * perm;
}

bool circumcenter(const P3& a, const P3& b, const P3& c, const P3& d, P3& o, double& r) {
  P3 u = b - a, v = c - a, w = d - a;
  P3 vw = cross(v, w), wu = cross(w, u), uv = cross(u, v);
  double det = 2 * dot(u, vw), uu = dot(u, u), vv = dot(v, v), ww = dot(w, w);
  if (!(std::fabs(det) > 1e-14 * std::sqrt(uu * vv * ww))) return false;
  P3 x = (1 / det) * (uu * vw + vv * wu + ww * uv);
  o = a + x;
  r = norm(x);
  return true;
}

struct Rng {
  uint64_t s = 0x9E3779B97F4A7C15ull;
  uint32_t next() {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return uint32_t(s >> 32);
  }
  int below(int n) { return int(next() % uint32_t(n)); }
};

using V3 = std::array<int, 3>;
using V4 = std::array<int, 4>;
using V4d = std::array<double, 4>;
inline V3 sorted(V3 k) {
  if (k[0] > k[1]) std::swap(k[0], k[1]);
  if (k[1] > k[2]) std::swap(k[1], k[2]);
  if (k[0] > k[1]) std::swap(k[0], k[1]);
  return k;
}
inline uint64_t mix(uint64_t h) {
  h ^= h >> 31;
  h *= 0x9E3779B97F4A7C15ull;
  return h ^ (h >> 29);
}
struct HashV3 {
  size_t operator()(const V3& k) const {
    return size_t(mix(mix((uint64_t(uint32_t(k[0])) << 32) | uint32_t(k[1])) + uint32_t(k[2])));
  }
};
struct HashU64 {
  size_t operator()(uint64_t k) const { return size_t(mix(k)); }
};
inline uint64_t ekey(int a, int b) {
  if (a > b) std::swap(a, b);
  return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}

// Triangle -> number, in one block of memory: std::unordered_map took a third of the time of solids with many surface nodes
class FaceMap {
 public:
  using Entry = std::pair<V3, int>;
  Entry* end() const { return nullptr; }
  Entry* find(const V3& k) const {
    if (cell.empty()) return nullptr;
    for (size_t i = HashV3()(k) & (cell.size() - 1); cell[i].first[0] != FREE; i = (i + 1) & (cell.size() - 1))
      if (cell[i].first == k) return const_cast<Entry*>(&cell[i]);
    return nullptr;
  }
  size_t count(const V3& k) const { return find(k) != nullptr; }
  int at(const V3& k) const {
    const Entry* e = find(k);
    if (!e) throw std::out_of_range("tetmesh: unknown triangle");
    return e->second;
  }
  std::pair<Entry*, bool> try_emplace(const V3& k, int value) {
    if (Entry* e = find(k)) return {e, false};
    if (2 * (used + 1) > cell.size()) reserve(std::max<size_t>(32, 2 * size));
    size_t i = HashV3()(k) & (cell.size() - 1);
    while (cell[i].first[0] != FREE) i = (i + 1) & (cell.size() - 1);
    cell[i] = {k, value};
    used++, size++;
    return {&cell[i], true};
  }
  int& operator[](const V3& k) { return try_emplace(k, 0).first->second; }
  void erase(Entry* e) { e->first = {GONE, GONE, GONE}, size--; }
  void erase(const V3& k) {
    if (Entry* e = find(k)) erase(e);
  }
  void clear() { cell.clear(), used = size = 0; }
  void swap(FaceMap& o) { cell.swap(o.cell), std::swap(used, o.used), std::swap(size, o.size); }
  void reserve(size_t n) {
    size_t c = 64;
    while (c < 2 * n + 2) c *= 2;
    std::vector<Entry> old(c, {{FREE, FREE, FREE}, 0});
    old.swap(cell);
    used = size = 0;
    for (auto& [k, v] : old)
      if (k[0] >= 0) try_emplace(k, v);
  }

 private:
  static constexpr int FREE = -1, GONE = -2;
  std::vector<Entry> cell;
  size_t used = 0, size = 0;  // cells that are not free, and entries
};

// face i of a tet, oriented so that vertex i is on its positive side
constexpr int F[4][3] = {{1, 3, 2}, {0, 2, 3}, {0, 3, 1}, {0, 1, 2}};
constexpr int E[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};

// ------------------------------------------------------------------------------------------------ mesh
struct Mesh {
  std::vector<P3> x;
  std::vector<double> h;     // size at vertices
  std::vector<int> v2t;      // one tet of each vertex
  std::vector<V4> v;         // v[t][0] < 0: free
  std::vector<V4> nb;        // 4*tet+face, or -1 on the boundary; in a part (see in_parts) below -1 where it borders on another
  std::vector<uint32_t> gen; // changes whenever the tet slot is rewritten
  std::vector<int> mark;
  std::vector<int> freelist;
  std::vector<uint16_t> tried;  // of each tet since it or one of its vertices has changed: flips without success, by edge (bits 0 to 5) and face (6 to 9)
  std::vector<V4d> ball;  // centre and squared radius of the circumsphere, while nodes are inserted; NaN: not known
  int stamp = 0;

  int new_stamp() { return ++stamp; }
  bool alive(int t) const { return v[t][0] >= 0; }
  int side(int a, int b, int c, int d) const { return orient(x[a].data(), x[b].data(), x[c].data(), x[d].data()); }
  int side(int a, int b, int c, const P3& p) const { return orient(x[a].data(), x[b].data(), x[c].data(), p.data()); }
  bool positive(const V4& t) const { return side(t[0], t[1], t[2], t[3]) > 0; }
  double q(const V4& t) const { return quality(x[t[0]], x[t[1]], x[t[2]], x[t[3]]); }
  std::vector<double> qv;    // quality of each tet, NaN if not known
  double qt(int t) {
    if (std::isnan(qv[t])) qv[t] = q(v[t]);
    return qv[t];
  }
  static constexpr V4d NO_BALL{0, 0, 0, NAN};
  void changed(int t) {
    qv[t] = NAN, tried[t] = 0;
    if (!ball.empty()) ball[t] = NO_BALL;
  }
  bool conflict(int t, const P3& p) const {
    if (!ball.empty()) {
      const V4d& b = ball[t];
      const double dx = p[0] - b[0], dy = p[1] - b[1], dz = p[2] - b[2], d = dx * dx + dy * dy + dz * dz;
      if (d < b[3] * (1 - 1e-9)) return true;
      if (d > b[3] * (1 + 1e-9)) return false;
    }
    const V4& w = v[t];
    return in_sphere(x[w[0]], x[w[1]], x[w[2]], x[w[3]], p);
  }
  V3 face(int t, int i) const { return {v[t][F[i][0]], v[t][F[i][1]], v[t][F[i][2]]}; }
  int find(int t, int a) const {
    for (int i = 0; i < 4; i++)
      if (v[t][i] == a) return i;
    return -1;
  }
  int add_vertex(const P3& p, double size) {
    x.push_back(p);
    h.push_back(size);
    v2t.push_back(-1);
    return int(x.size()) - 1;
  }
  int alloc() {
    if (!freelist.empty()) {
      int t = freelist.back();
      freelist.pop_back();
      return t;
    }
    v.push_back({-1, -1, -1, -1});
    nb.push_back({-1, -1, -1, -1});
    gen.push_back(0);
    mark.push_back(0);
    qv.push_back(NAN);
    tried.push_back(0);
    if (!ball.empty()) ball.push_back(NO_BALL);
    return int(v.size()) - 1;
  }
  void release(int t) {
    v[t] = {-1, -1, -1, -1};
    gen[t]++;
    freelist.push_back(t);
  }

  // Replace tets `old` by tets `nw` (vertex tuples). The two sets must have the same boundary, except that faces in
  // `drop` (domain boundary faces of the old tets) disappear and faces in `add` become domain boundary faces.
  // Returns false, with the mesh untouched, if the result would not be conforming. New tet ids are in `created`.
  struct Slot {
    V3 k;
    int stamp;
    int val;    // >= 0 neighbour code or index of a new face; -1 boundary
    int state;  // 0 external, 1 new face waiting for its mate, 2 matched, 3 dropped
  };
  std::vector<Slot> table;
  int tstamp = 0;
  std::vector<V4> nnb;
  std::vector<std::pair<int, int>> ext;
  std::vector<int> created, detached;

  Slot* lookup(const V3& k, bool& found) {
    size_t m = table.size() - 1, i = HashV3()(k) & m;
    while (table[i].stamp == tstamp) {
      if (table[i].k == k) {
        found = true;
        return &table[i];
      }
      i = (i + 1) & m;
    }
    found = false;
    table[i].k = k;
    table[i].stamp = tstamp;
    return &table[i];
  }
  bool replace(const std::vector<int>& old, const std::vector<V4>& nw, const std::vector<V3>* drop = nullptr,
               const std::vector<V3>* add = nullptr) {
    size_t need = 16 * (old.size() + nw.size()) + 64;
    if (table.size() < need) {
      size_t s = 256;
      while (s < need) s *= 2;
      table.assign(s, Slot{{0, 0, 0}, 0, 0, 0});
      tstamp = 0;
    }
    tstamp++;
    int st = new_stamp(), open = 0;
    bool found;
    for (int t : old) mark[t] = st;
    for (int t : old)
      for (int i = 0; i < 4; i++) {
        int n = nb[t][i];
        if (n >= 0 && mark[n >> 2] == st) continue;
        Slot* s = lookup(sorted(face(t, i)), found);
        if (found) return false;
        s->val = n;
        s->state = 0;
        open++;
      }
    detached.clear();
    if (drop)
      for (const V3& f : *drop) {
        Slot* s = lookup(sorted(f), found);
        if (!found || s->state != 0 || s->val >= 0) return false;
        s->state = 3;
        open--;
      }
    if (add)
      for (const V3& f : *add) {
        Slot* s = lookup(sorted(f), found);
        if (found) {  // a flat tet between the old and the new surface vanishes: its mate becomes a boundary tet
          if (s->state != 0 || s->val < 0) return false;
          detached.push_back(s->val);
          s->state = 2;
          open--;
        } else {
          s->val = -1;
          s->state = 0;
          open++;
        }
      }
    nnb.assign(nw.size(), {-1, -1, -1, -1});
    ext.clear();
    for (int k = 0; k < int(nw.size()); k++)
      for (int i = 0; i < 4; i++) {
        V3 f{nw[k][F[i][0]], nw[k][F[i][1]], nw[k][F[i][2]]};
        Slot* s = lookup(sorted(f), found);
        if (!found || s->state == 3) {  // a dropped face may reappear inside
          s->val = 4 * k + i;
          s->state = 1;
          open++;
        } else if (s->state == 0) {
          if (s->val >= 0) ext.push_back({4 * k + i, s->val});
          else nnb[k][i] = s->val;
          s->state = 2;
          open--;
        } else if (s->state == 1) {
          nnb[k][i] = s->val;
          nnb[s->val >> 2][s->val & 3] = 4 * k + i;
          s->state = 2;
          open--;
        } else {
          return false;
        }
      }
    if (open != 0) return false;
    created.resize(nw.size());
    // vertices that lose all their tets end with v2t = -1, and nothing can be found in a removed tet
    for (int t : old)
      for (int a : v[t]) v2t[a] = -1;
    for (int t : old) v[t] = {-1, -1, -1, -1}, gen[t]++;
    for (size_t k = 0; k < nw.size(); k++) created[k] = k < old.size() ? old[k] : alloc();
    for (size_t k = nw.size(); k < old.size(); k++) freelist.push_back(old[k]);
    for (size_t k = 0; k < nw.size(); k++) {
      int t = created[k];
      v[t] = nw[k];
      gen[t]++;
      changed(t);
      for (int i = 0; i < 4; i++) {
        nb[t][i] = nnb[k][i] < 0 ? nnb[k][i] : 4 * created[nnb[k][i] >> 2] + (nnb[k][i] & 3);
        v2t[nw[k][i]] = t;
      }
    }
    for (auto [a, b] : ext) {
      int c = 4 * created[a >> 2] + (a & 3);
      nb[c >> 2][c & 3] = b;
      nb[b >> 2][b & 3] = c, tried[b >> 2] = 0;
    }
    for (int d : detached) {
      nb[d >> 2][d & 3] = -1;
      for (int a : v[d >> 2]) v2t[a] = d >> 2;
    }
    return true;
  }

  // The same for a cavity that becomes the star of the vertex id: f are its faces, id on their positive side, n what nb had there.
  // Every edge of these faces must be there once in each direction. The new tet k stands on the face k.
  std::vector<int> place;       // number of a vertex in this cavity
  std::vector<int> edge;        // 4*tet+face behind the edge (i, j) of the cavity
  static constexpr int ROW = 128;
  bool fill(const std::vector<int>& old, const std::vector<V3>& f, const std::vector<int>& n, int id) {
    if (edge.empty()) edge.assign(ROW * ROW, -1);
    place.resize(x.size(), -1);
    const int m = int(f.size());
    int nv = 0;
    bool ok = true;
    around.clear();
    nnb.resize(m);
    created.resize(m);
    for (auto& g : f)
      for (int a : g)
        if (place[a] < 0) place[a] = nv++, around.push_back(a);
    ok = nv <= ROW;
    int k = 0;
    for (; k < m && ok; k++)
      for (int i = 0; i < 3 && ok; i++) {
        int& e = edge[ROW * place[f[k][(i + 1) % 3]] + place[f[k][(i + 2) % 3]]];
        ok = e < 0;
        if (ok) e = 4 * k + i;
      }
    for (int j = 0; j < m && ok; j++)
      for (int i = 0; i < 3 && ok; i++) {
        nnb[j][i] = edge[ROW * place[f[j][(i + 2) % 3]] + place[f[j][(i + 1) % 3]]];
        ok = nnb[j][i] >= 0;
      }
    for (int j = 0; j < k; j++)
      for (int i = 0; i < 3; i++) edge[ROW * place[f[j][(i + 1) % 3]] + place[f[j][(i + 2) % 3]]] = -1;
    for (int a : around) place[a] = -1;
    if (!ok) return false;
    for (int t : old)
      for (int a : v[t]) v2t[a] = -1;
    for (int t : old) v[t] = {-1, -1, -1, -1}, gen[t]++;
    for (int j = 0; j < m; j++) created[j] = j < int(old.size()) ? old[j] : alloc();
    for (int j = m; j < int(old.size()); j++) freelist.push_back(old[j]);
    for (int j = 0; j < m; j++) {
      const int t = created[j];
      v[t] = {f[j][0], f[j][1], f[j][2], id};
      gen[t]++;
      changed(t);
      for (int i = 0; i < 3; i++) nb[t][i] = 4 * created[nnb[j][i] >> 2] + (nnb[j][i] & 3), v2t[f[j][i]] = t;
      nb[t][3] = n[j];
      if (n[j] >= 0) nb[n[j] >> 2][n[j] & 3] = 4 * t + 3;
    }
    v2t[id] = created[0];
    return true;
  }
  std::vector<int> around;

  // every vertex refers to a live tet that contains it, every tet to neighbours that refer back
  bool consistent() const {
    for (int a = 0; a < int(v2t.size()); a++)
      if (v2t[a] >= 0 && find(v2t[a], a) < 0) return false;
    for (int t = 0; t < int(v.size()); t++)
      if (alive(t))
        for (int i = 0; i < 4; i++)
          if (v2t[v[t][i]] < 0 || (nb[t][i] >= 0 && (!alive(nb[t][i] >> 2) || nb[nb[t][i] >> 2][nb[t][i] & 3] != 4 * t + i))) return false;
    return true;
  }

  // tets around vertex a
  void star(int a, std::vector<int>& out) {
    out.clear();
    int t0 = v2t[a];
    if (t0 < 0) return;
    int st = new_stamp();
    mark[t0] = st;
    out.push_back(t0);
    for (size_t k = 0; k < out.size(); k++) {
      int t = out[k];
      for (int i = 0; i < 4; i++) {
        if (v[t][i] == a || nb[t][i] < 0) continue;
        int n = nb[t][i] >> 2;
        if (mark[n] != st) mark[n] = st, out.push_back(n);
      }
    }
  }
  std::vector<int> stmp;
  int tet_with_edge(int a, int b) {
    int t0 = v2t[a];
    if (t0 >= 0 && find(t0, b) >= 0) return t0;
    star(a, stmp);
    for (int t : stmp)
      if (find(t, b) >= 0) return t;
    return -1;
  }
  // Tets (a,b,p[i],p[i+1]) around edge ab starting from tet t. Returns true if the ring is closed, in which case
  // p.size() == tets.size(); for an open fan (surface edge) p has one more entry.
  bool ring(int t, int a, int b, std::vector<int>& tets, std::vector<int>& p) {
    tets.clear();
    p.clear();
    int i = find(t, a), j = find(t, b), k = 0;
    while (k == i || k == j) k++;
    int l = 6 - i - j - k;
    // parity of (i,j,k,l)
    int inv = (i > j) + (i > k) + (i > l) + (j > k) + (j > l) + (k > l);
    if (inv & 1) std::swap(k, l);
    int t0 = t, c = v[t][k], d = v[t][l];
    // rewind to the start of an open fan
    int first = t, fc = c, fd = d;
    bool closed = false;
    for (size_t guard = 0; guard < v.size() + 1; guard++) {
      int n = nb[first][find(first, fd)];
      if (n < 0) break;
      int tn = n >> 2;
      if (tn == t0) {
        closed = true;
        break;
      }
      fd = fc;
      fc = v[tn][n & 3];
      first = tn;
    }
    if (closed) first = t0, fc = c, fd = d;
    p.push_back(fc);
    int cur = first;
    for (size_t guard = 0; guard < v.size() + 1; guard++) {
      tets.push_back(cur);
      int n = nb[cur][find(cur, fc)];
      if (n >= 0 && (n >> 2) == first) return true;
      p.push_back(fd);
      if (n < 0) return false;
      cur = n >> 2;
      fc = fd;
      fd = v[cur][n & 3];
    }
    return false;
  }
};

// Best triangulation of the ring/polygon p[0..n-1] by dynamic programming. tri(i,k,j) -> (feasible, cost, quality);
// chord(i,j) -> cost. Lexicographic: least cost, then best minimum quality.
struct RingDP {
  static constexpr int MAXN = 40;
  struct Val {
    double cost;
    double q;
  };
  Val f[MAXN][MAXN];
  int pick[MAXN][MAXN];
  template <class Tri, class Chord>
  bool solve(int n, Tri&& tri, Chord&& chord, std::vector<V3>& out, Val& best) {
    out.clear();
    if (n < 3 || n > MAXN) return false;
    for (int i = 0; i + 1 < n; i++) f[i][i + 1] = {0, 1e300};
    for (int len = 2; len < n; len++)
      for (int i = 0; i + len < n; i++) {
        int j = i + len;
        Val b{1e300, -1};
        int pk = -1;
        for (int k = i + 1; k < j; k++) {
          if (f[i][k].cost >= 1e300 || f[k][j].cost >= 1e300) continue;
          double c0 = f[i][k].cost + f[k][j].cost, q0 = std::min(f[i][k].q, f[k][j].q);
          if (c0 > b.cost || (c0 == b.cost && q0 <= b.q)) continue;
          double c, q;
          if (!tri(i, k, j, c, q)) continue;
          c += c0;
          q = std::min(q, q0);
          if (c < b.cost || (c == b.cost && q > b.q)) b = {c, q}, pk = k;
        }
        if (pk >= 0 && len < n - 1) b.cost += chord(i, j);
        f[i][j] = b;
        pick[i][j] = pk;
      }
    best = f[0][n - 1];
    if (best.cost >= 1e300) return false;
    int stack[2 * MAXN][2], ns = 0;
    stack[ns][0] = 0, stack[ns++][1] = n - 1;
    while (ns) {
      ns--;
      int i = stack[ns][0], j = stack[ns][1];
      if (j - i < 2) continue;
      int k = pick[i][j];
      out.push_back({i, k, j});
      stack[ns][0] = i, stack[ns++][1] = k;
      stack[ns][0] = k, stack[ns++][1] = j;
    }
    return true;
  }
};

// ------------------------------------------------------------------------------------------------ mesher
struct Mesher {
  const Input& in;
  Output& out;
  int verbose;
  Mesh M;
  Rng rng;
  int nin = 0, ntri = 0;      // input points; triangles of the closed surface
  int nfirst = 0;             // first Steiner point; before it come the input points, the eight corners of the box around all and the nodes of open_up
  std::vector<V3> tris;       // the surface, then the sheets
  std::vector<int> base;      // input point of a vertex and of its copies along sheets; -1 for all others (from phase 3 on)
  int input_of(int a) const { return a < int(base.size()) ? base[a] : -1; }
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();

  Mesher(const Input& i, Output& o, int vb) : in(i), out(o), verbose(vb) {}

  void log(const char* what) {
#ifdef _GLIBCXX_ASSERTIONS
    if (!M.consistent()) std::fprintf(stderr, "tetmesh: inconsistent mesh after: %s\n", what), std::abort();
#endif
    if (!verbose) return;
    double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::fprintf(stderr, "[tet %7.3fs] %-22s nodes %zu tets %zu\n", s, what, M.x.size(), M.v.size() - M.freelist.size());
  }
  static std::string place(const std::array<double, 3>& x) {
    char t[96];
    std::snprintf(t, sizeof t, "(%.6g, %.6g, %.6g)", x[0], x[1], x[2]);
    return t;
  }
  bool fail(const std::string& m) {
    out.ok = false;
    if (out.message.empty()) out.message = m;
    return false;
  }

  // ---------------------------------------------------------------------------- phase 1: Delaunay
  // Tet containing p, or -1 (outside / hidden behind the boundary).
  bool touched = false;  // the last search or cavity came to the border of a part
  int locate(const P3& p, int t) {
    constexpr int HERE = std::numeric_limits<int>::min();
    int from = -1;
    size_t limit = 2000 + 20 * size_t(std::cbrt(double(M.v.size())));
    for (size_t s = 0; s < limit; s++) {
      int r = rng.below(4), go = HERE;
      for (int k = 0; k < 4; k++) {
        int i = (r + k) & 3, n = M.nb[t][i];
        if (n >= 0 && (n >> 2) == from) continue;
        V3 f = M.face(t, i);
        if (M.side(f[0], f[1], f[2], p) < 0) {
          go = n;
          if (n >= 0) break;
        }
      }
      if (go == HERE) return t;
      if (go < 0) {
        touched = go < -1;
        return -1;
      }
      from = t;
      t = go >> 2;
    }
    return -1;
  }

  std::vector<int> cav, base_;
  std::vector<V4> nw;
  std::vector<V3> cavf;
  // triangles in blocks of four for least_quality; the last block is filled up with one that is there
  struct Faces {
    std::vector<double> d;
    int n = 0;
    void clear() { n = 0; }
    int size() const { return n; }
    int blocks() const { return (n + 3) / 4; }
    void add(const P3& a, const P3& b, const P3& c) {
      const int i = n % 4;
      if (d.size() < size_t(9 * (n + 4))) d.resize(2 * d.size() + 36 * 8);
      double* q = d.data() + 9 * (n - i);
      if (i)
        for (const P3* p : {&a, &b, &c})
          for (int k = 0; k < 3; k++, q += 4) q[i] = (*p)[k];
      else
        for (const P3* p : {&a, &b, &c})
          for (int k = 0; k < 3; k++, q += 4) q[0] = q[1] = q[2] = q[3] = (*p)[k];
      n++;
    }
    std::array<P3, 3> operator[](int j) const {
      std::array<P3, 3> r;
      const double* q = d.data() + 9 * (j - j % 4) + j % 4;
      for (int k = 0; k < 9; k++) r[k / 3][k % 3] = q[4 * k];
      return r;
    }
  };
  Faces cone;               // the faces of the cavity again
  std::vector<V4d> balls;   // circumspheres of the tets on them
  bool seen = false;        // these are known, and all faces surely see the point
  std::vector<int> cavn;  // what lies behind the faces of the cavity
  std::vector<int> vmark;
  int vstamp = 0;

  // Conflict cavity of p, trimmed until strictly star-shaped from p and until no vertex would be lost.
  // Result in cav and cavf (faces with p on the positive side).
  bool cavity(const P3& p, int t) {
    base_.assign(1, t);
    int st = M.new_stamp();
    M.mark[t] = st;
    for (size_t k = 0; k < base_.size(); k++) {
      int c = base_[k];
      for (int i = 0; i < 4; i++) {
        int n = M.nb[c][i];
        if (n >= 0 && M.mark[n >> 2] == st) continue;
        V3 f = M.face(c, i);
        if (M.side(f[0], f[1], f[2], p) != 0) continue;
        if (n < 0) {  // on the boundary surface
          touched = n < -1;
          return false;
        }
        int d = n >> 2;
        bool contains = true;
        for (int j = 0; j < 4 && contains; j++) {
          V3 g = M.face(d, j);
          contains = M.side(g[0], g[1], g[2], p) >= 0;
        }
        if (!contains) return false;
        M.mark[d] = st;
        base_.push_back(d);
      }
      if (base_.size() > 5000) return false;
    }
    size_t nbase = base_.size();
    cav = base_;
    for (size_t k = 0; k < cav.size(); k++)
      for (int i = 0; i < 4; i++) {
        int n = M.nb[cav[k]][i];
        if (n < -1) {
          touched = true;
          return false;
        }
        if (n < 0 || M.mark[n >> 2] == st) continue;
        if (M.conflict(n >> 2, p)) M.mark[n >> 2] = st, cav.push_back(n >> 2);
      }
    vmark.resize(M.x.size(), 0);
    for (int guard = 0; guard < 1000; guard++) {
      bool changed = false;
      cavf.clear();
      cavn.clear();
      int vs = ++vstamp;
      cone.clear();
      seen = false;
      for (int c : cav)
        for (int i = 0; i < 4; i++) {
          const int n = M.nb[c][i];
          if (n >= 0 && M.mark[n >> 2] == st) continue;
          const V3 f = M.face(c, i);
          cavf.push_back(f);
          cavn.push_back(n);
          cone.add(M.x[f[0]], M.x[f[1]], M.x[f[2]]);
          for (int a : f) vmark[a] = vs;
        }
      balls.resize(4 * cone.blocks());
      seen = spheres(cone.d.data(), cone.blocks(), p.data(), balls.data()->data());
      if (!seen) cavf.clear(), cavn.clear(), vs = ++vstamp;
      for (size_t k = 0; k < cav.size() && !seen; k++) {
        int c = cav[k];
        for (int i = 0; i < 4; i++) {
          int n = M.nb[c][i];
          if (n >= 0 && M.mark[n >> 2] == st) continue;
          V3 f = M.face(c, i);
          if (M.side(f[0], f[1], f[2], p) <= 0) {
            if (k < nbase) return false;
            M.mark[c] = 0;
            changed = true;
            break;
          }
          cavf.push_back(f);
          cavn.push_back(n);
          for (int a : f) vmark[a] = vs;
        }
      }
      if (!changed)
        for (size_t k = nbase; k < cav.size() && !changed; k++)
          for (int a : M.v[cav[k]])
            if (vmark[a] != vs) {
              M.mark[cav[k]] = 0;
              changed = true;
              break;
            }
      if (!changed) {
        for (size_t k = 0; k < nbase; k++)
          for (int a : M.v[cav[k]])
            if (vmark[a] != vs) return false;
        return true;
      }
      // keep what is still connected to the base
      int st2 = M.new_stamp();
      cav = base_;
      for (int c : cav) M.mark[c] = st2;
      for (size_t k = 0; k < cav.size(); k++)
        for (int i = 0; i < 4; i++) {
          int n = M.nb[cav[k]][i];
          if (n >= 0 && M.mark[n >> 2] == st) M.mark[n >> 2] = st2, cav.push_back(n >> 2);
        }
      st = st2;
    }
    return false;
  }
  bool fill_cavity(int id) {
    if (cavf.size() < 200) {
      if (!M.fill(cav, cavf, cavn, id)) return false;
      if (seen && !M.ball.empty())
        for (size_t k = 0; k < M.created.size(); k++) M.ball[M.created[k]] = balls[k];
      return true;
    }
    nw.clear();
    for (const V3& f : cavf) nw.push_back({f[0], f[1], f[2], id});
    return M.replace(cav, nw);
  }

  bool delaunay() {
    P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    std::vector<char> used(nin, 0);
    for (auto& t : tris)
      for (int a : t) used[a] = 1;
    for (auto& e : in.lines) used[e[0]] = used[e[1]] = 1;
    for (int a : in.nodes) used[a] = 1;
    std::vector<int> order;
    for (int i = 0; i < nin; i++)
      if (used[i]) {
        order.push_back(i);
        for (int k = 0; k < 3; k++) lo[k] = std::min(lo[k], M.x[i][k]), hi[k] = std::max(hi[k], M.x[i][k]);
      }
    double L = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    if (!(L > 0) || !std::isfinite(L)) return fail("degenerate or non-finite input");
    int b[8];
    for (int i = 0; i < 8; i++) {
      P3 p;
      for (int k = 0; k < 3; k++) {
        double c = 0.5 * (lo[k] + hi[k]);
        p[k] = c + ((i >> k) & 1 ? 2.03 : -2.11) * L;
      }
      b[i] = M.add_vertex(p, 0);
    }
    const int cube[6][4] = {{0, 1, 3, 7}, {0, 3, 2, 7}, {0, 2, 6, 7}, {0, 6, 4, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}};
    nw.clear();
    M.ball.assign(1, Mesh::NO_BALL);
    std::vector<V3> hull;
    for (auto& c : cube) {
      V4 t{b[c[0]], b[c[1]], b[c[2]], b[c[3]]};
      if (!M.positive(t)) std::swap(t[1], t[2]);
      nw.push_back(t);
    }
    std::unordered_map<V3, int, HashV3> cnt;
    for (auto& t : nw)
      for (auto& f : F) cnt[sorted({t[f[0]], t[f[1]], t[f[2]]})]++;
    for (auto& [f, c] : cnt)
      if (c == 1) hull.push_back(f);
    if (!M.replace({}, nw, nullptr, &hull)) return fail("internal: initial box");

    // biased randomised insertion order, Morton order inside each round
    std::vector<std::pair<uint64_t, int>> key;
    for (int i : order) {
      uint64_t m = 0;
      uint32_t q[3];
      for (int k = 0; k < 3; k++) q[k] = uint32_t((M.x[i][k] - lo[k]) / L * 65535.0);
      for (int bit = 15; bit >= 0; bit--)
        for (int k = 0; k < 3; k++) m = (m << 1) | ((q[k] >> bit) & 1);
      int round = 0;
      while (round < 14 && (rng.next() & 1)) round++;
      key.push_back({(uint64_t(14 - round) << 50) | m, i});
    }
    std::sort(key.begin(), key.end());
    int hint = 0;
    const int parts = number_of_parts(6.0 * double(key.size()));
    on_surface.assign(M.x.size(), 0);
    outer = nin;
    for (int pass = 0; pass < 2; pass++) {
      for (size_t j = 0; j < key.size(); j++) {
        const int i = key[j].second;
        if (parts > 1 && pass == 0 && j == key.size() / 10) {
          for (int turn = 0; turn < 3; turn++) {
            loose.clear();
            for (size_t l = j; l < key.size(); l++)
              if (M.v2t[key[l].second] < 0) loose.push_back(key[l].second);
            in_parts(parts, false, [](int) { return 1.0; }, [](Mesher& w) { w.insert_loose(); });
            log("part of the insertion");
          }
          loose.clear();
          missed.clear();
          hint = 0;
        }
        if (M.v2t[i] >= 0) continue;
        int t = locate(M.x[i], hint);
        if (t < 0)
          for (int s = 0; s < int(M.v.size()) && t < 0; s++) {
            bool inside = M.alive(s);
            for (int j = 0; j < 4 && inside; j++) {
              V3 f = M.face(s, j);
              inside = M.side(f[0], f[1], f[2], M.x[i]) >= 0;
            }
            if (inside) t = s;
          }
        if (t < 0) return fail("internal: point location failed");
        for (int a : M.v[t])
          if (M.x[a] == M.x[i])
            return fail("the surface touches itself at " + place(M.x[i]) + ": edges, or an edge and a face, lie on each other there without being joined, so the solid has no thickness at that place. Move one of the features there until they overlap or have a gap");
        if (cavity(M.x[i], t) && fill_cavity(i)) hint = M.created[0];
      }
    }
    for (int i : order)
      if (M.v2t[i] < 0) return fail("internal: point " + std::to_string(i) + " could not be inserted");
    open_up(lo, hi);
    M.ball.clear();
    nfirst = int(M.x.size());
    outer = -1;
    return true;
  }
  // Nodes in the middle of the largest empty spheres, from seven times the size at their corners. Many nodes lie on such a sphere in a part of revolution, hundreds along a fillet of a
  // shaft, and any choice of the tets between them has flat ones that stop all later nodes. Here nothing has to be kept yet, so one node replaces all of them; it is so far from
  // the surface that no triangle there depends on it. Those outside go with the outside.
  static constexpr double OPEN = 2;
  void open_up(const P3& lo, const P3& hi) {
    struct Big { double r; int t; uint32_t g; bool operator<(const Big& o) const { return r != o.r ? r < o.r : t > o.t; } };
    std::priority_queue<Big> q;
    auto push = [&](int t) {
      const V4& w = M.v[t];
      const double h = std::min({M.h[w[0]], M.h[w[1]], M.h[w[2]], M.h[w[3]]});
      if (!(h > 0)) return;  // a corner of the box
      V4d& b = M.ball[t];
      double r;
      P3 o;
      if (std::isnan(b[3]) && circumcenter(M.x[w[0]], M.x[w[1]], M.x[w[2]], M.x[w[3]], o, r)) b = {o[0], o[1], o[2], r * r};
      r = std::sqrt(b[3]);
      if (r > OPEN * (h + in.growth * r) && b[0] > lo[0] && b[1] > lo[1] && b[2] > lo[2] && b[0] < hi[0] && b[1] < hi[1] && b[2] < hi[2]) q.push({r, t, M.gen[t]});
    };
    if (M.ball.empty()) M.ball.assign(M.v.size(), Mesh::NO_BALL);  // after work in parts
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t)) push(t);
    double vain = 0;  // tets looked at without success
    const double most = 2 * double(M.v.size());
    if (verbose > 1) std::fprintf(stderr, "    empty spheres: %zu\n", q.size());
    while (!q.empty()) {
      const Big b = q.top();
      q.pop();
      if (!M.alive(b.t) || M.gen[b.t] != b.g) continue;
      const P3 p{M.ball[b.t][0], M.ball[b.t][1], M.ball[b.t][2]};
      const V4 w = M.v[b.t];
      const int s = locate(p, b.t);
      cav.clear();
      if (s < 0) continue;
      if (vain > most) break;  // a surface that nearly touches itself: thousands of large cavities without a place for a node
      if (!cavity(p, s)) {
        vain += double(cav.size());
        continue;
      }
      bool free = true;  // the centre of a flat tet is not known well
      for (const V3& f : cavf)
        for (int a : f) free = free && norm(M.x[a] - p) > 0.9 * b.r;
      if (!free) {
        vain += double(cav.size());
        continue;
      }
      const int id = M.add_vertex(p, size_between(p, w));
      if (!fill_cavity(id)) {
        drop_last_vertex();
        continue;
      }
      for (size_t k = 0; k < M.created.size(); k++) push(M.created[k]);
    }
    if (verbose > 1) std::fprintf(stderr, "    %d nodes in them, %.0f tets looked at in vain, limit %.0f\n", int(M.x.size()) - nin - 8, vain, most);
  }
  std::vector<int> loose;  // vertices that are still to be inserted, in this order
  int outer = -1;          // first of the eight corners of the box around everything, while they are there
  void insert_loose() {
    M.ball.assign(M.v.size(), Mesh::NO_BALL);
    int hint = 0;
    for (int i : loose) {
      const int t = locate(M.x[i], hint);
      if (t < 0) continue;
      bool twice = false;
      for (int a : M.v[t]) twice |= M.x[a] == M.x[i];
      if (!twice && cavity(M.x[i], t) && fill_cavity(i)) hint = M.created[0];
    }
    M.ball.clear();
  }

  // ---------------------------------------------------------------------------- phase 2: surface recovery
  struct STri {
    V3 v;
    int parent;
    bool alive;
  };
  struct Few {  // a list that needs no memory of its own for two entries, the usual number
    int n = 0, a[2];
    std::vector<int> more;  // all of them, if there are more
    int* begin() { return n > 2 ? more.data() : a; }
    int* end() { return begin() + n; }
    const int* begin() const { return n > 2 ? more.data() : a; }
    const int* end() const { return begin() + n; }
    bool empty() const { return !n; }
    size_t size() const { return size_t(n); }
    int operator[](size_t i) const { return begin()[i]; }
    void push_back(int k) {
      if (n < 2) a[n] = k;
      else {
        if (n == 2) more.assign(a, a + 2);
        more.push_back(k);
      }
      n++;
    }
    void erase(int* p) {
      if (n > 2) {
        more.erase(more.begin() + (p - more.data()));
        if (n == 3) a[0] = more[0], a[1] = more[1];
      } else if (p == a) a[0] = a[1];
      n--;
    }
  };
  struct Seg {
    int parent;  // input edge index, or -1 inside an input triangle
    Few tri;
  };
  std::vector<STri> stri;
  std::unordered_map<uint64_t, Seg, HashU64> segs;
  bool listed = false;  // segs is there
  FaceMap trimap;
  std::vector<std::array<int, 2>> inedge;
  std::set<int> bad_edge, bad_tri;
  std::vector<std::array<int, 2>> segq;
  std::vector<int> triq;
  int nsteiner = 0, max_steiner = 0;

  void link(int a, int b, int parent, int t) { seg().try_emplace(ekey(a, b), Seg{parent, {}}).first->second.tri.push_back(t); }
  void unlink(int a, int b, int t) {
    auto it = seg().find(ekey(a, b));
    if (it == seg().end()) return;
    auto& q = it->second.tri;
    q.erase(std::find(q.begin(), q.end(), t));
  }
  void add_stri(int a, int b, int c, int parent) {
    int id = int(stri.size());
    stri.push_back({{a, b, c}, parent, true});
    trimap[sorted({a, b, c})] = id;
    link(a, b, -1, id);
    link(b, c, -1, id);
    link(c, a, -1, id);
    triq.push_back(id);
  }
  void kill_stri(int t) {
    V3 w = stri[t].v;
    stri[t].alive = false;
    trimap.erase(sorted(w));
    for (int k = 0; k < 3; k++) unlink(w[k], w[(k + 1) % 3], t);
  }
  bool build_surface() {
    int nt = int(tris.size());
    stri.reserve(nt);
    trimap.reserve(nt);
    for (int t = 0; t < nt; t++) {
      V3 w = tris[t];
      if (w[0] == w[1] || w[1] == w[2] || w[0] == w[2]) return fail("degenerate triangle " + std::to_string(t));
      stri.push_back({w, t, true});
      if (auto r = trimap.try_emplace(sorted(w), t); !r.second) out.missing_tris.push_back(t), out.missing_tris.push_back(r.first->second);
    }
    // the closed surface goes along every edge equally often in both directions; edges in lists by their smaller vertex
    std::vector<int> begin(nin + 1, 0);
    for (int t = 0; t < ntri; t++)
      for (int k = 0; k < 3; k++) begin[std::min(tris[t][k], tris[t][(k + 1) % 3])]++;
    int sum = 0;
    for (int& b : begin) sum += b, b = sum;
    std::vector<std::pair<int, int>> way(sum);  // other vertex, direction
    for (int t = 0; t < ntri; t++)
      for (int k = 0; k < 3; k++) {
        const int a = tris[t][k], b = tris[t][(k + 1) % 3];
        way[--begin[std::min(a, b)]] = {std::max(a, b), a < b ? 1 : -1};
      }
    int nopen = 0;
    for (int a = 0; a < nin; a++) {
      std::sort(way.begin() + begin[a], way.begin() + begin[a + 1]);
      for (int i = begin[a], j; i < begin[a + 1]; i = j) {
        int balance = 0;
        for (j = i; j < begin[a + 1] && way[j].first == way[i].first; j++) balance += way[j].second;
        if (balance) nopen++, out.missing_edges.push_back({a, way[i].first});
      }
    }
    if (!out.missing_tris.empty()) return fail(std::to_string(out.missing_tris.size() / 2) + " triangles of the surface are there twice");
    if (nopen) return fail("surface is not closed and consistently oriented: " + std::to_string(nopen) + " bad edges");
    for (auto [a, b] : in.lines)
      if (a == b) return fail("degenerate line at node " + std::to_string(a));
    return true;
  }
  // The edges of the surface and the lines, made when something asks for them first: often nothing does.
  std::unordered_map<uint64_t, Seg, HashU64>& seg() {
    if (listed) return segs;
    listed = true;
    segs.reserve(3 * tris.size() / 2 + in.lines.size());
    for (int t = 0; t < int(tris.size()); t++)
      for (int k = 0; k < 3; k++) {
        const int a = tris[t][k], b = tris[t][(k + 1) % 3];
        auto r = segs.try_emplace(ekey(a, b), Seg{int(inedge.size()), {}});
        if (r.second) inedge.push_back({std::min(a, b), std::max(a, b)});
        r.first->second.tri.push_back(t);
      }
    for (auto [a, b] : in.lines)
      if (segs.try_emplace(ekey(a, b), Seg{int(inedge.size()), {}}).second) inedge.push_back({std::min(a, b), std::max(a, b)});
    return segs;
  }

  // Subdivide the surface at vertex m on segment ab.
  void split_seg(int a, int b, int m) {
    Seg s = seg()[ekey(a, b)];
    for (int id : s.tri) {
      STri T = stri[id];
      kill_stri(id);
      int k = 0;
      while (T.v[k] == a || T.v[k] == b) k++;
      int c = T.v[k], u = T.v[(k + 1) % 3], w = T.v[(k + 2) % 3];
      add_stri(c, u, m, T.parent);
      add_stri(c, m, w, T.parent);
      segq.push_back({c, m});
    }
    seg().erase(ekey(a, b));
    seg()[ekey(a, m)].parent = s.parent;
    seg()[ekey(m, b)].parent = s.parent;
    segq.push_back({a, m});
    segq.push_back({m, b});
  }
  void split_tri(int t, int m) {
    STri T = stri[t];
    kill_stri(t);
    for (int k = 0; k < 3; k++) {
      add_stri(T.v[k], T.v[(k + 1) % 3], m, T.parent);
      segq.push_back({T.v[k], m});
    }
  }

  // Mesh entities crossed by segment ab, in order.
  struct Cross {
    int n;  // 2: edge, 3: face
    V3 v;
    int t;  // a tet that contains it
  };
  enum { DONE, STUCK, BLOCKED, SPLIT };
  const char* why = "";  // last reason for BLOCKED
  int nflat_fail = 0, nlimit_fail = 0;
  // Worth another try? Almost flat tets and the rounding of the Steiner points depend on the insertion order. Without
  // Steiner points, a segment blocked by the surface means that the surface intersects itself. The value is the cost
  // of the failure in attempts, 0 for a definite failure.
  int unlucky() const { return intersecting ? 0 : nlimit_fail ? 3 : nflat_fail || (nsteiner && !bad_edge.empty()) || (nsteiner && !bad_tri.empty()) ? 1 : 0; }
  void count_failure() {
    nflat_fail += std::string(why) == "flat tets";
    nlimit_fail += std::string(why) == "the limit on Steiner points";
    blockers.insert(block.begin(), block.end());
  }
  std::set<int> block, blockers;  // input triangles in the way: of the last try, and of those given up
  int blocked(const char* w) {
    why = w;
    block.clear();
    return BLOCKED;
  }
  int blocked_by_tri(int t) {
    blocked("a surface triangle");
    block = {stri[t].parent};
    return BLOCKED;
  }
  int blocked_by_seg(uint64_t k) {
    blocked("a surface edge");
    for (int t : seg().at(k).tri) block.insert(stri[t].parent);
    return BLOCKED;
  }
  std::vector<int> tmp, tmp2, rt, rp;

  // Exit of line ab from tet t: number of vertices of the exit entity (0: none)
  int exit_of(int t, int a, int b, V3& e, int& through) {
    const V4& w = M.v[t];
    int s[4][4];
    for (auto& ed : E) {
      int i = ed[0], j = ed[1];
      int o = (w[i] == a || w[i] == b || w[j] == a || w[j] == b) ? 0 : M.side(a, b, w[i], w[j]);
      s[i][j] = o;
      s[j][i] = -o;
    }
    for (int i = 0; i < 4; i++) {
      // looking along ab, a face whose inner side is where we come from appears clockwise
      int z = 0, neg = 0, zi = -1, nz = -1;
      for (int k = 0; k < 3; k++) {
        int o = s[F[i][k]][F[i][(k + 1) % 3]];
        if (o == 0) z++, zi = k;
        else if (o < 0) neg++, nz = k;
      }
      if (neg == 0 || neg + z != 3) continue;
      V3 f = M.face(t, i);
      through = i;
      if (z == 0) {
        e = f;
        return 3;
      }
      if (z == 1) {
        e = {f[zi], f[(zi + 1) % 3], -1};
        return 2;
      }
      e = {f[(nz + 2) % 3], -1, -1};
      return 1;
    }
    return 0;
  }
  int pipe(int a, int b, std::vector<Cross>& C) {
    C.clear();
    V3 e;
    int thr = -1, n = 0, cur = -1;
    M.star(a, tmp);
    for (int t : tmp)
      if (M.find(t, b) >= 0) return DONE;
    for (int t : tmp) {
      n = exit_of(t, a, b, e, thr);
      if (n == 0 || (n == 1 && e[0] == a)) {
        n = 0;
        continue;
      }
      if (n == 2 && (e[0] == a || e[1] == a)) {
        n = 0;
        continue;
      }
      cur = t;
      break;
    }
    if (n == 0) return blocked("a node");
    for (int guard = 0; guard < 100000; guard++) {
      if (n == 1) return e[0] == b ? DONE : blocked("a node");
      C.push_back({n, e, cur});
      if (n == 3) {
        int nn = M.nb[cur][thr];
        if (nn < 0) return blocked("a node");
        cur = nn >> 2;
        if (M.find(cur, b) >= 0) return DONE;
        n = exit_of(cur, a, b, e, thr);
        if (n == 0) return blocked("a node");
      } else {
        int u = e[0], w = e[1];
        M.ring(cur, u, w, tmp, tmp2);
        n = 0;
        for (int t : tmp)
          if (M.find(t, b) >= 0) return DONE;
        for (int t : tmp) {
          n = exit_of(t, a, b, e, thr);
          bool same = n == 0 || (n == 1 && (e[0] == u || e[0] == w)) ||
                      (n == 2 && ((e[0] == u && e[1] == w) || (e[0] == w && e[1] == u)));
          if (!same) {
            cur = t;
            break;
          }
          n = 0;
        }
        if (n == 0) return blocked("a node");
      }
    }
    return blocked("a node");
  }

  // segment ab pierces the interior of triangle xyz
  bool pierces(int a, int b, int x, int y, int z) const {
    if (a == x || a == y || a == z || b == x || b == y || b == z) return false;
    int sa = M.side(x, y, z, a);
    if (sa == 0) return false;
    if (M.side(x, y, z, b) != -sa) return false;
    int o = M.side(a, b, x, y);
    return o != 0 && M.side(a, b, y, z) == o && M.side(a, b, z, x) == o;
  }
  // segments ab and pq cross at an interior point of both; r1, r2 are used as off-plane reference
  bool edges_cross(int a, int b, int p, int q, int r1, int r2) const {
    if (a == p || a == q || b == p || b == q) return false;
    if (M.side(a, b, p, q) != 0) return false;
    int r = r1;
    if (r == a || r == b || M.side(a, b, p, r) == 0) r = r2;
    if (r == a || r == b) return true;
    int s1 = M.side(a, b, r, p), s2 = M.side(a, b, r, q), s3 = M.side(p, q, r, a), s4 = M.side(p, q, r, b);
    return s1 * s2 < 0 && s3 * s4 < 0;
  }

  RingDP dp;
  std::vector<V3> dptri;
  // Remove edge uv; the ring is retriangulated with total cost < limit. seg-mode: cost = crossings with segment ab.
  // tri-mode (c >= 0): cost = number of new edges that cross triangle abc.
  bool remove_edge(int t, int u, int v, int a, int b, int c, double limit) {
    if (seg().count(ekey(u, v))) return false;
    if (!M.ring(t, u, v, rt, rp)) return false;
    int n = int(rp.size());
    if (n < 3 || n > 24) return false;
    auto tri = [&](int i, int k, int j, double& cost, double& q) {
      V4 t1{rp[i], rp[k], rp[j], v}, t2{rp[i], rp[j], rp[k], u};
      if (!M.positive(t1) || !M.positive(t2)) return false;
      q = std::min(M.q(t1), M.q(t2));
      cost = c < 0 ? pierces(a, b, rp[i], rp[k], rp[j]) : 0;
      return true;
    };
    auto chord = [&](int i, int j) {
      if (c >= 0) return double(meets_tri(rp[i], rp[j], a, b, c));
      return double(pierces(a, b, u, rp[i], rp[j]) + pierces(a, b, v, rp[i], rp[j]) +
                    edges_cross(a, b, rp[i], rp[j], u, v));
    };
    RingDP::Val best;
    if (!dp.solve(n, tri, chord, dptri, best) || best.cost >= limit) return false;
    nw.clear();
    for (auto& d : dptri) {
      nw.push_back({rp[d[0]], rp[d[1]], rp[d[2]], v});
      nw.push_back({rp[d[0]], rp[d[2]], rp[d[1]], u});
    }
    return M.replace(rt, nw);
  }
  // Remove edge uv after shrinking its ring with flips of the faces and edges next to it.
  bool remove_edge_deep(int t, int u, int v, int a, int b, int c, double limit) {
    if (seg().count(ekey(u, v))) return false;
    if (remove_edge(t, u, v, a, b, c, limit)) return true;
    for (int guard = 0; guard < 24; guard++) {
      if (!M.ring(t, u, v, rt, rp)) return false;
      const std::vector<int> R = rt, Q = rp;
      int n = int(Q.size());
      if (n <= 3) return false;
      bool moved = false;
      for (int k = 0; k < n && !moved; k++) {
        int s = R[k], p = Q[k], q = Q[(k + 1) % n];
        moved = flip23(s, M.find(s, q), a, b, 1);  // face u v p
        if (!moved) moved = remove_edge(s, u, p, a, b, c, 1);
        if (!moved) moved = remove_edge(s, v, p, a, b, c, 1);
      }
      if (!moved) return false;
      t = M.tet_with_edge(u, v);
      if (t < 0) return true;
      if (remove_edge(t, u, v, a, b, c, limit)) return true;
      M.ring(t, u, v, rt, rp);
      if (int(rp.size()) >= n) return false;
    }
    return false;
  }
  // edge pq meets the closed triangle abc other than at a common vertex (coplanar edges are not counted)
  bool meets_tri(int p, int q, int a, int b, int c) const {
    if (p == a || p == b || p == c || q == a || q == b || q == c) return false;
    int sp = M.side(a, b, c, p), sq = M.side(a, b, c, q);
    if (sp * sq >= 0) return false;
    int o1 = M.side(p, q, a, b), o2 = M.side(p, q, b, c), o3 = M.side(p, q, c, a);
    return (o1 >= 0 && o2 >= 0 && o3 >= 0) || (o1 <= 0 && o2 <= 0 && o3 <= 0);
  }
  bool flip23(int t, int i, int a, int b, double limit) {
    int n = M.nb[t][i];
    if (n < 0) return false;
    V3 f = M.face(t, i);
    if (trimap.count(sorted(f))) return false;
    int d = M.v[t][i], e = M.v[n >> 2][n & 3];
    nw.clear();
    double cost = 0;
    for (int k = 0; k < 3; k++) {
      int p = f[k], q = f[(k + 1) % 3];
      V4 w{e, d, p, q};
      if (!M.positive(w)) return false;
      nw.push_back(w);
      cost += pierces(a, b, d, e, p);
    }
    cost += edges_cross(a, b, d, e, f[0], f[1]);
    if (cost >= limit) return false;
    tmp2.assign({t, n >> 2});
    return M.replace(tmp2, nw);
  }

  // a removed tet keeps three of its vertices, so it has to be excluded explicitly
  bool has_face(const Cross& c) const {
    return M.alive(c.t) && M.find(c.t, c.v[0]) >= 0 && M.find(c.t, c.v[1]) >= 0 && (c.n == 2 || M.find(c.t, c.v[2]) >= 0);
  }
  std::vector<Cross> C;
  int recover_seg(int a, int b, int level) {
    int side_moves = level == 0 ? 0 : 12 * level;
    for (int it = 0; it < 400; it++) {
      int st = pipe(a, b, C);
      if (st != DONE) return st;
      if (C.empty()) return DONE;
      bool moved = false;
      int m = int(C.size()), r = rng.below(m);
      for (int pass = 0; pass < 2 && !moved; pass++) {
        double extra = pass;  // second pass: sideways moves
        if (pass == 1 && side_moves-- <= 0) break;
        for (int k = 0; k < m && !moved; k++) {
          const Cross c = C[(r + k) % m];
          if (!has_face(c)) {  // a failed attempt has changed the mesh here
            moved = true;
            break;
          }
          int ne = c.n == 2 ? 1 : 3, r2 = rng.below(ne);
          for (int j = 0; j < ne && !moved && has_face(c); j++) {
            int u = c.v[(j + r2) % ne], v = c.v[((j + r2) % ne + 1) % c.n];
            int have = 0;
            for (const Cross& o : C) {
              bool hu = false, hv = false;
              for (int l = 0; l < o.n; l++) hu |= o.v[l] == u, hv |= o.v[l] == v;
              have += hu && hv;
            }
            moved = remove_edge_deep(c.t, u, v, a, b, -1, have + extra);
          }
          if (!moved && c.n == 3 && has_face(c)) {
            int i = 0;
            while (M.v[c.t][i] == c.v[0] || M.v[c.t][i] == c.v[1] || M.v[c.t][i] == c.v[2]) i++;
            moved = flip23(c.t, i, a, b, 1 + extra);
          }
        }
      }
      if (!moved) return STUCK;
    }
    return STUCK;
  }

  // Put vertex m into the cavity made of tets `base`, grown until all its faces see m. Fails if a surface triangle
  // or edge or a vertex would be lost.
  bool insert_grown(const std::vector<int>& base, int m) {
    int st = M.new_stamp();
    cav = base;
    for (int t : cav) M.mark[t] = st;
    for (size_t k = 0; k < cav.size(); k++) {
      if (cav.size() > 200) return false;
      for (int i = 0; i < 4; i++) {
        int n = M.nb[cav[k]][i];
        if (n >= 0 && M.mark[n >> 2] == st) {
          if (trimap.count(sorted(M.face(cav[k], i)))) return false;
          continue;
        }
        V3 f = M.face(cav[k], i);
        if (M.side(f[0], f[1], f[2], m) > 0) continue;
        if (n < 0 || trimap.count(sorted(f))) return false;
        M.mark[n >> 2] = st;
        cav.push_back(n >> 2);
      }
    }
    std::set<uint64_t> kept;
    std::set<int> keptv;
    cavf.clear();
    cavn.clear();
    seen = false;
    for (int t : cav)
      for (int i = 0; i < 4; i++) {
        int n = M.nb[t][i];
        if (n >= 0 && M.mark[n >> 2] == st) continue;
        V3 f = M.face(t, i);
        cavf.push_back(f);
        cavn.push_back(n);
        for (int k = 0; k < 3; k++) kept.insert(ekey(f[k], f[(k + 1) % 3])), keptv.insert(f[k]);
      }
    for (int t : cav) {
      for (int a : M.v[t])
        if (!keptv.count(a)) return false;
      for (auto& e : E) {
        uint64_t k = ekey(M.v[t][e[0]], M.v[t][e[1]]);
        if (!kept.count(k) && seg().count(k)) return false;
      }
    }
    return fill_cavity(m);
  }
  // Vertex m in the cavity `base`: at its place, or else moved by a tiny amount. It will leave the surface later on,
  // so it does not need to be exactly there; this helps where nearly coplanar nodes form almost flat tets.
  bool insert_near(const std::vector<int>& base, int m, double len) {
    P3 p = M.x[m];
    if (insert_grown(base, m)) return true;
    for (double e : {1e-12, 1e-9, 1e-7, 1e-5, 1e-3})
      for (int k = 0; k < 6; k++) {
        for (int c = 0; c < 3; c++) M.x[m][c] = p[c] + e * len * (rng.below(2001) - 1000) * 1e-3;
        if (insert_grown(base, m)) return true;
      }
    M.x[m] = p;
    return false;
  }
  int drop_last_vertex() {
    M.x.pop_back();
    M.h.pop_back();
    M.v2t.pop_back();
    return -1;
  }
  // Steiner point where ab crosses the mesh; C must hold the current pipe.
  // A few points per input edge or triangle are enough, or else they breed new trouble between nearly coplanar nodes.
  static constexpr int MAX_LOCAL = 40;
  std::unordered_map<int, int> nlocal;  // by triangle, or -1 - edge
  int steiner_seg(int a, int b) {
    const Seg& sg = seg().at(ekey(a, b));
    if (nsteiner >= max_steiner || ++nlocal[sg.parent >= 0 ? -1 - sg.parent : stri[sg.tri[0]].parent] > MAX_LOCAL)
      return blocked("the limit on Steiner points");
    P3 A = M.x[a], B = M.x[b], d = B - A;
    double L = dot(d, d);
    std::vector<std::pair<double, int>> cand;
    std::vector<P3> pos(C.size());
    for (int k = 0; k < int(C.size()); k++) {
      const Cross& c = C[k];
      P3 u = M.x[c.v[0]], p;
      if (c.n == 2) {
        P3 e = M.x[c.v[1]] - u, r = A - u;
        double ee = dot(e, e), de = dot(d, e), dn = L * ee - de * de;
        double s = dn > 0 ? (L * dot(e, r) - de * dot(d, r)) / dn : 0.5;
        p = u + std::min(1.0, std::max(0.0, s)) * e;
      } else {
        P3 nrm = cross(M.x[c.v[1]] - u, M.x[c.v[2]] - u);
        double sa = dot(nrm, A - u), sb = dot(nrm, B - u);
        p = A + (sa != sb ? sa / (sa - sb) : 0.5) * d;
      }
      pos[k] = p;
      cand.push_back({std::fabs(dot(p - A, d) / L - 0.5), k});
    }
    std::sort(cand.begin(), cand.end());
    for (auto& [w, k] : cand) {
      const Cross c = C[k];
      if (c.n == 2 && seg().count(ekey(c.v[0], c.v[1]))) return blocked_by_seg(ekey(c.v[0], c.v[1]));
      if (c.n == 3)
        if (auto it = trimap.find(sorted(c.v)); it != trimap.end()) return blocked_by_tri(it->second);
      double s = dot(pos[k] - A, d) / L;
      int m = M.add_vertex(pos[k], (1 - s) * M.h[a] + s * M.h[b]);
      if (c.n == 2) {
        M.ring(c.t, c.v[0], c.v[1], rt, rp);
        tmp2 = rt;
      } else {
        int i = 0;
        while (M.v[c.t][i] == c.v[0] || M.v[c.t][i] == c.v[1] || M.v[c.t][i] == c.v[2]) i++;
        tmp2.assign({c.t, M.nb[c.t][i] >> 2});
      }
      bool ok = insert_near(tmp2, m, std::sqrt(L));
      if (!ok) {
        drop_last_vertex();
        continue;
      }
      nsteiner++;
      split_seg(a, b, m);
      return SPLIT;
    }
    std::vector<int> all;
    for (auto& c : C) {
      M.ring(c.t, c.v[0], c.v[1], rt, rp);
      if (c.n == 2) all.insert(all.end(), rt.begin(), rt.end());
      else all.push_back(c.t);
    }
    std::sort(all.begin(), all.end());
    all.erase(std::unique(all.begin(), all.end()), all.end());
    for (double s : {0.5, 0.4, 0.6, 0.25, 0.75}) {
      int m = M.add_vertex(A + s * d, (1 - s) * M.h[a] + s * M.h[b]);
      if (insert_near(all, m, std::sqrt(L))) {
        nsteiner++;
        split_seg(a, b, m);
        return SPLIT;
      }
      drop_last_vertex();
    }
    return blocked("flat tets");
  }

  // The mesh edge that crosses triangle abc (edges present) next to side ab. DONE if the triangle exists.
  int crossing(int a, int b, int c, int& t, int& p, int& q) {
    int s = M.tet_with_edge(a, b);
    if (s < 0) return blocked("a node");
    if (!M.ring(s, a, b, rt, rp)) return blocked("a node");
    int n = int(rp.size());
    for (int i = 0; i < n; i++)
      if (rp[i] == c) return DONE;
    for (int i = 0; i < n; i++) {
      p = rp[i], q = rp[(i + 1) % n], t = rt[i];
      if (M.side(a, b, p, c) > 0 && M.side(a, b, c, q) > 0) return STUCK;
    }
    return blocked("a node");
  }
  int recover_tri(int id, int level) {
    V3 w = stri[id].v;
    int side_moves = level == 0 ? 0 : 12 * level;
    for (int it = 0; it < 400; it++) {
      bool moved = false;
      for (int pass = 0; pass < 2 && !moved; pass++) {
        if (pass == 1 && side_moves-- <= 0) break;
        int r = rng.below(3);
        for (int k = 0; k < 3 && !moved; k++) {
          int a = w[(k + r) % 3], b = w[(k + r + 1) % 3], c = w[(k + r + 2) % 3], t, p, q;
          int st = crossing(a, b, c, t, p, q);
          if (st != STUCK) return st;
          if (seg().count(ekey(p, q))) return blocked_by_seg(ekey(p, q));
          moved = remove_edge_deep(t, p, q, a, b, c, pass ? 2 : 1);
          if (!moved && crossing(a, b, c, t, p, q) != STUCK) {
            moved = true;  // the mesh changed: start again
            break;
          }
          if (!moved && pass) {  // a face next to the crossing edge may shorten its ring
            M.ring(t, p, q, rt, rp);
            std::vector<int> R = rt;
            for (int s : R) {
              if (moved) break;
              int i = M.find(s, p), j = M.find(s, q);
              for (int l = 0; l < 4 && !moved; l++)
                if (l != i && l != j) moved = flip23(s, l, a, b, 1);
            }
          }
        }
      }
      if (!moved) return STUCK;
    }
    return STUCK;
  }
  int steiner_tri(int id) {
    if (nsteiner >= max_steiner || ++nlocal[stri[id].parent] > MAX_LOCAL) return blocked("the limit on Steiner points");
    V3 w = stri[id].v;
    P3 A = M.x[w[0]], n = cross(M.x[w[1]] - A, M.x[w[2]] - A);
    P3 g = (1.0 / 3) * (A + M.x[w[1]] + M.x[w[2]]);
    struct Cd {
      double d;
      int t, p, q;
      P3 x;
    };
    std::vector<Cd> cd;
    for (int k = 0; k < 3; k++) {
      int t, p, q, st = crossing(w[k], w[(k + 1) % 3], w[(k + 2) % 3], t, p, q);
      if (st != STUCK) return st;
      if (seg().count(ekey(p, q))) return blocked_by_seg(ekey(p, q));
      double sp = dot(n, M.x[p] - A), sq = dot(n, M.x[q] - A);
      double s = sp != sq ? sp / (sp - sq) : 0.5;
      P3 x = M.x[p] + std::min(1.0, std::max(0.0, s)) * (M.x[q] - M.x[p]);
      cd.push_back({norm(x - g), t, p, q, x});
    }
    std::sort(cd.begin(), cd.end(), [](const Cd& a, const Cd& b) { return a.d < b.d; });
    for (auto& c : cd) {
      int m = M.add_vertex(c.x, (M.h[w[0]] + M.h[w[1]] + M.h[w[2]]) / 3);
      M.ring(c.t, c.p, c.q, rt, rp);
      tmp2 = rt;
      if (!insert_near(tmp2, m, std::sqrt(norm(n)))) {
        drop_last_vertex();
        continue;
      }
      nsteiner++;
      split_tri(id, m);
      return SPLIT;
    }
    return blocked("flat tets");
  }

  void give_up_seg(int a, int b) {
    const Seg& s = seg()[ekey(a, b)];
    if (s.parent >= 0) bad_edge.insert(s.parent);
    else
      for (int t : s.tri) bad_tri.insert(stri[t].parent);
  }

  // Input triangles that cut through each other (exact; coplanar ones that overlap are not found). Sweep along x.
  bool intersecting = false;
  bool self_intersects() {
    struct Box {
      P3 lo, hi;
      int t;
    };
    std::vector<Box> B;
    for (int t = 0; t < int(tris.size()); t++) {
      Box b{{1e300, 1e300, 1e300}, {-1e300, -1e300, -1e300}, t};
      for (int a : tris[t])
        for (int k = 0; k < 3; k++) b.lo[k] = std::min(b.lo[k], M.x[a][k]), b.hi[k] = std::max(b.hi[k], M.x[a][k]);
      B.push_back(b);
    }
    std::sort(B.begin(), B.end(), [](const Box& a, const Box& b) { return a.lo[0] < b.lo[0] || (a.lo[0] == b.lo[0] && a.t < b.t); });
    std::set<int> hit;
    for (size_t i = 0; i < B.size(); i++)
      for (size_t j = i + 1; j < B.size() && B[j].lo[0] <= B[i].hi[0]; j++) {
        if (B[j].lo[1] > B[i].hi[1] || B[i].lo[1] > B[j].hi[1] || B[j].lo[2] > B[i].hi[2] || B[i].lo[2] > B[j].hi[2]) continue;
        const V3 &p = tris[B[i].t], &q = tris[B[j].t];
        bool x = false;
        for (int k = 0; k < 3 && !x; k++)
          x = pierces(p[k], p[(k + 1) % 3], q[0], q[1], q[2]) || pierces(q[k], q[(k + 1) % 3], p[0], p[1], p[2]);
        if (x) hit.insert(B[i].t), hit.insert(B[j].t);
      }
    if (hit.empty()) return false;
    bad_edge.clear();
    bad_tri = hit;
    blockers.clear();
    intersecting = true;
    return true;
  }
  // Number in stri of every face of the tets, -1 for faces that are not on the surface
  std::vector<V4> faces_on_surface() const {
    const int nt = int(M.v.size()), CHUNK = 1 << 15;
    std::vector<V4> r(nt, {-1, -1, -1, -1});
    auto each = [&](auto f) {
      parallel((nt + CHUNK - 1) / CHUNK, [&](size_t c) {
        for (int t = int(c) * CHUNK; t < std::min(nt, int(c + 1) * CHUNK); t++)
          if (M.alive(t))
            for (int i = 0; i < 4; i++) f(t, i, M.nb[t][i]);
      });
    };
    each([&](int t, int i, int n) {  // one of the two sides asks
      if (n > 4 * t) return;
      auto it = trimap.find(sorted(M.face(t, i)));
      if (it != trimap.end()) r[t][i] = it->second;
    });
    each([&](int t, int i, int n) {
      if (n > 4 * t) r[t][i] = r[n >> 2][n & 3];
    });
    return r;
  }

  std::vector<V4> on;  // faces_on_surface
  bool recover() {
    bool looked = false;
    const char* cut = "the surface intersects itself, or is too coarse next to another part of it";
    max_steiner = 500 + nin / 4;
    // nearly all triangles are there, and with them their edges
    std::vector<char> there(stri.size(), 0);
    on = faces_on_surface();
    for (const V4& f : on)
      for (int k : f)
        if (k >= 0) there[k] = 1;
    for (int t = 0; t < int(stri.size()); t++)
      if (!there[t]) triq.push_back(t);
    if (!triq.empty() || !in.lines.empty()) {
      seg();
      for (auto& e : inedge) {
        const Seg& s = seg().at(ekey(e[0], e[1]));
        if (std::none_of(s.tri.begin(), s.tri.end(), [&](int t) { return there[t]; })) segq.push_back(e);
      }
    }
    if (triq.empty() && segq.empty()) return true;
    on.clear();
    size_t initial = segq.size();
    // flips only, with increasing effort
    for (int level = 0; level < 3 && !segq.empty(); level++) {
      std::vector<std::array<int, 2>> rest;
      for (auto& e : segq)
        if (recover_seg(e[0], e[1], level) != DONE) rest.push_back(e);
      segq.swap(rest);
      if (verbose) std::fprintf(stderr, "    edges: %zu of %zu left after flips, level %d\n", segq.size(), initial, level);
    }
    bool first = true;
    size_t budget = 50 * (stri.size() + 1000);
    std::vector<std::array<int, 2>> later;  // blocked by flat tets: try again when the others are done
    int retries = 0;
    while (!segq.empty() || !triq.empty() || !later.empty()) {
      if (segq.empty() && !later.empty()) {
        segq.swap(later);
        retries++;
        for (int t = 0; t < int(M.v.size()); t++)
          if (M.alive(t) && M.q(M.v[t]) < FLAT) dig(t, sin2(5));
      }
      if (!looked && (nsteiner > 20 || !blockers.empty())) {
        looked = true;
        if (self_intersects()) return report_missing(cut);
      }
      if (nlimit_fail) break;  // hopeless with this order of insertion
      if (budget-- == 0) return fail("surface recovery did not converge");
      if (!segq.empty()) {
        auto e = segq.back();
        segq.pop_back();
        if (!seg().count(ekey(e[0], e[1]))) continue;
        int st = recover_seg(e[0], e[1], 1);
        if (st == STUCK) {
          st = pipe(e[0], e[1], C);
          if (st == DONE && !C.empty()) st = steiner_seg(e[0], e[1]);
        }
        if (st == BLOCKED && retries < 5 && std::string(why) == "flat tets") {
          later.push_back(e);
          continue;
        }
        if (st == BLOCKED) {
          if (verbose > 1) std::fprintf(stderr, "    segment %d %d blocked by %s\n", e[0], e[1], why);
          count_failure();
          give_up_seg(e[0], e[1]);
        }
        continue;
      }
      if (first) {
        first = false;
        if (!bad_edge.empty()) break;
        for (int level = 0; level < 3; level++) {
          std::vector<int> rest;
          for (int t : triq)
            if (stri[t].alive && recover_tri(t, level) != DONE) rest.push_back(t);
          triq.swap(rest);
          if (verbose) std::fprintf(stderr, "    faces: %zu of %zu left after flips, level %d\n", triq.size(), stri.size(), level);
        }
        continue;
      }
      int t = triq.back();
      triq.pop_back();
      if (!stri[t].alive) continue;
      int st = recover_tri(t, 1);
      if (st == STUCK) st = steiner_tri(t);
      if (st == BLOCKED) {
        if (verbose > 1) std::fprintf(stderr, "    triangle %d blocked by %s\n", stri[t].parent, why);
        count_failure();
        bad_tri.insert(stri[t].parent);
      }
    }
    if (verbose) std::fprintf(stderr, "    Steiner points on the surface: %d\n", nsteiner);
    if (!looked && !(bad_edge.empty() && bad_tri.empty()) && self_intersects()) return report_missing(cut);
    return report_missing("surface recovery failed (self-intersecting or too coarse surface?)");
  }
  bool report_missing(const char* msg) {
    if (bad_edge.empty() && bad_tri.empty()) return true;
    for (int e : bad_edge) out.missing_edges.push_back(inedge[e]);
    for (int t : bad_tri) out.missing_tris.push_back(t);
    out.blocking_tris.assign(blockers.begin(), blockers.end());
    return fail(std::string(msg) + ": " + std::to_string(bad_edge.size()) + " edges, " +
                std::to_string(bad_tri.size()) + " triangles");
  }

  // ---------------------------------------------------------------------------- phase 3: colouring
  bool carve() {
    int nt = int(M.v.size());
    std::vector<int> comp(nt, -1);
    std::vector<int> colour;  // -1 unknown, 0 outside, 1 inside
    std::vector<int> st;
    std::vector<char> seen(stri.size(), 0);
    if (on.empty()) on = faces_on_surface();  // else known since the recovery, which had nothing to do
    std::vector<std::array<char, 4>> surf(nt, {0, 0, 0, 0});
    for (int t = 0; t < nt; t++)
      for (int i = 0; i < 4; i++)
        if (on[t][i] >= 0) surf[t][i] = stri[on[t][i]].parent < ntri ? 1 : 2, seen[on[t][i]] = 1;
    for (int k = 0; k < int(stri.size()); k++)
      if (stri[k].alive && !seen[k]) bad_tri.insert(stri[k].parent);
    if (!report_missing("internal: triangles lost")) return false;
    for (int s = 0; s < nt; s++) {
      if (!M.alive(s) || comp[s] >= 0) continue;
      int c = int(colour.size()), col = -1;
      colour.push_back(-1);
      comp[s] = c;
      st.assign(1, s);
      while (!st.empty()) {
        int t = st.back();
        st.pop_back();
        for (int i = 0; i < 4; i++) {
          int n = M.nb[t][i], side = -1;
          if (n < 0) side = 0;
          else if (surf[t][i] == 1) {
            V3 f = M.face(t, i), w = stri[on[t][i]].v;
            int k = 0;
            while (w[k] != f[0]) k++;
            side = w[(k + 1) % 3] == f[1] ? 0 : 1;  // same orientation: normal points to vertex i, so t is outside
          }
          if (side >= 0) {
            if (col >= 0 && col != side) return fail("surface orientation is inconsistent (nested or inverted shells?)");
            col = side;
          } else if (comp[n >> 2] < 0) {
            comp[n >> 2] = c;
            st.push_back(n >> 2);
          }
        }
      }
      colour[c] = col;
    }
    on = {};
    std::fill(M.v2t.begin(), M.v2t.end(), -1);
    int kept = 0;
    for (int t = 0; t < nt; t++)
      if (M.alive(t) && colour[comp[t]] == 1) {
        kept++;
        for (int i = 0; i < 4; i++) {
          M.v2t[M.v[t][i]] = t;
          if (surf[t][i] == 1) M.nb[t][i] = -1;
        }
      }
    for (int t = 0; t < nt; t++)
      if (M.alive(t) && colour[comp[t]] != 1) M.release(t);
    if (!kept) return fail("the surface encloses no material (normals pointing inwards?)");
    int inside = 0, sheet = 0;
    for (int t = 0; t < nt; t++)
      if (M.alive(t))
        for (char c : surf[t]) inside += c == 2;
    for (auto& T : stri) sheet += T.alive && T.parent >= ntri;
    if (inside != 2 * sheet) return fail("an embedded sheet is not inside the material");
    if (!in.lines.empty()) {  // every tet is asked: the star of a vertex where the surface touches itself has several parts
      size_t want = 0;
      std::unordered_set<uint64_t, HashU64> have;
      for (auto& [k, g] : seg()) want += g.tri.empty();
      for (int t = 0; t < nt; t++)
        if (M.alive(t))
          for (auto& e : E) {
            const uint64_t k = ekey(M.v[t][e[0]], M.v[t][e[1]]);
            auto it = seg().find(k);
            if (it != seg().end() && it->second.tri.empty()) have.insert(k);
          }
      if (have.size() != want) return fail("an embedded line is not inside the material");
    }
    for (int a : in.nodes)
      if (M.v2t[a] < 0) return fail("an embedded node is not inside the material");
    return true;
  }

  // A Steiner point m on the rim of a sheet or on a line has the material all around it, and there is no side to push
  // it to. It is contracted into one of its two neighbours along the segment.
  bool contract_along(int m) {
    std::vector<int> S;
    M.star(m, S);
    std::set<int> near;
    for (int t : S) near.insert(M.v[t].begin(), M.v[t].end());
    near.erase(m);
    int end[2], n = 0, parent = -1;
    for (int a : near) {
      auto it = seg().find(ekey(a, m));
      if (it == seg().end() || it->second.parent < 0) continue;
      if (n == 2) return false;
      parent = it->second.parent;
      end[n++] = a;
    }
    if (n != 2) return false;
    int best = -1;
    double bestq = 0;
    for (int k = 0; k < 2; k++) {
      double q = 1e300;
      for (int t : S) {
        if (M.find(t, end[k]) >= 0) continue;
        V4 w = M.v[t];
        w[M.find(t, m)] = end[k];
        if (!M.positive(w)) q = -1;
        else q = std::min(q, M.q(w));
      }
      if (q >= 0 && (best < 0 || q > bestq)) best = k, bestq = q;
    }
    if (best < 0) return false;
    int p = end[best], o = end[1 - best];
    // the faces of the surface around m must keep apart
    std::set<int> T;
    for (int a : near) {
      auto it = seg().find(ekey(a, m));
      if (it != seg().end()) T.insert(it->second.tri.begin(), it->second.tri.end());
    }
    for (int t : T) {
      V3 w = stri[t].v;
      if (std::count(w.begin(), w.end(), p)) continue;
      std::replace(w.begin(), w.end(), m, p);
      if (trimap.count(sorted(w))) return false;
    }
    nw.clear();
    for (int t : S) {
      if (M.find(t, p) >= 0) continue;
      nw.push_back(M.v[t]);
      std::replace(nw.back().begin(), nw.back().end(), m, p);
    }
    if (!M.replace(S, nw)) return false;
    M.v2t[m] = -1;
    for (int t : T) {
      STri old = stri[t];
      kill_stri(t);
      if (std::count(old.v.begin(), old.v.end(), p)) continue;
      std::replace(old.v.begin(), old.v.end(), m, p);
      add_stri(old.v[0], old.v[1], old.v[2], old.parent);
    }
    for (int a : near) seg().erase(ekey(a, m));
    seg().try_emplace(ekey(p, o), Seg{parent, {}}).first->second.parent = parent;
    return true;
  }
  bool contract_rims() {
    if (tris.size() == in.tris.size() && in.lines.empty()) return true;
    std::vector<int> todo, S;
    for (int m = nfirst; m < int(M.x.size()); m++) {
      M.star(m, S);
      bool inside = !S.empty();
      for (int t : S)
        for (int i = 0; i < 4; i++) inside = inside && (M.v[t][i] == m || M.nb[t][i] >= 0);
      if (inside) todo.push_back(m);
    }
    for (size_t before = todo.size() + 1; !todo.empty() && todo.size() < before;) {
      before = todo.size();
      todo.erase(std::remove_if(todo.begin(), todo.end(), [&](int m) { return contract_along(m); }), todo.end());
    }
    // those that are left are fine unless they lie on a rim or on a line
    for (int m : todo) {
      int rim = -1;
      for (auto& T : stri)
        if (T.alive)
          for (int k = 0; k < 3; k++)
            if (T.v[k] == m)
              for (int j : {(k + 1) % 3, (k + 2) % 3})
                if (seg().at(ekey(m, T.v[j])).tri.size() == 1) rim = T.parent;
      if (rim >= 0) bad_tri.insert(rim);
    }
    if (!in.lines.empty())
      for (auto& [k, g] : seg())
        if (g.tri.empty() && (int(k >> 32) >= nin || int(k & 0xffffffffu) >= nin)) bad_edge.insert(g.parent);
    if (!bad_edge.empty() || !bad_tri.empty()) nflat_fail++;
    return report_missing("Steiner points on the rim of embedded sheets could not be removed");
  }
  // Cut the mesh along the sheets.
  void slit() {
    base.assign(M.x.size(), -1);
    for (int i = 0; i < nin; i++) base[i] = i;
    std::vector<int> todo;
    for (auto& T : stri)
      if (T.alive && T.parent >= ntri) todo.insert(todo.end(), T.v.begin(), T.v.end());
    std::sort(todo.begin(), todo.end());
    todo.erase(std::unique(todo.begin(), todo.end()), todo.end());
    if (!todo.empty())
      for (int t = 0; t < int(M.v.size()); t++)
        if (M.alive(t))
          for (int i = 0; i < 4; i++) {
            if (M.nb[t][i] < 0) continue;
            auto it = trimap.find(sorted(M.face(t, i)));
            if (it != trimap.end()) M.nb[t][i] = -2;
          }
    for (auto& w : M.nb)
      for (int& n : w) n = std::max(n, -1);
    std::vector<int> all, part;
    std::vector<V4> old = M.v;
    std::unordered_map<int, std::vector<int>> at;
    for (int a : todo) at[a];
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t))
        for (int a : M.v[t]) {
          auto it = at.find(a);
          if (it != at.end()) it->second.push_back(t);
        }
    for (int a : todo) {
      std::set<int> left(at[a].begin(), at[a].end());
      for (bool first = true; !left.empty(); first = false) {
        int id = a;
        if (!first) id = M.add_vertex(M.x[a], M.h[a]), base.push_back(base[a]);
        M.v2t[a] = *left.begin();
        M.star(a, part);
        for (int t : part) {
          left.erase(t);
          M.v[t][M.find(t, a)] = id;
        }
        M.v2t[id] = part[0];
      }
      // the vertex itself keeps its first part
      for (int t : at[a])
        if (M.find(t, a) >= 0) M.v2t[a] = t;
    }
    // triangles of both sides, with the names of the vertices there and the normal out of the material
    if (!todo.empty()) {
      FaceMap m2;
      const int ns = int(stri.size());
      for (int t = 0; t < int(M.v.size()); t++)
        if (M.alive(t))
          for (int i = 0; i < 4; i++) {
            if (M.nb[t][i] >= 0) continue;
            V3 f = M.face(t, i), g{old[t][F[i][0]], old[t][F[i][1]], old[t][F[i][2]]};
            int parent = stri[trimap.at(sorted(g))].parent;
            m2[sorted(f)] = int(stri.size());
            stri.push_back({{f[0], f[2], f[1]}, parent, true});
          }
      for (int k = 0; k < ns; k++) stri[k].alive = false;
      trimap.swap(m2);
    }
    if (!in.lines.empty())
      for (int t = 0; t < int(M.v.size()); t++)
        if (M.alive(t))
          for (auto& e : E) {
            auto it = seg().find(ekey(old[t][e[0]], old[t][e[1]]));
            if (it != seg().end() && it->second.tri.empty()) lineset.insert(ekey(M.v[t][e[0]], M.v[t][e[1]]));
          }
  }
  std::unordered_set<uint64_t, HashU64> lineset;  // embedded lines

  // ---------------------------------------------------------------------------- phase 4: Steiner points off the surface
  bool free_steiner(int m) {
    std::vector<int> S;
    M.star(m, S);
    if (S.empty()) return true;
    std::vector<V3> lf, drop, add;
    std::vector<int> cavity_tets, best_cav;
    std::vector<V3> best_lf;
    struct Group {
      int parent;
      std::unordered_map<int, int> next;
      std::vector<int> poly;
      P3 n;
    };
    std::vector<Group> G;
    double len = 1e300;
    for (int t : S) {
      int j = M.find(t, m);
      for (int a : M.face(t, j)) len = std::min(len, norm(M.x[a] - M.x[m]));
      for (int i = 0; i < 4; i++) {
        if (i == j || M.nb[t][i] >= 0) continue;
        V3 f = M.face(t, i);
        auto it = trimap.find(sorted(f));
        if (it == trimap.end()) return false;
        const STri& T = stri[it->second];
        drop.push_back(f);
        int k = 0;
        while (T.v[k] != m) k++;
        Group* g = nullptr;
        for (auto& h : G)
          if (h.parent == T.parent) g = &h;
        if (!g) {
          G.emplace_back();
          g = &G.back();
          g->parent = T.parent;
          const V3& w = tris[T.parent];
          P3 n = cross(M.x[w[1]] - M.x[w[0]], M.x[w[2]] - M.x[w[0]]);
          if (T.parent >= ntri && dot(n, cross(M.x[T.v[1]] - M.x[T.v[0]], M.x[T.v[2]] - M.x[T.v[0]])) < 0) n = -1.0 * n;  // the other side
          g->n = (1 / std::max(norm(n), 1e-300)) * n;
        }
        if (!g->next.emplace(T.v[(k + 1) % 3], T.v[(k + 2) % 3]).second) return false;
      }
    }
    if (G.empty()) return true;  // already interior
    P3 dir{0, 0, 0};
    for (auto& g : G) {
      std::set<int> tails;
      for (auto& [p, q] : g.next) tails.insert(q);
      int s = g.next.begin()->first;
      for (auto& [p, q] : g.next)
        if (!tails.count(p)) s = p;
      int c = s;
      for (size_t k = 0; k <= g.next.size(); k++) {
        g.poly.push_back(c);
        auto it = g.next.find(c);
        if (it == g.next.end() || it->second == s) break;
        c = it->second;
      }
      size_t expect = tails.count(s) ? g.next.size() : g.next.size() + 1;
      if (g.poly.size() != expect || g.poly.size() > size_t(RingDP::MAXN)) return false;
      dir = dir - g.n;
    }
    double dn = norm(dir);
    if (dn < 1e-9) return false;
    dir = (1 / dn) * dir;
    P3 x0 = M.x[m], bestx{};
    double bestq = 0, s = 0.5 * M.h[m];
    s = std::max(s, len);
    std::vector<V3> best_tri;  // new surface triangles, outward
    std::vector<V3> cur;
    std::vector<int> cur_parent, best_parent;
    int after = 0;
    for (int it = 0; it < 60 && after < 4; it++, s *= 0.5) {
      M.x[m] = x0 + s * dir;
      if (after) after++;
      double q = 1e300;
      cur.clear();
      cur_parent.clear();
      bool ok = true;
      for (auto& g : G) {
        auto& P = g.poly;
        auto tri = [&](int i, int k, int j, double& cost, double& qq) {
          V4 t{P[i], P[j], P[k], m};
          cost = 0;
          if (!M.positive(t)) return false;
          qq = M.q(t);
          return true;
        };
        RingDP::Val b;
        if (!dp.solve(int(P.size()), tri, [](int, int) { return 0.0; }, dptri, b)) {
          ok = false;
          break;
        }
        q = std::min(q, b.q);
        for (auto& d : dptri) cur.push_back({P[d[0]], P[d[1]], P[d[2]]}), cur_parent.push_back(g.parent);
      }
      if (!ok) continue;
      // star of m, grown over the faces that the new position does not see (almost flat tets under the surface)
      cavity_tets = S;
      lf.clear();
      int st = M.new_stamp();
      for (int t : S) M.mark[t] = st;
      for (size_t k = 0; k < cavity_tets.size() && ok; k++) {
        int t = cavity_tets[k];
        for (int i = 0; i < 4 && ok; i++) {
          int n = M.nb[t][i];
          if (n >= 0 && M.mark[n >> 2] == st) continue;
          V3 f = M.face(t, i);
          if (f[0] == m || f[1] == m || f[2] == m) continue;  // old surface
          if (n < 0 || M.side(f[0], f[1], f[2], m) > 0) continue;
          bool cancels = false;
          for (auto& c : cur) cancels |= sorted(c) == sorted(f);
          if (cancels) continue;
          M.mark[n >> 2] = st;
          cavity_tets.push_back(n >> 2);
          ok = cavity_tets.size() < S.size() + 60;
        }
      }
      if (!ok) continue;
      std::set<int> vs;
      for (int t : cavity_tets)
        for (int i = 0; i < 4; i++) {
          int n = M.nb[t][i];
          if (n >= 0 && M.mark[n >> 2] == st) continue;
          V3 f = M.face(t, i);
          if (f[0] == m || f[1] == m || f[2] == m) continue;
          lf.push_back(f);
          vs.insert(f.begin(), f.end());
        }
      for (int t : cavity_tets)
        for (int a : M.v[t]) ok = ok && (a == m || vs.count(a));
      if (!ok) continue;
      for (auto& f : lf) {
        bool cancels = false;
        for (auto& c : cur) cancels |= sorted(c) == sorted(f);
        if (cancels) continue;
        V4 t{f[0], f[1], f[2], m};
        if (!M.positive(t)) {
          ok = false;
          break;
        }
        q = std::min(q, M.q(t));
      }
      if (!ok) continue;
      if (!after) after = 1;
      if (best_tri.empty() || q > bestq) {
        bestq = q, bestx = M.x[m], best_tri = cur, best_parent = cur_parent;
        best_cav = cavity_tets, best_lf = lf;
      }
    }
    M.x[m] = x0;
    if (best_tri.empty()) return false;
    M.x[m] = bestx;
    nw.clear();
    std::vector<char> cancelled(best_tri.size(), 0);
    for (auto& f : best_lf) {
      bool cancels = false;
      for (size_t k = 0; k < best_tri.size(); k++)
        if (sorted(best_tri[k]) == sorted(f)) cancels = true, cancelled[k] = 1;
      if (!cancels) nw.push_back({f[0], f[1], f[2], m});
    }
    for (size_t k = 0; k < best_tri.size(); k++) {
      auto& f = best_tri[k];
      add.push_back(f);
      if (!cancelled[k]) nw.push_back({f[0], f[2], f[1], m});
    }
    if (!M.replace(best_cav, nw, &drop, &add)) {
      M.x[m] = x0;
      return false;
    }
    for (auto& f : drop) {
      auto it = trimap.find(sorted(f));
      stri[it->second].alive = false;
      trimap.erase(it);
    }
    for (size_t k = 0; k < best_tri.size(); k++) {
      trimap[sorted(best_tri[k])] = int(stri.size());
      stri.push_back({best_tri[k], best_parent[k], true});
    }
    return true;
  }
  bool free_all_steiner() {
    std::vector<int> todo;
    for (int m = nfirst; m < int(M.x.size()); m++) todo.push_back(m);
    for (int pass = 0; pass < 20 && !todo.empty(); pass++) {
      std::vector<int> rest;
      for (int m : todo)
        if (!free_steiner(m)) rest.push_back(m);
      if (rest.size() == todo.size()) break;
      todo.swap(rest);
      if (!todo.empty()) std::reverse(todo.begin(), todo.end());
    }
    if (todo.empty()) return true;
    for (auto& T : stri) {
      if (!T.alive) continue;
      for (int a : T.v)
        if (input_of(a) < 0) bad_tri.insert(T.parent);
    }
    nflat_fail++;
    return report_missing("surface Steiner points could not be removed");
  }

  // ---------------------------------------------------------------------------- phase 5: refinement
  std::vector<char> on_surface;  // fixed vertices
  bool locks = false;            // surface edges and triangles are still inside the mesh

  static double dist_to_face(const P3& p, const P3& a, const P3& b, const P3& c) {  // to the plane of the face
    P3 n = cross(b - a, c - a);
    double l = norm(n);
    return l > 0 ? std::fabs(dot(n, p - a)) / l : 0;
  }
  // false only if the ball does not meet triangle abc (test against the bounding box)
  static bool ball_reaches(const P3& p, double r, const P3& a, const P3& b, const P3& c) {
    double s = 0;
    for (int k = 0; k < 3; k++) {
      double lo = std::min({a[k], b[k], c[k]}), hi = std::max({a[k], b[k], c[k]});
      double d = std::max({0.0, lo - p[k], p[k] - hi});
      s += d * d;
    }
    return s < r * r;
  }
  // no embedded line is inside the cavity C with boundary cavf
  bool keeps_lines(const std::vector<int>& C) const {
    if (lineset.empty()) return true;
    std::set<uint64_t> in;
    for (int t : C)
      for (auto& e : E) {
        uint64_t k = ekey(M.v[t][e[0]], M.v[t][e[1]]);
        if (lineset.count(k)) in.insert(k);
      }
    if (in.empty()) return true;
    for (auto& f : cavf)
      for (int k = 0; k < 3; k++) in.erase(ekey(f[k], f[(k + 1) % 3]));
    return in.empty();
  }
  // Size wanted at p: from the vertices of tet w it grows with the distance, up to the largest size inside.
  double size_at(const P3& p, const V4& w) const {
    double s = cap;
    for (int a : w) s = std::min(s, M.h[a] + in.growth * norm(M.x[a] - p));
    return in.field ? std::min(s, in.field({p[0], p[1], p[2]})) : s;
  }
  double cap = 1e300;
  std::vector<int> ball;
  int try_insert(const P3& p, int t, double dmin, double smin) {
    touched = false;
    int s = locate(p, t);
    if (s < 0) return -1;
    const V4 w = M.v[s];
    const double hp = size_at(p, w);
    for (int a : w)
      if (norm(M.x[a] - p) < dmin * hp) return -1;
    if (!cavity(p, s) || touched || !keeps_lines(cav)) return -1;
    for (const V3& f : cavf)
      for (int a : f)
        if (norm(M.x[a] - p) < dmin * hp) return -1;
    for (int c : cav)
      for (int i = 0; i < 4; i++)
        if (M.nb[c][i] < 0) {
          V3 f = M.face(c, i);
          if (dist_to_face(p, M.x[f[0]], M.x[f[1]], M.x[f[2]]) < smin * hp) return -1;
        }
    // The next node is a corner of the cavity as long as the mesh is Delaunay, which it is not next to the recovered surface: look at all tets there that the ball may reach.
    bool near = false;
    for (const V3& f : cavf)
      for (int a : f) near |= on_surface[a];
    double r = near ? dmin * hp : 0;
    ball = cav;
    int st = M.new_stamp();
    for (int c : ball) M.mark[c] = st;
    for (size_t k = 0; k < ball.size() && near; k++)
      for (int i = 0; i < 4; i++) {
        int n = M.nb[ball[k]][i];
        if (n >= 0 && M.mark[n >> 2] == st) continue;
        V3 f = M.face(ball[k], i);
        double d = dist_to_face(p, M.x[f[0]], M.x[f[1]], M.x[f[2]]);
        if (d >= r || n == -1) continue;
        if (!ball_reaches(p, r, M.x[f[0]], M.x[f[1]], M.x[f[2]])) continue;
        if (n < 0) {
          touched = true;
          return -1;
        }
        if (ball.size() > 300) return -1;
        if (norm(M.x[M.v[n >> 2][n & 3]] - p) < r) return -1;
        M.mark[n >> 2] = st;
        ball.push_back(n >> 2);
      }
    int id = M.add_vertex(p, hp);
    if (!fill_cavity(id)) return drop_last_vertex();
    on_surface.push_back(0);
    return id;
  }
  static constexpr double R_MAX = 0.80;   // refine when circumradius > R_MAX * size (0.61 for a regular tet)
  static constexpr double D_MIN = 0.70;   // least distance to other nodes, over size
  static constexpr double S_MIN = 0.45;   // least distance to the surface, over size
  // number of nodes for the size field in a tet
  double expected(const V4& w) const {
    P3 a = M.x[w[0]];
    double hm = 0.25 * (M.h[w[0]] + M.h[w[1]] + M.h[w[2]] + M.h[w[3]]);
    double hmin = std::min({M.h[w[0]], M.h[w[1]], M.h[w[2]], M.h[w[3]]});
    hm = std::max(0.5 * (hm + hmin), 1e-300);
    return dot(cross(M.x[w[1]] - a, M.x[w[2]] - a), M.x[w[3]] - a) / 6 * 1.42 / (hm * hm * hm);
  }
  static constexpr double LONG = 1.5;     // sides from which a tet without a node at its circumcentre gets one elsewhere, over size
  // longest side over the size at its middle
  double longest(const V4& w) const {
    double r = 0;
    for (auto& e : E) {
      const P3 &p = M.x[w[e[0]]], &q = M.x[w[e[1]]];
      r = std::max(r, norm(p - q) / size_at(0.5 * (p + q), w));
    }
    return r;
  }
  static constexpr uint16_t POSTPONED = 1 << 11;  // in Mesh::tried: needs a node, but its cavity comes to the border of a part
  static constexpr uint16_t GOOD = 1 << 12;       // small enough
  static constexpr uint16_t NOT_REPAIRED = 1 << 14;  // in Mesh::tried: repair() found nothing for it
  static constexpr uint16_t HOPELESS = 1 << 10;  // in Mesh::tried: no place for a node was found
  // Nodes for all tets with a circumradius over R times the size, the largest first. In a part, tets whose cavity reaches the border are left; their number is returned.
  // Tets that take no node at their circumcentre wait until all others are done. These are mostly flat ones between nodes on one sphere, as the hundreds along a fillet of a shaft: the
  // centre is far outside, the cavity of any other place has hundreds of tets, and nodes put there first spoil the mesh. The nodes at circumcentres remove most of them.
  int refine(double R) {
    int left = 0;
    cap = in.max_size > 0 ? in.max_size : 1e300;
    // lists of tets with nearly the same ratio, 16 for each factor of two; the last one of the highest list comes first
    std::vector<std::vector<std::pair<int, uint32_t>>> list(16 * 11), late(16 * 11);
    int top = -1, last = -1;
    auto push = [&](int t) {
      const V4& w = M.v[t];
      V4d& b = M.ball[t];
      double ratio = 1e3, r;
      if (std::isnan(b[3])) {
        P3 o;
        if (circumcenter(M.x[w[0]], M.x[w[1]], M.x[w[2]], M.x[w[3]], o, r)) b = {o[0], o[1], o[2], r * r};
      }
      if (r = std::sqrt(b[3]); r >= 0)
        ratio = r / std::min(cap, std::min({M.h[w[0]], M.h[w[1]], M.h[w[2]], M.h[w[3]]}) + in.growth * r);
      if (!(ratio > R)) {
        if (R <= R_MAX) M.tried[t] |= GOOD;
        return;
      }
      const int k = int(16 * std::log2(std::min(ratio, 1e3) / R));
      list[k].push_back({t, M.gen[t]});
      top = std::max(top, k);
    };
    M.ball.reserve(M.v.capacity());
    M.ball.assign(M.v.size(), Mesh::NO_BALL);
    double expect = 0;
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t) && !(M.tried[t] & (HOPELESS | GOOD))) push(t), expect += std::max(0.0, expected(M.v[t]));
    double limit = 1000 + 4 * expect;  // a guard: only almost flat tets that could not be removed can lead here
    while (limit > 0) {
      while (top >= 0 && list[top].empty()) top--;
      while (top < 0 && last >= 0 && late[last].empty()) last--;
      const bool waited = top < 0;
      if (waited && last < 0) break;
      auto& from = waited ? late[last] : list[top];
      const auto [t, g] = from.back();
      from.pop_back();
      if (M.gen[t] != g || !M.alive(t)) continue;
      const V4 w = M.v[t];
      if (std::min({M.nb[t][0], M.nb[t][1], M.nb[t][2], M.nb[t][3]}) < -1) {
        left++;
        M.tried[t] |= POSTPONED;
        continue;
      }
      P3 a = M.x[w[0]], b = M.x[w[1]], c = M.x[w[2]], d = M.x[w[3]];
      int id = -1;
      touched = false;
      if (const V4d o = M.ball[t]; o[3] >= 0 && !waited) id = try_insert({o[0], o[1], o[2]}, t, D_MIN, S_MIN);
      if (id < 0 && !touched && !waited) {
        const double l = longest(w);
        if (l > LONG) {
          const int k = int(16 * std::log2(std::min(l, 1e3) / LONG));
          late[k].push_back({t, g});
          last = std::max(last, k);
        } else {
          M.tried[t] |= HOPELESS;
        }
        continue;
      }
      if (id < 0 && !touched) id = try_insert(0.25 * (a + b + c + d), t, D_MIN, S_MIN);
      if (id < 0 && !touched) {
        double best = 0;
        P3 mid{};
        for (auto& e : E) {
          P3 p = M.x[w[e[0]]], q = M.x[w[e[1]]];
          double l = norm(p - q);
          if (l > best) best = l, mid = 0.5 * (p + q);
        }
        id = try_insert(mid, t, D_MIN, S_MIN);
      }
      limit -= id >= 0;
      if (id >= 0)
        for (size_t k = 0; k < M.created.size(); k++) push(M.created[k]);
      else if (touched) left++, M.tried[t] |= POSTPONED;
      else M.tried[t] |= HOPELESS;
    }
    M.ball.clear();
    return left;
  }

  // ---------------------------------------------------------------------------- layers over the thickness of walls
  // Layers of the wall between two points, as a multiple of the most that a side may cross: n - 1 sides of this length are just too short for n layers.
  double crossed(const P3& p, const P3& q) const {
    const auto g = in.across({0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]), 0.5 * (p[2] + q[2])});
    return std::fabs(dot(q - p, P3{g[0], g[1], g[2]})) * (in.layers - 1) / (0.97 * in.layers);
  }
  bool layered() const { return in.layers > 1 && in.across; }
  bool too_far(int a, int b) const {
    const P3 e = M.x[a] - M.x[b];
    const double h = 0.78 * in.layers / (in.layers - 1) * std::min(M.h[a], M.h[b]);      // the search for the wall costs more: sizes there are about the height of a layer, so shorter sides are none
    return dot(e, e) > h * h && crossed(M.x[a], M.x[b]) >= 1;
  }
  // M.replace(), unless a new side would cross too many layers
  bool exchange(const std::vector<int>& old, const std::vector<V4>& to) {
    if (layered() && !locks) {
      auto had = [&](int a, int b) {
        for (int t : old)
          if (M.find(t, a) >= 0 && M.find(t, b) >= 0) return true;
        return false;
      };
      for (auto& w : to)
        for (auto& e : E)
          if (too_far(w[e[0]], w[e[1]]) && !had(w[e[0]], w[e[1]])) return false;
    }
    return M.replace(old, to);
  }
  bool at_surface(int t, int a, int b) const {
    for (int s : rt)
      for (int i = 0; i < 4; i++)
        if (M.nb[s][i] < 0 && M.v[s][i] != a && M.v[s][i] != b) return true;
    return false;
  }
  // A node on each side that crosses too many layers, at the height of a layer near its middle: before the refinement, so that the other nodes keep away from them, and
  // where the improvement of the tets has left some, with new places for the node and its neighbours.
  void divide_far(bool first) {
    if (!layered()) return;
    std::vector<int> todo;
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t)) todo.push_back(t);
    int made = 0, left = 0;
    for (size_t k = 0; k < todo.size(); k++) {
      const int t = todo[k];
      for (int e = 0; e < 6 && M.alive(t); e++) {
        const int a = M.v[t][E[e][0]], b = M.v[t][E[e][1]];
        if (!too_far(a, b) || !M.ring(t, a, b, rt, rp) || at_surface(t, a, b)) continue;
        const P3 p = M.x[a], q = M.x[b];
        const double n = std::max(2.0, std::round(crossed(p, q) * 0.97 * in.layers / (in.layers - 1)));
        if (first ? try_insert(p + (std::floor(n / 2) / n) * (q - p), t, D_MIN, S_MIN) >= 0 : divide(t, e)) {
          made++;
          todo.insert(todo.end(), M.created.begin(), M.created.end());
          break;
        }
        left++;
      }
    }
    if (verbose > 1) std::fprintf(stderr, "    sides over too many layers: %d divided, %d not\n", made, left);
  }
  // A new node near the middle of the side e of t, if no tet gets flatter than 12 degrees or than those there
  bool divide(int t, int e) {
    const int u = M.v[t][E[e][0]], v = M.v[t][E[e][1]];
    if (!lineset.empty() && lineset.count(ekey(u, v))) return false;
    M.ring(t, u, v, S1, rp);
    faces.clear();
    std::vector<V3> f;
    double q0 = 1e300;
    for (int s : S1) {
      q0 = std::min(q0, M.qt(s));
      for (int a : {u, v}) f.push_back(M.face(s, M.find(s, a))), faces.add(M.x[f.back()[0]], M.x[f.back()[1]], M.x[f.back()[2]]);
    }
    P3 p = 0.5 * (M.x[u] + M.x[v]);
    const double h = 0.5 * (M.h[u] + M.h[v]), q = optimise_point(p, 0.5 * h, 12, sin2(30));
    if (!(q > std::min(q0, sin2(12)))) return false;
    const int id = M.add_vertex(p, h);
    nw.clear();
    bool ok = true;
    for (auto& g : f) nw.push_back({g[0], g[1], g[2], id}), ok = ok && M.positive(nw.back());
    if (!ok || !M.replace(S1, nw)) {
      drop_last_vertex();
      return false;
    }
    on_surface.push_back(0);
    return true;
  }

  // ---------------------------------------------------------------------------- phase 6: optimisation
  std::vector<int> S1, vlist;
  Faces faces;
  std::vector<double> qnew;  // qualities found by eval

  double eval(const P3& p, double stop = -1e300, bool* sure = nullptr) {
    qnew.resize(4 * faces.blocks());
    return least_quality(faces.d.data(), faces.blocks(), p.data(), stop, qnew.data(), sure);
  }
  // Maximise the minimum quality of the tets (faces, p). Returns the quality reached.
  // Within the plane with the normal n, if given.
  double optimise_point(P3& p, double hloc, int iters, double target, const P3* n = nullptr) {
    double q = eval(p);
    for (int it = 0; it < iters && q < target; it++) {
      double lim = q + 0.25 * std::fabs(q) + 1e-4;
      std::array<P3, 24> g;
      int ng = 0;
      double eps = 1e-5 * hloc;
      for (int i = 0; i < faces.size(); i++) {
        const auto f = faces[i];
        double qf = quality(f[0], f[1], f[2], p);
        if (qf > lim || ng == 24) continue;
        P3 d;
        for (int k = 0; k < 3; k++) {
          P3 p1 = p, p2 = p;
          p1[k] += eps;
          p2[k] -= eps;
          d[k] = quality(f[0], f[1], f[2], p1) - quality(f[0], f[1], f[2], p2);
        }
        if (n) d = d - dot(d, *n) * *n;
        double l = norm(d);
        if (l > 0) g[ng++] = (1 / l) * d;
      }
      if (!ng) break;
      // minimum-norm point of the convex hull of the gradients (Gilbert)
      P3 u = g[0];
      for (int k = 0; k < 12; k++) {
        int m = 0;
        double best = 1e300;
        for (int i = 0; i < ng; i++) {
          double s = dot(u, g[i]);
          if (s < best) best = s, m = i;
        }
        P3 e = g[m] - u;
        double ee = dot(e, e);
        if (!(ee > 1e-24)) break;
        double s = std::min(1.0, std::max(0.0, -dot(u, e) / ee));
        if (s < 1e-6) break;
        u = u + s * e;
      }
      double l = norm(u);
      if (l < 1e-3) break;
      u = (1 / l) * u;
      bool ok = false;
      double step = 0.3 * hloc, q0 = q;
      P3 bp = p;
      for (int k = 0; k < 10; k++, step *= 0.5) {
        P3 y = p + step * u;
        double qy = eval(y, q);
        if (qy > q) q = qy, bp = y, ok = true;
        else if (ok) break;
      }
      if (!ok) break;
      p = bp;
      if (q0 > 0 && q < 1.005 * q0) break;
    }
    return q;
  }
  bool load_star(int a, double* nearest = nullptr) {  // faces opposite to a, and the distance of a to their closest vertex
    M.star(a, S1);
    faces.clear();
    double d2 = 1e300;
    for (int t : S1) {
      V3 f = M.face(t, M.find(t, a));
      faces.add(M.x[f[0]], M.x[f[1]], M.x[f[2]]);
      if (nearest)
        for (int b : f) d2 = std::min(d2, dot(M.x[b] - M.x[a], M.x[b] - M.x[a]));
    }
    if (nearest) *nearest = std::sqrt(d2);
    return !S1.empty();
  }
  bool move_vertex(int a, const P3& p) {
    P3 old = M.x[a];
    M.x[a] = p;
    for (int t : S1)
      if (!M.positive(M.v[t])) {
        M.x[a] = old;
        return false;
      }
    for (int t : S1) M.changed(t);
    return true;
  }
  bool smooth(int a, double target, int iters) {
    if (on_surface[a] || M.v2t[a] < 0) return false;
    double hl;
    if (!load_star(a, &hl)) return false;
    P3 p = M.x[a];
    double q0 = eval(p);
    if (q0 >= target) return false;
    hl = std::max(hl, 0.3 * M.h[a]);
    double q = optimise_point(p, hl, iters, target);
    return q > q0 * 1.001 + 1e-12 && move_vertex(a, p);
  }
  // The same for a vertex on a smooth part of the surface, which stays on it. The triangles around it keep their side, and get narrow only as
  // long as the tets are flat: narrow triangles would limit good ones.
  bool slide(int a, double target) {
    if (M.v2t[a] < 0 || a >= int(base.size()) || base[a] < 0 || in.free.empty() || !in.free[base[a]]) return false;
    double hl;
    if (!load_star(a, &hl)) return false;
    if (const double b = in.bend.empty() ? 0 : ROOM * in.bend[base[a]]; b > 0)
      for (int t : S1) {
        const V4& w = M.v[t];
        double A = 0;
        for (int i = 0; i < 4; i++) {
          const V3 f = M.face(t, i);
          A = std::max(A, norm(cross(M.x[f[1]] - M.x[f[0]], M.x[f[2]] - M.x[f[0]])));
        }
        if (dot(cross(M.x[w[1]] - M.x[w[0]], M.x[w[2]] - M.x[w[0]]), M.x[w[3]] - M.x[w[0]]) < b * A) return false;
      }
    skin.clear();
    P3 n = {0, 0, 0};
    for (int t : S1)
      for (int i = 0; i < 4; i++)
        if (M.nb[t][i] < 0 && M.v[t][i] != a) {
          const V3 f = M.face(t, i);
          const int k = f[0] == a ? 0 : f[1] == a ? 1 : 2;
          skin.push_back({M.x[f[(k + 1) % 3]], M.x[f[(k + 2) % 3]]});
          n = n + cross(skin.back()[0] - M.x[a], skin.back()[1] - M.x[a]);
        }
    const double l = norm(n);
    if (!(l > 0)) return false;
    n = (1 / l) * n;
    const P3 x = M.x[a];
    const double q0 = eval(x);
    if (q0 >= target) return false;
    // twice the area over the square of the longest side of the worst triangle, negative if one turns over
    auto corner = [&](const P3& p) {
      double s = 1;
      for (auto& e : skin) {
        const P3 u = e[0] - p, v = e[1] - p, w = e[1] - e[0], c = cross(u, v);
        const double A = norm(c), uu = dot(u, u), vv = dot(v, v), ww = dot(w, w);
        s = std::min(s, dot(c, n) < 0.9 * A || !(A > 0) ? -1 : A / std::sqrt(std::max({uu * vv, uu * ww, vv * ww})));
      }
      return s;
    };
    const double c0 = corner(x);
    P3 p = x;
    optimise_point(p, hl, 6, target, &n);
    for (int k = 0; k < 4; k++) {
      const P3 y = in.onto(base[a], p);
      const double c = corner(y), q = c > 0 ? eval(y, q0) : 0;
      if (q > std::max(q0 * 1.02, SHUT) && c >= std::min(c0, 1.8 * std::sqrt(q))) {
        if (!move_vertex(a, y)) return false;
        slid[a] = 1;
        return true;
      }
      p = 0.5 * (p + x);
    }
    return false;
  }
  std::vector<std::array<P3, 2>> skin;                   // the other two corners of the surface triangles around a vertex
  std::vector<char> slid;
  static constexpr double ROOM = 5;                       // least height of the tets around a vertex that moves, over that of the arcs: flatter ones are inverted by them more easily elsewhere
  const double SHUT = sin2(4);                            // below this the faces close to an angle near zero, where no place is good and bent elements suffer from new ones
  // Flat tets between two faces near each other, as beside a sharp edge or in a thin wall, are often a matter of where the nodes of the faces lie opposite to each other.
  // Nothing is done if fewer than this share of the tets are flat.
  void slide_poor(double share = 0) {
    if (in.free.empty()) return;
    const double goal = sin2(25), target = sin2(35);
    std::vector<int> seen(M.x.size(), 0);
    for (int round = 0; round < 6; round++) {
      std::vector<std::pair<double, int>> bad;
      for (int t = 0; t < int(M.v.size()); t++)
        if (M.alive(t) && M.qt(t) < goal) bad.push_back({M.qt(t), t});
      if (!round && double(bad.size()) < share * double(M.v.size() - M.freelist.size())) return;
      std::sort(bad.begin(), bad.end());
      int done = 0;
      for (auto& [q, t] : bad) {
        if (!M.alive(t) || M.qt(t) >= goal) continue;
        const V4 w = M.v[t];
        bool ok = false;
        for (int a : w) {                                    // each vertex once in a round: it belongs to many of these tets
          if (seen[a] == round + 1) continue;
          seen[a] = round + 1;
          ok = (on_surface[a] ? slide(a, target) : smooth(a, target, 4)) || ok;
        }
        for (int e = 0; e < 6 && M.alive(t) && M.v[t] == w; e++) ok = opt_edge(t, e) || ok;
        for (int i = 0; i < 4 && M.alive(t) && M.v[t] == w; i++) ok = opt_face(t, i) || ok;
        done += ok;
      }
      if (verbose > 1) std::fprintf(stderr, "    sliding, round %d: %zu bad, %d improved\n", round, bad.size(), done);
      if (done < 0.05 * bad.size()) break;
    }
  }
  // smooth for all vertices of the tets below the target
  void smooth_poor(double target, int iters) {
    std::vector<char> poor(M.x.size(), 0);
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t) && M.qt(t) < target)
        for (int a : M.v[t]) poor[a] = 1;
    for (int a = 0; a < int(poor.size()); a++)
      if (poor[a]) smooth(a, target, iters);
  }
  // relax for all vertices, or for those that a border has held the last time. The connectivity stays, so the stars are listed once.
  void relax_all(double floor, bool only_missed) {
    const int nv = int(M.x.size()), nt = int(M.v.size());
    if (only_missed) {
      for (int a = 0; a < nv; a++)
        if (missed[a]) relax(a, floor);
      return;
    }
    std::vector<int> begin(nv + 1, 0), cell;
    for (int t = 0; t < nt; t++)
      if (M.alive(t))
        for (int a : M.v[t]) begin[a]++;
    int sum = 0;
    for (int& b : begin) sum += b, b = sum;
    cell.resize(sum);
    for (int t = nt; t-- > 0;)
      if (M.alive(t))
        for (int i = 0; i < 4; i++) cell[--begin[M.v[t][i]]] = 4 * t + i;
    for (int a = 0; a < nv; a++) {
      if (on_surface[a] || begin[a] == begin[a + 1]) continue;
      S1.clear();
      faces.clear();
      for (int k = begin[a]; k < begin[a + 1]; k++) {
        const int t = cell[k] >> 2;
        const V3 f = M.face(t, cell[k] & 3);
        S1.push_back(t);
        faces.add(M.x[f[0]], M.x[f[1]], M.x[f[2]]);
      }
      relax_star(a, floor);
    }
  }
  // Relaxation towards the mean of the centroids of the star, each with the weight of its volume over the square of the size wanted there: the volume alone would draw the nodes to the large
  // elements where the size grows, the third power costs angles where it does not (tried: 0, 1, 1.5, 2, 2.5, 3, 4, 5). Kept if the worst tet does not get worse than `floor`
  bool relax(int a, double floor) {
    if (on_surface[a] || M.v2t[a] < 0) return false;
    return load_star(a) && relax_star(a, floor);
  }
  std::vector<double> weight;
  bool relax_star(int a, double floor) {
    P3 s, x = M.x[a];
    weight.resize(S1.size());
    for (size_t k = 0; k < S1.size(); k++) {
      const V4& v = M.v[S1[k]];
      const double h = M.h[v[0]] + M.h[v[1]] + M.h[v[2]] + M.h[v[3]];
      weight[k] = 1 / (h * h);
    }
    const double w = 3 * moments(faces.d.data(), faces.size(), x.data(), weight.data(), s.data());
    if (!(w > 0)) return false;
    P3 p = (1 / w) * s;
    double q0 = 1e300;
    for (int t : S1) q0 = std::min(q0, M.qt(t));
    const double lim = std::min(q0, floor);
    bool sure;
    if (eval(p, lim, &sure) <= lim) {
      p = 0.5 * (p + x);
      if (eval(p, lim, &sure) <= lim) return false;
    }
    if (!sure) return move_vertex(a, p);
    M.x[a] = p;
    for (size_t k = 0; k < S1.size(); k++) M.qv[S1[k]] = qnew[k], M.tried[S1[k]] = 0;
    return true;
  }

  // Edge removal and face flip where they improve the worst quality. What failed is noted and not tried again before a tet there changes.
  bool opt_edge(int t, int e) {
    const V4 w = M.v[t];
    if (!locks && M.tried[t] >> e & 1) return false;
    if (remove_poor_edge(t, w[E[e][0]], w[E[e][1]])) return true;
    if (!locks)
      for (int s : rt) M.tried[s] |= uint16_t(1 << edge_number(M.find(s, w[E[e][0]]), M.find(s, w[E[e][1]])));
    return false;
  }
  static int edge_number(int i, int j) { return i > j ? edge_number(j, i) : i == 0 ? j - 1 : i + j; }
  bool opt_face(int t, int i) {
    if (!locks && M.tried[t] >> (6 + i) & 1) return false;
    if (flip_poor_face(t, i)) return true;
    M.tried[t] |= uint16_t(64 << i);
    if (const int n = M.nb[t][i]; n >= 0) M.tried[n >> 2] |= uint16_t(64 << (n & 3));
    return false;
  }
  // The triangles (i, k, j), i < k < j, of a ring of n vertices: the n corners first, i.e. those with two sides of the ring
  struct Ring {
    std::vector<V3> tri;
    int at[12][12][12];
  };
  static const Ring& ring_triangles(int n) {
    static const std::vector<Ring> all = [] {
      std::vector<Ring> R(13);
      for (int n = 3; n <= 12; n++)
        for (int corner = 1; corner >= 0; corner--)
          for (int i = 0; i < n; i++)
            for (int k = i + 1; k < n; k++)
              for (int j = k + 1; j < n; j++)
                if (((k == i + 1) + (j == k + 1) + (i == 0 && j == n - 1) >= 2) == bool(corner)) R[n].at[i][k][j] = int(R[n].tri.size()), R[n].tri.push_back({i, k, j});
      return R;
    }();
    return all[n];
  }
  Faces around;
  std::vector<double> qu, qv;
  // With `even` the flips may lower the worst quality, but not below that of 25 degrees, if the mean of the smallest angles of all tets gets better. As their number changes, that is the
  // sum of what each has more than the mean, taken as 45 degrees. The sine stands for the angle.
  bool even = false;
  static constexpr double FLOOR = 0.1786, LEAST_GAIN = 0.02;
  std::vector<double> above;  // qualities of the tets on the side of v
  static double excess(double q) { return std::sqrt(q > 0 ? q : 0) - 0.707; }
  bool remove_poor_edge(int t, int u, int v) {
    rt.assign(1, t);
    if (locks ? seg().count(ekey(u, v)) : !lineset.empty() && lineset.count(ekey(u, v))) return false;
    if (!M.ring(t, u, v, rt, rp)) return false;
    int n = int(rp.size());
    if (n > 12) return false;
    double q0 = 1e300;
    for (int s : rt) q0 = std::min(q0, M.qt(s));
    double lim = even ? std::min(q0, FLOOR) : q0 * 1.02 + 1e-10;
    const Ring& R = ring_triangles(n);
    // both tets on each triangle; below u the triangle is seen from the other side, which changes the sign
    const int corners = n < 5 ? int(R.tri.size()) : n;
    auto measure = [&](int from, int to) {
      around.clear();
      for (int k = from; k < to; k++) around.add(M.x[rp[R.tri[k][0]]], M.x[rp[R.tri[k][1]]], M.x[rp[R.tri[k][2]]]);
      const int m = 4 * around.blocks();
      qu.resize(from + m), qv.resize(from + m);
      least_quality(around.d.data(), around.blocks(), M.x[v].data(), -1e300, qv.data() + from, nullptr);
      least_quality(around.d.data(), around.blocks(), M.x[u].data(), -1e300, qu.data() + from, nullptr);
      int good = 0;
      if (even) above.resize(from + m), std::copy(qv.begin() + from, qv.begin() + to, above.begin() + from);
      for (int k = from; k < to; k++) good += (qv[k] = std::min(qv[k], -qu[k])) > lim;
      return good;
    };
    if (measure(0, corners) < std::min(2, corners)) return false;  // every division into triangles has two corners of the ring
    if (corners < int(R.tri.size())) measure(corners, int(R.tri.size()));
    auto tri = [&](int i, int k, int j, double& cost, double& q) {
      const int c = R.at[i][k][j];
      q = qv[c];
      if (!(q > lim)) return false;
      cost = even ? -excess(above[c]) - excess(-qu[c]) : 0;
      return true;
    };
    RingDP::Val best;
    if (!dp.solve(n, tri, [](int, int) { return 0.0; }, dptri, best)) return false;
    if (even) {
      double old = 0;
      for (int s : rt) old += excess(M.qt(s));
      if (-best.cost < old + LEAST_GAIN) return false;
    }
    nw.clear();
    for (auto& d : dptri) {
      nw.push_back({rp[d[0]], rp[d[1]], rp[d[2]], v});
      nw.push_back({rp[d[0]], rp[d[2]], rp[d[1]], u});
    }
    for (auto& w : nw)
      if (!M.positive(w)) return false;
    return exchange(rt, nw);
  }
  bool flip_poor_face(int t, int i) {
    int n = M.nb[t][i];
    if (n < 0) return false;
    V3 f = M.face(t, i);
    if (locks && trimap.count(sorted(f))) return false;
    int d = M.v[t][i], e = M.v[n >> 2][n & 3];
    const double q0 = std::min(M.qt(t), M.qt(n >> 2)), lim = even ? std::min(q0, FLOOR) : q0 * 1.02 + 1e-10;
    double more = even ? -excess(M.qt(t)) - excess(M.qt(n >> 2)) : 1;
    nw.clear();
    for (int k = 0; k < 3; k++) {
      V4 w{e, d, f[k], f[(k + 1) % 3]};
      const double q = M.q(w);
      if (q <= lim || !M.positive(w)) return false;
      if (even) more += excess(q);
      nw.push_back(w);
    }
    if (even && more < LEAST_GAIN) return false;
    tmp2.assign({t, n >> 2});
    return exchange(tmp2, nw);
  }
  // Remove interior vertex a by coning its star from one of its neighbours.
  bool contract(int a, double lim) {
    if (on_surface[a]) return false;
    M.star(a, S1);
    if (S1.size() > 60) return false;
    std::vector<V3> lf;
    vlist.clear();
    double q0 = 1e300;
    for (int t : S1) {
      lf.push_back(M.face(t, M.find(t, a)));
      for (int b : lf.back()) vlist.push_back(b);
      q0 = std::min(q0, M.qt(t));
    }
    lim = std::max(lim, q0 * 1.05 + 1e-10);
    std::sort(vlist.begin(), vlist.end());
    vlist.erase(std::unique(vlist.begin(), vlist.end()), vlist.end());
    int best = -1;
    for (int b : vlist) {
      double q = 1e300;
      for (auto& f : lf) {
        if (f[0] == b || f[1] == b || f[2] == b) continue;
        q = std::min(q, quality(M.x[f[0]], M.x[f[1]], M.x[f[2]], M.x[b]));
        if (q <= lim) break;
      }
      if (q > lim) lim = q, best = b;
    }
    if (best < 0) return false;
    nw.clear();
    for (auto& f : lf)
      if (f[0] != best && f[1] != best && f[2] != best) nw.push_back({f[0], f[1], f[2], best});
    for (auto& w : nw)
      if (!M.positive(w)) return false;
    if (!exchange(S1, nw)) return false;
    M.v2t[a] = -1;
    return true;
  }
  // Insert a vertex in a small cavity around the bad tet t.
  bool opt_insert(int t, double target) {
    const V4 w = M.v[t];
    double bestgain = 1.1;
    std::vector<int> best_cav;
    std::vector<V3> best_f;
    P3 best_p{};
    double hm = 0.25 * (M.h[w[0]] + M.h[w[1]] + M.h[w[2]] + M.h[w[3]]);
    double qt = std::max(M.q(w), 1e-12);
    for (int c = 0; c < 8; c++) {
      P3 p = 0.25 * (M.x[w[0]] + M.x[w[1]] + M.x[w[2]] + M.x[w[3]]);
      if (c < 6) {
        int u = w[E[c][0]], v = w[E[c][1]];
        M.ring(t, u, v, S1, rp);
        p = 0.5 * (M.x[u] + M.x[v]);
      } else if (c == 6) {
        S1.assign(1, t);
        for (int i = 0; i < 4; i++)
          if (M.nb[t][i] >= 0) S1.push_back(M.nb[t][i] >> 2);
      } else {
        if (!cavity(p, t)) continue;
        S1 = cav;
      }
      int st = M.new_stamp();
      for (int s : S1) M.mark[s] = st;
      faces.clear();
      cavf.clear();
      int vs = ++vstamp;
      vmark.resize(M.x.size(), 0);
      double q0 = 1e300, len = 0;
      P3 cen{0, 0, 0};
      for (int s : S1) {
        q0 = std::min(q0, M.qt(s));
        for (int i = 0; i < 4; i++) {
          int n = M.nb[s][i];
          if (n >= 0 && M.mark[n >> 2] == st) continue;
          V3 f = M.face(s, i);
          cavf.push_back(f);
          faces.add(M.x[f[0]], M.x[f[1]], M.x[f[2]]);
          for (int a : f) {
            vmark[a] = vs;
            len = std::max(len, norm(M.x[a] - p));
          }
        }
      }
      bool lost = false;
      for (int s : S1)
        for (int a : M.v[s]) {
          lost |= vmark[a] != vs;
          cen = cen + (0.25 / double(S1.size())) * M.x[a];
        }
      if (lost || !keeps_lines(S1)) continue;
      if (eval(cen) > eval(p)) p = cen;
      double q = optimise_point(p, std::min(hm, 0.5 * len), 12, target);
      if (q <= 0) continue;
      double gain = q / std::max(q0, qt);
      if (gain > bestgain) bestgain = gain, best_cav = S1, best_f = cavf, best_p = p;
    }
    if (best_cav.empty()) return false;
    int id = M.add_vertex(best_p, hm);
    nw.clear();
    bool ok = true;
    for (auto& f : best_f) {
      nw.push_back({f[0], f[1], f[2], id});
      ok = ok && M.positive(nw.back());
    }
    if (!ok || !exchange(best_cav, nw)) {
      drop_last_vertex();
      return false;
    }
    on_surface.push_back(0);
    return true;
  }

  // no surface edge or triangle is inside the cavity S1 with boundary cavf
  bool keeps_locks(int st) {
    std::set<uint64_t> kept;
    for (auto& f : cavf)
      for (int k = 0; k < 3; k++) kept.insert(ekey(f[k], f[(k + 1) % 3]));
    for (int s : S1) {
      for (auto& e : E) {
        uint64_t k = ekey(M.v[s][e[0]], M.v[s][e[1]]);
        if (!kept.count(k) && seg().count(k)) return false;
      }
      for (int i = 0; i < 4; i++) {
        int n = M.nb[s][i];
        if (n >= 0 && M.mark[n >> 2] == st && trimap.count(sorted(M.face(s, i)))) return false;
      }
    }
    return true;
  }
  // Replace an almost flat tet t (typically four coplanar surface nodes) and what is around it by the star of a new
  // vertex at some distance from its plane. The cavity grows over the faces that would give a poor tet again.
  // Size of a node put between those of w. It grows from them: the smallest of their sizes in the middle of a shaft would put a fine layer through it.
  double size_between(const P3& p, const V4& w) const {
    double s = in.max_size > 0 ? in.max_size : 1e300;
    for (int a : w)
      if (M.h[a] > 0) s = std::min(s, M.h[a] + in.growth * norm(M.x[a] - p));
    return in.field ? std::min(s, in.field({p[0], p[1], p[2]})) : s;
  }
  bool dig(int t, double qmin) {
    const V4 w = M.v[t];
    P3 g = 0.25 * (M.x[w[0]] + M.x[w[1]] + M.x[w[2]] + M.x[w[3]]), n{0, 0, 0};
    double big = 0, hm = 1e300;
    for (int i = 0; i < 4; i++) {
      V3 f = M.face(t, i);
      P3 c = cross(M.x[f[1]] - M.x[f[0]], M.x[f[2]] - M.x[f[0]]);
      double l = norm(c);
      if (l > big) big = l, n = (1 / l) * c;
      if (M.h[w[i]] > 0) hm = std::min(hm, M.h[w[i]]);
    }
    if (!(big > 0)) return false;
    hm = std::min(hm, std::sqrt(big));
    double bestq = std::max(1.5 * M.q(w), 1e-9);
    std::vector<int> best_cav;
    std::vector<V3> best_f;
    P3 best_p{};
    for (double d : {0.6, 0.3, 0.12, 0.04})
      for (int sg = -1; sg <= 1; sg += 2) {
        P3 p = g + (sg * d * hm) * n;
        for (double qm = qmin; qm > 1e-8; qm *= 0.03) {
          S1.assign(1, t);
          int st = M.new_stamp();
          M.mark[t] = st;
          bool ok = true;
          for (size_t k = 0; k < S1.size() && ok; k++)
            for (int i = 0; i < 4 && ok; i++) {
              int nn = M.nb[S1[k]][i];
              if (nn >= 0 && M.mark[nn >> 2] == st) continue;
              V3 f = M.face(S1[k], i);
              if (quality(M.x[f[0]], M.x[f[1]], M.x[f[2]], p) > qm) continue;
              if (nn < 0 || S1.size() > 80 || (locks && trimap.count(sorted(f)))) ok = false;
              else M.mark[nn >> 2] = st, S1.push_back(nn >> 2);
            }
          if (!ok) continue;
          cavf.clear();
          faces.clear();
          int vs = ++vstamp;
          vmark.resize(M.x.size(), 0);
          for (int s : S1)
            for (int i = 0; i < 4; i++) {
              int nn = M.nb[s][i];
              if (nn >= 0 && M.mark[nn >> 2] == st) continue;
              V3 f = M.face(s, i);
              cavf.push_back(f);
              faces.add(M.x[f[0]], M.x[f[1]], M.x[f[2]]);
              for (int a : f) vmark[a] = vs;
            }
          for (int s : S1)
            for (int a : M.v[s]) ok = ok && (vmark[a] == vs || (!locks && !on_surface[a]));
          if (ok) ok = locks ? keeps_locks(st) : keeps_lines(S1);
          if (!ok) continue;
          P3 y = p;
          double q = optimise_point(y, 0.5 * d * hm, 6, qmin);
          if (q > bestq) bestq = q, best_cav = S1, best_f = cavf, best_p = y;
          break;
        }
      }
    if (best_cav.empty()) return false;
    int id = M.add_vertex(best_p, size_between(best_p, w));
    nw.clear();
    bool ok = true;
    for (auto& f : best_f) {
      nw.push_back({f[0], f[1], f[2], id});
      ok = ok && M.positive(nw.back());
    }
    std::vector<int> inside;
    for (int s : best_cav)
      for (int a : M.v[s]) inside.push_back(a);
    if (!ok || !exchange(best_cav, nw)) {
      drop_last_vertex();
      return false;
    }
    if (!locks) on_surface.push_back(0);
    int vs = ++vstamp;  // interior vertices swallowed by the cavity
    vmark.resize(M.x.size(), 0);
    for (auto& f : best_f)
      for (int a : f) vmark[a] = vs;
    for (int a : inside)
      if (vmark[a] != vs) M.v2t[a] = -1;
    return true;
  }

  int flip_pass(double thr) {
    int cnt = 0;
    for (int t = 0; t < int(M.v.size()); t++) {
      if (!M.alive(t) || M.qt(t) >= thr) continue;
      bool done = false;
      for (int e = 0; e < 6 && !done; e++) done = opt_edge(t, e);
      for (int i = 0; i < 4 && !done; i++) done = opt_face(t, i);
      cnt += done;
    }
    return cnt;
  }
  static constexpr double FLAT = 1e-9;  // squared sine
  // Remove the former Steiner points, or at least give them a good place, and the almost flat tets that they and
  // the nearly coplanar nodes leave behind.
  void clean_up() {
    int nv = int(M.x.size());
    for (int pass = 0; pass < 4 && nv > nfirst; pass++) {
      int left = 0;
      for (int a = nfirst; a < nv; a++) {
        if (M.v2t[a] < 0 || contract(a, 0)) continue;
        smooth(a, sin2(30), 10);
        left++;
      }
      if (!left) break;
      flip_pass(sin2(10));
    }
    for (int pass = 0; pass < 6; pass++) {
      int flat = 0, dug = 0;
      for (int t = 0; t < int(M.v.size()); t++)
        if (M.alive(t) && M.qt(t) < FLAT) {
          flat++;
          dug += dig(t, sin2(10));
        }
      if (verbose > 1) std::fprintf(stderr, "    flat tets: %d, %d removed\n", flat, dug);
      if (!flat) break;
      if (!flip_pass(sin2(5)) && !dug) break;
    }
  }
  static double sin2(double deg) {
    double s = std::sin(deg * 3.14159265358979323846 / 180);
    return s * s;
  }
  double min_quality(int* below = nullptr, double thr = 0) {
    double q = 1e300;
    if (below) *below = 0;
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t)) {
        double k = M.qt(t);
        q = std::min(q, k);
        if (below && k < thr) ++*below;
      }
    return q;
  }
  // ---------------------------------------------------------------------------- parts of the mesh side by side
  // Space is cut into boxes of about equal work, and each part, the tets with their centre in one box, becomes a small mesh of its own, which also fits better into the caches.
  // Nothing at the border between two parts is changed: its vertices stay, and neighbours there are written as -2 - (4*tet+face), the old number of the own side. The
  // boxes of the next turn avoid what was at a border. Boxes, order of the work and numbers do not depend on the threads, and the threads share nothing that is written.
  struct Cut {
    int axis = 0, lo = 0, hi = 0;  // children, or for a leaf lo = -1 - part
    double at = 0;
  };
  static int box_of(const std::vector<Cut>& C, const P3& p) {
    int k = 0;
    while (C[k].lo >= 0) k = p[C[k].axis] < C[k].at ? C[k].lo : C[k].hi;
    return -1 - C[k].lo;
  }
  template <class Weight>
  std::vector<Cut> boxes(int parts, bool refining, const Weight& weight) const {
    struct Sample {
      P3 c;
      double w;
      double again, reach;  // work that a border has prevented before; no border should come nearer than this
    };
    const int nt = int(M.v.size()), step = std::max(1, nt / 12000);
    std::vector<Sample> S;
    int count = 0;
    if (refining)
      for (int t = 0; t < nt; t++) count += M.alive(t) && M.tried[t] & POSTPONED;
    const int every = std::max(1, count / 6000);
    count = 0;
    for (int t = 0; t < nt; t++) {
      if (!M.alive(t)) continue;
      const V4& w = M.v[t];
      double again = 0, l = 0;
      if (refining) again = M.tried[t] & POSTPONED && ++count % every == 0 ? weight(t) : 0;
      else if (t % step == 0 && !missed.empty())
        for (int a : w) again += missed[a];
      if (t % step && !(again > 0)) continue;
      const P3 c = centre(w);
      for (int a : w) l = std::max(l, norm(M.x[a] - c));
      S.push_back({c, t % step ? 0 : weight(t), again, 2 * l});
    }
    std::vector<Cut> C;
    int leaves = 0;
    std::function<int(size_t, size_t, int)> divide = [&](size_t a, size_t b, int k) {
      const int id = int(C.size());
      C.push_back({});
      if (k <= 1 || b - a < 2) {
        C[id].lo = -1 - leaves++;
        return id;
      }
      P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
      double all = 0, sum = 0;
      for (size_t i = a; i < b; i++) {
        all += S[i].w;
        for (int j = 0; j < 3; j++) lo[j] = std::min(lo[j], S[i].c[j]), hi[j] = std::max(hi[j], S[i].c[j]);
      }
      int x = 0;
      for (int j = 1; j < 3; j++)
        if (hi[j] - lo[j] > 1.001 * (hi[x] - lo[x])) x = j;
      // the cut that divides the work well and has least of what was at a border before next to it
      std::sort(S.begin() + a, S.begin() + b, [x](const Sample& p, const Sample& q) { return p.c[x] != q.c[x] ? p.c[x] < q.c[x] : p.c < q.c; });
      size_t m = a + 1;
      int left = k / 2;
      double least = 1e300;
      size_t at = a;
      std::vector<std::pair<size_t, double>> place;
      for (double q : {0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7}) {
        while (at + 1 < b && sum < all * q) sum += S[at++].w;
        place.push_back({std::max(at, a + 1), q});
      }
      std::sort(place.begin(), place.end(), [](auto& p, auto& q) { return std::fabs(p.second - 0.5) < std::fabs(q.second - 0.5) - 1e-9; });
      for (auto& [i, q] : place) {
        double n = 0;
        for (size_t j = a; j < b; j++)
          if (S[j].again > 0 && std::fabs(S[j].c[x] - S[i].c[x]) < S[j].reach) n += S[j].again;
        if (n < least) least = n, m = i, left = std::min(k - 1, std::max(1, int(std::lround(q * k))));
        if (!(n > 0)) break;
      }
      const double cut = S[m].c[x];
      const int l = divide(a, m, left), r = divide(m, b, k - left);
      C[id] = {x, l, r, cut};
      return id;
    };
    divide(0, S.size(), parts);
    return C;
  }
  P3 centre(const V4& w) const {
    if (outer < 0) return 0.25 * (M.x[w[0]] + M.x[w[1]] + M.x[w[2]] + M.x[w[3]]);
    P3 s{0, 0, 0};  // a tet with a corner far outside belongs to the place of its other corners
    int n = 0;
    for (int a : w)
      if (a < outer || a >= outer + 8) s = s + M.x[a], n++;
    return n ? (1.0 / n) * s : M.x[w[0]];
  }
  static uint64_t curve(const P3& p, const P3& lo, double L) {  // place on a space-filling curve in the cube of side L at lo
    uint64_t m = 0;
    uint32_t q[3];
    for (int k = 0; k < 3; k++) q[k] = uint32_t((p[k] - lo[k]) / L * 65535.0);
    for (int bit = 15; bit >= 0; bit--)
      for (int k = 0; k < 3; k++) m = (m << 1) | ((q[k] >> bit) & 1);
    return m;
  }
  std::vector<char> missed;  // inner vertices that could not move the last time, as they were at a border

  struct Piece {
    std::unique_ptr<Mesher> m;
    std::vector<int> node, tet;               // old numbers of the vertices; new numbers of the tets in this piece
    std::vector<std::pair<int, int>> shared;  // a tet of each fixed vertex
    int nt = 0, first_node = 0, first_tet = 0;
  };
  // Kept for the next turn: memory that is used the first time costs more than the work on it.
  std::vector<Piece> pieces;
  std::vector<int> part, to, now, own;
  Mesh spare;

  // work(part) for each part
  template <class Weight, class Work>
  void in_parts(int parts, bool refining, const Weight& weight, const Work& work) {
    const int nt = int(M.v.size()), nv = int(M.x.size()), CHUNK = 1 << 16;
    const std::vector<Cut> C = boxes(parts, refining, weight);
    parts = 0;
    for (auto& c : C) parts += c.lo < 0;
    part.resize(nt), to.resize(nt), now.resize(4 * size_t(nt)), own.resize(nt);
    const int chunks = (nt + CHUNK - 1) / CHUNK;
    std::vector<std::vector<int>> count(chunks, std::vector<int>(parts, 0));
    parallel(chunks, [&](size_t c) {
      for (int t = int(c) * CHUNK; t < std::min(nt, int(c + 1) * CHUNK); t++) {
        part[t] = -1;
        if (!M.alive(t)) continue;
        part[t] = box_of(C, centre(M.v[t]));
        count[c][part[t]]++;
      }
    });
    std::vector<int> begin(parts + 1, 0);
    int sum = 0;
    for (int r = 0; r < parts; r++) {
      begin[r] = sum;
      for (auto& c : count) sum += std::exchange(c[r], sum);
    }
    begin[parts] = sum;
    parallel(chunks, [&](size_t c) {
      for (int t = int(c) * CHUNK; t < std::min(nt, int(c + 1) * CHUNK); t++)
        if (part[t] >= 0) own[count[c][part[t]]++] = t;
    });
    std::vector<std::vector<int>> free(parts);
    for (int a : loose) free[box_of(C, M.x[a])].push_back(a);
    pieces.resize(parts);
    std::vector<Piece>& P = pieces;
    parallel(parts, [&](size_t r) {
      Piece& Q = P[r];
      if (!Q.m) Q.m.reset(new Mesher(in, out, 0));
      Mesher& w = *Q.m;
      Mesh& N = w.M;
      int* mine = own.data() + begin[r];
      const size_t n = begin[r + 1] - begin[r];
      Q.node.clear(), Q.shared.clear(), Q.nt = 0;
      N.x.clear(), N.h.clear(), N.freelist.clear(), w.on_surface.clear(), w.missed.clear(), w.lineset.clear();
      w.rng = Rng();
      for (size_t k = 0; k < n; k++) to[mine[k]] = int(k);
      // vertices in the order in which they appear
      size_t cells = 64;
      while (cells < 2 * std::min(4 * n + free[r].size(), size_t(nv))) cells *= 2;
      std::vector<std::pair<int, int>> table(cells, {-1, 0});
      auto local = [&](int a) {
        size_t i = size_t(mix(uint64_t(a) + 1)) & (cells - 1);
        while (table[i].first >= 0 && table[i].first != a) i = (i + 1) & (cells - 1);
        if (table[i].first < 0) {
          table[i] = {a, int(Q.node.size())};
          Q.node.push_back(a);
          N.x.push_back(M.x[a]), N.h.push_back(M.h[a]);
          w.on_surface.push_back(on_surface[a]);
          w.missed.push_back(a < int(missed.size()) ? missed[a] : 0);
        }
        return table[i].second;
      };
      double most = 0;
      for (size_t k = 0; k < n; k++) most += weight(mine[k]);
      const size_t room = size_t(1.1 * std::max(most, 1.0 * n)) + 8 * free[r].size() + 1000;
      N.v.reserve(room), N.nb.reserve(room), N.tried.reserve(room), N.qv.reserve(room), N.gen.reserve(room), N.mark.reserve(room);
      N.v.resize(n), N.nb.resize(n), N.tried.resize(n), N.qv.resize(n);
      N.gen.assign(n, 0), N.mark.assign(n, 0);
      for (size_t k = 0; k < n; k++) {
        const int t = mine[k];
        for (int i = 0; i < 4; i++) N.v[k][i] = local(M.v[t][i]);
        N.tried[k] = M.tried[t], N.qv[k] = M.qv[t];
        for (int i = 0; i < 4; i++) {
          const int b = M.nb[t][i];
          N.nb[k][i] = b < 0 ? -1 : part[b >> 2] == int(r) ? b : -2 - (4 * t + i);
        }
      }
      w.loose.clear();
      for (int a : free[r]) w.loose.push_back(local(a));
      N.v2t.assign(N.x.size(), -1);
      for (size_t k = 0; k < n; k++)
        for (int i = 0; i < 4; i++) {
          N.v2t[N.v[k][i]] = int(k);
          int& b = N.nb[k][i];
          if (b >= 0) b = 4 * to[b >> 2] + (b & 3);
          else if (b < -1)
            for (int j : F[i]) w.on_surface[N.v[k][j]] |= 2;
        }
      if (!lineset.empty())
        for (size_t k = 0; k < n; k++)
          for (auto& e : E)
            if (lineset.count(ekey(M.v[mine[k]][e[0]], M.v[mine[k]][e[1]]))) w.lineset.insert(ekey(N.v[k][e[0]], N.v[k][e[1]]));
      w.cap = cap;
      if (n) work(w);
      Q.tet.resize(N.v.size());
      for (size_t k = 0; k < N.v.size(); k++)
        if (N.alive(int(k))) Q.tet[k] = Q.nt++;
    });
    int tets = 0, nodes = nv;
    for (Piece& Q : P) Q.first_tet = tets, Q.first_node = nodes, tets += Q.nt, nodes += int(Q.m->M.x.size() - Q.node.size());
    Mesh& N = spare;
    N.x.swap(M.x), N.h.swap(M.h);
    N.x.resize(nodes), N.h.resize(nodes), on_surface.resize(nodes, 0);
    N.v2t.assign(nodes, -1);
    missed.assign(nodes, 0);
    N.v.resize(tets), N.nb.resize(tets), N.tried.resize(tets), N.qv.resize(tets);
    N.gen.assign(tets, 0), N.mark.assign(tets, 0);
    parallel(parts, [&](size_t r) {
      Piece& Q = P[r];
      const Mesh& L = Q.m->M;
      const std::vector<char>& fix = Q.m->on_surface;
      const int old = int(Q.node.size());
      auto name = [&](int a) { return a < old ? Q.node[a] : Q.first_node + a - old; };
      for (int a = 0; a < int(L.x.size()); a++) {
        const int g = name(a);
        if (fix[a]) {
          if (L.v2t[a] >= 0) Q.shared.push_back({g, Q.first_tet + Q.tet[L.v2t[a]]});
          continue;
        }
        N.x[g] = L.x[a], N.h[g] = L.h[a];
        N.v2t[g] = L.v2t[a] < 0 ? -1 : Q.first_tet + Q.tet[L.v2t[a]];
      }
      for (int t = 0; t < int(L.v.size()); t++) {
        if (!L.alive(t)) continue;
        const int g = Q.first_tet + Q.tet[t];
        N.tried[g] = L.tried[t], N.qv[g] = L.qv[t];
        for (int i = 0; i < 4; i++) {
          N.v[g][i] = name(L.v[t][i]);
          const int b = L.nb[t][i];
          N.nb[g][i] = b < 0 ? b : 4 * (Q.first_tet + Q.tet[b >> 2]) + (b & 3);
          if (b < -1) now[-2 - b] = 4 * g + i;
        }
      }
    });
    parallel(parts, [&](size_t r) {
      for (int t = P[r].first_tet; t < P[r].first_tet + P[r].nt; t++)
        for (int& b : N.nb[t])
          if (b < -1) {
            const int c = -2 - b, d = M.nb[c >> 2][c & 3];
            b = now[d];
          }
    });
    for (Piece& Q : P)
      for (auto [a, t] : Q.shared) {
        N.v2t[a] = t;
        missed[a] = !on_surface[a];
      }
    N.freelist.clear();
    std::swap(M, spare);
  }

  // Tets and inner vertices in the order of a space-filling curve: neighbours are close in memory.
  void reorder() {
    P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (int a = 0; a < int(M.x.size()); a++)
      if (M.v2t[a] >= 0)
        for (int k = 0; k < 3; k++) lo[k] = std::min(lo[k], M.x[a][k]), hi[k] = std::max(hi[k], M.x[a][k]);
    const double L = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
    auto key = [&](const P3& p) { return curve(p, lo, L); };
    std::vector<std::pair<uint64_t, int>> o;
    const int fixed = int(base.size());
    std::vector<int> id(M.x.size(), -1);
    for (int a = 0; a < fixed; a++) id[a] = a;
    for (int a = fixed; a < int(M.x.size()); a++)
      if (M.v2t[a] >= 0) o.push_back({key(M.x[a]), a});
    std::sort(o.begin(), o.end());
    Mesh N;
    N.x.assign(M.x.begin(), M.x.begin() + fixed);
    N.h.assign(M.h.begin(), M.h.begin() + fixed);
    for (auto& [k, a] : o) id[a] = int(N.x.size()), N.x.push_back(M.x[a]), N.h.push_back(M.h[a]);
    on_surface.resize(N.x.size());
    std::fill(on_surface.begin() + fixed, on_surface.end(), 0);
    N.v2t.assign(N.x.size(), -1);
    o.clear();
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t)) o.push_back({key(0.25 * (M.x[M.v[t][0]] + M.x[M.v[t][1]] + M.x[M.v[t][2]] + M.x[M.v[t][3]])), t});
    std::sort(o.begin(), o.end());
    std::vector<int> to(M.v.size(), -1);
    for (size_t k = 0; k < o.size(); k++) to[o[k].second] = int(k);
    for (auto& [k, t] : o) {
      V4 w = M.v[t], n = M.nb[t];
      for (int& a : w) a = id[a], N.v2t[a] = int(N.v.size());
      for (int& c : n)
        if (c >= 0) c = 4 * to[c >> 2] + (c & 3);
      N.v.push_back(w);
      N.nb.push_back(n);
    }
    N.gen.assign(N.v.size(), 0);
    N.mark.assign(N.v.size(), 0);
    N.qv.assign(N.v.size(), NAN);
    N.tried.assign(N.v.size(), 0);
    M = std::move(N);
    vmark.clear();
    vstamp = 0;
  }
  void optimise() {
    const double t2 = sin2(30), t3 = sin2(40);
    const int parts = number_of_parts(double(M.v.size() - M.freelist.size()));
    auto smooth_all = [](Mesher& w) {
      const double q = sin2(30);
      for (int pass = 0; pass < 3; pass++) {
        w.smooth_poor(q, 4);
        if (!w.flip_pass(q)) break;
      }
    };
    if (parts == 1) {
      reorder();
      flip_pass(t2);
      for (int pass = 0; pass < 5; pass++) {
        relax_all(t2, false);
        even = true;
        flip_pass(t3);
        even = false;
      }
      log("relaxed");
      smooth_all(*this);
      log("smoothed");
    } else {
      missed.clear();
      for (int turn = 0; turn < 4; turn++) {
        in_parts(parts, false, [](int) { return 1.0; }, [&](Mesher& w) {
          if (turn == 0) w.flip_pass(t2);
          else w.relax_all(t2, true);
          if (turn < 3) w.relax_all(t2, false);
          w.even = true;
          w.flip_pass(t3);
          w.even = false;
          if (turn < 2) return;
          smooth_all(w);
          w.repair();
        });
        log("part of the improvement");
      }
    }
    slide_poor(0.02);                                    // in thin parts before repair(), which puts new nodes there; elsewhere it finds better ways first
    log("slid");
    repair();
  }
  static constexpr double PART = 50000;  // tets in a part
  static int number_of_parts(double tets) { return tets < 2 * PART ? 1 : int(tets / PART); }
  // Coarse nodes first, one after the other; then the parts.
  void refine_all() {
    double expect = 0;
    for (int t = 0; t < int(M.v.size()); t++)
      if (M.alive(t)) expect += expected(M.v[t]);
    const int parts = number_of_parts(5.5 * expect);
    if (parts > 1) {
      refine(COARSE);
      log("coarse nodes");
      for (int turn = 0; turn < 4; turn++) {
        in_parts(parts, true, [&](int t) { return 5.5 * expected(M.v[t]) + 0.2; }, [](Mesher& w) { w.refine(R_MAX); });
        log("part of the refinement");
      }
    }
    refine(R_MAX);
  }
  static constexpr double COARSE = 2.0;
  void repair() {
    const double t1 = sin2(12), t2 = sin2(30);
    // worst tets one by one
    int tries = 5000 + int(M.v.size() / 50);  // bounds the time spent on hopeless inputs
    double goal[3] = {t1, sin2(18), sin2(22)};
    for (int g = 0; g < 3; g++) {
      size_t last = size_t(-1) / 2;
      for (int round = 0; round < 12; round++) {
        std::vector<std::pair<double, int>> bad;
        for (int t = 0; t < int(M.v.size()); t++)
          if (M.alive(t)) {
            double q = M.qt(t);
            if (q < goal[g]) bad.push_back({q, t});
          }
        if (bad.empty()) break;
        std::sort(bad.begin(), bad.end());
        int done = 0;
        for (auto& [q, t] : bad) {
          if (!M.alive(t) || M.qt(t) >= goal[g] || M.tried[t] & NOT_REPAIRED) continue;
          const V4 w = M.v[t];
          bool ok = false;
          for (int e = 0; e < 6 && !ok; e++) ok = opt_edge(t, e);
          for (int i = 0; i < 4 && !ok; i++) ok = opt_face(t, i);
          for (int i = 0; i < 4 && !ok; i++) ok = smooth(w[i], t2, 10);
          for (int i = 0; i < 4 && !ok; i++) ok = contract(w[i], M.q(w));
          if (!ok && tries > 0) tries--, ok = opt_insert(t, t2);
          if (!ok && tries > 0 && M.q(w) < sin2(3)) ok = dig(t, sin2(10));
          if (!ok) {
            M.tried[t] |= NOT_REPAIRED;
            continue;
          }
          done++;
          std::vector<int> touched;
          for (int a : w)
            if (!on_surface[a] && M.v2t[a] >= 0) touched.push_back(a);
          if (!on_surface.back() && M.v2t.back() >= 0) touched.push_back(int(M.x.size()) - 1);
          for (int a : touched) smooth(a, t2, 5);
        }
        if (verbose > 1) {
          int below;
          double q = min_quality(&below, goal[g]);
          std::fprintf(stderr, "    goal %d round %d: %zu bad, %d improved, %d left, min sine angle %.2f\n", g, round,
                       bad.size(), done, below, std::asin(std::sqrt(std::max(0.0, q))) * 57.29577951308232);
        }
        if (!done || (bad.size() > 300 && (double(bad.size()) > 0.95 * double(last) || double(done) < 0.02 * double(bad.size())))) break;
        last = bad.size();
      }
    }
  }

  // ---------------------------------------------------------------------------- output and final check
  bool finish() {
    std::vector<int> id(M.x.size(), -1);
    out.points.assign(in.points.begin(), in.points.end());
    for (int i = 0; i < int(base.size()); i++) {
      id[i] = base[i];
      if (slid[i]) out.points[base[i]] = M.x[i], out.moved.push_back(base[i]);
    }
    auto input_face = [&](int t, int i) {
      V3 f = M.face(t, i);
      for (int& a : f) a = input_of(a);
      return f;
    };
    size_t nface = 0;
    int nflat = 0;
    std::vector<char> side(tris.size(), 0);
    // what each tet needs is checked side by side: 1 not positive, 2 almost flat, 4 broken adjacency
    const int CHUNK = 1 << 15;
    std::vector<char> state(M.v.size(), 0);
    std::vector<std::vector<std::pair<int, bool>>> skin((M.v.size() + CHUNK - 1) / CHUNK);  // input triangles at the boundary faces, seen from in front or not
    parallel((M.v.size() + CHUNK - 1) / CHUNK, [&](size_t c) {
      for (int t = int(c) * CHUNK; t < int(std::min(M.v.size(), (c + 1) * CHUNK)); t++) {
        if (!M.alive(t)) continue;
        const V4& w = M.v[t];
        const double vol = dot(cross(M.x[w[1]] - M.x[w[0]], M.x[w[2]] - M.x[w[0]]), M.x[w[3]] - M.x[w[0]]);
        state[t] = !M.positive(w) ? 1 : !(vol > 0) || M.q(w) < 1e-14 ? 2 : 0;
        for (int i = 0; i < 4; i++)
          if (const int n = M.nb[t][i]; n >= 0) {
            if (M.nb[n >> 2][n & 3] != 4 * t + i || sorted(M.face(n >> 2, n & 3)) != sorted(M.face(t, i))) state[t] |= 4;
          } else {
            const V3 f = input_face(t, i);
            const auto it = trimap.find(sorted(f));
            if (it == trimap.end()) {
              state[t] |= 8;
              continue;
            }
            const V3& s = tris[it->second];  // trimap was rebuilt from the input
            int k = 0;
            while (s[k] != f[0]) k++;
            skin[c].push_back({it->second, s[(k + 1) % 3] == f[1]});
          }
      }
    });
    out.tets.reserve(M.v.size());
    out.points.reserve(M.x.size());
    for (int t = 0; t < int(M.v.size()); t++) {
      if (!M.alive(t)) continue;
      V4 w = M.v[t];
      if (state[t] & 1) return fail("internal: non-positive tet");
      if (state[t] & 4) return fail("internal: broken adjacency");
      if (state[t] & 8) return fail("internal: boundary face that is not an input triangle");
      if (state[t] & 2) {  // useless for computations: ask for a finer surface here
        nflat++;
        std::vector<int> star;
        for (int a : w) {
          if (!on_surface[a]) continue;
          M.star(a, star);
          for (int s : star)
            for (int i = 0; i < 4; i++)
              if (M.nb[s][i] < 0) bad_tri.insert(trimap.at(sorted(input_face(s, i))));
        }
      }
      for (int& a : w) {
        if (id[a] < 0) id[a] = int(out.points.size()), out.points.push_back(M.x[a]);
        a = id[a];
      }
      out.tets.push_back(w);
    }
    for (auto& c : skin)
      for (auto [k, in_front] : c) {
        if (k < ntri && in_front) return fail("internal: boundary face with the wrong orientation");
        if (side[k] & (in_front ? 1 : 2)) return fail("internal: triangle used twice on one side");
        side[k] |= in_front ? 1 : 2;
        nface++;
      }
    nflat_fail += nflat;
    if (!report_missing("almost flat tets are left at the surface")) return false;
    if (nflat) return fail("almost flat tets are left");
    if (nface != 2 * tris.size() - ntri) return fail("internal: surface not preserved");
    if (!in.lines.empty() || !in.nodes.empty()) {
      std::unordered_set<uint64_t, HashU64> edges;
      std::vector<char> seen(out.points.size(), 0);
      for (auto& t : out.tets) {
        for (auto& e : E) edges.insert(ekey(t[e[0]], t[e[1]]));
        for (int a : t) seen[a] = 1;
      }
      for (auto& e : in.lines)
        if (!edges.count(ekey(e[0], e[1]))) return fail("internal: embedded line lost");
      for (int a : in.nodes)
        if (!seen[a]) return fail("internal: embedded node lost");
    }
    return true;
  }

  bool run() {
    nin = int(in.points.size());
    if (in.tris.empty()) return fail("no triangles");
    for (auto& p : in.points)
      for (double c : p)
        if (!std::isfinite(c)) return fail("non-finite coordinates");
    ntri = int(in.tris.size());
    tris = in.tris;
    tris.insert(tris.end(), in.sheets.begin(), in.sheets.end());
    auto range = [&](int a) { return a >= 0 && a < nin; };
    for (auto& t : tris)
      for (int a : t)
        if (!range(a)) return fail("triangle node index out of range");
    for (auto& e : in.lines)
      if (!range(e[0]) || !range(e[1])) return fail("line node index out of range");
    for (int a : in.nodes)
      if (!range(a)) return fail("node index out of range");
    M.x.assign(in.points.begin(), in.points.end());
    M.v2t.assign(nin, -1);
    M.h.assign(nin, 0);
    std::vector<double> len(nin, 0);
    std::vector<int> cnt(nin, 0);
    for (auto& t : tris)
      for (int k = 0; k < 3; k++) {
        int a = t[k], b = t[(k + 1) % 3];
        double l = norm(M.x[a] - M.x[b]);
        len[a] += l, len[b] += l, cnt[a]++, cnt[b]++;
      }
    for (int i = 0; i < nin; i++) {
      double s = i < int(in.size.size()) ? in.size[i] : 0;
      if (!(s > 0) || !std::isfinite(s)) s = cnt[i] ? len[i] / cnt[i] : 1;
      M.h[i] = std::min(s, in.max_size > 0 ? in.max_size : 1e300);
    }
    if (!build_surface()) return false;
    log("surface");
    if (!delaunay()) return false;
    log("Delaunay");
    locks = true;
    for (int k = 0; k < 3; k++)
      if (!flip_pass(1e-6)) break;
    if (!recover()) return false;
    locks = false;
    log("surface recovered");
    if (!carve() || !contract_rims()) return false;
    slit();
    if (!free_all_steiner()) return false;
    log("outside removed");
    if (stri.size() != tris.size()) {
      trimap.clear();
      trimap.reserve(tris.size());
      for (int t = 0; t < int(tris.size()); t++) trimap[sorted(tris[t])] = t;
    }
    on_surface.assign(M.x.size(), 0);
    for (int i = 0; i < int(base.size()); i++) on_surface[i] = base[i] >= 0;
    clean_up();
    log("cleaned");
    divide_far(true);
    refine_all();
    divide_far(false);
    log("refined");
    slid.assign(base.size(), 0);
    optimise();
    log("optimised");
    slide_poor();
    log("slid");
    if (layered()) {
      divide_far(false);
      repair();
    }
    parallel(pieces.size(), [&](size_t k) { pieces[k] = Piece(); });
    return finish();
  }
};

}  // namespace

int orient3d_sign(const double* a, const double* b, const double* c, const double* d) { return orient(a, b, c, d); }

Output tetrahedralize(const Input& in, int verbose) {
  Output out;
  // Failures due to almost flat tets depend on the insertion order: try again with another one, unless the same triangles fail twice.
  std::vector<int> before;
  for (uint64_t attempt = 0; attempt < 6; attempt++) {
    out = Output();
    Mesher m(in, out, verbose);
    m.rng.s ^= attempt * 0xD1342543DE82EF95ull;
    out.ok = m.run();
    if (out.ok || !m.unlucky()) break;
    if (!out.missing_tris.empty() && out.missing_tris == before) break;
    before = out.missing_tris;
    attempt += m.unlucky() - 1;
    if (verbose) std::fprintf(stderr, "[tet] attempt %d: %s\n", int(attempt) + 1, out.message.c_str());
  }
  if (out.ok) {
    out.message = "ok";
  } else {
    out.points.clear();
    out.tets.clear();
  }
  return out;
}

}  // namespace sc::tet
