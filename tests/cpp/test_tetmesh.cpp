// Test of src/tetmesh.cpp. The driver generates its own surfaces and checks the output independently.
// Usage: test_tetmesh [-v] [-s first_fuzz_seed] [-n number_of_seeds] [group ...]   groups: small box round holes hard stress bad big fuzz   (default: all but big, fuzz)
#include "../../src/tetmesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <unordered_map>

using P = std::array<double, 3>;
using T3 = std::array<int, 3>;
using sc::tet::Input;
using sc::tet::Output;
const double PI = 3.14159265358979323846;

static unsigned g_seed = 1, g_nseed = 400;  // range of the fuzz group
static int g_verbose = 0, g_fail = 0, g_count = 0;

// Surface builder that merges coincident nodes.
struct Builder {
  Input in;
  std::map<std::array<long long, 3>, int> ids;
  double tol = 1e-7;
  int node(const P& p) {
    std::array<long long, 3> k;
    for (int i = 0; i < 3; i++) k[i] = std::llround(p[i] / tol);
    for (int a = -1; a <= 1; a++)
      for (int b = -1; b <= 1; b++)
        for (int c = -1; c <= 1; c++) {
          auto it = ids.find({k[0] + a, k[1] + b, k[2] + c});
          if (it != ids.end()) return it->second;
        }
    int id = int(in.points.size());
    ids[k] = id;
    in.points.push_back(p);
    return id;
  }
  void tri(int a, int b, int c) {
    if (a != b && b != c && a != c) in.tris.push_back({a, b, c});
  }
  void quad(int a, int b, int c, int d, bool alt = false) {
    if (alt) tri(a, b, d), tri(b, c, d);
    else tri(a, b, c), tri(a, c, d);
  }
  // mapped patch, normal along dX/du x dX/dv; style 0: uniform diagonals, 1: alternating
  void patch(int nu, int nv, const std::function<P(double, double)>& X, bool flip = false, int style = 0) {
    std::vector<int> g((nu + 1) * (nv + 1));
    for (int i = 0; i <= nu; i++)
      for (int j = 0; j <= nv; j++) g[i * (nv + 1) + j] = node(X(double(i) / nu, double(j) / nv));
    for (int i = 0; i < nu; i++)
      for (int j = 0; j < nv; j++) {
        int a = g[i * (nv + 1) + j], b = g[(i + 1) * (nv + 1) + j], c = g[(i + 1) * (nv + 1) + j + 1],
            d = g[i * (nv + 1) + j + 1];
        bool alt = style == 1 && ((i + j) & 1);
        if (flip) quad(a, d, c, b, alt);
        else quad(a, b, c, d, alt);
      }
  }
  Input done(double factor = 1) {
    std::vector<double> s(in.points.size(), 0);
    std::vector<int> n(in.points.size(), 0);
    for (auto& t : in.tris)
      for (int k = 0; k < 3; k++) {
        const P &a = in.points[t[k]], &b = in.points[t[(k + 1) % 3]];
        double l = std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
        s[t[k]] += l, s[t[(k + 1) % 3]] += l, n[t[k]]++, n[t[(k + 1) % 3]]++;
      }
    in.size.resize(s.size());
    for (size_t i = 0; i < s.size(); i++) in.size[i] = n[i] ? factor * s[i] / n[i] : 1;
    return in;
  }
};

// Union of grid cells; cell (i,j,k) spans [X[i],X[i+1]] x ... ; each cell face gets n[axis] subdivisions
static Input voxels(std::vector<double> X, std::vector<double> Y, std::vector<double> Z,
                    const std::function<bool(int, int, int)>& solid, std::vector<int> nx, std::vector<int> ny,
                    std::vector<int> nz, int style = 0) {
  Builder B;
  std::vector<double>* C[3] = {&X, &Y, &Z};
  std::vector<int>* N[3] = {&nx, &ny, &nz};
  int m[3] = {int(X.size()) - 1, int(Y.size()) - 1, int(Z.size()) - 1};
  auto in = [&](int i, int j, int k) {
    return i >= 0 && j >= 0 && k >= 0 && i < m[0] && j < m[1] && k < m[2] && solid(i, j, k);
  };
  for (int i = 0; i < m[0]; i++)
    for (int j = 0; j < m[1]; j++)
      for (int k = 0; k < m[2]; k++) {
        if (!in(i, j, k)) continue;
        int c[3] = {i, j, k};
        for (int a = 0; a < 3; a++)
          for (int s = 0; s < 2; s++) {
            int d[3] = {i, j, k};
            d[a] += s ? 1 : -1;
            if (in(d[0], d[1], d[2])) continue;
            int u = (a + 1) % 3, v = (a + 2) % 3;
            B.patch((*N[u])[c[u]], (*N[v])[c[v]], [&](double p, double q) {
              P x;
              x[a] = (*C[a])[c[a] + s];
              x[u] = p == 1 ? (*C[u])[c[u] + 1] : (*C[u])[c[u]] + p * ((*C[u])[c[u] + 1] - (*C[u])[c[u]]);
              x[v] = q == 1 ? (*C[v])[c[v] + 1] : (*C[v])[c[v]] + q * ((*C[v])[c[v] + 1] - (*C[v])[c[v]]);
              return x;
            }, s == 0, style);
          }
      }
  return B.done();
}
static Input box(double a, double b, double c, int nx, int ny, int nz, int style = 0) {
  return voxels({0, a}, {0, b}, {0, c}, [](int, int, int) { return true; }, {nx}, {ny}, {nz}, style);
}

static void icosphere(Builder& B, P c, double r, int level, bool inward) {
  double g = (1 + std::sqrt(5.0)) / 2;
  std::vector<P> v = {{-1, g, 0}, {1, g, 0}, {-1, -g, 0}, {1, -g, 0}, {0, -1, g}, {0, 1, g},
                      {0, -1, -g}, {0, 1, -g}, {g, 0, -1}, {g, 0, 1}, {-g, 0, -1}, {-g, 0, 1}};
  std::vector<T3> t = {{0, 11, 5}, {0, 5, 1}, {0, 1, 7}, {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4}, {11, 10, 2},
                       {10, 7, 6}, {7, 1, 8}, {3, 9, 4}, {3, 4, 2}, {3, 2, 6}, {3, 6, 8}, {3, 8, 9}, {4, 9, 5},
                       {2, 4, 11}, {6, 2, 10}, {8, 6, 7}, {9, 8, 1}};
  auto unit = [](P p) {
    double l = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    return P{p[0] / l, p[1] / l, p[2] / l};
  };
  for (auto& p : v) p = unit(p);
  for (int l = 0; l < level; l++) {
    std::vector<T3> n;
    std::map<std::pair<int, int>, int> mid;
    auto m = [&](int a, int b) {
      auto k = std::minmax(a, b);
      auto it = mid.find(k);
      if (it != mid.end()) return it->second;
      v.push_back(unit({v[a][0] + v[b][0], v[a][1] + v[b][1], v[a][2] + v[b][2]}));
      return mid[k] = int(v.size()) - 1;
    };
    for (auto& f : t) {
      int a = m(f[0], f[1]), b = m(f[1], f[2]), d = m(f[2], f[0]);
      n.push_back({f[0], a, d});
      n.push_back({f[1], b, a});
      n.push_back({f[2], d, b});
      n.push_back({a, b, d});
    }
    t = n;
  }
  std::vector<int> id;
  for (auto& p : v) id.push_back(B.node({c[0] + r * p[0], c[1] + r * p[1], c[2] + r * p[2]}));
  for (auto& f : t) inward ? B.tri(id[f[0]], id[f[2]], id[f[1]]) : B.tri(id[f[0]], id[f[1]], id[f[2]]);
}
static Input sphere(int level) {
  Builder B;
  icosphere(B, {0, 0, 0}, 1, level, false);
  return B.done();
}
// annulus/tube/cylinder: grade > 1 clusters the axial nodes towards z = 0
static Input tube(double ri, double ro, double H, int nt, int nr, int nz, double grade = 1) {
  Builder B;
  auto z = [&](double s) { return H * std::pow(s, grade); };
  auto ang = [&](double s) { return s == 1 ? 0.0 : 2 * PI * s; };
  auto at = [&](double r, double s, double zz) { return P{r * std::cos(ang(s)), r * std::sin(ang(s)), zz}; };
  B.patch(nt, nz, [&](double s, double w) { return at(ro, s, z(w)); });
  if (ri > 0) {
    B.patch(nt, nz, [&](double s, double w) { return at(ri, s, z(w)); }, true);
    B.patch(nr, nt, [&](double w, double s) { return at(ri + w * (ro - ri), s, H); });
    B.patch(nr, nt, [&](double w, double s) { return at(ri + w * (ro - ri), s, 0); }, true);
  } else {
    // disc made of rings with a decreasing number of nodes
    for (int e = 0; e < 2; e++) {
      double zz = e ? H : 0;
      int n = nt;
      double r = ro;
      std::vector<int> cur;
      for (int i = 0; i < n; i++) cur.push_back(B.node(at(r, double(i) / n, zz)));
      auto tri = [&](int a, int b, int c) { e ? B.tri(a, b, c) : B.tri(a, c, b); };
      while (n > 8) {
        double hh = 2 * PI * r / n;
        double r2 = r - hh * 0.9;
        int n2 = std::max(5, int(std::lround(2 * PI * r2 / hh)));
        if (r2 < 0.5 * hh) break;
        std::vector<int> nx;
        for (int i = 0; i < n2; i++) nx.push_back(B.node(at(r2, double(i) / n2, zz)));
        int i = 0, j = 0;
        while (i < n || j < n2) {
          if (j == n2 || (i < n && (i + 0.5) / n <= (j + 0.5) / n2)) tri(cur[i % n], cur[(i + 1) % n], nx[j % n2]), i++;
          else tri(nx[j % n2], cur[i % n], nx[(j + 1) % n2]), j++;
        }
        cur = nx, n = n2, r = r2;
      }
      int o = B.node({0, 0, zz});
      for (int i = 0; i < n; i++) tri(cur[i], cur[(i + 1) % n], o);
    }
  }
  return B.done();
}
static Input torus(double R, double r, int nu, int nv) {
  Builder B;
  B.patch(nu, nv, [&](double u, double v) {
    double a = u == 1 ? 0 : 2 * PI * u, b = v == 1 ? 0 : 2 * PI * v;
    return P{(R + r * std::cos(b)) * std::cos(a), (R + r * std::cos(b)) * std::sin(a), r * std::sin(b)};
  });
  return B.done();
}
// nx x ny unit cells of side a, each with a hole of radius r; 4*m nodes around, nr radial, nz through the thickness
static Input holes(int nx, int ny, double a, double r, double th, int m, int nr, int nz) {
  Builder B;
  for (int i = 0; i < nx; i++)
    for (int j = 0; j < ny; j++) {
      double cx = (i + 0.5) * a, cy = (j + 0.5) * a;
      for (int s = 0; s < 4; s++) {
        auto X = [&, s](double u, double w, double z) {  // u: hole -> square, w: along the side
          double t = (w - 0.5) * PI / 2, y0 = r * std::sin(t), x0 = r * std::cos(t);
          double x = x0 + u * (a / 2 - x0), y = y0 + u * ((w - 0.5) * a - y0);
          for (int k = 0; k < s; k++) std::swap(x, y), x = -x;
          return P{cx + x, cy + y, z};
        };
        B.patch(nr, m, [&](double u, double w) { return X(u, w, th); });
        B.patch(nr, m, [&](double u, double w) { return X(u, w, 0); }, true);
        B.patch(m, nz, [&](double w, double z) { return X(0, w, z * th); }, true);
        bool outer = (s == 0 && i == nx - 1) || (s == 1 && j == ny - 1) || (s == 2 && i == 0) || (s == 3 && j == 0);
        if (outer) B.patch(m, nz, [&](double w, double z) { return X(1, w, z * th); });
      }
    }
  return B.done();
}
// twisted prism; Schoenhardt polyhedron for n = 3 (not tetrahedralisable without interior points)
static Input twisted(int n, double angle, double H) {
  Builder B;
  std::vector<int> a, b;
  for (int i = 0; i < n; i++) {
    double t = 2 * PI * i / n;
    a.push_back(B.node({std::cos(t), std::sin(t), 0}));
    b.push_back(B.node({std::cos(t + angle), std::sin(t + angle), H}));
  }
  for (int i = 0; i < n; i++) {
    int j = (i + 1) % n;
    B.tri(a[i], a[j], b[i]);
    B.tri(a[j], b[j], b[i]);
    if (i > 0 && j > 0) B.tri(a[0], a[j], a[i]), B.tri(b[0], b[i], b[j]);
  }
  return B.done();
}
// Chazelle-like block: a box with n deep notches from below and n from above, whose edges are lines of the saddle
// z = xy -+ eps
static Input chazelle(int n, double eps) {
  Builder B;
  // wedge notches cut into the box [0,n+1]^2 x [-D, (n+1)^2+D]; notch i along y at x = i (from below) with ridge
  // z = i*y - eps, notch j along x at y = j (from above) with valley z = j*x + eps
  double L = n + 1, D = 2, w = 0.02, Z0 = -D, Z1 = L * L + D;
  // bottom, seen from below, strips between notches; front/back faces are fans
  std::vector<std::array<int, 2>> bl, tl;  // bottom polyline nodes at y=0 / y=L, top polyline nodes at x=0 / x=L
  for (int i = 0; i <= n + 1; i++) {
    if (i == 0 || i == n + 1) {
      bl.push_back({B.node({double(i), 0, Z0}), B.node({double(i), L, Z0})});
      tl.push_back({B.node({0, double(i), Z1}), B.node({L, double(i), Z1})});
    } else {
      bl.push_back({B.node({i - w, 0, Z0}), B.node({i - w, L, Z0})});
      bl.push_back({B.node({double(i), 0, -eps}), B.node({double(i), L, i * L - eps})});
      bl.push_back({B.node({i + w, 0, Z0}), B.node({i + w, L, Z0})});
      tl.push_back({B.node({0, i - w, Z1}), B.node({L, i - w, Z1})});
      tl.push_back({B.node({0, double(i), eps}), B.node({L, double(i), i * L + eps})});
      tl.push_back({B.node({0, i + w, Z1}), B.node({L, i + w, Z1})});
    }
  }
  for (size_t i = 0; i + 1 < bl.size(); i++) {
    B.quad(bl[i][0], bl[i][1], bl[i + 1][1], bl[i + 1][0]);
    B.quad(tl[i][0], tl[i][1], tl[i + 1][1], tl[i + 1][0]);
  }
  // side polygons: ear clipping in the plane
  auto side = [&](std::vector<int> poly, int u, int v) {
    auto ar = [&](int a, int b, int c) {
      const P &p = B.in.points[a], &q = B.in.points[b], &r = B.in.points[c];
      return (q[u] - p[u]) * (r[v] - p[v]) - (q[v] - p[v]) * (r[u] - p[u]);
    };
    for (int guard = 0; poly.size() > 3 && guard < 100000; guard++) {
      int m = int(poly.size()), i = guard % m, a = poly[(i + m - 1) % m], b = poly[i], c = poly[(i + 1) % m];
      if (ar(a, b, c) <= 0) continue;
      bool ok = true;
      for (int q : poly)
        if (q != a && q != b && q != c && ar(a, b, q) >= 0 && ar(b, c, q) >= 0 && ar(c, a, q) >= 0) ok = false;
      if (!ok) continue;
      B.tri(a, b, c);
      poly.erase(poly.begin() + i);
    }
    B.tri(poly[0], poly[1], poly[2]);
  };
  std::vector<int> f;
  for (auto& b : bl) f.push_back(b[0]);  // y = 0, outward -y: (x,z) counterclockwise
  f.push_back(tl[0][1]), f.push_back(tl[0][0]);
  side(f, 0, 2);
  f.clear();
  for (auto it = bl.rbegin(); it != bl.rend(); ++it) f.push_back((*it)[1]);  // y = L, outward +y: (z,x)
  f.push_back(tl.back()[0]), f.push_back(tl.back()[1]);
  side(f, 2, 0);
  f.clear();
  for (auto& t : tl) f.push_back(t[0]);  // x = 0, outward -x: (z,y)
  f.push_back(bl[0][1]), f.push_back(bl[0][0]);
  side(f, 2, 1);
  f.clear();
  for (auto it = tl.rbegin(); it != tl.rend(); ++it) f.push_back((*it)[1]);  // x = L, outward +x: (y,z)
  f.push_back(bl.back()[0]), f.push_back(bl.back()[1]);
  side(f, 1, 2);
  return B.done();
}
static Input rotated(Input in, double a = 0.7, double b = 1.1) {
  for (auto& p : in.points) {
    double x = p[0] * std::cos(a) - p[1] * std::sin(a), y = p[0] * std::sin(a) + p[1] * std::cos(a), z = p[2];
    p = {x + 3.1, y * std::cos(b) - z * std::sin(b) - 0.3, y * std::sin(b) + z * std::cos(b) + 10.7};
  }
  return in;
}
struct Rnd {
  unsigned long long s;
  double operator()() {
    s = s * 6364136223846793005ull + 1442695040888963407ull;
    return double(s >> 33) / double(1ull << 31);
  }
};
static Input jitter(Input in, double amp, unsigned seed) {  // moves nodes by amp * size
  Rnd r{seed};
  for (size_t i = 0; i < in.points.size(); i++)
    for (int k = 0; k < 3; k++) in.points[i][k] += amp * in.size[i] * (2 * r() - 1);
  return in;
}
// random star-shaped surface: icosphere with random radii
static Input spiky(int level, double lo, unsigned seed) {
  Input in = sphere(level);
  Rnd r{seed};
  for (auto& p : in.points) {
    double s = lo + (1 - lo) * r();
    for (double& c : p) c *= s;
  }
  Builder B;
  B.in = in;
  return B.done();
}

// ------------------------------------------------------------------------------------------------ checks
static P sub(const P& a, const P& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
static P crs(const P& a, const P& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
static double dt(const P& a, const P& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

static std::string check(const Input& in, const Output& o, double* minang, double* maxang, double* p1, double* small,
                         double* verr, double* hratio) {
  if (o.points.size() < in.points.size()) return "points missing";
  for (size_t i = 0; i < in.points.size(); i++)
    if (o.points[i] != in.points[i]) return "input point moved";
  const int F[4][3] = {{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};  // outward
  std::map<T3, std::array<int, 2>> f;                                 // sorted -> even, odd count
  std::vector<double> ang;
  double vol = 0, el = 0;
  size_t ne = 0;
  std::vector<char> used(o.points.size(), 0);
  for (auto& t : o.tets) {
    const P &a = o.points[t[0]], &b = o.points[t[1]], &c = o.points[t[2]], &d = o.points[t[3]];
    for (int k : t) used[k] = 1;
    if (sc::tet::orient3d_sign(a.data(), b.data(), c.data(), d.data()) <= 0) return "non-positive tet";
    double v = dt(crs(sub(b, a), sub(c, a)), sub(d, a)) / 6;
    if (!(v > 0)) return "non-positive floating point volume";
    vol += v;
    P n[4];
    for (int i = 0; i < 4; i++) {
      T3 k{t[F[i][0]], t[F[i][1]], t[F[i][2]]};
      n[i] = crs(sub(o.points[k[1]], o.points[k[0]]), sub(o.points[k[2]], o.points[k[0]]));
      int par = 0;
      T3 s = k;
      if (s[0] > s[1]) std::swap(s[0], s[1]), par ^= 1;
      if (s[1] > s[2]) std::swap(s[1], s[2]), par ^= 1;
      if (s[0] > s[1]) std::swap(s[0], s[1]), par ^= 1;
      f[s][par]++;
    }
    double lo = 180;
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) {
        P x = crs(n[i], n[j]);
        double w = 180 - std::atan2(std::sqrt(dt(x, x)), dt(n[i], n[j])) * 180 / PI;
        lo = std::min(lo, w);
        *maxang = std::max(*maxang, w);
        P e = sub(o.points[t[i]], o.points[t[j]]);
        double hs = 0;
        int cnt = 0;
        for (int q : {t[i], t[j]})
          if (q < int(in.size.size())) hs += in.size[q], cnt++;
        if (cnt) el += std::sqrt(dt(e, e)) / (hs / cnt), ne++;
      }
    ang.push_back(lo);
  }
  for (size_t i = in.points.size(); i < o.points.size(); i++)
    if (!used[i]) return "unused interior point";
  double ref = 0;
  P org = in.points[in.tris[0][0]];
  for (auto& t : in.tris) {
    ref += dt(sub(in.points[t[0]], org), crs(sub(in.points[t[1]], org), sub(in.points[t[2]], org))) / 6;
    T3 s = t;
    int par = 0;
    if (s[0] > s[1]) std::swap(s[0], s[1]), par ^= 1;
    if (s[1] > s[2]) std::swap(s[1], s[2]), par ^= 1;
    if (s[0] > s[1]) std::swap(s[0], s[1]), par ^= 1;
    auto it = f.find(s);
    if (it == f.end() || it->second[par] != 1 || it->second[par ^ 1] != 0) return "input triangle not a face of one tet";
    f.erase(it);
  }
  for (auto& [k, c] : f)
    if (c[0] != 1 || c[1] != 1) return "interior face not shared by two tets";
  *verr = std::fabs(vol / ref - 1);
  if (*verr > 1e-10) return "volume";
  std::sort(ang.begin(), ang.end());
  *minang = ang[0];
  *p1 = ang[ang.size() / 100];
  *small = 100.0 * double(std::lower_bound(ang.begin(), ang.end(), 15.0) - ang.begin()) / double(ang.size());
  *hratio = ne ? el / double(ne) : 0;
  return "";
}

// want: least acceptable minimum dihedral angle; expect_ok = 0: must be refused; -1: either, but never a bad mesh
static bool run(const char* name, const Input& in, double want = 0, int expect_ok = 1) {
  auto t0 = std::chrono::steady_clock::now();
  Output o = sc::tet::tetrahedralize(in, g_verbose);
  double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  g_count++;
  if (!o.ok) {
    bool good = expect_ok != 1 && !o.message.empty();
    g_fail += !good;
    std::printf("%-26s %7zu refused in %.2fs: %s (%zu edges, %zu tris) %s\n", name, in.tris.size(), s, o.message.c_str(),
                o.missing_edges.size(), o.missing_tris.size(), good ? "PASS" : "FAIL");
    std::fflush(stdout);
    return good;
  }
  double mn = 0, mx = 0, p1 = 0, sm = 0, ve = 0, hr = 0;
  std::string e = check(in, o, &mn, &mx, &p1, &sm, &ve, &hr);
  if (e.empty() && expect_ok == 0) e = "should have been refused";
  if (e.empty() && mn < want) e = "quality";
  g_fail += !e.empty();
  std::printf("%-26s %7zu %8zu %8zu  %6.2f %6.2f %6.1f %6.2f%%  %7.1e %5.2f %7.2fs  %s %s\n", name, in.tris.size(),
              o.points.size(), o.tets.size(), mn, p1, mx, sm, ve, hr, s, e.empty() ? "PASS" : "FAIL", e.c_str());
  std::fflush(stdout);
  return e.empty();
}

int main(int argc, char** argv) {
  std::set<std::string> g;
  for (int i = 1; i < argc; i++)
    if (!std::strcmp(argv[i], "-v")) g_verbose++;
    else if (!std::strcmp(argv[i], "-s") && i + 1 < argc) g_seed = unsigned(std::atoi(argv[++i]));
    else if (!std::strcmp(argv[i], "-n") && i + 1 < argc) g_nseed = unsigned(std::atoi(argv[++i]));
    else g.insert(argv[i]);
  if (g.empty()) g = {"small", "box", "round", "holes", "hard", "stress", "bad"};
  auto on = [&](const char* s) { return g.count(s) > 0; };
  std::printf("%-26s %7s %8s %8s  %6s %6s %6s %7s  %7s %5s %8s\n", "case", "tris", "nodes", "tets", "min", "p1", "max",
              "<15deg", "vol.err", "l/h", "time");
  auto L = [](int n, int s) {
    return voxels({0, 1, 2}, {0, 1, 2}, {0, 1}, [](int i, int j, int) { return !(i && j); }, {n, n}, {n, n}, {n}, s);
  };
  auto cavity = [](int n, int level) {
    Builder B;
    B.in = box(1, 1, 1, n, n, n);
    B.tol = 1e-9;
    icosphere(B, {0.5, 0.5, 0.5}, 0.25, level, true);
    return B.done();
  };
  if (on("small")) {
    run("single tet", twisted(3, 0, 1), 0);
    run("cube 1", box(1, 1, 1, 1, 1, 1), 8);
    run("cube 2", box(1, 1, 1, 2, 2, 2), 8);
    run("cube 4", box(1, 1, 1, 4, 4, 4), 8);
    run("cube 4 rotated", rotated(box(1, 1, 1, 4, 4, 4)), 8);
    run("cube 5 alternating", box(1, 1, 1, 5, 5, 5, 1), 8);
    run("sphere 1", sphere(1), 8);
    run("sphere 2", sphere(2), 8);
    run("L 3", L(3, 0), 8);
    run("tube small", tube(0.8, 1, 1, 24, 1, 4), 8);
    run("torus small", torus(1, 0.3, 24, 10), 8);
    run("cylinder small", tube(0, 1, 2, 16, 1, 5), 8);
    run("cavity small", cavity(4, 1), 8);
    run("Schoenhardt 30", twisted(3, PI / 6, 1));
    run("holes small", holes(2, 1, 1, 0.25, 0.25, 4, 2, 1), 8);
  }
  if (on("box")) {
    run("cube 10", box(1, 1, 1, 10, 10, 10), 8);
    run("cube 10 alternating", box(1, 1, 1, 10, 10, 10, 1), 8);
    run("cube 20", box(1, 1, 1, 20, 20, 20), 8);
    run("cube 20 rotated", rotated(box(1, 1, 1, 20, 20, 20)), 8);
    run("plate 100x20x1 h=1", box(100, 20, 1, 100, 20, 1), 8);
    run("plate 100x20x1 h=2", box(100, 20, 1, 50, 10, 1), 8);
    run("plate h=2 rotated", rotated(box(100, 20, 1, 50, 10, 1)), 8);
    run("plate h=1.5 alternating", box(100, 20, 1, 67, 13, 1, 1), 8);
    run("L 10", L(10, 0), 8);
    {
      Input p = voxels({0, 49, 51, 149, 151, 200}, {0, 300}, {0, 2, 32}, [](int i, int, int k) { return k == 0 || i == 1 || i == 3; },
                       {12, 1, 24, 1, 12}, {75}, {1, 8});
      for (auto& x : p.points) x[0] += 12000.1, x[1] -= 3000.3;
      run("stiffened panel, mm", p, 8);
    }
    run("L 10 rotated", rotated(L(10, 1)), 8);
    run("U with box cavity", voxels({0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 3},
                                    [](int i, int j, int k) { return !(i == 1 && j == 1 && k >= 1) && !(i == 0 && j == 1 && k == 1); },
                                    {5, 5, 5}, {5, 5, 5}, {5, 5, 5}), 8);
    Input fine = box(1, 1, 1, 6, 6, 6);
    std::fill(fine.size.begin(), fine.size.end(), 0.08);
    run("cube 6, interior h/2", fine, 8);
    fine.size.assign(fine.points.size(), 1.0);
    fine.max_size = 0.1;
    run("cube 6, max_size 0.1", fine, 8);
    fine.size.clear();
    fine.max_size = 1e300;
    run("cube 6, no sizes given", fine, 8);
    run("graded box 1:8", voxels({0, 1, 3, 7, 15}, {0, 8}, {0, 8}, [](int, int, int) { return true; }, {4, 4, 4, 4}, {8}, {8}), 0);
  }
  if (on("round")) {
    run("sphere 3", sphere(3), 8);
    run("sphere 4", sphere(4), 8);
    run("cylinder", tube(0, 1, 3, 40, 1, 20), 8);
    run("cylinder uneven", tube(0, 1, 6, 48, 1, 24, 1.6), 8);
    run("cylinder uneven rot", rotated(tube(0, 1, 6, 48, 1, 24, 1.6)), 8);
    run("torus", torus(1, 0.3, 64, 20), 8);
    run("torus fine", torus(1, 0.3, 128, 40), 8);
    run("cube, spherical cavity", cavity(10, 3), 8);
    run("tube t/R=0.05", tube(0.95, 1, 2, 100, 1, 32), 8);
    run("tube t/R=0.01", tube(0.99, 1, 0.4, 400, 1, 26), 8);
    run("tube thin, coarse", tube(0.95, 1, 2, 40, 1, 12), 0);
    run("tube t/R=0.1, 2 layers", rotated(tube(0.9, 1, 2, 120, 2, 40)), 8);
  }
  if (on("holes")) {
    run("plate 4x2 holes", holes(4, 2, 1, 0.25, 0.125, 8, 3, 1), 8);
    run("plate 6x4 holes", holes(6, 4, 1, 0.3, 0.2, 8, 2, 2), 8);
    run("plate 6x4 holes rot", rotated(holes(6, 4, 1, 0.3, 0.2, 8, 2, 2)), 8);
    run("block 2x2 holes", holes(2, 2, 1, 0.2, 1, 8, 3, 8), 8);
  }
  if (on("hard")) {
    for (int n = 3; n <= 8; n++)
      for (double a : {0.2, 0.4, 0.5}) {
        char nm[64];
        std::snprintf(nm, sizeof nm, "twisted prism %d, %.2f", n, a);
        run(nm, twisted(n, a * 2 * PI / n * (n == 3 ? 0.9 : 1), 1));
      }
    for (int n : {1, 2, 3, 5, 8}) {
      char nm[64];
      std::snprintf(nm, sizeof nm, "Chazelle %d", n);
      run(nm, chazelle(n, 0.05), 0, n == 1 ? 1 : -1);
    }
    run("Chazelle 5 rotated", rotated(chazelle(5, 0.05)), 0, -1);
    run("Chazelle 4, eps 1e-3", chazelle(4, 1e-3), 0, -1);
    run("box 1000:1000:1 coarse", box(1000, 1000, 1, 3, 3, 1));
    Input nq = box(20, 1, 1, 1, 6, 6);
    std::fill(nq.size.begin(), nq.size.end(), 1.0);
    run("needle quads 20:1/6", nq);
    run("strips on a plate", box(10, 10, 0.1, 40, 2, 1));
  }
  if (on("stress")) {
    for (unsigned s = 1; s <= 20; s++) {
      char nm[64];
      std::snprintf(nm, sizeof nm, "spiky sphere seed %u", s);
      run(nm, spiky(1 + s % 3, 0.25, s));
    }
    for (unsigned s = 1; s <= 10; s++) {
      char nm[64];
      std::snprintf(nm, sizeof nm, "jittered L seed %u", s);
      run(nm, jitter(L(4, s % 2), 0.2, s));
      std::snprintf(nm, sizeof nm, "jittered torus seed %u", s);
      run(nm, jitter(torus(1, 0.3, 30, 9), 0.15, s));
      std::snprintf(nm, sizeof nm, "tiny noise cube seed %u", s);
      run(nm, jitter(box(1, 1, 1, 6, 6, 6), 1e-15 * std::pow(100.0, int(s % 5)), s), 5);
    }
  }
  if (on("fuzz"))
    for (unsigned s = g_seed; s < g_seed + g_nseed; s++) {
      Rnd r{s * 7919ull};
      for (int k = 0; k < 5; k++) r();
      auto I = [&](int a, int b) { return a + int(r() * (b - a + 1)); };
      Input in;
      const char* what = "";
      double want = 5;
      switch (s % 8) {
        case 0: what = "box", in = box(I(1, 6), I(1, 6), 1, I(3, 14), I(3, 14), I(1, 4), I(0, 1)), want = 0; break;
        case 1: what = "tube", in = tube(1 - 0.02 * I(1, 12), 1, 1 + r(), I(40, 140), I(1, 2), I(10, 40)), want = 0; break;
        case 2: what = "cyl", in = tube(0, 1, 1 + 2 * r(), I(12, 60), 1, I(4, 30), 1 + 0.4 * r()), want = 0; break;
        case 3: what = "torus", in = torus(1, 0.1 + 0.6 * r(), I(16, 90), I(6, 30)), want = 0; break;
        case 4: what = "holes", in = holes(I(1, 4), I(1, 3), 1, 0.15 + 0.25 * r(), 0.1 + 0.3 * r(), I(3, 10), I(1, 4), I(1, 3)), want = 0; break;
        case 5: what = "cavity", in = cavity(I(3, 12), I(1, 3)); break;
        case 6: what = "spiky", in = spiky(I(1, 3), 0.2 + 0.7 * r(), s), want = 0; break;
        default: {  // random union of cells
          unsigned mask = unsigned(r() * (1 << 27)) | 1u;
          int n = I(1, 5);
          what = "cells";
          want = 0;
          in = voxels({0, 1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 3},
                      [&](int i, int j, int k) { return (mask >> (9 * i + 3 * j + k)) & 1u; }, {n, n, n}, {n, n, n}, {n, n, n}, I(0, 1));
        }
      }
      if (I(0, 1)) in = rotated(in, 6 * r(), 6 * r());
      if (I(0, 1))  // millimetres, far from the origin
        for (size_t i = 0; i < in.points.size(); i++) {
          for (double& c : in.points[i]) c = 1000 * c + 54321.0;
          in.size[i] *= 1000;
        }
      const bool jit = I(0, 3) == 0;
      const double amp = jit ? std::pow(10.0, -I(2, 14)) : 0;
      if (jit) in = jitter(in, amp, s);
      if (g_verbose) std::fprintf(stderr, "seed %u: %s, jitter %g\n", s, what, amp);
      char nm[64];
      std::snprintf(nm, sizeof nm, "fuzz %u %s%s", s, what, jit ? " jitter" : "");
      run(nm, in, want);
    }
  if (on("bad")) {
    run("empty", Input{}, 0, 0);
    Input a = box(1, 1, 1, 3, 3, 3);
    a.tris.pop_back();
    run("open surface", a, 0, 0);
    a = box(1, 1, 1, 3, 3, 3);
    std::swap(a.tris[5][0], a.tris[5][1]);
    run("one flipped triangle", a, 0, 0);
    a = box(1, 1, 1, 3, 3, 3);
    for (auto& t : a.tris) std::swap(t[0], t[1]);
    run("normals inwards", a, 0, 0);
    Builder B;
    icosphere(B, {0, 0, 0}, 1, 2, false);
    icosphere(B, {1, 0.1, 0.2}, 1, 2, false);
    run("two overlapping spheres", B.done(), 0, 0);
    run("thin 9-gon tube", tube(0.97, 1, 1, 9, 1, 3), 0, -1);
    a = tube(0.97, 1, 1, 8, 1, 3);
    for (auto& p : a.points) {  // rotate the inner wall by half a facet: it then crosses the outer one
      double r = std::hypot(p[0], p[1]);
      if (r < 0.99) p = {p[0] * std::cos(PI / 8) - p[1] * std::sin(PI / 8), p[0] * std::sin(PI / 8) + p[1] * std::cos(PI / 8), p[2]};
    }
    run("rotated inner wall", a, 0, 0);
    a = box(1, 1, 1, 2, 2, 2);
    int n = int(a.points.size());
    Input b = a;
    for (auto& p : b.points) a.points.push_back(p);
    for (auto& t : b.tris) a.tris.push_back({t[0] + n, t[1] + n, t[2] + n});
    run("coincident duplicate box", a, 0, 0);
    a = box(1, 1, 1, 2, 2, 2);
    a.points[3][1] = NAN;
    run("nan", a, 0, 0);
    a = box(1, 1, 1, 2, 2, 2);
    for (auto& p : a.points) p[2] = 0;
    run("flat", a, 0, 0);
    a = box(1, 1, 1, 2, 2, 2);
    a.tris[0][0] = 999;
    run("index out of range", a, 0, 0);
    a = voxels({0, 1, 2}, {0, 1, 2}, {0, 1}, [](int i, int j, int) { return i == j; }, {3, 3}, {3, 3}, {3});
    run("two boxes sharing an edge", a, 0, -1);
    run("spheres in 2 pieces", [] {
      Builder C;
      icosphere(C, {0, 0, 0}, 1, 2, false);
      icosphere(C, {2.05, 0, 0}, 1, 2, false);
      return C.done();
    }());
  }
  if (on("big")) {
    run("cube 24", box(1, 1, 1, 24, 24, 24), 8);
    run("sphere 5", sphere(5), 8);
    run("plate 100x20x1 h=0.5", box(100, 20, 1, 200, 40, 2), 8);
    run("plate 10x6 holes", holes(10, 6, 1, 0.3, 0.15, 12, 4, 2), 8);
    run("tube fine", tube(0.95, 1, 2, 250, 2, 80), 8);
  }
  std::printf("%d cases, %d failed\n", g_count, g_fail);
  return g_fail != 0;
}
