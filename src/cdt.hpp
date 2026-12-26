// 2D constrained Delaunay triangulation with adjacency; also the data structure of the surface remesher.
#pragma once
#include "core.hpp"
namespace sc {
double orient2_exact(const V2 &a, const V2 &b, const V2 &c);
inline double orient2(const V2 &a, const V2 &b, const V2 &c) {      // exact sign
  const double l = (a.u - c.u) * (b.v - c.v), r = (a.v - c.v) * (b.u - c.u), d = l - r, e = 3.4e-16 * (std::fabs(l) + std::fabs(r)); return d > e || d < -e ? d : orient2_exact(a, b, c); }
inline int next3(int i) { return i == 2 ? 0 : i + 1; }      // corners of a triangle in turn
inline int prev3(int i) { return i == 0 ? 2 : i - 1; }
struct Tri2 {
  std::vector<V2> p;
  std::vector<std::array<int, 3>> t, n;                     // vertices; neighbour across the edge opposite to vertex i (-1 none)
  std::vector<std::array<int, 3>> c;                        // constraint id of that edge (-1 none)
  std::vector<char> alive;
  std::vector<int> v2t;                                     // some alive triangle at each vertex
  int nsuper = 3; std::vector<std::pair<int, int>> todo;    // todo: work space of insert()
  // points p are the first entries; three super vertices are appended at the end by build()
  void build(const std::vector<V2> &pts);                   // Delaunay of pts (indices preserved)
  void insert(int iv, int hint);
  void split_edge(int a, int on, int iv);
  bool constrain(int a, int b, int id);                     // force the segment a-b
  bool shorten(int a, int b, const std::vector<std::pair<int, int>> &cr);      // part of it for a long segment
  void legalize(std::vector<std::pair<int, int>> &st);
  bool flip(int a, int ia);                                 // flip edge opposite to corner ia of triangle a (no test)
  int find_edge(int a, int b, int &i) const;                // triangle with directed edge a->b; i = opposite corner
  int locate(const V2 &q, int hint) const;
  std::vector<int> star(int v) const;                       // alive triangles around v
  void star(int v, std::vector<int> &r) const;              // the same into a list that is used again
  template <class F> bool around(int v, F f) const {        // f(triangle, corner at v) for the same triangles in the same order, until it returns true
    const int a0 = v2t[v]; int a = a0; size_t k = 0; do { int i = 0; while (t[a][i] != v) i++; if (f(a, i)) return true; a = n[a][next3(i)]; } while (a >= 0 && a != a0 && ++k < t.size() + 1);
    if (a < 0) { a = a0; while (true) { int i = 0; while (t[a][i] != v) i++; a = n[a][prev3(i)]; if (a < 0 || a == a0) break; int j = 0; while (t[a][j] != v) j++; if (f(a, j)) return true; } } return false; }
  void link(int a, int ia, int b);                          // neighbour b across corner ia, and back
  bool incircle(int a, int b, int c_, int d) const;
};
}  // namespace sc
