// 2D constrained Delaunay triangulation with adjacency; also the data structure of the surface remesher.
#pragma once
#include "core.hpp"
namespace sc {
double orient2(const V2 &a, const V2 &b, const V2 &c);      // exact sign
struct Tri2 {
  std::vector<V2> p;
  std::vector<std::array<int, 3>> t, n;                     // vertices; neighbour across the edge opposite to vertex i (-1 none)
  std::vector<std::array<int, 3>> c;                        // constraint id of that edge (-1 none)
  std::vector<char> alive;
  std::vector<int> v2t;                                     // some alive triangle at each vertex
  int nsuper = 3;
  // points p are the first entries; three super vertices are appended at the end by build()
  void build(const std::vector<V2> &pts);                   // Delaunay of pts (indices preserved)
  void insert(int iv, int hint);
  void split_edge(int a, int on, int iv);
  bool constrain(int a, int b, int id);                     // force the segment a-b
  void legalize(std::vector<std::pair<int, int>> &st);
  bool flip(int a, int ia);                                 // flip edge opposite to corner ia of triangle a (no test)
  int find_edge(int a, int b, int &i) const;                // triangle with directed edge a->b; i = opposite corner
  int locate(const V2 &q, int hint) const;
  std::vector<int> star(int v) const;                       // alive triangles around v
  void link(int a, int ia, int b);                          // neighbour b across corner ia, and back
  bool incircle(int a, int b, int c_, int d) const;
};
}  // namespace sc
