// Display triangulation: few triangles within a given distance of the exact shape, watertight, with exact normals.
#pragma once
#include "mesh.hpp"
namespace sc {
struct Tess {
  std::vector<V3> x; std::vector<NodeOwner> own;                       // nodes, shared by neighbouring faces
  std::vector<int> faces, edges;                                       // the entities, in the order of the arrays below
  std::vector<int> pn, p0{0}; std::vector<V3> nor;                     // points of face i: p0[i] .. p0[i + 1]; node and unit chart normal of each
  std::vector<std::array<int, 3>> t; std::vector<int> t0{0};           // triangles of face i: t0[i] .. t0[i + 1]; numbers of points within the face, counterclockwise in the chart
  std::vector<int> en, e0{0}; std::vector<double> dev;                 // nodes along edge i; bound of the deviation of each face
  double edev = 0;                                                     // largest deviation of the chords from the edges
};
Tess tessellate(const Model &m, const Body &b, double d, double angle);
double tess_size(const Model &m, const Body &b);                       // diagonal of the bounding box
void bind_tess(pybind11::module_ &m);
}  // namespace sc
