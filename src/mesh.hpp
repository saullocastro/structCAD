// Finite element mesh with frozen topology and differentiable node positions.
#pragma once
#include <pybind11/pybind11.h>
#include <memory>
#include <set>
#include "build.hpp"
namespace sc {
enum class Cell { Line2 = 0, Line3, Tri3, Tri6, Quad4, Quad8, Quad9, Tet4, Tet10, Hex8, Hex20, Hex27, Wedge6, Wedge15 };
// Faces or edges that get equal meshes: the motion x -> R x + t (R by rows, then t) takes the first of each pair to the second.
struct Twin { std::vector<std::pair<int, int>> faces, edges; std::array<double, 12> T; V3 carry(const V3 &x, bool back = false) const { const V3 r[3] = {{T[0], T[1], T[2]}, {T[3], T[4], T[5]}, {T[6], T[7], T[8]}}, t{T[9], T[10], T[11]}; if (!back) return V3(dot(r[0], x), dot(r[1], x), dot(r[2], x)) + t; const V3 y = x - t; return r[0] * y.x + r[1] * y.y + r[2] * y.z; } };
// Sizes on a regular grid of points, linear between them and constant outside.
struct SizeField { V3 lo; std::array<double, 3> d; std::array<int, 3> n; std::vector<double> v;
  double at(const V3 &x) const { int i[3]; double t[3]; for (int k = 0; k < 3; k++) { const double z = std::min(double(n[k] - 1), std::max(0.0, (x[k] - lo[k]) / d[k])); i[k] = std::max(0, std::min(n[k] - 2, (int)z)); t[k] = z - i[k]; }
    double r = 0; for (int c = 0; c < 8; c++) { double w = 1; size_t q = 0; for (int k = 0; k < 3; k++) { const int b = c >> k & 1; w *= b ? t[k] : 1 - t[k]; q = q * n[k] + std::min(n[k] - 1, i[k] + b); } if (w > 0) r += w * v[q]; } return r; } };
// Rows of elements along an edge: their number, the height of the first one (0: the size there) and the ratio of the heights.
struct Rows { int n; double first, ratio; };
struct MeshOpts {
  double size = 1; double min_size = 0; double angle = 0.35;          // curvature: maximum turning per element (radians); not below min_size, which is a tenth of the size if negative
  double growth = 1.35, flat_growth = 0, inner = 1.25;          // inner: largest size inside solids, over size
  int order = 1; bool quads = false; bool serendipity = true;
  std::map<int, double> esize, fsize, vsize; std::map<int, int> ecount;
  std::vector<int> mapped;                                              // faces to mesh with a structured grid when they have 4 sides
  std::vector<Twin> twins; std::map<int, Rows> rows; std::set<int> tets; std::map<int, std::vector<double>> layers; std::vector<std::vector<int>> equal;      // tets: solids with tetrahedra although hexahedra are asked for; layers: by solid, heights from the lower end (y, x if it is level) or their fractions; equal: edges with the same number of elements
  bool sweep = true, surface_only = false, centre = false; int verbose = 0;
  std::set<std::pair<int, int>> near;                                   // faces nearer to each other than the height of the chords, known from another mesh of the shape
  int tries = 10;                                                       // attempts with smaller elements around the places that fail
  std::shared_ptr<const SizeField> field; int through = 0;             // through: elements that a wall gets at least through its thickness, 0: half of one
  int thin = 0; };                                                      // walls thinner than half of the elements: 0 nothing, 1 smaller elements, 2 wedges where the solid can be swept, else 1
struct NodeOwner { signed char dim; int id; double a, b; };            // 0 vertex | 1 edge, fraction a | 2 face, chart (a,b) | 3 solid
struct Mesh {
  const Model *m; Body body; MeshOpts opt; std::vector<V3> x; std::vector<NodeOwner> own; std::vector<int> touch; std::set<std::pair<int, int>> near;      // touch: nodes where the shape touches itself
 
  std::map<int, std::vector<std::array<int, 3>>> tri; std::map<int, std::vector<std::array<int, 4>>> quad;      // per face, chart orientation (CCW)
  std::map<int, std::vector<int>> enodes;                               // nodes along each edge
  std::vector<std::vector<std::array<int, 4>>> tet; std::vector<std::vector<std::array<int, 8>>> hex; std::vector<std::vector<std::array<int, 6>>> wedge; std::vector<std::vector<std::array<int, 5>>> pyr;   // per solid
  struct Mid { int a, b; }; std::map<std::pair<int, int>, int> mid;     // quadratic mid-side nodes
  std::map<int, std::vector<std::array<int, 5>>> qmid;                  // Quad9 centres per face: corner nodes, centre
  std::vector<std::vector<std::pair<int, double>>> avg;                 // for nodes that are linear combinations of others (solid interior mids)
  // frozen harmonic maps: per face / per solid, interior nodes and weights
  struct Harm { std::vector<int> in; std::vector<int> ptr, col; std::vector<double> w, diag; std::vector<int> bnd; mutable std::shared_ptr<const class Multigrid> grid; };      // grid: made by the first solution of a large map
  std::map<int, Harm> fh; std::vector<Harm> sh;
  std::map<int, std::string> unswept;                                   // solids that were to be swept and could not be, and why
  std::vector<std::vector<std::pair<int, int>>> same;                   // for each twin the pairs of nodes
  std::vector<std::string> notes;                                       // what the user should know about the mesh
  template <class P> std::vector<Vec3<P>> positions(Eval<P> &E) const;   // node positions for the parameters of E
};
Mesh make_mesh(Model &m, const Body &b, const MeshOpts &o);
// linear triangles made elsewhere (tess.cpp) as a mesh with differentiable nodes: triangles t0[i] .. t0[i + 1] of face i refer to its points p0[i] .., these to the nodes
Mesh mesh_of(const Model &m, const Body &b, const std::vector<V3> &x, const std::vector<NodeOwner> &own, const std::vector<int> &faces, const std::vector<int> &t0, const std::vector<int> &p0, const std::vector<int> &pn, const std::vector<std::array<int, 3>> &t, const std::vector<int> &edges, const std::vector<int> &e0, const std::vector<int> &en);
std::vector<V3> mesh_morph(const Mesh &M, const std::vector<double> &p);
void mesh_jacobian(const Mesh &M, const std::vector<double> &p, double *out);   // n x 3 x np
std::vector<double> mesh_adjoint(const Mesh &M, const std::vector<double> &p, const double *dJdx);   // n x 3 -> np
void bind_mesh(pybind11::module_ &m);
}  // namespace sc
