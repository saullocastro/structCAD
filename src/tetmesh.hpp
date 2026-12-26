// Tetrahedral mesher for closed triangulated surfaces with embedded sheets, lines and nodes. Self-contained C++17, no
// dependencies.
//
// Guarantee: when Output::ok is true, every triangle of the surface is a face of exactly one tet and every triangle of a
// sheet of exactly two, every line is an edge and every node a vertex of a tet, no node was added on them, input points
// are unmoved (but for those marked as free), and all tets are positively oriented (checked with exact arithmetic).
#pragma once
#include <array>
#include <functional>
#include <string>
#include <vector>

namespace sc::tet {

struct Input {
  std::vector<std::array<double, 3>> points;  // surface nodes
  std::vector<std::array<int, 3>> tris;       // closed surface(s), normals pointing out of the material
  std::vector<double> size;                   // target edge length at each node (empty or <=0: mean incident edge)
  double max_size = 1e300;                    // everywhere
  double growth = 0.35;                       // the size inside grows by this much per unit of distance from the surface nodes
  std::function<double(const std::array<double, 3>&)> field;  // largest size at a point, optional; called from several threads
  // Inside the material, optional. They may touch the surface and each other at common nodes and edges only.
  std::vector<std::array<int, 3>> sheets;     // triangles, either orientation: faces of two tets
  std::vector<std::array<int, 2>> lines;      // edges of tets
  std::vector<int> nodes;                     // nodes of tets
  // Points of the surface that may move within it for better tets, optional: marks for the points, and the place on the surface next to a position near the point (called from several threads).
  std::vector<char> free;
  std::function<std::array<double, 3>(int, const std::array<double, 3>&)> onto;
  std::vector<double> bend;                   // height of the arcs over the sides of the surface at each point, for quadratic elements: points beside tets that are not much higher do not move
  // Layers of tets over the thickness of walls, optional: no way along sides of tets from one face of a wall to the other shall be shorter than this. `across` gives the direction
  // through the wall at a point with the length layers/thickness, so that its product with a side counts the layers which that one crosses; zero away from walls (called from several threads).
  int layers = 1;
  std::function<std::array<double, 3>(const std::array<double, 3>&)> across;
};

struct Output {
  bool ok = false;
  std::string message;
  std::vector<std::array<double, 3>> points;      // input points (same order; only free ones may have moved), then interior points
  std::vector<int> moved;                         // input points that have moved
  std::vector<std::array<int, 4>> tets;           // dot(cross(b-a,c-a),d-a) > 0
  std::vector<std::array<int, 2>> missing_edges;  // when !ok: input edges that could not be recovered
  std::vector<int> blocking_tris;                 // when !ok: input triangles that are in their way: the surface intersects itself there
  std::vector<int> missing_tris;                  // when !ok: input triangles that could not be recovered; sheets follow tris
};

// Never throws on bad geometry: open, inconsistently oriented or self-intersecting surfaces give ok=false.
// Input points that no triangle uses are kept in Output::points but are not meshed.
// verbose: 0 silent, 1 timing and counts of each phase on stderr.
Output tetrahedralize(const Input&, int verbose = 0);

// Exact sign (-1, 0, 1) of dot(cross(b-a,c-a),d-a).
int orient3d_sign(const double* a, const double* b, const double* c, const double* d);

}  // namespace sc::tet
