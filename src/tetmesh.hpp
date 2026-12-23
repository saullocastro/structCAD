// Tetrahedral mesher for closed triangulated surfaces. Self-contained C++17, no dependencies.
//
// Guarantee: when Output::ok is true, every input triangle is a face of exactly one tet, no node was added on the
// surface, input points are unmoved, and all tets are positively oriented (checked with exact arithmetic).
#pragma once
#include <array>
#include <string>
#include <vector>

namespace sc::tet {

struct Input {
  std::vector<std::array<double, 3>> points;  // surface nodes
  std::vector<std::array<int, 3>> tris;       // closed surface(s), normals pointing out of the material
  std::vector<double> size;                   // target edge length at each node (empty or <=0: mean incident edge)
  double max_size = 1e300;
};

struct Output {
  bool ok = false;
  std::string message;
  std::vector<std::array<double, 3>> points;      // input points (same order, unmoved), then interior points
  std::vector<std::array<int, 4>> tets;           // dot(cross(b-a,c-a),d-a) > 0
  std::vector<std::array<int, 2>> missing_edges;  // when !ok: input edges that could not be recovered
  std::vector<int> missing_tris;                  // when !ok: input triangles that could not be recovered
};

// Never throws on bad geometry: open, inconsistently oriented or self-intersecting surfaces give ok=false.
// Input points that no triangle uses are kept in Output::points but are not meshed.
// verbose: 0 silent, 1 timing and counts of each phase on stderr.
Output tetrahedralize(const Input&, int verbose = 0);

// Exact sign (-1, 0, 1) of dot(cross(b-a,c-a),d-a).
int orient3d_sign(const double* a, const double* b, const double* c, const double* d);

}  // namespace sc::tet
