// Boundary representation read from a file, in plain numbers.
#pragma once
#include "build.hpp"
namespace sc {
struct EdgeIn { int curve, v0, v1; bool same; };             // same: from v0 to v1 along the curve
struct BRep {
  struct FaceB { int surf; bool sense; std::vector<std::vector<std::pair<int, bool>>> loops; std::vector<std::string> tags; };      // sense: the loops keep the face on the left as seen against the chart normal
  struct Group { bool solid; std::vector<int> faces; };
  std::vector<Curve<double>> curves; std::vector<Surf<double>> surfs; std::vector<V3> verts; std::vector<EdgeIn> edges; std::vector<FaceB> faces; std::vector<Group> groups; };
Body mk_import(Model &m, const BRep &b, double tol, std::vector<std::string> &notes);
}  // namespace sc
