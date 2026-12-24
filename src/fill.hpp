// Surfaces through boundary curves.
#pragma once
#include "build.hpp"
namespace sc {
struct FillReport { double position = 0, angle = 0, curvature = 0, inner_angle = 0, inner_curvature = 0, points = 0; };      // largest errors at the boundary, between the faces, at the inner points
Body mk_fill(Model &m, const std::vector<int> &edges, const std::vector<int> &support, int continuity, const std::vector<E3> &points, FillReport &r);
}  // namespace sc
