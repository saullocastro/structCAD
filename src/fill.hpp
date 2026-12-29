// Surfaces through boundary curves.
#pragma once
#include <array>
#include "build.hpp"
namespace sc {
struct FillReport { double position = 0, angle = 0, curvature = 0, inner_angle = 0, inner_curvature = 0, points = 0; };      // largest errors at the boundary, between the faces, at the inner points
Body mk_fill(Model &m, const std::vector<int> &edges, const std::vector<int> &support, int continuity, const std::vector<E3> &points, FillReport &r);
struct NetReport { double position = 0, gap = 0; };         // error of the interpolation along the curves, largest distance between crossing curves
Body mk_coons(Model &m, const std::vector<int> &edges, NetReport &r);                                      // 3 or 4 edges around the patch
Body mk_divide(Model &m, const Body &b, const std::vector<std::array<int, 3>> &at);                      // solids divided by such patches between two of their edges
Body mk_gordon(Model &m, const std::vector<int> &us, const std::vector<int> &vs, NetReport &r);
}  // namespace sc
