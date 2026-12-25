// Patch over a hole with any number of corners, tangent to its neighbours.
#pragma once
#include "fill.hpp"
namespace sc {
constexpr int HOLE_DEG = 12;                               // of the faces of a patch and of the borders made for it: one piece is enough for half a border
struct HoleSide { int curve, surf; bool rev; int half[2]; };      // polynomial spline over 0 .. 1, neighbouring surface; the hole is run along the curve or against it; its two edges, divided at 0.5, in the direction of the run
Body mk_hole(Model &m, const std::vector<HoleSide> &sides, FillReport &r);
}  // namespace sc
