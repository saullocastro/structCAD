// Patch over a hole with any number of corners, tangent to its neighbours.
#pragma once
#include "fill.hpp"
namespace sc {
struct HoleSide { int curve, surf; bool rev; int half[2]; };      // curve over 0 .. 1, neighbouring surface; the hole is run along the curve or against it; its two edges, divided at 0.5, in the direction of the run
Body mk_hole(Model &m, const std::vector<HoleSide> &sides, FillReport &r);
}  // namespace sc
