// Fillet at the foot of a round boss whose ball leaves the face around the boss and rolls on over the edges beside it.
#pragma once
#include "build.hpp"
namespace sc {
// edges: the whole foot of one boss. path: places of the centre of the ball, all around. A body without solids if this is no such case; throws std::invalid_argument with the reason
Body mk_roll(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r, std::vector<V3> &path);
}  // namespace sc
