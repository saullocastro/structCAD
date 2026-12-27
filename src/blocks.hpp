#pragma once
// Two surfaces in blocks of their charts: a proof that they are apart, or the blocks for which there is none.
#include <functional>
#include "geom.hpp"
namespace sc {
struct Rect { V2 lo, hi; bool meets(const Rect &r) const { return lo.u <= r.hi.u && r.lo.u <= hi.u && lo.v <= r.hi.v && r.lo.v <= hi.v; } };
typedef std::vector<std::pair<Rect, Rect>> BlockPairs;
// What is known of the faces: a block that lies outside of an outline, asked if there is no quick proof, and points that both have in common, about which nothing is asked within `small`
struct FacePair { std::function<bool(const Rect &)> out[2]; std::vector<V3> common; double small = 0; bool aside = false; };      // aside, an answer: blocks are open elsewhere than at the common points
// open: pairs of blocks that no plane keeps farther apart than the gap; empty: the surfaces are apart there. false: not a plane, a cone, a cylinder or a spline with positive weights.
bool blocks_apart(const Surf<double> &A, const Rect &a, const Surf<double> &B, const Rect &b, double gap, BlockPairs &open, FacePair *faces = nullptr, int most = 40000);
}  // namespace sc
