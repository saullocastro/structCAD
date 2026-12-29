// Operations on planar wires.
#pragma once
#include "build.hpp"
namespace sc {
Body mk_offset_wire(Model &m, const Body &w, const Expr &d, int joint, const E3 *normal, int &loops, bool whole, double &error);      // joint 0 round, 1 sharp, 2 natural; whole: one edge where a moved edge is smooth; error: largest distance of an interpolated curve from the exact one
Body mk_corners(Model &m, const Body &w, const std::vector<int> &verts, const Expr &a, const Expr &b, bool chamfer);      // fillets (radius a) or chamfers (lengths a, b)
Body mk_trim(Model &m, const Body &w, const Expr *a, const Expr *b, const Body *wa, const Body *wb);      // lengths to take off at the start and the end, or curves to stop at
Body mk_part(Model &m, const Body &w, const Expr &a, const Expr &b);      // from one length to another, along any wire
Body mk_extend(Model &m, const Body &w, const Expr *a, const Expr *b, const Body *wa, const Body *wb, bool natural);
E3 wire_normal(Model &m, const Body &w, const E3 *normal, double &area);      // unit normal of the plane of a wire, as for mk_offset_wire; area: inside a closed wire, positive if it runs counterclockwise about the normal
}  // namespace sc
