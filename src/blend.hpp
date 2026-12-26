// Cross-sections of edges that have exact blends: shared by the blends made in place (local.cpp) and by those made with Booleans (blend.cpp).
#pragma once
#include "build.hpp"
namespace sc {
struct Sec { int e = -1; bool convex = true, line = true; E3 P, d1, d2, t; int f1 = -1, f2 = -1, v0 = -1, v1 = -1; Expr s; E3 C; };      // section at the start vertex: directions from the edge into the faces; s: distance of the contact points of a fillet, C: its centre
struct Turn { E3 o, ax; double an = 0; };                    // axis of a circular edge, and its angle from v0 to v1 (positive)
using Uses = std::vector<std::pair<FaceUse, bool>>;          // faces at an edge, with the direction of the edge in their outlines
Sec section_of(Model &m, int e, const Uses &w);              // throws if the edge has no exact blend
void round_of(Sec &q, const Expr &r);                        // s and C for a fillet
Turn turn_of(Model &m, const Sec &q);                        // throws if the faces have no common axis
int plane_through(Model &m, const E3 &o, const E3 &a, const E3 &b);
int minor_arc(Model &m, const E3 &C, const E3 &a, const E3 &b, const Expr &r, int va, int vb);      // from C + a to C + b, |a| = |b| = r
// Chamfer: distance d on the faces `on` (on both if it is empty), other on the other face, or the angle at the first contact point.
struct ChamferSize { Expr d, other; bool angle; const std::vector<int> *on; };
std::array<Expr, 2> chamfer_reach(const Sec &q, const ChamferSize &c);      // distances of the contact lines from a straight edge, on f1 and f2
Body chamfer_tools(Model &m, const Body &b, const std::vector<int> &edges, const ChamferSize &c);      // each chamfer cut on its own, so that other edges at its ends can stay sharp, and contacts are those of the Booleans
// The edges are replaced by their blends and the neighbouring faces end at the contact curves; everything else stays as it is. rest: edges
// for which this is not possible; face: new numbers of the faces that changed.
struct InPlace { Body b; std::vector<int> rest; std::map<int, int> face; };
std::vector<Degenerate> touching(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<Expr> *r, const std::vector<ChamferSize> *c, std::vector<V3> *places = nullptr);      // a size for each set of edges; places: only where they are
InPlace blend_in_place(Model &m, const Body &b, const std::vector<int> &edges, const Expr *r, const ChamferSize *c);
}  // namespace sc
