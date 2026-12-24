// Edges in the form that other programs know: lines, circles, ellipses and splines, for the writers of STEP and IGES.
#pragma once
#include "topo.hpp"
namespace sc {
struct OutCurve { Curve<double> c; double err = 0; bool fitted = false; };      // the edge runs from c.t0 to c.t1 (c.t1 < c.t0: against the curve); err: largest distance found between the curve and the edge
OutCurve edge_curve(Model &m, int e);                        // exact if the edge is a conic, a line or a curve along a spline surface; else fitted
OutCurve edge_in_chart(Model &m, int e, int f, const OutCurve &space);      // the same edge in the chart of a face (z = 0), over [0, 1] along the edge; tips of cones: angle about the axis and distance from the tip
void remove_knots(int p, std::vector<double> &K, std::vector<double> &H, int m, double tol = 1e-12);      // repeated knots that the shape does not need; H: rows of m homogeneous coordinates
}  // namespace sc
