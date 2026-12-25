// The nearest point on several surfaces and curves.
#pragma once
#include <set>
#include "topo.hpp"
namespace sc {
// rank: 3 for a corner, 2 for a point of an edge, 1 on one surface
inline V3 settle(const Model &m, V3 x, const std::set<int> &sf, const std::vector<int> &cv, double size, int &rank) {
  for (int it = 0; it < 40; it++) { double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, B[3][3]; V3 g; auto add = [&](const V3 &d, double r) { for (int i = 0; i < 3; i++) { g[i] += d[i] * r; for (int j = 0; j < 3; j++) A[i][j] += d[i] * d[j]; } };
    for (int s : sf) { const auto &S = m.ev().surf(s); const V2 c = project(S, x); const V3 k = S.normal(c.u, c.v); if (dot(k, k) > 0.5) add(k, dot(k, x - S.eval<double>(c.u, c.v))); } for (int c : cv) { const auto &C = m.ev().curve(c); const double t = project(C, x); const V3 d = unit(C.d1(t)), a = unit(std::fabs(d.x) < 0.6 ? cross(d, V3(1, 0, 0)) : cross(d, V3(0, 1, 0))), b = cross(d, a), r = x - C.eval<double>(t); add(a, dot(a, r)); add(b, dot(b, r)); }
    pinv_solve(A, B, 1e-3); double tr = 0; for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) tr += A[i][j] * B[j][i]; rank = (int)std::lround(tr); V3 h; for (int i = 0; i < 3; i++) h[i] = B[i][0] * g.x + B[i][1] * g.y + B[i][2] * g.z; x = x - h; if (norm(h) < 1e-15 * size) break; }
  return x; }
}  // namespace sc
