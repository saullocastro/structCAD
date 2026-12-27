// Blends next to holes, pockets, slots, bosses and ribs that were made before them.
#pragma once
#include <functional>
#include "build.hpp"
namespace sc {
using Numbers = std::map<int, int>;                          // new numbers of edges or faces; what is not in it keeps its own
inline std::vector<int> renumbered(const std::vector<int> &e, const Numbers &to) { std::set<int> r; for (int x : e) { const auto it = to.find(x); r.insert(it == to.end() ? x : it->second); } return {r.begin(), r.end()}; }
// doubtful: a result that is right unless a feature is next to the edges
// run(b, {}, {}); if that fails, run() on the body without the features next to the edges, which are cut or added again afterwards. size: of the blends
Body over_features(Model &m, const Body &b, const std::vector<int> &edges, double size, const std::function<Body(const Body &, const Numbers &edge, const Numbers &face)> &run, const Body *doubtful = nullptr);
bool interrupted(Model &m, const Body &b, const std::vector<int> &edges);      // is an edge of the selection divided into pieces that lie apart, or an arc whose two ends are on one wall?
Body clear_of_edges(Model &m, const Body &b, const std::vector<int> &edges, Body R);      // R, made from b by blends of these edges; throws if a curved edge next to them was changed
bool shares_faces(const Body &b);                            // do two of its solids have a face in common?
// Edges next to such faces: blend(union of the solids that hang together, number there of each edge that is asked for), and the result divided among the solids
Body over_shared(Model &m, const Body &b, const std::vector<int> &edges, const std::function<Body(const Body &, const Numbers &edge)> &blend);
int again(Model &m, const std::set<int> &old, const std::vector<int> &now, int e, double tol);      // an edge of a body in one that was made from it, whose edges are `now`; -1: gone
// a distance for each set of edges; rest: the last set only gets what the others leave. Refused where different distances meet at a corner and the order would count
Body mk_chamfers(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<Expr> &d, bool rest);
// Blends (blend) of edges that run through corners rounded with a smaller radius, which are made again afterwards (roll, radius r + g x of the centre; even: constant). False if this is not the case or fails
using RollCorner = std::function<Body(const Body &, const std::vector<int> &, const Expr &r, const E3 &g, bool even)>;
bool small_corners(Model &m, const Body &b, const std::vector<int> &edges, bool all, double r, const std::function<Body(const Body &, const std::vector<int> &)> &blend, const RollCorner &roll, Body &out);
}  // namespace sc
