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
}  // namespace sc
