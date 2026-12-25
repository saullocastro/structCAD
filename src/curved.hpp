// Improvement of quadratic tetrahedra next to curved surfaces: the surface stays, inner nodes, edges and faces change.
#pragma once
#include <array>
#include <cstdint>
#include <set>
#include <unordered_map>
#include <vector>

#include "core.hpp"

namespace sc::curved {

inline uint64_t edge_key(int a, int b) { return a < b ? uint64_t(uint32_t(a)) << 32 | uint32_t(b) : uint64_t(uint32_t(b)) << 32 | uint32_t(a); }
struct EdgeHash {
  size_t operator()(uint64_t k) const { return size_t((k ^ (k >> 29)) * 0x9E3779B97F4A7C15ull >> 7); }
};
// Edges on faces and edges of the body, with the way from the middle of the chord to the mid-side node.
using Bends = std::unordered_map<uint64_t, V3, EdgeHash>;

// x: nodes; new ones are appended. tets: positive, all elements of the solid. inner[i]: node i may move. sheets: sorted triangles inside the
// solid that must stay. Returns the number of changes.
int improve(std::vector<V3> &x, std::vector<std::array<int, 4>> &tets, std::vector<char> &inner, const Bends &bends, const std::set<std::array<int, 3>> &sheets, int verbose);

}  // namespace sc::curved
