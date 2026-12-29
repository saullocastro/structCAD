// Places at given lengths along a wire (stations.cpp).
#pragma once
#include <unordered_map>
#include "arclen.hpp"
#include "pyconv.hpp"
namespace sc {
// Expressions that a rebuild does not copy but asks for anew, in groups: the number of the group of a node, and the nodes of a group (-1: a number, in a model without parameters)
struct Anchors { std::unordered_map<int, int> of; std::vector<std::vector<int>> nodes; };
void bind_stations(py::module_ &m);
}  // namespace sc
