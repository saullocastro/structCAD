// Hidden lines: exact visible and hidden parts of the edges and outlines of shapes in a parallel or central projection.
#pragma once
#include <pybind11/pybind11.h>
#include "topo.hpp"
namespace sc {
void bind_hlr(pybind11::module_ &m);
}  // namespace sc
