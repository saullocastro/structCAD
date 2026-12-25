#pragma once
#include <pybind11/pybind11.h>
#include "build.hpp"
namespace sc { void bind_io(pybind11::module_ &m); void bind_step(pybind11::module_ &m); void bind_brep(pybind11::module_ &m); void bind_iges(pybind11::module_ &m); void bind_step_write(pybind11::module_ &m); void bind_iges_write(pybind11::module_ &m); }
