// Python numbers, expressions and sequences of them as arguments.
#pragma once
#include <pybind11/pybind11.h>
#include "core.hpp"
namespace sc {
namespace py = pybind11;
inline Expr ex(const py::handle &h) {
  const Expr e = py::isinstance<Expr>(h) ? h.cast<Expr>() : Expr(h.cast<double>());
  if (!std::isfinite(e.c)) throw std::invalid_argument(e.isconst() ? "a number of the shape is not finite (nan or inf)" : "an expression of the shape has no finite value at the current parameters (e.g. the square root of a negative number)");
  return e; }
inline E3 e3(const py::handle &h) { auto s = py::reinterpret_borrow<py::sequence>(h); if (s.size() != 3) throw std::invalid_argument("expected 3 coordinates"); return {ex(s[0]), ex(s[1]), ex(s[2])}; }
inline std::vector<E3> e3s(const py::sequence &s) { std::vector<E3> r; for (auto h : s) r.push_back(e3(h)); return r; }
inline std::vector<Expr> exs(const py::sequence &s) { std::vector<Expr> r; for (auto h : s) r.push_back(ex(h)); return r; }
}  // namespace sc
