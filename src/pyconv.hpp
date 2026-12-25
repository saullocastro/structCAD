// Python numbers, expressions and sequences of them as arguments.
#pragma once
#include <pybind11/pybind11.h>
#include "core.hpp"
namespace sc {
namespace py = pybind11;
inline Expr ex(const py::handle &h) {
  if (PyFloat_CheckExact(h.ptr())) if (const double x = PyFloat_AS_DOUBLE(h.ptr()); std::isfinite(x)) return Expr(x);
  Expr e;
  if (py::isinstance<Expr>(h)) e = h.cast<Expr>();
  else { try { e = Expr(h.cast<double>()); } catch (const py::cast_error &) { throw py::type_error("a number or an expression is needed, not " + std::string(py::str(py::type::handle_of(h).attr("__name__")))); } }
  if (!std::isfinite(e.c)) throw std::invalid_argument(e.isconst() ? "a number of the shape is not finite (nan or inf)" : "an expression of the shape has no finite value at the current parameters (e.g. the square root of a negative number)");
  return e; }
// A result that keeps its model alive. py::keep_alive<0, 1> is not used: in pybind11 3.1.0 it crashes when an argument has the wrong type.
template <class T> py::object held(T &&r, const py::handle &owner) { py::object o = py::cast(std::forward<T>(r), py::return_value_policy::move); py::detail::keep_alive_impl(o, owner); return o; }
inline E3 e3(const py::handle &h) { if (!py::isinstance<py::sequence>(h)) throw py::type_error("a point or a vector is needed: three numbers or expressions"); auto s = py::reinterpret_borrow<py::sequence>(h); if (s.size() != 3) throw std::invalid_argument("expected 3 coordinates"); return {ex(s[0]), ex(s[1]), ex(s[2])}; }
inline std::vector<E3> e3s(const py::sequence &s) { std::vector<E3> r; for (auto h : s) r.push_back(e3(h)); return r; }
inline std::vector<Expr> exs(const py::sequence &s) { std::vector<Expr> r; for (auto h : s) r.push_back(ex(h)); return r; }
}  // namespace sc
