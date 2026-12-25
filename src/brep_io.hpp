// Plain curves, surfaces and faces between the readers of files, Python and the import, and numbers as files write them.
#pragma once
#include <pybind11/pybind11.h>
#include <string_view>
#include "import.hpp"
namespace sc {
Curve<double> curve_of(const pybind11::handle &d);           // from the dicts of step_in.py; invalid_argument if the numbers of knots and points do not fit
Surf<double> surf_of(const pybind11::handle &d);
pybind11::dict dict_of(const Curve<double> &c); pybind11::dict dict_of(const Surf<double> &s);
void same_side(BRep &b);                                     // turns faces of sheets so that neighbours have their normals on the same side
double import_tolerance(const BRep &b, double tol);          // tol, but at least 1e-7 and at most 1e-5 of the size
// A file with something that the readers in C++ do not know, or that is damaged: the readers in Python take it from the start and say what is wrong.
struct Unusual {};
bool parse_real(const char *b, const char *e, double &x);    // [+-]digits[.digits][E or D exponent], nothing else; the nearest number
// Spline with full multiplicity of the ends and knots on 0 .. 1; false if it is not clamped. Weights that are equal are dropped.
bool unit_knots(int p, size_t n, std::vector<double> &K);
template <class S> void set_net(S &s, const std::vector<std::array<double, 4>> &H) { double lo = 1e300, hi = -1e300; for (auto &h : H) lo = std::min(lo, h[3]), hi = std::max(hi, h[3]); const bool same = hi - lo < 1e-14 * std::fabs(H[0][3]); s.cp.reserve(H.size()); for (auto &h : H) { s.cp.emplace_back(h[0] / h[3], h[1] / h[3], h[2] / h[3]); if (!same) s.w.push_back(h[3]); } }
template <class S> S simple(ST t, const V3 &o, const V3 &x, const V3 &y, const V3 &z, double a, double b) { S s; s.type = t; s.o = o; s.ex = x; s.ey = y; s.ez = z; s.a = a; s.b = b; if (t != ST::Plane) s.u1 = 2 * PI; return s; }
}  // namespace sc
