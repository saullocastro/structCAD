// Numbers and names in the text of STEP and IGES files.
#pragma once
#include <charconv>
#include <cmath>
#include <cstring>
#include <string>
#include "topo.hpp"
namespace sc {
// The shortest digits that give the same number, laid out as repr() of Python does, with the letter that the format wants before the exponent. plain: exponent without zeros in front.
inline void number(std::string &s, double x, char letter, bool plain) {
  if (const int k = std::fabs(x) < 1e6 ? (int)x : 0; k == x && (k || !std::signbit(x))) { char t[12]; s.append(t, std::to_chars(t, t + 12, k).ptr); s += ".0"; return; }
  if (!std::isfinite(x)) { s += std::isnan(x) ? "nan" : x > 0 ? "inf" : "-inf"; return; }
  char t[40], d[24]; const char *end = std::to_chars(t, t + 40, x, std::chars_format::scientific).ptr, *p = t; if (*p == '-') s += '-', p++;
  int n = 0; for (; *p != 'e'; p++) if (*p != '.') d[n++] = *p; const char *e = p + 1; int k = 0; std::from_chars(*e == '+' ? e + 1 : e, end, k);
  if (k < -4 || k > 15) { s += d[0]; s += '.'; s.append(d + 1, n - 1); s += letter; if (plain) s += std::to_string(k); else s.append(e, end); return; }
  if (k < 0) { s += "0."; s.append(-k - 1, '0'); s.append(d, n); return; }
  if (n <= k + 1) { s.append(d, n); s.append(k + 1 - n, '0'); s += ".0"; } else { s.append(d, k + 1); s += '.'; s.append(d + k + 1, n - k - 1); } }
inline void whole(std::string &s, long long k) { char t[24]; s.append(t, std::to_chars(t, t + 24, k).ptr); }
inline bool dressing(const std::string &t) { return !t.compare(0, 6, "color=") || !t.compare(0, 6, "layer=") || !t.compare(0, 4, "pmi="); }      // tags that are colours, layers and marks of annotations, not names

// What the writers tell about the edges of a file.
struct EdgeReport {
  int lines = 0, circles = 0, ellipses = 0, splines = 0, fitted = 0, edge = -1; double err = 0; std::vector<std::tuple<int, double, double>> far;      // far: edges whose curve misses them by more than 1e-7 of their length, with distance and length
  void add(int e, const struct OutCurve &c, double len); };
Surf<double> surface_out(Model &m, int f);                   // surface of a face for a file: offsets of splines as splines
struct Net { int pu, pv, nu, nv; std::vector<double> ku, kv, H; bool rational; const double *at(int i, int j) const { return &H[4 * (i * nv + j)]; } };
Net plain_net(const Surf<double> &s);                        // homogeneous net without the knots that the shape does not need
struct Spot { V3 x, n; }; Spot inner_point(Model &m, int f);      // a point inside a face and the normal of its chart there
}  // namespace sc
