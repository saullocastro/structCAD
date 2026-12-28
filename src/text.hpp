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
  char t[40], r[64], *o = r; const char *const end = std::to_chars(t, t + 40, x, std::chars_format::scientific).ptr, *p = t; if (*p == '-') *o++ = *p++;
  const char first = *p++; if (*p == '.') p++; const char *e = p; while (*e != 'e') e++; const int n = int(e - p); int k = 0; std::from_chars(e[1] == '+' ? e + 2 : e + 1, end, k);      // n digits behind the first one
  const auto put = [&](const char *a, int m) { std::memcpy(o, a, m); o += m; }; const auto zeros = [&](int m) { std::memset(o, '0', m); o += m; };
  if (k < -4 || k > 15) { *o++ = first; *o++ = '.'; put(p, n); *o++ = letter; if (plain) o = std::to_chars(o, r + 64, k).ptr; else put(e + 1, int(end - e) - 1); }
  else if (k < 0) { *o++ = '0'; *o++ = '.'; zeros(-k - 1); *o++ = first; put(p, n); }
  else if (n <= k) { *o++ = first; put(p, n); zeros(k - n); *o++ = '.'; *o++ = '0'; } else { *o++ = first; put(p, k); *o++ = '.'; put(p + k, n - k); }
  s.append(r, o - r); }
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
