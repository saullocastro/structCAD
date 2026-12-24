// structCAD core: automatic differentiation, vectors, parametric expressions. BSD-3-Clause.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace sc {
constexpr double PI = 3.14159265358979323846;

// ---------------------------------------------------------------- Jet: value + N first derivatives, nestable
template <class T, int N> struct Jet {
  T v; std::array<T, N> d;
  Jet() : v(0.0) { d.fill(T(0.0)); }
  Jet(double a) : v(a) { d.fill(T(0.0)); }
  template <class S, class = std::enable_if_t<std::is_convertible<S, T>::value && !std::is_arithmetic<S>::value && !std::is_same<S, Jet>::value>>
  Jet(const S &a) : v(a) { d.fill(T(0.0)); }
  Jet(const T &a, int k) : v(a) { d.fill(T(0.0)); d[k] = T(1.0); }
  template <class F> Jet chain(const T &f, const F &df) const { Jet r; r.v = f; for (int i = 0; i < N; i++) r.d[i] = df * d[i]; return r; }
  friend Jet operator+(const Jet &a, const Jet &b) { Jet r; r.v = a.v + b.v; for (int i = 0; i < N; i++) r.d[i] = a.d[i] + b.d[i]; return r; }
  friend Jet operator-(const Jet &a, const Jet &b) { Jet r; r.v = a.v - b.v; for (int i = 0; i < N; i++) r.d[i] = a.d[i] - b.d[i]; return r; }
  friend Jet operator*(const Jet &a, const Jet &b) { Jet r; r.v = a.v * b.v; for (int i = 0; i < N; i++) r.d[i] = a.d[i] * b.v + a.v * b.d[i]; return r; }
  friend Jet operator/(const Jet &a, const Jet &b) {
    Jet r; T q = T(1.0) / b.v; r.v = a.v * q; for (int i = 0; i < N; i++) r.d[i] = (a.d[i] - r.v * b.d[i]) * q; return r; }
  friend Jet operator-(const Jet &a) { Jet r; r.v = -a.v; for (int i = 0; i < N; i++) r.d[i] = -a.d[i]; return r; }
  Jet &operator+=(const Jet &b) { return *this = *this + b; }
  Jet &operator-=(const Jet &b) { return *this = *this - b; }
  Jet &operator*=(const Jet &b) { return *this = *this * b; }
};
inline double val(double a) { return a; }
template <class T, int N> double val(const Jet<T, N> &a) { return val(a.v); }

using std::sqrt; using std::sin; using std::cos; using std::tan; using std::atan2; using std::exp; using std::log; using std::pow;
using std::asin; using std::acos;
template <class T, int N> Jet<T, N> sqrt(const Jet<T, N> &a) { T s = sqrt(a.v); return a.chain(s, T(0.5) / s); }
template <class T, int N> Jet<T, N> sin(const Jet<T, N> &a) { return a.chain(sin(a.v), cos(a.v)); }
template <class T, int N> Jet<T, N> cos(const Jet<T, N> &a) { return a.chain(cos(a.v), -sin(a.v)); }
template <class T, int N> Jet<T, N> tan(const Jet<T, N> &a) { T t = tan(a.v); return a.chain(t, T(1.0) + t * t); }
template <class T, int N> Jet<T, N> exp(const Jet<T, N> &a) { T e = exp(a.v); return a.chain(e, e); }
template <class T, int N> Jet<T, N> log(const Jet<T, N> &a) { return a.chain(log(a.v), T(1.0) / a.v); }
template <class T, int N> Jet<T, N> asin(const Jet<T, N> &a) { return a.chain(asin(a.v), T(1.0) / sqrt(T(1.0) - a.v * a.v)); }
template <class T, int N> Jet<T, N> acos(const Jet<T, N> &a) { return a.chain(acos(a.v), T(-1.0) / sqrt(T(1.0) - a.v * a.v)); }
template <class T, int N> Jet<T, N> atan2(const Jet<T, N> &y, const Jet<T, N> &x) {
  Jet<T, N> r; T q = T(1.0) / (x.v * x.v + y.v * y.v); r.v = atan2(y.v, x.v);
  for (int i = 0; i < N; i++) r.d[i] = (x.v * y.d[i] - y.v * x.d[i]) * q;
  return r; }
template <class T, int N> Jet<T, N> pow(const Jet<T, N> &a, const Jet<T, N> &b) {
  bool cst = true; for (int i = 0; i < N; i++) if (val(b.d[i]) != 0) cst = false;
  T f = pow(a.v, b.v); T fa = b.v * pow(a.v, b.v - T(1.0)); Jet<T, N> r; r.v = f;
  for (int i = 0; i < N; i++) { r.d[i] = fa * a.d[i]; if (!cst) r.d[i] = r.d[i] + f * log(a.v) * b.d[i]; }
  return r; }

constexpr int NP = 8;                 // parameters per forward pass
using D8 = Jet<double, NP>;

// ---------------------------------------------------------------- Vec3
template <class T> struct Vec3 {
  T x, y, z;
  Vec3() : x(0.0), y(0.0), z(0.0) {}
  Vec3(const T &a, const T &b, const T &c) : x(a), y(b), z(c) {}
  template <class S, class = std::enable_if_t<!std::is_same<S, T>::value>> Vec3(const Vec3<S> &o) : x(o.x), y(o.y), z(o.z) {}
  T &operator[](int i) { return i == 0 ? x : i == 1 ? y : z; }
  const T &operator[](int i) const { return i == 0 ? x : i == 1 ? y : z; }
  friend Vec3 operator+(const Vec3 &a, const Vec3 &b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
  friend Vec3 operator-(const Vec3 &a, const Vec3 &b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
  friend Vec3 operator-(const Vec3 &a) { return {-a.x, -a.y, -a.z}; }
  friend Vec3 operator*(const Vec3 &a, const T &s) { return {a.x * s, a.y * s, a.z * s}; }
  friend Vec3 operator*(const T &s, const Vec3 &a) { return {a.x * s, a.y * s, a.z * s}; }
  friend Vec3 operator/(const Vec3 &a, const T &s) { return {a.x / s, a.y / s, a.z / s}; }
  Vec3 &operator+=(const Vec3 &b) { return *this = *this + b; }
};
template <class T> T dot(const Vec3<T> &a, const Vec3<T> &b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
template <class T> Vec3<T> cross(const Vec3<T> &a, const Vec3<T> &b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
template <class T> T norm(const Vec3<T> &a) { return sqrt(dot(a, a)); }
template <class T> Vec3<T> unit(const Vec3<T> &a) { return a * (T(1.0) / norm(a)); }
using V3 = Vec3<double>;
template <class T> V3 val(const Vec3<T> &a) { return {val(a.x), val(a.y), val(a.z)}; }
struct V2 { double u = 0, v = 0; };
inline V2 operator+(V2 a, V2 b) { return {a.u + b.u, a.v + b.v}; }
inline V2 operator-(V2 a, V2 b) { return {a.u - b.u, a.v - b.v}; }
inline V2 operator*(V2 a, double s) { return {a.u * s, a.v * s}; }
inline double cross2(V2 a, V2 b) { return a.u * b.v - a.v * b.u; }
inline double dot2(V2 a, V2 b) { return a.u * b.u + a.v * b.v; }
inline double len2(V2 a) { return std::sqrt(dot2(a, a)); }

struct BBox {
  V3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
  void add(const V3 &p) { for (int i = 0; i < 3; i++) { lo[i] = std::min(lo[i], p[i]); hi[i] = std::max(hi[i], p[i]); } }
  bool empty() const { return lo.x > hi.x; }
  void add(const BBox &b) { if (b.empty()) return; add(b.lo); add(b.hi); }
  void grow(double e) { for (int i = 0; i < 3; i++) { lo[i] -= e; hi[i] += e; } }
  bool hits(const BBox &b) const { for (int i = 0; i < 3; i++) if (lo[i] > b.hi[i] || hi[i] < b.lo[i]) return false; return true; }
  bool has(const V3 &p) const { for (int i = 0; i < 3; i++) if (p[i] < lo[i] || p[i] > hi[i]) return false; return true; }
  double diag() const { return lo.x > hi.x ? 0 : norm(hi - lo); }
};

// ---------------------------------------------------------------- Expr: scalar expression of the design parameters
enum class Op : unsigned char { Param, Const, Add, Sub, Mul, Div, Neg, Sqrt, Sin, Cos, Tan, Asin, Acos, Atan2, Exp, Log, Pow, VCoord, ECoord };  // VCoord: coordinate b of vertex a; ECoord: coordinate b of edge a at fraction c
struct Graph {
  struct Node { Op op; int a, b; double c; };
  std::vector<Node> n;
  std::vector<double> x;               // values at the current parameters
  std::vector<int> params;             // node of each parameter
  std::vector<std::string> names;
  template <class T> static T apply(Op op, const T &a, const T &b) {
    switch (op) {
      case Op::Add: return a + b; case Op::Sub: return a - b; case Op::Mul: return a * b; case Op::Div: return a / b;
      case Op::Neg: return -a; case Op::Sqrt: return sqrt(a); case Op::Sin: return sin(a); case Op::Cos: return cos(a);
      case Op::Tan: return tan(a); case Op::Asin: return asin(a); case Op::Acos: return acos(a); case Op::Atan2: return atan2(a, b);
      case Op::Exp: return exp(a); case Op::Log: return log(a); case Op::Pow: return pow(a, b);
      default: throw std::logic_error("expr"); } }
  int add(Op op, int a, int b, double c) {
    n.push_back({op, a, b, c});
    double z = 0;
    x.push_back(op == Op::Param || op == Op::Const ? c : apply<double>(op, x[a], b >= 0 ? x[b] : z));
    return (int)n.size() - 1; }
  // evaluate every node with scalar type T; pv = value of each parameter
  template <class T> std::vector<T> eval(const std::vector<T> &pv) const {
    std::vector<T> r; r.reserve(n.size()); T z(0.0); size_t k = 0;
    for (auto &q : n) {
      if (q.op == Op::Param) r.push_back(pv[k++]);
      else if (q.op == Op::Const) r.push_back(T(q.c));
      else r.push_back(apply<T>(q.op, r[q.a], q.b >= 0 ? r[q.b] : z)); }
    return r; }
};
struct Expr {
  Graph *g = nullptr; int i = -1; double c = 0;
  Expr() {}
  Expr(double a) : c(a) {}
  Expr(Graph *g_, int i_) : g(g_), i(i_), c(g_->x[i_]) {}
  bool isconst() const { return !g; }
  int node(Graph *G) const { return g ? i : G->add(Op::Const, -1, -1, c); }
};
inline double val(const Expr &e) { return e.c; }
inline Expr mk(Op op, const Expr &a, const Expr &b) {
  Graph *G = a.g ? a.g : b.g;
  if (!G) return Expr(Graph::apply<double>(op, a.c, b.c));
  if (a.g && b.g && a.g != b.g) throw std::invalid_argument("expressions of different models cannot be combined");
  int ia = a.node(G), ib = b.node(G); return Expr(G, G->add(op, ia, ib, 0)); }
inline Expr mk(Op op, const Expr &a) { if (!a.g) return Expr(Graph::apply<double>(op, a.c, 0)); return Expr(a.g, a.g->add(op, a.i, -1, 0)); }
inline bool is(const Expr &a, double v) { return !a.g && a.c == v; }
inline Expr operator+(const Expr &a, const Expr &b) { return is(a, 0) ? b : is(b, 0) ? a : mk(Op::Add, a, b); }
inline Expr operator-(const Expr &a) { return mk(Op::Neg, a); }
inline Expr operator-(const Expr &a, const Expr &b) { return is(b, 0) ? a : is(a, 0) ? -b : mk(Op::Sub, a, b); }
inline Expr operator*(const Expr &a, const Expr &b) { return is(a, 0) || is(b, 0) ? Expr(0.0) : is(a, 1) ? b : is(b, 1) ? a : mk(Op::Mul, a, b); }
inline Expr operator/(const Expr &a, const Expr &b) { return is(a, 0) ? Expr(0.0) : is(b, 1) ? a : mk(Op::Div, a, b); }
inline Expr &operator+=(Expr &a, const Expr &b) { return a = a + b; }
inline Expr sqrt(const Expr &a) { return mk(Op::Sqrt, a); }
inline Expr sin(const Expr &a) { return mk(Op::Sin, a); }
inline Expr cos(const Expr &a) { return mk(Op::Cos, a); }
inline Expr tan(const Expr &a) { return mk(Op::Tan, a); }
inline Expr asin(const Expr &a) { return mk(Op::Asin, a); }
inline Expr acos(const Expr &a) { return mk(Op::Acos, a); }
inline Expr exp(const Expr &a) { return mk(Op::Exp, a); }
inline Expr log(const Expr &a) { return mk(Op::Log, a); }
inline Expr atan2(const Expr &a, const Expr &b) { return mk(Op::Atan2, a, b); }
inline Expr pow(const Expr &a, const Expr &b) { return mk(Op::Pow, a, b); }
using E3 = Vec3<Expr>;
template <class T> struct ExprEval {                       // Expr -> T
  const std::vector<T> *x;
  T operator()(const Expr &e) const { return e.g ? (*x)[e.i] : T(e.c); }
  Vec3<T> operator()(const E3 &e) const { return {(*this)(e.x), (*this)(e.y), (*this)(e.z)}; }
};
}  // namespace sc
