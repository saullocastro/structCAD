// structCAD core: automatic differentiation, vectors, parametric expressions. BSD-3-Clause.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <new>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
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
using std::asin; using std::acos; using std::atan; using std::sinh; using std::cosh; using std::tanh; using std::asinh; using std::acosh; using std::atanh; using std::fabs;
template <class T, int N> Jet<T, N> sqrt(const Jet<T, N> &a) { T s = sqrt(a.v); return a.chain(s, T(0.5) / s); }
template <class T, int N> Jet<T, N> sin(const Jet<T, N> &a) { return a.chain(sin(a.v), cos(a.v)); }
template <class T, int N> Jet<T, N> cos(const Jet<T, N> &a) { return a.chain(cos(a.v), -sin(a.v)); }
template <class T, int N> Jet<T, N> tan(const Jet<T, N> &a) { T t = tan(a.v); return a.chain(t, T(1.0) + t * t); }
template <class T, int N> Jet<T, N> exp(const Jet<T, N> &a) { T e = exp(a.v); return a.chain(e, e); }
template <class T, int N> Jet<T, N> log(const Jet<T, N> &a) { return a.chain(log(a.v), T(1.0) / a.v); }
template <class T, int N> Jet<T, N> asin(const Jet<T, N> &a) { return a.chain(asin(a.v), T(1.0) / sqrt(T(1.0) - a.v * a.v)); }
template <class T, int N> Jet<T, N> acos(const Jet<T, N> &a) { return a.chain(acos(a.v), T(-1.0) / sqrt(T(1.0) - a.v * a.v)); }
template <class T, int N> Jet<T, N> atan(const Jet<T, N> &a) { return a.chain(atan(a.v), T(1.0) / (T(1.0) + a.v * a.v)); }
template <class T, int N> Jet<T, N> sinh(const Jet<T, N> &a) { return a.chain(sinh(a.v), cosh(a.v)); }
template <class T, int N> Jet<T, N> cosh(const Jet<T, N> &a) { return a.chain(cosh(a.v), sinh(a.v)); }
template <class T, int N> Jet<T, N> tanh(const Jet<T, N> &a) { const T q = T(1.0) / cosh(a.v); return a.chain(tanh(a.v), q * q); }
template <class T, int N> Jet<T, N> asinh(const Jet<T, N> &a) { return a.chain(asinh(a.v), T(1.0) / sqrt(a.v * a.v + T(1.0))); }
template <class T, int N> Jet<T, N> acosh(const Jet<T, N> &a) { return a.chain(acosh(a.v), T(1.0) / (sqrt(a.v - T(1.0)) * sqrt(a.v + T(1.0)))); }
template <class T, int N> Jet<T, N> atanh(const Jet<T, N> &a) { return a.chain(atanh(a.v), T(1.0) / ((T(1.0) - a.v) * (T(1.0) + a.v))); }
template <class T, int N> Jet<T, N> fabs(const Jet<T, N> &a) { return val(a.v) < 0 ? -a : a; }
template <class T, int N> Jet<T, N> atan2(const Jet<T, N> &y, const Jet<T, N> &x) {
  Jet<T, N> r; T q = T(1.0) / (x.v * x.v + y.v * y.v); r.v = atan2(y.v, x.v);
  for (int i = 0; i < N; i++) r.d[i] = (x.v * y.d[i] - y.v * x.d[i]) * q;
  return r; }
// r + x w with a number w
inline void add_scaled(double &r, double x, double w) { r += x * w; }
template <class T, int N> void add_scaled(Jet<T, N> &r, const Jet<T, N> &x, double w) { add_scaled(r.v, x.v, w); for (int i = 0; i < N; i++) add_scaled(r.d[i], x.d[i], w); }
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
  bool side(const V3 &o, const V3 &n) const { const double d = dot((lo + hi) * 0.5 - o, n), r = 0.5 * ((hi.x - lo.x) * std::fabs(n.x) + (hi.y - lo.y) * std::fabs(n.y) + (hi.z - lo.z) * std::fabs(n.z)); return std::fabs(d) > r; }      // all of it on one side of a plane
};

// ---------------------------------------------------------------- Expr: scalar expression of the design parameters
enum class Op : unsigned char { Param, Const, Add, Sub, Mul, Div, Neg, Sqrt, Sin, Cos, Tan, Asin, Acos, Atan2, Exp, Log, Pow, VCoord, ECoord, Atan, Sinh, Cosh, Tanh, Asinh, Acosh, Atanh, Abs, Min, Max, Sum };  // VCoord: coordinate b of vertex a; ECoord: coordinate b of edge a at fraction c; Sum: see Graph::sum; an operation of two operands with b = -1 has the number c as the second
// An array of plain values that grows with realloc: a large one is moved by the system without a copy and without fresh memory for the old part
template <class T> struct Pool {
  Pool() {} Pool(const Pool &o) { *this = o; } Pool(Pool &&o) noexcept { swap(o); } ~Pool() { std::free(p); }
  Pool &operator=(const Pool &o) { if (this != &o) { k = 0; append(o.p, o.k); } return *this; } Pool &operator=(Pool &&o) noexcept { swap(o); return *this; }
  void swap(Pool &o) noexcept { std::swap(p, o.p); std::swap(k, o.k); std::swap(room, o.room); }
  size_t size() const { return k; } bool empty() const { return !k; } T *data() { return p; } const T *data() const { return p; } T *begin() { return p; } T *end() { return p + k; } const T *begin() const { return p; } const T *end() const { return p + k; }
  T &operator[](size_t i) { return p[i]; } const T &operator[](size_t i) const { return p[i]; } T &back() { return p[k - 1]; } const T &back() const { return p[k - 1]; }
  void push_back(const T &v) { const T c = v; if (k == room) reserve(k + 1); p[k++] = c; }
  void append(const T *q, size_t n) { if (!n) return; if (k + n > room) reserve(k + n); std::copy(q, q + n, p + k); k += n; }      // q: not within this array
  void resize(size_t n) { if (n > room) reserve(n); for (; k < n; k++) p[k] = T(); k = n; }
  void reserve(size_t n) { if (n <= room) return; n = std::max({n, 2 * room, (size_t)64}); T *q = static_cast<T *>(std::realloc(static_cast<void *>(p), n * sizeof(T))); if (!q) throw std::bad_alloc(); p = q; room = n; }
 private:
  T *p = nullptr; size_t k = 0, room = 0;
};
struct Graph {
  struct Node { Op op; int a, b; double c; };
  Pool<Node> n;
  Pool<int> si;                 // of sums: the number of terms, the place of their weights in sw, the nodes. Sums can share their weights
  Pool<double> sw;
  Pool<double> x;                      // values at the current parameters
  std::vector<int> params;             // node of each parameter
  std::vector<std::string> names;
  template <class T> static T apply(Op op, const T &a, const T &b) {
    switch (op) {
      case Op::Add: return a + b; case Op::Sub: return a - b; case Op::Mul: return a * b; case Op::Div: return a / b;
      case Op::Neg: return -a; case Op::Sqrt: return sqrt(a); case Op::Sin: return sin(a); case Op::Cos: return cos(a);
      case Op::Tan: return tan(a); case Op::Asin: return asin(a); case Op::Acos: return acos(a); case Op::Atan2: return atan2(a, b);
      case Op::Exp: return exp(a); case Op::Log: return log(a); case Op::Pow: return pow(a, b);
      case Op::Atan: return atan(a); case Op::Sinh: return sinh(a); case Op::Cosh: return cosh(a); case Op::Tanh: return tanh(a); case Op::Asinh: return asinh(a);
      case Op::Acosh: return acosh(a); case Op::Atanh: return atanh(a); case Op::Abs: return fabs(a); case Op::Min: return val(b) < val(a) ? b : a; case Op::Max: return val(b) > val(a) ? b : a;
      default: throw std::logic_error("expr"); } }
  // f(node, weight) for every term of a sum
  template <class F> void terms(const Node &q, F &&f) const { const int *s = &si[q.a]; const double *w = &sw[s[1]]; for (int k = 0; k < s[0]; k++) f(s[2 + k], w[k]); }
  template <class T, class X> T total(const Node &q, X &&at) const { T r(0.0); terms(q, [&](int i, double w) { add_scaled(r, at(i), w); }); if (q.c != 0) r = r + T(q.c); return r; }
  int weights(const std::vector<double> &w) { sw.append(w.data(), w.size()); return (int)sw.size() - (int)w.size(); }
  // c + the sum of w[k] times node i[k], k < count, as one node; w: from weights()
  int sum(int count, const int *i, int w, double c) {
    const int a = (int)si.size(); si.push_back(count); si.push_back(w); si.append(i, count); double v = 0; for (int k = 0; k < count; k++) v += x[i[k]] * sw[w + k]; if (c != 0) v += c;
    n.push_back({Op::Sum, a, -1, c}); x.push_back(v); return (int)n.size() - 1; }
  void cut(size_t k) { for (size_t i = k; i < n.size(); i++) if (n[i].op == Op::Sum) { si.resize(n[i].a); break; } n.resize(k); x.resize(k); }      // only the first k nodes remain; weights stay, others may use them
  int add(Op op, int a, int b, double c) {
    double v; switch (op) { case Op::Param: case Op::Const: v = c; break; default: { const double y = b >= 0 ? x[b] : c; switch (op) { case Op::Add: v = x[a] + y; break; case Op::Sub: v = x[a] - y; break; case Op::Mul: v = x[a] * y; break; default: v = apply<double>(op, x[a], y); } } }
    n.push_back({op, a, b, c}); x.push_back(v); return (int)n.size() - 1; }
  // evaluate every node with scalar type T; pv = value of each parameter
  template <class T> std::vector<T> eval(const std::vector<T> &pv) const {
    std::vector<T> r; r.reserve(n.size()); size_t k = 0;
    for (auto &q : n) {
      if (q.op == Op::Param) r.push_back(pv[k++]);
      else if (q.op == Op::Const) r.push_back(T(q.c));
      else if (q.op == Op::Sum) r.push_back(total<T>(q, [&](int i) -> const T & { return r[i]; }));
      else r.push_back(apply<T>(q.op, r[q.a], q.b >= 0 ? r[q.b] : T(q.c))); }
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
  if (!b.g) return Expr(G, G->add(op, a.i, -1, b.c));
  if (!a.g && (op == Op::Add || op == Op::Mul)) return Expr(G, G->add(op, b.i, -1, a.c));
  const int ia = a.node(G); return Expr(G, G->add(op, ia, b.i, 0)); }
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
inline Expr atan(const Expr &a) { return mk(Op::Atan, a); }
inline Expr sinh(const Expr &a) { return mk(Op::Sinh, a); }
inline Expr cosh(const Expr &a) { return mk(Op::Cosh, a); }
inline Expr tanh(const Expr &a) { return mk(Op::Tanh, a); }
inline Expr asinh(const Expr &a) { return mk(Op::Asinh, a); }
inline Expr acosh(const Expr &a) { return mk(Op::Acosh, a); }
inline Expr atanh(const Expr &a) { return mk(Op::Atanh, a); }
inline Expr fabs(const Expr &a) { return mk(Op::Abs, a); }
inline Expr minimum(const Expr &a, const Expr &b) { return mk(Op::Min, a, b); }
inline Expr maximum(const Expr &a, const Expr &b) { return mk(Op::Max, a, b); }
using E3 = Vec3<Expr>;
// Values of expressions, worked out when they are asked for: a small shape in a large model only pays for its own. In blocks, so nothing is
// cleared that is not used.
template <class T> struct Lazy {
  static constexpr int B = 64; struct Block { T v[B]; bool have[B] = {false}; };
  const Graph *g = nullptr; std::vector<T> pv; std::vector<std::unique_ptr<Block>> b; std::function<T(const Graph::Node &)> measured; int deep = 0;      // measured: coordinates of vertices and edges
  bool has(int i) const { return (size_t)i / B < b.size() && b[i / B] && b[i / B]->have[i % B]; }
  const T &at(int i) const { return b[i / B]->v[i % B]; }
  static bool leaf(Op o) { return o == Op::Param || o == Op::Const || o == Op::VCoord || o == Op::ECoord; }
  void make(int i) {                                        // its operands are known
    const Graph::Node q = g->n[i]; T r(0.0);
    if (q.op == Op::Param) { const size_t k = std::lower_bound(g->params.begin(), g->params.end(), i) - g->params.begin(); r = k < pv.size() ? pv[k] : T(g->x[i]); }      // parameters newer than a mesh keep their value
    else if (q.op == Op::Const) r = T(q.c); else if (leaf(q.op)) r = measured(q); else if (q.op == Op::Sum) r = g->total<T>(q, [&](int k) -> const T & { return at(k); }); else r = Graph::apply<T>(q.op, at(q.a), q.b >= 0 ? at(q.b) : T(q.c));
    if ((size_t)i / B >= b.size()) b.resize(g->n.size() / B + 1); auto &k = b[i / B]; if (!k) k.reset(new Block); k->v[i % B] = r; k->have[i % B] = true; }
  T operator[](int i) {
    if (has(i)) return at(i);
    struct Level { int &d; Level(int &x) : d(x) { d++; } ~Level() { d--; } } level(deep);
    if (deep > 100) { for (int k = 0; k <= i; k++) if (!has(k)) make(k); return at(i); }      // long chains of measured coordinates: in the order of their making nothing is nested
    std::vector<int> todo{i};
    while (!todo.empty()) { const int k = todo.back(); if (has(k)) { todo.pop_back(); continue; } const Graph::Node &q = g->n[k]; bool ready = true;
      if (q.op == Op::Sum) g->terms(q, [&](int j, double) { if (!has(j)) todo.push_back(j), ready = false; });
      else if (!leaf(q.op)) { if (q.b >= 0 && !has(q.b)) todo.push_back(q.b), ready = false; if (!has(q.a)) todo.push_back(q.a), ready = false; }
      if (ready) { todo.pop_back(); make(k); } }
    return at(i); }
};
template <class T> struct Values : std::vector<T> { std::unique_ptr<Lazy<T>> lazy; };      // of all expressions, or of those that are needed
template <class T> struct ExprEval {                       // Expr -> T
  const std::vector<T> *x; Lazy<T> *lazy = nullptr;
  ExprEval(const std::vector<T> *x_) : x(x_) {}
  ExprEval(const Values<T> *v) : x(v), lazy(v->lazy.get()) {}
  T operator()(const Expr &e) const { return !e.g ? T(e.c) : lazy ? (*lazy)[e.i] : (*x)[e.i]; }
  Vec3<T> operator()(const E3 &e) const { return {(*this)(e.x), (*this)(e.y), (*this)(e.z)}; }
};
}  // namespace sc
