// Topology arena, evaluation of vertices/edges/faces at any parameter vector with any scalar type.
#pragma once
#include <set>
#include <unordered_map>
#include "boxes.hpp"
#include "cdt.hpp"
#include "geom.hpp"
namespace sc {
struct Vertex { V3 x; int pt = -1; std::vector<int> curves, surfs; };
struct Edge {
  int v0 = -1, v1 = -1, curve = -1; double t0 = 0, t1 = 1;   // explicit curve, or
  int s1 = -1, s2 = -1;                                      // intersection of two surfaces
  std::shared_ptr<const Curve<double>> fit;                  // the same curve in closed form (line, circle) at the current parameters, over t0..t1 of the curve
  std::vector<V3> poly; std::vector<double> pf; double sag = 0, len = 0; BBox box; std::vector<std::string> tags;
  struct Near { BoxTree t; const V3 *of = nullptr; size_t n = 0; V3 at[3]; }; mutable std::shared_ptr<const Near> near;      // boxes of eight pieces of a long polyline each, made when asked for
  size_t nearest(const V3 &X, double &r2, double &w) const; };      // the piece of the polyline that is nearest to X, the first of several; squared distance and fraction of the piece
struct HE { int e; bool rev; };
struct Face { int surf = -1; std::vector<std::vector<HE>> loops; std::vector<std::string> tags; };   // loops keep the face on the left in the chart
struct FaceUse { int f; int sign; };                         // sign +1: outward normal = chart normal
struct Solid { std::vector<std::vector<FaceUse>> shells; };
struct Body { std::vector<Solid> solids; std::vector<int> faces, edges, verts; };   // free faces/edges/vertices not bounding a solid
struct Facets { std::vector<V2> uv; std::vector<V3> x; std::vector<std::array<int, 3>> t; double dev = 0; BBox box; mutable bool summed = false; mutable V3 turn; mutable double about = 0, area2 = 0;      /* sums over the triangles, about their first point (Model::cone6) */ mutable BoxTree tree;      // of the triangles, made when needed
  const BoxTree &grow_tree() const { if (tree.b.empty()) { std::vector<BBox> b(t.size()); for (size_t k = 0; k < b.size(); k++) for (int p : t[k]) b[k].add(x[p]); tree = BoxTree(b); } return tree; } };

struct Model;
template <class P> struct Eval {
  const Model &m; Eval<double> *base; bool now = false; Values<P> x;      // now: plain numbers at the current parameters, where Edge::fit holds
  bool growing = false; size_t np = 0; void grow(const std::vector<P> &pv = {});      // values of the expressions made since; needed before x is used with expressions that can be newer
  std::unordered_map<int, Surf<P>> cs; std::unordered_map<int, Curve<P>> cc; std::unordered_map<int, Vec3<P>> cv;
  struct Ends { P a, b; }; std::unordered_map<int, Ends> ce; struct Cross { int piece = -1; V3 bulge;      /* of this piece of the polyline: the distance of the curve from the chord over w (1 - w) */ Vec3<P> da, db, first[2]; V2 g[2]; bool has[2] = {false, false}; V3 off[2]; bool seen[2] = {false, false}, straight[2] = {false, false}, known[2] = {false, false}, beside[2] = {false, false}; std::vector<char> apart; double top = -1; struct Zone { double a, b; std::vector<double> u; std::vector<V3> at; V3 T; double cut; }; std::vector<Zone> zones; bool busy = false; int real = -1; }; std::unordered_map<int, Cross> cx;      // intersection curves; da, db: way of the vertices; g: where the last point of an intersection was in the two charts; off: from the vertex at an end to the common curve; zones: parts a < f < b where the surfaces have nearly the same normal, with the points at, over their places u along T, that replace them (none if this is not possible)
  Eval(const Model &m_, const std::vector<P> &pv, Eval<double> *b);
  struct Needed {}; Eval(const Model &m_, const std::vector<P> &pv, Eval<double> *b, Needed);      // evaluates only the expressions that are asked for: for a shape that is a small part of its model; x is not filled
  const Surf<P> &surf(int i); const Curve<P> &curve(int i); const Vec3<P> &vertex(int i);
  Vec3<P> edge(int i, double f, bool limit = false);      // limit: at the ends of an edge on a curve, the point of the curve instead of the vertex (their derivatives can differ)
                              // point at fraction f of the edge
  Eval<double> &b0();
};
struct Kiss { int s, t; V3 x; double gap; };                  // two surfaces that touch at x, or nearly, without crossing each other
struct Model {
  std::vector<Kiss> *kisses = nullptr;                       // where a Boolean notes them, if somebody asks
  Graph g; std::vector<E3> points; std::vector<Curve<Expr>> curves; std::vector<Surf<Expr>> surfs;
  std::vector<Vertex> V; std::vector<Edge> E; std::vector<Face> F; double tol = 1e-7, near = 0, merged = 0, off = 0;    // relative to the size of the operands; near: distance that the Booleans of an operation had to take for touching, 0 as a rule; merged: largest distance between things that the last one took for the same; off: volume by which a cut can be wrong whose parts overlap by the tolerance only
  Model(); ~Model(); Model(const Model &) = delete;
  Eval<double> &ev() const;                                  // evaluation at the current parameters
  std::vector<double> pvals() const; std::vector<double> basep;
  mutable std::unique_ptr<Eval<double>> ev_; mutable std::unordered_map<int, std::shared_ptr<Facets>> fc; mutable std::unordered_map<int, BBox> fbc; struct Outline { std::vector<std::pair<V2, V2>> seg; double a2 = 0;      /* twice the area in the chart */ mutable bool sound = false; BoxTree segs; mutable BoxTree edges; mutable std::vector<HE> he; mutable std::vector<double> reach; }; mutable std::unordered_map<int, std::shared_ptr<const Outline>> uvc;
  struct Integral { std::array<double, 10> q; std::array<int, 2> fine; double L; V3 O; std::vector<double> ub; std::map<int, int> once; std::map<int, std::vector<double>> cut; }; mutable std::unordered_map<int, Integral> fint[3];      // integrals of faces (volume, area) and edges at the current parameters: faces and edges never change; once: edges of a face that need fewer panels than fine[0]; cut: the panels of each edge, if halving all alike is not enough
  mutable std::vector<std::shared_ptr<Facets>> oldf; mutable std::vector<std::shared_ptr<const Outline>> oldo; void refine(const std::map<int, std::set<double>> &at) const; bool untangle(int f, double a = 1, double b = 1) const;
  // construction
  Expr param(const std::string &name, double v);
  int add_point(const E3 &p); int add_vertex(const E3 &p);
  int add_surf(const Surf<Expr> &s); int add_curve(const Curve<Expr> &c);
  int add_edge(int curve, int v0, int v1, double t0, double t1, int fine = 0); // explicit curve; fine: points of the polyline between two knots (default: three times the degree)
  int add_line(int v0, int v1);                                  // straight edge between two explicit vertices
  int add_isect(int s1, int s2, int v0, int v1, std::vector<V3> poly, double most = 1e300);
  int add_face(int surf, std::vector<std::vector<HE>> loops, std::vector<std::string> tags = {});  // orients loops
  E3 vexpr(int v);                                               // coordinates of a vertex as expressions
  E3 eexpr(int e, double f);                                     // coordinates of a point of an edge as expressions
  // queries at the current parameters
  V3 epoint(int e, double f) const { return ev().edge(e, f); }
  V3 etangent(int e, double f) const;
  double eproject(int e, const V3 &X, double &f, double far = 1e300) const;      // distance to the edge, foot at fraction f; only a rough value if it is certainly larger than far
  std::vector<V2> epoly_uv(int face_surf, int e, bool rev) const;// chart polyline of an edge
  const std::vector<V2> &epoly_uv(int face_surf, int e) const;   // the same as it is kept, from the start of the edge
  mutable std::unordered_map<long long, std::vector<V2>> euv;   // kept, as several steps need them
  mutable std::unordered_map<long long, std::vector<double>> eknots;   // where edges cross knot lines of a surface (props.cpp)
  std::vector<std::vector<V2>> face_uv(int f, bool poles = true) const;
  int locate(int f, const V3 &X, const V2 &uv, double tol) const;// 1 inside, 0 on boundary, -1 outside
  V2 interior_uv(int f) const;
  const Facets &facets(int f) const;
  // Without triangles for flat faces: outline in the chart; distance of the triangles from the surface; six times the volume between the triangles and O (area2: twice their area)
  const Outline &outline(int f) const; void reaches(int f, const Outline &O) const; bool flat(int f) const { return surfs[F[f].surf].type == ST::Plane; } void sound(int f) const;      /* throws if the outline crosses itself */ bool nested(int f) const;      /* every other outline is inside the first one, and outside of the rest */ double fdev(int f) const; double cone6(int f, const V3 &O, double *area2 = nullptr) const;
  BBox fbox(int f) const; BBox bbox(const Body &b) const; const BBox &ebox(int f) const;      // ebox: of the edges and corners of a face
  mutable std::unordered_map<int, BBox> ebc;
  // A plane face made of another one, `was`, by an operation that saw it without some of its inner outlines, as `before`, and left it as `after`; what it changed is away from those outlines.
  // Area and soundness follow from the three, so that they cost nothing for a large plate with one more hole. false: not known in this way
  struct Heir { int was, before, after; }; std::unordered_map<int, Heir> heir; mutable std::unordered_map<int, double> plain2; bool inherited(int f, double &a2) const;
  struct LoopInt { std::vector<HE> l; V3 O; std::array<double, 10> q; }; mutable std::map<std::array<int, 4>, LoopInt> lint;      // moments of single outlines of plane faces with many (props.cpp): by surface, first edge, dimension, panels
  int classify(const Solid &s, const V3 &X, double tol) const;   // 1 in, 0 on, -1 out
  void finish_edge(Edge &e) const; void closed_form(Edge &e) const; const char *edge_type(int e) const;
};
template <class P> Eval<P>::Eval(const Model &m_, const std::vector<P> &pv, Eval<double> *b, Needed) : m(m_), base(b) {
  growing = true;                                           // grow() has nothing to do
  x.lazy.reset(new Lazy<P>); x.lazy->g = &m.g; x.lazy->pv = pv; x.lazy->measured = [this](const Graph::Node &q) { return q.op == Op::VCoord ? vertex(q.a)[q.b] : edge(q.a, q.c)[q.b]; }; }
// Position of points relative to a solid, for many points: trees over its faces and triangles.
class Inside {
  const Model &m; const Solid &s; std::vector<FaceUse> u; std::vector<BBox> fb; BoxTree faces; BBox box; bool ready = false;
  void build(); double turns(const V3 &X, bool &ok);
 public:
  Inside(const Model &m_, const Solid &s_) : m(m_), s(s_) {}
  int classify(const V3 &X, double tol);                      // 1 in, 0 on, -1 out
  int round = -1;                                            // 1: the boundary is one whole torus or sphere, 2: one whole cylinder with plane ends across its axis (rod), 0: neither, -1: not known yet
  struct Rod { V3 o, axis; double r = 0, lo = 0, hi = 0; } rod;
  int cusp(int e, int v, double f);
};
// the same cylinder to the last digit: the halves of a bore have a surface each, turned against each other
inline bool one_cylinder(const Surf<double> &A, const Surf<double> &B) { const auto same = [](const V3 &x, const V3 &y) { return x.x == y.x && x.y == y.y && x.z == y.z; }; return A.type == ST::Cone && B.type == ST::Cone && A.b == 0 && B.b == 0 && !A.hasoff && !B.hasoff && A.a == B.a && same(A.o, B.o) && same(A.ez, B.ez); }
void collect(const Model &m, const Body &b, std::vector<int> &faces, std::vector<int> &edges, std::vector<int> &verts);
std::array<std::vector<int>, 2> thin_contacts(const Model &m, const Body &b);      // edges and vertices where solids, or one solid with itself, hang together without a common face
std::vector<int> touching(const Model &m, const Body &b, const std::set<int> &at);      // faces of the solids with an edge that ends in one of these vertices, by number
// Stable sorting by a number. Those of the entities of a shape are dense as a rule: then it is done by counting, in linear time.
template <class T, class K> void by_number(std::vector<T> &v, K key) {
  if (std::is_sorted(v.begin(), v.end(), [&](const T &a, const T &b) { return key(a) < key(b); })) return; int lo = key(v[0]), hi = lo; for (auto &x : v) lo = std::min(lo, key(x)), hi = std::max(hi, key(x));
  if ((size_t)(hi - (long long)lo) > 8 * v.size() + 256) { std::stable_sort(v.begin(), v.end(), [&](const T &a, const T &b) { return key(a) < key(b); }); return; }
  std::vector<int> at((size_t)(hi - lo) + 2, 0); for (auto &x : v) at[key(x) - lo + 1]++; for (size_t i = 1; i < at.size(); i++) at[i] += at[i - 1]; std::vector<T> r(v.size()); for (auto &x : v) r[at[key(x) - lo]++] = std::move(x); v.swap(r); }
void pinv_solve(double A[3][3], double Ainv[3][3], double cut = 1e-9);
int pole_side(const Surf<double> &S, const V2 &uv, const V3 &X);
V2 pole_limit(const Surf<double> &S, int side, const V2 &c, const V2 &near, const V3 &T);
void pole_corner(const Surf<double> &S, const V2 &a, const V2 &b, std::vector<V2> &q);
}  // namespace sc
