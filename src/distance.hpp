// Distances, interference, rays and inscribed balls on exact geometry: branch and bound over triangles with a bound on their deviation.
#pragma once
#include <pybind11/pybind11.h>
#include <unordered_map>
#include "blocks.hpp"
#include "topo.hpp"
namespace sc {
// Place on a shape. kind 0: vertex, 1: edge at fraction f, 2: face at the chart point uv, 3: inside solid id
struct Foot { int kind = -1, id = -1; V2 uv; double f = 0; V3 x; };
// Point, segment of an edge or triangle in the chart of a face. Every point of the part of the shape it stands for is closer to it than dev.
// slot: number of the face in the shape.
struct Piece { int kind, id, slot = -1; V3 x[3]; V2 uv[3]; int e[3] = {-1, -1, -1}; double fa[3], fb[3], sag[3] = {0, 0, 0}, off[3] = {0, 0, 0}; double dev = 0; int kid = -1; int n() const { return kind + 1; } };
struct Pair { double d = 1e300; Foot a, b; };
struct Search; struct SecondBound;                                          // bounds of the second derivatives of a surface
class Near {
 public:
  // later: the pieces are made when they are needed. A single distance often needs those of few faces: Near(whole, some) has only these
  Near(const Model &m, const Body &b, bool later = false); Near(const Near &whole, const std::vector<int> &some, double coarse = 0.1); ~Near();
  Near &grow(); bool grown = false, loose = false; int asked = 0;      // makes all pieces; loose: there are edges or vertices without a face
  const std::vector<BBox> &covers();                         // boxes that contain the faces fs, found without triangles where that is possible
  BBox whole;                                                // of the shape
  const Model &m; const Body body; std::vector<int> fs, es, vs; double size = 0, scale = 0;      // scale: size with the distance from the origin, for rounding
  std::vector<Piece> c; BoxTree tree, room;                  // of the pieces, of covers()
  BBox box(int i) const;
  int split(int i);                                          // first of two parts
  Foot foot(int i, const double w[3]) const;                 // place on the shape for barycentric coordinates of a piece
  bool on(const Foot &q, bool strict = false) const;         // within the outline of its face (strict: not on it)
  bool hold(Foot &q) const;                                  // moves a point outside the outline to the nearest edge; false if it was inside
  bool release(Foot &q, const V3 &r) const;                  // a point on an edge or vertex goes on into a face or edge along which |x - y| falls, r = x - y
  void settle(Foot &q) const;                                // edge or vertex instead of a face point on them
  V3 outward(const Foot &q) const;                           // unit normal at a point of a face, outward if the face belongs to one solid
  bool closed(int f) const { return sign.count(f) > 0; }
  bool knife(int f) const;                                   // the solid runs out to nothing at an edge of the face: next to it the nearer of two faces does not tell the side
  int inside(const V3 &x, double tol) const;                 // 1 in, 0 on, -1 out of the solids; which of them: at
  mutable int at = -1;
  void sure(const V3 &x, const Foot &y, Pair &best) const; Pair nearest(const V3 &x, double limit = 1e300, double *low = nullptr);      // of a given point: b.x = x; low: proven lower bound
  Pair closest_to(const V3 &x); bool tie = true;             // the same for a few points: from whole faces first; tie: another face may be as near, within the tolerance
  double ray(const V3 &x, const V3 &d, double tmin, Foot &q, double far = 1e300, bool any = false);// parameter of the first point of the boundary with tmin < t < far along x + t d, else far; any: of one such point
  double curvature(const Foot &q, const V3 &n) const;        // largest normal curvature towards the unit normal n
  std::vector<std::vector<Foot>> parts() const;              // some points of every connected part of the boundary, free sheets, wires and points
 private:
  friend int whole_faces(Near &A, Near &B, double tol, Search &R, std::vector<int> (&some)[2]);
  std::map<int, std::vector<HE>> ef; std::map<int, std::vector<int>> ve, vf; std::map<int, int> sign; mutable std::map<int, bool> sharp; mutable std::vector<std::unique_ptr<Inside>> in; mutable std::map<int, std::unique_ptr<SecondBound>> sb;
  std::vector<BBox> cover; void pieces(const std::vector<int> &some, double coarse);      // coarse: largest bound of a piece, relative to the size; many questions pay for finer ones
  void faces_of(int f); double deviation(Piece &p) const; double sagitta(const Piece &p, int k) const; const SecondBound &bound(int s) const;
};
struct Search { std::vector<Pair> all; std::vector<int> group; double bound = 0; int steps = 0; bool complete = true; };
Pair local(const Near &A, const Near &B, Foot a, Foot b);    // from a start to a local minimum of the distance
Search distance(Near &A, Near &B, double limit, bool all);   // all: every solution; group: solutions of one connected set
enum class Contact { None, Touch, Overlap };
Contact contact(Near &A, Near &B, double tol, Pair &p, bool *sure = nullptr);
struct Meeting { Pair p; bool angle = false, crossing = false, same = false; };      // angle: the directions below exist; same: outward normals on one side
bool meet(Near &A, Near &B, int i, int j, double tol, Meeting &r);
std::vector<Meeting> crossings(Near &N, double tol, int face = -1, const std::set<int> *kept = nullptr, const BlockPairs *only = nullptr);      // kept: faces that need not be compared with each other; only: of a body of two faces, the blocks of both (first, second) to look at
struct Proven; struct Separate { std::unique_ptr<Proven> p; Separate(const Model &m, double tol, double size); ~Separate(); bool operator()(int f, int g); };      // is there a proof that two faces have nothing but common edges and vertices in common?
struct Defect { std::string kind; std::vector<int> f, e, v; double value; V3 at; };
V3 edge_curvature(const Model &m, int e, double f); bool edge_curvature(const Model &m, int e, double f, E3 &k);
std::vector<Defect> outline_meets(const Model &m, int f, double tol, double size, const std::set<int> *old = nullptr);
std::vector<Defect> defects(const Model &m, const Body &b, double tol, const std::set<int> *kept = nullptr);      // kept: faces of a sound shape that b was made from; they are only compared with the others
void bind_distance(pybind11::module_ &m); void bind_heal(pybind11::module_ &m); void bind_recognise(pybind11::module_ &m);
}  // namespace sc
