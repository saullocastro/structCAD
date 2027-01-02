// Modelling operations: every numeric argument is an Expr.
#pragma once
#include <map>
#include <set>
#include "topo.hpp"
#include "weights.hpp"
namespace sc {
struct NC { int p; std::vector<double> k; std::vector<E3> cp; std::vector<Expr> w; std::vector<Expr> T; };           // NURBS curve on [0,1]
struct Xform { E3 r[3]; E3 t; Expr s{1.0}; bool flip = false; bool rigid = true;                 // x -> r x + t ; rows r include the scale s
  E3 vec(const E3 &a) const { return {dot(r[0], a), dot(r[1], a), dot(r[2], a)}; } E3 pt(const E3 &a) const { return vec(a) + t; } };
Xform xf_translate(const E3 &t); Xform xf_rotate(const E3 &p, const E3 &axis, const Expr &ang); Xform xf_mirror(const E3 &p, const E3 &n);
Xform xf_scale(const E3 &p, const Expr &sx, const Expr &sy, const Expr &sz);

Body mk_point(Model &m, const E3 &p);
Body mk_polyline(Model &m, const std::vector<E3> &p, bool closed);
Body mk_arc(Model &m, const E3 &c, const E3 &ex, const E3 &ey, const Expr &a, const Expr &b, const Expr &t0, const Expr &t1);  // ellipse arc
Body mk_ellipse(Model &m, const E3 &c, const E3 &ex, const E3 &ey, const Expr &a, const Expr &b);
Body mk_spline(Model &m, const std::vector<E3> &p, bool closed, const E3 *d0, const E3 *d1);     // cubic interpolation
Body mk_bspline(Model &m, const std::vector<E3> &cp, int degree, std::vector<double> knots, std::vector<Expr> w);
Body mk_wire(Model &m, const std::vector<Body> &parts, double tol);                              // join edges at coincident ends
Body mk_face(Model &m, const std::vector<Body> &wires, bool check = false);                                          // planar face, first wire outer
void check_loops(Model &m, int surf, const std::vector<std::vector<HE>> &loops);                  // refuses loops that cross, touch or are not inside the first one
std::string where(const V3 &x);                                                                  // coordinates for messages
Body mk_nurbs_face(Model &m, int pu, int pv, int nu, int nv, std::vector<double> ku, std::vector<double> kv, const std::vector<E3> &cp, const std::vector<Expr> &w);
Body mk_extrude(Model &m, const Body &b, const E3 &d);
Body mk_frustum(Model &m, const E3 &c, const E3 &axis, const E3 *xdir, const Expr &r1, const Expr &r2, const Expr &h, bool turned);      // turned: tags and order of the faces of a turned polygon, not of an extruded disk
Body mk_torus(Model &m, const E3 &c, const E3 &axis, const E3 *xdir, const Expr &R, const Expr &r);
Body mk_box(Model &m, const Expr &a, const Expr &b, const Expr &c, const E3 &o);                 // with the tags xmin ... zmax
Body divided_at_axis(Model &m, const Body &b, const E3 &p, const E3 &axis);      // for mk_revolve(): circles and ellipses that touch the axis get a corner there
Body mk_revolve(Model &m, const Body &b, const E3 &p, const E3 &axis, const Expr &ang, bool full);
struct EndSlope { enum { Free, Vector, Normal, Faces } kind = Free; E3 v; Expr k{1.0}; Body b; };      // slope of a loft at one end: dX/dv, perpendicular to the section, or tangent to faces of b
struct LoftOptions { bool ruled = false, solid = true, closed = false; EndSlope end[2]; };
Body mk_loft(Model &m, const std::vector<Body> &sections, const LoftOptions &o);
bool loft_is_simple(const Model &m, const Body &b);      // true: proved that this loft does not cross itself; false: not known
struct SweepOptions {
  enum { Minimal, Frenet, Upright, Fixed, Guide } frame = Minimal; E3 up; Body guide; bool contact = false, bylength = false;      // up: direction that stays in the section; contact: the section is scaled so that it stays on the guide
  bool close = false, round = false, hasbend = false; Expr bend;                               // close: the twist that closes the path; round: corners as revolved sections; bend: radius of the path at kinks
  std::vector<std::pair<Expr, Expr>> twist, scale; std::vector<Body> more; std::vector<Expr> at; };      // laws over the fraction of the path length; more: further sections, at: their places
Body mk_sweep(Model &m, const Body &section, const Body &path, const SweepOptions &o);
bool path_returns(Model &m, const Body &path, double rho);
Body mk_polyhedron(Model &m, const std::vector<E3> &p, const std::vector<std::vector<int>> &faces);
Body mk_extrude_to(Model &m, const Body &b, const E3 &d, int surf);              // solid from a planar face to a surface
Body mk_transform(Model &m, const Body &b, const Xform &x);
Body mk_sphere(Model &m, const E3 &c, const E3 &ex, const E3 &ey, const Expr &r);
Body opened(Model &m, const Body &b); std::map<int, double> edge_angles(Model &m, const Body &b, std::vector<int> only = {}); std::map<int, int> edge_sides(Model &m, const Body &b);
void add_tag(std::vector<std::string> &t, const std::string &name, bool user = true);              // before the names of the parts of a prism, if it is not there yet
constexpr char GIVEN = 1;      // first character of the entry which says that a name like "side" was given by the user
std::vector<std::string> shown(const std::vector<std::string> &t), automatic(const std::vector<std::string> &t);      // the tags without these entries; the names of parts that no user gave
double shell_volume(Model &m, const std::vector<FaceUse> &shell);             // by quadrature on the exact faces
int shell_outward(Model &m, const std::vector<FaceUse> &shell);               // 1 or -1 by crossings of a line with the exact faces, 0 if undecided: faster
Body mk_solid(Model &m, const std::vector<int> &faces, const std::vector<int> &caps = {}, const FaceUse *known = nullptr);                                          // sew oriented shells into solids
Body settled(const Model &m, Body b, const Body &before);        // without cavities that the operation left outside of the solid and solids that it took into another one (heal.cpp)
Body mk_blend(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r, bool larger = true);   // exact fillets
std::vector<int> smooth_chain(Model &m, const Body &b, std::vector<int> edges, bool sharp = false);   // the edges and those that continue them smoothly; sharp: without those between tangent faces
struct JointAngle { double old; explicit JointAngle(double a); ~JointAngle(); const struct FillReport &report() const; };      // while it lives, chains of fillets go on across joints of faces that turn by at most this angle
Body mk_fillet(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r0, const E3 &grad, bool constant, bool all, const std::vector<E3> &P = {}, const std::vector<Expr> &R = {}, struct FillReport *rep = nullptr, bool exact = false);   // rolling ball, radius r0 + grad . x at its centre x, or R at the points P of the edges; rep: errors of the patches at corners; exact: in place with exact surfaces where that is possible
std::string blend_room(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<double> &r, bool chamfer);      // after a failure: which two edges are too close for their blends
Body mk_fillets(Model &m, const Body &b, const std::vector<std::vector<int>> &sets, const std::vector<Expr> &r, bool rest, struct FillReport *rep = nullptr);      // a radius for each set of edges; rest: the last set only gets what the others leave
Body mk_chamfer(Model &m, const Body &b, const std::vector<int> &edges, const Expr &d, const Expr &other, bool angle, const std::vector<int> &on, bool all);      // distance on the faces `on`, and distance or angle for the other
Body mk_draft(Model &m, const Body &b, const std::vector<int> &faces, const Expr &angle, const E3 &o, const E3 &n, const E3 &d, const Body *sheet = nullptr, const Expr *other = nullptr);      // walls at an angle to d, turned about the plane (o, n) or their line on the sheet; other: they are divided there, and this is the angle to -d on the other side
std::vector<std::unique_ptr<Eval<double>>> varied(Model &m, double L);      // the model at other parameter values close by
void interp_matrix(const std::vector<double> &u, int p, std::vector<double> &K, std::vector<std::vector<double>> &inv);    // control points = inv * data
struct Velocity { double dist; int id; std::vector<V3> v; };
std::vector<Velocity> velocities(Model &m, const Body &b, int dim, const std::vector<V3> &X, const std::vector<V3> &dir);
struct Degenerate { int param; double mismatch; V3 at; };
std::vector<Degenerate> degenerate(Model &m, const Body &b);
std::vector<Degenerate> contacts(Model &m, const std::vector<Body> &b);      // the same for faces of different operands that lie on each other
Body tagged(Model &m, const Body &b, const std::string &name, const std::vector<int> *only = nullptr);      // copy with a tag on all faces (only: on these), or edges if there are none
Body tagged_edges(Model &m, const Body &b, const std::string &name, const std::vector<int> &edges);      // copy with a tag on these edges; the faces at them are copies as well
std::vector<int> counterparts(const Model &from, bool face, int id, const std::vector<double> &p, const Model &to, const Body &b);      // entities of b where the face or edge is for the parameters p
struct SeamMerge { std::set<int> at; std::map<int, int> edge, face; bool any = false; std::set<int> seams; std::map<int, std::set<int>> on; bool local = false, wide = false, bent = false; };      // wide: also cylinders, cones and tori up to three quarters of a turn, bent: such faces were merged; at: only what touches these vertices is merged; seams: of the edges between faces only these; new numbers of merged edges and of all faces; local: only the faces at these vertices are looked at and numbered; on: then the faces at the edges that the faces beside the seams have twice
Body mk_unify(Model &m, const Body &b, SeamMerge *part = nullptr);
Body mk_seamless(Model &m, const Body &r, const std::vector<Body> &from);      // result of a Boolean of these operands without the new edges that divide one surface
Body mk_without(Model &m, const Body &b, const std::set<int> &faces, std::map<int, int> &to, std::map<int, int> *edges = nullptr);      // faces taken away, their neighbours continued until they meet; to: new number of every face, -1 for those
void mk_same_side(Model &m, std::vector<int> &faces);      // faces of open sheets turned so that neighbours have their normals on the side of the first one
Body mk_joined(Model &m, const Body &b, const std::set<int> &at, std::map<int, int> &edges, bool local = false);      // edges of one curve that meet at these vertices and are divided by nothing else, made one; edges: new number of every edge
BBox extent(Model &m, const Body &b);      // the smallest box, without the reserve of Model::bbox()
Body mk_cut_names(Model &m, const Body &r, const Body &a, const std::vector<Body> &tools);      // result of a - tools: the walls and floors that come from the tools lose the names of the sides of a box
bool only_touch(Model &m, const Body &a, const Body &b);      // solids with large spline faces that have no material in common; false: not known
Body mk_thicken(Model &m, const Body &b, const Expr &lo, const Expr &hi, bool whole = false);        // sheets; whole: the result is the part itself and must not run into itself
Body mk_offset(Model &m, const Body &b, const std::map<int, Expr> &d, bool round = false, bool change = true);     // solids; outward distance of every face; round: joints of constant distance; change: faces may vanish or appear
int continued_surface(Model &m, int surf, double len);                       // NURBS: the same polynomials on a larger domain
int straightened_surface(Model &m, int surf, double len, int but);           // NURBS: continued along the tangents at its ends
Surf<Expr> normal_wall(Model &m, const Body &b, int edge, int face, int sign, double h);
std::vector<int> ends_at_blend(Model &m, const Body &b, const std::vector<int> &open);      // the open faces that join a face that stays smoothly, also through other open ones
Body mk_openings(Model &m, const Body &b, const Body &inner, const std::vector<int> &open, const std::map<int, Expr> &d, const Body *outer);      // inner solid of a closed wall, continued through the open faces of b; outer: the other side of a wall that lies outside of b
Body mk_shell(Model &m, const Body &b, const std::map<int, Expr> &d, const std::vector<int> &open, bool &has);    // wall; has = false: use a Boolean
Expr angle_on(const Curve<Expr> &c, const E3 &X, double t); NC nurbs_of_edge(Model &m, int e); void nc_reverse(NC &c); void to_bezier(NC &c); NC nc_cut(NC c, const Expr &a, const Expr &b);      // cut: the part from a to b
NC interp_nc(const std::vector<E3> &p, const std::vector<Expr> &u, const E3 *d0, const E3 *d1); int nc_curve(Model &m, const NC &n); std::vector<Expr> cvals(const std::vector<double> &u);
void compatible(std::vector<NC> &c); Surf<Expr> skin(std::vector<NC> c, bool ruled, const std::vector<Expr> &vpar); int plane_of(Model &m, const std::vector<int> &edges, double &err); double span_of(const Model &m, const std::vector<int> &edges);
bool vanishes(Model &m, const std::vector<Expr> &e, double size);            // zero now and for all parameter values, to first order
// Outline of a section as pieces: edge (-1: a single point), vertices, curve. Rings of all sections have equal numbers of pieces after match().
struct Ring { std::vector<HE> e; std::vector<int> v; std::vector<NC> c; bool closed = false; int moved = -1, joint = -1; Expr at;      /* moved: the piece on which the vertex `joint` lies, at the share `at`, since the ring was divided at another place */
  int n() const { return (int)e.size(); } int v0(int i) const { return v[i]; } int v1(int i) const { return v[(i + 1) % v.size()]; } };
struct Section { std::vector<Ring> r; int face = -1; bool point = false; };
Section read_section(Model &m, const Body &b); void match(Model &m, std::vector<Section> &s, bool closed); int cap(Model &m, const Section &s, const char *what);
std::vector<int> order_wire(const Model &m, const std::vector<int> &edges, std::vector<bool> &rev, bool &closed);

enum class BoolOp { Fuse, Cut, Common, Fragment };
struct Origins { int into = -1; std::vector<std::vector<int>> of; };      // into: solid of a that a fused body joins if it touches several; of: for every solid of the result of a fragment or fuse, the solids of a and (after them) the tools it comes from
// The solids of a keep the faces that they share; the tools count as one region.
Body mk_boolean(Model &m, const Body &a, const Body &b, BoolOp op, Origins *origins = nullptr);
Body mk_boolean_many(Model &m, const Body &a, const std::vector<Body> &tools, BoolOp op, std::vector<int> *groups = nullptr, Origins *origins = nullptr);      // groups: operand of each tool, used if it is given and possible; returns the ones used
Body mk_boolean_near(Model &m, const Body &a, const std::vector<Body> &tools, BoolOp op, std::vector<int> *groups = nullptr, bool larger = true, Origins *origins = nullptr);      // checked; with a larger tolerance, left in Model::near, where the usual one fails, unless larger is false
Body mk_fragment(Model &m, const Body &a, const std::vector<Body> &tools, std::vector<int> *groups, std::vector<std::string> &said, Origins *origins = nullptr);      // fragment whose parts also share the lines and points where they only touch; said: contacts that were not joined
Body mk_materials(Model &m, const Body &all, const std::vector<int> &material, std::vector<std::vector<int>> &cells);      // cells of a fragment put together by material
struct Props { std::vector<double> v; std::vector<std::vector<double>> d; };                      // values and derivatives [value][param]: measure, centroid, second moments about a point
Props props(Model &m, const Body &b, int dim, const V3 &about = V3(0, 0, 0), bool derivatives = true);   // dim 1: length; 2: area; 3: volume; then centroid (3), inertia about the origin xx yy zz xy xz yz
}  // namespace sc
