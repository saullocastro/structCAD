// Modelling operations: every numeric argument is an Expr.
#pragma once
#include <map>
#include "topo.hpp"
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
Body mk_face(Model &m, const std::vector<Body> &wires);                                          // planar face, first wire outer
Body mk_nurbs_face(Model &m, int pu, int pv, int nu, int nv, std::vector<double> ku, std::vector<double> kv, const std::vector<E3> &cp, const std::vector<Expr> &w);
Body mk_extrude(Model &m, const Body &b, const E3 &d);
Body mk_revolve(Model &m, const Body &b, const E3 &p, const E3 &axis, const Expr &ang, bool full);
Body mk_loft(Model &m, const std::vector<Body> &sections, bool ruled, bool solid);
Body mk_sweep(Model &m, const Body &section, const Body &path);
Body mk_transform(Model &m, const Body &b, const Xform &x);
Body mk_sphere(Model &m, const E3 &c, const E3 &ex, const E3 &ey, const Expr &r);
double shell_volume(Model &m, const std::vector<FaceUse> &shell);             // by quadrature on the exact faces
Body mk_solid(Model &m, const std::vector<int> &faces);                                          // sew oriented shells into solids
Body mk_blend(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r);   // exact fillets
std::vector<int> smooth_chain(Model &m, const Body &b, std::vector<int> edges);   // the edges and those that continue them smoothly
Body mk_fillet(Model &m, const Body &b, const std::vector<int> &edges, const Expr &r0, const E3 &grad, bool constant, bool all, const std::vector<E3> &P = {}, const std::vector<Expr> &R = {});   // rolling ball, radius r0 + grad . x at its centre x, or R at the points P of the edges
Body mk_chamfer(Model &m, const Body &b, const std::vector<int> &edges, const Expr &d, const Expr &other, bool angle, const std::vector<int> &on, bool all);      // distance on the faces `on`, and distance or angle for the other
Body mk_draft(Model &m, const Body &b, const std::vector<int> &faces, const Expr &angle, const E3 &o, const E3 &n, const E3 &d);      // walls at an angle to d, turned about the plane (o, n)
std::vector<std::unique_ptr<Eval<double>>> varied(Model &m, double L);      // the model at other parameter values close by
void interp_matrix(const std::vector<double> &u, int p, std::vector<double> &K, std::vector<std::vector<double>> &inv);    // control points = inv * data
struct Velocity { double dist; int id; std::vector<V3> v; };
std::vector<Velocity> velocities(Model &m, const Body &b, int dim, const std::vector<V3> &X, const std::vector<V3> &dir);
struct Degenerate { int param; double mismatch; V3 at; };
std::vector<Degenerate> degenerate(Model &m, const Body &b);
Body mk_unify(Model &m, const Body &b);
Body mk_thicken(Model &m, const Body &b, const Expr &lo, const Expr &hi);        // sheets
Body mk_offset(Model &m, const Body &b, const std::map<int, Expr> &d);     // solids; outward distance of every face
int continued_surface(Model &m, int surf, double len);                       // NURBS: the same polynomials on a larger domain
Surf<Expr> normal_wall(Model &m, const Body &b, int edge, int face, int sign, double h);
Body mk_shell(Model &m, const Body &b, const Expr &h, const std::vector<int> &open, bool &has);    // wall; has = false: use a Boolean
NC nurbs_of_edge(Model &m, int e); void nc_reverse(NC &c); void to_bezier(NC &c);
std::vector<int> order_wire(const Model &m, const std::vector<int> &edges, std::vector<bool> &rev, bool &closed);

enum class BoolOp { Fuse, Cut, Common, Fragment };
Body mk_boolean(Model &m, const Body &a, const Body &b, BoolOp op);
Body mk_boolean_many(Model &m, const Body &a, const std::vector<Body> &tools, BoolOp op);

struct Props { std::vector<double> v; std::vector<std::vector<double>> d; };                      // values and derivatives [value][param]
Props props(Model &m, const Body &b, int dim);   // dim 1: length; 2: area; 3: volume; then centroid (3), inertia about the origin xx yy zz xy xz yz
}  // namespace sc
