# structCAD design

Open-source, fully parametric B-rep CAD kernel for structural design, with finite element meshing and exact
gradients of nodal positions with respect to the CAD design parameters. C++17 core, Python interface (pybind11).
No code from OpenCASCADE, Gmsh or ESP is used or linked: they are references for verification only.

## 1. Parameters and expressions
Every number that defines geometry is an `Expr`: a node in a DAG (constant, parameter, arithmetic, functions).
Geometry is therefore a closed-form or implicit function of the parameter vector p, and can be evaluated with any
scalar type: `double`, or the forward-mode dual `Jet<double,N>` (several parameters per pass).

## 2. Geometry
`SurfaceDef`/`CurveDef` hold Expr; `eval_def<P>(p)` gives numeric geometry with parameters of type P. A single
templated `eval(u,v)` per type; derivatives in u,v come from AD on the same code, so there is one formula to verify.
Charts are regular and never periodic: faces of revolution are split in halves, a sphere is two hemispheres in
stereographic charts, a cone is developed isometrically (regular at the apex). No seams, no degenerate edges.

## 3. Topology
vertex - edge - loop - face - shell/solid, arena-indexed, non-manifold allowed (stiffened shells).
* A vertex is the solution of the constraints of its incident geometry (point / curves / surfaces).
* An edge is a curve of the arena between two vertices, or a surface/surface intersection with a guide polyline.
Both are solved in `double` once; one Newton step with dual numbers then gives the exact implicit derivative.

## 4. Booleans: general fuse
Interferences VV, VE, EE, VF, EF, FF; split edges; section edges by marching; arrangement in the chart of each face;
same-domain faces merged; classification by ray casting; selection by operation (fuse, cut, common, fragment).

## 5. Meshing and gradients
Topology of the mesh is frozen; node positions are a differentiable map X(p):
* vertex node: X = vertex(p);
* edge node: fixed fraction between the (moving) end parameters of the edge;
* face node: (u,v)(p) = (u,v)_0 + harmonic extension (frozen weights) of the chart displacement of the boundary; X=S(u,v;p);
* solid node: X = X_0 + harmonic extension of the boundary displacement.
dX/dp is the exact derivative of this map, so it can be checked by finite differences of `mesh.morph(p)`.
Forward (dX/dp) and adjoint (dJ/dX -> dJ/dp) products are both provided.

## 6. Verification
OCCT (mass properties, topology counts, distances), Gmsh (mesh quality/size), ESP (`ocsmSetVelD` /
`EG_tessMassProps` / configuration sensitivities), finite differences, and closed-form volumes/areas/derivatives.

## General fillets (`src/fillet.cpp`)
A ball of radius r touches both faces of the edge. Its centre is an implicit vertex: the intersection of the two faces moved by
r with a section plane, or, where the chain crosses a smooth seam, with the wall of normals along the seam. The circular
sections (contact points, tangent intersection, weight) are expressions of the centre, so parameter derivatives are exact.
A rational surface of degree 5 x 2 interpolates the sections at equal arc lengths of the path of the centres; their number is
increased until the error halfway between them is below 1e-9 of the size. For a variable radius the section is the
characteristic circle of the envelope, which keeps the blend tangent to both faces. The neighbouring faces are trimmed
directly along the contact curves; a Boolean would have to intersect surfaces that are tangent to each other.

## Knots that depend on the design (`Interp` in `src/build.cpp`)
Interpolating splines and lofts place their parameters by distances, which change with the design. Stored knots are plain numbers, so
such splines are solved with the knots as expressions and stored in Bezier form: the control points carry the whole dependence.
Any other quantity taken by value while a shape is built (a length, an angle, a scale) must likewise not influence the shape, or be an expression.

## Sweeps (`src/sweep.cpp`)
Lines are extruded, circular arcs revolved, splines interpolated (degree 5) through sections in rotation-minimising frames until
the error halfway between stations is below 1e-9 of the path length. At a kink the two parts end on the surface of equal distance
from both paths: there the two trajectories of every section point meet, so the outlines agree. Between lines it is the bisecting plane.
With the offset u from the path, unit normals n_i and curvatures k_i of the two parts, the point x (from the corner) solves
n_i.x - k_i |x|^2 / 2 = u - k_i u^2 / 2 for i = 1, 2, which is one quadratic equation. Mitre vertices are therefore explicit
expressions and the corner is built directly, without Booleans. The section is split where u = 0, because outside (u < 0) the
straight extensions meet and inside the arcs themselves.
