# structCAD design

Open-source, fully parametric B-rep CAD kernel for structural design, with finite element meshing and exact
gradients of nodal positions with respect to the CAD design parameters. C++17 core, Python interface (pybind11).
No code from OpenCASCADE, Gmsh or ESP is used or linked: they are references for verification only.

## Rules of the public interface
- *Property or method.* A value without arguments that is cheap or kept is a property (`volume`, `inertia`, `Edge.tangent`, `Triangles.messages`). What takes options, searches, or changes something is a method with a verb or
  a noun of the result (`measure()`, `check()`, `mesh()`). Exceptions: `degenerate_parameters()`, `crossings()`, `placed()`, `placed_shapes()`, `integral()`, `derivative()` have no options but compute anew.
- *At a place.* `name` is the value at the middle, `name_at(f)` the value at a fraction (`midpoint`, `point_at`, `tangent`, `tangent_at`, `expr_at`). Directions are unit vectors.
- *Order of arguments.* Sizes, place, directions, options; a place at the origin and the axis z may be left out. Rare options are for keywords only.
- *One word for one thing.* `origin`: where a body begins; `center`: its middle; `centroid`: of its area or volume; `axis`: of turning; `normal`: of a plane; `direction`: of sight, drafts and ribs; `points`, `control`, `degree`, `knots`, `weights` of
  splines; `factor`, `tol`, `size`; `gradient`: with respect to the parameters, in the order of `Model.names`. Files are read by `read_*` and written by `export`. American spelling in names (`center`, `color`, `recognize`).
- *Two ways to say a size.* `radius` or `diameter`, `origin` or `center`: one of them; both at once are refused. With `diameter` in `hole` the widenings are diameters as well.
- *Vectors and lists.* A vector is one tuple; `translate` also takes three numbers. What takes any number of shapes takes them one by one or as one list.
- *Units.* Lengths have the unit of the user, angles are radians. Files and drawings have an argument for the unit.
- *Selections.* A tag, a rule, or a list of entities. The tag of a face stands for the edges around it where edges are needed. Tags and rules skip smooth edges; a list is taken literally.
- *In a rebuild* a rule of the user still holds expressions of the first model. `_tr` wraps functions in `_Rule`, and while one runs (`_core.look`) `.value` and `float()` go through the replays, so the numbers are those of the rebuilt model.
- *Checks* (`arguments.py`) also surround `FEMesh`, `Assembly` and the functions for structures (`guard`). `verification/robust/arguments.py` calls everything with wrong and unusual values.
- *Expressions* refuse `==`, `<` and `bool`, and have no hash. Inside the package ask with `is None`, never with `or`.
- *Texts.* `repr` says what the object is, its size and place, in one line. An error names the function, the argument and the value, and the call that works (`arguments.py`; other programs' names in `_WORDS` and `_ELSEWHERE`).
- *Kinds of edges* (`Model::edge_type`) follow from the position of the two surfaces, equal up to 1e-9, not from points of the edge, so that a rebuild gives the same names.

## 1. Parameters and expressions
Every number that defines geometry is an `Expr`: a node in a DAG (constant, parameter, arithmetic, functions).
A rebuild copies only the expressions that the shape needs, and a measure evaluates only these (`Needed`): the cost follows the shape and not the model.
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

* *Contacts* (`touches`, `crossing_touch`, `bends_over`, `contact_at`): where two surfaces have a common normal their curve crosses itself, has a cusp or is a point. These places
  are found first, as stationary points of the distance, and become vertices with a known place (`sure`) and known directions of the curves that leave them. A vertex that only lies near one of them, as a seam
  that passes beside it, does not count as the contact itself.
* *March* (`march`): the sense of n1 x n2 along a curve never changes, so a step that lands on the second of two close branches is recognised. Beside a contact the step falls with the distance from the neck.
  `grade` puts points in geometric progression where the curve turns quickly, so that `Eval::edge` and integrals along the edge converge.
* *Rounding* (`noise`, `Eval::edge`): the place of a curve across its direction is known up to rounding divided by the sine of the angle between the surfaces. Where this is more than the curve
  can be interpolated to from its neighbours, it is interpolated (`between`); far from the origin that happens earlier.
  The first piece at a contact is a chord, and its derivative the one of a chord between the vertex and the next point: a jump of the derivative inside a short piece would spoil the integrals.
* *Tolerance* (`Model::near`, `mk_boolean_near`): `tol` = 1e-7 of the size d. Below it entities coincide; curves whose surfaces stay within 20 `tol` of each other can be replaced by a touching face. `m.merged` records
  that something farther apart than rounding was identified. The result is then checked: volumes by inclusion and exclusion within `near` times the smaller area, and 40 points. If this or the operation
  fails, it runs again with 10 and 100 `tol`; such an answer leaves `m.near` > 0, and the binding
  (`told` in `bind.cpp`) warns, whichever operation it was: Booleans, exact fillets and chamfers, offsets with another topology, shells. An exact fillet takes a larger tolerance only after the general method failed too.
  Contacts (`unify.cpp`) and the walls divided by a draft use `mk_boolean` without check: they compare or divide faces, and a failure there is a message.
* *Vertices beside a curve*: a vertex within the tolerance of a surface can be far from the common curve of this surface with one of its faces, if both are nearly parallel. So `onF` says that it lies on the face, and `face_face`
* *Curves beside a contact*: where two surfaces have nearly the same normal, rounding moves the points of their common curve sideways by its size divided by the sine of the angle, and a decision for every point (surfaces or interpolation) gives steps that change with the compiler. `Eval::edge` therefore looks for the whole stretch in which the sine is below 1e-5 (more far from the origin) and replaces it by one smooth curve through points outside of it (`Cross::zones`). It is checked against the surfaces: where the curve turns sharply no such curve fits, and the points of the surfaces hold. At a vertex beside the curve the choice is made once for the whole first piece, by the distance of the surfaces divided by their angle. `run.py --shake=N` changes the last digits of the input: with it such cases show on one computer.
  decides for every pair with the angle between both (10 `tol` times its sine). Where an edge crosses a face near a vertex (`crossed`), this vertex is on the face. `split_faces` orders the edges around a vertex by directions farther away
  if those at the vertex contradict each other. `verification/robust/tips.py` makes such places, a hundred times more often with `--tol=1e-5`.
* *No wrong side*: the faces of one operand between two common curves form a part, and one point decides for all of it. A second point of the part has to agree; if not, a curve is missing, and the operation fails instead of
  answering wrongly.
* *Several solids.* Every solid has its own bit in the sides of a face, so each solid of the first operand is a region of its own for cut and common, and a face stays wherever the regions on its two
  sides differ. Only faces of that solid or of the tools can bound its region; so solids that touch without a shared face (`collect`) do not disturb each other. For fuse (`GF::join`) the connected parts of the
  new material are assembled first; each joins the solid it has a face in common with, by union-find. If this would join two solids that hang together by shared faces, `Ambiguous` is thrown (no `runtime_error`:
  larger tolerances are not tried). `Origins` follows the solids through the passes of `mk_boolean_many`, and `mk_materials` drops the faces between cells of one material. `verification/robust/assemblies.py`
  checks all this with formulas for points, pairs of points and volumes of boxes. OCCT's cells builder has the same choice (take, avoid, material); its `BOPAlgo_BOP` merges the solids of an argument.
* *Bounds before evaluations.* `aside`: a straight edge beside a cylinder or sphere has its largest distance from the axis or centre at an end and its smallest at the foot, a curved edge lies within its sag of its polygon; pairs farther
  apart than the tolerance are not sampled. Closed curves on a plane are searched only on edges of triangles with an end on each side. The box of a piece of a spline face is that of the whole face until it is triangulated. `round_shell`: a closed shell
  on one sphere or torus is the whole of it, and the distance tells the side. `settle` stops when steps of the size of rounding divided by the angle get no smaller, but not beside a contact, where the last steps decide.
* *Edges that lie on a face* (`leaves`). Where the distance of such an edge from the face changes its sign, a common curve can cross it at a small angle. That is asked only if the common curve of the face and a face beside the edge gets farther from the edge
  than the tolerance: the distance divided by the sine of the angle between both faces; or if the distance itself is more than 1e-9 of the size. An interpolated edge, as the moved seam of a sphere, runs up to 1e-10 of the size beside its circle on alternate sides. Each change of the side became a corner, at a place that rounding moved by 1e-7 to 1e-4
  of the size (fmaedge1: 111 of 293 shells). `mk_unify` joins straight edges by what `edge_type` says, not by whether `closed_form` found a line within 8e-15 of the size.
* *Restart* (`Stuck`, `hints`): a curve that ends inside of both faces ends at a contact that was missed. The operation starts again and searches there.
* *Search* (`verification/robust`): `run.py` random pairs of all surfaces (also with OCCT), `gaps.py` surfaces that nearly touch, `fragments.py`, `chains.py` 20 operations one after the other, `rates.py` derivatives against rebuilds.
  Every case is checked with formulas only, and cases that failed once are in `tests/data/robust_boolean.json`.

* *Seams that divide nothing* (`mk_seamless` in `unify.cpp`, called by `Model._seamless` for `fuse` and `cut`, not by the Booleans inside other operations). Where faces of two operands lie in one surface, edges of one go on inside the other, up to cusps of 0 degrees.
  Only faces that the operation made are looked at (their numbers are higher than those of the operands), so a bore in a large plate costs no pass over its edges. An edge stays if an operand had it already as a seam (compared by a point, not by number, as edges get divided),
  if it has a tag, if the tags given to its faces differ (colours are tags; the names that primitives and extrusions give do not count), or if the surfaces differ at two other sets of parameters. The merged face has the tags of both. Sheets keep all edges, as panels meet there.
  A line along which two solids, or two parts of one solid, only touch (a bore tangent to a wall) lies inside of a face and has more than two faces around it. Faces on its two sides are not joined (`Lines`), and where it
  ends inside of a joined face it stays there as a slit (`touched`). Without it the volume is the same, but the faces touch without a common edge and the solid cannot be meshed.
  `mk_unify` merges pieces of equal cylinders and cones of different charts too: a chart is centred by its window, so the new surface is the old one with the window of the group, up to half a turn. Pieces of one half go first, so stacked cylinders give two halves again.
* *Names of box sides* (`mk_cut_names` in `tags.cpp`): a tool's `xmin` to `zmax` are taken off the faces it leaves in a cut. The floor of a pocket had `zmin`, so `open="zmin"` opened it as well. `start`, `end`, `side` and tags of the user stay.

## 5. Meshing and gradients
Topology of the mesh is frozen; node positions are a differentiable map X(p):
* vertex node: X = vertex(p);
* edge node: fixed fraction between the (moving) end parameters of the edge;
* face node: (u,v)(p) = (u,v)_0 + harmonic extension (frozen weights) of the chart displacement of the boundary; X=S(u,v;p);
* solid node: X = X_0 + harmonic extension of the boundary displacement.
dX/dp is the exact derivative of this map, so it can be checked by finite differences of `mesh.morph(p)`.
Forward (dX/dp) and adjoint (dJ/dX -> dJ/dp) products are both provided.
*Sides of a curved edge* (`Mesher::bends`, audit6). A face is divided inside of the straight sides of its edges. A half circle on one side is its diameter, and nodes of the face beside a rim smaller than `min_size` lay beyond
the rim. So an edge has a side for every 120 degrees at least. Triangles of sheets are compared with the normals of the chart before they get their nodes, which costs less than can be measured; those of tetrahedra need no such look, as the
volume of each is known.

### Sizes from the curvature, quadrilaterals and equal sides (`src/mesh.cpp`)
* `least(f)` limits the size that follows from the curvature, not the one that the user gives. The limit depends on the area of the face, because a tenth of the size alone
  made slim cones inaccurate. `explain` compares the number of elements with the one that the size alone needs, and counts the neighbours of fine faces with them.
* **Low elements** (`thorough` in `clean_quads`, `effort=2`). The smoothing looks at shapes only, so small squares cost nothing. Moving nodes to raise the smallest height gave 1 % if no corner got worse, 8 % with
  corners down to 0.4: the connections hold the heights. So all changes of connections are tried at every element below 0.9, and kept if the shapes get better and the smallest height around does not get less.
* **Rounding** (`pieces`). With `rounding="nearest"` the sizes along an edge grow by span / n, span being the integral of 1/h. `firm` is the largest ratio of the size h to the one that curvature or a wall needs,
  so n is at least span `firm` (less the usual 0.15): where the curvature decides, `firm` is 1 and the number is that of "up". Numbers that must be equal are made equal afterwards, by the larger one, as before.
* **Quadrilaterals** (`src/quads.inl`). Before, triangles of twice the size were joined in pairs and all elements halved: every edge had an even number of elements, nothing was aligned, mean scaled Jacobian 0.913 on
  34 faces. Now points are packed along a cross field. The triangulation below them only gives sizes, so in planes it is made with sides 1.7 times as long. The field is a vector of the angle 4t at each node; it
  is spread from the borders and relaxed 60 times, which keeps it parallel to the nearest border. Two triangles that are left walk to each other (`walk_triangles`): a triangle and a quadrilateral are a pentagon,
  which can be divided so that the triangle lies at any side.
  `clean_quads` accepts a change only if the shapes around get better after the nodes have settled; at sharp corners two changes are tried together. `even` solves for the parities of the numbers on the edges, modulo 2.
  Concave elements that stay (`mend_quads`) are divided into two triangles.
  Between the end of a line in a face and a border near it one element fits. Two triangles that walked through this neck could leave elements whose nodes all lie on the line, which `clean_quads` takes for better
  than elements that are turned over, and `drop_flat` finds only flat neighbours. If an element is `lost` in this way, the triangles walk again: not through necks, or in the reverse order; the best result is used. 23 of 4500
  random sheets with ribs had such elements, now none; two triangles stay in some of them.
* **Corners below 45 degrees** (`SHARP` in `clean_quads`, `verification/mesh_quality/floor_webs.py`). Abaqus names an element distorted if the lines of the element meet below 45 or above 135 degrees at an integration point (four in S4, one in S4R: checked element by element). Corners are further off than these points, so a mesh without such corners has no such warning. The repair of poor elements looked only at sines below 0.6, 37 degrees, so all between
  37 and 45 stayed: 39 of 270 elements in a web with holes and ribs at the size 18.95, none at 19.52. Many come from `walk_triangles`: where one element fits between an opening and a border, all its nodes stay, and a triangle that
  walks through moves one side of the whole row by a division. If the finished mesh has such elements, they get other connections, if fewer of them are left. The face keeps the result only if it has fewer of them, no worse
  corner and no smaller height; else changes are tried once more that make nothing around worse. Meshes without such elements are the same, bit for bit. 1200 random webs: 3551 such elements before, 1485 now, none of the meshes
  worse. As Abaqus counts, 736 became 488 for S4 and 244 became 223 for S4R in 1200 others, with one element more in 3 and 2 meshes. What stays are mostly rows between square openings and a border. Other ways for the triangles (around the opening, or the best sum along the way) removed 12 % and doubled the time, so they are not used.
* **Time of quadrilaterals** (`verification/mesh_quality/quads_speed.py`). The points are packed with a grid that finds the neighbours, whose cells have the size of the smallest element. The three auxiliary nodes of the
  triangulation, with the size 1, were counted: in millimetres with elements of 15, a new point looked into 23^3 cells instead of 27, 0.7 ms for each element, and the same part in metres was fast. Now they are left out, and in a plane the cells are squares. The meshes are
  the same, bit for bit. Nothing else grew faster than the number of elements, except the places along the sides of mapped faces, which were added up again for every node.
* **Rows in rings and strips** (`find_strip`, `annulus`). `even` predicts the grid from the places of the nodes before it changes a number, so a face that does not suit costs its neighbours nothing. The added elements go to the edge that is farthest behind the
  division of the opposite side. If both sides have the same number of edges these become one class each. These faces stay in the equations modulo 2, so the free mesh can take over without a triangle if the grid does not hold what was predicted.
  Below a sine of 0.98, or a mean of 0.995, both meshes are made and compared (`better_of`): with ribs that do not stand opposite to each other a grid had 0.957 where the free mesh had 0.990.
* **Equal faces** (`find_equal`). Decided from the nodes on the borders, not from the recipe: a neighbour can divide an edge of one copy. Only plane faces without rows, inner points or a field of sizes, where nothing but the borders and the size decides.
* **Rows** (`lay_rows`). Strips are made before the face is triangulated and their inner borders take the place of the loops, so all else is unchanged. The area in the chart tells whether strips overlap.
* `twins`: the motion must take every vertex, edge and face of one side to a partner. The edges are linked first, over all pairs at once, so a corner of a cube has one origin. A follower gets the
  moved nodes, projected to its own surface, and the elements with the turning sense of its face.

### Solid meshes (`src/tetmesh.cpp`, `tets`, `embed`, `walls` in `src/mesh.cpp`, `src/sweep.inl`)
* Sheets inside a solid are recovered like the surface. After the outside is removed, the mesh is *cut open* along them: adjacency across the sheet is dropped, and a node
  gets one copy for each connected part of its star. All later phases then see ordinary boundary on both sides, and need no special case; the copies are joined at the output.
  Nodes on the rim have one part only. A Steiner point there cannot be pushed to a side, and is contracted along the rim instead. Lines keep a small set of locked edges.
* `embed` finds which free faces, edges and vertices lie in which solid (`Inside`), and vertices that lie in the inside of a face, where a line ends: these become nodes of the face mesh.
* Size inside: `min(h_i + (growth - 1) d_i, inner size)` over the vertices of the tetrahedron that holds the point. The error for each unknown decided the default of 1.25.
* Failures name the triangles that are missing *and* those in their way. If the surface cuts through itself (exact test, sweep along x), no further attempt is made; the size is
  reduced to 0.4 of the triangles around the place, not on the whole face. At most 40 Steiner points for each input edge or triangle: more of them only breed nearly flat tetrahedra.
* Thin walls use the same local size: a line from the middle of each triangle to the opposite face, nearly parallel (25 degrees), whose common edge is further away than two elements.
  The target is twice the thickness, but not below a tenth of the size. It was a fifth: walls of 0.05 of the size then had angles of 9 to 12 degrees and errors in bending of 2.5 % (plate) and 9.6 %
  (half tube), now 0.8 % and 2.0 %, with 1.6 times more elements in 36 thin parts in the same time, since good elements need less improvement. Tried and rejected: three times the thickness (10 to 18 degrees).
  Equal triangles on both sides cannot replace a smaller size: a prism of the width h and height t cut into tetrahedra has angles of at most atan(1.15 t / h), 13 degrees at h = 5 t
  (`verification/mesh_quality/thin.py`, `thin_bending.py`).
* Sweeps: `find_sweep` looks for a target whose edges all lead through 4-sided faces, and takes what is left as source. `arrange` orders them, so that a face gets its mesh once:
  without it a stack of three plates had two meshes on a common face. Sheets are side faces with elements on both sides.
  The faces of a source must hang together and turn by less than 50 degrees at their common edges (`joined`, `turned`). Before, the side of a boss or its far end was taken into the source, and a third of
  the hexahedra of a flange on a tube was inverted without a message. If neighbours collide, `plan` tries the other directions of a solid.
* **Layers** (`divide`) are fractions of the upright edges. They spread over solids with common upright edges, and contradictions are refused.
* **Pyramids** (`pyramids` in `src/mesh.cpp`) are made before the tetrahedra, which see only their four sides. Heights follow the angle between neighbouring faces of the solid; if the tetrahedra fail, all heights are halved, twice or three
  times, before the size is reduced. Tips are frozen in the repair of curved elements. Proof: patch tests in `tests/test_mesh_pyramids.py`, to 1e-10 for constant strain and for quadratic solutions.
* **Parts to sweep** (`mesh.swept_parts`): cuts with whole planes and cylinders of faces, greedy by the number of faces on solids that cannot be swept. The tool is a recorded operation (`_behind_`)
  that measures its face, so derivatives and `rebuild` hold; if the number of faces changes, it refuses. Where these cuts gain nothing, planes through smooth edges that lie together across the solid are tried (`_across_`):
  there one piece of a swept bar goes over into the next. A bent bar is recognised first (`bent`: every corner in a plane square to the path or on an end) and divided at all of these planes; the cylinder of
  one leg helps that leg only and spoiled the rest. Pieces with their seams at different angles have a point of the other piece between two corners of a side: `_along_` draws a line or arc from it to the
  other end, moved as an edge of the side is, and repeats this until all pieces have the same points. A thickened sheet whose ends cannot be joined to one face each (a deformed tube) gets walls between the
  edges of its two sides (`_walls_`, `mk_divide`): Coons patches on the edges of the solid itself, so no surface is cut with a nearly equal one.
* **Two sides of a wall** (`carried` in `src/sweep.inl`). The nodes of the target face follow in its chart from the outline. If a linear map takes the outline of the source into it within 5 %, only the remainder is
  carried over this way; before, the nodes of a torus or spline slid sideways, by more than the thickness of a thin wall.
* **No vertex that no part needs** (`GF::idle` in `src/boolean.cpp`). A cylinder and a torus that continue each other cross in a second curve, which meets their common circle at two points and leaves it on
  each side into one of the faces only. A vertex found there is dropped if all edges through it run on together, and no common curve of any two faces leaves it into both. If the operation fails after that, it
  starts again with all vertices.
* **Quadratic elements next to curved surfaces** (`src/curved.cpp`). The linear mesh is good; bending its surface edges can flatten or invert elements. With straight inner edges and the bend
  `b_ij` of the mid-side node off the chord, the derivatives at the barycentric point L are the edges of the straight tetrahedron `x_i + 4 sum_j L_j b_ij`. The measure is the smallest sine of a
  dihedral angle in these tetrahedra at the ten nodes and the centre; elements below sin 18 degrees are treated by removal of edges and faces, motion of inner nodes and new inner nodes. The surface, sheets
  and lines stay. The predecessor stopped as soon as the shape 6 sqrt(2) V / l^3 reached 0.05, had no flips, and left angles of 2 degrees: 260 instead of 155 MPa at one node of the fan blade.
  Tried and rejected: the shape as measure (punishes the long elements that a slim tip needs; 0.3 degrees left there), a sum that is steep at zero (spoils neighbours of elements that cannot be saved),
  flips of the surface triangles at tips (worse tetrahedra). The same measure in two dimensions repairs triangles whose corner a bent side of the face closes (`mend_corners`).
  What stays: a fillet that ends in a plane next to a face in the same plane makes a face with cusps, whose elements have a ratio of Jacobians of 33 at any size. Benchmark: `verification/mesh_quality`.
* **Default options on usual parts** (`verification/mesh_quality/usual.py`, 67 solids, `tests/test_mesh_default.py`). A shaft with a small fillet had angles of 4 degrees, or no mesh within a minute. Causes:
  - `across`: the size grew along edges and through the nodes of a face, but not from one edge of a face to the other. A ring beside a fillet had 0.9 inside and 8 outside, 2.5 apart.
  - `open_up`: in a part of revolution hundreds of nodes lie on one empty sphere. The Delaunay mesh of the surface nodes has flat fans there, whose centres lie anywhere, and every later node finds its
    cavity blocked. A node in the middle of each sphere above seven times the size, put in *before* the surface is recovered, replaces the fan. It is so far away that no surface triangle depends on it.
    Tried and rejected: postponing the flat tetrahedra, flips between the rounds of refinement, fewer flips before it (all better on some sizes and worse on others).
  - `dig` gave its node the smallest size of the corners, and so a fine layer through the shaft; it is the size that grows from them now.
  - Relaxation weighs each tetrahedron with its volume over the square of the wanted size, and flips may lower the worst quality down to 25 degrees for a better mean: 1.5 degrees in the mean.
  - Few inverted quadratic elements get smaller elements around them (`spots`), not everywhere. No side is made straight for the sake of flat elements.
  - Cusps (`find_cusps`). Two sides of a surface triangle with one tangent, as at the end of a foot fillet, make a tangent tetrahedron of angle zero whatever the shape. As the smallest value it hid
    what happened to the rest of the element, whose straight angles fell from 20 to 2 degrees unnoticed. The corner is left out as long as it is positive, and the straight angles count in its place.
    Tried and rejected: straight angles for all elements (thin trailing edges got worse).
  - `closed_sides` finds triangles that bent sides close before the tetrahedra are made, so the solid is not meshed twice. If more close with smaller sizes, these are taken back. No
    mesh is made again for elements at an angle of zero (`_hopeless`). Quadratic meshes take 1.5 times the time of linear ones in the median, 3.4 at most (13 before).
  - `slide`: nodes inside a face move in its tangent plane by the same search as inner nodes, and are put back on the surface. At a sharp edge the two faces are meshed one by one, so where their nodes lie opposite
    to each other was chance. A triangle may get as narrow as 1.8 times the sine of the flattest tetrahedron, no more: narrow triangles limit good tetrahedra. In quadratic meshes nodes
    beside tetrahedra lower than five times the arcs stay; without this 6 % more elements in gaps got straight sides. At least one element for each segment has the angle of the edge.
    With segments as long as the triangles, the next two have at most 4/3 of it: three elements under 20 degrees on each segment of an edge of 8 to 12 degrees. We have 9 to 10 at 8 degrees and 3 to 4 at 12.
  - Sizes at thin walls are searched in levels of equal size. Attempts end if the same triangles fail twice or if smaller elements fail in more places: such faces cross.
* **Several processors** (`src/parallel.hpp`). Faces are triangulated side by side; nodes are numbered afterwards in the order of the faces. A face must not use an inner edge between two nodes that an
  earlier face uses, so it notes what it asked, and is made again if an answer has changed when its turn comes. The mesh is therefore the same for any number of threads. `OMP_NUM_THREADS` gives
  the number, at most 4 without it; WebAssembly without threads runs the plain loop. What the model computes on first use (`warm`) must be there before the threads start.
* **Edges that touch in the chart of a face** (`src/untangle.inl`). Two edges with a common tangent are nearer to each other than their polygons are to them, at any size: the gap falls as fast as the
  height of the arcs. A smaller size never helped, and most refusals of random parts had this cause. If the triangulation of a face fails, the ends of the segments that cross are projected to the other edge, and its
  nearest node moves there, or a new one is made. Two arcs over the same span keep their order. The divisions found are kept for the next attempt (`given`); ordinary parts never come here.
* **Contacts** (`embed`, `src/contact.inl`). A vertex of the solid that lies in the inside of another face becomes a node of its mesh, as the ends of embedded lines did before. Two faces can also touch inside both,
  without a vertex or an edge there. When the tetrahedra fail, Newton's method looks from the triangles concerned for places with a common tangent plane. A point becomes one node of both faces, with a
  ring of twelve triangles at opposite places in both; a line of contact is followed to the edges of the faces. The shared node belongs to the face with the smaller number: `positions` places
  that face first, and `mesh_adjoint` goes through the faces backwards. An edge that touches the inside of a face gives a node of both (`edge_contacts`).
* **Opposite triangulations** (`src/oppose.inl`). Two faces that leave a common edge at the angle zero to the same side are nearer to each other than the height of the chords, l^2 k / 8, up to a distance from the edge
  that grows with l: no size helps. Two graphs over the same triangulation cannot cross, so the second face takes over the triangles of the first wherever the gap is below 0.3 of the element. Edges get opposite
  nodes before. Only pairs that failed are treated (`nearly`), contacts first: these need common nodes. Tried and rejected: common nodes where the gap is zero in floating point (doubled triangles).
* **Rounding.** Sizes are compared without their last digits (`coarse_key`), and a side with equal halves is not bisected further. `verification/speed/rounding.py` compares two builds: with fused
  multiplication 2 of 24 meshes have the same elements and 6 the same surface (0 before). The tetrahedra still depend on it; all are valid. `split` leaves a side alone if its middle lies on the opposite corner.
* **Fields and walls.** `field` is evaluated once on a grid (`SizeField`), since a Python function cannot be called from several threads. `through` uses the search for thin walls with another ratio. Elements of 1/n of the thickness are not n layers: most sides
  still joined both faces at n = 2. A side may cross less than n / (n - 1) layers (`too_far`), so n - 1 sides never reach across. Sides that cross more get a node at the height of a layer before the refinement,
  flips must not make new ones, and what is left is divided at the end. The surface triangles of the narrow faces at the rim are not changed.
* **Straight sides** (`FEMesh._straighten`). In a cusp the height of an arc is larger than the gap, so a quadratic element is inverted at any size. After the attempts with a smaller angle, the mid-side nodes of the
  elements that are still inverted go to the middle of their straight sides, with the mean of the derivatives of the ends (`avg`). A warning gives number, distance and place; `straight=False` switches it off.
* Tetrahedra, curved elements and the weights of the harmonic extension are made for several solids side by side. `fill` only reads the mesh and `put` adds nodes in the order of the solids. Before, the curved step
  copied the bends of the whole model for each solid. `verification/speed/threads.py` compares all bits for 1, 2, 4 and 7 threads.
* Speed: qualities are kept for each tetrahedron, and vertices and tetrahedra are put in the order of a space-filling curve before the improvement.
* **Threads inside one solid** (`in_parts`). A solid with more than 100 000 tetrahedra is cut into boxes with equal work. A thread takes a box with its nodes and tetrahedra out as a small mesh of its own;
  the tetrahedra that cross a side stay as they are. The boxes of the next turn have their sides elsewhere, so after four turns only few places have not been free, and a last pass over the whole mesh
  treats them. The number of boxes follows from the number of tetrahedra and not from the threads, and the parts are put back in their order: the mesh is the same for any number of threads. Delaunay
  insertion after the first tenth of the nodes, refinement and improvement work like this. The recovery of the surface does not.
* **Less work in one thread.** A flip or a ring that failed is not tried again before a neighbour changes (`tried`). Circumspheres are kept (`ball`). A new node fills its cavity through a table of its edges instead
  of a search. The refinement takes the worst elements from lists by classes of size, not from a queue. Four triangles of a star are evaluated side by side (`least_quality`), with the same bits as one by one.
* **Motion of the nodes.** The system of the harmonic extension is solved by conjugate gradients, from 1000 unknowns on with algebraic multigrid by smoothed aggregation as preconditioner
  [Vanek, Mandel, Brezina 1996] (`src/multigrid.hpp`). The iterations hardly grow with the mesh. The levels are kept with the mesh, and only columns that are not zero are solved.
* Work inside work divides the threads (`share`): two solids on eight threads use four each.
* **Triangulation of many points** (`Tri2::build`). In one sweep over the face each new point flipped the long triangles of the front again, 21 flips for each of 2000 points. More than 1000 points are now inserted
  in rounds, each four times as large as the last [Amenta, Choi, Rote 2003]: 3 flips. A long segment that crosses more than 32 triangles is recovered in one walk along it (`shorten`), before with a new search
  after each flip.

## 6. Verification
OCCT (mass properties, topology counts, distances), Gmsh (mesh quality/size), ESP (`ocsmSetVelD` /
`EG_tessMassProps` / configuration sensitivities), finite differences, and closed-form volumes/areas/derivatives.

## General fillets (`src/fillet.cpp`)
A ball of radius r touches both faces of the edge. Its centre is an implicit vertex: the intersection of the two faces moved by
r with a section plane, or, where the chain crosses a smooth seam, with the wall of normals along the seam. The circular
sections (contact points, tangent intersection, weight) are expressions of the centre, so parameter derivatives are exact.
A rational surface of degree 9 x 2 interpolates the sections, with the arc length of the path of the centres as parameter; their number is
increased until the error halfway between them is below 1e-9 of the size, and once more for the derivatives. The path is followed once, and its
centres are kept as starts for the sections; feet on simple surfaces have closed formulas. Only pieces with a large error are divided, so the nose of an
aerofoil does not cost sections elsewhere. Two crossing cylinders take 4.4 ms this way (before 26, OCCT 5.4 with an error of 9e-7). NURBS faces are continued
past their boundary (the same polynomials) where the ball rolls on, and the blend gets a break where a contact point crosses a knot of a face. For a variable radius the section is the
characteristic circle of the envelope, which keeps the blend tangent to both faces. The neighbouring faces are trimmed
directly along the contact curves; a Boolean would have to intersect surfaces that are tangent to each other.
- **Steps of the path.** A step that turns too much is divided, and all its parts are kept as places: `place_at` makes one step of fourth order from the nearest place. A long first step at the nose of an
  aerofoil, kept as one place, put errors of 1e-5 into the sections, and the surface could not follow them ("could not be represented accurately enough").
- **Side of the blend.** The sign of the new face comes from the ball and the surface at the same section (`Blend::um`); with crowded sections the middle one is far from the middle of the edge.
- **Sharp trailing edges.** Two blends around a corner with the angle w between the walls meet at r / sin(w / 2) from it. The walls are continued so far (`reach_on`, at most 40 r) without a break. A chain may
  start and end at that corner. Checked by the formula for the parallel curves of a convex outline, `tests/test_blend_choice.py`: 1e-8.
- **One wall on both sides of a trailing edge** (`rolled_on`, `one_way`). Where a spline wall runs around a blunt trailing edge, its continuations past both ends of the edge cross each other behind it, and the nearest point of the
  wall is on the wrong one: refused before as "too large for the curvature" of the nose. After a failure at such a corner every end gets a surface of its own (`straightened_surface`), which goes on along the tangents past this end only; `pick` takes the end
  by the ray of the centres that is nearer. A thin rod as end face (a rounded trailing edge) is entered and left between two samples: the blend goes on past the section through the corner, and `mitre` looks again next to it.
- **Seams of faces of revolution** (`SeamMerge::wide`). Both halves of a torus end at a seam that means nothing for the part. A blade across a hub fillet that crosses it had to end its contact line on the short piece of the seam. After a failure
  the halves are joined up to three quarters of a turn, and the circles beside them (`mk_joined`), and the blend is tried again; a second refusal gives its own reason.
- **Floor radius above the corner radius** (`runs_out`, `small_corners`). A pocket with the corners R3 and the floor R5: no ball of 5 touches the corner. The result is that of the order floor first, then the corners: the ball of 3 rolls down the corner and on along the
  edge between the two floor blends, until it touches the floor. There the blend ends in a point (`Node::rest`): the two surfaces of the centres touch each other, so the direction of the path is interpolated between two places at both sides of it. If the corners exist already,
  `small_corners` takes them away after a failure (cylinders, cones, and splines whose sections are arcs; both walls tangent for all parameter values), makes the blend, and rolls every corner again with its own radius; the rest of the corner keeps its old surface.
  Checked against an integral over the set of the centres (`tests/test_blends11.py`: 2e-5 of 6e4) and by a part and its complement (1e-12). OCCT closes these corners with a free patch: 4.5 and 2.2 more than the ball leaves for R5 and R4, and 0.95 and 1.4 more in the other order.
- **Two crossings close together** (`crossing`, `mitre`). A thin rounded edge is cut twice by the continued wall, 0.1 r apart or less. The crossing nearer to the corner, or on the edge that stays sharp, is the right one; the other one was taken for some radii (refused, or an endless search).
- **Messages.** `blend_room` runs only after a failure. It looks for the two edges of a face that are closest in proportion to what their blends need, r tan(angle / 2) or the distance of the chamfer. Left out are edges whose blends grow away from each other, and a neighbour that a seam divides.
Where three filleted edges meet, the ball touches all three faces; the blends end at its great arcs and the corner is that sphere. Where
two meet and the third edge stays sharp, both blends are rolled on until they cross, and end at their intersection curve. If they
reach the sharp edge at different points (a drafted boss, a wing root), the edge ends at the farther one, and the face with the nearer contact curve
continues along the other blend until the two blends meet. At zero draft both points coincide; the shape is still differentiable, but the contact
curves and the shared vertex move at different speeds, so the outlines are closed to first order in the integrals (`face_int`). A convex solid with all edges
rounded has an exact volume by Steiner's formula, used in the tests; OCCT differs from it by 6e-6 on a cut cone.

**Varying radius.** The radius belongs to the position x of the ball centre, r = r(x). A ball that touches three faces then has one radius, and
blends that meet share it. Numerically r and x are solved together; in the expressions one Newton step from the solution gives r with its
exact first derivative. The interpolated surface is compared with the envelope halfway between the sections; checking only the distance to the faces let
errors of 1e-7 in the volume pass. A law through points is a cubic in every interval, so the surface has a break at each point. The section there stays in the plane of
that point when the parameters change, and the others follow by interpolation. The foot of the centre on a NURBS face is differentiated on the offset surface
through the centre: Gauss-Newton is exact only for points on the surface.

**Corners.** Where one of three edges is concave and two are convex, or the reverse, that edge is filleted first; its end is an arc, and the others run on along it as
a smooth chain (`stages`). `varied` moves all parameters a little and tells if one ball touches all faces always, or only at the current values.

**Corners without a common ball** (`src/hole.cpp`). Every blend ends some way before the corner, behind the crossings of its contact lines with those of the next edges. On
every face a cubic with the handles of a circular arc, projected onto the face, joins the two contact curves. The hole has two sides per edge. Lines from the
middles of the sides to a centre divide it into one four-sided face per corner of the hole, each a Coons surface of its borders and the derivatives across them. The derivative across a side lies in
the tangent plane of the neighbour; at the centre the lines are arranged like the axes of a regular star, which makes the faces join without a kink.
Everything is a closed formula of the borders. A Gordon or energy surface would need a system of equations whose folds cannot be foreseen. If the patch folds, the derivatives at the centre and across the middles of the sides are multiplied by 0.7 or 0.5; with less than that most folds turn into creases (radii of 1/1000 of the hole, which `check()` accepts), so a radius below 1/100 is refused (`creased`). `info` has the measured
position error and angles. The sides are interpolated, so the angle is not zero but at most 9.4e-9 in 108 random corners. If the choice between ball and patch is made at a parameter value where a ball just fits, the patch is
taken, because the ball would be lost with the next change.

**Several radii** (`mk_fillets`). Edges whose blends touch go into one call of the general method with a radius per edge (`law_of`), the others into calls of their own, so
exact surfaces stay exact. A corner of three edges of one sign with one larger radius is made in two stages, as a cutter would: first the large blend, then the small ones around
its end. Any other corner with different radii gets a patch.

**Ends across several faces** (`beyond`, `closed_fan`). At a corner of more than three edges a blend may end on several faces. The end curve is followed over the
fan of faces around the corner, and divided at the sharp edges it crosses.

**Some edges of a corner stay sharp** (`with_tools`). Every blend is a wedge with a rounded edge that goes on past the corner; the result is the intersection of all, cut with the Boolean
of the tools. No patch is needed, and every point of a blend is touched by a ball. The contact lines are tangent to the blends, so vertices that the Boolean defines there by two tangent surfaces
have wrong derivatives; `on_contacts` defines them again by the lines themselves. If two contact lines cross at a few thousandths of a radian (two opposite edges of a flat tip with four), the vertices
are still badly conditioned and `degenerate_parameters` reports them. `verification/blends/roof_rays.py` adds up vertical rays without a kernel: the volumes agree to 1e-8. OCCT closes these corners with a patch.

**Seams of one surface** (`or_merged`). A blend that fails is tried again with the seams between coplanar or equal faces removed within three radii of the edges (`mk_unify` with `SeamMerge`).
Only then, so no other part becomes slower or loses its faces; if it fails again, the first message is given.

The check needs no other kernel (`verification/blends/corners.py`): the part and its complement in a box have the same edges with opposite signs, so their blends are the same surface and
the volumes add up to the box. structCAD makes 108 of 120 random corners, refuses 12 (the patch would fold) and holds the sum to 1e-13; OCCT 8.0.1 makes 107, of which 78 miss it by more than
1e-8 and the worst by 2.7e-2 (`compare_corners.py`).

`Filleter::result` looks at the outlines of the new faces in the chart: none crosses itself, each keeps its turning sense, and holes stay inside the
first outline and outside of each other. This took two thirds of the time while the faces were triangulated for it.

## Blends in place (`src/local.cpp`)
Fillets and chamfers with exact surfaces change the topology next to the edge and nothing else: the two faces end at the contact curves, a cylinder,
torus, plane or cone takes the place of the edge, and all other entities keep their numbers. The time is linear in the number of edges.
1. `classify` finds how every end of an edge closes: at a plane across it, on a blend that runs on smoothly (seams end at the contact point), at a
   mitre with one other blend, or at a corner of three (sphere or plane), all convex or all concave. A neighbouring edge usually becomes shorter; at an inner corner
   it becomes longer. An added blend whose end lies in the plane of two faces, as at the feet of a rib as long as its plate, gets an end face of its own.
   At any other face across the edge (`Curved`) the contact curves end where they meet that face, and the end of the blend is the intersection of both surfaces, started from
   sections through the edge. If the face has a seam there, the contact curves may end beyond it: the seam gets shorter or longer and the end curve is divided (`over`, `on_seam`).
   Two blends of which one is circular meet in a curve that is not plane (`Bent`).
   Where the blend has the radius of the corners of its outline, as at the floor of a pocket cut with a ball mill, the torus of the corner is a sphere that touches the floor in a
   point (`Arm::tip`). Both contact lines of the floor end there, and the straight blends beside it lie in separate cones about it. This needs one expression for both radii.
   Two fillets always touch each other at the end of their mitre on the common face. If the edges meet at a few degrees only, the curve is badly conditioned next to that
   point: `Eval::edge` keeps the weak direction for derivatives between exact surfaces, else they are wrong by up to 1e-4 at 2.5 degrees.
2. `free_space` covers the space between the edge and its blend with convex prisms (24 for a half circle) and asks box trees of edges, faces and blends if
   anything comes into it. At curved ends the prisms reach from the first to the last section that the end touches, and only the entities of the end itself may lie between
   these two. Conditions that must hold for all parameter values (end plane normal to the edge, common axis) are
   evaluated once with derivatives, for all edges together.
3. `build` makes the new entities. The ends of fillets at mitres and oblique planes are explicit ellipses, which have exact derivatives.

Edges that share a corner succeed or fail together. The others go on to the older ways: tools and a Boolean (`with_tools` in `src/blend.cpp`), then
the general method. The tools refuse inner corners, where they left a gap or cut too far, and ends that do not reach the face across the edge, where they
left ledges of up to 1e-3. In one call exact and general edges can be mixed (`exact_first`), and a general blend is compared with all faces it does not
touch (`alone`). A blend may run through a face that two solids share (the end is a smooth joint of two blends); one that would change such a face otherwise is refused. `touching` compares the velocities of contact curves
that touch each other or an edge of the face now; the surfaces are tangent there, so the velocities of the result do not show it. `verification/blends` compares random parts with
the general method, OCCT and other checkouts; `cases_sc.py --large` makes most blends collide.
`typical.py` has 81 requests as structural parts need them, for structCAD and OCCT, with volumes from formulas or integrals where possible; `typical_balls.py` checks the definition of the rolling ball
without a kernel; `typical.md` is the table of both programs.

## Blends next to features (`src/recess.cpp`)
`over_features` runs after a blend has failed, or first if a feature divides the edge. A feature is found from the faces next to the edges (`Around::grow`): faces up to closed outlines inside their
neighbours, or faces joined at concave edges with only convex borders (pockets, slots, grooves), or the reverse (bosses, ribs). `mk_without` takes it away, the blend is made, and the volume of the feature is cut or
added again. That volume consists of its own faces and lids on the neighbours (`lidded`), or is a Boolean difference. `mk_offset` moves the lids on the faces that carry the blend outwards by the height of
the blend, so the walls go on with their own surfaces. A lid is never left flush: the blend is tangent to that plane. The continued volume may not cut the original solid.
- **What was wrong before.** The tools of `blend.cpp` filled part of a hole near a foot (11 of 600 random parts had errors of these kinds without a message, up to 3e-4 of the volume), the blends of the pieces of a divided edge left ledges below a notch that is less deep
  than the radius, and the Boolean lost slivers where the rim of a hole comes over the contact line by less than a few hundredths. `with_tools` now says that a piece of a tool is left, `no_ledge` looks at the ends, and
  `clear_of_edges` sends every case with a changed curved edge to `over_features`.
- **Faces that a feature divided** (`Reshape::mend`, `close` in `src/reshape.cpp`). The runs of the outlines around an opening are the corners of a polygon. Two of one surface are the pieces of one face: they grow together and divide the polygon
  into two smaller ones. Two runs are closed by an edge, more by corners of three surfaces. The two halves of a cylinder whose seam was taken away get a new one in the gap. An edge that closes a gap takes the short way; only if that gives no sound
  outline it follows the outline of the gap (`round_about`). A guess from the outline alone changed with 1e-13 of the input.
- **Corners that are left over** (`mk_joined`). Where a feature is gone, edges of one curve that nothing divides become one. Such a corner became a seam of the blend, and an outline of the feature beside it left a neck of 8.6e-5 (part 661831), which `check()` reported rightly.
- **Features that hang together** (`Around::widen`): a counterbore and its bore, two holes that meet. If one alone cannot be taken away, its neighbours of the same kind go with it. If only some pieces of a divided edge were chosen, the feature stays.
- **Lids one at a time.** If all lids cannot be moved together, as at the re-entrant edge between a floor and a boss, each is moved alone. `overhang` looks for a face on the surface of a lid that is turned round: then part of the blend stayed above the opening, and the blend is refused. `covered` does the same for the tools.
- **Holes as whole cylinders** (`bores`). Where the offset cannot continue the walls, as for an inclined hole that leaves the plate and cuts the wall beside it, the hole is cut again as a cylinder through the whole solid, or from its flat floor on. Only if these
  cylinders cut nothing else and contain the whole recess. This was the cause of nearly all refusals of `features.py` (24 of 2001 parts, now none).
- **Checks.** `verification/blends/features.py`: random parts against a rule for points without a kernel, and against the volume of the other order.

## Fillets wider than the face beside the edge (`python/structcad/cliff.py`)
Runs only after the ordinary blends have failed, so other fillets cost nothing more. If the contact line would lie beyond the far edge of a face and this edge bends away from the ball (step, boss, pocket or flange lower or narrower than the radius), the ball rolls
on the edge: the blend is an exact cylinder or torus through it, tangent to the other face only. The wedge between edge and ball is extruded or turned, and added or cut. Accepted only if the wedge closes at both ends, lies wholly outside (or inside) of the solid, and
the path of the centre keeps the distance r from all other faces. If the far edge bends towards the ball (chamfer), `swallow` removes the narrow face, blends the edge of its neighbours, and accepts a result that lies on one side of the original.
`Model.covered` finds faces of which a blend of the general method left nothing although only one of their edges was blended: that blend was clipped by the next face and touched nothing there (a counterbore floor, a chamfered rim: wrong without a message before).
Straight edges between planes and full circles between coaxial planes, cylinders and cones only. `_underside` refuses blends that hang over the border of a face (a low boss near the side of its plate was made so before). `verification/blends/larger.py`, `larger_occ.py`.

**Boss near the side of its plate** (`src/roll.cpp`, `rolled`). The contact line of the foot leaves the plate beside a straight edge. The ball rolls on over the edge, a round or a chamfer, and onto the face behind it. All these faces run along the edge, so the centre
has a closed formula: in the section across the edge it stays at the distance r from the profile, and its distance from the axis of the boss is R + r (a linear function of the height for a cone). The pieces are rational surfaces of degree 9 x 2 as in
`fillet.cpp`, and tori between them. The faces are trimmed directly; two sides at once can divide the top of the plate. A boss that touches the side gives a blend that ends in a point. If the sides are tangent to the boss at both ends of its foot, as on a lever, the foot is an arc between two such points, and each side counts only where the plate lies. The distance of the solid from the path of the centre is
measured before the result is accepted. Refused, with the largest radius that stays on the face: curved edges, the corner of the plate, other things in the space of the blend, a boss lower than the blend, a boss that nearly touches the side (gap below about 1e-3).
`verification/blends/rolled.py`: ball rule by distance formulas, and an integral for the volume.

**Arcs beside a flat** (`whole_ring`). Where a flat cuts a rim, or a round recess is open to one side, the contact line can pass behind the plane, so the blend has no end in the usual sense. The space of the full circle is made, and its parts at the arc are cut or
added, up to that plane. The ball must rest on both faces all along the arc, and the area may change only by that of the blend. OCCT closes these with a free patch and calls it valid: up to 0.03 away from the ball at radii of 0.25 to 0.66.

## Offsets that sweep whole features (`python/structcad/swept.py`)
With sharp joints an offset inwards by d of a solid with a boss all of whose points are nearer than d to its surface is the offset without the boss; the same for holes outwards. After a failure such features are removed first. The vertices of the result must keep the distance d from the original.

## Operations on a small part of a large solid (`src/apart.cpp`)
A Boolean with one small tool, and blends of a few edges, need only their surroundings. `Apart::take` divides the shell at the inner outlines of plane faces: what hangs on such an outline, a bore, a pocket or a boss, is a part of its own. Parts whose box is away from the
operation are taken off, and their outlines leave the plane faces; what is left is closed and is the same solid near the tool, because a tool that touches neither the faces nor the lids of a part, nor lies in its box, is outside of it. `back` gives the outlines to the
pieces of their faces (by surface, and by a point if there are several) and puts the faces back in the order of `GF::shells`. The tolerance is that of the whole solid. If two solids come out, if surfaces were merged, or anything fails, all is done again with the whole solid.
What remains per operation is one pass over the edges. Only outlines in plane faces count, so holes in a cylinder still cost the whole solid. For blends, `inside` asks whether all new edges lie in the box that decided. `verification/robust/one_by_one.py`: random tools against their equations.

## Chamfers (`mk_chamfer` in `src/fillet.cpp`)
The machinery of the fillets, with sections in the planes normal to the edge at G: the contact points are implicit vertices of the face, that plane and the
sphere of radius d around G. The distance is the chord, as in OCCT (found by experiment, to 1e-5). With an angle, the
second contact point lies on the line that leaves the first one at this angle to the tangent plane of the face. The surface is a plane or cone if the sections
are straight or coaxial for varied parameters too, else a ruled B-spline. At a corner of three chamfers the plane goes through the three crossings of the
contact curves. `verification/reference/chamfers.py` integrates the definition without a CAD kernel.
Several distances (`mk_chamfers`): one set after the other, the larger distances first, because a small chamfer ends within the face of a larger one. The order does not change the result where a corner has only
convex edges and one of them stays sharp, since the chamfers are then intersections with half-spaces; other corners with different distances are refused.

## Draft (`src/draft.cpp`)
A drafted wall is the surface of constant slope through its neutral curve, S(u, h) = c(u) + h (d - tan(angle) m(u)), with m normal to d and chosen so that
the wall is tangent to c (`level_of`; equations in the docstring): a plane, a circular cone, or a ruled spline of degree 9. A cylinder is stored as a cone of slope zero, so the
derivative is valid at an angle of zero too. The topology is kept: vertices are intersections of the new surfaces, and edges are built again between them.
- **Neutral curve.** Exact for spheres and tori about d (circle), for cylinders and cones about d with an oblique plane (ellipse) and for extruded splines. Of any other face
  it is followed numerically, and its interpolation points become vertices on the face, the neutral plane and a plane normal to the curve. A plane normal to a chord would
  give the points a speed along the curve that jumps where the chord changes: right shapes, but derivatives wrong by 1e-6.
- **Seams between smooth walls** become rulings through their point on the neutral plane. Seams at a constant height keep it (`levels`): both walls get one surface.
- **Seams in a plane**, as between the tops of crossing ribs, are no constraint where three other faces fix their end: the corner moves off the old line, and the seam becomes the line between its new ends.
- **Faces around the direction in one piece** (`Cutter::rings`) are found by the turns of the normal along their outlines, for all surfaces, and divided by a plane along the direction.
  Where the neutral curve is not level it could cross the seam at the equator of a sphere or torus, so zones of one surface are joined before (`join`, `arcs`).
- **Parting surfaces.** `Cutter::cut` divides a sheet of the walls alone by the parting surface, with the Boolean, and gives the neighbours the pieces of their edges; faces that are no walls keep their
  numbers. Every wall gets a `Rule`: angle, direction, neutral plane or surface, and its edges on the parting line. With `other` the pieces below the line get the other
  angle and the direction -d; the edges and vertices of the line stay, since both new walls contain them. Without it the walls stay whole and only the line is used,
  as the start of the neutral curve. A flat wall that meets a curved surface in a straight line for all parameter values is turned about it as about a plane.
- **Corners of the parting line** (`divide`). A plane through the corner, the direction and the normal of the wall divides the wall before the parting surface does. The edge between the parts lies in
  one smooth surface before and is a ridge or valley afterwards, the intersection of the two new walls; it is kept in `ridge`, since its smoothness cannot be seen from the old faces. If the parting
  line only passes from one smooth surface to the next (`bends`), the edge stays a seam. At the angle zero both parts are one plane and their edge is undefined: refused, except for the number 0.
  `verification/blends/drafts.py` integrates 240 random drafts without a kernel: volumes agree to 1e-14, derivatives to 3e-10. OCCT makes 60 of them,
  if divided solids are cut and drafted in two parts, and agrees except for one with an angle near zero, which it takes as zero (1e-6).
- **Continuation.** Walls are continued past their outline only next to sharp upright edges. A long continuation of a spline curls and comes back, and the closest
  point may then lie on the wrong branch.
- **Convex solids** need no winding numbers: if all points of the boundary are on the inner side of every plane, cylinder and cone, the boundary is that of a convex body.
- **Refused:** vanishing or reversed edges, outlines that cross, a slope beyond the curvature of the profile, and walls that run into each other, found by the
  winding number of points next to the new walls (not next to outlines, where the triangles of the neighbours are too coarse).
- **OCCT 8.0.1** (`verification/occt/draft_*.py`) agrees for planes, cylinders and cones, and throws an exception for spheres, tori, splines and oblique neutral planes of cylinders.
  These cases are compared with an integration of the definition by Fourier series (`tests/test_draft.py`).

## Knots that depend on the design (`Interp` in `src/interp.hpp`)
Interpolating splines and lofts place their parameters by distances, which change with the design. Stored knots are plain numbers, so
such splines are solved with the knots as expressions and stored in Bezier form: the control points carry the whole dependence.
Any other quantity taken by value while a shape is built (a length, an angle, a scale) must likewise not influence the shape, or be an expression.

## Sweeps (`src/sweep.cpp`)
The path is a chain of pieces (line, arc, spline). Pieces where the section only moves are exact: lines are extruded, arcs revolved. All others are
interpolated by Bezier surfaces of degree 9 through ten sections; a piece whose error between the sections exceeds 1e-11 of the path length is halved, up to
seven times, and more than 1e-8 is refused. A placement of the section is a similarity made of a frame and laws. Frames: double
reflections (minimal), curvature vector (Frenet), a direction kept in the section (upright), pure translation (fixed), direction to a guide. The laws
are splines over the fraction of the path length, which is an integral over the path with its limits as expressions. For a closed path the
angle between the first and the last frame is measured and distributed over the length.

Kinks. With the same rigid section on both sides the two trajectories of a section point are plane curves. If they lie in the
plane of the kink they meet, and the locus is the mitre: the bisecting plane between lines; next to an arc, with the offset u from the path, unit
normals n_i and curvatures k_i, the solution of n_i.x - k_i |x|^2 / 2 = u - k_i u^2 / 2 for i = 1, 2, one quadratic equation. Next to splines, or out of
the plane of an arc, the ends are trimmed by a Newton iteration with first order exact expressions, and the outer side is continued along
straight extensions. In space the trajectories pass each other; the walls themselves are intersected, which gives one closed curve only for sections
without corners. Twist and scale stand still over the length of a mitre: otherwise the walls next to a kink would be nearly, but not quite, the
same, which no intersection can resolve. Round corners revolve the outer part of the section about the axis of the kink. No Booleans are used.

## Lofts (`src/loft.cpp`)
`match()` gives all sections the same pieces: it reverses rings that run the other way, pairs holes by position, turns full circles, and cuts edges at
the length fractions of the corners of the others. The fractions are expressions. If two corners correspond only for the current parameters, the
loft is refused. A section that is a point or an edge becomes pieces of zero length, so faces with three sides appear; a circle and a point on its axis
give an `Apex` surface. Across the sections `Across` (`src/interp.hpp`) solves the C2 cubic spline with free, given or periodic ends in expressions.
Slopes tangent to a neighbour are fields along the edge: in the tangent plane of the face, and at a corner along the line that both tangent
planes share.

A closed spline is the periodic cubic one (`Across` in `src/interp.hpp`, the cyclic system that closed lofts and sweeps use): C2 at every point. Its slopes at two points give the two
edges, each interpolated between them, which is the same curve with simple knots. Until December 2026 the slopes there were central differences: a jump of curvature, and 5e-4 of the volume
of a cam. If the joints of two sections lie at different shares of the length, the loft has a small corner there, and no fillet
crosses it. `align_joints` divides the parts of the other sections at the share of the first one.
The weights of an arc have a slope at its ends and quarters, with opposite signs on the two sides, which made a corner of up to 7 degrees when blended with other weights. `level` multiplies coordinates
and weights by one polynomial (1, 1 + s / 2, 1 in Bernstein form): the same curve with the same parameter, whose weights have no slope at the knots.

Angles of circle points are measured from their stored value (`angle_on`), not by a bare atan2: a half circle lies on its cut, where building
and evaluating could take different branches and give wrong derivatives.

A loft whose sections differ and are turned against each other can cross itself. `crossing_place` (`deformed.py`, also for deformed shapes) looks with triangles first: they missed none of 180 crossings
known from the sections v = const, which are plane between parallel planes. But they also cross at narrow waists and in thin walls that are sound, so only the exact faces decide (`defects`). It is a warning, as the
shape can still be wanted, and it is not repeated in `rebuild`.
Triangles and their search cost far more than the loft. `loft_is_simple` (`src/loft.cpp`) first tries a proof from the control points, for sections in parallel planes with equal weights in all rows. There the height depends on
v alone; if it grows, only the outline at each v must be simple. The vector between two of its points is a mean, with weights >= 0, of the vectors in the rows of control points. So one direction that has a positive product with
all vectors between the control points of two pieces, in all rows, keeps these apart at every v; pieces and rows are halved until it is found. Gaps below 1e-6 of the size, folds, other weights and sections that are not
parallel are left to the search.

## Features
`wedge()` is a polyhedron. `extrude_to()` builds sides, end edges (intersections of sides and surface) and the end face directly.
`until()`, `hole()`, `rib()` and `groove()` are recipes of existing operations; numbers that only make a tool long enough come from bounding boxes and do not
influence the result.

## Systems of interpolation (`SparseLU` in `src/sparse.hpp`)
The matrix of an interpolation has a narrow band, and for periodic curves a border. Elimination visits only entries that are not zero, so n points take O(n) work, with numbers and with
expressions; in the expressions the elimination itself gives the derivatives. No pivoting: the matrices are totally positive or dominated by their diagonal (de Boor and Pinkus, 1977).

## Offsets of NURBS faces (`src/offset.cpp`)
A NURBS face keeps its control points and gets a distance: S + d n, evaluated exactly, with d as an expression. It is refused where
1 + d k vanishes for a principal curvature k.
- **Continuation.** Where a sharp edge moves outwards, the face must reach further than its patch. The end knots are moved and the first
  or last p control points are replaced by blossoms of the end segment, so the polynomial and the parameters of the old part stay the same.
- **Moved edges.** Along free and smooth edges the points X and normals N are fitted with degree 9 (`Strip`); the moved edge is X + d N and
  the wall between two of them is ruled. The fit covers the continued part as well: extrapolating it instead costs several digits. The
  samples are compared with the expressions, because a mismatch gives a correct-looking shape with wrong derivatives.
- **Shells with openings** are assembled directly: every opening becomes rings between its loops and the moved loops. Booleans are used only
  if openings are curved or touch each other.
- **Spheres in STEP** (`ball_frame`). Readers fit a curve in the chart of the sphere to edges that are neither parallels nor meridians (OCCT: 1e-5 of the radius, 4e-7 of the volume of a vessel head). The axis written is the one for which the longest part
  of the outline is one of the two, and the seam lies on the outline.
- **Export.** STEP readers cannot offset surfaces with repeated knots reliably, so offsets are written as B-splines of degree 7 (1e-9 of the
  size); for the edges see *Edges in files*.

## Joints, corners and topology of offsets (`src/offset.cpp`)
Offset, shell and thicken share one engine that sees every solid from outside. A sheet is a solid without volume: every face is used twice, and around an edge the sides
that face each other are neighbours, so an edge of k faces needs no special case.
- **Round joints.** An edge gets a pipe: cylinder, torus, or a rational spline of three rows per section through X + dN1, X + dN2 and the point between. A corner gets a sphere.
- **Corners that open.** The planes tangent to four or more moved faces have no common point. All triangulations of the polygon of faces (up to eight) are compared; the valid one
  has all its short edges directed forwards.
- **Change of topology.** `Cells` makes one layer per face, one kite or pipe per edge that grows and one cell per corner, and fuses them to the solid or cuts them from
  it. Shells whose points are nearer than |d| to the original are dropped, then faces of one surface are united. This runs only if the direct way fails, and both
  reasons are in the message.
- **Topology without a Boolean** (`Simpler`). Before the cells, the direct way is tried on a solid with fewer faces. Seams between coplanar faces with one distance are left out: they put five faces
  at the corner of a part fused from boxes. Blends whose radius is not larger than the distance are taken away and their neighbours continued (`mk_without` in `src/reshape.cpp`): a ball with the
  radius of the distance fits into the solid with the sharp edge exactly where it fits into the one with the blend. This holds for a blend that joins two neighbours smoothly, so others are left to the
  cells, and points of the result are measured against the old faces (`Cells::keep`). The old side of a shell keeps its seams and blends.
- **Openings of a shell that end at a blend** (`mk_openings`). The closed wall is made first. Slabs over the open faces, thickened by the wall, join the cavity before it is subtracted; their
  sides are the normals along the outline where the neighbour is smooth, and the neighbour's own surface at sharp edges (`slab`), so any angle and the side of a cone work. OCCT returns the part without a cavity here, and calls it valid.
- **Tips of cones in `Cells`.** The layer of a cone goes from its tip to the tip of the moved cone, along the axis. With round joints and a tip that moves away a part of a ball would be missing: refused.
- **No invalid result.** Vertices are tested first, but outlines and faces can also run over each other between them. `in_order` and `turned` look at the outlines of the moved faces, `apart` at rings in
  one plane, `crossed` at pairs of triangles, where the exact `crossings` decides. They cost 0 to 9 %. All of `defects()` costs about 8 times an ordinary offset (21 ms against 2 ms), so only
  `Cells::intact` makes it, where the Booleans take longer. `enclose` in `src/topo.cpp` stops when a hole is farther outside than the error of the chords; it refined the edges of the *given* part before.
  `verification/offsets/rule.py` checks random parts with the equations of their primitives only; `rule_occ.py` gives the refused ones to OCCT.
- **Side of a point** (`Near`, `distances()`). The normal of the nearest face tells the side only if the way to the foot follows it. A foot on the border of a face, within the tolerance, can belong to its neighbour: then `Inside` decides.
  So it does where another wall passes the foot within the tolerance and looks the other way (`faced`): two cylinders that touch inside each other along a line need no edge there, and rounding tells which wall is the nearer one.
- **Where no normal tells the side** (`Inside::classify`): at the tip of a cone, where a surface runs through its own axis, at some cusps. A ray through the triangles answers only if the boundary is farther away than the triangles
  are from it; beside the tip of a cavity in a thin wall the ray missed the outer wall. Else the question is asked again at another point of the ball around X that reaches to the nearest place: the ball holds no boundary, so the side is
  the same. Straight away from the tip the distance nearly doubles, until a face or edge is nearest, or the triangles are good enough. `verification/robust/tip_sides.py` compares with the inequalities of the primitives.
  A folded pipe stands still along itself at the tips of its folds, so its normal is not Su x Sv there, which rounding would choose, but the direction away from the centre line (`Surf::away`).
- **Bounds of the search for the nearest place** (`SecondBound`). The distance between a piece of a face and its triangle is bounded by the second derivatives times Green's function of the triangle, and by the angle across a crease of the net. A pipe with a sharp
  bend was farther from its triangles than the bound before said, and `distances` left out the nearest face. The normal at a vertex tells the side only if the faces keep their normals beside it (`Inside::classify`): a ring through its own axis does not; there a ray decides.
- **Points inside a solid.** `Model::classify` can be wrong between a coarse and a fine face, so `clear` uses the nearest point (`Near`) instead.
- **From the moved surfaces only** (`Arranged` in `src/arrange.inl`, the last way, sharp joints). `Cells` needs a closed cell for every face, edge and corner before it can intersect anything; most refused requests break several.
  Here every moved surface becomes a sheet larger than a box around the part. The sides of the box are sheets too, so no curve ends inside of a piece within it. At a smooth edge the moved surfaces touch and do not divide each
  other, so a sheet across them is added. The sheets are fused, and `swept` decides on both sides of a piece, 5 tolerances away, from the given solid alone. A corner needs a test of its own for faces around more than half a turn:
  its edges lead away from the point although the face comes nearer. The straight way from the foot must lie on the moving side. Up to four samples of a piece must agree, the kept pieces must close, and `defects` must find
  nothing; otherwise a larger box is tried.
  *Pointed corners* (`reaches`): past a corner with a small angle the continued faces run on over the whole part. An edge or a corner holds a point only if it is the nearest place of one of its faces and no foot on the others
  is nearer; if the samples disagree, it has to be the nearest place of all of them. *Ledges*: where a smooth edge ends at a step, no moved face borders what is swept beside the step; a plane through the corner, normal to the
  edge that ends there, does. *Seams* (`beyond`): at a rounded corner with draft the next face takes over in the plane of the seam and its normal, not normal to the rim. *Open faces*: the layer runs on to an open face behind an
  acute edge (`run`), ends at the rim of a pocket in it (`plugged`), and, in a second attempt, at an open plane with the whole part on one side; then unmoved neighbours of open faces divide as well. *Blends at corners* whose
  moved ring runs through its own axis, and spline blends, are not made whole: with smooth borders the moved face alone is enough (`patch`). *Steps*: beside a tangency the next surface can be nearer than the 5 tolerances, so the
  choice is repeated with steps 10 and 100 times smaller. The sheet of a cone needs its seam along the cone (`turned`), also where its tip is far away.
- **Round joints from natural patches** (`Rounded`, the last way for round joints). What lies nearer than the distance is bounded by moved faces, pipes around edges and balls around corners, each only as far as the normals reach. These
  patches share their edges, are fused, and a piece stays if no place of the solid is nearer than the distance: no further rule is needed. A pipe around a rim narrower than the distance is a ring through its own axis; what lies
  beyond the axis is nearer to the other side of the rim. So the arc is cut at the axis and revolved: a rational spline surface with a pole, exact, and the whole ring is never needed. The patch and the moved face touch along the
  whole rim and form one sheet, which is not divided by itself. A face that vanishes, as a groove narrower than twice the distance, needs no special care: whatever part of a cylinder it is, each of its moved points lies past the axis and nearer to the rest of it, so the pipes along its edges end freely where nothing stays. Refused: rims that are no circles and bend more sharply than the distance.
- **Counting.** `rule.py --count` and `structural.py --count` tell in 20 s how many of 300 requests are refused, `causes.py` sorts them by geometry, `variants.py` repeats them with other last digits, scales and as rebuilds.
- **Cells** (`between_cells`). A pointed joint can end at a place where no surface is, for instance where another face becomes the nearest one. The samples of one piece then disagree. When everything else has
  failed, the divided sheets are read as cells: around every edge the faces are sorted by angle, and neighbouring sides belong to one cell. A cell belongs to the joint if one place in it is swept and
  all others can be reached by a joint (`loose`), so the result is always closed. `agrees` then compares the body with the definition, by distances alone, at places around all edges and faces: what is nearer than
  the distance must be covered, and what no nearest edge or corner reaches must not. One place that disagrees is a refusal; without this test 28 of 77 results were wrong.
  Where the definition leaves a choice, all divisions, both readings and other steps must give the same volume, or it is refused: else rounding would choose, and the derivatives would not hold.
- **Every new topology is judged** (`honest`, `says`, `holds`). A wrong piece of a body has a wrong border, and that consists of faces of the body. So places on both sides of all its faces are compared with the definition, by distances
  to the given faces, edges and tips alone, without `swept`, which has made the choice. The faces are those of the Boolean, before `mk_unify`: a wrong disc is 1.6 % of a united cylinder, but a face of its own before. An answer is yes, no, or
  open where the definition leaves a choice: past the plane of an open face nearer than three distances to it, beside its rim, where another face of the same corner is nearer than a pointed joint, and where the moved surface of a third face near
  by cuts a joint off (three moved planes meet so at the corner of a skew edge, and the direct way always does it). Where a joint ends without a surface there, the whole cell or nothing of it belongs to the body (`undivided`). A body that disagrees
  is given up and the next way tried. Four places on every piece missed some wrong bodies, 30 more spread over its area found all that `rule.py` knows. Twelve missed one. The search tree of the part is built once for all places (`side`).
  The direct way, which keeps all neighbours, is not judged, apart from pipes that miss their neighbours (`on_faces`, at no cost). Nor is a shell made from it whose openings are cut afterwards.
- **The other way round** (`complete`). A piece that is missing has no face of its own: the hollow of a boss, closed at its foot, only left a disc of 12 in a flat face of 681, between the places that `honest` asks. So 16 places at the distance from every
  moved face of the part, and a little more, must not be covered unless something else covers them. The opposite mistake has faces of its own. Costs 2 % of an offset.
- **Places behind all faces of an edge** (`bounds`). When a body is judged, a place that lies behind all faces that meet at an edge or a corner is in no joint of it, whatever is nearest: without this the corner of a pocket was filled.
- **What the direct way checks** (`meets_itself`, `crossed`). A moved body with all its old neighbours can only be wrong if its border meets itself. Chords and triangles see that down to their own error, 0.02 for a hole of radius 3; a contact of 0.001 to 0.006 went through
  in 73 of 450 cases. So the comparison is widened by this error: where two chords of one outline, or triangles of two faces, come closer, the exact curves and faces decide. That happens for less than one pair of faces in an offset, and all of it costs about 1 % of the time.
  Faces with a common corner are always close there and are compared by their triangles alone: an overlap below their error shows only if the outlines meet too. As a cross-check, `holds` was asked about 326 direct results: it accepted 322, and the other 4, trials for the largest thickness of one shell, are right by `rule.py`.
- **Pieces without connection.** If a face moves past something that stands on the part, as an end face past a boss, the definition leaves the boss as a loose solid. A piece none of whose faces was moved, beside one with a moved face, is refused with its place. A dumbbell whose bar vanishes still falls in two.
- **Order of the ways** (`run_all`). Two sizes of the box; with open faces also their unmoved neighbours as dividing surfaces, first with layers that end at the plane of an open face everywhere, then with layers that go on. One division
  serves all readings, and the answers of the loose reading are kept for the strict one, which only says no more often. A third size and smaller steps for the cells never made a body in 2000 requests and are left out.
  `reaches` first takes the faces at an edge alone, then all pieces of their surfaces as one face: a seam that divides a cylinder once made an edge on its far side the nearest one.
- **Flat cones.** Whether a moved cone turns over is asked where its points have gone, at the radius r + d cos a (a: half angle), not at their old height, where the radius r + d / cos a means nothing: a disc with a slope of 1/300 was refused.
- **Round joints at cones.** Where a moved cone leaves its tip it ends at a circle, closed by a ball (`crown`). Where it would shrink to nothing before it reaches a narrow rim it ends at its own tip (`to_tip`). The chart of a tip has its normal towards
  the axis, so the outline is turned round; else the face is inside out, which only shows if no Boolean divides it.
- **Pipes that run through themselves** (`fold`, `unfold`). Where an edge bends more sharply than the distance, a lens of its pipe lies nearer to the edge than the distance. It ends at two tips, the centres of balls with this radius that
  osculate the edge to third order, between which runs the curve of points with two feet on the edge. Whether a pipe is folded is decided on every section by the largest value of radius times curvature between its two borders, in closed form (`folded`): a fold can lie in between, and four sampled places missed one. The curve is traced by its feet, fitted with degree 9 (1e-10 of the size), and its points are solved on the two halves of the pipe, so they
  follow the parameters. The pipe becomes a row of faces that share this curve and the sections through the tips. Edges are taken together over the seams of their neighbours (`Row`). Near a tip two sheets of the pipe nearly touch: `Surf::spine`
  gives `project` the curve of the centres, which tells them apart. Refused: folds that reach a moved face or the end of the edge, and more than 600 rows of control points in one Boolean (900 did not end in 100 s).
- **Sheets part by part** (`thicken_parts` in `swept.py`). The solid is the union of the thick faces with their mitres. If the direct way fails for a mid-surface, the faces around every edge and corner are thickened alone and united.
- **Checks.** Steiner's formula for convex bodies (1e-12), exact sections, half spaces (`tests/test_offset.py`); distances to unions of boxes on a grid
  (`verification/reference/offset_boxes.py`); OCCT 8.0.1 (`verification/occt/offset_*.py`). OCCT needs its option for complete intersection when faces vanish or corners
  open. It returned a valid but wrong body for a box whose fillets are smaller than the inward offset, and for the open shell of a drilled plate.

- **Two limits of the shortcuts.** A blend that is taken away because it is not larger than the distance must not end at an edge with a round joint: next to its end the ball touches the rounded
  rim, not the sharp corner (points were up to 2 % of the distance too near). In a wall *outside* of a part with an open face in a hollow, the walls of the neighbours reach over the open face if
  its blends are smaller than the wall, so the opening is the part that the moved face still covers (`covered` in `mk_openings`).
- **Check against the definition** (`verification/offsets`): `make.py` makes random offsets, shells and thick sheets, `check.py` samples points on, in and around the result. OCCT gives only the
  nearest point on the original; whether a point is swept follows from the signed distances to the continued faces there.
- **How many points a check needs** (`rule.py --deep`, `thin.py --deep`). 1150 random points for each part found 2 wrong results in 891. With points on both sides of every face of the result about 5 in 1000 were found. Of 37 doubtful results
  of the old kernel, `--deep` = 0, 1, 2, 5, 10, 20 finds 16, 22, 25, 26, 28, 30, so 5 is a compromise and the number still grows slowly. `rule.py --known` repeats them. What looks wrong is judged again with a cloud three times as fine.

## Integration (`src/props.cpp`)
A spline face is integrated along u from a start to its outline. A blend with hundreds of panels and two short ends has its start at one end, so every point of the other end integrated over all panels. An edge more than 32 panels away now has its own start, the
knot before it, and the rectangle between both starts is added once (`own`, `strip`): the integral along v = const between them depends on v only, so only the way of the edge along v counts.
Panels are split at knots of low continuity and halved until the integrals of a face change by less than 1e-11 (of the size of the part; 1e-12 for lengths of edges),
on plain numbers; the derivatives use the same panels. Faces on planes, cylinders, cones and tori that end at lines and circles need no
refinement: their integrals are products of polynomials and sines, which the first rule integrates to rounding. Integrals of a face are kept,
because faces never change.
- *Edges along a line v = const of a spline face* add only their motion, F v', to the derivatives. The integrals along u, which dv = 0 would multiply, are not computed.
- *Closest points on spline surfaces* (`project` in `src/geom.cpp`) start from the three nearest of up to 3721 seeds. The seeds lie in tiles with a ball around each, so most are never looked at. A second seed
  next to the point found is left out where the distance is proven to be convex in that patch: it would lead to the same point.

Where the normal of a spline patch nearly vanishes at a point, as in twisted lofts, its length is as sharp as the tip of a cone. Halving all panels along the edges gains little there; after three rounds only
those with a large error are halved, and each edge keeps its own (`Integral::cut`). An edge along a side of its patch takes its places in the chart from the parameter: the search from the neighbouring point
could end elsewhere beside such a point. Twisted lofts were wrong by up to 1e-4 and are right to 1e-10 against two other rules, in 0.6 times the time.

### Turned circles that touch their axis

The patch has a pole there, and the pole is a cusp: all meridians arrive in one direction. Four rules follow from this.

- *Place of the pole in the outline* (`cusp` in `src/topo.cpp`). `pole_limit` finds the free coordinate of the pole from the direction in which an edge arrives. At a cusp this direction says nothing, and the answer was rounding, off by up
  to 2 % of the patch. The strip along the pole then had the wrong width, and volume and area were wrong by typically 1e-4. The coordinate is now continued from four places of the edge by a cubic.
  Edges of Booleans have points at 1e-5 of their length from the pole, where rounding moves this coordinate by 1e-6: the integrals take the cubic there too (`near_cusp`).
- *A vertex at the pole* (`divided_at_axis` in `src/build.cpp`). A pole inside of an edge has no place in the chart: such solids were refused, or volume or area was wrong, by twice its value in the worst case. A full circle now starts where it touches, an arc is divided.
- *One vertex in Booleans* (`same_corner` and `stationary` in `src/boolean.cpp`). Two meridians, or two patches, that come to one pole stay within the tolerance of each other for some 1e-4 of the size. The crossing found on this way is the
  pole. A second vertex beside it took the area of the faces.
  A cut that misses the pole by some 1e-3 of the radius runs through a neck of 1e-6, narrower than two vertices can be apart: it is refused (`neck`), because the outline would lack an edge.
- *Same numbers* (`untangle` in `src/topo.cpp`). Beside a contact of two arcs, as in a crescent, the last digit decides whether two pieces of the polygons cross. They are compared in the scaled chart of the triangulation.

`verification/robust/volume_sums.py` adds volumes, areas and moments over the Booleans of random bodies, and compares turned circles with Pappus's formulas. Contacts of a spline with the axis between its ends have right volumes, but no vertex:
a cut through that point is refused.

*Guide points of intersection edges* (`Model::add_isect`). A piece that turns by more than some 35 degrees is halved, whoever gives the points: an edge made again with equal steps missed the tip of an ellipse 0.02 wide, and a volume was wrong by 2.4e-8. Not beside a contact, where the Boolean has set the points.

## Closed form of intersection edges (`Model::closed_form`)
An intersection edge that is a line or a circle at the current parameters keeps this curve as well (`Edge::fit`). Points, tangents and projections then need no
iteration. It is used for numbers at the current parameters only: derivatives and other parameter values still come from the two surfaces,
because a circle can become an ellipse as soon as an angle changes.

## Lofts with moving breakpoints
Sections interpolated by splines have knots that depend on the design. Points with equal parameter are joined, so the breakpoints belong to
the shape: every section is cut at the breakpoints of all others with the breakpoints as expressions (`compatible_moving`).

## STEP import (`python/structcad/step_in.py`, `src/import.cpp`)
`src/step_parse.cpp` parses the text and turns the usual entities into curves, surfaces and faces (`BRep`, `src/brep_io.hpp`). Python decides on units, assemblies, names and colours. If the
parser meets an entity that it does not know, or any fault, it gives up and the methods in Python read the file again: they know more entities, and the messages come from them alone. So a file
gives the same shape and the same message on both ways (`tests/test_import.py` compares them on damaged files). The kernel then makes regular charts:
closed surfaces are divided at two places so that no face uses an edge twice, spheres get a chart whose far pole is off the face, cones that
reach their tip get the developed chart, creased splines are divided at the crease. Outlines that run the wrong way are turned by looking
at the neighbours and at the seams. Edges that miss their faces by more than 1e-10 of the size are replaced by the exact intersection of the
two faces; `read_step` warns when that was needed. Dividing lines of offset surfaces are cubic pieces, exact to 1e-12 of the size.

**Side of thin shells** (`outward` in `src/build.cpp`). If the volume inside the facets is smaller than its bound of error, a line is sent through the shell. Its crossings are solved on the exact
surfaces; the first and the last normal must point away from the shell. Lines that pass a facet at a small angle are given up, as crossings could be missed there; two lines have to agree. The exact volume, which can take
seconds for offset splines, is integrated only if 24 lines do not decide.

**Poles.** A side of a NURBS patch may be a single point (domes). The point has a whole side of the chart as its place; an edge that arrives
there gets the place that belongs to its direction (`pole_limit`: the limit, not the projection, which means nothing at a pole). Integrals,
outlines, Booleans, meshes and their derivatives use it. Booleans find the curves that leave a cone tip or pole on a small ring around it.

**Mesh at tips.** No triangle at a tip spans more than a quarter turn of the normal (70 degrees in quadratic meshes), and no edge in the rings around it more than a third of a turn (70 degrees);
longer ones would cut through a slim cone and meet the edges of its other side. Edges are flipped by the angles in space, but by the metric of the chart while
they are longer than twice their size: angles between points far apart on a sphere say nothing, and such flips could fold the mesh for good.
Quadratic elements there are repaired like all others next to curved surfaces, see below.

**One tolerance for lines and vertices.** `apart` takes every vertex within 10 `tol` of a cut as on it. `split` therefore gives no crossing a vertex of its own within this distance of another one, nor where the edge runs along the line up to its end.
Edges in the file of at most this length are removed and their ends joined (`shorten`): both ends would lie on one line. Two bodies about one axis with seams 2e-5 to 5e-5 apart (size 72), written by OCCT, were refused before (10 of 48 files).

## IGES import (`python/structcad/iges_in.py`)
The same kernel import as STEP, from another reader: `src/iges_parse.cpp` for the usual entities, and the methods in Python for whole files with anything else. Solids (186) and shells (514, 510) have their topology in the file. Trimmed surfaces (144, 143) and
untrimmed ones have none: end points that lie together become one vertex, edges are divided where the corner of a neighbour lies on them, and
edges with the same ends and course are merged. Closed parts become solids, open ones sheets. The tolerance is the smallest of 1e-7 to 1e-4 of the size
that leaves the fewest gaps and open edges (`read_iges(path, tol=...)` sets it); the resolution stated in files means little (85 mm for one ship).

Files are inaccurate and contradict themselves; what is done about it:
- numbers with about 10 digits: knots are rounded to 1e-9 of their range, splines that nearly close are closed;
- members of an outline written in the wrong direction are turned, and so are whole outlines (the area in the parameter plane decides);
- offset surfaces whose sign contradicts their outlines follow the outlines (OCCT writes the sign the wrong way round);
- edges are replaced by the intersection of their faces only if it is close by; when faces cannot be triangulated with these edges, fewer are replaced;
- an outline with a gap larger than the tolerance is refused, with the size and place of the gap.

Not read: outlines given only in the parameter plane, generatrices made of several curves, free curves and points, colours.

## Distances (`src/distance.cpp`)
`Near` holds a shape as pieces: triangles in the charts of faces, segments of edges, points, each with a bound of its distance from the exact
geometry, and a `BoxTree` over them. Pieces are divided when the search asks for it and stay divided for later questions. The theory is in the Notes of `Shape.distance`.
- **Whole faces first.** `whole_faces` compares a local solution with the distances of whole surfaces and boxes; pieces are made only of the faces that can still be nearer.
- **Loose bounds cost time, not accuracy.** Spline faces with a deviation above 2 % of the size are divided before the tree is built. Near a smooth minimum
  the plain bounds would need pieces of the size sqrt(tolerance); the direction n of the best solution (`Reach`) and the distance of centres and axes (`apart`) avoid that.
- **Sets of solutions.** Between coaxial or concentric faces no bound can exclude the pieces, so the tolerance of the search grows with the number of steps
  (`bound` says what is proven, `complete` whether the list of all solutions is).
- **Entities.** A nearest point is moved to the lowest entity it lies on (`settle`). The derivative depends on it: a corner held as a point of
  one face would follow that face only.
- **Contact** is decided by the normals at common points, with an angle that depends on the curvatures, by coincident faces, and by a point of every part (containment).

## Defects and healing (`src/heal.cpp`, `python/structcad/near.py`)
Second crossings beside a corner: for a line and a circle, or two circles, in one plane the other common point is a formula (`second_crossing`). For other pairs the search for the smallest distance can run into the corner; after it `other_side` follows the way from one
edge to its foot on the other, in steps that grow with the distance from the corner, and halves the interval in which it changes its side. Edges less than 1e-3 tolerances apart between corner and crossing count as lying on each other.
The sewing is `_join` of the IGES import, on edges given as functions. `resew` then builds the faces again. An edge that misses one of its faces, at the present
or at two slightly different sets of parameters, becomes the intersection of both faces; the second test finds gaps that are zero only now.

On request `heal` does more, in this order: `trim` (fragment of all faces, pieces with a free edge are taken away until none is left; accepted only if each edge then has two faces),
`fill_holes`, `same_side`, `defeature` (`python/structcad/reshape.py`).

## Changes of single faces (`src/reshape.cpp`, `python/structcad/reshape.py`)
Vertices and edges next to a changed face are solved again from their surfaces (`settle.hpp`: nearest point with the rank of the normals) and stored as implicit vertices and
intersections, so they follow all parameters.
- *Move.* A group moves with `mk_transform`, with the faces that continue it smoothly. `slides` decides whether a neighbour goes into itself; it is tested at the
  present parameters and at varied ones, because a wall can be parallel to the motion by chance.
- *Remove.* Three attempts: rings that are mouths of holes are dropped, and gaps with up to 8 neighbours closed by the divisions of a polygon into triangles; the same with a
  ring as the foot of a boss; the net of blends, where each blend stands for the edge of its two neighbours. `defeature` first removes all groups at once, then in halves: 100 holes take 6 ms, one by one 13 s.
  Corners that only the removed faces had made are dissolved (`tidy`): the edges on both sides become one, on the curve that stays. A groove that ends in the top face of a box at h = 1 leaves corners on two
  planes that agree by chance, and the volume then had the derivative 7.733 instead of 8. The warning about such a contact goes with its place (`_places`), other contacts of the same parameter keep it.
- *Radius.* `mk_offset` for faces with sharp edges, remove and fillet for blends. `mk_offset` takes a distance with the value 0 as a constant and loses its derivative; `dimension` goes there in two steps.

## Triangles to faces (`src/recognise.cpp`, `python/structcad/mesh_in.py`)
- *Reading.* Everything is counted before memory is used. Points are joined on a grid of the tolerance, default twice the rounding of the coordinates.
- *Search.* `Finder`: plane facets, then for each a surface through its surroundings: linear estimate from points and normals, Levenberg-Marquardt on distances of points, growth over neighbours with
  points within the tolerance. Points only: centres of triangles lie beside the surface by the deflection. Hopeless fits stop when their error no longer falls. A mesh of a free surface costs most.
- *Noise.* With noise (`tol` more than 4 times `fine`) the greedy search depends on chance: a torus is found in parts, or a strip across two surfaces first. So it only proposes, and the length of the
  description (Rissanen 1978, Automatica 14, 465) decides (`weigh`): half the sum of (distance / sigma)^2 over the points, plus 6 + log(n) for each parameter. A parameter thus needs evidence of about
  4.6 standard deviations; a mesh has many faces, and at 3 every hundredth plane became a cylinder. Points beyond `tol` cost as much as one at 4.5 sigma. Sigma is the median over the regions, within
  the limits `tol` sets. Moves: a region takes over another one it covers, a simpler kind replaces a surface, two parts get a common surface, regions go that their neighbours explain (largest gain
  first, as either of two that overlap could go), and new surfaces start from patches of free facets *and* their neighbours (`propose`). The older rule, a region is given up as soon as a larger one can
  take a triangle of it, dissolves good regions when there is noise; it stays for exact meshes, whose results are unchanged. Then triangles go to the nearest surface (`settle`), and islands to
  their neighbours until none are left (`clean`).
- *Corners with noise.* Where surfaces touch, noise moves the end of an outline by sqrt(8 tol radius), and divides corners of four surfaces. Whether a short edge is real is decided from the places where
  its two ends belong (`_spot`), not from its length. A corner may move far if its surfaces stay together on the way (`brep`).
- *Frames.* Neighbours with one axis get the same x axis (`_common_frames`). They were 5e-6 radians apart, and the import, which cuts closed faces at an angle of the frame, divided a common ring twice
  at a distance between its two tolerances: right regions, but no sound shape.
- *What cannot be known is said.* A face whose points are farther from it than the noise explains may hide a narrow one, and two regions on one surface
  that are connected by triangles which lie on it too may be one face: both give a message.
  Tori that imitate a free blend show themselves by smooth edges without contact; they become triangles, the other faces stay exact (`without_misfits`).
- *Tangency.* `_agree`: smallest change of all surfaces, weighted with the inverse covariances, for which tangent neighbours touch and corners of four or more surfaces have a common point; Newton steps
  on the contact conditions. If they contradict each other the fits are kept, and it is said.
- *Topology.* `region_outlines` gives edges between regions; edges are lines and circles in closed form at contacts, else intersections. The result goes through `import_brep` as STEP does.
  It must be closed where the mesh was, with no defects, and its volume and area near those of the triangles; otherwise the shape gets plane triangles.
- *Strips.* A free surface is locally close to cylinders. Cylinders and tori whose neighbours leave them slowly, and that support only each other, are given up (`_give_up`).
- Checks: `tests/test_mesh_import.py`, `tests/test_heal_edit.py`, `verification/mesh_import` (noise, speed, OCCT on the exported results). `noise.py` counts right, announced and
  silent wrong results; the last must be 0. The target cases have 100 of 100 seeds right; the limits are in `doc/source/mesh_import.rst`.

## Curves from points, planar wires and filling
Files: `approx.cpp` (conics, helix, least squares), `arclen.cpp`, `network.cpp` (Coons, Gordon), `fill.cpp`, `planar.cpp`; bindings in `bind_curves.cpp`.
- **Arc length.** Shapes built along an edge must not depend on its parametrisation, which can move with the design. `Arclen` gives points, tangents and
  curvature vectors at a fraction of the length, as expressions; `now()` gives the same as numbers, for trials. Edges are followed by polynomials of
  degree 16 between the knots of the edge and of its faces, to 1e-12.
- **Approximation.** Parameters, knots and normal equations are expressions of the points; only the number of control points is a discrete choice.
- **Filling.** N faces meet at an inner point. A polynomial of degree 8 to 15 (more with more corners) with least bending energy gives the shape; Hermite functions correct it
  to the boundary values. Its matrices depend on the number of edges and corners only, never on current coordinates. The domain is a regular polygon
  with one side per boundary part between corners. F takes values and tangents at k corners on the unit circle exactly, 2 k conditions for the 2 n + 1 freedoms that a polynomial of degree n has there: 12 corners
  were singular with degree 11. Curvature adds second derivatives, 3 k conditions, and those of F_rr, 2 k conditions for its 2 n - 7 freedoms: n = k + 4 holds both for k = 8 (a cap at 11 made it singular). With more than 11 corners (10 with tangent planes), and if a patch of fewer folds, F of degree 8 only follows the boundary closely (`mend`). Then C - F has a kink at each corner. The correction gets
  one gradient on both sides of the line to the corner, which keeps the faces tangent to 1e-9, but not of equal curvature. It vanishes with r^4 to r^8, because it swings from corner to corner. A rational map
  along each side gives the two sides at a corner one speed; without it sides of different length folded the patch. 1008 outlines with 3 to 64 sides (straight, arcs, uneven; sphere, cylinder, spline surface) are all filled. The collapsed side of a face is v = 0, because `props.cpp` cannot differentiate the area with it at u0.
- **Wire offsets.** The moved edges and the joints are one closed chain. Its number of turns around the places on its left changes by one at each crossing, and
  the border between one and zero is the result, so no distances are compared. Splines are cut where the radius of curvature equals the distance; the
  parts between that run backwards count for the chain but are never part of the result. Open wires are closed by the wire itself. Crossings are vertices on
  two curves, with derivatives. A distance at which the topology changes is refused.
- **OCCT 8.0.1** (`verification/curves`): offsets agree to 1e-9 for lines and arcs and outside splines. Inside splines with parts of smaller radius
  than the distance OCCT is wrong: points of its result are 3e-3, 5e-3 and 0.1 off the distance for three wires (3 to 5 long), and it finds one part
  instead of two. Its "sharp" joints of arcs continue the arcs (`natural` here). `BRepOffsetAPI_MakeFilling` refuses curvature continuity on the faces tried.

## Edges in files (`src/exchange.cpp`)
The kernel keeps most edges as the intersection of two surfaces. `edge_curve` finds from the two surfaces which of them are lines, conics or splines:
- a plane with a cylinder, cone or sphere (`plane_section`, `conic`): ellipse, or a rational arc of degree 2 for parabolas and hyperbolas; two curved surfaces that meet in a plane,
  like equal cylinders, reduce to this case; circles about a common axis and meridians of tori;
- curves along u or v of a spline surface, and plane sections of extruded splines (`on_spline`).

A candidate is accepted only if points on it lie on both surfaces to 1e-12 of the size; so a wrong guess costs time but no accuracy. The rest is fitted (`fit`): degree 5, points on
both surfaces at the averages of the knots, spans divided until the curve is within 1e-9 of the edge length at four places per span. Where the edge crosses a knot line of a surface it is less
smooth, and the spline gets a multiple knot there; without it the division would not end. The writers return the largest error found. Vertices where two equal cylinders touch are known only to
1e-8, since the surfaces have one normal there: the ellipse comes from inner points, and the gap at its end counts as error.

## IGES export (`python/structcad/iges_out.py`, `src/iges_write.cpp`)
Solids are written with their topology (186) on analytic surfaces (190 to 198) and splines (128); sheets, and solids if asked for, as trimmed (144) or
bounded (143) surfaces on 108, 120 and 128.
- **Side.** The normal of a surface of revolution is C' x (l x r); the generatrix is written in the direction that gives the wanted side. Splines exchange their
  parameters. So sheets keep their side, and faces of solids point outwards.
- **Outlines** are written in space and in the parameters of the surface. OCCT projects the ones in space to about 1e-5; with the others it reaches 1e-7. They are
  left out on planes (108 has no parameters) and where an outline is not closed in the parameters: at tips and poles.
- **Spheres** as trimmed surfaces are rational patches: the stereographic chart is a quotient of quadratic polynomials. A surface of revolution has poles,
  and half a sphere always has one on or inside its outline; OCCT then reads a wrong area. The patch has knots at 0 and every 60 degrees, because OCCT drops the weights of
  a surface without a message if one of them is negative.

## Colours, layers, assemblies (`python/structcad/io.py`)
Colours and layers are tags (`color=#rrggbb`, `layer=NAME`), so all operations carry them, and they need nothing in the kernel. Files of meshes ignore them. An
`Assembly` holds shapes with rigid placements; what can be computed with them is in `assembly.py`, see below. Every shape becomes one product (STEP), subfigure (IGES), mesh (glTF) or definition (VRML), however often it is used.

## Display triangulation (`src/tess.cpp`, `python/structcad/tess.py`)
1. Edges are divided once: circles evenly, others by curvature and by the density the neighbouring faces want, then halved where the measured distance is too large.
2. Every face has a chart stretched by its curvature: cones (height, 30 x angle in units of the largest allowed angle, so that only angles count), spheres stereographic (Delaunay
   triangles there are those of the sphere), torus and splines by integrals of the density over u and v.
3. Outline as constrained Delaunay triangulation (`cdt.cpp`), a lattice of equilateral triangles inside (none on developable faces), then a bound for every triangle. What misses the
   deflection gets a point; if a side on an edge is to blame, the edge is divided in place and the other face follows.
4. Bounds: exact for cylinder, cone and sphere. Torus and splines: the height over the plane of the triangle as the parabola at the middle of its (u,v) box, whose maximum over the triangle is
   exact, plus a rest from third derivatives (intervals, or Bezier points in homogeneous coordinates per cell of a span). The bound is at most about 1.35 times the measured distance.
   Boxes across knots use ranges of the second derivatives. A tangential shift s between the two parametrizations adds s times the slope of the triangle.
   Offsets of splines are measured at four points of the triangle, free edges at their guide points and middles: no proof there.
5. Poles and tips have several places in the chart, one per triangle fan; a triangle between two of them is empty and dropped.
6. Two chords that coincide or cross (lens between two edges, hole near a side) divide the edge farther from its chord. An inner side that two faces share by chance gets a point in one of them,
   so that every side belongs to two triangles.

The nodes have owners like those of the FE mesh; `Facets.mesh` makes the harmonic maps for derivatives when asked. Checks: `verification/tess/many.py` (142 imported shapes, the Booleans of
`verification/occt`, 200 domes, three deflections), `table.py`, and `occt.py` with `compare.py` against OCCT: 2.4 to 150 times faster, with fewer triangles on every shape of `shapes.py`
(one thread each), and on the 142 shapes together 6 to 12 times faster. OCCT is beyond its own deflection on 19 of the 142 shapes at 1/500 of the size and on 23 at 1/5000: by a factor 2 on
the sphere and 5.6 on `cone-hole` (distances from the exact cone and sphere, the cone also by projection). It reads `nurbs-sphere-drilled-x` and `revolved-to-axis-hole` from STEP as the plug
that was cut out (area 0.29 instead of 5.99), so these two cannot be compared.

## Shaded models (`python/structcad/gltf.py`)
All use the display triangulation. STL with `size` still takes the triangles of the FE mesher.

**Where the refinement cannot win.** At the end of a fold of a pipe (a round joint along an edge that bends as sharply as the distance) the derivative along the pipe vanishes and
the normal depends on the way to that point: triangles stand on the surface however small they are, and a density divided by the distance of the rows has no limit. Between two edges that
touch in a cusp every triangle has three points on nearly one curve. So:
- a triangle that is steep, within the deflection by its own bound, and narrower than a tenth of it may stay, but only after 100 of them in a face: elsewhere a few more points give a good one;
- rows closer than a tenth of the deflection do not raise the density, turns over less than a thousandth of it do not count;
- chords of two edges with a gap far below their sagitta cross until they are as short as the gap asks for, which can be 1e5 nodes. From the third round on they get nodes at opposite places, so that
  they are parallel; halves are the last way;
- on cones the chart does not see the bend of circles. A triangle that is turned over in space is divided until it is narrower than a quarter of the deflection.

**Bounds.** An edge and a face may have 200 + 30 times the points they started with, 1e7 at most, and there are 60 rounds. The message names the face or edge and the place. Proof:
`verification/tess/random_parts.py` takes the parts of all random scripts through three deflections and a mesh, each step in a process with a time limit. Measuring by projection fails at folds, where the
foot can lie on the wrong sheet: there the distance is measured to dense points of the face.

## Viewer (`python/structcad/view.py`, `viewer.js`, `viewfile.py`) and web application (`web/`)
`view.py` makes a scene (a dict with arrays). It goes into a page for notebooks (arrays in base64) or into a `.scview` file (`viewfile.py`); `viewer.js` draws both, without a library. The format: `doc/source/web_viewer.rst`.
- Entities are found under the pointer by drawing their numbers as colours into a hidden image, once per view. Colours and flags of the entities are a texture, so marking costs nothing in large models.
- Lines are strips of constant width on the screen, one instance per segment. Caps of a section: the stencil buffer counts back minus front faces behind the plane, part by part. Quadratic elements are divided with their shape functions.
- Slow frames lower the number of pixels while the model turns, not the number of triangles.
- `decode()` is the only way into the viewer and checks everything; also the scenes of the kernel pass through it, since a script may have made them.
- *A small file must not ask for much* (December 2026): arrays of a `.scview` file may not lie over each other (the bytes that are read are counted down), parts times layers and triangles are limited, and glTF has a budget of points read, since nodes can repeat a mesh. An STL without connected regions becomes one face.
- *Offline store*: `sw.js` holds the SHA-256 sum of every file and stores nothing with another sum, so a page never mixes two versions, also while a new one is being uploaded. The stores carry the path of the copy, because `main/app/` and `1.2.0/app/` share those of the server.
- *A rebuild that fails* gives the picture and the sliders back to the last shape; `session.py` keeps its results as well. The newest thing that was opened wins; what was loading before is dropped.
- Tests on an old system: `PROGRAM=` names the browser. Chromium 161 and Firefox 162 run on glibc 2.17 with a newer glibc from conda-forge as their loader (patchelf) and `DBUS_SESSION_BUS_ADDRESS=disabled:`; emsdk 5.0.3 builds the wheel in the same way.
- Exact values: surfaces and curves come from the STEP writer, areas and lengths from closed formulas where the outline is made of lines and arcs. One call of `props` evaluates the whole model, so the others have a limit of time.

The kernel in the browser is the wheel of `pyodide build`, unchanged. `long double` has 128 bits there and is computed in software; only `compress.cpp` and `brep_io.cpp` use it. There are no threads. A second, smaller reader of STEP without Python was
not made: Python and numpy start in about 2 s, and one kernel has one behaviour.
The page may not run foreign text (`script-src 'self'`, trusted types). Scripts run in `kernel.html` > frame with `sandbox="allow-scripts"` > worker, where `connect-src 'none'` holds. The outer frame is there because a service worker does not serve a
frame without an origin, and the kernel shall start without a network. All files go in as bytes. The worker is a classic one, since Chromium refuses module workers there.
`session.py` replaces `Model.param` while a script runs: that is how a slider changes a number that stands in the script.

## Sections (`python/structcad/structural.py`)
Warping, stress function and shear are solved on triangles with 6 nodes from the surface mesher, in arrays of all elements at once. Derivatives: the residual gets an
imaginary step of the nodes along `mesh.jacobian()`, one more solution with the same factorisation gives the change of the state, and the results are differentiated in the same way. They are exact for the computed value. Sizes shrink towards re-entrant
corners (1/100 there). The chord angle is halved together with the size: with a fixed angle both meshes have the same error of the curved boundary, and the estimate does not see it.

A plane closer to an end than the tolerance of the Boolean operation is taken for the end: the result is the whole rectangle of the plane, or a face with the edges of the end. `Model._cut_by_plane` sees both,
by the box of the solid and by the distance of the edges to the plane, and repeats the cut with a smaller tolerance.

## Mid-surfaces (`src/midsurface.cpp`)
No Boolean finds the outlines. Faces that face away from each other and have a common kind of surface form walls; each wall gets a surface halfway. The outline of one side is walked, and the
neighbour over every edge is replaced: a side wall by itself, a face of another wall by the surface halfway in that wall, a smooth neighbour by the surface of the normals along the edge. A vertex is the intersection of
three such surfaces, with exact derivatives. Edges between equal surfaces are merged; a pair of edges that collapses, as where a lower wall crosses, is dropped. Only the last step, the division
at the joints, is a `fragment`. The solid is unified first, because `fuse` leaves coplanar pieces that would divide the two sides of a wall differently. The tag `wall:mid:sideA:sideB` holds the
surfaces, and `wall_thickness` intersects the normal with both sides.

If neither side of a wall is whole, as in a plate with webs at different places of its two sides, every pair of faces is a wall, and its sheet is the common part of the outlines of both faces.
A sample above the border of the other face says nothing about the material between: its line can run along a side wall. Counting it made the thick half of a stepped plate disappear.

## Shell models (`src/plates.inl`, `shellmodel.py`)
The same walk along the outlines, with another surface for each wall. *Plates* are found by union-find: walls that share a face, that a first walk connects across a riser, or that lie on each other in two solids. The plate
gets the middle of its largest wall; plates that go on smoothly into others get a surface at the same depth below the common face. An outline then ends at the riser (or half way up a slanted one), at the plate of a web, or at the side.
Thickness and offset are not stored: `wall_reach` cuts the normal of the sheet with both sides, so they are exact and have derivatives even where two surfaces are equal only at the current parameters.
* *Not a step*: a way that leads over the top of a face between, or far along a wall, goes round the end of a web or a block.
* *Small common parts* (`narrow`): two long faces can overlap in a strip that no sample hits. It has a border on an edge of one of them, so points beside the edges find it and measure its width.
* *Webs in links mode* go on to the farthest sheet at their edge and cross the nearer ones; otherwise a foot on the other side would hang on nothing.
* *Tags* `wall:sheet:sideA:sideB:solid:number`; a face with two tags is an overlap of two solids, and the mesh has an element for each.
* *Safety.* 38 parts with formulas, and random panels (`verification/structural/shell_checks.py`): rays through the triangles of the solid, by numpy only, must leave it at offset -+ t/2. The first runs found answers that were wrong
  without a message; every kind became a check in `ShellModel` (free borders inside of the solid, faces far from all walls, parts not connected).
Not covered: mixed models with solids where the part is thick; strips on slanted steps; about 1 of 100 random panels is refused, where webs cross within a thickness of the end of another.
## Input that is refused, and tags after a rebuild

Numbers of faces, expressions and shapes are places in the arrays of one model. `Model._new` therefore checks every argument of every
recorded operation, also in lists. Numbers and expressions pass `ex()` in `src/pyconv.hpp`, which refuses values that are not finite.

- *Arguments* (`python/structcad/arguments.py`, `src/arguments.cpp`): a table gives the kind of every argument of the public functions (direction, positive number, wire of this model, ...). C++ looks at them,
  because the same checks in Python made small shapes up to 45 % slower; Python only writes the message. `tests/test_refusals.py` generates wrong calls from the table and fails for a public function that is not in it.
- *Outlines* (`check_loops` in `src/planar.cpp`): holes in another plane, outside, nested, crossing or touching.
- *Overlapping blends*: `free_space` in `src/local.cpp` leaves blends whose space is not free to the older methods. `overlaps` in `src/blend.cpp` checks the tools before they are subtracted: the lines of contact must lie on the
  faces and in no tool of an edge that is not a neighbour. `Filleter::result` checks the faces that are left: every outline keeps its
  turning sense, none crosses another one, and holes stay inside the outer outline.
- *Walls* (`Offset::uncrossed`): the moved edges of a narrow face can cross in the middle although its corners are in order. `shell` then
  halves the interval of the thickness until the largest one is known to 0.5 %.
- *Contact* (`contacts` in `src/unify.cpp`): two operands with a common piece of face whose normal velocities differ. The union has no
  trace of it, so `Shape.degenerate_parameters` asks for it along the recipe, only when derivatives are wanted. A contact that was cut
  away does not count. Velocities are compared with a floor for rounding from the size of all velocities of the faces involved.
- *Quality of surface meshes*: the side of an element is the sign of its normal times the exact normal at the closest point of the surface,
  for the parameters of the nodes. `morph` remembers them for the array it returns.

Tags of single faces and edges are no operation of the recipe. `rebuild` finds the entities again (`src/tags.cpp`): it evaluates the old
surface at the new parameters at the centres of the facets of the old face, and takes the faces of the new shape that hold these points.

Free ends of a spline with one given tangent are natural (zero second derivative). Knots are the ones of the free spline, see above.
## Hidden lines (`src/hlr.cpp`) and drawings (`python/structcad/drawing.py`)
Order of the work: outlines of the curved faces, images of all curves, their crossings, one ray for each piece in between.
- Outlines, n . W = 0: closed form on cylinders, cones and spheres. On tori (with tan(angle / 4) as coordinates) and spline patches n . W is a polynomial; cells are
  divided until its Bernstein coefficients have one sign or the zero line is a graph, whose points come from the exact surface by Newton. The dividing point is
  0.4871 and not the middle, because symmetric parts have their outlines there. An outline exactly between two patches is found from the rows of coefficients next
  to the border. Offsets of spline surfaces in perspective are no polynomials: there an interpolant of degree 12 finds the places.
- Where the gradient of n . W vanishes outlines cross; these points are solved for and the chains end there.
- A ray starts at the point itself, so faces next to it need care: whether a face next to the curve covers it is decided from its curvature, not by the ray.
- Lines that coincide in the drawing are normal (every front view has them). The nearest is kept, the others become "covered".
- Derivatives: an end is a root of equations (edge and n . W, two images, normal curvature along the sight), differentiated with the implicit function theorem.
- Lengths are summed from chords and end directions, because the tangents of intersection edges (`etangent`) have the right direction but a length only good to about 1e-3.
Sections are Booleans with a rectangle, or a block for the half in front, that only has to be larger than the part. The writers know lines, arcs, cubic Bezier pieces, filled
polygons and texts; DXF is release 12 because it needs no object tables and every program reads it.
Checks (`verification/hlr`): `rays.py` casts rays and tests points inside the solids along them (visibility), `complete.py` looks for missing outlines
where normals turn on a triangulation, `compare.py` compares with OCCT, `sections.py` areas, `gdal.py` the DXF files read by GDAL.

### Annotations of drawings (`drawing.py`, `paper.py`, `features.py`, `tolerance.py`)
- `features.py` finds holes from the faces, not from the recipe: round faces with one axis that lie one behind the other and are hollow. So imported parts have callouts too. Rows of equal holes are compared
  after sorting along one oblique direction, not pairwise.
- *Places.* `paper._Field` holds the lines and text boxes that are drawn already. Every annotation tries a list of places, each with a cost (texts and lines covered, lines crossed, length of the leader), and the cheapest is taken. Linear dimensions come first.
  Rows of linear dimensions are packed by their intervals, the shorter ones inside. There is no global optimum: a later symbol cannot move an earlier one.
- *Scale.* Texts have a fixed size on paper, so the space of a view depends on the scale. `_fit` tries the standard scales from the largest and spreads the views by what their annotations need.
- *Derivatives* of a dimension are those of its points and faces; a chain in a shortened view keeps the lengths of the model.
- *DXF.* `associative=True` writes DIMENSION with a block that holds its picture, which release 12 allows.

## Assemblies with constraints (`python/structcad/assembly.py`)
Six unknowns for each moving part, a small rotation about its centre and a displacement; lengths are divided by the size of the assembly. The residuals have more rows than independent
conditions (`mate`: three for the directions, one for the distance), which the pseudoinverse allows and which avoids a choice of tangents. Their derivatives are taken with a complex step. Newton with the pseudoinverse from a singular value decomposition, damped, then other starts if it ends at a position that is no solution.
- The rank decides about free motions and redundant constraints. Redundant ones are found one after another in the order in which they were given.
- Derivatives with the implicit function theorem at the solution. What is left of `J q' + r_p` shows parameters for which the constraints fit only by accident.
- Interference uses `Model.clearance`; only pairs that overlap are cut, and the derivative of their common volume is that of the cut of two placed shapes whose placements are expressions with the solved rates.
- `exploded` takes the directions that the constraints leave free, from the fixed part outwards, and moves each part until the boxes around the parts are apart.

## Annotations in STEP (`python/structcad/pmi.py`)
Entities follow the recommended practices of the CAx Interoperability Forum, version 4.1. `write_step` returns the pointers of the faces to `Pmi.write`. A feature of several faces is a `COMPOSITE_GROUP_SHAPE_ASPECT` with one
`SHAPE_ASPECT` for each face, because OCCT 8.0.1 does not read `ITEM_IDENTIFIED_REPRESENTATION_USAGE` to several items there. When reading, `Found` runs before the import and gives every face of a feature a tag `pmi=N`; the tags
survive the import whatever happens to the numbers of the faces, and are never written as names.
Checks (`verification/pmi`): `occt_pmi.cpp` lists what OCCT reads, or writes a file with it; `compare.py` compares the lists. On 16 test files of NIST with exact geometry, not contained here, every dimension with a value and every tolerance that OCCT finds is
found; volumes agree with the stated ones to 3e-6, centroids to 4e-7. OCCT also lists the dimensions without a value, as 0.

## Displacements on the geometry (`python/structcad/deformed.py`, `src/deform.cpp`)
One smooth map of space, `x + s u(x)`, moves everything. Fitting each face to the nodal values would be closer to them, but neighbouring faces would then
disagree along their edge. The map is a linear part plus a tensor-product spline (degree up to 5, C4) with least squares over the surface nodes; inner nodes have weight 0.01.
- *Oscillation.* A finer level is taken only if the map does not move away from the finite element field between the nodes. Before this rule a step of 0.1
  gave +-0.7 between nodes that were met to 0.035. Intervals are never shorter than the median element edge.
- *Default tolerance.* 1e-3 of the nonlinear part; between that and 1e-2 the search ends when twice the coefficients do not halve the error. A hole in a beam otherwise
  forced 32 intervals along the whole beam and 13600 control points, for differences below the error of the analysis.
- *Faces.* Degree 5, interpolated at Greville points on the outline's box, divided per direction. The chart of a plane can lie at any angle; the fit uses axes along
  those of the map and puts knots on its knots, so that plane faces are exact with few points (a box: 216). The map is continued beyond its box
  by its own polynomials: a linear continuation has a kink that the fit chases.
- *Edges* where faces meet at more than 0.1 rad are the exact intersections of the new faces, the others are fitted splines. Vertices are settled on the faces.
- *Linear maps* are found first (1e-12). Similarities keep all kinds of surfaces; other maps make rational splines of circles, cones, spheres and tori.
- *Numbers.* Copies are made in the order of the old numbers: `d.faces[i]` belongs to `s.faces[i]`. `translate()` and `rotate()` do not keep this order.
- *Parameters.* Control points are first-order functions of the parameters. Next to a cone tip the derivative is taken at a fixed angle in space, not in the developed chart:
  the integrals in `props.cpp` take the ends of a pole side as fixed, and a seam that slides along the pole gave a volume derivative wrong by 58 %.
- *Checks.* Volume against product rules for det F on five bodies (2e-8), derivatives against rebuilds, beam, plate and Euler column with own solvers, STEP files with
  OCCT (`verification/occt/deformed_sc.py`, `deformed_occ.py`: 20 of 20 valid, volumes to 5e-9).
- *Cost.* Making the shape takes 0.05-0.5 s after the fit; the integrals of the result cost more, as they grow with the knot intervals along the edges times those across.

## Control points and fits (`python/structcad/freeform.py`, `python/structcad/fit.py`)
*Control points* use the surfaces of `deform_body`: the field is a tensor product of splines with a gradient and a rate for the parameters.
- The default box is found by distances from planes, not from `bbox`, which is not tight. The touching point gives its derivative, so the box follows the shape in `rebuild()` and in the derivatives alike.
- A fixed side has simple knots, and functions that reach beyond it are left out: p - 1 derivatives vanish there without constraints.
- If the box moves with a parameter, its knots wander through the faces. The rate is then one order less smooth than the displacement, and plane faces get their knots for the rate.
  With the knots of the displacement the derivative of a volume was wrong by 1 %. Degree 1 is refused in this case.
- The recipe keeps the numbers and expressions of the box, not the box itself.

*Fits.* The residual is the vector to the foot, projected on the normal of a face or the plane across an edge. It needs no sign and no division by the distance, so it is regular at zero distance (`Near.feet`).
- Points and shapes: every step rebuilds the recipe, so the topology is free. Points on the shape itself come from a mesh that is kept for each topology while the iteration runs. When a rejected step was
  allowed to replace it, the sum of squares jumped and the iteration did not end. After convergence the points are chosen again.
- Nodes with partners use `morph()`. At the end the topology and the distance of the nodes from the rebuilt shape are checked.
- The derivative with respect to the target takes the full second derivatives, as differences of exact gradients: with a remaining distance of 5 % of the radius, `J^T J` alone would be wrong by about as much.
- *Checks.* Known parameters of five kinds of parts (lengths, radii, angles, twist, spline points) from nodes, points and shapes to 1e-8; of 80 random starts within 25 %, 78 find the target; the
  other two fit points to a part that starts too long, and the points of its end stay with nearer walls; noisy circles against an own least squares; free-form volumes against the integral of det F for Bernstein polynomials (1e-8), and with OCCT (`verification/occt/design_sc.py`, `design_occ.py`).
## Spline faces (`src/spline_face.cpp`, `python/structcad/splines.py`)
A face becomes one rational patch over the box of its outline, evaluated once with doubles and once for every 8 parameters with dual numbers. The knots are plain numbers.
- *Moving box.* A side of the box follows one point of the outline, the farthest. Its place in the chart is a dual number, so control points, outline and rates agree with each other. Where
  two points are equally far, one is followed; the integrals do not depend on it. In a rebuild the net can have another shape (more spans of an arc, other knot lines around the box).
- *Arcs* up to 120 degrees are one quadratic span and up to 200 one cubic span, which is smooth inside. A sphere patch that is not between circles of latitude is stereographic: a single biquadratic
  piece has the middle weight `1 + u0 u1 + v0 v1`, -1 for a hemisphere. The surface is right, but OCCT and structiga refuse it; a middle knot makes the weights positive.
- *Outline* in the chart: Chebyshev series of 12 terms for u, v and all rates on pieces that are divided until the last terms vanish. Knot lines are crossed where the sign changes, not
  where the outline touches.
- *Cut elements.* Strips between graphs, else a star around a point, else division. Each rule is compared with the moments of Legendre products from Green's theorem, so a bad choice costs time but not
  accuracy. Steep graphs (slope above 2.5) are allowed only after three divisions: they need more points, but where a corner of the outline lies on a knot line, two parts touch at a
  point and nothing else works at any depth.
- *Fewer points* (`src/compress.cpp`). The rule of a cut element is reduced by exchange steps (Steinitz) to as many points as polynomials; a pivoted QR picks points that decide them well.
  The points are then constants and only the weights have derivatives, from the moments of the moving outline. In a sliver the weights would have huge derivatives (points close together, a flux at their
  side), so its box gets further points with weight 0 and the solution of least norm. The usual rule stays the default: fewer points and a smaller error, but the rule itself takes 5 to 10 times longer.
- *Edges.* The breaks are the knot lines of all faces at the edge, as fractions with derivatives. Rates are sampled close to the ends as well: a crossing next to a vertex has a large one.
- *Checks.* `tests/test_splines.py`: areas, centroids, second moments against `props.cpp` (1e-10) and control points against rebuilds for 23 models. OCCT builds each patch and measures its distance from the face
  in a STEP file (`verification/occt/spline_sc.py`, `spline_occ.py`: 1e-15 of the size). Derivatives against rebuilds in `audit.py`, cases `splineface-*`.
- *Cost.* 0.3 ms for a plane face, 10 to 30 ms for a curved one with holes; 30 to 130 us for a cut element at degree 6.

## Checking the references
Values from other programs are not taken for granted: each kind of reference has a check that uses no CAD kernel (`verification/reference`,
`verification/import/independent.py`). Found so far in OCCT 8.0.1:
| what | relative error of OCCT |
|---|---|
| volume of an extruded closed spline, faces not divided | 4e-3 (fine over divided faces) |
| volume of the same prism with a hole | 2.5e-3 (fine over divided faces) |
| area of an elliptic prism / of an oblique cylinder | 3e-3 / 6e-5 (fine over divided faces) |
| box and tangent round cylinder, integral over divided faces | 0.35 (fine over whole faces) |
| fillet at a T-joint with a large radius / the same with r = 0.2 / oblique | 5e-4 / 3e-6 / 1e-6 |
| fillet of a drilled shaft / with a linearly varying radius | 2e-5 / 6e-5 |
| rounded cone corner / rim of a spline prism | 6e-6 / 1e-6 |
| distance of two spheres (`verification/distance/many.py`, 2 of 28 pairs of parts) | 8e-3 (7e-4 absolute) |
| chamfer of all edges of an oblique wedge / rim of a drafted block / rim of a spline prism / rim of a vase | 4e-4 / 2e-4 / 2e-4 / 2e-4 |

| area of the four free patches in `example2.igs` / of the Wigley hull | 4e-6 / 6e-8 |

Its IGES writer spoils 4 of the 142 shapes (each in both modes, 8 of 284 files). `check.py --iges` proves it for every file from the numbers in it:
- `revolved-to-axis-hole`, `nurbs-sphere-drilled-x`: the face with two holes is replaced by the two pieces cut out. The file holds the plug; its volume
  and that of the drilled shape add up to the undrilled one (to 2e-8). OCCT itself reads the same plug back.
- `bool-random-10-cone-common`, `bool-random-22-cone-common`: the closed section of a cone is written as a spline up to 2e-2 off the cone.

IGES files of other programs (`public.py`): 14 public files, areas against OCCT and, for six, `raw_area.py` (scipy on the numbers in the file). In
`singolo.iges` (6e-6) and `vela_enave.iges` (1e-5) structCAD and OCCT differ because the file does: its trimming curves in space, used by structCAD, and in
the parameter plane, used by OCCT, are up to 0.8 mm apart in the second one. The impeller differs by 4e-5, with gaps of up to 4e-3 mm between its
faces; that value has no independent check.

Hidden lines of OCCT (`HLRBRep_Algo`, 515 views): in `small/low` (a part of 3e-3) an outline is missing that it draws at 1000 times the size; in `large/low` whole circles are drawn for quarter arcs at the corners. Nearly all its other extra lines are smooth
edges inside spherical faces, which exist only in the STEP file (`extra.py`).

structCAD agrees with the independent values in all of the table to 1e-7 or better (`example2.igs`: 3e-7, the accuracy of the check). Not confirmed independently: areas of the Booleans and of the
cut shapes (OCCT and structCAD agree), fillets `nurbs-vase-rim` and `nurbs-vase-pipe`; there the two programs are each other's only check. A volume check cannot see a wrong dividing edge inside a face:
the hollow loft had one (on the outer instead of the inner surface) and passed; the mesh check found it.

## Speed next to OCCT (`verification/speed`)
`bench.py` runs the same cases in both kernels, one thread each, and compares every result with `exact.py`, which uses closed formulas and integrals but no CAD
kernel. `bench.sub` does so on a cluster node, `page.py` writes `doc/source/guide/speed_opencascade.rst` and `speed_tables.rst` from the measured JSON file, and `where.py` counts the
instructions of the kernel functions in the timed step of one case. The curves of the wing and of the swept tube are given to both kernels as control points,
because `spline()` and `GeomAPI_Interpolate` choose different knots for the same points. After a change of the kernel, run `where.py` again for the cases it
touches and correct `reasons.py`: the page prints a reason only where OCCT is faster, but cannot know whether it is still the true one.

`ab.py OLD` compares two versions of structCAD: one process for each, which take turns on one core, so scatter of the load meets both; it also prints the largest difference of
the results. Only gains seen there count. What made the kernel faster without other results:
- **The cheap proof first.** Distances begin with whole faces: boxes and the distance of the two unbounded surfaces are lower bounds. If a solution of the local search reaches the
  bound and is the only one there, no facets are needed (`whole_faces`, `closest_to`). Faces are kept apart by the boxes or hulls of their control points before anything is triangulated (`clash`, `separate`).
- **Known places.** Points of circles have closed places in the charts of planes, cylinders, cones, spheres and tori (`along_circle`, `along_side`), and closed feet (`eproject`);
  elsewhere the last point of a curve starts the search for the next one.
- **Newton steps on analytic surfaces** need the unit normal and the signed distance (`upright`), not the angles of the charts.
- **Text of files** is written in C++ (`number`, `iges_lines` in `src/io.cpp`), with the same bytes as before.
- **Corner patches** (`src/hole.cpp`). An expression costs more than its value, so trials of the interpolation use numbers (`Num`), sums share their weights (`src/weights.hpp`), and
  borders of degree 12 need half as many pieces as those of degree 9. Hulls are kept apart by the method of Gilbert, Johnson and Keerthi (`separate` in `src/fillet.cpp`).
- **No Boolean where the new topology is known**: see the offsets and the ball corners above.
- **Points between two surfaces** (`Eval::edge`). The point and its places in the charts of spline surfaces are solved together, from a start above the chord; the writers foresee the places of the
  next point with a polynomial through the last ones (`Meet` in `src/exchange.cpp`). The smallest box searches a side only if control points pass it (`src/extent.cpp`).
- **Neighbours as whole faces** (`Neighbours` in `src/distance.cpp`). A blend stays close to its neighbours beside their common edge, so the search for crossing faces divided the pieces there hundreds of
  times. Two proofs come first: the plane of the common edge has one face on each side; or the height of the blend over a plane, cylinder or cone has one sign, from the equation of a torus or the
  coefficients of Bernstein across a strip, which are followed at stations along it. Where neither holds the search runs as before. After a blend that rolls over an edge only new faces are compared with the others.
- **Memory.** The arrays of the expression graph grow with `realloc` (`Pool`), and the work arrays of sums are fetched once for each sum: a `thread_local` variable of a shared library is looked up at each use.
- **Merged seams** (`src/unify.cpp`) use sorted lists; maps with one entry for each edge took more time than the geometry.

The topic "Typical blends, shells and offsets" takes the slower requests of `verification/blends/typical.py`. Only the blend or shell is timed there (`own` in `bench.py`), not the part before it.
- **Sums as one node** (`Graph::sum`, `src/weights.hpp`). A sum of expressions with numbers as weights is one node of the graph with a list of terms; the three coordinates, and many control points, share the stored weights. An operation with a number needs no node for that number. `Lazy`, `Eval`, `Replay` and `alike` know both forms.
- **Points of spline surfaces with expressions** (`SplineNet`, `along`). The point at a chart place that moves with the design is a polynomial of that motion, whose coefficients are sums over the control net. `along` has all orders and is exact within a span; `SplineNet::at`, for the borders of corner patches, stops at the third order.
- **Division of a sweep** (`Sweeper::foresee`). How often a path of splines is divided is found with plain numbers; the frames with expressions are made once, for that division, and `general()` measures the error again.
- **Quarter turns** (`sin_of`, `cos_of`). The sine next to multiples of a quarter turn costs the library thousands of instructions; two terms in the distance from that multiple give it to rounding.
- **Straight blends** (`Filleter::blend`, kind 3). A ball of constant radius along a line between two surfaces that are straight there touches both along lines for all parameter values, so the blend has degree 1 by 2 and two sections instead of degree 9 and ten or more.
- **Circles about a common axis** (`circles()` in `src/boolean.cpp`). Planes across the axis, cylinders, cones, spheres and tori have only circles in common, the crossings of their meridians. An outline crosses such a circle in a vertex, so a few places between two vertices tell which arcs belong to both faces; if they disagree, or near contacts, tips and edges, the general way decides.
- **Drafts** (`Drafter::embedded`). A closed boundary without crossings is that of a solid if its volume is positive. Two faces cannot cross if their boxes are apart, if one lies on one side of the plane of the other and touches it in common edges and corners only, or if they lie side by side on one cone. If a pair is none of these, the turns of the triangulated boundary are counted as before.

Corner patches are still slower than in OCCT where three radii meet or the floor of a pocket has a larger radius than its corners.

`survey.py --old OLD` asks the other question: did anything get slower that nobody looked at? Some 280 ordinary parts and calls (`survey_parts.py`), each at two or three sizes, go through the whole
interface; `--missing` lists methods without a case. Every run is a fork of a process that holds the prepared parts, so it starts from nothing and its peak memory is its own. Processor time on one thread
is compared, the versions take turns, and whatever exceeds the limit is measured again before it is reported. The results are compared too: a call can be quick because it is wrong. Without `--old` it
prints the growth with the size and the slowest calls. A new method gets a case there.

### Primitives and large models

- **Primitives** (`mk_box`, `mk_frustum`, `mk_torus` in `src/build.cpp`) are made at once: which edges bound a face and which side is outside is known. Outlines in the charts follow when something asks for
  them. A tip, a negative height, extreme proportions and a frustum far from the origin take the general way (extruded disk, turned polygon). The cylinder keeps the rounding of that way to the last digit.
- **No loop over a large face for each of its neighbours**: a plate with n holes has a face with 2n edges and 2n neighbours. Common vertices and edges are looked up from the smaller set, pieces of long edges by a
  tree of boxes, vertices on an edge by their place along it. Which solids contain a side of a face is a list (`Row`), not a table of faces times solids.
- **`crossings`** (for `check()`) goes from the larger triangle of a pair to the smaller ones and tests the boxes of the tree against the triangle itself (its plane and three sides): the triangles of a long
  thin face have boxes that contain everything.
  Each face has a tree of its own below a tree of the faces, so long triangles do not hide the small ones of other faces; the search runs on several threads.
- **Heights of an outline** (`beyond` in `crossings`). On a plane, cylinder or cone the height over a plane is linear along straight lines, which end at the outline. If the outline is on one side of the plane,
  apart from common edges and vertices, the faces cannot cross. This settles a hole and the face it ends in without any triangle.
- **Moments side by side** (`moments_of` in `src/props.cpp`): four points of a circle or sphere at once.
- **Fitted curves in files** (`fit` in `src/exchange.cpp`): spans that do not change keep their exact points and distances from round to round.
- **Threads** (`in_blocks` in `src/props.cpp`): derivatives of mass properties of more than 128 faces. An evaluation remembers its last searches, so the work is cut into the same blocks for any number of threads,
  each block has its own evaluation, and the sums are added in the order of the blocks: equal bits. What the model keeps is made before the threads start. Checked with helgrind.

## Still pictures (`structcad/render.py`)
A depth buffer in numpy: triangles come from `tessellate()` or from the elements, and rows of pixels of all triangles are filled together, in pieces that keep the memory
small. Light from the sky is read from depth maps, one for each of many directions, of the whole scene; the noise of the few directions is smoothed along the surface, but
not across edges of depth or normal. Lines are drawn against the depth of the faces with a small tolerance, so they neither vanish nor shine through. Edges between
tangent faces are faint and seams are left out, by the angle between the normals of the two faces. The alternatives were a ray tracer, which is slow in Python, and OpenGL
without a display, which needs system packages. matplotlib only writes text and legends.

The showcase notebooks (`notebooks/show_*.ipynb`) draw all their pictures with it, and `doc/gallery.py` takes those of the gallery page from the stored outputs, so
page and notebook cannot differ. Their solvers are `solid_fem.py`, `shell_fem.py` and `plane_fem.py`, which give exact derivatives with respect to all nodes.

## Blends at shared faces, drafts of blended walls, joints that are not smooth
- **Shared faces** (`src/shared.cpp`): used where the solids cannot be blended on their own. All solids that hang together are fused, the union is blended, and the result is divided. A convex
  edge takes material from the solids that are there. What fills a concave edge goes to the solid on its side of the shared face, continued: if the shared face continues the wall of one
  solid, the other solid gets all; if it divides the space, its plane does. Groups of edges whose receivers touch are done one after the other. The volumes must add up to the union (1e-9).
- **Draft of blended walls** (`draft_below_blends`): round faces that join the walls smoothly and whose slope changes are blends; the round corners of upright edges have one slope and stay walls.
  The blends are taken away with `mk_without`; made again on the sharp part they must give the old volume, otherwise they are no rolling-ball blends of one radius and the draft is refused.
  Then the sharp part is drafted and blended. Temporary marks in the tags find the edges again, also where the draft divides faces.
- **`chain_angle`**: extended to their common curve, the blends on both sides of a joint of the angle d can meet far away or not at all, because small differences of slope or curvature count as much
  as d. So both end at the mean of the sections of their own balls. The difference fades with the sixth power of the distance ratio of the ball centre from both ends, a function of position,
  so derivatives stay exact. The contact points are projected onto the faces.
  Every blend has its own ball at the joint, so the radius may vary (`soft_joint`). With joints in both faces the arc ends on both third edges. For chamfers the common line joins the means of the contact
  points, moved along the third edge. The place on the edge is measured from the ball at the vertex, not from the end of the followed path: that end depends on the step, and derivatives were wrong by 1e-7 to 1e-5.
- **Laws through points at corners** (`share_points`). Every chain of edges gets a law of its own through the points on it. Where one ball touches all faces of a corner, it has the given radius, and the
  law starts at the plane through its centre; so all blends at the corner share it. At a mitre the plane goes through the vertex, and the blends end at their common curve. Other corners get a patch.
- **Edges that change from convex to concave.** The faces are tangent at one point; the path of a ball has no direction there, and a fillet has no width. `divided_at_turns` puts a vertex there, found by one Newton step on det(n1, t, n2) = 0 as an expression, so that it moves with exact derivatives. Each part gets a blend of its own that ends in the vertex: its last row of control points is one point. The surfaces of the centres are tangent there and give no path, so `blend` follows the edge itself and takes the centre in planes across it; that curve is smooth up to the point. A radius law runs through (`whole`). Refused: edges without a curve of their own. A chamfer given by
  distances keeps its width: it passes through the edge there, cuts on one side and fills on the other. Its path is the curve of the edge (`turning`), and the side of the new face is taken where the edge is sharpest.
- **What is still refused** was compared with OCCT in `verification/blends/refused.py` and `refused_occ.py`, which judge the answers of OCCT by validity, volumes and balls at sampled points.

## What an operation may run into (`settled` in `src/heal.cpp`, `src/draft.cpp`, `src/mesh.cpp`)
Offsets, blends, chamfers and drafts move faces and compute the outlines around them. What is not next to a moved face is not looked at by the construction, so it is compared afterwards.
- `settled` follows each of these operations. The shell of a cavity that lies outside of the changed solid is dropped with the material around it, and a solid that another one swallowed is dropped too.
  A cavity that is only partly outside is refused.
- `draft` compares the changed faces with the kept ones and with the other solids of the shape (`crossings`), and refuses a wall that runs into one of them. `Model::nested` tests that the inner outlines of a plane face
  lie inside of the first one and outside of each other: a wall that passes over a small hole crosses no face at the end of the way.
- `check()` reports the same states as "lost cavity" and "loose outline", for shapes that come from elsewhere or from `dimension`.
- A chamfer at the floor of a hole is refused if it reaches the axis of the edge; the cone would go on behind its tip.
- Quadrilaterals: two triangles are not joined to an element with a corner of half a turn, and the walk over the triangles does not cross a line that ends inside of the face. `hollow` has a relative limit.

## One operation on a large part
What an operation does not touch costs a few linear passes over arrays and nothing else.
- `Apart` takes off what hangs on the rest by holes in plane faces and puts it back. Edges and faces are sorted by number by counting (`by_number`), and faces are copied once, with the directions of their outlines.
- `Model::ebox` keeps the box of the edges of each face. It is exact, also for a part that became smaller.
- `mk_seamless` merges seams only among the faces that touch them (`touching`, `SeamMerge::local`).
- `Model::lint` keeps the moments of single outlines of plane faces with more than 16 of them. A plate with one more hole integrates one outline.
- `Model::heir` records that a plane face is an earlier one with a change away from the outlines that were taken off. Its area and the proof that its outline does not cross itself follow from the small faces before and after.
- An inward offset by more than half of the smallest side of the box leaves nothing, and is refused before a new topology is searched.

## Contacts within the tolerance, and faults without a message
- *Blends that touch.* A contact line that touches an edge or another blend leaves no face there, and the last digits would say on which side it ends. `touching` finds the place; chamfers then go to `chamfer_tools`, where the Booleans make the
  contact itself (also for circular edges: a turned triangle), as the exact fillets do. What the general methods and drafts return is searched by `outline_meets`, the test of `check()`, with the tolerance of the Booleans, and refused.
- *Outlines that are no outlines.* `untangle` gives up where two edges lie on each other for a while, or one comes back on its own way: they cross wherever they are divided. `add_isect` stops where ever more pieces turn too much, which is rounding.
- *Damaged files.* Work whose length comes from a number in a file, or that has no end where edges miss their faces, is counted, not timed, so that every computer gives the same result: `settle` counts its steps and the points that still move at the end (more than 1e-6; beside a contact rounding moves them by less, and these must not count). `untangle` gives up at 300 such points, 1e5 steps or 1e4 crossings (sound outlines: none, 6600 and 600), `add_isect` and the integrals of a face stop their refinement at 200. Multiplicities of knots are checked before the knots are written out, axes without a length are refused.
- *Contacts of solids.* `check()` reports "faces cross" between two solids only if a point near the place, in the direction into the material of all faces there, is inside of both.
- *Shells of a file.* A shell lies inside another one if the first of its points that is not on the other one does; its first corner can be the contact. A shell of a solid that lies outside is reported.
- *Tags and time.* `rebuild` replays operations and tags of single faces in the order in which they were called. A Boolean gives the tags of two faces on the same place to a face of the result, never to the one of the operand.

## What a proof saves on large parts
Each shortcut states what it assumes, tests this, and leaves the long way for everything else.
- *Fillets that roll over an edge* (`part_near` in `src/apart.cpp`, `Model._fillet_near`). The ordinary blend, the rolling ball and their checks run on the part without what is far from the edges. Assumed: nothing outside of the box (8 radii around the edges and those that go on
  smoothly) is changed or touched. `Apart::within` tests it: every new surface and every new edge lies in the box less two radii, or is a piece of an old edge; no old edge outside is gone; the diagonal, which gives the tolerances, is that of the whole part within 1 %.
  If there is no fillet, the whole part is asked again, so refusals are those of the long way. `ordered` gives the faces the numbers and the order that the long way gives.
- *Crossings of faces* (`crossings`, `Proven`). First all pairs of faces whose boxes meet are tried for a proof that they are apart; triangles are only made for faces in pairs without one. Assumed: the boxes of `covers` contain the faces. A face with many triangles
  looks only at its partners without a proof, so long triangles do not meet every face of the part again and again.
- *Halves of a cylinder* (`Neighbours::halves`). Both faces lie on the same cylinder to the last digit, their angles do not overlap, and the outline of one comes to the ends of its angles only at common straight edges: every point of the other edges is asked, with the sagitta.
- *Arcs of one ellipse* (`same_circle`). An ellipse does not cross itself, so arcs with separate angles meet only at common corners. The number of ends that touch must be the number of common corners; the ellipses must agree to the last digit.
- *Points in a rod* (`rod_shell`). A closed shell on one cylinder and two planes across its axis, one face on each, every edge used once in each direction, side looking outwards, is the rod between them: the distance has a closed form.
- *Outlines that do not meet themselves* (`Clear`, for `outline_meets`). A pair of edges is only searched for contacts if no proof keeps it apart. Assumed: every edge lies within 1.5 sagittas of its polyline, as the search assumes too. At a common corner both edges lie
  in cones on two sides of a plane: whatever is more than 10 tolerances away from the corner is then more than one tolerance apart. The points of the polylines are asked, or the control points if all weights are positive. All other pieces are kept apart by boxes and by the distance of their chords.
  At narrow and tangent tips both edges are halved towards the corner until their gap is some 30 tolerances. There the tangents at the corner must part to the side of the gap, else the edges cross again nearby, and the distance must grow at eight places. This last step samples, like the
  search does; it is no strict proof. `_core.edges_meet(..., proofs=False)` compares all pieces, for the tests.
- *Boxes of circles* (`Extent::hull`). An ellipse has a hull in closed form; it is made wider by the rounding of its points, so what it excludes could not have changed the last digit.
- *Edges that run away* (`most` in `add_isect`). When a feature is removed, continued surfaces are intersected between few points. An edge over ten times as long as the part and these points together closes nothing and is given up while it is refined.

## Short ways, and faces that wind

`Edge.concave` and `Edge.convex` (`edge_sides` in `src/build.cpp`) compare the outward normals with the directions into the two faces, at the place of the largest angle; edges
between faces that two solids share have no side. `thicken()` of a wire puts a face between two of its parallels (`offset_wire`), `sweep()` of a radius puts a disk on the start
of the path. Both are single operations of the recipe, so a rebuild repeats them. The ends of a wire with their tangents come from `Arclen` as expressions.

The flank of a thread is one spline face that passes the same line once in every turn. Two searches with fixed numbers of samples missed turns: the seeds for the foot of a point (at
most 60 along a face, now more where the net of control points is much longer than its box) and the places where a Boolean looks for crossings of an edge (now also inside
of each piece of the edge that lies in the box of a span). With 10.8 mm of an M12 thread the volume agrees with the formula to 1e-13; one sweep of about 35 turns is still refused.

At a kink the triangles of the two walls of a thin tube cross although the walls do not. A crossing of triangles therefore counts only if projections from one exact surface to the
other come together there, within both faces.

## Sheet metal, threads and details (`bending.py`, `threads.py`, `details.py`)
All are recipes of existing operations, loaded at their first use. A flange is one extruded section of bend and flat part; at a closed corner a plane through the crossing of the two bend lines cuts it, moved back by half
the gap. The tools that only have to pass the part have lengths by value, everything else is an expression. `unfold()` does not use the recipe: from one plane face it goes over the smooth edges and lays every face beside the last one
with a map (point and direction of the common edge, there and in the blank); the edges that only one face has are the outline. A blank whose area is not the sum of its parts overlaps and is refused.
A joggled solid takes a tenth of the step from the straight part on both sides, so that the union joins equal planes and cylinders: at the bends it would join surfaces that only touch, and divided the edges 250 times.

Threads: a groove is an upright sweep in the plane of the axis, the run-out a second one along a conical helix that begins with the end section of the first. Long threads were refused for three reasons. The test whether only rounding
separates an edge from a surface looked at 0.15, 0.35, 0.5, 0.65 and 0.85 of the way between two crossings, and with 20 turns between them all five are crossings of other turns: the fractions are uneven now. The starting points for projections
grew with length over size, which stays constant for long threads: now with the turns. And the test for a sweep that crosses itself compared all triangles (57 s for 80 turns, 0.3 s with a tree).

`thin_contacts` finds edges with more than two faces and vertices with more than one fan of faces, in linear time after each union; what the operands had already is not told again. A ball that touches a face inside leaves no vertex, so small parts
that stayed apart although their boxes meet are measured.

## Tools that pass through the air (review audit4)
The tools of threads, keyways and ring grooves reach a little beyond the cylinder, or they would leave a skin. `threads._clear` intersects this part of the tool with the shape and refuses if anything stands there: the boss of
another solid, a flange behind a neck, a pin. The last tooth of a thread is cut off at the plane of the shoulder. A flange that runs into the part shows in the volume (sum of the pieces against the union), for sheets in lines with
more than two faces. `unfold` compares area times thickness with the volume where all cuts are perpendicular (a warning), and every face that was not reached must lie within 1.5 thicknesses of the unfolded skin.

A coil: `clash` in `sweep.cpp` skips faces that share a corner, and the turns of a coil do. `apart_from_itself` looks at the path: by Schur's theorem two points nearer than 2 rho belong together only over an arc of at most pi rho if no
bend is tighter than rho. With rho the disc of the section about the path a hit is a proof. With rho the reach of the section it is only a reason to compare the faces (`path_returns`, then `defects`). The tools of threads skip the
second search: their section is narrower than the pitch.

## Sheets that meet, long threads and lines of contact (`offset.cpp`, `distance.cpp`, `reshape.cpp`)
`thicken` tests its result: walls that would cross themselves (`meets_itself`) and pairs of faces that cross (`crossed`). Most pairs are proven apart without a search: by the sides of planes and cylinders, by triangles with
their deviation (`aside`), for splines by blocks (`blocks.cpp`, below). Only the blocks without a proof go to the search of `defects`. If the direct way fails, the sheet is thickened face by face and united. The gap of `flange` is that
of the middle surface; with `thickness` the plane of the mitre moves back by the share of the thickness that leans over it (`_lean`).

The deviation of the triangles of a wing skin was bounded by 0.15 with a thickness of .003, so triangles prove nothing there, and the search compared them all (22 s, 2.1 GB). `blocks_apart` divides the charts of both faces instead. A block
lies in the hull of its control points, cut out of the Bezier patches, and its normals in a cone from the control vectors of both derivatives, which bounds the offset of a spline as well as the spline itself. A pair of blocks is done if a
plane along the axes of one of them is between both. Two sides of one sheet are also done for a block whose normals and derivatives change little: the way from one side to the other goes along the normals, a path in the chart goes along the
tangents, and `blocks.cpp` has the inequality that excludes both at once. A block is cut where the bend is large or where the other block overlaps the least of it, so blocks along a corner stay long. Blocks outside the outline are dropped (`Trim`),
and next to a common corner, where no plane is between the faces, the triangles have to cross. What is left after 40 000 pairs is open: `crossings` gets these blocks and looks at no other triangles, and it holds at most some 8 million
candidates at a time. Checked with 3800 random pairs against meshes: no crossing was called apart.

Two threads that fit are near each other everywhere, so distance bounds decide nothing. `contact` looks for one point of a part inside of the other, which proves an overlap, before it searches for the place of contact; `only_touch` asks this
before an intersection of two parts with 1000 control points or more. `Assembly` computes equal pairs once: same parts, same relative position (`_alike`).

`reshape.cpp` closes the hole that a chamfer leaves by dividing its polygon. Without a memo the search was exponential in the turns of a thread beside it. All parts are remembered now, also those that work, near sides are joined first,
and the number of steps is bounded; what lies beyond is refused with a message.

Where several faces lie in one direction at an edge, as the walls of two cylinders that touch along a line, `shells` has to pair them by what is met first a little beside the edge. It compared them only with the face from which it looks;
now also with each other (`sooner`). So parts that touch along a line stay separate, sound solids, and the union warns. One solid that touches itself keeps its "crowded edge".

Drawings: an edge with the tag "bend" between two faces of one plane is a smooth edge for the hidden lines (it was a seam) and goes to the layer BEND. A marked thread gives three quarters of a thin circle in the layer THREAD, if its rim
is seen from the end where it begins.

Faults without a word, found by the review audit5:

- **Common parts as thin as the tolerance** (`mk_boolean_near`). Corners closer than four times the tolerance (1e-7 of the size) become one. A nut moved by 1e-5 on its bolt has an overlap of about that width: single corners of the strip were joined, and its volume was off by more than itself, also negative, while the
  test of the volumes allows tolerance times area. A common part smaller than ten times this error is computed again with a tenth and a hundredth of the tolerance, until no corners are joined and the volume is larger than its error. `edge_edge` records in `merged` when a vertex up to ten tolerances beside a crossing takes its place; before, false corners from rounding had to do that by chance. If neither settles it, a result below its own error is refused.
- **Seeds of moved splines** (`seeds` in `geom.cpp`) lie on the moved surface. They lay on the surface it was made from; for a spiral thicker on one side than half its pitch the next turn is nearer there, and the outline was found on the wrong turn.
- **A sheet that comes back to its own end.** `crossed` leaves out faces with a common edge, but a spiral can run through the wall at its own free edge. The wall consists of lines along the normals: each is cut with both sides of the sheet by itself, at the points of the edge and halfway between them.
- `thicken_parts` counts the whole sheet as a corner that failed: it called itself with the same sheet until Python's limit of recursion, minutes for splines.
- `check()` calls it "faces touch" where two faces of sheets have one tangent plane and stay on one side of each other. `fragment` makes a common edge or vertex there (next section).

## Shapes that only touch (`src/contact_lines.cpp`)
A Boolean divides faces along the curves in which they cross. A pipe on a plate has none, so its fragment had two edges less than it needed, and its mesh came apart.

- **Place** (`way`). For two surfaces there are at most two candidates (four for a tyre on a plane) in closed form: a generator, a circle about a common axis or a point, on the first surface, in expressions of the parameters. The same formulas in numbers decide (`touching`):
  the distance at five places, one tangent plane, and the surfaces on one side of each other. Crossing contacts, as of equal cylinders, belong to the Boolean, and so do surfaces that overlap by less than the tolerance: they have two curves close to each other.
- **Common edge** (`mk_fragment`). The line is cut with the faces of both shapes (`Common` of a wire and sheets), so its ends are vertices with the constraints of the outlines. The pieces are drawn on both shapes by a fragment with a wire, and the shapes, which now have an edge in common, are fused as usual.
  The Boolean itself is not changed, and shapes that do not touch cost one comparison of boxes and a few formulas for each pair of faces. Points are free vertices of the body; the mesher puts a node of every face there on which they lie.
- **Derivatives.** The edge follows the first surface. `degenerate` compares its velocity with those of both surfaces, now for common points too: a parameter that opens the contact is named.
- **Other pairs** (`closest`). Splines, and tori beside something without their axis: Newton from the best corner of the triangles, along the steep direction only, as the second derivative vanishes along a line of contact. Only pairs without a common edge are looked at, and one place for each.
- `check()` accepts faces that touch in one point if a vertex lies there on both.

*A cut as thin as the tolerance* takes off no more than its own error, tolerance times area. A finer tolerance would leave a step of 1e-6 that nobody wants to mesh, so the result stays and the warning tells the bound (`Model::off`).
It is worked out only where something was taken for the same, so other cuts cost nothing. The same bound holds for `fuse`, which does not tell it.

## Weld seams (`welds.py`)
- *Fillet welds* are what `chamfer` adds in a concave edge of the united parts, cut out again with the parts, so mitres, tubes and saddles need no code of their own. The throat over the leg is cos(angle in air / 2), an
  expression of the normals; edges are chamfered together only if this factor has equal values *and* derivatives (`_speeds`), as a web that is square only now opens on one side and closes on the other.
- *Pieces* are the common part of a bead and a window along a `Run`: a line, or the arcs of one circle. Their number is constant in the recipe and changes at a rebuild only.
- *Butt welds* are an outline in the plane across the joint, extruded or revolved. The outline is measured from the end face that is not cut (HV) or from the middle of the gap. Without a gap the two halves of an X are two solids.
- *One throat, different legs* (December 2026): below a web that leans, the bead across has another leg than those at the sides, and `chamfer` refuses that at a corner with concave edges. Each bead is made by itself and ends at
  the face of the web. The mitre is what the two triangular prisms, made longer than the corner, have in common: outside of both faces of the web, over the wall, under both beads. With equal legs this is the volume of the
  chamfer to rounding. Faces that are not plane are refused there.
- *Pieces* on a straight run between plane faces are prisms, and their legs must lie on the faces. A run goes on over edges in one line, as behind a butt weld. A whole seam is a prism as well where the chamfer finds no face to end
  on: a wide plate that ends on a narrow web.

## Touching parts and tags of edges in Booleans (`boolean.cpp`, showcase3)
- *Tags.* Two edges on one place become one piece, which has the tags of both. If that piece is an edge of an operand, a copy takes its place, because the operand and its other uses keep their tags.
- *Parts of one operand that touch* share no vertex on an edge that passes through the contact. If this vertex lies on the other operand, the edge is divided there at the start; before, the crossing got a second vertex on the
  same place. And where the curves on a face kiss, an edge that was whole until then is replaced by its pieces; before, the outline held both. Both ended in "inconsistent loops in face splitting".
- *Lines of contact last* (audit6, December 2026). `mk_seamless` and `mk_unify` ask `Lines` first: the faces on both sides of such a line are one surface, but if they became one face the line would lie inside of it, and
  the two solids would no longer share it. The question is transitive, as three faces in a row can be joined pairwise. Chamfer and draft make the plate anew without the line; `_touching_again` runs the fragment once more, only
  if the operand had a line and the result has none.
- *Gaps below the tolerance.* An edge of the contact that has no faces of its own is compared with the faces within the tolerance, not within the rounding; before, the two end points alone became common.
- *Bound of a fuse.* The volume that is lost is at most the merged distance times the smaller area. It is told only from 1e-9 of the volume on, and where the overlap is less than ten times this volume.

## Details by name (`details.py`)
- *Tables* hold only numbers that two open sources give; the docstrings name them. Two of them could be tested against themselves: the height g of an undercut F follows from its radius, its depth in the shoulder and 8 degrees
  for all twelve sizes, and the depths of centre holes B are those of A and the height of the chamfer.
- *Undercuts* are one revolved outline, lines and one arc; form E touches the shoulder. The places just beside its ends are classified, so a low shoulder or a short seat is refused, not cut to a sliver.
- *O-rings*: the number of the ring is checked by the diameter on which it sits, and the refusal lists the ones that fit.

## Involute splines (`toothed.py`)
- The flank is one Bezier curve of degree 9 through the involute at Chebyshev places of the angle of roll. The curve is smooth in this angle also at the base circle, where it is not in its length, so an interpolation by chords
  would be poor there. The factors are constant: the control points depend on module, diameter and clearance as the points do.
- A fillet circle of the radius q has its centre on the involute parallel to the flank, which is the same involute begun q / r_b farther round the base circle. At the root it touches the flank q before its own length of roll,
  at the tip q after it. If that is below the base circle, it touches the line to the axis. No equation has to be solved.

## What the survey of speed found (`props.cpp`, `distance.cpp`, `topo.cpp`, `mesh.cpp`, `offset.cpp`)
- *Measures with many parameters* (`Moving` in `props.cpp`). Derivatives go through the integrals in blocks of 8 parameters. A block only integrates the faces and outlines that depend on it; the others have zero derivatives.
- *The nearest point of a long edge* (`Edge::nearest`). A tree over the polyline, made at the first question and kept with the edge, gives the same place as the search of all its points.
- *Bounds of swept sections* (`rings` in `distance.cpp`). A tube along a helix is a product: its points are S = sum A_k(u) C_k(v) with the few functions C_k of the section. Bounds of the second derivatives
  of A_k and C_k add up to much closer bounds than those of the control net, so a coil needs fewer triangles. Pieces are divided until their deviation is small against the *width* of the faces, not only
  against the part: a wire is thousands of times thinner than its coil is long.
- *Limits of a search count from the size.* The search of `contact` may go through every piece of both parts before its limit starts. That of `crossings` looks, when its limit is reached, once more at 2000 candidates
  spread over all of them; before, it had only seen one end of two long faces. Both limits stay what they were for small parts. A search that ends at a limit is no proof that nothing is there.
- *A plane and a torus.* The bound of their distance had left out the radius of the tube: a ring through a plate did not interfere. It is now the distance of the plane from the centre less both radii in its direction.
- *Sizes across thin parts* (`across` in `mesh.cpp`). The nearest walls are asked first, and every node of the tree knows the smallest size below it: what cannot make the size smaller is left out. The nodes stay the same.
- *A sheet that comes back to its own end* (`mk_thicken`). Only triangles that the wall can reach are asked.
- *Ends of long faces* (`own` in `face_int`). An edge at the far end of a blend starts its integrals at the knot before it, and a rectangle makes up for it. The rectangle has two rows for every knot
  along v; where the edge has no more, as the tip of a wing, it is left out.
- *Seeds of offset surfaces* are evaluated by the patches, as the search that follows; blends make hundreds of offset surfaces.

## Faces that fit, and edges that are far (`distance.cpp`, `props.cpp`, `offset.cpp`)
- *Bolts in their holes* (`contact`). Shank and hole lie on one cylinder, so the search divided them to its last step. `facing`: two faces on one plane, cylinder, cone or sphere, within a tenth of the tolerance over both faces and with
  the material on different sides, only touch. `one_side`: a plane face and a face on one side of its plane, or a plane face outside of or inside a cylinder, have parts of their outlines in common at most, so they do not cross. Such a pair is
  still asked a dozen times whether a point of one part lies deep in the other; only then it is left. Once a contact is known, pairs of edges and pairs with a corner cannot change the answer either.
- *Panels along the edges* (`Integral::once` in `props.cpp`). Where the estimate of a face is too large only the edges with a large share of it are halved, as the panels along u before. The limit is the same, and the derivatives use the same panels.
- *Near chords* (`joined` in `meets_itself`). A seam of 12 m has one sagitta of 5 mm, more than a chord of the ring at its end is long, so every skin of a fuselage went to the exact search. Two such chords are halved with exact points, each with
  its own measured sagitta; what is not apart after eight steps goes to the search as before.
- *The own end of a cylinder* (`mk_thicken`). The wall of a sheet consists of radial lines there, which meet cylinders about the same axis at their ends only.
- Tried without gain: a cubic start for points of intersection edges (no Newton step less), and the sums of `moments_of` for spline faces (wings 4 to 7 % slower).

## Pictures, rays and flat crossings (`shade.cpp`, `hlr.cpp`, `distance.cpp`, `offset.cpp`)
- *Pictures.* The loops over all samples of `render.py` (depth buffer, depth maps of the lights, normals, smoothing) are in `shade.cpp`. They use the same formulas and the same random numbers as numpy did, so a picture keeps its pixels, but
  for one step of 255 in one of a million.
- *Rays of a drawing* (`Near::ray`). Whether a face hides a line is known at the first hit, so the search stops there. Newton's method starts only where the ray passes a triangle steeply against its deviation, or from the smallest pieces, which are all asked:
  along a surface it creeps to the point where the outline itself touches, hundreds of times for each ray.
- *Points of other outlines* (`cuts`). A root farther from an outline than four of its steps is not on it, and is not searched.
- *Flat crossings* (`search`). Two parts that overlap by 3e-6 have faces that stay near each other for a long way. The search raises its tolerance after every 5000 steps, passed its own bound and reported "nothing near", or the depth of the
  overlap, in one order of the parts. Where it ends without a proof it now asks `contact`, which finds the crossing itself. It does so only for what is left below 1e-4 of the size: deeper overlaps cross steeply enough to be found, but this limit is a choice and no proof.
- *Chords beside a common corner* (`beside` in `meets_itself`). They were left out, which was mostly hidden because other near chords led to the exact search. Two arcs from one corner lie in cones about their chords, with four times the sagitta over
  the length as the angle. Cones that are apart prove it; else both arcs are halved towards the corner, and what is still open after eight steps goes to the exact search.
- *Solver of the notebooks* (`notebooks/solid_fem.py`). Factors by nested dissection with dense matrices in single precision, as preconditioner of conjugate gradients that end at 1e-10.

## Near fits, blanks and eight corners (repairs1, December 2026)
- *Parts a little out of their sockets* (`cleared` in `contact`, `distance.cpp`). Two surfaces of one kind that nearly coincide were divided until the limit of steps, up to 17 s for a ring, and the answer then was what had been found so far. The height of
  one over the other is as smooth as the surfaces and no larger than their distance (`same_surface`), so on a piece it is a quadratic function up to a small part of that distance. Its Bernstein coefficients at six points prove that the piece does not cross, or, as long as no
  contact is known, that it does not touch. Of 460 random near fits the time fell from 201 to 38 s, and all searches of one kind of surface end by themselves.
- *Overlaps that were called contacts.* The dozen questions whether a point lies deep in the other part were all asked at neighbouring pieces, where the parts can stand clear of each other: `spread` asks once all over both faces. And a wall that was moved by
  much more than the tolerance lies near no face of the other part: `within` asks points of every face against the whole part, after 4000 steps or at the end. Ten of the 460 pairs were wrong before, up to 4e5 tolerances deep. The points are samples: an overlap in a small corner can still be missed.
- *Which thickness `unfold` means* (`_thinner` in `bending.py`). A sheet of the thickness h taken for a plate of its width w has walls of the thickness h with the area 2 L w beside a plate of the area L h. Thinner walls with more area than the plate therefore
  say that the largest plane face is a cut face. The next candidate is the largest plane one among them, so the thickness falls each time and the search ends.
- *Messages of limits that were tried.* A corner of plane faces has no length of its own: a refusal at one radius is a refusal at all (14 of 160 random corners), so the message no longer blames the radius. At corners with a curved edge the size decides (17 of 60 refused, all made with a smaller one).
  `ShellModel.mesh(element="tet")` silently gave triangles and is refused.
- *Three calls that became 3 to 12 % slower.* Points inside and distances of points: the sharper bound of the second derivatives (`SecondBound`, commit c812d87) summed over the spans of a knot row also where a piece lies within one, and the sums then never win; it is left out there.
  A coil read from STEP does the same work as before (839.0 and 839.2 million instructions for 5 turns). The time follows the place of the functions in the library: the older objects linked in the reverse order take 0.71 instead of 0.60 s. Differences of this size between two builds say nothing.

## Places along wires, copies, sides of sheets (`stations.cpp`, `stations.py`, `reshape.py`)
- *Two kinds of expressions.* `Arclen::at` is a series of second order about the present design, enough for shapes that a rebuild makes again. A user keeps the point of a station and builds on it, so `along` records four Newton steps
  in the expression: it finds the root S(x) = l again for other parameters. The polynomials reach half a piece beyond their piece; without this a place that left its piece by a morph was off by 1e-8 to 1e-7 of the size (rounding, amplified by the extrapolation).
- *Rebuild.* `Replay` copies expressions node by node. Coordinates measured on an edge cannot be copied, and polynomials fitted at the old values should not be. So the expressions of a station are nodes of their own, listed in `Anchors`; at such a node
  `Replay` asks Python, which rebuilds the wire and finds the places anew. Everything that hangs on them is copied as before. A model without stations has an empty list and pays nothing.
- *Speed of the curve.* `Arclen` halves its pieces until the points are exact. The speed converges later, at 1e-8 for an ellipse 2050 x 1200, so stations ask for `fine`. The other users keep their pieces, and their results every bit.
- *Copies* (`copies`). One pass over the frames with `mk_transform`; no Python object per copy and no growing copy of the list of bodies, as `collect` has. The first copy of a row without names is the shape itself.
- *Sides* (`orient`). The sign of n . v is looked at in all points of a triangulation, on plane faces its corners, where a linear function has its extremes. For whole sheets the integral over the triangles decides: for a direction it depends on the boundary only, so
  it is zero to rounding for a tube seen from the side.

## Calls for packages on top (`mesh.py`, `io.py`, `elements.py`, `planar.cpp`)
- *Rows.* `FEMesh._places` counts once, face by face, where the elements of every entity are in the arrays; `rows_of`, the Gmsh writer and `numbering` use it. The writer of `.inp` and `numbering` take the names and sets from one function (`_named_sets`), so they cannot differ;
  the tests read the written files with a reader of their own.
- *Meshes without a shape.* `ArrayMesh` is an `FEMesh` whose links to the kernel (`_m`, `_t`, `_q`, `_e`, `_v`, `shape`, `model`) are properties that raise. So no function can give a silent wrong answer: whatever needs the shape is refused, with the name of the
  function that the user called, which is the outermost frame inside of the package. `_sets` is None for all other meshes.
- *Their pictures* (`patches.py`). Elements with the same sets take the place of a face. The outside of solid elements are the sides that occur once, by sorted corners. An element of a surface on such a side is not drawn twice: the side gets its sets and
  keeps its own direction, outwards. A node has one normal for each part of a patch without a bend of 40 degrees or more, so a box in one set has sharp edges.
- *Look-ups* do not list the model. What a shape consists of never changes, so `Shape._numbers` keeps the numbers of its entities. Tags can come later: the table by tag (`_with_tag`) belongs to one state of the clock of the model, `Model._time`, which moves
  with every tag and every new shape. Nodes are never kept: `normals_at` reads them, and the parameters, in each call.
- *`normals_at` returns the feet only when asked.* They cost nothing, but a third result would break every `n, d = ...`. They are not superfluous: beyond the end of a spline surface x - n d is not the foot. The normal zero beyond the tip of a cone is the one that a
  pointed cone has always given; the chart of a cut cone goes on with the mirrored cone there.
- *`Model.carry`* (`carrying.py`) knows containers and dataclasses and searches all other objects for something of a model. If there is something, the object is refused: it would keep the old values without a word. The recipes of shapes do not take this way (`_tr`).
- *Part of a wire* (`Plane2::part`). `parting` decides whether a place stays in a joint for other parameters. If so, the vertex of the joint is taken; if not, the place is refused with the parameter.
- *Which side of the chain of an offset is inside* is read off at the places farthest out in eight directions. These were points of the polygons that stand for the curves. The polygon of an ellipse with the half axis 1640 is farther off the curve than a distance of 0.25, so the wire itself
  seemed to be outside of its parallel. Now the extremes are found on the curves. The chords to the points before and after the place decide the turn; tangents do not, as they have no reliable direction beside a cusp.
- *Direction of an offset.* The algorithm wants the wire to run counterclockwise, or the offset on the right, and turns it round if needed. The result is turned back.

## Names that no user gave (`tags.cpp`, `io.py`)

`side`, `start` and `end` come from the operation, and a model with many extrusions got sets of these names through all parts. The tag itself cannot say who gave it, and a mark for the whole model would mix the parts again as soon as
one of them is tagged. So `add_tag` puts a second entry beside the name, the name after the character 1, if the user or a file gives it. It is copied with the tags, so Booleans, copies and rebuilds need nothing of their own; `unify` keeps
faces apart that differ in it, as for every tag of the user. `shown` takes it out of what Python gets, and `automatic` lists the names without it, which `mesh_sets` and the files leave out.
The writers of STEP and IGES use `shown` as well, so the mark is in no file, and the names that a file has count as given (`import.cpp`).

## Edges, names and expressions: small public calls (`api.py`, `arguments.py`)

- *`measure()` of a face or an edge* is that of a shape made of this part alone, so there is one way to integrate. `centroid` is a tuple, as `Face.centroid` was.
- *Names that do not exist.* `no_attribute` makes the message for entities, shapes and models: first the words of other programs (`_ELSEWHERE`, `_PLACES`), then the nearest name of the class. Names with an underscore are what
  programs try, with `hasattr`, so nothing is compared for them.
- *Tags of edges* (`tagged_edges` in `tags.cpp`). The kernel has always copied them with the edges; what was missing was an operation of the recipe. An edge belongs to the faces beside it, so a copy with a tag needs copies of these faces;
  the operand and all shapes that share the edge stay as they were. Nothing else is new: Booleans, transformations, `carry` and `rebuild` treat the operation as `_tag`. A rule is not narrowed to corners, as it is for blends, because a name
  for a seam does no harm. In files of Gmsh the line elements come last, so the numbers of the other elements do not depend on them.
- *Derivatives of expressions* are those of `expr_rates`, which assemblies and drawings used already: forward, eight parameters at a time. They are methods of the model and not of `Expr`, because a constant has no model and so no number of parameters.
- *One edge of an offset* (`Plane2::whole`). The chain still consists of pieces that turn by less than 1.6 rad, since the search for crossings needs pieces that do not cross themselves. But the pieces between two tips lie on one interpolated
  curve, and pieces of one curve that nothing divides are written as one edge. Its two ends are never the same vertex.
- *Sizes that must stay positive* (`_sized`). `_replay` calls the recorded operations and not the public functions, so their checks did not run; and `rect` and `slot` are recorded as a polyline or a wire, which has no size any more. The
  shape keeps the expressions of these sizes, and `_replay` looks at their values: 1 to 4 microseconds of 80 for a box. The kernel itself refuses negative radii.
