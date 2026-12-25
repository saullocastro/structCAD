# Coverage compared with OpenCASCADE

OpenCASCADE has grown for about 30 years; structCAD 0.1 covers the core that structural models need. "Partial" says what is missing.

| OCCT area | structCAD | notes |
|---|---|---|
| Lines, circles, ellipses, parabolas, hyperbolas, B-spline/NURBS curves | done | conics exact |
| Helix | done | `helix()`: cylindrical, conical; interpolated to 1e-11 of the size |
| Interpolating splines and surfaces | done | `spline()` with free or given tangents at each end, also closed; `surface_through()` for a grid of points; time proportional to the number of points |
| Least-squares approximation of points | done | `approximate()`, `approximate_surface()` with a tolerance or a number of control points; points in rows only, no scattered points |
| Planes, cylinders, cones, spheres, tori, NURBS surfaces | done | regular charts without seams; a side of a NURBS patch may shrink to a point |
| Offset curves and surfaces | partial | surfaces: used by `offset()`, `shell()` and `thicken()`; pipes around edges as cylinders, tori and rational splines |
| Offset of planar wires | done | `offset_wire()`: closed and open wires of any curves, round, sharp and natural joints, one wire at a time. Refused: wires that cross themselves; sharp joints that bring edges of one line to overlap |
| Fillets, chamfers, trimming and extending of planar wires | done | `fillet_corners()`, `chamfer_corners()`, `trim()`, `extend()` |
| Primitives: box, wedge, polyhedron, cylinder, cone, sphere, torus | done | `wedge()` as `BRepPrimAPI_MakeWedge`, the top may be an edge or a point |
| Extrude, revolve | done | profiles may touch the axis, splines too |
| Loft (ruled, smooth) | done | sections with different numbers of edges and with holes, points or edges at the ends, closed lofts, end slopes as vectors, perpendicular to the section or tangent to neighbouring faces, along a spine. Not: slopes for sections with holes or that are points; an oblique cone or a spline dome gives a pole, where quadratic tetrahedra can be inverted (reported by the mesh) |
| Sweep | done | faces with holes and open wires; lines and arcs exact, splines to 1e-11 of the path length; minimal, Frenet, fixed and upright frames, guide curve (with contact), laws of twist and scale, several sections, closed paths in space (`twist="close"`), mitred or round corners, bend radius. Refused with a message: a section with corners at a kink where the path leaves the plane of the kink, kinks with several sections or with a frame other than minimal or fixed, a Frenet frame at an inflection |
| Features (BRepFeat): hole, rib, groove, prism up to a face or a body | done | `hole()` with counterbore, countersink and tip, `rib()`, `groove()` along planar wires, `extrude_to()`, `until()` for any extruded, revolved or swept solid. A face surface counts without its outline |
| Booleans: fuse, cut, common, general fuse | done | tolerance 1e-7 of the size; closed intersection loops smaller than a facet can be missed; cuts exactly through a cone tip work, exactly through the pole of a spline dome they can be refused with a message (2 of 20 random planes); a plane that grazes a face next to a line of tangency can be refused too |
| Unify same-domain faces and edges | done | `unify()`: planes and straight edges, only if coincident for all parameter values |
| Fillets | partial | constant radius, linear laws, and laws through points of a chain; any edge between planes, cylinders, cones, spheres, tori and NURBS faces, along smooth chains and across seams; exact surfaces for straight edges between planes and coaxial circles, made in place in a time linear in the number of edges, with convex and concave corners. Corners of three faces with two or three filleted edges, equal or varying radius, one convex and two concave edges or the reverse, also where two fillets reach the sharp third edge at different points (drafted bosses, wing roots); corners of more edges where one ball touches all faces for all parameter values. Missing: other corners of more than three edges, a convex and a concave fillet next to a sharp third edge (`method="exact"` makes some of them), laws through points at corners, edges that change from convex to concave |
| Chamfers | partial | one distance, two distances, or distance and angle, measured as in OCCT; the same edges, chains and seams as fillets; exact planes and cones where they are exact for all parameter values, made in place; ends flush with two faces in one plane; corners of two and three edges. Missing: corners of more than three edges or with convex and concave edges |
| Offset and shelling of solids | partial | `offset()`, `shell()`: all face types, a distance per face, sharp or round joints (`offset`), corners of any number of faces up to 8, change of topology (faces that vanish, gaps that close, parts that separate). Refused with a message: round joints at edges that end smoothly or change from convex to concave; with a change of topology also tips of cones, faces with a radius below the distance that end at a sharp edge, inward and outward distances mixed. `shell()` has sharp joints only |
| Thickening of sheets | partial | `thicken()`: sheets of all face types with any number of faces at an edge (T, cross, star), webs that end within a face, folds between curved faces at any angle to the free edge, mitred corners. Refused: one-sided thickness of sheets without two sides, parts that run into each other, a web that ends at a fold |
| Draft | partial | `draft()`: all face types with the walls that join them smoothly, any neutral plane and direction; same topology. Refused: walls that do not reach the neutral plane or are normal to the direction somewhere, general faces that close around the direction in one piece. Missing: a curved parting line as the neutral curve, walls divided at the parting line |
| Coons and Gordon surfaces | done | `coons()`: 3 or 4 sides, position only; `gordon()`: nets of curves |
| Surface filling, N-sided patches | done | `fill()`, `fill_hole()`: position, tangency, curvature, inner points (up to 20); up to 16, 10 or 8 corners, none that turns inwards. Curvature is approximate near corners; no curves inside the patch as constraints |
| Transformations | done | non-uniform scaling for planar and NURBS geometry |
| Mass properties | done | **plus exact parameter derivatives** |
| Point classification, bounding box | done | |
| Minimum distance between shapes | done | `distance()`, `distances()` (many points, signed), `interferes()`, `Model.clearance()`, `thickness()`: nearest points, all solutions, lower bound, **exact derivatives**. The bound is a strict proof for faces with exact second-derivative bounds; edges and offset NURBS faces use sampled bounds |
| Shape healing | done | `check()`, `heal()`: sewing, vertices, tiny edges, slivers, orientation of closed shells, gaps closed by exact intersections; on request holes (plane or tangent patch), sides of open sheets, small features, faces that run through each other if exactly one closed part is left (`crossings()` gives the curves); `info["changes"]` lists all. Missing: repair of wrong surfaces |
| Defeaturing (OCCT: `BRepAlgoAPI_Defeaturing`) | done | `defeature()`: holes, pockets, bosses, blends and nets of blends, by selection or size, with derivatives. Refused: grooves that divide a neighbour, neighbours that are splines and would have to be longer |
| Dimensions of shapes without parameters (no counterpart in OCCT) | done | `dimension()`: distances of planes, axes and centres, radii of holes and blends, on imported or recognised shapes; same topology only |
| STEP | done | export and import (`Model.read_step`, `docs/DESIGN.md`): AP203/214/242 B-rep solids and sheets, all analytic and spline surfaces, assemblies, units; names, colours and layers as tags. Export of assemblies with placements. Not read: colours of single uses of a part in an assembly, tolerances and other annotations, tessellated shapes. Edges that are lines, conics or iso curves are written as such, others as splines to 1e-9 of their length; the error is returned. Imported dimensions are numbers, so derivatives start with the features added to them |
| IGES | done | import: `Model.read_iges`: solids, shells, trimmed and untrimmed surfaces (sewn), instances, groups, units, names as tags; limits in `docs/DESIGN.md`; colours are not read. Export (`iges_out.py`): solids (186), trimmed (144) and bounded (143) surfaces, names, colours, numbered levels, assemblies as subfigures; edges as in STEP |
| glTF, OBJ, VRML | done | export: shaded models with the normals of the exact surfaces, chosen deflection and angle, colours by tag, assemblies. Import of glTF, GLB and OBJ as triangles, see below; no import of VRML, no Draco compression |
| STL | done | export: watertight, chosen deflection and angle. Import: text and binary, see below |
| Triangles to exact faces (no counterpart in OCCT) | done | `read_stl()`, `read_obj()`, `read_gltf()`, `from_triangles()`: planes, cylinders, cones, spheres, tori with standard deviations and doubts, tangent neighbours exactly tangent; smooth regions with four sides as splines. Noise up to about 1/300 of the smallest radius. Else plane triangles, with a message |
| Deformed shapes from finite element results (no counterpart in OCCT) | done | `mesh.field()`, `mesh.deformed()`, `Shape.deformed()`, `imperfection()`, `jig_shape()`: solids, sheets and wires of all face types, same topology and tags; rigid and linear maps exact, others as splines of degree 5 with measured errors, **exact or total derivatives**. One smooth map for the whole part: not for slits that open; self-contact is only warned about |
| Parameters from a target (no counterpart in OCCT) | done | `Shape.fit()`: least squares to deformed meshes, fields, points and other shapes, with bounds, rigid motion, weights and regularisation; remaining distances, standard deviations, parameters that cannot be told apart, **exact derivatives with respect to the target**. A local method: far starts can end in another minimum |
| Free-form deformation (no counterpart in OCCT) | done | `Shape.control_points()`, `Shape.free_form()`: box or patch of B-spline control points on top of the design parameters, sides where the displacement fades out, sparse matrix that drives mesh nodes, **exact derivatives**. The net is a box, not a curved lattice |
| Faces as B-splines for isogeometric analysis (OCCT: `BRepBuilderAPI_NurbsConvert`, without quadrature) | done | `Face.spline()`, `splines()`: one rational patch per face, exact except for offsets of splines (measured error), positive weights; elements inside, outside and cut, `trimmed_quadrature()` with positive weights, `edge_quadrature()` for joints of any number of faces, **with derivatives**. Not: outlines around a whole cylinder without a seam, patches fitted to several faces |
| Viewer | done | `show()` of shapes, assemblies and meshes: a self-contained page for notebooks and browsers, with tags, nodal fields and vectors |
| Hidden-line removal | done | `project()` of shapes and assemblies, parallel and perspective: exact visible and hidden pieces of sharp and smooth edges and outlines, **with derivatives**. Solids that overlap are reported, their common curve is not drawn |
| Drawings | partial | `Drawing`: standard views in first and third angle, `section()` views with hatching, linear, radius, diameter and angle dimensions measured on the model, title block; SVG, PDF, DXF R12. Missing: centre lines, tolerances, detail and broken-out views, associative dimensions in DXF |
| Assemblies, colours, layers | partial | `Assembly` for export and display; colours and layers are tags of faces, kept through operations; no application framework |
| Surface triangulation | done | `tessellate()` for display: closed, exact normals, proven deflection (measured on offsets of splines and on free edges), derivatives of the nodes; quality meshes with `mesh()` |

## Beyond OpenCASCADE
- all geometry as expressions of design parameters; rebuild from the recorded recipe
- derivatives of measures and of all mesh nodes, forward and adjoint
- finite element meshes: line, tri, quad, tet, hex and wedge, linear and quadratic, on exact geometry
- conforming non-manifold models (stiffened shells) with `fragment`
- section properties with torsion, shear centre, warping and shear correction factors, error estimate and derivatives (`structcad.structural`); homogeneous sections only
- mid-surfaces of thin-walled solids with a varying thickness. Not: steps of the thickness and lap joints (open sheets only), webs at different places of the two sides of a plate, feet on a skin
- flat stiffened panels (blade, T, I, Z, hat) as solid, shell or beam model; ribs and spars in a wing as sheets. Not: curved panels, solid ribs and spars
- nodal loads for all element types, material axes, sets and masses of parts
- node sets from tags; Abaqus, Nastran, Gmsh and VTK output

## Meshing limits
- hexahedra and wedges need a sweepable solid (one target face; one or several source faces; stacks; upright sheets with four edges inside); `"wedge"` fills the
  others with tetrahedra, with a warning, and is refused if none can be swept; the message gives the solid and the reason
- slim cones mesh down to a half angle of 3 degrees; triangles at such a tip are narrow by nature (12 degrees at a half angle of 9)
- quadratic elements much larger than the wall thickness of a strongly curved part could be inverted: the mesh is refined there, with a warning if that is not enough
- all-quad surface meshes cannot be combined with tetrahedra
- sheets, edges and vertices inside a solid are kept by tetrahedra; a sheet that ends inside a sweep or lies across it is refused for hexahedra
- a ring of solids that are swept into each other all the way round is refused for one of them
- mid-side nodes follow the geometry; check `quality()["..."]["inverted"]` on coarse curved meshes
- tetrahedra grow inside to `inner` = 1.25 times the size: 0.82 to 0.98 times the number of Gmsh's Delaunay mesher at the same size, and in two elastic problems with closed
  solutions 1 to 10 % less error for the same number of unknowns (`verification/gmsh/elastic.py`)
- thin walls: elements at most twice the thickness, down to a fifth of the size (smallest dihedral angle 14 to 24 degrees); walls thinner than a tenth of the size stay flat
  unless they are swept (`thin="sweep"`); `report` gives the smallest angle
- solids with deep narrow notches: 660 of 660 random ones are meshed; at the tip of a notch the angles are those of the geometry
- one thread; Gmsh's HXT is still about 4 times faster for 1e6 tetrahedra
