# Coverage compared with OpenCASCADE

OpenCASCADE has grown for about 30 years; structCAD 0.1 covers the core that structural models need. "Partial" says what is missing.

| OCCT area | structCAD | notes |
|---|---|---|
| Lines, circles, ellipses, B-spline/NURBS curves | done | no hyperbola, parabola |
| Interpolating splines | done | least-squares approximation missing |
| Planes, cylinders, cones, spheres, tori, NURBS surfaces | done | regular charts without seams; a side of a NURBS patch may shrink to a point |
| Offset curves and surfaces | partial | surfaces: used by `offset()` and `shell()`; no offset of wires |
| Primitives: box, cylinder, cone, sphere, torus | done | wedge: use `polygon().extrude()` or `loft` |
| Extrude, revolve | done | profiles may touch the axis, splines too |
| Loft (ruled, smooth) | done | equal number of edges per section |
| Sweep | partial | faces with holes and open wires; lines and arcs exact, splines to 1e-9 of the path length; mitred kinks between lines and arcs in one plane; closed paths. Missing: kinks next to splines or out of the plane of an arc, round corners, guide curves, twist |
| Booleans: fuse, cut, common, general fuse | done | tolerance 1e-7 of the size; closed intersection loops smaller than a facet can be missed; cuts exactly through a cone tip work, exactly through the pole of a spline dome they can be refused with a message (2 of 20 random planes); a plane that grazes a face next to a line of tangency can be refused too |
| Unify same-domain faces and edges | done | `unify()`: planes and straight edges, only if coincident for all parameter values |
| Fillets | partial | constant radius, linear laws, and laws through points of a chain; any edge between planes, cylinders, cones, spheres, tori and NURBS faces, along smooth chains and across seams; exact surfaces for straight edges between planes and coaxial circles. Corners of three faces with two or three filleted edges, equal or varying radius, one convex and two concave edges or the reverse, also where two fillets reach the sharp third edge at different points (drafted bosses, wing roots); corners of more edges where one ball touches all faces for all parameter values. Missing: other corners of more than three edges, a convex and a concave fillet next to a sharp third edge (`method="exact"` makes some of them), laws through points at corners, edges that change from convex to concave |
| Chamfers | partial | one distance, two distances, or distance and angle, measured as in OCCT; the same edges, chains and seams as fillets; exact planes and cones where they are exact for all parameter values; corners of two and three edges. Missing: corners of more than three edges or with convex and concave edges |
| Offset and shelling of solids | partial | `offset()`, `shell()`: all face types, NURBS faces are continued past their boundary where a sharp edge needs it; same topology, sharp corners. Refused with a message if the wall is too thick (checked at sample points) or if more than three faces at a corner cannot all move |
| Thickening of sheets | partial | `thicken()`: folded and curved sheets of all face types, with mitred corners and walls along the normals; no three faces at one edge (thicken the parts and fuse them); a sharp fold between curved faces must meet the free edge at a right angle, else the side walls have no common corner (make a solid and use `shell()`); may refuse one-sided walls when parts of the sheet are closer than twice the thickness |
| Draft | partial | `draft()`: planes, cylinders and cones along the pull direction, extruded splines, with the walls that join them smoothly; same topology. Missing: spheres, tori, general splines, a neutral plane that is not normal to the direction for curved walls |
| Surface filling, N-sided patches | missing | |
| Transformations | done | non-uniform scaling for planar and NURBS geometry |
| Mass properties | done | **plus exact parameter derivatives** |
| Point classification, bounding box | done | |
| Minimum distance between shapes | missing | |
| Shape healing | missing | |
| STEP | done | export and import (`Model.read_step`, `docs/DESIGN.md`): AP203/214/242 B-rep solids and sheets, all analytic and spline surfaces, assemblies, units, names as tags. Not read: colours, tolerances and other annotations, tessellated shapes. Imported dimensions are numbers, so derivatives start with the features added to them |
| IGES | import | `Model.read_iges`: solids, shells, trimmed and untrimmed surfaces (sewn), instances, groups, units, names as tags; limits in `docs/DESIGN.md`. No export |
| glTF, OBJ, VRML | missing | |
| STL | partial | export, watertight |
| Hidden-line removal, viewer | missing | |
| Assemblies, colours, application framework | missing | tags on faces and edges are kept through operations and exported |
| Surface triangulation | done | quality meshes instead of display facets |

## Beyond OpenCASCADE
- all geometry as expressions of design parameters; rebuild from the recorded recipe
- derivatives of measures and of all mesh nodes, forward and adjoint
- finite element meshes: line, tri, quad, tet, hex and wedge, linear and quadratic, on exact geometry
- conforming non-manifold models (stiffened shells) with `fragment`
- node sets from tags; Abaqus, Nastran, Gmsh and VTK output

## Meshing limits
- hexahedra and wedges need a sweepable solid; other solids get tetrahedra
- slim cones mesh down to a half angle of 3 degrees; triangles at such a tip are narrow by nature (12 degrees at a half angle of 9)
- quadratic elements much larger than the wall thickness of a strongly curved part could be inverted: the mesh is refined there, with a warning if that is not enough
- all-quad surface meshes cannot be combined with tetrahedra
- sheets embedded inside a solid are not yet respected by the solid mesh
- mid-side nodes follow the geometry; check `quality()["..."]["inverted"]` on coarse curved meshes
- tetrahedra keep the requested size inside the solid (mean inner edge 1.00 to 1.05 h); Gmsh coarsens it to about 1.4 h, so at
  the same size structCAD gives 1.6 to 1.9 times more elements (`verification/gmsh/edges.py`)
- thin walls: keep the size below about twice the thickness, otherwise dihedral angles drop to 0.2 to 3 degrees; check `quality()`
- a few extreme polyhedra (deep narrow notches) are refused with a message instead of being meshed
