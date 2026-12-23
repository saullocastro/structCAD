# Coverage compared with OpenCASCADE

OpenCASCADE has grown for about 30 years; structCAD 0.1 covers the core that structural models need. "Partial" says what is missing.

| OCCT area | structCAD | notes |
|---|---|---|
| Lines, circles, ellipses, B-spline/NURBS curves | done | no hyperbola, parabola |
| Interpolating splines | done | least-squares approximation missing |
| Planes, cylinders, cones, spheres, tori, NURBS surfaces | done | regular charts, no seams or poles |
| Offset curves and surfaces | missing | evaluation exists in the kernel, no feature uses it |
| Primitives: box, cylinder, cone, sphere, torus | done | wedge: use `polygon().extrude()` or `loft` |
| Extrude, revolve | done | revolving a spline that touches the axis: missing |
| Loft (ruled, smooth) | done | equal number of edges per section |
| Sweep | partial | smooth open paths, approximated through stations; no kinks, no guide curves |
| Booleans: fuse, cut, common, general fuse | done | tolerance 1e-7 of the size; closed intersection loops smaller than a facet can be missed |
| Unify same-domain faces and edges | done | `unify()`: planes and straight edges, only if coincident for all parameter values |
| Fillets, chamfers | partial | straight edges between planes, circular edges between coaxial surfaces; spherical corners; no variable radius, no general blends |
| Draft, shelling, thick solids | missing | |
| Surface filling, N-sided patches | missing | |
| Transformations | done | non-uniform scaling for planar and NURBS geometry |
| Mass properties | done | **plus exact parameter derivatives** |
| Point classification, bounding box | done | |
| Minimum distance between shapes | missing | |
| Shape healing | missing | |
| STEP | partial | export done; import missing |
| IGES, glTF, OBJ, VRML | missing | |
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
- all-quad surface meshes cannot be combined with tetrahedra
- sheets embedded inside a solid are not yet respected by the solid mesh
- mid-side nodes follow the geometry; check `quality()["..."]["inverted"]` on coarse curved meshes
