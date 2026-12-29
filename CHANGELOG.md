# Changelog

The versions follow [semantic versioning](https://semver.org). Before 1.0 a minor version may change the interface; such changes are listed first.

## Unreleased

**Better quadrilaterals between openings and borders.** Elements with a corner below 45 or above 135 degrees get other connections. Webs of beams with holes, notches and ribs have less than half as many, and Abaqus names a third fewer S4 elements distorted; the worst corner and the smallest height of a mesh never get worse. Meshes without such elements are unchanged.

**Changed: sets of meshes.** Files for Abaqus and Gmsh, `numbering` and `mesh_sets` no longer have the sets `side`, `start` and `end` where an extrusion, a revolution, a sweep or a loft gave these names to its faces: they mixed the parts of a model. In a file of Gmsh a face without another tag now has no physical group, and one with a tag of the user after such a name has that group. The sets are there as before if the user gives the name with `tag`, or if an imported file has it, and with `sets="all"`: `mesh.export("part.inp", sets="all")`, `mesh_sets(mesh, sets="all")`. The shapes keep the tags, so `faces_with("side")`, `nodes_of("end")`, `sizes={"side": ...}`, colours and `pid={"side": 1}` for Nastran work as before.

**New: small calls for packages on top.**

- `Edge.centroid`, the centre of the length, like that of `Face`; `measure()` of a single edge or face gives it with its derivatives. An attribute that does not exist is answered with the nearest one that does.
- `Shape.tag_edges(name, rule)` tags edges as `Shape.tag` tags faces: the rule is looked at again by `rebuild`, and the tag passes through Booleans, copies, blends and `Model.carry` into meshes and files. Files for Gmsh now have line elements for the edges with a tag; before, their physical group was empty.
- `Model.gradient(x)` and `Model.sensitivity(x, name)` give the derivatives of expressions.
- `offset_wire(..., whole=True)` keeps a moved edge as one edge where it is smooth, with the same accuracy, and `info["error"]` says how large the distance from the exact parallel is.

**Changed: negative sizes in `rebuild`.** A box, a rectangle, a slot, a torus or a helix whose size turns negative in `rebuild` or `carry` is refused, as in the call that makes it. Before, the first two lay on the other side of their origin without a word.

The first release. structCAD is a CAD kernel in C++ with a Python interface, and a mesher for finite elements, for parts whose dimensions change: by hand, in a study or with an optimiser.

- **Parameters and derivatives.** Every dimension can be an expression of design parameters. Volumes, areas, inertia, distances and all mesh nodes have exact derivatives, forward and adjoint. `morph` moves a mesh, `rebuild` makes the shape again, `Model.carry` repeats several shapes and expressions in one new model.
- **Solids and sheets.** Primitives, extrusions, revolutions, sweeps, lofts, Booleans, fillets, chamfers, offsets, shells, draft, holes, ribs and grooves.
- **Curves and surfaces.** Lines, conics, helices, NURBS, splines through or near points, Coons and Gordon surfaces, filled holes, offset and trimming of planar wires, the part of a wire between two places.
- **Meshes.** Lines, triangles, quadrilaterals, tetrahedra, hexahedra, wedges and pyramids, linear and quadratic, with common nodes where parts touch; rows of elements around holes, in rings and in strips, layers through a thickness, numbers of elements rounded up or to the nearest, equal nodes on opposite sides, one mesh for equal plane faces. Files for Abaqus, Nastran, Gmsh and VTK, with sets from tags. Elements, sizes, smallest heights and exact normals of every part, the numbers of nodes, elements and sets in the files, and meshes made of arrays, which can be shown as well.
- **Structural design.** Section properties with torsion and warping, mid-surfaces and shell models of thin-walled solids, flat stiffened panels, masses, nodal loads, spline patches for isogeometric analysis.
- **Sheet metal, machine details, welds.** Flanges, hems, joggles and flat blanks; threads, keyways, ring grooves, undercuts, centre holes and involute splines by the names of their standards; fillet and butt welds as solids.
- **Assemblies.** Constraints between parts, with derivatives of the positions; interference, clearance, mass and parts lists.
- **Imported parts.** `check` lists defects, `heal` repairs many of them, `defeature` removes holes and blends, `dimension` gives a part without history parameters. Triangles become exact planes, cylinders, cones, spheres and tori.
- **From results to geometry.** Solids from deformed meshes, shapes that are right under load, parameters fitted to a target, free-form deformation.
- **Files.** STEP, IGES, glTF, OBJ and STL in both directions, VRML out; dimensions, tolerances and materials in STEP AP242.
- **Drawings and views.** Sections, details, dimensions and hidden lines in SVG, PDF and DXF; interactive views in notebooks; still pictures.
- **In the browser.** [An application](https://saullocastro.github.io/structCAD/main/app/) opens models and runs scripts without an installation.

**What it does not do.** It has no finite element solver and no editing with the mouse. Hexahedra need solids that can be swept or divided into such parts. A derivative holds within one topology. Some corners, offsets and drafts are refused, with a message that says where. The [page of limits](https://saullocastro.github.io/structCAD/main/guide/13_limits.html) has the list.

**Install.** `python -m pip install structcad`, with Python 3.10 or newer on Linux, macOS or Windows; NumPy is the only package needed. The [documentation](https://saullocastro.github.io/structCAD/) has a user guide, the reference of all functions and 42 worked notebooks.
