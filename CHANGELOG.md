# Changelog

The versions follow [semantic versioning](https://semver.org). Before 1.0 a minor version may change the interface; such changes are listed first.

## Unreleased

The first release: a CAD kernel in C++ with a Python interface, and a mesher for finite elements.

- **Parameters and gradients.** Dimensions can be expressions of design parameters. Measures and all mesh nodes have exact derivatives, forward and adjoint; `morph` moves a mesh, `rebuild` makes the shape again.
- **Solids.** Primitives, extrusions, revolutions, sweeps, lofts, Booleans, fillets, chamfers, offsets, shells, draft, holes, ribs, removal of features, healing.
- **Curves and surfaces.** Lines, conics, helices, NURBS, Coons and Gordon surfaces, interpolation and approximation, planar wires with offset and trimming.
- **Meshes.** Lines, triangles, quadrilaterals, tetrahedra, hexahedra, wedges and pyramids, linear and quadratic, on the exact geometry; rows of elements around holes, layers in swept solids, equal nodes on opposite sides; common nodes where parts touch; Abaqus, Nastran, Gmsh and VTK files, with sets or property numbers from tags.
- **Structural design.** Section properties with torsion and warping, mid-surfaces, stiffened panels, masses, nodal loads, shell models from solids, spline patches for isogeometric analysis.
- **Sheet metal, threads, welds.** Flanges, hems, joggles and blanks; metric and trapezoidal threads, keyways, grooves for rings, undercuts, centre holes and splined shafts by the names of their standards; fillet and butt welds as solids with throat areas.
- **Distances and checks.** Distances, clearances and wall thicknesses with derivatives; `check` lists defects with their places, `heal` repairs many of them.
- **From results to geometry.** Shapes from deformed meshes, triangles and points; parameters fitted to a target; free-form deformation.
- **Exchange.** STEP, IGES, glTF, OBJ and STL in both directions, VRML out; dimensions, tolerances and materials in STEP AP242.
- **Drawings and views.** Hidden lines, sections, details and dimensions in SVG, PDF and DXF; interactive pages for notebooks and browsers; still pictures with shading.
- **In the browser.** An application that opens models and runs scripts without an installation.
- **Assemblies.** Constraints between parts with derivatives of the positions, interference, mass, parts lists.
- **Documentation.** A user guide, pages on the theory, the reference of all functions, 42 notebooks with stored results, and a guide for language models.

Python 3.10 or newer on Linux, macOS and Windows; NumPy is the only package needed.

There is no finite element solver. `docs/COVERAGE.md` in the repository compares the scope with OpenCASCADE and names the known limits.
