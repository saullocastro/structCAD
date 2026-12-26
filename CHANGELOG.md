# Changelog

The versions follow [semantic versioning](https://semver.org). Before 1.0 a minor version may change the interface; such changes are listed first.

## Unreleased

The first release: a CAD kernel in C++ with a Python interface, and a mesher for finite elements.

- **Parameters and gradients.** Dimensions can be expressions of design parameters. Measures and all mesh nodes have exact derivatives, forward and adjoint; `morph` moves a mesh, `rebuild` makes the shape again.
- **Solids.** Primitives, extrusions, revolutions, sweeps, lofts, Booleans, fillets, chamfers, offsets, shells, draft, holes, ribs, removal of features, healing.
- **Curves and surfaces.** Lines, conics, helices, NURBS, Coons and Gordon surfaces, interpolation and approximation, planar wires with offset and trimming.
- **Meshes.** Lines, triangles, quadrilaterals, tetrahedra, hexahedra, wedges and pyramids, linear and quadratic, on the exact geometry; common nodes where parts touch; Abaqus, Nastran, Gmsh and VTK files.
- **Structural design.** Section properties with torsion and warping, mid-surfaces, stiffened panels, masses, nodal loads, shell models from solids.
- **From results to geometry.** Shapes from deformed meshes, triangles and points; parameters fitted to a target; free-form deformation.
- **Exchange.** STEP, IGES, glTF, OBJ and STL in both directions, VRML out; dimensions, tolerances and materials in STEP AP242.
- **Drawings and views.** Hidden lines, sections, details and dimensions in SVG, PDF and DXF; interactive pages for notebooks and browsers.
- **Assemblies.** Constraints between parts with derivatives of the positions, interference, mass, parts lists.

There is no finite element solver. `docs/COVERAGE.md` in the repository compares the scope with OpenCASCADE and names the known limits.
