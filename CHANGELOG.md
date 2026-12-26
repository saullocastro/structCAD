# Changelog

The versions follow [semantic versioning](https://semver.org). Before 1.0 a minor version may change the interface; such changes are listed first.

## Unreleased

The first release.

- **Parameters and gradients.** Every number that defines a shape can be an expression of design parameters. Measures and the positions of all mesh nodes have
  exact derivatives, forward and adjoint. `morph` moves a mesh, `rebuild` makes the shape again with a new topology.
- **Solids.** Primitives, extrusions, revolutions, sweeps, lofts, Coons and Gordon surfaces, filling of holes; Booleans and general fuse; fillets, chamfers, offset,
  shelling, thickening, draft; holes, ribs, grooves; removal of features; healing.
- **Curves and surfaces.** Lines, conics, helices and NURBS; interpolation and approximation of points; planar wires with offset, corners and trimming;
  elliptical arcs.
- **Meshes.** Line, triangular, quadrilateral, tetrahedral, hexahedral, wedge and pyramid elements, linear and quadratic, on the exact geometry; conforming meshes of parts that
  touch; rows of elements along edges, layers of swept solids, division into parts for hexahedra; equal meshes on opposite faces of unit cells; Abaqus, Nastran, Gmsh and VTK files.
- **Structural design.** Section properties with torsion and warping, mid-surfaces, stiffened panels, ribs, spars and stringers, masses, nodal loads, sets from tags; shell models from solids with
  steps, feet, lap joints and several bodies, with thickness, offset and links.
- **From results to geometry.** Exact shapes from deformed meshes, triangles and point data; parameters fitted to a target; free-form deformation.
- **Exchange.** STEP and IGES in both directions, glTF, OBJ, STL; VRML out.
- **Views.** Interactive pages for notebooks and browsers.
- **Drawings.** Hidden lines, sections, details, dimensions with tolerances, symbols, balloons and parts lists, measured on the model; SVG, PDF, DXF.
- **Assemblies.** Constraints between parts with derivatives of the positions, interference, mass, parts list, exploded views.
- **Annotations.** Dimensions, tolerances, datums and materials on faces, written to and read from STEP AP242; volume, area and centroid compared.

What is and is not covered compared with OpenCASCADE is in `docs/COVERAGE.md`, the known limits of the mesher as well.
