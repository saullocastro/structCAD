# Decisions
| no. | date | decision | reason |
|---|---|---|---|
| D1 | 2026-12-23 | Own kernel, no OCCT/Gmsh/ESP code linked | the task asks for an engine compared with them; free choice of licence |
| D2 | 2026-12-23 | Geometry is a DAG of expressions evaluated with dual numbers | exact derivatives everywhere from one implementation |
| D3 | 2026-12-23 | Vertices and intersection edges are implicit (Newton in double, one step in duals) | implicit function theorem gives exact derivatives through Booleans |
| D4 | 2026-12-23 | Regular charts: half cylinders, stereographic hemispheres, developed cones | no seams or degenerate edges in Booleans and meshing |
| D5 | 2026-12-23 | Nodal gradient = derivative of a frozen harmonic node map | well defined, checkable by finite differences, cheap adjoint |
| D6 | 2026-12-23 | BSD-3-Clause licence | decided by the author (Q1); same as crashproof |
| D7 | 2026-12-23 | Python environments `structcad` (build) and `structcad_ref` (OCCT 8.0.1, Gmsh 4.15.2) | OCCT and Gmsh run there, so DelftBlue is needed only for ESP |
| D8 | 2026-12-23 | Private GitHub repository saullocastro/structCAD; public only when the author says so | decided by the author (Q3) |
| D9 | 2026-12-23 | Next features: structural modelling (general fillets first), then STEP and IGES import | decided by the author (Q2: A then B) |
| D10 | 2026-12-27 | `spline(closed=True)` is the periodic spline (C2); the older one with central differences at two points is gone, without an option | nothing is released, so no part depends on it; the result no longer depends on which point is given first; a cam, an offset or a fillet needs the curvature |
