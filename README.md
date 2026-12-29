# structCAD

Parametric, differentiable CAD and finite element meshing for structural design. C++17 kernel, Python interface.

![A bracket, its mesh, and how fast each node moves when the wall gets higher](https://raw.githubusercontent.com/saullocastro/structCAD/master/doc/source/fig_start.png)

Every number that defines a shape can be an expression of design parameters. structCAD builds the solid, meshes it, and
returns the **exact derivative of every nodal position with respect to every parameter**, forward (`dX/dp`) or adjoint
(`dJ/dX -> dJ/dp`), through Booleans, fillets, lofts and intersections.

```python
import structcad as sc

m = sc.Model(L=100.0, W=60.0, t=8.0, r=10.0)            # design parameters
plate = m.box(m["L"], m["W"], m["t"])
hole = m.cylinder(m["r"], m["t"], origin=(m["L"] / 2, m["W"] / 2, 0))
part = (plate - hole).fillet(2.0, lambda e: e.type == "line" and abs(e.midpoint[2] - 8) < 1e-9)

part.volume                       # exact quadrature
part.measure()["d_measure"]       # its derivative with respect to L, W, t, r

mesh = part.mesh(5.0, order=2)    # tet10; also tri, quad, hex, wedge and beam elements
dX = mesh.sensitivity("r")        # (n_nodes, 3)
dJdp = mesh.vjp(mesh.nodes)       # adjoint: dJ/dX, (n_nodes, 3), becomes dJ/dp for all parameters in one call
X = mesh.morph(r=11.0)            # moved nodes, same connectivity
big = part.rebuild(r=20.0)        # new topology from the same recipe

part.export("part.step"); mesh.export("part.inp")       # also .igs .glb .obj .wrl .stl, .bdf .vtk .msh
part.show(); mesh.show(param="r")                       # interactive views in a notebook
part.export("part.scview")                              # for the viewer on the web
```

## What it does
- **Solids and sheets**: primitives, extrusions, sweeps, lofts, Booleans, fillets, chamfers, offsets, shells, draft; sheet metal, threads, standard machine details, welds
- **Meshes**: beams, shells and solids, linear and quadratic, with common nodes where parts touch; files for Abaqus, Nastran, Gmsh and VTK
- **Structures**: section properties, mid-surfaces, shell models, stiffened panels, masses and loads, spline patches for isogeometric analysis
- **Assemblies** with constraints, clearances and interference; **drawings** in SVG, PDF and DXF; interactive and still pictures
- **Exchange**: STEP, IGES, glTF, OBJ and STL in both directions; repair, simplification and new parameters for imported parts
- **From results to geometry**: solids from deformed meshes, parameters fitted to a target, free-form deformation

It has no finite element solver, and some operations are refused: see the [page of limits](https://saullocastro.github.io/structCAD/main/guide/13_limits.html). The [gallery](https://saullocastro.github.io/structCAD/main/gallery.html) shows complete designs.

## Install
Not on PyPI yet: the first release is planned for January 2027. Until then the commands with `pip install structcad` do not work; install the development version, which needs a compiler (below): `pip install git+https://github.com/saullocastro/structCAD`.

```
python -m pip install structcad
```
Python 3.10 or newer; wheels exist for Linux (x86_64 and ARM, glibc 2.28 or newer), macOS 13.3 or newer (Intel and ARM) and Windows (x86_64). NumPy is the only package needed. Section properties
also use SciPy, still pictures Matplotlib and Pillow: `python -m pip install "structcad[structural,pictures]"`. A first check:
```
python -c "import structcad as sc; print(round(sc.Model().box(1, 2, 3).volume, 9))"     # 6.0
```
From the source, for the development version or another system, with GCC 11 or a Clang of the same age; on Windows set `CMAKE_GENERATOR_TOOLSET=ClangCL` first:
```
git clone https://github.com/saullocastro/structCAD && cd structCAD
python -m pip install ".[test]"
python -m pytest tests
```
The kernel takes about ten minutes of processor time to compile, and `pip` shows nothing meanwhile; the tests take about half an hour one after another. On a Linux older than NumPy's ready-made files (glibc before 2.28) add `--only-binary=numpy,scipy`: `pip` then takes the
last versions that have them, instead of compiling the newest NumPy.

Development build in place: `CXX=g++ PYTHON=python jobs/dev_build.sh` (needs pybind11); all checks: `PYTHON=python jobs/run_tests.sh`, whose comparison with
OpenCASCADE also needs the environments named in `jobs/check_occ.sh`. The files `jobs/*.sub` belong to the queue of the author's cluster. How a release is made: [`docs/RELEASE.md`](https://github.com/saullocastro/structCAD/blob/master/docs/RELEASE.md).

## In the browser
https://saullocastro.github.io/structCAD/main/app/ opens structCAD, STEP, IGES, glTF and STL files and runs scripts, with their parameters as sliders. Nothing is
installed and nothing is sent. The [description](https://saullocastro.github.io/structCAD/main/web_viewer.html) is in the documentation, the source in [`web/`](https://github.com/saullocastro/structCAD/tree/master/web), and [`web/llms.txt`](https://github.com/saullocastro/structCAD/blob/master/web/llms.txt) is a guide for language models.

## How the gradients work
The mesh connectivity is frozen and each node is a differentiable function of the parameters: vertices solve the
constraints of the geometry meeting there, edge nodes keep their fraction along the edge, face nodes follow a harmonic
map in the chart of the face, interior nodes a harmonic map of the volume. `jacobian()` is the exact derivative of
`morph()`. See [`docs/DESIGN.md`](https://github.com/saullocastro/structCAD/blob/master/docs/DESIGN.md).

Where the topology itself changes no derivative exists: structCAD detects this (for example two faces that are coplanar only
at the current values) and issues a `DegenerateTopologyWarning` with the parameters concerned. `morph` is meant for steps
within one topology, `rebuild` for larger ones.

## Documentation
https://saullocastro.github.io/structCAD/ leads to the latest release. Every release keeps its own pages, and the development version has
https://saullocastro.github.io/structCAD/main/, built after every push. The menu at the top of the pages changes the version (`doc/deploy.py`).

To build it:
```
pip install -r requirements_doc.txt     # and pandoc
make -C doc html SPHINXOPTS=-W          # doc/build/html/index.html
python doc/check_docs.py                # completeness of the docstrings, and their examples
python notebooks/run_all.py --jobs=3    # runs the notebooks and stores their outputs; --check only compares
python doc/figures.py                   # figures of the pages
python doc/gallery.py                   # pictures of the gallery, from the showcase notebooks
```
How it is organised: [levels of the documentation](https://saullocastro.github.io/structCAD/main/documentation_levels.html).

## Verification
The files are in the [repository](https://github.com/saullocastro/structCAD), not in the installed package.

| against | what | where |
|---|---|---|
| formulas, tables of standards, OpenCASCADE 8.0 | 30 parts (brackets, flanges, castings, ribs, vessels, lattices), each with other parameter values: volume, derivatives, mesh, files | `verification/parts` |
| weighted points, without a CAD kernel | 30 more parts from the dimensions of a drawing (lugs, flanges, tube joints, run-out, wing box, blade, casting, sheet metal, shells, laminate): volume, centroid, inertia, derivatives, meshes with supports and loads, nodes against rebuilt parts | `verification/parts/drawn.py`, `drawn_check.py` |
| closed forms | volumes, areas, inertia and their derivatives | `tests/test_shapes.py`, `tests/test_blend.py` |
| OpenCASCADE 8.0 | 79 Booleans: volume, area, centroid, number of solids | `verification/occt` |
| OpenCASCADE 8.0 | 29 general fillets, 6 of them on NURBS faces or drafted corners: volume, STEP validity; ball centres on pipe junctions exact to 1e-10 (OCCT: 4e-4 to 2e-2) | `verification/occt/fillet_*.py`, `ball_check.py` |
| OpenCASCADE 8.0 | 24 chamfers and 17 drafted solids: volume, STEP validity | `verification/occt/chamfer_*.py`, `draft_*.py` |
| OpenCASCADE 8.0 | STEP files read back: validity, volume, area; 45 of 45 also come back unchanged into structCAD (`roundtrip.py`), and the same shapes as 135 IGES files | `verification/exchange` |
| OpenCASCADE 8.0 | 142 STEP files written by OCCT and imported: solids, volume, area; then cut in two and meshed | `verification/import` |
| OpenCASCADE 8.0 | the same shapes as 284 IGES files: 276 agree with the confirmed values, 8 are wrong in the file, which is proven for each | `verification/import/check.py --iges` |
| OpenCASCADE 8.0 | the 142 shapes exported as 426 IGES files (solids, trimmed and bounded surfaces), 45 more shapes of structCAD, assemblies with colours and layers, glTF and OBJ; VRML with a parser of its own | `verification/export` |
| other CAD programs | 14 public IGES files (ship hulls, a 277-face impeller): areas | `verification/import/public.py` |
| nothing but mathematics | **the references themselves**: 79 Booleans by ray crossings (`csg.py`), 27 of 29 fillets by integrating the rolling ball (`fillets.py`), chamfers by integrating their definition (`chamfers.py`), all 142 imported shapes by formulas, curve integrals or rays (`independent.py`), spline domes (`domes.py`) | `verification/reference`, `verification/import` |
| closed formulas, OpenCASCADE 8.0 | distances: 200 pairs of primitives (1e-15), 180 pairs of general shapes (agree with OCCT to 1e-10), 2000 points, assemblies of 125 and 1000 parts; 13 shapes with known defects, checked and healed | `verification/distance`, `verification/heal` |
| closed formulas, series, published tables, OpenCASCADE 8.0 | section properties: torsion, warping, shear centre, shear correction factors; 7 cuts through solids; mid-surfaces of thin-walled parts | `tests/test_structural.py`, `verification/structural` |
| Gmsh 4.15 | mesh files read back; element quality at the same size | `verification/exchange`, `verification/gmsh` |
| finite differences | nodal gradients, adjoint products | `tests/test_mesh.py` |
| complete rebuilds | derivatives of volume, centroid and second moments for the recipes there and of 10 distances: better than 1e-6 | `verification/gradients/audit.py` |
| theory | optimal elliptical hole under 2:1 tension | `examples/optimal_hole.py` |
| Engineering Sketch Pad 1.30 | configuration sensitivities of 10 models: 1e-15 where ESP is analytic on exact points, up to 5e-5 (torus edges) where ESP's own points are off the surface; smooth lofts are not comparable (another spline) and are checked by finite differences | `verification/esp` |

What is and is not covered compared with OpenCASCADE: [`docs/COVERAGE.md`](https://github.com/saullocastro/structCAD/blob/master/docs/COVERAGE.md).

structCAD contains no code from OpenCASCADE, Gmsh or ESP; they are used only to check it.

## Authors

| Author | Contribution |
|---|---|
| Claude (Anthropic) | methodology, implementation |
| Saullo G. P. Castro (Delft University of Technology) | conceptualisation, requirements definition |

To cite structCAD, use [`CITATION.cff`](https://github.com/saullocastro/structCAD/blob/master/CITATION.cff).

## Licence
BSD-3-Clause, see [`LICENSE`](https://github.com/saullocastro/structCAD/blob/master/LICENSE); [`licenses/`](https://github.com/saullocastro/structCAD/tree/master/licenses) has the texts for pybind11 and the C++ runtime inside the wheels.
