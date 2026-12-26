"""Time for solid meshes against Gmsh: python against_gmsh.py sc|gmsh|hxt CASE SIZE THREADS   (one line; gmsh with the Python that has it). Geometry is built before the clock starts."""
import os
import sys
import time

who, case, h, n = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
os.environ["OMP_NUM_THREADS"] = str(n)
N = int(case[5:]) if case.startswith("holes") else 0        # plate with N x N holes
if who == "sc":
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
    import structcad as sc
    m = sc.Model()
    if case == "block":
        A = m.box(1, 1, 1)
    elif case == "casting":
        c = m.box(4, 3, 2)
        A = c.fillet(.3, c.edges)
    else:
        A = m.face(m.polyline([(0, 0, 0), (N, 0, 0), (N, N, 0), (0, N, 0)], closed=True), *[m.circle((i + .5, j + .5, 0), .25) for i in range(N) for j in range(N)]).extrude(.3)
    t = time.perf_counter()
    M = A.mesh(h, inner=1., thin=None)
    t = time.perf_counter() - t
    e = sum(len(c) for c in M.solid_cells.values())
else:
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    k = gmsh.model.occ
    if case == "block":
        k.addBox(0, 0, 0, 1, 1, 1)
    elif case == "casting":
        b = k.addBox(0, 0, 0, 4, 3, 2)
        k.synchronize()
        k.fillet([b], [x[1] for x in gmsh.model.getEntities(1)], [.3])
    else:
        L = [k.addCurveLoop([k.addCircle(i + .5, j + .5, 0, .25)]) for i in range(N) for j in range(N)]
        k.extrude([(2, k.addPlaneSurface([k.addWire([k.addLine(a, b) for p in [[k.addPoint(x, y, 0) for x, y in ((0, 0), (N, 0), (N, N), (0, N))]] for a, b in zip(p, p[1:] + p[:1])])] + L))], 0, 0, .3)
    k.synchronize()
    for q, v in (("Mesh.MeshSizeMax", h), ("Mesh.MeshSizeMin", h / 10), ("Mesh.MeshSizeFromCurvature", 18), ("General.NumThreads", n), ("Mesh.MaxNumThreads3D", n), ("Mesh.Algorithm3D", 10 if who == "hxt" else 1)):
        gmsh.option.setNumber(q, v)
    t = time.perf_counter()
    gmsh.model.mesh.generate(3)
    t = time.perf_counter() - t
    e = sum(len(x) for x in gmsh.model.mesh.getElements(3)[1])
print(f"{who:5s} {case:8s} h {h:<6g} threads {n}: {e:8d} tetrahedra {t:7.2f} s, {t / e * 1e6:6.1f} s per million", flush=True)
