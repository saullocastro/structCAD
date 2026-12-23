"""Gmsh meshes the STEP files at the same size; the same quality measures (Gmsh's own) are applied to both meshes."""
import json
import os
import time
import gmsh
import numpy as np
out = os.path.join(os.path.dirname(__file__), "out")
R = json.load(open(f"{out}/sc.json"))
gmsh.initialize()
gmsh.option.setNumber("General.Verbosity", 1)


def stats(d):
    q, n = [], 0
    ty, tags, _ = gmsh.model.mesh.getElements(d)
    for t, g in zip(ty, tags):
        q.append(gmsh.model.mesh.getElementQualities(g, "gamma"))
        n += len(g)
    q = np.concatenate(q)
    return n, q.min(), np.percentile(q, 1), q.mean()


print(f"{'':12s}      {'structCAD':>40s} {'Gmsh':>42s}\n{'case':12s} dim {'n':>7s} {'min':>6s} {'1%':>6s} {'mean':>6s} {'time':>7s}      {'n':>7s} {'min':>6s} {'1%':>6s} {'mean':>6s} {'time':>7s}   (gamma quality)")
for k, r in R.items():
    for d in (2, 3):
        gmsh.clear()
        gmsh.open(f"{out}/{k}_{d}.msh")
        a = stats(d)
        gmsh.clear()
        gmsh.model.occ.importShapes(f"{out}/{k}.step")
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin", r[str(d)]["h"])
        gmsh.option.setNumber("Mesh.MeshSizeMax", r[str(d)]["h"])
        t = time.time()
        gmsh.model.mesh.generate(d)
        t = time.time() - t
        b = stats(d)
        print(f"{k:12s} {d}D  {a[0]:7d} {a[1]:6.3f} {a[2]:6.3f} {a[3]:6.3f} {r[str(d)]['t']:6.2f}s      {b[0]:7d} {b[1]:6.3f} {b[2]:6.3f} {b[3]:6.3f} {t:6.2f}s")
gmsh.finalize()
