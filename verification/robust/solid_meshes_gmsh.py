"""The solids of solid_meshes.py with Gmsh: python solid_meshes_gmsh.py write DIR SEEDS... (structcad environment), then python solid_meshes_gmsh.py mesh DIR [--h=.5] [--order=1] [--limit=60]

`write` stores each solid as STEP with its volume and size. `mesh` starts a process for each file, since Gmsh can crash, run without end, or give empty meshes after a failure. What Gmsh returns is
measured here: volume of the tetrahedra against the exact one, sign of their Jacobians, smallest dihedral angle. A mesh with a wrong volume counts as wrong, not as meshed."""
import glob
import json
import os
import subprocess
import sys
import time
import numpy as np


def write(folder, seeds):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import solid_meshes
    os.makedirs(folder, exist_ok=True)
    for i in seeds:
        A, s, why = solid_meshes.solid(int(i))
        if A is not None:
            A.export(os.path.join(folder, f"{i}.step"))
            json.dump(dict(volume=A.volume, size=s), open(os.path.join(folder, f"{i}.json"), "w"))


def one(path, h, order):
    import gmsh
    q = json.load(open(path[:-5] + ".json"))
    gmsh.initialize(["", "-nt", "1"])
    gmsh.option.setNumber("General.Verbosity", 0)
    gmsh.option.setNumber("Geometry.OCCScaling", 1.0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "M")
    t = time.time()
    try:
        gmsh.model.occ.importShapes(path)
        gmsh.model.occ.synchronize()
        V = sum(gmsh.model.occ.getMass(3, v) for _, v in gmsh.model.getEntities(3))
        k = 1.                                                # unit of the file
        while V > 0 and not .5 < V / (q["volume"] * k**3) < 2 and k < 2000:
            k *= 1000
        h *= q["size"] * k
        for n, v in (("SizeMax", h), ("SizeMin", h / 40), ("SizeFromCurvature", 2 * np.pi / .35)):
            gmsh.option.setNumber("Mesh.Mesh" + n, v)
        gmsh.option.setNumber("Mesh.ElementOrder", order)
        gmsh.option.setNumber("Mesh.HighOrderOptimize", 2 if order == 2 else 0)
        gmsh.model.mesh.generate(3)
        t = time.time() - t
        tags, X, _ = gmsh.model.mesh.getNodes()
        at = np.zeros(int(tags.max()) + 1, int)
        at[tags.astype(int)] = np.arange(len(tags))
        kind, n = (4, 4) if order == 1 else (11, 10)
        T, X = at[gmsh.model.mesh.getElementsByType(kind)[1].astype(int).reshape(-1, n)], X.reshape(-1, 3)
        if not len(T):
            return dict(r="refused", msg="no tetrahedra", t=round(t, 2))
        x = X[T[:, :4]]
        v = np.einsum("ij,ij->i", np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), x[:, 3] - x[:, 0]) / 6
        J = np.concatenate([gmsh.model.mesh.getElementQualities(gmsh.model.mesh.getElementsByType(kind)[0], "minDetJac")])
        f = [np.cross(x[:, a] - x[:, d], x[:, b] - x[:, d]) for a, b, d in ((1, 3, 2), (0, 2, 3), (0, 3, 1), (0, 1, 2))]
        f = [z / np.maximum(np.linalg.norm(z, axis=1), 1e-300)[:, None] for z in f]
        ang = min(np.degrees(np.arccos(np.clip(-(f[i] * f[j]).sum(1), -1, 1))).min() for i in range(4) for j in range(i))
        return dict(r="ok", t=round(t, 2), n=len(tags), inv=int((J <= 0).sum()), ang=round(float(ang), 3), err=float(f"{np.abs(v).sum() / k**3 / q['volume'] - 1:.2e}"), brep=float(f"{V / k**3 / q['volume'] - 1:.1e}"))
    except Exception as e:
        return dict(r="refused", msg=str(e)[:150], t=round(time.time() - t, 2))


if __name__ == "__main__":
    a, q = [x for x in sys.argv[1:] if x[0] != "-"], dict(x[2:].split("=") for x in sys.argv[1:] if x[0] == "-")
    h, order, limit = float(q.get("h", .5)), int(q.get("order", 1)), float(q.get("limit", 60))
    if a[0] == "write":
        write(a[1], a[2:])
    elif a[0] == "one":
        print(json.dumps(one(a[1], h, order)))
    else:
        part, of = map(int, q.get("part", "0/1").split("/"))
        for p in sorted(glob.glob(os.path.join(a[1], "*.step")))[part::of]:
            t = time.time()
            try:
                r = subprocess.run([sys.executable, __file__, "one", p, f"--h={h}", f"--order={order}"], capture_output=True, text=True, timeout=limit)
                z = [x for x in r.stdout.splitlines() if x[:1] == "{"]
                d = json.loads(z[-1]) if z else dict(r="crash", msg=f"exit code {r.returncode}")
            except subprocess.TimeoutExpired:
                d = dict(r="time", msg=f"more than {limit:.0f} s")
            if d["r"] == "ok" and abs(d["err"]) > .05:
                d["r"] = "wrong"
            print(json.dumps(dict(seed=int(os.path.basename(p)[:-5]), h=h, o=order, k="solid", **dict(d, wall=round(time.time() - t, 2)))), flush=True)
