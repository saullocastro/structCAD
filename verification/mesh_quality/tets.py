"""python tets.py sc OUT.json part/parts, then python tets.py gmsh SC.json OUT.json part/parts: distribution of the smallest dihedral angle of all tetrahedra (straight sides), at equal numbers of elements.

The solids are those of solids.py up to 20 000 elements. Gmsh: Delaunay with Optimize and OptimizeNetgen, its size changed until the number of elements differs by less than 5 %, at most five times."""
import json
import os
import sys
import time
import warnings
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [here, os.path.join(here, "..", "..", "python")]
BINS = [0, 1, 2, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 71]


def angles(X, T):
    N = []
    for a, b, c in ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)):
        n = np.cross(X[T[:, b]] - X[T[:, a]], X[T[:, c]] - X[T[:, a]])
        N.append(n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None])
    return np.min([np.degrees(np.arccos(np.clip(-(N[i] * N[j]).sum(1), -1, 1))) for i in range(4) for j in range(i)], 0)


def entry(X, T, **kw):
    A = angles(X, T)
    return dict(n=len(T), low=float(A.min()), mean=float(A.mean()), hist=np.histogram(A, BINS)[0].tolist(), **kw)


def step(name):
    return os.path.join(here, "out", "t_" + name.replace(" ", "_").replace(":", "_") + ".step")


if __name__ == "__main__":
    a, b = map(int, sys.argv[-1].split("/"))
    out = {}
    if sys.argv[1] == "sc":
        from solids import cases
        for name, make, o in cases()[a - 1::b]:
            s, o = make(), dict(o, order=1, thin="refine")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                t = time.process_time()
                M = s.mesh(**o)
                t = time.process_time() - t
            if len(M.cells["tet4"]) < 20000:
                s.export(step(name))
                out[name] = entry(M.nodes, M.cells["tet4"], time=t, opts=o)
        json.dump(out, open(sys.argv[2], "w"))
    else:
        import gmsh
        R = json.load(open(sys.argv[2]))
        for name in list(R)[a - 1::b]:
            o, n, f, best, t0 = R[name]["opts"], R[name]["n"], 1.0, None, time.process_time()
            for _ in range(5):
                gmsh.initialize(["", "-nt", "1"])
                try:
                    g = gmsh.option.setNumber
                    g("General.Verbosity", 0)
                    gmsh.model.occ.importShapes(step(name))
                    gmsh.model.occ.synchronize()
                    for k, v in (("MeshSizeMax", f * o["size"]), ("MeshSizeMin", f * (o["size"] / 10 if o["min_size"] is None else o["min_size"])), ("MeshSizeFromCurvature", 2 * np.pi / o["angle"] / f), ("Optimize", 1), ("OptimizeNetgen", 1)):
                        g("Mesh." + k, v)
                    gmsh.model.mesh.generate(3)
                    tags, X, _ = gmsh.model.mesh.getNodes()
                    at = np.zeros(int(tags.max()) + 1, int)
                    at[tags.astype(int)] = np.arange(len(tags))
                    r = entry(X.reshape(-1, 3), at[gmsh.model.mesh.getElementsByType(4)[1].astype(int).reshape(-1, 4)])
                except Exception:
                    break
                finally:
                    gmsh.finalize()
                if not r["n"]:
                    break
                if best is None or abs(r["n"] - n) < abs(best["n"] - n):
                    best = r
                if abs(r["n"] / n - 1) < .05 or time.process_time() - t0 > 12:
                    break
                f *= (r["n"] / n)**.4
            out[name] = best
            json.dump(out, open(sys.argv[3], "w"))
