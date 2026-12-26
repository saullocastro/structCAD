"""python quads_gmsh.py SC.json OUT.json [part]: the same faces with Gmsh, "Frontal-Delaunay for quads" (algorithm 8) and recombination, with the size changed until the number of elements is that of SC.json."""
import json
import os
import sys
import gmsh
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from quads import summary


def run(name, h, how):
    gmsh.initialize(["", "-nt", "1"])
    try:
        g = gmsh.option.setNumber
        g("General.Verbosity", 0)
        gmsh.model.occ.importShapes(os.path.join(here, "out", "q_" + name.replace(" ", "_").replace(",", "") + ".step"))
        gmsh.model.occ.removeAllDuplicates()
        gmsh.model.occ.synchronize()
        for k, v in (("MeshSizeMax", h), ("MeshSizeMin", h / 10), ("MeshSizeFromCurvature", 2 * np.pi / .35), ("Algorithm", 8), ("RecombineAll", 1), ("RecombinationAlgorithm", how)):
            g("Mesh." + k, v)
        gmsh.model.mesh.generate(2)
        tags, X, _ = gmsh.model.mesh.getNodes()
        at = np.zeros(int(tags.max()) + 1, int)
        at[tags.astype(int)] = np.arange(len(tags))
        Q, T = (at[gmsh.model.mesh.getElementsByType(t)[1].astype(int).reshape(-1, k)] for t, k in ((3, 4), (2, 3)))
        return summary(X.reshape(-1, 3), Q, T)
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    R, out, k = json.load(open(sys.argv[1])), {}, [int(x) for x in sys.argv[3].split("/")] if len(sys.argv) > 3 else (1, 1)
    for name in list(R)[k[0] - 1::k[1]]:
        for how in (1, 3):                                             # 1: Blossom, leaves triangles; 3: Blossom with a subdivision that leaves none
            h, best = R[name]["size"], None
            for _ in range(7):
                try:
                    r = run(name, h, how)
                except Exception as e:                                     # Gmsh does not divide every face without triangles
                    print(f"Gmsh {how} refuses {name}: {e}")
                    break
                if best is None or abs(r["n"] - R[name]["n"]) < abs(best["n"] - R[name]["n"]):
                    best = dict(r, size=h)
                if abs(r["n"] / R[name]["n"] - 1) < .03:
                    break
                h *= (r["n"] / R[name]["n"])**.5
            if best:
                out.setdefault(name, {})[str(how)] = best
    json.dump(out, open(sys.argv[2], "w"))
    for how in ("1", "3"):
        L = [r[how] for r in out.values() if how in r]
        J = np.concatenate([r["J"] for r in L])
        print("Gmsh", how, "faces", len(L), "n", sum(r["n"] for r in L), "triangles %.3f" % (sum(r["n"] * r["tri"] for r in L) / sum(r["n"] for r in L)),
              "J min %.3f 1%% %.3f 5%% %.3f median %.3f mean %.3f" % (J.min(), *np.quantile(J, (.01, .05, .5)), J.mean()), "median of the worst %.3f" % np.median([min(r["J"]) for r in L]))
