"""python run_gmsh.py SC.json OUT.json: Gmsh meshes the STEP files of run_sc.py with the same sizes; measured by measures.py, not by Gmsh.

Quadratic tetrahedra on the exact geometry, first as Gmsh makes them and then with its optimiser of high order elements (HighOrderOptimize = 2)."""
import json
import os
import sys
import time
import gmsh
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from measures import summary

R, out = json.load(open(sys.argv[1])), {}
for name in R:
    q = R[name]["mesh"]
    for optimised in (0, 2):
        gmsh.initialize(["", "-nt", "1"])                         # a new session each time: after a failure all later meshes are empty
        gmsh.option.setNumber("General.Verbosity", 0)
        gmsh.model.occ.importShapes(os.path.join(here, "out", name.replace(" ", "_").replace(":", "_") + ".step"))
        gmsh.model.occ.synchronize()
        for k, v in (("SizeMax", q["size"]), ("SizeMin", q["size"]/10 if q["min_size"] is None else q["min_size"]), ("SizeFromCurvature", 2*np.pi/q["angle"])):
            gmsh.option.setNumber("Mesh.Mesh" + k, v)
        gmsh.option.setNumber("Mesh.ElementOrder", 2)              # with generate(): setOrder(2) afterwards does not start the optimiser
        gmsh.option.setNumber("Mesh.HighOrderOptimize", optimised)
        t = time.process_time()
        try:
            gmsh.model.mesh.generate(3)
            t = time.process_time() - t
            tags, X, _ = gmsh.model.mesh.getNodes()
            at = np.zeros(int(tags.max()) + 1, int)
            at[tags.astype(int)] = np.arange(len(tags))
            T = at[gmsh.model.mesh.getElementsByType(11)[1].astype(int).reshape(-1, 10)]
            # the volume of the mesh next to that of the shape shows whether the file was read and filled correctly
            out.setdefault(name, {})[str(optimised)] = dict(summary(X.reshape(-1, 3), T), time=t, exact=R[name]["exact"])
        except Exception as e:
            out.setdefault(name, {})[str(optimised)] = dict(failed=str(e)[:200])
        gmsh.finalize()
json.dump(out, open(sys.argv[2], "w"), indent=1)
