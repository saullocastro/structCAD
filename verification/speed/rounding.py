"""How much do meshes depend on the last digits? python verification/speed/rounding.py OUT.json with each build, then: rounding.py A.json B.json

One build is the ordinary one, the other has DEFS="-mfma -mavx2 -ffp-contract=fast", which rounds differently, as compilers for other processors do."""
import json
import os
import sys
import warnings
import zlib

if len(sys.argv) == 3:
    A, B = (json.load(open(x)) for x in sys.argv[1:])
    same = skin = 0
    for k in A:
        a, b = A[k], B[k]
        skin += a["skin"] == b["skin"]
        same += a["cells"] == b["cells"]
        if a["cells"] != b["cells"]:
            print(f"{k:28s} other elements: {a['n']} and {b['n']} nodes, smallest angle {a['ang']} and {b['ang']}, bad {a['bad']} {b['bad']}")
    print(f"{same} of {len(A)} meshes have the same elements, {skin} the same surface; smallest angle over all {min(q['ang'] for q in A.values())} and {min(q['ang'] for q in B.values())}")
    sys.exit()

R = os.environ.get("SC_ROOT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path[:0] = [os.path.join(R, "python"), os.path.join(R, "verification", "robust")]
import numpy as np
import structcad as sc
from fresh_solids import problems

warnings.simplefilter("ignore")


def shapes():
    m = sc.Model()
    box = lambda a, b, c, o=(0, 0, 0): m.box(a, b, c, origin=o)
    yield "cube", box(1, 1, 1), .2
    yield "brick at 0.1", box(.3, .7, 1.1, (.1, .1, .1)), .13
    yield "plate with hole", box(10, 6, 1) - m.cylinder(1, 1, origin=(5, 3, 0)), .7
    p = box(12, 9, .5)
    for i in range(12):
        p = p - m.cylinder(.6, .5, origin=(1.5 + 3 * (i % 4), 1.5 + 3 * (i // 4), 0))
    yield "plate with 12 holes", p, .8
    yield "cylinder", m.cylinder(1, 3), .4
    yield "tube", m.cylinder(1, 3) - m.cylinder(.8, 3), .4
    yield "ball", m.sphere(1), .3
    yield "cone", m.cone(1, 0, 2), .3
    yield "torus", m.torus(2, .5), .3
    c = box(4, 3, 2)
    yield "rounded block", c.fillet(.3, c.edges), .5
    yield "crossing cylinders", m.cylinder(1, 6, origin=(0, 0, -3)) + m.cylinder(.7, 6, origin=(-3, 0, 0), axis=(1, 0, 0)), .4
    yield "angle section", box(5, 1, .1) + box(5, .1, 1), .4


out = {}
for name, A, h in shapes():
    for order in (1, 2):
        M = A.mesh(h, order=order)
        bad, d = problems(M, A, order)
        out[f"{name}, order {order}"] = dict(n=d["n"], ang=d["ang"], bad=bad, skin=zlib.crc32(np.concatenate([c.ravel() for c in M.surface_cells.values()]).astype(np.int64).tobytes()), cells=zlib.crc32(np.concatenate([c.ravel() for c in M.solid_cells.values()]).astype(np.int64).tobytes()))
json.dump(out, open(sys.argv[1], "w"))
