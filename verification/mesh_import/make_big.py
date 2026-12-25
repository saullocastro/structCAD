"""Writes the triangles of a .npz (X, T) or a random subdivided part as binary STL, ASCII STL, OBJ and GLB, all with 32 bit coordinates, for speed.py and speed_occ.py.

    python make_big.py mesh.npz folder
"""
import json
import struct
import sys
from pathlib import Path

import numpy as np


def write_all(X, T, out):
    out = Path(out)
    out.mkdir(exist_ok=True)
    X = np.asarray(X, "<f4")
    P = X[T]
    N = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    N /= np.maximum(np.linalg.norm(N, axis=1), 1e-30)[:, None]
    r = np.zeros(len(T), [("n", "<f4", 3), ("p", "<f4", (3, 3)), ("a", "<u2")])
    r["n"], r["p"] = N, P
    (out / "big.stl").write_bytes(b"part".ljust(80) + struct.pack("<I", len(T)) + r.tobytes())
    with open(out / "big_ascii.stl", "w") as f:
        f.write("solid part\n")
        f.writelines("facet normal %g %g %g\nouter loop\nvertex %.7e %.7e %.7e\nvertex %.7e %.7e %.7e\nvertex %.7e %.7e %.7e\nendloop\nendfacet\n" % (*n, *p) for n, p in zip(N.tolist(), P.reshape(-1, 9).tolist()))
        f.write("endsolid part\n")
    with open(out / "big.obj", "w") as f:
        f.writelines("v %.7g %.7g %.7g\n" % tuple(x) for x in X.tolist())
        f.writelines("f %d %d %d\n" % tuple(t) for t in (np.asarray(T) + 1).tolist())
    a, b = X.tobytes(), np.asarray(T, "<u4").tobytes()
    doc = dict(asset=dict(version="2.0"), scene=0, scenes=[dict(nodes=[0])], nodes=[dict(mesh=0)], meshes=[dict(primitives=[dict(attributes=dict(POSITION=0), indices=1)])],
               buffers=[dict(byteLength=len(a) + len(b))], bufferViews=[dict(buffer=0, byteLength=len(a)), dict(buffer=0, byteOffset=len(a), byteLength=len(b))],
               accessors=[dict(bufferView=0, componentType=5126, count=len(X), type="VEC3", min=X.min(0).tolist(), max=X.max(0).tolist()), dict(bufferView=1, componentType=5125, count=3 * len(T), type="SCALAR")])
    j = json.dumps(doc).encode()
    j += b" " * (-len(j) % 4)
    (out / "big.glb").write_bytes(struct.pack("<4sII", b"glTF", 2, 28 + len(j) + len(a) + len(b)) + struct.pack("<I4s", len(j), b"JSON") + j + struct.pack("<I4s", len(a) + len(b), b"BIN\0") + a + b)


if __name__ == "__main__":
    z = np.load(sys.argv[1])
    write_all(z["X"], z["T"], sys.argv[2])
