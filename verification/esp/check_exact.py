"""Check the files of esp_sens against closed-form normal velocities.

    python check_exact.py results/*.json

Every face of the models lies on a surface F(x, p) = 0, so its normal velocity is -F_p / |grad F| exactly.
The derivatives of F are taken by complex step. Errors are the largest over points and entities:
  face/edge/node : "geomvel" projected on the exact normals of the (adjacent) faces
  tess bnd, int  : "tessvel" of the face points on the boundary and inside, projected likewise
  central fd     : largest difference of any component of "geomvel" with OpenCSM's central difference
  volume/normal  : tessellation volume from the outward normals / kernel volume - 1 (small and same sign)
"""
import json
import os
import sys
import numpy as np

sq = lambda a: a * a


def plane(axis, f):
    return lambda x, p: x[axis] - f(p)


def cyl(a, b, ca, cb, r):
    return lambda x, p: sq(x[a] - ca(p)) + sq(x[b] - cb(p)) - sq(p[r])


zero = lambda p: 0.0


def box(L, W, H):
    return [plane(a, f) for a, n in enumerate((L, W, H)) for f in (zero, lambda p, n=n: p[n])]


def fillet_box():
    fs = box("L", "W", "H")
    dims = ("L", "W", "H")
    ends = lambda n: (lambda p: p["RF"], lambda p: p[n] - p["RF"])
    for a, b in ((0, 1), (0, 2), (1, 2)):
        fs += [cyl(a, b, ca, cb, "RF") for ca in ends(dims[a]) for cb in ends(dims[b])]
    for ca in ends("L"):
        for cb in ends("W"):
            for cc in ends("H"):
                fs.append(lambda x, p, c=(ca, cb, cc): sum(sq(x[i] - c[i](p)) for i in range(3)) - sq(p["RF"]))
    return fs


def torus(x, p):
    return sq(np.sqrt(sq(x[0]) + sq(x[1])) - p["RMAJ"]) + sq(x[2]) - sq(p["RMIN"])


def frustum(x, p):
    return sq(x[0]) + sq(x[1]) - sq(p["R1"] + (p["R2"] - p["R1"]) * x[2] / p["H"])


def wing_rule():
    chord = lambda x, p: p["CR"] + (p["CT"] - p["CR"]) * x[1] / p["SPAN"]
    le = lambda x, p: x[1] * np.tan(p["SWEEP"] * np.pi / 180)
    return [plane(1, zero), plane(1, lambda p: p["SPAN"]),
            lambda x, p: x[0] - le(x, p), lambda x, p: x[0] - le(x, p) - chord(x, p),
            lambda x, p: x[2] - p["TC"] * chord(x, p) / 2, lambda x, p: x[2] + p["TC"] * chord(x, p) / 2]


P = lambda n: (lambda p: p[n])
SURFACES = {
    "box": box("L", "W", "H"),
    "plate_hole": box("L", "W", "T") + [cyl(0, 1, P("XC"), P("YC"), "R")],
    "cylinder": [plane(2, zero), plane(2, P("H")), cyl(0, 1, zero, zero, "R")],
    "frustum": [plane(2, zero), plane(2, P("H")), frustum],
    "sphere": [lambda x, p: sq(x[0]) + sq(x[1]) + sq(x[2]) - sq(p["R"])],
    "torus": [torus],
    "boss": box("A", "B", "C") + [plane(2, lambda p: p["C"] + p["HB"]), cyl(0, 1, P("XB"), P("YB"), "RB")],
    "tjunction": [plane(0, lambda p: -p["L1"] / 2), plane(0, lambda p: p["L1"] / 2), plane(2, P("H2")),
                  cyl(1, 2, zero, zero, "R1"), cyl(0, 1, P("XO"), P("YO"), "R2")],
    "fillet_box": fillet_box(),
    "wingbox_rule": wing_rule(),
}


def arr(v):
    return np.array(v, dtype=float)      # null -> nan


def grad_x(F, x, p):
    g = np.empty_like(x)
    for k in range(3):
        z = x.astype(complex)
        z[:, k] += 1e-30j
        g[:, k] = np.imag(F(z.T, p)) / 1e-30
    return g


def exact(F, x, p, name):
    """unit gradient m and velocity along it"""
    g = grad_x(F, x, p)
    n = np.linalg.norm(g, axis=1)
    q = dict(p)
    q[name] = p[name] + 1e-30j
    fp = np.imag(F(x.T.astype(complex), q) + 0j * x[:, 0]) / 1e-30
    return g / n[:, None], -fp / n


def check(path):
    d = json.load(open(path))
    model = os.path.basename(d["model"])[:-4]
    p = {q["name"]: q["value"] for q in d["params"]}
    surfaces = SURFACES.get(model)
    b = d["bodies"][0]
    vol = 0.0
    surf = {}
    for f in b["faces"]:
        x, n, t = arr(f["xyz"]), arr(f["normal"]), np.array(f["tris"])
        c = np.cross(x[t[:, 1]] - x[t[:, 0]], x[t[:, 2]] - x[t[:, 0]]) / 2
        nt = n[t].sum(axis=1)
        s = np.sign(np.einsum("ij,ij->i", c, nt))
        vol += (s[:, None] * c * x[t[:, 0]]).sum() / 3
        if surfaces:
            r = [np.abs(F(x.T, p)).max() for F in surfaces]
            i = int(np.argmin(r))
            assert r[i] < 1e-5, f"{path}: face {f['id']} is on no known surface ({r[i]:.1e})"
            m, _ = exact(surfaces[i], x, p, d["params"][0]["name"])
            assert np.abs(np.abs((m * n).sum(1)) - 1).max() < 1e-5, f"{path}: normal of face {f['id']}"
            surf[f["id"]] = surfaces[i]
    nface = {n["id"]: set() for n in b["nodes"]}
    for e in b["edges"]:
        for n in e["nodes"]:
            nface[n].update(e["faces"])
    print(f"\n{model}: {len(b['nodes'])} nodes {len(b['edges'])} edges {len(b['faces'])} faces, "
          f"volume/normal {vol / b['volume'] - 1:+.1e}")
    for q in d["params"]:
        qb = q["bodies"][0]
        bad = sum(int(np.isnan(arr(e[k])).sum()) for s in ("nodes", "edges", "faces") for e in qb[s] for k in ("tessvel", "geomvel"))
        line = f"  {q['name']:5s} {q['method']:17s}"
        if surfaces:
            def err(x, v, F):
                m, vn = exact(F, x, p, q["name"])
                return np.abs((m * v).sum(1) - vn).max()
            ef = max(err(arr(f["xyz"]), arr(r["geomvel"]), surf[f["id"]]) for f, r in zip(b["faces"], qb["faces"]))
            et = [0.0, 0.0]                  # points on the boundary, inside the face
            for f, r in zip(b["faces"], qb["faces"]):
                inside = np.array(f["ptype"]) < 0
                for k, s in enumerate((~inside, inside)):
                    if s.any():
                        et[k] = max(et[k], err(arr(f["xyz"])[s], arr(r["tessvel"])[s], surf[f["id"]]))
            ee = max(err(arr(e["xyz"]), arr(r["geomvel"]), surf[i]) for e, r in zip(b["edges"], qb["edges"]) for i in e["faces"])
            en = max(err(arr([n["xyz"]]), arr(r["geomvel"]), surf[i]) for n, r in zip(b["nodes"], qb["nodes"]) for i in nface[n["id"]])
            line += f" exact: face {ef:.1e} edge {ee:.1e} node {en:.1e} tess bnd {et[0]:.1e} int {et[1]:.1e}"
        fd = q.get("fd_check")
        if fd:
            line += f" | central fd: face {fd['face']:.1e} edge {fd['edge']:.1e} node {fd['node']:.1e}"
        elif "fd_check" in q:
            line += " | central fd: not available"
        print(line + (f"  NaN {bad}" if bad else ""))


if __name__ == "__main__":
    failed = 0
    for f in sys.argv[1:]:
        try:
            check(f)
        except Exception as e:           # report every model, then fail
            failed += 1
            print(f"\n{f}: FAILED {type(e).__name__}: {e}")
    sys.exit(failed > 0)
