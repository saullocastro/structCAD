"""Shell models against solid elements of the same CAD model: compliance under the own weight and the first frequencies of parts clamped at x = 0.

Two steps, because the programs live in different environments:

    python shell_fe.py mesh DIR [part ...]        with structCAD: writes DIR/<part>.<model>.npz
    python shell_fe.py solve DIR FILE ...         with structfea on PYTHONPATH: four-node shells (Quad4, Tria3R); solids are the quadratic tetrahedra of
                                                  notebooks/solid_fem.py with a consistent mass
    python shell_fe.py table DIR                  comparison of the results DIR/*.json
"""
import json
import pathlib
import sys
from math import factorial

import numpy as np

HERE = pathlib.Path(__file__).resolve()
E, NU, RHO = 70e3, .3, 2.7e-3
# part: (changed parameters, size of the shells, size of the solids)
CASES = {"pad": ({}, .125, .16), "lap_joint_in_one_piece": ({}, .125, .2), "tailored_blank": ({}, .125, .16), "T_with_foot": ({}, .1, .14), "hat_with_feet": ({}, .1, .14),
         "Z_with_foot": ({}, .1, .14), "blade_panel": ({}, .1, .14), "webs_at_different_places": ({}, .125, .25), "box_beam": ({}, .1, .2)}
STEPS = ("pad", "lap_joint_in_one_piece", "tailored_blank", "T_with_foot", "hat_with_feet")


def mesh(out, names):
    import thin_parts as tp
    for name in names or CASES:
        change, h, H = CASES[name]
        m, s = tp.model(name, **change)
        for joints in ("offset", "links", "strip") if name in STEPS else ("offset",):
            for k, size in (("", h), ("-coarse", 2 * h)) if joints == "offset" else (("", h),):
                q = tp.shell_model(s, joints=joints).mesh(size)
                d = dict(X=q.nodes, volume=s.volume)
                for t in q.cells:
                    d.update({f"c_{t}": q.cells[t], f"t_{t}": q.thickness[t].mean(1), f"e_{t}": q.offset[t].mean(1)})
                eq = [e for e in q.link_equations()] if q.links else []
                d["eq"] = np.array([(i, 6 * n + c, v) for i, e in enumerate(eq) for n, c, v in e]).reshape(-1, 3)
                np.savez(out / f"{name}.{joints}{k}.npz", **d)
        for k, size in (("", H), ("-coarse", 1.5 * H)):
            q = s.mesh(size, order=2)
            np.savez(out / f"{name}.solid{k}.npz", X=q.nodes, c_tet10=q.solid_cells["tet10"], volume=s.volume)
        print(name, flush=True)


def tet_mass():
    """Integrals of the products of the shape functions of the straight tetrahedron, for the volume 1."""
    mid = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]
    P = []                                                             # polynomials in the four coordinates: {powers: coefficient}
    for i in range(4):
        a = [0] * 4
        a[i] = 1
        P.append({tuple(2 * v for v in a): 2.0, tuple(a): -1.0})
    for i, j in mid:
        a = [0] * 4
        a[i] = a[j] = 1
        P.append({tuple(a): 4.0})
    integral = lambda a: 6 * np.prod([factorial(v) for v in a]) / factorial(sum(a) + 3)
    return np.array([[sum(u * v * integral(tuple(np.add(a, b))) for a, u in p.items() for b, v in q.items()) for q in P] for p in P])


def solve(file):
    from scipy.sparse import coo_matrix, csc_matrix, identity
    from scipy.sparse.linalg import LinearOperator, eigsh, splu
    d = np.load(file)
    X = d["X"]
    n = len(X)
    if "c_tet10" in d:
        sys.path.insert(0, str(HERE.parents[2] / "notebooks"))
        from solid_fem import Solid
        c = d["c_tet10"]
        S = Solid(X, c, E, NU, np.repeat(np.abs(X[:, :1]) < 1e-9, 3, 1))
        K = S.K
        V = np.linalg.det(X[c[:, 1:4]] - X[c[:, :1]]) / 6
        m = np.abs(V)[:, None, None] * tet_mass()
        i, j = np.repeat(c, 10, 1).ravel(), np.tile(c, 10).ravel()
        M = sum(coo_matrix((RHO * m.ravel(), (3 * i + k, 3 * j + k)), K.shape) for k in range(3)).tocsc()
        dof, T = 3, identity(3 * n, format="csc")
    else:
        from structfea import DOUBLE, INT, Quad4, Quad4Data, Quad4Probe, Tria3R, Tria3RData, Tria3RProbe
        from structfea.shellprop_utils import isotropic_plate
        dof, N, K, M = 6, 6 * n, 0, 0
        for t, C, D, P in (("quad4", Quad4, Quad4Data(), Quad4Probe()), ("tri3", Tria3R, Tria3RData(), Tria3RProbe())):
            if f"c_{t}" not in d:
                continue
            c = d[f"c_{t}"]
            a, b = D.KC0_SPARSE_SIZE, D.M_SPARSE_SIZE
            kr, kc, kv = np.zeros(a * len(c), INT), np.zeros(a * len(c), INT), np.zeros(a * len(c), DOUBLE)
            mr, mc, mv = np.zeros(b * len(c), INT), np.zeros(b * len(c), INT), np.zeros(b * len(c), DOUBLE)
            x = X.ravel().astype(DOUBLE)
            for i, (row, h, e) in enumerate(zip(c, d[f"t_{t}"], d[f"e_{t}"])):
                q = C(P)
                for k, v in enumerate(row):
                    setattr(q, f"n{k + 1}", int(v) + 1)
                    setattr(q, f"c{k + 1}", 6 * int(v))
                q.init_k_KC0, q.init_k_M = a * i, b * i
                q.update_rotation_matrix(x)
                q.update_probe_xe(x)
                p = isotropic_plate(thickness=h, E=E, nu=NU, rho=RHO, offset=e)
                q.update_KC0(kr, kc, kv, p)
                q.update_M(mr, mc, mv, p)
            K = K + coo_matrix((kv, (kr, kc)), (N, N)).tocsc()
            M = M + coo_matrix((mv, (mr, mc)), (N, N)).tocsc()
        T = identity(N, format="csc")
        if len(d["eq"]):                                               # the first term of every equation follows the others
            r, c, v = d["eq"][:, 0].astype(int), d["eq"][:, 1].astype(int), d["eq"][:, 2]
            first = np.r_[True, r[1:] != r[:-1]]
            lead = c[first][r]
            A = coo_matrix((-v[~first], (lead[~first], c[~first])), (N, N)).tocsc()
            keep = np.ones(N)
            keep[c[first]] = 0
            D = csc_matrix((keep, (range(N), range(N))), (N, N))
            T = D + A @ D
            for _ in range(6):                                         # a master can follow another wall itself
                T = D + A @ T
    free = np.repeat(np.abs(X[:, 0]) > 1e-9, dof)
    load = np.zeros(dof * n)
    load[2::dof] = 1
    f = M @ load                                                       # own weight
    Tf = T[:, np.flatnonzero(free & (np.asarray(abs(T).sum(0)).ravel() > 0))]
    k, m = (Tf.T @ K @ Tf).tocsc(), (Tf.T @ M @ Tf).tocsc()
    lu = splu(k, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
    F = Tf.T @ f
    w = eigsh(k, 4, m, sigma=0, OPinv=LinearOperator(k.shape, lu.solve), which="LM", return_eigenvectors=False)
    r = dict(dofs=k.shape[0], mass=float(load @ f) / RHO / float(d["volume"]), compliance=float(F @ lu.solve(F)), frequencies=(np.sqrt(np.sort(w)) / 2 / np.pi).tolist())
    pathlib.Path(file).with_suffix(".json").write_text(json.dumps(r))


def table(out):
    print(f"{'part':26s}{'model':15s}{'unknowns':>9s}{'mass':>8s}{'compliance':>12s}   first four frequencies, all against the fine solid")
    for name in CASES:
        ref = out / f"{name}.solid.json"
        if not ref.exists():
            continue
        r = json.loads(ref.read_text())
        for f in sorted(out.glob(f"{name}.*.json")):
            q = json.loads(f.read_text())
            print(f"{name:26s}{f.name.split('.')[1]:15s}{q['dofs']:9d}{100 * (q['mass'] - 1):+7.2f}%{100 * (q['compliance'] / r['compliance'] - 1):+11.2f}%   "
                  + " ".join(f"{100 * (a / b - 1):+6.2f}%" for a, b in zip(q["frequencies"], r["frequencies"])))


if __name__ == "__main__":
    sys.path.insert(0, str(HERE.parent))
    out = pathlib.Path(sys.argv[2])
    out.mkdir(exist_ok=True)
    if sys.argv[1] == "mesh":
        mesh(out, sys.argv[3:])
    elif sys.argv[1] == "solve":
        for f in sys.argv[3:]:
            solve(f)
    else:
        table(out)
