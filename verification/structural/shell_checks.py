"""Checks of shell_model() that do not use the kernel's walls, and a search with random panels.

``rays``: from the middle of every element a line along its normal is intersected with the triangles of the solid, by a few lines of numpy. The line must leave the
solid at the heights offset -+ thickness / 2. Elements inside of a joint, less than half a web away from another sheet, are left out, and so are those less than half
a thickness from a free border that is cut obliquely, if the line meets one of the two sides where it should: there the sheet ends in the middle of the cut.
``moved``: derivatives of nodes, thickness and offset against models rebuilt at both sides of the parameter values.
``python shell_checks.py FROM TO`` runs random panels with the seeds FROM to TO - 1: skins with pads, webs on both sides, feet, holes, as one or several solids.
"""
import pathlib
import sys
import warnings

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import thin_parts as tp  # noqa: E402
from structcad.shellmodel import _between, _layers  # noqa: E402

sc, shell_model = tp.sc, tp.shell_model


def triangles(s):
    r = []
    for q in s.solids:
        T = []
        for f in q.faces:
            x, t, _ = q.model._m.facets(f.index)
            T.append(x[t])
        r.append(np.concatenate(T))
    return r


def heights(x, n, T):
    """Heights over x along n where the line meets the triangles T."""
    a, u, v = T[:, 0], T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]
    p = np.cross(n, v)
    d = (u * p).sum(1)
    with np.errstate(all="ignore"):
        s = x - a
        b = (s * p).sum(1) / d
        q = np.cross(s, u)
        c, h = q @ n / d, (v * q).sum(1) / d
    with np.errstate(invalid="ignore"):
        ok = (np.abs(d) > 1e-12 * np.abs(d).max()) & (b > -1e-9) & (c > -1e-9) & (b + c < 1 + 1e-9)
    return np.sort(h[ok])


def rays(solid, mesh, curved=0.0):
    """(elements compared, elements in joints, largest error, wrong elements); curved: allowance for the triangles of curved faces."""
    T = triangles(solid)
    near = mesh.nodes[np.concatenate([c[:, :4] if c.shape[1] >= 4 else c[:, :3][:, [0, 1, 2, 2]] for c in mesh.cells.values()])]
    faces = np.concatenate(list(mesh.face.values()))
    mid, seen, joint, worst, wrong = near.mean(1), 0, 0, 0.0, []
    normals = {}
    k = 0
    for name, c in mesh.cells.items():
        for i in range(len(c)):
            x = near[k]
            n = np.cross(x[2] - x[0], x[3] - x[1])
            normals[k] = n / np.linalg.norm(n)
            k += 1
    N = np.array([normals[i] for i in range(k)])
    t = np.concatenate([a.mean(1) for a in mesh.thickness.values()])
    e = np.concatenate([a.mean(1) for a in mesh.offset.values()])
    S = np.concatenate(list(mesh.solid.values()))
    size = np.linalg.norm(near[:, 2] - near[:, 0], axis=1)
    ends = near[:, [0, 1, 1, 2, 2, 3, 3, 0]].reshape(-1, 2, 3)
    _, first, count = np.unique(np.array([sorted(map(tuple, q)) for q in ends.round(9).tolist()]).reshape(-1, 6), axis=0, return_index=True, return_counts=True)
    free = ends[first[count == 1]]
    free = free[np.linalg.norm(free[:, 1] - free[:, 0], axis=1) > 1e-9]
    for i in range(k):
        h = heights(mid[i], N[i], T[S[i]])
        lo, hi = e[i] - t[i] / 2, e[i] + t[i] / 2
        err = min((max(abs(a - lo), abs(b - hi)) for a in h for b in h if a < b), default=np.inf)
        inner = ((h > lo + 1e-6 + curved) & (h < hi - 1e-6 - curved)).any()
        if err < 1e-7 + curved and not inner:
            seen, worst = seen + 1, max(worst, err)
            continue
        o = (faces != faces[i]) & (np.abs(N @ N[i]) < .99)              # another sheet that crosses here
        d = np.abs(((mid[i] - mid[o]) * N[o]).sum(1)) - t[o] / 2 - np.abs(e[o])
        side = np.linalg.norm(mid[i] - mid[o], axis=1) < 3 * (size[o] + size[i]) + t[i] * 2
        a, b = free[:, 0], free[:, 1] - free[:, 0]
        s = np.clip(((mid[i] - a) * b).sum(1) / (b * b).sum(1), 0, 1)
        rim = len(free) and np.linalg.norm(a + s[:, None] * b - mid[i], axis=1).min() < t[i] / 2 and len(h) and min(abs(h - lo).min(), abs(h - hi).min()) < 1e-7 + curved
        if (d[side] < size[i] / 2 + 1e-9).any() or rim:
            joint += 1
        else:
            wrong.append((mid[i].round(4).tolist(), float(t[i]), float(e[i]), h.round(5).tolist()))
    return seen, joint, worst, wrong


def moved(shell, mesh, h=1e-5):
    """Largest differences of the derivatives from central differences of rebuilt models: nodes on the new sheets, thickness and offset."""
    names, m = mesh.names, shell.solid.model
    p0 = dict(zip(names, m._m.param_values))
    faces, out = [f.index for f in shell.shape.faces], np.zeros(2)
    for k, name in enumerate(names):
        v = []
        for s in (h, -h):
            q = shell.rebuild(**{name: p0[name] + s})
            X = mesh.fe.morph(**{name: p0[name] + s})
            new = q.shape.faces
            assert len(new) == len(faces)
            on = 0.0
            r = {}
            for t, c in mesh.cells.items():
                T, O = np.zeros(c.shape), np.zeros(c.shape)
                for f in faces:                                        # the order of the faces can change: the new sheet is the one on which the moved nodes lie
                    rows = mesh.face[t] == f
                    if not rows.any():
                        continue
                    y = X[c[rows]].mean(1)
                    g = min(new, key=lambda g: np.abs(np.asarray(sc.Shape(g.model, sc._core.Body.of([g.index], [], [])).distances(y)[0])).max())
                    for i in np.unique(mesh.wall[t][rows]):
                        some = rows & (mesh.wall[t] == i)
                        y = X[c[some]].reshape(-1, 3)
                        all_ = [(w, *_between(q._m, w, y)[:2]) for w in _layers(g) if w[3] == mesh.solid[t][some][0]]
                        w, a, b = min(all_, key=lambda z: np.abs(z[1] - mesh.thickness[t][some].ravel()).max())
                        on = max(on, np.abs(sc._core.surface_distance(q._m, w[0], y)).max())
                        T[some], O[some] = a.reshape(-1, c.shape[1]), b.reshape(-1, c.shape[1])
                r[t] = T, O
            v.append((r, on))
        out[0] = max(out[0], v[0][1], v[1][1])
        for t in mesh.cells:
            dT = (v[0][0][t][0] - v[1][0][t][0]) / (2 * h)
            dO = (v[0][0][t][1] - v[1][0][t][1]) / (2 * h)
            g = mesh.d_offset[t][..., k]
            out[1] = max(out[1], np.abs(dT - mesh.d_thickness[t][..., k]).max(), np.minimum(np.abs(dO - g), np.abs(dO + g)).max())
    return out


def panel(seed):
    """A random panel, as (model, solid)."""
    g = np.random.default_rng(seed)
    r = lambda a, b: float(np.round(g.uniform(a, b), 3))
    m = sc.Model(t=r(.04, .1), w=r(.04, .1), d=r(.02, .08), h=r(.4, .9))
    t, w, d, h = m["t"], m["w"], m["d"], m["h"]
    s, extra, across = m.box(6, 4, t), [], False
    ys = np.cumsum([r(.7, 1.1) for _ in range(3)])
    for i, y in enumerate(ys):
        kind, up = g.integers(6), g.random() < .7
        kind = 0 if kind == 5 and extra else 3 if kind == 4 and across else kind      # bonded parts must not run into webs
        across |= kind == 5
        z = (lambda a, b, up=up: (t + a, t + b) if up else (-b, -a))
        y = float(y)
        if kind <= 1:                                                  # blade, over the whole length or shorter
            x = (0, 6) if kind == 0 else (r(.5, 1.5), r(4, 5.5))
            s = s + tp.bx(m, x, (y - w / 2, y + w / 2), z(-t / 2, h))
        elif kind == 2:                                                # pad
            s = s + tp.bx(m, (r(.3, 2), r(3, 5.7)), (y - .25, y + .25), z(-t / 2, d))
        elif kind == 3:                                                # foot and web in one piece with the skin
            s = s + tp.bx(m, (0, 6), (y - .25, y + .25), z(-t / 2, d)) + tp.bx(m, (0, 6), (y - w / 2, y + w / 2), z(-t / 2, h))
        elif kind == 4:                                                # the same bonded
            extra.append(tp.bx(m, (0, 6), (y - .25, y + .25), z(0, d)) + tp.bx(m, (0, 6), (y - w / 2, y + w / 2), z(0, h)))
        else:                                                          # a web across the others
            x = r(1, 5)
            s = s + tp.bx(m, (x - w / 2, x + w / 2), (0, 4), z(-t / 2, h * r(.4, .8)))
    if g.random() < .4:
        s = s - m.cylinder(r(.1, .2), 5, origin=(r(1, 5), 3.65, -2))
    return m, m.collect([s, *extra]) if extra else s


def one(seed):
    """Result of one random panel: "ok", "refused", or what is wrong."""
    try:
        m, s = panel(seed)
        n = len(s.solids)
    except Exception as e:
        return f"no solid: {e}"
    for joints in ("offset", "links"):
        with warnings.catch_warnings(record=True) as told:
            warnings.simplefilter("always")
            try:
                q = shell_model(s, joints=joints)
                mesh = q.mesh(.25)
            except (ValueError, RuntimeError) as e:
                return f"refused {joints}: {str(e)[:150]}"
        if told:
            return f"warned {joints}: {str(told[0].message)[:170]}"
        seen, joint, worst, wrong = rays(s, mesh)
        # the joints explain the volume up to the crossings of three walls
        left = abs(q.volume - q.joint_volume - s.volume) / s.volume
        if wrong or left > (3e-3 if joints == "offset" else 1e-2) or {w["solid"] for w in q.walls} != set(range(n)):
            return f"WRONG {joints}: volume {left:.1e}, {len(wrong)} elements, first {wrong[:1]}"
    return "ok"


if __name__ == "__main__":
    a, b = map(int, sys.argv[1:3])
    count = {}
    for seed in range(a, b):
        r = one(seed)
        k = r.split()[0].rstrip(":")
        count[k] = count.get(k, 0) + 1
        if r != "ok":
            print(seed, r, flush=True)
    print(count)
