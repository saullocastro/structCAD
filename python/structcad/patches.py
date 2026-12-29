"""What is drawn of a mesh without a shape: its surface, divided by the named sets, and its lines. Used by :mod:`structcad.view` and :mod:`structcad.render`."""
import numpy as np
from .elements import _poly

__all__ = []

# corners of the sides of solid elements, counter-clockwise from outside
_SIDES = {"tet": [(0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)], "hex": [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)],
          "wedge": [(0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)], "pyramid": [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)]}
# colours of sets: eight hues in a fixed order, neighbours in it are told apart by colour-blind people too
_HUES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
_CREASE = np.cos(np.radians(40))


class Patch:
    """Elements that belong to the same sets. As a face or an edge of a shape it has `index`, `type` and `tags`, the names of its sets."""

    def __init__(self, index, tags, cells, smooth, color):
        self.index, self.tags, self.cells, self.color = index, tags, [c for _, c in cells], color      # cells: one array for each type; color: of the sets, or None
        self.type, self.smooth = " and ".join(k for k, _ in cells), smooth                                # smooth: for each array the numbers of the parts without a sharp bend


def _sides(name):
    """Sides of a solid element as numbers of its nodes, with the middle nodes behind the corners, by the name of their type."""
    kind, X, _ = _poly(name)
    n = {"tet": 4, "hex": 8, "wedge": 6, "pyramid": 5}[kind]
    out = {}
    for s in _SIDES[kind]:
        mid = [n + int(np.abs(X[n:] - (X[a] + X[b]) / 2).sum(1).argmin()) for a, b in zip(s, s[1:] + s[:1])] if len(X) > n else []
        out.setdefault({3: "tri3", 4: "quad4", 6: "tri6", 8: "quad8"}[len(s) + len(mid)], []).append([*s, *mid])
    return out


def _corners(name, c):
    """Sorted corners of surface elements, four numbers each."""
    n = 3 if name.startswith("tri") else 4
    return np.sort(np.c_[c[:, :n], np.full((len(c), 4 - n), -1)], axis=1)


def _member(sets, cells):
    """For every type of element the table (element, set) of what belongs to what."""
    out = {k: np.zeros((len(c), len(sets)), bool) for k, c in cells.items()}
    for j, s in enumerate(sets.values()):
        for k, r in s["elements"].items():
            if k in out:
                out[k][r, j] = True
    return out


def _joined(n, a, b):
    """Numbers of the connected parts of n things of which a[i] and b[i] are joined."""
    p = np.arange(n)
    while True:
        low = np.minimum(p[a], p[b])
        q = p.copy()
        np.minimum.at(q, p[a], low)
        np.minimum.at(q, p[b], low)
        while not np.array_equal(q[q], q):
            q = q[q]
        if np.array_equal(p, q):
            return p
        p = q


def surface(mesh):
    """Surface elements to draw: the outer sides of the solid elements and the elements of surfaces, each place once. ({type: connectivity}, {type: table of the sets}, closed)"""
    solid, flat = _member(mesh._sets, mesh.solid_cells), _member(mesh._sets, mesh.surface_cells)
    C, M, own = {}, {}, {}
    for k, c in mesh.solid_cells.items():
        for t, sides in _sides(k).items():
            C.setdefault(t, []).extend(c[:, s] for s in sides)
            M.setdefault(t, []).extend(solid[k] for s in sides)
    n = {t: sum(map(len, c)) for t, c in C.items()}
    closed = bool(C)
    for k, c in mesh.surface_cells.items():
        C.setdefault(k, []).append(c)
        M.setdefault(k, []).append(flat[k])
    C, M = {t: np.concatenate(c) for t, c in C.items()}, {t: np.concatenate(m) for t, m in M.items()}
    kinds = list(C)
    if closed:
        of_solid = np.concatenate([np.arange(len(C[t])) < n.get(t, 0) for t in kinds])
        _, at = np.unique(np.concatenate([_corners(t, C[t]) for t in kinds]), axis=0, return_inverse=True)
        at = at.ravel()
        sides, given = np.bincount(at, of_solid), np.bincount(at, ~of_solid)
        sets = np.zeros((len(sides), len(mesh._sets)), int)                       # an element of a surface on a side of a solid: the side is drawn, with the sets of both
        table = np.concatenate([M[t] for t in kinds])
        np.add.at(sets, at[~of_solid], table[~of_solid])
        outer = sides[at] == 1
        keep = np.where(of_solid, outer, ~outer)
        table = table | (of_solid & outer)[:, None] & (sets[at] > 0)
        closed = not (~of_solid & keep).any()                                     # further sheets would confuse the caps of a cut
        cut = np.cumsum([0] + [len(C[t]) for t in kinds])
        M = {t: table[a:b][keep[a:b]] for t, a, b in zip(kinds, cut, cut[1:])}
        C = {t: C[t][keep[a:b]] for t, a, b in zip(kinds, cut, cut[1:])}
        C, M = {t: c for t, c in C.items() if len(c)}, {t: M[t] for t, c in C.items() if len(c)}
    return C, M, closed


def _smooth(X, cells, group):
    """For every element, in the order of the types, the number of the part of its group that it belongs to: no sharp bend and no change of the side lies inside. And the sides at which parts end."""
    N, S, E, k = [], [], [], 0
    for t, c in cells.items():
        q = c[:, :3 if t.startswith("tri") else 4]
        n = np.cross(X[q[:, 2]] - X[q[:, 0]], X[q[:, -1]] - X[q[:, 1]] if q.shape[1] == 4 else X[q[:, 2]] - X[q[:, 1]])
        N.append(n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None])
        for a in range(q.shape[1]):
            b = (a + 1) % q.shape[1]
            S.append(np.c_[q[:, a], q[:, b], c[:, q.shape[1] + a] if c.shape[1] > q.shape[1] else np.full(len(c), -1)])
            E.append(np.arange(k, k + len(c)))
        k += len(c)
    N, S, E = np.concatenate(N), np.concatenate(S), np.concatenate(E)
    lo, hi = S[:, :2].min(1), S[:, :2].max(1)
    o = np.lexsort((hi, lo))
    first = np.r_[True, (lo[o][1:] != lo[o][:-1]) | (hi[o][1:] != hi[o][:-1])]
    at = np.flatnonzero(first)
    two = np.diff(np.r_[at, len(o)]) == 2
    a, b = o[at[two]], o[at[two] + 1]
    same = (S[a, 0] == S[b, 1]) & (group[E[a]] == group[E[b]]) & ((N[E[a]] * N[E[b]]).sum(1) > _CREASE)
    return _joined(k, E[a[same]], E[b[same]]), S[np.r_[o[at[~two]], a[~same]]]


def patches(mesh, X):
    """(patches of the surface, patches of the lines, sides of elements where a set, a sheet or a smooth part ends as (node, node, middle node or -1), closed)"""
    cells, member, closed = surface(mesh)
    names = list(mesh._sets)
    lines, line_member = mesh.line_cells, _member(mesh._sets, mesh.line_cells)
    every = [np.concatenate(list(m.values())) if m else np.zeros((0, len(names)), bool) for m in (member, line_member)]
    count = sum(m.sum(0) for m in every)
    # the smallest set of an element gives its colour, so that a set of everything does not hide the others; more sets than hues stay without
    rank = np.lexsort((np.arange(len(names)), count))
    smallest = lambda m: next((int(j) for j in rank if m[j]), -1)
    out, border = [], np.zeros((0, 3), int)
    combos = []
    for m in every:
        u, g = np.unique(m, axis=0, return_inverse=True) if len(names) else (np.zeros((min(len(m), 1), 0), bool), np.zeros(len(m), int))
        combos.append((u[::-1], len(u) - 1 - g.ravel()))
    win = sorted({smallest(u) for u, _ in combos for u in u} - {-1})
    hue = dict(zip(win, _HUES))
    if len(every[0]):
        part, border = _smooth(X, cells, combos[0][1])
    for (u, g), C in zip(combos, (cells, lines)):
        r = []
        cut = np.cumsum([0] + [len(c) for c in C.values()])
        for i, m in enumerate(u):
            mine = [(k, c[g[a:b] == i], part[a:b][g[a:b] == i] if C is cells else None) for (k, c), a, b in zip(C.items(), cut, cut[1:])]
            mine = [q for q in mine if len(q[1])]
            r.append(Patch(i, [t for t, q in zip(names, m) if q], [q[:2] for q in mine], [q[2] for q in mine], hue.get(smallest(m))))
        out.append(r)
    return *out, border, closed
