"""Changes of single faces: dimensions between faces, removal of features, and the repair steps of healing.

Use the methods :meth:`structcad.api.Shape.dimension`, :meth:`structcad.api.Shape.defeature` and :meth:`structcad.api.Shape.heal`: the functions here do their work.
"""
import numpy as np
from . import _core


def _parts(ids, pairs):
    """Connected groups of the numbers in `ids`."""
    ids, near = list(dict.fromkeys(ids)), {}
    for a, b in pairs:
        near.setdefault(a, []).append(b)
        near.setdefault(b, []).append(a)
    left, out = set(ids), []
    for i in ids:
        if i not in left:
            continue
        left.discard(i)
        q = [i]
        for a in q:
            for b in near.get(a, []):
                if b in left:
                    left.discard(b)
                    q.append(b)
        out.append(q)
    return out


def _uses(m, faces):
    """{edge: faces} of some faces, a face twice if it has the edge twice."""
    n = {}
    for f in faces:
        for l in m.face_info(f)["loops"]:
            for e, _ in l:
                n.setdefault(e, []).append(f)
    return n


def _neighbours(m, faces):
    return [(a, b) for q in _uses(m, faces).values() for a in q for b in q if a < b]


def _all_faces(b):
    return [f for i in range(b.n_solids) for sh in b.shells(i) for f, _ in sh] + list(b.free_faces)


def _size(m, b):
    lo, hi = m.bbox(b)
    return float(np.linalg.norm(np.subtract(hi, lo)))


def _sound(m, old, new, what):
    """Refuse a result with defects that the shape did not have."""
    bad = [d for d in _core.defects(m, new, 1e-7 * _size(m, new)) if d[0] not in ("tiny edge", "tiny face", "sliver face")]
    if not bad:
        return
    known = {d[0] for d in _core.defects(m, old, 1e-7 * _size(m, old))}
    for kind, faces, _, _, _, x in bad:
        if kind not in known:
            raise ValueError(f"{what}: the result would not be sound: {kind} at ({', '.join(f'{y:.5g}' for y in x)})" + (f", faces {', '.join(map(str, faces))}" if faces else "") + "; the change is too large")


def _resized(m, b, d):
    """Body whose faces in ``d`` are moved outwards by these distances."""
    return m.offset(b, {f: d.get(f, 0.0) for f in _all_faces(b)}, False)


def dimension(model, s, value, faces, to, move):
    """Give a radius or a distance another value.

    Parameters
    ----------
    model : Model
        The model.
    s : Shape
        The shape.
    value : float or Expr
        New radius or distance (length).
    faces, to : rule, tag, Face or list of Face
        The faces; `to` None for a radius.
    move : {"to", "from", "both"}
        Which side moves.

    Returns
    -------
    body : _core.Body
    info : dict
        ``old``, the value before, and ``moved``, the numbers of the faces that changed.

    Raises
    ------
    ValueError
        If the faces have no such dimension or the topology would change.

    See Also
    --------
    structcad.api.Shape.dimension : The method that calls this, with the theory.
    """
    from .api import _val
    m, b = model._m, s._b
    if move not in ("to", "from", "both"):
        raise ValueError("move must be 'to', 'from' or 'both'")
    if not _val(value) > 0:
        raise ValueError(f"dimension: the value {_val(value):g} is not positive")
    fs, size = model._faces(s, faces), _size(m, b)
    if to is not None:
        gs = model._faces(s, to)
        if set(fs) & set(gs):
            raise ValueError(f"dimension: face {min(set(fs) & set(gs))} is on both sides")
        n, old = _core.face_gap(m, b, fs[0], gs[0])
        for group, other, sign in ((fs, gs[0], -1), (gs, fs[0], 1)):    # all faces of a side have to be at the same place
            for f in group[1:]:
                d = _core.face_gap(m, b, other, f)[1]
                if abs(_val(d) - _val(old)) > 1e-7 * size:
                    raise ValueError(f"dimension: faces {group[0]} and {f} have different distances, {_val(old):.6g} and {_val(d):.6g}, from face {other}")
        c, moved, r = value - old, [], b
        steps = {"to": [(gs, c)], "from": [(fs, -c)], "both": [(fs, -c / 2), (gs, c / 2)]}[move]
        for k, (group, d) in enumerate(steps):
            if k:                                           # the numbers after the first step
                group = [new.get(f, f) for f in group]
            q, all_ = _core.move_faces(m, r, set(group), n, d)
            new = dict(zip(_all_faces(r), _all_faces(q)))
            moved += all_
            r = q
        _sound(m, b, r, "dimension")
        return r, dict(old=_val(old), moved=sorted(set(moved)))
    R = [_core.face_radius(m, b, f) for f in fs]
    r0 = _val(R[0][0])
    for f, (r, _) in zip(fs, R):
        if abs(_val(r) - r0) > 1e-7 * size:
            raise ValueError(f"dimension: faces {fs[0]} and {f} have different radii, {r0:.6g} and {_val(r):.6g}")
    mine = set(fs)
    if not any((a in mine) != (c in mine) for a, c in _core.smooth_edges(m, b)):
        q, done = b, 0.0
        if _val(value) == r0:                               # offset() takes a distance of zero as a constant, so two steps
            done = r0 / 64
            q = _resized(m, b, {f: done * k for f, (_, k) in zip(fs, R)})
        new = dict(zip(_all_faces(b), _all_faces(q)))
        q = _resized(m, q, {new[f]: (value - r - done) * k for f, (r, k) in zip(fs, R)})
        _sound(m, b, q, "dimension")
        return q, dict(old=r0, moved=sorted(mine))
    try:                                                    # a blend: made again on the edges that it had rounded
        q, edges = _without(m, b, _parts(fs, [(a, c) for a, c in _neighbours(m, _all_faces(b)) if a in mine and c in mine]))
    except ValueError as e:
        raise ValueError(f"dimension: the faces with the radius {r0:.6g} continue their neighbours smoothly, but are not one blend that can be made again ({e})") from None
    from .api import Edge, Shape
    base = Shape(model, q)
    r = model._fillet_(base, [Edge(model, e) for e in edges], value, None, None)
    return r, dict(old=r0, moved=sorted(mine))


def _without(m, b, groups):
    """Body without the groups of faces, and the edges at which their neighbours meet now."""
    edges = []
    for g in groups:
        b, new, to = _core.remove_group(m, b, set(g))
        edges = [to.get(e, e) for e in edges] + list(new)
    return b, edges


def defeature(model, s, faces, size):
    """Remove faces and continue their neighbours.

    Parameters
    ----------
    model : Model
        The model.
    s : Shape
        The shape.
    faces : rule, tag, Face or list of Face, or None
        The faces to remove.
    size : float or None
        Remove all holes, pockets, bosses and blends smaller than this (length).

    Returns
    -------
    body : _core.Body
    info : dict
        ``removed`` and ``kept``: descriptions of the features.

    Raises
    ------
    ValueError
        If a feature given by `faces` cannot be removed, or not exactly one of `faces` and `size` is given.

    See Also
    --------
    structcad.api.Shape.defeature : The method that calls this, with the theory.
    """
    from .api import Face
    m, b = model._m, s._b
    if (faces is None) == (size is None):
        raise ValueError("defeature: give either the faces or a size")
    everything = _all_faces(b)
    near = _neighbours(m, everything)
    if faces is not None:
        ids = model._faces(s, faces)
        mine = set(ids)
        groups = _parts(ids, [(p, q) for p, q in near if p in mine and q in mine])
    else:
        if not size > 0:
            raise ValueError("defeature: the size must be positive")
        smooth = {}
        for p, q in _core.smooth_edges(m, b):
            smooth.setdefault(p, set()).add(q)
            smooth.setdefault(q, set()).add(p)
        small, blends, extent = set(), set(), {}
        for f in everything:
            x = np.concatenate([_core.edge_points(m, e, np.linspace(0, 1, 9)) for l in m.face_info(f)["loops"] for e, _ in l])
            extent[f] = np.linalg.norm(np.ptp(x, axis=0))
            if extent[f] <= size:
                small.add(f)
            elif Face(model, f).type not in ("plane", "nurbs"):
                try:
                    r = _core.face_radius(m, b, f)[0]
                except ValueError:
                    continue
                if 2 * getattr(r, "value", r) <= size:
                    (blends if smooth.get(f) else small).add(f)
        near_ = {}
        for p, q in near:
            near_.setdefault(p, set()).add(q)
            near_.setdefault(q, set()).add(p)
        mine = small | blends
        mine |= {f for f in everything if f not in mine and extent[f] <= 1.5 * size and near_.get(f) and near_[f] <= mine}         # floors and lids: a round one has this extent
        groups = _parts([f for f in everything if f in mine], [(p, q) for p, q in near if p in mine and q in mine])
    removed, kept = [], []

    def name(g):
        kinds = [Face(model, f).type for f in g]
        x = np.mean([Face(model, f).centroid for f in g], axis=0)
        return f"{', '.join(f'{kinds.count(k)} {k}' for k in dict.fromkeys(kinds))} at ({', '.join(f'{y:.5g}' for y in x)})"

    todo = [groups] if groups else []
    while todo:                                             # all at once, else in halves: a plate with 100 holes is one step
        some = todo.pop(0)
        try:
            q = _core.remove_feature(m, b, {f for g in some for f in g})
            _sound(m, b, q, "defeature")
        except (ValueError, RuntimeError) as e:
            if len(some) > 1:
                todo[:0] = [some[:len(some) // 2], some[len(some) // 2:]]
                continue
            if faces is not None:
                raise
            g = some[0]
            for part in (blends, small):                    # a blend beside a hole: one of them may go alone
                k = part & set(g)
                if 0 < len(k) < len(g):
                    todo += [[p] for p in _parts([f for f in g if f in k], [(p, q) for p, q in near if p in k and q in k])]
            kept.append(f"{name(g)}: {e}")
            continue
        b = q
        removed += map(name, some)
    return b, dict(removed=removed, kept=kept)


def _connected(m, faces):
    """Parts of the faces that are connected by edges of two of them: (faces, whether each has to be turned to agree with the first one, whether the part has two sides)."""
    n = {}
    for f in faces:
        for l in m.face_info(f)["loops"]:
            for e, rev in l:
                n.setdefault(e, []).append((f, rev))
    near = {f: [] for f in faces}
    for q in n.values():
        if len(q) == 2 and q[0][0] != q[1][0]:
            (f, a), (g, c) = q
            near[f].append((g, a == c))
            near[g].append((f, a == c))
    turn, parts = {}, []
    for f0 in faces:
        if f0 in turn:
            continue
        turn[f0], part, two = False, [f0], True
        for f in part:
            for g, other in near[f]:
                if g not in turn:
                    turn[g] = turn[f] ^ other
                    part.append(g)
                elif turn[g] != turn[f] ^ other:
                    two = False
        parts.append((part, turn, two))
    return parts


def same_side(m, b):
    """Turn faces of open sheets so that neighbours have their normals on the same side; in each part the smaller area is turned, of equal ones that without the first face.

    Parameters
    ----------
    m : _core.Model
        Model in the kernel.
    b : _core.Body
        Body with free faces.

    Returns
    -------
    body : _core.Body
    changes : list of str
        What was turned, and which parts have no two sides.
    """
    faces, notes, turned = list(b.free_faces), [], {}
    for part, turn, two in _connected(m, faces):
        if not two:
            notes.append(f"the part with face {part[0]} has only one side, like a Moebius strip: its faces were not turned")
            continue
        A = {f: m.props(_core.Body.of([f], [], []), 2)[0][0] for f in part}
        flip = [f for f in part if turn[f]]
        if 2 * sum(A[f] for f in flip) > sum(A.values()) * (1 + 1e-9):        # equal halves: the first face keeps its side, rounding does not decide
            flip = [f for f in part if not turn[f]]
        for f in flip:
            turned[f] = _core.turned_face(m, f)
    if turned:
        notes.append(f"{len(turned)} faces were turned to the side of their neighbours")
    solids = [[list(sh) for sh in b.shells(i)] for i in range(b.n_solids)]
    return _core.body(solids, [turned.get(f, f) for f in faces], list(b.free_edges), list(b.free_verts)), notes


def _sides(model, faces, how, to):
    """For every face the least and the largest cosine between its normal and the wanted direction, the share of its area with a negative one, their integral, and the area."""
    from .api import Shape
    val = lambda x: np.array([float(q) for q in x])
    p, a = (val(to), None) if how == "direction" or len(to) == 3 else (val(to[0]), val(to[1]) / np.linalg.norm(val(to[1])))
    T = Shape(model, _core.Body.of(faces, [], [])).tessellate(angle=0.1)._t
    X, t = np.asarray(T.nodes)[np.asarray(T.points)], np.asarray(T.triangles)
    if how == "direction":
        V = np.tile(p / np.linalg.norm(p), (len(X), 1))
    else:
        V = X - p if a is None else (X - p) - np.outer((X - p) @ a, a)
        r = np.linalg.norm(V, axis=1)
        size = np.abs(X - p).max()
        V = np.where(r[:, None] > 1e-9 * size, V / np.maximum(r, 1e-300)[:, None], 0.0) * (1 if how == "away" else -1)
    c = (np.asarray(T.normals) * V).sum(1)
    out = {}
    for f, i, j, k, l in zip(T.faces.tolist(), T.triangle_start[:-1], T.triangle_start[1:], T.point_start[:-1], T.point_start[1:]):
        q, x = t[i:j], X[k:l]
        n = np.cross(x[q[:, 1]] - x[q[:, 0]], x[q[:, 2]] - x[q[:, 0]]) / 2
        A, d = np.linalg.norm(n, axis=1), c[k:l][q].mean(1)
        out[f] = c[k:l].min(), c[k:l].max(), A[d < 0].sum() / A.sum(), (n * V[k:l][q].mean(1)).sum(), A.sum()
    return out


def orient(model, s, how, to, chosen, whole):
    """Turn faces of open sheets to a chosen side, see :meth:`structcad.api.Shape.orient`.

    Parameters
    ----------
    model : Model
        Model of the shape.
    s : Shape
        Shape with open sheets.
    how : {"direction", "away", "towards"}
        Meaning of `to`.
    to : tuple
        Direction, point, or axis as a pair (point, direction).
    chosen : list of int or None
        Numbers of the faces to look at; None: all faces of the sheets.
    whole : bool
        Decide connected sheets as a whole.

    Returns
    -------
    body : _core.Body
    info : dict
        ``"turned"``, the new faces, and ``"changes"``, in words.

    Raises
    ------
    ValueError
        If a face or a sheet has no clear side.
    """
    from .api import Face, _place
    m, b, free = model._m, s._b, list(s._b.free_faces)
    if not free:
        raise ValueError("orient: the shape has no open sheet" + (": the normals of a solid always point outwards" if b.n_solids else ""))
    faces = free if chosen is None else chosen
    if other := set(faces) - set(free):
        raise ValueError(f"orient: {Face(model, min(other))!r} belongs to a solid, whose normals always point outwards")
    side = _sides(model, faces, how, to)
    if how == "direction":
        wish = f"the direction {_place([float(q) for q in to])}"
    else:
        wish = (f"the direction {how} from " if how == "away" else "the direction towards ") + (f"the point {_place([float(q) for q in to])}" if len(to) == 3 else f"the axis through {_place([float(q) for q in to[0]])}")
    flip, vague = [], []
    if whole:
        for part, turn, two in _connected(m, faces):
            name = f"the sheet of {len(part)} face{'s' * (len(part) > 1)} with {Face(model, part[0])!r}"
            if not two:
                raise ValueError(f"orient: {name} has only one side, like a Moebius strip")
            total, area = sum(side[f][3] * (-1 if turn[f] else 1) for f in part), sum(side[f][4] for f in part)
            if abs(total) < 1e-3 * area:
                vague.append(f"{name} looks as much to one side as to the other")
            flip += [f for f in part if turn[f] == (total > 0)]
    else:
        for f in faces:
            lo, hi, share = side[f][:3]
            if max(-lo, hi) <= 1e-6:
                vague.append(f"the normal of {Face(model, f)!r} is at right angles to it")
            elif lo < -1e-6 and hi > 1e-6:
                vague.append(f"{Face(model, f)!r} looks to both sides, {100 * share:.3g} % of its area against it")
            elif hi <= 1e-6:
                flip.append(f)
    if vague:
        raise ValueError(f"orient: no clear side for {wish}: " + "; ".join(vague[:3]) + (f"; and {len(vague) - 3} more" if len(vague) > 3 else "")
                         + (". Choose another direction or point for them" if whole else ". Leave them out with faces=, choose another direction or point for them, or let whole=True decide connected sheets by their area"))
    new = {f: _core.turned_face(m, f) for f in flip}
    solids = [[list(sh) for sh in b.shells(i)] for i in range(b.n_solids)]
    return (_core.body(solids, [new.get(f, f) for f in free], list(b.free_edges), list(b.free_verts)),
            dict(turned=[Face(model, f) for f in new.values()], changes=[f"{len(new)} of {len(faces)} faces were turned"]))


def _loops(m, faces):
    """Closed loops of the edges that only one of the faces has, as lists of edges, and the open rest."""
    free = [e for e, q in _uses(m, faces).items() if len(q) == 1]
    ends = {e: m.edge_info(e)["verts"] for e in free}
    at = {}
    for e in free:
        for v in ends[e]:
            at.setdefault(v, []).append(e)
    groups = _parts(free, [(q[0], e) for q in at.values() for e in q[1:]])
    ok = [g for g in groups if all(len(at[v]) == 2 for e in g for v in ends[e])]
    return ok, [g for g in groups if g not in ok]


def _length(m, edges):
    return sum(m.edge_info(e)["length"] for e in edges)


def fill_holes(model, b, how, tol):
    """Close the holes of open sheets.

    Parameters
    ----------
    model : Model
        The model.
    b : _core.Body
        Body with free faces.
    how : float, bool or {"plane", "smooth"}
        Largest extent of the holes, or True for all, or how all of them are closed.
    tol : float
        Distance within which an outline counts as plane (length).

    Returns
    -------
    body : _core.Body
    changes : list of str
        What was filled, and what stayed open and why.
    """
    m, notes, out, solids = model._m, [], [], [[list(sh) for sh in b.shells(i)] for i in range(b.n_solids)]
    faces = list(b.free_faces)

    def extent(g):
        x = np.concatenate([_core.edge_points(m, e, np.linspace(0, 1, 17)) for e in g])
        c = x.mean(0)
        w, V = np.linalg.eigh((x - c).T @ (x - c))
        return float(np.linalg.norm(np.ptp(x, axis=0))), float(np.abs((x - c) @ V[:, 0]).max()), c, V[:, 0]

    def close(g, part):
        size, off, c, _ = extent(g)
        name = f"hole at ({', '.join(f'{y:.5g}' for y in c)}) with {len(g)} edges"
        why = []
        if how != "smooth" and off <= tol:
            try:
                return list(m.face([_core.Body.of([], g, [])]).free_faces), f"{name}: closed with a plane"
            except (ValueError, RuntimeError) as e:
                why.append(str(e))
        if how != "plane":
            for k in (1, 0):
                try:
                    q, info = _core.fill(m, g, part if k else [], k, [])
                    if k and info["angle"] > 0.02:          # sharp edges at the outline: no tangent planes to follow
                        why.append(f"tangent filling misses the tangent planes by {info['angle']:.2g} rad")
                        continue
                    return list(q.free_faces), f"{name}: closed with a smooth patch" + (f", tangent to its neighbours within {info['angle']:.1g} rad" if k else " that follows its edges only")
                except (ValueError, RuntimeError) as e:
                    why.append(str(e))
        return None, f"{name} stays open: {'; '.join(why) or f'its outline is {off:.2g} away from a plane'}"
    for part in _parts(faces, _neighbours(m, faces)):
        loops, odd = _loops(m, part)
        for g in odd:
            notes.append(f"the free edges {', '.join(map(str, g[:6]))} form no simple loop: not filled")
        loops.sort(key=lambda g: extent(g)[0])
        if isinstance(how, (int, float)) and not isinstance(how, bool):
            big = [g for g in loops if extent(g)[0] > how]
            if big:
                notes.append(f"{len(big)} openings larger than {how:g} were not filled")
            loops = [g for g in loops if extent(g)[0] <= how]
        now, done = list(part), 0
        for k, g in enumerate(loops):
            new, note = close(g, part)
            if new is not None and k == len(loops) - 1 and not odd and all(len(q) == 2 for q in _uses(m, now + new).values()):
                try:
                    q = m.solid(now + new)
                except RuntimeError:
                    q = None
                if q is None or not abs(m.props(q, 3)[0][0]) > 1e-9 * m.props(q, 2)[0][0]**1.5:            # the last loop is the border of a plate, not a hole
                    notes.append(f"the opening of {_length(m, g):.4g} length is the border of the sheet: not filled")
                    continue
                solids += [[list(sh) for sh in q.shells(i)] for i in range(q.n_solids)]
                now, done = [], done + 1
                notes += [note, "a closed part became a solid"]
                break
            notes.append(note)
            if new is not None:
                now += new
                done += 1
        out += now
    return _core.body(solids, out, list(b.free_edges), list(b.free_verts)), notes


def trim(model, b):
    """Divide free faces where they run through each other and drop the pieces that stick out of the closed part.

    Parameters
    ----------
    model : Model
        The model.
    b : _core.Body
        Body with free faces.

    Returns
    -------
    body : _core.Body
    changes : list of str
        What was cut off, or why nothing was.
    """
    from .api import Shape
    m, faces = model._m, list(b.free_faces)
    cross = [d for d in _core.defects(m, _core.Body.of(faces, [], []), 1e-7 * _size(m, b)) if d[0] == "faces cross"] if faces else []
    if not cross:
        return b, []
    q = model.fragment([Shape(model, _core.Body.of([f], [], [])) for f in faces])._b
    pieces = list(q.free_faces)
    left = list(pieces)
    while left:                                             # a piece with a free edge bounds nothing
        n = _uses(m, left)
        stay = [f for f in left if all(len(n[e]) > 1 for l in m.face_info(f)["loops"] for e, _ in l)]
        if len(stay) == len(left):
            break
        left = stay
    where = f"{len(cross)} pairs of faces run through each other, e.g. at ({', '.join(f'{y:.5g}' for y in cross[0][5])})"
    if not left:
        return b, [f"{where}: not trimmed, as the pieces enclose nothing"]
    if any(len(e) != 2 for e in _uses(m, left).values()):
        return b, [f"{where}: not trimmed, as the pieces enclose several parts and it is not clear which are meant"]
    s = m.solid(left)
    solids = [[list(sh) for sh in b.shells(i)] for i in range(b.n_solids)] + [[list(sh) for sh in s.shells(i)] for i in range(s.n_solids)]
    return _core.body(solids, [], list(b.free_edges), list(b.free_verts)), [f"{where}: {len(pieces) - len(left)} pieces that stick out were cut off, and the rest became {s.n_solids} solid{'s' if s.n_solids > 1 else ''}"]


def crossings(model, s):
    """Curves in which faces of a shape run through each other.

    Parameters
    ----------
    model : Model
        The model.
    s : Shape
        The shape.

    Returns
    -------
    body : _core.Body
        Edges.
    info : dict
        ``pairs``: the numbers of the two faces for each edge.
    """
    from .api import Shape
    m = model._m
    found = {tuple(sorted(d[1])) for d in _core.defects(m, s._b, 1e-7 * _size(m, s._b)) if d[0] == "faces cross"}
    edges, pairs = [], []
    for a, c in sorted(found):
        q = model.fragment([Shape(model, _core.Body.of([f], [], [])) for f in (a, c)])._b
        for e, f in _uses(m, list(q.free_faces)).items():
            if len(f) > 2:
                edges.append(e)
                pairs.append((a, c))
    return _core.Body.of([], edges, []), dict(pairs=pairs)
