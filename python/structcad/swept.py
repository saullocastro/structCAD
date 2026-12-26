"""Offsets in which whole features disappear: bosses thinner than twice the distance in an offset inwards, holes and pockets narrower than this in an offset outwards.

With sharp joints a moved face goes on beyond its edges. Below a boss all of whose points are nearer than d to its surface, the offset inwards is therefore the one of the solid without the boss, and
the same holds for a hole and an offset outwards. The features are taken away first (:meth:`structcad.api.Shape.defeature`), then the faces are moved. Used after the ordinary offset has failed.
"""
import numpy as np
from . import _core
from .reshape import _all_faces, _parts, _sound


def _clusters(m, b, inwards):
    """Groups of faces joined by edges other than the inner ones (inwards) or the outer ones: bosses, or holes and pockets, and the rest."""
    angle = m.edge_angles(b)
    use, pairs = {}, []
    ids = _all_faces(b)
    for f in ids:
        for l in m.face_info(f)["loops"]:
            for e, _ in l:
                use.setdefault(e, []).append(f)
    for e, f in use.items():
        a = angle.get(e)
        if len(f) == 2 and (a is None or not (a > np.pi + 1e-6 if inwards else a < np.pi - 1e-6)):
            pairs.append(tuple(f))
    return _parts(ids, pairs)


def _stands_alone(m, g, loops):
    """Do the faces g end at complete inner outlines of their neighbours only? Other groups, as steps and ribs up to the side, change the outlines of the faces beside them: long searches, mostly in vain."""
    own = {e for f in g for l in loops[f] for e in l}
    inner = {e for f, q in loops.items() if f not in g for l in q[1:] if set(l) <= own for e in l}
    count = {}
    for f in g:
        for l in loops[f]:
            for e in l:
                count[e] = count.get(e, 0) + 1
    return bool(inner) and all(e in inner for e, n in count.items() if n == 1)


def _inside(shape, n, seed=1):
    """Some points inside of a solid."""
    lo, hi = (np.asarray(x) for x in shape.bbox)
    x = np.random.default_rng(seed).uniform(lo, hi, (n, 3))
    return x[shape.distances(x, signed=True).value < 0]


def without_swept(model, s, d):
    """The solid without the features that an offset by d sweeps completely, or None if there are none."""
    from .api import Shape
    m, b, inwards, size = model._m, s._b, d < 0, abs(d)
    now, V = s, s.volume
    groups = sorted(_clusters(m, b, inwards), key=len)
    for g in groups[:-1]:
        ids = _all_faces(b)
        if not set(g) <= set(ids) or not _stands_alone(m, set(g), {f: [[e for e, _ in l] for l in m.face_info(f)["loops"]] for f in ids}):
            continue
        try:
            q, _, _ = _core.remove_group(m, b, set(g))
            _sound(m, b, q, "offset")
            new = Shape(model, q, ("_unify", (s,), {}))
            if (new.volume < V) != inwards:
                continue
            part = now - new if inwards else new - now
            if abs(part.volume - abs(V - new.volume)) > 1e-9 * V:       # it must be one feature, with nothing on the other side
                continue
            x = _inside(part, 4000)
            if len(x) < 50 or np.abs(s.distances(x).value).max() > size * (1 - 1e-6):
                continue
        except (ValueError, RuntimeError):
            continue
        b, now, V = q, new, new.volume
    return None if now is s else now


def offset_without(model, s, dist, open=()):
    """Offset by one distance for all faces but the open ones (0), without the features that it sweeps. None if there are no such features or the result does not hold."""
    from .api import Shape, _val
    d = [x for f, x in dist.items() if f not in open]
    v = {round(_val(x) / abs(_val(d[0])), 12) for x in d}
    if len(v) != 1 or not _val(d[0]):
        return None
    new = without_swept(model, s, _val(d[0]))
    if new is None:
        return None
    ids = [f.index for f in new.faces]
    if not set(open) <= set(ids):
        return None
    r = model._m.offset(new._b, {f: 0.0 if f in open else d[0] for f in ids}, False)
    o = Shape(model, r, ("_unify", (s,), {}))
    size, x = abs(_val(d[0])), np.array([e.point_at(t) for e in o.edges for t in (0.0, 0.37, 0.71)])
    far = s.sheet([f for f in s.faces if f.index not in open]).distances(x).value if open else s.distances(x).value
    return None if o.check() or np.abs(far).min() < size * (1 - 1e-6) else r
