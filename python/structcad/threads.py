"""Threads by name or by pitch, as geometry or as a tag on the cylinder: the work behind :meth:`structcad.Shape.thread`."""
import math
import re
import numpy as np
from .api import Shape, _val, cos, sin, tan
from .features import FULL, rounds

# coarse pitches in mm of ISO 261, the usual sizes
PITCH = {1: .25, 1.2: .25, 1.4: .3, 1.6: .35, 1.8: .35, 2: .4, 2.2: .45, 2.5: .45, 3: .5, 3.5: .6, 4: .7, 5: .8, 6: 1., 8: 1.25, 10: 1.5, 12: 1.75, 14: 2., 16: 2., 18: 2.5, 20: 2.5,
         22: 2.5, 24: 3., 27: 3., 30: 3.5, 33: 3.5, 36: 4., 39: 4., 42: 4.5, 45: 4.5, 48: 5., 52: 5., 56: 5.5, 60: 5.5, 64: 6.}
# flank angle; depth, width at the major diameter and at the depth of the groove in a shaft, over the pitch (ISO 68-1 and ISO 2904, basic profiles)
FORMS = {"M": (math.radians(60), 5 / 16 * math.sqrt(3), 7 / 8, 1 / 4), "Tr": (math.radians(30), .5, .5 + .5 * math.tan(math.radians(15)), .5 - .5 * math.tan(math.radians(15)))}


def parse(size):
    """Form, nominal diameter and pitch of a name such as ``"M10"``, ``"M10x1"`` or ``"Tr20x4"``."""
    q = re.fullmatch(r"(M|Tr)(\d+(?:\.\d+)?)(?:x(\d+(?:\.\d+)?))?", size)
    if not q:
        raise ValueError(f"thread {size!r}: write it as 'M10', 'M10x1.25' or 'Tr20x4'" + (", with left=True for a left-handed one" if size.endswith("LH") else ""))
    D = float(q[2])
    P = float(q[3]) if q[3] else PITCH.get(D) if q[1] == "M" else None
    if P is None:
        raise ValueError(f"thread {size!r}: " + ("a trapezoidal thread has no usual pitch; write it, as in 'Tr20x4'" if q[1] == "Tr" else
                         f"the coarse pitch is known for {', '.join(f'M{x:g}' for x in PITCH)}; write the pitch, as in 'M10x1.25'"))
    if not 0 < P * 2 * FORMS[q[1]][1] < D:
        raise ValueError(f"thread {size!r}: the pitch {P:g} is too large for the diameter {D:g}")
    return q[1], D, P


def _cylinders(m, s, faces, what="thread"):
    """The whole cylinders among the selected faces."""
    pick = set(m._faces(s, faces))
    if isinstance(faces, str):                                          # a cylinder that was tagged as a body has the tag on its ends too
        cut = {"keyway", "groove", "thread"} - {faces}                  # and the walls of what was cut into it have the names of the sides of their tools
        pick = {f.index for f in s.faces if f.index in pick and f.type == "cylinder" and not cut & set(f.tags)} or pick
    out = [r for r in rounds(s) if pick & {f.index for f in r.faces}]
    odd = pick - {f.index for r in out if r.kind == "cylinder" for f in r.faces}
    if odd:
        f = next(f for f in s.faces if f.index in odd)
        raise ValueError(f"{what}(): a cylinder is needed, and face {f.index} is a {f.type}")
    for r in out:
        if r.turn < FULL / 2:
            raise ValueError(f"{what}(): the cylinder of the radius {r.radii[0]:.6g} at {_near(r.origin)} goes only {math.degrees(r.turn):.0f} degrees round its axis")
    return out


def _near(x):
    return "(" + ", ".join(f"{v:.6g}" for v in x) + ")"


def _free(m, s, r, end, out, radii, reach):
    """No material beyond an end of the cylinder where the tool of a thread would go."""
    x, y = (np.array([_val(c) for c in v]) for v in r._data[2:4])
    for h in np.linspace(.1, 1, 6) * reach:
        for a in np.arange(60) * math.pi / 30 + .01:                     # corners of a square end are narrow there
            for q in radii:
                if m._m.classify(s._b, tuple(r.origin + (end + out * h) * r.axis + q * (x * math.cos(a) + y * math.sin(a)))) > 0:
                    return False
    return True


def _clear(s, room, what):
    """Refuse a tool that would also cut what stands beside the cylinder; `room` is where it passes through the air."""
    hit = s & room
    if hit.solids and hit.volume > 1e-9 * room.volume:
        raise ValueError(f"{what} at {_near(hit.faces[0].point)}; cut the solids one by one, or make room for the tool")


def thread(m, s, faces, size, pitch, length, start, profile, left, runout, chamfer, real):
    """The body with the thread; see :meth:`structcad.Shape.thread` for the arguments."""
    form = "M"
    if size is not None:
        form, D, pitch = parse(size)
    P = pitch
    if profile is None:
        angle, depth, _, root = FORMS[form]
        depth, root = depth * P, root * P
    else:
        depth, angle, root = profile
    tools, marks, bevels, info = [], [], [], []
    for r in _cylinders(m, s, faces):
        side = -1 if r.hollow else 1                                    # where the air is
        R, axis = r.radius, r._data[1]
        what = f"the {'hole' if r.hollow else 'shaft'} of the diameter {2 * _val(R):.6g} at {_near(r.origin)}"
        if size is not None:
            if r.hollow:
                lo, hi, fits = D - 2 * depth, D - .8 * depth, f"{D - 2 * depth:.6g}, the minor diameter, to {D - .8 * depth:.6g}"
            else:
                lo, hi, fits = D - .4 * depth, D, f"{D:g}"
            if not lo * (1 - 1e-4) <= 2 * _val(R) <= hi * (1 + 1e-9):
                raise ValueError(f"thread(): {size} does not fit {what}: it needs {fits}. For a shape that is not in mm give the pitch")
            bottom = D / 2 if r.hollow else D / 2 - depth
        else:
            bottom = R - side * depth
        if r.hollow and profile is None:                                # the ridge of the shaft and the groove of the nut are the same
            root = P - FORMS[form][2] * P
        ext = .05 * P
        top = R + side * ext
        slope = tan(angle / 2)
        wb, wt = root / 2, root / 2 + side * (top - bottom) * slope
        if 2 * _val(wt) >= _val(P) or not _val(wb) > 0 or not side * _val(R - bottom) > 0:
            raise ValueError(f"thread(): the groove is {2 * _val(wt):.6g} wide at {what}, and the pitch is only {_val(P):.6g}: take a smaller depth, angle or root")
        if min(_val(bottom), _val(top)) <= 0:
            raise ValueError(f"thread(): the groove of the depth {side * _val(R - bottom):.6g} reaches the axis of {what}")
        ends, L = [r._height(h) for h in r.ends], r.ends[1] - r.ends[0]
        radii = [_val(R - f * (R - bottom)) for f in (.2, .6, .95)]
        free = [_free(m, s, r, r.ends[k], 2 * k - 1, radii, 1.1 * _val(P)) for k in (0, 1)]
        if start is not None:
            h = float((np.array([_val(c) for c in start]) - r.origin) @ r.axis)
            k = int(abs(h - r.ends[1]) < abs(h - r.ends[0]))
        elif all(free) and length is not None:
            raise ValueError(f"thread(): both ends of {what} are open: say with start=(x, y, z), a point near one of them, where the thread begins")
        else:
            k = int(free[1] and not free[0])
        if real and not free[k]:
            raise ValueError(f"thread(): there is material beyond the end of {what} where the thread should begin, so that no tool can start there" + ("" if start is None else "; choose the other end with start"))
        d = 1 - 2 * k                                                   # the thread runs along d * axis from the end k
        z0, whole = ends[k], d * (ends[1 - k] - ends[k])
        out = P if runout is None else runout
        if length is None:
            full = whole if free[1 - k] or not real else whole - out
        else:
            full = length
            if _val(full) > L * (1 + 1e-9):
                raise ValueError(f"thread(): the length {_val(full):.6g} is more than the {L:.6g} of {what}")
        through = _val(full) >= L * (1 - 1e-9)
        if real and not free[1 - k] and _val(full + out) > L * (1 + 1e-9):
            raise ValueError(f"thread(): the length {_val(full):.6g} and the run-out {_val(out):.6g} do not fit on the {L:.6g} of {what}, which ends at a shoulder or a bottom")
        if real and not _val(full) > 0:
            raise ValueError(f"thread(): no room for a full turn on the {L:.6g} of {what} beside the run-out {_val(out):.6g}")
        n = tuple(d * c for c in axis)
        at = lambda h: tuple(o + (z0 + d * h) * a for o, a in zip(r._data[0], axis))
        if chamfer is not None:
            bevels += [_rim(s, r, r.ends[q]) for q in (0, 1) if free[q] and (q == k or through)]
        name = size if size is not None else f"M{2 * _val(bottom if r.hollow else R):.6g}x{_val(P):.6g}" if profile is None else f"{2 * _val(R):.6g}x{_val(P):.6g}"
        marks.append((r, at(0), n, None if through else at(full), name + ("-LH" if left else "")))
        info.append(dict(name=marks[-1][-1], major=2 * (bottom if r.hollow else R), minor=2 * (R if r.hollow else bottom), pitch=P, length=full, turns=full / P))
        if not real:
            continue
        x = r._data[2]
        y = tuple(a * b - c * e for a, b, c, e in ((n[1], x[2], n[2], x[1]), (n[2], x[0], n[0], x[2]), (n[0], x[1], n[1], x[0])))
        reach = .55 * P                                                  # the tooth is narrower than the pitch, so it is out of the material there
        begin = -reach
        end = full + reach if through and free[1 - k] else full

        def groove(h, height, turn, last):                              # one tooth moved along a helix; the section stays in the plane of the axis
            a = 2 * math.pi * turn * (-1 if left else 1)
            e = tuple(cos(a) * p + sin(a) * q for p, q in zip(x, y))
            c = at(h)
            corner = lambda q, w: tuple(o + q * p + w * z for o, p, z in zip(c, e, n))
            path = m.helix(R, pitch=P, height=height, end_radius=last, origin=c, axis=n, xdir=e, left=left)
            s = m.polygon([corner(bottom, -wb), corner(bottom, wb), corner(top, wt), corner(top, -wt)])
            return Shape(m, m._m.sweep(s._b, path._b, dict(frame="upright", up=n)))     # the groove is narrower than the pitch: no search for turns that cross
        tools.append(groove(begin, end - begin, 0.0, None))
        if not (through and free[1 - k]) and _val(out) > 0:
            tools.append(groove(end, out, (end - begin) / P, 2 * R - bottom + side * ext))
        rows = [(bottom, -2 * reach), (top, -2 * reach)]
        if through and free[1 - k]:
            rows += [(top, whole + 2 * reach), (bottom, whole + 2 * reach), (bottom, whole), (R, whole)]
        else:                                                           # the last tooth is as wide as ever: it ends at the plane of the shoulder or the bottom
            last, rise = full + out + wt, top + side * (side * (R - bottom) + ext)
            if not free[1 - k] and _val(last) > L * (1 - 1e-9):
                last = whole
                wall = m.cylinder(4 * R, 2 * P, origin=at(whole), axis=n)
                tools[-2 if _val(out) > 0 else -1:] = [q - wall for q in tools[-2 if _val(out) > 0 else -1:]]
            rows += [(top, full - wt), (rise, full - wt), (rise, last)] if _val(out) > 0 and _val(full) > _val(wt) else [(rise if _val(out) > 0 else top, last)]
            rows += [(R, last)]
        ring = m.polygon([tuple(p + q * u for p, u in zip(at(h), x)) for q, h in rows + [(R, 0.0), (bottom, 0.0)]])
        _clear(s, ring.revolve(axis=axis, origin=r._data[0]), f"thread(): the tool would cut what stands beside {what},")
    if chamfer is not None and bevels:
        s = m._new("_chamfer", s, [e for q in bevels for e in q], chamfer, None, None, None)
    if real:
        tools = [t.tag("thread") for t in tools]
        return s.cut(*tools)._b, dict(threads=info)
    rings = [m.circle(r.radius, p, r._data[1]) for r, _, _, p, _ in marks if p is not None]
    if rings:
        s = s.fragment(*rings)
    for r, p, n, q, name in marks:                                      # the parts of the cylinder between the start and the end of the thread
        o, z = np.array([_val(c) for c in p]), np.array([_val(c) for c in n])
        far = r.ends[1] - r.ends[0] if q is None else (np.array([_val(c) for c in q]) - o) @ z

        def mine(f):
            w = np.array(f.point) - o
            h, w = w @ z, w - (w @ z) * z
            return f.type == "cylinder" and 0 < h < far and abs(np.linalg.norm(w) - r.radii[0]) < 1e-7 * r.radii[0] and abs(np.array(f.normal) @ z) < 1e-7 and (w @ np.array(f.normal) < 0) == r.hollow
        s = s.tag("thread", mine).tag("thread=" + name, mine)
    return s._b, dict(threads=info)


def _rim(s, r, h):
    """Edges of the cylinder at one of its ends."""
    q = [e for e in {e.index: e for f in r.faces for e in f.edges}.values() if e.type != "line" and abs((np.array(e.midpoint) - r.origin) @ r.axis - h) < 1e-7 * r.radii[0]]
    if not q:
        raise ValueError(f"thread(): the end of the cylinder at {_near(r.origin + h * r.axis)} is not round, so it gets no chamfer")
    return q
