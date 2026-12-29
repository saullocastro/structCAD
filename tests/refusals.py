"""Valid calls of the public functions and wrong values for each of their arguments; used by test_refusals.py."""
import math
import structcad as sc

NAN, INF = float("nan"), float("inf")


class Setting:
    """A model with some shapes, and the same in another model."""

    def __init__(self):
        self.m = m = sc.Model(a=1.0, r=0.2)
        self.box = m.box(1, 1, 1)
        self.rod = m.cylinder(0.5, 2)
        self.far = m.box(1, 1, 1, origin=(3, 0, 0))
        self.plate = m.box(4, 4, 1)
        self.sheet = m.rect(1, 1)
        self.wall = m.rect(1, 1, origin=(2, 0, 0), normal=(0, 1, 0))
        self.wire = m.line((0, 0, 0), (0, 0, 2))
        self.arc = m.arc(1, 0, 1, (0, 0, 0))
        self.curve = m.spline([(0, 0, 0), (1, 1, 0), (2, 0, 0), (3, 1, 0)])
        self.ring = m.circle(1)
        self.pin = m.cylinder(4.35, 20)
        self.step = m.cylinder(2, 10) + m.cylinder(5, 3, origin=(0, 0, -3))
        self.tee = m.collect(m.box(1, 1, 0.2), m.box(1, 0.2, 1, origin=(0, 0.4, 0.2)))
        self.ends = m.collect(m.box(1, 1, 0.5), m.box(1, 1, 0.5, origin=(1, 0, 0)))
        self.end = lambda e: e.midpoint == (1, 0.5, 0.5)
        self.empty = m.box(1, 1, 1) & m.box(1, 1, 1, origin=(5, 0, 0))
        self.sections = [m.rect(1, 1), m.rect(1, 1, origin=(0, 0, 1))]


P4 = [(0, 0, 0), (1, 1, 0), (2, 0, 0), (3, 1, 0)]
GRID = [[(i, j, 0.1 * i * j) for j in range(4)] for i in range(4)]
CUBE = [(x, y, z) for z in (0, 1) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))]
SIDES = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]

# Kinds of arguments: size (positive), number (any finite one), zero-less (finite, not zero), point, direction, and (kind, n): a list of at least n of them.
MODEL = {
    "param": (lambda s: dict(name="q", value=1.0), dict(name="name", value="number")),
    "at": (lambda s: dict(a=2.0), dict(a="number")),
    "gradient": (lambda s: dict(x=s.m["a"]), dict(x="number")),
    "sensitivity": (lambda s: dict(x=s.m["a"], name="a"), dict(x="number", name="name")),
    "point": (lambda s: dict(p=(0, 0, 0)), dict(p="point")),
    "line": (lambda s: dict(a=(0, 0, 0), b=(1, 0, 0)), dict(a="point", b="point")),
    "polyline": (lambda s: dict(points=P4), dict(points=("point", 2))),
    "circle": (lambda s: dict(center=(0, 0, 0), radius=1, normal=(0, 0, 1), xdir=(1, 0, 0)), dict(center="point", radius="size", normal="direction", xdir="direction")),
    "ellipse": (lambda s: dict(center=(0, 0, 0), a=1, b=2, normal=(0, 0, 1), xdir=(1, 0, 0)), dict(center="point", a="size", b="size", normal="direction", xdir="direction")),
    "ellipse_arc": (lambda s: dict(center=(0, 0, 0), a=1, b=2, start=0.1, end=1, normal=(0, 0, 1), xdir=(1, 0, 0)), dict(center="point", a="size", b="size", start="number", end="number", normal="direction", xdir="direction")),
    "arc": (lambda s: dict(center=(0, 0, 0), radius=1, start=0.1, end=1, normal=(0, 0, 1), xdir=(1, 0, 0)), dict(center="point", radius="size", start="number", end="number", normal="direction", xdir="direction")),
    "arc3": (lambda s: dict(a=(0, 0, 0), b=(1, 1, 0), c=(2, 0, 0)), dict(a="point", b="point", c="point")),
    "spline": (lambda s: dict(points=P4, tangents=((1, 1, 0), None)), dict(points=("point", 2), tangents="tangents")),
    "bspline": (lambda s: dict(control=P4, degree=3, knots=[0, 0, 0, 0, 1, 1, 1, 1], weights=[1, 2, 2, 1]), dict(control=("point", 4), degree="count", knots=("number", 0), weights=("size", 0))),
    "parabola": (lambda s: dict(vertex=(0, 0, 0), focal=1, start=-1, end=1, axis=(1, 0, 0), normal=(0, 0, 1)), dict(vertex="point", focal="size", start="number", end="number", axis="direction", normal="direction")),
    "hyperbola": (lambda s: dict(center=(0, 0, 0), a=1, b=1, start=-1, end=1, axis=(1, 0, 0), normal=(0, 0, 1)), dict(center="point", a="size", b="size", start="number", end="number", axis="direction", normal="direction")),
    "helix": (lambda s: dict(radius=1, pitch=1, turns=2, origin=(0, 0, 0), axis=(0, 0, 1), xdir=(1, 0, 0)), dict(radius="size", pitch="number", turns="size", origin="point", axis="direction", xdir="direction")),
    "approximate": (lambda s: dict(points=P4 + [(4, 0, 0), (5, 1, 0)], tol=0.5), dict(points=("point", 2), tol="size")),
    "surface_through": (lambda s: dict(points=GRID, degree=3), dict(points="grid", degree="count")),
    "approximate_surface": (lambda s: dict(points=GRID, tol=0.5, degree=3), dict(points="grid", tol="size", degree="count")),
    "wire": (lambda s: (s.m.line((0, 0, 0), (1, 0, 0)), s.m.line((1, 0, 0), (1, 1, 0))), {0: "shape", 1: "shape"}),
    "face": (lambda s: (s.ring, s.m.circle(0.2)), {0: "shape", 1: "shape"}),
    "polygon": (lambda s: dict(points=P4[:3]), dict(points=("point", 3))),
    "rect": (lambda s: dict(a=1, b=2, origin=(0, 0, 0), normal=(0, 0, 1), xdir=(1, 0, 0)), dict(a="size", b="size", origin="point", normal="direction", xdir="direction")),
    "disk": (lambda s: dict(center=(0, 0, 0), radius=1, normal=(0, 0, 1), xdir=(1, 0, 0)), dict(center="point", radius="size", normal="direction", xdir="direction")),
    "involute_spline": (lambda s: dict(center=(0, 0, 0), normal=(0, 0, 1), xdir=(1, 0, 0), teeth=14, module=2, diameter=30), dict(center="point", normal="direction", xdir="direction", teeth="count", module="size", diameter="size")),
    "nurbs_face": (lambda s: dict(control=GRID, degree=3, weights=[[1] * 4] * 4), dict(control="grid", degree="count")),
    "coons": (lambda s: tuple(s.m.line(*q) for q in (((0, 0, 0), (1, 0, 0)), ((1, 0, 0), (1, 1, 0)), ((1, 1, 0), (0, 1, 0)), ((0, 1, 0), (0, 0, 0)))), {0: "shape"}),
    "gordon": (lambda s: dict(us=[s.m.line((0, j, 0), (1, j, 0)) for j in (0, 1)], vs=[s.m.line((j, 0, 0), (j, 1, 0)) for j in (0, 1)]), dict(us=("shape", 2), vs=("shape", 2))),
    "fill": (lambda s: dict(boundary=s.ring, points=[(0, 0, 0.1)]), dict(boundary="shape", points=("point", 0))),
    "box": (lambda s: dict(a=1, b=1, c=1, origin=(0, 0, 0)), dict(a="size", b="size", c="size", origin="point")),
    "slot": (lambda s: dict(length=3, width=1, center=(0, 0, 0), normal=(0, 0, 1), xdir=(1, 0, 0)), dict(length="size", width="size", center="point", normal="direction", xdir="direction")),
    "polyhedron": (lambda s: dict(points=CUBE, faces=SIDES), dict(points=("point", 4), faces="lists")),
    "wedge": (lambda s: dict(a=1, b=1, c=1, top=0.5, origin=(0, 0, 0)), dict(a="size", b="size", c="size", top="number+", origin="point")),
    "cylinder": (lambda s: dict(radius=1, height=1, origin=(0, 0, 0), axis=(0, 0, 1), xdir=(1, 0, 0)), dict(radius="size", height="nonzero", origin="point", axis="direction", xdir="direction")),
    "cone": (lambda s: dict(r1=1, r2=0.5, height=1, origin=(0, 0, 0), axis=(0, 0, 1), xdir=(1, 0, 0)), dict(r1="number+", r2="number+", height="nonzero", origin="point", axis="direction", xdir="direction")),
    "sphere": (lambda s: dict(radius=1, center=(0, 0, 0)), dict(radius="size", center="point")),
    "torus": (lambda s: dict(R=2, r=1, center=(0, 0, 0), axis=(0, 0, 1), xdir=(1, 0, 0)), dict(R="size", r="size", center="point", axis="direction", xdir="direction")),
    "extrude": (lambda s: dict(shape=s.sheet, vector=(0, 0, 1)), dict(shape="shape", vector="direction")),
    "revolve": (lambda s: dict(shape=s.wall, angle=1, axis=(0, 0, 1), origin=(0, 0, 0)), dict(shape="shape", angle="nonzero", axis="direction", origin="point")),
    "loft": (lambda s: dict(sections=s.sections, tangents=((0, 0, 1), None)), dict(sections=("shape", 2), tangents="tangents")),
    "sweep": (lambda s: dict(section=s.m.disk(0.2), path=s.wire, twist=0.1, scale=1.1), dict(section="section", path="shape", twist="number", scale="size")),
    "fuse": (lambda s: (s.box, s.far), {0: "shape", 1: "shape"}),
    "fragment": (lambda s: (s.box, s.far), {0: "shape", 1: "shape"}),
    "cells": (lambda s: dict(shapes=[s.box, s.far]), dict(shapes=("shape", 1))),
    "collect": (lambda s: (s.box, s.far), {0: "shape", 1: "shape"}),
    "clearance": (lambda s: dict(parts=[s.box, s.far], minimum=0.1), dict(parts=("shape", 2), minimum="number+")),
}
XZ = ((0.5, 0.5, 0.5), (0, 0, 1))
SHAPE = {                                                    # method: (shape, arguments, kinds)
    "fuse": ("box", lambda s: (s.far,), {0: "shape"}),
    "cut": ("box", lambda s: (s.far,), {0: "shape"}),
    "common": ("box", lambda s: (s.box,), {0: "shape"}),
    "fragment": ("box", lambda s: (s.far,), {0: "shape"}),
    "offset_wire": ("ring", lambda s: dict(distance=0.1), dict(distance="nonzero")),
    "fillet_corners": ("bend", lambda s: dict(radius=0.1), dict(radius="size")),
    "chamfer_corners": ("bend", lambda s: dict(length=0.1), dict(length="size")),
    "between": ("curve", lambda s: dict(start=0.1, end=1.0), dict(start="number", end="number")),
    "flip": ("sheet", lambda s: dict(faces=lambda f: True), dict(faces="select")),
    "trim": ("wire", lambda s: dict(start=0.1, end=0.1), dict(start="number+", end="number+")),
    "extend": ("wire", lambda s: dict(start=0.1, end=0.1), dict(start="number+", end="number+")),
    "fillet": ("box", lambda s: dict(radius=0.1), dict(radius="size")),
    "chamfer": ("box", lambda s: dict(length=0.1), dict(length="size")),
    "draft": ("box", lambda s: dict(angle=0.1, faces="xmin", neutral_plane=((0, 0, 0), (0, 0, 1)), direction=(0, 0, 1)), dict(angle="number", faces="select", neutral_plane="plane", direction="direction")),
    "section": ("box", lambda s: dict(plane=XZ), dict(plane="plane")),
    "project": ("box", lambda s: dict(direction=(0, 0, 1), up=(0, 1, 0), origin=(0, 0, 0)), dict(direction="direction", up="direction", origin="point")),
    "offset": ("box", lambda s: dict(distance=0.1), dict(distance="number")),
    "shell": ("box", lambda s: dict(thickness=0.1, open="zmax"), dict(thickness="size", open="select")),
    "thicken": ("sheet", lambda s: dict(thickness=0.1), dict(thickness="size")),
    "translate": ("box", lambda s: dict(x=1, y=1, z=1), dict(x="number", y="number", z="number")),
    "stations": ("curve", lambda s: dict(n=3, up=(0, 0, 1)), dict(n="count", up="direction")),
    "repeat": ("box", lambda s: dict(n=3, step=(2, 0, 0)), dict(n="count", step="direction")),
    "orient": ("sheet", lambda s: dict(direction=(0, 0, 1)), dict(direction="direction")),
    "rotate": ("box", lambda s: dict(angle=1, axis=(0, 0, 1), origin=(0, 0, 0)), dict(angle="number", axis="direction", origin="point")),
    "mirror": ("box", lambda s: dict(normal=(0, 0, 1), origin=(0, 0, 0)), dict(normal="direction", origin="point")),
    "scale": ("box", lambda s: dict(factor=2, origin=(0, 0, 0)), dict(factor="size", origin="point")),
    "extrude": ("sheet", lambda s: dict(vector=1), dict(vector="nonzero")),
    "revolve": ("wall", lambda s: dict(angle=1), dict(angle="nonzero")),
    "until": ("prism", lambda s: dict(other=s.far.translate(-3, 0, 3)), dict(other="shape")),
    "extrude_to": ("sheet", lambda s: dict(face="zmin", direction=(0, 0, 1), of=s.far.translate(-3, 0, 3)), dict(face="select", direction="direction", of="shape")),
    "hole": ("plate", lambda s: dict(radius=0.2, origin=(2, 2, 1), axis=(0, 0, -1), depth=0.5, tip=2, tag="drilled"), dict(radius="size", origin="point", axis="direction", depth="size", tip="size")),
    "rib": ("angle", lambda s: dict(profile=s.m.line((0.2, 0.5, 1), (1, 0.5, 0.2)), thickness=0.1, direction=(-1, 0, -1)), dict(profile="shape", thickness="size", direction="direction")),
    "groove": ("box", lambda s: dict(profile=s.m.line((-1, 0.5, 1), (2, 0.5, 1)), width=0.1, depth=(0, 0, -0.2)), dict(profile="shape", width="size", depth="direction")),
    "thread": ("rod", lambda s: dict(faces="side", pitch=0.2, length=1, start=(0, 0, 0), runout=0.1, chamfer=0.05), dict(faces="select", pitch="size", length="size", start="point", runout="number+", chamfer="size")),
    "flange": ("sheet", lambda s: dict(edges=None, length=0.5, radius=0.1, angle=1, gap=0.05, thickness=0.02), dict(length="size", radius="size", angle="nonzero", gap="size", thickness="size")),
    "joggle": ("sheet", lambda s: dict(depth=(0, 0, 0.1), length=0.3, radius=0.1, origin=(0.3, 0, 0), axis=(1, 0, 0)), dict(depth="direction", length="size", radius="size", origin="point", axis="direction")),
    "unfold": ("sheet", lambda s: dict(neutral=0.4, thickness=0.1), dict(neutral="number+", thickness="size")),
    "keyway": ("rod", lambda s: dict(face="side", length=0.8, at=(0, 0, 1), width=0.2, depth=0.1, direction=(1, 0, 0)), dict(face="select", length="size", at="point", width="size", depth="size", direction="direction")),
    "oring_groove": ("pin", lambda s: dict(face="side", ring="AS568-010", at=(0, 0, 10), clearance=0.1), dict(face="select", ring="name", at="point", clearance="size")),
    "undercut": ("step", lambda s: dict(edge=lambda e: e.concave, form="E", size="0.2x0.1"), dict(edge="select", form="name")),
    "center_hole": ("pin", lambda s: dict(size="A1", origin=(0, 0, 20), axis=(0, 0, -1)), dict(size="name", origin="point", axis="direction")),
    "fillet_weld": ("tee", lambda s: dict(edges=None, throat=0.05, length=0.2, pitch=0.4, at=(0.5, 0.4, 0.2)), dict(throat="size", length="size", pitch="size", at="point")),
    "butt_weld": ("ends", lambda s: dict(edges=s.end, kind="HV", angle=0.8, gap=0.1, root=0.05, towards=(1, 0, 0)), dict(edges="select", angle="size", gap="number+", root="number+", towards="direction")),
    "weld_line": ("angle", lambda s: dict(edges=lambda e: e.type == "line", leg=0.1, length=0.2, pitch=0.4), dict(edges="select", leg="size", length="size", pitch="size")),
    "ring_groove": ("rod", lambda s: dict(face="side", at=(0, 0, 1), width=0.2, depth=0.1), dict(face="select", at="point", width="size", depth="size")),
    "bolt_circle": ("plate", lambda s: dict(count=2, radius=0.5, size=0.2, center=(2, 2, 1), axis=(0, 0, -1), start=0.1), dict(count="count", radius="size", size="size", center="point", axis="direction", start="number")),
    "tag": ("box", lambda s: dict(name="t"), dict(name="name")),
    "tag_edges": ("box", lambda s: dict(name="t", edges="zmax"), dict(name="name", edges="select")),
    "measure": ("box", lambda s: dict(dim=2), dict(dim="count")),
    "contains": ("box", lambda s: dict(point=(0, 0, 0)), dict(point="point")),
    "distance": ("box", lambda s: dict(other=s.far), dict(other="shape")),
    "distances": ("box", lambda s: dict(points=[(3, 3, 3)]), dict(points=("point", 0))),
    "interferes": ("box", lambda s: dict(other=s.far), dict(other="shape")),
    "thickness": ("box", lambda s: dict(points=[(0.5, 0.5, 0)]), dict(points=("point", 0))),
    "check": ("box", lambda s: dict(tol=1e-6), dict(tol="size")),
    "heal": ("box", lambda s: dict(tol=1e-6, small=1e-6), dict(tol="size", small="number+")),
    "defeature": ("box", lambda s: dict(size=1e-3), dict(size="size")),
    "dimension": ("box", lambda s: dict(value=2, faces="xmax", to="xmin"), dict(value="size", faces="select", to="select")),
    "deformed": ("sheet", lambda s: dict(field=lambda X: 0 * X, scale=1), dict(field="function", scale="number")),
    "control_points": ("box", lambda s: dict(counts=(2, 2, 2)), dict(counts="counts")),
    "mesh": ("box", lambda s: dict(size=0.5, angle=0.35, growth=1.3, min_size=0.1, inner=1.2), dict(size="size", angle="number+", growth="size", min_size="number+", inner="size")),
    "tessellate": ("box", lambda s: dict(deflection=0.1, angle=0.3), dict(deflection="size", angle="size")),
    "rebuild": ("box", lambda s: dict(a=2.0), dict(a="number")),
    "faces_with": ("box", lambda s: dict(tag="xmin"), dict(tag="name")),
    "edges_with": ("box", lambda s: dict(tag="xmin"), dict(tag="name")),
    "sheet": ("box", lambda s: dict(faces="xmin"), dict(faces="select")),
}
MADE = {"bend": lambda s: s.m.polyline(P4), "prism": lambda s: s.sheet.extrude(5), "angle": lambda s: s.m.box(1, 1, 0.2) + s.m.box(0.2, 1, 1)}


def wrong(kind, s, k):
    """Names and wrong values for an argument of a kind; s: this setting, k: that of another model."""
    n = {"nan": NAN, "inf": INF, "a string": "x", "a list of None": [None], "another model": k.m["a"]}
    if kind in ("size", "number", "number+", "nonzero"):
        n |= {"zero": 0} if kind in ("size", "nonzero") else {}
        n |= {"negative": -1.0} if kind in ("size", "number+") else {}
        return n
    if kind in ("point", "direction"):
        r = {"a number for a point": 1.0} if kind == "point" else {}
        r |= {"two coordinates": (1, 0), "four coordinates": (1, 0, 0, 0), "nothing": (), "a string": "abc", "nan": (NAN, 0, 1), "inf": (0, INF, 1), "None inside": (None, 0, 1),
              "text inside": ("x", 0, 1), "another model": (k.m["a"], 0, 1)}
        return r | ({"zero": (0, 0, 0), "zero for now": (0, 0, s.m["a"] - 1)} if kind == "direction" else {})
    if kind == "count":
        return {"zero": 0 if False else -1, "a fraction": 2.5, "a string": "x", "nan": NAN}
    if kind == "counts":
        return {"one": (1, 1, 1), "negative": (-2, 2, 2), "two": (2, 2), "a string": "abc"}
    if kind == "shape":
        return {"a number": 1.0, "a string": "x", "None": None, "another model": k.box if s is not k else None, "empty": s.empty, "a face": s.box.faces[0]}
    if kind == "section":                                               # a number is the radius of a bar
        return {k: v for k, v in wrong("shape", s, k).items() if k != "a number"} | {"no radius": 0.0, "an inner radius that is too large": (0.1, 0.2)}
    if kind == "name":
        return {"a number": 5, "None": None}
    if kind == "select":
        return {"no such tag": "nothing", "a number": 5, "empty": [], "a rule that finds nothing": lambda f: False, "numbers": [1, 2], "another model": [k.box.faces[0]]}
    if kind == "plane":
        return {"a point": (0, 0, 1), "zero normal": ((0, 0, 0), (0, 0, 0)), "nan": ((NAN, 0, 0), (0, 0, 1)), "a string": "xy", "a number": 1, "empty": (), "another model": ((k.m["a"], 0, 0), (0, 0, 1))}
    if kind == "tangents":
        return {"three": ((1, 0, 0),) * 3, "nan": ((NAN, 0, 0), None), "a number": 5, "a string": "ab", "short": ((1, 0), None)}
    if kind == "function":
        return {"a number": 5, "None": None}
    if kind == "grid":
        return {"empty": [], "empty rows": [[], []], "one row": GRID[:1], "torn": GRID[:3] + [GRID[0][:2]], "nan": [[(NAN, 0, 0)] * 4] * 4, "numbers": [[1, 2], [3, 4]], "a number": 3, "all the same": [[(0, 0, 0)] * 4] * 4}
    if kind == "lists":
        return {"empty": [], "empty lists": [[]] * 6, "no such point": [[0, 1, 99]] * 6, "one": SIDES[:1], "a string": "abc", "a number": 5, "fractions": [[0.5, 1, 2]] * 6}
    item, least = kind
    r = {"a number": 5, "None": None, "a string": "ab"}
    r |= {"empty": []} if least else {}
    good = {"point": (0, 0, 0), "number": 1.0, "size": 1.0, "shape": s.box}[item]
    r |= {"too few": [good] * (least - 1)} if least > 1 else {}
    return r | {f"{n} in the list": [good] * max(least - 1, 1) + [v] for n, v in wrong(item, s, k).items() if not (item == "number" and n == "another model")}


def calls():
    """All wrong calls: (class, function, argument, name of the value)."""
    s, k = Setting(), Setting()
    for cls, table in (("Model", MODEL), ("Shape", SHAPE)):
        for f, q in table.items():
            for arg, kind in q[-1].items():
                for n in wrong(kind, s, k):
                    yield cls, f, arg, n


def call(s, k, cls, f, arg=None, name=None):
    """The valid call, or the same with one wrong argument."""
    q = (MODEL if cls == "Model" else SHAPE)[f]
    kw = q[-2](s)
    if arg is not None:
        v = wrong(q[-1][arg], s, k)[name]
        kw = {**kw, arg: v} if isinstance(kw, dict) else tuple(v if i == arg else x for i, x in enumerate(kw))
    on = s.m if cls == "Model" else MADE[q[0]](s) if q[0] in MADE else getattr(s, q[0])
    return getattr(on, f)(**kw) if isinstance(kw, dict) else getattr(on, f)(*kw)


def raw(e):
    """An error that comes from inside and does not name the argument."""
    t = str(e)
    return not isinstance(e, (ValueError, TypeError, KeyError)) or not t or any(q in t for q in (
        "unsupported operand", "object is not", "object cannot", "incompatible function", "not subscriptable", "'NoneType'", "unpack", "has no attribute", "bad operand", "could not convert", "must be real number",
        "zip()", "math domain", "not supported between", "object of type", "Unable to cast", "takes ", "an integer is required", "cannot be interpreted", "float() argument", "invalid literal", "inhomogeneous", "index out"))


if __name__ == "__main__":
    import collections
    s, k = Setting(), Setting()
    for c, t in (("Model", MODEL), ("Shape", SHAPE)):
        for f in t:
            try:
                call(s, k, c, f)
            except Exception as e:
                print("VALID CALL FAILS", c, f, repr(e)[:150])
    count = collections.Counter()
    for q in calls():
        try:
            r = call(s, k, *q)
            v = ""
            try:
                v = f" volume {r.volume:.4g} area {r.area:.4g} length {r.length:.4g}"
            except Exception as e:
                v = f" {type(r).__name__} {str(e)[:40]}"
            print("ACCEPTED", *q, v)
            count["accepted"] += 1
        except Exception as e:
            count["raw" if raw(e) else "ok"] += 1
            if raw(e):
                print("RAW     ", *q, "|", type(e).__name__, str(e)[:90].replace("\n", " "))
    print(count, math.nan)
