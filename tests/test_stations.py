"""Places at equal lengths along wires, copies of a shape at them, and the chosen side of sheets."""
import time
import warnings
from math import atan2, cos, hypot, pi, sin, sqrt
import numpy as np
import pytest
import structcad as sc

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
val = lambda t: np.array([float(q) for q in t])
points = lambda row: np.array([val(s.point) for s in row])
GX, GW = np.polynomial.legendre.leggauss(40)


def arc_length(a, b, t):
    """Length of the ellipse (a cos t, b sin t) from 0 to t, by the definition."""
    k = max(1, int(np.ceil(abs(t) / 0.4)))
    u = (np.arange(k)[:, None] + (GX + 1) / 2) * t / k
    return (np.hypot(a * np.sin(u), b * np.cos(u)) * GW).sum() * t / k / 2


def on_ellipse(a, b, lengths):
    """Points at lengths from (a, 0), by Newton's method on the integral."""
    r = []
    for l in lengths:
        t = 2 * pi * l / arc_length(a, b, 2 * pi)
        for _ in range(30):
            t -= (arc_length(a, b, t) - l) / hypot(a * sin(t), b * cos(t))
        r.append((a * cos(t), b * sin(t), 0))
    return np.array(r)


def built(m, row, what="point"):
    """The expressions as points of a shape: its mesh has them as nodes, with derivatives, and a rebuild makes them anew."""
    return m.collect([m.point(getattr(s, what)) for s in row])


def spots(shape):
    return np.array([v.point for v in shape.vertices])


def slopes(shape, h=2e-3):
    """Largest difference between the exact derivatives of the points and central differences of rebuilds, relative to the size over the parameter."""
    m, size, worst = shape.model, np.abs(spots(shape)).max(), 0
    M = shape.mesh(1.0)
    order = [int(np.argmin(np.abs(M.nodes - p).sum(1))) for p in spots(shape)]
    for n, x in m.values.items():
        k = abs(x) or 1.0
        D = [(spots(shape.rebuild(**{n: x + q * k})) - spots(shape.rebuild(**{n: x - q * k}))) / (2 * q * k) for q in (h, h / 2)]
        worst = max(worst, np.abs((4 * D[1] - D[0]) / 3 - M.sensitivity(n)[order]).max() * k / size)
    return worst


@pytest.mark.parametrize("scale", [1e-3, 1.0, 1e3])
def test_an_ellipse_divided_into_equal_lengths(scale):
    """Against the integral of the ellipse, and the derivatives against rebuilds and against differences of the integral."""
    a, b, n = 3 * scale, 1.7 * scale, 11
    m = sc.Model(a=a, b=b)
    row = m.ellipse(m["a"], m["b"]).stations(n)
    want = lambda a, b: on_ellipse(a, b, arc_length(a, b, 2 * pi) * np.arange(n) / n)
    assert np.abs(points(row) - want(a, b)).max() < 1e-12 * scale
    assert float(row.length) == pytest.approx(arc_length(a, b, 2 * pi), rel=1e-13)
    s = built(m, row)
    assert slopes(s) < 1e-9
    M = s.mesh(scale)
    for name, d in (("a", (1, 0)), ("b", (0, 1))):
        h = 1e-3 * scale
        D = [(want(a + d[0] * q, b + d[1] * q) - want(a - d[0] * q, b - d[1] * q)) / (2 * q) for q in (h, h / 2)]
        fd = (4 * D[1] - D[0]) / 3
        J = M.sensitivity(name)[[int(np.argmin(np.abs(M.nodes - p).sum(1))) for p in points(row)]]
        assert np.abs(J - fd).max() < 1e-9
    # far from the present values: rebuild finds the places anew, the expressions of a mesh follow by themselves
    far = want(1.3 * a, 0.8 * b)
    assert np.abs(spots(s.rebuild(a=1.3 * a, b=0.8 * b)) - far).max() < 1e-11 * scale
    moved = M.morph(a=1.3 * a, b=0.8 * b)
    assert max(np.abs(moved - p).sum(1).min() for p in far) < 1e-10 * scale


def test_normals_of_a_plane_wire():
    m = sc.Model(a=3.0, b=2.0)
    w = m.ellipse(m["a"], m["b"])
    for side, sign in (("outside", 1), (None, 1), ("inside", -1)):
        for s in w.stations(7, side=side):
            x, t, n = val(s.point), val(s.tangent), val(s.normal)
            g = np.array([x[0] / 9, x[1] / 4, 0])
            assert n == pytest.approx(sign * g / np.linalg.norm(g), abs=1e-11)
            assert abs(t @ n) < 1e-13 and val(s.binormal) == pytest.approx(np.cross(t, n), abs=1e-13)
    assert slopes(built(m, w.stations(5), "normal")) < 1e-8 and slopes(built(m, w.stations(5), "tangent")) < 1e-8 and slopes(built(m, w.stations(5), "binormal")) < 1e-8
    # reversed about the normal: outside stays outside
    r = m.ellipse(m["a"], m["b"], normal=(0, 0, -1), xdir=X)
    assert all(val(s.normal) @ val(s.point) > 0 for s in r.stations(7))
    line = m.line((0, 0, 0), (m["a"], 0, 0))
    assert val(line.stations(3)[1].normal) == pytest.approx(Y) and val(line.stations(3, side="right")[1].normal) == pytest.approx((0, -1, 0))
    assert val(line.stations(3, normal=Y)[1].normal) == pytest.approx((0, 0, -1)) and val(line.stations(3, normal=Y)[1].binormal) == pytest.approx(Y)
    assert val(line.stations(3, up=(5, 0, 2))[1].normal) == pytest.approx(Z)


def test_start_and_end():
    m = sc.Model(a=3.0, b=2.0, c=1.0)
    a, b = m["a"], m["b"]
    w = m.ellipse(a, b)
    quarter = arc_length(3, 2, pi / 2)
    row = w.stations(4, start=(a, 0, 0), end=(0, b, 0))
    assert [float(s.distance) for s in row] == pytest.approx([quarter * k / 3 for k in range(4)], abs=1e-12)
    assert slopes(built(m, row)) < 1e-9
    # a polar angle, on through the start of the wire
    at = lambda q: tuple(c * (1 / sc.sqrt((cos(q) / a) ** 2 + (sin(q) / b) ** 2)) for c in (cos(q), sin(q), 0))
    row = w.stations(6, start=at(-0.4), end=at(0.7))
    x = points(row)
    assert atan2(x[0][1], x[0][0]) == pytest.approx(-0.4) and atan2(x[-1][1], x[-1][0]) == pytest.approx(0.7)
    d = [float(s.distance) for s in row]
    assert np.ptp(np.diff(d)) < 1e-12 and slopes(built(m, row)) < 1e-8
    # lengths, fractions, a spacing
    row = w.stations([0, 0.5, 1.0], start=m["c"], end=2 + m["c"])
    assert [float(s.distance) for s in row] == pytest.approx([1, 2, 3]) and np.abs(points(row) - on_ellipse(3, 2, [1, 2, 3])).max() < 1e-12 and slopes(built(m, row)) < 1e-8
    assert [float(s.distance) for s in w.stations(spacing=m["c"], start=2, end=5)] == pytest.approx([2, 3, 4, 5])
    line = m.line((0, 0, 0), (10 * m["c"], 0, 0))
    row = line.stations(spacing=3.0)
    assert len(row) == 4 and len(line.stations(spacing=5.0)) == 3 and len(line.stations(spacing=11.0)) == 1
    s = built(m, row[1:])
    assert len(s.vertices) == 3 and len(s.rebuild(b=1.0).vertices) == 3
    assert points(line.stations(1))[0] == pytest.approx((5, 0, 0)) and len(w.stations(1)) == 1
    k = w.stations(5, start=m["c"])
    assert float(k[1].distance) == pytest.approx(1 + 4 * quarter / 5) and len(w.stations(spacing=quarter)) == 4
    assert len(w.stations(4, start=(a, 0, 0), end=(a, 0, 0))) == 4


@pytest.mark.parametrize("call, words", [
    (lambda m, w, l: w.stations(3, start=(3.5, 0, 0)), r"start, \(3\.5, 0, 0\), is not on the wire but 0\.5 away"),
    (lambda m, w, l: w.stations(3, start=(3.0, 0, 0)), "only for the present value of the parameter 'a'"),
    (lambda m, w, l: l.stations(3, end=9.0), "end = 9 is not on the wire, which is 8 long"),
    (lambda m, w, l: l.stations(3, start=5.0, end=4.0), "the end, at the length 4, must lie after the start, at 5"),
    (lambda m, w, l: l.stations([0.1, 1.2]), "item 1: a fraction .* not 1.2"),
    (lambda m, w, l: l.stations(3, side="outside"), "the wire is open: side must be 'left' or 'right', not 'outside'"),
    (lambda m, w, l: w.stations(3, side="left"), "the wire is closed: side must be 'inside'"),
    (lambda m, w, l: l.stations(3, up=Z, side="left"), "no meaning together with up"),
    (lambda m, w, l: m.box(1, 1, 1).stations(3), "a wire is needed, not a solid"),
    (lambda m, w, l: m.box(1, 1, 1).stations(3, edges=lambda e: abs(e.tangent[2]) > .5), "do not form one connected wire"),
    (lambda m, w, l: m.box(1, 1, 1).stations(3, edges="nothing"), "nothing"),
    (lambda m, w, l: m.box(1, 1, 1).stations(3, edges=[1]), "a tag or a rule"),
    (lambda m, w, l: m.line((0, 0, 0), (0, 0, 1)).stations(3)[1].normal, "straight wire does not define a plane"),
    (lambda m, w, l: m.line((0, 0, 0), (0, 0, 1)).stations(3, up=Z)[1].normal, "runs along the direction up at the station 1"),
    (lambda m, w, l: m.helix(1, 1, 1).stations(3)[1].normal, "not planar"),
    (lambda m, w, l: m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, m["a"] - 3)]).stations(3)[1].normal, "plane only for the present value of the parameter 'a'"),
    (lambda m, w, l: l.stations(3, face=m.rect(9, 9, origin=(0, 0, 2)))[1].normal, "station 1, .* not on the face but 2 away"),
    (lambda m, w, l: l.stations(spacing=1e-9), "more than a million"),
    (lambda m, w, l: l.stations(3)[5], "there are 3 stations"),
])
def test_refused(call, words):
    m = sc.Model(a=3.0)
    with pytest.raises((ValueError, IndexError, TypeError), match=words):
        call(m, m.ellipse(m["a"], 2), m.line((0, 0, 0), (8, 0, 0)))


def test_several_edges_and_corners():
    m = sc.Model(a=4.0, b=3.0)
    a, b = m["a"], m["b"]
    w = m.wire(m.line((a, b, 0), (a, 0, 0)), m.line((0, 0, 0), (a, 0, 0)))      # the edges run towards each other
    ends = [val(s.point) for s in w.stations(2)]
    row = w.stations(8)
    lengths = np.linspace(0, 7, 8)
    first = 4 if abs(ends[0][0]) < 1e-9 else 3
    with pytest.warns(sc.DegenerateTopologyWarning, match="only for the present value of the parameter"):
        points(row)
    want = np.array([(l, 0, 0) if l <= 4 else (4, l - 4, 0) for l in lengths] if first == 4 else [(4, 3 - l, 0) if l <= 3 else (7 - l, 0, 0) for l in lengths])
    assert np.abs(points(row) - want).max() < 1e-12
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        square = m.polygon([(0, 0, 0), (a, 0, 0), (a, a, 0), (0, a, 0)]).outline()
        for corner in ("after", "before", "mean"):
            for s in square.stations(4, corner=corner):
                assert s.turn == pytest.approx(pi / 2)
                n = val(s.normal)
                assert max(abs(n)) == pytest.approx(sqrt(0.5) if corner == "mean" else 1)
        assert slopes(built(m, square.stations(4))) < 1e-9 and slopes(built(m, square.stations(12, corner="mean"), "normal")) < 1e-9
        assert all(s.turn == 0 for s in m.circle(a).stations(6)) and all(s.turn == 0 for s in m.ellipse(a, b).stations(4))
    s = w.stations([first / 7])
    with pytest.warns(sc.DegenerateTopologyWarning, match="place 0 lies in the corner"):
        s[0].point
    joint = (a, 0, 0)
    u, v = (val(w.stations(3, start=joint, corner=c)[0].tangent) for c in ("after", "before"))      # there for all values: no warning
    assert abs(u @ v) < 1e-12
    back = m.wire(m.line((0, 0, 0), (2, 0, 0)), m.arc(1, -pi / 2, pi / 2, center=(2, 1, 0)))
    row = back.stations(9)
    assert all(q.turn == 0 for q in row) and np.ptp(np.diff([float(q.distance) for q in row])) < 1e-12


def test_places_carried_over_to_a_parallel_wire():
    """Equal lengths on a parallel curve between two places of the first one; the lengths of both differ by the distance times the turn (Steiner)."""
    m = sc.Model(a=3.0, b=2.0, d=0.1)
    w = m.ellipse(m["a"], m["b"])
    p, q = (tuple(x + m["d"] * n for x, n in zip(s.point, s.normal)) for s in w.stations([0.1, 0.4]))
    row = w.offset_wire(m["d"]).stations(5, start=p, end=q)
    turn = np.subtract.outer(*[[atan2(float(s.normal[1]), float(s.normal[0])) for s in w.stations([0.1, 0.4])]] * 2)[1, 0]
    assert float(row[-1].distance) - float(row[0].distance) == pytest.approx(0.3 * w.length + 0.1 * turn, abs=1e-9)
    assert slopes(built(m, row)) < 1e-7


def test_edges_of_intersections_and_splines():
    """A cylinder cut at a slope is an ellipse; a spline through points against a fine polygon."""
    m = sc.Model(r=1.0, q=0.6)
    body = m.cylinder(m["r"], 4) - m.box(9, 9, 9, origin=(-4.5, -4.5, 0)).rotate(m["q"], X).translate(0, 0, 2)
    rim = lambda e: e.type == "intersection"
    row = body.stations(9, edges=rim)
    long = 1 / cos(0.6)
    assert float(row.length) == pytest.approx(arc_length(1, long, 2 * pi), rel=1e-11)
    x = points(row)
    t0 = atan2(x[0][1], x[0][0])
    assert abs(sin(t0)) < 1e-9 and np.abs(np.hypot(x[:, 0], x[:, 1]) - 1).max() < 1e-12 and np.abs(x[:, 2] - 2 - np.tan(0.6) * x[:, 1]).max() < 1e-12
    e = on_ellipse(1, long, arc_length(1, long, 2 * pi) * np.arange(9) / 9)
    assert np.abs(np.abs(x[:, 0]) - np.abs(e[:, 0])).max() < 1e-10 and slopes(built(m, row)) < 1e-7
    side = body.stations(9, edges=rim, face=body.sheet(lambda f: f.type == "cylinder"))
    assert all(val(s.normal) == pytest.approx((*p[:2], 0), abs=1e-10) for s, p in zip(side, x))
    m = sc.Model(h=1.0)
    w = m.spline([(0, 0, 0), (1, m["h"], 0), (2, 0, 1), (4, 1, 0), (5, 0, 0)])
    row, e = w.stations(6), w.edges[0]
    P = np.array([e.point_at(f) for f in np.linspace(0, 1, 40001)])
    L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    want = np.array([[np.interp(l, L, P[:, k]) for k in range(3)] for l in np.linspace(0, L[-1], 6)])
    assert np.abs(points(row) - want).max() < 1e-7 and slopes(built(m, row)) < 1e-8


def test_normals_of_faces():
    m = sc.Model(r=2.0)
    ball = m.sphere(m["r"])
    ring = m.circle(m["r"] * cos(0.5), center=(0, 0, m["r"] * sin(0.5)))
    for f, sign in ((ball, 1), (ball.sheet(), 1), (ball.sheet().orient(towards=(0, 0, 0)), -1)):
        for s in ring.stations(5, face=f):
            assert val(s.normal) == pytest.approx(sign * val(s.point) / 2, abs=1e-12)
        assert val(ring.stations(5, face=f, side="below")[2].normal) == pytest.approx(-sign * val(ring.stations(5)[2].point) / 2, abs=1e-12)
    assert slopes(built(m, ring.stations(5, face=ball.sheet()), "normal")) < 1e-9
    bend = m.nurbs_face([[(i, j, 0.3 * i * i * (j + 1)) for j in range(3)] for i in range(4)])
    edge = bend.stations(4, edges=lambda e: e.midpoint[1] < 0.01, face=bend)
    assert all(abs(val(s.normal) @ val(s.tangent)) < 1e-12 for s in edge)
    fold = m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0)]).extrude(3)
    with pytest.raises(ValueError, match="lies between two faces whose normals differ by 1.57"):
        fold.stations(3, edges=lambda e: abs(e.midpoint[0] - 1) + abs(e.midpoint[1]) < 1e-9, face=fold)[1].normal


def test_stations_of_an_edge():
    m = sc.Model(a=3.0, r=0.5)
    b = m.box(m["a"], 1, 1).fillet(m["r"], lambda e: abs(e.tangent[2]) > 0.9)
    for e in b.edges:
        row = e.stations(4)
        assert points(row)[0] == pytest.approx(e.point_at(0)) and points(row)[-1] == pytest.approx(e.point_at(1))
        s = built(m, row)
        r = spots(s.rebuild(a=4.0))
        same = spots(b.rebuild(a=4.0))
        assert min(np.abs(same - r[0]).sum(1)) < 1e-9 and min(np.abs(same - r[-1]).sum(1)) < 1e-9
    loose = b.faces[0].edges[0].stations(3)
    with pytest.raises(ValueError, match="edges="):
        built(m, loose).rebuild(a=4.0)


def test_the_expressions_define_other_shapes_and_are_rebuilt():
    """A place, a bore there, a place on a wire that itself hangs on places, and a rebuild of a rebuild."""
    m = sc.Model(a=3.0, b=2.0, t=0.2)
    w = m.ellipse(m["a"], m["b"])
    s = w.stations(7)[1]
    plate = m.face(w.offset_wire(1.0)).extrude(m["t"])
    part = plate - m.cylinder(0.1, 1, origin=tuple(c + d for c, d in zip(s.point, (0, 0, -0.5))))
    chord = m.line(s.point, w.stations(7)[3].point)
    pin = m.sphere(0.1, center=chord.stations(3)[1].point)
    for a, b in ((3.6, 1.5), (2.2, 2.9)):
        P = on_ellipse(a, b, arc_length(a, b, 2 * pi) * np.arange(7) / 7)
        r = part.rebuild(a=a, b=b)
        hole = np.mean([v.point for v in r.vertices if hypot(v.point[0] - P[1][0], v.point[1] - P[1][1]) < 0.2], axis=0)
        assert hole[:2] == pytest.approx(P[1][:2], abs=1e-10)
        assert pin.rebuild(a=a).rebuild(b=b).centroid == pytest.approx((P[1] + P[3]) / 2, abs=1e-10)
    d = part.measure()["d_measure"]
    for k, (n, x) in enumerate(m.values.items()):
        assert d[k] == pytest.approx((part.rebuild(**{n: x + 1e-4}).volume - part.rebuild(**{n: x - 1e-4}).volume) / 2e-4, rel=1e-6, abs=1e-7)


def test_a_place_that_comes_to_another_edge_in_a_rebuild():
    """Its y is the number 0 all along the first edge, and not on the second; tangent and normal change as well."""
    m = sc.Model(a=4.0)
    w = m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], 3, 0)])
    s = w.stations(spacing=3.9)[1]
    for what, now, then in (("point", (3.9, 0, 0), (3, 0.9, 0)), ("tangent", X, Y), ("normal", Y, (-1, 0, 0)), ("binormal", Z, Z)):
        p = m.point(getattr(s, what))
        assert spots(p)[0] == pytest.approx(now) and spots(p.rebuild(a=3.0))[0] == pytest.approx(then, abs=1e-12)
        assert spots(p.rebuild(a=3.0).rebuild(a=4.0))[0] == pytest.approx(now, abs=1e-12)


def test_copies_in_a_row():
    m = sc.Model(t=2.0, d=50.0)
    s = m.box(m["t"], 30, 40).tag("plate")
    r = s.repeat(4, (m["d"], 0, 0), name="frame")
    assert len(r.solids) == 4 and r.volume == pytest.approx(4 * s.volume) and len(r.faces_with("plate")) == 24
    assert [np.mean([f.centroid[0] for f in r.faces_with(f"frame{k}")]) for k in range(4)] == pytest.approx([1 + 50 * k for k in range(4)])
    assert len(r.faces_with("frame3 & zmax")) == 1 and not s.faces_with("frame0")
    assert r.measure()["d_centroid"][:, 1] == pytest.approx((1.5, 0, 0)) and r.rebuild(d=60.0).bbox[1][0] == pytest.approx(182)
    grid = s.repeat(2, (10, 0, 0), name="i").repeat(3, (0, 100, 0), name="j")
    assert len(grid.solids) == 6 and len(grid.faces_with("i1 & j2")) == 6
    assert s.repeat(1, (1, 0, 0)).volume == pytest.approx(s.volume) and len(m.line((0, 0, 0), (1, 0, 0)).repeat(3, Y, name=["p", "q", "r"]).edges_with("q")) == 1
    for bad, words in ((lambda: s.repeat(3), "give the number"), (lambda: s.repeat(3, (1, 0, 0), name=["a"]), "1 names are given for 3 copies"), (lambda: s.repeat(3, (0, 0, 0)), "must not be zero"),
                       (lambda: s.repeat(0, X), "at least 1"), (lambda: m.point(X).repeat(2, X, name="a"), "no face and no edge"), (lambda: s.repeat(at=[1]), "stations are needed"),
                       (lambda: s.repeat(at=sc.Model().circle(1).stations(3)), "another model"), (lambda: s.repeat(at=m.line(X, Y).stations(3)[3:]), "no stations"),
                       (lambda: s.repeat(at=m.line((0, 0, 0), Z).stations(3)), "straight wire")):
        with pytest.raises((TypeError, ValueError), match=words):
            bad()


def test_copies_along_an_ellipse():
    """Stiffeners at right angles to a skin: every copy against its own section, moved by hand."""
    m = sc.Model(a=3.0, b=2.0, h=0.3)
    w = m.ellipse(m["a"], m["b"])
    row = w.stations(9)
    s = m.polyline([(0.1, 0, 0), (0, 0, 0), (0, m["h"], 0)]).extrude((0, 0, -1))
    r = s.repeat(at=row[1:-1], name="z")
    assert len(r.faces) == 14 and r.area == pytest.approx(7 * 0.4)
    for k, q in enumerate(row[1:-1]):
        x, t, n = val(q.point), val(q.tangent), val(q.normal)
        c = np.array(sorted((f.area, *f.centroid) for f in r.faces_with(f"z{k}")))
        b = np.cross(t, n)
        assert c[0][1:] == pytest.approx(x + 0.05 * t - b / 2) and c[1][1:] == pytest.approx(x + 0.15 * n - b / 2)
    M = r.mesh(0.2)
    J = np.stack([M.sensitivity(n) for n in m.names])
    for k, (n, x) in enumerate(m.values.items()):
        assert np.abs((M.morph(**{n: x + 1e-5}) - M.morph(**{n: x - 1e-5})) / 2e-5 - J[k]).max() < 1e-7
    far = r.rebuild(a=4.0, h=0.5)
    P = on_ellipse(4, 2, arc_length(4, 2, 2 * pi) * np.arange(1, 8) / 9)
    v = spots(far)
    assert max(np.abs(v - p).sum(1).min() for p in P) < 1e-10
    more = s.repeat(at=w.stations(spacing=1.0), name="z")
    assert len(more.faces_with("z15")) == 2 and not more.faces_with("z16") and len(more.rebuild(a=4.0).faces_with("z19")) == 2
    skin = w.extrude(1).fragment(r)
    assert len(skin.faces) == 14 + 7 + 2                                 # both halves of the skin are divided at every foot


def test_copies_cost_no_more_than_translations():
    m = sc.Model(d=5.0)
    s = m.box(1, 1, 1) - m.cylinder(0.2, 1, origin=(0.5, 0.5, 0))

    def best(f):
        t = []
        for _ in range(7):
            a = time.perf_counter()
            f()
            t.append(time.perf_counter() - a)
        return min(t)
    assert best(lambda: s.repeat(60, (m["d"], 0, 0))) < 1.5 * best(lambda: m.collect(*[s.translate(k * m["d"], 0, 0) for k in range(60)]))


def test_sides_by_a_direction_a_point_and_an_axis():
    m = sc.Model(r=2.0, h=5.0)
    tube, ball = m.circle(m["r"]).extrude(m["h"]).tag("skin"), m.sphere(m["r"]).sheet()
    for s, kw, v in ((tube, dict(away=((0, 0, 9), (0, 0, 3))), lambda x: x * (1, 1, 0)), (tube, dict(towards=((0, 0, 0), Z)), lambda x: -x * (1, 1, 0)), (ball, dict(away=(0, 0, 0)), lambda x: x),
                     (ball, dict(towards=(0.5, 0, 0)), lambda x: np.array(X) * 0.5 - x), (m.rect(1, 1), dict(direction=(1, 1, -0.1)), lambda x: np.array((0, 0, -1.0))), (tube, dict(away=((0.5, 0, 0), Z)), lambda x: x * (1, 1, 0))):
        for start in (s, s.orient(**kw)):
            q = start.orient(**kw)
            assert all(np.dot(f.normal, v(np.array(f.point))) > 0 for f in q.faces) and q.area == pytest.approx(s.area)
        assert not q.info["turned"] and q.info["changes"] == [f"0 of {len(s.faces)} faces were turned"]
    a, b = tube.orient(away=((0, 0, 0), Z)), tube.orient(towards=((0, 0, 0), Z))
    assert len(a.info["turned"]) + len(b.info["turned"]) == 2 and len(b.faces_with("skin")) == 2 and all(f in b.faces for f in b.info["turned"])
    assert all(np.dot(f.normal, f.point) < 0 for f in b.rebuild(r=3.0).faces)
    assert b.thicken(0.1, "above").volume == pytest.approx(pi * (4 - 1.9 ** 2) * 5) and a.thicken(0.1, "above").volume == pytest.approx(pi * (2.1 ** 2 - 4) * 5)
    shell = b.mesh(0.7)
    x = shell.nodes[shell.cells["tri3"][:, :3]]
    assert (np.einsum("ij,ij->i", np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), x.mean(1) * (1, 1, 0)) < 0).all()
    assert b._props()[1][0] == pytest.approx(tube._props()[1][0])


@pytest.mark.parametrize("shape, kw, words", [
    (lambda m: m.circle(1).extrude(2), dict(direction=Z), "at right angles"),
    (lambda m: m.rect(1, 1), dict(direction=X), "at right angles"),
    (lambda m: m.rect(1, 1), dict(away=(5, 5, 0)), "at right angles"),
    (lambda m: m.circle(1).extrude(2), dict(direction=(1, 1, 0)), "looks to both sides"),
    (lambda m: m.sphere(1).sheet(), dict(towards=(3, 0.1, 0.2)), "looks to both sides"),
    (lambda m: m.box(1, 1, 1), dict(direction=X), "no open sheet: the normals of a solid"),
    (lambda m: m.line(X, Y), dict(direction=X), "no open sheet"),
    (lambda m: m.circle(1).extrude(2), dict(direction=X, whole=True), "looks as much to one side as to the other"),
])
def test_faces_without_a_clear_side_are_refused(shape, kw, words):
    with pytest.raises(ValueError, match=words):
        shape(sc.Model()).orient(**kw)


def test_whole_sheets():
    """A channel whose flanges are at right angles to the direction, with one face the wrong way round."""
    m = sc.Model(h=1.0)
    u = m.polyline([(0, 1, 0), (0, 0, 0), (3, 0, 0), (3, m["h"], 0)]).extrude(2)
    mixed = u.orient((0, 1, 0), faces=lambda f: abs(f.normal[1]) > 0.9)
    for d in ((0, 1, 0), (0, -1, 0)):
        with pytest.raises(ValueError, match="at right angles"):
            mixed.orient(d)
        r = mixed.orient(d, whole=True)
        assert [f.normal[1] for f in r.faces if abs(f.normal[1]) > 0.9] == pytest.approx([d[1]]) and not r.check()
        left, right = (next(f for f in r.faces if abs(f.centroid[0] - x) < 1e-9).normal[0] for x in (0, 3))
        assert left == pytest.approx(d[1]) and right == pytest.approx(-d[1])
    two = m.collect(m.rect(1, 1), m.rect(1, 1, origin=(5, 0, 0)).orient((0, 0, -1)))
    r = two.orient(Z, faces=lambda f: f.centroid[0] > 4)
    assert len(r.info["turned"]) == 1 and [f.normal[2] for f in r.faces] == pytest.approx([1, 1])
    with pytest.raises(ValueError, match="belongs to a solid"):
        m.collect(m.box(1, 1, 1), m.rect(1, 1, origin=(5, 0, 0))).orient(Z, faces="zmax")
    with pytest.raises(TypeError, match="give one of"):
        two.orient(Z, away=X)
