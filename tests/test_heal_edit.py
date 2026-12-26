"""Healing beyond sewing, removal of features, dimensions between faces."""
import os
import re
import sys
from math import hypot, pi

import numpy as np
import pytest

import structcad as sc
from structcad import _core


def sheet(m, faces):
    """Open sheet of some faces."""
    return sc.Shape(m, _core.Body.of([f.index for f in faces], [], []))


def slope(s):
    """Volume and its derivatives by parameter name."""
    v, d = s.model._m.props(s._b, 3)
    return v[0], dict(zip(s.model.names, d[0]))


def by_difference(s, name, h=1e-5):
    x = s.model[name].value if hasattr(s.model[name], "value") else float(s.model[name])
    return (s.rebuild(**{name: x + h}).volume - s.rebuild(**{name: x - h}).volume) / (2 * h)


def top(e):
    return e.midpoint[2] > 9.9


def plate(m, r=3.0):
    return m.box(80, 60, 10).fillet(6, lambda e: e.type == "line" and abs(e.midpoint[2] - 5) < .1).fillet(r, top) - m.cylinder(4, 10, origin=(20, 20, 0))


def blend(f):
    return f.type in ("cylinder", "torus") and f.centroid[2] > 6 and hypot(f.centroid[0] - 20, f.centroid[1] - 20) > 5


# ---------------------------------------------------------------- defeature
@pytest.mark.parametrize("k", [1e-3, 1, 1e3])
@pytest.mark.parametrize("make,rule", [
    (lambda m, b, k: b - m.cylinder(5 * k, 10 * k, origin=(20 * k, 15 * k, 0)), lambda f, k: f.type != "plane"),
    (lambda m, b, k: b.hole(5 * k, (20 * k, 15 * k, 10 * k), depth=5 * k), lambda f, k: f.type != "plane" or .1 * k < f.centroid[2] < 9 * k and abs(f.normal[2]) > .9),
    (lambda m, b, k: b.fillet(3 * k, lambda e: abs(e.midpoint[0]) < 1e-9 * k and e.midpoint[2] > 9.9 * k), lambda f, k: f.type != "plane"),
    (lambda m, b, k: b.chamfer(3 * k, lambda e: abs(e.midpoint[0]) < 1e-9 * k and e.midpoint[2] > 9.9 * k), lambda f, k: .1 < abs(f.normal[2]) < .9),
    (lambda m, b, k: b.fillet(3 * k, lambda e: e.midpoint[2] > 9.9 * k), lambda f, k: f.type != "plane"),
    (lambda m, b, k: b.fillet(3 * k, lambda e: sum(abs(e.midpoint[i] - (0, 0, 10 * k)[i]) < 1e-9 * k for i in range(3)) == 2), lambda f, k: f.type != "plane"),
    (lambda m, b, k: b + m.box(10 * k, 10 * k, 5 * k, origin=(10 * k, 10 * k, 10 * k)), lambda f, k: f.centroid[2] > 10.1 * k),
    (lambda m, b, k: b - m.box(10 * k, 10 * k, 10 * k, origin=(-5 * k, -5 * k, 5 * k)), lambda f, k: f.area < 30 * k * k)],
    ids=["hole", "blind hole", "fillet", "chamfer", "round top", "corner", "boss", "corner notch"])
def test_features_of_a_box(make, rule, k):
    """Whatever was added to a box or cut from it goes away without a trace."""
    m = sc.Model()
    s = make(m, m.box(40 * k, 30 * k, 10 * k), k).defeature(lambda f: rule(f, k))
    assert s.volume == pytest.approx(12000 * k**3, rel=1e-12) and len(s.faces) == 6 and s.check() == [] and len(s.info["removed"]) == 1


def test_blend_of_a_rim_and_of_a_boss():
    m = sc.Model()
    s = m.cylinder(10, 20).fillet(3, lambda e: e.midpoint[2] > 19).defeature(lambda f: f.type == "torus")
    assert s.volume == pytest.approx(2000 * pi, rel=1e-12) and s.check() == []
    b = m.box(80, 40, 10) + m.cylinder(12, 25, origin=(40, 20, 0))
    s = b.fillet(3, lambda e: e.type != "line" and abs(e.midpoint[2] - 10) < 1e-6).defeature(lambda f: f.type == "torus")
    assert s.volume == pytest.approx(b.volume, rel=1e-12) and s.check() == []


def test_small_features():
    """By size: only what is small goes, and the list says what went and what stayed."""
    m = sc.Model()
    s = plate(m, 2.0) - m.cylinder(1, 10, origin=(60, 40, 0))
    a = s.defeature(size=2)
    assert len(a.info["removed"]) == 1 and a.volume == pytest.approx(s.volume + 10 * pi, rel=1e-12)
    a = s.defeature(size=8)
    assert a.volume == pytest.approx((4800 - 36 * (4 - pi)) * 10, rel=1e-12) and len(a.info["removed"]) == 3
    assert s.defeature(size=.5).info == dict(removed=[], kept=[])
    M = a.mesh(8)
    assert M.n_inverted == 0 if not callable(M.n_inverted) else M.n_inverted() == 0


def test_defeature_follows_parameters():
    """Volume and derivative after the removal are those of a part that never had the feature."""
    m = sc.Model(h=10.0, r=3.0)
    s = m.box(40, 30, m["h"]).fillet(m["r"], lambda e: e.midpoint[2] > .9 * m["h"].value if hasattr(m["h"], "value") else e.midpoint[2] > 9).defeature(lambda f: f.type != "plane")
    v, d = slope(s)
    assert v == pytest.approx(12000) and d["h"] == pytest.approx(1200) and abs(d["r"]) < 1e-9


def test_defeature_refuses():
    m = sc.Model()
    b = m.box(40, 30, 10)
    for s, rule, text in ((b, lambda f: True, "nothing would be left"), (b, lambda f: f.centroid[2] > 9, "sound|meet|neither|vanish|outline"), (m.sphere(3), lambda f: True, "nothing"), (b - m.box(50, 10, 5, origin=(-5, 10, 5)), lambda f: 5.1 < f.centroid[2] < 9.9 and 1 < f.centroid[1] < 29 and 1 < f.centroid[0] < 39, "openings|meet")):
        with pytest.raises(ValueError, match=text):
            s.defeature(rule)
    for k in ({}, dict(faces="a", size=1), dict(size=-1), dict(faces="nothing has this tag")):
        with pytest.raises(ValueError):
            b.defeature(**k)


def test_open_groove():
    """The walls of a groove through the part cannot go alone; with its floor the part is whole again, whatever the last digits are."""
    g = np.random.default_rng(1)
    for _ in range(50):
        m, e = sc.Model(), 1 + g.uniform(-1e-13, 1e-13, 6)
        s = m.box(40 * e[0], 30 * e[1], 10 * e[2]) - m.box(50, 10 * e[3], 5 * e[4], origin=(-5, 10 * e[5], 5))
        walls = lambda f: 5.1 < f.centroid[2] < 9.9 and 1 < f.centroid[1] < 29 and 1 < f.centroid[0] < 39
        with pytest.raises(ValueError, match="openings|meet"):
            s.defeature(walls)
        r = s.defeature(lambda f: walls(f) or (abs(f.centroid[2] - 5) < 1e-6 and abs(f.centroid[1] - 15) < 1 and 1 < f.centroid[0] < 39))
        assert r.volume == pytest.approx(12000, rel=1e-12) and len(r.faces) == 6 and r.check() == []


# ---------------------------------------------------------------- dimension
def test_thickness_with_blends():
    """The blends around the top move with it, the rounded corners become longer."""
    m = sc.Model(t=10.0)
    A = 4800 - 36 * (4 - pi) - 16 * pi
    for move in ("to", "from", "both"):
        s = plate(m).dimension(m["t"], lambda f: f.type == "plane" and f.centroid[2] < .01, to=lambda f: f.type == "plane" and f.centroid[2] > 9.9, move=move)
        v, d = slope(s)
        assert v == pytest.approx(plate(m).volume, rel=1e-12) and d["t"] == pytest.approx(A, rel=1e-9)
        assert s.rebuild(t=14).volume == pytest.approx(v + 4 * A, rel=1e-11) and s.rebuild(t=14).check() == []
    assert s.info["old"] == pytest.approx(10)


def test_many_holes_at_once():
    m = sc.Model()
    s = m.box(100, 100, 5)
    for i in range(25):
        s = s - m.cylinder(4, 5, origin=(10 + 20 * (i % 5), 10 + 20 * (i // 5), 0))
    r = s.defeature(size=10)
    assert r.volume == pytest.approx(50000, rel=1e-12) and len(r.info["removed"]) == 25 and len(r.faces) == 6


def test_radius_of_hole_and_blend():
    m = sc.Model(r=4.0, b=3.0)
    s = plate(m).dimension(m["r"], lambda f: f.type == "cylinder" and hypot(f.centroid[0] - 20, f.centroid[1] - 20) < 5)
    v, d = slope(s)
    assert d["r"] == pytest.approx(-80 * pi, rel=1e-9) and s.rebuild(r=5).volume == pytest.approx(v - 90 * pi, rel=1e-11)
    s = s.dimension(m["b"], blend)
    assert s.rebuild(b=2.0).volume == pytest.approx(plate(m, 2.0).volume, rel=1e-9)
    assert slope(s)[1]["b"] == pytest.approx(by_difference(s, "b"), rel=1e-6)


def test_positions():
    """Distances between a plane and an axis and between two axes move the hole and nothing else."""
    m = sc.Model(x=20.0, d=30.0)
    b = m.box(80, 60, 10) - m.cylinder(4, 10, origin=(20, 20, 0)) - m.cylinder(5, 10, origin=(50, 20, 0))
    s = b.dimension(m["d"], lambda f: f.type == "cylinder" and f.centroid[0] < 30, to=lambda f: f.type == "cylinder" and f.centroid[0] > 40)
    q = s.rebuild(d=40.0)
    assert q.volume == pytest.approx(b.volume, rel=1e-12) and max(f.centroid[0] for f in q.faces if f.type == "cylinder") > 59
    s = b.dimension(m["x"], lambda f: f.type == "plane" and f.centroid[0] < .01, to=lambda f: f.type == "cylinder" and f.centroid[0] < 30)
    X = s.rebuild(x=26.0).centroid
    assert X[0] == pytest.approx(b.centroid[0] - 6 * 160 * pi / b.volume, rel=1e-9)


def test_imported_part(tmp_path):
    """A part from a STEP file, which has numbers only, gets a parameter with exact derivatives."""
    plate(sc.Model(), 2.0).export(str(tmp_path / "a.step"))
    m = sc.Model(t=12.0)
    s = m.read_step(str(tmp_path / "a.step")).dimension(m["t"], lambda f: f.type == "plane" and f.centroid[2] < .01, to=lambda f: f.type == "plane" and f.centroid[2] > 9.9)
    assert slope(s)[1]["t"] == pytest.approx(4800 - 36 * (4 - pi) - 16 * pi, rel=1e-8)


def test_dimension_refuses():
    m = sc.Model()
    b, low, high = plate(m), lambda f: f.type == "plane" and f.centroid[2] < .01, lambda f: f.type == "plane" and f.centroid[2] > 9.9
    side = lambda f: f.type == "plane" and f.centroid[0] < .01
    for a, text in (((1.0, low, high), "vanish|too large"), ((-1.0, low, high), "positive"), ((5.0, low, side), "not parallel"), ((5.0, low, low), "both sides"), ((5.0, low), "no radius"), ((40.0, lambda f: f.type == "cylinder" and f.area > 200), "smoothly"), ((2.0, lambda f: f.type == "cylinder"), "different radii"),
                    ((5.0, "nothing"), "no faces"), ((5.0, lambda f: f.type == "cylinder" and f.area < 200 and f.centroid[2] < 6, None), "smoothly|different radii")):
        with pytest.raises((ValueError, RuntimeError), match=text):
            b.dimension(*a)
    with pytest.raises(ValueError, match="move"):
        b.dimension(5.0, low, high, move="all")


# ---------------------------------------------------------------- heal
@pytest.mark.parametrize("k", [1e-3, 1, 1e3])
def test_holes(k):
    m = sc.Model()
    s = sheet(m, m.box(4 * k, 3 * k, 2 * k).faces[:-1])
    assert not s.heal().solids
    h = s.heal(holes=True)
    assert h.volume == pytest.approx(24 * k**3) and any("closed with a plane" in t for t in h.info["changes"]) and h.check() == []
    assert not s.heal(holes=k).solids and any("larger than" in t for t in s.heal(holes=k).info["changes"])


def test_smooth_hole():
    """The cap cut from a sphere comes back nearly as the sphere; with a plane it is flat."""
    m = sc.Model()
    s = sheet(m, [f for f in (m.sphere(1) - m.box(2, 2, 2, origin=(-1, -1, .6))).faces if f.type == "sphere"])
    a, b = s.heal(holes="smooth"), s.heal(holes=True)
    assert b.volume == pytest.approx(4 / 3 * pi - pi * .16 * (3 - .4) / 3, rel=1e-9)
    assert b.volume < a.volume < 4 / 3 * pi and a.volume == pytest.approx(4 / 3 * pi, rel=.02) and any("tangent" in t for t in a.info["changes"])


def test_border_is_no_hole():
    m = sc.Model()
    p = sheet(m, [f for f in (m.box(4, 3, 1) - m.cylinder(.5, 1, origin=(2, 1.5, 0))).faces if f.type == "plane" and f.centroid[2] > .9])
    h = p.heal(holes=True)
    assert h.area == pytest.approx(12) and not h.solids and any("border" in t for t in h.info["changes"])


def test_orientation():
    m = sc.Model()
    F = m.box(4, 3, 2).fillet(.3).faces[:-1]
    s = sc.Shape(m, _core.Body.of([f.index if k % 3 else _core.turned_face(m._m, f.index) for k, f in enumerate(F)], [], []))
    assert any(d.kind == "orientation" for d in s.check())
    h = s.heal(orient=True)
    assert h.check() == [] and h.area == pytest.approx(s.area) and any("turned" in t for t in h.info["changes"])


def test_moebius_strip_is_reported():
    """A strip with one side cannot be oriented: it is said, and nothing is turned."""
    m = sc.Model()
    n, P = 6, []
    for i in range(6):
        a, c = 2 * pi * i / n, pi * i / n
        P.append([((3 + z * np.cos(c)) * np.cos(a), (3 + z * np.cos(c)) * np.sin(a), z * np.sin(c)) for z in (-.5, .5)])
    P.append(P[0][::-1])
    T = [f for a, b in zip(P, P[1:]) for f in ((a[0], b[0], b[1]), (a[0], b[1], a[1]))]
    h = m.collect([m.polygon(list(t)) for t in T]).heal(orient=True)
    assert any("one side" in t for t in h.info["changes"])


def walls(m, extra=1.0):
    e = extra
    return [m.rect(4 + 2 * e, 3 + 2 * e, origin=(-e, -e, z)) for z in (0, 2)] + [m.rect(3 + 2 * e, 2 + 2 * e, normal=(1, 0, 0), xdir=(0, 1, 0), origin=(x, -e, -e)) for x in (0, 4)] \
        + [m.rect(4 + 2 * e, 2 + 2 * e, normal=(0, 1, 0), xdir=(1, 0, 0), origin=(-e, y, 2 + e)) for y in (0, 3)]


def test_trim():
    """Six plates that stick out past each other: the box between them, and the exact curves."""
    m = sc.Model()
    s = m.collect(walls(m))
    c = s.crossings()
    assert len(set(c.info["pairs"])) == 12 and sum(e.length for e in c.edges) == pytest.approx(4 * (4 + 3 + 2) + 24)
    assert not s.heal().solids
    h = s.heal(trim=True)
    assert h.volume == pytest.approx(24) and h.check() == [] and any("cut off" in t for t in h.info["changes"])


def test_trim_needs_one_meaning():
    """A wall through the middle leaves two parts, and two crossing plates enclose nothing: both stay as they are."""
    m = sc.Model()
    s = m.collect(walls(m) + [m.rect(5, 4, normal=(1, 0, 0), xdir=(0, 1, 0), origin=(2, -1, -1))])
    h = s.heal(trim=True)
    assert any("not trimmed" in t for t in h.info["changes"]) and not h.solids
    h = m.collect(walls(m)[1:3]).heal(trim=True)
    assert any("enclose nothing" in t for t in h.info["changes"]) and len(h.faces) == 2


def test_changes_are_listed():
    m = sc.Model()
    s = m.collect([sheet(m, [f]) for f in plate(m, 1.0).faces])
    h = s.heal(small=9)
    assert any("solid" in t for t in h.info["changes"]) and sum("removed:" in t for t in h.info["changes"]) == 2
    assert m.box(1, 1, 1).heal().info["changes"] == []
    for k in (dict(tol=-1), dict(holes="x"), dict(holes=-1)):
        with pytest.raises(ValueError):
            s.heal(**k)


# ---------------------------------------------------------------- nets of blends
def slab(m):
    return m.box(40, 30, 10)


def kept(f):
    """Faces of the part before the blends: planes other than chamfers and the side of the boss."""
    return f.type == "plane" and not any(abs(abs(x) - y) < 1e-6 for x in f.normal for y in (.5**.5, 3**-.5)) or f.type == "cylinder" and f.area > 100 and f.centroid[2] > 13


def rib(m):
    return (slab(m) + m.box(4, 30, 20, origin=(10, 0, 10))).unify()


@pytest.mark.parametrize("base,blend_", [
    (slab, lambda s: s.fillet(2)), (slab, lambda s: s.chamfer(2)), (slab, lambda s: s.rotate(.3, (1, 2, 1)).fillet(2)),
    (slab, lambda s: s.fillet(4, lambda e: abs(e.midpoint[2] - 5) < .1).fillet(2, top)),
    (lambda m: slab(m) - m.box(20, 15, 6, origin=(10, 8, 4)), lambda s: s.fillet(1.5)),
    (rib, lambda s: s.fillet(1.5)),
    (lambda m: slab(m) + m.cylinder(6, 8, origin=(20, 15, 10)), lambda s: s.fillet(1))],
    ids=["fillets", "chamfers", "turned", "two radii", "pocket", "rib", "boss"])
def test_all_blends_of_a_part(base, blend_):
    """Blends that hang together over corners go in one step; the part has its sharp edges again."""
    m = sc.Model()
    a = base(m)
    old = len(a.faces)
    s = blend_(a)
    r = s.defeature(lambda f: not kept(f))
    assert r.volume == pytest.approx(a.volume, rel=1e-11) and len(r.faces) == old and r.check() == []


@pytest.mark.parametrize("corner", [False, True])
@pytest.mark.parametrize("h, crosses", [(.5, False), (-3., True), (-12., True)])
def test_outline_that_crosses_itself(tmp_path, corner, h, crosses):
    """A control point in a file is moved across the opposite edge, which has a common corner with the spline or none."""
    m = sc.Model()
    w = [m.bspline([(0, 0 if corner else 1, 0), (2, 1.5, 0), (5, .7654321, 0), (8, 1.5, 0), (10, 2, 0)], 3), m.line((10, 2, 0), (10, 0, 0)), m.line((10, 0, 0), (0, 0, 0))]
    n = tmp_path / "a.step"
    m.face(m.wire(*w, *([] if corner else [m.line((0, 0, 0), (0, 1, 0))]))).export(n)
    t = n.read_text()
    assert t.count(".7654321") == 1
    n.write_text(re.sub(r"0?\.7654321\d*", repr(h), t))
    assert ("outline crosses itself" in {d.kind for d in sc.read_step(n).check()}) == crosses


def test_edges_that_part_slowly_do_not_cross():
    """Two arcs leave the tip of a face at an angle of 0.07 degrees, and are closer than the tolerance for a while."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends"))
    import features
    assert features.run(85)[1] == "right"
