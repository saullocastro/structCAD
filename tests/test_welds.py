"""Fillet and butt welds as solids, seams as lines."""
import math
import os
import sys
import numpy as np
import pytest
from math import pi, sqrt, tan
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc
from test_mesh import gradcheck

X = (1, 0, 0)


def tee(m, k=1.0, web=200.0):
    return m.collect(m.box(200 * k, 80 * k, 10 * k), m.box(web * k, 8 * k, 60 * k, origin=((200 - web) / 2 * k, 36 * k, 10 * k)))


def beads(s):
    return sum(q.volume for q in s.solids if all("weld" in f.tags for f in q.faces))


def tube(m, x, L=50.0, R=20.0):
    return m.cylinder(R, L, origin=(x, 0, 0), axis=X) - m.cylinder(15, L, origin=(x, 0, 0), axis=X)


def ends(m, gap=2.0):
    return m.collect(m.box(100, 50, 10), m.box(100, 50, 10, origin=(100 + gap, 0, 0)))


def top(e):
    return max(abs(a - b) for a, b in zip(e.midpoint, (100, 25, 10))) < 1e-6


def outer(e):
    return math.hypot(*e.midpoint[1:]) > 17


@pytest.mark.parametrize("k", [1e-3, 1.0, 1e3])
def test_beads_round_a_web_meet_in_mitres(k):
    m = sc.Model(z=4.0 * k)
    s = tee(m, k, 120.0).fillet_weld(leg=m["z"])
    assert beads(s) == pytest.approx((2 * 120 * 8 + 2 * 8 * 8 + 4 * 64 / 3) * k**3, rel=1e-10) and len(s.solids) == 3 and s.check() == []
    M = s.mesh(9 * k)
    assert abs(M.measure() / s.volume - 1) < 1e-9
    if k == 1:
        gradcheck(M)


def test_nodes_are_common_to_bead_and_plates():
    s = tee(sc.Model()).fillet_weld(throat=4)
    M = s.mesh(8.0)
    assert sum(q.volume for q in s.solids) == pytest.approx(s.volume, rel=1e-12)
    X_ = np.round(M.nodes, 7)
    assert len(np.unique(X_, axis=0)) == len(X_)                           # no node twice


def test_pieces():
    m = sc.Model(a=4.0, L=30.0)
    s = tee(m).fillet_weld(throat=m["a"], length=m["L"], pitch=60)
    w = s.info["welds"][0]
    assert beads(s) == pytest.approx(6 * 30 * 16, rel=1e-12) and w["pieces"] == 6 and w["length"].value == pytest.approx(180) and w["area"].value == pytest.approx(720)
    assert w["symbol"] == {"kind": "fillet", "size": "a4", "length": "3x30(30)"}
    x = sorted(q.bbox[0][0] for q in tee(m).fillet_weld(throat=4, length=30, pitch=60, at=(15, 36, 10)).solids[2:])
    assert np.allclose(x, [0, 0, 60, 60, 120, 120])
    plate = m.box(10, 80, 80, origin=(-10, -40, -40))
    s = m.collect(plate, tube(m, 0)).fillet_weld(outer, leg=5, length=10, pitch=25)                       # 5 pieces round a circumference of 125.66
    assert beads(s) == pytest.approx(5 * 10 / 20 * (20 + 5 / 3) * 12.5, rel=1e-12) and s.check() == []


def test_tubes_and_skew_webs():
    m = sc.Model(a=4.0, z=5.0)
    s = m.collect(m.box(10, 80, 80, origin=(-10, -40, -40)), tube(m, 0)).fillet_weld(outer, leg=m["z"])
    assert beads(s) == pytest.approx(2 * pi * (20 + 5 / 3) * 12.5, rel=1e-12) and s.info["welds"][0]["throat"].value == pytest.approx(5 / sqrt(2))
    plate, q = m.box(200, 120, 40, origin=(0, -60, -40)), .35
    s = m.collect(plate, m.box(200, 8, 90, origin=(0, -4, -20)).rotate(q, X) - plate).fillet_weld(throat=m["a"])
    assert beads(s) == pytest.approx(200 * 16 * (tan((pi / 2 - q) / 2) + tan((pi / 2 + q) / 2)), rel=1e-12)


def test_throat_of_a_web_that_is_square_only_now():
    """Both sides have the same angle at the current value, but one opens and the other closes."""
    m = sc.Model(q=0.0)
    plate = m.box(200, 120, 40, origin=(0, -60, -40))
    s = m.collect(plate, m.box(200, 8, 90, origin=(0, -4, -20)).rotate(m["q"], X) - plate)
    one = s.fillet_weld(lambda e: e.midpoint[1] > 0, throat=4)
    assert one.measure()["d_measure"][0] - s.measure()["d_measure"][0] == pytest.approx(16 * 200, rel=1e-9)
    both = s.fillet_weld(throat=4)
    assert both.measure()["d_measure"][0] == pytest.approx(s.measure()["d_measure"][0], abs=1e-6)


def test_saddle():
    m = sc.Model()
    main = m.cylinder(30, 100, origin=(0, 0, -50))
    s = m.collect(main, m.cylinder(15, 60, axis=X) - main)
    w = s.fillet_weld(leg=3)
    assert len(w.solids) == 3 and w.check() == [] and w.info["welds"][0]["throat"] is None and 380 < beads(w) < 460            # about 96 long, 4.5 of section
    for kw, words in ((dict(throat=3), "give leg instead"), (dict(leg=3, length=5), "neither")):
        with pytest.raises(ValueError, match=words):
            s.fillet_weld(**kw)


@pytest.mark.parametrize("gap", [0.0, 2.0, 3.5])
@pytest.mark.parametrize("root", [0.0, 2.0])
def test_butt_sections(gap, root):
    m, h = sc.Model(), 10 - root
    s = ends(m, min(gap, 2))
    for kind, kw, A in (("V", {}, h * h * tan(pi / 6)), ("X", {}, h * h / 2 * tan(pi / 6)), ("HV", dict(angle=.8, towards=X), h * h / 2 * tan(.8)), ("HV", dict(angle=.8, towards=(-1, 0, 0)), h * h / 2 * tan(.8))):
        j = s.butt_weld(top, kind, root=root, gap=gap, **kw)
        assert beads(j) == pytest.approx(50 * (A + gap * 10), rel=1e-11) and j.check() == []
        assert float(j.info["welds"][0]["area"]) == pytest.approx(50 * (10 if gap or not root else h))
        assert abs(j.volume - 50 * 10 * (200 + min(gap, 2))) < 1e-6                                          # nothing twice, nothing lost
    if gap:
        assert beads(s.butt_weld(top, "I", gap=gap)) == pytest.approx(500 * gap)


def test_butt_weld_of_tubes():
    """Pappus: area of the section times the way of its centroid."""
    m = sc.Model()
    s = m.collect(tube(m, 0), tube(m, 52))
    for pick, at, sign in ((outer, 20, -1), (lambda e: not outer(e), 15, 1)):
        j = s.butt_weld(lambda e: abs(e.midpoint[0] - 50) < 1e-6 and pick(e), "V")
        A = 25 * tan(pi / 6)
        assert beads(j) == pytest.approx(2 * pi * (10 * 17.5 + A * (at + sign * 5 / 3)), rel=1e-12)
        assert float(j.info["welds"][0]["area"]) == pytest.approx(pi * (20**2 - 15**2))
    M = j.mesh(4.0)
    assert abs(M.measure() / j.volume - 1) < .02


def test_line_of_sheets():
    m = sc.Model(L=200.0)
    s = m.rect(m["L"], 80).fragment(m.rect(m["L"], 60, origin=(0, 40, 0), normal=(0, 1, 0)))
    root = lambda e: len(e.faces) > 2
    w = s.weld_line(root, throat=4)
    assert w.length == pytest.approx(200) and w.edges_with("weld") and w.measure()["d_measure"][0] == pytest.approx(1)
    w = s.weld_line(root, leg=4, length=30, pitch=60)
    assert len(w.edges) == 3 and w.length == pytest.approx(90) and float(w.info["welds"][0]["area"]) == pytest.approx(360 / sqrt(2))
    assert len(s.fragment(w).edges) == len(s.edges) + 6
    ring = m.disk(20).weld_line(None, throat=3, length=10, pitch=25)
    assert len(ring.edges) == 5 and ring.length == pytest.approx(50)
    assert len(m.disk(20).weld_line(None, throat=3, length=10, pitch=200).edges) == 1            # farther than once round


def test_seams_in_step_and_drawing(tmp_path):
    from structcad.drawing import Drawing
    s = ends(sc.Model()).butt_weld(top, "X")
    s.export(str(tmp_path / "w.step"))
    r = sc.read_step(str(tmp_path / "w.step"))
    assert len(r.solids) == 3 and r.volume == pytest.approx(s.volume, rel=1e-9)
    t = tee(sc.Model()).fillet_weld(throat=4, length=30, pitch=60)
    e = next(e for e in t.edges if e.midpoint == (100, 36, 10))
    for part, edge in ((t, e), (s, s.edges[0])):
        d = Drawing(part)
        d.view("front").weld(edge, **part.info["welds"][0]["symbol"])


def test_refusals_of_welds():
    m = sc.Model()
    t, b = tee(m), ends(m)
    for f, words in ((lambda: t.fillet_weld(lambda e: e.midpoint[2] > 60, leg=3), "none of the edges is an inner corner"), (lambda: t.fillet_weld(leg=70), "too large"), (lambda: t.fillet_weld(leg=3, length=300), "longer than the edge"),
                     (lambda: t.fillet_weld(leg=3, length=30, pitch=20), "larger than the length"), (lambda: t.fillet_weld(leg=3, length=30, at=(5, 36, 10)), "past the end"), (lambda: m.rect(1, 1).fillet_weld(leg=1), "weld_line"),
                     (lambda: t.butt_weld(lambda e: e.midpoint == (100, 36, 10)), "no butt joint"), (lambda: m.box(1, 1, 1).butt_weld("xmin"), "two solids"), (lambda: b.butt_weld(top, gap=1), "are 2 apart"), (lambda: b.butt_weld(top, root=10), "root face"),
                     (lambda: b.butt_weld(top, "U"), "is not known"), (lambda: b.butt_weld(top, angle=60), "in radians"), (lambda: ends(m, 0).butt_weld(top, "I"), "fills a gap")):
        with pytest.raises(ValueError, match=words):
            f()
    for f in (lambda: t.fillet_weld(), lambda: t.fillet_weld(leg=3, throat=2), lambda: t.fillet_weld(leg=3, pitch=9), lambda: b.butt_weld(top, "HV"), lambda: b.butt_weld(top, towards=X)):
        with pytest.raises(TypeError):
            f()


def corner_volume(z1, z2, slope):
    """Beads of the legs z1 at the sides and z2 below a web 8 thick whose lower edge leans: what lies outside of the web, over the wall and under all three flat faces."""
    from scipy.spatial import ConvexHull, HalfspaceIntersection
    q = math.atan(slope)
    down = np.array([math.cos(q), math.sin(q)])                            # along the lower edge, (x, z)
    n = np.array([0, -1.0]) + down
    n /= np.linalg.norm(n)
    side = 2 * (z1**2 / 2 * 40 - slope * z1**3 / 6)
    low = z2**2 * math.sin(pi / 2 + q) / 2 * 8
    corner = [[-1, 0, 0, 0], [0, 1, 0, 0], [-math.sin(q), 0, math.cos(q), 0], [2**-.5, -2**-.5, 0, -z1 / 2**.5], [n[0], 0, n[1], n @ [0, z2]]]      # n x + c <= 0; the wall x = 0, the corner at 0
    v = np.array([z1, z1, z2]) / 50 * np.array([1, -1, -1])
    return side + low + 2 * ConvexHull(HalfspaceIntersection(np.array(corner, dtype=float), v).intersections).volume


@pytest.mark.parametrize("slope", [.1, .6, -.3])
def test_beads_of_one_throat_meet_below_a_leaning_web(slope):
    """The leg is longer where the angle is wider, and the beads still meet in mitres."""
    m = sc.Model(a=5.0)
    s = m.collect(m.box(12, 60, 120, origin=(-12, -30, -80)), m.polygon([(0, -4, 0), (50, -4, 50 * slope), (50, -4, 40), (0, -4, 40)]).extrude((0, 8, 0)))
    w = s.fillet_weld(lambda e: abs(e.midpoint[0]) < 1e-6, throat=m["a"])
    assert len(w.solids) == 3 and w.check() == []
    assert w.volume - s.volume == pytest.approx(corner_volume(5 * sqrt(2), 5 / math.cos((pi / 2 + math.atan(slope)) / 2), slope), rel=1e-9)
    h = 1e-4
    up, down = (s.rebuild(a=5 + k * h).fillet_weld(lambda e: abs(e.midpoint[0]) < 1e-6, throat=5 + k * h).volume for k in (1, -1))
    assert w.measure()["d_measure"][0] == pytest.approx((up - down) / 2 / h, rel=1e-7)
    small = s.fillet_weld(lambda e: abs(e.midpoint[0]) < 1e-6 and abs(e.tangent[2]) > .9, throat=5)
    assert len(small.solids) == 4


def test_seam_goes_on_behind_a_butt_weld():
    m = sc.Model(a=3.0)
    web = m.collect(m.box(100, 8, 60, origin=(0, -4, 0)), m.box(98, 8, 60, origin=(102, -4, 0)), m.box(200, 60, 8, origin=(0, -30, 60)))
    s = web.butt_weld(lambda e: max(abs(e.midpoint[0] - 100), abs(e.midpoint[1] - 4), abs(e.midpoint[2] - 30)) < 1e-6, "V", root=2)
    under = lambda e: abs(e.midpoint[2] - 60) < 1e-6 and abs(e.tangent[0]) > .9 and abs(abs(e.midpoint[1]) - 4) < 1e-6
    w = s.fillet_weld(under, throat=m["a"], length=40, pitch=80)
    seam = w.info["welds"][-1]
    assert seam["pieces"] == 6 and seam["symbol"]["length"] == "3x40(40)" and w.volume - s.volume == pytest.approx(6 * 40 * 9, rel=1e-9) and w.check() == []
    assert s.fillet_weld(under, throat=m["a"]).info["welds"][-1]["pieces"] == 2


def test_seams_under_the_end_of_a_wide_plate():
    """The plate ends on a web that goes on: a chamfer finds no face to end on, a seam ends square."""
    m = sc.Model(a=3.0)
    s = m.collect(m.box(100, 8, 40), m.box(60, 40, 6, origin=(20, -16, 40)))
    sides = lambda e: abs(e.tangent[0]) > .9
    w = s.fillet_weld(sides, throat=m["a"])
    assert w.volume - s.volume == pytest.approx(2 * 60 * 9, rel=1e-9) and w.measure()["d_measure"][0] == pytest.approx(4 * 60 * 3) and w.check() == []
    for kw in ({}, dict(length=10)):
        with pytest.raises(ValueError, match="too large for the face"):
            s.fillet_weld(sides, throat=12, **kw)
