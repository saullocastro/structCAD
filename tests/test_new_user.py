"""Short ways that somebody who comes new to structCAD looks for: concave edges, strips from wires, bars and tubes along a path, a draft from a tagged face, and what the messages say."""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "python"))
import structcad as sc  # noqa: E402


def slopes(s, /, **step):
    """Derivative of the content, and the one from rebuilt shapes."""
    (k, h), = step.items()
    v, what = s.model[k].value, {3: "volume", 2: "area"}[s.dim]
    a, b = (getattr(s.rebuild(**{k: v + d}), what) for d in (h, -h))
    return s.measure()["d_measure"][s.model.names.index(k)], (a - b) / 2 / h


def test_concave_and_convex():
    m = sc.Model(r=.2)
    s = m.box(4, 4, 1) + m.box(1, 4, 3)
    assert sum(e.concave for e in s.edges) == 1 and sum(e.convex for e in s.edges) == len(s.edges) - 1
    f = s.fillet(m["r"], lambda e: e.concave)
    assert abs(f.volume - s.volume - (1 - math.pi / 4) * .04 * 4) < 1e-12
    assert not any(e.concave for e in f.edges) and sum(e.smooth for e in f.edges) == 2
    assert np.allclose(*slopes(f, r=1e-4), rtol=1e-7)
    blind = m.box(4, 4, 4) - m.cylinder(1, 2, origin=(2, 2, 2))
    assert sum(e.concave for e in blind.edges) == 2 and sum(e.convex for e in blind.edges) == 14      # the floor; the rim and the box
    cavity = m.box(4, 4, 4) - m.box(1, 1, 1, origin=(1, 1, 1))
    assert sum(e.concave for e in cavity.edges) == 12
    for t in (blind.translate(1, 2, 3).mirror((1, 0, 0)), blind.rotate(1., (1, 1, 0)), blind.scale(1e-3), blind.scale(1e3)):
        assert sum(e.concave for e in t.edges) == 2


def test_no_side_without_a_solid_or_at_a_shared_face():
    m = sc.Model()
    assert not any(e.concave or e.convex for e in (m.rect(1, 1) | m.rect(1, 1, normal=(1, 0, 0))).edges)
    two = m.box(1, 1, 1) | m.box(1, 1, 1, origin=(1, 0, 0))
    assert sum(e.convex for e in two.edges) == 16 and not any(e.concave for e in two.edges)      # the four edges around the wall have three faces


def test_an_empty_selection_says_what_there_is():
    m = sc.Model()
    s = m.box(4, 4, 1) + m.cylinder(1, 3, origin=(2, 2, 0))
    with pytest.raises(ValueError, match=r"false for all \d+ edges \(14 line, 4 circle; 2 concave\)"):
        s.fillet(.1, lambda e: e.angle < 0)


def test_strip_of_an_open_wire():
    m = sc.Model(t=.2, r=1., L=4.)
    w = m.polyline([(0, 0, 0), (m["L"], 0, 0), (m["L"], 3, 0), (0, 3, 0)]).fillet_corners(m["r"])
    for side, k in (("mid", 0), ("left", -1), ("right", 1)):      # two left turns: the right side is the longer one
        s = w.thicken(m["t"], side)
        assert abs(s.area - .2 * (w.length + k * math.pi * .1)) < 1e-12
        for h in (dict(t=1e-4), dict(r=1e-4), dict(L=1e-4)):
            assert np.allclose(*slopes(s, **h), rtol=1e-6)
    sharp = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0)]).thicken(.2)
    assert abs(sharp.area - .2 * 7) < 1e-12
    s = w.thicken(m["t"]).extrude((0, 0, 5))
    assert not s.check() and abs(s.volume - 5 * .2 * w.length) < 1e-11
    assert abs(m.line((0, 0, 0), (0, 0, 5)).thicken(.5, normal=(0, 1, 0)).area - 2.5) < 1e-12


def test_strip_of_a_closed_wire():
    m = sc.Model(t=.2)
    c = m.circle(2, (0, 0, 0))
    for side, a, b in (("inside", 2, 1.8), ("mid", 2.1, 1.9), ("outside", 2.2, 2)):
        assert abs(c.thicken(m["t"], side).area - math.pi * (a * a - b * b)) < 1e-11
    assert abs(m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0)], closed=True).thicken(.2, "inside").area - (12 - 3.6 * 2.6)) < 1e-12


def test_strip_refusals():
    m = sc.Model()
    w = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0)])
    for f, text in ((lambda: w.thicken(.1, "above"), "side of a wire"), (lambda: w.thicken(.1, "inside"), "wire is open"), (lambda: m.circle(1, (0, 0, 0)).thicken(.1, "left"), "wire is closed"),
                    (lambda: m.spline([(0, 0, 0), (1, 1, 0), (2, 0, 0)]).thicken(5.), "more tightly"), (lambda: m.rect(1, 1).thicken(.1, normal=(0, 0, 1)), "only for wires"),
                    (lambda: m.wire(w, m.line((4, 0, 0), (8, 0, 0))).thicken(.1), r"3 edges meet at \(4, 0, 0\)")):
        with pytest.raises(ValueError, match=text):
            f()


def test_bar_and_tube_along_a_path():
    m = sc.Model(R=4., r=.2)
    h = m.sweep(m["r"], m.helix(m["R"], pitch=1.5, turns=3), frame="frenet")
    assert abs(h.volume / (math.pi * .04 * 3 * math.hypot(8 * math.pi, 1.5)) - 1) < 1e-9      # Pappus: the section is normal to the path
    assert np.allclose(*slopes(h, R=1e-4), rtol=1e-6) and np.allclose(*slopes(h, r=1e-4), rtol=1e-6)
    bend = m.sweep((3, 2.5), m.arc(10, 0, math.pi / 2, (0, 0, 0)))
    assert abs(bend.volume / (math.pi * (9 - 6.25) * 5 * math.pi) - 1) < 1e-12 and not bend.check()
    ring = m.sweep(1, m.circle(5, (0, 0, 0)))
    assert abs(ring.volume / (2 * math.pi**2 * 5) - 1) < 1e-12
    with pytest.raises(ValueError, match="inner radius 3 of the tube must be smaller"):
        m.sweep((2, 3), m.line((0, 0, 0), (0, 0, 1)))
    with pytest.raises(ValueError, match="positive"):
        m.sweep(-1, m.line((0, 0, 0), (0, 0, 1)))


def test_draft_from_a_tagged_face():
    m = sc.Model(H=4.)
    b, k = m.box(4, 4, m["H"]), math.tan(.1)
    x, w = np.polynomial.legendre.leggauss(3)
    exact = sum(2 * w * (4 - 2 * k * (2 + 2 * x))**2)
    walls = lambda f: abs(f.normal[2]) < .1  # noqa: E731
    for plane, zero in (("zmin", 0), ("zmax", 4), (lambda f: f.normal[2] < -.9, 0)):
        s = b.draft(.1, walls, plane)
        assert abs(s.volume - exact) < 1e-11
        assert np.allclose(np.ptp([v.point for v in s.vertices if abs(v.point[2] - zero) < 1e-9], axis=0)[:2], 4)      # the section that stays
        assert np.allclose(*slopes(s, H=1e-4), rtol=1e-7)
    with pytest.raises(ValueError, match="6 faces that are not in one plane"):
        b.draft(.1, "xmin", lambda f: True)


def test_threaded_nut():
    """The flank of a thread passes the lines of the bore once in every turn; the volume of a screw motion is that of its axial section, by Pappus."""
    m = sc.Model(D=18.)
    p, h, r1 = 1.75, 10.8, 6 - 5 / 8 * 1.75 * math.sqrt(3) / 2
    a = .2 * math.tan(math.pi / 6)
    tooth = m.polygon([(r1 - .2, 0, -3 / 8 * p - a), (6, 0, -p / 16), (6, 0, p / 16), (r1 - .2, 0, 3 / 8 * p + a)]).translate(0, 0, -p)
    nut = m.cylinder(m["D"] / 2, h) - m.cylinder(r1, h) - m.sweep(tooth, m.helix(6, pitch=p, turns=8).translate(0, 0, -p), frame=(0, 0, 1))
    x, w = np.polynomial.legendre.leggauss(6)
    r = r1 + (6 - r1) * (x + 1) / 2
    groove = 2 * math.pi / p * float(np.sum(w * (6 - r1) / 2 * r * (p / 8 + 2 * (6 - r) * math.tan(math.pi / 6))))
    assert abs(nut.volume / ((math.pi * (81 - r1**2) - groove) * h) - 1) < 1e-10
    assert not nut.check()
    assert abs(nut.measure()["d_measure"][0] / (math.pi * 9 * h) - 1) < 1e-10


def test_mitred_thin_tube():
    m = sc.Model(t=.02)
    path = m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0)])
    for t in (.05, .02, .004):      # the coarse triangles of thin walls cross, the walls do not
        s = m.sweep((.1, .1 - m["t"]), path).rebuild(t=t)
        assert abs(s.volume / (math.pi * (.01 - (.1 - t)**2) * 2) - 1) < 1e-12 and not s.check()
    with pytest.raises(ValueError, match="crosses itself"):
        m.sweep((.1, .08), m.polyline([(0, 0, 0), (1, 0, 0), (1, 1, 0), (.5, 1, 0), (.5, -1, 0)]))


def test_parts_of_the_examples_page(tmp_path):
    """doc/source/five_parts.rst: derivatives against rebuilt parts, and STEP files read back; the page itself compares the volumes with formulas."""
    import contextlib
    import doctest
    import io
    page, made = Path(__file__).parents[1] / "doc" / "source" / "five_parts.rst", {}
    with contextlib.redirect_stdout(io.StringIO()):
        for e in doctest.DocTestParser().get_examples(page.read_text(encoding="utf-8")):
            if "mesh" not in e.source:
                exec(e.source, made)
    for name, k in (("crank", "r"), ("safe", "t"), ("nut", "s"), ("frame", "floor"), ("girder", "t")):
        s = made[name]
        assert np.allclose(*slopes(s, **{k: 1e-3 * s.model[k].value}), rtol=1e-5), name
        s.export(str(tmp_path / "part.step"))
        back = sc.read_step(str(tmp_path / "part.step"))
        assert abs(back.volume / s.volume - 1) < 1e-8 and len(back.solids) == 1, name
