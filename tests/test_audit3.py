"""Results that were wrong without a message (audit3): shapes built to break what the shortcuts of the kernel take for granted."""
import math
import re

import numpy as np
import pytest

import structcad as sc


def at(p):
    return lambda e: np.linalg.norm(np.array(e.point_at(0.5)) - p) < 1e-6 * max(1, np.linalg.norm(p))


def on(axis, x):
    return lambda f: abs(f.centroid[axis] - x) < 1e-9 * max(1, abs(x))


@pytest.mark.parametrize("s", [1e-3, 1, 1e3])
def test_a_cavity_in_the_material_that_is_removed(s):
    """Its shell touches no new face, so no search for crossing faces saw that it was left outside."""
    m = sc.Model()
    b = m.box(10 * s, 10 * s, 10 * s) - m.sphere(.2 * s, (9.5 * s, 5 * s, 9.5 * s)) - m.sphere(.2 * s, (5 * s, 5 * s, 5 * s))
    ball = 4 / 3 * math.pi * .2 ** 3
    c = b.chamfer(4 * s, at([10 * s, 5 * s, 10 * s]))
    assert abs(c.volume / s ** 3 - (920 - ball)) < 1e-9 and len(c.faces) == 9 and not c.check()
    c = b.fillet(6 * s, at([10 * s, 5 * s, 10 * s]))
    assert abs(c.volume / s ** 3 - (1000 - 36 * (1 - math.pi / 4) * 10 - ball)) < 1e-9
    d = b.draft(.2, on(0, 10 * s), ((0, 0, 0), (0, 0, 1)))
    assert abs(d.volume / s ** 3 - (1000 - 500 * math.tan(.2) - ball)) < 1e-9 and not d.check()
    o = b.offset({"xmax": -2 * s, None: 0})
    assert abs(o.volume / s ** 3 - (800 - ball)) < 1e-9 and not o.check()


def test_a_solid_in_the_material_that_is_added():
    """Two solids of one shape: the one that a blend, a draft or an offset of the other passes over was counted twice."""
    m = sc.Model()
    a = m.box(10, 10, 1) + m.box(1, 10, 10)
    b = m.collect(a, m.sphere(.2, (1.5, 5, 1.5)))
    for c in (b.chamfer(3, at([1, 5, 1])), a.chamfer(3, at([1, 5, 1]))):
        assert abs(c.volume - 235) < 1e-9 and len(c.solids) == 1
    b = m.collect(m.box(10, 10, 10), m.sphere(.2, (10.5, 5, 9)))
    d = b.draft(-.2, on(0, 10), ((0, 0, 0), (0, 0, 1)))
    assert abs(d.volume - (1000 + 500 * math.tan(.2))) < 1e-9 and len(d.solids) == 1
    # solids that were inside of others before stay as they were given
    b = m.collect(m.box(10, 10, 10), m.sphere(.2, (5, 5, 5))).chamfer(1, at([10, 5, 10]))
    assert len(b.solids) == 2


def test_check_finds_a_lost_cavity(tmp_path):
    """Files of other programs: the points of the cavity are moved, out of the solid and into another cavity."""
    m = sc.Model()
    b = m.box(10, 10, 10) - m.box(1, 1, 1, origin=(4.125, 4.125, 4.125)) - m.box(3, 3, 3, origin=(6, 6, 6))
    b.export(str(tmp_path / "a.step"))
    text = (tmp_path / "a.step").read_text()
    for move, lost in ((0, 0), (20, 1), (2.875, 1)):
        t = text
        for x in (4.125, 5.125):
            t = re.sub(r"(?<![\d.])%s0*(?=[,)])" % re.escape(str(x)), str(x + move), t)
        (tmp_path / "b.step").write_text(t)
        s = sc.read_step(str(tmp_path / "b.step"))
        assert [d.kind for d in s.check()] == ["lost cavity"] * lost, move
        if lost:
            assert abs(s.check()[0].value - 1) < 1e-9


def test_a_chamfer_that_reaches_the_axis():
    """Beyond the axis the radius of the cone is negative; its amount gave a cone that its own edges do not lie on (volume 71.63 for the hole)."""
    m = sc.Model()
    rim = lambda z: lambda e: abs(np.hypot(*(np.array(e.point_at(0.3)) - (3, 3, z))[:2]) - .3) < 1e-9 and abs(e.point_at(0.3)[2] - z) < 1e-9 and abs(e.point_at(0.5)[2] - z) < 1e-9
    hole = m.box(6, 6, 2) - m.cylinder(.3, 1.25, origin=(3, 3, 0))
    pin = m.box(6, 6, 2) + m.cylinder(.3, 1.25, origin=(3, 3, 2))
    tip = m.box(6, 6, 2) - m.cone(.5, .3, 1.25, origin=(3, 3, 0))
    for s, z in ((hole, 1.25), (pin, 3.25), (tip, 1.25)):
        for d in (.3, .31, .43, .59, .7):
            with pytest.raises(ValueError, match="too large"):
                s.chamfer(d, rim(z))
    ring = math.pi * .29 ** 2 * (.3 - .29 / 3)                       # Pappus: a triangle turned about the axis
    assert abs(hole.chamfer(.29, rim(1.25)).volume - (hole.volume + ring)) < 1e-9
    assert abs(pin.chamfer(.29, rim(3.25)).volume - (pin.volume - ring)) < 1e-9
