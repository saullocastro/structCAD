"""Results that were wrong without a message (audit3): shapes built to break what the shortcuts of the kernel take for granted."""
import math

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


def test_a_dimension_that_loses_a_cavity():
    """It judges its result by the defects that check() finds."""
    m = sc.Model()
    b = m.box(10, 10, 10) - m.sphere(.2, (9, 5, 5))
    assert abs(b.dimension(9.5, on(0, 0), on(0, 10)).volume - (950 - 4 / 3 * math.pi * .008)) < 1e-9
    with pytest.raises(ValueError, match="lost cavity"):
        b.dimension(8, on(0, 0), on(0, 10))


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


@pytest.mark.parametrize("s", [1e-3, 1, 1e3])
def test_a_draft_that_passes_features(s):
    """No face crosses another one where a wall moves over a boss, and a small hole that it cuts lies between the points that were tried."""
    m = sc.Model()
    b = m.box(4 * s, 4 * s, 4 * s)
    wall, plane = on(0, 4 * s), ((0, 0, 0), (0, 0, 1))
    boss = b + m.cylinder(.2 * s, s, origin=(3.7 * s, 2 * s, 4 * s))
    hole = lambda h, x=3.7: b - m.cylinder(.1 * s, h * s, origin=(x * s, 2 * s, 0))
    with pytest.raises(ValueError, match="passes over"):
        boss.draft(.3, wall, plane)
    with pytest.raises(ValueError, match="runs into"):
        hole(1.2).draft(.3, wall, plane)
    cavity = lambda a: b - m.box(.16 * s, .16 * s, .16 * s, origin=((4 - a) * s, s, 1.8 * s))
    for a in (.366, .44, .556):                                      # the wall takes an edge of it, a half, all but an edge
        with pytest.raises(ValueError, match="runs into"):
            cavity(a).draft(.2, wall, plane)
    assert len(cavity(.36).draft(.2, wall, plane).faces) == 6 and len(cavity(.56).draft(.2, wall, plane).faces) == 12
    full = 64 - 4 * 8 * math.tan(.3)
    assert abs(hole(.5).draft(.3, wall, plane).volume / s ** 3 - (full - math.pi * .01 * .5)) < 1e-9
    assert abs(boss.draft(-.3, wall, plane).volume / s ** 3 - (64 + 32 * math.tan(.3) + math.pi * .04)) < 1e-9


def test_a_draft_into_another_solid():
    m = sc.Model()
    plane = ((0, 0, 0), (0, 0, 1))
    a = m.box(1, 1, 1)
    with pytest.raises(ValueError, match="another solid"):
        m.collect(a, m.box(1, 1, 1, origin=(1.05, 0, 0))).draft(-.2, on(0, 1), plane)
    pair = m.collect(a, m.box(1, 1, 1, origin=(1, 0, 0))).draft(.1, on(0, 0), plane)         # they touch, as in an assembly, and still do
    assert abs(pair.volume - (2 - math.tan(.1) / 2)) < 1e-12 and len(pair.solids) == 2


def test_outlines_outside_of_their_face():
    """A side moved past a hole or a boss next to it: the outline of the hole was left outside of the face, and check() did not see it."""
    m = sc.Model()
    b = m.box(4, 4, 4)
    for s in (b - m.cylinder(.1, 1.2, origin=(3.7, 2, 0)), b + m.cylinder(.2, 1, origin=(3.7, 2, 4))):
        assert abs(s.dimension(3.95, on(0, 0), on(0, 4)).volume - (s.volume - .8)) < 1e-9
        with pytest.raises(ValueError, match="loose outline"):
            s.dimension(3, on(0, 0), on(0, 4))
