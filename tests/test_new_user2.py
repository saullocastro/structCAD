"""What a second new user met with other parts: two grooves in one bore, the edge between two tagged faces, a gusset with a flat top, the foot of the boss of a lever, and sheets of revolution with normals on both sides."""
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).parents[1]
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "verification" / "blends")]
import structcad as sc  # noqa: E402
from rolled import volume as rolled_volume  # noqa: E402


def slope(s, k, h):
    v = s.model[k].value
    a, b = (s.rebuild(**{k: v + d}).volume for d in (h, -h))
    return s.measure()["d_measure"][s.model.names.index(k)], (a - b) / 2 / h


def test_two_grooves_in_one_bore():
    m = sc.Model(z=40.)
    s = m.cylinder(20, 60) - m.cylinder(10, 60).tag("bore")
    s = s.ring_groove("bore", (0, 0, 20), width=3, depth=2).ring_groove("bore", (0, 0, m["z"]), width=3, depth=2)
    V = math.pi * (300 * 60 - 2 * 3 * 44)
    assert abs(s.volume / V - 1) < 1e-13 and abs(s.rebuild(z=45.).volume / V - 1) < 1e-13 and not s.check()
    with pytest.raises(ValueError, match=r"3 are selected: radius 10 from \(0, 0, 0\) to \(0, 0, 18.5\).*at=\(x, y, z\)"):
        s.ring_groove("bore", width=3, depth=2)
    with pytest.raises(ValueError, match=r"at=\(0, 0, 20\) is beside none"):          # in the first groove
        s.ring_groove("bore", (0, 0, 20), width=2, depth=1)
    two = m.box(60, 20, 5) + m.cylinder(6, 40, origin=(15, 10, 0)).tag("pin") + m.cylinder(6, 40, origin=(45, 10, 0)).tag("pin")
    one = two.keyway("pin", 20, (51, 10, 25), direction=(1, 0, 0))                    # the pin beside the point
    assert one.solids and all(f.centroid[0] > 45 for f in one.faces_with("keyway"))


def test_edges_between_two_tags():
    m = sc.Model()
    b = m.box(80, 60, 2)
    s = b.chamfer(.5, "zmax & ymax")
    assert abs(b.volume - s.volume - .125 * 80) < 1e-10
    assert b.fillet({"zmax & ymax": .5, "zmin&ymin": .3}).volume == pytest.approx(b.volume - (1 - math.pi / 4) * (.25 + .09) * 80, rel=1e-12)
    assert len(b.flange("zmax & ymax", 30, 3).flange("tip", 10, 3).faces) == 14
    with pytest.raises(ValueError, match="no edge belongs to both of the tags 'zmax & zmin'$"):
        b.fillet(.1, "zmax & zmin")
    with pytest.raises(ValueError, match="nothing has the tag 'top'"):
        b.fillet(.1, "zmax & top")
    with pytest.raises(ValueError, match='No edge has a tag of its own.*"zmax & ymax"'):
        b.fillet(.1, lambda e: "zmax" in e.tags)
    c = m.box(1, 1, 1).tag("a & b")                                                   # a name that somebody gave comes first
    assert len(c.fillet(.1, "a & b").faces_with("fillet")) == len(c.fillet(.1).faces_with("fillet"))


def test_gusset_with_a_flat_top():
    m = sc.Model(h=180., t=12.)
    s = m.box(200, 100, 30, origin=(0, -50, 0)) + m.box(15, 100, 300, origin=(0, -50, 0))
    profile = m.polyline([(15, 0, m["h"]), (45, 0, m["h"]), (100, 0, 50), (100, 0, 30)])
    for d in ((-1, 0, 0), (0, 0, -1), (-1, 0, -1)):                                   # along the first line, along the last, along none
        g = s.rib(profile, m["t"], d)
        assert abs(g.volume - s.volume - 12 * (85 * 20 + 130 * (30 + 85) / 2)) < 1e-6 and len(g.solids) == 1 and not g.check()
        assert np.allclose(*slope(g, "h", 1e-2), rtol=1e-8)
    with pytest.raises(ValueError, match="one plane"):
        s.rib(m.line((15, 0, 100), (60, 0, 100)), 12, (-1, 0, 0))


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_foot_of_a_lever(k):
    m = sc.Model(R=20. * k, r=3. * k)
    q, L = 14 * k, 170 * k
    s = (m["R"] - q) / L
    c = sc.sqrt(1 - s * s)
    arm = m.polygon([(m["R"] * s, -m["R"] * c, 5 * k), (L + q * s, -q * c, 5 * k), (L + q * s, q * c, 5 * k), (m["R"] * s, m["R"] * c, 5 * k)]).extrude((0, 0, 12 * k))
    b = m.fuse(arm, m.cylinder(m["R"], 22 * k), m.cylinder(q, 22 * k, origin=(L, 0, 0)))
    f = b.fillet(m["r"], lambda e: e.concave)
    a = math.asin(6 / 170)
    # rolled_volume: a full circle that touches one side; without the part of the ring beyond the two ends of the foot. Two feet at each boss
    foot = lambda R, half: 2 * (rolled_volume(R, R, 3.) - 2 * (math.pi - half) * ((1 - math.pi / 4) * 9 * R + 27 * (5 / 6 - math.pi / 4)))
    assert abs((f.volume - b.volume) / k**3 / (foot(20., math.pi / 2 - a) + foot(14., math.pi / 2 + a)) - 1) < 1e-8
    assert len(f.solids) == 1 and not f.check()
    if k == 1:
        for name in ("R", "r"):
            assert np.allclose(*slope(f, name, 2e-3), rtol=1e-6)
        assert f.mesh(6.).quality()["tet4"]["inverted"] == 0


def test_foot_of_a_boss_as_wide_as_its_strip():
    m = sc.Model(r=3.)
    boss = m.cylinder(20, 30)
    full, half = m.box(100, 40, 10, origin=(-50, -20, 0)) + boss, m.box(50, 40, 10, origin=(0, -20, 0)) + boss
    a, b = (s.fillet(m["r"], lambda e: e.concave) for s in (full, half))
    assert abs((a.volume - full.volume) / (b.volume - half.volume) - 2) < 1e-9 and not a.check() and not b.check()
    with pytest.raises(ValueError, match="too large"):
        half.fillet(20.5, lambda e: e.concave)


def test_normals_of_a_sheet_from_a_wire():
    m = sc.Model()
    vessel = m.wire(m.line((0, 0, 0), (50, 0, 0)), m.line((50, 0, 0), (50, 0, 80)), m.arc3((50, 0, 80), (35, 0, 115), (0, 0, 130)))
    frame = m.polyline([(1920, 0, 25), (1920, 0, 0), (2000, 0, 0), (2000, 0, 25)])
    wave = m.wire(m.arc3((0, 0, 0), (10, 10, 0), (20, 0, 0)), m.arc3((40, 0, 0), (30, -10, 0), (20, 0, 0)))       # two arcs that run against each other
    for s in (vessel.revolve(), vessel.revolve(1.), frame.revolve(.2), wave.extrude((0, 0, 9)), wave.revolve(1., axis=(1, 0, 0), origin=(0, 30, 0))):
        assert not s.check()
    s = vessel.revolve()
    side = [np.dot(f.normal, np.array(f.point) - (0, 0, 60)) > 0 for f in s.faces]
    assert all(side) or not any(side)


def test_legs_of_a_spring():
    m = sc.Model(R=12., p=5., d=3.)
    h = m.helix(m["R"], pitch=m["p"], turns=4)
    s = m.sweep(m["d"] / 2, h.extend(40, 30))
    assert abs(s.volume / (math.pi * 2.25 * (70 + 4 * math.hypot(24 * math.pi, 5))) - 1) < 1e-10 and not s.check()      # Pappus
    for k in ("R", "p", "d"):
        assert np.allclose(*slope(s, k, 1e-3), rtol=1e-7)
    e, x = h.edges[0], np.array(h.edges[0].point_at(0))
    leg = m.line(tuple(x - 40 * np.array(e.tangent_at(0))), tuple(x))                 # numbers: right for one radius only
    with pytest.raises(ValueError, match=r"only for the current value of parameter [Rp]: any change opens a kink"):
        m.sweep(1.5, m.wire(leg, h))
    with pytest.raises(ValueError, match="not planar"):
        h.extend(end=m.line((50, -99, 20), (50, 99, 20)))


def test_a_rib_that_only_touches_a_boss():
    m = sc.Model()
    s = m.fuse(m.box(100, 60, 5), m.box(8, 60, 40), m.cylinder(12, 20, origin=(65, 30, 0)))
    rib = lambda end: s.rib(m.polyline([(8, 30, 35), (end, 30, 12)]), 5, (0, 0, -1))
    with pytest.warns(UserWarning, match=r"only along a line at \(53, 30, .*reach into the body"):
        rib(53)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert not rib(55).fillet(2, lambda e: e.concave).check()


def test_the_hint_about_tags_is_for_rules_with_tags():
    b = sc.Model().box(1, 1, 1)
    with pytest.raises(ValueError) as e:
        b.fillet(.1, lambda e: e.length > 5)
    assert "tag" not in str(e.value) and "false for all 12 edges" in str(e.value)
