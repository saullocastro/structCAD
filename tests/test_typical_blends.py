"""Requests that structural parts need often, from verification/blends/typical.py, and the features behind them: merged seams, several radii in one call, ends of blends at
corners of any number of edges, partly blended and chamfered corners, shells that open at a blend, parting lines with corners. The reference volumes are closed formulas
or sums over vertical rays (verification/blends/roof_rays.py)."""
import sys
import warnings
from math import cos, pi, sin, tan
from pathlib import Path
import numpy as np
import pytest
import structcad as sc
from test_fillet import rebuild_check
from test_mesh import gradcheck
sys.path.insert(0, str(Path(__file__).parents[1] / "verification" / "blends"))
import typical  # noqa: E402
import typical_sc  # noqa: E402

Z = (0, 0, 1)
upright = lambda e: abs(e.tangent[2]) > .9 * np.linalg.norm(e.tangent)
level = lambda z: lambda e: abs(e.midpoint[2] - z) < 1e-9


def make(name, **new):
    c = typical.CASES[name]
    k = typical_sc.K(sc.Model(**{**c["p"], **new}))
    return c["make"](k, **{a: k.m[a] for a in c["p"]})


def derivatives_check(name, s, h=1e-3):
    for d, (a, x) in zip(s.measure()["d_measure"], typical.CASES[name]["p"].items()):
        assert d == pytest.approx((make(name, **{a: x + h * x}).volume - make(name, **{a: x - h * x}).volume) / (2 * h * x), rel=1e-5, abs=1e-9 * s.volume), a


@pytest.mark.parametrize("name", ["bent_sheet_one_side", "draft_sloped_line", "draft_both_sides"])
def test_formula(name):
    s = make(name)
    assert s.volume == pytest.approx(typical.exact[name](**typical.CASES[name]["p"]), rel=1e-13) and not s.check()
    derivatives_check(name, s)


@pytest.mark.parametrize("name", ["pocket_two_levels_flush", "bracket_gusset", "ribs_crossing", "panel_curved_skin", "boss_half_in_wall", "corner_three_radii", "corner_four", "corner_six_two_radii",
                                  "corner_four_two_chamfered"])
def test_derivatives(name):
    """No closed formula: the solid is in order, no edge holds only now, and the exact derivatives are those of rebuilds."""
    s = make(name)
    assert not s.check() and not s.degenerate_parameters()
    derivatives_check(name, s)


@pytest.mark.parametrize("name, volume", [("corner_four_one", 191966.8363), ("corner_four_two_adjacent", 191934.9852), ("corner_four_two_opposite", 191936.5021),
                                          ("corner_four_three", 191904.8783), ("corner_five_three", 188599.8923)])
def test_partly_blended_tips(name, volume):
    s = make(name)
    assert s.volume == pytest.approx(volume, abs=3e-3) and not s.check()
    with warnings.catch_warnings():
        if "opposite" in name:                                          # the two blends cross at so small an angle that the check of the vertices warns
            warnings.simplefilter("ignore", sc.DegenerateTopologyWarning)
        derivatives_check(name, s)


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_scales(k):
    """The same tip, shell and draft in other units."""
    def parts(k):
        m = sc.Model(r=.1 * k, t=.05 * k, h=.2 * k)
        p = [(-k, -k, 0), (k, -k, 0), (1.2 * k, k, 0), (-k, k, 0)]
        tip = m.polyhedron(p + [(0, .1 * k, k)], [[3, 2, 1, 0], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])
        rising = [e for e in tip.edges if abs(e.midpoint[2] - k / 2) < 1e-9 * k]
        b = m.box(2 * k, 3 * k, 2 * k, origin=(-k, -1.5 * k, 0))
        line = m.polyline([(-3 * k, -3 * k, .5 * k), (0, -3 * k, .5 * k), (.4 * k, -3 * k, .5 * k + m["h"]), (3 * k, -3 * k, .5 * k + m["h"])]).extrude((0, 6 * k, 0))
        return [tip.fillet(m["r"], rising), tip.fillet(m["r"], rising[:2]), tip.chamfer(m["r"], rising[:2]), b.fillet(4 * m["r"], upright).shell(m["t"], "ymin"),
                b.draft(.1, lambda f: abs(f.normal[2]) < .5, line, direction=Z, other=.05)]
    for s, one in zip(parts(k), parts(1.)):
        assert s.volume == pytest.approx(one.volume * k**3, rel=1e-9) and not s.check()


def test_meshes():
    for name, h in (("corner_four", 12.), ("corner_four_two_adjacent", 12.), ("shell_open_through_blend", 8.), ("draft_sloped_line", 15.)):
        gradcheck(make(name).mesh(h))


def test_several_radii():
    """A dictionary gives the same as one call after the other where the blends do not touch, and the rule None takes the edges that are left."""
    m = sc.Model(a=.4, b=.1)
    b = m.box(4, 3, 2)
    s = b.fillet({upright: m["a"], level(2): m["b"]})
    A = lambda w: (4 - 2 * w) * (3 - 2 * w) - (4 - pi) * (.4 - w)**2
    # the sections of the rounded rim shrink by w = b - sqrt(b^2 - x^2)
    from scipy.integrate import quad
    assert s.volume == pytest.approx(A(0) * 1.9 + quad(lambda q: A(.1 * (1 - cos(q))) * .1 * cos(q), 0, pi / 2, epsabs=1e-14)[0], rel=1e-12)
    rebuild_check(s)
    assert b.fillet({upright: m["a"], None: m["b"]}).volume < s.volume
    assert b.fillet({None: m["a"]}).volume == pytest.approx(b.fillet(m["a"]).volume, rel=1e-13)
    e = [q for q in b.edges if upright(q)]
    assert b.fillet({tuple(e[:2]): m["a"], tuple(e[2:]): m["b"]}).volume == pytest.approx(24 - 2 * 2 * (1 - pi / 4) * (.16 + .01), rel=1e-13)
    for bad in (lambda: b.fillet({upright: m["a"]}, upright), lambda: b.fillet({upright: 0.}), lambda: b.fillet({(lambda e: False): .1})):
        with pytest.raises(ValueError):
            bad()


def test_seams_next_to_blends():
    """Two boxes side by side leave a seam on their common face. The blend over it is that of the box in one piece, and a seam far from the blend stays."""
    m = sc.Model(r=.2, x=1.)
    one = m.box(3, 2, 1)
    two = m.box(m["x"], 2, 1) + m.box(3 - m["x"], 2, 1, origin=(m["x"], 0, 0))
    top = lambda e: abs(e.midpoint[2] - 1) < 1e-9 and (abs(e.midpoint[1]) < 1e-9 or abs(e.midpoint[1] - 2) < 1e-9 or abs(e.midpoint[0] - 1.5) > 1.4)
    for f in (lambda s: s.fillet(m["r"], top), lambda s: s.chamfer(m["r"], top)):
        assert f(two).volume == pytest.approx(f(one).volume, rel=1e-13)
        assert f(two).measure()["d_measure"][1] == pytest.approx(0, abs=1e-12)


def test_shell_opened_at_blends():
    """Closed cavity and the strips in front of it: the opening ends where the blend starts."""
    m = sc.Model(R=.8, t=.2)
    b = m.box(8, 5, 3).fillet(m["R"], upright)
    A = lambda a, c, r: a * c - (4 - pi) * r * r
    V, strip = A(8, 5, .8) * 3, (8 - 1.6) * .2
    front, back, top = lambda f: f.normal[1] < -.99999, lambda f: f.normal[1] > .99999, lambda f: f.normal[2] > .9
    for s, v in ((b.shell(m["t"], front), V - (A(7.6, 4.6, .6) + strip) * 2.6), (b.shell(m["t"], lambda f: front(f) or back(f)), V - (A(7.6, 4.6, .6) + 2 * strip) * 2.6),
                 (b.shell(m["t"], lambda f: front(f) or top(f)), V - (A(7.6, 4.6, .6) + strip) * 2.8), (b.shell(m["t"], front, outward=True), A(8.4, 5.4, 1.) * 3.4 - V - strip * 3),
                 (b.shell({top: .1, None: m["t"]}, front), V - (A(7.6, 4.6, .6) + strip) * 2.7)):
        assert not s.check() and s.volume == pytest.approx(v, rel=1e-13)
        rebuild_check(s)
    R, r, t = 2., .6, .2
    c = m.cylinder(R, 5).fillet(r, level(5))
    solid = lambda R, r, h: pi * R * R * (h - r) + pi * (R - r)**2 * r + pi * pi * (R - r) * r * r / 2 + 2 / 3 * pi * r**3
    wall = solid(R, r, 5) - solid(R - t, r - t, 5 - 2 * t)
    assert c.shell(t, top).volume == pytest.approx(wall - pi * (R - r)**2 * t, rel=1e-10)
    assert c.shell(t, lambda f: f.type == "cylinder").volume == pytest.approx(wall - pi * (R * R - (R - t)**2) * (5 - r - t), rel=1e-10)


def test_parting_line_with_corners():
    """Fillets, cylinders and a corner exactly on a seam; one angle and two; the walls keep the slope of the angle."""
    m = sc.Model(a=.1, b=.07, h=.2, x=0.)
    line = lambda h: m.polyline([(-3, -3, .5), (m["x"], -3, .5), (m["x"] + .3, -3, .5 + h), (3, -3, .5 + h)]).extrude((0, 6, 0))
    side = lambda f: abs(f.normal[2]) < .1
    box = m.box(2, 3, 2, origin=(-1, -1.5, 0))
    for b in (box, box.fillet(.4, upright), m.cylinder(1, 2)):
        for h in (m["h"], -m["h"]):
            for other in (None, m["b"], 0.):
                s = b.draft(m["a"], side, line(h), direction=Z, other=other)
                assert not s.check() and not s.degenerate_parameters()
                if (h.value > 0) == (other is None):
                    rebuild_check(s, h=1e-5, rel=1e-5)
    for f in b.draft(m["a"], side, line(m["h"]), direction=Z).faces:
        assert min(abs(f.normal[2] - q) for q in (1, -1, sin(.1))) < 1e-9
    with pytest.raises(ValueError, match="runs along the direction"):
        box.draft(.1, side, m.polyline([(-3, -3, .5), (0, -3, .5), (0, -3, .7), (3, -3, .7)]).extrude((0, 6, 0)), direction=Z)
    with pytest.raises(ValueError, match="angle zero"):
        box.draft(m["x"], side, line(m["h"]), direction=Z)


def test_no_blend_hangs_over_a_border():
    """A foot of a boss that reaches past the side of the plate, and a corner with a sharp third edge, had undersides in the air. The first is made since the ball rolls on over the edge
    (tests/test_blends9.py). The second is refused, and the ways that the message names give a clean part."""
    c = typical.CASES["boss_tangent_to_side"]
    s = c["make"](typical_sc.K(sc.Model(**c["p"])), **c["p"])
    assert not s.check() and not any(f.type == "plane" and f.normal[2] < 0 and f.centroid[2] > 1 for f in s.faces)
    for name in ("step_convex_concave",):
        c = typical.CASES[name]
        with pytest.raises(ValueError, match="leaves the neighbouring face|use several steps"):
            c["make"](typical_sc.K(sc.Model(**c["p"])), **c["p"])
    concave, convex, third = [(60, 30, 20), (40, 30, 30)], [(60, 30, 40)], [(40, 15, 40)]
    volume = []
    for steps in ([concave + convex + third], [concave, convex]):
        k = typical_sc.K(sc.Model())
        s = k.cut(k.box(0, 0, 0, 80, 50, 40), k.box(40, -1, 20, 90, 30, 50))
        for q in steps:
            s = k.fillet(s, (4., q))
        assert not s.check() and all(f.tags for f in s.faces if f.type == "plane")
        volume.append(s.volume)
    assert volume[0] == pytest.approx(volume[1], rel=1e-9)
