"""Wrong results without a word: last review before the freeze (audit8)."""
import warnings
import numpy as np
import pytest
import structcad as sc
from math import cos, pi, sin
from test_curves import check


def oval(m, z, n=9, turn=.3):
    """Closed spline whose points move unevenly with a and b, and with no symmetry: the parameters of its points and the places of its joints move too."""
    return m.spline([(m["a"] * cos(2 * pi * i / n + turn), m["b"] * sin(2 * pi * i / n + turn), z) for i in range(n)], closed=True)


@pytest.mark.parametrize("case", ["rectangle", "ruled", "triangle", "circles", "open", "part"])
def test_derivative_of_a_loft_that_divides_a_spline(case):
    """The place where a spline was divided kept the knots of today in its derivative: up to 1 % wrong, for splines with points that move unevenly."""
    m = sc.Model(a=1.3, b=.8)
    row = lambda: m.spline([(-1.2, 0, 2), (-.4, m["a"], 2), (.5, m["b"], 2), (.9, .2, 2), (1.4, .1, 2)])
    s = {"rectangle": lambda: m.loft([m.rect(1, .7, center=(0, 0, 0)).outline(), oval(m, 2)]),
         "ruled": lambda: m.loft([m.rect(1, .7, center=(0, 0, 0)).outline(), oval(m, 2)], ruled=True),
         "triangle": lambda: m.loft([m.polyline([(1, 0, 0), (-.5, .8, 0), (-.5, -.8, 0)], closed=True), oval(m, 2)]),
         "circles": lambda: m.loft([m.circle(1), oval(m, 2), m.circle(1, (0, 0, 4))]),
         "open": lambda: m.loft([m.polyline([(-1, 0, 0), (0, .4, 0), (1.5, 0, 0)]), row()], solid=False),
         "part": lambda: m.loft([m.polyline([(-1, 0, 0), (0, .4, 0), (.8, .1, 0), (1.5, 0, 0)]), row().trim(.17, .23)], solid=False)}[case]()
    check(s, 1e-7)


@pytest.mark.parametrize("n", [7, 8])
def test_fill_with_curvature_and_eight_corners(n):
    """8 corners are promised for continuity 2 and always ended in "fill: singular system": 24 conditions for 23 freedoms."""
    m = sc.Model(r=.5)
    a = [2 * pi * (i + .1 * sin(3. * i)) / n for i in range(n)]
    s = (m.sphere(1.1).sheet() - m.polygon([(m["r"] * cos(x), m["r"] * sin(x), 0) for x in a]).extrude(3)).fill_hole(continuity=2)
    assert s.info["position"] < 1e-9 and s.info["angle"] < 1e-7 and s.info["curvature"] < 1e-6 and not s.check()
    assert s.volume == pytest.approx(4 * pi / 3 * 1.1**3, rel=3e-4)
    check(s, 1e-7)


def test_step_keeps_the_poles_of_a_sphere_away_from_its_edges(tmp_path):
    """OCCT fits curves to the edges of a sphere that are neither parallels nor meridians; with an edge 0.05 radii beside a pole it read a volume that was wrong by 7e-5."""
    import re
    m = sc.Model()
    for s in (m.sphere(2) & m.box(3, 3, 3, origin=(.2, -.4, .1)), m.sphere(2) & m.box(3, 3, 3, origin=(-.1, .2, .4))):
        s.export(str(tmp_path / "s.step"))
        T = open(tmp_path / "s.step").read()
        row = lambda k: re.search(rf"^{k}=\w+\('[^']*',(.*)\);", T, re.M).group(1)
        z = np.array([float(x) for x in row(row(re.search(r"SPHERICAL_SURFACE\('[^']*',(#\d+)", T).group(1)).split(",")[1]).strip("()").split(",")])
        ball, = [f for f in s.faces if f.type == "sphere"]
        for e in ball.edges:
            P = np.array([e.point_at(t) for t in np.linspace(0, 1, 33)]) / 2
            assert np.ptp(P @ z) < 1e-9 or np.linalg.norm(np.cross(P, z), axis=1).min() > .3


def test_counterbore_into_an_open_slot_is_no_fault():
    """A counterbore that opens into a slot was said to break out of the side of the part when the slot itself runs out of it."""
    m = sc.Model()
    b = m.box(100, 60, 10) - m.box(100, 12, 20, origin=(50, 24, 5))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        b.hole(3, (48, 30, 10), counterbore=(5.4, 4))
    with pytest.warns(UserWarning, match="breaks out of the side"):
        b.hole(3, (5, 30, 10), counterbore=(5.4, 4))


def test_closed_grids_are_refused_when_they_are_given():
    """A grid that closes or ends in one point gave a sheet, and every later call ended in "cdt: duplicate point in its chart" or wrote an edge without length."""
    m = sc.Model(r=2.)
    a = np.linspace(0, 2 * pi, 25)
    tube = [[(m["r"] * cos(x), m["r"] * sin(x), z) for z in np.linspace(0, 1.5, 5)] for x in a]
    ball = [[(m["r"] * cos(x) * cos(b), m["r"] * sin(x) * cos(b), m["r"] * sin(b)) for b in np.linspace(0, pi / 2, 9)] for x in a[:7]]
    leaf = [[(0, 0, 0), (1, 0, 1), (2, 0, 0)], [(0, 1, 0), (1, 1, 1), (2, 1, 0)], [(0, 2, 0), (1, 1, 3), (0, 0, 0)]]
    for make in (m.surface_through, lambda p: m.approximate_surface(p, tol=1e-3), lambda p: m.nurbs_face(p, 2)):
        for grid, words in ((tube, "first and the last row"), ([list(r) for r in zip(*tube)], "first and the last column"), (ball, "single point"), (leaf, "same place")):
            with pytest.raises(ValueError, match=words):
                make(grid)
    s = m.surface_through(tube[:13]).fuse(m.surface_through(tube[12:]))      # as the message says
    assert s.area == pytest.approx(6 * pi, rel=1e-4) and not s.check() and len(s.outline().edges) == 4
