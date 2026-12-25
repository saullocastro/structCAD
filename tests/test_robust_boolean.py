"""Booleans that once failed or were wrong: vertices and seams close to a contact, contacts of higher order, walls within the tolerance, slivers, many shapes at once.

The cases in data/robust_boolean.json were found by the random searches in verification/robust and are checked in the same way: volumes by inclusion and exclusion,
and random points against closed forms."""
import json
import math
import os
import re
import sys
import warnings

import numpy as np
import pytest

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "verification", "robust"))
import chains  # noqa: E402
import fragments  # noqa: E402
import gaps  # noqa: E402
import rates  # noqa: E402
import run  # noqa: E402

import structcad as sc  # noqa: E402

with open(os.path.join(here, "data", "robust_boolean.json")) as _f:
    DATA = json.load(_f)
PARTS = 12


def _consistent(A, B, tol=1e-12):
    """Volumes of the four operations by inclusion and exclusion."""
    a, b = A.volume, B.volume
    i, u, c, d = (A & B).volume, (A + B).volume, (A - B).volume, (B - A).volume
    s = max(a, b)
    assert abs(i + u - a - b) < tol * s and abs(i + c - a) < tol * s and abs(i + d - b) < tol * s
    return i


@pytest.mark.parametrize("part", range(PARTS))
def test_pairs(part):
    K, bad = run.SC(None), []
    for c in DATA["pairs"][part::PARTS]:
        c = {k: {a: np.array(b) if a in "oq" else b for a, b in v.items()} if isinstance(v, dict) else np.array(v) if k == "near" else v for k, v in c.items()}
        r = run.case(K, c)
        if r["r"] not in ("ok", "inexact") or r["err"] > 1e-6:
            bad.append((c["seed"], r["r"], r.get("msg")))
    assert not bad


def test_fragments():
    assert not [(S, e) for S in DATA["fragments"] if (e := fragments.check(S))]


def test_thin_slab_with_a_bore_beside_its_face():
    m = sc.Model()
    A = m.sphere(1) & m.box(8, 8, 1, origin=(-4, -4, -.5))
    assert abs(A.volume - math.pi * (1 - 2 * .125 / 3)) < 1e-12
    _consistent(A, m.cylinder(.1, 3, axis=(1, 0, 0), origin=(0, 0, .1)))


def test_box_that_leaves_a_shallow_cap():
    m = sc.Model()
    A, B, h = m.sphere(1), m.box(4, 4, 4, origin=(-2, -2, -3.0001)), 1 - .9999
    s = A - B
    assert len(s.solids) == 1 and abs(s.volume / (math.pi * h * h * (3 - h) / 3) - 1) < 1e-9
    _consistent(A, B)


def test_fragment_keeps_free_points():
    m = sc.Model()
    f = m.fragment([m.box(1, 1, 1), m.point((3, 0, 0)), m.point((.5, .5, .5)), m.point((1, 1, 1))])
    P = np.array([v.point for v in f.vertices])
    assert all(np.linalg.norm(P - q, axis=1).min() < 1e-12 for q in ((3, 0, 0), (.5, .5, .5), (1, 1, 1))) and len(P) == 10


def test_side_of_a_point_on_the_axis_of_a_bore():
    """All walls are equally far away, and the top and the bottom of the box touch the bore."""
    m = sc.Model()
    s = m.box(1, 1, .5, origin=(.25, .25, .25)) - m.cylinder(.25, .75, origin=(0, .5, .5), axis=(1, 0, 0))
    assert [s.contains((x, .5, .5)) for x in (.25, .4, .6, .9)] == [-1, -1, -1, 1]


def test_straight_edge_beside_the_end_of_a_loft():
    """The face between them is 4e-3 wide, and both edges have the same chord in the chart of the loft."""
    m = sc.Model()
    A = m.loft([m.rect(x, y, origin=(0, 0, z), normal=(0, 0, 1)) for x, y, z in ((1, 1, 0), (1.25, .75, .75), (.75, 1.25, 1.5))])
    b = m.box(.5, .5, .75, origin=(.75, 0, .25))
    s = A - b.fillet(.125, b.edges[:4])
    assert s.contains((.1, .1, .1)) == 1 and s.contains((1., .2, .5)) == -1
    t = s.tessellate(.02)
    x, y = np.asarray(t.nodes), np.asarray(t.triangles)
    v = np.einsum("ij,ij->", x[y[:, 0]], np.cross(x[y[:, 1]], x[y[:, 2]])) / 6
    assert abs(v / s.volume - 1) < .02
    _consistent(s, m.cylinder(.25, 1.5, origin=(.25, 0, 0), axis=(0, 1, 0)), 1e-10)


@pytest.mark.parametrize("gap", [0, 1e-9, -1e-9, 1e-7, -1e-7, 1e-6, -1e-6, 1e-5, -1e-5, 1e-3, -1e-3])
def test_nearly_equal_cylinders(gap):
    """Coaxial cylinders of nearly one radius: exact, or an answer for one surface with an error of the volume between them."""
    m = sc.Model()
    A, B = m.cylinder(1, 2), m.cylinder(1 + gap, 2, origin=(0, 0, 1))
    i = (A & B).volume
    assert abs(i - math.pi * min(1, 1 + gap)**2) < (1e-12 if abs(gap) > 1e-5 or not gap else 4 * math.pi * abs(gap) * 1.01)
    d, u = (A - B).volume, (A + B).volume
    assert abs(d + i - A.volume) < 1e-12 + 14 * abs(gap) * (abs(gap) < 2e-5) and abs(u - d - B.volume) < 1e-12 + 14 * abs(gap) * (abs(gap) < 2e-5)


@pytest.mark.parametrize("tilt", [1e-9, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2])
def test_nearly_parallel_planes_and_axes(tilt):
    m = sc.Model()
    A = m.box(1, 1, 1)
    B = m.box(2, 2, 1, origin=(-.5, -.5, 0)).rotate(tilt, (0, 1, 0), (.5, .5, 0)).translate(0, 0, 1)
    assert abs(_consistent(A, B, 3 * tilt if tilt < 3e-5 else 1e-12) - math.tan(tilt) / 8) < (tilt if tilt < 3e-5 else 1e-12)
    C, D = m.cylinder(.5, 4, origin=(0, 0, -2)), m.cylinder(.5, 4, origin=(0, 0, -2)).rotate(tilt, (1, 0, 0))
    i = _consistent(C, D, 10 * tilt if tilt < 3e-5 else tilt**2 if tilt < 3e-4 else 1e-10)      # between the seams the surfaces are tilt**2 apart: less than the tolerance
    assert math.pi * (1 - 3 * tilt) < i + 1e-12 < math.pi * (1 + tilt)


@pytest.mark.parametrize("name, t, allow", [
    ("torus on tilted plane", 1e-8, 1e-10), ("torus in cylinder", -4e-7, 1e-6), ("cylinder in torus tube", 1e-8, 1e-6),
    ("box turned skew", 4e-7, 1e-6), ("box turned", 1e-4, 1e-8), ("box shifted", 1e-8, 1e-7), ("sphere larger", 1e-9, 1e-8), ("sphere larger", 1e-4, 1e-12), ("spheres shifted", 1e-4, 1e-10),
    ("cones shifted", 1e-4, 1e-12), ("cones tilted", 1e-5, 1e-4), ("cone and slope", 1e-5, 1e-6), ("tori radii", 1e-4, 1e-12), ("tori lifted", 1e-5, 1e-6), ("spheres touch", -1e-8, 1e-12),
    ("cylinders side by side", -1e-8, 1e-10), ("cylinder on plane tilted", 1e-6, 1e-8), ("sphere in cylinder", 1e-6, 1e-8)])
def test_surfaces_that_nearly_touch(name, t, allow):
    """Exact, or an answer for touching surfaces with an error of the volume between them."""
    assert gaps.gap(name, t)[0] < allow


@pytest.mark.parametrize("seed", [227, 240, 586, 598, 738, 895])
def test_part_against_itself_turned_a_little(seed):
    error, allow, _ = gaps.turned(seed)
    assert error <= allow


def test_an_answer_with_a_larger_tolerance_warns():
    m = sc.Model()
    a, b = m.box(1, 1, 1), m.box(1, 1, 1).rotate(1e-6, (0, 0, 1))
    with pytest.warns(UserWarning, match="parts closer than .* were taken as touching") as w:
        s = a + b
    assert w[0].filename == __file__ and abs(s.volume - 1) < 1e-5
    assert (a + m.box(1, 1, 1, origin=(1, 0, 0))).volume == pytest.approx(2, abs=1e-14) and m._m.near == 0


def test_vertex_beside_the_curve_near_a_contact():
    """Two cones that overlap by 4e-10: the curves pass 1e-8 beside the vertex, and the order of the parts made a difference of 1e-5."""
    import random_pairs
    c = random_pairs.make(1508147)
    K = run.SC("")
    r = run.case(K, c)
    assert r["r"] == "ok" and r["err"] < 1e-9, r


def test_closed_curve_beside_a_rim():
    """The equator of the sphere lies 0.004 below the base of a cylinder of the same radius: the base cuts the sphere in a circle 7e-6 inside of the rim."""
    m = sc.Model()
    r, h = 1.1, .0038
    s = m.sphere(r, (0, 0, -h)) & m.cylinder(r, 2.4)
    assert abs(s.volume - math.pi * (2 * r**3 / 3 - r * r * h + h**3 / 3)) < 1e-11
    _consistent(m.sphere(r, (0, 0, -h)), m.cylinder(r, 2.4), 1e-11)


def test_cavity_that_touches_the_wall():
    """The rim of the cone touches the end of the cylinder in the middle, where the inner point of that face is."""
    m = sc.Model()
    S = [m.cylinder(.125, .25, origin=(.75, .75, .5), axis=(0, 1, 0)), m.box(1, 1, 1, origin=(.25, .25, .25)), m.cone(.25, 0, .75, origin=(.75, .5, .5), axis=(1, 0, 0))]
    f = m.fragment(S)
    assert abs(f.volume - (S[1] + S[2]).volume) < 1e-13 and len(f.solids) == 4


def test_chain_with_a_bulging_spline_face():
    """A Boolean near the end of this chain needs the box of a spline face with the bulge of its edges."""
    r = chains.run(22022, 20)
    assert r["r"] == "ok", r


def test_side_of_a_point_nearest_to_the_end_of_a_tangent_bore():
    """There the normals cancel, and the edge between the wall and its rounding, whose faces go to opposite sides, says nothing about the side."""
    r = chains.run(27006, 6)
    assert r["r"] == "ok", r


def test_derivatives_against_rebuilds():
    import random_pairs
    E = [rates.check(random_pairs.make(i)) for i in (82, 95)]
    assert all(e is not None and e < 1e-6 for e in E)


@pytest.mark.parametrize("scale", [1., 1e3])
def test_derivatives_beside_a_contact(scale):
    """Viviani's body, where the curve starts at a point where the surfaces touch: everything grows with the radius."""
    m = sc.Model(R=scale)
    R = m["R"]
    ball, bore = m.sphere(R), m.cylinder(R / 2, 4 * scale, origin=(R / 2, 0, -2 * scale))
    for part, volume in ((ball - bore, 2 * np.pi / 3 + 8 / 9), (ball & bore, 2 * np.pi / 3 - 8 / 9)):
        assert part.volume == pytest.approx(volume * scale**3, rel=1e-11)
        assert part.measure()["d_measure"][0] == pytest.approx(3 * volume * scale**2, rel=1e-10)


@pytest.mark.parametrize("seed, tol", [(31, 1e-7), (33, 1e-5), (92, 1e-5), (422, 1e-5), (584, 1e-5), (805, 1e-5), (867, 1e-5)])
def test_filleted_edges_that_meet_at_a_tip(seed, tol, monkeypatch):
    """Vertices about a tolerance beside a curve, at faces that are nearly parallel there; frequent with a large tolerance."""
    import tips
    monkeypatch.setattr(tips, "tol", tol)
    r = tips.case(seed)
    assert r["r"] == "ok", r


def test_a_fillet_with_a_larger_tolerance_warns(monkeypatch):
    """The Booleans inside of other operations tell as well that parts that nearly touch were taken as touching. Whether the usual tolerance is enough here hangs on
    the last digits; the volume and the points have to be right with it or without."""
    import tips
    monkeypatch.setattr(tips, "tol", 1e-5)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = tips.case(507)
    assert r["r"] == "ok" and r["err"] < r["room"], r
    for q in w:
        assert issubclass(q.category, UserWarning) and re.search("parts closer than .* were taken as touching", str(q.message)) and q.filename == tips.__file__


@pytest.mark.parametrize("seed, shakes", [(7214, (3, 9, 10, 16, 23, 25)), (1508147, (7, 14, 16, 23)), (993349, (1, 2))])
def test_curves_beside_a_contact_with_other_last_digits(seed, shakes):
    """The surfaces have nearly the same normal along a part of the curve: rounding moved its points sideways there by 5e-6 of the size, and the volume with them."""
    import random_pairs
    K = run.SC("")
    for n in shakes:
        r = run.case(K, run.shaken(random_pairs.make(seed), n))
        assert r["r"] == "ok" and r["err"] < 1e-9, (n, r)


def test_side_of_points_beside_contacts():
    """Two edges that nearly coincide beside a cusp: the first one that was found decided, with the wrong faces (4 of 84 000 points)."""
    import sides
    for case, seed in ((0, 1), (5, 1), (6, 1), (0, 2), (5, 2)):
        r, n = sides.wrong(case, seed, 250)
        assert n > 1500 and not any(r.values()), (case, seed, r)
