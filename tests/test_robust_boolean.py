"""Booleans that once failed or were wrong: vertices and seams close to a contact, contacts of higher order, walls within the tolerance, slivers, many shapes at once.

The cases in data/robust_boolean.json were found by the random searches in verification/robust and are checked in the same way: volumes by inclusion and exclusion,
and random points against closed forms."""
import json
import math
import os
import sys

import numpy as np
import pytest

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "verification", "robust"))
import fragments  # noqa: E402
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


def test_derivatives_against_rebuilds():
    import parts
    E = [rates.check(parts.make(i)) for i in (29, 82, 95)]
    assert all(e is not None and e < 1e-6 for e in E)
