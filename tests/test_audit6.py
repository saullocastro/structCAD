"""Faults found by the review audit6: each test failed before its repair."""
import itertools
import math
import sys
import warnings
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


def _shared(r):
    """Length of the edges that two solids have in common."""
    s = [{e.index: e.length for e in q.edges} for q in r.solids]
    return sum(a[i] for a, b in itertools.combinations(s, 2) for i in a.keys() & b.keys())


@pytest.mark.parametrize("gap", [2e-10, 2e-8, 2e-6])
def test_contact_with_a_gap_within_the_tolerance_is_joined(gap):
    """The line of contact lay off the plate by more than rounding: only its two ends became common, and the warning said that the shapes were joined."""
    m = sc.Model()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        r = m.fragment(m.box(20, 20, 2, origin=(-10, 0, -2)), m.cylinder(3, 20, origin=(0, 0, 3 + gap), axis=(0, 1, 0)))
    assert _shared(r) == pytest.approx(20, rel=1e-9) and not r.check()
    assert any("joined there" in str(q.message) for q in w) == (gap > 1e-9)
    assert len(m.rect(20, 20, origin=(-10, 0, 0)).fragment(m.line((0, -3, gap), (0, 23, gap))).faces) == 2


def test_collect_keeps_the_welds():
    m = sc.Model(a=1.0)
    s = (m.box(20, 20, 2) | m.box(2, 20, 10, origin=(9, 0, 2))).fillet_weld(leg=m["a"])
    c = m.collect(m.box(1, 1, 1, origin=(50, 0, 0)), s, m.box(1, 1, 1, origin=(60, 0, 0)))
    assert [float(w["length"]) for w in c.info["welds"]] == [40.0]
    assert float(c.rebuild(a=2.0).info["welds"][0]["throat"]) == pytest.approx(math.sqrt(2))
    assert not m.collect(m.box(1, 1, 1)).info


@pytest.mark.parametrize("deep", [1e-6, 1e-7, 1e-8])
@pytest.mark.parametrize("many", [False, True])
def test_union_as_thin_as_the_tolerance_tells_its_error(deep, many):
    m = sc.Model()
    a, b = m.box(20, 20, 2, origin=(-10, -10, -2)), m.box(10, 10, 2, origin=(-5, -5, -deep))
    with pytest.warns(UserWarning, match="fuse: the shapes overlap by about the tolerance only") as w:
        r = m.fuse(a, b, b) if many else a + b
    bound = float(str(w[0].message).split()[-1])
    assert abs(r.volume - (1000 - 100 * deep)) <= bound < 1000 * deep
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a + m.box(10, 10, 2, origin=(-5, -5, 0))
        a + m.box(10, 10, 2, origin=(-5, -5, -1e-3))


@pytest.mark.parametrize("d, module, z", [(40, .6, 64), (110, 1.75, 60), (78, 1.25, 60)])
def test_splines_of_the_series_with_a_large_shift(d, module, z):
    """Normal sizes of DIN 5480, refused with the advice to take a number of teeth that is not in the series."""
    m = sc.Model()
    shaft, hub = m.involute_spline(f"W{d}x{module}x{z}"), m.involute_spline(f"N{d}x{module}x{z}")
    r = [math.hypot(*e.midpoint[:2]) for e in shaft.edges]
    assert 2 * max(r) == pytest.approx(d - .2 * module) and 2 * min(r) == pytest.approx(d - 2.2 * module)
    assert not hub.check() and (shaft - hub).area < 1e-9 and shaft.area < hub.area
    # thickness of the teeth on a circle between root and tip, written from the definition; the pitch circle is below the root here
    x, R, base = (d / module - z - 1.1) / 2, d / 2 - .6 * module, module * z / 2 * math.cos(math.pi / 6)
    inv = lambda a: math.tan(a) - a
    half = (math.pi / 2 + 2 * x * math.tan(math.pi / 6)) / z + inv(math.pi / 6) - inv(math.acos(base / R))
    p = [q for q in shaft.common(m.face(m.circle(R))).edges if abs(math.hypot(*q.midpoint[:2]) - R) < 1e-9 and q.type != "line"]
    assert sum(q.length for q in p) == pytest.approx(2 * R * half * z, rel=1e-7)
    with pytest.raises(ValueError, match=f"has {z} or {z + 1} teeth"):
        m.involute_spline(f"W{d}x{module}x{z - 1}")
