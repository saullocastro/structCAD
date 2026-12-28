"""Shortcuts that say "only touch" or "far apart": they must not hide an overlap, and refusals stay."""
import math
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc  # noqa: E402


def bolted(m, d=0.0, lift=0.0, tilt=0.0):
    """A bolt of radius 2 in a hole with the radius 2 + d, its head `lift` above the plate."""
    bolt = (m.cylinder(2, 12) + m.cylinder(4, 3, origin=(0, 0, 12))).translate(0, 0, lift - 7)
    return sc.Assembly().add(m.box(20, 20, 5, origin=(-10, -10, 0)) - m.cylinder(2 + d, 5), "plate").add(bolt.rotate(tilt, (1, 0, 0)) if tilt else bolt, "bolt")


@pytest.mark.parametrize("d, lift", [(0, 0), (0, 1), (.1, 0), (1e-12, 0)])
def test_a_bolt_that_fits_only_touches(d, lift):
    a = bolted(sc.Model(), d, lift)
    assert a.interference() == [] and len(a.contacts()) == 1


@pytest.mark.parametrize("d, lift, volume", [(-1e-3, 0, math.pi * 5 * (4 - 1.999**2)), (0, -.01, math.pi * 12 * .01), (.5, -.01, math.pi * (16 - 6.25) * .01)])
def test_a_small_overlap_is_seen(d, lift, volume):
    c, = bolted(sc.Model(), d, lift).interference()
    assert c.volume == pytest.approx(volume, rel=1e-6)


def test_a_tilted_bolt_overlaps():
    assert len(bolted(sc.Model(), tilt=1e-3).interference()) == 1


def test_a_peg_from_inside_the_hole_is_no_contact_of_the_same_side():
    m = sc.Model()                                          # both cylinders are equal and have the material on the same side: one part fills the other
    assert len(sc.Assembly().add(m.cylinder(2, 5), "a").add(m.cylinder(2, 5), "b").interference()) == 1


def test_volume_with_edges_of_different_fineness_has_the_same_derivative():
    m = sc.Model()
    r = m.param("r", .6)
    s = m.torus(3, 1) - m.cylinder(r, 6, origin=(2.8, -.3, -3), axis=(.2, .1, 1))
    g, h = s.measure()["d_measure"][0], 1e-4
    v = [s.rebuild(r=.6 + q).volume for q in (-h, h)]
    assert g == pytest.approx((v[1] - v[0]) / (2 * h), rel=1e-6)


def test_long_sheet_is_thickened_and_a_spiral_through_itself_refused():
    m = sc.Model()
    p = m.polyline([(0, 0, 0), (3, 0, 0), (5, 0, 6), (8, 0, 6), (10, 0, 0)]).fillet_corners(1)
    s = p.extrude((0, 50, 0))
    assert s.thicken(.6).volume == pytest.approx(.6 * s.area, rel=1e-9)
    w = m.spline([((1 + .1 * i) * math.cos(.7 * i), (1 + .1 * i) * math.sin(.7 * i), 0) for i in range(16)]).extrude((0, 0, 2))
    with pytest.raises((ValueError, RuntimeError)):
        w.thicken(1.8)
