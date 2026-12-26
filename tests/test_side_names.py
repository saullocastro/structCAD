"""Names of the sides of a box, the exact bounding box, and small repairs that go with them."""
import os
import warnings
from math import cos, pi, sin

import numpy as np
import pytest

import structcad as sc


def z_of(s, name):
    return sorted(round(f.centroid[2], 9) for f in s.faces_with(name))


def test_floor_of_a_pocket_is_not_the_lowest_face():
    m = sc.Model(d=2.)
    b = m.box(10, 10, 5)
    pocket = m.box(4, 4, 10, origin=(3, 3, m["d"])).tag("pocket")
    s = b - pocket
    assert z_of(s, "zmin") == [0.] and z_of(s, "zmax") == [5.] and z_of(s, "start") == [0., 2.]
    assert len(s.faces_with("pocket")) == 5 and len(s.faces_with("xmin")) == 1
    assert [len(s.rebuild(d=1.).faces_with(n)) for n in ("zmin", "pocket")] == [1, 5]
    assert s.shell(.1, open="zmin").volume < s.volume                    # one opening
    hollow = b - m.box(4, 4, 1, origin=(3, 3, 2))                        # the tool gives its own faces
    assert z_of(hollow, "zmin") == [0.] and hollow.volume == pytest.approx(484) and not hollow.check()
    assert z_of(m.box(1, 1, 1), "zmin") == [0.]                          # and tools keep their names
    many = b.cut(*[m.box(1, 1, 9, origin=(x, 1, 3)) for x in (1, 4, 7)])
    assert z_of(many, "zmin") == [0.]


def test_negative_lengths():
    """A length that becomes negative in a rebuild: the names stay with the places."""
    m = sc.Model(a=3., b=4., c=2.)
    s = m.box(m["a"], m["b"], m["c"]).rebuild(a=-3., b=-4., c=-2.)
    for i, q in enumerate("xyz"):
        lo, hi = (s.faces_with(q + e)[0].centroid[i] for e in ("min", "max"))
        assert lo == pytest.approx([-3, -4, -2][i], abs=1e-14) and hi == pytest.approx(0, abs=1e-14)
    assert z_of(s.rebuild(c=2.), "zmin") == [0.]


@pytest.mark.parametrize("scale", [1e-3, 1., 1e3])
def test_exact_box(scale):
    m = sc.Model()
    k = scale

    def box(s, lo, hi):
        assert np.array(s.bbox) == pytest.approx(np.array([lo, hi]) * k, abs=1e-12 * k * 20)

    b = m.box(10 * k, 10 * k, 10 * k)
    box(b.fillet(2 * k), (0, 0, 0), (10, 10, 10))
    box(m.cylinder(3 * k, 5 * k), (-3, -3, 0), (3, 3, 5))
    box(m.torus(5 * k, 1 * k), (-6, -6, -1), (6, 6, 1))
    box(m.sphere(3 * k), (-3, -3, -3), (3, 3, 3))
    a = .7                                                              # a turned cylinder: R times the sine of the angle between its axis and the direction
    box(m.cylinder(3 * k, 5 * k).rotate(a, axis=(1, 0, 0)), (-3, -3 * cos(a) - 5 * sin(a), -3 * sin(a)), (3, 3 * cos(a), 3 * sin(a) + 5 * cos(a)))
    t = m.torus(5 * k, 1 * k).rotate(a, axis=(1, 0, 0))
    box(t, (-6, -5 * cos(a) - 1, -5 * sin(a) - 1), (6, 5 * cos(a) + 1, 5 * sin(a) + 1))


def test_box_of_a_spline():
    """The highest point of a spline surface: no point of a fine grid is higher, and one is as high up to its spacing."""
    m = sc.Model()
    s = m.loft([m.disk(r, (x, 0, z)) for r, x, z in ((1, 0, 0), (1.4, .3, 1), (.8, -.2, 2), (1, 0, 3))])
    lo, hi = s.bbox
    x = np.array(s.mesh(.05).nodes)
    assert np.all(x >= lo - 1e-9) and np.all(x <= hi + 1e-9)
    assert x.min(0) == pytest.approx(lo, abs=1e-3) and x.max(0) == pytest.approx(hi, abs=1e-3)


def test_touching_pair_without_a_limit():
    """The search of the smallest distance finds bodies that touch also with the limit zero."""
    from structcad.near import near
    m = sc.Model()
    for a, b in ((m.box(1, 1, 1), m.box(1, 1, 1, origin=(1, .3, .2))), (m.sphere(1.), m.sphere(.5, (1.5, 0, 0))), (m.cylinder(1, 2), m.cylinder(.3, 1, origin=(.1, 0, 2)))):
        assert len(near(a).distance(near(b), 0., False)[0]) == 1
        assert not near(a).distance(near(b.translate((1, 1, 1))), 0., False)[0]


def test_arcs_that_shrink_to_points():
    """The rounded corners of an outline moved inwards by their radius, exactly and within rounding, become sharp."""
    for r in (2., 2 * (1 + 1e-15), 2 - 1e-10, 2 + 1e-8):
        for joint in ("round", "sharp", "natural"):
            for k in (1e-3, 1., 1e3):
                m = sc.Model(d=r * k)
                w = m.polyline([(0, 0, 0), (20 * k, 0, 0), (20 * k, 10 * k, 0), (0, 10 * k, 0)], closed=True).fillet_corners(2. * k)
                f = m.face(w.offset_wire(-m["d"], joints=joint))
                assert len(f.edges) == 4 and f.area == pytest.approx((20 - 2 * r) * (10 - 2 * r) * k * k, rel=1e-9)
                assert f.measure()["d_measure"][0] == pytest.approx(-(60 - 8 * r) * k, rel=1e-7)
    m = sc.Model()
    with pytest.raises(ValueError, match="shrinks to a point"):
        m.circle(2.).offset_wire(-2.)


@pytest.mark.parametrize("name, volume", [("cylinder", 24000 * pi), ("cone", 19000 * pi)])
def test_seams_a_few_tolerances_apart(name, volume):
    """Files of OpenCASCADE: two bodies about one axis whose seams are 3.6e-5 apart, with an edge of this length (cylinder) or none (cone)."""
    s = sc.Model().read_step(os.path.join(os.path.dirname(__file__), "data", f"seams_apart_{name}.step"))
    assert s.volume == pytest.approx(volume, rel=1e-11)
    assert s.mesh(8.).measure() == pytest.approx(volume, rel=2e-2)


def test_oblique_cut_of_a_shell():
    """A hole that is not square to its plate gives a message with its place, below 45 degrees too; a square one gives none."""
    from structcad.shellmodel import shell_model
    m = sc.Model()
    p = m.box(20, 20, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        shell_model(p - m.cylinder(3, 1, origin=(10, 10, 0)))
        shell_model(p + m.box(1, 20, 10, origin=(10, 0, 1)))
    for a in (.2, .5, .75):
        with pytest.warns(UserWarning, match="not square to its wall"):
            shell_model(p - m.cylinder(3, 40, origin=(10, 10, -20)).rotate(a, axis=(0, 1, 0), origin=(10, 10, .5)))


def test_expression_as_a_value():
    m = sc.Model(a=1.)
    for f in (lambda: sc.Model(b=m["a"]), lambda: m.param("b", m["a"]), lambda: m.at(a=m["a"]), lambda: m.box(m["a"], 1, 1).mesh(1.).morph(a=m["a"])):
        with pytest.raises(TypeError, match="value of the parameter '[ab]'.*not an expression.*float()"):
            f()
