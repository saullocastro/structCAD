"""Removed grooves, slots, ribs and bosses leave nothing behind: no corners on straight edges, no parameters of the feature, no warning about a place that is gone; but the warning stays for a place that is left."""
import math
import os
import sys
import warnings
import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
import structcad as sc  # noqa: E402


def between(s, x0, x1, z0=.49, z1=.89):
    """Faces of a feature that runs across the box along y: not the ones in the planes y = 0 and 2."""
    return [f for f in s.faces if x0 - 1e-6 < f.centroid[0] < x1 + 1e-6 and z0 < f.centroid[2] < z1 and .05 < f.centroid[1] < 1.95]


def derivative(r):
    """dV/dh and the names of the warnings."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        d = float(np.ravel(r.measure()["d_measure"])[0])
    return d, [x.category.__name__ for x in w]


def model(h=1.0):
    m = sc.Model()
    return m, m.param("h", h)


CASES = {      # a part whose feature ends in a face for h = 1 only, the faces of the feature, dV/dh of the part without it, its faces and edges
    "groove": (lambda m, h: m.box(4, 2, h) - m.box(.4, 2, .5, origin=(1.8, 0, .5)), lambda s: between(s, 1.8, 2.2), 8, 6, 12),
    "groove half way": (lambda m, h: m.box(4, 2, h) - m.box(.4, 1.2, .5, origin=(1.8, 0, .5)), lambda s: between(s, 1.8, 2.2), 8, 6, 12),
    "round groove": (lambda m, h: m.box(4, 2, h) - m.cylinder(.3, 2, origin=(2, 0, 1), axis=(0, 1, 0)), lambda s: [f for f in s.faces if f.type == "cylinder"], 8, 6, 12),
    "slot in a side": (lambda m, h: m.box(4, 2, h) - m.box(.4, .4, 1, origin=(1.8, 0, 0)), lambda s: between(s, 1.8, 2.2, .4), 8, 6, 12),
    "rib": (lambda m, h: m.box(4, 2, h) + m.box(.4, 2, .5, origin=(1.8, 0, 1)), lambda s: between(s, 1.8, 2.2, 1.01, 9), 8, 6, 12),
    "slot across a shaft": (lambda m, h: m.cylinder(1, h) - m.box(.4, 4, .5, origin=(-.2, -2, .5)), lambda s: [f for f in s.faces if f.type == "plane" and .4 < f.centroid[2] < .9], math.pi, 4, 6),
    "two grooves": (lambda m, h: m.box(4, 2, h) - m.box(.4, 2, .5, origin=(.8, 0, .5)) - m.box(.4, 2, .5, origin=(2.8, 0, .5)), lambda s: between(s, .8, 1.2) + between(s, 2.8, 3.2), 8, 6, 12),
}


@pytest.mark.parametrize("name, h", [(n, h) for n in CASES for h in (1.0, 0.9) if (n, h) != ("rib", 0.9)])      # the accident, and a feature that reaches past the face; the rib would not touch the box
def test_nothing_is_left_of_the_feature(name, h):
    make, faces, want, nf, ne = CASES[name]
    s = make(*model(h))
    r = s.defeature(faces(s))
    d, warned = derivative(r)
    assert r.volume == pytest.approx(want * h, rel=1e-12) and d == pytest.approx(want, rel=1e-12) and not warned
    assert (len(r.faces), len(r.edges)) == (nf, ne) and not r.check()


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_scale(k):
    m, h = model(k)
    s = m.box(4 * k, 2 * k, h) - m.box(.4 * k, 2 * k, .5 * k, origin=(1.8 * k, 0, .5 * k))
    r = s.defeature([f for f in s.faces if 1.79 < f.centroid[0] / k < 2.21 and .49 < f.centroid[2] / k < .99 and .1 < f.centroid[1] / k < 1.9])
    d, warned = derivative(r)
    assert d == pytest.approx(8 * k * k, rel=1e-12) and not warned and len(r.edges) == 12


@pytest.mark.parametrize("many", [False, True])
def test_the_warning_stays_for_the_feature_that_stays(many):
    m, h = model()
    b, t = m.box(4, 2, h), [m.box(.4, 2, .5, origin=(x, 0, .5)) for x in (.8, 2.8)]
    s = b.cut(*t) if many else b - t[0] - t[1]
    for x in (.8, 2.8):
        assert derivative(s.defeature(between(s, x, x + .4)))[1] == ["DegenerateTopologyWarning"]
    m, h = model()
    s = m.box(4, 2, h) + m.cylinder(.3, .5, origin=(1, 1, 1)) + m.cylinder(.3, .5, origin=(3, 1, 1))
    for x in (1, 3):
        assert derivative(s.defeature([f for f in s.faces if f.centroid[2] > 1.01 and abs(f.centroid[0] - x) < .5]))[1] == ["DegenerateTopologyWarning"]
