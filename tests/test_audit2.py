"""Faults found by the second review before the first release, each with the small example that showed it."""
import numpy as np
import pytest

import structcad as sc


def test_rules_with_values_of_parameters_follow_the_rebuild():
    """The rule kept the value of the first model: at t=20 it also took the four upright edges, without a message."""
    m = sc.Model(t=10., r=1.)
    top = m.box(30, 20, m["t"]).fillet(m["r"], lambda e: e.midpoint[2] > m["t"].value - 1e-6)
    right = sc.Model().box(30, 20, 20).fillet(1, lambda e: e.midpoint[2] > 20 - 1e-6)
    b = top.rebuild(t=20.)
    assert len(b.faces) == len(top.faces) and abs(b.volume/right.volume - 1) < 1e-12
    c = b.rebuild(t=5.)                                                  # rules of a rebuilt shape, built again
    assert len(c.faces) == len(top.faces) and abs(max(f.centroid[2] for f in c.faces) - 5) < 1e-9
    assert m["t"].value == 10 and m.values["t"] == 10                    # outside of the rule nothing changed

    m = sc.Model(t=10.)
    for rule in (lambda f: abs(f.centroid[2] - float(m["t"])) < 1e-9, lambda f: abs(f.centroid[2] - m.values["t"]) < 1e-9, lambda f: f"{f.centroid[2]:.3f}" == f"{m['t']:.3f}"):
        s = m.box(30, 20, m["t"]).shell(1., open=rule)
        assert abs(s.rebuild(t=20.).volume - (30*20*20 - 28*18*19)) < 1e-9


def test_a_rule_that_fails_leaves_the_values_alone():
    m = sc.Model(t=10.)
    s = m.box(30, 20, m["t"]).fillet(1., lambda e: e.midpoint[2] > m["t"].value - 1e-6 and (m["t"].value < 15 or 1/0))
    with pytest.raises(ZeroDivisionError):
        s.rebuild(t=20.)
    assert m["t"].value == 10


@pytest.mark.parametrize("scale", (1e-3, 1., 1e3))
def test_revolved_walls_with_a_parameter_are_cylinders(scale):
    """The wall of a counterbored hole had the type "cone", so that rules for cylinders missed it."""
    m = sc.Model(r=7.3*scale)
    block = m.box(140*scale, 60*scale, 16*scale, origin=(-60*scale, -30*scale, 0))
    s = block.hole(m["r"], origin=(scale/10, 0, 16*scale), counterbore=(15*scale, 5*scale))
    assert sorted(f.type for f in s.faces if f.type != "plane") == ["cylinder"]*4
    s = block.hole(m["r"], origin=(0, 0, 16*scale), countersink=(15*scale, np.pi/2))
    assert sorted(f.type for f in s.faces if f.type != "plane") == ["cone"]*2 + ["cylinder"]*2
    m = sc.Model(a=5., b=5.)                                             # equal only now: stays a cone, with both derivatives
    s = m.cone(m["a"], m["b"], 3.)
    assert {f.type for f in s.faces} == {"plane", "cone"} and np.allclose(s.measure()["d_measure"], np.pi*15)
