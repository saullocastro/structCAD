"""Offsets and shells whose faces vanish, split or meet for the first time: made from the arrangement of the moved surfaces (src/arrange.inl). All were refused before."""
import os
import sys
import numpy as np
import pytest
import structcad as sc
from test_mesh import gradcheck

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "offsets"))
import rule  # noqa: E402
import structural  # noqa: E402


@pytest.mark.parametrize("draw, seed", [(rule, 840002), (rule, 840005), (rule, 840055), (rule, 840074), (rule, 840298), (structural, 24), (structural, 57), (structural, 104), (structural, 222)])
def test_by_the_rule(draw, seed):
    q = rule.run(seed, mesh=True, draw=draw.request)
    assert q["what"] == "right", q


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_boss_beside_a_rib(k):
    """Inwards by 1.2: the boss (radius 1) and the rib (width 2) vanish, the walls of the plate stay: a box is left."""
    m = sc.Model(d=1.2 * k)
    s = m.box(20 * k, 12 * k, 6 * k) + m.cylinder(k, 3 * k, origin=(5 * k, 6 * k, 6 * k)) + m.box(2 * k, 12 * k, 4 * k, origin=(12 * k, 0, 6 * k))
    r = s.offset(-m["d"])
    assert not r.check()
    assert abs(r.volume / k**3 / ((20 - 2.4) * (12 - 2.4) * (6 - 2.4)) - 1) < 1e-10


def test_derivatives():
    m = sc.Model(d=1.2, w=2.)
    s = m.box(20, 12, 6) + m.box(m["w"], 5, 4, origin=(12, 0, 6)) + m.cylinder(1, 3, origin=(5, 6, 6))
    r = s.offset(-m["d"])
    gradcheck(r.mesh(2.))


def test_nothing_left():
    m = sc.Model()
    with pytest.raises(ValueError, match="nothing is left"):
        (m.box(20, 12, 2) + m.box(2, 12, 4, origin=(9, 0, 2))).offset(-1.4)


def test_no_change_of_what_worked():
    m = sc.Model(d=.5)
    r = m.box(4, 3, 2).offset(m["d"])
    assert abs(r.volume - 60) < 1e-10 and np.allclose(r._props()[1][0, 0], 2 * (4 * 3 + 5 * 3 + 5 * 4), atol=1e-9)
