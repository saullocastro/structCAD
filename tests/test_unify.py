import pytest
import structcad as sc
from test_shapes import check
from test_mesh import gradcheck


def test_l_bracket():
    m = sc.Model(t=0.5, h=3.0)
    s = m.box(6, 4, m["t"]) + m.box(m["t"], 4, m["h"], origin=(0, 0, m["t"]))
    u = s.unify()
    assert len(u.faces) == 8 and len(u.edges) == 18 and len(u.vertices) == 12
    check(u, 12 + 6, t=24 + 12, h=2)
    M = u.mesh(0.8)
    assert M.measure() == pytest.approx(18)
    gradcheck(M)


def test_keeps_faces_that_can_separate():
    m = sc.Model(a=1.0, b=1.0)
    s = m.box(1, 1, m["a"]) + m.box(1, 1, m["b"], origin=(1, 0, 0))
    assert len(s.faces) == 10
    u = s.unify()                                 # the two tops coincide only while a == b
    assert len(u.faces) == 7
    assert u.volume == pytest.approx(2)
    assert set(u.degenerate_parameters()) == {"a", "b"}        # no derivative with frozen topology exists here
    with pytest.warns(sc.DegenerateTopologyWarning):
        u.measure()
    h = m["a"]                                    # tied heights: the same shape, now with a valid derivative
    check((m.box(1, 1, h) + m.box(1, 1, h, origin=(1, 0, 0))).unify(), 2, a=2, b=0)
    t = s.rebuild(b=1.5)                          # away from the coincidence
    check(t, 2.5, a=1, b=1)


def test_nothing_to_do():
    m = sc.Model()
    s = m.box(1, 2, 3) - m.sphere(.4)
    u = s.unify()
    assert len(u.faces) == len(s.faces) and u.volume == pytest.approx(s.volume)
