"""Faster ways found by speed12 give the same as the long ones, and contacts do not depend on the order of the parts."""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc  # noqa: E402


@pytest.mark.parametrize("f", [.4, .5, .73])
def test_a_flat_crossing_is_found_in_both_orders(f):
    """An eighth of a ball in its socket, 3e-6 too low: the walls cross at an angle of about 1e-6."""
    m = sc.Model()
    a = m.sphere(2) & m.box(4, 4, 4)
    b = (m.box(3, 3, 2 * f + 1, origin=(-.5, -.5, -1)) - a).translate(0, 0, -3e-6)
    for p, q in ((a, b), (b, a)):
        s = sc.Assembly().add(p, "p").add(q, "q")
        assert len(s.interference()) == 1 and s.contacts() == []
        assert p.distance(q).value == 0


def test_a_gap_at_the_limit_of_contact_is_judged_in_both_orders():
    m = sc.Model()
    small, large = m.box(1, 1, 1), m.box(6, 6, 1).translate(0, 0, 1 + 4e-9)      # a gap below 1e-9 of the larger part, but not of the smaller one
    for p, q in ((small, large), (large, small)):
        assert len(sc.Assembly().add(p, "p").add(q, "q").contacts()) == 1


@pytest.mark.parametrize("turns, seen, hidden", [(3, 117.0083670518192, 19.545514779735885), (7, 249.8366197699179, 62.67370088326622)])
def test_rays_that_stop_at_the_first_face_give_the_same_drawing(turns, seen, hidden):
    """Lengths of the search that went on to the nearest face and tried Newton's method on every piece."""
    m = sc.Model()
    p = m.sweep(m.circle(.5, center=(5, 0, 0), normal=(0, 1, 0)), m.helix(5, pitch=2, turns=turns)).project((1, .4, .3))
    assert p.length(visible=True) == pytest.approx(seen, rel=1e-8)
    assert p.length(visible=False) == pytest.approx(hidden, rel=1e-8)
