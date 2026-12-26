"""Moved faces that run into each other by less than their chords and triangles are exact. Turned to several angles, so that no chord ends at the contact by chance; volumes by formulas."""
import math
import pytest
import structcad as sc

R, T = 2.7, .37


def beyond(r, h):
    """Part of a disc of radius r beyond a line at the distance h from its centre."""
    return r * r * math.acos(h / r) - h * math.sqrt(r * r - h * h) if h < r else 0


def boss_and_rib(m, a, e):
    x, q = 12 - 2 * T + e - R, R + T
    s = m.box(20, 20, 4) + m.box(4, 20, 4, origin=(12, 0, 4)) + m.cylinder(R, 4, origin=(x, 10, 4)).rotate(a, axis=(0, 0, 1), origin=(x, 10, 0))
    return s, T, (20 + 2 * T)**2 * (4 + 2 * T) + (4 + 2 * T) * (20 + 2 * T) * 4 + (math.pi * q * q - beyond(q, q - e)) * 4


def two_holes(m, a, e):
    b, q, x = 2.2, R + T, 9.2 + R + 2 * T - e
    s = m.box(24, 20, 4)
    for r, at, w in ((R, 7, a), (b, x, 2 * a)):
        s = s - m.cylinder(r, 4, origin=(at, 10, 0)).rotate(w, axis=(0, 0, 1), origin=(at, 10, 0))
    p, d = b + T, x - 7
    c = (d * d + q * q - p * p) / 2 / d
    return s, -T, ((24 - 2 * T) * (20 - 2 * T) - math.pi * (q * q + p * p) + beyond(q, c) + beyond(p, d - c)) * (4 - 2 * T)


def ball_under_a_plate(m, a, e):
    z, q = R + 2 * T - e, R + T
    s = m.box(20, 20, 9) - m.sphere(R, center=(10, 10, z)).rotate(a, axis=(.3, .5, .8), origin=(10, 10, z))
    return s, -T, (20 - 2 * T)**2 * (9 - 2 * T) - 4 / 3 * math.pi * q**3 + math.pi * max(e, 0)**2 * (3 * q - e) / 3


@pytest.mark.parametrize("make", [boss_and_rib, two_holes, ball_under_a_plate])
def test_contact_smaller_than_the_chords(make):
    for a in (.41, 1.73, 4.9):
        for e in (6e-3, 1e-3, -1e-3):                       # they overlap, or stay apart
            s, d, V = make(sc.Model(), a, e)
            r = s.offset(d)
            assert not r.check() and abs(r.volume - V) < 1e-7


def test_ball_that_reaches_a_rib():
    """rule.py 1205973: the moved ball passes the moved side of the rib by 0.006 in the plane of the moved top."""
    m = sc.Model()
    s = m.box(34.16031, 22.65579, 12.83141) + m.box(6.01629, 14.51088, 13.2231, origin=(15.48843, 0, 6.41571)) + m.sphere(4.69986, center=(11.00976, 10.43166, 10.23898))
    assert not s.offset(.3703036961203484).check()


def test_boss_that_loses_what_it_stands_on():
    """The end face moves past a boss: it does not stay behind as a loose solid. A part that falls in two is another matter."""
    def end(x):
        m = sc.Model()
        return (m.box(4, 4, 4) + m.cylinder(.2, 1, origin=(x, 2, 4))).offset({"xmax": -1, None: 0})
    with pytest.raises(ValueError, match=r"3\.7, 2, 4\.5.*without connection"):
        end(3.7)
    assert abs(end(3.1).volume - 48 - math.pi * .04) < 1e-9 and len(end(3.1).solids) == 1
    m = sc.Model()
    s = m.box(4, 4, 4) + m.box(4, 4, 4, origin=(8, 0, 0)) + m.box(6, 1, 1, origin=(3, 1.5, 1.5))
    r = s.offset(-.6)
    assert len(r.solids) == 2 and abs(r.volume - 2 * 2.8**3) < 1e-9
