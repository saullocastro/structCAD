"""One operation on a large part: the time grows far slower than the part, and the result is that of the long way."""
import gc
import math
import os
import sys
import time

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc  # noqa: E402


def plate_with_holes(k):
    m = sc.Model(r=3.0)
    s = m.box(10*k, 10*k, 4) - m.collect([m.cylinder(m["r"], 6, origin=(10*i + 5, 10*j + 5, -1)) for i in range(k) for j in range(k)])
    return m, s, 10.0*(k//2)


def one_operation(name, m, s, c):
    return {"hole": lambda: s - m.cylinder(0.8, 6, origin=(c, c, -1)), "boss": lambda: s + m.cylinder(0.8, 3, origin=(c, c, 4)),
            "flush": lambda: s + m.box(1, 1, 3, origin=(0, c, 3))}[name]


VOLUME = {"hole": -math.pi*0.64*4, "boss": math.pi*0.64*3, "flush": 2.0}


@pytest.mark.parametrize("name", list(VOLUME))
def test_volume_after_one_operation(name):
    m, s, c = plate_with_holes(9)
    v = 8100*4 - 81*math.pi*9*4
    assert abs(s.volume - v) < 1e-11*v
    for _ in range(3):                                      # the second and third time parts of the integrals are known
        t = one_operation(name, m, s, c)()
        assert abs(t.volume - v - VOLUME[name]) < 1e-11*v
    lo, hi = np.array(t.bbox() if callable(t.bbox) else t.bbox)
    assert np.allclose(hi - lo, [90, 90, 7 if name == "boss" else 6 if name == "flush" else 4], atol=1e-9)


def test_part_cut_off_after_other_operations():
    """Box and volume must not come from the larger part before."""
    m, s, c = plate_with_holes(9)
    t = s - m.cylinder(0.8, 6, origin=(c, c, -1))
    t.volume
    t = t - m.box(100, 100, 9, origin=(c, -1, -1))
    lo, hi = np.array(t.bbox() if callable(t.bbox) else t.bbox)
    assert np.allclose(hi - lo, [c, 90, 4], atol=1e-9)
    assert abs(t.volume - (c*90*4 - c/10*9*math.pi*36 - math.pi*0.64*2)) < 1e-8


@pytest.mark.parametrize("name", list(VOLUME))
def test_time_grows_slower_than_the_part(name):
    """16 times as many holes: far less than 16 times the time (measured: 3 to 4)."""
    parts, best = [one_operation(name, *plate_with_holes(k)) for k in (7, 28)], [1e9, 1e9]
    for f in parts:
        f().volume
    gc.collect()
    gc.disable()
    try:
        for _ in range(3):                                  # a busy computer: more measurements can only make the best times better
            for _ in range(60):
                for i, f in enumerate(parts):               # in turn, so that a slow moment meets both
                    t = time.perf_counter()
                    f()
                    best[i] = min(best[i], time.perf_counter() - t)
            if best[1] < 12*best[0]:
                break
    finally:
        gc.enable()
    assert best[1] < 12*best[0], best


def test_offset_of_a_thin_part_is_refused_at_once():
    m = sc.Model()
    with pytest.raises(ValueError, match="nothing is left"):
        m.box(10, 8, 2).offset(-1.01)
    assert abs(m.box(10, 8, 2).offset(-0.99).volume - 8.02*6.02*0.02) < 1e-9


def shortest(make, run, n):
    best = 1e9
    for _ in range(n):
        s = make()
        gc.collect()
        gc.disable()
        try:
            t = time.perf_counter()
            run(s)
            best = min(best, time.perf_counter() - t)
        finally:
            gc.enable()
    return best


def test_merged_seams_cost_little():
    """The ends of 200 stiffeners lie in the planes of the ends of the plate: merged faces take 1.1 times the time of a union that keeps the seams."""
    def parts():
        m = sc.Model()
        return m.box(2000, 60, 1), [m.box(1, 60, 6, origin=(10*i + 4.5, 0, 1)) for i in range(200)]
    kept = merged = 1e9
    for i in range(40):                                     # in turns, so that a load on the machine meets both; as long as it takes on a busy one
        kept, merged = (min(t, shortest(parts, lambda p: p[0].fuse(*p[1], seams=q), 1)) for t, q in ((kept, True), (merged, False)))
        if merged < 1.3*kept and i > 4:
            break
    assert merged < 1.5*kept, (merged, kept)


def boss_at_the_side(k):
    m = sc.Model()
    s = m.box(60, 60, 8, origin=(-30, -52, -8)) + m.cylinder(6, 20)
    return s - m.collect([m.cylinder(.3, 20, origin=(-28 + 56*i/k, -50 + 30*j/k, -10)) for i in range(k) for j in range(k)])


def test_check_of_a_blend_among_holes():
    """Only the faces that are new, or whose outline is, are compared with the others: the result is that of the full check, also when a new face runs into an old one."""
    from structcad.near import check
    s = boss_at_the_side(5)
    q = s.fillet(4, lambda e: e.type == "circle" and abs(e.midpoint[2]) < 1e-9 and e.length > 5)
    assert not q.check() and not check(q, kept=s)
    m = sc.Model()
    a, b = m.box(2, 2, 2), m.box(2, 2, 2, origin=(1, 1, 1))
    pair = m.collect(a, b)
    assert sorted(d.kind for d in check(pair, kept=a)) == sorted(d.kind for d in pair.check()) == ["faces cross"]*6
    assert not check(pair, kept=pair)
