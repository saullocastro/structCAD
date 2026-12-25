"""Large models: closed formulas, the same bits for any number of threads, and times that do not grow with the square of the size."""
import math
import os
import sys
import time

import numpy as np
import pytest
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import structcad as sc  # noqa: E402


def plate(m, n):
    return m.box(10*n, 100, 4) - m.collect([m.cylinder(m["r"], 6, origin=(10*i + 5, 10*j + 5, -1)) for i in range(n) for j in range(10)])


def panel(m, n):
    return m.fuse([m.box(10*n, 60, 1)] + [m.box(m["r"]/3, 60, 6, origin=(10*i + 4.5, 0, 1)) for i in range(n)])


def test_threads(monkeypatch):
    s, seen = plate(sc.Model(r=3.), 20), []
    for n in ("1", "2", "5"):
        monkeypatch.setenv("OMP_NUM_THREADS", n)
        q = s.measure()
        seen.append(np.ravel(q["d_measure"]).tobytes() + np.float64(q["measure"]).tobytes())
    assert len(set(seen)) == 1
    assert q["measure"] == pytest.approx(200*(400 - 36*math.pi), rel=1e-12) and np.ravel(q["d_measure"])[0] == pytest.approx(-200*24*math.pi, rel=1e-11)


def test_panel():
    s = panel(sc.Model(r=3.), 150)
    assert s.volume == pytest.approx(150*(600 + 360), rel=1e-12) and not s.check()
    assert np.ravel(s.measure()["d_measure"])[0] == pytest.approx(150*120, rel=1e-11)
    assert s.rebuild(r=1.5).volume == pytest.approx(150*(600 + 180), rel=1e-12)


def test_growth():
    """Four times the size may take eight times as long, not sixteen: both ways were quadratic."""
    def best(n):
        T = []
        for _ in range(3):
            a = time.process_time()
            s = panel(sc.Model(r=3.), n)
            b = time.process_time()
            assert not s.check()
            T.append((b - a, time.process_time() - b))
        return np.min(T, axis=0)
    assert (best(400) < 8 * best(100)).all()
