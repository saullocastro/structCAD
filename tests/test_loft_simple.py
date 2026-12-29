"""The proof that a loft does not cross itself, which spares the search with triangles: it says the same, and it is taken where it should be."""
import math
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc  # noqa: E402
from structcad import _core, deformed  # noqa: E402


def lofted(m, sections, **k):
    """The loft and its warnings."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        s = m.loft(sections, **k)
    return s, [str(q.message) for q in w]


def wing(m, n, twist=0.):
    """A spline from the trailing edge around the nose, and a line across the blunt trailing edge."""
    r = []
    for i in range(n):
        y = 4 * i / (n - 1)
        c, a = 1 - y / 8, twist * y / 4
        p = [(c * x, c * z) for x, z in ((1, .002), (.7, .05), (.35, .08), (.1, .05), (0, 0), (.1, -.03), (.35, -.04), (.7, -.02), (1, -.002))]
        p = [(.1 * y + x * math.cos(a) - z * math.sin(a), y, x * math.sin(a) + z * math.cos(a)) for x, z in p]
        r.append(m.wire(m.spline(p), m.line(p[-1], p[0])))
    return r


def star(m, r, turn, z):
    return m.polyline([(q * math.cos(2 * math.pi * k / len(r) + turn), q * math.sin(2 * math.pi * k / len(r) + turn), z) for k, q in enumerate(r)], closed=True)


def test_the_search_is_spared(monkeypatch):
    """Counts work, not seconds: sound lofts of usual kinds make no triangles and no search; one that crosses itself is searched."""
    calls = []
    search = deformed.crossing_place
    monkeypatch.setattr(deformed, "crossing_place", lambda *a: calls.append(1) or search(*a))
    m = sc.Model(h=2.)
    square = lambda a, z: m.rect(a, a, (-a / 2, -a / 2, z))
    usual = dict(wing=(wing(m, 5), {}), long=(wing(m, 60), {}), twisted=(wing(m, 9, 1.), {}), sheet=(wing(m, 5), dict(solid=False)), frustum=([m.circle(1), m.circle(.6, (0, 0, m["h"]))], dict(ruled=True)),
                 strips=([m.circle(r, (0, 0, z)) for z, r in enumerate((1, .6, .8, .5))], dict(ruled=True)), upright=([m.circle(1), m.circle(.6, (.2, 0, 2))], dict(tangents=("normal", "normal"))),
                 tube=([m.face(m.circle(r, (0, 0, z)), m.circle(r / 2, (0, 0, z))) for z, r in enumerate((1, .7, .9))], {}), duct=([square(1, 0), square(.6, 1), square(.8, 3)], {}), tip=([star(m, (1, .5, .9, .6), 0, 0), star(m, (1, .5, .9, .6), .3, 1), m.point((0, 0, 2))], {}))
    for name, (s, k) in usual.items():
        assert not lofted(m, s, **k)[1] and not calls, name
    assert lofted(m, [star(m, (1, .4, 1, .4), 0, 0), star(m, (.4, 1, .5, 1), 2.6, 2)])[1] and calls


@pytest.mark.parametrize("scale", [1e-3, 1., 1e3])
def test_a_slit_that_nearly_closes(scale, monkeypatch):
    """A slit of the widths a, w, w, a at four equal distances. The cubic through them has the width (9 w - a) / 8 in the middle, so it closes for w = a / 9, here .0444 (.0440 with the parameter of the loft). Its control
    points are positive for w > a / 3. The proof must never say yes below the first number, and says yes above the second one."""
    m, a = sc.Model(), .4

    def section(w, z):
        return m.polyline([(scale * x, scale * y, scale * z) for x, y in ((1, w / 2), (1, 1), (-1, 1), (-1, -1), (1, -1), (1, -w / 2), (-.5, -w / 2), (-.5, w / 2))], closed=True)
    for w, crosses, proved in ((.02, True, False), (.036, True, False), (.0425, True, False), (.0439, True, False), (.0445, False, None), (.05, False, None), (.12, False, None), (.135, False, True), (.2, False, True)):
        make = lambda: lofted(m, [section(q, z) for z, q in enumerate((a, w, w, a))])
        s, told = make()
        with monkeypatch.context() as c:
            c.setattr(_core.Model, "loft_is_simple", lambda *a: False)
            t, full = make()
        assert told == full and (crosses or not told) and s.volume == pytest.approx(t.volume, rel=1e-12)
        assert ("faces cross" in {d.kind for d in s.check()}) == crosses
        assert proved is None or s.model._m.loft_is_simple(s._b) == proved


def test_the_proof_says_what_the_search_says(monkeypatch):
    """Random lofts, among them many that barely cross or barely do not: same warnings and volumes with and without the proof."""
    R = np.random.default_rng(5)
    proof, proved = _core.Model.loft_is_simple, []
    told = 0
    for i in range(70):
        ns, n, scale = int(R.choice([2, 3, 6, 15])), int(R.integers(4, 7)), 10**R.uniform(-3, 3)
        r, turn, z = R.uniform(.4, 1, (ns, n)), np.cumsum(R.uniform(0, .6 if i % 2 else 2.9, ns)), np.cumsum(R.uniform(.3, 1, ns))
        k = dict(ruled=bool(R.random() < .4))
        if not k["ruled"] and R.random() < .3:
            k["tangents"] = ("normal", None)
        r *= scale
        out = []
        for f in (lambda *a: proved.append(proof(*a)) or proved[-1], lambda *a: False):
            monkeypatch.setattr(_core.Model, "loft_is_simple", f)
            m = sc.Model()
            closed = lambda p: m.spline(p, closed=True) if i % 3 == 0 else m.polyline(p, closed=True)
            s, w = lofted(m, [closed([(q * math.cos(2 * math.pi * j / n + t), q * math.sin(2 * math.pi * j / n + t), h * scale) for j, q in enumerate(p)]) for p, t, h in zip(r, turn, z)], **k)
            out.append((s, w))
        (a, u), (b, v) = out
        told += bool(v)
        assert u == v
        assert a.volume == pytest.approx(b.volume, rel=1e-12)
    assert told > 5 and sum(proved) > 15
