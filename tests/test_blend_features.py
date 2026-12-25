"""Blends next to holes, pockets, slots, bosses and ribs that were made before them (verification/blends/features.py has the random parts)."""
import os
import sys
import numpy as np
import pytest
import structcad as sc
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends"))
import features  # noqa: E402
import typical  # noqa: E402
import typical_sc  # noqa: E402

FOOT = [n for n, c in typical.CASES.items() if c["group"] == "feature"]


@pytest.mark.parametrize("name", FOOT)
def test_formula(name):
    """Volumes from integrals of the definition, no accidental contacts, derivatives against rebuilt parts, and a mesh."""
    p = typical.CASES[name]["p"]
    r = typical_sc.run(name, typical.CASES[name], None)
    assert r["volume"] == pytest.approx(typical.exact[name](**p), rel=1e-11)
    assert not r["defects"] and not r["accidental"] and max(r["gradient"]) < 1e-8
    K = typical_sc.K(sc.Model(**p))
    assert typical.CASES[name]["make"](K, **{n: K.m[n] for n in p}).mesh(4.).measure() == pytest.approx(r["volume"], rel=1e-2)


@pytest.mark.parametrize("seed", range(600, 624))
def test_random(seed):
    """Right by a rule for points and by the volume of the other order, or refused with a reason. "not made": the Boolean of the part before the blend."""
    name, what, why, _ = features.run(seed)
    assert what in ("right", "refused", "not made"), (name, why)
    assert what == "right" or len(why) > 30


@pytest.mark.parametrize("size", [1e-3, 1, 1e3])
def test_scales(size):
    m = sc.Model()
    s = m.box(8 * size, 6 * size, size) + m.box(size, 6 * size, 3 * size, origin=(0, 0, size)) - m.cylinder(.3 * size, 6 * size, origin=(1.55 * size, 3 * size, -size))
    s = s.fillet(.5 * size, lambda e: abs(e.midpoint[2] - size) + abs(e.midpoint[0] - size) < 1e-6 * size)
    assert s.volume / size**3 == pytest.approx(66 - np.pi * .09 + (1 - np.pi / 4) * .25 * 6 - typical.strip(.5, .25, .5, typical.chord(.3, .55)), rel=1e-10)


def test_sliver():
    """The rim of a hole comes over the border of the blend by little: the Boolean of the tools lost the sliver, up to 4e-5 of the length cubed."""
    m = sc.Model()
    edge = lambda e: abs(e.midpoint[2] - 17) + abs(e.midpoint[0] - 60) < 1e-6      # noqa: E731
    for over in (1e-3, .01, .03, .1, .3):
        h = m.cylinder(1.5, 20, origin=(50, 25, 13.5 + over), axis=(1, 0, 0))
        s = (m.box(60, 50, 17) - h).fillet(2., edge)
        z = 15 + over * (np.arange(20000) + .5) / 20000
        lost = np.mean(2 * np.sqrt(1.5**2 - (z - 13.5 - over)**2) * (2 - np.sqrt(4 - (z - 15)**2))) * over
        assert s.volume == pytest.approx(51000 - (1 - np.pi / 4) * 200 - np.pi * 22.5 + lost, abs=1e-8) and not s.check()


def test_several_radii_and_refusals():
    m = sc.Model()
    a, h = m.box(80, 60, 10) + m.box(10, 60, 30, origin=(0, 0, 10)), m.cylinder(3, 60, origin=(15.5, 30, -5))
    foot, rim = (lambda x, z: lambda e: abs(e.midpoint[0] - x) + abs(e.midpoint[2] - z) < 1e-6)(10, 10), lambda e: abs(e.midpoint[0] - 80) + abs(e.midpoint[2] - 10) < 1e-6      # noqa: E731
    r = {foot: 5., rim: 2.}
    assert (a - h).fillet(r).volume == pytest.approx((a.fillet(r) - h).volume, rel=1e-13)
    with pytest.raises(ValueError, match="cut another part of the solid"):      # a countersink that would grow into the wall
        (a - m.cone(3, 6, 3, origin=(16.5, 30, 7))).fillet(5., foot)
