"""Draft of walls that have blends at the foot or the top (verification/blends/drafts_blended.py has the random parts)."""
import os
import sys
import pytest
import structcad as sc
sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verification", "blends"))
import drafts_blended  # noqa: E402
import typical  # noqa: E402
import typical_sc  # noqa: E402

Z = (0, 0, 1)
side = lambda f: f.type == "plane" and abs(f.normal[2]) < 1e-9


@pytest.mark.parametrize("seed", range(1000, 1030))
def test_random(seed):
    """A rule for points without a kernel, and the other order: first the draft, then the blends."""
    name, what, why, _ = drafts_blended.run(seed)
    assert what in ("right", "impossible"), (name, why)


@pytest.mark.parametrize("name", ["draft_round_boss_blended", "draft_wall_blended", "shared_boss_foot", "shared_blades"])
def test_formula(name):
    c = typical.CASES[name]
    r = typical_sc.run(name, c, None)
    assert r["volume"] == pytest.approx(typical.exact[name](**c["p"]), rel=1e-12)
    assert not r["defects"] and not r["accidental"] and max(r["gradient"]) < 1e-9


@pytest.mark.parametrize("n", [1e-3, 1, 1e3])
def test_scales_and_tags(n):
    m = sc.Model()
    s = (m.box(6 * n, 5 * n, n) + m.box(3 * n, 2 * n, 2 * n, origin=(1.5 * n, 1.5 * n, n)).tag("boss"))
    foot = lambda e: abs(e.midpoint[2] - n) < 1e-6 * n and .5 * n < e.midpoint[0] < 5.5 * n and .5 * n < e.midpoint[1] < 4.5 * n
    walls = lambda f: "boss" in f.tags and side(f)
    a = s.fillet(.3 * n, foot).draft(.08, walls, ((0, 0, n), Z))
    b = s.draft(.08, walls, ((0, 0, n), Z)).fillet(.3 * n, foot)
    assert a.volume == pytest.approx(b.volume, rel=1e-10) and not a.check()
    assert sorted(f.tags for f in a.faces) == sorted(f.tags for f in b.faces)      # and no marks of the operation


def test_two_sides():
    """An angle on each side of the neutral plane, with blends at both ends of the walls."""
    m = sc.Model(r=.3, a=.05, b=.08)
    s = m.box(4, 3, 2)
    level = lambda e: abs(abs(e.midpoint[2] - 1) - 1) < 1e-9
    a = s.fillet(m["r"], level).draft(m["a"], side, ((0, 0, .9), Z), other=m["b"])
    b = s.draft(m["a"], side, ((0, 0, .9), Z), other=m["b"]).fillet(m["r"], level)
    assert a.volume == pytest.approx(b.volume, rel=1e-12) and a.measure()["d_measure"] == pytest.approx(b.measure()["d_measure"], rel=1e-9)


def test_refused():
    """The radius does not fit on the drafted wall, or the round face is no blend of one radius."""
    m = sc.Model()
    s = m.box(4, 3, 2).fillet(.3, lambda e: e.type == "line")
    with pytest.raises(ValueError, match=r"draft: .*the blend at \(.*cannot be made on the drafted wall"):
        s.draft(.1, side, ((0, 0, 0), Z))
    s = m.box(4, 3, 2).fillet((.2, .4), lambda e: abs(e.midpoint[2] - 2) + abs(e.midpoint[1]) < 1e-9, between=((0, 0, 2), (4, 0, 2)))
    with pytest.raises(ValueError, match="draft"):
        s.draft(.1, lambda f: side(f) and abs(f.normal[1] + 1) < 1e-9, ((0, 0, 0), Z))
