"""Constraints, parts lists, mass and interference of assemblies, against closed formulas and against rebuilt assemblies."""
import math
from math import pi
import numpy as np
import pytest
import structcad as sc
from structcad.features import holes

near = lambda a, b, tol=1e-9: abs(a - b) <= tol * max(1, abs(b))
side = lambda f: f.type != "plane"


def stack(k=1.0):
    """Two plates and two pins; the second plate and the pins begin somewhere else."""
    m = sc.Model(L=60 * k, t=8 * k, d=10 * k, h=30 * k, a=20 * k)
    L, t, d, h, a = (m[n] for n in "LtdhA".replace("A", "a"))
    plate, cap = (m.box(L, 40 * k, t).hole(d / 2, (a, 20 * k, t)).hole(d / 2, (L - a, 20 * k, t)) for _ in "12")
    pin = m.cylinder(d / 2, h)
    A = sc.Assembly("stack").add(plate, "plate").add(cap, "cap", at=(5 * k, 3 * k, 50 * k), angle=0.3)
    A.add(pin, "pin1", at=(100 * k, 0, 0), angle=1, axis=(1, 0, 0)).add(pin, "pin2", at=(-50 * k, 0, 0))
    p, c = holes(plate), holes(cap)
    A.mate(("plate", "zmax"), ("cap", "zmin")).coaxial(("plate", p[0]), ("cap", c[0])).coaxial(("plate", p[1]), ("cap", c[1]))
    for i in (0, 1):
        A.coaxial(("cap", c[i]), (f"pin{i + 1}", side)).align(("cap", "zmax"), (f"pin{i + 1}", "end"), m["t"] / 4)
    return m, A


@pytest.mark.parametrize("k", [1e-3, 1.0, 1e3])
def test_stack(k):
    m, A = stack(k)
    s = A.solve()
    assert s.free == dict(plate=0, cap=0, pin1=1, pin2=1) and s.freedom == 2 and s.residual < 1e-12 and not s.redundant and not s.not_differentiable
    at = [M[:3, 3] / k for _, _, M in A.parts]
    assert np.allclose(at, [(0, 0, 0), (0, 0, 8), (20, 20, -12), (40, 20, -12)], atol=1e-9)
    # the top of the pin is at 2 t + t / 4, its length h and its place a or L - a
    want = dict(L=(0, 0, 1), t=(0, 0, 9 / 4), d=(0, 0, 0), h=(0, 0, -1), a=(-1, 0, 0))
    v = A.motion("pin2")
    assert np.abs(v[:2]).max() * k < 1e-9                                                # it does not tilt
    assert np.allclose(v[3:, [m.names.index(n) for n in "tdh"]].T, [want[n] for n in "tdh"], atol=1e-9)
    assert near(v[3, m.names.index("L")], 1) and near(v[3, m.names.index("a")], -1)


def test_mass_against_rebuilt():
    m, A = stack()
    A.solve()
    rho = {"plate": 7.8e-6, "cap": 7.8e-6, "pin": 2.7e-6}
    q = A.mass(rho)
    assert near(q["total"]["mass"], 2 * 7.8e-6 * (60 * 40 * 8 - 2 * pi * 25 * 8) + 2 * 2.7e-6 * pi * 25 * 30)
    for j, n in enumerate(m.names):
        e = 1e-4
        a, b = (A.rebuild(**{n: m.values[n] + s * e}).mass(rho) for s in (1, -1))
        for part in ("total", 1, 3):
            for w in ("mass", "center", "inertia"):
                assert np.allclose((np.array(a[part][w]) - b[part][w]) / (2 * e), q[part]["d_" + w][..., j], atol=1e-8 * np.abs(q[part][w]).max()), (n, part, w)
    one = sc.structural.mass_properties(m.collect(A.placed_shapes()), density=[7.8e-6] * 2 + [2.7e-6] * 2)["total"]      # the same from the shapes in place
    assert all(np.allclose(one[w], q["total"][w], rtol=1e-10, atol=1e-12) for w in one)
    with pytest.raises(ValueError, match="no density"):
        A.mass({"plate": 1.0})


def test_bill():
    m, A = stack()
    r = A.bill({"pin": ("steel", 7.85e-6), "cap": 1.0})
    assert [(x.number, x.name, x.count, x.parts, x.material) for x in r] == [(1, "plate", 1, (0,), ""), (2, "cap", 1, (1,), ""), (3, "pin", 2, (2, 3), "steel")]
    assert near(r[2].mass, 7.85e-6 * pi * 25 * 30) and r[0].mass is None
    B = sc.Assembly("two").add(A, "a").add(A, "b", at=(0, 0, 100))
    assert [x.count for x in B.bill()] == [2, 2, 4]
    with pytest.raises(ValueError, match="no part has the name 'nut'"):
        A.bill({"nut": 1.0})


def test_distances_and_angles():
    """A link between two pins: its position from two circles."""
    m = sc.Model(r=50.0, b=80.0)
    peg = m.cylinder(5, 10)
    link = m.box(100, 10, 5)
    A = sc.Assembly().add(m.box(200, 200, 5, origin=(-100, -100, -5)), "base").add(peg, "peg", at=(20, 40, 3))
    A.mate(("base", "zmax"), ("peg", "start")).distance(("base", (0, 0, 0)), ("peg", ((0, 0, 0), (0, 0, 1))), m["r"]).distance(("base", (m["b"], 0, 0)), ("peg", side), 60.0)
    s = A.solve()
    x = (50**2 - 60**2 + 80**2) / 160
    y = math.sqrt(2500 - x * x)
    assert np.allclose(A.parts[1][2][:3, 3], (x, y, 0), atol=1e-9) and s.free["peg"] == 1
    v = A.motion("peg")[3:]
    dx = np.array([50 / 80, 0.5 * (80**2 - 50**2 + 60**2) / 80**2])                       # derivatives by r and by b
    assert np.allclose(v[0], dx) and np.allclose(v[1], (np.array([50, 0]) - x * dx) / y)
    m = sc.Model(a=0.5)
    A = sc.Assembly().add(m.box(100, 20, 5), "arm").add(m.box(100, 20, 5), "link", at=(0, 0, 9))
    A.mate(("arm", "zmax"), ("link", "zmin")).coaxial(("arm", ((0, 0, 0), (0, 0, 1))), ("link", ((0, 0, 0), (0, 0, 1)))).angle(("arm", "ymax"), ("link", "ymax"), m["a"])
    A.parts[1] = (A.parts[1][0], "link", sc.Assembly().add(m.box(1, 1, 1), at=(0, 0, 9), angle=0.2).parts[0][2])
    s = A.solve()
    M = A.parts[1][2]
    assert s.freedom == 0 and near(math.atan2(M[1, 0], M[0, 0]), 0.5) and near(A.motion("link")[2, 0], 1)
    assert near(math.atan2(*A.rebuild(a=0.7).parts[1][2][[1, 0], 0]), 0.7)
    with pytest.raises(ValueError, match="larger than 0"):
        A.angle(("arm", "ymax"), ("link", "ymax"), 0.0)


def test_turned_around():
    """A part that begins upside down is turned."""
    m = sc.Model()
    A = sc.Assembly().add(m.box(10, 10, 2), "a").add(m.box(10, 10, 2), "b", at=(0, 0, 9), angle=pi, axis=(1, 0, 0))
    A.mate(("a", "zmax"), ("b", "zmin")).align(("a", "xmax"), ("b", "xmax")).align(("a", "ymax"), ("b", "ymax"))
    s = A.solve()
    assert s.freedom == 0 and np.allclose(A.parts[1][2], [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 2], [0, 0, 0, 1]], atol=1e-10)


def test_contradictions():
    m, A = stack()
    A.solve()
    before = [M.copy() for _, _, M in A.parts]
    A.distance(("plate", "zmin"), ("cap", "zmin"), -30.0)
    with pytest.raises(ValueError, match="Not fulfilled: .*distance plate"):
        A.solve()
    assert all(np.array_equal(a, M) for a, (_, _, M) in zip(before, A.parts))
    with pytest.raises(ValueError, match="call solve"):
        A.mass(1.0)
    # two pins in two holes whose distance is a parameter of one part only
    m = sc.Model(w=40.0)
    a, b = (m.box(100, 40, 5).hole(3, (20, 20, 5)).hole(3, (x, 20, 5)) for x in (60.0, 20 + m["w"]))
    A = sc.Assembly().add(a, "a").add(b, "b", at=(0, 0, 9)).mate(("a", "zmax"), ("b", "zmin"))
    for x, y in zip(holes(a), holes(b)):
        A.coaxial(("a", x), ("b", y))
    with pytest.warns(UserWarning, match="only for the present value"):
        s = A.solve()
    assert list(s.not_differentiable) == ["w"] and np.isnan(A.motion("b")).all()
    with pytest.raises(ValueError, match="no derivative with respect to w"):
        A.placed_shapes()
    with pytest.raises(ValueError, match="contradict"):
        A.rebuild(w=41.0)
    m = sc.Model()
    A = sc.Assembly().add(m.box(1, 1, 1), "a").add(m.box(1, 1, 1), "a").add(m.sphere(1), "s")
    for call, why in ((lambda: A.mate(("a", "zmax"), ("s", side)), "more than one"), (lambda: A.mate((0, "zmax"), ("s", side)), "a plane is needed"), (lambda: A.mate((0, "zmax"), (0, "zmin")), "moves as a whole"),
                      (lambda: A.mate((0, "top"), (1, "zmin")), "selects no face"), (lambda: A.coaxial((0, side), (1, "zmin")), "selects 12"), (lambda: A.mate((0, lambda f: True), (1, "zmin")), "different surfaces"),
                      (lambda: A.distance((0, (0, 0, 0)), (1, (0, 0, 0)), -1.0), "negative")):
        with pytest.raises(ValueError, match=why):
            call()
    assert not A.constraints


def test_positions_given_as_expressions():
    m = sc.Model(x=5.0, a=0.3)
    A = sc.Assembly().add(m.box(1, 1, 1), "a").add(m.box(2, 1, 1), "b", at=(m["x"], 2 * m["x"], 0), angle=m["a"])
    q = A.mass(1.0)[1]
    c, s = math.cos(.3), math.sin(.3)
    assert np.allclose(q["center"], (5 + c - s / 2, 10 + s + c / 2, .5)) and np.allclose(q["d_center"], [(1, -s - c / 2), (2, c - s / 2), (0, 0)])
    assert np.allclose(A.rebuild(x=6.0).parts[1][2][:3, 3], (6, 12, 0))
    B = sc.Assembly().add(A, "sub", at=(0, m["x"], 0), angle=pi / 2)                       # and of a part in a subassembly that moves too
    v = B.mass(1.0)[1]["d_center"]
    assert np.allclose(v[:, 0], (-2, 1 + 1, 0)) and np.allclose(v[:, 1], (-(c - s / 2), -s - c / 2, 0))


def test_interference():
    m = sc.Model(r=5.05, x=20.0)
    ring = m.box(40, 40, 10) - m.cylinder(5.0, 10, origin=(m["x"], 20, 0))
    A = sc.Assembly().add(ring, "ring").add(m.cylinder(m["r"], 30), "pin")
    A.coaxial(("ring", side), ("pin", side)).align(("ring", "zmax"), ("pin", "end"), 5.0).solve()
    c, = A.interference()
    assert c.state == "overlap" and near(c.volume, pi * (5.05**2 - 25) * 10) and np.allclose(c.volume_gradient, (2 * pi * 5.05 * 10, 0), atol=1e-7)
    assert A.contacts() == [] and A.rebuild(r=5.0).interference() == []
    c, = A.rebuild(r=5.0).contacts()
    assert c.state == "touch" and c.volume == 0
    B = A.rebuild(r=4.9)
    assert not B.interference()
    c, = B.clearance(0.2)
    assert c.state == "near" and near(c.distance, 0.1) and np.allclose(c.gradient, (-1, 0), atol=1e-8)
    with pytest.raises(ValueError, match="different models"):
        sc.Assembly().add(ring).add(sc.Model().box(1, 1, 1)).interference()


def test_head_on_its_seat():
    """Contact in a ring next to a hole, found with the smallest distance 0 (the search used to end before it began)."""
    m = sc.Model()
    b, q = m.box(20, 20, 8).hole(4.25, (10, 10, 8)), m.cylinder(4, 30, origin=(10, 10, -22)) + m.cylinder(6.5, 5.5, origin=(10, 10, 8))
    assert [c.state for c in m.clearance([b, q])] == ["touch"] and not m.clearance([b, q.translate(0, 0, 1e-6)])


def test_exploded():
    m, A = stack()
    A.solve()
    E = A.exploded(gap=3.0)
    box = [(np.asarray(s.bbox) @ M[:3, :3].T + M[:3, 3]) for s, _, M in E.placed()]
    box = [(np.minimum(*b), np.maximum(*b)) for b in box]
    for i, (a, b) in enumerate(box):
        for c, d in box[:i]:
            assert np.maximum(a - d, c - b).max() > 3 - 1e-6                             # the boxes have the gap in at least one direction
    assert len(E.trails) == 2 and all(np.allclose((t[1] - t[0])[:2], 0) for t in E.trails) and len(A.trails) == 0
    E = A.exploded(directions={"pin1": (1, 0, 0)})
    assert E.parts[2][2][0, 3] > 60 and near(E.parts[2][2][2, 3], -12 + E.parts[1][2][2, 3] - 8)


def test_many_parts():
    """100 pins in 100 holes: 600 unknowns."""
    import time
    m = sc.Model(p=10.0)
    a = m.box(101, 101, 5)
    pin = m.cylinder(2, 8)
    A = sc.Assembly().add(a, "a")
    for i in range(100):
        A.add(pin, f"pin{i}", at=(3 * i, 200, 5 + i))
        A.coaxial(("a", ((m["p"] * (i % 10) + 3, m["p"] * (i // 10) + 3, 0), (0, 0, 1))), (f"pin{i}", side)).mate(("a", "zmax"), (f"pin{i}", "start"))
    t = time.time()
    s = A.solve()
    assert time.time() - t < 20 and s.freedom == 100 and np.allclose(A.motion("pin57")[3:, 0], (7, 5, 0), atol=1e-7) and np.allclose(A.parts[58][2][:3, 3], (73, 53, 5), atol=1e-8)
