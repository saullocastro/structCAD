"""Names of curves, selection by tags and rules, texts of the objects."""
import math
import pytest
import structcad as sc
from collections import Counter

X, Y, Z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
# two bodies of the size k and the kinds of the edges where their surfaces meet
MEET = {
    "cylinder across": (lambda m, k: (m.box(9*k, 9*k, 4*k, center=(0, 0, 0)), m.cylinder(2*k, 9*k, center=(0, 0, 0))), {"circle"}),
    "cylinder along": (lambda m, k: (m.cylinder(4*k, 5*k), m.box(3*k, 20*k, 20*k, center=(3*k, 0, 0))), {"line", "circle"}),
    "cylinder inclined": (lambda m, k: (m.box(20*k, 20*k, 4*k, center=(0, 0, 0)), m.cylinder(2*k, 40*k, center=(0, 0, 0), axis=(.3, 0, 1))), {"intersection"}),
    "cylinder almost across": (lambda m, k: (m.box(20*k, 20*k, 4*k, center=(0, 0, 0)), m.cylinder(2*k, 40*k, center=(0, 0, 0), axis=(1e-6, 0, 1))), {"intersection"}),
    "sphere": (lambda m, k: (m.sphere(3*k), m.box(9*k, 9*k, 9*k, origin=(k, -4*k, -3.3*k))), {"circle"}),
    "spheres": (lambda m, k: (m.sphere(3*k), m.sphere(2*k, (2*k, k, k))), {"circle"}),
    "sphere on a cylinder": (lambda m, k: (m.sphere(3*k), m.cylinder(k, 9*k, center=(0, 0, 0))), {"circle"}),
    "sphere beside a cylinder": (lambda m, k: (m.sphere(3*k), m.cylinder(k, 9*k, center=(.1*k, 0, 0))), {"intersection"}),
    "cone through its tip": (lambda m, k: (m.cone(3*k, 0, 5*k), m.box(9*k, 9*k, 9*k, origin=(0, -4*k, -k))), {"line", "circle"}),
    "cone beside its tip": (lambda m, k: (m.cone(3*k, 0, 5*k), m.box(9*k, 9*k, 9*k, origin=(.1*k, -4*k, -k))), {"intersection", "circle"}),
    "torus": (lambda m, k: (m.torus(5*k, k), m.box(20*k, 20*k, 20*k, origin=(0, -10*k, -10*k))), {"circle"}),
    "parallel cylinders": (lambda m, k: (m.cylinder(3*k, 5*k), m.cylinder(3*k, 5*k, origin=(2*k, k, 0))), {"line", "circle"}),
    "crossing cylinders": (lambda m, k: (m.cylinder(3*k, 9*k, center=(0, 0, 0)), m.cylinder(2*k, 9*k, center=(0, 0, 0), axis=X)), {"intersection"}),
}


@pytest.mark.parametrize("name", MEET)
def test_kind_of_an_intersection(name):
    """The same names in every place, direction and size, and after a rebuild there and back."""
    make, kinds = MEET[name]
    m = sc.Model(k=1.0, t=0.0, x=0.0)
    new = []
    for how in (lambda s: s, lambda s: s.rotate(.7 + m["t"], axis=(1, 2, 3)), lambda s: s.rotate(m["t"] + 2.1, axis=(-1, .2, .5)).translate(1e3 + m["x"], -300, 77)):
        a, b = (how(s) for s in make(m, m["k"]))
        s = a - b
        old = {e.index for q in (a, b) for e in q.edges}
        have = lambda s: Counter(e.type for e in s.edges)
        met = {e.type for e in s.edges if e.index not in old} - ({"line"} if "line" not in kinds else set())       # planes cut the edges of a box into new lines
        assert met == kinds
        new.append(have(s))
        for change in (dict(t=.123), dict(k=1e-3), dict(k=731.), dict(t=-1.7, x=12.3)):
            assert have(s.rebuild(**change)) == new[-1] and have(s.rebuild(**change).rebuild(k=1., t=0., x=0.)) == new[-1]
    assert new[0] == new[1] == new[2]


def test_unit_tangent():
    m = sc.Model()
    for s in (m.box(70, .3, 5), m.cylinder(3, 8) - m.cylinder(1, 9, axis=X), m.spline([(0, 0, 0), (3, 9, 0), (5, 1, 1)])):
        for e in s.edges:
            assert e.tangent == e.tangent_at(.5)
            for f in (0, .3, 1):
                assert math.hypot(*e.tangent_at(f)) == pytest.approx(1, abs=1e-15)
    a, b = (v.point for v in m.line((1, 2, 3), (5, 5, 3)).edges[0].vertices)
    assert m.line(a, b).edges[0].tangent == pytest.approx((.8, .6, 0), abs=1e-15)


def test_tag_of_a_face_selects_the_edges_around_it():
    m = sc.Model(r=1.0, h=10.0)
    b = m.box(40, 30, m["h"]) - m.cylinder(5, m["h"], origin=(20, 15, 0)).tag("hole")
    around = lambda tag: lambda e: any(tag in f.tags for f in e.faces) and not e.smooth
    for tag, n in (("zmax", 6), ("hole", 4)):                                 # rims of two halves; the seams of the hole are no corners
        s, t = b.fillet(m["r"], tag), b.fillet(m["r"], around(tag))
        assert s.volume == pytest.approx(t.volume, rel=1e-14) and len([e for e in b.edges if around(tag)(e)]) == n
        assert b.chamfer(m["r"], tag).volume == pytest.approx(b.chamfer(m["r"], around(tag)).volume, rel=1e-14)
        assert s.rebuild(h=12.).volume == pytest.approx(t.rebuild(h=12.).volume, rel=1e-14)
    e = max(b.edges, key=lambda e: e.midpoint[0])
    e.tag("one")                                                              # a tag of an edge selects this edge only
    assert b.chamfer(1, "one").volume == pytest.approx(b.chamfer(1, [e]).volume, rel=1e-14)
    assert b.fillet({"zmax": 1.0, "hole": .5}).check() == []


def test_texts():
    m = sc.Model(L=100.0, t=0.5)
    b = m.box(m["L"], 60, m["t"])
    assert repr(m) == "<Model: L=100, t=0.5>" and repr(sc.Model()) == "<Model: no parameters>"
    assert repr(b.faces_with("zmax")[0]).endswith("plane, area 6000, normal (0, 0, 1) at (50, 30, 0.5), tags 'end', 'zmax'>")
    e = next(e for e in b.edges if e.midpoint == (50, 0, 0))
    assert repr(e).endswith(": line, length 100, middle (50, 0, 0)>") and repr(e.vertices[1]).endswith(": (100, 0, 0)>")
    assert repr(sc.Assembly("joint").add(b, "plate").add(b, at=(0, 0, 1))) == "<Assembly 'joint': 2 parts: plate, plate>"
