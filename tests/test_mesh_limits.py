"""Quadrilaterals beside holes, sizes from the curvature with their limits and messages, equal meshes on opposite faces."""
import math
import warnings
import numpy as np
import pytest
import structcad as sc
from structcad.mesh import mesh_shape


def concave(M):
    """Number of quadrilaterals with a corner of 180 degrees or more."""
    X = M.nodes[M.cells["quad4"]]
    n = np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 1])
    c = [np.einsum("ij,ij->i", np.cross(X[:, (i + 1) % 4] - X[:, i], X[:, (i + 3) % 4] - X[:, i]), n) for i in range(4)]
    return int((np.min(c, 0) <= 0).sum())


def messages(shape, size, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        M = shape.mesh(size, **kw)
    return M, [str(q.message) for q in w]


def test_no_concave_quadrilaterals_beside_holes():
    """Two triangles that meet at a node of the rim were joined to a quadrilateral with a corner of 216 degrees."""
    rng, bad = np.random.default_rng(3), 0
    for i in range(30):
        m = sc.Model()
        s = m.rect(4, 2) if i % 2 else m.cylinder(1, 3).sheet("side")
        for _ in range(3):
            r, a = rng.uniform(.05, .4), rng.uniform(0, 6)
            s = s - (m.disk((rng.uniform(.5, 3.5), rng.uniform(.5, 1.5), 0), r) if i % 2 else m.cylinder(r, 3, origin=(0, 0, rng.uniform(.5, 2.5)), axis=(math.cos(a), math.sin(a), 0)))
        for h, angle in ((.1, .2), (.3, .35), (.8, .55)):
            M, text = messages(s, h, element="quad", angle=angle)
            n = concave(M)
            assert (n > 0) == any("concave" in t for t in text)
            assert M.measure() == pytest.approx(s.area, rel=.05)
            bad += n > 0
    assert bad <= 1


def foil(te, chord=100, span=300):
    m = sc.Model()
    half = lambda x: .6 * (.2969 * np.sqrt(x) - .126 * x - .3516 * x**2 + .2843 * x**3 - .1036 * x**4) * chord + te * x
    up, r = [(chord * a, half(a), 0) for a in np.linspace(0, 1, 14)**1.7], half(1.)
    return m.face(m.wire(m.spline(up), m.arc3((chord, r, 0), (chord + r, 0, 0), (chord, -r, 0)), m.spline([(a, -b, c) for a, b, c in up[::-1]]))).extrude(span)


@pytest.mark.parametrize("te", [.1, .001])
def test_a_thin_trailing_edge_does_not_flood_the_mesh(te):
    s = foil(te)
    s = sc.Shape(s.model, sc._core.Body.of([f.index for f in s.faces], [], []))
    M, text = messages(s, 10)
    assert len(M.nodes) < 30000                                           # 150 000 on the surface for 0.1 without a limit
    note, = [t for t in text if "small for elements" in t]
    named = {int(k) for k in note.split("faces ")[1].split(" are small")[0].split(", ")}
    assert next(f.index for f in s.faces if f.type == "cylinder") in named
    assert not any("small for elements" in t for t in messages(s, 40, min_size=4)[1])       # the user has decided


def test_the_message_names_the_faces_that_make_a_large_mesh():
    s = sc.Model().box(150, 20, 20).fillet(.2, lambda e: abs(e.tangent()[0]) > .9 and e.midpoint[2] > 10)
    s = s.sheet()
    M, text = messages(s, 10, min_size=0)
    note, = [t for t in text if "the size alone needs" in t]
    round_ = {f.index for f in s.faces if f.type != "plane"}
    assert {int(k) for k in note.split("faces ")[1].split(" gives")[0].split(", ")} <= round_
    assert len(messages(s, 10)[0].nodes) < len(M.nodes) / 2


def test_small_radii_are_followed_down_to_the_limit():
    s = sc.Model().cylinder(1, 10)
    M, text = messages(s, 2)                                              # not a small radius: 0.35 rad as before
    assert not text and M.measure() == pytest.approx(s.volume, rel=.03)
    assert len(M.nodes) == len(s.mesh(2, min_size=0).nodes)
    for size in (.4, 1.):                                                 # the small radius is the part itself
        c = sc.Model().cone(.1, 0, 2)
        assert c.mesh(size).measure() == pytest.approx(c.volume, rel=.04)
    q = sc.Model().cylinder(1, 10).sheet("side").mesh(2, element="quad", min_size=1)
    a = q.nodes[q.cells["quad4"]]
    assert np.linalg.norm(a - np.roll(a, 1, 1), axis=2).max() > .8       # the limit holds for the elements and not for twice their size
    with pytest.raises(ValueError, match="min_size"):
        mesh_shape(s, 1, min_size=-1)
