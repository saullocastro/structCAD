"""Small calls that the users of structKBE missed: centroid of an edge, names that do not exist, tags of edges by a rule, derivatives of expressions, one edge for a smooth offset, lengths that turn negative."""
import copy
from math import pi

import numpy as np
import pytest

import structcad as sc


# ---- centroid and measure of a single edge or face
def test_centroid_of_an_edge():
    """Closed formulas: the middle of a line, and 2 r sin(w/2) / w for an arc with the angle w; the derivatives too."""
    m = sc.Model(r=2., w=1.1)
    e = m.arc(m["r"], 0, m["w"]).edges[0]
    r, w = 2., 1.1
    x = r * np.sin(w) / w, r * (1 - np.cos(w)) / w, 0
    assert isinstance(e.centroid, tuple) and e.centroid == pytest.approx(x, abs=1e-13)
    q = e.measure()
    assert q["measure"] == pytest.approx(e.length, rel=1e-14) and np.allclose(q["d_measure"], [w, r], atol=1e-12)
    d = [[np.sin(w) / w, r * (np.cos(w) / w - np.sin(w) / w**2)], [(1 - np.cos(w)) / w, r * (np.sin(w) / w - (1 - np.cos(w)) / w**2)], [0, 0]]
    assert np.allclose(q["d_centroid"], d, atol=1e-12)
    line = m.line((1, 2, 3), (4, 4, 4)).edges[0]
    assert line.centroid == pytest.approx(line.midpoint, abs=1e-14)


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
def test_centroids_add_up(k):
    """The edges of a shape with intersection curves: their centroids, weighted with the lengths, give that of the wires."""
    m = sc.Model(r=.4 * k)
    s = m.box(2 * k, 2 * k, k) - m.cylinder(m["r"], 3 * k, origin=(k, k, -k), axis=(.3, 0, 1))
    E = s.edges
    assert any(e.type == "intersection" for e in E)
    q, L = [e.measure() for e in E], s.measure(1)
    assert np.allclose(sum(p["measure"] * p["centroid"] for p in q), L["measure"] * L["centroid"], rtol=1e-11)
    assert np.allclose(sum(np.outer(p["centroid"], p["d_measure"]) + p["measure"] * p["d_centroid"] for p in q), np.outer(L["centroid"], L["d_measure"]) + L["measure"] * L["d_centroid"], atol=1e-9 * k)
    f = s.faces[0]
    assert np.allclose(f.measure()["centroid"], f.centroid)


def test_message_names_the_nearest_attribute():
    m = sc.Model(a=1.)
    b = m.box(m["a"], 1, 1)
    e, f, v = b.edges[0], b.faces[0], b.vertices[0]
    for q, name, text in ((e, "mid_point", "'midpoint'"), (e, "center", "centroid, or midpoint"), (e, "centriod", "'centroid'"), (e, "start", r"vertices\[0\].point"), (f, "centre", "centroid, or point"), (f, "normals", "'normal'"),
                          (v, "x", "use point"), (b, "volumes", "'volume'"), (b, "union", "fuse"), (m, "cilinder", "'cylinder'")):
        with pytest.raises(AttributeError, match=f"{type(q).__name__} has no '{name}'.*{text}"):
            getattr(q, name)
    for q in (b, m, e):                                                  # what programs try, and what has no neighbour
        assert not hasattr(q, "__array__") and not hasattr(q, "_repr_html_") and not hasattr(q, "zzzz")
    assert copy.copy(e) == e
