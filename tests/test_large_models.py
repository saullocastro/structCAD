"""The cost of an operation follows the shape and not the model that it is in."""
import time
import numpy as np
import pytest
import structcad as sc


def best(f, n=5):
    r = []
    for _ in range(n):
        t = time.perf_counter()
        f()
        r.append(time.perf_counter() - t)
    return min(r)


def model(extra):
    m = sc.Model(a=1.0, b=2.0)
    q = m["a"]
    for _ in range(extra // 2):
        q = q * 1.0000001 + 1e-9
    return m


def ways(m):
    """Operations on a small shape, each new for every call where results are kept."""
    box = m.box(m["a"], m["b"], 1)
    mesh = box.mesh(1.0)
    line = m.polyline([(m["a"] * i, m["b"] * (i % 7), 0) for i in range(100)])
    face = box.faces[0]
    return {"rebuild": lambda: line.rebuild(a=1.1), "face area": lambda: face.area, "volume": lambda: box.volume, "measure": lambda: box.translate(1).measure(),
            "derivatives of a mesh": lambda: mesh.sensitivity("a"), "adjoint": lambda: mesh.vjp(mesh.nodes), "morph": lambda: mesh.morph(a=1.0 + 1e-9 * time.perf_counter()),
            "copy": lambda: box.rotate(m["a"]), "distance": lambda: box.distances([(3, 3, 3)], gradient=True), "unify": lambda: box.unify()}


def test_unrelated_expressions_cost_nothing():
    small, large = ways(model(0)), ways(model(300_000))
    for k in small:                                          # one pass over the whole graph takes 5 to 30 ms
        a, b = best(small[k]), best(large[k])
        assert b < 3 * a + 2e-3, f"{k}: {1e3 * a:.2f} ms alone, {1e3 * b:.2f} ms in a large model"


def test_rebuild_copies_every_expression_once():
    m = sc.Model(a=1.0)
    q = m["a"]
    for _ in range(40):
        q = q + q * 0.5                                      # 2^40 paths through the graph
    s = m.box(q, q, 1)
    r = s.rebuild(a=2.0)
    assert r.volume == pytest.approx(4 * s.volume, rel=1e-12)
    assert r.measure()["d_measure"][0] == pytest.approx(2 * s.measure()["d_measure"][0], rel=1e-12)
    w = m.wedge(m["a"], 1, 1, top=(q, q, 0, 1)) if q.value <= 1 else m.wedge(m["a"], 1, 1, top=(m["a"], m["a"], 0, 1))
    top = m["a"] * 0.5
    w = m.wedge(m["a"], 1, 1, top=(top, top, 0, 1))          # the same expression twice makes an edge; it is still one after the copy
    assert len(w.rebuild(a=3.0).faces) == len(w.faces) == 5


def test_long_chains_of_expressions_and_of_measured_points():
    m = sc.Model(a=1.0)
    q = m["a"]
    for _ in range(200_000):
        q = q + 1e-6
    assert m.box(q, 1, 1).rebuild(a=2.0).measure()["d_measure"][0] == pytest.approx(1)
    p = (m["a"], 0, 0)                                       # every point is measured on the edge before
    for _ in range(3000):
        e = m.line(p, (p[0] + 1, 0, 0)).edges[0]
        p = tuple(a - 0.5 * b for a, b in zip(e.expr(0.5), (1.0, 0.0, 0.0)))
    d = m.line((0, 0, 0), p).measure()
    assert d["measure"] == pytest.approx(1, abs=1e-9) and d["d_measure"][0] == pytest.approx(1)


FUNCTIONS = [(sc.atan, np.arctan, 0.7), (sc.atan, np.arctan, -30.0), (sc.sinh, np.sinh, 1e-9), (sc.sinh, np.sinh, 1.3), (sc.cosh, np.cosh, -0.4), (sc.tanh, np.tanh, 0.9), (sc.tanh, np.tanh, 30.0),
             (sc.asinh, np.arcsinh, -5e3), (sc.asinh, np.arcsinh, 0.2), (sc.acosh, np.arccosh, 1.7), (sc.atanh, np.arctanh, 0.6), (sc.log10, np.log10, 1e3), (abs, np.abs, -2.5), (abs, np.abs, 2.5),
             (lambda q: sc.hypot(q, 3.0), lambda q: np.hypot(q, 3.0), 4.0), (lambda q: sc.minimum(q, 3.0), lambda q: np.minimum(q, 3.0), 4.0), (lambda q: sc.minimum(q, 3.0), lambda q: np.minimum(q, 3.0), 2.0),
             (lambda q: sc.maximum(q, q * q), lambda q: np.maximum(q, q * q), 4.0), (lambda q: 2.0**q, lambda q: 2.0**q, 1.5)]


@pytest.mark.parametrize("k", range(len(FUNCTIONS)))
def test_functions_of_expressions(k):
    f, g, x = FUNCTIONS[k]
    m = sc.Model(x=x)
    e = f(m["x"])
    d = m.point((e, 0, 0)).measure(0)["d_centroid"][0, 0]
    z = g(np.longdouble(x) + np.array([-1, 1]) * np.longdouble(1e-6) * max(1, abs(x)))
    assert e.value == pytest.approx(float(g(x)), rel=4e-16, abs=0)
    assert d == pytest.approx(float((z[1] - z[0]) / (2e-6 * max(1, abs(x)))), rel=1e-8, abs=1e-18)
    p = m.point((e, 0, 0)).rebuild(x=x * 0.99 if x != 1.7 else 1.8)
    assert p.vertices[0].point[0] == pytest.approx(float(g(p.model.values["x"])), rel=4e-16)
    if f is not abs and k < len(FUNCTIONS) - 1:
        assert f(x).is_constant


def test_minimum_is_chosen_again():
    m = sc.Model(a=1.0)
    s = m.box(sc.minimum(m["a"], 2.0), sc.maximum(m["a"], 2.0), 1)
    assert [round(s.rebuild(a=a).volume, 12) for a in (1.0, 3.0)] == [2.0, 6.0]
    assert np.allclose(s.mesh(1.0).morph(a=3.0).max(0), (2, 3, 1))


def test_meshes_do_not_depend_on_the_number_of_threads(monkeypatch):
    """Faces are triangulated side by side; narrow ribs make inner edges between nodes that two faces share, where one face depends on another."""
    m = sc.Model()
    s = m.fuse([m.box(60, 20, 1)] + [m.box(1, 20, 4, origin=(5 * i + 2, 0, 1)) for i in range(12)])
    M = []
    for n in ("1", "2", "5"):
        monkeypatch.setenv("OMP_NUM_THREADS", n)
        M.append(s.mesh(2., order=2))
    for q in M[1:]:
        assert np.array_equal(M[0].nodes, q.nodes) and all(np.array_equal(c, q.cells[k]) for k, c in M[0].cells.items())
