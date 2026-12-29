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


# ---- tags of edges
def clamped(m, **kw):
    """A plate whose left edge has a tag, as recipe."""
    return m.rect(m["L"], 2, **kw).tag_edges("clamped", lambda e: abs(e.midpoint[0]) < 1e-9 * m["L"].value)


def total(s, tag="clamped"):
    return round(sum(e.length for e in s.edges_with(tag)), 9)


def test_the_operand_keeps_its_edges():
    m = sc.Model(L=4.)
    b = m.box(m["L"], 2, 1)
    t = b.tag_edges("root", lambda e: e.midpoint[0] == 0)
    assert len(t.edges_with("root")) == 4 and not b.edges_with("root") and not t.check()
    assert t.volume == b.volume and len(t.faces) == 6 and len(t.edges) == 12 and len(t.vertices) == 8
    assert np.array_equal(t.measure()["d_moments"], b.measure()["d_moments"])
    assert sorted(f.tags for f in t.faces) == sorted(f.tags for f in b.faces)
    assert len(b.tag_edges("all").edges_with("all")) == 12 and len(b.tag_edges("rim", "zmax").edges_with("rim")) == 4 and len(b.tag_edges("one", "zmax & ymax").edges_with("one")) == 1
    assert b.tag_edges("e", b.edges[:2]).edges_with("e")[0].tags == ["e"]
    twice = t.tag_edges("side", "root")                                  # a name that extrusions give to faces is one of the user here
    assert twice.edges_with("side")[0].tags == ["root", "side"] and not twice.edges_with("side")[0]._i["automatic"]
    seam = m.cylinder(1, 2).tag_edges("seam", lambda e: e.type == "line")      # a rule is taken at its word
    assert len(seam.edges_with("seam")) == 2 and len(m.cylinder(1, 2).tag_edges("rims", "side").edges_with("rims")) == 4
    for bad in (lambda e: False, "nothing", []):
        with pytest.raises(ValueError, match="no edge"):
            b.tag_edges("x", bad)
    with pytest.raises(ValueError, match="with a tag or a rule"):
        b.tag_edges("e", b.edges[:2]).rebuild(L=5.)
    with pytest.raises(ValueError, match="the shape has none"):
        m.point((0, 0, 0)).tag_edges("x")


OPERATIONS = {
    "translate": (lambda m, s: s.translate(1, 0, 0), 2), "rotate": (lambda m, s: s.rotate(.3), 2), "mirror": (lambda m, s: s.mirror((1, 0, 0)), 2), "scale": (lambda m, s: s.scale(2), 4),
    "repeat": (lambda m, s: s.repeat(3, (0, 0, 1)), 6), "named copies": (lambda m, s: s.repeat(2, (0, 0, 1), name="ply"), 4),
    "divided by a cut": (lambda m, s: s - m.disk(.25, (0, 1, 0)), 1.5), "divided by a fragment": (lambda m, s: s | m.rect(1, 1, origin=(0, 0, 0), normal=(0, -1, 0)).translate(0, 1, 0), 2),
    "fuse": (lambda m, s: s + m.rect(1, 2, origin=(m["L"], 0, 0)), 2), "inside of a sheet": (lambda m, s: s | m.rect(1, 2, origin=(-1, 0, 0)), 2), "common": (lambda m, s: s & m.rect(1, 1), 1),
    "of the tool": (lambda m, s: m.box(9, 9, 1, origin=(0, -3, 0)) | s, 2), "tagged again": (lambda m, s: s.tag("skin").tag_edges("free", lambda e: e.midpoint[0] > .1), 2),
}


@pytest.mark.parametrize("name", OPERATIONS)
def test_tags_of_edges_pass_through(name):
    """The length with the tag after an operation, for the parameters at hand, after a rebuild and in a model that is carried."""
    f, length = OPERATIONS[name]
    m = sc.Model(L=4.)
    s = f(m, clamped(m))
    n = m.at(L=5.)
    for q in (s, s.rebuild(L=6.), s.rebuild(L=6.).rebuild(L=3.), n.carry({"a": [s]})["a"][0]):
        assert total(q) == pytest.approx(length, abs=1e-9) and not q.check()


def test_tags_of_edges_on_solids():
    m = sc.Model(r=.2, h=1.)
    b = m.box(4, 2, m["h"]).tag_edges("load", lambda e: e.midpoint[0] == 4 and e.midpoint[2] > .9 * m["h"].value)
    for s, length in ((b.fillet(m["r"], "zmin"), 2), (b.fillet(m["r"], lambda e: abs(e.tangent[2]) > .9), 2 - 2 * .2), (b.chamfer(.1, "xmin & zmax"), 2), (b.hole(.1, (1, 1, 1)), 2), (b.shell(.1, "zmin"), 2 + 1.8),      # the edge inside as well, as with faces
                     
                      (b - m.box(1, 1, 1, origin=(3.5, .5, .5)), 1), (b.draft(.05, "ymin", "zmax"), 2)):
        for q in (s, s.rebuild(h=1.2)):
            assert total(q, "load") == pytest.approx(length, abs=1e-9), s._recipe[0]
    gone = b.fillet(m["r"], "load")                                      # the edge vanishes, and the tag with it
    assert not gone.edges_with("load") and len(gone.faces_with("fillet")) == 1


def test_tags_of_edges_in_meshes_and_files(tmp_path):
    m = sc.Model(L=4.)
    s = clamped(m) - m.disk(.3, (1, 1, 0))
    solid = (m.box(m["L"], 2, 1) - m.cylinder(.2, 1, origin=(1, 1, 0))).tag_edges("clamped", "xmin & zmin")
    for q, el in ((s, "tri"), (s, "quad"), (solid, "tet")):
        mesh = q.mesh(.5, element=el, order=2)
        n = mesh.nodes_of("clamped")
        x = mesh.nodes[n]
        assert (abs(x[:, 0]) < 1e-12).all() and np.ptp(x[:, 1]) == pytest.approx(2) and (abs(x[:, 2]) < 1e-12).all()
        plain = q._recipe[1][0].mesh(.5, element=el, order=2) if q is solid else None
        assert plain is None or len(plain.nodes) == len(mesh.nodes)      # the tag does not change the mesh
        assert np.array_equal(mesh.nodes[n], mesh.morph()[n]) and abs(mesh.jacobian()[n]).max() < 1e-12
        a = sc.io.numbering(mesh)
        assert np.array_equal(np.sort(a["nodes"][n]), a["node_sets"]["clamped"])
        mesh.export(str(tmp_path / "a.inp"))
        t = (tmp_path / "a.inp").read_text().split("*NSET, NSET=clamped\n")[1].split("*")[0]
        assert sorted(int(i) for i in t.replace("\n", ",").split(",") if i.strip()) == a["node_sets"]["clamped"].tolist()
        # Gmsh: line elements in a physical group of dimension 1, with the numbers that numbering() gives
        mesh.export(str(tmp_path / "a.msh"))
        t = (tmp_path / "a.msh").read_text()
        g = next(l for l in t.splitlines() if l.endswith('"clamped"')).split()
        E = [l.split() for l in t.split("$Elements\n")[1].split("$End")[0].splitlines()[1:]]
        lines = [e for e in E if e[1] == "8"]
        assert g[0] == "1" and all(e[3] == g[1] for e in lines) and {int(i) for e in lines for i in e[5:]} == set((a["nodes"][n]).tolist())
        b = sc.io.numbering(mesh, ".msh")
        assert [int(e[0]) for e in lines] == b["element_sets"]["clamped"].tolist() == sorted(b["elements"]["line3"][b["elements"]["line3"] > 0].tolist())
        assert [int(e[0]) for e in E] == list(range(1, len(E) + 1))
    assert len(s.mesh(.5, sizes={"clamped": .1}).nodes_of("clamped")) == 21


def test_the_marks_of_fillets_make_no_lines_for_gmsh(tmp_path):
    b = sc.Model().box(4, 3, 2).fillet(.3, "zmax & ymax")
    assert b.edges_with("blend")
    for s, tagged in ((b, False), (b.tag_edges("foot", "zmin"), True)):
        mesh = s.mesh(1.)
        mesh.export(str(tmp_path / "a.msh"))
        t = (tmp_path / "a.msh").read_text()
        kinds = [l.split()[1] for l in t.split("$Elements\n")[1].splitlines()[1:-1]]
        assert ("1" in kinds) == tagged and len(kinds) == sum(len(c) for c in (*mesh.surface_cells.values(), *mesh.solid_cells.values())) + (len(mesh.cells_of("foot")["line2"]) if tagged else 0)


# ---- derivatives of expressions
def test_gradient_of_expressions():
    m = sc.Model(a=3., b=4., **{f"p{i}": float(i) for i in range(1, 12)})
    a, b, p = m["a"], m["b"], m["p11"]
    d = m.gradient(sc.hypot(a, b) * p)
    assert d.shape == (13,) and np.allclose(d[[0, 1, 12]], [.6 * 11, .8 * 11, 5], rtol=1e-14) and not d[2:12].any()
    X = [[a * b, 1.], [sc.sin(a), b / a]]
    g = m.gradient(X)
    assert g.shape == (2, 2, 13) and np.allclose(g[..., :2], [[[4, 3], [0, 0]], [[np.cos(3), 0], [-4 / 9, 1 / 3]]], atol=1e-15)
    assert np.array_equal(m.gradient(np.array(X, object)), g) and np.array_equal(m.sensitivity(X, "b"), g[..., 1]) and np.array_equal(m.sensitivity(X, ["p1", "a"]), g[..., [2, 0]])
    assert m.sensitivity(a * b, "a") == 4 and type(m.sensitivity(a * b, "a")) is float and m.gradient(2.).tolist() == [0.] * 13 and m.gradient([]).shape == (0, 13)
    n = m.at(a=5.)
    assert n.sensitivity(n.carry(a * b), "b") == 5


def test_gradient_agrees_with_lengths_and_measured_places():
    """The length of a line, as structKBE took it; a vertex that is only known as a solution, against its closed formula; a function with rebuilds."""
    m = sc.Model(r=1., d=.3)
    e = m["r"] ** 2 / m["d"] + sc.exp(m["d"])
    assert np.allclose(m.gradient(e), m.line((0, 0, 0), (e, 0, 0)).measure()["d_measure"], rtol=1e-13)
    s = m.disk(m["r"]) - m.rect(2, 4, origin=(m["d"], -2, 0))
    top = max(s.vertices, key=lambda v: v.point[0] + v.point[1])
    y = np.sqrt(1 - .09)
    assert np.allclose(m.gradient(top.expr), [[0, 1], [1 / y, -.3 / y], [0, 0]], atol=1e-12)


def test_gradient_refuses():
    m, k = sc.Model(a=0.), sc.Model(a=1.)
    for x, kind, text in ((k["a"], ValueError, "another model"), ([m["a"], "x"], TypeError, "item 1"), (None, TypeError, "x: a number"), ([[1, 2], [3]], ValueError, "different lengths"), (sc.sqrt(m["a"]), ValueError, "no finite derivative with respect to 'a'")):
        with pytest.raises(kind, match=text):
            m.gradient(x)
    with pytest.raises(KeyError, match="the model has a"):
        m.sensitivity(m["a"], "b")
    with pytest.raises(TypeError, match="name of a parameter"):
        m.sensitivity(m["a"], 3)


# ---- one edge where an offset is smooth
def exact(o, a, b, d, n=400):
    """Largest distance of the edges of an offset from the exact parallel of an ellipse with the half axes a and b, whose parameter is found by Newton's method."""
    e, big = 0., 0
    for q in o.edges:
        for f in np.linspace(0, 1, n):
            x, y, _ = q.point_at(f)
            t = np.arctan2(y / b, x / a)
            for _ in range(50):                                          # foot of the point on the ellipse
                g = (a * np.cos(t) - x) * -a * np.sin(t) + (b * np.sin(t) - y) * b * np.cos(t)
                h = (a * np.sin(t))**2 - (a * np.cos(t) - x) * a * np.cos(t) + (b * np.cos(t))**2 - (b * np.sin(t) - y) * b * np.sin(t)
                t -= g / h
            e = max(e, abs(np.hypot(a * np.cos(t) - x, b * np.sin(t) - y) - d))
            big += 1
    return e


@pytest.mark.parametrize("k", [1e-3, 1., 1e3])
@pytest.mark.parametrize("d", [-1.4, 1.4, -300.])
def test_offset_of_an_elliptic_arc_is_one_edge(k, d):
    m = sc.Model(a=1120. * k, d=d * k)
    w = m.ellipse_arc(m["a"], 1000 * k, -.75, .75)
    two, one = w.offset_wire(m["d"]), w.offset_wire(m["d"], whole=True)
    assert len(two.edges) == 2 and len(one.edges) == 1 and one.info["loops"] == 1
    assert max(exact(q, 1120 * k, 1000 * k, abs(d) * k) for q in (one, two)) < 2e-11 * 1500 * k and one.info["error"] < 1e-11 * 1500 * k
    assert one.length == pytest.approx(two.length, rel=1e-13)
    assert np.allclose(one.measure()["d_measure"], two.measure()["d_measure"], rtol=1e-9)
    v = np.subtract(one.edges[0].point_at(0), w.edges[0].point_at(0))     # it begins beside the start of the wire and runs the same way
    assert np.linalg.norm(v) == pytest.approx(abs(d) * k, rel=1e-9) and np.dot(one.edges[0].tangent, w.edges[0].tangent) > .99
    r = one.rebuild(a=1200. * k)
    assert len(r.edges) == 1 and exact(r, 1200 * k, 1000 * k, abs(d) * k) < 2e-11 * 1500 * k


def test_offset_whole_with_corners_crossings_and_closed_wires():
    m = sc.Model(a=2., d=.2)
    ring = m.ellipse(m["a"], 1)                                          # two edges, each turns by pi
    for d in (m["d"], -m["d"]):
        p, q = ring.offset_wire(d), ring.offset_wire(d, whole=True)
        assert len(q.edges) == 2 < len(p.edges) and m.face(q).area == pytest.approx(m.face(p).area, rel=1e-12) and not m.face(q).check()
        assert np.allclose(m.face(q).measure()["d_measure"], m.face(p).measure()["d_measure"], rtol=1e-9)
    blob = m.spline([(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0), (0, 1, 0)], closed=True)
    deep = m.spline([(0, 1, 0), (-2, .8, 0), (-2.5, 0, 0), (-2, -.8, 0), (0, -.3, 0), (2, -.8, 0), (2.5, 0, 0), (2, .8, 0)], closed=True)      # its offset inwards loses parts and crosses itself
    drop = m.wire(m.spline([(0, 0, 0), (2, 1, 0), (3, 0, 0), (2, -1, 0), (0, 0, 0)]))
    for w, d in ((blob, .3), (blob, -.3), (deep, -.3), (deep, -.5), (deep, .5), (drop, -.3), (drop, .3), (m.polyline([(0, 0, 0), (4, 0, 0), (4, 1, 0)]), .3)):
        p, q = w.offset_wire(d), w.offset_wire(d, whole=True)
        assert p.info["loops"] == q.info["loops"] and len(q.edges) <= len(p.edges) and q.length == pytest.approx(p.length, rel=1e-10)
        assert all(e.vertices[0] != e.vertices[1] for e in q.edges)
        x = np.array([e.point_at(f) for e in q.edges for f in np.linspace(0, 1, 40)])
        assert abs(w.distances(x).value - abs(d)).max() < 1e-9
        if d < 0 or w is not drop and len(w.vertices) == len(w.edges):
            assert abs(p.loops[0].edges[0].length) > 0 and sum(m.face(l).area for l in q.loops) == pytest.approx(sum(m.face(l).area for l in p.loops), rel=1e-10)


# ---- sizes that turn negative
SIZES = {
    "box a": (lambda m, x: m.box(x, 1, 1), 1), "box b": (lambda m, x: m.box(1, x, 1, center=(0, 0, 0)), 1), "box c": (lambda m, x: m.box(1, 1, x), 1), "rect a": (lambda m, x: m.rect(x, 1), 1), "rect b": (lambda m, x: m.rect(1, x), 1),
    "slot length": (lambda m, x: m.slot(x, .5), 1), "slot width": (lambda m, x: m.slot(3, x), 1), "torus R": (lambda m, x: m.torus(x, .3), 1), "torus r": (lambda m, x: m.torus(3, x), 1),
    "wedge": (lambda m, x: m.wedge(1, x, 1), 1), "cylinder radius": (lambda m, x: m.cylinder(x, 1), 1), "cone r1": (lambda m, x: m.cone(x, 2, 1), 1), "sphere": (lambda m, x: m.sphere(x), 1), "disk": (lambda m, x: m.disk(x), 1),
    "ellipse": (lambda m, x: m.ellipse(2, x), 1), "arc": (lambda m, x: m.arc(x, 0, 1), 1), "helix turns": (lambda m, x: m.helix(1, 1, x), 1), "helix end": (lambda m, x: m.helix(1, 1, 1, end_radius=x), 1),
    "cylinder height": (lambda m, x: m.cylinder(1, x), 0), "cone height": (lambda m, x: m.cone(2, 1, x), 0), "helix pitch": (lambda m, x: m.helix(1, x, 1), 0), "extrusion": (lambda m, x: m.rect(1, 1).extrude(x), 0)}


@pytest.mark.parametrize("name", SIZES)
def test_a_rebuild_takes_the_sizes_that_a_call_takes(name):
    """Negative: refused by both, or the other way along the axis for both. Also inside of a longer recipe, after two rebuilds, and in a model that is carried."""
    f, refused = SIZES[name]
    m = sc.Model(a=.8)
    s = f(m, m["a"])
    long = s.translate(1, 0, 0).rebuild(a=.7)
    if refused:
        for g in (lambda: f(sc.Model(), -.8), lambda: s.rebuild(a=-.8), lambda: long.rebuild(a=-.8), lambda: m.at(a=-.8).carry([s])):
            with pytest.raises(ValueError):
                g()
    else:
        assert s.rebuild(a=-.8).measure()["measure"] == pytest.approx(f(sc.Model(), -.8).measure()["measure"], rel=1e-12) == pytest.approx(long.rebuild(a=-.8).measure()["measure"], rel=1e-12)
    assert f(m, m["a"]).rebuild(a=.9).measure()["measure"] == pytest.approx(f(sc.Model(), .9).measure()["measure"], rel=1e-12)


def test_the_refusal_names_the_size():
    m = sc.Model(a=1.)
    with pytest.raises(ValueError, match=r"box\(\): a must be positive, not -1"):
        (m.box(m["a"], 1, 1) - m.cylinder(.2, 1)).rebuild(a=-1.)
