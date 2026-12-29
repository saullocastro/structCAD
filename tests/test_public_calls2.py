"""Second part of the calls for packages on top of structCAD: pictures of meshes without a shape, look-ups that do not grow with the model, containers in Model.carry, names in files."""
import collections
import dataclasses
import functools
import math
import os
import re
import sys
import time
import typing

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
import structcad as sc
from structcad import elements
from structcad.io import numbering
from structcad.mesh import from_arrays
from structcad.patches import patches
from structcad.render import Scene
from structcad.structural import mesh_sets


def _arrays(mesh, faces=True, lines=False):
    dims = {3} | ({2} if faces else set()) | ({1} if lines else set())
    return from_arrays(mesh.nodes, {**mesh.solid_cells, **(mesh.surface_cells if faces else {}), **(mesh.line_cells if lines else {})}, {k: s for k, s in mesh_sets(mesh).items() if s["dim"] in dims})


def _area(b, cells):
    return sum(sum(q.sum() for q in b.__class__(b.nodes, {{3: "tri3", 6: "tri6", 4: "quad4", 8: "quad8", 9: "quad9"}[c.shape[1]]: c}).sizes().values()) for c in cells)


# ---------------------------------------------------------------- pictures of a mesh without a shape
@pytest.mark.parametrize("element,order", [("tet", 1), ("tet", 2), ("hex", 1), ("hex", 2), ("wedge", 1), ("wedge", 2)])
def test_the_outside_of_solid_elements(element, order):
    a = sc.Model().cylinder(1.0, 2.0).mesh(0.6, element=element if element != "tet" else "tri", order=order)
    b = from_arrays(a.nodes, a.solid_cells)
    F, L, border, closed = patches(b, b.nodes)
    assert closed and not L and len(F) == 1 and not F[0].tags
    assert _area(b, F[0].cells) == pytest.approx(sum(q.sum() for q in from_arrays(a.nodes, a.surface_cells).sizes().values()), rel=1e-12)
    volume = 0                                                       # it looks outwards: the divergence theorem with the flat triangles of the corners
    for c in F[0].cells:
        n = 3 if c.shape[1] in (3, 6) else 4
        for t in ([0, 1, 2], [0, 2, 3])[:n - 2]:
            volume += np.linalg.det(b.nodes[c[:, t]]).sum() / 6
    assert volume == pytest.approx(b.measure(), rel=0.1)
    flat = {tuple(sorted(e)) for e in border[:, :2]}
    assert all(abs(b.nodes[i, 2] - b.nodes[j, 2]) < 1e-12 for i, j in flat)      # only the two rims are sharp


def test_a_mesh_without_a_shape_is_shown_with_its_sets():
    m = sc.Model()
    a = m.box(4, 2, 2).tag("a").fragment(m.box(1, 2, 2, origin=(4, 0, 0)).tag("b b")).mesh(1.0)
    b = _arrays(a, lines=True)
    n, Y = len(b.nodes), 0.1 * b.nodes
    d = b.show(vectors=Y, displacements=Y, field=b.nodes[:, 0], factor=2.0, title="t").data
    assert {q["name"] for q in d["layers"]} == {"faces", "elements", "edges", "vectors"} and d["move"]["scale"] == 2.0 and d["field"]["range"] == [0, 5]
    tags = [set(i["tags"]) for i in d["info"][:d["faces"]]]
    assert {"zmax", "a", "part:0"} in tags or any({"zmax", "a"} <= t for t in tags) and sorted(set().union(*tags)) == sorted(k for k, s in b._sets.items() if s["dim"] > 1)
    assert set(d["nodes"]["number"].tolist()) == set(range(n)) - set(np.setdiff1d(np.arange(n), np.concatenate([c.ravel() for c in b.surface_cells.values()])).tolist())
    two = _arrays(a, faces=False)
    d = two.show().data
    assert d["bodies"][0]["closed"] and [i["tags"] for i in d["info"]] in ([["part:0", "a"], ["part:1", "b b"]], [["part:0"], ["part:1"]], [["a", "part:0"], ["b b", "part:1"]])
    c = d["layers"][0]["color"]
    assert c[0] != c[1]
    assert len({tuple(q) for q in two.show(color="#102030").data["layers"][0]["color"]}) == 1
    name = d["info"][1]["tags"][0]
    assert two.show(colors={name: "#ff0000"}).data["layers"][0]["color"][1] == [255, 0, 0]
    assert "b b" in b.show().html
    with pytest.raises(ValueError, match="displacements must have shape"):
        b.show(displacements=np.zeros((2, 3)))
    with pytest.raises(KeyError, match="unknown parameter"):
        b.show(param="L")


def test_quadratic_and_mixed_elements_and_lines_without_a_shape(tmp_path):
    m = sc.Model()
    tee = m.rect(4, 2).fragment(m.rect(4, 1, origin=(0, 1, 0), normal=(0, -1, 0))).mesh(0.7, element="quad", order=2)
    b = from_arrays(tee.nodes, {**tee.surface_cells, **tee.line_cells})
    d, e = b.show().data, tee.show().data
    assert sum(q["count"][0] for q in d["layers"][0]["cells"]) == sum(sum(q["count"]) for q in e["layers"][0]["cells"])          # curved elements stay curved
    assert [q["name"] for q in d["layers"]] == ["faces", "elements", "edges"] and d["layers"][2]["cells"]
    two = from_arrays([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (2, 0, 0), (2, 1, 0), (5, 5, 5)], {"quad4": [(0, 1, 2, 3)], "tri3": [(1, 4, 2)], "line2": [(4, 5)]}, {"n": [0, 6], "l": {"line2": [0]}})
    for q in (two, from_arrays([(0, 0, 0), (1, 0, 0), (2, 1, 0)], {"line3": [(0, 2, 1)]})):
        q.show(field=q.nodes[:, 0], vectors=q.nodes).export(str(tmp_path / "a.scview"))
        assert "structcad" in q.show().html.lower()
    assert sum(len(c) for p in patches(two, two.nodes)[0] for c in p.cells) == 2


def test_still_pictures_of_a_mesh_without_a_shape():
    a = sc.Model().box(4, 2, 2).mesh(1.0, element="hex")
    b = _arrays(a, faces=False)
    red = lambda mesh, **k: Scene().add(mesh, **k).render(80, samples=1, quality=0.2).pixels.astype(int)
    p, q = red(a, color="#ff0000"), red(b, color="#ff0000")
    assert p.shape == q.shape and np.abs(p - q).mean() < 3               # the same picture as with the shape
    assert np.abs(red(b, field=b.nodes[:, 0]) - red(a, field=a.nodes[:, 0])).mean() < 3
    c = _arrays(a)
    part = Scene().add(c, faces=lambda f: "zmax" in f.tags)
    assert all(np.allclose(q["X"][:, 2], 2) for q in part._parts)
    moved = Scene().add(b, displacements=b.nodes)
    assert max(q["X"].max() for q in moved._parts) == pytest.approx(8)


def test_a_picture_of_lines_only():
    m = sc.Model()
    for x in (m.circle(1), m.circle(1).mesh(0.3), from_arrays([(0, 0, 0), (1, 0, 0)], {"line2": [(0, 1)]})):
        px = Scene().add(x, color="#000000").render(60).pixels
        assert px.min() < 200


# ---------------------------------------------------------------- look-ups
def _grid(k):
    m = sc.Model(a=1.0)
    s = m.rect(k * m["a"], k)
    return s.fragment(*[m.line((i * m["a"], 0, 0), (i * m["a"], k, 0)) for i in range(1, k)], *[m.line((0, i, 0), (k * m["a"], i, 0)) for i in range(1, k)]).mesh(1.0, element="quad")


def _best(f, n=150):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        for _ in range(20):
            f()
        t.append(time.perf_counter() - a)
    return min(t)


def test_the_time_of_a_look_up_does_not_grow_with_the_faces():
    t = []
    for k in (3, 20):                                                 # 9 and 400 faces
        mesh = _grid(k)
        f = mesh.shape.faces[4]
        f.tag("one")
        X = mesh.nodes[mesh.nodes_of(f)][:1]
        t.append([_best(g) for g in (lambda: mesh.rows_of(f), lambda: mesh.rows_of("one"), lambda: mesh.normals_at(f, X), lambda: mesh.nodes_of(f))])
    assert all(b < 4 * a for a, b in zip(*t)), t                       # was 7, 35, 4 and 4 times as long


def test_what_is_kept_follows_new_tags_moved_nodes_and_rebuilds():
    m = sc.Model(r=2.0)
    s = m.circle(m["r"]).extrude(3)
    mesh = s.mesh(0.8)
    f = mesh.shape.faces[0]
    with pytest.raises(KeyError):
        mesh.rows_of("late")
    f.tag("late")
    assert np.array_equal(mesh.rows_of("late")["tri3"], mesh.rows_of(f)["tri3"])
    e = mesh.shape.edges[0]
    assert not s.edges_with("rim")
    e.tag("rim")
    assert [q.index for q in s.edges_with("rim")] == [e.index] and s.edges_with("rim")[0].faces and mesh.rows_of("rim").keys() == {"line2"}
    assert np.array_equal(mesh.nodes_of("late & side" if "side" in f.tags else "late"), mesh.nodes_of("late"))
    X = mesh.morph(r=3.0)
    n, d = mesh.normals_at(f, X[mesh.nodes_of(f)], r=3.0)
    assert d.max() < 1e-12
    mesh.nodes[mesh.nodes_of(f)] *= (1.5, 1.5, 1)                      # nodes that the user changed
    assert mesh.normals_at(f)[1] == pytest.approx(1.0)
    new = s.rebuild(r=4.0)
    g, = new.mesh(1.5).shape.faces_with("late")[:1]
    assert new.mesh(1.5).normals_at(g, [(5.0, 0, 1)])[1] == pytest.approx(1.0)
    solid = (m.box(1, 1, 1) - m.box(0.2, 0.2, 0.2, origin=(0.4, 0.4, 0.4)))
    for q in solid.faces:
        q.tag("k%d" % q.index)
        assert solid.faces_with("k%d" % q.index)[0].normal == q.normal


def test_feet():
    m = sc.Model(r=2.0)
    ball = m.sphere(m["r"]).mesh(1.0)
    f = ball.shape.faces[0]
    X = ball.nodes[ball.nodes_of(f)]
    n, d, y = ball.normals_at(f, X * [[0.5], [1.5]][0], feet=True)
    assert np.abs(y - X).max() < 1e-12 and np.abs(np.linalg.norm(X * 0.5 - y, axis=1) - d).max() < 1e-12
    assert np.abs(ball.normals_at(f, X * 2, feet=True, r=3.0)[2] - X * 1.5).max() < 1e-12
    assert ball.normals_at(f, np.zeros((0, 3)), feet=True)[2].shape == (0, 3)
    with pytest.raises(TypeError, match="feet"):
        ball.normals_at(f, X, feet=2.0)


def test_normals_beyond_the_end_of_a_surface():
    m = sc.Model(h=1.0)
    line = m.spline([(0, 0, 0), (1, 0.5, 0), (2, 0, 0)])
    mesh = line.extrude(m["h"]).mesh(0.1)
    f, = mesh.shape.faces
    t = np.array(line.edges[0].tangent_at(1.0))
    out = np.array([-t[1], t[0], 0])                             # to the convex side
    Q = np.array([2, 0, 0.5]) + np.array([3 * t, 3 * t + 4 * out, 4 * out, (0, 0, 2.5)])      # beyond the end of the spline, there and beside it, beside only, and beyond the extrusion
    n, d, y = mesh.normals_at(f, Q, feet=True)
    assert f.type == "nurbs" and d == pytest.approx([3, 5, 4, 2], abs=1e-9)
    assert np.abs(y[:3] - (2, 0, 0.5)).max() < 1e-9 and y[3] == pytest.approx([2, 0, 1], abs=1e-9)
    assert np.abs(np.abs(n @ out) - 1).max() < 1e-9                   # the normal of the end, not the way to the point
    assert mesh.normals_at(f, [(2, 0, 3)], h=2.0)[1] == pytest.approx([1])
    # against the nearest of many nodes, for points all around curved surfaces
    rng = np.random.default_rng(5)
    for s in (line.extrude((0, 0.3, 1)), line.revolve(1.0, (1, 0, 0), (0, -2, 0))):
        mesh = s.mesh(0.2)
        f = mesh.shape.faces[0]
        X = mesh.nodes[mesh.nodes_of(f)]
        Q = X.mean(0) + 2 * rng.normal(size=(200, 3))
        d, D = mesh.normals_at(f, Q)[1], np.sqrt(((Q[:, None] - X[None])**2).sum(2)).min(1)
        assert (d <= D + 1e-12).all() and (D - d).max() < 0.2


def test_normals_at_tips_and_poles():
    m = sc.Model()
    for s in (m.cone(2, 1, 1), m.cone(2, 0, 2)):                       # the tip is at z = 2, outside of the first one
        mesh = s.mesh(0.7)
        f = next(q for q in mesh.shape.faces if q.type == "cone")
        n, d, y = mesh.normals_at(f, [(0, 0, 5), (0.1, 0, 2.5), (3, 0, 0), (0.5, 0, 0.5)], feet=True)
        assert d == pytest.approx([3, math.hypot(0.1, 0.5), math.sqrt(0.5), math.sqrt(0.5)]) and np.abs(y[:2] - (0, 0, 2)).max() < 1e-12 and not n[:2].any()
        assert np.abs(n[2:] - math.sqrt(0.5) * np.array([1, 0, 1])).max() < 1e-12
    ball = m.sphere(2.0, center=(1, 1, 1)).mesh(1.0)
    for f in ball.shape.faces:
        for z in (-1, 1):
            n, d, y = ball.normals_at(f, [(1, 1, 1 + 3 * z), (1 + 1e-13, 1, 1 + 0.5 * z), (1, 1, 1)], feet=True)
            assert d == pytest.approx([1, 1.5, 2]) and np.abs(n[:2] - (0, 0, z)).max() < 1e-12 and np.abs(y[:2] - (1, 1, 1 + 2 * z)).max() < 1e-12


# ---------------------------------------------------------------- Model.carry
@dataclasses.dataclass
class _Plate:
    width: object
    n: int
    sheet: object = None
    label: str = "p"
    area: float = dataclasses.field(init=False, default=0.0)

    def __post_init__(self):
        self.area = float(self.width) * self.n

    @functools.cached_property
    def double(self):
        return self.width * 2


@dataclasses.dataclass(frozen=True)
class _Frozen:
    parts: tuple
    more: dict


class _Pair(typing.NamedTuple):
    a: object
    b: object = 1


class _Own:
    def __init__(self, x):
        self.x = x


@dataclasses.dataclass
class _Slots:
    __slots__ = ("x",)
    x: object


def test_carry_goes_through_containers():
    m = sc.Model(a=2.0)
    n = m.at(a=3.0)
    p = _Plate(m["a"], 2, m.rect(m["a"], 1))
    assert p.double.value == 4
    q = n.carry(p)
    assert type(q) is _Plate and q.width.value == 3 and q.area == 6 and q.sheet.area == pytest.approx(3) and q.double.value == 6 and q.label == "p" and p.width.value == 2
    f = n.carry(_Frozen((p, _Pair(m["a"])), {"x": [p]}))
    assert f.parts[0] is f.more["x"][0] and f.parts[0].width.value == 3 and type(f.parts[1]) is _Pair and f.parts[1].a.value == 3 and f.parts[1].b == 1
    assert n.carry(_Slots(m["a"])).x.value == 3
    d = n.carry(collections.defaultdict(list, k=[m["a"]]))
    assert d["k"][0].value == 3 and d["new"] == []
    o = np.empty((1, 2), object)
    o[0] = m["a"], 7
    assert n.carry(o)[0, 0].value == 3 and n.carry(o).shape == (1, 2)
    s = m.rect(m["a"], 1)
    assert next(iter(n.carry({s}))).area == pytest.approx(3) and n.carry({"m": m})["m"] is n
    x = np.ones(3)
    assert n.carry([x, _Own(4), 1, "a", None])[0] is x and n.carry(_Own(4)).x == 4
    assert n.carry(collections.deque([m["a"]], 5)).maxlen == 5
    p.width = m["a"] * 5                                               # assigned later
    p.extra = m["a"]
    assert n.carry(p).width.value == 15 and n.carry(p).extra.value == 3


@pytest.mark.parametrize("make,message", [
    (lambda m: _Own(m["a"]), "class .*_Own, which holds shapes or expressions of the old model in 'x'"), (lambda m: {"k": [_Own([{"z": m.rect(1, 1)}])]}, r"x\['k'\]\[0\] is an object of the class"),
    (lambda m: (q for q in [m["a"]]), "generator"), (lambda m: {"a": m["a"]}.values(), "dict_values"), (lambda m: sc.Assembly().add(m.rect(1, 1)), "Assembly"), (lambda m: m.rect(1, 1).mesh(1.0), "FEMesh.*'shape'"),
    (lambda m: _Plate(sc.Model(a=1.0)["a"], 1), "x.width belongs to another model"), (lambda m: sc.Model(), "another model"), (lambda m: (lambda q: q.append(q) or q)([]), "contains itself")])
def test_carry_refuses_what_it_cannot_repeat(make, message):
    m = sc.Model(a=2.0)
    with pytest.raises(ValueError, match=message):
        m.at(a=3.0).carry(make(m))


# ---------------------------------------------------------------- names in files
def _named(*names):
    return from_arrays([(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)], {"tri3": [(0, 1, 2), (1, 3, 2)]}, {k: {"tri3": [i % 2]} for i, k in enumerate(names)})


def _abaqus_reads(text):
    """Parameters of the keyword lines by the rules of the manual: quotation marks keep blanks, commas and case; without them both are dropped."""
    out = []
    for line in text.splitlines():
        if line.startswith("*"):
            words = re.findall(r'(?:"[^"]*"|[^,"])+', line[1:])
            out.append((re.sub(" ", "", words[0]).upper(), dict((k.strip().upper(), v[1:-1] if v.strip().startswith('"') else v.replace(" ", "").upper()) for k, v in (w.split("=", 1) for w in words[1:]))))
    return out


def test_abaqus_reads_every_name_as_it_was_given(tmp_path):
    names = ["a", "a b", "a,b", "a=b", "a.b", "1a", "_a", "**x", " c", "d ", "B", "bb", "Bb", "it's", "x" * 80, "part:0", "a-b", "nall", "$q", "a\\"]
    mesh = _named(*names)
    text = open(mesh.export(str(tmp_path / "a.inp"))).read()
    got = [v["ELSET"] for k, v in _abaqus_reads(text) if k == "ELSET"]
    k = numbering(mesh)["element_set_names"]
    assert len(set(got)) == len(names) and {q.replace(" ", "").upper() for q in got} == {q.replace(" ", "").upper() for q in names}
    assert all(q in got for q in names if k[q].startswith('"')) and all(k[q] == q for q in ("a", "B", "a-b", "part:0"))
    with pytest.warns(UserWarning, match="other characters than ASCII"):
        assert '"\u00e9"' in open(_named("\u00e9").export(str(tmp_path / "c.inp")), encoding="utf-8").read()
    for bad in ("a\nb", 'a"b', "x" * 81, "__a__", " ", "E_TRI3"):
        with pytest.raises(ValueError, match="the file was not written"):
            _named(bad).export(str(tmp_path / "b.inp"))
        assert not (tmp_path / "b.inp").exists()


def test_names_of_materials():
    mesh = _named("a")
    k = numbering(mesh, materials=["Steel", "Steel, S355", "Al 7075", "al7075", "T300/914", "Steel"])["material_names"]
    assert k == {"Steel": "Steel", "Steel, S355": '"Steel, S355"', "Al 7075": '"Al 7075"', "al7075": '"al7075"', "T300/914": '"T300/914"'}
    assert numbering(mesh)["material_names"] == {} == numbering(mesh, ".bdf")["material_names"]
    for bad in ("7075", "_a", "", "a.b", "x" * 81, "stahl \u00fc", 'a"', "a\nb"):
        with pytest.raises(ValueError, match="cannot be the name of a material"):
            numbering(mesh, materials=[bad])
    with pytest.raises(ValueError, match="only .inp"):
        numbering(mesh, ".bdf", materials=["a"])
    with pytest.raises(TypeError, match="a list of names"):
        numbering(mesh, materials="Steel")


def test_names_in_files_of_gmsh_and_vtk(tmp_path):
    mesh = _named("x" * 253, "\u00fc" * 126)
    text = open(mesh.export(str(tmp_path / "a.msh")), encoding="utf-8").read()
    assert f'"{"x" * 253}"' in text and "\u00fc" * 126 in text
    for bad in ("x" * 254, "\u00fc" * 127, 'a"', "a\nb"):
        with pytest.raises(ValueError, match="physical group in Gmsh"):
            _named(bad).export(str(tmp_path / "b.msh"))
    with pytest.raises(ValueError, match="not empty"):
        mesh.export(str(tmp_path / "a.vtk"), point_data={"": np.zeros(4)})


# ---------------------------------------------------------------- input that was answered wrongly without a word
def test_sizes_look_at_their_input():
    X = np.array([(0, 0, 0), (1, 0, 0), (0, 1, 0), (5, 5, 0.0)])
    for f in (elements.sizes, elements.measure, elements.quality):
        f(X.tolist(), {"tri3": [(0, 1, 2)]})                          # lists too
        for cells, message in (({"tri3": [(0, 1, -1)]}, "the node -1, but the 4 nodes"), ({"tri3": [(0, 1, 9)]}, "the node 9"), ({"tri7": [(0, 1, 2)]}, "unknown type of element 'tri7'"),
                               ({"tri3": [(0, 1, 2, 3)]}, r"\(n, 3\), not int(64|32) \(1, 4\)"), ({"tri3": [(0, 1, 2.0)]}, "whole numbers")):
            with pytest.raises(ValueError, match=message):
                f(X, cells)
        with pytest.raises(ValueError, match=r"\(n, 3\) are needed, not \(4, 2\)"):
            f(X[:, :2], {"tri3": [(0, 1, 2)]})


@pytest.mark.filterwarnings("error")
def test_quality_of_elements_without_an_area():
    b = from_arrays([(0, 0, 0), (1, 0, 0), (0, 1, 0)], {"tri3": [(0, 0, 1), (0, 1, 2)]})
    q = b.quality()["tri3"]
    assert q["min_jacobian_ratio"] == 0 and q["inverted"] == 1 and math.isnan(q["min_angle"])
    c = b.cells["tri3"]
    c[:] = 0                                                           # a copy, as from other meshes
    assert b.measure() == pytest.approx(0.5)
    with pytest.raises(TypeError, match="set 'a' is None"):
        from_arrays(b.nodes, b.cells, {"a": None})


def test_other_input_that_is_refused():
    m = sc.Model(a=2.0)
    mesh = m.box(m["a"], 1, 1).mesh(1.0)
    with pytest.raises(ValueError, match="no surface for the parameters a=0"):
        mesh.normals_at(mesh.shape.faces_with("ymax")[0], [(0, 0, 0)], a=0.0)
    s = mesh.shape.solids[0]
    assert np.array_equal(mesh.rows_of(m.collect(s, s))["tet4"], np.arange(len(mesh.cells["tet4"])))
    with pytest.raises(TypeError, match=r"^cells_of\(\)"):
        mesh.cells_of(3)
    line = m.line((0, 0, 0), (m["a"], 0, 0))
    other = sc.Model(a=2.0)
    with pytest.raises(ValueError, match="start is a station of another model"):
        line.between(other.line((0, 0, 0), (2, 0, 0)).stations(3)[1])
    with pytest.raises(TypeError, match="a mesh is needed, not Shape"):
        numbering(line)
    assert numbering(mesh, ".INP")["nodes"][0] == 1
    with pytest.raises(ValueError, match="no Nastran element for quad9"):
        numbering(from_arrays(np.eye(9, 3), {"quad9": [range(9)]}), ".bdf")
