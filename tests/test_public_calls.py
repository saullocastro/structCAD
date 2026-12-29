"""Calls for packages on top of structCAD: parts of meshes, numbers in the files, meshes without a shape, shapes carried to another model, parts of wires, normals of sheets."""
import math
import os
import re
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "python"))
import structcad as sc
from structcad import elements
from structcad.io import numbering
from structcad.mesh import from_arrays
from structcad.structural import mesh_sets, nodal_loads


def _tee(m, **kw):
    return m.rect(m["L"], 2).tag("skin").fragment(m.rect(m["L"], 1, origin=(0, 1, 0), normal=(0, -1, 0)).tag("web 1")).mesh(0.5, element="quad", **kw)


# ---------------------------------------------------------------- rows, sizes, normals
@pytest.mark.parametrize("order", [1, 2])
def test_rows_of_sheets_split_the_area(order):
    mesh = _tee(sc.Model(L=4.0), order=order)
    size, seen = mesh.sizes(), []
    for tag, area in (("skin", 8.0), ("web 1", 4.0)):
        r = mesh.rows_of(tag)
        assert sum(size[k][i].sum() for k, i in r.items()) == pytest.approx(area, abs=1e-12)
        assert all(np.array_equal(mesh.cells_of(tag)[k], mesh.cells[k][i]) for k, i in r.items())
        assert np.array_equal(np.unique(np.concatenate([c.ravel() for c in mesh.cells_of(tag).values()])), mesh.nodes_of(tag))
        seen += [(k, i) for k in r for i in r[k]]
    assert len(seen) == len(set(seen)) == sum(map(len, mesh.cells.values()))
    for f in mesh.shape.faces:                                      # as the elements of a face were given before
        assert all(np.array_equal(mesh.surface_cells[k][i], mesh.cells_of(f)[k]) for k, i in mesh.rows_of(f).items())
    for e in mesh.shape.edges:
        assert all(np.array_equal(mesh.line_cells[k][i], mesh.cells_of(e)[k]) for k, i in mesh.rows_of(e).items())


def test_rows_of_solids():
    m = sc.Model()
    s = m.box(2, 1, 1).tag("a").fragment(m.box(3, 1, 1, origin=(2, 0, 0)).tag("b"))
    mesh = s.mesh(0.5, order=2)
    V = mesh.sizes()
    vol = lambda x: sum(V[k][i].sum() for k, i in mesh.rows_of(x).items())
    for k, v in enumerate(mesh.shape.solids):
        assert vol(v) == pytest.approx(v.volume, abs=1e-12) and vol(f"part:{k}") == pytest.approx(v.volume, abs=1e-12)
    assert vol(mesh.shape) == pytest.approx(5.0, abs=1e-12)
    assert set(mesh.rows_of("xmax")) == {"tri6"}                      # a tag is one of faces
    with pytest.raises(ValueError, match="no solid of the meshed shape, which has 2"):
        mesh.rows_of(m.box(1, 1, 1))
    with pytest.raises(ValueError, match="another model"):
        mesh.rows_of(sc.Model().box(1, 1, 1))
    with pytest.raises(KeyError, match="'nothing'.*part:1"):
        mesh.rows_of("nothing")
    with pytest.raises(TypeError, match="int"):
        mesh.rows_of(3)


def test_sizes_of_every_type_and_their_derivatives():
    m = sc.Model(r=1.0, h=2.0)
    meshes = [m.cylinder(m["r"], m["h"]).mesh(0.6, order=o, element=e) for o, e in ((2, "tri"), (1, "hex"), (2, "hex"), (2, "wedge"))]
    meshes += [m.cylinder(m["r"], m["h"]).sheet("side").mesh(0.5, order=o, element=e) for o in (1, 2) for e in ("tri", "quad")] + [m.circle(m["r"]).mesh(0.4, order=o) for o in (1, 2)]
    for mesh in meshes:
        S, D = mesh.sizes(dX=mesh.jacobian())
        assert sum(q.sum() for q in S.values()) == pytest.approx(mesh.measure(), rel=1e-13)
        assert all(np.array_equal(S[k], q) for k, q in mesh.sizes().items())
        for j, p in enumerate(mesh.names):
            h, v = 1e-5, dict(r=1.0, h=2.0)[p]
            a, b = (mesh.sizes(mesh.morph(**{p: v + s * h})) for s in (1, -1))
            for k in S:
                assert np.abs(D[k][:, j] - (a[k] - b[k]) / (2 * h)).max() < 1e-7
    S, D = elements.sizes(meshes[0].nodes, meshes[0].surface_cells, meshes[0].jacobian())
    assert sum(q.sum() for q in S.values()) == pytest.approx(6 * math.pi, rel=1e-3)
    with pytest.raises(ValueError, match=r"dX must have the shape \(\d+, 3, n_params\), not \(2, 3\)"):
        meshes[0].sizes(dX=np.zeros((2, 3)))


def test_a_curved_quadratic_line_has_its_own_length():
    X = np.array([(0, 0, 0), (2, 0, 0), (1, 1, 0.0)])                  # the parabola y = 1 - (x - 1)^2
    exact = math.sqrt(5) + math.asinh(2) / 2
    s = elements.sizes(X, {"line3": np.array([[0, 1, 2]])})["line3"][0]
    assert s == pytest.approx(elements.measure(X, {"line3": np.array([[0, 1, 2]])}), rel=1e-14) and s == pytest.approx(exact, rel=0.02)


def test_normals_of_the_exact_surface():
    m = sc.Model(r=2.0)
    ball = m.sphere(m["r"]).mesh(0.7)
    for f in ball.shape.faces:
        X = ball.nodes[ball.nodes_of(f)]
        n, d = ball.normals_at(f)
        assert np.abs(n - X / 2).max() < 1e-12 and d.max() < 1e-12         # out of the solid
        n, d = ball.normals_at(f, X * 1.25, r=2.25)
        assert np.abs(n - X / 2).max() < 1e-12 and np.abs(d - 0.25).max() < 1e-12
        n, d = ball.normals_at(f, r=3.0)
        assert np.abs(n - X / 2).max() < 1e-9 and d.max() < 1e-12
    hollow = (m.box(6, 6, 6, origin=(-3, -3, -3)) - m.sphere(m["r"])).mesh(1.5)
    for f in hollow.shape.faces:
        if f.type == "sphere":
            assert np.abs(hollow.normals_at(f)[0] + hollow.nodes[hollow.nodes_of(f)] / 2).max() < 1e-12
    s = m.rect(1, 1).mesh(0.5)
    f = s.shape.faces[0]
    assert s.normals_at(f, [(9.0, 0, -2)])[0].tolist() == [[0, 0, 1]] and s.normals_at(f, [(9.0, 0, -2)])[1].tolist() == [2.0]
    assert s.normals_at(f, np.zeros((0, 3)))[0].shape == (0, 3)
    with pytest.raises(TypeError, match="faces_with"):
        s.normals_at("zmax")
    with pytest.raises(KeyError, match="unknown"):
        s.normals_at(f, q=1.0)
    with pytest.raises(ValueError, match=r"\(n, 3\)"):
        s.normals_at(f, (0, 0, 1.0))


# ---------------------------------------------------------------- numbers in the files
def _read_inp(path):
    """Nodes, elements and sets of a file as they stand there, by a reader of its own."""
    nodes, cells, sets, now = {}, {}, {}, None
    text = re.sub(r",\s*\n", ", ", open(path).read())
    for line in text.splitlines():
        if line.startswith("*"):
            key = [q.strip() for q in re.split(r""",(?=(?:[^"]*"[^"]*")*[^"]*$)""", line)]
            opt = dict(q.split("=", 1) for q in key[1:] if "=" in q)
            now = {"*NODE": ("node", opt.get("NSET")), "*ELEMENT": ("cell", opt.get("ELSET")), "*NSET": ("nset", opt.get("NSET")), "*ELSET": ("eset", opt.get("ELSET"))}.get(key[0])
        elif now:
            w = [q for q in line.split(",") if q.strip()]
            if now[0] == "node":
                nodes[int(w[0])] = [float(q) for q in w[1:]]
            elif now[0] == "cell":
                cells[int(w[0])] = [int(q) for q in w[1:]]
            what, number = ("nset", w[:1]) if now[0] == "node" else ("eset", w[:1]) if now[0] == "cell" else (now[0], w)
            sets.setdefault((what, now[1]), []).extend(int(q) for q in number)
    return nodes, cells, sets


@pytest.mark.parametrize("kind", ["tee", "solids", "one", "arrays"])
def test_numbers_are_those_of_the_files(tmp_path, kind):
    m = sc.Model(L=4.0)
    mesh = _tee(m) if kind == "tee" else m.box(2, 1, 1).tag("a").fragment(m.box(1, 1, 1, origin=(2, 0, 0)).tag("b b")).mesh(0.5, element="hex") if kind == "solids" else m.box(2, 1, 1).mesh(0.7)
    if kind == "arrays":
        X = np.vstack([[(9.0, 9, 9)], mesh.nodes])                    # a node without an element comes first
        mesh = from_arrays(X, {k: c + 1 for k, c in {**mesh.solid_cells, **mesh.surface_cells}.items()}, {"lid": {"tet4": [3, 1]}, "far": [0], "low": {"tri3": [0, 2]}})
    nodes, cells, sets = _read_inp(mesh.export(str(tmp_path / "a.inp")))
    k = numbering(mesh)
    assert sorted(nodes) == sorted(k["nodes"][k["nodes"] > 0]) and all(np.allclose(nodes[i], x) for i, x in zip(k["nodes"], mesh.nodes) if i > 0)
    for t, c in mesh.cells.items():
        assert all(cells[i] == k["nodes"][row].tolist() for i, row in zip(k["elements"][t], c))
    mine = {(w, k[f"{q}_set_names"][t]): x.tolist() for w, q in (("nset", "node"), ("eset", "element")) for t, x in k[f"{q}_sets"].items()}
    assert mine == {q: sorted(x) for q, x in sets.items()}
    assert np.array_equal(np.flatnonzero(k["nodes"] >= 0), mesh.numbers)
    # Nastran and VTK
    b = numbering(mesh, ".bdf")
    assert all(np.array_equal(b["elements"][t], k["elements"][t]) for t in mesh.cells) and not b["node_sets"]
    if kind != "arrays":
        path, tags = str(tmp_path / "a.bdf"), list(b["element_sets"])
        mesh.export(path, pid={t: i + 1 for i, t in enumerate(tags)})
        got = {int(q.split()[1]): int(q.split()[2]) for q in open(path) if re.match("C[A-Z]", q)}
        assert got == {int(i): next(j + 1 for j, t in enumerate(tags) if i in b["element_sets"][t]) for t in mesh.cells for i in b["elements"][t]}
    v = numbering(mesh, ".vtk")
    assert np.array_equal(v["nodes"], np.where(k["nodes"] > 0, k["nodes"] - 1, -1)) and min(x.min() for x in v["elements"].values()) == 0
    # Gmsh
    text = open(mesh.export(str(tmp_path / "a.msh"))).read()
    names = {int(q.split()[1]): q.split('"')[1] for q in text.split("$PhysicalNames\n")[-1].splitlines()[1:] if '"' in q}
    g, rows = numbering(mesh, ".msh"), [[int(x) for x in q.split()] for q in text.split("$Elements\n")[1].splitlines()[1:-1]]
    from structcad.io import _GMSH
    every, at = {**mesh.surface_cells, **mesh.solid_cells}, {r[0]: r for r in rows}
    assert sum(map(len, g["elements"].values())) == len(rows)
    for t, n in g["elements"].items():
        for i, c in zip(n, every[t]):
            assert at[i][1] == _GMSH[t] and sorted(at[i][5:]) == sorted(g["nodes"][c])
    assert {t: x.tolist() for t, x in g["element_sets"].items()} == {names[p]: [r[0] for r in rows if r[3] == p] for p in {r[3] for r in rows} - {0}}


def test_numbering_refuses():
    m = sc.Model()
    with pytest.raises(ValueError, match="'.stl'"):
        numbering(m.rect(1, 1).mesh(1.0), ".stl")
    with pytest.raises(ValueError, match="NALL"):
        numbering(m.rect(1, 1).tag("NALL").mesh(1.0))


# ---------------------------------------------------------------- a mesh without a shape
def test_a_mesh_as_arrays_is_the_same(tmp_path):
    a = _tee(sc.Model(L=4.0))
    b = from_arrays(a.nodes, {**a.surface_cells, **a.line_cells}, mesh_sets(a))
    assert b.measure() == pytest.approx(a.measure(), rel=1e-14) and b.quality()["quad4"]["min_jacobian_ratio"] == a.quality()["quad4"]["min_jacobian_ratio"] and b.n_inverted == 0
    for t in ("skin", "web 1"):
        assert np.array_equal(a.nodes_of(t), b.nodes_of(t)) and all(np.array_equal(b.rows_of(t)[k], r) and np.array_equal(b.cells_of(t)[k], a.cells_of(t)[k]) for k, r in a.rows_of(t).items())
    for ext in (".inp", ".vtk"):
        text = [open(q.export(str(tmp_path / f"{i}{ext}"))).read() for i, q in enumerate((a, b))]
        assert text[0] == text[1]
    a.export(str(tmp_path / "a.bdf"), pid={"skin": 1, "web 1": 2}), b.export(str(tmp_path / "b.bdf"), pid={"skin": 1, "web 1": 2})
    assert open(tmp_path / "a.bdf").read() == open(tmp_path / "b.bdf").read()
    assert mesh_sets(b).keys() == mesh_sets(a).keys() and np.array_equal(b.reorder(a.nodes), a.nodes)
    b.rows_of("skin")["quad4"][:] = 0                                # copies
    assert np.array_equal(b.rows_of("skin")["quad4"], a.rows_of("skin")["quad4"])


def test_what_needs_a_shape_is_refused_by_name():
    b = from_arrays([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], {"tet4": [(0, 1, 2, 3)]}, {"all": {"tet4": [0]}})
    assert b.measure() == pytest.approx(1 / 6) and b.n_inverted == 0
    calls = dict(morph=lambda: b.morph(), jacobian=lambda: b.jacobian(), vjp=lambda: b.vjp(b.nodes), report=lambda: b.report, periodic=lambda: b.periodic, show=lambda: b.show(), field=lambda: b.field(b.nodes),
                 deformed=lambda: b.deformed(b.nodes), nodal_loads=lambda: nodal_loads(b, pressure=1.0, on="all"), shape=lambda: b.shape)
    for name, f in calls.items():
        with pytest.raises(ValueError, match=f"{name}.*no shape"):
            f()
    with pytest.raises(KeyError, match="'x'; there are 'all'"):
        b.rows_of("x")


@pytest.mark.parametrize("cells,sets,message", [
    ({"tri7": [(0, 1, 2)]}, None, "'tri7'"), ({"tri3": [(0, 1)]}, None, r"'tri3' needs whole numbers of the shape \(n, 3\)"), ({"tri3": [(0, 1, 7)]}, None, "the node 7, but the 3 nodes"),
    ({}, None, "at least one element"), ({"tri3": [(0, 1, 2)]}, {"a": [5]}, "set 'a': nodes: whole numbers from 0 to 2 are needed, not 5"), ({"tri3": [(0, 1, 2)]}, {"a": {"quad4": [0]}}, "'a' has elements 'quad4'"),
    ({"tri3": [(0, 1, 2)]}, {"a": {"tri3": [1]}}, "set 'a': tri3.*not 1"), ({"tri3": [(0, 1, 2)], "line2": [(0, 1)]}, {"a": {"tri3": [0], "line2": [0]}}, "several dimensions")])
def test_arrays_that_are_no_mesh(cells, sets, message):
    with pytest.raises(ValueError, match=message):
        from_arrays([(0, 0, 0), (1, 0, 0), (0, 1, 0)], cells, sets)


# ---------------------------------------------------------------- Model.carry
def test_carry():
    m = sc.Model(a=4.0, b=1.0)
    w = m.ellipse(m["a"], m["b"] * 2)
    s = w.stations(8)
    n = m.at(a=5.0)
    got = n.carry(dict(area=m["a"] * m["b"], plate=m.face(w), at=s[2], row=s, rest=[1, None, "x", (m["a"], 2.0)]))
    assert got["area"].value == 5.0 and got["rest"][:3] == [1, None, "x"] and got["rest"][3][0].value == 5.0
    assert got["plate"].area == pytest.approx(10 * math.pi, rel=1e-12) and got["plate"].model is n
    assert [float(x) for x in got["at"].point] == pytest.approx([0, 2, 0], abs=1e-12) and len(got["row"]) == 8
    assert n.carry(w) is n.carry(w) and got["plate"].measure()["d_measure"] == pytest.approx([2 * math.pi, 10 * math.pi], rel=1e-10)
    assert (got["plate"] - n.face(n.circle(got["area"] / 5))).area == pytest.approx(9 * math.pi, rel=1e-12)      # combined with new shapes
    with pytest.raises(ValueError, match="not made by Model.at"):
        m.carry(w)
    with pytest.raises(ValueError, match="another model"):
        n.carry([sc.Model(q=1.0)["q"]])
    with pytest.raises(ValueError, match="tag or a rule"):
        n.carry(m.face(w).faces[0])


# ---------------------------------------------------------------- Shape.flip
def test_flip():
    m = sc.Model(r=2.0)
    s = m.rect(4, 2).tag("skin").fragment(m.rect(4, 1, origin=(0, 1, 0), normal=(0, -1, 0)).tag("web"))
    normal = lambda q, t: np.array(q.faces_with(t)[0].normal)
    a, b = s.flip(), s.flip("web")
    assert np.array_equal(normal(a, "skin"), -normal(s, "skin")) and np.array_equal(normal(b, "skin"), normal(s, "skin")) and np.array_equal(normal(b, "web"), -normal(s, "web"))
    assert {e.index for e in b.edges} == {e.index for e in s.edges} and b.area == pytest.approx(s.area, rel=1e-13)
    X, c = (lambda q: (q.nodes, q.cells_of("web")["quad4"]))(b.mesh(0.5, element="quad"))
    assert (np.cross(X[c[:, 1]] - X[c[:, 0]], X[c[:, 2]] - X[c[:, 0]]) @ normal(b, "web") > 0).all()
    tube = m.circle(m["r"]).extrude(3)
    t = tube.flip()
    assert tube.thicken(0.1, "above").volume + t.thicken(0.1, "above").volume == pytest.approx(3 * math.pi * (2.1**2 - 1.9**2), rel=1e-10)
    assert t.measure()["d_measure"] == pytest.approx([6 * math.pi], rel=1e-12) and t.rebuild(r=3.0).area == pytest.approx(18 * math.pi, rel=1e-12)
    f, g = t.rebuild(r=3.0).faces[0], tube.rebuild(r=3.0).faces[0]
    assert np.dot(f.normal, f.point) * np.dot(g.normal, g.point) < 0
    with pytest.raises(ValueError, match="1 solid,"):
        m.box(1, 1, 1).flip()
    with pytest.raises(ValueError, match="no faces"):
        m.circle(1).flip()


# ---------------------------------------------------------------- Shape.between
def test_between_on_a_polygon():
    m = sc.Model(a=4.0, b=3.0)
    w = m.polyline([(0, 0, 0), (m["a"], 0, 0), (m["a"], m["b"], 0), (0, m["b"], 0)]).tag("w")
    p = w.between(m["a"], m["a"] + m["b"])                           # from joint to joint: the edge itself
    assert [e.index for e in p.edges] == [w.edges[1].index] and p.edges[0].tags == ["w"]
    p = w.between(1.0, m["a"] + 1)
    assert p.length == pytest.approx(4.0, abs=1e-12) and p.measure()["d_measure"] == pytest.approx([1, 0], abs=1e-12) and p.edges[0].tags == ["w"]
    assert p.rebuild(a=6.0).length == pytest.approx(6.0, abs=1e-12)
    assert w.between(end=(m["a"], 1, 0)).length == pytest.approx(5.0, abs=1e-12) and w.between(start=9.0).length == pytest.approx(2.0, abs=1e-12)
    s = w.stations([0.0, 0.25, 1.0])
    assert w.between(s[1], s[2]).length == pytest.approx(0.75 * 11, abs=1e-12) and w.between(s[0], s[2]).length == pytest.approx(11.0, abs=1e-12)
    with pytest.raises(ValueError, match="between.*length 4, .*4, 0, 0.*joint.*'a'"):
        w.between(4.0, 5.0)                                          # there only for a = 4
    with pytest.raises(ValueError, match="between.*end, at the length 1, must lie after the start, at 2"):
        w.between(2.0, 1.0)
    with pytest.raises(ValueError, match="between.*is not on the wire but 1 away"):
        w.between((1, -1, 0), 3.0)
    with pytest.raises(ValueError, match="between.*start, an end or both"):
        w.between()


def test_between_on_closed_and_curved_wires():
    m = sc.Model(a=5.0, b=3.0)
    w = m.ellipse(m["a"], m["b"])
    s = w.stations(8)
    for i, j in ((1, 3), (7, 1), (6, 2), (0, 2), (2, 0), (5, 4)):
        p = w.between(s[i], s[j])
        part = ((j - i) % 8 or 8) / 8
        assert p.length == pytest.approx(part * w.length, rel=1e-11)
        ends = p.stations(2)
        assert np.allclose([[float(x) for x in q.point] for q in ends], [[float(x) for x in s[k].point] for k in (i, j)], atol=1e-10)
        assert np.dot([float(x) for x in ends[0].tangent], [float(x) for x in s[i].tangent]) == pytest.approx(1, abs=1e-12)
        d = [(lambda q: q.between(*(q.stations(8)[k] for k in (i, j))).length)(w.rebuild(a=5 + h)) for h in (1e-4, -1e-4)]
        assert p.measure()["d_measure"][0] == pytest.approx((d[0] - d[1]) / 2e-4, abs=1e-6)
    assert p.rebuild(a=7.0).length == pytest.approx(7 / 8 * w.rebuild(a=7.0).length, rel=1e-10)
    with pytest.raises(ValueError, match="closed wire the start and the end"):
        w.between(s[1])
    with pytest.raises(ValueError, match="two different places"):
        w.between(s[1], s[1])
    h = m.helix(m["a"], pitch=2.0, turns=3)                          # a curve in space
    assert h.between(10.0, 40.0).length == pytest.approx(30.0, rel=1e-9)
    mesh = h.between(10.0, 40.0).mesh(2.0)
    assert np.abs(np.hypot(*mesh.nodes[:, :2].T) - 5).max() < 1e-9


def test_between_leaves_common_nodes():
    m = sc.Model()
    w = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0)])
    p = w.between(4.0, 9.0)
    assert set(e.index for e in p.edges) & set(e.index for e in w.edges)
    back = m.wire(m.line((1, 0, 0), (0, 0, 0)), m.line((1, 0, 0), (2, 0, 0)))       # the first edge runs against the wire
    q = back.stations(2)
    c = back.between(q[0], 1.5)
    assert np.allclose([float(x) for x in c.stations(2)[0].point], [float(x) for x in q[0].point]) and c.length == pytest.approx(1.5)


# ---------------------------------------------------------------- parallel wires, ends of splines, seams
@pytest.mark.parametrize("d", [0.25, -0.25, 0.025, 2.5e-4, -3.0, 30.0])
def test_a_small_distance_on_a_large_radius(d):
    m = sc.Model(a=1640.0)
    q = m.ellipse(m["a"], 0.9 * m["a"]).trim(end=m.line((0, 0, 0), (0, 3000, 0)))      # a quarter of an ellipse: the parallel curve is longer by the angle times the distance
    p = q.offset_wire(d)
    assert p.length - q.length == pytest.approx(d * math.pi / 2, abs=1e-7)
    assert p.measure()["d_measure"][0] == pytest.approx(q.length / 1640, rel=1e-9)
    oval = m.ellipse(m["a"], 0.9 * m["a"])
    assert oval.offset_wire(d).length - oval.length == pytest.approx(2 * math.pi * d, abs=1e-7)


@pytest.mark.parametrize("closed", [False, True])
@pytest.mark.parametrize("turn", [1, -1])
def test_parallel_wires_run_like_the_wire(closed, turn):
    m = sc.Model()
    w = m.polyline([(0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0)][::turn], closed=closed)
    for d in (0.5, -0.5):
        for joints in ("sharp", "round"):
            p = w.offset_wire(d, joints=joints)
            s, q = p.stations(12), w.stations(200)
            at = np.array([[float(x) for x in k.point] for k in q])
            for k in s[1:-1]:
                x = np.array([float(c) for c in k.point])
                near = q[int(np.linalg.norm(at - x, axis=1).argmin())]
                assert np.dot([float(c) for c in k.tangent], [float(c) for c in near.tangent]) > -1e-6
    if not closed:                                                   # twice to the same side is one step of the double distance
        assert w.offset_wire(-0.5).offset_wire(-0.5).length == pytest.approx(w.offset_wire(-1.0).length, abs=1e-9)


def test_tangents_at_the_ends_of_splines():
    m = sc.Model(a=2050.0)
    el = m.ellipse(m["a"], 1356.0)
    for w in (m.spline([(m["a"] * math.cos(t), 1356 * math.sin(t), 0) for t in np.linspace(0, 3, 30)]), m.spline([(0, 0, 0), (1, 0.5, 0), (2, 0, 0), (3, 1, 0)]), el.offset_wire(-60), el):
        for e in w.edges:
            s = e.stations(2)
            for k, f in ((0, 0.0), (1, 1.0)):
                assert np.abs(np.array([float(x) for x in s[k].tangent]) - e.tangent_at(f)).max() < 1e-9


def test_coplanar_sheets_keep_their_seam():
    m = sc.Model()
    s = m.rect(1, 1) + m.rect(1, 1, origin=(1, 0, 0))
    assert len(s.faces) == 2 and len(s.unify().faces) == 1 and s.area == pytest.approx(s.unify().area)
