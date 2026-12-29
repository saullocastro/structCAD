"""Faults found by the review audit7: each test failed before its repair."""
import math
import re
import sys
import warnings
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import structcad as sc


def read_deck(path, card="ELSET"):
    """Sets of an Abaqus file by the rules of its manual: spaces and case count in quotation marks only, and equal names are one set."""
    out, key = {}, None
    for line in open(path):
        if line[0] == "*":
            q = re.search(rf'[*, ]{card}=("[^"]*"|[^,\n]*)', line)
            key = None if not q else q[1][1:-1] if q[1][0] == '"' else q[1].replace(" ", "").upper()
            inline = line.startswith(("*ELEMENT", "*NODE"))
        elif key is not None:
            out.setdefault(key, set()).update([int(line.split(",")[0])] if inline else map(int, line.split(",")))
    return out


@pytest.mark.parametrize("a, b", [("root edge", "rootedge"), ("Web", "web"), ("a,b", "a"), ("1", "1.2"), ("nall", "e_quad4")])
def test_abaqus_keeps_sets_with_similar_names_apart(tmp_path, a, b):
    """Abaqus drops spaces and the case of letters, and joins sets of one name: both parts were in both sets."""
    m = sc.Model()
    m.rect(2, 2).tag(a).fragment(m.rect(3, 2, origin=(2, 0, 0)).tag(b)).mesh(1, element="quad").export(tmp_path / "a.inp")
    E, N = read_deck(tmp_path / "a.inp"), read_deck(tmp_path / "a.inp", "NSET")
    E, N = ({k: S.get(k, S.get(k.upper())) for k in (a, b, "E_QUAD4")} for S in (E, N))
    assert len(E[a]) == 4 and len(E[b]) == 6 and not E[a] & E[b] and len(N[a]) == 9 and len(N[b]) == 12 and len(E["E_QUAD4"]) == 10


@pytest.mark.parametrize("name", ["x" * 81, 'a"b', "a\nb", "NALL", "E_TRI3"])
def test_names_that_abaqus_has_not_are_refused(tmp_path, name):
    M = sc.Model().rect(2, 2).tag(name).mesh(1)
    with pytest.raises(ValueError, match="Abaqus|this file"):
        M.export(tmp_path / "a.inp")
    assert not (tmp_path / "a.inp").exists()
    M.export(tmp_path / "a.inp", sets=False)


def test_a_core_is_not_part_of_the_skin_around_it(tmp_path):
    """All faces of an enclosed solid are common faces and have the tags of the solid around it: it got the properties of that one."""
    m = sc.Model()
    core = m.box(2, 2, 2, origin=(1, 1, 1))
    M = (m.box(4, 4, 4) - core).tag("skin").fragment(core.tag("core")).mesh(2)
    with pytest.warns(UserWarning, match="lies inside of other parts, and the tag 'skin'"):
        M.export(tmp_path / "a.bdf", pid={"skin": 1, "core": 2})
    X = M.nodes[M.cells["tet4"]].mean(1)
    inside = (abs(X - 2) < 1).all(1)
    pid = [int(line[16:24]) for line in open(tmp_path / "a.bdf") if line.startswith("CTETRA")]
    assert pid == [2 if q else 1 for q in inside]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m.box(4, 4, 4).tag("a").fragment(m.box(4, 4, 4, origin=(4, 0, 0)).tag("a")).mesh(4).export(tmp_path / "b.bdf", pid={"a": 1})


def test_beams_in_files(tmp_path):
    """The middle node of B32 comes second, and the orientation vector of a CBAR does not lie along the bar."""
    m = sc.Model()
    w = m.polyline([(0, 0, 0), (0, 0, 4), (4, 0, 4)])
    M = w.mesh(2, order=2)
    M.export(tmp_path / "a.inp")
    rows = [list(map(float, r.split(","))) for r in open(tmp_path / "a.inp") if r[0] in "0123456789"]
    X = {int(r[0]): np.array(r[1:]) for r in rows[:len(M.nodes)]}
    for r in rows[len(M.nodes):len(M.nodes) + 4]:
        a, b, c = (X[int(i)] for i in r[1:])
        assert np.allclose(b, (a + c) / 2)
    M = w.mesh(2)
    M.export(tmp_path / "a.bdf")
    for r, c in zip([r for r in open(tmp_path / "a.bdf") if r.startswith("CBAR")], M.cells["line2"]):
        v = [float(r[i:i + 8]) for i in (40, 48, 56)]
        assert np.linalg.norm(np.cross(v, M.nodes[c[1]] - M.nodes[c[0]])) > 1.9


@pytest.mark.parametrize("pid", [123456789, 0, -1, True, {"s": 1.5}, {"s": 10**8}])
def test_property_numbers_that_do_not_fit(tmp_path, pid):
    """Nine digits moved all nodes of an element by a column; 1.5 became 1."""
    with pytest.raises(ValueError, match="property number"):
        sc.Model().rect(2, 2).tag("s").mesh(1).export(tmp_path / "a.bdf", pid=pid)


def test_nastran_numbers_keep_their_digits(tmp_path):
    """A small part far from the origin was written with 10 digits: 1e-4 at 1e6."""
    from structcad.io import _num16
    m = sc.Model()
    M = m.box(.1, .1, .1, origin=(1234567.1, -1234567.1, 7654321.7)).mesh(.03, element="hex")
    M.export(tmp_path / "a.bdf")
    L = open(tmp_path / "a.bdf").read().split("\n")
    X = np.array([[float(a[40:56]), float(a[56:72]), float(b[8:24])] for a, b in zip(L, L[1:]) if a.startswith("GRID*")])
    assert abs(X - M.nodes).max() < 1e-6
    for x in [s * 10.0**k * f for k in range(-120, 30) for f in (1, 1 - 1e-16, 1 - 4e-16, 1 - 1e-13, 1.23456789012345678) for s in (1, -1)]:
        assert len(_num16(x)) == 16 and "." in _num16(x) and abs(float(_num16(x)) - x) <= 5.1e-10 * abs(x) + 2e-89


def test_fields_of_vtk(tmp_path):
    M = sc.Model().rect(2, 2).mesh(1)
    n = len(M.nodes)
    M.export(tmp_path / "a.vtk", point_data={"von Mises": np.arange(n)})
    assert "SCALARS von%20Mises double 1" in open(tmp_path / "a.vtk").read()
    for bad in (np.zeros((n, 6)), np.zeros((n, 2)), np.zeros(n + 3)):
        with pytest.raises(ValueError, match="point_data"):
            M.export(tmp_path / "a.vtk", point_data={"s": bad})


def test_triangles_far_from_the_origin(tmp_path):
    """32-bit numbers turned 164 triangles of a spring in a glTF file, and flattened thousands in an STL file, without a word."""
    import json
    m = sc.Model()
    s = m.sweep(m.disk(.3, (3, 0, 0), normal=(0, 1, 0)), m.helix(3, 2, 3)).translate((1e6, -3e5, 2e6))
    s.export(tmp_path / "a.glb")
    b = open(tmp_path / "a.glb", "rb").read()
    n = int.from_bytes(b[12:16], "little")
    G, D = json.loads(b[20:20 + n]), b[28 + n:]
    p = G["meshes"][0]["primitives"][0]

    def get(i, t, k):
        a = G["accessors"][i]
        return np.frombuffer(D, t, a["count"] * (k if a["type"] == "VEC3" else 1), G["bufferViews"][a["bufferView"]]["byteOffset"]).reshape(-1, k)
    X, N, tri = get(p["attributes"]["POSITION"], "<f4", 3).astype(float), get(p["attributes"]["NORMAL"], "<f4", 3), get(p["indices"], "<u4", 3)
    q = np.cross(X[tri[:, 1]] - X[tri[:, 0]], X[tri[:, 2]] - X[tri[:, 0]])
    assert ((q * N[tri[:, 0]]).sum(1) > 0).all()
    M = [np.reshape(k.get("matrix", np.eye(4).ravel()), (4, 4)).T for k in G["nodes"]]
    Y = X @ (M[0] @ M[1])[:3, :3].T + (M[0] @ M[1])[:3, 3]
    lo, hi = np.array(s.bbox) / 1e3
    assert np.allclose(Y.min(0), (lo[0], lo[2], -hi[1]), atol=2e-5, rtol=0) and np.allclose(Y.max(0), (hi[0], hi[2], -lo[1]), atol=2e-5, rtol=0)
    with pytest.warns(UserWarning, match="single precision"):
        s.export(tmp_path / "a.stl")
    s.export(tmp_path / "b.stl", binary=False)
    V = np.array([r.split()[1:] for r in open(tmp_path / "b.stl") if r.startswith("vertex")], float).reshape(-1, 3, 3)
    n = np.array([r.split()[2:] for r in open(tmp_path / "b.stl") if r.startswith("facet")], float)
    q = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    assert ((q * n).sum(1) > .99 * np.linalg.norm(q, axis=1)).all()


def test_seam_along_an_edge_that_another_part_divides():
    """Both long edges of the foot of a web were selected; a stiffener ends at one of them, which is two edges in the joined parts, and this side was not welded."""
    m = sc.Model()
    s = m.collect(m.box(60, 20, 5, origin=(0, 0, -5)), m.box(60, 2, 10, origin=(0, 10, 0)), m.box(2, 8, 10, origin=(20, 2, 0)))
    for k in (1, 2):
        E = [e for e in s.solids[1].edges if abs(e.midpoint[2]) < 1e-9 and abs(e.tangent[0]) > .9][:k]
        assert sum(float(w["length"]) for w in s.fillet_weld(E, 1.0).info["welds"]) == pytest.approx((58, 118)[k - 1])
    a = m.box(30, 20, 2) + m.box(2, 20, 30)
    s = m.collect(a, m.box(10, 20, 10, origin=(12, 0, 2)))
    E = [e for e in s.solids[0].edges if e.concave] + [e for e in s.solids[1].edges if abs(e.midpoint[2] - 2) < 1e-9 and abs(e.tangent[1]) > .9]
    with pytest.warns(UserWarning, match="1 of the selected edges"):
        s.fillet_weld(E, 1.0)


def test_order_of_faces_at_an_edge_without_a_direction():
    """Four faces met at an edge of two surfaces with one tangent plane: its direction was not a number, and a Boolean operation read outside of its memory (crash)."""
    from structcad.mesh import swept_parts
    m = sc.Model(r=5.0)
    a, b = math.sin(.7), 1 - math.cos(.7)
    path = m.wire(m.line((0, 0, 0), (30, 0, 0)), m.arc3((30, 0, 0), (30 + 20 * a, 20 * b, 0), (50, 20, 0)), m.arc3((50, 20, 0), (50, 20 + 15 * a, 15 * b), (50, 35, 15)), m.line((50, 35, 15), (50, 35, 50)))
    s = m.sweep(m.disk(m["r"], normal=(1, 0, 0)), path.rotate(math.pi / 2, axis=(1, 0, 0)))
    try:
        assert swept_parts(s).volume == pytest.approx(s.volume, rel=1e-9)
    except ValueError as e:
        assert "swept_parts" in str(e)


def test_material_directions_on_nothing():
    """`on` with no face, an empty list or the tag of an edge, gave NaN for every element."""
    from structcad.structural import material_directions
    m = sc.Model()
    s = m.rect(4, 2)
    s.edges[0].tag("root")
    for on in ([], "root", s.edges[0]):
        with pytest.raises(ValueError, match="no face"):
            material_directions(s.mesh(1), (1, 0, 0), on=on)


def test_numbers_and_holes_of_a_drawing():
    """In metres a hole of 8 mm got the callout 0.01; a tube without thickness counted as two holes."""
    m = sc.Model()
    v = sc.Drawing(m.box(.1, .06, .005).hole(.004, (.02, .02, .005))).view("top")
    with pytest.warns(UserWarning, match="0.008 is written as 0.01"):
        v.holes()
    collar = m.cylinder(3, 10, origin=(10, 10, 0)).sheet("side")
    for s in (collar, collar.rotate(1, axis=(0, 0, 1)), (m.rect(20, 20) - m.disk(3, (10, 10, 0))) | collar):
        assert [q.text for q in sc.Drawing(s).view("top").holes()] == ["\xd86"]


def test_tag_of_triangles_that_no_face_keeps():
    """A load patch on a quarter of a plane face vanished with its tag."""
    m = sc.Model()
    M = m.box(4, 2, 1).tessellate(.1)
    X, F = np.array(M.nodes), np.array(M.triangles)
    up = [i for i, t in enumerate(F) if np.ptp(X[t][:, 2]) < 1e-9 and X[t][0, 2] > .5]
    mid = X[F[up[0]]].mean(0)
    X = np.vstack([X, mid])
    n, (a, b, c) = len(X) - 1, F[up[0]]
    F = np.vstack([np.delete(F, up[0], 0), [(a, b, n), (b, c, n), (c, a, n)]])
    tags = ["rest"] * (len(F) - 1) + ["load"]
    with pytest.warns(UserWarning, match="no face has the tag 'load'"):
        m.from_triangles(X, F, tags=tags)
    s = m.from_triangles(X, F, tags=tags, recognize=False)
    assert sum(f.area for f in s.faces_with("load")) == pytest.approx(4 / 3)


def test_names_that_gmsh_has_not_are_refused(tmp_path):
    M = sc.Model().rect(2, 2).tag('a"b').mesh(1)
    with pytest.raises(ValueError, match="Gmsh"):
        M.export(tmp_path / "a.msh")
    assert not (tmp_path / "a.msh").exists()
