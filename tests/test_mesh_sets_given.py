"""Sets of meshes and files: the names "side", "start" and "end" that an operation gives to its faces make none, the same names given by the user do."""
import numpy as np
import pytest
import structcad as sc
from structcad.io import numbering
from structcad.structural import mesh_sets

AUTO = {"side", "start", "end"}


def names(M, **kw):
    return {k for k in mesh_sets(M, **kw) if not k.startswith("part:")}


def makers(m):
    ring = m.rect(1, 1, origin=(3, 0, 0))
    return {"extrude": m.disk(2).extrude((0, 0, 3)), "revolve": ring.revolve(axis=(0, 1, 0), angle=1.), "loft": m.loft([m.disk(2), m.disk(1, (0, 0, 3))]),
            "sweep": m.sweep(m.disk(1), m.line((0, 0, 0), (0, 0, 5))), "sheet": m.line((0, 0, 0), (4, 0, 0)).extrude((0, 0, 3)), "cylinder": m.cylinder(1, 3)}


@pytest.mark.parametrize("name", ["extrude", "revolve", "loft", "sweep", "sheet", "cylinder"])
def test_names_of_operations(name):
    s = makers(sc.Model())[name]
    auto = AUTO & {t for q in s.faces + s.edges for t in q.tags}
    assert auto and not AUTO & names(s.mesh(1.)) and auto <= names(s.mesh(1.), sets="all")
    for t in auto:                                                          # the tags stay on the shape
        assert s.faces_with(t) or s.edges_with(t)
        assert len(s.mesh(1.).nodes_of(t))


def test_the_user_gives_the_same_name():
    """On the whole shape, on one face, and beside another part that has the name from its operation."""
    m = sc.Model()
    a, b = m.disk(1).extrude((0, 0, 1)), m.disk(1, (5, 0, 0)).extrude((0, 0, 1))
    s = m.fuse([a.tag("side"), b])
    M = s.mesh(.7)
    assert names(M) == {"side"} and M.nodes[mesh_sets(M)["side"]["nodes"], 0].max() < 1.01
    assert M.nodes[mesh_sets(M, sets="all")["side"]["nodes"], 0].max() > 5
    c = m.disk(1).extrude((0, 0, 1))
    top = next(f for f in c.faces if "end" in f.tags)
    top.tag("end")
    N = c.mesh(.7)
    assert names(N) == {"end"} and np.allclose(N.nodes[mesh_sets(N)["end"]["nodes"], 2], 1)
    assert top.tags.count("end") == 1 and all(t.isprintable() for f in c.faces for t in f.tags)


def test_the_mark_stays():
    """Through a Boolean, a fragment, copies, a motion and a rebuild."""
    m = sc.Model(r=1.)
    s = m.disk(m["r"]).extrude((0, 0, 2)).tag("side")
    for q in (s - m.box(.4, .4, 5, origin=(0, 0, -1)), s.translate((3, 0, 0)), s.repeat(2, (4, 0, 0)), s.fragment(m.rect(4, 4, origin=(-2, -2, 1.))), s.rebuild(r=1.3)):
        assert "side" in names(q.mesh(.8)) and "start" not in names(q.mesh(.8))


def test_first_tag():
    """A name of the user comes before the names of the parts; its order does not hang on the mark."""
    m = sc.Model()
    s = m.disk(1).extrude((0, 0, 2)).tag("side").tag("core")
    assert all(f.tags[0] == "core" and set(f.tags) >= {"core", "side"} for f in s.faces)


def test_files(tmp_path):
    m = sc.Model()
    s = m.line((0, 0, 0), (4, 0, 0)).extrude((0, 0, 3)).fragment(m.line((2, 0, 1), (2, 3, 1)).extrude((0, 0, 1)).tag("rib"))
    M = s.mesh(1., element="quad")
    M.export(tmp_path / "a.inp")
    M.export(tmp_path / "b.inp", sets="all")
    M.export(tmp_path / "c.inp", sets=False)
    a, b, c = ((tmp_path / f"{q}.inp").read_text() for q in "abc")
    assert "SET=side" not in a and "SET=rib" in a and "SET=side" in b and "SET=rib" in b and "SET=rib" not in c
    M.export(tmp_path / "a.msh")
    M.export(tmp_path / "b.msh", sets="all")
    a, b = ((tmp_path / f"{q}.msh").read_text() for q in "ab")
    assert '"side"' not in a and '"rib"' in a and '"side"' in b
    assert "side" not in numbering(M)["node_sets"] and "side" in numbering(M, sets="all")["node_sets"] and "side" in numbering(M, ".msh", sets="all")["element_sets"]
    M.export(tmp_path / "a.bdf", pid={"rib": 2, "side": 1})                 # a name in pid is asked for
    with pytest.raises(ValueError, match="sets"):
        mesh_sets(M, sets="some")


@pytest.mark.parametrize("ext", ["step", "igs"])
@pytest.mark.parametrize("user", [False, True])
def test_names_of_a_file(tmp_path, ext, user):
    """What a STEP or IGES file calls a face was given by the file. The mark of the kernel is not written: the faces have the same names whether the user or the extrusion gave them."""
    m = sc.Model()
    s = m.disk(1).extrude((0, 0, 2))
    if user:
        s = s.tag("side")                                                   # the whole body, which gives it to the solid too
    p = tmp_path / f"a.{ext}"
    s.export(p)
    raw = p.read_bytes()
    assert b"\x01" not in raw and b"X2\\0001" not in raw and b"side" in raw
    q = (sc.read_step if ext == "step" else sc.read_iges)(str(p))
    assert {t for f in q.faces for t in f.tags} >= {"side", "end"} and {"side", "end"} <= names(q.mesh(.7))
