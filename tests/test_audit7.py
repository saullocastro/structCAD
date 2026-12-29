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
