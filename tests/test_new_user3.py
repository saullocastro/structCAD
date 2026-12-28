"""Whole tasks of a new user: what went wrong in them. Each test names its task."""
import math
import os
import warnings

import numpy as np
import pytest
import structcad as sc
from structcad.mesh import swept_parts

pi = math.pi


def tube(m, h):
    return (m.rect(100, 100) - m.rect(88, 88, origin=(6, 6, 0))).extrude((0, 0, h))


def test_weld_joins_two_parts():
    """Welded frame: the four inner corners along a square tube got beads too."""
    m = sc.Model(a=4.0)
    s = m.collect(m.box(200, 200, 15, origin=(-50, -50, -15)), tube(m, 300))
    j = s.fillet_weld(throat=m["a"])
    assert float(j.info["welds"][0]["length"]) == pytest.approx(4 * 100 + 4 * 88, rel=1e-12)
    assert j.volume - s.volume == pytest.approx(16 * 752, rel=1e-9)                    # the corners outside add what those inside take
    assert j.measure()["d_measure"][0] == pytest.approx(2 * 4 * 752, rel=1e-9)
    for alone in (tube(m, 300), m.box(50, 40, 6) + m.box(6, 40, 50)):
        with pytest.raises(ValueError, match="within one part"):
            alone.fillet_weld(throat=3)
    pipe = m.collect(m.cylinder(30, 100) - m.cylinder(26, 100), m.cylinder(40, 30, origin=(0, 0, -30)) - m.cylinder(26, 30, origin=(0, 0, -30)))
    assert float(pipe.fillet_weld(throat=4).info["welds"][0]["length"]) == pytest.approx(60 * pi, rel=1e-12)


def test_hexahedra_along_a_path_of_several_pieces():
    """Cooling channel: a sleeve of hexahedra along line, arc, arc, line."""
    m = sc.Model(r=5.0)
    s6, s3 = 20 * math.sin(pi / 3), 20 * math.cos(pi / 6)
    xe = 30 + 2 * s6
    path = m.wire(m.line((0, 20, 20), (30, 20, 20)), m.arc3((30, 20, 20), (40, 20, 40 - s3), (30 + s6, 20, 30)),
                  m.arc3((30 + s6, 20, 30), (xe - 10, 20, 20 + s3), (xe, 20, 40)), m.line((xe, 20, 40), (120, 20, 40)))
    L = 30 + 40 * pi / 3 + 120 - xe
    s = m.sweep(m.rect(20, 20, center=(0, 20, 20), normal=(1, 0, 0)) - m.disk(m["r"], (0, 20, 20), (1, 0, 0)), path)
    with pytest.raises(ValueError, match="swept_parts"):
        s.mesh(5, element="hex")
    with warnings.catch_warnings():                                                      # "only touch" is said of the common edges of the pieces, which are joined
        warnings.simplefilter("error")
        p = swept_parts(s)
    assert p.volume == pytest.approx((400 - 25 * pi) * L, rel=1e-12) and p.measure()["d_measure"][0] == pytest.approx(-10 * pi * L, rel=1e-10)
    M = p.mesh(5, element="hex")
    assert len(np.unique(M.nodes.round(7), axis=0)) == len(M.nodes)                       # no node twice where the pieces meet
    assert list(M.cells) == ["hex8"] and M.n_inverted == 0 and M.measure() == pytest.approx(p.volume, rel=0.02)
    c = M.cells["hex8"]                                                                  # one mesh: the pieces share the nodes of their sections
    side = np.sort(c[:, [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]].reshape(-1, 4), axis=1)
    q, n = np.unique(side, axis=0, return_counts=True)
    x = M.nodes[q[n == 1]].mean(1)
    assert n.max() == 2 and all((abs(x[:, 0] - v) < 1e-9).sum() == (abs(x[:, 0]) < 1e-9).sum() for v in (0, 120)) and not (abs(x[:, 0] - 30) < 1e-6).any()
    assert p.rebuild(r=4.0).volume == pytest.approx((400 - 16 * pi) * L, rel=1e-12)


def read_sets(path, word):
    out, name = {}, None
    with open(path) as f:
        for line in f:
            if line[0] == "*":
                name = line.split("=")[-1].strip() if line.startswith("*" + word) else None
            elif name:
                out.setdefault(name, []).extend(int(v) for v in line.split(","))
    return out


def test_element_sets_and_properties_by_tag(tmp_path):
    """Wing box and stiffened panel: sections and properties belong to elements, and the files had sets of nodes only."""
    m = sc.Model()
    s = m.fragment(m.rect(40, 20).tag("skin").tag("color=#aabbcc"), m.rect(40, 12, origin=(0, 10, 0), normal=(0, -1, 0)).tag("web"), m.disk(4, (10, 5, 0)).tag("pad"))
    M = s.mesh(3, element="quad")
    path = str(tmp_path / "a.inp")
    M.export(path)
    E = read_sets(path, "ELSET")
    X, cells = M.nodes, [M.nodes[c] for k in M.cells.values() for c in k]
    assert {"skin", "web", "pad"} <= set(E) and not any("color" in k for k in E)
    c = np.array([x.mean(0) for x in cells])
    assert sorted(E["web"]) == [int(i) + 1 for i in np.flatnonzero(abs(c[:, 2]) > 1e-6)] and sorted(E["skin"]) == [int(i) + 1 for i in np.flatnonzero(abs(c[:, 2]) < 1e-6)]
    assert sorted(E["pad"]) == [int(i) + 1 for i in np.flatnonzero((abs(c[:, 2]) < 1e-6) & (np.hypot(c[:, 0] - 10, c[:, 1] - 5) < 4))]
    M.export(path, sets=False)
    assert not read_sets(path, "ELSET") and not read_sets(path, "NSET=s")
    bdf = str(tmp_path / "a.bdf")
    M.export(bdf, pid={"pad": 7, "skin": 1, "web": 2})                                    # the pad is skin too: the first tag counts
    with open(bdf) as f:
        pid = [int(r[16:24]) for r in f if r[:5] in ("CQUAD", "CTRIA")]
    assert [i + 1 for i, k in enumerate(pid) if k == 7] == sorted(E["pad"]) and [i + 1 for i, k in enumerate(pid) if k == 2] == sorted(E["web"]) and set(pid) == {1, 2, 7}
    for bad, error, word in (({"skin": 1}, ValueError, "none of the tags"), ({"skn": 1}, KeyError, "'skin'")):
        with pytest.raises(error, match=word):
            M.export(str(tmp_path / "b.bdf"), pid=bad)
    assert not os.path.exists(str(tmp_path / "b.bdf"))
    two = m.fragment(m.box(4, 4, 2), m.box(4, 4, 1, origin=(0, 0, 2))).mesh(1, element="hex")
    two.export(path)
    P = read_sets(path, "ELSET")
    z = two.nodes[two.cells["hex8"]].mean(1)[:, 2]
    assert P["part:0"] == [int(i) + 1 for i in np.flatnonzero(z < 2)] and P["part:1"] == [int(i) + 1 for i in np.flatnonzero(z > 2)]
    mix = m.fragment(m.box(4, 4, 2).tag("foot"), m.box(4, 4, 1, origin=(0, 0, 2)).tag("post")).mesh(1.5, order=2)    # tagged as a whole before they are joined
    mix.export(path)
    mix.export(bdf, pid={"foot": 3, "post": 4})
    P = read_sets(path, "ELSET")
    with open(bdf) as f:
        pid = [int(r[16:24]) for r in f if r.startswith("CTETRA")]
    assert P["foot"] == P["part:0"] == [i + 1 for i, k in enumerate(pid) if k == 3] and P["post"] == P["part:1"] == [i + 1 for i, k in enumerate(pid) if k == 4]
    m.polyline([(0, 0, 0), (9, 0, 0)]).tag("beam").mesh(3).export(path)
    assert read_sets(path, "ELSET")["beam"] == [1, 2, 3]


def test_material_directions_of_some_faces():
    """Wing box: the span is normal to the ribs, which need no direction."""
    from structcad.structural import material_directions
    m = sc.Model()
    s = m.fragment(m.rect(40, 20).tag("skin"), m.rect(20, 12, origin=(20, 0, 0), normal=(1, 0, 0), xdir=(0, 1, 0)).tag("rib"))
    M = s.mesh(4, element="quad")
    with pytest.raises(ValueError, match="`on`"):
        material_directions(M, (1, 0, 0))
    e = material_directions(M, (1, 0, 0), on="skin")["quad4"]
    flat = np.ptp(M.nodes[M.cells["quad4"]][:, :, 2], axis=1) < 1e-9
    assert np.allclose(e[flat, 0], (1, 0, 0)) and np.isnan(e[~flat]).all() and (~flat).any()
    with pytest.raises(KeyError):
        material_directions(M, (1, 0, 0), on="skn")


def test_callouts_of_a_blank():
    """Sheet metal: the drawing of a blank had no callouts for its holes, without a word."""
    m = sc.Model(d=8.0)
    p = m.box(80, 50, 2).flange("zmax & xmax", 30, 3, inside=True)
    for x in (15, 45):
        p = p.hole(m["d"] / 2, (x, 25, 2))
    b = p.hole(3, (30, 10, 2)).unfold(0.42)
    c = sc.Drawing(b).view("top").holes(tol=0.1)
    assert sorted(q.text for q in c) == ["2\xd7 \xd88 \xb10.1", "\xd86 \xb10.1"]
    assert max(q.gradient[0] for q in c) == pytest.approx(1, abs=1e-12)
    v = sc.Drawing(b).view("top")
    assert [q.text for q in v.holes(skip=lambda e: e.length < 10)] == ["2\xd7 \xd88"]
    assert sc.Drawing(b).view("front").holes() == []
    ring = m.disk(20) - m.disk(5, (3, 0, 0))                                             # the rim is no hole
    split = ring.fragment(m.line((3, -19, 0), (3, -5, 0)), m.line((3, 5, 0), (3, 19, 0)))       # bend lines that end at the hole
    for s in (ring, split):
        assert [q.text for q in sc.Drawing(s).view("top").holes()] == ["\xd810"]


def test_empty_shape_has_no_mesh():
    """Family of parts from a table: a bore wider than the part left nothing, and the mesh had no nodes, without a word."""
    m = sc.Model(d=2.0)
    s = m.cylinder(diameter=4, height=1) - m.cylinder(diameter=m["d"], height=1)
    with pytest.raises(ValueError, match="empty"):
        s.rebuild(d=5.0).mesh(1)
