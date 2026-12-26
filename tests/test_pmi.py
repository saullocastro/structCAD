"""Dimensions, tolerances and validation properties in STEP files: written and read back, and a file written by OCCT 8.0.1 (verification/pmi reads ours with OCCT)."""
import os
import re
import warnings
from math import atan, pi, sqrt
import numpy as np
import pytest
import structcad as sc
from structcad.features import holes
from structcad.pmi import Pmi, PmiItem

DATA = os.path.join(os.path.dirname(__file__), "data")
near = lambda a, b, tol=1e-9: abs(float(a) - b) <= tol * max(1, abs(b))


def plate(k=1.0, **p):
    m = sc.Model(**{**dict(d=10.0 * k, L=60.0 * k, x=20.0 * k), **p})
    s = m.box(m["L"], 40 * k, 10 * k).hole(m["d"] / 2, (m["x"], 20 * k, 10 * k)).hole(m["d"] / 2, (45 * k, 20 * k, 10 * k), depth=6 * k)
    a, b = holes(s) if holes(s)[0].through else holes(s)[::-1]
    p = Pmi(s).datum("zmin", "A").datum("xmin", "B").datum("ymin", "C").datum(b, "D")
    p.size(a, "H7").distance("zmin", "zmax", (.1 * k, -.2 * k)).distance("xmin", a, basic=True).distance(a, b, 0.1 * k).angle("xmin", "ymin", 0.01).size(b, radius=True, reference=True)
    p.tolerance(a, "position", .05 * k, ["A", "B(M)", "C"], diameter=True, modifier="M").tolerance("zmax", "flatness", .02 * k).tolerance("zmax", "parallelism", .03 * k, ["A"])
    p.tolerance(None, "surface_profile", .4 * k, ["A-B"]).note("Ra 1.6", "zmax").note("remove burrs, 100 % checked").material("S355", 7850.0, "EN 10025-2")
    return m, s, p


@pytest.mark.parametrize("k, unit", [(1.0, "mm"), (1e-3, "m"), (1e3, "um"), (1.0, "in")])
def test_there_and_back(tmp_path, k, unit):
    m, s, p = plate(k)
    s.export(tmp_path / "a.step", pmi=p, units=unit)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        t = sc.Model().read_step(tmp_path / "a.step", units=unit)
    q = t.info["pmi"]
    assert sorted(map(repr, p.items)) == sorted(map(repr, q.items)) and near(q.materials[0][1], 7850) and q.materials[0][::2] == ("S355", "EN 10025-2")
    for i in q.items:                                                                    # the same faces, and the dimensions still measured
        j = next(j for j in p.items if repr(j) == repr(i))
        assert sorted(round(f.area / k ** 2, 6) for g in i.features for f in g) == sorted(round(f.area / k ** 2, 6) for g in j.features for f in g)
        assert (i.measured is None) == (i.kind not in ("diameter", "radius", "distance", "angle")) and (i.measured is None or near(i.measured, float(j.value)))
    e = t.info["validation"]["error"]
    assert set(e) == {"volume", "area", "centroid"} and max(e.values()) < 1e-12
    head = open(tmp_path / "a.step").read(600)
    assert "AP242" in head


def test_values_follow_the_model():
    m, s, p = plate()
    v = {(i.kind, i.text): i for i in p.items}
    rate = lambda e: sc.structural._grad(m, [e])[1][0]
    d = [i for i in p.items if i.kind == "distance"]
    assert np.allclose(rate(v["diameter", ""].value), (1, 0, 0)) and np.allclose([rate(i.value) for i in d], [(0, 0, 0), (0, 0, 1), (0, 0, -1)]) and np.allclose(rate(v["radius", ""].value), (.5, 0, 0))
    q = p.rebuild(d=12.0, x=18.0)
    assert [round(float(i.value), 9) for i in q.items if i.kind in ("diameter", "distance", "radius")] == [12, 10, 18, 27, 6] and q.materials == p.materials
    assert [repr(i).split(" ")[1] for i in q.items] == [repr(i).split(" ")[1] for i in p.items]


def test_other_sizes():
    m = sc.Model(a=8.0, b=5.0, h=6.0)
    c = Pmi(m.cone(m["a"], m["b"], m["h"])).size(lambda f: f.type != "plane")
    assert c.items[0].kind == "cone angle" and near(c.items[0].value, 2 * atan(.5))
    assert np.allclose(sc.structural._grad(m, [c.items[0].value])[1][0], np.array([1, -1, -.5]) * 2 / 6 / 1.25)
    p = Pmi(m.sphere(m["a"])).size(lambda f: True, 0.1)
    assert p.items[0].kind == "spherical diameter" and near(p.items[0].value, 16)
    p = Pmi(m.torus(20, m["b"])).size(lambda f: True, radius=True)
    assert p.items[0].kind == "toroidal minor radius" and near(p.items[0].value, 5)
    w = m.polygon([(0, 0, 0), (40, 0, 0), (0, 0, 30)]).extrude((0, 10, 0))
    slope = lambda f: min(abs(f.normal[0]), abs(f.normal[2])) > .1
    bottom = lambda f: f.normal[2] < -.99
    assert near(Pmi(w).angle(slope, bottom).items[0].value, atan(30 / 40))


def test_feature_of_mixed_faces():
    """A file may count the cone at the bottom of a drilled hole to its diameter: the cylinder is measured, whichever face comes first."""
    m = sc.Model(d=5.5)
    s = m.box(20, 20, 20) - (m.cylinder(m["d"] / 2, 12, origin=(10, 10, 8)) + m.cone(0.0, m["d"] / 2, 1.5, origin=(10, 10, 6.5)))
    f = sorted((f for f in s.faces if f.type != "plane"), key=lambda f: f.type)
    assert [q.type for q in f] == ["cone", "cone", "cylinder", "cylinder"]
    for g in (f, f[::-1]):
        assert near(PmiItem("diameter", [g]).measured, 5.5) and near(PmiItem("radius", [g]).measured, 2.75) and near(PmiItem("cone angle", [g]).measured, 2 * atan(2.75 / 1.5))
    assert PmiItem("spherical diameter", [f]).measured is None


def test_refused(tmp_path):
    m, s, p = plate()
    a = holes(s)[0]
    for call, why in ((lambda: p.datum("zmax", "A"), "defined already"), (lambda: p.datum("zmax", "a"), "capital"), (lambda: p.size("zmax"), "needs a cylinder"), (lambda: p.distance("xmin", "ymin"), "angle of 90 degrees"),
                      (lambda: p.angle("xmin", "xmax"), "parallel"), (lambda: p.size("side"), "do not have the same"), (lambda: p.tolerance("zmax", "position", .1, ["E"]), "'E' is not defined"),
                      (lambda: p.tolerance("zmax", "flatness", .1, ["A"]), "form"), (lambda: p.size("nothing"), "selects no face"), (lambda: p.size(sc.Model().sphere(1).faces[0]), "not a face"), (lambda: p.note(" "), "needs a text"),
                      (lambda: p.size(a, "17"), "fit"), (lambda: p.distance("zmin", "zmax", "H7"), "belongs to a size"), (lambda: p.material("x", -1.0), "positive"),
                      (lambda: m.box(1, 1, 1).export(tmp_path / "b.step", pmi=p), "not written")):
        n = len(p.items)
        with pytest.raises(ValueError, match=why):
            call()
        assert len(p.items) == n


def test_file_of_another_program():
    """Written by OCCT with a diameter 10 H7, a height 10 +0.1 -0.2, datum A, a position and a flatness; that program writes the grade as 9, the lower deviation without its sign,
    and the density in g3 cm2."""
    with pytest.warns(UserWarning, match="density was skipped"):
        s = sc.Model().read_step(os.path.join(DATA, "occt_pmi.step"))
    p = s.info["pmi"]
    d, h, a, x, f = p.items
    assert (d.kind, d.value, d.fit, len(d.features[0])) == ("diameter", 10, "H9", 2) or (d.kind, d.value, d.fit) == ("diameter", 10, "H9")
    assert (h.kind, h.value, h.tol) == ("distance", 10, (.1, .2)) and near(h.measured, 10) and near(d.measured, 10)
    assert (a.kind, a.text) == ("datum", "A") and near(a.features[0][0].centroid[2], 0)
    assert (x.kind, x.value, x.diameter, x.modifier, x.datums) == ("position", .05, True, "M", ("A",)) and (f.kind, f.value) == ("flatness", .02) and near(f.features[0][0].centroid[2], 10)
    v = s.info["validation"]
    assert near(v["file"]["volume"], 60 * 40 * 10 - 250 * pi) and max(v["error"].values()) < 1e-10 and s.info["material"] == "steel"


def test_wrong_file_is_noticed(tmp_path):
    m = sc.Model()
    m.box(3, 2, 1).export(tmp_path / "a.step", validation=True)
    t = open(tmp_path / "a.step").read()
    assert "AUTOMOTIVE_DESIGN" in t and re.search(r"VOLUME_MEASURE\([0-9.]+\)", t)
    open(tmp_path / "b.step", "w").write(re.sub(r"VOLUME_MEASURE\([0-9.]+\)", "VOLUME_MEASURE(6.1)", t))
    with pytest.warns(UserWarning, match="volume 6.* instead of 6.1"):
        s = sc.Model().read_step(tmp_path / "b.step")
    assert near(s.info["validation"]["error"]["volume"], .1 / 6.1, 1e-6)
    m.box(3, 2, 1).export(tmp_path / "c.step")
    assert "validation" not in open(tmp_path / "c.step").read() and "validation" not in sc.Model().read_step(tmp_path / "c.step").info


def test_assembly(tmp_path):
    """Each part has its own information; a part used twice gives the faces of both uses. The properties are combined with the placements."""
    m, s, p = plate()
    pin = m.cylinder(4.0, 25)
    q = Pmi(pin).size(lambda f: f.type != "plane", "h6").material("C45")
    A = sc.Assembly("a").add(s, "plate").add(pin, "pin1", at=(20, 20, 0)).add(pin, "pin2", at=(45, 20, 4), angle=.3, axis=(1, 2, 0))
    A.export(tmp_path / "a.step", pmi=[p, q])
    t = sc.Model().read_step(tmp_path / "a.step")
    r = t.info["pmi"]
    d, = [i for i in r.items if i.fit == "h6"]
    assert len(r.items) == len(p.items) + 1 and sum(f.area for f in d.features[0]) / (2 * pi * 4 * 25) == pytest.approx(2) and {x[0] for x in r.materials} == {"S355", "C45"}
    assert max(t.info["validation"]["error"].values()) < 1e-10
    assert [x.material for x in A.bill()] == ["S355", "C45"]


def test_tags_stay_clean(tmp_path):
    """The marks that find the faces are not written as names, and unknown entities do not stop the import."""
    m, s, p = plate()
    s.export(tmp_path / "a.step", pmi=p)
    t = sc.Model().read_step(tmp_path / "a.step")
    assert any(x.startswith("pmi=") for f in t.faces for x in f.tags)
    t.export(tmp_path / "b.step", pmi=t.info["pmi"])
    x = open(tmp_path / "b.step").read()
    assert "pmi=" not in x and len(sc.Model().read_step(tmp_path / "b.step").info["pmi"].items) == len(p.items)
    x = open(tmp_path / "a.step").read()
    open(tmp_path / "c.step", "w").write(re.sub(r"DIMENSIONAL_SIZE\((#\d+),'diameter'\)", r"DIMENSIONAL_SIZE()", x))
    with pytest.warns(UserWarning, match="DIMENSIONAL_SIZE was skipped"):
        t = sc.Model().read_step(tmp_path / "c.step")
    assert near(t.volume, s.volume) and len(t.info["pmi"].items) == len(p.items) - 1
