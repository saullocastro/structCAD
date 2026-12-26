"""Export: IGES, STEP with colours, layers and assemblies, glTF, OBJ, VRML and the viewer. Values from closed formulas; files are read back by the
importers of structCAD or by the small readers here. The same files are read by OpenCASCADE in verification/export."""
import base64
import json
import re
import struct
from math import cos, pi, sin
import numpy as np
import pytest
import structcad as sc
from structcad.gltf import tessellate
from structcad.iges_in import Iges, _deboor
from structcad.iges_in import point as curve_point


def area(s):
    return sum(f.area for f in s.faces)


SOLIDS = {
    "box": (lambda m, k: m.box(3 * k, 2 * k, k), 6, 22), "cylinder": (lambda m, k: m.cylinder(k, 2 * k, axis=(1, 2, 3)), 2 * pi, 6 * pi),
    "cone": (lambda m, k: m.cone(k, 0, 2 * k), 2 * pi / 3, pi * (1 + 5**.5)), "frustum": (lambda m, k: m.cone(k, 2 * k, k), 7 * pi / 3, pi * (5 + 3 * 2**.5)),
    "sphere": (lambda m, k: m.sphere(k, (k, 2 * k, 0)), 4 * pi / 3, 4 * pi), "torus": (lambda m, k: m.torus(3 * k, k), 6 * pi**2, 12 * pi**2),
    "cavity": (lambda m, k: m.box(2 * k, 2 * k, 2 * k) - m.sphere(.5 * k, (k, k, k)), 8 - pi / 6, 24 + pi),
    "drilled ball": (lambda m, k: m.sphere(k) - m.cylinder(.6 * k, 4 * k, origin=(0, 0, -2 * k)), 4 / 3 * pi * .8**3, 4 * pi * .8 * 1.6),
    "elliptic": (lambda m, k: m.face(m.ellipse(k, 2 * k, (0, 0, 0))).extrude(k), 2 * pi, None),
    "mirrored": (lambda m, k: (m.cone(2 * k, k, k, origin=(4 * k, 0, 0)) + m.torus(k, .5 * k, center=(-4 * k, 0, 0)) + m.sphere(k, (0, 5 * k, 0))).mirror((1, 2, 0)), None, None),
    "oblique": (lambda m, k: m.cylinder(k, 4 * k) - m.box(6 * k, 6 * k, 9 * k, origin=(-3 * k, -3 * k, 0)).rotate(pi / 6, (1, 0, 0)).translate(0, 0, 2 * k), 2 * pi, None)}


@pytest.mark.parametrize("kind", [186, 144, 143])
@pytest.mark.parametrize("name", SOLIDS)
def test_iges_solids(tmp_path, name, kind):
    make, V, A = SOLIDS[name]
    for k in (1.0, 1e-3, 1e3) if name in ("cone", "drilled ball", "oblique") else (1.0,):
        s = make(sc.Model(), k)
        s.export(str(tmp_path / "a.igs"), solids=kind)
        q = sc.Model().read_iges(str(tmp_path / "a.igs"))
        assert len(q.solids) == len(s.solids) and len(q.faces) == len(s.faces)
        V = V or 7 * pi / 3 + pi**2 / 2 + 4 * pi / 3
        assert q.volume == pytest.approx(V * k**3, rel=1e-7)
        assert A is None or area(q) == pytest.approx(A * k**2, rel=1e-7)


@pytest.mark.parametrize("kind", [144, 143])
def test_iges_sheets_keep_side_holes_and_tags(tmp_path, kind):
    m = sc.Model()
    s = (m.rect(4, 2) - m.disk(.5, (1, 1, 0))).tag("skin").tag("a very long name, with a comma")
    for q in (s, s.mirror((0, 0, 1))):                       # the normal of a sheet survives
        q.export(str(tmp_path / "a.iges"), sheets=kind)
        r = sc.Model().read_iges(str(tmp_path / "a.iges"))
        assert not r.solids and r.area == pytest.approx(8 - pi / 4, rel=1e-12)
        assert r.faces[0].normal == pytest.approx(q.faces[0].normal, abs=1e-12)
        assert r.faces[0].tags == ["skin", "a very long name  with a comma"]


@pytest.mark.parametrize("make", [
    lambda m: m.cylinder(1, 3) & m.box(4, 4, 2, origin=(-2, 0.3, .2)), lambda m: (m.torus(3, 1) - m.box(9, 9, 3, origin=(-4, .4, -.3))).mirror((1, 1, 1)),
    lambda m: (m.cone(2, 1, 3) - m.cylinder(.4, 5, axis=(0, 1, 0), origin=(0, 0, 1))).mirror((0, 1, 0)), lambda m: m.torus(3, 1) - m.box(9, 9, 3, origin=(-4, .4, -.3)), lambda m: m.cone(2, 1, 3) - m.cylinder(.4, 5, axis=(0, 1, 0), origin=(0, 0, 1)),
    lambda m: m.sphere(2) - m.box(3, 3, 3, origin=(.2, .3, .4)), lambda m: m.face(m.spline([(0, 0, 0), (2, -.5, 0), (3, 1, 0), (1, 2, 0)], closed=True)).extrude(1) - m.cylinder(.3, 2, origin=(1.5, .8, .2))])
def test_iges_outlines_in_the_parameters_lie_on_the_edges(tmp_path, make):
    """The surface at a point of the plane outline (142, second pointer) is a point of the outline in space (third pointer)."""
    s = make(sc.Model())
    s.export(str(tmp_path / "a.igs"), solids=144)
    f = Iges((tmp_path / "a.igs").read_text())

    def pieces(i, flat):
        return f.curve(i, flat)

    def surface(i, u, v):
        d, a = f.e(i)
        if d["t"] == 128:
            n, k, p, q = f.i(a, 0) + 1, f.i(a, 1) + 1, f.i(a, 2), f.i(a, 3)
            K, L = f.f(a[9:10 + n + p]), f.f(a[10 + n + p:11 + n + p + k + q])
            j = 11 + n + p + k + q
            w, X = f.f(a[j:j + n * k]).reshape(k, n), f.f(a[j + n * k:j + 4 * n * k]).reshape(k, n, 3)
            h = _deboor(p, K, _deboor(q, L, np.concatenate([X * w[..., None], w[..., None]], 2), v), u)
            return h[:3] / h[3]
        assert d["t"] == 120
        o, e = f.curve(f.i(a, 0))[0].ends()
        c = f.curve(f.i(a, 1))[0]
        z, x = (e - o) / np.linalg.norm(e - o), (c.point_at(u)[0] if c.c["type"] == "line" else curve_point(c.c, np.array([c.t0 + u]))[0]) - o
        return o + x * cos(v) + np.cross(z, x) * sin(v) + z * (z @ x) * (1 - cos(v))
    n = 0
    for i, d in f.D.items():
        if d["t"] != 142 or not f.i(f.e(i)[1], 2):
            continue
        a = f.e(i)[1]
        P, Q = pieces(f.i(a, 2), True), pieces(f.i(a, 3), False)
        assert len(P) == len(Q)
        for p, q in zip(P, Q):
            C = q.point_at(np.linspace(0, 1, 2001))
            for t, uv in zip((0, .3, .8, 1), p.point_at([0, .3, .8, 1])):
                x = surface(f.i(a, 1), *uv[:2])
                k = np.linalg.norm(C - x, axis=1).argmin()
                near = q.point_at(np.linspace(max(0, k - 1), min(2000, k + 1), 2001) / 2000)
                assert np.linalg.norm(near - x, axis=1).min() < 2e-6 and (t not in (0, 1) or np.linalg.norm(C[-int(t)] - x) < 1e-7)
                n += 1
    assert n >= 16


def test_iges_units_header_and_refusals(tmp_path):
    m, p = sc.Model(), str(tmp_path / "a.igs")
    m.box(1, 2, 3).export(p, units="in")
    assert sc.Model().read_iges(p, units="mm").volume == pytest.approx(6 * 25.4**3, rel=1e-12)
    lines = open(p).read().splitlines()
    assert all(len(l) == 80 for l in lines) and [l[72] for l in lines] == sorted((l[72] for l in lines), key="SGDPT".index)
    with pytest.raises(ValueError, match="solids and sheets"):
        m.line((0, 0, 0), (1, 0, 0)).export(p)
    with pytest.raises(ValueError, match="unknown unit"):
        m.box(1, 1, 1).export(p, units="mile")
    with pytest.raises(ValueError, match="186, 144 or 143"):
        m.box(1, 1, 1).export(p, solids=128)


def frame():
    m = sc.Model()
    bolt = m.cylinder(1, 5).tag("bolt").tag("color=#2060c0").tag("layer=fasteners")
    plate = m.box(10, 6, 1) - m.cylinder(1, 1, origin=(3, 3, 0)).tag("hole")
    pair = sc.Assembly("pair").add(bolt, "left").add(bolt, "right", at=(4, 0, 0), angle=pi / 2, axis=(1, 0, 0))
    return sc.Assembly("frame").add(plate, "plate").add(pair, at=(3, 3, 0), angle=pi / 2)


@pytest.mark.parametrize("ext", ["step", "igs"])
def test_assembly(tmp_path, ext):
    A = frame()
    p = A.export(str(tmp_path / f"a.{ext}"), **({"colors": {"hole": (1, .5, 0)}} if ext == "step" else {}))
    s = getattr(sc.Model(), "read_step" if ext == "step" else "read_iges")(p)
    assert len(s.solids) == 3 and s.volume == pytest.approx(60 - pi + 10 * pi, rel=1e-10)
    c = sorted(tuple(np.round(q.centroid, 9) + 0.0) for q in s.solids if all("bolt" in f.tags for f in q.faces))
    assert c == [(3, 3, 2.5), (5.5, 7, 0)]                  # (4, -2.5, 0) turned by 90 degrees about z, then moved
    if ext == "step":
        hole, side = s.faces_with("hole"), s.faces_with("bolt")
        assert hole and all("color=#ff8000" in f.tags and "plate" in f.tags for f in hole)
        assert side and all("color=#2060c0" in f.tags and "layer=fasteners" in f.tags and "pair" in f.tags for f in side)
        assert not any(t.startswith(("color=", "layer=")) for f in s.faces_with("xmin") for t in f.tags)
        assert {f.index for f in s.faces_with("right")} < {f.index for f in side}


def test_equal_names_stay_different_products(tmp_path):
    m = sc.Model()
    A = sc.Assembly().add(m.box(1, 1, 1).tag("color=#ff0000"), "part").add(sc.Model().box(1, 1, 1).tag("color=#00ff00"), "part", at=(5, 0, 0))
    s = sc.Model().read_step(A.export(str(tmp_path / "a.step")))
    assert [{t for f in q.faces for t in f.tags if t[:6] == "color="} for q in sorted(s.solids, key=lambda q: q.centroid[0])] == [{"color=#ff0000"}, {"color=#00ff00"}]


def test_step_names_colours_and_mesh_sets(tmp_path):
    m = sc.Model()
    s = m.box(1, 1, 1).tag("Tr\u00e4ger 'A'\\n").tag("color=#102030").tag("color=#405060")
    q = sc.Model().read_step(s.export(str(tmp_path / "a.step"), units="ft", colors={"zmax": "#ffffff"}))
    assert q.volume == pytest.approx(304.8**3, rel=1e-12)
    assert all("Tr\u00e4ger 'A'\\n" in f.tags for f in q.faces)
    assert [t for t in q.faces_with("zmax")[0].tags if t[:6] == "color="] == ["color=#ffffff"]
    assert [t for t in q.faces_with("xmin")[0].tags if t[:6] == "color="] == ["color=#405060"]
    q.mesh(400).export(str(tmp_path / "a.inp"))
    assert "color" not in (tmp_path / "a.inp").read_text()
    with pytest.raises(ValueError, match="unknown colour"):
        s.export(str(tmp_path / "a.step"), colors={"zmax": "reddish"})


def test_colours_of_other_programs(tmp_path):
    """Predefined and rendering colours, an overriding style on a face, and curve styles that say nothing about faces."""
    p = tmp_path / "a.step"
    sc.Model().box(1, 1, 1).export(str(p))
    t = p.read_text()
    solid, face = re.search(r"#(\d+)=MANIFOLD_SOLID_BREP", t)[1], re.search(r"#(\d+)=ADVANCED_FACE\('[^']*zmax", t)[1]
    edge = re.search(r"#(\d+)=EDGE_CURVE", t)[1]
    extra = f"""#9001=DRAUGHTING_PRE_DEFINED_COLOUR('yellow');#9002=FILL_AREA_STYLE_COLOUR('',#9001);#9003=FILL_AREA_STYLE('',(#9002));#9004=SURFACE_STYLE_FILL_AREA(#9003);
#9005=SURFACE_SIDE_STYLE('',(#9004));#9006=SURFACE_STYLE_USAGE(.BOTH.,#9005);#9007=PRESENTATION_STYLE_ASSIGNMENT((#9006));#9008=STYLED_ITEM('',(#9007),#{solid});
#9011=COLOUR_RGB('',0.,0.,1.);#9012=SURFACE_STYLE_RENDERING(.NORMAL_SHADING.,#9011);#9013=SURFACE_SIDE_STYLE('',(#9012));#9014=SURFACE_STYLE_USAGE(.BOTH.,#9013);
#9015=PRESENTATION_STYLE_ASSIGNMENT((#9014));#9016=OVER_RIDING_STYLED_ITEM('',(#9015),#{face},#9008);
#9021=CURVE_STYLE('',$,$,#9011);#9022=PRESENTATION_STYLE_ASSIGNMENT((#9021));#9023=STYLED_ITEM('',(#9022),#{edge});
ENDSEC;
END-ISO"""
    p.write_text(t.replace("ENDSEC;\nEND-ISO", extra))
    s = sc.Model().read_step(str(p))
    assert sorted(next(q for q in f.tags if q[:6] == "color=") for f in s.faces) == ["color=#0000ff"] + ["color=#ffff00"] * 5


def test_assembly_refuses_wrong_input(tmp_path):
    m = sc.Model()
    A = sc.Assembly("a")
    with pytest.raises(ValueError, match="empty"):
        A.export(str(tmp_path / "a.step"))
    B = sc.Assembly("b").add(A)
    with pytest.raises(ValueError, match="contain itself"):
        A.add(B)
    with pytest.raises(ValueError, match="mirror or scale"):
        A.add(m.box(1, 1, 1), placement=np.diag([1, 1, -1, 1]))
    with pytest.raises(ValueError, match="no direction"):
        A.add(m.box(1, 1, 1), axis=(0, 0, 0))
    with pytest.raises(ValueError, match="single shape"):
        sc.Assembly().add(m.box(1, 1, 1)).export(str(tmp_path / "a.stl"))
    m = sc.Model(L=2.0)
    assert sc.Assembly().add(m.box(1, 1, 1), at=(m["L"], 0, 0)).bbox[0] == pytest.approx([2, 0, 0], abs=1e-6)


# ---------------------------------------------------------------- shaded models
def glb(path):
    """[(points, normals, triangles, colour, extras, matrix)] of every use of every triangle primitive."""
    b = path.read_bytes()
    if b[:4] == b"glTF":
        _, version, size, n = struct.unpack("<4sIII", b[:16])
        assert version == 2 and size == len(b) and b[16:20] == b"JSON"
        G, data = json.loads(b[20:20 + n]), b[28 + n:]
        assert struct.unpack("<I", b[20 + n:24 + n])[0] == len(data)
    else:
        G = json.loads(b)
        data = base64.b64decode(G["buffers"][0]["uri"].split(",")[1])
    assert G["buffers"][0]["byteLength"] == len(data)

    def get(i):
        a = G["accessors"][i]
        v = G["bufferViews"][a["bufferView"]]
        assert v["byteOffset"] % 4 == 0
        q = np.frombuffer(data[v["byteOffset"]:v["byteOffset"] + v["byteLength"]], {5126: "<f4", 5125: "<u4"}[a["componentType"]]).reshape(a["count"], -1)
        if "min" in a:
            assert np.array_equal(q.min(0), np.float32(a["min"])) and np.array_equal(q.max(0), np.float32(a["max"]))
        return q.astype(float if q.dtype.kind == "f" else int)
    out = []

    def walk(i, M):
        n = G["nodes"][i]
        M = M @ np.array(n.get("matrix", np.eye(4).ravel())).reshape(4, 4).T
        for p in G["meshes"][n["mesh"]]["primitives"] if "mesh" in n else []:
            if p.get("mode", 4) == 4:
                out.append((get(p["attributes"]["POSITION"]), get(p["attributes"]["NORMAL"]), get(p["indices"]).reshape(-1, 3), G["materials"][p["material"]]["pbrMetallicRoughness"]["baseColorFactor"], p["extras"], M))
        for c in n.get("children", []):
            walk(c, M)
    for i in G["scenes"][0]["nodes"]:
        walk(i, np.eye(4))
    return out


def volume(X, T):
    return np.einsum("ij,ij->", X[T[:, 0]], np.cross(X[T[:, 1]], X[T[:, 2]])) / 6


@pytest.mark.parametrize("ext", ["glb", "gltf"])
@pytest.mark.parametrize("k", [1.0, 1e-3, 1e3])
def test_gltf_sphere(tmp_path, ext, k):
    d = 2e-3 * k
    sc.Model().sphere(k).export(str(tmp_path / f"a.{ext}"), deflection=d, units="m", up="z")
    (X, N, T, _, _, M), = glb(tmp_path / f"a.{ext}")
    assert np.array_equal(M, np.eye(4))
    assert np.abs(np.linalg.norm(X, axis=1) - k).max() < 1e-6 * k and np.abs(N - X / k).max() < 1e-6        # exact points and normals
    P = X[T]
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    assert k - np.abs((n * P[:, 0]).sum(1)).min() < 1.3 * d      # distance of the planes; the middle of a side is measured exactly
    assert volume(X, T) == pytest.approx(4 / 3 * pi * k**3, rel=8e-3) and (n * P.mean(1)).sum(1).min() > 0


def test_gltf_assembly_colours_tags_and_axes(tmp_path):
    frame().export(str(tmp_path / "a.glb"), colors={"hole": "#808080"}, color="#ffffff", edges=True)
    Q = glb(tmp_path / "a.glb")
    assert len(Q) == 4                                      # plate in two colours, one bolt used twice
    V = sum(volume((X @ M[:3, :3].T + M[:3, 3]) * 1e3, T) for X, _, T, _, _, M in Q)
    assert V == pytest.approx(60 + 9 * pi, rel=1e-2)
    c = {tuple(np.round(q[3], 6)) for q in Q}
    g = ((0x80 / 255 + .055) / 1.055)**2.4
    assert (1, 1, 1, 1) in c and tuple(np.round([g, g, g, 1], 6)) in c
    assert any("hole" in t for q in Q for _, _, _, t in q[4]["faces"])
    assert all(sum(n for _, _, n, _ in q[4]["faces"]) == len(q[2]) for q in Q)
    X = np.concatenate([q[0] @ q[5][:3, :3].T + q[5][:3, 3] for q in Q])
    assert X[:, 1].max() == pytest.approx(5e-3, rel=1e-6)   # z of the model points along y, in metres


def test_tip_of_a_cone_has_normals():
    s = sc.Model().cone(1, 0, 2)
    F = tessellate(s, angle=.2)
    for f, t, v, N in F.faces:
        assert np.abs(np.linalg.norm(N, axis=1) - 1).max() < 1e-12
        X = F.nodes[v]
        if np.abs(N[:, 2] + 1).max() > 1e-9:                # the mantle: slope 1/2 everywhere, at the tip too but for the mean of two directions
            on = X[:, 2] < 2 - 1e-9
            assert N[on][:, 2] == pytest.approx(np.full(on.sum(), 1 / 5**.5), abs=1e-9) and (~on).any() and (N[~on][:, 2] > .4).all()


def test_deflection_is_kept_and_checked():
    s = sc.Model().torus(3, 1)
    for d in (.1, .01, .003):
        F = tessellate(s, d, angle=1.0)
        assert F.deviation <= d
        P = np.concatenate([F.nodes[v][t] for _, t, v, _ in F.faces]).mean(1)
        r = np.hypot(np.hypot(P[:, 0], P[:, 1]) - 3, P[:, 2])
        assert 1 - r.min() <= d * (1 + 1e-9) and r.max() <= 1 + d
    with pytest.raises(ValueError, match="positive"):
        tessellate(s, 0)
    with pytest.raises(ValueError, match="neither solids nor sheets"):
        tessellate(sc.Model().circle(1))


def test_obj_and_vrml(tmp_path):
    A = frame()
    A.export(str(tmp_path / "a.obj"), colors={"hole": "#ff0000"})
    V, VN, T, use = [], [], [], set()
    for l in (tmp_path / "a.obj").read_text().splitlines():
        w = l.split()
        if w[0] in ("v", "vn"):
            (V if w[0] == "v" else VN).append([float(x) for x in w[1:]])
        elif w[0] == "f":
            T.append([[int(x) - 1 for x in q.split("//")] for q in w[1:]])
        elif w[0] == "usemtl":
            use.add(w[1])
    V, VN, T = np.array(V), np.array(VN), np.array(T)
    assert volume(V, T[..., 0]) == pytest.approx(60 + 9 * pi, rel=1e-2) and T[..., 1].max() < len(VN)
    P = V[T[..., 0]]
    n = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    assert (np.einsum("ij,ikj->ik", n, VN[T[..., 1]]) > 0).all()
    assert use == set(re.findall(r"newmtl (\S+)", (tmp_path / "a.mtl").read_text())) and "Kd 1 0 0" in (tmp_path / "a.mtl").read_text()
    use = {tuple(sorted(e)) for t in T[..., 0] for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))}
    assert 2 * len(use) == 3 * len(T)                       # closed: every side belongs to two triangles
    A.export(str(tmp_path / "a.wrl"), edges=True)
    t = (tmp_path / "a.wrl").read_text()
    assert t.startswith("#VRML V2.0 utf8") and t.count("{") == t.count("}") and t.count("[") == t.count("]")
    assert len(re.findall("DEF ", t)) == 4 and len(re.findall("USE ", t)) == 1 and "IndexedLineSet" in t


def test_unknown_formats_are_refused(tmp_path):
    with pytest.raises(ValueError, match="unknown geometry format"):
        sc.Model().box(1, 1, 1).export(str(tmp_path / "a.3ds"))


# ---------------------------------------------------------------- viewer
def data(v):
    return json.loads(re.search(r'id="data">(.*?)</script>', v.html, re.S)[1])


def test_view_of_a_shape():
    m = sc.Model(r=2.0)
    s = (m.box(10, 8, 3) - m.cylinder(m["r"], 3, origin=(5, 4, 0)).tag("</script><b>")).tag("color=#010203")
    v = s.show()
    D = data(v)
    assert D["faces"] == len(s.faces) and len(D["labels"]) == len(s.faces) + len(s.edges)
    assert any("</script><b>" in l for l in D["labels"]) and v.html.count("</script>") == 2
    assert not re.search(r"(src|href)\s*=|https?:|import\s|fetch\(", v.html)       # nothing is loaded
    X = np.frombuffer(base64.b64decode(D["layers"][0]["x"]), "<f4").reshape(-1, 3)
    assert 0.9 < np.linalg.norm(X, axis=1).max() <= 1 + 1e-6 and D["layers"][0]["color"][0] == [1, 2, 3]
    assert "srcdoc" in v._repr_html_() and "sandbox" in v._repr_html_()
    assert [l["name"] for l in data(m.circle(1).show())["layers"]] == ["edges"]
    with pytest.raises(ValueError, match="view must be"):
        s.show(view="top")


@pytest.mark.parametrize("element, order", [("tri", 1), ("tri", 2), ("quad", 1), ("quad", 2)])
def test_view_of_a_mesh(element, order):
    m = sc.Model(r=1.0)
    s = m.rect(4, 4) - m.disk(m["r"], (2, 2, 0))
    M = s.mesh(1.0, element=element, order=order)
    D = data(M.show(param="r"))
    l = {q["name"]: q for q in D["layers"]}
    X, T = np.frombuffer(base64.b64decode(l["faces"]["x"]), "<f4").reshape(-1, 3).astype(float), np.frombuffer(base64.b64decode(l["faces"]["t"]), "<u4").reshape(-1, 3)
    A = np.linalg.norm(np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), axis=1).sum() / 2 * 8        # radius of the scene: 2 sqrt 2
    c = M.nodes[M.nodes_of(s.edges[0])]
    assert A == pytest.approx(16 - pi, rel=.15) and len(c)
    val, num = np.frombuffer(base64.b64decode(D["nodes"]["value"]), "<f4"), np.frombuffer(base64.b64decode(D["nodes"]["number"]), "<u4")
    assert val == pytest.approx(np.linalg.norm(M.sensitivity("r"), axis=1)[num], abs=1e-6) and D["field"]["range"] == pytest.approx([0, 1], abs=1e-9)
    assert D["field"]["name"] == "|dX/dr|" and "vectors" in l
    D = data(M.show(field=M.nodes[:, 0] - 1, name="x"))
    assert D["field"]["range"] == pytest.approx([-3, 3]) and "vectors" not in [q["name"] for q in D["layers"]]


def test_view_of_a_mesh_refuses_wrong_arrays():
    m = sc.Model(L=1.0)
    M = m.box(m["L"], 1, 1).mesh(1.0)
    n = len(M.nodes)
    for k in (dict(field=np.zeros(n + 1)), dict(vectors=np.zeros((n, 2))), dict(X=np.zeros(3))):
        with pytest.raises(ValueError, match="must have shape"):
            M.show(**k)
    with pytest.raises(ValueError, match="not finite"):
        M.show(field=np.full(n, np.nan))
    with pytest.raises(KeyError, match="unknown parameter"):
        M.show(param="q")
    assert data(M.show(field=np.zeros(n), vectors=np.zeros((n, 3))))["field"]["range"] == [0, 0]
    data(m.line((0, 0, 0), (1, 0, 0)).mesh(.3, order=2).show(field=np.arange(9.)[:len(m.line((0, 0, 0), (1, 0, 0)).mesh(.3, order=2).nodes)]))
