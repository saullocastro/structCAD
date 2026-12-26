"""Triangle meshes to shapes: readers with damaged files, recognition against the exact originals, noise, spline surfaces, use of the result."""
import base64
import json
import struct
import warnings
from math import pi

import numpy as np
import pytest

import structcad as sc
from structcad import mesh_in

warnings.filterwarnings("ignore", message=".*(turned round|not certain|lie on no plane|spline surfaces lie).*")


def plate(m, k=1.0):
    """Plate with a counterbored hole, a hole and a rounded border."""
    s = m.box(80 * k, 60 * k, 10 * k).fillet(6 * k, lambda e: e.type == "line" and abs(e.tangent[2]) > .9 * np.linalg.norm(e.tangent)).fillet(2 * k, lambda e: e.midpoint[2] > 9.9 * k)
    return s.hole(4 * k, (20 * k, 20 * k, 10 * k)).hole(3 * k, (60 * k, 40 * k, 10 * k), counterbore=(6 * k, 3 * k))


def panel(m):
    b = m.box(100, 60, 3)
    for y in (15, 30, 45):
        b = b + m.box(100, 2, 20, origin=(0, y - 1, 0))
    return b.fillet(3, lambda e: abs(e.midpoint[2] - 3) < 1e-6 and e.length > 50 and 1 < e.midpoint[1] < 59).unify()


def bracket(m):
    return (m.box(50, 40, 6) + m.box(6, 40, 40)).fillet(8, lambda e: abs(e.midpoint[0] - 6) < 1e-6 and abs(e.midpoint[2] - 6) < 1e-6).unify()


def boss(m):
    return (m.box(80, 40, 10) + m.cylinder(12, 25, origin=(40, 20, 0))).fillet(3, lambda e: e.type != "line" and abs(e.midpoint[2] - 10) < 1e-6).unify()


def rounded(m):
    return m.box(40, 30, 20).fillet(2)


def cone(m):
    """Plate with a conical boss and a fillet around it."""
    return (m.box(80, 50, 8) + m.cone(16, 10, 22, origin=(40, 25, 8))).fillet(3, lambda e: e.type != "line" and abs(e.midpoint[2] - 8) < 1e-6).unify()


def rib(m):
    """Thin rib with a rounded foot; the plane on its top is only 1 wide between two roundings."""
    b = (m.box(90, 50, 5) + m.box(90, 4, 30, origin=(0, 23, 0))).unify().fillet(4, lambda e: abs(e.midpoint[2] - 5) < 1e-6 and e.length > 80 and 20 < e.midpoint[1] < 30)
    return b.fillet(1.5, lambda e: abs(e.midpoint[2] - 30) < 1e-6 and e.length > 80).unify()


def flange(m):
    b = (m.cylinder(40, 8) + m.cylinder(18, 30)).unify().fillet(4, lambda e: e.type != "line" and abs(e.midpoint[2] - 8) < 1e-6 and np.hypot(*e.midpoint[:2]) < 30) - m.cylinder(13, 30)
    for a in np.arange(6) * pi / 3:
        b = b - m.cylinder(3.5, 8, origin=(30 * np.cos(a), 30 * np.sin(a), 0))
    return b.unify()


def inclined(m):
    """Cylinder on an inclined plane: the blend between them lies on none of the known surfaces."""
    b = m.polygon([(0, 0, 0), (80, 0, 0), (80, 0, 10), (0, 0, 34)]).extrude((0, 50, 0)) + m.cylinder(9, 50, origin=(40, 25, 0))
    return b.unify().fillet(3, lambda e: e.type != "line" and 12 < e.midpoint[2] < 40).unify()


# faces that are recognised (the blend of the last one stays triangles), and radii
FACES = {plate: dict(plane=7, cylinder=11, torus=4), panel: dict(plane=18, cylinder=6), boss: dict(plane=7, cylinder=1, torus=1), rounded: dict(plane=6, cylinder=12, sphere=8), cone: dict(plane=7, cone=1, torus=1),
         rib: dict(plane=10, cylinder=4), flange: dict(plane=3, cylinder=9, torus=1), inclined: dict(plane=7, cylinder=1)}
RADII = {plate: (2, 3, 4, 6), panel: (3,), boss: (3, 12, 15), rounded: (2,), cone: (3,), rib: (1.5, 4), flange: (3.5, 4, 13, 18, 22, 40), inclined: (3, 9)}


def noisy(X, sd, seed, uniform=False):
    g = np.random.default_rng(seed)
    return X + sd * (g.uniform(-3**.5, 3**.5, X.shape) if uniform else g.normal(size=X.shape))


def verdict(make, s, q, sd):
    """Whether a recognised shape q has the faces of the part s, and if not, whether a message or a doubt about the kind of face in question says so."""
    r, n = q.info["recognition"], q.info["recognition"].counts()
    free = n.pop("free", 0)
    if n == FACES[make] and (free > 0 and len(q.faces) >= sum(n.values()) + free if make is inclined else not free and len(q.faces) == len(s.faces)) and abs(q.volume / s.volume - 1) < 20 * sd / size(s):
        return "right"
    if any("do not form a sound shape" in t for t in q.info["messages"]):
        return "kept"                                       # the triangles
    said = any(w in t for t in q.info["messages"] for w in ("lie on no plane", "may hide", "may have divided"))
    return "said" if said or any(f.kind != "plane" and f.doubts and n.get(f.kind, 0) > FACES[make].get(f.kind, 0) for f in r.faces) else "silent"


def wing(m):
    def section(c, x, y):
        t = np.linspace(0, pi, 14)
        u = (1 - np.cos(t)) / 2
        h = .6 * c * (.2969 * np.sqrt(u) - .126 * u - .3516 * u**2 + .2843 * u**3 - .1036 * u**4)
        top, low = [(x + c * a, y, b) for a, b in zip(u[::-1], h[::-1])], [(x + c * a, y, -b) for a, b in zip(u, h)]
        top[0], low[-1], top[-1], low[0] = (x + c, y, .002 * c), (x + c, y, -.002 * c), (x, y, 0), (x, y, 0)
        d = (0, 0, -.5 * c)
        return m.wire(m.spline(top, tangents=(None, d)), m.spline(low, tangents=(d, None)), m.line(low[-1], top[0]))
    return m.loft([section(100, 0, 0), section(60, 30, 200)])


def size(s):
    return float(np.linalg.norm(s.bbox[1] - s.bbox[0]))


def triangles(s, d):
    """Triangles with 32 bit coordinates, as in a file, at the deflection d (part of the size)."""
    F = s.tessellate(d * size(s))
    return F.nodes.astype("f4").astype(float), F.triangles


def skin(s, h):
    """Triangles of the size h on the surface of a solid."""
    M = sc.Shape(s.model, sc._core.Body.of([f.index for f in s.faces], [], [])).mesh(h, element="tri")
    return M.nodes, np.concatenate(list(M.surface_cells.values()))


def quiet(f, *a, **k):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return f(*a, **k)


# ---------------------------------------------------------------- files
@pytest.mark.parametrize("name", ["a.stl", "ascii.stl", "a.obj", "a.glb", "a.gltf"])
def test_own_files_come_back(tmp_path, name):
    """STL, OBJ and glTF of the own exporters give the exact part back; glTF is in metres with y up and carries colours."""
    s = plate(sc.Model())
    s.faces[0].tag("color=#ff0000")
    k = dict(binary=False) if name == "ascii.stl" else {} if name.endswith("stl") else dict(deflection=.02)
    s.export(str(tmp_path / name), **k)
    m = sc.Model()
    q = quiet(getattr(m, {"stl": "read_stl", "obj": "read_obj", "glb": "read_gltf", "gltf": "read_gltf"}[name[-3:] if name[-4:] != "gltf" else "gltf"]), tmp_path / name)
    assert len(q.solids) == 1 and q.volume == pytest.approx(s.volume, rel=2e-6) and q.check() == []
    assert q.info["recognition"].counts() == dict(plane=7, cylinder=11, torus=4)
    if not name.endswith("stl"):
        assert any("color=#ff0000" in f.tags for f in q.faces)


def stl(*tri, n=None):
    return b"x".ljust(80) + struct.pack("<I", len(tri) if n is None else n) + b"".join(struct.pack("<12fH", 0, 0, 0, *sum(t, ()), 0) for t in tri)


@pytest.mark.parametrize("data,text", [
    (b"", "empty"), (b"hello", "neither"), (stl(((0, 0, 0), (1, 0, 0), (0, 1, 0)), n=4000000000), "neither"), (stl(((0, 0, 0), (1, 0, 0), (0, 1, 0)))[:-20], "neither"), (stl(), "no triangles"),
    (stl(((0, 0, 0), (1, 0, 0), (0, float("nan"), 0))), "not finite"), (b"solid a\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nendloop\nendfacet\nendsolid", "vert|corner|triangle"),
    (b"solid a\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 zz\n", "zz|number"), (b"solid a\nendsolid a\n", "no triangles"), (stl(*[((1, 1, 1),) * 3]), "same|area")])
def test_damaged_stl(tmp_path, data, text):
    (tmp_path / "a.stl").write_bytes(data)
    with pytest.raises(ValueError, match=text):
        sc.Model().read_stl(tmp_path / "a.stl")


@pytest.mark.parametrize("data,text", [
    ("", "empty"), ("v 0 0 0\nv 1 0 0\nv 0 1 0\n", "no faces"), ("v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 9\n", "9|exist"), ("v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 -7\n", "-7|exist"),
    ("v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 0\n", "0"), ("v 0 0\nv 1 0 0\nf 1 2 2\n", "line 1|number"), ("v 0 0 0\nv 1 0 0\nv 0 1 inf\nf 1 2 3\n", "finite|number"), ("v 0 0 0\nv 1 0 0\nf 1 2\n", "line 3|corner|point")])
def test_damaged_obj(tmp_path, data, text):
    (tmp_path / "a.obj").write_text(data)
    with pytest.raises(ValueError, match=text):
        sc.Model().read_obj(tmp_path / "a.obj")


def test_obj_material_file_stays_in_its_folder(tmp_path):
    """Material libraries elsewhere are not opened."""
    (tmp_path / "secret.mtl").write_text("newmtl a\nKd 1 0 0\n")
    (tmp_path / "d").mkdir()
    s = sc.Model().box(1, 1, 1)
    s.export(str(tmp_path / "d" / "a.obj"))
    t = "\n".join(x for x in (tmp_path / "d" / "a.obj").read_text().split("\n") if not x.startswith("mtllib"))
    (tmp_path / "d" / "a.obj").write_text("mtllib ../secret.mtl\n" + t)
    with pytest.raises(ValueError, match="outside the folder"):
        sc.Model().read_obj(tmp_path / "d" / "a.obj")


def gltf(**change):
    X, I = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], "<f4"), np.array([0, 2, 1, 0, 1, 3, 1, 2, 3, 0, 3, 2], "<u2")
    b = X.tobytes() + I.tobytes()
    d = dict(asset=dict(version="2.0"), scene=0, scenes=[dict(nodes=[0])], nodes=[dict(mesh=0)], meshes=[dict(primitives=[dict(attributes=dict(POSITION=0), indices=1)])],
             buffers=[dict(byteLength=len(b), uri="data:application/octet-stream;base64," + base64.b64encode(b).decode())], bufferViews=[dict(buffer=0, byteLength=48), dict(buffer=0, byteOffset=48, byteLength=24)],
             accessors=[dict(bufferView=0, componentType=5126, count=4, type="VEC3"), dict(bufferView=1, componentType=5123, count=12, type="SCALAR")])
    for path, v in change.items():
        q, *keys = d, *[int(k) if k.isdigit() else k for k in path.split("__")]
        for k in keys[:-1]:
            q = q[k]
        q[keys[-1]] = v
    return d


def test_gltf_nodes(tmp_path):
    """Placements multiply along the tree: a scale of 2 and a mirror give eight times the volume, still outside out, in millimetres."""
    d = gltf(nodes=[dict(children=[1], scale=[2, 2, 2]), dict(mesh=0, matrix=[-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 5, 0, 0, 1])])
    (tmp_path / "a.gltf").write_text(json.dumps(d))
    s = quiet(sc.Model().read_gltf, tmp_path / "a.gltf", units="m")
    assert s.volume == pytest.approx(8 / 6) and s.check() == []
    assert quiet(sc.Model().read_gltf, tmp_path / "a.gltf").volume == pytest.approx(8e9 / 6)


@pytest.mark.parametrize("change,text", [
    (dict(buffers__0__uri="../x.bin"), "outside|next to"), (dict(buffers__0__uri="/etc/hostname"), "outside|next to"), (dict(buffers__0__uri="http://a.b/x.bin"), "next to"), (dict(buffers__0__uri="%2e%2e/x.bin"), "outside|next to|exist"),
    (dict(buffers__0__uri="x.bin"), "does not exist"), (dict(buffers__0__byteLength=10**12), "announced"), (dict(accessors__0__count=10**12), "limit|short|entries"), (dict(accessors__0__count=-3), "count"),
    (dict(accessors__1__count=11), "multiple of 3"), (dict(accessors__0__count=3), "point 3"), (dict(accessors__0__bufferView=7), r"bufferViews\[7\]"), (dict(bufferViews__1__byteOffset=60), "short|outside"),
    (dict(nodes=[dict(mesh=0, children=[0])]), "twice|tree"), (dict(nodes=[dict(mesh=4)]), r"meshes\[4\]"), (dict(nodes=[dict(mesh=0, scale=[1, "a", 1])]), "scale"), (dict(asset=dict(version="1.0")), "version"),
    (dict(extensionsRequired=["KHR_draco_mesh_compression"]), "draco"), (dict(meshes=3), "not a list"), (dict(accessors__0__type="VEC2"), "VEC2"), (dict(nodes=[dict(mesh=0, rotation=[0, 0, 0, 0])]), "rotation")])
def test_damaged_gltf(tmp_path, change, text):
    (tmp_path / "a.gltf").write_text(json.dumps(gltf(**change)))
    with pytest.raises(ValueError, match=text):
        sc.Model().read_gltf(tmp_path / "a.gltf")


def test_damaged_glb(tmp_path):
    sc.Model().box(1, 1, 1).export(str(tmp_path / "a.glb"))
    b = (tmp_path / "a.glb").read_bytes()
    for c in (b[:200], b[:11], b[:8] + struct.pack("<I", 9) + b[12:], b[:12] + struct.pack("<I", 2**31) + b[16:], b[:20] + b"}" + b[21:]):
        (tmp_path / "b.glb").write_bytes(c)
        with pytest.raises(ValueError):
            sc.Model().read_gltf(tmp_path / "b.glb")


def test_random_damage(tmp_path):
    """Files with changed bytes give a shape or a ValueError, nothing else."""
    s, rng = sc.Model().box(1, 2, 3), np.random.default_rng(5)
    for name in ("a.stl", "a.glb", "a.obj", "a.gltf"):
        s.export(str(tmp_path / name))
        b = np.frombuffer((tmp_path / name).read_bytes(), np.uint8)
        for _ in range(40):
            c = b.copy()
            c[rng.integers(len(c), size=3)] = rng.integers(256, size=3)
            (tmp_path / ("b" + name[1:])).write_bytes(c.tobytes())
            try:
                quiet(getattr(sc.Model(), dict(stl="read_stl", obj="read_obj").get(name[2:], "read_gltf")), tmp_path / ("b" + name[1:]))
            except ValueError:
                pass


# ---------------------------------------------------------------- arrays
BOX = np.array([[0, 1, 3], [0, 3, 2], [4, 7, 5], [4, 6, 7], [0, 5, 1], [0, 4, 5], [2, 3, 7], [2, 7, 6], [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]])[:, ::-1]
CUBE = np.array([[i, j, k] for k in (0, 1) for j in (0, 1) for i in (0, 1)], float)


def test_report():
    """Holes, crowded edges and turned triangles are counted and named; twisted input comes out with its outside outside."""
    m = sc.Model()
    s = quiet(m.from_triangles, CUBE, BOX)
    assert s.volume == pytest.approx(1) and len(s.faces) == 6
    T = BOX.copy()
    T[[2, 7]] = T[[2, 7]][:, ::-1]
    with pytest.warns(UserWarning, match="2 triangles were turned round"):
        s = m.from_triangles(CUBE, T)
    assert s.volume == pytest.approx(1)
    assert quiet(m.from_triangles, CUBE, BOX[:, ::-1]).volume == pytest.approx(1)
    with pytest.warns(UserWarning, match="hole|open|free"):
        s = m.from_triangles(CUBE, BOX[1:])
    assert not s.solids and s.info["messages"]
    q = mesh_in.Triangles(np.r_[CUBE, CUBE + [1, 1, 0]], np.r_[BOX, BOX + 8])       # two cubes with one common edge
    assert len(q.report["crowded"]) == 1 and any("more than two" in t for t in q.messages)
    assert quiet(m.from_triangles, np.r_[CUBE, CUBE + [1, 1, 0]], np.r_[BOX, BOX + 8]).info["messages"]


def test_points_are_joined():
    """A soup of triangles is joined with a stated tolerance; larger gaps stay open."""
    rng = np.random.default_rng(1)
    X, T = CUBE[BOX].reshape(-1, 3), np.arange(36).reshape(-1, 3)
    X = X + rng.uniform(-1e-6, 1e-6, X.shape)
    assert not quiet(sc.Model().from_triangles, X, T, tol=1e-5).solids
    s = quiet(sc.Model().from_triangles, X, T, join=1e-5, tol=1e-5)
    assert s.volume == pytest.approx(1, abs=1e-5)


@pytest.mark.parametrize("X,T,text", [
    (CUBE, BOX + 1, "does not exist"), (CUBE, BOX - 1, "does not exist"), (CUBE, BOX + .5, "integers"), (CUBE * np.nan, BOX, "finite"), (CUBE[:, :2], BOX, "shape"), (CUBE, np.zeros((0, 3), int), "no triangles"), (CUBE * 0, BOX, "same")])
def test_wrong_arrays(X, T, text):
    with pytest.raises(ValueError, match=text):
        sc.Model().from_triangles(X, T)


def test_cavity():
    X, T = np.r_[CUBE * 4, CUBE + 1], np.r_[BOX, BOX[:, ::-1] + 8]
    s = quiet(sc.Model().from_triangles, X, T)
    assert len(s.solids) == 1 and s.volume == pytest.approx(63)
    assert quiet(sc.Model().from_triangles, X, np.r_[BOX, BOX + 8]).volume == pytest.approx(63)     # the direction inside does not matter


def test_topology_optimisation():
    """Surface of a set of cubes, as a density threshold gives it: exact volume, plane regions."""
    m = sc.Model()
    keep = np.zeros((8, 6, 5), bool)
    keep[1:7, 1:5, 1:4] = True
    keep[3:5, 2:4, :] = False
    X, T = [], []
    for c in np.argwhere(keep):
        for a in range(3):
            for s in (0, 1):
                d = c.copy()
                d[a] += 2 * s - 1
                if keep[tuple(d)]:
                    continue
                side = [t for t in BOX if (CUBE[t][:, a] == s).all()]
                T += [np.array(t) + len(X) for t in [[0, 1, 2], [3, 4, 5]]]
                X += [x + c for t in side for x in CUBE[t]]
    s = quiet(m.from_triangles, np.array(X) * .1, np.array(T))
    assert s.volume == pytest.approx(keep.sum() * 1e-3) and len(s.faces) == 10 and s.check() == []


def test_tags():
    s = quiet(sc.Model().from_triangles, CUBE, BOX, tags=["low" if (CUBE[t][:, 2] == 0).all() else "" for t in BOX])
    assert [round(f.centroid[2], 9) for f in s.faces if "low" in f.tags] == [0]


# ---------------------------------------------------------------- recognition
@pytest.mark.parametrize("d", [1 / 200, 1 / 1000, 1 / 10000])
@pytest.mark.parametrize("make,kinds,radii", [
    (plate, dict(plane=7, cylinder=11, torus=4), {2, 3, 4, 6}), (panel, dict(plane=18, cylinder=6), {3}), (bracket, dict(plane=8, cylinder=1), {8}), (boss, dict(plane=7, cylinder=1, torus=1), {12, 15}),
    (rounded, dict(plane=6, cylinder=12, sphere=8), {2}), (lambda m: m.cone(8, 3, 10), dict(plane=2, cone=1), None), (lambda m: m.sphere(3), dict(sphere=1), {3}), (lambda m: m.torus(8, 2), dict(torus=1), {8})])
def test_exact_parts(make, kinds, radii, d):
    """From triangles with 32 bit coordinates the parts come back with the right faces, radii, volume and area, at coarse and fine deflections."""
    s = make(sc.Model())
    q = quiet(sc.Model().from_triangles, *triangles(s, d))
    r = q.info["recognition"]
    assert r.counts() == kinds
    assert q.volume == pytest.approx(s.volume, rel=2e-7) and q.area == pytest.approx(s.area, rel=2e-7) and q.check() == [] and len(q.solids) == 1
    for f in r.faces:
        if radii and f.radius is not None:
            best = min(radii, key=lambda x: abs(x - f.radius))
            assert abs(f.radius - best) < 2e-6 * size(s)


@pytest.mark.parametrize("k", [1e-3, 1e3])
def test_scale(k):
    s = plate(sc.Model(), k)
    q = quiet(sc.Model().from_triangles, *triangles(s, 1 / 1000))
    assert q.info["recognition"].counts() == dict(plane=7, cylinder=11, torus=4) and q.volume == pytest.approx(s.volume, rel=2e-7)


# Seeds 10 and 14 of boss at 3e-5, 18 and 24 at 1e-4, 5 and 12 at 2e-4 and 23 and 44 of plate failed before 2027, each for another reason: rings cut twice, a divided torus, strips on two surfaces, corners.
@pytest.mark.parametrize("make,noise,seeds", [(boss, 3e-5, (7, 10, 14)), (boss, 1e-4, (7, 18, 24)), (boss, 2e-4, (5, 7, 12)), (plate, 2e-5, (7,)), (plate, 5e-5, (23, 44)), (panel, 3e-5, (7,)), (panel, 1e-4, (7,)),
                                              (rounded, 3e-5, (7,)), (rounded, 1e-4, (7,)), (cone, 1e-4, (0, 1)), (rib, 5e-5, (18, 20)), (flange, 1e-4, (0,)), (inclined, 3e-5, (0,))])
def test_noise(make, noise, seeds):
    """With normal noise (part of the size) and tol = 4.5 sigma: the right faces, and radii within a few of the stated standard deviations."""
    s = make(sc.Model())
    a = size(s)
    N, T = skin(s, a / 40)
    for k in seeds:
        q = quiet(sc.Model().from_triangles, noisy(N, noise * a, k), T, tol=4.5 * noise * a)
        assert verdict(make, s, q, noise * a) == "right", (k, q.info)
        e = [min(abs(f.radius - x) for x in RADII[make]) / f.radius_error for f in q.info["recognition"].faces if f.kind in ("cylinder", "sphere")] or [0]
        n = 2 / 9 / len(e)                                            # largest sum of squares in 9999 of 10000 samples (Wilson, Hilferty): one radius alone is off by more than 2.5 in one of 80
        assert max(e) < 6 and np.mean(np.square(e)) < max(2.5**2, (1 - n + 3.72 * n**.5)**3)


@pytest.mark.parametrize("make,h,noise,uniform", [(boss, 25, 1e-4, False), (boss, 40, 1e-4, True), (cone, 60, 1e-4, True), (rounded, 25, 1e-4, True)])
def test_noise_of_other_meshes(make, h, noise, uniform):
    """Coarser and finer triangles, and uniform noise with tol = 3.2 sigma."""
    s = make(sc.Model())
    a = size(s)
    N, T = skin(s, a / h)
    for k in (0, 1):
        q = quiet(sc.Model().from_triangles, noisy(N, noise * a, k, uniform), T, tol=(3.2 if uniform else 4.5) * noise * a)
        assert verdict(make, s, q, noise * a) == "right", (k, q.info)


def test_lost_face_is_said():
    """At this noise the plane on top of the rib, 1 wide, lies within the tolerance of its neighbours: whatever comes out, it is not a wrong shape in silence."""
    s = rib(sc.Model())
    a = size(s)
    N, T = skin(s, a / 40)
    for k in (1, 3):
        assert verdict(rib, s, quiet(sc.Model().from_triangles, noisy(N, 2e-4 * a, k), T, tol=9e-4 * a), 2e-4 * a) != "silent"


def test_too_much_noise_is_said():
    """If the surfaces do not fit together the shape keeps the triangles, and a message says why."""
    s = plate(sc.Model())
    N, T = skin(s, size(s) / 40)
    X = N + np.random.default_rng(0).normal(size=N.shape) * 1e-3 * size(s)
    with pytest.warns(UserWarning, match="not form a sound shape|not certain|lie on no plane"):
        q = sc.Model().from_triangles(X, T, tol=4.5e-3 * size(s))
    assert q.volume == pytest.approx(s.volume, rel=.01)


def test_doubt():
    """A prism with eight sides fits a cylinder: both answers are possible, and the face says so."""
    t = np.arange(8) * pi / 4
    s = sc.Model().polygon([(np.cos(a), np.sin(a), 0) for a in t]).extrude(1)
    q = quiet(sc.Model().from_triangles, *triangles(s, 1e-3), angle=.9)
    f = [f for f in q.info["recognition"].faces if f.kind == "cylinder"]
    assert len(f) == 1 and not f[0].sure and "prism" in repr(f[0]) and f[0].radius == pytest.approx(1)
    assert quiet(sc.Model().from_triangles, *triangles(s, 1e-3)).info["recognition"].counts() == dict(plane=10)     # sharper than the angle


def test_triangles_kept():
    s = boss(sc.Model())
    X, T = triangles(s, 1 / 500)
    q = quiet(sc.Model().from_triangles, X, T, recognize=False)
    P = X[T]
    assert len(q.faces) == len(T) and q.volume == pytest.approx(np.einsum("ij,ij->", P[:, 0], np.cross(P[:, 1], P[:, 2])) / 6, rel=1e-9)


# ---------------------------------------------------------------- free surfaces
def test_wing():
    """The skins of a lofted wing lie on no simple surface: they stay triangles, or become spline surfaces with a stated error."""
    s = wing(sc.Model())
    X, T = triangles(s, 1 / 200)
    with pytest.warns(UserWarning, match="lie on no plane"):
        q = sc.Model().from_triangles(X, T)
    assert q.info["recognition"].counts()["free"] > 40 and q.volume == pytest.approx(s.volume, rel=.03)
    q = quiet(sc.Model().from_triangles, X, T, rest="spline")
    assert q.info["recognition"].counts() == dict(plane=3, spline=1) and len(q.faces) < 8 and q.check() == []
    assert q.volume == pytest.approx(s.volume, rel=.01)                             # the triangles are 2 % off
    f = [f for f in q.info["recognition"].faces if f.kind == "spline"][0]
    assert f.deviation < 1e-3 * size(s) and any("spline surfaces lie near the points within" in t for t in q.info["messages"])


def test_rest_options():
    X, T = triangles(sc.Model().box(1, 1, 1), 1e-3)
    for k, text in ((dict(rest="what"), "rest"), (dict(tol=-1), "tolerance"), (dict(angle=2), "angle"), (dict(join=1.), "joining")):
        with pytest.raises(ValueError, match=text):
            sc.Model().from_triangles(X, T, **k)


# ---------------------------------------------------------------- use of the result
def test_normal_shape(tmp_path):
    """Booleans, fillets, meshes and STEP work with the result."""
    m = sc.Model()
    s = boss(sc.Model())
    q = quiet(m.from_triangles, *triangles(s, 1 / 1000))
    c = q - m.cylinder(5, 30, origin=(40, 20, 0))
    assert c.volume == pytest.approx(s.volume - 25 * pi * 25, rel=1e-6)
    f = q.fillet(1, lambda e: abs(e.midpoint[2] - 25) < 1e-3)
    assert f.volume < q.volume and f.check() == []
    M = q.mesh(5)
    assert M.volume() == pytest.approx(q.volume, rel=2e-2) if callable(getattr(M, "volume", None)) else len(M.nodes) > 100
    q.export(str(tmp_path / "a.step"))
    assert sc.Model().read_step(str(tmp_path / "a.step")).volume == pytest.approx(q.volume, rel=1e-9)


def test_rebuild_with_parameters():
    """A recognised thickness and radius become parameters: volume and derivatives follow the closed form."""
    m = sc.Model(t=10.0, r=4.0)
    q = quiet(m.from_triangles, *triangles(m.box(80, 60, 10) - m.cylinder(4, 10, origin=(20, 20, 0)), 1e-3))
    names = {f.kind: f.name for f in q.info["recognition"].faces}
    s = q.dimension(m["t"], lambda f: f.type == "plane" and f.centroid[2] < 1, to=lambda f: f.type == "plane" and f.centroid[2] > 9).dimension(m["r"], names["cylinder"])
    v = s.rebuild(t=12.0, r=5.0).volume
    assert v == pytest.approx((4800 - 25 * pi) * 12, rel=1e-6)
    M = m.names if hasattr(m, "names") else ["t", "r"]
    V, dV = s.model._m.props(s._b, 3)[0][0], s.model._m.props(s._b, 3)[1][0]
    assert V == pytest.approx((4800 - 16 * pi) * 10, rel=1e-6) and dict(zip(M, dV)) == pytest.approx(dict(t=4800 - 16 * pi, r=-80 * pi), rel=1e-5)
