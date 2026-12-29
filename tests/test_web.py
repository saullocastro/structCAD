"""Files for the web viewer, and the parts of the web application that run without a browser. The browser is tested by web/tests, see .github/workflows/web.yml."""
import base64
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import numpy as np
import pytest
import structcad as sc
from structcad import view, viewfile

WEB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "web")
processes = pytest.mark.skipif(sys.platform == "emscripten", reason="needs other processes, which WebAssembly does not have")
sys.path.insert(0, WEB)
import session  # noqa: E402

_page = view.show, view.show_mesh                           # those of the page, which keep what they show; the other tests get the usual ones
view.show, view.show_mesh = session._show, session._show_mesh


@pytest.fixture
def page(monkeypatch):
    """The package as it is in the page."""
    monkeypatch.setattr(view, "show", _page[0])
    monkeypatch.setattr(view, "show_mesh", _page[1])


def part():
    m = sc.Model(a=30.0, r=5.0)
    return m.box(m["a"], 20, 10) - m.cylinder(m["r"], 10, origin=(15, 10, 0)).tag("hole")


def same(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            same(a[k], b[k])
    elif isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            same(x, y)
    elif isinstance(a, np.ndarray):
        b = b / 32767 if b.dtype == np.int16 else b
        np.testing.assert_allclose(b, np.ravel(a), atol=2e-5 if b.dtype == float else 0)
    else:
        assert a == b


@pytest.mark.parametrize("what", ["shape", "assembly", "mesh"])
def test_file_returns_the_scene(what, tmp_path):
    s = part()
    if what == "assembly":
        s = sc.Assembly("two").add(s, name="ä <b>", at=(0, 0, 0)).add(s, name="second", at=(0, 0, 20))
    v = s.show() if what != "mesh" else (lambda q: q.show(field=q.nodes[:, 0], displacements=0.1 * q.nodes))(s.mesh(5.0, order=2))
    v.export(str(tmp_path / "a.scview"))
    d = viewfile.read_scene(tmp_path / "a.scview")
    same(v.data, d)
    assert viewfile.write_scene(v.data) == (tmp_path / "a.scview").read_bytes()          # the same scene gives the same bytes
    assert len(viewfile.write_scene(v.data, compress=False)) > len(viewfile.write_scene(v.data))


def test_export_knows_the_extension(tmp_path):
    s = part()
    s.export(tmp_path / "a.scview", units="mm", script="x = 1")
    d = viewfile.read_scene(tmp_path / "a.scview")
    assert (d["version"], d["units"], d["script"], d["faces"]) == (1, "mm", "x = 1", 8) and [p["name"] for p in d["params"]] == ["a", "r"]


def _scene(text, binary=b""):
    text += b" " * (-len(text) % 8)
    return b"SCVIEW1\n" + np.array([len(text), len(binary)], "<u4").tobytes() + text + binary


def test_damaged_files_are_refused():
    b = viewfile.write_scene(part().show().data, compress=False)
    for bad, why in [(b"", "not a .scview"), (b"solid x", "not a .scview"), (b.replace(b"SCVIEW1", b"SCVIEW9"), "version"), (b[:-8], "bytes instead of"), (gzip.compress(b)[:100], "damaged"), (b.replace(b'"f4"', b'"O8"'), "unknown type"),
                     (b[:13], "bytes instead of"), (_scene(b"[" * 10**5 + b"]" * 10**5), "RecursionError"), (_scene(b'{"a":' * 101 + b"1" + b"}" * 101), "RecursionError"), (_scene(b"{x"), "damaged"), (_scene(b"[1]"), "not an object"), (_scene(b"\xff\xfe"), "damaged"),
                     *((_scene(json.dumps(dict(x=dict(at=at, n=n, type="f4"))).encode(), bytes(8)), "outside") for at, n in ((-8, 1), (0, -1), (0, 3), (8, 1), ("0", 1), (0, 1e9), (True, 1)))]:
        with pytest.raises(ValueError, match=why):
            viewfile.read_scene(bad)


def test_nesting_of_a_description():
    for text in (b"[" * 100 + b"]" * 100, json.dumps(["[" * 200, '"\\' + "{" * 200, {"a": [1, "}"]}]).encode(), b'["\\\\", "[[", [2]]', b"[" + b"[],{}," * 500 + b"1]"):
        assert viewfile._loads(text) == json.loads(text)
    for text in (b"[" * 101 + b"]" * 101, b'["' + b"]" * 200 + b'",' + b"[" * 100, b'{"a":' * 101):
        with pytest.raises(RecursionError):
            viewfile._loads(text)


def test_exact_values_against_closed_formulas_and_props():
    m = sc.Model()
    faces, edges = viewfile.exact_values(m.cylinder(3, 7) + m.cone(5, 2, 4, origin=(0, 0, 7)))
    area = lambda t: sum(f["area"] for f in faces.values() if f["type"] == t)
    assert {f["radius"] for f in faces.values() if f["type"] == "cylinder"} == {3} and abs(area("cylinder") / (42 * np.pi) - 1) < 1e-13 and abs(area("cone") / (35 * np.pi) - 1) < 1e-12
    assert all(abs(np.tan(f["angle"]) - 0.75) < 1e-14 for f in faces.values() if f["type"] == "cone")
    s = m.box(20, 20, 9).fillet(2, lambda e: abs(e.midpoint[2] - 9) < 1e-9) - m.sphere(3, center=(10, 10, 9))
    faces, edges = viewfile.exact_values(s)
    assert len(faces) == len(s.faces) and len(edges) == len(s.edges)
    assert all(abs(faces[f.index]["area"] - f.area) < 1e-10 * f.area for f in s.faces) and all(abs(edges[e.index]["length"] - e.length) < 1e-10 * e.length for e in s.edges)


SCRIPT = """import structcad as sc
m = sc.Model(L=10.0, r=2.0)
s = m.box(m["L"], 8, 3) - m.cylinder(m["r"], 3, origin=(5, 4, 0))
print(round(s.measure()["measure"], 6), round(s.rebuild(L=20.0).measure()["measure"], 6))
s
"""


def test_script_with_sliders(page):
    r = session.run(SCRIPT)
    v = lambda L, q: 24 * L - 3 * np.pi * q * q
    assert r["error"] is None and r["values"] == {"L": 10, "r": 2} and list(map(float, r["printed"].split())) == pytest.approx([v(10, 2), v(20, 2)], abs=1e-6)
    r = session.run(SCRIPT, {"r": 3.0, "unknown": 5})
    assert float(r["printed"].split()[0]) == pytest.approx(v(10, 3), abs=1e-6) and r["values"] == {"L": 10, "r": 2}
    assert [p["value"] for p in viewfile.read_scene(session.scene(0))["params"]] == [10, 3]
    assert sc.Model(r=2.0)["r"].value == 2.0                                            # outside of a script nothing is replaced
    r = session.run("print('a' * 10**6)\nimport nothing.at_all")
    assert len(r["printed"]) == session.PRINTED and r["missing"] == "nothing" and "line 2" in r["error"]
    assert "line 1" in session.run("x = (")["error"] and session.run("exit()")["error"] and session.run("1 + 1")["printed"] == "2\n"
    r = session.run(SCRIPT.replace("\ns\n", "\nfor h in (1, 2):\n    m.box(1, 1, h).show(name=f'box {h}')\n"))
    assert r["results"] == ["box 1", "box 2"]


def test_measuring_with_the_kernel(tmp_path, page):
    part().export(str(tmp_path / "a.step"))
    text, scene = session.answer("read", json.dumps(dict(kind="step", name="a")), str(tmp_path / "a.step"))
    d = viewfile.read_scene(scene)
    hole = next(i for i, q in enumerate(d["info"]) if q and q["type"] == "cylinder")
    side = next(i for i, q in enumerate(d["info"]) if q and q["type"] == "plane" and q["normal"][0] < -0.9)
    ask = lambda a, b: json.loads(session.answer("measure", json.dumps(dict(a=a, b=b)))[0])
    assert json.loads(text)["error"] is None and ask(dict(part=0, entity=hole), dict(part=0, entity=side))[0][1] == pytest.approx(10, abs=1e-12)
    assert ask(dict(part=0, point=[15, 10, 5]), dict(part=0, entity=hole))[0][1] == pytest.approx(5, abs=1e-12)
    r, scene = session.answer("read", json.dumps(dict(kind="iges", name="a")), str(tmp_path / "a.step"))
    assert json.loads(r)["error"] and scene is None


def test_a_failed_run_keeps_the_results_before(tmp_path, page):
    ok = session.run("import structcad as sc\nm = sc.Model()\nm.box(1, 2, 3).show(name='one')\nm.box(1, 1, 1).show(name='two')")
    assert ok["results"] == ["one", "two"]
    for bad in ("m.box(1, 1, 1)", "x = (", "1 + 1", "import structcad as sc\nsc.Model().box(1, 1, 1).show()\n1 / 0"):
        r = session.run(bad)
        assert r["error"] or not r["results"]
        assert viewfile.read_scene(session.scene(1))["name"] == "two"
    f = tmp_path / "a.iges"
    part().export(str(f))
    f.write_text(f.read_text().replace("D      1", "D  '   1"))
    e = session.read(str(f), "iges")["error"]
    assert e and not re.search("^  line|Traceback", e) and viewfile.read_scene(session.scene(1))["name"] == "two"


@pytest.mark.parametrize("name", ["fan_blade", "plate", "cast_bracket"])
def test_sliders_of_examples_can_go_to_their_ends(name):
    with open(os.path.join(WEB, "examples", name + ".py"), encoding="utf-8") as f:
        source = f.read()
    session.run(source)
    params = session._shown[0].data["params"]
    for k in ("min", "max"):
        assert all(k in p for p in params), "a slider without a range of its own goes from half to twice the value"
        r = session.run(source, {p["name"]: p[k] for p in params})
        assert r["error"] is None and r["results"], (k, r["error"])


def blocks():
    with open(os.path.join(WEB, "llms.txt"), encoding="utf-8") as f:
        return re.findall(r"```python\n(.*?)```", f.read(), re.S)


@pytest.mark.parametrize("i", range(len(blocks())))
def test_code_for_language_models_runs(i, page):
    r = session.run(blocks()[i])
    assert r["error"] is None, r["error"]


@processes
def test_description_for_language_models_is_up_to_date():
    r = subprocess.run([sys.executable, os.path.join(WEB, "llms.py"), "--check"], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    with open(os.path.join(WEB, "llms.txt"), encoding="utf-8") as f:
        t = f.read()
    for name in set(re.findall(r"`(?:sc\.)?(?:Model|Shape|FEMesh)\.(\w+)", t)):
        assert any(hasattr(c, name) for c in (sc.Model, sc.api.Shape, sc.mesh.FEMesh)), name


@processes
def test_application_without_the_kernel(tmp_path):
    out = tmp_path / "site"
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([os.path.dirname(os.path.dirname(sc.__file__)), os.environ.get("PYTHONPATH", "")]))
    subprocess.run([sys.executable, os.path.join(WEB, "build.py"), str(out)], check=True, capture_output=True, env=env)
    t = {n: (out / n).read_text(encoding="utf-8") for n in ("index.html", "kernel.html", "llms.html", "sw.js", "app.js", "viewer.js", "files.js")}
    kept = json.loads(re.search(r"FILES = (\{.*?\})", t["sw.js"])[1])
    assert not re.search("__(VERSION|FILES)__", t["sw.js"]) and {"index.html", "examples/plate.scview", "app.js"} <= set(kept) and "sw.js" not in kept
    assert all(hashlib.sha256((out / n).read_bytes()).hexdigest() == q for n, q in kept.items())             # the page keeps no file with another sum
    # the policy is there, fits the inner script, and nothing would need a hole in it
    inner = re.search(r"<template><script>(.*?)</script>", t["kernel.html"], re.S)[1]
    assert "sha256-" + base64.b64encode(hashlib.sha256(inner.encode()).digest()).decode() in t["kernel.html"] and "connect-src 'none'" in t["kernel.html"]
    for n in ("index.html", "llms.html"):
        policy = re.search(r'Content-Security-Policy" content="([^"]*)"', t[n])[1]
        assert "default-src 'none'" in policy and "unsafe" not in policy and not re.search(r"<script>|\son\w+=|\sstyle=|javascript:", t[n]), n
        for ref in re.findall(r'(?:src|href)="([^"]+)"', t[n]):
            assert ref.startswith(("../", "#")) or (out / ref).exists(), ref
    for n in ("app.js", "viewer.js", "files.js"):
        assert not re.search(r"innerHTML|outerHTML|insertAdjacentHTML|document\.write|\beval\(|new Function", t[n]), n
    r = subprocess.run([sys.executable, os.path.join(WEB, "build.py"), str(tmp_path)], capture_output=True, text=True, env=env)
    assert r.returncode != 0 and "is not a build" in r.stderr and out.exists()          # does not delete what it did not make


NODE = shutil.which("node")


@pytest.mark.skipif(not NODE, reason="node is not installed")
def test_readers_of_the_viewer_under_node(tmp_path):
    r = subprocess.run([NODE, "--test", os.path.join(WEB, "tests", "unit.test.mjs")], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:]
    s = part()
    s.show(units="mm", name="Part").export(str(tmp_path / "a.scview"))
    s.export(str(tmp_path / "a.glb"))
    s.export(str(tmp_path / "a.stl"))
    code = """await import(process.argv[1]); await import(process.argv[2]); const fs = await import("node:fs"), r = [];
for (const f of process.argv.slice(3)) { const s = (await StructCADFiles.open(fs.readFileSync(f), f)).scene; r.push([s.faces, s.labels.length, s.bodies[0].closed, s.radius]); } console.log(JSON.stringify(r));"""
    r = subprocess.run([NODE, "--input-type=module", "-e", code, "file://" + os.path.join(WEB, "..", "python", "structcad", "viewer.js"), "file://" + os.path.join(WEB, "files.js"), *(str(tmp_path / n) for n in ("a.scview", "a.glb", "a.stl"))], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    size = np.linalg.norm([30, 20, 10]) / 2
    for (faces, entities, closed, radius), n, unit in zip(json.loads(r.stdout), (8, 8, 7), (1, 1e-3, 1)):    # the cylinder has two faces, which STL cannot tell apart; glTF is in metres
        assert faces == n and entities > 7 and closed and radius == pytest.approx(size * unit, rel=1e-6)


@pytest.mark.parametrize("name", sorted(n[:-3] for n in os.listdir(os.path.join(WEB, "examples"))))
def test_every_example_is_listed_linked_and_small(name, tmp_path):
    source = open(os.path.join(WEB, "examples", name + ".py"), encoding="utf-8").read()
    r = session.run(source)
    assert not r["error"] and len(r["results"]) == 1, r["error"]
    viewfile.write_scene(dict(session._shown[0].data, script=source), tmp_path / "a.scview")
    assert os.path.getsize(tmp_path / "a.scview") < 4e5
    assert re.search(rf"[{{ ]{name}: \"", open(os.path.join(WEB, "app.js"), encoding="utf-8").read())
    pages = os.path.join(WEB, "..", "doc", "source")
    assert f"?example={name}>" in open(os.path.join(pages, "web_viewer.rst"), encoding="utf-8").read()
