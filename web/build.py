"""Build the web application into a folder that any static server can offer.

    python web/build.py out                                         # viewer only
    python web/build.py out --wheel dist/structcad-...-wasm32.whl    # with the kernel in WebAssembly
    python web/build.py out --wheel ... --cache folder               # keeps the loaded files of Pyodide

The viewer comes from python/structcad (viewer.js, viewer.css), the files of Pyodide from the addresses in runtime.lock.json; their sums are checked.
The examples are run with the structCAD that Python finds, or that of this repository. See doc/source/web_viewer.rst."""
import argparse
import base64
import hashlib
import html
import io
import json
import os
import re
import shutil
import sys
import tarfile
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = os.path.join(HERE, "..", "python", "structcad")
SHELL = ["index.html", "app.css", "app.js", "files.js", "kernel.js", "worker.js", "session.py", "manifest.webmanifest", "icon.svg", "llms.txt", "llms-full.txt", "llms.css"]


def text(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


def load(url, sha256, cache):
    """Bytes of an address, from the folder `cache` if they are there. The sum decides, wherever they come from."""
    name = os.path.join(cache, url.rsplit("/", 1)[1]) if cache else None
    if name and os.path.exists(name):
        with open(name, "rb") as f:
            b = f.read()
    else:
        with urllib.request.urlopen(url, timeout=120) as r:
            b = r.read()
    if hashlib.sha256(b).hexdigest() != sha256:
        raise SystemExit(f"{url}: the sum is wrong")
    if name and not os.path.exists(name):
        os.makedirs(cache, exist_ok=True)
        with open(name, "wb") as f:
            f.write(b)
    return b


def runtime(out, wheel, cache):
    """Folder runtime/: Pyodide, numpy, scipy (loaded only when a script needs it) and structCAD, with the list runtime.json and the licences."""
    lock = json.loads(text(os.path.join(HERE, "runtime.lock.json")))
    files = {}
    with tarfile.open(fileobj=io.BytesIO(load(lock["npm"]["url"], lock["npm"]["sha256"], cache))) as t:
        for n in lock["npm"]["files"]:
            files[n] = t.extractfile("package/" + n).read()
    for n in lock["core"] + lock["scipy"]:
        files[n] = load(lock["cdn"] + n, lock["sha256"][n], cache)
    with open(wheel, "rb") as f:
        b = f.read()
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        if not any(re.fullmatch(r"structcad/_core\..*wasm32-emscripten\.so", n) for n in z.namelist()):
            raise SystemExit(f"{wheel} has no kernel for WebAssembly")
    own = f"structcad-{hashlib.sha256(b).hexdigest()[:12]}.whl"
    files[own] = b
    os.makedirs(os.path.join(out, "runtime"))
    for n, b in files.items():
        with open(os.path.join(out, "runtime", n), "wb") as f:
            f.write(b)
    size = lambda l: [dict(name=n, size=len(files[n])) for n in l]
    with open(os.path.join(out, "runtime", "runtime.json"), "w") as f:
        json.dump(dict(pyodide=lock["pyodide"], core=size(lock["npm"]["files"] + lock["core"] + [own]), scipy=size(lock["scipy"])), f, indent=1)
    licences = []
    for n in lock["core"] + lock["scipy"]:
        with zipfile.ZipFile(io.BytesIO(files[n])) as z:
            licences += [f"{'=' * 100}\n{n}: {q}\n\n{z.read(q).decode('utf-8', 'replace')}" for q in z.namelist() if re.search(r"(LICEN[CS]E|COPYING)[^/]*$", q) and not q.endswith((".py", ".pyc"))]
    with open(os.path.join(out, "runtime", "LICENSES.txt"), "w", encoding="utf-8") as f:
        f.write(text(os.path.join(HERE, "LICENSES.runtime.txt")) + "\n" + "\n".join(licences))


def examples(out):
    """The scripts of examples/ and what they show, so that the examples open without the kernel."""
    try:
        import structcad
    except ImportError:
        sys.path.insert(0, os.path.join(HERE, "..", "python"))
        import structcad  # noqa: F401
    sys.path.insert(0, HERE)
    import session
    from structcad import viewfile
    os.makedirs(os.path.join(out, "examples"))
    for n in sorted(os.listdir(os.path.join(HERE, "examples"))):
        source = text(os.path.join(HERE, "examples", n))
        r = session.run(source)
        if r["error"] or not r["results"]:
            raise SystemExit(f"example {n}: {r['error'] or 'it shows nothing'}")
        data = dict(session._shown[0].data, script=source)
        viewfile.write_scene(data, os.path.join(out, "examples", n[:-3] + ".scview"))
        shutil.copy(os.path.join(HERE, "examples", n), os.path.join(out, "examples", n))


def page(out):
    """llms.html: the short description for language models as a page for people."""
    body, code = [], None
    for l in text(os.path.join(HERE, "llms.txt")).split("\n"):
        if l.startswith("```"):
            if code is None:
                code = []
            else:
                body.append("<pre>" + html.escape("\n".join(code)) + "</pre>")
                code = None
        elif code is not None:
            code.append(l)
        elif l.startswith("#"):
            k = len(l) - len(l.lstrip("#"))
            body.append(f"<h{k}>{html.escape(l[k:].strip())}</h{k}>")
        elif l.startswith("- "):
            body.append("<p class=item>" + mark(l[2:]) + "</p>")
        elif l.strip():
            body.append("<p>" + mark(l.lstrip("> ")) + "</p>")
    with open(os.path.join(out, "llms.html"), "w", encoding="utf-8") as f:
        f.write(text(os.path.join(HERE, "llms.template.html")).replace("__BODY__", "\n".join(body)))


def mark(t):
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", html.escape(t, quote=False))
    return re.sub(r"\[([^\]]+)\]\(([\w./-]+)\)", r'<a href="\2">\1</a>', t)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("out", help="new folder")
    p.add_argument("--wheel", help="structCAD for Pyodide, made by pyodide build")
    p.add_argument("--cache", help="folder for the files of Pyodide")
    a = p.parse_args()
    if os.path.exists(a.out):
        if not os.path.exists(os.path.join(a.out, "sw.js")) and os.listdir(a.out):
            raise SystemExit(f"{a.out} exists and is not a build of the application")
        shutil.rmtree(a.out)
    os.makedirs(a.out)
    for n in SHELL:
        shutil.copy(os.path.join(HERE, n), a.out)
    for n in ("viewer.js", "viewer.css"):
        shutil.copy(os.path.join(PACKAGE, n), a.out)
    shutil.copy(os.path.join(HERE, "..", "LICENSE"), os.path.join(a.out, "LICENSE.txt"))
    page(a.out)
    s = text(os.path.join(HERE, "kernel.html"))
    inner = re.search(r"<template><script>(.*?)</script>", s, re.S)[1]
    with open(os.path.join(a.out, "kernel.html"), "w", encoding="utf-8", newline="\n") as f:
        f.write(s.replace("__SUM__", "sha256-" + base64.b64encode(hashlib.sha256(inner.encode()).digest()).decode()))
    examples(a.out)
    if a.wheel:
        runtime(a.out, a.wheel, a.cache)
    files, h = [], hashlib.sha256()
    for d, _, l in sorted(os.walk(a.out)):
        for n in sorted(l):
            q = os.path.relpath(os.path.join(d, n), a.out).replace(os.sep, "/")
            with open(os.path.join(d, n), "rb") as f:
                h.update(q.encode() + b"\0" + hashlib.sha256(f.read()).digest())
            if not q.startswith("runtime/"):                # the kernel is kept when it is used for the first time
                files.append(q)
    s = text(os.path.join(HERE, "sw.js")).replace("__VERSION__", h.hexdigest()[:16]).replace("__FILES__", json.dumps(["./"] + files))
    with open(os.path.join(a.out, "sw.js"), "w", encoding="utf-8") as f:
        f.write(s)
    print(f"{a.out}: {len(files)} files" + (", with the kernel" if a.wheel else ", without the kernel"))


if __name__ == "__main__":
    main()
