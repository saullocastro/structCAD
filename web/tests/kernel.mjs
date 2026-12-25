// Runs the tests of structCAD in WebAssembly, under node:   node web/tests/kernel.mjs wheel [part/parts] [words]
// The wheel is that of pyodide build. Pyodide, numpy, scipy and pytest come from its own server and must fit web/runtime.lock.json. Words choose the test files that contain one of them.
import fs from "node:fs"; import path from "node:path"; import {loadPyodide, version} from "pyodide";
process.on("uncaughtException", e => { console.error(e.name, String(e.message).slice(-2000), e.errno ?? "", (e.stack || "").split("\n").filter(l => /kernel\.mjs/.test(l)).join("\n").slice(0, 300)); process.exit(1); });      // without the source line, which is all of Pyodide
const ROOT = path.resolve(import.meta.dirname, "../.."), [wheel, share = "1/1", ...words] = process.argv.slice(2), [k, n] = share.split("/").map(Number);
const lock = JSON.parse(fs.readFileSync(path.join(ROOT, "web/runtime.lock.json"))); if (version !== lock.pyodide) throw new Error(`Pyodide ${version} instead of ${lock.pyodide}`);
// differences that are known: the sign of a zero in a printed example, and one slim cone, whose mesh depends on the last bits of the arithmetic
const KNOWN = ["tests/test_docs.py::test_examples", "tests/test_import.py::test_quadratic_tets_at_tips[<lambda>1]"];
const py = await loadPyodide(); await py.loadPackage(["numpy", "scipy", "pytest"], {messageCallback() {}}); py.unpackArchive(new Uint8Array(fs.readFileSync(wheel)), "wheel", {extractDir: "/kernel"});
for (const d of ["tests", "doc", "docs", "verification", "examples", "web", "python", "notebooks"]) if (fs.existsSync(path.join(ROOT, d))) { py.FS.mkdirTree("/w/" + d); py.FS.mount(py.FS.filesystems.NODEFS, {root: path.join(ROOT, d)}, "/w/" + d); }
py.runPython(`import sys, os, pytest; sys.path.insert(0, "/kernel"); os.chdir('/w'); sys.dont_write_bytecode = True; import structcad; assert structcad.__file__.startswith("/kernel"), structcad.__file__`);
const files = fs.readdirSync(path.join(ROOT, "tests")).filter(f => /^test_.*\.py$/.test(f) && (!words.length || words.some(w => f.includes(w)))).filter((f, i) => i % n === k - 1); let bad = 0;
for (const f of files) { const t = performance.now(); let r; try { r = py.runPython(`int(pytest.main(["-q", "--tb=short", "-p", "no:cacheprovider", "--capture=sys", "tests/${f}", *[a for q in ${JSON.stringify(KNOWN)} for a in ("--deselect", q)]]))`); } catch (e) { r = String(e.message).slice(-1000); } console.log(`${r === 0 ? "ok   " : "FAIL "} ${f} (${((performance.now() - t) / 1000).toFixed(0)} s) ${r || ""}`); if (r !== 0) bad++; }
process.exit(bad ? 1 : 0);
