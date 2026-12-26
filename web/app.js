// structCAD web application: opens files and links, runs scripts in the sandboxed kernel, and connects both with the viewer. BSD-3-Clause.
"use strict";
(() => {
const $ = i => document.getElementById(i), {Viewer, decode} = StructCADView, Files = StructCADFiles, LIMIT = {run: 120, script: 60000};
const EXAMPLES = {plate: "Plate with a hole", bracket: "Bracket with ribs", hinge: "Hinge, an assembly", panel: "Stresses in a plate (mesh)", wing_box: "Wing box", fan_blade: "Fan blade", cast_bracket: "Cast bracket", tank: "Launcher tank", gearbox: "Planetary gearbox", lattice: "Lattice cell", rocker: "Rocker arm"};
let viewer = null, kernel = null, live = false, source = "", params = [], asked = null, busy = false, from = null, pending = null, opened = 0;

function say(t, error = false) { $("status").textContent = t; $("status").classList.toggle("error", error); }
const wrong = e => say(String(e && e.message || e).slice(0, 1000), true);

// ---------------------------------------------------------------- kernel: a worker in a frame without origin, storage and network (see kernel.html); it gets its files as bytes and answers over a channel
class Kernel {
  constructor() { this.waiting = new Map(); this.id = 0; }
  static async file(q, on) { return (await Files.download(new URL(q.name, new URL("runtime/", location.href)), q.size + 1000, on)).buffer; }
  async start(progress) {
    const r = await fetch("runtime/runtime.json"); if (!r.ok) throw new Error("This copy of the application has no kernel. Files of the kinds .scview, .glb and .stl can still be opened."); this.list = await r.json(); const total = this.list.core.reduce((s, q) => s + q.size, 0), got = {}, files = {};
    await Promise.all(this.list.core.map(async q => { files[q.name] = await Kernel.file(q, n => { got[q.name] = n; progress(`Loading the kernel: ${Math.round(100 * Object.values(got).reduce((a, b) => a + b, 0) / total)} %`); }); })); const worker = await (await fetch("worker.js")).arrayBuffer(); files["session.py"] = await (await fetch("session.py")).arrayBuffer(); if (this.over) throw new Error("Stopped"); progress("Starting the kernel");
    const f = this.frame = document.createElement("iframe"); f.hidden = true; f.title = "structCAD kernel"; const ready = new Promise((ok, no) => { this.fail = no; this.hello = e => { if (e.source !== f.contentWindow) return; if (e.data === "ready") ok(); else if (e.data && e.data.error) this.fail(new Error(String(e.data.error).slice(0, 3000))); }; addEventListener("message", this.hello); }); f.src = "kernel.html"; document.body.append(f); await ready;
    const {port1, port2} = new MessageChannel(); this.port = port1; await new Promise((ok, no) => { this.fail = no; port1.onmessage = e => { const d = e.data; if (!d || typeof d !== "object") return; if (d.ready) ok(); else if (d.id === undefined) no(new Error(String(d.error).slice(0, 3000))); else { const w = this.waiting.get(d.id); if (w) { this.waiting.delete(d.id); if (d.error === undefined) w.ok(d); else w.no(new Error(String(d.error).slice(0, 3000))); } } }; f.contentWindow.postMessage({worker, files}, location.origin, [port2, worker, ...Object.values(files)]); }); return this; }
  call(call, args = {}, more = {}, move = []) { return new Promise((ok, no) => { const id = ++this.id; this.waiting.set(id, {ok, no}); this.port.postMessage({id, call, args, ...more}, move); }); }
  async scipy(progress) { const files = {}; for (const q of this.list.scipy) files[q.name] = await Kernel.file(q, n => progress(`Loading ${q.name.split("-")[0]}: ${Math.round(100 * n / q.size)} %`)); await this.call("package", {}, {files}, Object.values(files)); this.hasScipy = true; }
  stop(why = "Stopped") { this.over = true; if (this.frame) this.frame.remove(); if (this.hello) removeEventListener("message", this.hello); if (this.port) this.port.close(); if (this.fail) this.fail(new Error(why)); for (const w of this.waiting.values()) w.no(new Error(why)); this.waiting.clear(); } }

async function need() { if (kernel && !kernel.over) return kernel.started; const k = kernel = new Kernel(); k.started = k.start(say); try { await k.started; } catch (e) { if (kernel === k) kernel = null; k.stop(); throw e; } return k; }
/** One request to the kernel with a limit of time; Stop ends it at once. */
async function request(call, args, more, move) {
  const k = await need(); $("stop").disabled = false; const t = setTimeout(() => { if (kernel === k) stop(`The kernel was stopped after ${LIMIT.run} s.`); }, 1000 * LIMIT.run); try { return await k.call(call, args, more, move); } finally { clearTimeout(t); $("stop").disabled = !busy; } }
function stop(why) { live = false; if (viewer) viewer.options.live = false; if (kernel) { const k = kernel; kernel = null; k.stop(why); } $("stop").disabled = true; }

// ---------------------------------------------------------------- showing a scene
function show(S, keep = false) {
  $("welcome")?.remove(); if (!viewer) viewer = new Viewer($("view"), null, {panel: innerWidth > 900, measure, change, reset, themed: (t, dark) => { document.documentElement.dataset.theme = dark ? "dark" : "light"; try { localStorage.setItem("structcad-theme", t); } catch { /* private window */ } }, theme: (() => { try { const t = localStorage.getItem("structcad-theme"); return ["light", "dark"].includes(t) ? t : "auto"; } catch { return "auto"; } })()});
  viewer.options.live = live; viewer.load(S, keep); document.title = `${S.name || "Model"} \u2013 structCAD viewer`; if (pending && !keep) { viewer.apply(pending); pending = null; } }
async function measure(a, b) { if (!live || !b || !kernel || kernel.over || busy || viewer.changed().length) return []; const q = p => p.kind === "vertex" ? {part: p.part, point: p.point} : {part: p.part, entity: p.e}; const r = await request("measure", {a: q(a), b: q(b)}); return Array.isArray(r.value) ? r.value.filter(x => Array.isArray(x) && Number.isFinite(x[1])).map(x => [String(x[0]).slice(0, 100), x[1], String(x[2])]) : []; }

// ---------------------------------------------------------------- scripts
function editor(open) { $("script").hidden = !open; $("toggle").setAttribute("aria-expanded", String(open)); }
function setScript(t, notice) { source = ""; live = false; $("source").value = t; $("origin").hidden = !notice; $("origin").textContent = notice || ""; $("output").textContent = ""; $("results").hidden = true; }
async function execute(text, values, keep) {
  let r = await request("run", {source: text, values}); if (r.value.error && ["scipy"].includes(r.value.missing) && !kernel.hasScipy) { await kernel.scipy(say); r = await request("run", {source: text, values}); }
  const v = r.value; $("output").textContent = [v.printed, v.error].filter(Boolean).map(t => String(t).slice(0, 200000)).join("\n"); if (v.error) throw new Error("The script stopped with an error, see its output."); if (!r.scene) return "The script shows nothing: end it with a shape, an assembly or a mesh, or call .show().";
  const S = decode(...split(r.scene)); names(v.results, 0); if (!keep) params = S.params.map(p => ({...p})); for (const p of S.params) { const q = params.find(z => z.name === p.name); if (q) { p.min = Math.min(q.min, p.value); p.max = Math.max(q.max, p.value); p.start = q.start === undefined ? q.value : q.start; } } live = true; show(S, keep); return "Done"; }
function split(b) { const a = new Uint8Array(b), d = new DataView(b), n = d.getUint32(8, true); return [JSON.parse(new TextDecoder().decode(a.subarray(16, 16 + n))), a.subarray(16 + n)]; }
async function run() { if (busy) return; const t = $("source").value; if (!t.trim()) { say("There is no script yet.", true); return; } busy = true; $("run").disabled = true; asked = null; const t0 = performance.now(); say("Running the script"); try { from = from && from.script === t ? from : {script: t}; const done = await execute(t, {}, false); source = t; say(done === "Done" ? `Done in ${((performance.now() - t0) / 1000).toFixed(1)} s` : done); } catch (e) { wrong(e); } finally { busy = false; $("run").disabled = false; $("stop").disabled = true; } }
/** The viewer has moved the surface to first order already; the kernel follows with the real shape. Only the newest values count. */
function change() { if (!live) return; asked = Object.fromEntries(viewer.S.params.map(p => [p.name, viewer.values[" " + p.name]])); rebuild(); }
function reset() { if (live) { asked = {}; rebuild(); } }
async function rebuild() { if (busy) return; busy = true; try { while (asked && live) { const v = asked, t0 = performance.now(); asked = null; try { await execute(source, v, true); say(`Rebuilt in ${Math.round(performance.now() - t0)} ms`); } catch (e) { wrong(e); if (!kernel || kernel.over) break; } } } finally { busy = false; $("stop").disabled = true; } }
function names(l, i) { const s = $("results").querySelector("select"); $("results").hidden = !(Array.isArray(l) && l.length > 1); if (!$("results").hidden) { s.replaceChildren(...l.slice(0, 100).map((n, k) => StructCADView.make("option", {value: k, text: String(n).slice(0, 100)}))); s.value = i; } }

// ---------------------------------------------------------------- opening
async function openBytes(b, name, notice) {
  const mine = ++opened; say(`Reading ${name}`); await new Promise(r => setTimeout(r, 20)); const t0 = performance.now(), r = await Files.open(b, name); if (mine !== opened) return; if (busy) stop("Another file was opened.");
  if (r.script !== undefined) { setScript(r.script, `This script came ${notice}. Read it before you press Run. It runs in a sandbox without access to the network, to your files or to other pages.`); editor(true); say(`${name}: a script. It runs only when you press Run.`); return; }
  if (r.kernel) { live = false; busy = true; try { say(`${name} needs the kernel`); const q = r.bytes.slice().buffer, a = await request("read", {kind: r.kernel, name}, {bytes: q}, [q]); if (mine !== opened) return; if (a.value.error) throw new Error(`${name}: ${a.value.error}`); setScript("", ""); live = true; show(decode(...split(a.scene))); $("output").textContent = String(a.value.printed); params = []; source = ""; } finally { busy = false; $("stop").disabled = true; } }
  else { setScript(r.scene.script, r.scene.script ? `This script came ${notice}, with the model. Read it before you press Run. It runs in a sandbox without access to the network, to your files or to other pages.` : ""); if (!r.scene.name) r.scene.name = name.replace(/\.\w+$/, ""); show(r.scene); }
  say(`${name}: ${viewer.count()}, ${viewer.triangles()} triangles, read in ${((performance.now() - t0) / 1000).toFixed(1)} s`); }
async function openFile(f) { if (!f) return; if (f.size > Files.MAX.file) throw new Error(`${f.name} is larger than ${Files.MAX.file / 1e6} MB`); from = null; await openBytes(new Uint8Array(await f.arrayBuffer()), f.name, "with a file"); }
async function openLink(u) { const a = Files.address(u, location.href); say(`Loading from ${a.host}`); const b = await Files.download(a, Files.MAX.file, n => say(`Loading from ${a.host}: ${(n / 1e6).toFixed(1)} MB`)), name = decodeURIComponent(a.pathname.split("/").pop() || "model").slice(0, 200); from = {url: a.href}; await openBytes(b, name, `from ${a.host}`); }
async function openExample(n) { if (!Object.hasOwn(EXAMPLES, n)) throw new Error("There is no such example"); $("example").value = n; const b = await Files.download(new URL(`examples/${n}.scview`, location.href)); from = {example: n}; await openBytes(b, `${n}.scview`, "with this application"); }

// ---------------------------------------------------------------- links: the place of the file, or the script itself, and the view
const to64 = b => { let s = ""; for (let i = 0; i < b.length; i += 32768) s += String.fromCharCode(...b.subarray(i, i + 32768)); return btoa(s).replace(/\+/g, "-").replace(/\//g, "_").replace(/=+$/, ""); }, of64 = s => Uint8Array.from(atob(s.replace(/-/g, "+").replace(/_/g, "/")), c => c.charCodeAt(0));
const gzip = async t => new Uint8Array(await new Response(new Blob([t]).stream().pipeThrough(new CompressionStream("gzip"))).arrayBuffer());
async function link() { const u = new URL(location.origin + location.pathname), h = new URLSearchParams(); if (from && from.url) u.searchParams.set("url", from.url); else if (from && from.example) u.searchParams.set("example", from.example); const t = $("source").value; let lost = false; if (from && from.script || (!from && t.trim())) { const s = to64(await gzip(t)); if (s.length < LIMIT.script) h.set("s", s); else lost = true; } else if (!from) lost = !!viewer; if (viewer) h.set("v", to64(new TextEncoder().encode(JSON.stringify(viewer.state())))); u.hash = h.toString(); return {address: u.href, lost}; }
async function share() { const {address, lost} = await link(); try { await navigator.clipboard.writeText(address); say(lost ? "Link copied. It holds the view only: this file is on your computer, so others need the file as well." : "Link copied, with the view."); } catch { say(address); } }
async function start() {
  const q = new URLSearchParams(location.search), h = new URLSearchParams(location.hash.slice(1)); if (h.get("v")) try { const v = JSON.parse(new TextDecoder().decode(of64(h.get("v").slice(0, 50000)))); if (v && typeof v === "object") pending = v; } catch { say("The view in the link is damaged.", true); }
  if (h.get("s")) { if (h.get("s").length > LIMIT.script) throw new Error("the script in the link is too long"); let t; try { t = new TextDecoder().decode(await Files.gunzip(of64(h.get("s")), 1e6)); } catch { throw new Error("the script in the link is damaged"); } from = {script: t}; setScript(t, "This script came with a link. Read it before you press Run. It runs in a sandbox without access to the network, to your files or to other pages."); editor(true); say("The script in the link runs only when you press Run."); }
  else if (q.get("url")) await openLink(q.get("url")); else if (q.get("example")) await openExample(q.get("example")); }

for (const [k, t] of Object.entries(EXAMPLES)) $("example").append(StructCADView.make("option", {value: k, text: t}));
$("open").onclick = () => $("file").click(); $("file").onchange = e => { openFile(e.target.files[0]).catch(wrong); e.target.value = ""; }; $("example").onchange = e => { if (e.target.value) openExample(e.target.value).catch(wrong); }; $("toggle").onclick = () => editor($("script").hidden); $("run").onclick = run; $("stop").onclick = () => stop("The kernel was stopped."); $("share").onclick = () => share().catch(wrong);
$("results").querySelector("select").onchange = async e => { try { const r = await request("scene", {number: +e.target.value}); show(decode(...split(r.scene))); } catch (x) { wrong(x); } };
$("source").addEventListener("keydown", e => { if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) { e.preventDefault(); run(); } }); $("save").onclick = () => { const u = URL.createObjectURL(new Blob([$("source").value], {type: "text/x-python"})), a = document.createElement("a"); a.href = u; a.download = "model.py"; a.click(); setTimeout(() => URL.revokeObjectURL(u), 10000); };
addEventListener("dragover", e => { e.preventDefault(); $("view").classList.add("drop"); }); addEventListener("dragleave", e => { if (!e.relatedTarget) $("view").classList.remove("drop"); }); addEventListener("drop", e => { e.preventDefault(); $("view").classList.remove("drop"); openFile(e.dataTransfer.files[0]).catch(wrong); });
fetch("runtime/runtime.json").then(r => r.ok ? r.json() : null).then(r => { if (r) $("size").textContent = `${Math.round(r.core.reduce((s, q) => s + q.size, 0) / 1e6)} MB`; else $("kernel").textContent = "This copy of the application has no kernel, so scripts, STEP and IGES files cannot be opened."; }).catch(() => {});
if ("serviceWorker" in navigator && isSecureContext) { const p = globalThis.trustedTypes ? trustedTypes.createPolicy("structcad", {createScriptURL: () => "sw.js"}) : null; navigator.serviceWorker.register(p ? p.createScriptURL("") : "sw.js").catch(() => {}); }
globalThis.structcadApp = {get viewer() { return viewer; }, link, get live() { return live; }, get busy() { return busy; }};
start().catch(wrong);
})();
