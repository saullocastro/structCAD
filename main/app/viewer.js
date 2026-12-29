// structCAD viewer: one source for the pages of show() in notebooks and for the web application in web/. BSD-3-Clause.
// A classic script without dependencies. It defines the global object StructCADView:
//   decode(json, bin)   checks a scene (doc/source/web_viewer.rst describes the format) and turns its arrays into typed arrays; throws an Error with the reason
//   refine(scene)       divides quadratic elements, so that they are drawn curved
//   measure(a, b)       exact values for one or two picked entities, from the numbers in the scene
//   Viewer              draws a scene into an element and makes the controls
// Everything in a scene can come from a file of a stranger: names are only ever set as text, never as markup, and all numbers are checked before use.
(function (global) {
"use strict";

// ---------------------------------------------------------------- small vectors
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]], add = (a, b, s = 1) => [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], len = a => Math.hypot(a[0], a[1], a[2]), unit = a => { const n = len(a) || 1; return [a[0] / n, a[1] / n, a[2] / n]; };
const apply = (M, x) => [M[0] * x[0] + M[1] * x[1] + M[2] * x[2] + M[3], M[4] * x[0] + M[5] * x[1] + M[6] * x[2] + M[7], M[8] * x[0] + M[9] * x[1] + M[10] * x[2] + M[11]];
const turnBy = (M, x) => [M[0] * x[0] + M[1] * x[1] + M[2] * x[2], M[4] * x[0] + M[5] * x[1] + M[6] * x[2], M[8] * x[0] + M[9] * x[1] + M[10] * x[2]];
const number = (x, d = 7) => { const a = Math.abs(x); return a !== 0 && (a >= 1e7 || a < 1e-4) ? x.toExponential(d - 2).replace(/\.?0+e/, "e") : String(+x.toPrecision(d)); };
/** A coordinate of a model with this radius: also far from the origin the digits reach to a millionth of the model, and what is only rounding is zero. */
const spot = (x, radius) => { const a = Math.abs(x) / radius; return a < 1e-12 ? "0" : number(x, Math.max(7, Math.min(15, Math.ceil(Math.log10(a)) + 7))); };
/** Texts of k + 1 values from hi down to lo, with as many digits as tell them apart; one if there is only one value. */
const ticks = (lo, hi, k) => { const d = hi > lo ? Math.max(4, Math.min(12, Math.ceil(Math.log10(Math.max(Math.abs(lo), Math.abs(hi)) / (hi - lo))) + 3)) : 6, tiny = 1e-9 * (hi - lo), say = v => number(Math.abs(v) < tiny ? 0 : v, d); return hi > lo ? Array.from({length: k + 1}, (_, i) => say(lo + (hi - lo) * (k - i) / k)) : [say(lo)]; };
const SAME = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0];

// ---------------------------------------------------------------- reading a scene
const KIND = {f4: Float32Array, f8: Float64Array, u4: Uint32Array, u2: Uint16Array, i2: Int16Array};
const LIMIT = {points: 3e7, indices: 9e7, entities: 1e6, parts: 20000, layers: 40000, draws: 1e5, triangles: 1e8, params: 500, text: 2e6, label: 2000};
const fail = t => { throw new Error(t); };
const isNum = x => typeof x === "number" && Number.isFinite(x);
const isVec = (v, n = 3) => Array.isArray(v) && v.length === n && v.every(isNum);
const str = (s, n = LIMIT.label) => typeof s === "string" ? s.slice(0, n) : "";

/** Array of a scene: text in base64 (pages) or {at, n, type} in the binary part of a file. */
function array(a, bin, type, what) {
  if (typeof a === "string") {
    let s; try { s = atob(a); } catch { fail(`${what} is not base64`); }
    const b = new Uint8Array(s.length); for (let i = 0; i < b.length; i++) b[i] = s.charCodeAt(i);
    if (b.length % KIND[type].BYTES_PER_ELEMENT) fail(`${what} has a wrong number of bytes`);
    return new KIND[type](b.buffer); }
  if (a && KIND_OF(a) && a.BYTES_PER_ELEMENT) return a;
  if (!a || typeof a !== "object" || !bin) fail(`${what} is missing`);
  const K = Object.hasOwn(KIND, a.type) ? KIND[a.type] : fail(`${what} has an unknown type`), size = K.BYTES_PER_ELEMENT;
  if (!Number.isSafeInteger(a.at) || !Number.isSafeInteger(a.n) || a.at < 0 || a.n < 0 || a.at % size || a.at + a.n * size > bin.byteLength) fail(`${what} is outside of the file`); if ((bin.left -= a.n * size) < 0) fail("the file is damaged: arrays lie over each other");      // a small file would grow without bound
  return new K(bin.buffer, bin.byteOffset + a.at, a.n); }
const KIND_OF = a => Object.values(KIND).some(K => a instanceof K);
const floats = (a, bin, n, what) => {
  let r = array(a, bin, "f4", what); if (n >= 0 && r.length !== n) fail(`${what} has ${r.length} values instead of ${n}`);
  if (r instanceof Int16Array) { const q = new Float32Array(r.length); for (let i = 0; i < r.length; i++) q[i] = r[i] / 32767; r = q; } else if (!(r instanceof Float32Array)) r = new Float32Array(r);
  for (let i = 0; i < r.length; i++) if (!Number.isFinite(r[i])) fail(`${what} has values that are not finite numbers`); return r; };
const indices = (a, bin, below, what) => {
  let r = array(a, bin, "u4", what); if (r instanceof Uint16Array) r = new Uint32Array(r); if (!(r instanceof Uint32Array)) fail(`${what} must be whole numbers`);
  if (r.length > LIMIT.indices) fail(`${what}: too large`); for (let i = 0; i < r.length; i++) if (r[i] >= below) fail(`${what} points outside of its list`); return r; };
const counts = (c, total, what) => { if (!Array.isArray(c) || c.length > LIMIT.entities) fail(`${what}: the counts are missing`); let s = 0; for (const k of c) { if (!Number.isSafeInteger(k) || k < 0) fail(`${what}: wrong count`); s += k; } if (s !== total) fail(`${what}: the counts do not fit`); return c; };
const colour = c => isVec(c) ? c.map(x => Math.max(0, Math.min(255, Math.round(x)))) : [184, 189, 196];

function readInfo(q) {
  if (!q || typeof q !== "object") return null; const r = {type: str(q.type, 40), tags: Array.isArray(q.tags) ? q.tags.slice(0, 1000).map(t => str(t)) : []};
  if (Number.isSafeInteger(q.index)) r.index = q.index;
  for (const k of ["area", "length", "radius", "minor", "angle"]) if (isNum(q[k])) r[k] = q[k];
  for (const k of ["normal", "axis", "center", "point"]) if (isVec(q[k])) r[k] = q[k].slice();
  for (const k of ["normal", "axis"]) if (r[k] && !(len(r[k]) > 0)) delete r[k]; else if (r[k]) r[k] = unit(r[k]);
  if (Array.isArray(q.ends) && q.ends.length === 2 && q.ends.every(e => isVec(e))) r.ends = q.ends.map(e => e.slice()); return r; }

function readField(f, value) {
  if (!f || typeof f !== "object" || !isVec(f.range, 2)) fail("a field has no range");
  const ramp = Array.isArray(f.ramp) && f.ramp.length > 1 && f.ramp.length < 65 ? f.ramp.map(colour) : [[204, 227, 253], [14, 61, 126]];
  return {name: str(f.name, 200) || "field", range: f.range.slice(), ramp, value}; }

function decode(json, bin = null) {
  if (!json || typeof json !== "object" || Array.isArray(json)) fail("this is not a structCAD scene");
  if (json.version !== undefined && json.version !== 1) fail(`version ${["number", "string"].includes(typeof json.version) ? str(String(json.version), 20) : "?"} of the format is not known; this viewer reads version 1`);
  if (!Array.isArray(json.layers) || !json.layers.length || json.layers.length > LIMIT.layers) fail("the scene has no layers, or too many");
  const S = {mid: isVec(json.mid) ? json.mid.slice() : [0, 0, 0], radius: isNum(json.radius) && json.radius > 0 ? json.radius : 1, note: str(json.note), name: str(json.name, 200), units: str(json.units, 20),
    deviation: isNum(json.deviation) && json.deviation >= 0 ? json.deviation : null, view: str(json.view, 10) || "iso", script: str(json.script, LIMIT.text), layers: [], parts: [], params: [], fields: [], move: null, nodes: null};
  S.labels = Array.isArray(json.labels) ? json.labels : []; if (S.labels.length > LIMIT.entities) fail("too many faces and edges"); S.labels = S.labels.map(l => str(l));
  S.faces = Number.isSafeInteger(json.faces) && json.faces >= 0 && json.faces <= S.labels.length ? json.faces : fail("the number of faces is wrong");
  S.info = Array.isArray(json.info) && json.info.length === S.labels.length ? json.info.map(readInfo) : S.labels.map(() => null);
  const mids = Array.isArray(json.bodies) ? json.bodies.slice(0, LIMIT.parts).map(b => b && isVec(b.mid) ? b.mid.slice() : fail("a body has no centre")) : [S.mid.slice()], closed = Array.isArray(json.bodies) ? json.bodies.map(b => !!b.closed) : [!!json.closed];
  S.bodies = mids.map((mid, i) => ({mid, closed: closed[i]}));
  let points = 0; if (bin) bin = {buffer: bin.buffer, byteOffset: bin.byteOffset, byteLength: bin.byteLength, left: bin.byteLength};
  for (const d of json.layers) {
    if (!d || typeof d !== "object") fail("a layer is damaged"); const name = str(d.name, 60) || "layer", triangles = d.kind === "triangles", k = triangles ? 3 : 2; if (!triangles && d.kind !== "lines") fail(`layer ${name}: unknown kind`);
    const x = floats(d.x, bin, -1, `layer ${name}: points`), n = x.length / 3; if (!Number.isInteger(n) || (points += n) > LIMIT.points) fail(`layer ${name}: wrong number of points`);
    const t = indices(d.t, bin, n, `layer ${name}: ${d.kind}`); if (t.length % k) fail(`layer ${name}: incomplete ${d.kind}`);
    const l = {name, triangles, x, t, count: counts(d.count, t.length / k, `layer ${name}`), id: d.id === null || d.id === undefined ? null : d.id, n: d.n ? floats(d.n, bin, 3 * n, `layer ${name}: normals`) : null, u: d.u ? floats(d.u, bin, 3 * n, `layer ${name}: displacements`) : null,
      field: !!d.field, offset: Number.isSafeInteger(d.offset) && d.offset >= 0 ? d.offset : 0, body: d.body === undefined ? 0 : d.body, d: {}, cells: []};
    if (l.id !== null && !(Number.isSafeInteger(l.id) && l.id >= 0 && l.id + l.count.length <= S.labels.length)) fail(`layer ${name}: wrong numbers of the entities`);
    if (!(Number.isSafeInteger(l.body) && l.body >= 0 && l.body < S.bodies.length)) fail(`layer ${name}: unknown body`);
    l.color = Array.isArray(d.color) ? d.color.map(colour) : []; while (l.color.length < l.count.length) l.color.push(l.color.length ? l.color[l.color.length - 1] : colour(null));
    if (d.d && typeof d.d === "object") for (const p of Object.keys(d.d).slice(0, LIMIT.params)) l.d[" " + p] = floats(d.d[p], bin, 3 * n, `layer ${name}: motion for ${str(p, 60)}`);
    if (Array.isArray(d.cells)) for (const c of d.cells) { if (!c || !(triangles ? [3, 4, 6, 8, 9] : [2, 3]).includes(c.n)) fail(`layer ${name}: unknown elements`); const q = indices(c.t, bin, n, `layer ${name}: elements`); if (q.length % c.n || !Array.isArray(c.count) || c.count.length !== l.count.length) fail(`layer ${name}: incomplete elements`); l.cells.push({n: c.n, t: q, count: counts(c.count, q.length / c.n, `layer ${name}: elements`)}); }
    S.layers.push(l); }
  if (Array.isArray(json.parts)) { if (json.parts.length > LIMIT.parts) fail("too many parts"); for (const p of json.parts) { if (!p || !(Number.isSafeInteger(p.body) && p.body >= 0 && p.body < S.bodies.length)) fail("a part has no body"); const at = p.at === undefined ? SAME : isVec(p.at, 12) ? p.at.slice() : fail("a part has a wrong placement"); S.parts.push({name: str(p.name, 300), body: p.body, at}); } }
  else S.bodies.forEach((b, i) => S.parts.push({name: "", body: i, at: SAME}));
  if (!S.parts.length) fail("the scene is empty"); if (S.parts.length * (S.labels.length + 1) >= 2 ** 32) fail("too many parts and faces");
  const draws = S.bodies.map(() => [0, 0]); for (const l of S.layers) { draws[l.body][0]++; if (l.triangles) draws[l.body][1] += l.t.length / 3; } const all = [0, 1].map(k => S.parts.reduce((s, p) => s + draws[p.body][k], 0)); if (all[0] > LIMIT.draws || all[1] > LIMIT.triangles) fail("the parts together are too much to draw");
  if (Array.isArray(json.params)) for (const p of json.params.slice(0, LIMIT.params)) { if (!p || typeof p.name !== "string" || !isNum(p.value)) fail("a parameter is damaged"); const lo = isNum(p.min) ? Math.min(p.min, p.value) : p.value - Math.abs(p.value) / 2, hi = isNum(p.max) ? Math.max(p.max, p.value) : p.value + Math.abs(p.value); S.params.push({name: str(p.name, 200), value: p.value, min: lo, max: hi > lo ? hi : lo + 1}); }
  if (json.nodes) { const x = floats(json.nodes.x, bin, -1, "nodes"), n = x.length / 3; if (!Number.isInteger(n)) fail("nodes: incomplete"); S.nodes = {x, number: indices(json.nodes.number, bin, 2 ** 32, "numbers of the nodes")}; if (S.nodes.number.length !== n) fail("nodes: the numbers do not fit");
    if (json.nodes.value && json.field) S.fields.push(readField(json.field, floats(json.nodes.value, bin, n, "field")));
    if (Array.isArray(json.fields)) for (const f of json.fields.slice(0, 1000)) S.fields.push(readField(f, floats(f && f.value, bin, n, "field")));
    for (const l of S.layers) if (l.field && l.offset + l.x.length / 3 > n) fail(`layer ${l.name}: its nodes are missing`); }
  if (json.move && isNum(json.move.scale) && json.move.scale > 0) S.move = {scale: json.move.scale};
  return S; }

// ---------------------------------------------------------------- quadratic elements: divided with their shape functions, so that curved sides and the field between the nodes are right
const SHAPE = {
  2: (r) => [1 - r, r], 3: (r) => [(1 - r) * (1 - 2 * r), r * (2 * r - 1), 4 * r * (1 - r)],                     // ends, then the middle
  6: (r, s) => { const q = 1 - r - s; return [q * (2 * q - 1), r * (2 * r - 1), s * (2 * s - 1), 4 * q * r, 4 * r * s, 4 * s * q]; },
  8: (r, s) => { const a = 2 * r - 1, b = 2 * s - 1, c = [[-1, -1], [1, -1], [1, 1], [-1, 1]].map(([i, j]) => (1 + i * a) * (1 + j * b) * (i * a + j * b - 1) / 4); return [...c, (1 - a * a) * (1 - b) / 2, (1 + a) * (1 - b * b) / 2, (1 - a * a) * (1 + b) / 2, (1 - a) * (1 - b * b) / 2]; },
  9: (r, s) => { const L = t => [(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)], a = L(r), b = L(s); return [a[0] * b[0], a[2] * b[0], a[2] * b[2], a[0] * b[2], a[1] * b[0], a[2] * b[1], a[1] * b[2], a[0] * b[1], a[1] * b[1]]; }};
const patterns = new Map();
/** Points of a divided element (rows of shape functions) and its triangles or segments. */
function pattern(n, m) {
  const key = 100 * n + m; if (patterns.has(key)) return patterns.get(key); const N = [], T = [], at = new Map(), put = (i, j) => { const k = i * 99 + j; if (!at.has(k)) { at.set(k, N.length); N.push(SHAPE[n](i / m, j / m)); } return at.get(k); };
  if (n === 3) for (let i = 0; i < m; i++) T.push(put(i, 0), put(i + 1, 0));
  else if (n === 6) for (let i = 0; i < m; i++) for (let j = 0; i + j < m; j++) { T.push(put(i, j), put(i + 1, j), put(i, j + 1)); if (i + j < m - 1) T.push(put(i + 1, j), put(i + 1, j + 1), put(i, j + 1)); }
  else for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { const a = put(i, j), b = put(i + 1, j), c = put(i + 1, j + 1), d = put(i, j + 1); T.push(a, b, c, a, c, d); }
  const r = {N, T, width: n === 3 ? 2 : 3}; patterns.set(key, r); return r; }

/** The layer with its quadratic elements divided m times along each side. Its points keep `from`: the values of a node field are taken with the same weights. */
function divide(l, m, value) {
  let np = 0, nt = 0; const P = l.cells.map(c => c.n === 3 && l.triangles || c.n === 4 || c.n === 2 ? null : pattern(c.n, m)), k = l.triangles ? 3 : 2;
  l.cells.forEach((c, i) => { const ne = c.t.length / c.n; if (P[i]) { np += ne * P[i].N.length; nt += ne * P[i].T.length; } else { np += ne * c.n; nt += ne * (c.n === 4 ? 6 : c.n); } });
  const get = a => a && new Float32Array(3 * np), r = {...l, x: get(l.x), n: get(l.n), u: get(l.u), d: {}, t: new Uint32Array(nt), count: [], v: value ? new Float32Array(np) : null, cells: []}, pairs = [[l.x, r.x], [l.n, r.n], [l.u, r.u]].filter(q => q[0]); for (const q in l.d) pairs.push([l.d[q], r.d[q] = get(l.d[q])]);
  const start = l.cells.map(() => 0); let p = 0, t = 0;
  for (let e = 0; e < l.count.length; e++) { const t0 = t;
    l.cells.forEach((c, i) => { const N = P[i] ? P[i].N : Array.from({length: c.n}, (_, a) => Array.from({length: c.n}, (_, b) => +(a === b))), T = P[i] ? P[i].T : c.n === 4 ? [0, 1, 2, 0, 2, 3] : c.n === 3 ? [0, 1, 2] : [0, 1];
      for (let q = 0; q < c.count[e]; q++, start[i] += c.n) { const s = start[i];
        for (const w of N) { for (const [a, b] of pairs) for (let j = 0; j < 3; j++) { let z = 0; for (let h = 0; h < c.n; h++) z += w[h] * a[3 * c.t[s + h] + j]; b[3 * p + j] = z; } if (value) { let z = 0; for (let h = 0; h < c.n; h++) z += w[h] * value[l.offset + c.t[s + h]]; r.v[p] = z; } p++; }
        for (const j of T) r.t[t++] = p - N.length + j; } });
    r.count.push((t - t0) / k); }
  return r; }
const quadratic = l => l.cells.some(c => c.n > 4 || (c.n === 3 && !l.triangles));
/** Layers as they are drawn: quadratic elements divided, at most about two million triangles. */
function refine(S, value = null) {
  let n = 0; for (const l of S.layers) if (l.triangles && quadratic(l)) for (const c of l.cells) n += c.t.length / c.n; const m = n * 32 < 2e6 ? 4 : n * 8 < 4e6 ? 2 : 1;
  return S.layers.map(l => { if (m > 1 && quadratic(l)) return divide(l, m, l.field ? value : null); const v = l.field && value ? value.subarray(l.offset, l.offset + l.x.length / 3) : null; return {...l, v}; }); }

// ---------------------------------------------------------------- measuring: a and b are {kind: "face" | "edge" | "vertex", info, point}, in the coordinates of the model
const degrees = c => Math.acos(Math.max(-1, Math.min(1, c))) * 180 / Math.PI;
const acute = (a, b) => { const s = len(cross(a, b)), c = Math.abs(dot(a, b)); return Math.atan2(s, c) * 180 / Math.PI; };
/** Rows [name, value, unit]; unit: "", "length", "area", "degrees". Only exact numbers of the kernel are used. */
function measure(a, b) {
  const one = q => { const i = q.info, r = [];
    if (q.kind === "vertex") return [["Position", q.point, "length"]]; if (!i) return r;
    if (i.area !== undefined) r.push(["Area", i.area, "area"]); if (i.length !== undefined) r.push(["Length", i.length, "length"]);
    if (i.type === "torus") { if (i.radius !== undefined) r.push(["Radius of the ring", i.radius, "length"]); if (i.minor !== undefined) r.push(["Radius of the tube", i.minor, "length"]); }
    else if (i.minor !== undefined) r.push(["Semi-axes", [i.radius, i.minor], "length"]);
    else if (i.radius !== undefined && i.type !== "cone") r.push(["Radius", i.radius, "length"], ["Diameter", 2 * i.radius, "length"]);
    if (i.angle !== undefined) r.push(["Half angle", i.angle * 180 / Math.PI, "degrees"]);
    if (i.center) r.push(["Centre", i.center, "length"]); if (i.normal) r.push(["Normal", i.normal, ""]); if (i.axis) r.push(["Axis", i.axis, ""]);
    if (i.ends) r.push(["From", i.ends[0], "length"], ["To", i.ends[1], "length"]); return r; };
  if (!b) return one(a); const r = [], line = q => q.info && (q.info.type === "line" && q.info.ends ? {p: q.info.ends[0], d: unit(sub(q.info.ends[1], q.info.ends[0]))} : q.info.axis && q.info.center && q.info.type !== "sphere" ? {p: q.info.center, d: q.info.axis} : null);
  const plane = q => q.kind === "face" && q.info && q.info.type === "plane" && q.info.normal && q.info.point ? {p: q.info.point, n: q.info.normal} : null, spot = q => q.kind === "vertex" ? q.point : q.info && q.info.type === "sphere" ? q.info.center : null;
  const pa = plane(a), pb = plane(b), la = !pa && line(a), lb = !pb && line(b), sa = spot(a), sb = spot(b), name = q => q.info && q.info.type === "line" ? "line" : "axis";
  if (sa && sb) { const d = sub(sb, sa); r.push([a.kind === "vertex" && b.kind === "vertex" ? "Distance" : "Distance of the centres", len(d), "length"], ["Difference", d, "length"]); }
  else if (pa && pb) { const w = acute(pa.n, pb.n); r.push(["Angle of the planes", w, "degrees"]); if (w < 1e-7) r.push(["Distance of the planes", Math.abs(dot(sub(pb.p, pa.p), pa.n)), "length"]); }
  else if ((pa && sb) || (pb && sa)) { const p = pa || pb, s = sa || sb; r.push(["Distance from the plane", Math.abs(dot(sub(s, p.p), p.n)), "length"]); }
  else if ((pa && lb) || (pb && la)) { const p = pa || pb, l = la || lb, w = 90 - acute(p.n, l.d); r.push([`Angle of the ${name(pa ? b : a)} to the plane`, w, "degrees"]); if (Math.abs(w) < 1e-7) r.push([`Distance of the ${name(pa ? b : a)} from the plane`, Math.abs(dot(sub(l.p, p.p), p.n)), "length"]); }
  else if (la && lb) { const w = acute(la.d, lb.d), d = sub(lb.p, la.p), n = cross(la.d, lb.d), what = name(a) === name(b) ? (name(a) === "line" ? "lines" : "axes") : "line and the axis"; r.push([`Angle of the ${what}`, w, "degrees"], [`Distance of the ${what}, continued without end`, w < 1e-7 ? len(cross(d, la.d)) : Math.abs(dot(d, unit(n))), "length"]); }
  else if ((la && sb) || (lb && sa)) { const l = la || lb, s = sa || sb; r.push([`Distance from the ${name(la ? a : b)}, continued without end`, len(cross(sub(s, l.p), l.d)), "length"]); }
  return r; }

// ---------------------------------------------------------------- arrows of the motion of the surface
/** Points spread evenly over the area of the triangles that move, with the interpolated rate; at most n. */
function spread(l, rate, n) {
  const T = l.t, X = l.x, m = T.length / 3, A = new Float64Array(m); let s = 0, still = 0; for (const x of rate) still = Math.max(still, Math.abs(x)); still *= 1e-6;
  for (let i = 0; i < m; i++) { const [a, b, c] = [0, 1, 2].map(j => 3 * T[3 * i + j]), p = [X[b] - X[a], X[b + 1] - X[a + 1], X[b + 2] - X[a + 2]], q = [X[c] - X[a], X[c + 1] - X[a + 1], X[c + 2] - X[a + 2]]; A[i] = s += [a, b, c].some(j => Math.abs(rate[j]) + Math.abs(rate[j + 1]) + Math.abs(rate[j + 2]) > still) ? len(cross(p, q)) : 0; }
  const out = []; if (!(s > 0)) return out; let i = 0;
  for (let k = 0; k < n; k++) { const z = (k + 0.5) / n * s; while (i < m - 1 && A[i] < z) i++; let u = (k * 0.7548776662466927 + 0.5) % 1, v = (k * 0.5698402909980532 + 0.5) % 1; if (u + v > 1) { u = 1 - u; v = 1 - v; }
    const w = [1 - u - v, u, v], g = F => { const r = [0, 0, 0]; for (let j = 0; j < 3; j++) for (let h = 0; h < 3; h++) r[h] += w[j] * F[3 * T[3 * i + j] + h]; return r; }; out.push({x: g(X), n: l.n ? unit(g(l.n)) : [0, 0, 1], d: g(rate)}); }
  return out; }
/** Segments of arrows from x along d: shaft and two strokes of the head. */
function arrow(x, d, out) { const l = len(d); if (!(l > 0)) return; const z = Math.abs(d[0]) < 0.6 * l ? [1, 0, 0] : [0, 1, 0], w = unit(cross(d, z)), b = add(x, d); for (const [p, q] of [[x, b], [b, add(add(x, d, 0.75), w, 0.1 * l)], [b, add(add(x, d, 0.75), w, -0.1 * l)]]) out.push(...p, ...q); }

// ---------------------------------------------------------------- shaders
const VERTEX = `
uniform mat3 uTurn, uPart; uniform vec3 uShift, uPartShift; uniform vec2 uZoom; uniform float uDepth, uMove; uniform uint uBase; uniform highp sampler2D uState;
vec3 world(vec3 p, vec3 m, vec3 d) { return uPart * (p + uMove * m + d) + uPartShift; }
vec4 screen(vec3 w) { vec3 p = uTurn * w; return vec4((p.xy + uShift.xy) * uZoom, -p.z * uDepth, 1.0); }
vec4 state(uint id) { return texelFetch(uState, ivec2(int(id % 1024u), int(id / 1024u)), 0); }`;
const PIXEL = `
uniform bool uPick, uClip; uniform vec4 uPlane; uniform uvec3 uMarked;
vec4 number(uint k) { return vec4(uvec4(k, k >> 8, k >> 16, k >> 24) & 255u) / 255.0; }`;
const FACE_V = `#version 300 es
precision highp float;
layout(location=0) in vec3 aPos; layout(location=1) in vec3 aNormal; layout(location=2) in uint aId; layout(location=3) in vec3 aMove; layout(location=4) in vec3 aRate; layout(location=5) in float aValue;
${VERTEX}
out vec3 vNormal, vColor, vWorld; out float vValue; flat out uint vId; flat out float vFlag;
void main() { vec4 s = state(aId); vec3 w = world(aPos, aMove, aRate); int f = int(s.a * 255.0 + 0.5); vFlag = float(f & 2); vColor = s.rgb; vNormal = uTurn * (uPart * aNormal); vWorld = w; vValue = aValue; vId = uBase + aId + 1u;
  gl_Position = (f & 1) != 0 ? vec4(0.0, 0.0, 9.0, 1.0) : screen(w); }`;
const FACE_F = `#version 300 es
precision highp float; precision highp int;
in vec3 vNormal, vColor, vWorld; in float vValue; flat in uint vId; flat in float vFlag; out vec4 color;
${PIXEL}
uniform bool uField, uOutline, uFlat; uniform float uAlpha, uBands; uniform vec2 uRange; uniform vec3 uPaper, uInk; uniform sampler2D uRamp;
void main() {
  if (uClip && dot(vWorld, uPlane.xyz) > uPlane.w) discard;
  if (uPick) { color = number(vId); return; }
  vec3 n = normalize(vNormal); float d = abs(dot(n, normalize(vec3(0.25, 0.35, 1.0)))), z = abs(n.z), edge = fwidth(z); vec3 c = vColor;
  if (uField) { float t = clamp((vValue - uRange.x) / max(uRange.y - uRange.x, 1e-30), 0.0, 1.0); if (uBands > 0.0) t = (min(floor(t * uBands), uBands - 1.0) + 0.5) / uBands; c = texture(uRamp, vec2(t, 0.5)).rgb * (0.72 + 0.28 * d); }
  else if (uFlat) c = uPaper; else c *= 0.42 + 0.62 * d;
  if (vId == uMarked.x) c = mix(c, vec3(1.0, 0.65, 0.1), 0.4); if (vId == uMarked.y || vId == uMarked.z) c = mix(c, vec3(1.0, 0.5, 0.0), 0.6); if (vFlag > 1.0) c = mix(c, vec3(0.1, 0.62, 0.55), 0.55);
  if (uOutline && z < 1.3 * edge) c = mix(uInk, c, smoothstep(0.7, 1.3, z / max(edge, 1e-9)));
  color = vec4(c, uAlpha); }`;
// a segment is a strip of four corners, as wide as uWidth pixels, a little nearer to the eye than the surface
const LINE_V = `#version 300 es
precision highp float;
layout(location=0) in vec3 aPos; layout(location=1) in vec3 aEnd; layout(location=2) in uint aId; layout(location=3) in vec3 aMove; layout(location=4) in vec3 aRate; layout(location=5) in float aValue; layout(location=6) in vec3 aMoveEnd; layout(location=7) in vec3 aRateEnd; layout(location=8) in float aValueEnd;
${VERTEX}
uniform vec2 uSize; uniform float uWidth, uNear; uniform bool uPlain; uniform vec3 uInk;
out vec3 vWorld, vColor; out float vValue; flat out uint vId; flat out float vFlag, vAxis;
void main() { bool end = gl_VertexID > 1; float side = (gl_VertexID & 1) == 0 ? -1.0 : 1.0; vec4 s = uPlain ? vec4(uInk, 0.0) : state(aId); int f = int(s.a * 255.0 + 0.5); vFlag = float(f & 2);
  vec3 a = world(aPos, aMove, aRate), b = world(aEnd, aMoveEnd, aRateEnd); vec4 p = screen(a), q = screen(b); vec2 d = (q.xy - p.xy) * uSize; float l = length(d); d = l > 1e-6 ? d / l : vec2(1.0, 0.0);
  vWorld = end ? b : a; vValue = end ? aValueEnd : aValue; vId = uBase + aId + 1u; vColor = all(lessThan(s.rgb, vec3(0.16))) ? uInk : s.rgb; vAxis = abs(d.x) > abs(d.y) ? 0.0 : 1.0; vec4 r = end ? q : p;
  r.xy += (vec2(-d.y, d.x) * side + (end ? d : -d) * 0.5) * uWidth / uSize; r.z -= uNear; gl_Position = (f & 1) != 0 ? vec4(0.0, 0.0, 9.0, 1.0) : r; }`;
const LINE_F = `#version 300 es
precision highp float; precision highp int;
in vec3 vWorld, vColor; in float vValue; flat in uint vId; flat in float vFlag, vAxis; out vec4 color;
${PIXEL}
uniform bool uField, uDash; uniform float uAlpha; uniform vec2 uRange; uniform sampler2D uRamp;
void main() { if (uClip && dot(vWorld, uPlane.xyz) > uPlane.w) discard; if (uPick) { color = number(vId); return; }
  if (uDash && mod(vAxis < 0.5 ? gl_FragCoord.x : gl_FragCoord.y, 9.0) > 4.5) discard;
  vec3 c = uField ? texture(uRamp, vec2(clamp((vValue - uRange.x) / max(uRange.y - uRange.x, 1e-30), 0.0, 1.0), 0.5)).rgb : vColor;
  if (vId == uMarked.x || vId == uMarked.y || vId == uMarked.z) c = vec3(0.93, 0.33, 0.0); else if (vFlag > 1.0) c = vec3(0.0, 0.55, 0.48); color = vec4(c, uAlpha); }`;
const CAP_V = `#version 300 es
precision highp float; uniform mat3 uTurn; uniform vec3 uShift, uAt, uSideA, uSideB; uniform vec2 uZoom; uniform float uDepth;
void main() { vec2 q = vec2(gl_VertexID & 1, gl_VertexID >> 1) * 2.0 - 1.0; vec3 p = uTurn * (uAt + q.x * uSideA + q.y * uSideB); gl_Position = vec4((p.xy + uShift.xy) * uZoom, -p.z * uDepth, 1.0); }`;
const CAP_F = `#version 300 es
precision highp float; uniform vec3 uColor; uniform float uRatio; out vec4 color;
void main() { float h = mod(gl_FragCoord.x + gl_FragCoord.y, 9.0 * uRatio); color = vec4(uColor * (h < 1.3 * uRatio ? 0.55 : 0.88), 1.0); }`;

const look = (eye, up) => { const z = unit(eye), x = unit(cross(up, z)); return [x, cross(z, x), z]; };
const VIEWS = {iso: look([1, -1.3, 0.9], [0, 0, 1]), "+x": look([1, 0, 0], [0, 0, 1]), "-x": look([-1, 0, 0], [0, 0, 1]), "+y": look([0, 1, 0], [0, 0, 1]), "-y": look([0, -1, 0], [0, 0, 1]), "+z": look([0, 0, 1], [0, 1, 0]), "-z": look([0, 0, -1], [0, 1, 0])};
const MODES = {shaded: "Shaded", hidden: "Shaded, hidden edges dashed", lines: "Hidden lines", glass: "See-through", wire: "Edges only"};
const NOGL = "This view needs WebGL 2, which the browser does not offer.", SIGNED = [[14, 61, 126], [35, 112, 205], [106, 171, 241], [239, 239, 239], [238, 140, 134], [203, 49, 50], [126, 23, 23]];

/** Element with properties and children; text is always set as text. */
function make(tag, props = {}, ...kids) {
  const e = document.createElement(tag); for (const k in props) { const v = props[k]; if (v === undefined || v === null) continue; if (k === "text") e.textContent = v; else if (k.startsWith("on")) e.addEventListener(k.slice(2), v); else if (k in e && k !== "list" && k !== "role") e[k] = v; else e.setAttribute(k, v); }
  for (const c of kids) if (c) e.append(c); return e; }

// ---------------------------------------------------------------- the viewer
class Viewer {
  /** root: element to fill. options: panel (open at first), measure(a, b): promise of further rows, change(name, value): a slider of a parameter was moved, build: {text, run, ready()} a button for the exact shape while the surface is only moved to first order, reset(): the sliders went back, live: the caller rebuilds the model for new values. */
  constructor(root, scene, options = {}) {
    this.root = root; this.options = options; this.R = VIEWS.iso; this.shift = [0, 0]; this.zoom = 1; this.mode = "shaded"; this.hover = 0; this.picked = []; this.down = new Map(); this.theme = options.theme || "auto"; this.quality = 1; this.section = {on: false, axis: "x", at: 0, flip: false, normal: [1, 0, 0]}; this.explode = 0; this.bands = 0; this.shown = {}; this.hiddenParts = new Set(); this.hiddenFaces = new Set(); this.values = {}; this.much = 0; this.motion = null; this.normalOnly = true; this.stale = true; this.asked = false; this.layers = []; this.buffers = []; this.tagged = null;
    root.classList.add("scv"); this.canvas = make("canvas", {tabIndex: 0, role: "application", "aria-label": "Three-dimensional view. Arrow keys turn, with shift they move, plus and minus zoom, 0 fits, 1 to 7 choose a view."});
    this.tip = make("div", {className: "scv-tip", hidden: true}); this.legend = make("div", {className: "scv-legend", hidden: true}); this.noteBox = make("div", {className: "scv-note"}); this.live = make("div", {className: "scv-live", role: "status", "aria-live": "polite"});
    this.bar = make("div", {className: "scv-bar", role: "toolbar", "aria-label": "View"}); this.panel = make("div", {className: "scv-panel", role: "region", "aria-label": "Properties of the view"}); this.stage = make("div", {className: "scv-stage"}, this.canvas, this.legend, this.noteBox, this.tip, this.bar); root.replaceChildren(this.stage, this.panel, this.live);
    this.panel.hidden = !options.panel; this.events(); const gl = this.gl = this.canvas.getContext("webgl2", {antialias: true, stencil: true, alpha: false, powerPreference: "high-performance"});
    if (!gl) { this.noteBox.textContent = NOGL; this.noteBox.setAttribute("role", "alert"); }
    this.canvas.addEventListener("webglcontextlost", e => { e.preventDefault(); this.lost = true; }); this.canvas.addEventListener("webglcontextrestored", () => { this.lost = false; this.start(); this.upload(); this.ask(true); });
    if (gl) this.start(); this.watch = new ResizeObserver(() => this.ask(true)); this.watch.observe(this.stage); this.scheme = matchMedia("(prefers-color-scheme: dark)"); this.onScheme = () => this.colours(); this.scheme.addEventListener("change", this.onScheme); this.colours(); if (scene) this.load(scene); }

  // -- scene
  /** Show a decoded scene. keep: camera, section, sliders and mode stay, for a model that was rebuilt; while a slider is held, the controls stay as they are. */
  load(S, keep = false) {
    const old = this.S, values = this.values; keep = keep && !!old;
    if (keep) { const d = sub(S.mid, old.mid).map(x => x / S.radius), q = old.radius / S.radius, s = this.section; this.shift = [0, 1].map(i => dot(this.R[i], d) + this.shift[i] * q); this.zoom /= q; s.at = s.at * q - dot(s.normal, d); }
    this.S = S; this.active = S.fields.length ? 0 : -1; this.range = S.fields.length ? S.fields[0].range.slice() : null; this.much = S.move ? S.move.scale : 0; this.picked = []; this.hover = 0; this.tagged = null; this.hiddenFaces.clear(); this.values = Object.fromEntries(S.params.map(p => [" " + p.name, keep && (" " + p.name) in values ? values[" " + p.name] : p.value])); if (!keep || !S.params.some(p => p.name === this.motion)) this.motion = null; this.halt();
    const r = S.radius, turn = (M, x) => turnBy(M, x);
    this.parts = S.parts.map(p => { const c = apply(p.at, S.bodies[p.body].mid); return {...p, T: c.map((x, i) => (x - S.mid[i]) / r), away: c.map((x, i) => (x - S.mid[i]) / r)}; });
    if (this.parts.length > 1) { const m = [0, 1, 2].map(i => this.parts.reduce((a, p) => a + p.T[i], 0) / this.parts.length); for (const p of this.parts) p.away = sub(p.T, m); }
    this.shown = Object.fromEntries([...new Set(S.layers.map(l => l.name))].map(n => [n, keep && n in this.shown ? this.shown[n] : true])); if (!keep) { this.hiddenParts.clear(); this.explode = 0; this.section.on = false; this.section.at = 0; this.R = VIEWS[S.view] || VIEWS.iso; this.shift = [0, 0]; this.zoom = 1; } this.reach();
    this.noteBox.textContent = this.gl ? S.note : `${NOGL} ${S.note}`; this.upload(); if (keep && this.held) this.late = true; else this.controls(); this.colours(); if (!keep) this.say(`${S.name || "Model"} opened: ${this.count()}`); }
  count() { const S = this.S, f = new Array(S.bodies.length).fill(0), e = f.slice(); for (const l of S.layers) if (l.id !== null) (l.triangles ? f : e)[l.body] += l.count.length; let a = 0, b = 0; for (const p of S.parts) { a += f[p.body]; b += e[p.body]; } return `${S.parts.length > 1 ? S.parts.length + " parts, " : ""}${a} face${a === 1 ? "" : "s"}, ${b} edge${b === 1 ? "" : "s"}`; }
  triangles() { let n = 0; const per = new Array(this.S.bodies.length).fill(0); for (const l of this.gl ? this.layers : this.S.layers) if (l.triangles) per[l.body] += l.t.length / 3; for (const p of this.S.parts) n += per[p.body]; return n; }
  reach() { const away = Math.max(0, ...this.parts.map(p => len(p.away))); this.depth = 0.9 / (1.6 + 2 * this.explode * away + (this.S.move ? 1 : 0)); }

  // -- WebGL
  start() {
    const gl = this.gl, build = (v, f) => { const p = gl.createProgram(); for (const [t, s] of [[gl.VERTEX_SHADER, v], [gl.FRAGMENT_SHADER, f]]) { const h = gl.createShader(t); gl.shaderSource(h, s); gl.compileShader(h); if (!gl.getShaderParameter(h, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error(gl.getShaderInfoLog(h)); gl.attachShader(p, h); } gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS) && !gl.isContextLost()) throw new Error(gl.getProgramInfoLog(p)); const u = {}; for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) { const n = gl.getActiveUniform(p, i).name; u[n] = gl.getUniformLocation(p, n); } return {p, u}; };
    this.face = build(FACE_V, FACE_F); this.line = build(LINE_V, LINE_F); this.cap = build(CAP_V, CAP_F); this.empty = gl.createVertexArray(); gl.vertexAttribI4ui(2, 0, 0, 0, 0); this.ramp = gl.createTexture(); this.stateTexture = gl.createTexture(); this.frame = gl.createFramebuffer(); this.image = gl.createTexture(); this.imageDepth = gl.createRenderbuffer(); this.buffers = []; this.layers = []; }
  put(a, target = this.gl.ARRAY_BUFFER) { const gl = this.gl, b = gl.createBuffer(); gl.bindBuffer(target, b); gl.bufferData(target, a, gl.STATIC_DRAW); this.buffers.push(b); return b; }
  upload() {
    const gl = this.gl, S = this.S; if (!gl || !S || gl.isContextLost()) return; for (const l of this.layers) gl.deleteVertexArray(l.vao); for (const b of this.buffers) gl.deleteBuffer(b); this.buffers = []; this.arrows = null;
    this.layers = refine(S, this.active >= 0 ? S.fields[this.active].value : null); this.of = S.bodies.map(() => []); for (const l of this.layers) { this.buffer(l); this.of[l.body].push(l); } this.states(); this.rampOf(); this.motionChanged(); this.stale = true; }
  attribute(at, b, n, type, stride = 0, offset = 0, norm = false, each = 0) { const gl = this.gl; gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.enableVertexAttribArray(at); if (type === gl.UNSIGNED_INT) gl.vertexAttribIPointer(at, n, type, stride, offset); else gl.vertexAttribPointer(at, n, type, norm, stride, offset); gl.vertexAttribDivisor(at, each); }
  /** Numbers of the entities per point of a face, or per segment. */
  owners(l) { const k = l.triangles ? 3 : 1, r = new Uint32Array(l.triangles ? l.x.length / 3 : l.t.length / 2), first = l.id === null ? 0 : l.id; let i = 0; l.count.forEach((c, e) => { if (l.triangles) for (const end = i + k * c; i < end; i++) r[l.t[i]] = first + e; else for (const end = i + c; i < end; i++) r[i] = first + e; }); return r; }
  pairs(a, t, n) { const r = new Float32Array(n * t.length); for (let i = 0; i < t.length; i++) for (let j = 0; j < n; j++) r[n * i + j] = a[n * t[i] + j]; return r; }
  buffer(l) {
    const gl = this.gl, F = gl.FLOAT; l.vao = gl.createVertexArray(); gl.bindVertexArray(l.vao);
    if (l.triangles) { const n = l.x.length / 3, N = l.n || this.normals(l), q = new Int16Array(4 * n); for (let i = 0; i < n; i++) for (let j = 0; j < 3; j++) q[4 * i + j] = Math.max(-1, Math.min(1, N[3 * i + j])) * 32767; l.n = N;
      this.attribute(0, this.put(l.x), 3, F); this.attribute(1, this.put(q), 3, gl.SHORT, 8, 0, true); this.attribute(2, this.put(this.owners(l)), 1, gl.UNSIGNED_INT); if (l.u) this.attribute(3, this.put(l.u), 3, F); if (l.v) this.attribute(5, this.put(l.v), 1, F); this.put(l.t, gl.ELEMENT_ARRAY_BUFFER); }
    else { const two = (a, at, end, n) => { const b = this.put(this.pairs(a, l.t, n)); this.attribute(at, b, n, F, 8 * n, 0, false, 1); this.attribute(end, b, n, F, 8 * n, 4 * n, false, 1); }; two(l.x, 0, 1, 3); this.attribute(2, this.put(this.owners(l)), 1, gl.UNSIGNED_INT, 0, 0, false, 1); if (l.u) two(l.u, 3, 6, 3); if (l.v) two(l.v, 5, 8, 1); }
    l.rate = null; gl.bindVertexArray(null); }
  normals(l) { const N = new Float32Array(l.x.length), T = l.t, X = l.x; for (let i = 0; i < T.length; i += 3) { const [a, b, c] = [3 * T[i], 3 * T[i + 1], 3 * T[i + 2]], n = cross([X[b] - X[a], X[b + 1] - X[a + 1], X[b + 2] - X[a + 2]], [X[c] - X[a], X[c + 1] - X[a + 1], X[c + 2] - X[a + 2]]); for (const p of [a, b, c]) for (let j = 0; j < 3; j++) N[p + j] += n[j]; } for (let i = 0; i < N.length; i += 3) { const n = Math.hypot(N[i], N[i + 1], N[i + 2]) || 1; N[i] /= n; N[i + 1] /= n; N[i + 2] /= n; } return N; }
  /** Part of the vectors d along the normals. */
  along(l, d) { const r = new Float32Array(d.length), N = l.n; for (let i = 0; i < d.length; i += 3) { const s = d[i] * N[i] + d[i + 1] * N[i + 1] + d[i + 2] * N[i + 2]; for (let j = 0; j < 3; j++) r[i + j] = s * N[i + j]; } return r; }
  /** Colour and flags (1 hidden, 2 marked by a tag) of all entities, in a texture: a change costs nothing even in large models. */
  states() {
    const gl = this.gl, S = this.S; if (!gl || !S) return; const n = Math.max(1, S.labels.length, ...this.layers.map(l => l.count.length)), h = Math.ceil(n / 1024), a = new Uint8Array(4096 * h);
    for (const l of S.layers) { if (l.id === null) continue; l.count.forEach((_, e) => { const k = l.id + e; a.set(l.color[e], 4 * k); a[4 * k + 3] = (this.hiddenFaces.has(k) ? 1 : 0) | (this.tagged && this.tagged.has(k) ? 2 : 0); }); }
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.stateTexture); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, 1024, h, 0, gl.RGBA, gl.UNSIGNED_BYTE, a); for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.NEAREST], [gl.TEXTURE_MAG_FILTER, gl.NEAREST]]) gl.texParameteri(gl.TEXTURE_2D, k, v); gl.activeTexture(gl.TEXTURE0); this.ask(true); }
  /** The field that colours the surface: one of the scene, or the speed of the surface for a parameter. */
  field() { if (this.speed) return this.speed; return this.active >= 0 ? {...this.S.fields[this.active], range: this.range} : null; }
  rampOf() {
    const gl = this.gl, f = this.field(); if (gl && f) { const w = 256, a = new Uint8Array(4 * w), s = f.ramp; for (let i = 0; i < w; i++) { const x = i / (w - 1) * (s.length - 1), j = Math.min(s.length - 2, Math.floor(x)); for (let k = 0; k < 3; k++) a[4 * i + k] = s[j][k] + (x - j) * (s[j + 1][k] - s[j][k]); a[4 * i + 3] = 255; }
      gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.ramp); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, w, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, a); for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v); }
    this.legend.hidden = !f; if (!f) return; const css = this.bands ? Array.from({length: this.bands}, (_, i) => { const c = this.rampAt(f.ramp, (i + 0.5) / this.bands); return `rgb(${c}) ${100 * i / this.bands}% ${100 * (i + 1) / this.bands}%`; }) : f.ramp.map(c => `rgb(${c})`), strip = make("i"); strip.style.background = `linear-gradient(to top, ${css})`; const [lo, hi] = f.range, k = this.bands && this.bands < 9 ? this.bands : 4;
    this.legend.replaceChildren(make("b", {text: f.name}), make("div", {}, strip, make("div", {className: "scv-ticks"}, ...ticks(lo, hi, k).map(t => make("span", {text: t}))))); this.legend.setAttribute("role", "img"); this.legend.setAttribute("aria-label", `Colours of ${f.name}, ${hi > lo ? `from ${ticks(lo, hi, k)[k]} to ${ticks(lo, hi, k)[0]}` : `everywhere ${ticks(lo, hi, k)[0]}`}`); }
  rampAt(s, x) { x *= s.length - 1; const j = Math.min(s.length - 2, Math.floor(x)); return s[j].map((c, k) => Math.round(c + (x - j) * (s[j + 1][k] - c))); }

  // -- parameters: motion of the surface to first order
  changed() { return this.S.params.filter(p => this.values[" " + p.name] !== p.value); }
  motionChanged() {
    const gl = this.gl, S = this.S; if (!gl || !S) return; const moved = this.changed(), p = this.motion === null ? null : " " + this.motion; let top = 0, speed = 0; this.speed = null;
    for (const l of this.layers) { const on = moved.filter(q => l.d[" " + q.name]); gl.bindVertexArray(l.vao); if (!on.length) { if (l.rate) { gl.disableVertexAttribArray(4); gl.disableVertexAttribArray(7); l.rate = null; } } else { const r = new Float32Array(l.x.length); for (const q of on) { const a = l.d[" " + q.name], s = this.values[" " + q.name] - q.value; for (let i = 0; i < r.length; i++) r[i] += s * a[i]; } l.rate = r; if (!l.rateBuffer) { l.rateBuffer = gl.createBuffer(); this.buffers.push(l.rateBuffer); } gl.bindBuffer(gl.ARRAY_BUFFER, l.rateBuffer); gl.bufferData(gl.ARRAY_BUFFER, l.triangles ? r : this.pairs(r, l.t, 3), gl.DYNAMIC_DRAW); if (l.triangles) this.attribute(4, l.rateBuffer, 3, gl.FLOAT); else { this.attribute(4, l.rateBuffer, 3, gl.FLOAT, 24, 0, false, 1); this.attribute(7, l.rateBuffer, 3, gl.FLOAT, 24, 12, false, 1); } } }
    gl.bindVertexArray(null); if (this.arrows) { for (const a of this.arrows) { gl.deleteVertexArray(a.vao); gl.deleteBuffer(a.b); } } this.arrows = null; const faces = this.layers.filter(l => l.triangles && p && l.d[p]);
    if (faces.length) { const S2 = faces.map(l => ({l, s: spread(l, this.normalOnly ? this.along(l, l.d[p]) : l.d[p], Math.max(30, Math.round(200 / faces.length)))}));
      for (const l of faces) { const a = l.d[p], v = new Float32Array(a.length / 3); for (let i = 0; i < v.length; i++) { v[i] = a[3 * i] * l.n[3 * i] + a[3 * i + 1] * l.n[3 * i + 1] + a[3 * i + 2] * l.n[3 * i + 2]; speed = Math.max(speed, Math.abs(v[i])); } l.speed = v; gl.bindVertexArray(l.vao); if (!l.speedBuffer) { l.speedBuffer = gl.createBuffer(); this.buffers.push(l.speedBuffer); } gl.bindBuffer(gl.ARRAY_BUFFER, l.speedBuffer); gl.bufferData(gl.ARRAY_BUFFER, v, gl.STATIC_DRAW); this.attribute(5, l.speedBuffer, 1, gl.FLOAT); gl.bindVertexArray(null); }
      for (const q of S2) for (const a of q.s) { top = Math.max(top, len(a.d)); }
      this.arrows = S2.map(q => { const o = []; for (const a of q.s) { const n = len(a.d); if (n > 1e-4 * top) arrow(a.x, a.d.map(x => x * 0.16 / top), o); } const b = gl.createBuffer(), vao = gl.createVertexArray(); gl.bindVertexArray(vao); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(o), gl.STATIC_DRAW); this.attribute(0, b, 3, gl.FLOAT, 24, 0, false, 1); this.attribute(1, b, 3, gl.FLOAT, 24, 12, false, 1); gl.bindVertexArray(null); return {vao, b, n: o.length / 6, body: q.l.body}; });
      const s = speed * S.radius; this.speed = {name: `normal speed of the surface for ${this.motion}`, range: [-s || -1, s || 1], ramp: SIGNED, scale: S.radius}; }
    else for (const l of this.layers) if (l.speed) { l.speed = null; gl.bindVertexArray(l.vao); if (l.v) this.attribute(5, this.put(l.v), 1, gl.FLOAT); else gl.disableVertexAttribArray(5); gl.bindVertexArray(null); }
    this.rampOf(); this.ask(true); }

  // -- drawing
  ratio() { return (window.devicePixelRatio || 1) * this.quality; }
  scale(w = this.canvas.clientWidth, h = this.canvas.clientHeight) { const s = 0.9 * this.zoom; return w > h ? [s * h / w, s] : [s, s * w / h]; }
  plane() { const s = this.section, n = s.normal.map(x => s.flip ? -x : x), at = s.flip ? -s.at : s.at; return [...n, at]; }
  sizeOf() { const c = this.canvas, w = Math.round(c.clientWidth * this.ratio()), h = Math.round(c.clientHeight * this.ratio()); if (c.width !== w || c.height !== h) { c.width = w; c.height = h; this.stale = true; } return w && h; }
  common(P, pick, w, h) {
    const gl = this.gl, R = this.R; gl.useProgram(P.p); gl.uniformMatrix3fv(P.u.uTurn, false, [0, 1, 2].flatMap(j => R.map(r => r[j]))); gl.uniform3f(P.u.uShift, this.shift[0], this.shift[1], 0); gl.uniform2f(P.u.uZoom, ...this.scale(w, h)); gl.uniform1f(P.u.uDepth, this.depth); if (P === this.cap) return;
    gl.uniform1f(P.u.uMove, this.much); gl.uniform1i(P.u.uState, 1); gl.uniform1i(P.u.uRamp, 0); gl.uniform1i(P.u.uPick, pick); gl.uniform1i(P.u.uClip, this.section.on); gl.uniform4f(P.u.uPlane, ...this.plane()); const two = this.picked.filter(p => p.kind !== "vertex").map(p => p.code); gl.uniform3ui(P.u.uMarked, this.hover, two[0] || 0, two[1] || 0); }
  placed(P, p, i) { const gl = this.gl, M = p.at, T = add(p.T, p.away, this.explode); gl.uniformMatrix3fv(P.u.uPart, false, [M[0], M[4], M[8], M[1], M[5], M[9], M[2], M[6], M[10]]); gl.uniform3f(P.u.uPartShift, ...T); gl.uniform1ui(P.u.uBase, i * (this.S.labels.length + 1)); }
  each(f) { this.parts.forEach((p, i) => { if (!this.hiddenParts.has(i)) f(p, i); }); }
  faces(pick, w, h, alpha = 1) {
    const gl = this.gl, P = this.face, f = !pick && this.field(); this.common(P, pick, w, h); gl.uniform1i(P.u.uFlat, this.mode === "lines"); gl.uniform1i(P.u.uOutline, this.mode !== "glass" && this.shown.edges !== false); gl.uniform1f(P.u.uAlpha, alpha); gl.uniform1f(P.u.uBands, this.bands); gl.uniform3f(P.u.uPaper, ...this.paper); gl.uniform3f(P.u.uInk, ...this.ink); if (f) gl.uniform2f(P.u.uRange, f.range[0] / (f.scale || 1), f.range[1] / (f.scale || 1));
    this.each((p, i) => { this.placed(P, p, i); for (const l of this.of[p.body]) if (l.triangles && this.shown[l.name] && (!pick || l.id !== null)) { gl.uniform1i(P.u.uField, !!f && this.mode !== "lines" && !!(this.speed ? l.speed : l.v)); gl.bindVertexArray(l.vao); gl.drawElements(gl.TRIANGLES, l.t.length, gl.UNSIGNED_INT, 0); } }); }
  lines(pick, w, h, dash = false) {
    const gl = this.gl, P = this.line, r = pick ? 1 : this.ratio(), f = !pick && !this.speed && this.field(); this.common(P, pick, w, h); gl.uniform2f(P.u.uSize, w, h); gl.uniform1f(P.u.uNear, 2.2 * this.depth / (0.45 * this.zoom * Math.min(w, h)) + 2e-6); gl.uniform1i(P.u.uDash, dash); gl.uniform1f(P.u.uAlpha, dash ? 0.45 : 1); if (f) gl.uniform2f(P.u.uRange, ...f.range);
    this.each((p, i) => { this.placed(P, p, i); for (const l of this.of[p.body]) { if (l.triangles || !this.shown[l.name] || (pick && l.id === null) || (dash && l.id === null)) continue; const c = l.color[0].map(x => x / 255), thin = l.name === "elements"; gl.uniform1i(P.u.uPlain, l.id === null && l.name !== "edges"); gl.uniform3f(P.u.uInk, ...(thin ? this.thin : l.id === null && l.name !== "edges" ? c : this.ink)); gl.uniform1f(P.u.uWidth, pick ? 1.5 : r * (thin ? 0.55 : l.name === "vectors" ? 0.8 : 0.8)); gl.uniform1i(P.u.uField, !!f && !!l.v); gl.bindVertexArray(l.vao); gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, l.t.length / 2); } }); }
  /** Arrows of the motion; an arrow that goes into the material is seen through the surface, but fainter. */
  drawArrows(w, h) {
    const gl = this.gl, P = this.line; if (!this.arrows) return; this.common(P, false, w, h); gl.uniform2f(P.u.uSize, w, h); gl.uniform1f(P.u.uNear, 0); gl.uniform1i(P.u.uDash, false); gl.uniform1i(P.u.uPlain, true); gl.uniform1i(P.u.uField, false); gl.uniform3f(P.u.uInk, 0.85, 0.35, 0.05); gl.uniform1f(P.u.uWidth, 1.3 * this.ratio()); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.depthMask(false);
    for (const [side, alpha] of [[gl.GREATER, 0.4], [gl.LEQUAL, 1]]) { gl.depthFunc(side); gl.uniform1f(P.u.uAlpha, alpha); this.each((p, i) => { this.placed(P, p, i); for (const a of this.arrows) if (a.body === p.body && a.n) { gl.bindVertexArray(a.vao); gl.vertexAttrib3f(4, 0, 0, 0); gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, a.n); } }); } gl.depthMask(true); gl.disable(gl.BLEND); }
  /** Caps: inside a closed part a ray that starts on the plane meets one more back face than front faces. The count is made in the stencil buffer, part by part, so that every part gets its colour. */
  caps(w, h) {
    const gl = this.gl, C = this.cap, n = this.plane(), a = unit(cross(n, Math.abs(n[0]) < 0.6 ? [1, 0, 0] : [0, 1, 0])), b = cross(n, a), size = 3 + 2 * this.explode; gl.enable(gl.STENCIL_TEST);
    this.each((p, i) => { if (!this.S.bodies[p.body].closed) return; gl.clear(gl.STENCIL_BUFFER_BIT); gl.colorMask(false, false, false, false); gl.depthMask(false); gl.disable(gl.DEPTH_TEST); gl.stencilFunc(gl.ALWAYS, 0, 255); gl.stencilOpSeparate(gl.FRONT, gl.KEEP, gl.KEEP, gl.DECR_WRAP); gl.stencilOpSeparate(gl.BACK, gl.KEEP, gl.KEEP, gl.INCR_WRAP);
      const P = this.face; this.common(P, true, w, h); this.placed(P, p, i); let color = null; for (const l of this.of[p.body]) if (l.triangles) { color = color || l.color[0]; gl.bindVertexArray(l.vao); gl.drawElements(gl.TRIANGLES, l.t.length, gl.UNSIGNED_INT, 0); }
      gl.colorMask(true, true, true, true); gl.depthMask(true); gl.enable(gl.DEPTH_TEST); gl.stencilFunc(gl.NOTEQUAL, 0, 255); gl.stencilOp(gl.KEEP, gl.KEEP, gl.KEEP); this.common(C, false, w, h); gl.uniform3f(C.u.uAt, n[0] * n[3], n[1] * n[3], n[2] * n[3]); gl.uniform3f(C.u.uSideA, ...a.map(x => x * size)); gl.uniform3f(C.u.uSideB, ...b.map(x => x * size)); gl.uniform3f(C.u.uColor, ...(color || [180, 180, 180]).map(x => x / 255)); gl.uniform1f(C.u.uRatio, this.ratio()); gl.bindVertexArray(this.empty); gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4); }); gl.disable(gl.STENCIL_TEST); }
  render(w = this.canvas.width, h = this.canvas.height, clear = [...this.back, 1]) {
    const gl = this.gl, m = this.mode; gl.viewport(0, 0, w, h); gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL); gl.depthMask(true); gl.colorMask(true, true, true, true); gl.disable(gl.BLEND); gl.clearColor(...clear); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT | gl.STENCIL_BUFFER_BIT); gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.stateTexture); gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.ramp);
    if (m === "glass") { this.lines(false, w, h); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.depthMask(false); this.faces(false, w, h, 0.28); gl.depthMask(true); gl.disable(gl.BLEND); }
    else if (m === "wire") this.lines(false, w, h);
    else { this.faces(false, w, h); if (this.section.on) this.caps(w, h); if (m === "hidden" || m === "lines") { gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.depthFunc(gl.GREATER); gl.depthMask(false); this.lines(false, w, h, true); gl.depthMask(true); gl.depthFunc(gl.LEQUAL); gl.disable(gl.BLEND); } this.lines(false, w, h); }
    this.drawArrows(w, h); gl.bindVertexArray(null); }
  ask(moved) { if (moved) this.stale = true; if (!this.asked) { this.asked = true; requestAnimationFrame(t => { this.asked = false; if (this.lost || !this.gl || !this.S || this.gone) return; this.pace(t); if (this.sizeOf()) { this.render(); this.marks(); } }); } }
  /** Slow frames while the model turns lower the number of pixels; at rest the picture is drawn sharp again. */
  pace(t) { if (this.moving) { const d = t - (this.before || t); if (d > 0 && d < 500) { this.mean = this.mean === undefined ? d : 0.7 * this.mean + 0.3 * d; if (this.mean > 45 && this.quality > 0.4) { this.quality = Math.max(0.35, this.quality * 0.75); this.mean = undefined; } } this.before = t; clearTimeout(this.rest); this.rest = setTimeout(() => { this.moving = false; this.before = 0; this.mean = undefined; if (this.quality !== 1) { this.quality = 1; this.ask(true); } }, 180); } }

  // -- picking
  target(w, h) { const gl = this.gl; gl.activeTexture(gl.TEXTURE2); gl.bindTexture(gl.TEXTURE_2D, this.image); if (this.imageSize !== `${w} ${h}`) { gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, w, h, 0, gl.RGBA, gl.UNSIGNED_BYTE, null); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST); gl.bindRenderbuffer(gl.RENDERBUFFER, this.imageDepth); gl.renderbufferStorage(gl.RENDERBUFFER, gl.DEPTH_COMPONENT24, w, h); this.imageSize = `${w} ${h}`; } gl.activeTexture(gl.TEXTURE0); gl.bindFramebuffer(gl.FRAMEBUFFER, this.frame); gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.image, 0); gl.framebufferRenderbuffer(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.RENDERBUFFER, this.imageDepth); }
  /** Number of the entity at a place in the canvas, 0 if there is none. The numbers are drawn once per view into a hidden image; the nearest edge within 5 pixels goes before the face. */
  pickAt(x, y) {
    const gl = this.gl, w = this.canvas.clientWidth, h = this.canvas.clientHeight; if (!gl || this.lost || !this.S || !w || !h) return 0; this.target(w, h);
    if (this.stale) { gl.viewport(0, 0, w, h); gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL); gl.depthMask(true); gl.disable(gl.BLEND); gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT); gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.stateTexture); gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.ramp); if (this.mode !== "wire") this.faces(true, w, h); this.lines(true, w, h); gl.bindVertexArray(null); this.stale = false; }
    const r = 5, n = 2 * r + 1, a = new Uint8Array(4 * n * n); gl.readPixels(Math.round(x) - r, h - 1 - Math.round(y) - r, n, n, gl.RGBA, gl.UNSIGNED_BYTE, a); gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    const id = i => a[4 * i] + 256 * a[4 * i + 1] + 65536 * a[4 * i + 2] + 16777216 * a[4 * i + 3], edge = c => c && this.entity(c).e >= this.S.faces; let best = id(r * n + r), d = edge(best) ? 0 : 1e9;
    for (let i = 0; i < n * n; i++) { const q = id(i), z = (i % n - r) ** 2 + (Math.floor(i / n) - r) ** 2; if (z < d && z <= r * r && edge(q)) { best = q; d = z; } } return best; }
  entity(code) { const n = this.S.labels.length + 1; return {part: Math.floor((code - 1) / n), e: (code - 1) % n}; }
  code(part, e) { return part * (this.S.labels.length + 1) + e + 1; }
  /** Values of an entity where its part is placed. */
  describe(code) {
    const {part, e} = this.entity(code), p = this.parts[part], i = this.S.info[e], M = p.at, kind = e < this.S.faces ? "face" : "edge"; let info = null;
    if (i) { info = {...i}; for (const k of ["center", "point"]) if (i[k]) info[k] = apply(M, i[k]); for (const k of ["normal", "axis"]) if (i[k]) info[k] = turnBy(M, i[k]); if (i.ends) info.ends = i.ends.map(x => apply(M, x)); }
    return {kind, code, part, e, info, label: (p.name ? p.name + " \u00b7 " : "") + this.S.labels[e]}; }
  toScreen(X, part) { const p = this.parts[part], w = this.canvas.clientWidth, h = this.canvas.clientHeight, s = this.scale(), q = add(X.map((x, i) => (x - this.S.mid[i]) / this.S.radius), p.away, this.explode), v = this.R.map(r => dot(r, q)); return [((v[0] + this.shift[0]) * s[0] + 1) * w / 2, (1 - (v[1] + this.shift[1]) * s[1]) * h / 2, v[2]]; }
  /** The picked edge, or its end if the pointer is within 7 pixels of it. */
  thing(code, x, y) { const d = this.describe(code); if (d.info && d.info.ends && !this.changed().length) for (const X of d.info.ends) { const q = this.toScreen(X, d.part); if (Math.hypot(q[0] - x, q[1] - y) < 7) return {kind: "vertex", point: X, part: d.part, code, label: "vertex"}; } return d; }
  nodeAt(code, x, y) {
    const S = this.S, {part, e} = this.entity(code), w = this.canvas.clientWidth, h = this.canvas.clientHeight, s = this.scale(), p = this.parts[part]; if (!S.nodes) return -1; let best = -1, d = 1e9;
    for (const l of S.layers) { if (l.id === null || e < l.id || e >= l.id + l.count.length || l.body !== p.body) continue; const k = l.triangles ? 3 : 2; let i = 0; for (let j = 0; j < e - l.id; j++) i += k * l.count[j]; for (const end = i + k * l.count[e - l.id]; i < end; i++) { const t = 3 * l.t[i], c = [0, 1, 2].map(j => l.x[t + j] + (l.u ? this.much * l.u[t + j] : 0)), v = this.R.map(r => dot(r, c)), q = ((v[0] + this.shift[0]) * s[0] * w / 2 + w / 2 - x) ** 2 + (h / 2 - (v[1] + this.shift[1]) * s[1] * h / 2 - y) ** 2 - 1e-3 * v[2]; if (q < d) { d = q; best = l.offset + l.t[i]; } } } return best < S.nodes.number.length ? best : -1; }

  // -- pointer and keys
  turnView(dx, dy) { const a = Math.hypot(dx, dy); if (!a) return; const [x, y] = [dy / a, dx / a], c = Math.cos(a), s = Math.sin(a), t = 1 - c, Q = [[t * x * x + c, t * x * y, s * y], [t * x * y, t * y * y + c, -s * x], [-s * y, s * x, c]]; let R = Q.map(q => [0, 1, 2].map(j => q[0] * this.R[0][j] + q[1] * this.R[1][j] + q[2] * this.R[2][j])); const z = unit(R[2]), x2 = unit(cross(R[1], z)); this.R = [x2, cross(z, x2), z]; this.moving = true; this.ask(true); }
  moveView(dx, dy) { const s = this.scale(); this.shift = [this.shift[0] + 2 * dx / this.canvas.clientWidth / s[0], this.shift[1] - 2 * dy / this.canvas.clientHeight / s[1]]; this.moving = true; this.ask(true); }
  zoomAt(x, y, f) { const s = this.scale(), w = this.canvas.clientWidth, h = this.canvas.clientHeight, a = (2 * x / w - 1) / s[0], b = (1 - 2 * y / h) / s[1]; f = Math.min(1e4, Math.max(0.05, this.zoom * f)) / this.zoom; this.zoom *= f; this.shift = [this.shift[0] - a * (1 - 1 / f), this.shift[1] - b * (1 - 1 / f)]; this.moving = true; this.ask(true); }
  look(name) { this.R = VIEWS[name] || VIEWS.iso; this.fit(); this.say(`View ${name}`); }
  fit() { this.shift = [0, 0]; this.zoom = 1 / (1 + this.explode * Math.max(0, ...(this.parts || []).map(p => len(p.away)))); this.ask(true); }
  events() {
    const c = this.canvas; c.addEventListener("contextmenu", e => e.preventDefault()); c.addEventListener("pointerdown", e => { c.setPointerCapture(e.pointerId); this.down.set(e.pointerId, [e.offsetX, e.offsetY]); this.pressed = this.down.size === 1 && e.button === 0 ? [e.offsetX, e.offsetY] : null; this.tip.hidden = true; });
    c.addEventListener("pointerup", e => { this.down.delete(e.pointerId); if (this.pressed && this.S) { const [x, y] = this.pressed, k = this.pickAt(x, y); this.pick(k ? this.thing(k, x, y) : null, e.shiftKey || e.ctrlKey || e.metaKey || this.two); } this.pressed = null; }); c.addEventListener("pointercancel", e => { this.down.delete(e.pointerId); this.pressed = null; }); c.addEventListener("pointerleave", () => { this.tip.hidden = true; if (this.hover) { this.hover = 0; this.ask(false); } });
    c.addEventListener("pointermove", e => { if (!this.S) return; const p = [e.offsetX, e.offsetY], old = this.down.get(e.pointerId); if (!old) { if (e.pointerType !== "touch") this.point(...p); return; } if (this.pressed && Math.hypot(p[0] - this.pressed[0], p[1] - this.pressed[1]) < 4) return; this.pressed = null; const dx = p[0] - old[0], dy = p[1] - old[1];
      if (this.down.size > 1) { const o = [...this.down].find(q => q[0] !== e.pointerId)[1], l = q => Math.hypot(q[0] - o[0], q[1] - o[1]); this.moveView(dx / 2, dy / 2); this.zoomAt((p[0] + o[0]) / 2, (p[1] + o[1]) / 2, l(p) / Math.max(1, l(old))); } else if (e.shiftKey || e.buttons & 6) this.moveView(dx, dy); else this.turnView(dx * 0.01, dy * 0.01); this.down.set(e.pointerId, p); });
    c.addEventListener("wheel", e => { e.preventDefault(); if (this.S) this.zoomAt(e.offsetX, e.offsetY, Math.exp(-e.deltaY * (e.deltaMode ? 0.05 : 0.0015))); }, {passive: false});
    c.addEventListener("keydown", e => { if (!this.S || e.ctrlKey || e.metaKey || e.altKey) return; const s = {ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1]}[e.key], w = c.clientWidth / 2, h = c.clientHeight / 2; if (s) { if (e.shiftKey) this.moveView(30 * s[0], 30 * s[1]); else this.turnView(0.12 * s[0], 0.12 * s[1]); } else if (e.key === "+" || e.key === "=") this.zoomAt(w, h, 1.2); else if (e.key === "-") this.zoomAt(w, h, 1 / 1.2); else if (e.key === "0") this.fit(); else if (/^[1-7]$/.test(e.key)) this.look(Object.keys(VIEWS)[e.key - 1]); else if (e.key === "Escape") this.pick(null); else return; e.preventDefault(); }); }
  point(x, y) {
    const id = this.pickAt(x, y), t = this.tip, S = this.S; if (id !== this.hover) { this.hover = id; this.ask(false); } if (!id) { t.hidden = true; return; } const q = this.thing(id, x, y); let s = q.kind === "vertex" ? `vertex\n(${q.point.map(v => spot(v, S.radius)).join(", ")})` : q.label;
    if (S.nodes) { const n = this.nodeAt(id, x, y); if (n >= 0) { s += `\nnode ${S.nodes.number[n]} (${[0, 1, 2].map(k => spot(S.nodes.x[3 * n + k], S.radius)).join(", ")})`; if (this.active >= 0) s += `\n${S.fields[this.active].name}: ${number(S.fields[this.active].value[n])}`; } }
    t.textContent = s; t.hidden = false; t.style.left = Math.max(0, Math.min(x + 14, this.canvas.clientWidth - t.offsetWidth - 4)) + "px"; t.style.top = Math.max(0, Math.min(y + 14, this.canvas.clientHeight - t.offsetHeight - 4)) + "px"; }

  // -- selection and measuring
  pick(q, more = false) { if (!q) this.picked = []; else if (more && this.picked.length) this.picked = [this.picked[0], q]; else this.picked = [q]; this.selection(); this.ask(false); }
  selection() {
    const box = this.values_, S = this.S; if (!box) return; const P = this.picked, u = S.units, text = (v, kind) => (Array.isArray(v) ? "(" + v.map(x => spot(x, kind === "length" ? S.radius : 1)).join(", ") + ")" : number(v, 9)) + (kind === "degrees" ? "\u00b0" : u && kind === "length" ? " " + u : u && kind === "area" ? ` ${u}\u00b2` : ""), row = ([n, v, k]) => make("tr", {}, make("th", {text: n, scope: "row"}), make("td", {text: typeof v === "string" ? v : text(v, k)}));
    if (!P.length) { box.replaceChildren(make("p", {text: "Choose a face, an edge or the end of an edge. With shift, or with the button below, choose a second one for angles and distances."})); return; }
    const title = P.map(p => p.label.split("\n")[0]).join("  \u2194  "), rows = measure(...P), t = make("table", {}, ...rows.map(row)), kids = [make("p", {className: "scv-title", text: title})]; if (P.length === 1 && P[0].info && P[0].info.tags.length) kids.push(make("p", {text: "Tags: " + P[0].info.tags.join(", ")})); kids.push(t);
    if (this.changed().length && !this.options.live) kids.push(make("p", {text: "The values are those before the sliders were moved."})); if (!rows.length) kids.push(make("p", {text: P[0].info || P.length > 1 ? "No exact value is stored for this choice." : "This file has triangles only, so there are no exact values."})); if (P.length === 1 && !P[0].info && P[0].kind === "face") t.append(row(["Area of the triangles", this.areaOf(P[0].e), "area"]));
    box.replaceChildren(...kids); this.say(title + ". " + rows.map(r => `${r[0]} ${text(r[1], r[2])}`).slice(0, 4).join(", ")); const now = this.request = {}; if (this.options.measure) Promise.resolve(this.options.measure(...P)).then(more => { if (this.request === now && Array.isArray(more)) for (const r of more) t.append(row(r)); }).catch(e => { if (this.request === now) box.append(make("p", {text: String(e.message || e).slice(0, 500)})); }); }
  areaOf(e) { let a = 0; for (const l of this.S.layers) if (l.triangles && l.id !== null && e >= l.id && e < l.id + l.count.length) { let i = 0; for (let j = 0; j < e - l.id; j++) i += 3 * l.count[j]; const p = k => [0, 1, 2].map(j => l.x[3 * l.t[k] + j]); for (const end = i + 3 * l.count[e - l.id]; i < end; i += 3) a += len(cross(sub(p(i + 1), p(i)), sub(p(i + 2), p(i)))) / 2; } return a * this.S.radius ** 2; }
  /** Dots at picked vertices, and at the nearest points that the kernel found. */
  marks() { const P = this.picked.filter(p => p.kind === "vertex"); while ((this.dots ||= []).length < P.length) { const d = make("i", {className: "scv-dot"}); this.stage.append(d); this.dots.push(d); } this.dots.forEach((d, i) => { d.hidden = i >= P.length; if (!d.hidden) { const q = this.toScreen(P[i].point, P[i].part); d.style.left = q[0] + "px"; d.style.top = q[1] + "px"; } }); }
  say(t) { this.live.textContent = t; }

  // -- controls
  controls() {
    const focus = document.activeElement && this.panel.contains(document.activeElement) ? document.activeElement.dataset.param : undefined, top = this.panel.scrollTop, S = this.S, on = (b, v) => { b.setAttribute("aria-pressed", v); return b; }, bar = this.bar, sec = (title, open, ...kids) => make("details", {open}, make("summary", {text: title}), ...kids), field = (t, e) => make("label", {}, make("span", {text: t}), e), slide = (min, max, value, f, name) => make("input", {type: "range", min, max, step: "any", value, "aria-label": name, oninput: e => f(+e.target.value)});
    const was = new Map([...this.panel.querySelectorAll("details")].map(d => [d.firstChild.textContent, d.open])), open = (t, v) => was.has(t) ? was.get(t) : v;
    bar.replaceChildren(make("button", {type: "button", text: "Fit", title: "Show everything (0)", onclick: () => this.fit()}), ...Object.keys(VIEWS).filter((_, i) => i < 7).map((n, i) => make("button", {type: "button", text: n, title: `Look from ${n} (${i + 1})`, onclick: () => this.look(n)})), ...Object.keys(this.shown).map(n => { const b = on(make("button", {type: "button", text: n, title: `Show or hide the ${n}`}), this.shown[n]); b.onclick = () => { this.shown[n] = !this.shown[n]; on(b, this.shown[n]); this.ask(true); }; return b; }), this.more = make("button", {type: "button", text: "Panel", title: "Parameters, measuring, section, parts and tags", "aria-expanded": String(!this.panel.hidden), onclick: () => { this.panel.hidden = !this.panel.hidden; this.more.setAttribute("aria-expanded", String(!this.panel.hidden)); this.ask(true); }}));
    const kids = []; this.sliders = {};
    if (S.params.length) { const T = "Parameters", moving = S.layers.some(l => Object.keys(l.d).length), rows = S.params.map(p => { const v0 = this.values[" " + p.name], out = make("input", {type: "number", step: "any", value: +v0.toPrecision(12), "aria-label": `Value of ${p.name}`}), s = slide(p.min, p.max, v0, v => { out.value = +v.toPrecision(5); this.setParam(p.name, +v.toPrecision(5), "input"); }, p.name); s.dataset.param = p.name; s.addEventListener("pointerdown", () => { this.held = true; }); for (const n of ["pointerup", "pointercancel"]) s.addEventListener(n, () => { this.held = false; if (this.late) { this.late = false; this.controls(); } }); s.addEventListener("change", () => this.setParam(p.name, +out.value, "change")); out.addEventListener("change", () => { const v = out.valueAsNumber; if (Number.isFinite(v)) { s.value = v; this.setParam(p.name, v, "change"); } else out.value = this.values[" " + p.name]; }); this.sliders[" " + p.name] = {s, out}; return make("div", {className: "scv-param"}, make("span", {text: p.name}), s, out); });
      kids.push(sec(T, open(T, true), ...rows, make("button", {type: "button", text: "Reset", onclick: () => this.resetParams()}), this.firstOrder = make("p", {hidden: true, text: "Moved to first order, with the exact derivatives. Large steps need a rebuild from the script."}), this.exact = this.options.build ? make("button", {type: "button", hidden: true, text: this.options.build.text, onclick: () => this.options.build.run()}) : null, !this.options.live && !moving ? make("p", {text: "This file has no derivatives, so the shape cannot follow."}) : null,
        moving ? field("Arrows for", make("select", {onchange: e => { this.motion = e.target.value || null; this.motionChanged(); }}, make("option", {value: "", text: "none"}), ...S.params.filter(p => S.layers.some(l => l.d[" " + p.name])).map(p => make("option", {value: p.name, text: p.name, selected: p.name === this.motion})))) : null, moving ? field("Normal part only", make("input", {type: "checkbox", checked: this.normalOnly, onchange: e => { this.normalOnly = e.target.checked; this.motionChanged(); }})) : null, moving ? make("p", {text: "The arrows show where the surface goes when the parameter grows; red moves outwards, blue inwards."}) : null)); }
    this.values_ = make("div", {className: "scv-values"}); { const T = "Measure", b = on(make("button", {type: "button", text: "Choose two"}), !!this.two); b.onclick = () => { this.two = !this.two; on(b, this.two); }; kids.push(sec(T, open(T, true), this.values_, b, " ", make("button", {type: "button", text: "Clear", onclick: () => this.pick(null)}))); }
    { const T = "Display"; kids.push(sec(T, open(T, false), field("Style", make("select", {onchange: e => { this.mode = e.target.value; this.ask(true); }}, ...Object.entries(MODES).map(([k, t]) => make("option", {value: k, text: t, selected: k === this.mode})))), field("Colours", make("select", {onchange: e => { this.theme = e.target.value; this.colours(); }}, ...[["auto", "As the system"], ["light", "Light"], ["dark", "Dark"]].map(([k, t]) => make("option", {value: k, text: t, selected: k === this.theme})))), make("button", {type: "button", text: "Save picture", onclick: () => this.picture()}))); }
    { const T = "Section", s = this.section, set = () => { s.normal = s.axis === "x" ? [1, 0, 0] : s.axis === "y" ? [0, 1, 0] : s.axis === "z" ? [0, 0, 1] : s.normal; out.textContent = spot(+(s.at * S.radius + dot(s.normal, S.mid)).toPrecision(12), 100 * S.radius); this.ask(true); }, out = make("output"), at = slide(-1, 1, s.at, v => { s.at = v; s.on = box.checked = true; set(); }, "Place of the section plane"), box = make("input", {type: "checkbox", checked: s.on, onchange: e => { s.on = e.target.checked; set(); }});
      kids.push(sec(T, open(T, false), field("Cut the model", box), field("Normal to", make("select", {onchange: e => { const f = this.picked.find(p => p.info && (p.info.normal || p.info.axis)); if (e.target.value === "picked") { if (!f) { this.say("Choose a plane face or a cylinder first"); e.target.value = s.axis; return; } s.normal = f.info.normal || f.info.axis; } s.axis = e.target.value; set(); }}, ...["x", "y", "z", "picked"].map(a => make("option", {value: a, text: a === "picked" ? "chosen face" : a, selected: a === s.axis})))), field("Place", at), out, field("Other side", make("input", {type: "checkbox", checked: s.flip, onchange: e => { s.flip = e.target.checked; set(); }})), S.bodies.some(b => !b.closed) ? make("p", {text: "Only closed solids get a cap."}) : null)); set(); }
    if (S.fields.length || S.move) { const T = "Results", kid = []; if (S.fields.length) { const lo = make("input", {type: "number", step: "any", value: this.range[0], "aria-label": "Smallest value"}), hi = make("input", {type: "number", step: "any", value: this.range[1], "aria-label": "Largest value"}), set = () => { const a = lo.valueAsNumber, b = hi.valueAsNumber; if (b > a) { this.range = [a, b]; this.rampOf(); this.ask(false); } else { [lo.value, hi.value] = this.range; this.say("The first value must be the smaller one"); } }; lo.onchange = hi.onchange = set;
        kid.push(field("Field", make("select", {onchange: e => { this.active = +e.target.value; if (this.active >= 0) { this.range = S.fields[this.active].range.slice(); lo.value = this.range[0]; hi.value = this.range[1]; } this.upload(); this.ask(true); }}, ...S.fields.map((f, i) => make("option", {value: i, text: f.name, selected: i === this.active})), make("option", {value: -1, text: "none"}))), field("From", lo), field("To", hi), field("Bands", make("select", {onchange: e => { this.bands = +e.target.value; this.rampOf(); this.ask(false); }}, ...[0, 5, 8, 10, 20].map(n => make("option", {value: n, text: n ? String(n) : "smooth", selected: n === this.bands}))))); }
      if (S.move) { const out = make("output", {text: number(this.much, 4)}), s = slide(0, 2 * S.move.scale, this.much, v => { this.halt(); this.much = v; out.textContent = number(v, 4); this.ask(true); }, "Factor of the displacements"); this.factor = {s, out}; kid.push(field("Deformed \u00d7", s), out, make("button", {type: "button", text: "Play", onclick: () => this.play()})); } kids.push(sec(T, open(T, true), ...kid)); }
    if (S.parts.length > 1) { const T = `Parts (${S.parts.length})`; kids.push(sec(T, open(T, true), field("Explode", slide(0, 2, this.explode, v => { this.explode = v; this.reach(); this.fit(); }, "Distance between the parts")), ...S.parts.slice(0, 500).map((p, i) => make("label", {className: "scv-check"}, make("input", {type: "checkbox", checked: !this.hiddenParts.has(i), onchange: e => { if (e.target.checked) this.hiddenParts.delete(i); else this.hiddenParts.add(i); this.ask(true); }}), make("span", {text: p.name || `part ${i + 1}`}))), S.parts.length > 500 ? make("p", {text: `and ${S.parts.length - 500} more`}) : null)); }
    this.lists(kids, sec, open); this.panel.replaceChildren(...kids.filter(Boolean)); this.panel.scrollTop = top; this.roughly(); if (focus !== undefined && this.sliders[" " + focus]) this.sliders[" " + focus].s.focus(); this.selection(); }
  /** Tags, faces and edges as lists: the way to them without a pointer. */
  lists(kids, sec, open) {
    const S = this.S, tags = new Map(); S.info.forEach((i, e) => { if (i) for (const t of i.tags) { if (!tags.has(t)) tags.set(t, []); tags.get(t).push(e); } });
    if (tags.size) { const T = `Tags (${tags.size})`, all = []; kids.push(sec(T, open(T, false), ...[...tags].slice(0, 300).map(([t, l]) => { const b = make("button", {type: "button", text: `${t} (${l.length})`, "aria-pressed": "false", onclick: () => { const v = b.getAttribute("aria-pressed") !== "true"; for (const q of all) q.setAttribute("aria-pressed", "false"); b.setAttribute("aria-pressed", v); this.tagged = v ? new Set(l) : null; this.states(); this.say(v ? `${l.length} faces and edges with the tag ${t} are marked` : "No tag is marked"); }}); all.push(b); return b; }), tags.size > 300 ? make("p", {text: `and ${tags.size - 300} more`}) : null)); }
    if (S.labels.length) { const T = `Faces and edges (${S.labels.length})`, list = make("ul"), more = make("p"), first = new Map(); S.parts.forEach((p, i) => { if (!first.has(p.body)) first.set(p.body, i); }); const part = new Map(); for (const l of S.layers) if (l.id !== null && first.has(l.body)) for (let k = 0; k < l.count.length; k++) part.set(l.id + k, first.get(l.body));
      const fill = q => { const hit = []; let n = 0; q = q.toLowerCase(); for (let e = 0; e < S.labels.length; e++) if (part.has(e) && S.labels[e].toLowerCase().includes(q)) { if (n++ < 100) hit.push(e); } list.replaceChildren(...hit.map(e => { const code = this.code(part.get(e), e); return make("li", {}, make("button", {type: "button", text: S.labels[e].replace(/\n/g, " \u00b7 "), onclick: ev => this.pick(this.describe(code), ev.shiftKey || this.two), onfocus: () => { this.hover = code; this.ask(false); }, onpointerenter: () => { this.hover = code; this.ask(false); }}), e < S.faces ? make("button", {type: "button", className: "scv-eye", text: this.hiddenFaces.has(e) ? "show" : "hide", "aria-label": `Show or hide ${S.labels[e].split("\n")[0]}`, onclick: ev => { if (this.hiddenFaces.has(e)) this.hiddenFaces.delete(e); else this.hiddenFaces.add(e); ev.target.textContent = this.hiddenFaces.has(e) ? "show" : "hide"; this.states(); }}) : null); })); more.textContent = n > 100 ? `${n - 100} more: type a part of the name, the type or the tag` : ""; };
      kids.push(sec(T, open(T, false), make("input", {type: "search", placeholder: "Type, number or tag", "aria-label": "Search faces and edges", oninput: e => fill(e.target.value)}), list, more)); fill(""); } }
  setParam(name, value, why) { if (!((" " + name) in this.values)) return; this.values[" " + name] = value; const p = this.sliders[" " + name]; if (p && why === "set") { p.s.value = value; p.out.value = value; } this.roughly(); this.motionChanged(); if (this.options.change) this.options.change(name, value, why); }
  resetParams() { for (const p of this.S.params) { const v = p.start === undefined ? p.value : p.start, q = this.sliders[" " + p.name]; this.values[" " + p.name] = v; if (q) { q.s.value = v; q.out.value = v; } } this.roughly(); this.motionChanged(); if (this.options.reset) this.options.reset(); }
  /** Says that the picture is only right to first order, while it is. */
  roughly() { const no = this.options.live || !this.changed().length; if (this.firstOrder) this.firstOrder.hidden = no; if (this.exact) this.exact.hidden = no || !this.options.build.ready(); }
  /** The sliders and the surface go back to the shape that is there: a rebuild for other values has failed. */
  restore() { if (!this.S || this.held) return; for (const p of this.S.params) { this.values[" " + p.name] = p.value; const q = this.sliders[" " + p.name]; if (q) { q.s.value = p.value; q.out.value = +p.value.toPrecision(12); } } this.roughly(); this.motionChanged(); this.selection(); }
  play() { if (this.timer) { this.halt(); return; } const top = this.S.move.scale, t0 = performance.now(); const step = t => { this.much = top * Math.sin((t - t0) / 500); this.ask(true); this.timer = requestAnimationFrame(step); }; this.timer = requestAnimationFrame(step); }
  halt() { if (this.timer) { cancelAnimationFrame(this.timer); this.timer = 0; this.much = this.S.move ? this.S.move.scale : 0; if (this.factor) { this.factor.s.value = this.much; this.factor.out.textContent = number(this.much, 4); } this.ask(true); } }

  // -- colours, pictures and saved views
  colours() { const dark = this.dark = this.theme === "dark" || (this.theme === "auto" && this.scheme.matches); this.root.dataset.theme = dark ? "dark" : "light"; this.back = dark ? [0.086, 0.094, 0.106] : [1, 1, 1]; this.paper = dark ? [0.13, 0.14, 0.16] : [0.985, 0.985, 0.985]; this.ink = dark ? [0.9, 0.9, 0.9] : [0.1, 0.1, 0.1]; this.thin = dark ? [0.36, 0.38, 0.41] : [0.45, 0.45, 0.45]; if (this.options.themed) this.options.themed(this.theme, dark); this.ask(false); }
  /** Picture as a canvas, twice as fine as the view, with the legend. */
  draw2d(factor = 2) {
    const c = this.canvas, w = Math.min(8192, Math.round(c.clientWidth * factor)), h = Math.min(8192, Math.round(c.clientHeight * factor)), keep = [c.width, c.height], ratio = this.ratio; c.width = w; c.height = h; this.ratio = () => factor; const hover = this.hover; this.hover = 0; this.render(w, h); const out = make("canvas", {width: w, height: h}), g = out.getContext("2d"); g.drawImage(c, 0, 0); this.ratio = ratio; this.hover = hover; [c.width, c.height] = keep; this.stale = true; this.ask(true);
    const f = this.field(); if (f) { const s = factor, x = w - 110 * s, y = 34 * s, H = 160 * s, [lo, hi] = f.range, n = this.bands || 256; for (let i = 0; i < n; i++) { g.fillStyle = `rgb(${this.rampAt(f.ramp, (i + 0.5) / n)})`; g.fillRect(x, y + H - (i + 1) * H / n, 14 * s, H / n + 1); } g.fillStyle = this.dark ? "#eeeeee" : "#191919"; g.font = `${13 * s}px sans-serif`; g.textAlign = "right"; g.fillText(f.name, w - 10 * s, y - 14 * s); g.textAlign = "left"; ticks(lo, hi, 4).forEach((t, i, l) => g.fillText(t, x + 20 * s, y + (l.length > 1 ? i / 4 : 0.5) * H + 4 * s)); } return out; }
  picture() { if (!this.gl || !this.S) return; this.draw2d().toBlob(b => { const u = URL.createObjectURL(b), a = make("a", {download: (this.S.name || "structcad").replace(/[^\w.-]+/g, "_").slice(0, 80) + ".png"}); a.setAttribute("href", u); a.click(); setTimeout(() => URL.revokeObjectURL(u), 10000); }); }
  state() { const r = x => +x.toFixed(5), s = this.section, o = {R: this.R.slice(1).flat().map(r), s: this.shift.map(r), z: +this.zoom.toPrecision(5)}; if (this.mode !== "shaded") o.m = this.mode; if (s.on) o.c = [...s.normal.map(r), r(s.at), +s.flip]; if (this.explode) o.e = r(this.explode); if (this.hiddenParts.size) o.h = [...this.hiddenParts].slice(0, 500); if (this.motion !== null) o.g = this.motion; const v = this.S ? this.changed().map(p => [p.name, this.values[" " + p.name]]) : []; if (v.length) o.p = v; return o; }
  apply(o) {
    if (!o || typeof o !== "object" || !this.S) return; if (isVec(o.R, 6)) { const z = unit(o.R.slice(3)), x = cross(o.R.slice(0, 3), z); if (len(x) > 0.5) { const X = unit(x); this.R = [X, cross(z, X), z]; } } if (isVec(o.s, 2)) this.shift = o.s.map(x => Math.max(-1e3, Math.min(1e3, x))); if (isNum(o.z)) this.zoom = Math.max(0.05, Math.min(1e4, o.z)); if (Object.hasOwn(MODES, o.m)) this.mode = o.m;
    if (isVec(o.c, 5) && len(o.c) > 0) { const n = unit(o.c.slice(0, 3)), k = ["x", "y", "z"].find((_, i) => n[i] === 1); this.section = {on: true, axis: k || "picked", normal: n, at: Math.max(-1, Math.min(1, o.c[3])), flip: !!o.c[4]}; } if (isNum(o.e)) this.explode = Math.max(0, Math.min(2, o.e)); if (Array.isArray(o.h)) for (const i of o.h) if (Number.isSafeInteger(i) && i >= 0 && i < this.parts.length) this.hiddenParts.add(i); if (typeof o.g === "string" && this.S.params.some(p => p.name === o.g)) this.motion = o.g; this.reach(); this.controls(); this.motionChanged();
    if (Array.isArray(o.p)) for (const q of o.p.slice(0, LIMIT.params)) if (Array.isArray(q) && isNum(q[1])) this.setParam(String(q[0]), q[1], "set"); this.ask(true); }
  dispose() { this.gone = true; this.halt(); this.watch.disconnect(); this.scheme.removeEventListener("change", this.onScheme); if (this.gl) { const e = this.gl.getExtension("WEBGL_lose_context"); if (e) e.loseContext(); } this.root.replaceChildren(); }
}

global.StructCADView = {Viewer, decode, refine, measure, spread, number, spot, ticks, make, LIMIT, VIEWS, vec: {dot, sub, add, cross, len, unit}};
})(globalThis);
