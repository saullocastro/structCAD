// Keeps the application in the browser, so that it works without a network. build.py writes the version and the SHA-256 sums of all files.
// A store holds the files of one version only: nothing goes into it whose sum is not the one written here. So a page never gets files of two versions, also not while a new one is being put on the server.
// A new version is loaded beside the old one, and takes over when no page of the application is open any more. Every copy on a server (main/app/, 1.2.0/app/) has stores of its own, because a browser keeps those of a server together.
const VERSION = "__VERSION__", FILES = __FILES__, HOME = new URL("./", self.location.href), OWN = "structcad " + HOME.pathname + " ", NAME = OWN + VERSION;
const later = f => f.startsWith("runtime/") && f !== "runtime/runtime.json";                    // the kernel is kept when it is used for the first time
/** The answer without the marks of a redirection, or null if it is another file than that of this version. */
async function checked(f, r) {
  if (!r.ok) return null; const b = await r.arrayBuffer(), s = [...new Uint8Array(await crypto.subtle.digest("SHA-256", b))].map(x => x.toString(16).padStart(2, "0")).join("");
  return s === FILES[f] ? new Response(b, {headers: {"Content-Type": r.headers.get("content-type") || "application/octet-stream"}}) : null; }
self.addEventListener("install", e => e.waitUntil(caches.open(NAME).then(c => Promise.all(Object.keys(FILES).filter(f => !later(f)).map(async f => {
  const r = await checked(f, await fetch(new URL(f, HOME), {cache: "reload"})); if (!r) throw new Error(`${f} is not that of this version`); await c.put(new URL(f, HOME).href, r); })))));      // the browser tries again at the next visit
self.addEventListener("activate", e => e.waitUntil(caches.keys().then(l => Promise.all(l.filter(n => n.startsWith(OWN) && n !== NAME).map(n => caches.delete(n)))).then(() => self.clients.claim())));
self.addEventListener("fetch", e => {
  const u = new URL(e.request.url), f = u.origin === HOME.origin && u.pathname.startsWith(HOME.pathname) ? u.pathname.slice(HOME.pathname.length) || "index.html" : ""; if (e.request.method !== "GET" || !Object.hasOwn(FILES, f)) return;
  e.respondWith((async () => {
    const c = await caches.open(NAME).catch(() => null), key = new URL(f, HOME).href, had = c && await c.match(key); if (had) return had; const r = await fetch(e.request);
    if (c && r.ok) { const copy = r.clone(); e.waitUntil(checked(f, copy).then(q => q && c.put(key, q)).catch(() => {})); } return r; })());                    // a full disk must not stop the page
});
