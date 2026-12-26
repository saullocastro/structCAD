// Keeps the application in the browser, so that it works without a network. build.py writes the version and the list of files; another version gets another store.
const VERSION = "a135a39d942c28ee", FILES = ["./", "LICENSE.txt", "app.css", "app.js", "files.js", "icon.svg", "index.html", "kernel.html", "kernel.js", "llms-full.txt", "llms.css", "llms.html", "llms.txt", "manifest.webmanifest", "session.py", "viewer.css", "viewer.js", "worker.js", "examples/bracket.py", "examples/bracket.scview", "examples/cast_bracket.py", "examples/cast_bracket.scview", "examples/fan_blade.py", "examples/fan_blade.scview", "examples/gearbox.py", "examples/gearbox.scview", "examples/hinge.py", "examples/hinge.scview", "examples/lattice.py", "examples/lattice.scview", "examples/panel.py", "examples/panel.scview", "examples/plate.py", "examples/plate.scview", "examples/rocker.py", "examples/rocker.scview", "examples/tank.py", "examples/tank.scview", "examples/wing_box.py", "examples/wing_box.scview"], NAME = "structcad-" + VERSION;
self.addEventListener("install", e => e.waitUntil(caches.open(NAME).then(c => c.addAll(FILES.map(f => new Request(f, {cache: "reload"}))))));
self.addEventListener("activate", e => e.waitUntil(caches.keys().then(l => Promise.all(l.filter(n => n.startsWith("structcad-") && n !== NAME).map(n => caches.delete(n)))).then(() => self.clients.claim())));
self.addEventListener("fetch", e => {
  const u = new URL(e.request.url), home = new URL("./", self.location.href); if (e.request.method !== "GET" || u.origin !== home.origin || !u.pathname.startsWith(home.pathname)) return;
  e.respondWith(caches.open(NAME).catch(() => null).then(async c => {
    const had = c && await c.match(e.request, {ignoreSearch: true}); if (had) return had; const r = await fetch(e.request);
    if (c && r.ok && r.type === "basic") e.waitUntil(c.put(u.origin + u.pathname, r.clone()).catch(() => {})); return r; }));  // a full disk must not stop the page
});
