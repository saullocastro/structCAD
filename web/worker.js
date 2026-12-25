// The worker with Pyodide (Python in WebAssembly) and structCAD. All files come as bytes from the application; there is no network here, see kernel.html.
// Requests {id, call, args, files} are answered with {id, value} or {id, error}; session.py does the work.
const files = new Map(), HOST = "https://kernel.invalid/";
const script = n => URL.createObjectURL(new Blob([files.get(n)], {type: "text/javascript"}));
const TYPE = {wasm: "application/wasm", json: "application/json"};
self.fetch = async u => { const n = String(u.url || u).slice(HOST.length), b = files.get(n); return String(u.url || u).startsWith(HOST) && b ? new Response(b, {headers: {"Content-Type": TYPE[n.split(".").pop()] || "application/octet-stream"}}) : new Response("", {status: 404}); };

async function start(port, given) {
  for (const n in given) files.set(n, given[n]);
  const {loadPyodide} = await import(script("pyodide.mjs")), createPyodideModule = (await import(script("pyodide.asm.mjs"))).default;
  const py = await loadPyodide({indexURL: HOST, createPyodideModule, lockFileContents: new TextDecoder().decode(files.get("pyodide-lock.json")), packageBaseUrl: HOST, stdout: () => {}, stderr: () => {}});
  const quiet = {messageCallback() {}, errorCallback() {}}; await py.loadPackage(["numpy"], quiet);
  for (const n of files.keys()) if (/^structcad-.*\.whl$/.test(n)) py.unpackArchive(files.get(n), "wheel");
  py.FS.writeFile("session.py", new Uint8Array(files.get("session.py"))); const session = py.pyimport("session"); files.clear();
  // what scripts have no use for; the policy of the frame has already closed the network
  for (const n of ["fetch", "XMLHttpRequest", "WebSocket", "WebSocketStream", "WebTransport", "EventSource", "importScripts", "indexedDB", "caches", "BroadcastChannel", "Worker", "SharedWorker"]) try { Object.defineProperty(self, n, {value: undefined, configurable: false, writable: false}); } catch { /* not there */ }
  port.onmessage = async e => {
    const {id, call, args, bytes} = e.data; let given = null;
    try {
      if (call === "package") { for (const [n, b] of Object.entries(e.data.files)) { if (/\.whl$/.test(n)) py.unpackArchive(b, "wheel"); else py.unpackArchive(b, "zip", {extractDir: "/usr/lib"}); } port.postMessage({id, value: {}}); return; }
      if (bytes) { given = "/tmp/input"; py.FS.writeFile(given, new Uint8Array(bytes)); }
      const r = session.answer(call, JSON.stringify(args || {}), given), value = JSON.parse(r.get(0)), scene = r.get(1); let data = null; if (scene) { data = scene.toJs(); scene.destroy(); } r.destroy(); port.postMessage({id, value, scene: data && data.buffer}, data ? [data.buffer] : []);
    } catch (x) { port.postMessage({id, error: String(x && x.message || x).slice(-3000)}); } };
  port.postMessage({ready: true}); }
self.onmessage = e => { self.onmessage = null; start(e.ports[0], e.data.files).catch(x => e.ports[0].postMessage({error: "The kernel cannot start: " + String(x && x.message || x).slice(0, 2000)})); };
