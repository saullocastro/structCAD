// Runs in the frame kernel.html, which has no origin, no storage and no network. It starts the worker from bytes that the application sends, and gives it a direct channel back.
// The worker is a classic one: Chromium refuses module workers in a frame without an origin.
"use strict";
addEventListener("message", e => {
  if (e.source !== parent || !e.ports[0] || !e.data || !(e.data.worker instanceof ArrayBuffer)) return;
  const port = e.ports[0], url = URL.createObjectURL(new Blob([e.data.worker], {type: "text/javascript"}));
  const w = new Worker(url); w.onerror = q => parent.postMessage({error: "The kernel cannot start: " + (q.message || "the browser refuses the worker")}, "*");
  w.postMessage({files: e.data.files}, [port, ...Object.values(e.data.files)]);
}, {once: true});
parent.postMessage("ready", "*");
