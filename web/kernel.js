// Runs in kernel.html, between the application and the inner frame, whose code is in the template there. All files come as bytes from the application; the port goes on to the worker.
"use strict";
const inner = document.createElement("iframe"); inner.setAttribute("sandbox", "allow-scripts"); inner.srcdoc = document.querySelector("template").innerHTML;
addEventListener("message", e => {
  if (e.source === inner.contentWindow) parent.postMessage(e.data, location.origin);
  else if (e.source === parent && e.origin === location.origin && e.ports[0] && e.data && e.data.worker instanceof ArrayBuffer) inner.contentWindow.postMessage(e.data, "*", [e.ports[0], e.data.worker, ...Object.values(e.data.files)]);
});
document.body.append(inner);
