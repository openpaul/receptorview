// Runs the WASM module off the main thread. Messages are {id, fn, args}: a call to one of its
// exported functions, which all return JSON.
import init, * as wasm from "./pkg/receptorview.js";

const ready = init();

// `raw`: send the JSON text itself (large results the page stores as text, like the project).
self.onmessage = async ({ data: { id, fn, args, raw } }) => {
  await ready;
  try {
    if (typeof wasm[fn] !== "function" || fn === "default" || fn === "initSync") throw new Error(`unknown request ${fn}`);
    const out = wasm[fn](...args);
    self.postMessage({ id, result: raw || out === undefined ? out : JSON.parse(out) });
  } catch (e) {
    self.postMessage({ id, error: String(e?.message ?? e) });
  }
};
