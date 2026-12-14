// Runs the WASM module off the main thread. Messages are {id, fn, args}: a call to one of its
// exported functions, which all return JSON.
import init, * as wasm from "./pkg/receptorview.js";

const ready = init();

self.onmessage = async ({ data: { id, fn, args } }) => {
  await ready;
  try {
    if (typeof wasm[fn] !== "function" || fn === "default" || fn === "initSync") throw new Error(`unknown request ${fn}`);
    self.postMessage({ id, result: JSON.parse(wasm[fn](...args)) });
  } catch (e) {
    self.postMessage({ id, error: String(e?.message ?? e) });
  }
};
