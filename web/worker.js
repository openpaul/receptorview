// Runs the WASM annotator off the main thread.
import init, { annotate, reference_summary } from "./pkg/receptorview.js";

const ready = init();

self.onmessage = async ({ data }) => {
  await ready;
  try {
    if (data.type === "refs") {
      self.postMessage({ id: data.id, result: JSON.parse(reference_summary()) });
    } else {
      const t0 = performance.now();
      const result = JSON.parse(annotate(data.text, data.scheme));
      self.postMessage({ id: data.id, result, ms: performance.now() - t0 });
    }
  } catch (e) {
    self.postMessage({ id: data.id, error: String(e) });
  }
};
