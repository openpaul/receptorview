// Runs the WASM annotator and file parsers off the main thread.
import init, { annotate_records, reference_summary, set_reference, reset_reference, use_builtin, read_spreadsheet, read_ab1 } from "./pkg/receptorview.js";

const ready = init();

self.onmessage = async ({ data }) => {
  await ready;
  try {
    let result;
    const t0 = performance.now();
    switch (data.type) {
      case "refs":
        result = JSON.parse(reference_summary());
        break;
      case "set-reference":
        result = JSON.parse(set_reference(data.text, data.name));
        break;
      case "use-builtin":
        result = JSON.parse(use_builtin(String(data.ref)));
        break;
      case "reset-reference":
        result = JSON.parse(reset_reference());
        break;
      case "annotate":
        result = JSON.parse(annotate_records(JSON.stringify(data.records), data.scheme));
        break;
      case "spreadsheet":
        result = JSON.parse(read_spreadsheet(data.bytes));
        break;
      case "ab1":
        result = JSON.parse(read_ab1(data.bytes));
        break;
      default:
        throw new Error(`unknown request ${data.type}`);
    }
    self.postMessage({ id: data.id, result, ms: performance.now() - t0 });
  } catch (e) {
    self.postMessage({ id: data.id, error: String(e?.message ?? e) });
  }
};
