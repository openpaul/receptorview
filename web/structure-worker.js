// Structure prediction off the main thread: ImmuneBuilder models (ONNX) on onnxruntime-web.
// Models are downloaded only when first used and kept in the browser's Cache Storage.
import * as ort from "./vendor/ort/ort.wasm.min.mjs";

export const CACHE = "receptorview-models-v1";
const base = new URL("./models/", import.meta.url);
// also used for the language models (AbLang2 / TCRLang): same download, cache and session path

ort.env.wasm.wasmPaths = new URL("./vendor/ort/", import.meta.url).href;
// GitHub Pages cannot send COOP/COEP headers, so SharedArrayBuffer (threads) is usually missing.
ort.env.wasm.numThreads = self.crossOriginIsolated ? Math.min(4, navigator.hardwareConcurrency || 1) : 1;

let meta = null;
const sessions = new Map();

async function getMeta() {
  if (!meta) {
    const r = await fetch(new URL("models.json", base));
    if (!r.ok) throw new Error("Structure models are not installed on this site (models/models.json missing).");
    meta = await r.json();
  }
  return meta;
}

/** Model bytes from Cache Storage, else downloaded (with progress) and cached. */
async function modelBytes(name, id, entry) {
  const m = entry ?? (await getMeta()).models[name];
  const url = new URL(m.file, base).href;
  const cache = await caches.open(CACHE);
  let resp = await cache.match(url);
  if (resp) return new Uint8Array(await resp.arrayBuffer());
  resp = await fetch(url);
  if (!resp.ok) throw new Error(`Could not download the ${name} model (${resp.status}).`);
  const total = +resp.headers.get("content-length") || m.bytes || 0;
  const reader = resp.body.getReader();
  const parts = [];
  let got = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    parts.push(value);
    got += value.length;
    self.postMessage({ id, progress: { stage: "download", loaded: got, total } });
  }
  const bytes = new Uint8Array(got);
  let at = 0;
  for (const p of parts) { bytes.set(p, at); at += p.length; }
  await cache.put(url, new Response(bytes, { headers: { "content-type": "application/octet-stream" } }));
  return bytes;
}

async function session(name, id, entry) {
  if (!sessions.has(name)) {
    sessions.set(name, (async () => {
      const bytes = await modelBytes(name, id, entry);
      self.postMessage({ id, progress: { stage: "load" } });
      return ort.InferenceSession.create(bytes, { executionProviders: ["wasm"], graphOptimizationLevel: "all" });
    })().catch((e) => { sessions.delete(name); throw e; }));
  }
  return sessions.get(name);
}

/** One-hot amino acid (20 + unknown) and chain flag (2), as in ImmuneBuilder. */
function encode(chains, restypes) {
  const n = chains.reduce((a, c) => a + c.length, 0);
  const feats = new Float32Array(n * 23);
  const aatype = new BigInt64Array(n);
  let i = 0;
  chains.forEach((seq, j) => {
    for (const c of seq) {
      const a = restypes.indexOf(c);
      const t = a < 0 ? 20 : a;
      feats[i * 23 + t] = 1;
      feats[i * 23 + 21 + j] = 1;
      aatype[i] = BigInt(t);
      i++;
    }
  });
  return { feats, aatype, n };
}

async function predict({ id, model, chains }) {
  const m = await getMeta();
  const sess = await session(model, id);
  self.postMessage({ id, progress: { stage: "predict" } });
  const { feats, aatype, n } = encode(chains, m.restypes);
  const t0 = performance.now();
  const out = await sess.run({
    node_features: new ort.Tensor("float32", feats, [n, 23]),
    aatype: new ort.Tensor("int64", aatype, [n]),
  });
  const atoms = out.atoms.data;
  return { atoms, n, ms: performance.now() - t0, residue_atoms: m.residue_atoms, restypes: m.restypes, immunebuilder: m.immunebuilder };
}

/** Per-residue log-probabilities from AbLang2 (antibodies) or TCRLang (TCRs).
 *  Both are paired models: give them both chains when you have them, so each is scored in
 *  the context of its partner. Returns a score per residue of each chain. */
async function score({ id, model, first, second }) {
  const m = await getMeta();
  const plm = m.plm;
  if (!plm?.models?.[model]) throw new Error(`The ${model} model is not installed on this site.`);
  const v = plm.vocab;
  const tok = (seq) => [...seq].map((a) => v[a] ?? v.X);
  const [a, b] = [tok(first ?? ""), tok(second ?? "")];
  if (a.length + b.length > plm.max_length) throw new Error("The sequences are too long for the model.");
  const tokens = [v["<"], ...a, v["|"], ...b, v[">"]];
  const sess = await session(model, id, plm.models[model]);
  self.postMessage({ id, progress: { stage: "score" } });
  const t0 = performance.now();
  const out = await sess.run({ tokens: new ort.Tensor("int64", BigInt64Array.from(tokens, BigInt), [1, tokens.length]) });
  const data = out.log_probs.data;
  const vocabSize = out.log_probs.dims[2];
  // the log-probability the model gives the residue that is actually there
  const scoresOf = (toks, from) => Array.from(toks, (t, k) => data[(from + k) * vocabSize + t]);
  return { first: scoresOf(a, 1), second: scoresOf(b, a.length + 2), ms: performance.now() - t0, model };
}

async function cacheInfo() {
  if (!(await caches.has(CACHE))) return { models: [], bytes: 0 };
  const cache = await caches.open(CACHE);
  const keys = await cache.keys();
  let bytes = 0;
  for (const k of keys) bytes += (await (await cache.match(k)).arrayBuffer()).byteLength;
  return { models: keys.map((k) => k.url.split("/").pop()), bytes };
}

self.onmessage = async ({ data }) => {
  try {
    let result;
    if (data.type === "predict") result = await predict(data);
    else if (data.type === "score") result = await score(data);
    else if (data.type === "cache-info") result = await cacheInfo();
    else if (data.type === "cache-clear") {
      sessions.clear();
      result = await caches.delete(CACHE);
    } else throw new Error(`unknown request ${data.type}`);
    self.postMessage({ id: data.id, result }, result?.atoms ? [result.atoms.buffer] : []);
  } catch (e) {
    self.postMessage({ id: data.id, error: String(e?.message ?? e) });
  }
};
