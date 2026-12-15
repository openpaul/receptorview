// 3D structure: ImmuneBuilder prediction (structure-worker.js) and a 3Dmol.js viewer with a
// selectable sequence strip, region colouring, overlays and PDB / PNG export. What to model
// (the plan) and the PDB file come from the WASM module.

// saturated versions of the UI region colours, readable on light and dark backgrounds
const COLOURS = { H: "#7d8b99", L: "#b9c3cd", cdr1: "#e8a33d", cdr2: "#2f9e72", cdr3: "#d0457f", selected: "#ffd400" };
// `flag`: the residue property (from the plan) an overlay shows
const OVERLAYS = {
  mutations: { label: "Mutations vs germline", colour: "#e5484d", flag: "mutated", tip: "Colour residues that differ from the assigned germline" },
  vernier: { label: "Vernier residues", colour: "#7b61ff", flag: "vernier", tip: gloss("Vernier") },
  liabilities: { label: "Liabilities", colour: "#f08c00", flag: "liability", tip: "Colour residues in liability motifs (see Developability)" },
};

import { gloss, titleAttr } from "./glossary.js";
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
const mb = (b) => `${(b / 1e6).toFixed(0)} MB`;

// ---------- worker ----------
let worker = null;
let nextId = 0;
const pending = new Map();
function call(msg, onProgress) {
  if (!worker) {
    worker = new Worker(new URL("./structure-worker.js", import.meta.url), { type: "module" });
    worker.onmessage = ({ data }) => {
      const p = pending.get(data.id);
      if (!p) return;
      if (data.progress) return p.onProgress?.(data.progress);
      pending.delete(data.id);
      data.error ? p.reject(new Error(data.error)) : p.resolve(data.result);
    };
  }
  return new Promise((resolve, reject) => {
    const id = nextId++;
    pending.set(id, { resolve, reject, onProgress });
    worker.postMessage({ ...msg, id });
  });
}

/** Ask the model worker for per-residue log-likelihoods; see score() in the worker. */
export function scoreResidues(model, first, second, onProgress) {
  return call({ type: "score", model, first, second }, onProgress);
}

export async function modelsInstalled() {
  if (modelsAvailable === null) modelsAvailable = (await fetch("models/models.json", { method: "HEAD" })).ok;
  return modelsAvailable;
}

// ---------- card ----------
const predictions = new Map(); // plan.key → prediction
let modelsAvailable = null;
const chainsOf = (plan) => plan.chains.map((c) => c.residues.map((x) => x.aa).join(""));

export function structureCard(plan) {
  const opts = [`<option value="-2">none</option>`, ...plan.candidates.map((c) =>
    `<option value="${c.i}" ${c.i === plan.partner ? "selected" : ""}>${esc(c.label)}</option>`)];
  return `<section class="card structure">
    <div class="section-head"><h2>3D structure</h2>
      <div class="actions">
        ${plan.candidates.length ? `<label title="The other chain of the pair, modelled together (taken from cell_id / clone_id or chosen)">Partner chain <select class="st-partner">${opts.join("")}</select></label>` : ""}
        <button type="button" class="st-run ${plan.model ? "primary" : ""}" ${plan.model ? "" : "disabled"}>Predict structure</button>
      </div></div>
    <p class="muted st-info">${plan.model ? `${esc(plan.description)}. Runs in your browser; the model (20 MB) downloads once and is cached.` : ""}</p>
    ${plan.warnings.map((w) => `<p class="muted">${esc(w)}</p>`).join("")}
    <div class="st-status muted" role="status"></div>
    <div class="st-body hidden">
      <div class="st-viewer"></div>
      <div class="st-side">
        <div class="aln-legend st-legend">
          <span><i style="background:${COLOURS.H}"></i>FR heavy/β</span><span><i style="background:${COLOURS.L}"></i>FR light/α</span>
          <span><i style="background:${COLOURS.cdr1}"></i>CDR1</span><span><i style="background:${COLOURS.cdr2}"></i>CDR2</span><span><i style="background:${COLOURS.cdr3}"></i>CDR3</span>
          <span><i style="background:${COLOURS.selected}"></i>selected</span>
        </div>
        <div class="st-overlays">${Object.entries(OVERLAYS).map(([k, o]) => `<label title="${esc(o.tip)}"><input type="checkbox" data-overlay="${k}"> <i style="background:${o.colour}"></i>${o.label}</label>`).join("")}
          <label title="Show the molecular surface"><input type="checkbox" data-overlay="surface"> Surface</label></div>
        <div class="st-actions">
          <button type="button" class="mini st-zoom">Zoom to selection</button>
          <button type="button" class="mini st-clear">Clear selection</button>
          <button type="button" class="mini st-pdb"${titleAttr("PDB")}>Download PDB</button>
          <button type="button" class="mini st-png"${titleAttr("PNG")}>Download PNG</button>
        </div>
        <p class="muted st-sel"></p>
        <p class="muted st-caveat">Single model, unrefined (no energy minimisation or ensemble error estimate). Treat loop conformations, especially CDR3, as approximate.</p>
      </div>
      <div class="st-strip" title="Click or drag to select residues; Ctrl/⌘ adds to the selection"></div>
    </div>
    <div class="st-cache muted"></div>
  </section>`;
}

/** `wasm`: calls the WASM worker (for the PDB); `onPartner(index)`: the partner chain changed. */
export function bindStructure(el, i, plan, wasm, onPartner) {
  const card = el.querySelector("section.structure");
  if (!card) return;
  card.querySelector(".st-partner")?.addEventListener("change", (e) => onPartner(+e.target.value));
  card.querySelector(".st-run").addEventListener("click", () => run(card, i, plan, wasm));
  refreshCache(card);
  const pred = predictions.get(plan.key);
  if (pred) show(card, i, plan, pred, wasm);
}

async function refreshCache(card) {
  const el = card.querySelector(".st-cache");
  try {
    if (modelsAvailable === null) modelsAvailable = (await fetch("models/models.json", { method: "HEAD" })).ok;
    if (!modelsAvailable) {
      card.querySelector(".st-run").disabled = true;
      el.textContent = "Structure models are not installed on this server (run `pixi run -e models models`).";
      return;
    }
    const info = await call({ type: "cache-info" });
    if (!info.models.length) { el.textContent = ""; return; }
    el.innerHTML = `Cached in this browser: ${info.models.map(esc).join(", ")} (${mb(info.bytes)}) <button type="button" class="mini st-del">Delete cached models</button>`;
    el.querySelector(".st-del").addEventListener("click", async () => {
      await call({ type: "cache-clear" });
      document.querySelectorAll("section.structure").forEach(refreshCache);
    });
  } catch {
    el.textContent = "";
  }
}

async function run(card, i, plan, wasm) {
  if (!plan.model) return;
  const status = card.querySelector(".st-status");
  const btn = card.querySelector(".st-run");
  btn.disabled = true;
  try {
    const out = await call({ type: "predict", model: plan.model, chains: chainsOf(plan) }, (pr) => {
      status.textContent = pr.stage === "download" ? `Downloading ${plan.model_label} model… ${pr.total ? `${Math.round((100 * pr.loaded) / pr.total)}%` : mb(pr.loaded)}`
        : pr.stage === "load" ? "Loading model…" : "Predicting structure…";
    });
    predictions.set(plan.key, out);
    status.textContent = `${plan.model_label} prediction in ${(out.ms / 1000).toFixed(1)} s.`;
    show(card, i, plan, out, wasm);
    document.querySelectorAll("section.structure").forEach(refreshCache);
  } catch (e) {
    status.textContent = `Structure prediction failed: ${e.message}`;
  } finally {
    btn.disabled = false;
  }
}

/** PDB text from the WASM module; `numbered`: antibody numbering as residue numbers. */
const pdbOf = (wasm, i, plan, pred, numbered) =>
  wasm("pdb", i, plan.partner ?? -2, pred.atoms, JSON.stringify(pred.residue_atoms), numbered);

// ---------- viewer ----------
let threeDmol = null;
function load3Dmol() {
  threeDmol ??= new Promise((resolve, reject) => {
    const s = document.createElement("script");
    s.src = new URL("./vendor/3Dmol-min.js", import.meta.url).href;
    s.onload = () => resolve(window.$3Dmol);
    s.onerror = () => reject(new Error("could not load 3Dmol.js"));
    document.head.append(s);
  });
  return threeDmol;
}

function mix(hex, to, t) {
  const a = parseInt(hex.slice(1), 16);
  const b = parseInt(to.slice(1), 16);
  const ch = (x, s) => (x >> s) & 255;
  const v = [16, 8, 0].map((s) => Math.round(ch(a, s) * (1 - t) + ch(b, s) * t));
  return `#${v.map((x) => x.toString(16).padStart(2, "0")).join("")}`;
}

async function show(card, i, p, pred, wasm) {
  const $3Dmol = await load3Dmol();
  const body = card.querySelector(".st-body");
  body.classList.remove("hidden");
  const host = card.querySelector(".st-viewer");
  host.innerHTML = "";
  const dark = matchMedia("(prefers-color-scheme: dark)").matches;
  const bg = dark ? "#171b21" : "#ffffff";
  const file = await pdbOf(wasm, i, p, pred, true);
  card.querySelector(".st-pdb").onclick = () => save(file.name, URL.createObjectURL(new Blob([file.text], { type: "chemical/x-pdb" })));
  // Without WebGL (turned off, blocked GPU, some VMs) 3Dmol cannot draw: say so and keep the PDB.
  const gl = document.createElement("canvas");
  if (!(gl.getContext("webgl2") || gl.getContext("webgl"))) {
    host.classList.add("no-gl");
    host.innerHTML = `<p>This browser has WebGL turned off or unavailable, so the model cannot be drawn here.
      The prediction worked: download the PDB and open it in PyMOL, ChimeraX or Mol*.</p>`;
    card.querySelectorAll(".st-overlays, .st-legend, .st-zoom, .st-clear, .st-png, .st-strip, .st-sel").forEach((x) => x.classList.add("hidden"));
    return;
  }
  host.classList.remove("no-gl");
  card.querySelectorAll(".st-overlays, .st-legend, .st-zoom, .st-clear, .st-png, .st-strip, .st-sel").forEach((x) => x.classList.remove("hidden"));
  const viewer = $3Dmol.createViewer(host, { backgroundColor: bg, antialias: true });
  viewer.addModel((await pdbOf(wasm, i, p, pred, false)).text, "pdb");

  // per-residue info, keyed "chain:resi"
  const info = new Map();
  for (const c of p.chains) c.residues.forEach((x, j) => info.set(`${c.id}:${j + 1}`, { ...x, chain: c.id, role: c.role }));

  const selected = new Set();
  const active = () => [...card.querySelectorAll("[data-overlay]")].filter((x) => x.checked).map((x) => x.dataset.overlay);
  const bgMix = dark ? "#171b21" : "#ffffff";
  const colourOf = (key) => {
    const x = info.get(key);
    if (!x) return "#888888";
    if (selected.has(key)) return COLOURS.selected;
    const base = COLOURS[x.region] ?? COLOURS[x.role];
    return x.filled ? mix(base, bgMix, 0.65) : base;
  };
  const restyle = () => {
    viewer.setStyle({}, { cartoon: { colorfunc: (a) => colourOf(`${a.chain}:${a.resi}`), thickness: 0.4 } });
    const on = active();
    for (const k of on.filter((k) => OVERLAYS[k])) {
      for (const [key, x] of info) {
        if (!x[OVERLAYS[k].flag]) continue;
        const [chain, resi] = key.split(":");
        viewer.addStyle({ chain, resi: +resi, not: { atom: ["N", "C", "O"] } }, { stick: { radius: 0.22, color: OVERLAYS[k].colour } });
      }
    }
    for (const key of selected) {
      const [chain, resi] = key.split(":");
      viewer.addStyle({ chain, resi: +resi }, { stick: { radius: 0.25, colorscheme: "yellowCarbon" } });
    }
    viewer.removeAllSurfaces();
    if (on.includes("surface")) viewer.addSurface($3Dmol.SurfaceType.VDW, { opacity: 0.55, colorfunc: (a) => colourOf(`${a.chain}:${a.resi}`) });
    viewer.render();
    strip.querySelectorAll("span[data-key]").forEach((s) => s.classList.toggle("sel", selected.has(s.dataset.key)));
    describe();
  };
  const describe = () => {
    const el = card.querySelector(".st-sel");
    if (!selected.size) { el.textContent = "Click or drag along the sequence, or click the model, to select residues."; return; }
    const parts = [...selected].map((k) => info.get(k)).filter(Boolean).slice(0, 40)
      .map((x) => `${x.chain}${x.pos}${x.aa}${x.filled ? "*" : ""}`);
    el.textContent = `${selected.size} selected: ${parts.join(" ")}${selected.size > 40 ? " …" : ""}${[...selected].some((k) => info.get(k)?.filled) ? " (* from germline)" : ""}`;
  };

  // sequence strip
  const strip = card.querySelector(".st-strip");
  strip.innerHTML = p.chains.map((c) => `<div class="st-chain"><span class="lab">${c.id} · ${esc(c.locus)}</span><div class="st-res">${c.residues.map((x, j) => {
    const key = `${c.id}:${j + 1}`;
    const mark = (x.pos && (+x.pos % 10 === 0)) ? ` data-pos="${esc(x.pos)}"` : "";
    return `<span data-key="${key}" class="r-${x.region}${x.filled ? " filled" : ""}"${mark} title="${c.id} ${esc(x.pos)} ${x.aa} · ${esc(x.region_label)}${x.filled ? " · from germline" : ""}">${x.aa}</span>`;
  }).join("")}</div></div>`).join("");
  const keys = [...strip.querySelectorAll("span[data-key]")].map((s) => s.dataset.key);
  let drag = null;
  strip.onmousedown = (e) => {
    const k = e.target.dataset?.key;
    if (!k) return;
    e.preventDefault();
    drag = { from: keys.indexOf(k), base: e.ctrlKey || e.metaKey ? new Set(selected) : new Set(), toggle: selected.has(k) && (e.ctrlKey || e.metaKey) };
    apply(keys.indexOf(k));
  };
  strip.onmouseover = (e) => { if (drag && e.target.dataset?.key) apply(keys.indexOf(e.target.dataset.key)); };
  const end = () => { drag = null; };
  window.addEventListener("mouseup", end);
  const apply = (to) => {
    selected.clear();
    drag.base.forEach((k) => selected.add(k));
    const [a, b] = [Math.min(drag.from, to), Math.max(drag.from, to)];
    for (let n = a; n <= b; n++) drag.toggle ? selected.delete(keys[n]) : selected.add(keys[n]);
    restyle();
  };

  viewer.setClickable({}, true, (atom) => {
    const key = `${atom.chain}:${atom.resi}`;
    selected.has(key) ? selected.delete(key) : selected.add(key);
    restyle();
  });
  viewer.setHoverable({}, true, (atom) => {
    const x = info.get(`${atom.chain}:${atom.resi}`);
    if (!x || atom.hoverLabel) return;
    atom.hoverLabel = viewer.addLabel(`${x.chain} ${x.pos} ${x.three}${x.filled ? " (germline)" : ""}`,
      { position: atom, backgroundColor: "#222", backgroundOpacity: 0.8, fontSize: 12, inFront: true });
  }, (atom) => {
    if (atom.hoverLabel) { viewer.removeLabel(atom.hoverLabel); delete atom.hoverLabel; }
  });

  card.querySelectorAll("[data-overlay]").forEach((x) => { x.onchange = restyle; });
  card.querySelector(".st-clear").onclick = () => { selected.clear(); restyle(); };
  card.querySelector(".st-zoom").onclick = () => {
    if (!selected.size) return viewer.zoomTo();
    const byChain = {};
    for (const k of selected) { const [c, r] = k.split(":"); (byChain[c] ??= []).push(+r); }
    viewer.zoomTo({ or: Object.entries(byChain).map(([chain, resi]) => ({ chain, resi })) }, 400);
  };
  card.querySelector(".st-png").onclick = () => save(file.name.replace(/\.pdb$/, ".png"), viewer.pngURI());

  viewer.zoomTo();
  restyle();
}

function save(name, url) {
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  a.click();
  if (url.startsWith("blob:")) setTimeout(() => URL.revokeObjectURL(url), 1000);
}
