// 3D structure: ImmuneBuilder prediction (structure-worker.js) and a 3Dmol.js viewer with a
// selectable sequence strip, region colouring, overlays and PDB / PNG export.

const HEAVY_LIKE = ["IGH", "TRB", "TRD"];
const THREE = { A: "ALA", R: "ARG", N: "ASN", D: "ASP", C: "CYS", Q: "GLN", E: "GLU", G: "GLY", H: "HIS", I: "ILE", L: "LEU", K: "LYS", M: "MET", F: "PHE", P: "PRO", S: "SER", T: "THR", W: "TRP", Y: "TYR", V: "VAL" };
const MODEL_LABEL = { antibody: "ABodyBuilder2", nanobody: "NanoBodyBuilder2", tcr: "TCRBuilder2+" };
const REGION_LABEL = { fwr1: "FR1", cdr1: "CDR1", fwr2: "FR2", cdr2: "CDR2", fwr3: "FR3", cdr3: "CDR3", fwr4: "FR4" };
// saturated versions of the UI region colours, readable on light and dark backgrounds
const COLOURS = { H: "#7d8b99", L: "#b9c3cd", cdr1: "#e8a33d", cdr2: "#2f9e72", cdr3: "#d0457f", selected: "#ffd400" };
const OVERLAYS = {
  mutations: { label: "Mutations vs germline", colour: "#e5484d" },
  vernier: { label: "Vernier residues", colour: "#7b61ff" },
  liabilities: { label: "Liabilities", colour: "#f08c00" },
};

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

// ---------- chains ----------
const locusOf = (r) => r.locus ?? r.chain ?? null;
const roleOf = (r) => (HEAVY_LIKE.includes(locusOf(r)) ? "H" : "L");
const kindOf = (r) => (locusOf(r)?.startsWith("TR") ? "tcr" : "ig");

/**
 * The numbered variable domain to model: the germline-completed protein for nucleotide reads
 * (so fragments get a full domain), else the numbered part of the protein.
 * Per residue: amino acid, numbering, region, germline-filled flag and index into r.aa (or null).
 */
export function domainOf(r) {
  const c = r.completed;
  if (c?.numbering?.length && c.domain_end > c.domain_start) {
    const num = new Map(c.numbering.map((n) => [n.aa_index, n]));
    return [...c.aa.slice(c.domain_start, c.domain_end)].map((aa, j) => {
      const s = c.domain_start + j;
      const k = s - c.aa_offset;
      const n = num.get(s);
      return { aa: aa === "*" ? "X" : aa, pos: n?.position ?? "", region: n?.region ?? "", filled: !!c.filled[s], read: !c.filled[s] && k >= 0 && k < r.aa.length ? k : null };
    });
  }
  if (!r.numbering?.length) return null;
  const num = new Map(r.numbering.map((n) => [n.aa_index, n]));
  const s = r.numbering[0].aa_index;
  const e = r.numbering[r.numbering.length - 1].aa_index + 1;
  return [...r.aa.slice(s, e)].map((aa, j) => {
    const n = num.get(s + j);
    return { aa: aa === "*" ? "X" : aa, pos: n?.position ?? "", region: n?.region ?? "", filled: false, read: s + j };
  });
}

/** Indices of chains that can pair with results[i]: same receptor kind, other chain type. */
function partnersOf(results, i) {
  const r = results[i];
  return results.map((x, j) => j).filter((j) => j !== i && !results[j].error && kindOf(results[j]) === kindOf(r) &&
    roleOf(results[j]) !== roleOf(r) && domainOf(results[j]));
}

function defaultPartner(results, i, cands) {
  const r = results[i];
  const same = (key) => r.meta?.[key] && cands.filter((j) => results[j].meta?.[key] === r.meta[key]);
  for (const key of ["cell_id", "clone_id"]) {
    const m = same(key);
    if (m?.length) return m[0];
  }
  if (cands.length === 1 && results.length === 2) return cands[0];
  return null;
}

/** Chains in model order (H then L; TCR β/δ then α/γ) and the model to use. */
function plan(results, i, partner) {
  const r = results[i];
  const chains = [{ idx: i, r }];
  if (partner != null) chains.push({ idx: partner, r: results[partner] });
  chains.sort((a, b) => (roleOf(a.r) === "H" ? 0 : 1) - (roleOf(b.r) === "H" ? 0 : 1));
  chains.forEach((c, n) => {
    c.role = n === 0 && roleOf(c.r) === "H" ? "H" : "L";
    // PDB chain IDs: H/L for antibodies, the locus letter for TCRs (B/A, D/G)
    c.id = kindOf(c.r) === "tcr" ? (locusOf(c.r)?.[2] ?? c.role) : c.role;
    c.domain = domainOf(c.r);
  });
  const warnings = []; // shown only when nothing can be modelled
  const info = [];
  let model = null;
  if (kindOf(r) === "tcr") {
    if (chains.length === 2) {
      model = "tcr";
      if (chains.some((c) => ["TRG", "TRD"].includes(locusOf(c.r)))) info.push("TCRBuilder2+ was trained on αβ TCRs; γδ models are less reliable.");
    } else warnings.push("A TCR structure needs both chains: add or choose the partner chain.");
  } else if (chains.length === 2) model = "antibody";
  else if (roleOf(r) === "H") {
    model = "nanobody";
    info.push("heavy chain only, so it is modelled as a single domain; add a light chain for the paired Fv");
  } else warnings.push("A light chain alone cannot be modelled: add or choose a heavy-chain partner.");
  const filled = chains.reduce((a, c) => a + c.domain.filter((x) => x.filled).length, 0);
  if (filled) info.push(`${filled} residue${filled === 1 ? " comes" : "s come"} from the germline (shown faded)`);
  return { chains, model, warnings, info };
}

// ---------- card ----------
const state = new Map(); // detail index → {partner, prediction, key}
let modelsAvailable = null;

export function structureCard(results, i) {
  const r = results[i];
  if (r.error || !domainOf(r)) return "";
  const st = state.get(i) ?? {};
  const cands = partnersOf(results, i);
  if (!("partner" in st)) st.partner = defaultPartner(results, i, cands);
  state.set(i, st);
  const p = plan(results, i, st.partner);
  const opts = [`<option value="">none</option>`, ...cands.map((j) => {
    const x = results[j];
    return `<option value="${j}" ${j === st.partner ? "selected" : ""}>${esc(x.id)} · ${esc(locusOf(x))} · ${esc(x.cdr3_aa ?? "")}</option>`;
  })];
  const what = p.model ? `${p.chains.map((c) => `${esc(locusOf(c.r))} ${esc(c.r.id)}`).join(" + ")} · ${MODEL_LABEL[p.model]}${p.info.length ? ` · ${esc(p.info.join("; "))}` : ""}` : "";
  return `<section class="card structure" data-i="${i}">
    <div class="section-head"><h2>3D structure</h2>
      <div class="actions">
        ${cands.length ? `<label>Partner chain <select class="st-partner">${opts.join("")}</select></label>` : ""}
        <button type="button" class="st-run ${p.model ? "primary" : ""}" ${p.model ? "" : "disabled"}>Predict structure</button>
      </div></div>
    <p class="muted st-info">${p.model ? `${what}. Runs in your browser; the model (20 MB) downloads once and is cached.` : ""}</p>
    ${p.warnings.map((w) => `<p class="muted">${esc(w)}</p>`).join("")}
    <div class="st-status muted" role="status"></div>
    <div class="st-body hidden">
      <div class="st-viewer"></div>
      <div class="st-side">
        <div class="aln-legend st-legend">
          <span><i style="background:${COLOURS.H}"></i>FR heavy/β</span><span><i style="background:${COLOURS.L}"></i>FR light/α</span>
          <span><i style="background:${COLOURS.cdr1}"></i>CDR1</span><span><i style="background:${COLOURS.cdr2}"></i>CDR2</span><span><i style="background:${COLOURS.cdr3}"></i>CDR3</span>
          <span><i style="background:${COLOURS.selected}"></i>selected</span>
        </div>
        <div class="st-overlays">${Object.entries(OVERLAYS).map(([k, o]) => `<label><input type="checkbox" data-overlay="${k}"> <i style="background:${o.colour}"></i>${o.label}</label>`).join("")}
          <label><input type="checkbox" data-overlay="surface"> Surface</label></div>
        <div class="st-actions">
          <button type="button" class="mini st-zoom">Zoom to selection</button>
          <button type="button" class="mini st-clear">Clear selection</button>
          <button type="button" class="mini st-pdb">Download PDB</button>
          <button type="button" class="mini st-png">Download PNG</button>
        </div>
        <p class="muted st-sel"></p>
        <p class="muted st-caveat">Single model, unrefined (no energy minimisation or ensemble error estimate). Treat loop conformations, especially CDR3, as approximate.</p>
      </div>
      <div class="st-strip" title="Click or drag to select residues; Ctrl/⌘ adds to the selection"></div>
    </div>
    <div class="st-cache muted"></div>
  </section>`;
}

export function bindStructure(el, results, i, onPartnerChange) {
  const card = el.querySelector("section.structure");
  if (!card) return;
  const st = state.get(i);
  card.querySelector(".st-partner")?.addEventListener("change", (e) => {
    st.partner = e.target.value === "" ? null : +e.target.value;
    st.prediction = null;
    onPartnerChange();
  });
  card.querySelector(".st-run").addEventListener("click", () => run(card, results, i));
  refreshCache(card);
  const p = plan(results, i, st.partner);
  if (st.prediction && st.prediction.key === keyOf(p)) show(card, results, i, p, st.prediction);
}

const keyOf = (p) => `${p.model}|${p.chains.map((c) => c.domain.map((x) => x.aa).join("")).join("/")}`;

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

async function run(card, results, i) {
  const st = state.get(i);
  const p = plan(results, i, st.partner);
  if (!p.model) return;
  const status = card.querySelector(".st-status");
  const btn = card.querySelector(".st-run");
  btn.disabled = true;
  try {
    const out = await call({ type: "predict", model: p.model, chains: p.chains.map((c) => c.domain.map((x) => x.aa).join("")) }, (pr) => {
      status.textContent = pr.stage === "download" ? `Downloading ${MODEL_LABEL[p.model]} model… ${pr.total ? `${Math.round((100 * pr.loaded) / pr.total)}%` : mb(pr.loaded)}`
        : pr.stage === "load" ? "Loading model…" : "Predicting structure…";
    });
    st.prediction = { key: keyOf(p), ...out };
    status.textContent = `${MODEL_LABEL[p.model]} prediction in ${(out.ms / 1000).toFixed(1)} s.`;
    show(card, results, i, p, st.prediction);
    document.querySelectorAll("section.structure").forEach(refreshCache);
  } catch (e) {
    status.textContent = `Structure prediction failed: ${e.message}`;
  } finally {
    btn.disabled = false;
  }
}

// ---------- PDB ----------
/**
 * atom14 coordinates → PDB. `numbered`: residue numbers from the antibody numbering (with
 * insertion codes) instead of 1..n. B-factor 1.00 marks residues filled in from germline.
 */
function toPdb(p, pred, numbered) {
  const lines = [
    "REMARK   1 PREDICTED BY IMMUNEBUILDER (" + MODEL_LABEL[p.model] + ") IN RECEPTORVIEW",
    "REMARK   1 SINGLE MODEL, NOT REFINED (NO ENERGY MINIMISATION). NOT AN EXPERIMENTAL STRUCTURE.",
    "REMARK   1 B-FACTOR 1.00 = RESIDUE FILLED IN FROM GERMLINE, NOT PRESENT IN THE READ.",
  ];
  let serial = 1;
  let res = 0;
  for (const c of p.chains) {
    c.domain.forEach((x, j) => {
      const atoms = pred.residue_atoms[x.aa] ?? pred.residue_atoms.A;
      const resn = THREE[x.aa] ?? "UNK";
      const m = numbered && /^(\d+)([A-Z]?)$/.exec(x.pos);
      const resSeq = m ? +m[1] : j + 1;
      const icode = m ? m[2] || " " : " ";
      const seen = new Set();
      atoms.forEach((name, a) => {
        // glycine lists "CA" twice (slot 3 stands in for CB); write each atom name once
        if (seen.has(name)) return;
        seen.add(name);
        const o = (res * 14 + a) * 3;
        const [X, Y, Z] = [pred.atoms[o], pred.atoms[o + 1], pred.atoms[o + 2]];
        if (Number.isNaN(X)) return;
        const atomName = name.length < 4 ? ` ${name.padEnd(3)}` : name;
        lines.push(`ATOM  ${String(serial++).padStart(5)} ${atomName} ${resn} ${c.id}${String(resSeq).padStart(4)}${icode}   ${X.toFixed(3).padStart(8)}${Y.toFixed(3).padStart(8)}${Z.toFixed(3).padStart(8)}${"1.00".padStart(6)}${(x.filled ? 1 : 0).toFixed(2).padStart(6)}          ${name[0].padStart(2)}`);
      });
      res++;
    });
    lines.push(`TER   ${String(serial++).padStart(5)}      ${THREE[c.domain.at(-1).aa] ?? "UNK"} ${c.id}`);
  }
  lines.push("END");
  return lines.join("\n") + "\n";
}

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

async function show(card, results, i, p, pred) {
  const $3Dmol = await load3Dmol();
  const body = card.querySelector(".st-body");
  body.classList.remove("hidden");
  const host = card.querySelector(".st-viewer");
  host.innerHTML = "";
  const dark = matchMedia("(prefers-color-scheme: dark)").matches;
  const bg = dark ? "#171b21" : "#ffffff";
  const base = p.chains.map((c) => String(c.r.id).split(/\s/)[0].replace(/[^\w.-]+/g, "_")).join("_");
  card.querySelector(".st-pdb").onclick = () => {
    const blob = new Blob([toPdb(p, pred, true)], { type: "chemical/x-pdb" });
    save(`${base}_${p.model}.pdb`, URL.createObjectURL(blob));
  };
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
  viewer.addModel(toPdb(p, pred, false), "pdb");

  // per-residue info, keyed "chain:resi"
  const info = new Map();
  for (const c of p.chains) c.domain.forEach((x, j) => info.set(`${c.id}:${j + 1}`, { ...x, chain: c.id, role: c.role, r: c.r }));
  // overlays: read indices → residues
  const overlay = {};
  for (const k of Object.keys(OVERLAYS)) overlay[k] = new Set();
  for (const c of p.chains) {
    const byRead = new Map(c.domain.map((x, j) => [x.read, j + 1]).filter(([k]) => k != null));
    const add = (k, idx) => { const resi = byRead.get(idx); if (resi) overlay[k].add(`${c.id}:${resi}`); };
    (c.r.aa_mutations ?? []).forEach((m) => add("mutations", m.aa_index));
    (c.r.vernier ?? []).forEach((v) => add("vernier", v));
    (c.r.liabilities ?? []).forEach((l) => { for (let k = l.start; k < l.end; k++) add("liabilities", k); });
  }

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
      const sel = [...overlay[k]];
      for (const key of sel) {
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
  strip.innerHTML = p.chains.map((c) => `<div class="st-chain"><span class="lab">${c.id} · ${esc(locusOf(c.r))}</span><div class="st-res">${c.domain.map((x, j) => {
    const key = `${c.id}:${j + 1}`;
    const mark = (x.pos && (+x.pos % 10 === 0)) ? ` data-pos="${esc(x.pos)}"` : "";
    return `<span data-key="${key}" class="r-${x.region}${x.filled ? " filled" : ""}"${mark} title="${c.id} ${esc(x.pos)} ${x.aa} · ${esc(REGION_LABEL[x.region] ?? "")}${x.filled ? " · from germline" : ""}">${x.aa}</span>`;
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
    atom.hoverLabel = viewer.addLabel(`${x.chain} ${x.pos} ${THREE[x.aa] ?? x.aa}${x.filled ? " (germline)" : ""}`,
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
  card.querySelector(".st-png").onclick = () => save(`${base}_${p.model}.png`, viewer.pngURI());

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
