// receptorview UI: input handling, views, rendering, exports.
import { EXAMPLES } from "./examples.js";
import { parseText, readFile, toFasta } from "./input.js";
import { structureCard, bindStructure } from "./structure.js";

const $ = (s, el = document) => el.querySelector(s);
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
const pct = (x, d = 1) => (x == null ? "–" : `${(100 * x).toFixed(d)}%`);
const REGION_LABEL = { fwr1: "FR1", cdr1: "CDR1", fwr2: "FR2", cdr2: "CDR2", fwr3: "FR3", cdr3: "CDR3", fwr4: "FR4" };
const HEAVY_LIKE = ["IGH", "TRB", "TRD"];
const CHUNK = 25;

// ---------- worker ----------
const worker = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
let nextId = 0;
const pending = new Map();
worker.onmessage = ({ data }) => {
  const p = pending.get(data.id);
  pending.delete(data.id);
  data.error ? p.reject(new Error(data.error)) : p.resolve(data);
};
const call = (msg) => new Promise((resolve, reject) => {
  const id = nextId++;
  pending.set(id, { resolve, reject });
  worker.postMessage({ ...msg, id });
});

// ---------- state ----------
let records = [];   // input: {id, sequence, meta, overrides}
let results = [];   // annotations, results[i] belongs to records[i]
let selected = 0;
let view = "table"; // table | pairs (pairs only with cell_id / clone_id)
let loaded = null;  // {text, records, info} from the last opened file
let runToken = 0;

const seqEl = $("#seq");
const statusEl = $("#status");
const scheme = () => $("#scheme").value;
const hasPairs = () => results.some((r) => r.meta?.cell_id || r.meta?.clone_id);

// ---------- annotation ----------
async function run() {
  const text = seqEl.value.trim();
  if (!text) {
    statusEl.textContent = "Paste a sequence or open a file first, or try one of the examples.";
    seqEl.focus();
    return;
  }
  const parsed = loaded && seqEl.value === loaded.text ? loaded : parseText(text);
  records = parsed.records.map((r) => ({ ...r, overrides: {} }));
  if (!records.length) { statusEl.textContent = parsed.info || "No sequences found"; return; }
  const token = ++runToken;
  const t0 = performance.now();
  const out = [];
  for (let i = 0; i < records.length; i += CHUNK) {
    if (records.length > CHUNK) statusEl.textContent = `Annotating ${i} / ${records.length}…`;
    else statusEl.textContent = "Annotating…";
    try {
      const { result } = await call({ type: "annotate", records: records.slice(i, i + CHUNK).map(({ id, sequence, overrides }) => ({ id, sequence, overrides })), scheme: scheme() });
      if (token !== runToken) return; // superseded by a newer run
      out.push(...result);
    } catch (e) {
      statusEl.textContent = `Error: ${e.message}`;
      return;
    }
  }
  results = out.map((r, i) => ({ ...r, meta: records[i].meta }));
  selected = Math.min(selected, results.length - 1);
  if (selected < 0) selected = 0;
  if (view === "pairs" && !hasPairs()) view = "table";
  const n = results.length;
  const failed = results.filter((r) => r.error).length;
  statusEl.textContent = `${parsed.info ? parsed.info + " · " : ""}${n} sequence${n === 1 ? "" : "s"}${failed && n > 1 ? ` (${failed} not annotated)` : ""} · ${(performance.now() - t0).toFixed(0)} ms`;
  render();
}

/** Re-annotate one record after its germline choice changed. */
async function reannotate(i) {
  const rec = records[i];
  const { result } = await call({ type: "annotate", records: [{ id: rec.id, sequence: rec.sequence, overrides: rec.overrides }], scheme: scheme() });
  results[i] = { ...result[0], meta: rec.meta };
  render();
}

$("#run").addEventListener("click", () => { selected = 0; run(); });
$("#scheme").addEventListener("change", () => results.length && run());
seqEl.addEventListener("keydown", (e) => {
  if ((e.metaKey || e.ctrlKey) && e.key === "Enter") { selected = 0; run(); }
});
seqEl.addEventListener("paste", () => setTimeout(() => { selected = 0; run(); }, 0));

document.querySelectorAll("[data-example]").forEach((b) =>
  b.addEventListener("click", () => {
    const k = b.dataset.example;
    seqEl.value = k === "all" ? Object.values(EXAMPLES).join("\n") : EXAMPLES[k];
    loaded = null;
    selected = 0;
    run();
  }));

async function loadFiles(files) {
  statusEl.textContent = "Reading…";
  const all = [], infos = [];
  for (const f of files) {
    try {
      const { records: recs, info } = await readFile(f, call);
      all.push(...recs);
      infos.push(info);
    } catch (e) {
      infos.push(`${f.name}: ${e.message}`);
    }
  }
  const text = toFasta(all);
  loaded = { text, records: all, info: infos.join("; ") };
  seqEl.value = text;
  selected = 0;
  if (all.length) run();
  else statusEl.textContent = loaded.info || "No sequences found";
}
$("#file").addEventListener("change", (e) => e.target.files.length && loadFiles([...e.target.files]));
const drop = $("#drop");
["dragenter", "dragover"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add("dragging"); }));
["dragleave", "drop"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); if (t === "drop" || e.target === drop) drop.classList.remove("dragging"); }));
drop.addEventListener("drop", (e) => {
  drop.classList.remove("dragging");
  if (e.dataTransfer.files.length) loadFiles([...e.dataTransfer.files]);
});

// ---------- reference ----------
let reference = null; // {info, counts, builtins}
const REF_KEY = "receptorview-reference";
function showReference(ref) {
  reference = ref;
  const { info, counts, builtins } = ref;
  const sel = $("#ref-select");
  const group = $("#ref-builtins");
  if (builtins && group.children.length !== builtins.length) {
    group.innerHTML = builtins.map((b) => `<option value="${esc(b.id)}">${esc(b.name)}</option>`).join("");
  }
  const custom = sel.querySelector('option[value="custom"]');
  custom.hidden = info.builtin;
  custom.textContent = info.builtin ? "" : info.name;
  sel.value = info.builtin ? info.id : "custom";
  sel.title = `${info.name}: ${info.sources}`;
  $("#refs").innerHTML = Object.entries(counts)
    .map(([locus, c]) => `<span title="${locus}: ${Object.entries(c).map(([k, v]) => `${v} ${k}`).join(", ")} alleles">${locus}</span>`)
    .join("") + `<span class="src muted" title="${esc(info.sources)}">sources</span>`;
}
call({ type: "refs" }).then(({ result }) => {
  showReference(result);
  const saved = localStorage.getItem(REF_KEY);
  if (saved && saved !== result.info.id && result.builtins?.some((b) => b.id === saved)) swapReference({ type: "use-builtin", ref: saved });
});

async function swapReference(msg) {
  try {
    const { result } = await call(msg);
    showReference(result);
    if (result.info.builtin) localStorage.setItem(REF_KEY, result.info.id);
    const skipped = result.info.skipped ?? [];
    const loci = Object.keys(result.counts).join(", ");
    const note = `Using ${result.info.name} (${loci})${skipped.length ? ` · ${skipped.length} entr${skipped.length === 1 ? "y" : "ies"} skipped: ${skipped.slice(0, 3).join("; ")}${skipped.length > 3 ? " …" : ""}` : ""}`;
    if (!result.info.builtin) {
      $("#ref-msg").textContent = note;
      setTimeout(() => $("#ref-panel").classList.add("hidden"), skipped.length ? 6000 : 1500);
    }
    statusEl.textContent = note;
    if (records.length) await run();
    if (skipped.length && records.length) statusEl.textContent = `${note} · ${statusEl.textContent}`;
  } catch (e) {
    const msgEl = msg.type === "set-reference" ? $("#ref-msg") : statusEl;
    msgEl.textContent = `Could not load the reference: ${e.message}`;
    showReference(reference);
  }
}
$("#ref-select").addEventListener("change", (e) => {
  const v = e.target.value;
  if (v === "load") {
    $("#ref-panel").classList.remove("hidden");
    $("#ref-msg").textContent = "";
    $("#ref-panel").scrollIntoView({ behavior: "smooth", block: "nearest" });
    showReference(reference); // keep showing the set in use until a file is loaded
  } else if (v !== "custom") swapReference({ type: "use-builtin", ref: v });
});
$("#ref-close").addEventListener("click", () => $("#ref-panel").classList.add("hidden"));
$("#ref-file").addEventListener("change", async (e) => {
  const f = e.target.files[0];
  e.target.value = "";
  if (f) {
    $("#ref-msg").textContent = "Loading…";
    swapReference({ type: "set-reference", text: await f.text(), name: f.name.replace(/\.[^.]+$/, "") });
  }
});

// ---------- views ----------
document.querySelectorAll("[data-view]").forEach((b) => b.addEventListener("click", () => {
  view = b.dataset.view;
  render();
}));

function render() {
  const n = results.length;
  // a single sequence needs no list: its detail (with downloads) follows directly
  $("#batch").classList.toggle("hidden", n <= 1);
  $("#batch-count").textContent = `(${n})`;
  document.querySelectorAll("[data-view]").forEach((b) => b.classList.toggle("active", b.dataset.view === view));
  // one sequence: the detail below says it all
  $(".table-wrap", $("#batch")).classList.toggle("hidden", view !== "table" || n === 1);
  $(".view-toggle").classList.toggle("hidden", n === 1 || !hasPairs());
  $("#batch-hint").textContent = n > 1 && view === "table" ? "click a row for details" : "";
  $("#drop").classList.toggle("has-results", n > 0);
  $("#pairs").classList.toggle("hidden", view !== "pairs");
  const detail = $("#detail");
  if (view === "pairs") renderPairs();
  else renderTable();
  detail.innerHTML = results[selected] ? detailHTML(results[selected], selected) : "";
  detail.querySelectorAll("article.seq").forEach((a) => bindDetail(a, +a.dataset.i));
}

function select(i) {
  selected = i;
  render();
  $("#detail").scrollIntoView({ behavior: "smooth", block: "start" });
}

function renderTable() {
  const showMeta = hasPairs();
  const showD = results.some((r) => r.d);
  const showC = results.some((r) => r.c);
  const t = $("#batch-table");
  const call = (h) => `${esc(h?.call ?? "–")}${h?.forced ? " ✎" : ""}`;
  t.innerHTML = `<thead><tr><th>#</th><th>ID</th>${showMeta ? "<th>Cell</th><th>Clone</th>" : ""}<th>Locus</th><th>V</th>${showD ? "<th>D</th>" : ""}<th>J</th>${showC ? "<th>Isotype</th>" : ""}<th>CDR3 (aa)</th><th>Productive</th><th>V SHM</th><th>Completed</th></tr></thead>
  <tbody>${results.map((r, i) => `<tr data-i="${i}" class="${i === selected && results.length > 1 ? "selected" : ""}" title="Show details">
    <td>${i + 1}</td><td class="id" title="${esc(r.id)}">${esc(r.id)}</td>
    ${showMeta ? `<td class="mono">${esc(r.meta?.cell_id ?? "")}</td><td class="mono">${esc(r.meta?.clone_id ?? "")}</td>` : ""}
    <td>${esc(r.locus ?? r.chain ?? "–")}</td>
    <td class="mono">${call(r.v)}</td>${showD ? `<td class="mono">${r.d ? call(r.d) : ""}</td>` : ""}<td class="mono">${call(r.j)}</td>
    ${showC ? `<td title="${esc(r.c?.call ?? "")}">${esc(r.isotype ?? "")}</td>` : ""}
    <td class="mono">${esc(r.cdr3_aa ?? "–")}</td>
    <td>${r.error ? `<span class="badge bad" title="${esc(r.error)}">not annotated</span>` : prodBadge(r)}</td><td class="mono">${r.shm ? pct(r.shm.v_frequency) : "–"}</td>
    <td>${completionLabel(r)}</td></tr>`).join("")}</tbody>`;
  t.querySelectorAll("tbody tr").forEach((tr) => tr.addEventListener("click", () => select(+tr.dataset.i)));
}

/** Group chains by cell (or clone) and show them side by side. */
function renderPairs() {
  const groups = new Map();
  results.forEach((r, i) => {
    const key = r.meta?.cell_id ? `cell ${r.meta.cell_id}` : r.meta?.clone_id ? `clone ${r.meta.clone_id}` : null;
    if (!key) return;
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(i);
  });
  const chainCell = (i) => {
    const r = results[i];
    return `<div class="pair-chain" data-i="${i}" title="Show details">
      <div><span class="badge neutral">${esc(r.locus ?? "?")}</span> ${prodBadge(r)}</div>
      <div class="mono">${esc(r.v?.call ?? "–")} · ${esc(r.j?.call ?? "–")}</div>
      <div class="mono big-cdr3">${esc(r.cdr3_aa ?? (r.error ? "not annotated" : "–"))}</div>
      <div class="muted">${r.shm ? `V SHM ${pct(r.shm.v_frequency)}` : ""} · ${esc(r.id)}</div></div>`;
  };
  const rows = [...groups.entries()].map(([key, idx]) => {
    const heavy = idx.filter((i) => HEAVY_LIKE.includes(results[i].locus));
    const light = idx.filter((i) => !HEAVY_LIKE.includes(results[i].locus));
    const flags = [];
    if (!heavy.length) flags.push("no heavy/β/δ chain");
    if (!light.length) flags.push("no light/α/γ chain");
    if (heavy.length > 1) flags.push(`${heavy.length} heavy/β/δ chains`);
    if (light.length > 1) flags.push(`${light.length} light/α/γ chains`);
    const clones = [...new Set(idx.map((i) => results[i].meta?.clone_id).filter(Boolean))];
    return `<div class="pair">
      <div class="pair-head"><strong class="mono">${esc(key)}</strong>${clones.length && key.startsWith("cell") ? ` <span class="muted">clone ${esc(clones.join(", "))}</span>` : ""}
        ${flags.map((f) => `<span class="badge bad">${esc(f)}</span>`).join(" ")}</div>
      <div class="pair-body"><div>${heavy.map(chainCell).join("") || '<p class="empty">–</p>'}</div><div>${light.map(chainCell).join("") || '<p class="empty">–</p>'}</div></div>
    </div>`;
  });
  const el = $("#pairs");
  el.innerHTML = `<p class="muted">${groups.size} group${groups.size === 1 ? "" : "s"} · left: IGH / TRB / TRD, right: IGK / IGL / TRA / TRG</p>${rows.join("")}`;
  el.querySelectorAll(".pair-chain").forEach((c) => c.addEventListener("click", () => select(+c.dataset.i)));
}

function prodBadge(r) {
  if (r.productive === true) return `<span class="badge good">productive</span>`;
  if (r.productive === false) return `<span class="badge bad">non-productive</span>`;
  return `<span class="badge neutral">n/a</span>`;
}

function completionLabel(r) {
  const c = r.completed;
  if (!c) return "–";
  const parts = [];
  if (c.added_5prime) parts.push(`+${c.added_5prime} nt 5′`);
  if (c.added_3prime) parts.push(`+${c.added_3prime} nt 3′`);
  return parts.length ? `<span class="badge neutral">${parts.join(", ")}</span>` : "full";
}

// ---------- detail ----------
function detailHTML(r, i) {
  const parts = r.error ? [
    ["Overview", summaryCard(r)],
    ["Sequences & downloads", sequencesCard(r)],
  ] : [
    ["Overview", summaryCard(r)],
    [r.input_type === "aa" ? "Numbering" : "Alignment", alignmentCard(r)],
    ["Mutations & developability", `<div class="two">${mutationsCard(r)}${developabilityCard(r)}</div>`],
    ["3D structure", structureCard(results, i)],
    ["Sequences & downloads", sequencesCard(r)],
  ].filter(([, html]) => html && html !== '<div class="two"></div>');
  const nav = parts.length > 2 && !r.error
    ? `<nav class="secnav">${parts.map(([label], k) => `<a href="#" data-sec="${k}">${label}</a>`).join("")}</nav>` : "";
  return `<article class="seq" data-i="${i}">${nav}${parts.map(([, html], k) => `<div class="sec" data-sec="${k}">${html}</div>`).join("")}</article>`;
}

function bindDetail(el, i) {
  bindCopy(el, results[i]);
  el.querySelectorAll(".secnav a").forEach((a) => a.addEventListener("click", (e) => {
    e.preventDefault();
    el.querySelector(`.sec[data-sec="${a.dataset.sec}"]`).scrollIntoView({ behavior: "smooth", block: "start" });
  }));
  bindStructure(el, results, i, render);
  el.querySelectorAll("select.gene-pick").forEach((sel) => sel.addEventListener("change", () => {
    const seg = sel.dataset.seg;
    if (sel.value === "__keep") return;
    if (sel.value === "") delete records[i].overrides[seg];
    else records[i].overrides[seg] = sel.value;
    sel.disabled = true;
    reannotate(i);
  }));
}

function geneBox(label, h, seg) {
  if (!h) return `<div class="gene"><div class="k">${label}</div><div class="v muted">not found</div></div>`;
  const ties = h.ties.filter((t) => t !== h.call);
  const func = h.functional === false ? ` <span class="badge bad" title="Non-functional in the reference set">ORF/P</span>` : "";
  const alts = (h.alternatives ?? []).filter((a) => a.call !== h.call);
  const opts = [
    `<option value="__keep" selected>use another allele…</option>`,
    h.forced ? `<option value="">↺ back to best hit (${esc(h.alternatives?.[0]?.call ?? "")})</option>` : "",
    `<optgroup label="best first (by alignment score)">`,
    ...alts.map((a) => `<option value="${esc(a.call)}">${esc(a.call)} · ${pct(a.identity)} over ${a.length} nt</option>`),
    `</optgroup>`,
  ];
  return `<div class="gene ${h.forced ? "forced" : ""}">
    <div class="k"><span>${label}${h.forced ? ' <span class="badge neutral" title="Chosen by you, not the best hit">chosen</span>' : ""}</span>
      ${alts.length || h.forced ? `<select class="gene-pick" data-seg="${seg}" title="Re-annotate against another allele">${opts.join("")}</select>` : ""}</div>
    <div class="v">${esc(h.call)}${func}</div>
    <div class="sub">${pct(h.identity)} identity · ${h.q_end - h.q_start} nt</div>
    ${ties.length ? `<div class="ties" title="${esc(ties.join(", "))}">equally good: ${esc(ties.slice(0, 3).join(", "))}${ties.length > 3 ? ` +${ties.length - 3}` : ""}</div>` : ""}</div>`;
}

function summaryCard(r) {
  const notes = [...(r.notes ?? [])];
  const s = r.shm;
  const junction = r.junction_aa
    ? `<span class="anchor">${esc(r.junction_aa[0])}</span>${esc(r.cdr3_aa)}<span class="anchor">${esc(r.junction_aa.at(-1))}</span>`
    : "–";
  return `<section class="card summary">
    <div class="summary-top">
      <h2>${esc(r.id)}</h2>
      ${r.meta?.cell_id ? `<span class="badge neutral mono" title="cell_id">cell ${esc(r.meta.cell_id)}</span>` : ""}
      ${r.meta?.clone_id ? `<span class="badge neutral mono" title="clone_id">clone ${esc(r.meta.clone_id)}</span>` : ""}
      ${r.locus ? `<span class="badge neutral">${esc(r.locus)}</span>` : r.chain ? `<span class="badge neutral">${esc(r.chain)}</span>` : ""}
      ${r.isotype ? `<span class="badge iso" title="Constant region after J: ${esc(r.c?.ties?.join(", ") ?? "")}">${esc(r.isotype)}</span>` : ""}
      ${r.error ? `<span class="badge bad">not annotated</span>` : prodBadge(r)}
      ${r.rev_comp ? `<span class="badge neutral" title="The input was the reverse strand">reverse complemented</span>` : ""}
      ${r.stop_codon ? `<span class="badge bad">stop codon</span>` : ""}
      ${r.vj_in_frame === false ? `<span class="badge bad">V–J out of frame</span>` : ""}
      ${r.conserved_cys === false ? `<span class="badge bad">Cys104 missing</span>` : ""}
      ${r.conserved_trp_phe === false ? `<span class="badge bad">Trp/Phe118 missing</span>` : ""}
      <span class="muted">${r.input_type === "aa" ? "protein" : `${r.sequence.length} nt`} · ${esc(r.scheme.toUpperCase())} numbering${r.reference ? ` · ${esc(r.reference)}` : ""}</span>
    </div>
    ${r.error ? `<ul class="notes error"><li>${esc(r.error)}${r.error.startsWith("No V gene") && reference && !["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"].every((l) => reference.counts[l]) ? ` The reference in use (${esc(reference.info.name)}) only has ${esc(Object.keys(reference.counts).join(", "))} genes.` : ""}</li></ul>` : ""}
    ${r.input_type === "nt" && r.v ? `<div class="genes">${geneBox("V gene", r.v, "v")}${HEAVY_LIKE.includes(r.locus) ? geneBox("D gene", r.d, "d") : ""}${geneBox("J gene", r.j, "j")}${r.c ? geneBox("C gene", r.c, "c") : ""}</div>` : ""}
    ${r.error ? "" : `<div class="cdr3-box">
      <div class="stat"><span class="k" title="IMGT junction: CDR3 plus the conserved Cys104 and Trp/Phe118 (shown grey)">Junction (aa)</span><span class="big">${junction}</span></div>
      ${r.cdr3_aa ? `<div class="stat"><span class="k">CDR3 length</span><span class="v">${r.cdr3_aa.length} aa</span></div>` : ""}
      ${s ? `<div class="stat"><span class="k">V mutations (nt)</span><span class="v">${s.v_mutations} / ${s.v_aligned} · ${pct(s.v_frequency)}</span></div>
      <div class="stat"><span class="k">V mutations (aa)</span><span class="v">${s.v_aa_mutations} / ${s.v_aa_aligned} · ${pct(s.v_aa_frequency)}</span></div>` : ""}
    </div>`}
    ${regionStrip(r)}
    ${notes.length && !r.error ? `<ul class="notes">${notes.map((n) => `<li>${esc(n)}</li>`).join("")}</ul>` : ""}
  </section>`;
}

function regionStrip(r) {
  if (!r.regions?.length) return "";
  // full domain from the completed sequence; the part the read covers is drawn solid
  const c = r.completed;
  const full = new Map();
  if (c?.numbering?.length) {
    for (const n of c.numbering) {
      if (!n.region) continue;
      const x = full.get(n.region) ?? { n: 0, read: 0, aa: "" };
      x.n++;
      x.aa += c.aa[n.aa_index];
      if (!c.filled[n.aa_index]) x.read++;
      full.set(n.region, x);
    }
  } else {
    for (const x of r.regions) full.set(x.name, { n: x.aa.length, read: x.aa.length, aa: x.aa });
  }
  const total = [...full.values()].reduce((a, x) => a + x.n, 0);
  return `<div class="strip">${[...full.entries()].map(([name, x]) => {
    const part = x.read < x.n;
    const cover = Math.round((100 * x.read) / x.n);
    const title = `${REGION_LABEL[name]}: ${x.aa}${part ? ` · ${x.read} of ${x.n} aa in the read, the rest from germline` : ""}`;
    return `<div class="r-${name}${x.read === 0 ? " absent" : part ? " partial" : ""}" style="flex:${Math.max(x.n, 3) / total}${part && x.read ? `;--cover:${cover}%` : ""}" title="${esc(title)}">${REGION_LABEL[name]}<small>${part ? `${x.read}/${x.n}` : x.n} aa</small></div>`;
  }).join("")}</div>`;
}

// ---------- alignment ----------
function alignmentCard(r) {
  if (r.input_type === "aa") return proteinCard(r);
  if (!r.alignment?.length) return "";
  const cols = r.alignment;
  const frame = r.frame;
  const numByAa = new Map((r.numbering ?? []).map((n) => [n.aa_index, n]));
  const mutByQ = new Map((r.mutations ?? []).filter((m) => m.q_pos >= 0).map((m) => [m.q_pos, m]));
  const vernier = new Set(r.vernier ?? []);
  const regionAtNt = (i) => r.regions?.find((x) => i >= x.nt_start && i < x.nt_end)?.name;

  // Completed-sequence coordinates: residues and numbering for every column, including
  // bases filled in from germline (which are added as extra columns at either end).
  const c5 = r.completed;
  const useC = !!c5?.numbering?.length;
  const cNum = useC ? new Map(c5.numbering.map((n) => [n.aa_index, n])) : null;
  const readLen = useC ? r.sequence.length - c5.trimmed_5prime - c5.trimmed_3prime : 0;
  const tOf = (i) => (useC && i >= c5.trimmed_5prime && i < r.sequence.length - c5.trimmed_3prime ? i - c5.trimmed_5prime + c5.added_5prime : null);
  const fill = (t, seg) => ({ c: { q: c5.nt[t].toLowerCase(), g: c5.nt[t], s: seg, i: -2 }, t, filled: true });
  const fill5 = useC ? [...Array(c5.added_5prime).keys()].map((t) => fill(t, "V")) : [];
  const tail = useC ? Math.max(0, c5.nt.length - c5.added_5prime - readLen) : 0;
  const fill3 = useC ? [...Array(tail).keys()].map((j) => fill(c5.added_5prime + readLen + j, r.j ? "J" : "3")) : [];

  // per-column metadata
  let lastQ = -1;
  const meta = [...fill5, ...cols.map((c) => ({ c, t: c.i >= 0 ? tOf(c.i) : null })), ...fill3].map((m) => {
    const { c, t } = m;
    const qi = c.i >= 0 ? c.i : lastQ;
    if (c.i >= 0) lastQ = c.i;
    if (t != null) {
      // completed coordinates: s = residue in completed.aa, k = residue in r.aa
      const s = Math.floor(t / 3);
      const n = cNum.get(s);
      return { ...m, s, k: s - c5.aa_offset, phase: t % 3, num: n, region: n?.region || (qi >= 0 ? regionAtNt(qi) : undefined), aa: c5.aa[s], aaFilled: !!c5.filled[s] };
    }
    const k = c.i >= frame ? Math.floor((c.i - frame) / 3) : -1;
    const phase = c.i >= frame ? (c.i - frame) % 3 : -1;
    return { ...m, k, phase, num: k >= 0 ? numByAa.get(k) : null, region: qi >= 0 ? regionAtNt(qi) : undefined, aa: k >= 0 && k < r.aa.length ? r.aa[k] : "" };
  });

  const PER = document.querySelector("main").clientWidth > 1100 ? 120 : 60;
  const blocks = [];
  for (let b = 0; b < meta.length; b += PER) blocks.push(meta.slice(b, b + PER));

  const geneName = { V: r.v?.call, D: r.d?.call, J: r.j?.call, C: r.c?.call, A: "adapter", N: "N", 5: "5′", 3: "3′" };
  let prevSeg = null;
  let prevRegion = null;
  const html = blocks.map((blk) => {
    const pos = [], reg = [], qaa = [], qnt = [], gnt = [], gaa = [], gene = [];
    let posFree = 0;
    blk.forEach((m, j) => {
      const { c, k, phase } = m;
      // numbering row: label at codon start, if room
      const num = phase === 0 ? m.num : null;
      if (num && j >= posFree && (/[A-Z]$/.test(num.position) || +num.position % 5 === 0 || num.position === "1")) {
        pos.push(`<span><small>${num.position}</small></span>`);
        posFree = j + num.position.length + 1;
      } else pos.push(`<span></span>`);
      // region row
      const regName = m.region;
      const first = regName && regName !== prevRegion;
      reg.push(`<span class="${regName ? `r-${regName}` : ""}">${first ? `<small>${REGION_LABEL[regName]}</small>` : ""}</span>`);
      prevRegion = regName;
      // amino acids at codon middle
      const qAa = phase === 1 ? m.aa ?? "" : "";
      const inRead = k >= 0 && k < r.aa.length && !m.aaFilled;
      const gAa = phase === 1 ? (inRead ? r.germline_aa?.[k] : m.aaFilled ? qAa : null) : null;
      const aaMut = qAa && gAa && qAa !== gAa;
      const isV = qAa && inRead && vernier.has(k);
      qaa.push(`<span class="${qAa === "*" ? "stop" : aaMut ? "aa-mut" : ""}${isV ? " vernier" : ""}${m.aaFilled ? " filled" : ""}" ${qAa ? `title="${esc(m.num?.position ?? "")} ${qAa}${isV ? " · Vernier residue" : ""}${m.aaFilled ? " · from germline, not in the read" : ""}"` : ""}>${qAa}</span>`);
      gaa.push(`<span class="dim">${phase === 1 && gAa ? (aaMut ? gAa : "·") : ""}</span>`);
      // nucleotides
      const mut = c.i >= 0 ? mutByQ.get(c.i) : null;
      const flank = c.s === "5" || c.s === "3" || c.s === "A";
      const qCls = m.filled ? "filled" : mut ? `m-${mut.kind === "?" ? "R" : mut.kind}` : flank ? "dim" : "";
      const title = m.filled ? "from germline: not in the read (completed sequence)" : c.i >= 0 ? `query ${c.i + 1}${mut ? ` · ${mut.from}>${mut.to} (${mut.kind})${mut.aa_change ? " " + mut.aa_change : ""}` : ""}` : "deletion";
      qnt.push(`<span class="${qCls}" title="${esc(title)}">${c.q}</span>`);
      const g = c.g === " " ? "" : c.g === c.q && !m.filled ? "." : c.g;
      gnt.push(`<span class="${c.g === c.q ? "dim" : ""}">${g}</span>`);
      // gene row
      const seg = c.s;
      gene.push(seg !== prevSeg ? (geneName[seg] ?? seg) : null);
      prevSeg = seg;
    });
    // gene row: labels may be wider than a column; pad remaining columns
    // labels are drawn in a smaller font and overflow into the following (blank) cells
    let gHtml = "", skip = 0;
    gene.forEach((label, j) => {
      const s = blk[j].c.s;
      if (label) {
        gHtml += `<span class="s-${s}"><small>${esc(label)}</small></span>`;
        skip = Math.ceil(label.length * 0.85);
      } else if (skip > 0) {
        skip--;
        gHtml += `<span></span>`;
      } else gHtml += `<span class="s-${s}">${s === "N" ? "·" : s === "5" || s === "3" ? "" : s === "A" ? "┄" : "─"}</span>`;
    });
    const row = (cls, label, cells) => `<div class="lab">${label}</div><div class="row ${cls}">${Array.isArray(cells) ? cells.join("") : cells}</div>`;
    return `<div class="aln-block">
      ${row("pos", esc(r.scheme.toUpperCase()), pos)}
      ${row("reg", "Region", reg)}
      ${row("", "Query aa", qaa)}
      ${row("", "Query nt", qnt)}
      ${row("", "Germline nt", gnt)}
      ${row("", "Germline aa", gaa)}
      ${row("generow", "Gene", gHtml)}
    </div>`;
  }).join("");

  return `<section class="card">
    <div class="section-head"><h2>Alignment to germline</h2></div>
    <div class="aln-legend">
      <span><i style="background:var(--mut-r)"></i>replacement</span>
      <span><i style="background:var(--mut-s)"></i>silent</span>
      <span><i style="background:var(--warn)"></i>indel</span>
      <span><i style="background:var(--cdr1)"></i>CDR1</span>
      <span><i style="background:var(--cdr2)"></i>CDR2</span>
      <span><i style="background:var(--cdr3)"></i>CDR3</span>
      ${r.vernier?.length ? `<span><u class="vernier-key">X</u> Vernier residue</span>` : ""}
      <span>“.” = identical to germline</span>
      ${fill5.length || fill3.length ? `<span><span class="filled mono">acg</span> = from germline, not in the read (${[fill5.length && `${fill5.length} nt 5′`, fill3.length && `${fill3.length} nt 3′`].filter(Boolean).join(", ")})</span>` : ""}
    </div>
    <div class="aln">${html}</div>
  </section>`;
}

function proteinCard(r) {
  if (!r.numbering?.length) return "";
  const byAa = new Map(r.numbering.map((n) => [n.aa_index, n]));
  const chunks = [];
  for (let i = 0; i < r.aa.length; i += 60) {
    const idx = [...Array(Math.min(60, r.aa.length - i)).keys()].map((j) => i + j);
    let free = 0;
    const pos = idx.map((k, j) => {
      const n = byAa.get(k);
      if (n && j >= free && (+n.position % 5 === 0 || /[A-Z]$/.test(n.position))) { free = j + n.position.length + 1; return `<span>${n.position}</span>`; }
      return "<span></span>";
    }).join("");
    const vern = new Set(r.vernier ?? []);
    const aa = idx.map((k) => `<span class="${byAa.get(k) ? `r-${byAa.get(k).region}` : "dim"}${vern.has(k) ? " vernier" : ""}" title="${esc(byAa.get(k)?.position ?? "")}${vern.has(k) ? " · Vernier residue" : ""}">${r.aa[k]}</span>`).join("");
    chunks.push(`<div class="aln-block"><div class="lab">${esc(r.scheme.toUpperCase())}</div><div class="row pos">${pos}</div><div class="lab">Sequence</div><div class="row">${aa}</div></div>`);
  }
  return `<section class="card"><div class="section-head"><h2>Numbered sequence</h2></div>
    ${r.vernier?.length ? `<div class="aln-legend"><span><u class="vernier-key">X</u> Vernier residue (Foote &amp; Winter)</span></div>` : ""}
    <div class="aln">${chunks.join("")}</div></section>`;
}

// ---------- mutations ----------
function mutationsCard(r) {
  if (r.input_type === "aa") return "";
  const s = r.shm;
  const muts = r.mutations ?? [];
  const rs = s ? `<div class="props">
      <div class="stat"><span class="k">R / S in CDRs</span><span class="v">${s.r_cdr} / ${s.s_cdr}</span></div>
      <div class="stat"><span class="k">R / S in FRs</span><span class="v">${s.r_fr} / ${s.s_fr}</span></div>
      <div class="stat"><span class="k">Indels (V)</span><span class="v">${s.insertions} ins · ${s.deletions} del</span></div>
      <div class="stat"><span class="k">aa changes (V+J)</span><span class="v">${r.aa_mutations.length}</span></div>
    </div>` : "";
  const aaList = r.aa_mutations.length
    ? `<p class="mono" style="word-break:break-word">${r.aa_mutations.map((m) => `<span class="${m.region.startsWith("cdr") ? "sev-medium" : ""}" title="${REGION_LABEL[m.region] ?? ""}">${m.from}${m.position || m.aa_index + 1}${m.to}</span>`).join(" ")}</p>`
    : "";
  const vset = new Set(r.vernier ?? []);
  const vMuts = (r.aa_mutations ?? []).filter((m) => vset.has(m.aa_index));
  const vernierNote = r.vernier?.length
    ? `<p class="muted" style="font-size:13px">Vernier residues: ${r.vernier.length}, changed from germline: ${vMuts.length ? `<span class="mono sev-medium">${vMuts.map((m) => `${m.from}${m.position || m.aa_index + 1}${m.to}`).join(" ")}</span>` : "none"}</p>`
    : "";
  const table = muts.length
    ? `<details class="more-table"><summary>All ${muts.length} nucleotide mutation${muts.length === 1 ? "" : "s"}</summary><div class="table-wrap" style="max-height:320px;overflow-y:auto"><table><thead><tr><th>Gene</th><th>Germline pos</th><th>Change</th><th>Type</th><th>Region</th><th>${esc(r.scheme.toUpperCase())}</th><th>aa</th></tr></thead><tbody>
      ${muts.map((m) => `<tr><td>${m.segment}</td><td class="mono">${m.g_pos || ""}</td><td class="mono">${m.from}&gt;${m.to}</td>
        <td>${{ R: "replacement", S: "silent", I: "insertion", D: "deletion", "?": "?" }[m.kind]}</td>
        <td>${REGION_LABEL[m.region] ?? ""}</td><td class="mono">${esc(m.position)}</td><td class="mono">${esc(m.aa_change)}</td></tr>`).join("")}
      </tbody></table></div></details>`
    : `<p class="empty">No mutations relative to the assigned germline.</p>`;
  return `<section class="card"><h3>Somatic mutations</h3>${rs}${aaList}${vernierNote}${table}</section>`;
}

// ---------- developability ----------
function developabilityCard(r) {
  const p = r.properties;
  if (!p) return "";
  const liab = r.liabilities ?? [];
  return `<section class="card">
    <h3>Developability <span class="muted">(variable domain, sequence-based)</span></h3>
    <div class="props">
      <div class="stat"><span class="k">pI</span><span class="v">${p.isoelectric_point.toFixed(2)}</span></div>
      <div class="stat"><span class="k">Charge pH 7.4</span><span class="v">${p.charge_ph7_4 > 0 ? "+" : ""}${p.charge_ph7_4.toFixed(1)}</span></div>
      <div class="stat"><span class="k">GRAVY</span><span class="v">${p.gravy.toFixed(3)}</span></div>
      <div class="stat"><span class="k">MW</span><span class="v">${(p.molecular_weight / 1000).toFixed(2)} kDa</span></div>
      <div class="stat"><span class="k">ε280</span><span class="v">${p.extinction_280.toFixed(0)}</span></div>
      <div class="stat"><span class="k">Length</span><span class="v">${p.length} aa</span></div>
    </div>
    ${hydroPlot(r)}
    ${liab.length ? `<div class="table-wrap"><table><thead><tr><th>Liability</th><th>Motif</th><th>Position</th><th>Region</th><th>Severity</th></tr></thead><tbody>
      ${liab.map((l) => `<tr><td>${esc(l.kind)}</td><td class="mono">${esc(l.motif)}</td><td class="mono">${esc(l.position || l.start + 1)}</td><td>${REGION_LABEL[l.region] ?? ""}</td><td class="sev-${l.severity}">${l.severity}</td></tr>`).join("")}
      </tbody></table></div>` : `<p class="empty">No liability motifs found.</p>`}
  </section>`;
}

function hydroPlot(r) {
  const h = r.properties.hydropathy;
  if (h.length < 10) return "";
  const W = 600, H = 140, pad = 18;
  const win = 7;
  const smooth = h.map((_, i) => {
    const a = Math.max(0, i - (win >> 1)), b = Math.min(h.length, i + (win >> 1) + 1);
    return h.slice(a, b).reduce((s, x) => s + x, 0) / (b - a);
  });
  const x = (i) => pad + (i / (h.length - 1)) * (W - 2 * pad);
  const y = (v) => H / 2 - (v / 4.5) * (H / 2 - pad);
  const offset = r.regions?.length ? r.regions[0].aa_start : 0;
  const bands = (r.regions ?? []).filter((g) => g.name.startsWith("cdr")).map((g) =>
    `<rect x="${x(g.aa_start - offset)}" y="${pad / 2}" width="${Math.max(1, x(g.aa_end - offset) - x(g.aa_start - offset))}" height="${H - pad}" fill="var(--${g.name})" opacity="0.7"><title>${REGION_LABEL[g.name]}</title></rect>
     <text x="${x(g.aa_start - offset) + 2}" y="${H - 4}">${REGION_LABEL[g.name]}</text>`).join("");
  const d = smooth.map((v, i) => `${i ? "L" : "M"}${x(i).toFixed(1)},${y(v).toFixed(1)}`).join("");
  return `<div class="hydro"><svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Kyte-Doolittle hydropathy, window ${win}">
    ${bands}
    <line class="axis" x1="${pad}" x2="${W - pad}" y1="${y(0)}" y2="${y(0)}"/>
    <text x="2" y="${y(3) + 3}">+3</text><text x="2" y="${y(-3) + 3}">−3</text>
    <path class="curve" d="${d}"/>
  </svg><p class="muted" style="margin:0 0 .75rem;font-size:12px">Kyte–Doolittle hydropathy (window ${win}); above the line is hydrophobic.</p></div>`;
}

// ---------- sequences & downloads ----------
function sequencesCard(r) {
  const items = [];
  const c = r.completed;
  const nt = r.input_type === "nt";
  if (c) items.push(["completed", "Completed V(D)J", c.nt, c.aa, c.notes.length ? c.notes.join("; ") : "nothing missing: the read covers the full V(D)J"]);
  if (r.germline_nt) items.push(["germline", "Germline-reverted", r.germline_nt, r.germline_translation, "V/D/J replaced by germline; N/P nucleotides kept from the read"]);
  for (const g of r.regions ?? []) items.push([g.name, REGION_LABEL[g.name], g.nt, g.aa, g.partial ? "only partly in the read" : ""]);
  if (r.junction) items.push(["junction", "Junction", r.junction, r.junction_aa, ""]);
  if (nt) items.push(["input", r.rev_comp ? "Read (reverse complemented)" : "Read", r.sequence, r.aa, `translated in frame ${r.frame + 1}`]);
  else items.push(["input", "Input protein", "", r.sequence, ""]);
  const row = ([k, label, n, aa, note]) => `<details class="seqrow">
    <summary><span class="name">${esc(label)}</span><span class="preview mono">${esc(aa || n)}</span>
      <span class="btns">${n && nt ? `<button class="mini" data-copy="${k}:nt">copy nt</button>` : ""}${aa ? `<button class="mini" data-copy="${k}:aa">copy aa</button>` : ""}</span></summary>
    <div class="full">${note ? `<small>${esc(note)}</small>` : ""}
      ${n && nt ? `<div class="mono">${esc(n)}</div>` : ""}
      ${aa ? `<div class="mono">${k === "completed" && c?.filled?.some(Boolean) ? filledAa(c) : esc(aa)}</div>` : ""}</div>
  </details>`;
  return `<section class="card">
    <div class="section-head"><h2>Sequences &amp; downloads</h2>
      <div class="actions">${c ? `<button type="button" data-dl="completed" title="FR1 codon 1 to the end of J, missing ends filled from germline">Completed FASTA</button>` : ""}
      <button type="button" data-dl="airr">AIRR TSV</button><button type="button" data-dl="json">JSON</button></div></div>
    <p class="muted hint">Click a row to see the full nucleotide and protein sequence.</p>
    <div class="seqrows">${items.map(row).join("")}</div></section>`;
}

/** Completed protein with germline-filled residues shown faded. */
function filledAa(c) {
  const n = c.filled.filter(Boolean).length;
  return [...c.aa].map((x, i) => (c.filled[i] ? `<span class="filled">${esc(x)}</span>` : esc(x))).join("") +
    `<small>${n} of ${c.aa.length} residues (faded) come from the germline, not the read</small>`;
}

function bindCopy(el, r) {
  const lookup = (key) => {
    const [k, kind] = key.split(":");
    if (k === "completed") return kind === "nt" ? r.completed.nt : r.completed.aa;
    if (k === "germline") return kind === "nt" ? r.germline_nt : r.germline_translation;
    if (k === "junction") return kind === "nt" ? r.junction : r.junction_aa;
    if (k === "input") return kind === "nt" ? r.sequence : r.input_type === "nt" ? r.aa : r.sequence;
    const g = r.regions.find((x) => x.name === k);
    return kind === "nt" ? g.nt : g.aa;
  };
  el.querySelectorAll("[data-copy]").forEach((b) => b.addEventListener("click", async (e) => {
    e.preventDefault();
    await navigator.clipboard.writeText(lookup(b.dataset.copy));
    const t = b.textContent;
    b.textContent = "copied";
    setTimeout(() => (b.textContent = t), 900);
  }));
  el.querySelectorAll("[data-dl]").forEach((b) => b.addEventListener("click", () => {
    if (b.dataset.dl === "completed") download(`${safe(r.id)}_completed.fasta`, completedFasta([r]));
    else if (b.dataset.dl === "json") download(`${safe(r.id)}.json`, JSON.stringify(r, null, 1), "application/json");
    else download(`${safe(r.id)}_airr.tsv`, airrTsv([r]));
  }));
}

const firstWord = (s) => String(s).trim().split(/\s+/)[0] || "sequence";
const safe = (s) => String(s).split(/\s/)[0].replace(/[^\w.-]+/g, "_") || "sequence";

function download(name, text, type = "text/plain") {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type }));
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

const wrap = (s, n = 60) => s.match(new RegExp(`.{1,${n}}`, "g"))?.join("\n") ?? "";

function completedFasta(rs) {
  return rs.filter((r) => r.completed).map((r) => {
    const c = r.completed;
    const desc = [r.v?.call, r.d?.call, r.j?.call].filter(Boolean).join(" ");
    const fix = c.notes.length ? ` [${c.notes.join("; ")}]` : "";
    const id = firstWord(r.id);
    return `>${id} ${desc}${fix}\n${wrap(c.nt)}\n>${id}_aa ${desc}\n${wrap(c.aa)}\n`;
  }).join("");
}

const revcomp = (s) => [...s].reverse().map((b) => ({ A: "T", T: "A", G: "C", C: "G" })[b] ?? "N").join("");

function airrTsv(rs) {
  const cols = ["sequence_id", "sequence", "rev_comp", "productive", "locus", "v_call", "d_call", "j_call", "c_call", "cell_id", "clone_id",
    "sequence_alignment", "germline_alignment", "junction", "junction_aa", "junction_length", "v_cigar", "d_cigar", "j_cigar",
    "stop_codon", "vj_in_frame", "v_score", "v_identity", "d_score", "d_identity", "j_score", "j_identity",
    "v_sequence_start", "v_sequence_end", "v_germline_start", "v_germline_end",
    "d_sequence_start", "d_sequence_end", "d_germline_start", "d_germline_end",
    "j_sequence_start", "j_sequence_end", "j_germline_start", "j_germline_end",
    "c_score", "c_identity", "c_sequence_start", "c_sequence_end", "c_germline_start", "c_germline_end",
    "fwr1", "fwr1_aa", "cdr1", "cdr1_aa", "fwr2", "fwr2_aa", "cdr2", "cdr2_aa", "fwr3", "fwr3_aa", "cdr3", "cdr3_aa", "fwr4", "fwr4_aa",
    "sequence_aa", "germline_reverted", "germline_reverted_aa", "completed_sequence", "completed_sequence_aa", "completion_note",
    "v_mutations", "v_mutation_frequency", "v_mutations_aa", "r_cdr", "s_cdr", "r_fwr", "s_fwr", "numbering_scheme", "germline_reference"];
  const tf = (b) => (b == null ? "" : b ? "T" : "F");
  const hit = (p, h, o) => {
    if (!h) return;
    o[`${p}_call`] = h.ties.join(",");
    o[`${p}_score`] = h.score;
    o[`${p}_identity`] = (100 * h.identity).toFixed(2);
    o[`${p}_sequence_start`] = h.q_start + 1;
    o[`${p}_sequence_end`] = h.q_end;
    o[`${p}_germline_start`] = h.g_start + 1;
    o[`${p}_germline_end`] = h.g_end;
  };
  const rows = rs.map((r) => {
    const o = {
      sequence_id: firstWord(r.id),
      cell_id: r.meta?.cell_id, clone_id: r.meta?.clone_id,
      sequence: r.input_type === "nt" && r.rev_comp ? revcomp(r.sequence) : r.sequence,
      rev_comp: tf(r.rev_comp), productive: tf(r.productive), locus: r.locus ?? r.chain ?? "",
      junction: r.junction, junction_aa: r.junction_aa, junction_length: r.junction?.length,
      stop_codon: tf(r.stop_codon), vj_in_frame: tf(r.vj_in_frame),
      cdr3: r.cdr3, cdr3_aa: r.cdr3_aa, sequence_aa: r.aa,
      germline_reverted: r.germline_nt, germline_reverted_aa: r.germline_translation,
      completed_sequence: r.completed?.nt, completed_sequence_aa: r.completed?.aa, completion_note: r.completed?.notes.join("; "),
      v_mutations: r.shm?.v_mutations, v_mutation_frequency: r.shm?.v_frequency?.toFixed(4), v_mutations_aa: r.aa_mutations?.map((m) => `${m.from}${m.position}${m.to}`).join(","),
      r_cdr: r.shm?.r_cdr, s_cdr: r.shm?.s_cdr, r_fwr: r.shm?.r_fr, s_fwr: r.shm?.s_fr, numbering_scheme: r.scheme, germline_reference: r.reference,
    };
    hit("v", r.v, o); hit("d", r.d, o); hit("j", r.j, o); hit("c", r.c, o);
    for (const g of r.regions ?? []) if (g.name !== "cdr3" || !o.cdr3) { o[g.name] = r.input_type === "nt" ? g.nt : ""; o[`${g.name}_aa`] = g.aa; }
    return cols.map((c) => String(o[c] ?? "").replace(/[\t\n]/g, " ")).join("\t");
  });
  return [cols.join("\t"), ...rows].join("\n") + "\n";
}

$("#dl-airr").addEventListener("click", () => download("receptorview_airr.tsv", airrTsv(results)));
$("#dl-completed").addEventListener("click", () => download("receptorview_completed.fasta", completedFasta(results)));
$("#dl-json").addEventListener("click", () => download("receptorview.json", JSON.stringify(results, null, 1), "application/json"));
