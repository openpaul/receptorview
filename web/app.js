// receptorview page: events and HTML. Parsing, annotation, view data and downloads come from
// the WASM module in worker.js, which also keeps the input and results.
import { EXAMPLES } from "./examples.js";
import { structureCard, bindStructure } from "./structure.js";
import { ab, gloss, titleAttr } from "./glossary.js";
import "./tooltip.js";

const $ = (s, el = document) => el.querySelector(s);
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
const pct = (x, d = 1) => (x == null ? "–" : `${(100 * x).toFixed(d)}%`);
const plural = (n, word, many = `${word}s`) => `${n} ${n === 1 ? word : many}`;
const CHUNK = 25;

// ---------- worker ----------
const worker = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
let nextId = 0;
const pending = new Map();
worker.onmessage = ({ data }) => {
  const p = pending.get(data.id);
  pending.delete(data.id);
  data.error ? p.reject(new Error(data.error)) : p.resolve(data.result);
};
/** Call an exported WASM function in the worker. */
const call = (fn, ...args) => new Promise((resolve, reject) => {
  const id = nextId++;
  pending.set(id, { resolve, reject });
  worker.postMessage({ id, fn, args });
});

// ---------- state ----------
let rows = [];        // table rows, one per input record
let selected = 0;
let view = "table";   // table | pairs (pairs only with cell_id / clone_id)
let input = null;     // {text, info}: what the worker holds as input
let runToken = 0;
let detailToken = 0;
const partners = new Map(); // sequence → chosen 3D partner (-2 none)

const seqEl = $("#seq");
/** The status line: in the input card and under the list. */
const setStatus = (text) => { $("#status").textContent = text; $("#list-status").textContent = text; };
const scheme = () => $("#scheme").value;
const hasPairs = () => rows.some((r) => r.cell_id || r.clone_id);

// ---------- annotation ----------
async function run() {
  const token = ++runToken;
  const text = seqEl.value.trim();
  if (!text) {
    setStatus("Paste a sequence or open a file first, or try one of the examples.");
    seqEl.focus();
    return;
  }
  if (seqEl.value !== input?.text) {
    const { info } = await call("load_text", text);
    input = { text: seqEl.value, info };
    partners.clear();
  }
  const t0 = performance.now();
  const out = [];
  try {
    for (let i = 0; ; i += CHUNK) {
      setStatus(i ? `Annotating ${i}…` : "Annotating…");
      const part = await call("annotate_range", i, i + CHUNK, scheme());
      if (token !== runToken) return; // superseded by a newer run
      out.push(...part);
      if (part.length < CHUNK) break;
    }
  } catch (e) {
    setStatus(`Error: ${e.message}`);
    return;
  }
  rows = out;
  selected = Math.max(0, Math.min(selected, rows.length - 1));
  if (rows.length) showInput = false;
  if (view === "pairs" && !hasPairs()) view = "table";
  const n = rows.length;
  const failed = rows.filter((r) => r.error).length;
  setStatus(!n ? input.info || "No sequences found"
    : `${input.info ? input.info + " · " : ""}${plural(n, "sequence")}${failed && n > 1 ? ` (${failed} not annotated)` : ""} · ${(performance.now() - t0).toFixed(0)} ms`);
  render();
}

const start = () => { selected = 0; run(); };
$("#run").addEventListener("click", start);
$("#scheme").addEventListener("change", () => rows.length && run());
seqEl.addEventListener("keydown", (e) => { if ((e.metaKey || e.ctrlKey) && e.key === "Enter") start(); });
seqEl.addEventListener("paste", () => setTimeout(start, 0));
document.querySelectorAll("[data-example]").forEach((b) => b.addEventListener("click", () => {
  const k = b.dataset.example;
  seqEl.value = k === "all" ? Object.values(EXAMPLES).join("\n") : EXAMPLES[k];
  start();
}));

async function loadFiles(files) {
  setStatus("Reading…");
  await call("clear_input");
  const infos = [];
  for (const f of files) {
    try {
      if (/\.parquet$/i.test(f.name)) {
        const { parquetReadObjects, compressors } = await import("./vendor/hyparquet.js");
        const objs = await parquetReadObjects({ file: await f.arrayBuffer(), compressors });
        const header = Object.keys(objs[0] ?? {});
        const table = [header, ...objs.map((o) => header.map((h) => (o[h] == null ? "" : String(o[h]))))];
        infos.push(await call("add_rows", f.name, JSON.stringify(table)));
      } else infos.push(await call("add_file", f.name, new Uint8Array(await f.arrayBuffer())));
    } catch (e) {
      infos.push(e.message);
    }
  }
  const text = await call("input_fasta");
  input = { text, info: infos.join("; ") };
  partners.clear();
  seqEl.value = text;
  if (text) start();
  else setStatus(input.info || "No sequences found");
}
$("#file").addEventListener("change", (e) => e.target.files.length && loadFiles([...e.target.files]));
// files can be dropped anywhere in the window
const hasFiles = (e) => [...(e.dataTransfer?.types ?? [])].includes("Files");
let dragDepth = 0;
addEventListener("dragenter", (e) => { if (hasFiles(e)) { e.preventDefault(); dragDepth++; document.body.classList.add("dragging"); } });
addEventListener("dragover", (e) => { if (hasFiles(e)) e.preventDefault(); });
addEventListener("dragleave", () => { if (--dragDepth <= 0) { dragDepth = 0; document.body.classList.remove("dragging"); } });
addEventListener("drop", (e) => {
  if (!hasFiles(e)) return;
  e.preventDefault();
  dragDepth = 0;
  document.body.classList.remove("dragging");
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
call("reference_summary").then((ref) => {
  showReference(ref);
  const saved = localStorage.getItem(REF_KEY);
  if (saved && saved !== ref.info.id && ref.builtins?.some((b) => b.id === saved)) swapReference("use_builtin", saved);
});

async function swapReference(fn, ...args) {
  try {
    const ref = await call(fn, ...args);
    showReference(ref);
    if (ref.info.builtin) localStorage.setItem(REF_KEY, ref.info.id);
    const skipped = ref.info.skipped ?? [];
    const note = `Using ${ref.info.name} (${Object.keys(ref.counts).join(", ")})${skipped.length ? ` · ${plural(skipped.length, "entry", "entries")} skipped: ${skipped.slice(0, 3).join("; ")}${skipped.length > 3 ? " …" : ""}` : ""}`;
    if (!ref.info.builtin) {
      $("#ref-msg").textContent = note;
      setTimeout(() => $("#ref-panel").close(), skipped.length ? 6000 : 1500);
    }
    setStatus(note);
    if (rows.length) await run();
    if (skipped.length && rows.length) setStatus(`${note} · ${$("#status").textContent}`);
  } catch (e) {
    { const msg = `Could not load the reference: ${e.message}`; fn === "set_reference" ? ($("#ref-msg").textContent = msg) : setStatus(msg); }
    showReference(reference);
  }
}
$("#ref-select").addEventListener("change", (e) => {
  const v = e.target.value;
  if (v === "load") {
    $("#ref-msg").textContent = "";
    $("#ref-panel").showModal();
    showReference(reference); // keep showing the set in use until a file is loaded
  } else if (v !== "custom") swapReference("use_builtin", v);
});
$("#ref-close").addEventListener("click", () => $("#ref-panel").close());
$("#about").addEventListener("click", () => $("#about-dialog").showModal());
document.querySelectorAll("dialog").forEach((d) => {
  d.querySelector(".dialog-close")?.addEventListener("click", () => d.close());
  d.addEventListener("click", (e) => e.target === d && d.close()); // click on the backdrop
});
$("#ref-file").addEventListener("change", async (e) => {
  const f = e.target.files[0];
  e.target.value = "";
  if (f) {
    $("#ref-msg").textContent = "Loading…";
    swapReference("set_reference", await f.text(), f.name.replace(/\.[^.]+$/, ""));
  }
});

// ---------- layout ----------
const workspace = $("#workspace");
let showInput = true; // the input card is shown until there are results, then on request

function layout() {
  const n = rows.length;
  workspace.classList.toggle("empty", n === 0);
  $("#drop").classList.toggle("hidden", n > 0 && !showInput);
  $("#show-input").classList.toggle("active", n > 0 && showInput);
  $("#show-input").classList.toggle("hidden", n === 0);
  $("#export-menu").classList.toggle("hidden", n === 0);
}
$("#show-input").addEventListener("click", () => {
  showInput = !showInput;
  layout();
  if (showInput) { $("#main").scrollTo({ top: 0 }); seqEl.focus(); }
});

// the list's width: drag the splitter (or use the arrow keys on it); remembered
const LIST_W = "receptorview-list-width";
const setListWidth = (px) => {
  const w = Math.round(Math.max(260, Math.min(px, innerWidth * 0.7)));
  workspace.style.setProperty("--list-w", `${w}px`);
  return w;
};
if (localStorage.getItem(LIST_W)) setListWidth(+localStorage.getItem(LIST_W));
const splitter = $("#splitter");
splitter.addEventListener("pointerdown", (e) => {
  e.preventDefault();
  splitter.setPointerCapture(e.pointerId);
  const left = workspace.getBoundingClientRect().left;
  const move = (ev) => localStorage.setItem(LIST_W, setListWidth(ev.clientX - left));
  splitter.addEventListener("pointermove", move);
  splitter.addEventListener("pointerup", () => splitter.removeEventListener("pointermove", move), { once: true });
});
splitter.addEventListener("keydown", (e) => {
  const d = { ArrowLeft: -32, ArrowRight: 32 }[e.key];
  if (!d) return;
  e.preventDefault();
  localStorage.setItem(LIST_W, setListWidth($("#batch").offsetWidth + d));
});

// Expand: the list takes the whole window with every column
const setWide = (on) => {
  workspace.classList.toggle("wide", on);
  $("#widen").textContent = on ? "Back to details" : "Expand";
  renderList();
};
$("#widen").addEventListener("click", () => setWide(!workspace.classList.contains("wide")));

// ---------- results list ----------
document.querySelectorAll("[data-view]").forEach((b) => b.addEventListener("click", () => { view = b.dataset.view; render(); }));

let sort = { key: null, dir: 1 }; // dir 1 ascending, -1 descending
let order = [];                   // indices of rows as listed: filtered, then sorted

const prodState = (r) => (r.error ? "failed" : r.productive === true ? "productive" : r.productive === false ? "non-productive" : "n/a");
/** The text a row is matched against by the filter. */
const haystack = (r) => [r.id, r.locus, r.v?.call, r.d?.call, r.j?.call, r.c_call, r.isotype, r.cdr3_aa, r.cell_id, r.clone_id, prodState(r)]
  .filter(Boolean).join(" ").toLowerCase();

/** List columns. `wide`: only shown in the expanded list. `when`: only if the data has it. `sort`: value to sort by. */
const COLUMNS = [
  { key: "#", title: "Row number in the input", wide: true, sort: (r, i) => i, cell: (r, i) => `<td class="num">${i + 1}</td>` },
  { key: "ID", sort: (r) => r.id.toLowerCase(), cell: (r) => `<td class="id" title="${esc(r.id)}">${esc(r.id)}</td>` },
  { key: "Cell", wide: true, when: () => rows.some((r) => r.cell_id), sort: (r) => r.cell_id ?? "", cell: (r) => `<td class="mono">${esc(r.cell_id)}</td>` },
  { key: "Clone", wide: true, when: () => rows.some((r) => r.clone_id), sort: (r) => r.clone_id ?? "", cell: (r) => `<td class="mono">${esc(r.clone_id)}</td>` },
  { key: "Locus", wide: true, sort: (r) => r.locus ?? "~", cell: (r) => `<td${titleAttr(r.locus)}>${esc(r.locus ?? "–")}</td>` },
  { key: "V", sort: (r) => r.v?.call ?? "~", cell: (r) => `<td class="mono">${callOf(r.v)}</td>` },
  { key: "D", wide: true, when: () => rows.some((r) => r.d), sort: (r) => r.d?.call ?? "~", cell: (r) => `<td class="mono">${r.d ? callOf(r.d) : ""}</td>` },
  { key: "J", sort: (r) => r.j?.call ?? "~", cell: (r) => `<td class="mono">${callOf(r.j)}</td>` },
  { key: "Isotype", wide: true, when: () => rows.some((r) => r.c_call), sort: (r) => r.isotype ?? "~", cell: (r) => `<td title="${esc(r.c_call)}">${esc(r.isotype)}</td>` },
  { key: "CDR3 (aa)", sort: (r) => r.cdr3_aa ?? "~", cell: (r) => `<td class="mono">${esc(r.cdr3_aa ?? "–")}</td>` },
  { key: "CDR3 length", title: "CDR3 length in amino acids", wide: true, sort: (r) => r.cdr3_aa?.length ?? -1, cell: (r) => `<td class="num">${r.cdr3_aa?.length ?? "–"}</td>` },
  { key: "Productive", short: "Prod.", sort: (r) => prodState(r), cell: (r) => `<td>${workspace.classList.contains("wide") ? prodBadge(r) : prodMark(r)}</td>` },
  { key: "V SHM", short: "SHM", sort: (r) => r.v_shm ?? -1, cell: (r) => `<td class="num mono">${pct(r.v_shm)}</td>` },
  { key: "Completed", wide: true, sort: (r) => r.completed ?? "", cell: (r) => `<td>${r.completed == null ? "–" : r.completed === "full" ? "full" : badge("neutral", r.completed)}</td>` },
];
const columns = () => {
  const wide = workspace.classList.contains("wide");
  return COLUMNS.filter((c) => (wide || !c.wide) && (!c.when || c.when()));
};

/** Which rows the list shows, in what order. Display only: sorting and filtering what is already on screen. */
function computeOrder() {
  const words = $("#filter").value.toLowerCase().split(/\s+/).filter(Boolean);
  const status = $("#status-filter").value;
  let idx = rows.map((_, i) => i).filter((i) => {
    const r = rows[i];
    if (status && prodState(r) !== status) return false;
    if (!words.length) return true;
    const h = haystack(r);
    return words.every((w) => h.includes(w));
  });
  const col = COLUMNS.find((c) => c.key === sort.key);
  if (col) {
    const v = (i) => col.sort(rows[i], i);
    idx.sort((a, b) => {
      const x = v(a), y = v(b);
      return (typeof x === "number" && typeof y === "number" ? x - y : String(x).localeCompare(String(y), undefined, { numeric: true })) * sort.dir || a - b;
    });
  }
  order = idx;
}
$("#filter").addEventListener("input", () => renderList());
$("#status-filter").addEventListener("change", () => renderList());

function render() {
  layout();
  const n = rows.length;
  document.querySelectorAll("[data-view]").forEach((b) => b.classList.toggle("active", b.dataset.view === view));
  $(".view-toggle").classList.toggle("hidden", !hasPairs());
  renderList();
  renderDetail();
}

function renderList() {
  computeOrder();
  const n = rows.length;
  $("#batch-count").textContent = order.length === n ? plural(n, "sequence") : `${order.length} of ${n}`;
  $(".table-wrap", $("#batch")).classList.toggle("hidden", view !== "table");
  $("#pairs").classList.toggle("hidden", view !== "pairs");
  if (view === "pairs") renderPairs();
  else renderTable();
}

function select(i, { scroll = true } = {}) {
  if (workspace.classList.contains("wide")) workspace.classList.remove("wide"), ($("#widen").textContent = "Expand");
  selected = i;
  showInput = false;
  render();
  // wide windows: the detail pane scrolls on its own; narrow ones: the page does
  if (scroll) matchMedia("(max-width: 800px)").matches ? $("#detail").scrollIntoView({ block: "start" }) : $("#main").scrollTo({ top: 0 });
}

// move through the list with the arrow keys or j / k, unless typing somewhere
addEventListener("keydown", (e) => {
  if (e.key === "Escape" && workspace.classList.contains("wide")) return setWide(false);
  if (e.altKey || e.ctrlKey || e.metaKey || !rows.length || e.target.closest("input, textarea, select, [contenteditable], dialog")) return;
  const step = { ArrowDown: 1, j: 1, ArrowUp: -1, k: -1 }[e.key];
  if (!step) return;
  e.preventDefault();
  const list = view === "pairs" ? [...document.querySelectorAll("#pairs .pair-chain")].map((c) => +c.dataset.i) : order;
  if (!list.length) return;
  const at = list.indexOf(selected);
  const next = list[at < 0 ? 0 : Math.max(0, Math.min(list.length - 1, at + step))];
  if (next !== selected) select(next);
});

const badge = (cls, text, title = gloss(text)) => `<span class="badge ${cls}"${title ? ` title="${esc(title)}"` : ""}>${esc(text)}</span>`;
const prodBadge = (r) => r.error ? badge("bad", "not annotated", r.error)
  : r.productive === true ? badge("good", "productive")
    : r.productive === false ? badge("bad", "non-productive") : badge("neutral", "n/a");
/** The productive state as one coloured sign, for the narrow list. */
const prodMark = (r) => {
  const st = prodState(r);
  const [sign, cls] = { productive: ["✓", "good"], "non-productive": ["✗", "bad"], failed: ["!", "bad"] }[st] ?? ["–", "muted"];
  return `<span class="mark ${cls}" title="${esc(r.error ?? (gloss(st) ? `${st}: ${gloss(st)}` : st))}">${sign}</span>`;
};
const callOf = (h) => `${esc(h?.call ?? "–")}${h?.forced ? " ✎" : ""}`;

function renderTable() {
  const cols = columns();
  const t = $("#batch-table");
  const arrow = (c) => (sort.key === c.key ? (sort.dir > 0 ? " ▲" : " ▼") : "");
  t.innerHTML = `<thead><tr>${cols.map((c) => `<th data-sort="${esc(c.key)}" class="${sort.key === c.key ? "sorted" : ""}" aria-sort="${sort.key === c.key ? (sort.dir > 0 ? "ascending" : "descending") : "none"}" title="${esc((c.title ?? gloss(c.key)) || c.key)}\nClick to sort">${(!workspace.classList.contains("wide") && c.short) || c.key}${arrow(c)}</th>`).join("")}</tr></thead>
  <tbody>${order.map((i) => `<tr data-i="${i}" class="${i === selected ? "selected" : ""}">${cols.map((c) => c.cell(rows[i], i)).join("")}</tr>`).join("")}</tbody>`;
  if (!order.length) t.insertAdjacentHTML("beforeend", `<tbody><tr><td colspan="${cols.length}" class="empty">No sequence matches the filter.</td></tr></tbody>`);
  t.querySelectorAll("tbody tr[data-i]").forEach((tr) => tr.addEventListener("click", () => select(+tr.dataset.i)));
  // a header click sorts ascending, then descending, then back to the input order
  t.querySelectorAll("th[data-sort]").forEach((th) => th.addEventListener("click", () => {
    const k = th.dataset.sort;
    sort = sort.key !== k ? { key: k, dir: 1 } : sort.dir > 0 ? { key: k, dir: -1 } : { key: null, dir: 1 };
    renderList();
  }));
  t.querySelector("tr.selected")?.scrollIntoView({ block: "nearest" });
}

/** Chains grouped by cell (or clone), side by side. Groups with no chain left after filtering are hidden. */
async function renderPairs() {
  const shown = new Set(order);
  const groups = (await call("pairs")).filter((g) => [...g.heavy, ...g.light].some((i) => shown.has(i)));
  const chain = (i) => {
    const r = rows[i];
    return `<div class="pair-chain${i === selected ? " selected" : ""}" data-i="${i}">
      <div>${badge("neutral", r.locus ?? "?")} ${prodBadge(r)}</div>
      <div class="mono">${esc(r.v?.call ?? "–")} · ${esc(r.j?.call ?? "–")}</div>
      <div class="mono big-cdr3">${esc(r.cdr3_aa ?? (r.error ? "not annotated" : "–"))}</div>
      <div class="muted">${r.v_shm != null ? `${ab("V SHM")} ${pct(r.v_shm)}` : ""} · ${esc(r.id)}</div></div>`;
  };
  const side = (idx) => idx.map(chain).join("") || '<p class="empty">–</p>';
  const el = $("#pairs");
  el.innerHTML = `<p class="muted">${plural(groups.length, "group")} · left: ${["IGH", "TRB", "TRD"].map((l) => ab(l)).join(" / ")}, right: ${["IGK", "IGL", "TRA", "TRG"].map((l) => ab(l)).join(" / ")}</p>` + groups.map((g) => `<div class="pair">
      <div class="pair-head"><strong class="mono">${esc(g.key)}</strong>${g.clones.length ? ` <span class="muted">clone ${esc(g.clones.join(", "))}</span>` : ""}
        ${g.flags.map((f) => badge("bad", f)).join(" ")}</div>
      <div class="pair-body"><div>${side(g.heavy)}</div><div>${side(g.light)}</div></div></div>`).join("");
  el.querySelectorAll(".pair-chain").forEach((c) => c.addEventListener("click", () => select(+c.dataset.i)));
  el.querySelector(".pair-chain.selected")?.scrollIntoView({ block: "nearest" });
}

// ---------- detail ----------
async function renderDetail() {
  const token = ++detailToken;
  const el = $("#detail");
  const i = selected;
  if (!rows[i]) { el.innerHTML = ""; return; }
  const per = $("#main").clientWidth > 1150 ? 120 : 60;
  let d;
  try {
    d = await call("detail", i, per, partners.get(i) ?? -1);
  } catch {
    return; // the input changed meanwhile
  }
  if (token !== detailToken) return;
  const r = d.r;
  const parts = r.error ? [
    ["Overview", summaryCard(d)],
    ["Sequences & downloads", sequencesCard(d)],
  ] : [
    ["Overview", summaryCard(d)],
    [r.input_type === "aa" ? "Numbering" : "Alignment", d.alignment ? alignmentCard(d) : d.numbered ? numberedCard(d) : ""],
    ["Mutations & developability", `<div class="two">${mutationsCard(d)}${developabilityCard(d)}</div>`],
    ["3D structure", d.structure ? structureCard(d.structure) : ""],
    ["Sequences & downloads", sequencesCard(d)],
  ].filter(([, html]) => html && html !== '<div class="two"></div>');
  const nav = parts.length > 2 ? `<nav class="secnav">${parts.map(([label], k) => `<a href="#" data-sec="${k}">${label}</a>`).join("")}</nav>` : "";
  el.innerHTML = `<article class="seq">${nav}${parts.map(([, html], k) => `<div class="sec" data-sec="${k}">${html}</div>`).join("")}</article>`;
  bindDetail(el.firstElementChild, d, i);
}

function bindDetail(el, d, i) {
  el.querySelectorAll(".secnav a").forEach((a) => a.addEventListener("click", (e) => {
    e.preventDefault();
    el.querySelector(`.sec[data-sec="${a.dataset.sec}"]`).scrollIntoView({ behavior: "smooth", block: "start" });
  }));
  el.querySelectorAll("select.gene-pick").forEach((sel) => sel.addEventListener("change", async () => {
    if (sel.value === "__keep") return;
    sel.disabled = true;
    rows[i] = await call("choose_allele", i, sel.dataset.seg, sel.value);
    render();
  }));
  el.querySelectorAll("[data-copy]").forEach((b) => b.addEventListener("click", async (e) => {
    e.preventDefault();
    const [k, kind] = b.dataset.copy.split(":");
    await navigator.clipboard.writeText(d.sequences[k][kind]);
    const t = b.textContent;
    b.textContent = "copied";
    setTimeout(() => (b.textContent = t), 900);
  }));
  el.querySelectorAll("[data-dl]").forEach((b) => b.addEventListener("click", () => download(b.dataset.dl, i)));
  if (d.structure) bindStructure(el, i, d.structure, call, (p) => { partners.set(i, p); renderDetail(); });
}

function geneBox(label, h, seg) {
  if (!h) return `<div class="gene"><div class="k"${titleAttr(label)}>${label}</div><div class="v muted">not found</div></div>`;
  const ties = h.ties.filter((t) => t !== h.call);
  const func = h.functional === false ? ` ${badge("bad", "ORF/P", "Non-functional in the reference set")}` : "";
  const alts = h.alternatives.filter((a) => a.call !== h.call);
  const opts = [
    `<option value="__keep" selected>use another allele…</option>`,
    h.forced ? `<option value="">↺ back to best hit (${esc(h.alternatives[0]?.call ?? "")})</option>` : "",
    `<optgroup label="best first (by alignment score)">`,
    ...alts.map((a) => `<option value="${esc(a.call)}">${esc(a.call)} · ${pct(a.identity)} over ${a.length} nt</option>`),
    `</optgroup>`,
  ];
  return `<div class="gene ${h.forced ? "forced" : ""}">
    <div class="k"><span${titleAttr(label)}>${label}${h.forced ? ` ${badge("neutral", "chosen", "Chosen by you, not the best hit")}` : ""}</span>
      ${alts.length || h.forced ? `<select class="gene-pick" data-seg="${seg}" title="Re-annotate against another allele">${opts.join("")}</select>` : ""}</div>
    <div class="v">${esc(h.call)}${func}</div>
    <div class="sub" title="Share of aligned bases identical to the germline allele · length of the aligned part of your sequence">${pct(h.identity)} identity · ${h.q_end - h.q_start} ${ab("nt")}</div>
    ${ties.length ? `<div class="ties" title="${esc(ties.join(", "))}">equally good: ${esc(ties.slice(0, 3).join(", "))}${ties.length > 3 ? ` +${ties.length - 3}` : ""}</div>` : ""}</div>`;
}

const stat = (k, v, title = gloss(k)) => `<div class="stat"${title ? ` title="${esc(title)}"` : ""}><span class="k">${k}</span><span class="v">${v}</span></div>`;

function summaryCard({ r, hint, strip }) {
  const s = r.shm;
  const meta = r.meta ?? {};
  const junction = r.junction_aa
    ? `<span class="anchor">${esc(r.junction_aa[0])}</span>${esc(r.cdr3_aa)}<span class="anchor">${esc(r.junction_aa.at(-1))}</span>` : "–";
  const heavy = ["IGH", "TRB", "TRD"].includes(r.locus);
  return `<section class="card summary">
    <div class="summary-top">
      <h2>${esc(r.id)}</h2>
      ${meta.cell_id ? badge("neutral mono", `cell ${meta.cell_id}`, "cell_id") : ""}
      ${meta.clone_id ? badge("neutral mono", `clone ${meta.clone_id}`, "clone_id") : ""}
      ${r.locus || r.chain ? badge("neutral", r.locus ?? r.chain) : ""}
      ${r.isotype ? badge("iso", r.isotype, `Constant region after J: ${r.c?.ties?.join(", ") ?? ""}`) : ""}
      ${r.error ? badge("bad", "not annotated") : prodBadge(r)}
      ${r.rev_comp ? badge("neutral", "reverse complemented", "The input was the reverse strand") : ""}
      ${r.stop_codon ? badge("bad", "stop codon") : ""}
      ${r.vj_in_frame === false ? badge("bad", "V–J out of frame") : ""}
      ${r.conserved_cys === false ? badge("bad", "Cys104 missing") : ""}
      ${r.conserved_trp_phe === false ? badge("bad", "Trp/Phe118 missing") : ""}
      <span class="muted">${r.input_type === "aa" ? "protein" : `${r.sequence.length} ${ab("nt")}`} · ${ab(r.scheme.toUpperCase())} numbering${r.reference ? ` · ${esc(r.reference)}` : ""}</span>
    </div>
    ${r.error ? `<ul class="notes error"><li>${esc(r.error)}${hint ? ` ${esc(hint)}` : ""}</li></ul>` : ""}
    ${r.input_type === "nt" && r.v ? `<div class="genes">${geneBox("V gene", r.v, "v")}${heavy ? geneBox("D gene", r.d, "d") : ""}${geneBox("J gene", r.j, "j")}${r.c ? geneBox("C gene", r.c, "c") : ""}</div>` : ""}
    ${r.error ? "" : `<div class="cdr3-box">
      <div class="stat" title="IMGT junction: CDR3 plus the conserved Cys104 and Trp/Phe118 (shown grey)"><span class="k">Junction (aa)</span><span class="big">${junction}</span></div>
      ${r.cdr3_aa ? stat("CDR3 length", `${r.cdr3_aa.length} aa`, "IMGT CDR3: the junction without the conserved Cys104 and Trp/Phe118") : ""}
      ${s ? stat("V mutations (nt)", `${s.v_mutations} / ${s.v_aligned} · ${pct(s.v_frequency)}`, "Somatic hypermutation: nucleotides that differ from the germline V gene, out of the V nucleotides aligned") + stat("V mutations (aa)", `${s.v_aa_mutations} / ${s.v_aa_aligned} · ${pct(s.v_aa_frequency)}`, "Amino acids that differ from the germline V gene, out of the V codons aligned") : ""}
    </div>`}
    ${stripHTML(strip)}
    ${r.notes.length && !r.error ? `<ul class="notes">${r.notes.map((n) => `<li>${esc(n)}</li>`).join("")}</ul>` : ""}
  </section>`;
}

/** The domain's regions; parts the read covers only partly (or not at all) are hatched. */
function stripHTML(parts) {
  if (!parts.length) return "";
  const total = parts.reduce((a, x) => a + x.n, 0);
  return `<div class="strip">${parts.map((x) => {
    const part = x.read < x.n;
    const title = `${gloss(x.label) ? gloss(x.label) + "\n" : ""}${x.label}: ${x.aa}${part ? ` · ${x.read} of ${x.n} aa in the read, the rest from germline` : ""}`;
    return `<div class="r-${x.name}${x.read === 0 ? " absent" : part ? " partial" : ""}" style="flex:${Math.max(x.n, 3) / total}" title="${esc(title)}">${x.label}<small>${part ? `${x.read}/${x.n}` : x.n} aa</small></div>`;
  }).join("")}</div>`;
}

/** Blocks of labelled rows of cells, as computed in Rust. */
const blocksHTML = (blocks) => blocks.map((block) => `<div class="aln-block">${block.map((row) =>
  `<div class="lab"${titleAttr(row.label)}>${esc(row.label)}</div><div class="row ${row.class}">${row.cells.map((c) =>
    `<span${c.c ? ` class="${c.c}"` : ""}${c.h ? ` title="${esc(c.h)}"` : ""}>${c.s ? `<small>${esc(c.t)}</small>` : esc(c.t)}</span>`).join("")}</div>`).join("")}</div>`).join("");

function alignmentCard({ alignment: a }) {
  const filled = [a.filled_5 && `${a.filled_5} nt 5′`, a.filled_3 && `${a.filled_3} nt 3′`].filter(Boolean);
  return `<section class="card">
    <div class="section-head"><h2>Alignment to germline</h2></div>
    <div class="aln-legend">
      <span><i style="background:var(--mut-r)"></i>${ab("replacement")}</span>
      <span><i style="background:var(--mut-s)"></i>${ab("silent")}</span>
      <span><i style="background:var(--warn)"></i>${ab("indel")}</span>
      <span><i style="background:var(--cdr1)"></i>${ab("CDR1")}</span>
      <span><i style="background:var(--cdr2)"></i>${ab("CDR2")}</span>
      <span><i style="background:var(--cdr3)"></i>${ab("CDR3")}</span>
      ${a.vernier ? `<span><u class="vernier-key">X</u> ${ab("Vernier", "Vernier residue")}</span>` : ""}
      <span>“.” = identical to germline</span>
      ${filled.length ? `<span><span class="filled mono">acg</span> = from germline, not in the read (${filled.join(", ").replace(/ nt /g, ` ${ab("nt")} `)})</span>` : ""}
    </div>
    <div class="aln">${blocksHTML(a.blocks)}</div>
  </section>`;
}

function numberedCard({ numbered: a }) {
  return `<section class="card"><div class="section-head"><h2>Numbered sequence</h2></div>
    ${a.vernier ? `<div class="aln-legend"><span><u class="vernier-key">X</u> ${ab("Vernier", "Vernier residue")} (Foote &amp; Winter)</span></div>` : ""}
    <div class="aln">${blocksHTML(a.blocks)}</div></section>`;
}

function mutationsCard({ r, aa_changes, vernier_changed, mutations }) {
  if (r.input_type === "aa") return "";
  const s = r.shm;
  const rs = s ? `<div class="props">
      ${stat("R / S in CDRs", `${s.r_cdr} / ${s.s_cdr}`, "Replacement (changes the amino acid) / silent (does not) nucleotide mutations in the V gene's CDRs. Many R mutations in CDRs can point to antigen selection.")}${stat("R / S in FRs", `${s.r_fr} / ${s.s_fr}`, "Replacement / silent nucleotide mutations in the V gene's framework regions")}
      ${stat("Indels (V)", `${s.insertions} ${ab("insertion", "ins")} · ${s.deletions} ${ab("deletion", "del")}`, "Nucleotides inserted into or deleted from the V gene, relative to germline")}${stat("aa changes (V+J)", aa_changes.length, "Amino acids that differ from germline in the V and J genes (listed below; CDR changes highlighted)")}
    </div>` : "";
  const aaList = aa_changes.length
    ? `<p class="mono" style="word-break:break-word">${aa_changes.map((m) => `<span class="${m.cdr ? "sev-medium" : ""}" title="${m.region}: ${esc(gloss(m.region))}">${esc(m.label)}</span>`).join(" ")}</p>` : "";
  const vernier = r.vernier.length
    ? `<p class="muted" style="font-size:13px">Vernier residues: ${r.vernier.length}, changed from germline: ${vernier_changed.length ? `<span class="mono sev-medium">${esc(vernier_changed.join(" "))}</span>` : "none"}</p>` : "";
  const table = mutations.length
    ? `<details class="more-table"><summary>All ${plural(mutations.length, "nucleotide mutation")}</summary><div class="table-wrap" style="max-height:320px;overflow-y:auto"><table><thead><tr><th${titleAttr("Gene")}>Gene</th><th${titleAttr("Germline pos")}>Germline pos</th><th${titleAttr("Change")}>Change</th><th${titleAttr("Type")}>Type</th><th${titleAttr("Region")}>Region</th><th${titleAttr(r.scheme)}>${esc(r.scheme.toUpperCase())}</th><th${titleAttr("aa")}>aa</th></tr></thead><tbody>
      ${mutations.map((m) => `<tr><td${titleAttr(m.segment)}>${m.segment}</td><td class="mono">${m.g_pos}</td><td class="mono">${esc(m.change)}</td><td${titleAttr(m.kind)}>${m.kind}</td><td${titleAttr(m.region)}>${m.region}</td><td class="mono">${esc(m.position)}</td><td class="mono">${esc(m.aa)}</td></tr>`).join("")}
      </tbody></table></div></details>`
    : `<p class="empty">No mutations relative to the assigned germline.</p>`;
  return `<section class="card"><h3>Somatic mutations</h3>${rs}${aaList}${vernier}${table}</section>`;
}

function developabilityCard({ r, hydro, liabilities }) {
  const p = r.properties;
  if (!p) return "";
  return `<section class="card">
    <h3>Developability <span class="muted">(variable domain, sequence-based)</span></h3>
    <div class="props">
      ${stat("pI", p.isoelectric_point.toFixed(2), "Isoelectric point: the pH at which the domain has no net charge")}${stat("Charge pH 7.4", `${p.charge_ph7_4 > 0 ? "+" : ""}${p.charge_ph7_4.toFixed(1)}`, "Net charge at physiological pH 7.4, estimated from the pKa values of charged side chains and the termini")}
      ${stat("GRAVY", p.gravy.toFixed(3), "Grand average of hydropathy: the mean Kyte–Doolittle hydropathy per residue. Above 0 is hydrophobic, below 0 hydrophilic.")}${stat("MW", `${(p.molecular_weight / 1000).toFixed(2)} kDa`, "Molecular weight of the variable domain")}
      ${stat("ε280", p.extinction_280.toFixed(0), "Molar extinction coefficient at 280 nm, in M⁻¹ cm⁻¹, from Trp, Tyr and cystines (all Cys assumed paired). Divide A280 by it for the molar concentration.")}${stat("Length", `${p.length} aa`, "Residues in the numbered variable domain")}
    </div>
    ${hydro ? hydroPlot(hydro) : ""}
    ${liabilities.length ? `<div class="table-wrap"><table><thead><tr><th${titleAttr("Liability")}>Liability</th><th${titleAttr("Motif")}>Motif</th><th${titleAttr("Position")}>Position</th><th${titleAttr("Region")}>Region</th><th${titleAttr("Severity")}>Severity</th></tr></thead><tbody>
      ${liabilities.map((l) => `<tr><td${titleAttr(l.kind)}>${esc(l.kind)}</td><td class="mono">${esc(l.motif)}</td><td class="mono">${esc(l.position)}</td><td${titleAttr(l.region)}>${l.region}</td><td class="sev-${l.severity}"${titleAttr(l.severity)}>${l.severity}</td></tr>`).join("")}
      </tbody></table></div>` : `<p class="empty">No liability motifs found.</p>`}
  </section>`;
}

function hydroPlot({ values, bands, window }) {
  const W = 600, H = 140, pad = 18;
  const x = (i) => pad + (i / (values.length - 1)) * (W - 2 * pad);
  const y = (v) => H / 2 - (v / 4.5) * (H / 2 - pad);
  const rects = bands.map((b) => `<rect x="${x(b.start)}" y="${pad / 2}" width="${Math.max(1, x(b.end) - x(b.start))}" height="${H - pad}" fill="var(--${b.name})" opacity="0.7"><title>${b.label}: ${esc(gloss(b.label))}</title></rect>
     <text x="${x(b.start) + 2}" y="${H - 4}">${b.label}</text>`).join("");
  const d = values.map((v, i) => `${i ? "L" : "M"}${x(i).toFixed(1)},${y(v).toFixed(1)}`).join("");
  return `<div class="hydro"><svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Kyte-Doolittle hydropathy, window ${window}">
    ${rects}
    <line class="axis" x1="${pad}" x2="${W - pad}" y1="${y(0)}" y2="${y(0)}"/>
    <text x="2" y="${y(3) + 3}">+3</text><text x="2" y="${y(-3) + 3}">−3</text>
    <path class="curve" d="${d}"/>
  </svg><p class="muted" style="margin:0 0 .75rem;font-size:12px">Kyte–Doolittle hydropathy (window ${window}); above the line is hydrophobic.</p></div>`;
}

function sequencesCard({ r, sequences }) {
  const nt = r.input_type === "nt";
  const faded = (s) => [...s.aa].map((x, i) => (s.filled[i] ? `<span class="filled">${esc(x)}</span>` : esc(x))).join("") +
    `<small>${s.filled.filter(Boolean).length} of ${s.aa.length} residues (faded) come from the germline, not the read</small>`;
  const row = (s, k) => `<details class="seqrow">
    <summary><span class="name">${esc(s.label)}</span><span class="preview mono">${esc(s.aa || s.nt)}</span>
      <span class="btns">${s.nt && nt ? `<button class="mini" data-copy="${k}:nt" title="Copy the nucleotide sequence">copy nt</button>` : ""}${s.aa ? `<button class="mini" data-copy="${k}:aa" title="Copy the amino-acid sequence">copy aa</button>` : ""}</span></summary>
    <div class="full">${s.note ? `<small>${esc(s.note)}</small>` : ""}
      ${s.nt && nt ? `<div class="mono">${esc(s.nt)}</div>` : ""}
      ${s.aa ? `<div class="mono">${s.filled ? faded(s) : esc(s.aa)}</div>` : ""}</div>
  </details>`;
  return `<section class="card">
    <div class="section-head"><h2>Sequences &amp; downloads</h2>
      <div class="actions"><span class="muted">This sequence:</span>${r.completed ? `<button type="button" data-dl="completed" ${titleAttr("Completed FASTA")}>Completed FASTA</button>` : ""}
      <button type="button" data-dl="airr"${titleAttr("AIRR TSV")}>AIRR TSV</button><button type="button" data-dl="json"${titleAttr("JSON")}>JSON</button></div></div>
    <p class="muted hint">Click a row to see the full nucleotide and protein sequence.</p>
    <div class="seqrows">${sequences.map(row).join("")}</div></section>`;
}

// ---------- downloads ----------
/** `kind`: airr, completed or json; `one`: a sequence index, or -1 for all. */
async function download(kind, one = -1) {
  const { name, text } = await call("download", kind, one);
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type: kind === "json" ? "application/json" : "text/plain" }));
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
$("#dl-airr").addEventListener("click", () => download("airr"));
$("#dl-completed").addEventListener("click", () => download("completed"));
$("#dl-json").addEventListener("click", () => download("json"));
// the Export menu closes after a choice or a click elsewhere
$("#export-menu").addEventListener("click", (e) => e.target.closest("button") && $("#export-menu").removeAttribute("open"));
addEventListener("click", (e) => !e.target.closest("#export-menu") && $("#export-menu").removeAttribute("open"));
