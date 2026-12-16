// receptorview page: events and HTML. Parsing, annotation, view data and downloads come from
// the WASM module in worker.js, which also keeps the input and results.
import { EXAMPLES } from "./examples.js";
import { structureCard, bindStructure, scoreResidues, modelsInstalled } from "./structure.js";
import { ab, gloss, titleAttr } from "./glossary.js";
import "./tooltip.js";

const $ = (s, el = document) => el.querySelector(s);
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
const pct = (x, d = 1) => (x == null ? "–" : `${(100 * x).toFixed(d)}%`);
const plural = (n, word, many = `${word}s`) => `${n} ${n === 1 ? word : many}`;
const CHUNK = 25;
const FIRST_CHUNK = 4; // small, so the first receptor shows at once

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
const call = (fn, ...args) => send(fn, args, false);
/** `call`, returning the JSON text itself (for results the page only stores, like the project). */
const callText = (fn, ...args) => send(fn, args, true);
const send = (fn, args, raw) => new Promise((resolve, reject) => {
  const id = nextId++;
  pending.set(id, { resolve, reject });
  worker.postMessage({ id, fn, args, raw });
});

// ---------- state ----------
let rows = [];        // table rows, one per input record
let receptors = [];   // chains grouped into receptors (from pairing.rs)
let selected = 0;     // the selected chain; the detail shows its receptor
let view = "receptors"; // receptors | chains
let input = null;     // {text, info}: what the worker holds as input
let rowsInput = null; // the input text `rows` were annotated from
let runToken = 0;
let detailToken = 0;
let colourBy = localStorage.getItem("receptorview-colour-by") ?? "mut";
const NOTICE_KEY = "receptorview-notice-seen";
const NOTICE_VERSION = "1"; // bump when the notice itself changes, to show it again
const plmScores = new Map(); // protein sequence → per-residue log-likelihoods (so edits and new input never reuse old scores)
const scoring = new Map(); // protein sequence → scoring in progress (a pair is scored once)
/** The protein sequence drawn in a chain's alignment. */
const aaOf = (el) => (el.querySelector(".aln")?.dataset.aa ?? "").replace(/[^A-Z]/g, "");
const partners = new Map(); // sequence → chosen 3D partner (-2 none)

const seqEl = $("#seq");
/** The status line: in the input card and under the list. */
const setStatus = (text) => { $("#status").textContent = text; $("#list-status").textContent = text; };
const scheme = () => $("#scheme").value;
/** The receptor that holds chain `i`. */
const receptorOf = (i) => {
  // indexed once per `receptors` array: the list asks for every row, and there can be 50 000
  if (byChain.of !== receptors) {
    byChain = { of: receptors, map: new Map() };
    for (const x of receptors) for (const c of [x.heavy, x.light, ...x.extra]) if (c != null) byChain.map.set(c, x);
  }
  return byChain.map.get(i);
};
let byChain = { of: null, map: new Map() };
const refreshReceptors = async () => { receptors = await call("receptors"); };

// ---------- annotation ----------
/** Annotate the input. `why`: what started it, for the progress card ("Kabat numbering", "undo"…). */
async function run(why = "", title = "Aligning sequences") {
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
  const [total, annotated] = await Promise.all([call("input_len"), call("annotated_len")]);
  if (token !== runToken) return;
  // Three ways to annotate:
  // - a new input is shown as it is annotated: the list and the first receptor appear after
  //   the first few sequences, the rest follow in the background (the worker answers clicks
  //   between chunks);
  // - the same input again (numbering, germline set, loci, undo) is refreshed in place, the
  //   receptor on screen first, then the list from the top;
  // - the same input whose results the worker no longer holds goes in input order, in place.
  const same = rows.length === total && rowsInput === input.text;
  if (!same) {
    rows = [];
    receptors = [];
    rowsInput = input.text;
  }
  const t0 = performance.now();
  progress.start(token, why, title);
  try {
    if (same && annotated === total) {
      if (!(await refreshAll(token, total))) return;
    } else if (!(await annotateInOrder(token, total, !same))) return;
  } catch (e) {
    progress.end(token);
    setStatus(`Error: ${e.message}`);
    return;
  }
  await refreshReceptors();
  if (token !== runToken) return;
  progress.end(token);
  selected = Math.max(0, Math.min(selected, rows.length - 1));
  if (rows.length) showInput = false;
  const n = rows.length;
  const failed = rows.filter((r) => r.error).length;
  setStatus(!n ? input.info || "No sequences found"
    : `${input.info ? input.info + " · " : ""}${plural(n, "sequence")}${failed && n > 1 ? ` (${failed} not annotated)` : ""} · ${(performance.now() - t0).toFixed(0)} ms`);
  if (detailShows) {
    // keep the detail (and where it is scrolled) unless its receptor changed
    layout();
    showHistory();
    renderList();
    if (shownKey() !== detailShows) renderDetail();
  } else render();
  detailShows = null;
  autosave();
}

/** The receptor the detail shows (to tell when it must be drawn again), or null before a run shows any. */
let detailShows = null;
const shownKey = () => JSON.stringify(receptorOf(selected) ?? null);
const de = (n) => n.toLocaleString("de-DE");
/** Progress in the status line, the germline bar and the progress card. */
function annotating(done, total) {
  const msg = swapping ? `${swapping.what}: annotating ${de(done)} of ${de(total)}…` : done ? `Annotating ${de(done)} of ${de(total)}…` : "Annotating…";
  setStatus(msg);
  progress.update(done, total);
}

/** Annotate records in input order from the first, chunk by chunk; `show`: draw them as they come. */
async function annotateInOrder(token, total, show) {
  detailShows = null;
  let painted = 0;
  let done = 0;
  for (let size = FIRST_CHUNK; done < total; size = CHUNK) {
    annotating(done, total);
    const part = await call("annotate_range", done, done + size, scheme());
    if (token !== runToken) return false; // superseded by a newer run
    rows.splice(done, part.length, ...part);
    done += part.length;
    if (part.length < size) break;
    if (show && done < total && performance.now() - painted > (detailShows ? 250 : 0)) {
      await refreshReceptors();
      if (token !== runToken) return false;
      if (!detailShows) {
        selected = Math.max(0, Math.min(selected, rows.length - 1));
        showInput = false;
        render();
      } else {
        layout();
        renderList();
        if (shownKey() !== detailShows) renderDetail();
      }
      detailShows = shownKey();
      painted = performance.now();
    }
  }
  rows.length = Math.min(rows.length, done);
  return true;
}

/** Annotate every chain again, in place: whichever receptor is on screen first (also when the
 * user picks another one meanwhile), then the list from the top, then the rest. */
async function refreshAll(token, total) {
  detailShows = shownKey();
  const left = new Set(rows.keys());
  // the list as it is shown, as chains
  const listed = order.flatMap((k) => (view === "chains" ? [k] : chainsOf(receptors[k] ?? { extra: [] })));
  const queue = [...new Set([...listed, ...rows.keys()])];
  let painted = performance.now();
  let k = 0;
  let size = CHUNK;
  while (left.size) {
    annotating(total - left.size, total);
    const onScreen = (receptorOf(selected) ? chainsOf(receptorOf(selected)) : [selected]).filter((i) => left.has(i));
    // the receptor on screen goes alone, so it comes back at once
    const first = onScreen.length > 0;
    const batch = [...onScreen];
    while (!first && batch.length < size && k < queue.length) {
      const i = queue[k++];
      if (left.has(i) && !batch.includes(i)) batch.push(i);
    }
    const asked = performance.now();
    const part = await call("refresh", JSON.stringify(batch), scheme());
    if (token !== runToken) return false;
    // Kept gene calls make a chain cheap (a new scheme: about 0.1 ms): grow the chunks to
    // about 50 ms each, so fewer round trips; new alignments stay at CHUNK.
    if (!first) size = Math.max(CHUNK, Math.min(1000, Math.round((size * 50) / Math.max(1, performance.now() - asked))));
    batch.forEach((i, j) => {
      if (part[j]) rows[i] = part[j];
      left.delete(i);
    });
    if (first) {
      // the receptor on screen is done: draw it now, the rest of the list follows
      renderDetail();
      detailShows = shownKey();
    }
    // the rows only change in place: repaint the list now and then, not after every chunk
    if (left.size && performance.now() - painted > 1000) {
      renderList();
      painted = performance.now();
    }
  }
  return true;
}

// ---------- progress card ----------
/** Bottom right, once a run has taken longer than half a second. */
const progress = (() => {
  const el = $("#progress");
  let owner = 0;
  let timer = 0;
  let reason = "";
  return {
    start(token, why, title) {
      owner = token;
      reason = why;
      $("#progress-title").textContent = title;
      clearTimeout(timer);
      el.hidden = true;
      $("#progress-bar").style.width = "0%";
      timer = setTimeout(() => { if (owner === token) el.hidden = false; }, 500);
    },
    update(done, total) {
      $("#progress-count").textContent = `${de(done)} of ${de(total)}${reason ? ` · ${reason}` : ""}`;
      $("#progress-bar").style.width = `${total ? (100 * done) / total : 0}%`;
      el.querySelector("[role=progressbar]").setAttribute("aria-valuenow", String(Math.round(total ? (100 * done) / total : 0)));
    },
    end(token) {
      if (owner !== token) return;
      clearTimeout(timer);
      el.hidden = true;
    },
  };
})();

const start = () => { selected = 0; run(); };
$("#run").addEventListener("click", start);
$("#scheme").addEventListener("change", (e) => rows.length && run(`${e.target.selectedOptions[0].textContent} numbering`, "Numbering sequences"));
seqEl.addEventListener("keydown", (e) => { if ((e.metaKey || e.ctrlKey) && e.key === "Enter") start(); });
seqEl.addEventListener("paste", () => setTimeout(start, 0));
document.querySelectorAll("[data-example]").forEach((b) => b.addEventListener("click", () => {
  const k = b.dataset.example;
  seqEl.value = k === "all" ? Object.values(EXAMPLES).join("\n") : EXAMPLES[k];
  start();
}));

async function loadFiles(files) {
  const proj = files.find((f) => /\.json$/i.test(f.name));
  if (proj) {
    try {
      await openProject(await proj.text(), `Opened ${proj.name}`, 0, proj.name);
    } catch (e) {
      setStatus(`${proj.name}: ${e.message}`);
    }
    return;
  }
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
      } else if (/\.gz$/i.test(f.name)) {
        // gzipped files (reads.fastq.gz …): unpacked here, then read by their inner name
        const bytes = await new Response(f.stream().pipeThrough(new DecompressionStream("gzip"))).arrayBuffer();
        infos.push(await call("add_file", f.name.replace(/\.gz$/i, ""), new Uint8Array(bytes)));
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
const REF_KEY = "receptorview-reference"; // "human" or "human@20260101" (not the latest)
/** 2026-05-27 → 27.05.2026 */
const deDate = (d) => (d ? d.split("-").reverse().join(".") : "");
function showReference(ref) {
  reference = ref;
  const { info, counts, builtins } = ref;
  const sel = $("#ref-select");
  const vsel = $("#ref-version");
  const versions = builtins?.find((b) => b.id === info.id)?.versions ?? [];
  vsel.classList.toggle("hidden", !info.builtin);
  vsel.innerHTML = versions.map((v, k) => `<option value="${esc(v.id)}" title="${esc(v.parts.join(", "))}">${deDate(v.date)}${k === 0 ? " · latest" : ""}</option>`).join("");
  vsel.value = info.version;
  vsel.title = `Version of the germline set, by the release date of its OGRDB sets: ${info.parts.map((p) => `${p.set} ${p.version}`).join(", ")}`;
  const group = $("#ref-builtins");
  if (builtins && group.children.length !== builtins.length) {
    group.innerHTML = builtins.map((b) => `<option value="${esc(b.id)}">${esc(b.name)}</option>`).join("");
  }
  const custom = sel.querySelector('option[value="custom"]');
  custom.hidden = info.builtin;
  custom.textContent = info.builtin ? "" : info.name;
  sel.value = info.builtin ? info.id : "custom";
  sel.title = `${info.name}: ${info.sources}`;
  const date = versions.find((v) => v.id === info.version)?.date;
  const off = (ref.off ?? []).length;
  $("#germ-summary").textContent = `${info.builtin ? builtins?.find((b) => b.id === info.id)?.name ?? info.name : info.name}${info.builtin && date ? ` · ${deDate(date)}` : ""}${off ? ` · ${off} off` : ""}`;
  $("#germ-menu summary").title = `${info.name}: ${info.sources}`;
  $("#refs").innerHTML = Object.entries(counts)
    .map(([locus, c]) => {
      const off = (ref.off ?? []).includes(locus);
      const counts = `${Object.entries(c).map(([k, v]) => `${v} ${k}`).join(", ")} alleles`;
      return `<button type="button" class="loc loc-${esc(locus)}${off ? " off" : ""}" data-locus="${esc(locus)}" aria-pressed="${!off}" title="${esc(`${locus}: ${counts}\n${off ? "Switched off: not searched. Click to switch on." : "Click to switch off: sequences are then not matched to this locus."}`)}">${esc(locus)}</button>`;
    })
    .join("") + `<span class="src muted" title="${esc([info.sources, ...info.parts.map(partLine)].join("\n"))}">sources</span>`;
}
/** "OGRDB IGH_VDJ release 10 (27.05.2026)", "KI TCR … downloaded 15.12.2026", "Ensembl … release 116" */
const partLine = (p) => p.source === "OGRDB" ? `OGRDB ${p.set} release ${p.version} (${deDate(p.date)})`
  : p.source === "Ensembl" ? `Ensembl ${p.set}, release ${p.version}`
  : `${p.source} ${p.set}, downloaded ${deDate(p.date)} (no versions published)`;

/** Fetch the parts of an older germline version (`{need, id, version}`), check them, load it. */
async function fetchVersion(res) {
  setStatus(`Loading germline version ${res.version}…`);
  const texts = await Promise.all(res.need.map(async ({ file, sha256 }) => {
    const r = await fetch(`refs/${file}`, { cache: "no-cache" }); // a part rewritten in a deploy (sha256 changes)
    if (!r.ok) throw new Error(`${file}: ${r.status}`);
    const text = await r.text();
    const hash = [...new Uint8Array(await crypto.subtle.digest("SHA-256", new TextEncoder().encode(text)))].map((b) => b.toString(16).padStart(2, "0")).join("");
    if (hash !== sha256) throw new Error(`${file} is not the file this version was made from`);
    return text;
  }));
  return call("load_version", res.id, res.version, JSON.stringify(texts));
}
const refKey = (info) => (info.latest ? info.id : `${info.id}@${info.version}`);
call("version").then((v) => {
  $("#app-version").textContent = `v${v}`;
  $("#about-version").textContent = v;
});
call("reference_summary").then(async (ref) => {
  showReference(ref);
  const last = await idb("get", "current").catch(() => null);
  if (typeof last?.text === "string") {
    try {
      await openProject(last.text, "Restored your last session", 0, "your last session");
      return;
    } catch (e) {
      setStatus(`Couldn't restore your last session: ${e.message}`);
    }
  }
  for (const l of JSON.parse(localStorage.getItem(LOCI_KEY) ?? "[]")) ref = await call("set_locus_on", l, false);
  showReference(ref);
  const [id, version] = (localStorage.getItem(REF_KEY) ?? "").split("@");
  const known = ref.builtins?.find((b) => b.id === id);
  if (known && (id !== ref.info.id || (version && version !== ref.info.version))) {
    swapReference("use_version", id, known.versions.some((v) => v.id === version) ? version : known.versions[0].id);
  }
});

/** While a new germline set is applied: what is happening, and how many sequences are done. */
let swapping = null;
function swapBusy(on, what = "") {
  swapping = on ? { what, total: rows.length } : null;
  $("#germ-menu summary").classList.toggle("busy", on);
}
/** Ask before a new germline set, when anything was changed by hand. Resolves to true to go on. */
async function confirmSwap() {
  if (!rows.length) return true;
  const done = await call("changes");
  if (!done.length) return true;
  $("#swap-confirm-list").textContent = `You have made: ${done.join(", ")}.`;
  const dlg = $("#swap-confirm");
  return new Promise((resolve) => {
    dlg.addEventListener("close", () => resolve(dlg.returnValue === "ok"), { once: true });
    dlg.returnValue = "cancel";
    dlg.showModal();
  });
}
async function swapReference(fn, ...args) {
  if (!(await confirmSwap())) return showReference(reference); // put the pickers back
  const hadRows = rows.length;
  swapBusy(true, fn === "use_version" ? "Switching germline version" : "Switching germline set");
  try {
    let ref = await call(fn, ...args);
    if (ref.need) ref = await fetchVersion(ref);
    showReference(ref);
    swapping && (swapping.what = `Germline set to ${$("#germ-summary").textContent}`);
    if (ref.info.builtin) localStorage.setItem(REF_KEY, refKey(ref.info));
    const skipped = ref.info.skipped ?? [];
    const note = `Using ${ref.info.name}${ref.info.builtin ? `, version ${ref.info.version.replace(/(\d{4})(\d\d)(\d\d)/, "$3.$2.$1")}${ref.info.latest ? " (latest)" : ""}` : ""} (${Object.keys(ref.counts).join(", ")})${skipped.length ? ` · ${plural(skipped.length, "entry", "entries")} skipped: ${skipped.slice(0, 3).join("; ")}${skipped.length > 3 ? " …" : ""}` : ""}`;
    if (!ref.info.builtin) {
      $("#ref-msg").textContent = note;
      setTimeout(() => $("#ref-panel").close(), skipped.length ? 6000 : 1500);
    }
    setStatus(note);
    if (rows.length) await run("new germline set");
    if (hadRows) setStatus(`Germline set to ${$("#germ-summary").textContent}: ${plural(hadRows, "sequence")} annotated again · alleles you picked by hand were reset${skipped.length ? ` · ${plural(skipped.length, "entry", "entries")} skipped` : ""}`);
    else if (skipped.length) setStatus(`${note} · ${$("#status").textContent}`);
  } catch (e) {
    { const msg = `Could not load the reference: ${e.message}`; fn === "set_reference" ? ($("#ref-msg").textContent = msg) : setStatus(msg); }
    showReference(reference);
  } finally {
    swapBusy(false);
  }
}
$("#ref-select").addEventListener("change", (e) => {
  const v = e.target.value;
  if (v === "load") {
    $("#ref-msg").textContent = "";
    $("#germ-menu").removeAttribute("open");
    $("#ref-panel").showModal();
    showReference(reference); // keep showing the set in use until a file is loaded
  } else if (v !== "custom") swapReference("use_builtin", v);
});
const LOCI_KEY = "receptorview-loci-off";
// click a locus in the bar to switch it off or on, then annotate again
$("#refs").addEventListener("click", async (e) => {
  const b = e.target.closest("[data-locus]");
  if (!b) return;
  const on = b.classList.contains("off");
  const ref = await call("set_locus_on", b.dataset.locus, on);
  showReference(ref);
  localStorage.setItem(LOCI_KEY, JSON.stringify(ref.off));
  setStatus(`${b.dataset.locus} ${on ? "switched on" : "switched off"}${ref.off.length ? ` · off: ${ref.off.join(", ")}` : ""}`);
  if (rows.length) await run(`${b.dataset.locus} switched ${on ? "on" : "off"}`);
  autosave();
});
$("#ref-version").addEventListener("change", (e) => swapReference("use_version", reference.info.id, e.target.value));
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
  $("#show-input").disabled = n === 0;
  $("#proj-save").disabled = n === 0;
  $("#toggle-list").disabled = n === 0;
  const ex = $("#export-menu");
  ex.classList.toggle("off", n === 0);
  if (n === 0) ex.removeAttribute("open");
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
  rowH = 0; // measured again: the expanded list can have taller rows
  $("#widen").textContent = on ? "Back to details" : "Expand";
  renderList();
};
$("#widen").addEventListener("click", () => setWide(!workspace.classList.contains("wide")));

// Hide the list, like a sidebar: the details get the whole window; remembered
const LIST_HIDDEN = "receptorview-list-hidden";
const setListShown = (on) => {
  if (!on && workspace.classList.contains("wide")) setWide(false);
  workspace.classList.toggle("no-list", !on);
  const b = $("#toggle-list");
  b.classList.toggle("active", on);
  b.setAttribute("aria-pressed", String(on));
  localStorage.setItem(LIST_HIDDEN, on ? "0" : "1");
  // the list was not drawn while hidden: draw the rows in view and bring the selection in
  if (on && rows.length) { paintRows(); revealSelected(); }
};
$("#toggle-list").addEventListener("click", () => setListShown(workspace.classList.contains("no-list")));
if (localStorage.getItem(LIST_HIDDEN) === "1") setListShown(false);

// ---------- results list ----------
document.querySelectorAll("[data-view]").forEach((b) => b.addEventListener("click", () => { view = b.dataset.view; sort = { key: null, dir: 1 }; render(); }));

let sort = { key: null, dir: 1 }; // dir 1 ascending, -1 descending
let order = [];                   // what the list shows, filtered then sorted: receptor or chain indices

const prodState = (r) => (r.error ? "failed" : r.productive === true ? "productive" : r.productive === false ? "non-productive" : "n/a");
/** The text a chain is matched against by the filter. */
const haystack = (r) => [r.id, r.locus, r.v?.call, r.d?.call, r.j?.call, r.c_call, r.isotype, r.cdr3_aa, r.cell_id, r.clone_id, prodState(r)]
  .filter(Boolean).join(" ").toLowerCase();
const chainsOf = (x) => [x.heavy, x.light, ...x.extra].filter((i) => i != null);
const isPair = (x) => x.heavy != null && x.light != null;

/** How a receptor's chains were put together: [short label, class]. */
const HOW = {
  cell: ["cell", "good", "Same cell_id"],
  clone: ["clone", "good", "Same clone_id, one chain of each type"],
  name: ["name", "good", "The names match once the chain marker (HC/LC, VH/VL, …) is removed"],
  manual: ["you", "good", "Paired by you"],
  order: ["check", "warn", "Only next to each other in the input: check that they belong together"],
  none: ["–", "muted", "No partner"],
};
const howMark = (x) => {
  const [label, cls, title] = HOW[x.how] ?? HOW.none;
  return `<span class="how ${cls}" title="${esc(`${title}${x.reason ? `\n${x.reason}` : ""}`)}">${label}</span>`;
};

/** Status filter: one test for chains and receptors. */
const STATUS = {
  productive: (is) => is.every((i) => prodState(rows[i]) === "productive"),
  "non-productive": (is) => is.some((i) => prodState(rows[i]) === "non-productive"),
  failed: (is) => is.some((i) => rows[i].error),
  paired: (is, x) => isPair(x),
  unpaired: (is, x) => !isPair(x),
  check: (is, x) => !x.confident,
  differs: (is) => is.some((i) => ["v", "d", "j"].some((s) => rows[i][s]?.input)),
  ...Object.fromEntries(["new", "flagged", "edited", "reviewed", "excluded"].map((st) => [`st-${st}`, (is, x) => itemStatus(is, x) === st])),
};
/** A list item's curation status: the chain's in the Chains view, else the receptor's. */
const itemStatus = (is, x) => (view === "chains" ? rows[is[0]].status : x.status);
const STATUS_MARK = {
  new: ["○", "muted", "To review"],
  edited: ["✎", "edited", "Edited by you, not yet marked reviewed"],
  flagged: ["⚑", "flagged", "Flagged: needs a closer look"],
  reviewed: ["✓", "good", "Reviewed"],
  excluded: ["⊘", "muted", "Excluded: left out of the curated AIRR file"],
};
const statusMark = (st, note = "") => {
  const [sign, cls, title] = STATUS_MARK[st] ?? STATUS_MARK.new;
  return `<span class="mark st ${cls}" title="${esc(title + (note ? `\nNote: ${note}` : ""))}">${sign}${note ? `<sup>¶</sup>` : ""}</span>`;
};

/** List columns. `wide`: only in the expanded list. `when`: only if the data has it. `sort`: value to sort by. */
const CHAIN_COLUMNS = [
  { key: "Status", short: "St.", title: "Curation status (keys: r reviewed, f flag, x exclude, u back to review)", sort: (i) => rows[i].status, cell: (i) => `<td>${statusMark(rows[i].status, rows[i].note)}</td>` },
  { key: "#", title: "Row number in the input", wide: true, sort: (i) => i, cell: (i) => `<td class="num">${i + 1}</td>` },
  { key: "ID", sort: (i) => rows[i].id.toLowerCase(), cell: (i) => `<td class="id" title="${esc(rows[i].id)}">${esc(rows[i].id)}</td>` },
  { key: "Cell", wide: true, when: () => rows.some((r) => r.cell_id), sort: (i) => rows[i].cell_id ?? "", cell: (i) => `<td class="mono">${esc(rows[i].cell_id)}</td>` },
  { key: "Clone", wide: true, when: () => rows.some((r) => r.clone_id), sort: (i) => rows[i].clone_id ?? "", cell: (i) => `<td class="mono">${esc(rows[i].clone_id)}</td>` },
  { key: "Locus", wide: true, sort: (i) => rows[i].locus ?? "~", cell: (i) => `<td>${locPill(rows[i].locus, gloss(rows[i].locus))}</td>` },
  { key: "V", sort: (i) => rows[i].v?.call ?? "~", cell: (i) => `<td class="mono">${callOf(rows[i].v)}</td>` },
  { key: "D", wide: true, when: () => rows.some((r) => r.d), sort: (i) => rows[i].d?.call ?? "~", cell: (i) => `<td class="mono">${rows[i].d ? callOf(rows[i].d) : ""}</td>` },
  { key: "J", sort: (i) => rows[i].j?.call ?? "~", cell: (i) => `<td class="mono">${callOf(rows[i].j)}</td>` },
  { key: "Isotype", wide: true, when: () => rows.some((r) => r.c_call), sort: (i) => rows[i].isotype ?? "~", cell: (i) => `<td title="${esc(rows[i].c_call)}">${esc(rows[i].isotype)}</td>` },
  { key: "CDR3 (aa)", sort: (i) => rows[i].cdr3_aa ?? "~", cell: (i) => `<td class="mono cdr3">${esc(rows[i].cdr3_aa ?? "–")}</td>` },
  { key: "CDR3 length", title: "CDR3 length in amino acids", wide: true, sort: (i) => rows[i].cdr3_aa?.length ?? -1, cell: (i) => `<td class="num">${rows[i].cdr3_aa?.length ?? "–"}</td>` },
  { key: "Productive", short: "Prod.", sort: (i) => prodState(rows[i]), cell: (i) => `<td>${wide() ? prodBadge(rows[i]) : prodMark(rows[i])}</td>` },
  { key: "V SHM", short: "SHM", sort: (i) => rows[i].v_shm ?? -1, cell: (i) => `<td class="num mono">${pct(rows[i].v_shm)}</td>` },
  { key: "Completed", wide: true, sort: (i) => rows[i].completed ?? "", cell: (i) => `<td>${rows[i].completed == null ? "–" : rows[i].completed === "full" ? "full" : badge("neutral", rows[i].completed)}</td>` },
  { key: "Pairing", title: "How this chain was paired", sort: (i) => receptorOf(i)?.how ?? "", cell: (i) => `<td>${receptorOf(i) ? howMark(receptorOf(i)) : ""}</td>` },
];
// receptor columns: H is the heavy, β or δ chain, L the light, α or γ chain
const hv = (x, f) => (x.heavy == null ? undefined : f(rows[x.heavy]));
const lv = (x, f) => (x.light == null ? undefined : f(rows[x.light]));
const RECEPTOR_COLUMNS = [
  { key: "Status", short: "St.", title: "Curation status (keys: r reviewed, f flag, x exclude, u back to review)", sort: (k) => receptors[k].status,
    cell: (k) => `<td>${statusMark(receptors[k].status, chainsOf(receptors[k]).map((i) => rows[i].note).filter(Boolean).join(" · "))}</td>` },
  { key: "Receptor", title: "Cell id, shared name, or the chain's own name", sort: (k) => receptors[k].name.toLowerCase(),
    cell: (k) => `<td class="id" title="${esc(receptors[k].name)}">${esc(receptors[k].name)}${receptors[k].flags.length ? ` <span class="mark bad" title="${esc(receptors[k].flags.join("\n"))}">!</span>` : ""}</td>` },
  { key: "H locus", title: "Locus of the heavy, β or δ chain", wide: true, sort: (k) => hv(receptors[k], (r) => r.locus) ?? "~", cell: (k) => `<td>${locPill(hv(receptors[k], (r) => r.locus))}</td>` },
  { key: "H V", title: "V gene of the heavy, β or δ chain", sort: (k) => hv(receptors[k], (r) => r.v?.call) ?? "~", cell: (k) => `<td class="mono">${hv(receptors[k], (r) => callOf(r.v)) ?? "–"}</td>` },
  { key: "H J", title: "J gene of the heavy, β or δ chain", wide: true, sort: (k) => hv(receptors[k], (r) => r.j?.call) ?? "~", cell: (k) => `<td class="mono">${hv(receptors[k], (r) => callOf(r.j)) ?? "–"}</td>` },
  { key: "Isotype", wide: true, when: () => rows.some((r) => r.c_call), sort: (k) => hv(receptors[k], (r) => r.isotype) ?? "~", cell: (k) => `<td>${esc(hv(receptors[k], (r) => r.isotype) ?? "")}</td>` },
  { key: "H CDR3", title: "CDR3 (aa) of the heavy, β or δ chain", sort: (k) => hv(receptors[k], (r) => r.cdr3_aa) ?? "~", cell: (k) => `<td class="mono cdr3">${esc(hv(receptors[k], (r) => r.cdr3_aa) ?? "–")}</td>` },
  { key: "L locus", title: "Locus of the light, α or γ chain", wide: true, sort: (k) => lv(receptors[k], (r) => r.locus) ?? "~", cell: (k) => `<td>${locPill(lv(receptors[k], (r) => r.locus))}</td>` },
  { key: "L V", title: "V gene of the light, α or γ chain", sort: (k) => lv(receptors[k], (r) => r.v?.call) ?? "~", cell: (k) => `<td class="mono">${lv(receptors[k], (r) => callOf(r.v)) ?? "–"}</td>` },
  { key: "L J", title: "J gene of the light, α or γ chain", wide: true, sort: (k) => lv(receptors[k], (r) => r.j?.call) ?? "~", cell: (k) => `<td class="mono">${lv(receptors[k], (r) => callOf(r.j)) ?? "–"}</td>` },
  { key: "L CDR3", title: "CDR3 (aa) of the light, α or γ chain", sort: (k) => lv(receptors[k], (r) => r.cdr3_aa) ?? "~", cell: (k) => `<td class="mono cdr3">${esc(lv(receptors[k], (r) => r.cdr3_aa) ?? "–")}</td>` },
  { key: "Productive", short: "Prod.", title: "Productive: heavy / light", sort: (k) => chainsOf(receptors[k]).map((i) => prodState(rows[i])).join(),
    cell: (k) => `<td class="marks">${[receptors[k].heavy, receptors[k].light].map((i) => (i == null ? `<span class="mark muted">·</span>` : prodMark(rows[i]))).join("")}</td>` },
  { key: "V SHM", short: "SHM", title: "V gene somatic hypermutation: heavy / light", wide: true, sort: (k) => hv(receptors[k], (r) => r.v_shm) ?? -1,
    cell: (k) => `<td class="num mono">${[receptors[k].heavy, receptors[k].light].map((i) => (i == null ? "–" : pct(rows[i].v_shm))).join(" / ")}</td>` },
  { key: "Pairing", title: "How the chains were put together", sort: (k) => receptors[k].how, cell: (k) => `<td>${howMark(receptors[k])}</td>` },
];
const wide = () => workspace.classList.contains("wide");
const columns = () => (view === "chains" ? CHAIN_COLUMNS : RECEPTOR_COLUMNS).filter((c) => (wide() || !c.wide) && (!c.when || c.when()));

/** Which items the list shows, in what order. Display only: sorting and filtering what is already on screen. */
function computeOrder() {
  const words = $("#filter").value.toLowerCase().split(/\s+/).filter(Boolean);
  const status = STATUS[$("#status-filter").value];
  const chainView = view === "chains";
  let idx = (chainView ? rows : receptors).map((_, k) => k).filter((k) => {
    const x = chainView ? receptorOf(k) : receptors[k];
    const is = chainView ? [k] : chainsOf(x);
    if (status && !(x && status(is, x))) return false;
    if (!words.length) return true;
    const h = is.map((i) => haystack(rows[i])).join(" ") + (x ? ` ${x.name.toLowerCase()} ${x.how}` : "");
    return words.every((w) => h.includes(w));
  });
  const col = (chainView ? CHAIN_COLUMNS : RECEPTOR_COLUMNS).find((c) => c.key === sort.key);
  if (col) {
    // each item's value once, then one collator (50 000 rows: a few hundred ms instead of seconds)
    const key = new Map(idx.map((k) => [k, col.sort(k)]));
    idx.sort((a, b) => {
      const x = key.get(a), y = key.get(b);
      return (typeof x === "number" && typeof y === "number" ? x - y : collator.compare(String(x), String(y))) * sort.dir || a - b;
    });
  }
  order = idx;
}
const collator = new Intl.Collator(undefined, { numeric: true });
$("#filter").addEventListener("input", () => renderList());
$("#status-filter").addEventListener("change", () => renderList());

function render() {
  layout();
  showHistory();
  document.querySelectorAll("[data-view]").forEach((b) => b.classList.toggle("active", b.dataset.view === view));
  renderList();
  renderDetail();
}

function renderList() {
  computeOrder();
  const total = view === "chains" ? rows.length : receptors.length;
  const what = view === "chains" ? "chain" : "receptor";
  const paired = receptors.filter(isPair).length;
  $("#batch-count").textContent = order.length === total ? `${plural(total, what)}${view === "receptors" ? ` · ${paired} paired` : ""}` : `${order.length} of ${plural(total, what)}`;
  renderTable();  showListPos(); // filtering or sorting moves the selection in the list
}

/** The chain to select for a list item. */
const chainOfItem = (k) => (view === "chains" ? k : receptors[k].heavy ?? receptors[k].light ?? receptors[k].extra[0]);

function select(i, { scroll = true, reveal = true } = {}) {
  if (wide()) workspace.classList.remove("wide"), ($("#widen").textContent = "Expand");
  selected = i;
  showInput = false;
  render();
  if (reveal) revealSelected();
  // wide windows: the detail pane scrolls on its own; narrow ones: the page does, down past
  // the list to the detail; with the list hidden back to the top, so the bar (and its
  // Previous / Next) stays in view
  if (!scroll) return;
  if (!matchMedia("(max-width: 800px)").matches) $("#main").scrollTo({ top: 0 });
  else if (workspace.classList.contains("no-list")) scrollTo({ top: 0 }), $("#main").scrollTo({ top: 0 });
  else $("#detail").scrollIntoView({ block: "start" });
}

// Keys. The arrow keys (and Home / End) move through the list only while it has focus, so
// everywhere else they scroll as usual. The single-key shortcuts work anywhere except while
// typing, and can be switched off in About (WCAG 2.1.4: speech input types letters).
const SINGLE_KEYS = "receptorview-single-keys";
const singleKeys = () => localStorage.getItem(SINGLE_KEYS) !== "0";
$("#single-keys").checked = singleKeys();
$("#single-keys").addEventListener("change", (e) => localStorage.setItem(SINGLE_KEYS, e.target.checked ? "1" : "0"));
$("#batch-table").addEventListener("keydown", (e) => {
  if (e.altKey || e.ctrlKey || e.metaKey || !order.length) return;
  const step = { ArrowDown: 1, ArrowUp: -1, Home: -Infinity, End: Infinity }[e.key];
  if (!step) return;
  e.preventDefault();
  e.stopPropagation();
  move(step);
});
addEventListener("keydown", (e) => {
  if (e.key === "Escape" && wide()) return setWide(false);
  if (e.altKey || e.ctrlKey || e.metaKey || !rows.length || !singleKeys() || e.target.closest("input, textarea, select, [contenteditable], dialog")) return;
  if (e.key === "b") return e.preventDefault(), setListShown(workspace.classList.contains("no-list"));
  const st = { r: "reviewed", f: "flagged", x: "excluded", u: "new" }[e.key];
  if (st && rows[selected]) {
    e.preventDefault();
    const x = receptorOf(selected);
    setStatus_(view === "chains" || !x ? [selected] : chainsOf(x), st, st === "reviewed" || st === "excluded");
    return;
  }
  const step = { j: 1, k: -1 }[e.key];
  if (!step || !order.length) return;
  e.preventDefault();
  move(step);
});

/** Where the selection was last seen in the list. When it leaves the list (marked reviewed
 *  while the list shows only those to review), the item after it has moved into this place:
 *  Next goes there and Previous to the one before. */
let listAnchor = -1;
/** Where the selection is in the list as sorted and filtered: [index, list, chain]; -1 if not in it. */
function listPos() {
  const list = order.map(chainOfItem);
  // after Clear session (or before anything is annotated) there is no receptor: nothing selected
  const r = view === "chains" ? -1 : receptors.indexOf(receptorOf(selected));
  const cur = view === "chains" ? selected : r < 0 ? undefined : chainOfItem(r);
  const at = list.indexOf(cur);
  if (at >= 0) listAnchor = at;
  return [at, list, cur];
}
/** The list index a step goes to; null if there is none that way. */
function stepTarget(step) {
  const [at, list] = listPos();
  if (!list.length) return null;
  if (at >= 0) return Math.max(0, Math.min(list.length - 1, at + step));
  if (listAnchor < 0) return 0;
  const k = Math.min(step > 0 ? listAnchor : listAnchor - 1, list.length - 1);
  return k >= 0 && (step > 0 ? listAnchor < list.length : true) ? k : null;
}
/** Select the next (1) or previous (-1) item of the list, as sorted and filtered. */
function move(step) {
  if (!order.length) return;
  const [, list, cur] = listPos();
  const k = stepTarget(step);
  const next = k == null ? cur : list[k];
  if (next !== cur) select(next);
  // say where we are (screen readers); also when the move went nowhere, at the ends
  const [p, l] = listPos();
  const x = receptorOf(selected);
  $("#announce").textContent = `${view === "chains" || !x ? rows[selected].id.split(/\s/)[0] : x.name}, ${p < 0 ? "not in the list" : `${p + 1} of ${l.length}`}${next === cur ? ", end of the list" : ""}`;
}
/** The toolbar's previous / next buttons (shown while the list is hidden) and their position. */
function showListPos() {
  const [at, list] = listPos();
  $("#list-pos").textContent = list.length ? `${at < 0 ? "–" : at + 1} / ${list.length}` : "";
  const [prev, next] = [stepTarget(-1), stepTarget(1)];
  $("#prev-item").disabled = prev == null || (at >= 0 && prev === at);
  $("#next-item").disabled = next == null || (at >= 0 && next === at);
}
$("#prev-item").addEventListener("click", () => move(-1));
$("#next-item").addEventListener("click", () => move(1));

const badge = (cls, text, title = gloss(text)) => `<span class="badge ${cls}"${title ? ` title="${esc(title)}"` : ""}>${esc(text)}</span>`;
const prodBadge = (r) => r.error ? badge("bad", "not annotated", r.error)
  : r.productive === true ? badge("good", "productive")
    : r.productive === false ? badge("bad", "non-productive") : badge("neutral", "n/a");
/** The productive state as one coloured sign, for the narrow list. */
const prodMark = (r) => {
  const st = prodState(r);
  const [sign, cls] = { productive: ["✓", "good"], "non-productive": ["✗", "bad"], failed: ["!", "bad"] }[st] ?? ["–", "muted"];
  return `<span class="mark ${cls}" title="${esc(`${r.locus ?? ""} ${r.error ?? (gloss(st) ? `${st}: ${gloss(st)}` : st)}`.trim())}">${sign}</span>`;
};
const callOf = (h) => `${esc(h?.call ?? "–")}${h?.forced ? " ✎" : ""}${h?.input ? ` <span class="differs" title="Your file calls this ${esc(h.input)}. receptorview keeps its own call: mutations, CDRs and numbering come from its alignment.">≠</span>` : ""}`;

// The table is virtual: only the rows in view (and a margin) are in the page, with spacer
// rows for the rest, so 50 000 rows cost what 60 do. Rows have one height (ROW_H, measured).
let rowH = 0;
const OVERSCAN = 25;
const tableWrap = $("#batch .table-wrap");

function renderTable() {
  const cols = columns();
  const t = $("#batch-table");
  const arrow = (c) => (sort.key === c.key ? (sort.dir > 0 ? " ▲" : " ▼") : "");
  // keep the scroll position: while the new table is built the box is briefly empty, and the
  // browser would put it back at the top
  const keep = tableWrap.scrollTop;
  t.innerHTML = `<thead><tr aria-rowindex="1">${cols.map((c) => `<th data-sort="${esc(c.key)}" class="${sort.key === c.key ? "sorted" : ""}" aria-sort="${sort.key === c.key ? (sort.dir > 0 ? "ascending" : "descending") : "none"}" title="${esc((c.title ?? gloss(c.key)) || c.key)}\nClick to sort">${(!wide() && c.short) || c.key}${arrow(c)}</th>`).join("")}</tr></thead><tbody><tr class="vspace" aria-hidden="true"><td colspan="${cols.length}" style="height:${order.length * (rowH || 26)}px"></td></tr></tbody>`;
  tableWrap.scrollTop = keep;
  paintRows();
}

/** Draw the rows in view. */
function paintRows() {
  const tbody = $("#batch-table tbody");
  if (!tbody) return;
  const cols = columns();
  if (!order.length) {
    tbody.innerHTML = `<tr><td colspan="${cols.length}" class="empty">Nothing matches the filter.</td></tr>`;
    return;
  }
  const h = rowH || 26;
  const head = $("#batch-table thead")?.offsetHeight ?? 0;
  const top = Math.max(0, tableWrap.scrollTop - head);
  const from = Math.max(0, Math.floor(top / h) - OVERSCAN);
  const to = Math.min(order.length, Math.ceil((top + tableWrap.clientHeight) / h) + OVERSCAN);
  const current = view === "chains" ? selected : receptors.indexOf(receptorOf(selected));
  const spacer = (n) => (n ? `<tr class="vspace" aria-hidden="true"><td colspan="${cols.length}" style="height:${n * h}px"></td></tr>` : "");
  let html = spacer(from);
  for (let p = from; p < to; p++) {
    const k = order[p];
    html += `<tr data-k="${k}" id="item-${k}" aria-rowindex="${p + 2}" aria-selected="${k === current}" class="${k === current ? "selected" : ""}${view === "receptors" && !receptors[k].confident ? " unsure" : ""}">${cols.map((c) => c.cell(k)).join("")}</tr>`;
  }
  tbody.innerHTML = html + spacer(order.length - to);
  // for screen readers: the whole list's size, and the selected row as the active one
  const t = $("#batch-table");
  t.setAttribute("aria-rowcount", order.length + 1);
  if (tbody.querySelector(`#item-${current}`)) t.setAttribute("aria-activedescendant", `item-${current}`);
  else t.removeAttribute("aria-activedescendant");
  // measure the row height once (it follows the font size); draw again if the guess was off
  const first = tbody.querySelector("tr[data-k]");
  if (!rowH && first) {
    rowH = first.getBoundingClientRect().height || 26;
    if (Math.abs(rowH - h) > 0.5) paintRows();
  }
}

let paintQueued = false;
tableWrap.addEventListener("scroll", () => {
  if (paintQueued) return;
  paintQueued = true;
  requestAnimationFrame(() => { paintQueued = false; paintRows(); });
}, { passive: true });
addEventListener("resize", () => paintRows());

// one listener for the whole table: rows select, headers sort (ascending, descending, input order)
$("#batch-table").addEventListener("click", (e) => {
  const tr = e.target.closest("tbody tr[data-k]");
  if (tr) return select(chainOfItem(+tr.dataset.k), { reveal: false });
  const th = e.target.closest("th[data-sort]");
  if (!th) return;
  const k = th.dataset.sort;
  sort = sort.key !== k ? { key: k, dir: 1 } : sort.dir > 0 ? { key: k, dir: -1 } : { key: null, dir: 1 };
  renderList();
});

/** Scroll the list so the selected item is in view (after moving with the keys or jumping to it), not on every redraw. */
function revealSelected() {
  const current = view === "chains" ? selected : receptors.indexOf(receptorOf(selected));
  const p = order.indexOf(current);
  if (p < 0) return;
  const h = rowH || 26;
  const head = $("#batch-table thead")?.offsetHeight ?? 0;
  const y = p * h;
  const top = tableWrap.scrollTop;
  const view_h = tableWrap.clientHeight - head;
  if (y < top) tableWrap.scrollTop = y;
  else if (y + h > top + view_h) tableWrap.scrollTop = y + h - view_h;
  paintRows();
  // the estimate can be off by a little (row heights are fractional): measure and correct
  const tr = $("#batch-table tr.selected");
  if (!tr) return;
  const box = tableWrap.getBoundingClientRect(), row = tr.getBoundingClientRect();
  if (row.bottom > box.bottom) tableWrap.scrollTop += row.bottom - box.bottom;
  else if (row.top < box.top + head) tableWrap.scrollTop -= box.top + head - row.top;
}

// ---------- detail: the selected chain's receptor, chains side by side ----------
const ROLE = { IGH: "heavy", IGK: "κ light", IGL: "λ light", TRB: "β", TRA: "α", TRD: "δ", TRG: "γ" };
/** "IGH heavy chain" label for card titles. */
/** A locus as a coloured pill (each locus has its own colour). */
const locPill = (l, title = "") => (l ? `<span class="loc loc-${esc(l)}"${title ? ` title="${esc(title)}"` : ""}>${esc(l)}</span>` : "–");
const chainTag = (r) => `<span class="chain-tag" title="${esc(r.id)}">${r.locus ?? r.chain ? locPill(r.locus ?? r.chain) : ""}${ROLE[r.locus ?? r.chain] ? ` ${ROLE[r.locus ?? r.chain]}` : ""} · ${esc(r.id.split(/\s/)[0])}</span>`;

/** Bases per alignment row: as many whole codons as fit the alignment card's width (measured
 *  with a hidden copy of the card, so it is right before the first alignment is drawn). */
let alnPerShown = 0;
let monoCh = 0;
function alnPer() {
  const probe = document.createElement("section");
  probe.className = "card";
  probe.style.visibility = "hidden"; // laid out like a real card in the pane, removed before it is painted
  probe.innerHTML = `<div class="aln"><div class="aln-block"><div class="lab"></div><div class="row"><span>0</span></div></div></div>`;
  const host = $("#detail");
  host.append(probe);
  const aln = probe.querySelector(".aln");
  if (!monoCh) monoCh = probe.querySelector(".row span").getBoundingClientRect().width || 7.8;
  const avail = aln.clientWidth - probe.querySelector(".lab").getBoundingClientRect().width;
  probe.remove();
  return Math.max(30, Math.floor(avail / monoCh / 3) * 3);
}
// the detail pane changed width (window, splitter, list hidden): re-flow the alignment rows
new ResizeObserver(() => {
  clearTimeout(alnResize);
  alnResize = setTimeout(() => rows[selected] && alnPerShown && alnPer() !== alnPerShown && renderDetail(), 150);
}).observe($("#detail"));
let alnResize = 0;

async function renderDetail() {
  const token = ++detailToken;
  const el = $("#detail");
  const x = receptorOf(selected);
  if (!rows[selected] || !x) { el.innerHTML = ""; return; }
  // the chain view shows the chain clicked, alone; the receptor view the receptor's pair
  const one = view === "chains";
  const chains = one ? [selected] : [x.heavy, x.light].filter((i) => i != null);
  // the chain the head's partner picker is for: the one on screen in the chain view
  const anchor = one ? selected : x.heavy ?? x.light;
  const per = (alnPerShown = alnPer());
  let ds, cands;
  try {
    [ds, cands] = await Promise.all([
      // 3D: a chain alone is modelled alone unless a partner is picked in its 3D card
      Promise.all(chains.map((i) => call("detail", i, per, partners.get(i) ?? (one ? -2 : -1)))),
      call("partner_candidates", anchor),
    ]);
  } catch {
    return; // the input changed meanwhile
  }
  if (token !== detailToken) return;
  const both = ds.length === 2;
  const part = (k, html) => (html ? `<div class="chain-part" data-chain="${chains[k]}">${html}</div>` : "");
  const side = (fn) => { const ps = ds.map((d, k) => part(k, fn(d))).filter(Boolean); return ps.length ? `<div class="${both ? "pair-cols" : "one-col"}">${ps.join("")}</div>` : ""; };
  const stack = (fn) => ds.map((d, k) => part(k, fn(d))).join("");
  const ok = ds.filter((d) => !d.r.error);
  const st = ds.findIndex((d) => d.structure);
  const parts = [
    ["Overview", receptorHead(x, cands, anchor, one) + side(summaryCard)],
    ["Curation", side(curationCard)],
    [ok.some((d) => d.r.input_type === "aa") && !ok.some((d) => d.alignment) ? "Numbering" : "Alignment", stack((d) => d.r.error ? "" : d.alignment ? alignmentCard(d) : d.numbered ? numberedCard(d) : "")],
    ["Mutations", side(mutationsCard)],
    ["Developability", side(developabilityCard)],
    ["3D structure", st >= 0 ? `<div class="chain-part" data-chain="${chains[st]}">${structureCard(ds[st].structure)}</div>` : ""],
    ["Sequences", stack(sequencesCard)],
  ].filter(([, html]) => html);
  const nav = parts.length > 2 ? `<nav class="secnav">${parts.map(([label], k) => `<a href="#" data-sec="${k}">${label}</a>`).join("")}</nav>` : "";
  el.innerHTML = `<article class="seq">${nav}${parts.map(([, html], k) => `<div class="sec" data-sec="${k}">${html}</div>`).join("")}</article>`;
  const art = el.firstElementChild;
  art.querySelectorAll(".secnav a").forEach((a) => a.addEventListener("click", (e) => {
    e.preventDefault();
    art.querySelector(`.sec[data-sec="${a.dataset.sec}"]`).scrollIntoView({ behavior: "smooth", block: "start" });
  }));
  bindReceptorHead(art, x, anchor, one ? [selected] : chainsOf(x));
  showListPos();
  art.querySelectorAll(".chain-part").forEach((p) => {
    const i = +p.dataset.chain;
    bindChain(p, ds[chains.indexOf(i)], i);
  });
}

/** The receptor's name, how its chains were paired, and the partner controls. */
/** The head of the detail: the receptor, or with `one` only the chain `anchor` (chain view).
 *  The partner picker is for `anchor`. */
function receptorHead(x, cands, anchor, one = false) {
  const only = one ? anchor : null;
  const other = partnerIn(x, anchor);
  const [label, cls, title] = HOW[x.how] ?? HOW.none;
  const name = (i) => esc(rows[i].id.split(/\s/)[0]);
  const opt = (c) => `<option value="${c.i}">${esc(c.id)} · ${esc(c.locus)} ${esc(c.v ?? "")} ${esc(c.cdr3_aa ?? "")}${c.paired_in ? ` (now in ${esc(c.paired_in)})` : ""}</option>`;
  const free = cands.filter((c) => !c.paired_in && c.i !== other);
  const taken = cands.filter((c) => c.paired_in && c.i !== other);
  const picker = rows[anchor].error ? "" : `<label class="partner-pick">${other != null ? "Partner" : "Find a partner"}
      <select data-partner-of="${anchor}" title="Choose the chain that belongs with ${name(anchor)}">
        ${other != null ? `<option value="${other}" selected>${name(other)} · ${esc(rows[other].locus ?? "")}</option>` : `<option value="" selected>${cands.length ? "choose a chain…" : "no chain of the other type in the input"}</option>`}
        ${other != null ? `<option value="-1">keep ${name(anchor)} alone</option>` : ""}
        ${x.how === "manual" ? `<option value="-2">↺ back to the automatic pairing</option>` : ""}
        ${free.length ? `<optgroup label="without a partner">${free.map(opt).join("")}</optgroup>` : ""}
        ${taken.length ? `<optgroup label="already paired (moves it here)">${taken.map(opt).join("")}</optgroup>` : ""}
      </select></label>`;
  return `<section class="card receptor-head">
    <div class="summary-top">
      ${only != null ? `<h2>${name(only)}</h2>
      <span class="how" title="The chain view shows each chain on its own; the receptor view shows it with its partner">one chain</span>
      ${other != null ? `<button type="button" class="mini" data-goto="${other}" title="Open the partner chain, in the chain view">→ Partner ${name(other)}</button>` : ""}
      ${isPair(x) || x.extra.length ? `<button type="button" class="mini" data-show-pair title="Switch to the receptor view: this chain with its partner side by side">Show as pair</button>` : ""}` : `<h2>${esc(x.name)}</h2>
      <span class="how ${cls}" title="${esc(title)}">${isPair(x) ? (x.how === "order" ? "suggested pair" : `paired by ${label === "you" ? "you" : label}`) : "single chain"}</span>
      ${x.flags.map((f) => badge("bad", f, "")).join(" ")}
      <span class="muted">${esc(x.reason)}</span>`}
    </div>
    <div class="controls">
      <span class="status-btns" role="group" aria-label="Curation status of this receptor">
        ${Object.entries({ reviewed: "Reviewed", flagged: "Flag", excluded: "Exclude", new: "To review" }).map(([st, label]) =>
          `<button type="button" class="mini st-${st}${(only != null ? rows[only].status : x.status) === st ? " on" : ""}" data-status="${st}" title="${esc(STATUS_MARK[st][2])} · key ${{ reviewed: "r", flagged: "f", excluded: "x", new: "u" }[st]}">${STATUS_MARK[st][0]} ${label}</button>`).join("")}
      </span>
      ${picker}
      ${!x.confident && isPair(x) ? `<button type="button" class="mini" data-confirm="${anchor}:${other}" title="Keep these two together: the pair counts as chosen by you">Confirm pair</button>` : ""}
      <span class="dl-receptor"><span class="muted">Download ${only == null && (isPair(x) || x.extra.length) ? "this receptor" : "this chain"}:</span>
        <button type="button" class="mini" data-dl="airr" title="One AIRR file with a row per chain; paired chains share a cell_id">AIRR TSV</button><button type="button" class="mini" data-dl="completed" title="Completed V(D)J sequences of its chains, FASTA">FASTA</button><button type="button" class="mini" data-dl="json" title="All results for its chains, JSON">JSON</button></span>
      ${x.extra.length ? `<span class="muted">Also in this cell: ${x.extra.map((i) => `<a href="#" data-goto="${i}">${name(i)}</a> ${locPill(rows[i].locus)}`).join(", ")}</span>` : ""}
    </div>
  </section>`;
}

async function setPartner(i, j) {
  try {
    receptors = await call("set_partner", i, j, stamp());
  } catch (e) {
    setStatus(e.message);
    return;
  }
  selected = i;
  render();
  autosave();
}

/** The partner of chain `i` in its receptor: the other of heavy and light; none for a chain
 *  that is neither (an extra chain of the cell). */
const partnerIn = (x, i) => (i === x.heavy ? x.light : i === x.light ? x.heavy : null);

/** `scope`: the chains the status buttons and downloads act on. */
function bindReceptorHead(el, x, anchor, scope) {
  el.querySelector("select[data-partner-of]")?.addEventListener("change", (e) => {
    const v = e.target.value;
    if (v !== "" && +v !== partnerIn(x, anchor)) setPartner(anchor, +v);
  });
  el.querySelector("[data-confirm]")?.addEventListener("click", (e) => {
    const [a, b] = e.target.dataset.confirm.split(":").map(Number);
    setPartner(a, b);
  });
  el.querySelectorAll("[data-goto]").forEach((a) => a.addEventListener("click", (e) => { e.preventDefault(); select(+a.dataset.goto); }));
  el.querySelector("[data-show-pair]")?.addEventListener("click", () => { view = "receptors"; sort = { key: null, dir: 1 }; select(selected); });
  el.querySelectorAll("[data-status]").forEach((b) => b.addEventListener("click", () => setStatus_(scope, b.dataset.status, false)));
  el.querySelectorAll(".dl-receptor [data-dl]").forEach((b) => b.addEventListener("click", () => download(b.dataset.dl, scope)));
}

// ---------- curation ----------
/** Apply a curation call that returns one row (or several) for chain(s), then redraw and save. */
async function curate(fn, ...args) {
  try {
    const out = await call(fn, ...args, stamp());
    const list = Array.isArray(out) ? out : [out];
    const is = fn === "set_status" ? JSON.parse(args[0]) : [args[0]];
    list.forEach((row, k) => (rows[is[k]] = row));
  } catch (e) {
    setStatus(e.message);
    return false;
  }
  // a status or note doesn't change the pairing: update just the receptors of these chains
  const changed = fn === "set_status" ? JSON.parse(args[0]) : fn === "set_note" ? [args[0]] : null;
  const patched = changed && (await call("receptors_of", JSON.stringify(changed))).every((x) => {
    const old = receptorOf(chainsOf(x)[0]);
    return old && Object.assign(old, x);
  });
  if (!patched) await refreshReceptors();
  // the card first (its data comes from the worker), then the list, which is drawn at once
  const detail = renderDetail();
  layout(); showHistory(); renderList();
  await detail;
  autosave();
  return true;
}

/** Status for chains; `next`: then move to the next item in the list. */
async function setStatus_(chains, st, next) {
  if (!(await curate("set_status", JSON.stringify(chains), st))) return;
  setStatus(`${plural(chains.length, "chain")} ${st === "new" ? "back to review" : st}`);
  // to the next item: also when this one just left the (filtered) list
  if (next) {
    const k = stepTarget(1);
    const list = order.map(chainOfItem);
    if (k != null && list[k] !== listPos()[2]) select(list[k]);
  }
}

/** The chain's status, note and corrections (ends and bases are edited in the alignment). */
function curationCard({ r }) {
  const st = r.curation?.status ?? "new";
  const c = r.curation ?? {};
  const loci = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"];
  return `<section class="card curation">
    <div class="section-head"><h2>Curation ${chainTag(r)}</h2>
      <label class="bar-field">Status <select data-cur="status">${Object.entries(STATUS_MARK).map(([k, [sign, , t]]) => `<option value="${k}"${k === st ? " selected" : ""}>${sign} ${k === "new" ? "to review" : k}</option>`).join("")}</select></label></div>
    <textarea data-cur="note" rows="2" placeholder="Note: what you checked, what looks odd…">${esc(c.note ?? "")}</textarea>
    <div class="cur-grid">
      <label>Locus <select data-cur="locus"><option value="">${c.locus ? "↺ as annotated" : `as annotated (${esc(r.locus ?? "none")})`}</option>${loci.map((l) => `<option value="${l}"${c.locus === l ? " selected" : ""}>${l}</option>`).join("")}</select></label>
      <label>Productive <select data-cur="productive"><option value="">${c.productive != null ? "↺ as annotated" : `as annotated (${r.productive == null ? "n/a" : r.productive ? "yes" : "no"})`}</option><option value="T"${c.productive === true ? " selected" : ""}>yes</option><option value="F"${c.productive === false ? " selected" : ""}>no</option></select></label>
    </div>
    ${r.edits ? `<div class="muted small" title="As written to the curated AIRR file (curation_edits)">Changed by you: ${esc(r.edits)}</div>` : ""}
  </section>`;
}

function bindCuration(el, d, i) {
  bindSequenceEditor(el, d, i);
  bindColourBy(el, d, i);
  const card = el.querySelector(".curation");
  if (!card) return;
  card.querySelector('[data-cur="status"]').addEventListener("change", (e) => setStatus_([i], e.target.value, false));
  const note = card.querySelector('[data-cur="note"]');
  note.addEventListener("change", () => curate("set_note", i, note.value));
  ["locus", "productive"].forEach((f) => card.querySelector(`[data-cur="${f}"]`).addEventListener("change", (e) => curate("correct", i, f, e.target.value)));
}

/** Clicks in the alignment: fix or trim at a read base, stop filling at a germline base,
 *  and the end editor's buttons. */
function bindSequenceEditor(el, d, i) {
  const r = d.r;
  const setEnds = async (patch, msg) => {
    if (await curate("set_ends", i, JSON.stringify({ ...(r.ends ?? {}), ...patch }))) setStatus(msg);
  };
  el.querySelectorAll(".aln [data-q]").forEach((cell) => cell.addEventListener("click", () => openFixer(cell, i, +cell.dataset.q, r.sequence[+cell.dataset.q], trimChoices(r, +cell.dataset.q, cell.dataset.end), setEnds)));
  el.querySelectorAll(".aln [data-end]:not([data-q])").forEach((cell) => {
    cell.title = `${cell.title} · click to stop filling the ${cell.dataset.end}′ end from germline`;
    cell.addEventListener("click", () => setEnds({ [`no_fill_${cell.dataset.end}`]: true }, `${cell.dataset.end}′ end no longer filled from germline`));
  });
  el.querySelectorAll(".seq-editor [data-ends]").forEach((b) => b.addEventListener("click", () => setEnds(JSON.parse(b.dataset.ends), "Ends changed")));
  el.querySelector(".seq-editor [data-undo-fix]")?.addEventListener("click", () => curate("undo_fix", i));
}

/** Trim buttons for a read base: cut the read up to it (5′) or from it (3′), or, on a base
 *  already cut, keep the read from there. */
function trimChoices(r, pos, cutEnd) {
  const c = r.completed;
  if (!c || pos < c.read_from || pos >= c.read_to) return [];
  const fill = (k) => (r.ends?.[`no_fill_${k}`] ? "" : "; germline fills in");
  // shortening a cut for low quality makes both ends the user's: the other end keeps its cut as it is
  const own = (k, patch) => (c[`low_quality_${k}`] > 0 ? { keep_low_quality: true, [`cut_${k === "5" ? "3" : "5"}`]: c[`cut_${k === "5" ? "3" : "5"}`], ...patch } : patch);
  if (cutEnd === "5") return [{ label: "Keep from here", title: "Trim the 5′ end only up to the base before this one", patch: own("5", { cut_5: pos - c.read_from }), msg: "5′ trim shortened" }];
  if (cutEnd === "3") return [{ label: "Keep to here", title: "Trim the 3′ end only after this base", patch: own("3", { cut_3: c.read_to - pos - 1 }), msg: "3′ trim shortened" }];
  const mid = (c.read_from + c.read_to) / 2;
  return pos < mid
    ? [{ label: `Trim 5′ to here`, title: `Cut the read's first ${pos - c.read_from + 1} nt, up to and including this base${fill("5")}`, patch: { cut_5: pos - c.read_from + 1 }, msg: `5′ end trimmed by ${pos - c.read_from + 1} nt` }]
    : [{ label: `Trim 3′ from here`, title: `Cut the read's last ${c.read_to - pos} nt, from this base on${fill("3")}`, patch: { cut_3: c.read_to - pos }, msg: `3′ end trimmed by ${c.read_to - pos} nt` }];
}

/** A small form at a base: type the right base(s), delete it, or trim the read there. */
function openFixer(cell, i, pos, base, trims = [], setEnds = null) {
  document.querySelector(".fixer")?.remove();
  const box = document.createElement("form");
  box.className = "fixer card";
  box.innerHTML = `<div class="small">Base ${pos + 1} of the read: <b class="mono">${esc(base)}</b></div>
    <div class="row"><input class="mono" maxlength="12" value="${esc(base)}" aria-label="Correct base(s)" title="One base replaces it; several replace it with those (insertion); A, C, G, T or N">
    <button type="submit" class="mini primary">Fix</button><button type="button" class="mini" data-del title="Delete this base">Delete</button><button type="button" class="mini" data-cancel>Cancel</button></div>
    ${trims.length ? `<div class="row">${trims.map((t, k) => `<button type="button" class="mini" data-trim="${k}" title="${esc(t.title)}">${esc(t.label)}</button>`).join("")}<span class="small muted">${esc(trims[0].title)}</span></div>` : ""}
    <div class="small muted">The read is annotated again; the original is kept and the change logged.</div>`;
  document.body.append(box);
  const rect = cell.getBoundingClientRect();
  box.style.left = `${Math.min(innerWidth - box.offsetWidth - 8, Math.max(8, rect.left - 20))}px`;
  box.style.top = `${rect.bottom + 6 + box.offsetHeight > innerHeight ? rect.top - box.offsetHeight - 6 : rect.bottom + 6}px`;
  const input = box.querySelector("input");
  input.select();
  const close = () => box.remove();
  box.addEventListener("submit", async (e) => {
    e.preventDefault();
    const to = input.value.trim();
    if (!to || to.toUpperCase() === base.toUpperCase()) return close();
    close();
    if (await curate("fix_base", i, pos, 1, to)) setStatus(`Base ${pos + 1}: ${base} → ${to.toUpperCase()}`);
  });
  box.querySelector("[data-del]").addEventListener("click", async () => { close(); if (await curate("fix_base", i, pos, 1, "")) setStatus(`Base ${pos + 1} (${base}) deleted`); });
  box.querySelector("[data-cancel]").addEventListener("click", close);
  box.querySelectorAll("[data-trim]").forEach((b) => b.addEventListener("click", () => { close(); const t = trims[+b.dataset.trim]; setEnds?.(t.patch, t.msg); }));
  box.addEventListener("keydown", (e) => e.key === "Escape" && close());
  setTimeout(() => addEventListener("pointerdown", function away(e) { if (!box.contains(e.target)) { close(); removeEventListener("pointerdown", away); } }), 0);
}

/** The language model for a locus: antibodies and TCRs have one each. */
const plmFor = (locus) => (locus?.startsWith("TR") ? "tcrlang" : "ablang2");

/** "Colour by" on the alignment: repaint the residues, fetching model scores when needed. */
const scales = new Map(); // chain index → {hyd, chg} per residue

/** Paint one chain's alignments in the current scheme (all of them, when it is on screen). */
function paintPart(part) {
  const i = +part.dataset.chain;
  const vals = colourBy === "plm" ? plmScores.get(aaOf(part)) : scales.get(i)?.[colourBy];
  part.querySelectorAll(".aln").forEach((aln) => {
    aln.querySelectorAll("[data-r]").forEach((c) => {
      c.classList.remove("cb", ...[...c.classList].filter((x) => x.startsWith("cb-")));
      const v = vals?.[+c.dataset.r];
      if (colourBy !== "mut" && v != null && !Number.isNaN(v)) c.classList.add("cb", `cb-${colourBy}-${bucketOf[colourBy](v)}`);
    });
  });
  const note = part.querySelector(".cb-note");
  if (note) {
    note.innerHTML = colourBy === "mut" || !vals ? "" : `<div class="aln-legend">${COLOUR_BY[colourBy].legend}<span>${esc(COLOUR_BY[colourBy].title)}</span></div>`;
  }
}

const repaintAll = () => document.querySelectorAll(".chain-part[data-chain]").forEach(paintPart);

function bindColourBy(el, d, i) {
  const a = d.alignment ?? d.numbered;
  if (a) scales.set(i, { hyd: a.hydropathy, chg: a.charge });
  const note = () => el.querySelector(".cb-note");
  const fetchScores = async (sel) => {
    const aa = aaOf(el);
    if (plmScores.has(aa)) return true;
    if (scoring.has(aa)) return scoring.get(aa);
    const job = scoreChain(sel);
    const partner = partnerChain(i);
    scoring.set(aa, job);
    if (partner) scoring.set(partner.aa, job);
    try {
      return await job;
    } finally {
      scoring.delete(aa);
      if (partner) scoring.delete(partner.aa);
    }
  };
  const scoreChain = async (sel) => {
    const aa = aaOf(el);
    if (!aa) return false;
    if (!(await modelsInstalled())) {
      note().textContent = "The language models are not installed on this server (run `pixi run -e models models`).";
      return false;
    }
    const model = plmFor(d.r.locus);
    const name = model === "ablang2" ? "AbLang2" : "TCRLang";
    const partner = partnerChain(i);
    const heavyFirst = !isLight(d.r.locus);
    sel.disabled = true;
    // progress under the alignment and in the status line, so it shows wherever you look
    const show = (text) => { note().innerHTML = `<span class="busy">${esc(text)}</span>`; setStatus(text); };
    show(`Scoring with ${name}…`);
    const t0 = performance.now();
    try {
      const res = await scoreResidues(model, heavyFirst ? aa : partner?.aa ?? "", heavyFirst ? partner?.aa ?? "" : aa, (p) => show(
        p.stage === "download" ? `Downloading the ${name} model: ${(p.loaded / 1e6).toFixed(0)} of ${(p.total / 1e6).toFixed(0)} MB (once; kept in this browser)`
        : p.stage === "load" ? `Starting ${name}…`
        : `Scoring with ${name}…`));
      setStatus(`Likelihood from ${name}${partner ? " (pair scored together)" : ""} · ${((performance.now() - t0) / 1000).toFixed(1)} s`);
      plmScores.set(aa, heavyFirst ? res.first : res.second);
      if (partner) plmScores.set(partner.aa, heavyFirst ? res.second : res.first);
      return true;
    } catch (e) {
      note().textContent = `Could not score this chain: ${e.message}`;
      setStatus(`Likelihood: could not score this chain: ${e.message}`);
      return false;
    } finally {
      sel.disabled = false;
    }
  };
  el.querySelectorAll("select.colour-by").forEach((sel) => {
    sel.value = colourBy;
    sel.addEventListener("change", async () => {
      colourBy = sel.value;
      localStorage.setItem("receptorview-colour-by", colourBy);
      document.querySelectorAll("select.colour-by").forEach((o) => (o.value = colourBy));
      if (colourBy === "plm" && !(await fetchScores(sel))) colourBy = "mut";
      repaintAll();
    });
  });
  if (colourBy !== "mut") paintPart(el);
  // Likelihood stays chosen across reloads and receptors: score this chain when it is shown
  // (after the partner chain is on the page too, so the pair is scored together)
  const sel = el.querySelector("select.colour-by");
  if (colourBy === "plm" && sel && !plmScores.has(aaOf(el))) {
    setTimeout(async () => {
      if (!el.isConnected || colourBy !== "plm") return;
      if (await fetchScores(sel)) repaintAll();
    }, 0);
  }
}

/** The receptor's other chain, as it is drawn next to this one: the paired language models
 *  score each chain in the context of its partner. */
function partnerChain(i) {
  for (const p of document.querySelectorAll(".chain-part[data-chain]")) {
    const j = +p.dataset.chain;
    const aa = (p.querySelector(".aln")?.dataset.aa ?? "").replace(/[^A-Z]/g, "");
    if (j !== i && aa) return { i: j, aa };
  }
  return null;
}

const isLight = (locus) => ["IGK", "IGL", "TRA", "TRG"].includes(locus);

/** Events inside one chain's part of the detail. */
function bindChain(el, d, i) {
  bindCuration(el, d, i);
  el.querySelectorAll("select.gene-pick").forEach((sel) => sel.addEventListener("change", async () => {
    if (sel.value === "__keep") return;
    sel.disabled = true;
    rows[i] = await call("choose_allele", i, sel.dataset.seg, sel.value, stamp());
    await refreshReceptors();
    render();
    autosave();
  }));
  el.querySelectorAll("[data-copy]").forEach((b) => b.addEventListener("click", async (e) => {
    e.preventDefault();
    const [k, kind] = b.dataset.copy.split(":");
    await navigator.clipboard.writeText(d.sequences[k][kind]);
    const t = b.textContent;
    b.textContent = "copied";
    setTimeout(() => (b.textContent = t), 900);
  }));
  if (d.structure) bindStructure(el, i, d.structure, call, (p) => { partners.set(i, p); renderDetail(); });
}

/** The input file's own call for this gene, when it has one: same, or marked where it differs. */
function inputLine(inputs, seg) {
  const c = inputs?.find((x) => x.segment === seg);
  if (!c) return "";
  const what = { same: "agrees", allele: "other allele", gene: "other gene or name", none: "we found none" }[c.agree];
  return `<div class="input-call ${c.agree === "same" ? "same" : "differs"}" title="The call in your file. receptorview keeps its own: mutations, CDRs and numbering come from its alignment.">your file: <span class="mono">${esc(c.input)}</span> · ${what}</div>`;
}

function geneBox(label, h, seg, inputs, kind = "nt") {
  const unit = kind === "aa" ? "aa" : "nt";
  if (!h) return `<div class="gene"><div class="k"${titleAttr(label)}>${label}</div><div class="v muted">not found</div>${inputLine(inputs, seg)}</div>`;
  const ties = h.ties.filter((t) => t !== h.call);
  const func = h.functional === false ? ` ${badge("bad", "ORF/P", "Non-functional in the reference set")}` : "";
  const alts = h.alternatives.filter((a) => a.call !== h.call);
  const opts = [
    `<option value="__keep" selected>use another allele…</option>`,
    h.forced ? `<option value="">↺ back to best hit (${esc(h.alternatives[0]?.call ?? "")})</option>` : "",
    `<optgroup label="best first (by alignment score)">`,
    ...alts.map((a) => `<option value="${esc(a.call)}">${esc(a.call)} · ${pct(a.identity)} over ${a.length} ${unit}</option>`),
    `</optgroup>`,
  ];
  return `<div class="gene ${h.forced ? "forced" : ""}">
    <div class="k"><span${titleAttr(label)}>${label}${h.forced ? ` ${badge("neutral", "chosen", "Chosen by you, not the best hit")}` : ""}</span>
      ${alts.length || h.forced ? `<select class="gene-pick" data-seg="${seg}" title="Re-annotate against another allele">${opts.join("")}</select>` : ""}</div>
    <div class="v">${esc(h.call)}${func}</div>
    <div class="sub" title="Share of aligned bases identical to the germline allele · length of the aligned part of your sequence">${pct(h.identity)} identity · ${h.q_end - h.q_start} ${ab(unit)}</div>
    ${ties.length ? `<div class="ties" title="${esc(ties.join(", "))}">equally good: ${esc(ties.slice(0, 3).join(", "))}${ties.length > 3 ? ` +${ties.length - 3}` : ""}</div>` : ""}${inputLine(inputs, seg)}</div>`;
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
      ${r.locus || r.chain ? locPill(r.locus ?? r.chain, gloss(r.locus ?? r.chain)) : ""}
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
    ${r.v ? `<div class="genes">${geneBox("V gene", r.v, "v", r.input_calls, r.input_type)}${heavy && r.input_type === "nt" ? geneBox("D gene", r.d, "d", r.input_calls) : ""}${geneBox("J gene", r.j, "j", r.input_calls, r.input_type)}${r.c ? geneBox("C gene", r.c, "c") : ""}</div>` : ""}
    ${r.error ? "" : `<div class="cdr3-box">
      <div class="stat" title="IMGT junction: CDR3 plus the conserved Cys104 and Trp/Phe118 (shown grey)"><span class="k">Junction (aa)</span><span class="big">${junction}</span></div>
      ${r.cdr3_aa ? stat("CDR3 length", `${r.cdr3_aa.length} aa`, "IMGT CDR3: the junction without the conserved Cys104 and Trp/Phe118") : ""}
      ${s ? (r.input_type === "nt" ? stat("V mutations (nt)", `${s.v_mutations} / ${s.v_aligned} · ${pct(s.v_frequency)}`, "Somatic hypermutation: nucleotides that differ from the germline V gene, out of the V nucleotides aligned") : "") + stat("V mutations (aa)", `${s.v_aa_mutations} / ${s.v_aa_aligned} · ${pct(s.v_aa_frequency)}`, "Amino acids that differ from the germline V gene, out of the V codons aligned") : ""}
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
    `<span${c.c ? ` class="${c.c}"` : ""}${c.h ? ` title="${esc(c.h)}${c.q != null ? " · click to fix" : ""}"` : ""}${c.q != null ? ` data-q="${c.q}"` : ""}${c.e ? ` data-end="${c.e}"` : ""}${c.r != null ? ` data-r="${c.r}"` : ""}>${c.s ? `<small>${esc(c.t)}</small>` : esc(c.t)}</span>`).join("")}</div>`).join("")}</div>`).join("");

/** Ways to colour the amino acids of the alignment. "mut" is the colouring built into the
 *  view (mutations, stops, Vernier); the others paint each residue from a per-residue value:
 *  the language model's log-likelihood, hydropathy or charge. */
const COLOUR_BY = {
  mut: { label: "Mutations" },
  plm: {
    label: "Likelihood",
    title: "How likely each amino acid is where it sits, from an antibody (AbLang2) or TCR (TCRLang) language model running in this browser",
    legend: `<span class="muted">unlikely</span>${[0, 1, 2, 3, 4].map((k) => `<i class="sw cb-plm-${k}"></i>`).join("")}<span class="muted">as expected</span>`,
  },
  hyd: {
    label: "Hydrophobicity",
    title: "Kyte-Doolittle hydropathy of each amino acid",
    legend: `<span class="muted">polar</span>${[0, 1, 2, 3, 4].map((k) => `<i class="sw cb-hyd-${k}"></i>`).join("")}<span class="muted">hydrophobic</span>`,
  },
  chg: {
    label: "Charge",
    title: "Charge of each amino acid side chain at pH 7",
    legend: `<span class="muted">negative</span>${[0, 1, 2, 3, 4].map((k) => `<i class="sw cb-chg-${k}"></i>`).join("")}<span class="muted">positive</span>`,
  },
};
/** Thresholds per scheme: the value's bucket, 0–4. */
const bucketOf = {
  plm: (v) => (v < -3.5 ? 0 : v < -2 ? 1 : v < -1 ? 2 : v < -0.3 ? 3 : 4),
  hyd: (v) => (v < -3 ? 0 : v < -1 ? 1 : v < 1 ? 2 : v < 3 ? 3 : 4),
  chg: (v) => (v < -0.5 ? 0 : v < -0.05 ? 1 : v <= 0.05 ? 2 : v <= 0.5 ? 3 : 4),
};

function alignmentCard({ r, alignment: a }) {
  const filled = [a.filled_5 && `${a.filled_5} nt 5′`, a.filled_3 && `${a.filled_3} nt 3′`].filter(Boolean);
  return `<section class="card">
    <div class="section-head"><h2>Alignment to germline ${chainTag(r)}</h2>
      <label class="bar-field" title="How to colour the amino acids">Colour by <select class="colour-by">${Object.entries(COLOUR_BY).map(([k, v]) => `<option value="${k}"${k === colourBy ? " selected" : ""}>${v.label}</option>`).join("")}</select></label></div>
    <div class="cb-note muted small"></div>
    <div class="aln-legend">
      <span><i style="background:var(--mut-r)"></i>${ab("replacement")}</span>
      <span><i style="background:var(--mut-s)"></i>${ab("silent")}</span>
      <span><i style="background:var(--warn)"></i>${ab("indel")}</span>
      <span><i style="background:var(--cdr1)"></i>${ab("CDR1")}</span>
      <span><i style="background:var(--cdr2)"></i>${ab("CDR2")}</span>
      <span><i style="background:var(--cdr3)"></i>${ab("CDR3")}</span>
      ${a.cdr3_differs ? `<span title="CDR3 shown and exported is IMGT's, as AIRR defines it; the region track follows ${esc(a.cdr3_differs)}"><i class="cdr3-diff"></i>CDR3 in ${esc(a.cdr3_differs)} or IMGT only</span>` : ""}
      ${a.vernier ? `<span><u class="vernier-key">X</u> ${ab("Vernier", "Vernier residue")}</span>` : ""}
      <span>“.” = identical to germline</span>
      ${filled.length ? `<span><span class="filled mono">acg</span> = from germline, not in the read (${filled.join(", ").replace(/ nt /g, ` ${ab("nt")} `)})</span>` : ""}
      ${r.has_quality ? `<span title="Read bases below Q20 (more than 1 in 100 may be wrong); hover a base for its score"><span class="lowq-key mono">ACG</span> = low quality</span>` : ""}
    </div>
    ${endsBar(r)}
    <div class="aln" data-aa="${esc(a.aa ?? "")}">${blocksHTML(a.blocks)}</div>
  </section>`;
}

/** Above the alignment: what happens at each end of the read, with the choices to change it,
 *  and the bases fixed by hand. */
function endsBar(r) {
  const comp = r.completed;
  const fixes = r.curation?.fixes ?? [];
  if (!comp && !fixes.length) return "";
  const e = r.ends ?? {};
  const end = (k) => {
    const cut = comp[`cut_${k}`] ?? 0;
    const added = (k === "5" ? comp.added_5prime : comp.added_3prime) - cut;
    const gene = k === "5" ? (r.v?.call ?? "V") : (r.j?.call ?? "J");
    const parts = [];
    if (e[`no_fill_${k}`]) parts.push(`<span>not filled from germline</span><button type="button" class="mini" data-ends='{"no_fill_${k}":false}' title="Add the bases the read lacks from ${esc(gene)}">Fill from germline</button>`);
    else if (added > 0) parts.push(`<span><span class="filled mono">${added}</span> ${ab("nt")} of ${esc(gene)} filled from germline</span><button type="button" class="mini" data-ends='{"no_fill_${k}":true}' title="Leave the completed sequence ${k === "5" ? "starting" : "ending"} where the read does">Don't fill</button>`);
    else parts.push(`<span class="muted">read complete</span>`);
    const other = k === "5" ? "3" : "5";
    if (comp[`low_quality_${k}`] > 0) parts.push(`<span><s class="cut mono">${cut}</s> ${ab("nt")} of low quality left out</span><button type="button" class="mini" data-ends='{"keep_low_quality":true,"cut_${other}":${comp[`cut_${other}`] ?? 0}}' title="Keep these read bases in the completed sequence (below Q20: more than 1 in 100 may be wrong)">Keep</button>`);
    else if (cut > 0) parts.push(`<span><s class="cut mono">${cut}</s> ${ab("nt")} trimmed by you</span><button type="button" class="mini" data-ends='{"cut_${k}":0}'>Undo trim</button>`);
    return `<div class="end"><span class="k">${k}′</span>${parts.join("")}</div>`;
  };
  const quality = r.has_quality && e.keep_low_quality
    ? `<div class="end"><span class="k">quality</span><span>low-quality ends kept</span><button type="button" class="mini" data-ends='{"keep_low_quality":false,"cut_5":0,"cut_3":0}' title="Leave out the read's low-quality ends (below Q20) again; germline fills in">Leave them out</button></div>`
    : "";
  return `<div class="seq-editor">
    ${comp ? `${end("5")}${end("3")}${quality}` : ""}
    <div class="end"><span class="k">bases</span>${fixes.length
      ? `<span>fixed: <span class="mono">${fixes.map((f) => (!f.from ? `${f.pos + 1}ins${f.to}` : !f.to ? `${f.pos + 1}del${f.from}` : `${f.pos + 1}${f.from}>${f.to}`)).join(", ")}</span></span><button type="button" class="mini" data-undo-fix title="Undo the last fixed base">Undo last</button>`
      : `<span class="muted">Click a base of your sequence to fix it or trim the read there; click a germline-filled base to stop filling that end.</span>`}</div>
  </div>`;
}

function numberedCard({ r, numbered: a }) {
  return `<section class="card"><div class="section-head"><h2>Numbered sequence ${chainTag(r)}</h2>
      <label class="bar-field" title="How to colour the amino acids">Colour by <select class="colour-by">${Object.entries(COLOUR_BY).map(([k, v]) => `<option value="${k}"${k === colourBy ? " selected" : ""}>${v.label}</option>`).join("")}</select></label></div>
    <div class="cb-note muted small"></div>
    ${a.vernier ? `<div class="aln-legend"><span><u class="vernier-key">X</u> ${ab("Vernier", "Vernier residue")} (Foote &amp; Winter)</span></div>` : ""}
    <div class="aln" data-aa="${esc(a.aa ?? "")}">${blocksHTML(a.blocks)}</div></section>`;
}

function mutationsCard({ r, aa_changes, vernier_changed, mutations }) {
  const s = r.shm;
  if (r.input_type === "aa") {
    if (!s) return "";
    return `<section class="card"><h3>Mutations from germline ${chainTag(r)} <span class="muted">(protein: amino acids only)</span></h3>
      <div class="props">${stat("aa changes in CDRs / FRs (V)", `${s.r_cdr} / ${s.r_fr}`, "Amino acids that differ from the germline V gene, in its CDRs and framework regions")}${stat("Indels (V)", `${s.insertions} ${ab("insertion", "ins")} · ${s.deletions} ${ab("deletion", "del")}`, "Residues inserted into or deleted from the V gene, relative to germline")}${stat("aa changes (V+J)", aa_changes.length, "Amino acids that differ from germline in the V and J genes (listed below; CDR changes highlighted)")}</div>
      ${aa_changes.length ? `<p class="mono" style="word-break:break-word">${aa_changes.map((m) => `<span class="${m.cdr ? "sev-medium" : ""}" title="${m.region}: ${esc(gloss(m.region))}">${esc(m.label)}</span>`).join(" ")}</p>` : `<p class="empty">No amino-acid changes relative to the assigned germline.</p>`}
      ${r.vernier.length ? `<p class="muted" style="font-size:13px">Vernier residues: ${r.vernier.length}, changed from germline: ${vernier_changed.length ? `<span class="mono sev-medium">${esc(vernier_changed.join(" "))}</span>` : "none"}</p>` : ""}
      <p class="muted small">Silent changes and nucleotide mutations need the nucleotide sequence.</p></section>`;
  }
  const rs = s ? `<div class="props">
      ${stat("R / S in CDRs", `${s.r_cdr} / ${s.s_cdr}`, "Replacement (changes the amino acid) / silent (does not) nucleotide mutations in the V gene's CDRs. Many R mutations in CDRs can point to antigen selection.")}${stat("R / S in FRs", `${s.r_fr} / ${s.s_fr}`, "Replacement / silent nucleotide mutations in the V gene's framework regions")}
      ${stat("Indels (V)", `${s.insertions} ${ab("insertion", "ins")} · ${s.deletions} ${ab("deletion", "del")}`, "Nucleotides inserted into or deleted from the V gene, relative to germline")}${stat("aa changes (V+J)", aa_changes.length, "Amino acids that differ from germline in the V and J genes (listed below; CDR changes highlighted)")}
    </div>` : "";
  const aaList = aa_changes.length
    ? `<p class="mono" style="word-break:break-word">${aa_changes.map((m) => `<span class="${m.cdr ? "sev-medium" : ""}" title="${m.region}: ${esc(gloss(m.region))}">${esc(m.label)}</span>`).join(" ")}</p>` : "";
  const vernier = r.vernier.length
    ? `<p class="muted" style="font-size:13px">Vernier residues: ${r.vernier.length}, changed from germline: ${vernier_changed.length ? `<span class="mono sev-medium">${esc(vernier_changed.join(" "))}</span>` : "none"}</p>` : "";
  const table = mutations.length
    ? `<details class="more-table"><summary>All ${plural(mutations.length, "nucleotide mutation")}</summary><div class="table-wrap" style="max-height:320px;overflow-y:auto"><table><thead><tr><th${titleAttr("Gene")}>Gene</th><th${titleAttr("Germline pos")}>Germline pos</th><th${titleAttr("Change")}>Change</th><th${titleAttr("Type")}>Type</th><th${titleAttr("Region")}>Region</th><th${titleAttr(r.scheme)}>${esc(r.scheme.toUpperCase())}</th><th${titleAttr("aa")}>aa</th>${r.has_quality ? `<th${titleAttr("Q")}>Q</th>` : ""}</tr></thead><tbody>
      ${mutations.map((m) => `<tr${m.quality < 20 ? ` class="lowq-row"` : ""}><td${titleAttr(m.segment)}>${m.segment}</td><td class="mono">${m.g_pos}</td><td class="mono">${esc(m.change)}</td><td${titleAttr(m.kind)}>${m.kind}</td><td${titleAttr(m.region)}>${m.region}</td><td class="mono">${esc(m.position)}</td><td class="mono">${esc(m.aa)}</td>${r.has_quality ? `<td class="mono">${m.quality ?? "–"}</td>` : ""}</tr>`).join("")}
      </tbody></table></div></details>`
    : `<p class="empty">No mutations relative to the assigned germline.</p>`;
  return `<section class="card"><h3>Somatic mutations ${chainTag(r)}</h3>${rs}${aaList}${vernier}${table}</section>`;
}

function developabilityCard({ r, hydro, liabilities }) {
  const p = r.properties;
  if (!p) return "";
  return `<section class="card">
    <h3>Developability ${chainTag(r)} <span class="muted">(variable domain, sequence-based)</span></h3>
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
    <div class="section-head"><h2>Sequences ${chainTag(r)}</h2></div>
    <p class="muted hint">Click a row to see the full nucleotide and protein sequence.</p>
    <div class="seqrows">${sequences.map(row).join("")}</div></section>`;
}

// ---------- downloads ----------
/** Download `kind` for `chains` (a receptor's), or everything. */
async function download(kind, chains = []) {
  await call("set_export_imgt_regions", $("#export-imgt").checked);
  const { name, text } = await call("download", kind, JSON.stringify(chains));
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type: kind === "json" ? "application/json" : "text/plain" }));
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
// FR/CDR columns by IMGT instead of the chosen scheme: remembered
const EXPORT_IMGT = "receptorview-export-imgt";
$("#export-imgt").checked = localStorage.getItem(EXPORT_IMGT) === "1";
$("#export-imgt").addEventListener("change", (e) => localStorage.setItem(EXPORT_IMGT, e.target.checked ? "1" : "0"));
$("#dl-airr").addEventListener("click", () => download("airr"));
$("#dl-completed").addEventListener("click", () => download("completed"));
$("#dl-json").addEventListener("click", () => download("json"));
$("#dl-curated").addEventListener("click", () => download("curated"));
$("#dl-log").addEventListener("click", () => download("log"));
// the Export menu closes after a choice or a click elsewhere
document.querySelectorAll("details.menu:not(.keep-open)").forEach((m) => m.addEventListener("click", (e) => e.target.closest("button") && m.removeAttribute("open")));
// one popup at a time, and Esc closes it
document.querySelectorAll("details.menu").forEach((m) => m.addEventListener("toggle", () => m.open && document.querySelectorAll("details.menu[open]").forEach((o) => o !== m && o.removeAttribute("open"))));
addEventListener("keydown", (e) => e.key === "Escape" && document.querySelectorAll("details.menu[open]").forEach((m) => { m.removeAttribute("open"); m.querySelector("summary").focus(); }));
addEventListener("click", (e) => document.querySelectorAll("details.menu[open]").forEach((m) => !m.contains(e.target) && m.removeAttribute("open")));

// ---------- project: kept in this browser, saved and opened as a file ----------
/** IndexedDB with one store: `idb("get", key)`, `idb("put", key, value)`, `idb("delete", key)`. */
function idb(op, key, value) {
  return new Promise((resolve, reject) => {
    const req = indexedDB.open("receptorview", 1);
    req.onupgradeneeded = () => req.result.createObjectStore("projects");
    req.onerror = () => reject(req.error);
    req.onsuccess = () => {
      const tx = req.result.transaction("projects", op === "get" ? "readonly" : "readwrite");
      const store = tx.objectStore("projects");
      const r = op === "put" ? store.put(value, key) : store[op](key);
      r.onsuccess = () => resolve(r.result);
      r.onerror = () => reject(r.error);
    };
  });
}
const two = (n) => String(n).padStart(2, "0");
/** 15.12.2026 10:42 */
const stamp = (d = new Date()) => `${two(d.getDate())}.${two(d.getMonth() + 1)}.${d.getFullYear()} ${two(d.getHours())}:${two(d.getMinutes())}`;

let saveTimer = 0;
/** Keep the current work in this browser, a moment after the last change, and add it to the undo history. */
function autosave() {
  clearTimeout(saveTimer);
  saveTimer = setTimeout(save, 600);
}
/** Run a waiting autosave now (before undo or redo, so the last change is in the history). */
async function flushSave() {
  if (!saveTimer) return;
  clearTimeout(saveTimer);
  await save();
}
async function save() {
  saveTimer = 0;
  const when = stamp();
  let text = null;
  try {
    // once, as text: the undo history keeps it without a time, the browser with one
    text = rows.length ? await callText("project", "") : null;
  } catch {}
  if (restoring) undoStack.now = text; // the restored state, as the worker writes it back
  else record(text);
  try {
    if (!rows.length) await idb("delete", "current");
    else await idb("put", "current", { text: text.replace('"saved":""', `"saved":${JSON.stringify(when)}`), saved: when });
    $("#saved").textContent = rows.length ? `Saved in this browser ${when.slice(-5)}` : "";
    $("#saved").title = "Your sequences and choices are kept in this browser and come back when you open the page again. Use Save in the toolbar to keep a copy as a file.";
  } catch (e) {
    $("#saved").textContent = "Not saved in this browser";
    $("#saved").title = `This browser doesn't allow saving here (${e.message}). Use Save in the toolbar.`;
  }
}

// ---------- undo / redo: whole-project snapshots, kept in memory for this tab ----------
const HISTORY_MAX = 40;
const HISTORY_CHARS = 300e6;
const undoStack = { past: [], now: undefined, future: [] }; // project JSON, or null for an empty session
let restoring = false;
/** Add the state after a change; the first state seen is the starting point. */
function record(text) {
  if (text === undoStack.now) return;
  if (undoStack.now !== undefined) {
    undoStack.past.push(undoStack.now);
    undoStack.future = [];
    // at most HISTORY_MAX steps and about HISTORY_CHARS of snapshots: with 50 000 sequences a
    // snapshot is tens of MB, so a large session keeps fewer steps (always at least one)
    const size = (t) => t?.length ?? 0;
    let total = undoStack.past.reduce((n, t) => n + size(t), size(text));
    while (undoStack.past.length > 1 && (undoStack.past.length > HISTORY_MAX || total > HISTORY_CHARS)) total -= size(undoStack.past.shift());
  }
  undoStack.now = text;
  showHistory();
}
function showHistory() {
  $("#undo").disabled = restoring || !undoStack.past.length;
  $("#redo").disabled = restoring || !undoStack.future.length;
  $("#clear").disabled = restoring || !rows.length;
}
/** Step back (-1) or forward (+1) in the undoStack. */
async function travel(dir) {
  if (restoring) return;
  await flushSave();
  const [from, to] = dir < 0 ? [undoStack.past, undoStack.future] : [undoStack.future, undoStack.past];
  if (!from.length) return;
  const text = from.pop();
  to.push(undoStack.now);
  undoStack.now = text;
  restoring = true;
  showHistory();
  const keep = selected;
  try {
    if (text === null) clearSession();
    else await openProject(text, dir < 0 ? "Undone" : "Redone", keep, dir < 0 ? "undo" : "redo");
    setStatus(dir < 0 ? `Undone · Redo with ${MOD}+Shift+Z` : "Redone");
  } catch (e) {
    setStatus(`Couldn't ${dir < 0 ? "undo" : "redo"}: ${e.message}`);
  } finally {
    await flushSave();
    restoring = false;
    showHistory();
  }
}
const MOD = /Mac|iPhone|iPad/.test(navigator.platform) ? "⌘" : "Ctrl";
$("#undo").title = `Undo the last change (${MOD}+Z)`;
$("#redo").title = `Redo (${MOD}+Shift+Z)`;
$("#undo").addEventListener("click", () => travel(-1));
$("#redo").addEventListener("click", () => travel(1));
addEventListener("keydown", (e) => {
  if (!(e.ctrlKey || e.metaKey) || e.altKey) return;
  const k = e.key.toLowerCase();
  const dir = k === "z" ? (e.shiftKey ? 1 : -1) : k === "y" && !e.shiftKey ? 1 : 0;
  // text fields keep their own undo
  if (!dir || e.target.closest("input, textarea, select, [contenteditable]")) return;
  e.preventDefault();
  travel(dir);
});

/** Empty the session: no sequences, no choices (undo brings them back). */
function clearSession() {
  ++runToken;
  call("clear_input");
  rows = [];
  receptors = [];
  input = null;
  seqEl.value = "";
  partners.clear();
  selected = 0;
  showInput = true;
  render();
  autosave();
}

/** Load a project's input, choices and settings, then annotate it. */
async function openProject(text, how, keep = 0, why = "") {
  let res = await call("open_project", text);
  if (res.need) {
    await fetchVersion(res);
    res = await call("open_project", text);
  }
  $("#scheme").value = res.scheme;
  showReference(res.reference);
  localStorage.setItem(LOCI_KEY, JSON.stringify(res.reference.off ?? []));
  if (res.reference.info.builtin) localStorage.setItem(REF_KEY, refKey(res.reference.info));
  const fasta = await call("input_fasta");
  input = { text: fasta, info: `${how}: ${res.info}` };
  seqEl.value = fasta;
  partners.clear();
  selected = keep;
  await run(why);
}

const clearClick = () => {
  if (!rows.length) return;
  clearSession();
  setStatus(`Session cleared · Undo with ${MOD}+Z`);
  seqEl.focus();
};
$("#clear").addEventListener("click", clearClick);
$("#tb-open").addEventListener("change", (e) => {
  const files = [...e.target.files];
  e.target.value = "";
  if (files.length) loadFiles(files);
});
$("#proj-save").addEventListener("click", async () => {
  if (!rows.length) return setStatus("Nothing to save yet: paste or open sequences first.");
  const d = new Date();
  const text = JSON.stringify(await call("project", stamp(d)), null, 1);
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type: "application/json" }));
  a.download = `receptorview-${d.getFullYear()}-${two(d.getMonth() + 1)}-${two(d.getDate())}.receptorview.json`;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
});


// ---------- what this is built on: software, models, data and the risks ----------

const mbytes = (b) => (b ? `${(b / 1e6).toFixed(0)} MB` : "not built on this server");

/** Fills the dialog from web/credits.json (written by scripts/export_credits.py, so the
 *  versions are the ones actually shipped). */
async function fillCredits() {
  const el = $("#credits-body");
  if (el.dataset.filled) return true;
  let c;
  try {
    c = await (await fetch("credits.json")).json();
  } catch {
    el.innerHTML = `<p class="empty">The list of software and licences (credits.json) is not on this server.</p>`;
    return false;
  }
  const rows = (list) => list.map((x) => `<tr><td>${esc(x.name)}</td><td class="mono">${esc(x.version)}</td><td>${esc(x.licence ?? "?")}</td></tr>`).join("");
  el.innerHTML = `
    <p><b>receptorview ${esc(c.app.version)}</b> · ${esc(c.app.licence)} · <span class="alpha">alpha</span></p>
    <p>${esc(c.notes.privacy)}</p>
    <div class="warn-box"><b>Commercial use</b><p>${esc(c.notes.commercial)}</p>
      <p>${esc(c.notes.warranty)}</p></div>
    <h3>Models, and how they are served</h3>
    <p class="muted small">${esc(c.notes.models)}</p>
    <ul class="credits-models">${c.models.map((m) => `<li><b>${esc(m.name)}</b> — ${esc(m.what)}<br>
      <span class="muted">Code: ${esc(m.code)} · Weights: ${esc(m.weights)}</span><br>
      Served: ${esc(m.served)} · ${mbytes(m.bytes)} per model</li>`).join("")}</ul>
    <h3>Germline data</h3>
    <ul class="credits-models">${c.data.map((d) => `<li><b>${esc(d.name)}</b> — ${esc(d.what)}<br>
      <span class="muted">${esc(d.licence)} · commercial use: ${esc(d.commercial)}</span> · <a href="${esc(d.url)}" target="_blank" rel="noopener">${esc(d.url)}</a></li>`).join("")}</ul>
    <h3>Software</h3>
    <div class="table-wrap"><table><thead><tr><th>Rust</th><th>Version</th><th>Licence</th></tr></thead>
      <tbody>${rows(c.rust)}</tbody></table></div>
    <p class="muted small">With their own dependencies, ${c.rust_total} crates in all, MIT or Apache-2.0.</p>
    <div class="table-wrap"><table><thead><tr><th>In the browser</th><th>Version</th><th>Licence</th></tr></thead>
      <tbody>${rows(c.js)}</tbody></table></div>`;
  el.dataset.filled = "1";
  return true;
}

async function openCredits() {
  await fillCredits();
  $("#credits-dialog").showModal();
}

$("#credits-ok").addEventListener("click", () => {
  localStorage.setItem(NOTICE_KEY, NOTICE_VERSION);
  $("#credits-dialog").close();
});
$("#show-credits")?.addEventListener("click", openCredits);
if (localStorage.getItem(NOTICE_KEY) !== NOTICE_VERSION) openCredits();
