// receptorview UI: input handling, rendering, exports.
import { EXAMPLES } from "./examples.js";

const $ = (s, el = document) => el.querySelector(s);
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
const pct = (x, d = 1) => (x == null ? "–" : `${(100 * x).toFixed(d)}%`);
const REGION_LABEL = { fwr1: "FR1", cdr1: "CDR1", fwr2: "FR2", cdr2: "CDR2", fwr3: "FR3", cdr3: "CDR3", fwr4: "FR4" };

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
let results = [];
let selected = 0;

// ---------- input ----------
const seqEl = $("#seq");
const statusEl = $("#status");

async function run() {
  const text = seqEl.value.trim();
  if (!text) return;
  statusEl.textContent = "Annotating…";
  try {
    const { result, ms } = await call({ type: "annotate", text, scheme: $("#scheme").value });
    results = result;
    selected = Math.min(selected, results.length - 1);
    if (selected < 0) selected = 0;
    statusEl.textContent = `${results.length} sequence${results.length === 1 ? "" : "s"} · ${ms.toFixed(0)} ms`;
    renderBatch();
    renderDetail();
  } catch (e) {
    statusEl.textContent = `Error: ${e.message}`;
  }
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
    selected = 0;
    run();
  }));

async function loadFile(file) {
  seqEl.value = await file.text();
  selected = 0;
  run();
}
$("#file").addEventListener("change", (e) => e.target.files[0] && loadFile(e.target.files[0]));
const drop = $("#drop");
["dragenter", "dragover"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add("dragging"); }));
["dragleave", "drop"].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); if (t === "drop" || e.target === drop) drop.classList.remove("dragging"); }));
drop.addEventListener("drop", (e) => {
  drop.classList.remove("dragging");
  const f = e.dataTransfer.files[0];
  if (f) loadFile(f);
});

call({ type: "refs" }).then(({ result }) => {
  $("#refs").innerHTML = Object.entries(result)
    .map(([locus, c]) => `<span title="${Object.entries(c).map(([k, v]) => `${v} ${k}`).join(", ")} alleles">${locus}</span>`)
    .join("");
});

// ---------- batch table ----------
function renderBatch() {
  const show = results.length > 1;
  $("#batch").classList.toggle("hidden", results.length === 0);
  $("#batch-count").textContent = `(${results.length})`;
  const t = $("#batch-table");
  t.innerHTML = `<thead><tr><th>#</th><th>ID</th><th>Locus</th><th>V</th><th>D</th><th>J</th><th>CDR3 (aa)</th><th>Productive</th><th>V SHM</th><th>Completed</th></tr></thead>
  <tbody>${results.map((r, i) => `<tr data-i="${i}" class="${i === selected && show ? "selected" : ""}">
    <td>${i + 1}</td><td>${esc(r.id)}</td><td>${esc(r.locus ?? r.chain ?? "–")}</td>
    <td class="mono">${esc(r.v?.call ?? "–")}</td><td class="mono">${esc(r.d?.call ?? "")}</td><td class="mono">${esc(r.j?.call ?? "–")}</td>
    <td class="mono">${esc(r.cdr3_aa ?? (r.error ? r.error : "–"))}</td>
    <td>${prodBadge(r)}</td><td class="mono">${r.shm ? pct(r.shm.v_frequency) : "–"}</td>
    <td>${completionLabel(r)}</td></tr>`).join("")}</tbody>`;
  t.querySelectorAll("tbody tr").forEach((tr) => tr.addEventListener("click", () => {
    selected = +tr.dataset.i;
    renderBatch();
    renderDetail();
    $("#detail").scrollIntoView({ behavior: "smooth", block: "start" });
  }));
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
function renderDetail() {
  const r = results[selected];
  const el = $("#detail");
  if (!r) { el.innerHTML = ""; return; }
  el.innerHTML = [summaryCard(r), alignmentCard(r), `<div class="two">${mutationsCard(r)}${developabilityCard(r)}</div>`, sequencesCard(r)].join("");
  bindCopy(el, r);
}

function geneBox(label, h) {
  if (!h) return `<div class="gene"><div class="k">${label}</div><div class="v muted">–</div></div>`;
  const ties = h.ties.filter((t) => t !== h.call);
  const func = h.functional === false ? ` <span class="badge bad" title="Non-functional in the reference set">ORF/P</span>` : "";
  return `<div class="gene"><div class="k"><span>${label}</span><span>${pct(h.identity)} id · ${h.q_end - h.q_start} nt</span></div>
    <div class="v">${esc(h.call)}${func}</div>
    ${ties.length ? `<div class="ties" title="Equally good alleles">= ${esc(ties.join(", "))}</div>` : ""}</div>`;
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
      ${r.locus ? `<span class="badge neutral">${esc(r.locus)}</span>` : r.chain ? `<span class="badge neutral">${esc(r.chain)}</span>` : ""}
      ${prodBadge(r)}
      ${r.rev_comp ? `<span class="badge neutral" title="The input was the reverse strand">reverse complemented</span>` : ""}
      ${r.stop_codon ? `<span class="badge bad">stop codon</span>` : ""}
      ${r.vj_in_frame === false ? `<span class="badge bad">V–J out of frame</span>` : ""}
      ${r.conserved_cys === false ? `<span class="badge bad">Cys104 missing</span>` : ""}
      ${r.conserved_trp_phe === false ? `<span class="badge bad">Trp/Phe118 missing</span>` : ""}
      <span class="muted">${r.input_type === "aa" ? "protein" : `${r.sequence.length} nt`} · ${esc(r.scheme.toUpperCase())} numbering</span>
    </div>
    ${r.error ? `<ul class="notes error"><li>${esc(r.error)}</li></ul>` : ""}
    ${r.input_type === "nt" && r.v ? `<div class="genes">${geneBox("V gene", r.v)}${["IGH", "TRB", "TRD"].includes(r.locus) ? geneBox("D gene", r.d) : ""}${geneBox("J gene", r.j)}</div>` : ""}
    <div class="cdr3-box">
      <div class="stat"><span class="k">Junction (aa): CDR3 between the conserved C and W/F</span><span class="big">${junction}</span></div>
      ${r.cdr3_aa ? `<div class="stat"><span class="k">CDR3 length</span><span class="v">${r.cdr3_aa.length} aa</span></div>` : ""}
      ${s ? `<div class="stat"><span class="k">V mutations (nt)</span><span class="v">${s.v_mutations} / ${s.v_aligned} · ${pct(s.v_frequency)}</span></div>
      <div class="stat"><span class="k">V mutations (aa)</span><span class="v">${s.v_aa_mutations} / ${s.v_aa_aligned} · ${pct(s.v_aa_frequency)}</span></div>` : ""}
    </div>
    ${regionStrip(r)}
    ${notes.length ? `<ul class="notes">${notes.map((n) => `<li>${esc(n)}</li>`).join("")}</ul>` : ""}
  </section>`;
}

function regionStrip(r) {
  if (!r.regions?.length) return "";
  const total = r.regions.reduce((a, x) => a + x.aa.length, 0);
  return `<div class="strip">${r.regions.map((x) =>
    `<div class="r-${x.name}" style="flex:${Math.max(x.aa.length, 3) / total}" title="${REGION_LABEL[x.name]}: ${esc(x.aa)}">${REGION_LABEL[x.name]}<small>${x.aa.length} aa</small></div>`).join("")}</div>`;
}

// ---------- alignment ----------
function alignmentCard(r) {
  if (r.input_type === "aa") return proteinCard(r);
  if (!r.alignment?.length) return "";
  const cols = r.alignment;
  const frame = r.frame;
  const numByAa = new Map((r.numbering ?? []).map((n) => [n.aa_index, n]));
  const mutByQ = new Map((r.mutations ?? []).filter((m) => m.q_pos >= 0).map((m) => [m.q_pos, m]));
  const regionAtNt = (i) => r.regions?.find((x) => i >= x.nt_start && i < x.nt_end)?.name;

  // per-column metadata
  let lastQ = -1;
  const meta = cols.map((c) => {
    const qi = c.i >= 0 ? c.i : lastQ;
    if (c.i >= 0) lastQ = c.i;
    const k = c.i >= frame ? Math.floor((c.i - frame) / 3) : -1;
    const phase = c.i >= frame ? (c.i - frame) % 3 : -1;
    return { c, k, phase, region: qi >= 0 ? regionAtNt(qi) : undefined };
  });

  const PER = document.querySelector("main").clientWidth > 1100 ? 120 : 60;
  const blocks = [];
  for (let b = 0; b < meta.length; b += PER) blocks.push(meta.slice(b, b + PER));

  const geneName = { V: r.v?.call, D: r.d?.call, J: r.j?.call, N: "N", 5: "5′", 3: "3′" };
  let prevSeg = null;
  let prevRegion = null;
  const html = blocks.map((blk) => {
    const pos = [], reg = [], qaa = [], qnt = [], gnt = [], gaa = [], gene = [];
    let posFree = 0;
    blk.forEach((m, j) => {
      const { c, k, phase } = m;
      // numbering row: label at codon start, if room
      const num = k >= 0 && phase === 0 ? numByAa.get(k) : null;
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
      const qAa = phase === 1 && k < r.aa.length ? r.aa[k] : "";
      const gAa = phase === 1 ? r.germline_aa?.[k] : null;
      const aaMut = qAa && gAa && qAa !== gAa;
      qaa.push(`<span class="${qAa === "*" ? "stop" : aaMut ? "aa-mut" : ""}" ${qAa ? `title="${esc(numByAa.get(k)?.position ?? "")} ${qAa}"` : ""}>${qAa}</span>`);
      gaa.push(`<span class="dim">${phase === 1 && gAa ? (aaMut ? gAa : "·") : ""}</span>`);
      // nucleotides
      const mut = c.i >= 0 ? mutByQ.get(c.i) : null;
      const flank = c.s === "5" || c.s === "3";
      const qCls = mut ? `m-${mut.kind === "?" ? "R" : mut.kind}` : flank ? "dim" : "";
      const title = c.i >= 0 ? `query ${c.i + 1}${mut ? ` · ${mut.from}>${mut.to} (${mut.kind})${mut.aa_change ? " " + mut.aa_change : ""}` : ""}` : "deletion";
      qnt.push(`<span class="${qCls}" title="${esc(title)}">${c.q}</span>`);
      const g = c.g === " " ? "" : c.g === c.q ? "." : c.g;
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
      } else gHtml += `<span class="s-${s}">${s === "N" ? "·" : s === "5" || s === "3" ? "" : "─"}</span>`;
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
      <span>“.” = identical to germline</span>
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
    const aa = idx.map((k) => `<span class="${byAa.get(k) ? `r-${byAa.get(k).region}` : "dim"}" title="${esc(byAa.get(k)?.position ?? "")}">${r.aa[k]}</span>`).join("");
    chunks.push(`<div class="aln-block"><div class="lab">${esc(r.scheme.toUpperCase())}</div><div class="row pos">${pos}</div><div class="lab">Sequence</div><div class="row">${aa}</div></div>`);
  }
  return `<section class="card"><div class="section-head"><h2>Numbered sequence</h2></div><div class="aln">${chunks.join("")}</div></section>`;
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
  const table = muts.length
    ? `<div class="table-wrap" style="max-height:320px;overflow-y:auto"><table><thead><tr><th>Gene</th><th>Germline pos</th><th>Change</th><th>Type</th><th>Region</th><th>${esc(r.scheme.toUpperCase())}</th><th>aa</th></tr></thead><tbody>
      ${muts.map((m) => `<tr><td>${m.segment}</td><td class="mono">${m.g_pos || ""}</td><td class="mono">${m.from}&gt;${m.to}</td>
        <td>${{ R: "replacement", S: "silent", I: "insertion", D: "deletion", "?": "?" }[m.kind]}</td>
        <td>${REGION_LABEL[m.region] ?? ""}</td><td class="mono">${esc(m.position)}</td><td class="mono">${esc(m.aa_change)}</td></tr>`).join("")}
      </tbody></table></div>`
    : `<p class="empty">No mutations relative to the assigned germline.</p>`;
  return `<section class="card"><h3>Somatic mutations</h3>${rs}${aaList}${table}</section>`;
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
  if (c) {
    items.push(["completed", "Completed V(D)J (FR1 codon 1 → end of J)", c.nt, c.aa, c.notes.length ? c.notes.join("; ") : "Nothing missing: the query covers the full V(D)J."]);
  }
  if (r.germline_nt) items.push(["germline", "Germline-reverted (N/P nucleotides kept from query)", r.germline_nt, r.germline_translation, ""]);
  for (const g of r.regions ?? []) items.push([g.name, REGION_LABEL[g.name], g.nt, g.aa, ""]);
  if (r.junction) items.push(["junction", "Junction", r.junction, r.junction_aa, ""]);
  if (r.input_type === "nt") items.push(["input", r.rev_comp ? "Query (reverse complemented)" : "Query", r.sequence, r.aa, `translated from frame ${r.frame + 1}`]);
  else items.push(["input", "Query", "", r.sequence, ""]);
  return `<section class="card">
    <div class="section-head"><h2>Sequences</h2>
      <div class="actions">${c ? `<button type="button" data-dl="completed">Download completed FASTA</button>` : ""}
      <button type="button" data-dl="airr">AIRR TSV</button></div></div>
    <dl class="seqs">${items.map(([k, label, nt, aa, note]) => `
      <dt>${esc(label)} ${nt ? `<button class="mini" data-copy="${k}:nt">copy nt</button>` : ""} ${aa ? `<button class="mini" data-copy="${k}:aa">copy aa</button>` : ""}</dt>
      ${nt && r.input_type === "nt" ? `<dd>${esc(nt)}${note ? `<small>${esc(note)}</small>` : ""}</dd>` : ""}
      ${aa ? `<dd>${esc(aa)}${r.input_type !== "nt" && note ? `<small>${esc(note)}</small>` : ""}</dd>` : ""}`).join("")}
    </dl></section>`;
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
  el.querySelectorAll("[data-copy]").forEach((b) => b.addEventListener("click", async () => {
    await navigator.clipboard.writeText(lookup(b.dataset.copy));
    const t = b.textContent;
    b.textContent = "copied";
    setTimeout(() => (b.textContent = t), 900);
  }));
  el.querySelectorAll("[data-dl]").forEach((b) => b.addEventListener("click", () => {
    if (b.dataset.dl === "completed") download(`${safe(r.id)}_completed.fasta`, completedFasta([r]));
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
  const cols = ["sequence_id", "sequence", "rev_comp", "productive", "locus", "v_call", "d_call", "j_call",
    "sequence_alignment", "germline_alignment", "junction", "junction_aa", "junction_length", "v_cigar", "d_cigar", "j_cigar",
    "stop_codon", "vj_in_frame", "v_score", "v_identity", "d_score", "d_identity", "j_score", "j_identity",
    "v_sequence_start", "v_sequence_end", "v_germline_start", "v_germline_end",
    "d_sequence_start", "d_sequence_end", "d_germline_start", "d_germline_end",
    "j_sequence_start", "j_sequence_end", "j_germline_start", "j_germline_end",
    "fwr1", "fwr1_aa", "cdr1", "cdr1_aa", "fwr2", "fwr2_aa", "cdr2", "cdr2_aa", "fwr3", "fwr3_aa", "cdr3", "cdr3_aa", "fwr4", "fwr4_aa",
    "sequence_aa", "germline_reverted", "germline_reverted_aa", "completed_sequence", "completed_sequence_aa", "completion_note",
    "v_mutations", "v_mutation_frequency", "v_mutations_aa", "r_cdr", "s_cdr", "r_fwr", "s_fwr", "numbering_scheme"];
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
      sequence: r.input_type === "nt" && r.rev_comp ? revcomp(r.sequence) : r.sequence,
      rev_comp: tf(r.rev_comp), productive: tf(r.productive), locus: r.locus ?? r.chain ?? "",
      junction: r.junction, junction_aa: r.junction_aa, junction_length: r.junction?.length,
      stop_codon: tf(r.stop_codon), vj_in_frame: tf(r.vj_in_frame),
      cdr3: r.cdr3, cdr3_aa: r.cdr3_aa, sequence_aa: r.aa,
      germline_reverted: r.germline_nt, germline_reverted_aa: r.germline_translation,
      completed_sequence: r.completed?.nt, completed_sequence_aa: r.completed?.aa, completion_note: r.completed?.notes.join("; "),
      v_mutations: r.shm?.v_mutations, v_mutation_frequency: r.shm?.v_frequency?.toFixed(4), v_mutations_aa: r.aa_mutations?.map((m) => `${m.from}${m.position}${m.to}`).join(","),
      r_cdr: r.shm?.r_cdr, s_cdr: r.shm?.s_cdr, r_fwr: r.shm?.r_fr, s_fwr: r.shm?.s_fr, numbering_scheme: r.scheme,
    };
    hit("v", r.v, o); hit("d", r.d, o); hit("j", r.j, o);
    for (const g of r.regions ?? []) if (g.name !== "cdr3" || !o.cdr3) { o[g.name] = r.input_type === "nt" ? g.nt : ""; o[`${g.name}_aa`] = g.aa; }
    return cols.map((c) => String(o[c] ?? "").replace(/[\t\n]/g, " ")).join("\t");
  });
  return [cols.join("\t"), ...rows].join("\n") + "\n";
}

$("#dl-airr").addEventListener("click", () => download("receptorview_airr.tsv", airrTsv(results)));
$("#dl-completed").addEventListener("click", () => download("receptorview_completed.fasta", completedFasta(results)));
$("#dl-json").addEventListener("click", () => download("receptorview.json", JSON.stringify(results, null, 1), "application/json"));
