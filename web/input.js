// Turn pasted text and dropped files into records: {id, sequence, meta: {cell_id, clone_id, ...}}.

const ID_COLS = ["sequence_id", "seq_id", "id", "name", "contig_id", "sample", "clone"];
const SEQ_COLS = ["sequence", "seq", "nt", "nucleotide", "sequence_nt", "contig", "full_sequence", "sequence_aa", "aa", "protein", "sequence_alignment"];
const CELL_COLS = ["cell_id", "barcode", "cell"];
const CLONE_COLS = ["clone_id", "clonotype_id", "raw_clonotype_id", "clonotype"];

const looksLikeSequence = (v) => typeof v === "string" && /^[A-Za-z*.\-\s]{20,}$/.test(v.trim());

/** FASTA or bare sequence(s) → records. */
export function parseFasta(text) {
  const out = [];
  let cur = null;
  for (const raw of text.split(/\r?\n/)) {
    const line = raw.trim();
    if (line.startsWith(">")) {
      cur = { id: line.slice(1).trim(), sequence: "" };
      out.push(cur);
    } else if (line) {
      if (!cur) { cur = { id: "", sequence: "" }; out.push(cur); }
      cur.sequence += line;
    }
  }
  return out.filter((r) => r.sequence).map((r, i, a) => ({ ...r, id: r.id || (a.length > 1 ? `query_${i + 1}` : "query"), meta: {} }));
}

/** Minimal RFC 4180 CSV/TSV parser. */
export function parseDelimited(text, delim) {
  const rows = [];
  let row = [], field = "", q = false;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (q) {
      if (c === '"') {
        if (text[i + 1] === '"') { field += '"'; i++; } else q = false;
      } else field += c;
    } else if (c === '"' && field === "") q = true;
    else if (c === delim) { row.push(field); field = ""; }
    else if (c === "\n" || c === "\r") {
      if (c === "\r" && text[i + 1] === "\n") i++;
      row.push(field); field = "";
      if (row.some((x) => x !== "")) rows.push(row);
      row = [];
    } else field += c;
  }
  row.push(field);
  if (row.some((x) => x !== "")) rows.push(row);
  return rows;
}

/** Is this pasted text a table (header row with a delimiter) rather than FASTA? */
export function sniffTable(text) {
  const first = text.trimStart().split(/\r?\n/, 1)[0] ?? "";
  if (first.startsWith(">")) return null;
  for (const d of ["\t", ",", ";"]) {
    const cols = first.split(d).map((c) => c.trim().toLowerCase().replace(/^"|"$/g, ""));
    if (cols.length > 1 && cols.some((c) => SEQ_COLS.includes(c) || ID_COLS.includes(c))) return d;
  }
  return null;
}

/** Rows (first row = header) → records. Picks id/sequence/cell/clone columns by name or content. */
export function rowsToRecords(rows, source = "table") {
  if (!rows.length) return { records: [], info: "empty table" };
  const header = rows[0].map((h) => String(h ?? "").trim());
  const lower = header.map((h) => h.toLowerCase());
  const find = (names) => {
    for (const n of names) {
      const i = lower.indexOf(n);
      if (i >= 0) return i;
    }
    return -1;
  };
  let seqCol = find(SEQ_COLS);
  const body = rows.slice(1);
  if (seqCol < 0) {
    // no named column: pick the column whose values most often look like sequences
    let best = -1, bestN = 0;
    header.forEach((_, c) => {
      const n = body.slice(0, 50).filter((r) => looksLikeSequence(String(r[c] ?? ""))).length;
      if (n > bestN) { best = c; bestN = n; }
    });
    seqCol = best;
  }
  if (seqCol < 0) return { records: [], info: `${source}: no sequence column found` };
  // id: a known name, else a header mentioning name/id, else the first other column with unique values
  let idCol = find(ID_COLS);
  if (idCol < 0) idCol = lower.findIndex((h, c) => c !== seqCol && /(^|\W)(name|id)(\W|$)/.test(h));
  if (idCol < 0) {
    idCol = header.findIndex((_, c) => {
      if (c === seqCol) return false;
      const vals = body.map((r) => String(r[c] ?? "").trim());
      return vals.every(Boolean) && new Set(vals).size === vals.length;
    });
  }
  const cellCol = find(CELL_COLS);
  const cloneCol = find(CLONE_COLS);
  const locusCol = find(["locus", "chain"]);
  const records = [];
  body.forEach((r, i) => {
    const sequence = String(r[seqCol] ?? "").replace(/[\s.\-]/g, "");
    if (!sequence) return;
    const meta = {};
    if (cellCol >= 0 && r[cellCol] !== "" && r[cellCol] != null) meta.cell_id = String(r[cellCol]);
    if (cloneCol >= 0 && r[cloneCol] !== "" && r[cloneCol] != null) meta.clone_id = String(r[cloneCol]);
    if (locusCol >= 0 && r[locusCol]) meta.input_locus = String(r[locusCol]);
    records.push({ id: idCol >= 0 && r[idCol] ? String(r[idCol]) : `row_${i + 2}`, sequence, meta });
  });
  const cols = [`sequence column “${header[seqCol]}”`];
  if (cellCol >= 0) cols.push(`cells “${header[cellCol]}”`);
  if (cloneCol >= 0) cols.push(`clones “${header[cloneCol]}”`);
  return { records, info: `${source}: ${records.length} rows, ${cols.join(", ")}` };
}

/** Text from the textarea → records. */
export function parseText(text) {
  const d = sniffTable(text);
  if (d) return rowsToRecords(parseDelimited(text, d), d === "\t" ? "TSV" : "CSV");
  const records = parseFasta(text);
  return { records, info: "" };
}

/**
 * A dropped/opened file → records. `call` sends a message to the WASM worker
 * (for spreadsheets and .ab1 traces).
 */
export async function readFile(file, call) {
  const name = file.name;
  const ext = name.toLowerCase().split(".").pop();
  if (["xlsx", "xls", "xlsm", "ods"].includes(ext)) {
    const { result } = await call({ type: "spreadsheet", bytes: new Uint8Array(await file.arrayBuffer()) });
    return rowsToRecords(result, name);
  }
  if (ext === "ab1" || ext === "abi" || ext === "ab!") {
    const { result } = await call({ type: "ab1", bytes: new Uint8Array(await file.arrayBuffer()) });
    const id = name.replace(/\.[^.]+$/, "");
    return { records: [{ id, sequence: result.sequence, meta: { sample: result.name } }], info: `${name}: Sanger trace, ${result.sequence.length} base calls` };
  }
  if (ext === "parquet") {
    const { parquetReadObjects, compressors } = await import("./vendor/hyparquet.js");
    const objs = await parquetReadObjects({ file: await file.arrayBuffer(), compressors });
    if (!objs.length) return { records: [], info: `${name}: empty` };
    const header = Object.keys(objs[0]);
    const rows = [header, ...objs.map((o) => header.map((h) => (o[h] == null ? "" : String(o[h]))))];
    return rowsToRecords(rows, name);
  }
  const text = await file.text();
  if (ext === "csv") return rowsToRecords(parseDelimited(text, ","), name);
  if (ext === "tsv" || ext === "tab") return rowsToRecords(parseDelimited(text, "\t"), name);
  const d = sniffTable(text);
  if (d) return rowsToRecords(parseDelimited(text, d), name);
  const records = parseFasta(text);
  return { records, info: `${name}: ${records.length} sequence${records.length === 1 ? "" : "s"}` };
}

/** Records → FASTA text (for showing loaded files in the text box). */
export const toFasta = (records) => records.map((r) => `>${r.id}\n${r.sequence}`).join("\n") + "\n";
