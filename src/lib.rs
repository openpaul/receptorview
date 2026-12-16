//! receptorview: BCR/TCR V(D)J annotation compiled to WASM. The page runs this in a worker and
//! keeps its state here (`session`); every exported function returns JSON.

pub mod adapters;
pub mod align;
pub mod assemble;
pub mod annotate;
pub mod export;
pub mod formats;
pub mod input;
pub mod lanes;
pub mod pairing;
pub mod project;
pub mod curation;
pub mod props;
pub mod quality;
pub mod refs;
pub mod seq;
pub mod session;
pub mod structure;
pub mod view;

use serde::Serialize;
use structure::Partner;
use wasm_bindgen::prelude::*;

fn json(x: &impl Serialize) -> String {
    serde_json::to_string(x).unwrap_or_else(|e| serde_json::json!({ "error": e.to_string() }).to_string())
}

fn partner(p: i32) -> Partner {
    match p {
        -1 => Partner::Auto,
        p if p < 0 => Partner::None,
        p => Partner::Index(p as usize),
    }
}

fn missing() -> JsError {
    JsError::new("no such sequence (the input changed)")
}

// ---------- input ----------

/// Use pasted text as the input. Returns `{n, info}`.
#[wasm_bindgen]
pub fn load_text(text: &str) -> String {
    let info = session::with(|s| s.set_input(input::parse_text(text)));
    json(&serde_json::json!({ "n": session::read(|s| s.records.len()), "info": info }))
}

/// Start a new input from files (then `add_file` / `add_rows` for each).
#[wasm_bindgen]
pub fn clear_input() -> String {
    session::with(|s| s.set_input(Default::default()));
    "null".into()
}

/// Add an opened file (FASTA, CSV/TSV, Excel/ODS, .ab1). Returns its description.
#[wasm_bindgen]
pub fn add_file(name: &str, bytes: &[u8]) -> Result<String, JsError> {
    let parsed = input::read_file(name, bytes).map_err(|e| JsError::new(&format!("{name}: {e}")))?;
    Ok(json(&session::with(|s| s.add_input(parsed))))
}

/// Add a table read in the page (AIRR Parquet): JSON rows, the first is the header.
#[wasm_bindgen]
pub fn add_rows(name: &str, rows_json: &str) -> Result<String, JsError> {
    let rows: Vec<Vec<String>> = serde_json::from_str(rows_json).map_err(|e| JsError::new(&e.to_string()))?;
    Ok(json(&session::with(|s| s.add_input(input::rows_to_records(&rows, name)))))
}

/// How many input records there are (the page shows progress against it).
#[wasm_bindgen]
pub fn input_len() -> String {
    session::read(|s| json(&s.records.len()))
}

/// How many records are annotated (all of them, or the first ones while a new input is annotated).
#[wasm_bindgen]
pub fn annotated_len() -> String {
    session::read(|s| json(&s.results.len()))
}

/// The current input as FASTA (shown in the text box after opening files).
#[wasm_bindgen]
pub fn input_fasta() -> String {
    json(&session::read(|s| s.input_fasta()))
}

// ---------- annotation ----------

/// Annotate input records `start..end`; returns their table rows.
#[wasm_bindgen]
pub fn annotate_range(start: usize, end: usize, scheme: &str) -> String {
    json(&session::with(|s| s.annotate_range(start, end, scheme)))
}

/// Annotate chains again in the order given (a JSON array of indices), keeping the others'
/// results meanwhile; returns their rows (`null` where a chain isn't annotated yet).
#[wasm_bindgen]
pub fn refresh(chains: &str, scheme: &str) -> Result<String, JsError> {
    let chains: Vec<usize> = serde_json::from_str(chains).map_err(|e| JsError::new(&e.to_string()))?;
    Ok(json(&session::with(|s| s.refresh(&chains, scheme))))
}

/// Re-annotate sequence `i` with another allele for `seg` (empty `call`: back to the best hit).
/// `when`: the time for the change log (TT.MM.JJJJ HH:MM), as in all curation calls.
#[wasm_bindgen]
pub fn choose_allele(i: usize, seg: &str, call: &str, when: &str) -> Result<String, JsError> {
    session::with(|s| {
        s.now = when.into();
        s.choose_allele(i, seg, call)
    })
    .map(|r| json(&r))
    .ok_or_else(missing)
}

// ---------- curation ----------

fn curate<T: serde::Serialize>(when: &str, f: impl FnOnce(&mut session::Session) -> Result<T, String>) -> Result<String, JsError> {
    session::with(|s| {
        s.now = when.into();
        f(s)
    })
    .map(|r| json(&r))
    .map_err(|e| JsError::new(&e))
}

/// `curate` for a status or note: pairing doesn't change, so the receptors are kept (the page
/// asks for the changed ones with `receptors_of`).
fn curate_same_pairs<T: serde::Serialize>(when: &str, f: impl FnOnce(&mut session::Session) -> Result<T, String>) -> Result<String, JsError> {
    session::with_same_pairs(|s| {
        s.now = when.into();
        f(s)
    })
    .map(|r| json(&r))
    .map_err(|e| JsError::new(&e))
}

/// Status (new, flagged, edited, reviewed, excluded) of chains (a JSON array of indices). Returns their rows.
#[wasm_bindgen]
pub fn set_status(chains: &str, status: &str, when: &str) -> Result<String, JsError> {
    let chains: Vec<usize> = serde_json::from_str(chains).map_err(|e| JsError::new(&e.to_string()))?;
    curate_same_pairs(when, |s| s.set_status(&chains, status))
}

#[wasm_bindgen]
pub fn set_note(i: usize, note: &str, when: &str) -> Result<String, JsError> {
    curate_same_pairs(when, |s| s.set_note(i, note))
}

/// Correct `field` (locus, productive: T/F) of chain `i`; empty `value` takes it back.
#[wasm_bindgen]
pub fn correct(i: usize, field: &str, value: &str, when: &str) -> Result<String, JsError> {
    curate(when, |s| s.correct(i, field, value))
}

/// Replace `len` letters at `pos` of chain `i`'s sequence with `to` and annotate again.
#[wasm_bindgen]
pub fn fix_base(i: usize, pos: usize, len: usize, to: &str, when: &str) -> Result<String, JsError> {
    curate(when, |s| s.fix_base(i, pos, len, to))
}

#[wasm_bindgen]
pub fn undo_fix(i: usize, when: &str) -> Result<String, JsError> {
    curate(when, |s| s.undo_fix(i))
}

/// The ends of chain `i`'s completed sequence: `{no_fill_5, no_fill_3, cut_5, cut_3}` as JSON.
#[wasm_bindgen]
pub fn set_ends(i: usize, ends: &str, when: &str) -> Result<String, JsError> {
    let ends: annotate::Ends = serde_json::from_str(ends).map_err(|e| JsError::new(&e.to_string()))?;
    curate(when, |s| s.set_ends(i, ends))
}

/// The change log, newest last.
#[wasm_bindgen]
pub fn change_log() -> String {
    json(&session::read(|s| s.log.clone()))
}

/// What was changed by hand so far, as phrases; `[]` when nothing.
#[wasm_bindgen]
pub fn changes() -> String {
    json(&session::read(|s| s.changes()))
}

/// Chains grouped into receptors (heavy + light, β + α), with how each pair was found.
#[wasm_bindgen]
pub fn receptors() -> String {
    session::read_paired(|_, rec| json(&rec))
}

/// The receptors holding any of `chains` (a JSON array of indices): after a status or note,
/// instead of all receptors again.
#[wasm_bindgen]
pub fn receptors_of(chains: &str) -> Result<String, JsError> {
    let chains: Vec<usize> = serde_json::from_str(chains).map_err(|e| JsError::new(&e.to_string()))?;
    Ok(session::read_paired(|_, rec| json(&rec.iter().filter(|r| r.chains().any(|k| chains.contains(&k))).collect::<Vec<_>>())))
}

/// Pair chain `i` with `j` (-1: keep `i` alone, -2: back to the automatic pairing). Returns the receptors.
#[wasm_bindgen]
pub fn set_partner(i: usize, j: i32, when: &str) -> Result<String, JsError> {
    session::with(|s| {
        s.now = when.into();
        s.set_partner(i, j as i64)
    }).ok_or_else(|| JsError::new("these chains can't be paired"))?;
    Ok(receptors())
}

/// Chains that could pair with `i`: unpaired first.
#[wasm_bindgen]
pub fn partner_candidates(i: usize) -> String {
    session::read_paired(|s, rec| json(&s.candidates_in(rec, i)))
}

/// Everything shown for sequence `i`; `per`: alignment columns per block; `partner`: the 3D
/// partner chain (-1 automatic, -2 none).
#[wasm_bindgen]
pub fn detail(i: usize, per: usize, partner_index: i32) -> Result<String, JsError> {
    session::read_paired(|s, rec| s.detail_in(rec, i, per, partner(partner_index))).ok_or_else(missing)
}

/// FR/CDR columns of the AIRR exports by IMGT (true) or by the chosen numbering scheme.
#[wasm_bindgen]
pub fn set_export_imgt_regions(on: bool) {
    session::with_same_pairs(|s| s.export_imgt_regions = on);
}

/// A download: `kind` airr, curated (AIRR without excluded chains), log (changes), completed
/// or json, for the chains in `chains` (a JSON array, e.g. a receptor's) or all (`[]`). `{name, text}`.
#[wasm_bindgen]
pub fn download(kind: &str, chains: &str) -> Result<String, JsError> {
    let chains: Vec<usize> = serde_json::from_str(chains).map_err(|e| JsError::new(&e.to_string()))?;
    let only = (!chains.is_empty()).then_some(chains.as_slice());
    let (name, text) = session::read(|s| s.export(kind, only)).ok_or_else(missing)?;
    Ok(json(&serde_json::json!({ "name": name, "text": text })))
}

/// PDB of a predicted structure from the model's atom14 coordinates. `{name, text}`.
#[wasm_bindgen]
pub fn pdb(i: usize, partner_index: i32, atoms: &[f32], residue_atoms_json: &str, numbered: bool) -> Result<String, JsError> {
    let ra = serde_json::from_str(residue_atoms_json).map_err(|e| JsError::new(&e.to_string()))?;
    let (name, text) = session::read(|s| s.pdb(i, partner(partner_index), atoms, &ra, numbered)).ok_or_else(missing)?;
    Ok(json(&serde_json::json!({ "name": name, "text": text })))
}

// ---------- project ----------

/// The current work as a project (JSON); `saved`: the time to note in it.
#[wasm_bindgen]
pub fn project(saved: &str) -> String {
    json(&session::read(|s| s.to_project(saved)))
}

/// Open a project file. Returns `{n, info, scheme, reference}` (the germline set's summary);
/// annotate with `annotate_range` afterwards. If its germline version must be fetched first,
/// returns `{need, id, version}` as `use_version` does: load it, then open the file again.
#[wasm_bindgen]
pub fn open_project(text: &str) -> Result<String, JsError> {
    let info = match project::open(text).map_err(|e| JsError::new(&e))? {
        project::Opened::Done(info) => info,
        project::Opened::Need { id, version } => return need(&id, &version),
    };
    let (n, scheme) = session::read(|s| (s.records.len(), s.scheme.clone()));
    let reference: serde_json::Value = serde_json::from_str(&reference_summary()).unwrap_or_default();
    Ok(json(&serde_json::json!({ "n": n, "info": info, "scheme": scheme, "reference": reference })))
}

// ---------- reference ----------

/// The app's version (Cargo.toml), shown in the bar and About.
#[wasm_bindgen]
pub fn version() -> String {
    serde_json::to_string(env!("CARGO_PKG_VERSION")).unwrap_or_default()
}

/// Reference summary: `{info: {id, name, species, sources, builtin, skipped}, counts: {locus: {V: n, …}}, builtins}`.
#[wasm_bindgen]
pub fn reference_summary() -> String {
    summary(refs::refs())
}

fn summary(r: &refs::Refs) -> String {
    use std::collections::BTreeMap;
    let mut m: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    for a in &r.alleles {
        *m.entry(a.locus.clone()).or_default().entry(format!("{:?}", a.segment)).or_default() += 1;
    }
    let builtins: Vec<_> = refs::manifest()
        .species
        .iter()
        .map(|s| serde_json::json!({ "id": s.id, "name": s.name, "versions": s.versions.iter().map(|v| serde_json::json!({ "id": v.id, "date": v.date, "parts": v.parts.iter().filter_map(|k| refs::manifest().parts.get(k)).map(|p| format!("{} {}", p.set, p.version)).collect::<Vec<_>>() })).collect::<Vec<_>>() }))
        .collect();
    serde_json::json!({ "info": r.info, "counts": m, "builtins": builtins, "off": refs::loci_off() }).to_string()
}

/// Replace the germline reference with a custom FASTA / TSV (see `refs::parse_custom`).
#[wasm_bindgen]
pub fn set_reference(text: &str, name: &str) -> Result<String, JsError> {
    let r = refs::parse_custom(text, name).map_err(|e| JsError::new(&e))?;
    refs::set_reference(Some(r));
    session::with(|s| s.forget_allele_choices());
    project::remember_custom(name, text);
    Ok(reference_summary())
}

/// Switch to a version of a built-in set. Returns the summary, or `{need: [{file, sha256}]}`
/// when its parts must be fetched first and passed to `load_version`.
#[wasm_bindgen]
pub fn use_version(id: &str, version: &str) -> Result<String, JsError> {
    if refs::use_version(id, version).map_err(|e| JsError::new(&e))? {
        session::with(|s| s.forget_allele_choices());
        return Ok(reference_summary());
    }
    Ok(need(id, version)?)
}

fn need(id: &str, version: &str) -> Result<String, JsError> {
    let files = refs::version_files(id, version).map_err(|e| JsError::new(&e))?;
    let files: Vec<_> = files.into_iter().map(|(f, h)| serde_json::json!({ "file": f, "sha256": h })).collect();
    Ok(json(&serde_json::json!({ "need": files, "id": id, "version": version })))
}

/// Build an older version from its parts' texts (a JSON array, in `need` order) and use it.
#[wasm_bindgen]
pub fn load_version(id: &str, version: &str, texts: &str) -> Result<String, JsError> {
    let texts: Vec<String> = serde_json::from_str(texts).map_err(|e| JsError::new(&e.to_string()))?;
    let texts: Vec<&str> = texts.iter().map(String::as_str).collect();
    refs::load_version(id, version, &texts).map_err(|e| JsError::new(&e))?;
    session::with(|s| s.forget_allele_choices());
    Ok(reference_summary())
}

/// Switch a locus on or off: its V genes are searched or not. Returns the reference summary;
/// annotate again afterwards.
#[wasm_bindgen]
pub fn set_locus_on(locus: &str, on: bool) -> String {
    refs::set_locus_on(locus, on);
    reference_summary()
}

/// Switch to the latest version of a built-in reference set (`human`, `mouse_c57bl6`, `mouse_balbc`).
#[wasm_bindgen]
pub fn use_builtin(id: &str) -> Result<String, JsError> {
    if !refs::use_builtin(id) {
        return Err(JsError::new(&format!("unknown reference {id}")));
    }
    session::with(|s| s.forget_allele_choices());
    Ok(reference_summary())
}
