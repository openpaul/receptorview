pub mod adapters;
pub mod align;
pub mod annotate;
pub mod formats;
pub mod props;
pub mod refs;
pub mod seq;

use wasm_bindgen::prelude::*;

/// Annotate FASTA text (or a bare sequence). Returns a JSON array of annotations.
#[wasm_bindgen]
pub fn annotate(text: &str, scheme: &str) -> String {
    serde_json::to_string(&annotate::annotate_text(text, scheme)).unwrap_or_else(|e| format!("[{{\"error\":\"{e}\"}}]"))
}

/// Reference summary: JSON `{info: {id, name, species, sources, builtin, skipped}, counts: {locus: {V: n, …}}}`.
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
    let builtins: Vec<_> = refs::BUILTINS.iter().map(|b| serde_json::json!({ "id": b.0, "name": b.1 })).collect();
    serde_json::json!({ "info": r.info, "counts": m, "builtins": builtins }).to_string()
}

/// Replace the germline reference with a custom FASTA / TSV (see `refs::parse_custom`).
/// Returns the new reference summary.
#[wasm_bindgen]
pub fn set_reference(text: &str, name: &str) -> Result<String, JsError> {
    let r = refs::parse_custom(text, name).map_err(|e| JsError::new(&e))?;
    refs::set_reference(Some(r));
    Ok(reference_summary())
}

/// Switch to a built-in reference set (`human`, `mouse_c57bl6`, `mouse_balbc`).
#[wasm_bindgen]
pub fn use_builtin(id: &str) -> Result<String, JsError> {
    if !refs::use_builtin(id) {
        return Err(JsError::new(&format!("unknown reference {id}")));
    }
    Ok(reference_summary())
}

/// Go back to the built-in human reference.
#[wasm_bindgen]
pub fn reset_reference() -> String {
    refs::set_reference(None);
    reference_summary()
}

/// Annotate a JSON array of records `[{id, sequence, overrides?: {v?, d?, j?}}]`.
#[wasm_bindgen]
pub fn annotate_records(records_json: &str, scheme: &str) -> String {
    match serde_json::from_str::<Vec<annotate::InputRecord>>(records_json) {
        Ok(recs) => serde_json::to_string(&annotate::annotate_records(&recs, scheme)).unwrap(),
        Err(e) => serde_json::json!([{ "error": format!("bad input: {e}") }]).to_string(),
    }
}

/// First worksheet of an .xlsx/.xls/.ods file as a JSON array of rows (arrays of strings).
#[wasm_bindgen]
pub fn read_spreadsheet(bytes: &[u8]) -> Result<String, JsError> {
    let rows = formats::read_spreadsheet(bytes).map_err(|e| JsError::new(&e))?;
    Ok(serde_json::to_string(&rows).unwrap())
}

/// Sanger trace (.ab1): JSON `{name, sequence}` from the instrument's base calls.
#[wasm_bindgen]
pub fn read_ab1(bytes: &[u8]) -> Result<String, JsError> {
    let (name, sequence) = formats::read_ab1(bytes).map_err(|e| JsError::new(&e))?;
    Ok(serde_json::json!({ "name": name, "sequence": sequence }).to_string())
}
