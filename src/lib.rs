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

/// Reference summary: JSON object {locus: {V: n, D: n, J: n}}.
#[wasm_bindgen]
pub fn reference_summary() -> String {
    use std::collections::BTreeMap;
    let mut m: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    for a in &refs::refs().alleles {
        *m.entry(a.locus.clone()).or_default().entry(format!("{:?}", a.segment)).or_default() += 1;
    }
    serde_json::to_string(&m).unwrap()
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
