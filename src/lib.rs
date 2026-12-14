pub mod align;
pub mod annotate;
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
