//! Assemble the latest germline version of each species from web/refs/ into OUT_DIR, where
//! src/refs.rs includes it. The merged tables are not kept in the repository.

#[path = "src/assemble.rs"]
mod assemble;

use std::{env, fs, path::Path};

fn main() {
    let root = Path::new(&env::var("CARGO_MANIFEST_DIR").unwrap()).join("web/refs");
    let out = env::var("OUT_DIR").unwrap();
    println!("cargo:rerun-if-changed=web/refs");
    let manifest: serde_json::Value = serde_json::from_str(&fs::read_to_string(root.join("manifest.json")).expect("web/refs/manifest.json")).expect("manifest.json");
    for sp in manifest["species"].as_array().expect("species") {
        let id = sp["id"].as_str().unwrap();
        // newest version first
        let texts: Vec<String> = sp["versions"][0]["parts"]
            .as_array()
            .unwrap()
            .iter()
            .map(|k| {
                let file = manifest["parts"][k.as_str().unwrap()]["file"].as_str().unwrap();
                fs::read_to_string(root.join(file)).unwrap_or_else(|e| panic!("{file}: {e}"))
            })
            .collect();
        let texts: Vec<&str> = texts.iter().map(String::as_str).collect();
        fs::write(Path::new(&out).join(format!("{id}.tsv")), assemble::assemble(&texts)).unwrap();
    }
}
