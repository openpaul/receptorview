//! Print the built-in germline table of a species (default human); used by the benchmark.
fn main() {
    let id = std::env::args().nth(1).unwrap_or_else(|| "human".into());
    let (_, tsv) = receptorview::refs::BUILTINS.iter().find(|b| b.0 == id).expect("unknown species");
    print!("{tsv}");
}
