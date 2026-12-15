//! Annotate a FASTA/TSV file and print the AIRR table, as the page's Export does.
//! Used by the benchmark (bench/); not part of the web app.
//!
//!     cargo run --release --example annotate -- input.fasta [imgt] > out.tsv
use receptorview::{input, session::Session};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("usage: annotate <input.fasta> [scheme]");
    let scheme = args.get(2).map_or("imgt", |s| s.as_str());
    let text = std::fs::read_to_string(path).expect("can't read the input");
    let mut s = Session { scheme: scheme.into(), ..Default::default() };
    let t0 = std::time::Instant::now();
    s.set_input(input::parse_text(&text));
    let n = s.records.len();
    s.annotate_range(0, n, scheme);
    eprintln!("{n} sequences in {:.2} s", t0.elapsed().as_secs_f64());
    print!("{}", s.export("airr", None).expect("export").1);
}
