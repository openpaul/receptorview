//! Anchors of germline V and J alleles by immunum's IMGT numbering, for references that come
//! without them (the KI TCR set). Used by scripts/fetch_refs.py; not part of the web app.
//!
//!     cargo run --release --example germline_anchors -- part.tsv [--all] > anchors.tsv
//!
//! Each V allele is numbered as a fake receptor: its protein (frame 0) followed by a J of the
//! same locus; the anchor is the Cys at IMGT 104. Each J allele is numbered after a V of its
//! locus, in each of its three frames; the anchor is the residue at IMGT 118 (Trp/Phe) in the
//! frame immunum numbers best. Prints allele, segment and the anchor's codon start (empty when
//! none is found) for TR rows, or for every row with --all.
use immunum::{Annotator, Chain, Scheme};
use receptorview::seq::translate;

struct Row {
    locus: String,
    segment: String,
    name: String,
    seq: String,
}

/// Query index of the residue numbered `pos` (no insertion), if any.
fn residue_at(ann: &Annotator, aa: &str, pos: u8) -> Option<(usize, f32)> {
    let r = ann.number(aa).ok()?;
    let i = r.positions.iter().position(|p| p.number == pos && p.insertion.is_none())?;
    Some((r.query_start + i, r.confidence))
}

/// A J allele's protein from its Trp/Phe codon on, found by motif ([WF]G.G), as the fake
/// receptor's FR4.
fn fr4(seq: &str) -> Option<String> {
    (0..3).find_map(|f| {
        let aa = translate(seq.as_bytes(), f);
        let b = aa.as_bytes();
        (0..b.len().saturating_sub(3)).find(|&i| matches!(b[i], b'W' | b'F') && b[i + 1] == b'G' && b[i + 3] == b'G').map(|i| aa[i..].to_string())
    })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args.get(1).expect("usage: germline_anchors <part.tsv> [--all]");
    let all = args.iter().any(|a| a == "--all");
    let rows: Vec<Row> = std::fs::read_to_string(path)
        .expect("can't read the part")
        .lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f.len() >= 5).then(|| Row { locus: f[0].into(), segment: f[1].into(), name: f[2].into(), seq: f[4].into() })
        })
        .collect();
    for locus in ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"] {
        if !all && !locus.starts_with("TR") {
            continue;
        }
        let chain: Chain = locus.parse().unwrap();
        let Ok(ann) = Annotator::new(&[chain], Scheme::IMGT, Some(0.25)) else { continue };
        let of = |seg: &'static str| rows.iter().filter(move |r| r.locus == locus && r.segment == seg);
        // partners for the fake receptors: the first J with a motif FR4, and the first V numbered
        let Some(j_tail) = of("J").find_map(|r| fr4(&r.seq)) else { continue };
        let mut v_head = None;
        for r in of("V") {
            let aa = translate(r.seq.as_bytes(), 0);
            let fake = format!("{aa}GG{j_tail}");
            let anchor = residue_at(&ann, &fake, 104).filter(|&(i, _)| i < aa.len() && aa.as_bytes()[i] == b'C').map(|(i, _)| {
                if v_head.is_none() {
                    v_head = Some(aa[..i + 1].to_string());
                }
                3 * i
            });
            println!("{}\tV\t{}", r.name, anchor.map_or(String::new(), |a| a.to_string()));
        }
        let Some(v_head) = v_head else { continue };
        for r in of("J") {
            let best = (0..3)
                .filter_map(|f| {
                    let aa = translate(r.seq.as_bytes(), f);
                    let fake = format!("{v_head}ARGG{aa}");
                    let off = fake.len() - aa.len();
                    residue_at(&ann, &fake, 118).filter(|&(i, _)| i >= off).map(|(i, c)| (f + 3 * (i - off), c))
                })
                .max_by(|a, b| a.1.total_cmp(&b.1));
            println!("{}\tJ\t{}", r.name, best.map_or(String::new(), |(a, _)| a.to_string()));
        }
    }
}
