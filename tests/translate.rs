//! `seq::translate` (and through it `seq::codon_to_aa`) against Biopython's standard table:
//! every codon over A/C/G/T/U/N and the IUPAC codes, lowercase, and random sequences in all
//! three frames. The cases are made by scripts/translate_cases.py.
//!
//! One difference on purpose: Biopython writes B (D or N), Z (E or Q) and J (I or L) for
//! codons that can only be those two; receptorview writes X, because numbering, the
//! developability properties and the 3D model know the 20 amino acids, X and * only.

use receptorview::seq::translate;
use std::collections::BTreeMap;

#[test]
fn translate_matches_biopython() {
    let data = include_str!("data/translate_biopython.tsv");
    let mut wrong: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    let mut n = 0;
    for line in data.lines().filter(|l| !l.starts_with('#')).skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let (group, nt, frame, want) = (f[0], f[1], f[2].parse::<usize>().unwrap(), f[3]);
        let nt = if nt == "-" { "" } else { nt };
        let want = if want == "-" { String::new() } else { want.replace(['B', 'Z', 'J'], "X") };
        let got = translate(nt.as_bytes(), frame);
        n += 1;
        if got != want {
            wrong.entry(group).or_default().push(format!("{nt} frame {frame}: got {got}, Biopython {want}"));
        }
    }
    assert!(n > 4000, "only {n} cases read");
    let report: Vec<String> = wrong
        .iter()
        .map(|(g, v)| format!("{g}: {} wrong, e.g.\n  {}", v.len(), v.iter().take(8).cloned().collect::<Vec<_>>().join("\n  ")))
        .collect();
    assert!(wrong.is_empty(), "{n} cases\n{}", report.join("\n"));
}
