//! Embedded germline references: human, mouse C57BL/6 and BALB/c (see scripts/fetch_refs.py).

use crate::seq::translate;
use std::collections::HashMap;
use serde::Serialize;
use std::sync::{OnceLock, RwLock};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Segment {
    V,
    D,
    J,
    /// Constant gene (5' part: CH1 / C exon 1)
    C,
}

#[derive(Debug, Clone)]
pub struct Allele {
    pub locus: String,
    pub segment: Segment,
    pub name: String,
    /// Some(true/false) when the source states functionality
    pub functional: Option<bool>,
    pub seq: Vec<u8>,
    /// Nucleotide index of the anchor codon: J-W/F118 for J genes, V-C104 for V genes
    pub anchor: Option<usize>,
}

impl Allele {
    pub fn gene(&self) -> &str {
        self.name.split('*').next().unwrap_or(&self.name)
    }
}

pub struct Refs {
    pub alleles: Vec<Allele>,
    kmers: HashMap<u32, Vec<u32>>,
    pub info: RefInfo,
}

/// Which reference set is in use; reported with every annotation and export.
#[derive(Debug, Clone, Serialize)]
pub struct RefInfo {
    pub id: String,
    pub name: String,
    pub species: String,
    pub sources: String,
    pub builtin: bool,
    /// Custom FASTA entries that could not be assigned a locus and segment
    pub skipped: Vec<String>,
}

pub const K: usize = 10;

/// Built-in sets: id, display name, species, sources, data (see scripts/fetch_refs.py).
const MOUSE_SOURCES: &str = "IG V/D/J: OGRDB / AIRR-C mouse sets (CC BY 4.0), OGRDB allele labels; \
                             C genes: Ensembl GRCm39 (C57BL/6J). No TCR genes.";
pub const BUILTINS: [(&str, &str, &str, &str, &str); 3] = [
    (
        "human",
        "Human",
        "Homo sapiens",
        "IG V/D/J/IGHC: OGRDB / AIRR-C (CC BY 4.0); TR V/D/J: KI TCR database (Corcoran et al. 2023); \
         IGKC/IGLC/TR C: Ensembl GRCh38",
        include_str!("../data/references/human.tsv"),
    ),
    ("mouse_c57bl6", "Mouse C57BL/6 (antibodies only)", "Mus musculus C57BL/6", MOUSE_SOURCES, include_str!("../data/references/mouse_c57bl6.tsv")),
    ("mouse_balbc", "Mouse BALB/c (antibodies only)", "Mus musculus BALB/c", MOUSE_SOURCES, include_str!("../data/references/mouse_balbc.tsv")),
];
static LOADED: [OnceLock<Refs>; 3] = [OnceLock::new(), OnceLock::new(), OnceLock::new()];
/// A reference set replacing the default (human) one. Custom sets are leaked: swaps are rare
/// and an annotation may still hold `&'static` alleles of the previous set.
static CURRENT: RwLock<Option<&'static Refs>> = RwLock::new(None);

/// A built-in set by id, parsed on first use.
pub fn builtin_set(id: &str) -> Option<&'static Refs> {
    let k = BUILTINS.iter().position(|b| b.0 == id)?;
    let (id, name, species, sources, data) = BUILTINS[k];
    Some(LOADED[k].get_or_init(|| {
        let mut r = Refs::parse(data);
        r.info = RefInfo {
            id: id.into(),
            name: name.into(),
            species: species.into(),
            sources: sources.into(),
            builtin: true,
            skipped: Vec::new(),
        };
        r
    }))
}

/// The default (human) set.
pub fn builtin() -> &'static Refs {
    builtin_set("human").unwrap()
}

/// Switch to a built-in set; false if there is none with that id.
pub fn use_builtin(id: &str) -> bool {
    match builtin_set(id) {
        Some(r) => {
            if let Ok(mut c) = CURRENT.write() {
                *c = if id == "human" { None } else { Some(r) };
            }
            true
        }
        None => false,
    }
}

/// The reference set in use.
pub fn refs() -> &'static Refs {
    CURRENT.read().ok().and_then(|c| *c).unwrap_or_else(builtin)
}

/// Use `r` from now on, or go back to the built-in set with `None`.
pub fn set_reference(r: Option<Refs>) {
    let leaked = r.map(|r| &*Box::leak(Box::new(r)));
    if let Ok(mut c) = CURRENT.write() {
        *c = leaked;
    }
}

/// Locus and segment from an allele name: IGHV…, TRBJ…, IGHD3-10 (D) vs IGHD (constant),
/// constants IGHG1, IGHA2, IGHM, IGHE, IGKC, IGLC2, TRAC, TRBC1 …
pub fn classify(name: &str) -> Option<(String, Segment)> {
    let n = name.trim().to_ascii_uppercase();
    let b = n.as_bytes();
    if b.len() < 4 {
        return None;
    }
    let locus = &n[..3];
    if !matches!(locus, "IGH" | "IGK" | "IGL" | "TRA" | "TRB" | "TRG" | "TRD") {
        return None;
    }
    let after = b.get(4).copied();
    let seg = match b[3] {
        b'V' => Segment::V,
        b'J' => Segment::J,
        b'C' => Segment::C,
        // IGHD3-10*01 is a D gene, IGHD*01 / IGHD the delta constant gene
        b'D' if locus == "IGH" && !matches!(after, Some(c) if c.is_ascii_digit()) => Segment::C,
        b'D' => Segment::D,
        b'G' | b'A' | b'M' | b'E' if locus == "IGH" => Segment::C,
        _ => return None,
    };
    Some((locus.to_string(), seg))
}

/// A custom reference: our 5-column TSV (locus, segment, allele, functional, sequence) or FASTA
/// whose first header word is the allele name (IMGT-style gap dots are removed).
pub fn parse_custom(text: &str, name: &str) -> Result<Refs, String> {
    let first = text.lines().find(|l| !l.trim().is_empty()).unwrap_or("");
    let mut skipped = Vec::new();
    let tsv = if first.starts_with('>') {
        let mut rows = Vec::new();
        for (header, seq) in crate::seq::parse_fasta(text) {
            let allele = header.split_whitespace().next().unwrap_or("").split('|').find(|f| classify(f).is_some()).map(str::to_string);
            let seq: String = seq.chars().filter(|c| c.is_ascii_alphabetic()).collect::<String>().to_ascii_uppercase();
            match allele.as_deref().and_then(|a| classify(a).map(|c| (a, c))) {
                Some((a, (locus, seg))) if !seq.is_empty() => rows.push(format!("{locus}\t{seg:?}\t{a}\t?\t{seq}")),
                _ => skipped.push(header.clone()),
            }
        }
        rows.join("\n")
    } else {
        text.to_string()
    };
    let mut r = Refs::parse(&tsv);
    if r.alleles.is_empty() {
        return Err("no usable alleles: expected FASTA with names like IGHV1-2*02, TRBJ2-7*01, IGHG1 or TRAC, or the receptorview TSV".into());
    }
    if !r.alleles.iter().any(|a| a.segment == Segment::V) {
        return Err("the reference has no V genes".into());
    }
    if r.alleles.iter().any(|a| a.segment == Segment::J && a.anchor.is_none()) {
        let bad: Vec<&str> = r.alleles.iter().filter(|a| a.segment == Segment::J && a.anchor.is_none()).map(|a| a.name.as_str()).take(5).collect();
        skipped.push(format!("J genes without a W/F-G-x-G motif (junction end unknown): {}", bad.join(", ")));
    }
    r.info = RefInfo {
        id: "custom".into(),
        name: name.to_string(),
        species: String::new(),
        sources: "loaded by the user".into(),
        builtin: false,
        skipped,
    };
    Ok(r)
}

/// 2-bit encoded k-mers of `s` (k-mers containing N are skipped), with start positions.
pub fn kmers(s: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    s.windows(K).enumerate().filter_map(|(i, w)| {
        let mut v = 0u32;
        for &b in w {
            v = (v << 2)
                | match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => return None,
                };
        }
        Some((i, v))
    })
}

/// Codon start of the J anchor (J-W/F118). Canonical motif [WF]G.G; non-canonical alleles
/// (e.g. TRAJ16 FARG, TRAJ35 CGSG, TRBJ2-7*02 VGPG, TRGJP FAEG) fall back to .G.G / F..G, then [WF]G.
fn j_anchor(seq: &[u8]) -> Option<usize> {
    let tiers: [&dyn Fn(&[u8], usize) -> bool; 3] = [
        &|aa, k| matches!(aa[k], b'W' | b'F') && aa[k + 1] == b'G' && aa[k + 3] == b'G',
        &|aa, k| aa[k + 3] == b'G' && (aa[k + 1] == b'G' || aa[k] == b'F') && aa[k] != b'*',
        &|aa, k| matches!(aa[k], b'W' | b'F') && aa[k + 1] == b'G',
    ];
    for tier in tiers {
        let mut best: Option<usize> = None;
        for frame in 0..3 {
            let aa = translate(seq, frame).into_bytes();
            for k in 0..aa.len().saturating_sub(3) {
                if tier(&aa, k) {
                    let pos = frame + 3 * k;
                    if best.map_or(true, |b| pos < b) {
                        best = Some(pos);
                    }
                }
            }
        }
        if best.is_some() {
            return best;
        }
    }
    None
}

/// Codon start of the V anchor: the last in-frame TGT/TGC in the 3' end of a V coding sequence.
fn v_anchor(seq: &[u8]) -> Option<usize> {
    let last = (seq.len() / 3).checked_sub(1)?;
    (0..=last)
        .rev()
        .take(12)
        .map(|c| c * 3)
        .find(|&p| &seq[p..p + 2] == b"TG" && matches!(seq[p + 2], b'T' | b'C'))
}

impl Refs {
    pub fn parse(tsv: &str) -> Self {
        let mut alleles = Vec::new();
        for line in tsv.lines().filter(|l| !l.is_empty()) {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 5 {
                continue;
            }
            let segment = match f[1] {
                "V" => Segment::V,
                "D" => Segment::D,
                "J" => Segment::J,
                "C" => Segment::C,
                _ => continue,
            };
            let seq = f[4].as_bytes().to_vec();
            let anchor = match segment {
                Segment::V => v_anchor(&seq),
                Segment::J => j_anchor(&seq),
                Segment::D | Segment::C => None,
            };
            alleles.push(Allele {
                locus: f[0].to_string(),
                segment,
                name: f[2].to_string(),
                functional: match f[3] {
                    "1" => Some(true),
                    "0" => Some(false),
                    _ => None,
                },
                seq,
                anchor,
            });
        }
        let mut kmers: HashMap<u32, Vec<u32>> = HashMap::new();
        for (idx, a) in alleles.iter().enumerate() {
            if a.segment != Segment::V {
                continue;
            }
            for (_, km) in kmers_of(&a.seq) {
                let e = kmers.entry(km).or_default();
                if e.last() != Some(&(idx as u32)) {
                    e.push(idx as u32);
                }
            }
        }
        Refs {
            alleles,
            kmers,
            info: RefInfo { id: String::new(), name: String::new(), species: String::new(), sources: String::new(), builtin: false, skipped: Vec::new() },
        }
    }

    /// V alleles ranked by number of shared k-mers with `q` (only those with hits).
    pub fn v_candidates(&self, q: &[u8]) -> Vec<(usize, u32)> {
        let mut counts: HashMap<u32, u32> = HashMap::new();
        let mut seen = std::collections::HashSet::new();
        for (_, km) in kmers(q) {
            if !seen.insert(km) {
                continue;
            }
            if let Some(list) = self.kmers.get(&km) {
                for &a in list {
                    *counts.entry(a).or_default() += 1;
                }
            }
        }
        let mut v: Vec<(usize, u32)> = counts.into_iter().map(|(a, c)| (a as usize, c)).collect();
        v.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        v
    }

    pub fn of(&self, locus: &str, segment: Segment) -> impl Iterator<Item = (usize, &Allele)> {
        let locus = locus.to_string();
        self.alleles
            .iter()
            .enumerate()
            .filter(move |(_, a)| a.locus == locus && a.segment == segment)
    }
}

fn kmers_of(s: &[u8]) -> Vec<(usize, u32)> {
    kmers(s).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies_allele_names() {
        let c = |n: &str| classify(n).map(|(l, s)| format!("{l}{s:?}"));
        assert_eq!(c("IGHV1-2*02").as_deref(), Some("IGHV"));
        assert_eq!(c("IGHD3-10*01").as_deref(), Some("IGHD"));
        assert_eq!(c("IGHD*02").as_deref(), Some("IGHC"));
        assert_eq!(c("IGHG1*03").as_deref(), Some("IGHC"));
        assert_eq!(c("IGKC").as_deref(), Some("IGKC"));
        assert_eq!(c("TRBC1").as_deref(), Some("TRBC"));
        assert_eq!(c("TRDD2*01").as_deref(), Some("TRDD"));
        assert_eq!(c("Musmus_IGHV1-2"), None);
        assert_eq!(c("XYZ"), None);
    }

    #[test]
    fn loads_and_finds_anchors() {
        let r = builtin();
        assert!(r.alleles.len() > 800);
        for a in &r.alleles {
            if a.segment == Segment::J {
                assert!(a.anchor.is_some(), "no J anchor in {}", a.name);
            }
        }
        let v = r.alleles.iter().filter(|a| a.segment == Segment::V).count();
        let with = r.alleles.iter().filter(|a| a.segment == Segment::V && a.anchor.is_some()).count();
        assert!(with as f64 > 0.9 * v as f64, "{with}/{v} V anchors");
        let j6 = r.alleles.iter().find(|a| a.name == "IGHJ6*02").or_else(|| r.alleles.iter().find(|a| a.name.starts_with("IGHJ6"))).unwrap();
        let aa = translate(&j6.seq[j6.anchor.unwrap()..], 0);
        assert!(aa.starts_with("WG"), "{aa}");
    }
}
