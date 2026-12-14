//! Embedded human germline references (see scripts/fetch_refs.py).

use crate::seq::translate;
use std::collections::HashMap;
use std::sync::OnceLock;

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
}

pub const K: usize = 10;

static DATA: &str = include_str!("../data/human_refs.tsv");
static REFS: OnceLock<Refs> = OnceLock::new();

pub fn refs() -> &'static Refs {
    REFS.get_or_init(|| Refs::parse(DATA))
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
        Refs { alleles, kmers }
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
    fn loads_and_finds_anchors() {
        let r = refs();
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
