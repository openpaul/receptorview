//! Germline references: human, mouse C57BL/6 and BALB/c, in versions (see scripts/fetch_refs.py).
//! The latest version of each species is built in; older ones are assembled from the parts
//! the page fetches (`web/refs/parts/…`), as `web/refs/manifest.json` lists them.

use crate::seq::translate;
use std::collections::HashMap;
use serde::Serialize;
use std::sync::{Mutex, OnceLock, RwLock};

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
    /// Nucleotide index of the anchor codon: J-W/F118 for J genes, V-C104 for V genes. From the
    /// reference's sixth column when it has one, else by motif (`v_anchor`, `j_anchor`).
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
    /// alleles translated in their reading frame, made on first use (protein input)
    aa: OnceLock<Vec<Vec<u8>>>,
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
    /// built-in sets: the version (YYYYMMDD), whether it is the latest, and its parts
    pub version: String,
    pub latest: bool,
    pub parts: Vec<Part>,
}

impl RefInfo {
    /// The name with the version, as results and exports record it: "Human 20260527".
    pub fn label(&self) -> String {
        if self.version.is_empty() { self.name.clone() } else { format!("{} {}", self.name, self.version) }
    }
}

/// One source of a built-in version: an OGRDB set release, a KI TCR download, Ensembl genes.
#[derive(Debug, Clone, Serialize, serde::Deserialize, PartialEq)]
pub struct Part {
    pub source: String,
    pub set: String,
    /// release number, Ensembl release, or download date (YYYYMMDD) when the source has none
    pub version: String,
    #[serde(default)]
    pub date: String,
    #[serde(default, rename = "ref")]
    pub reference: Option<String>,
    pub url: String,
    pub file: String,
    pub sha256: String,
    pub alleles: usize,
}

#[derive(Debug, serde::Deserialize)]
pub struct Manifest {
    pub parts: std::collections::BTreeMap<String, Part>,
    pub species: Vec<SpeciesEntry>,
}

#[derive(Debug, serde::Deserialize)]
pub struct SpeciesEntry {
    pub id: String,
    pub name: String,
    pub species: String,
    pub sources: String,
    /// newest first
    pub versions: Vec<VersionEntry>,
}

#[derive(Debug, Clone, serde::Deserialize, Serialize)]
pub struct VersionEntry {
    pub id: String,
    pub date: String,
    pub parts: Vec<String>,
}

pub fn manifest() -> &'static Manifest {
    static M: OnceLock<Manifest> = OnceLock::new();
    M.get_or_init(|| serde_json::from_str(include_str!("../web/refs/manifest.json")).expect("web/refs/manifest.json"))
}

fn species_entry(id: &str) -> Option<&'static SpeciesEntry> {
    manifest().species.iter().find(|s| s.id == id)
}

fn info_for(sp: &SpeciesEntry, v: &VersionEntry) -> RefInfo {
    RefInfo {
        id: sp.id.clone(),
        name: sp.name.clone(),
        species: sp.species.clone(),
        sources: sp.sources.clone(),
        builtin: true,
        skipped: Vec::new(),
        version: v.id.clone(),
        latest: sp.versions.first().map(|f| f.id == v.id).unwrap_or(false),
        parts: v.parts.iter().filter_map(|k| manifest().parts.get(k).cloned()).collect(),
    }
}

pub const K: usize = 10;

/// The latest version of each species, built in: assembled by build.rs from the parts in
/// web/refs/ (the manifest's newest version), so no merged copy is kept in the repository.
pub const BUILTINS: [(&str, &str); 3] = [
    ("human", include_str!(concat!(env!("OUT_DIR"), "/human.tsv"))),
    ("mouse_c57bl6", include_str!(concat!(env!("OUT_DIR"), "/mouse_c57bl6.tsv"))),
    ("mouse_balbc", include_str!(concat!(env!("OUT_DIR"), "/mouse_balbc.tsv"))),
];
static LOADED: [OnceLock<Refs>; 3] = [OnceLock::new(), OnceLock::new(), OnceLock::new()];
/// A reference set replacing the default (human) one. Custom sets are leaked: swaps are rare
/// and an annotation may still hold `&'static` alleles of the previous set.
static CURRENT: RwLock<Option<&'static Refs>> = RwLock::new(None);
/// Loci the user switched off: their V genes are not searched (whatever the set).
static OFF: RwLock<Vec<String>> = RwLock::new(Vec::new());

/// Switch a locus on or off for annotation.
pub fn set_locus_on(locus: &str, on: bool) {
    if let Ok(mut off) = OFF.write() {
        off.retain(|l| l != locus);
        if !on {
            off.push(locus.to_string());
            off.sort();
        }
    }
}

pub fn locus_on(locus: &str) -> bool {
    OFF.read().map_or(true, |off| !off.iter().any(|l| l == locus))
}

/// The loci switched off, sorted.
pub fn loci_off() -> Vec<String> {
    OFF.read().map(|o| o.clone()).unwrap_or_default()
}

/// Replace the switched-off loci (a project's).
pub fn set_loci_off(loci: &[String]) {
    if let Ok(mut off) = OFF.write() {
        *off = loci.to_vec();
        off.sort();
    }
}
/// Older versions loaded so far, by (species, version); leaked like custom sets.
static OLDER: Mutex<Vec<(String, String, &'static Refs)>> = Mutex::new(Vec::new());

/// The latest version of a built-in species, parsed on first use.
pub fn builtin_set(id: &str) -> Option<&'static Refs> {
    let k = BUILTINS.iter().position(|b| b.0 == id)?;
    let sp = species_entry(id)?;
    Some(LOADED[k].get_or_init(|| {
        let mut r = Refs::parse(BUILTINS[k].1);
        r.info = info_for(sp, &sp.versions[0]);
        r
    }))
}

/// A version of a species: `Ok(Some)` when available now (the latest, or loaded before),
/// `Ok(None)` when its parts must be fetched first (see `version_files`, `load_version`).
pub fn version_set(id: &str, version: &str) -> Result<Option<&'static Refs>, String> {
    let sp = species_entry(id).ok_or_else(|| format!("unknown germline set {id}"))?;
    if !sp.versions.iter().any(|v| v.id == version) {
        return Err(format!("{} has no version {version}", sp.name));
    }
    if sp.versions[0].id == version {
        return Ok(builtin_set(id));
    }
    Ok(OLDER.lock().ok().and_then(|o| o.iter().find(|x| x.0 == id && x.1 == version).map(|x| x.2)))
}

/// The files (under web/refs/) and their SHA-256 a version is built from.
pub fn version_files(id: &str, version: &str) -> Result<Vec<(String, String)>, String> {
    let sp = species_entry(id).ok_or_else(|| format!("unknown germline set {id}"))?;
    let v = sp.versions.iter().find(|v| v.id == version).ok_or_else(|| format!("{} has no version {version}", sp.name))?;
    Ok(v.parts.iter().filter_map(|k| manifest().parts.get(k)).map(|p| (p.file.clone(), p.sha256.clone())).collect())
}

pub use crate::assemble::assemble;

/// Build an older version from its parts' texts (in `version_files` order) and switch to it.
pub fn load_version(id: &str, version: &str, texts: &[&str]) -> Result<(), String> {
    let sp = species_entry(id).ok_or_else(|| format!("unknown germline set {id}"))?;
    let v = sp.versions.iter().find(|v| v.id == version).ok_or_else(|| format!("{} has no version {version}", sp.name))?;
    if texts.len() != v.parts.len() {
        return Err(format!("expected {} files for {} {version}, got {}", v.parts.len(), sp.name, texts.len()));
    }
    let mut r = Refs::parse(&assemble(texts));
    r.info = info_for(sp, v);
    let r: &'static Refs = Box::leak(Box::new(r));
    if let Ok(mut o) = OLDER.lock() {
        o.push((id.into(), version.into(), r));
    }
    switch(id, r);
    Ok(())
}

fn switch(id: &str, r: &'static Refs) {
    if let Ok(mut c) = CURRENT.write() {
        *c = if id == "human" && r.info.latest { None } else { Some(r) };
    }
}

/// The default (human) set.
pub fn builtin() -> &'static Refs {
    builtin_set("human").unwrap()
}

/// Switch to a built-in set; false if there is none with that id.
pub fn use_builtin(id: &str) -> bool {
    match builtin_set(id) {
        Some(r) => {
            switch(id, r);
            true
        }
        None => false,
    }
}

/// Switch to a version of a built-in species if it is available now (see `version_set`).
pub fn use_version(id: &str, version: &str) -> Result<bool, String> {
    Ok(version_set(id, version)?.map(|r| switch(id, r)).is_some())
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
        version: String::new(),
        latest: false,
        parts: Vec::new(),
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

/// Codon start of the V anchor (Cys104) in the 3' end of a V coding sequence: the first in-frame
/// TGT/TGC with Tyr/Phe two codons before it (YYC, YFC, TRBV's YLC; IGLV2's Y-Y-C-C takes the
/// first Cys, a Y-C-C the second), else the last TGT/TGC.
fn v_anchor(seq: &[u8]) -> Option<usize> {
    let last = (seq.len() / 3).checked_sub(1)?;
    let cys = |p: usize| &seq[p..p + 2] == b"TG" && matches!(seq[p + 2], b'T' | b'C');
    let aromatic = |p: usize| matches!(&seq[p..p + 3], b"TAT" | b"TAC" | b"TTT" | b"TTC");
    let window: Vec<usize> = (0..=last).rev().take(12).map(|c| c * 3).collect();
    window.iter().rev().copied().find(|&p| cys(p) && p >= 6 && aromatic(p - 6)).or_else(|| window.iter().copied().find(|&p| cys(p)))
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
            // the part's own anchor (OGRDB's IMGT delineation, or immunum's numbering of the
            // germline), else found by motif
            let given = f.get(5).and_then(|x| x.parse::<usize>().ok()).filter(|&a| a + 3 <= seq.len());
            let anchor = match segment {
                Segment::V => given.or_else(|| v_anchor(&seq)),
                Segment::J => given.or_else(|| j_anchor(&seq)),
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
            aa: OnceLock::new(),
            info: RefInfo { id: String::new(), name: String::new(), species: String::new(), sources: String::new(), builtin: false, skipped: Vec::new(), version: String::new(), latest: false, parts: Vec::new() },
        }
    }

    /// Allele `i` translated in its reading frame: V and J from their anchor codon (Cys104,
    /// Trp/Phe118), D and C genes from their first base. Partial codons are left out.
    pub fn translated(&self, i: usize) -> &[u8] {
        let all = self.aa.get_or_init(|| {
            self.alleles
                .iter()
                .map(|a| {
                    let frame = match a.segment {
                        Segment::V | Segment::J => a.anchor.map_or(0, |x| x % 3),
                        _ => 0,
                    };
                    translate(&a.seq, frame).into_bytes()
                })
                .collect()
        });
        &all[i]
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
        let mut v: Vec<(usize, u32)> = counts.into_iter().map(|(a, c)| (a as usize, c)).filter(|(a, _)| locus_on(&self.alleles[*a].locus)).collect();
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
        // Y-Y-C-C (IGLV2-11, -23): Cys104 is the first of the two
        for name in ["IGLV2-11", "IGLV2-23"] {
            let v = r.alleles.iter().find(|a| a.name.starts_with(name)).unwrap();
            let p = v.anchor.unwrap();
            assert_eq!(translate(&v.seq[p - 6..p + 6], 0), "YYCC", "{}", v.name);
        }
        // anchors come from the parts: OGRDB's delineation where the motif finds none
        // (IGLV4-3*01: no Tyr/Phe before its Cys104, a stop in frame), immunum for the KI TCR set
        let v = r.alleles.iter().find(|a| a.name == "IGLV4-3*01").unwrap();
        assert_eq!(v.anchor, Some(273));
        assert_eq!(v_anchor(&v.seq), None);
        assert!(r.alleles.iter().filter(|a| a.locus.starts_with("IG") && matches!(a.segment, Segment::V | Segment::J)).all(|a| a.anchor.is_some()));
        // Y-C-C (a Y103C variant): the second; TRBV's Y-L-C: the C
        for (motif, at) in [("YCC", 2), ("YLC", 2)] {
            let v = r.alleles.iter().filter(|a| a.segment == Segment::V).find(|a| {
                let aa = translate(&a.seq, 0);
                aa.len() > 12 && aa[aa.len() - 12..].contains(motif) && !aa[aa.len() - 12..].contains("YYC")
            });
            let v = v.unwrap_or_else(|| panic!("no V with {motif}"));
            let p = v.anchor.unwrap();
            assert_eq!(&translate(&v.seq[p - 3 * at..p + 3], 0), motif, "{}", v.name);
        }
    }
}
