//! 3D structure: which chains to model with which ImmuneBuilder model, the residues to send,
//! and the PDB file written from the model's atom coordinates. Prediction itself runs in the
//! page (onnxruntime-web); drawing in 3Dmol.js.

use crate::annotate::{region_label, Annotation};
use crate::view::is_heavy_like;
use serde::Serialize;
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Serialize)]
pub struct Residue {
    pub aa: char,
    pub three: &'static str,
    /// numbering position ("111A"), empty outside the numbered domain
    pub pos: String,
    pub region: String,
    pub region_label: &'static str,
    /// filled in from germline, not in the read
    pub filled: bool,
    /// overlays: changed from germline, Vernier residue, part of a liability motif
    pub mutated: bool,
    pub vernier: bool,
    pub liability: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct ModelChain {
    /// PDB chain id: H/L for antibodies, the locus letter for TCRs (B/A, D/G)
    pub id: char,
    /// H (heavy, β, δ) or L
    pub role: char,
    pub locus: String,
    pub name: String,
    pub residues: Vec<Residue>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Candidate {
    pub i: usize,
    pub label: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct Plan {
    /// chains that can pair with this one
    pub candidates: Vec<Candidate>,
    pub partner: Option<usize>,
    /// antibody, nanobody or tcr; none when nothing can be modelled
    pub model: Option<&'static str>,
    pub model_label: &'static str,
    pub chains: Vec<ModelChain>,
    /// why nothing can be modelled
    pub warnings: Vec<String>,
    /// "IGH x + IGK y · ABodyBuilder2 · 2 residues come from the germline"
    pub description: String,
    /// identifies the input, to reuse a prediction
    pub key: String,
}

/// Partner choice: the chain's receptor partner (resolved by the session; none here), none, or a result index.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Partner {
    Auto,
    None,
    Index(usize),
}

const THREE: [(char, &str); 20] = [
    ('A', "ALA"), ('R', "ARG"), ('N', "ASN"), ('D', "ASP"), ('C', "CYS"), ('Q', "GLN"), ('E', "GLU"), ('G', "GLY"), ('H', "HIS"), ('I', "ILE"),
    ('L', "LEU"), ('K', "LYS"), ('M', "MET"), ('F', "PHE"), ('P', "PRO"), ('S', "SER"), ('T', "THR"), ('W', "TRP"), ('Y', "TYR"), ('V', "VAL"),
];

fn three(aa: char) -> &'static str {
    THREE.iter().find(|x| x.0 == aa).map_or("UNK", |x| x.1)
}

fn locus(r: &Annotation) -> Option<&str> {
    r.locus.as_deref().or(r.chain.as_deref())
}

fn is_tcr(r: &Annotation) -> bool {
    locus(r).is_some_and(|l| l.starts_with("TR"))
}

fn heavy(r: &Annotation) -> bool {
    is_heavy_like(locus(r))
}

/// The numbered variable domain to model: the germline-completed protein for nucleotide reads
/// (so fragments get a full domain), else the numbered part of the protein.
pub fn domain(r: &Annotation) -> Option<Vec<Residue>> {
    let mutated: HashSet<usize> = r.aa_mutations.iter().map(|m| m.aa_index).collect();
    let vernier: HashSet<usize> = r.vernier.iter().copied().collect();
    let liability: HashSet<usize> = r.liabilities.iter().flat_map(|l| l.start..l.end).collect();
    let residue = |aa: u8, num: Option<&crate::annotate::Numbered>, filled: bool, read: Option<usize>| {
        let aa = if aa == b'*' { 'X' } else { aa as char };
        let region = num.map_or(String::new(), |n| n.region.clone());
        Residue {
            aa,
            three: three(aa),
            pos: num.map_or(String::new(), |n| n.position.clone()),
            region_label: region_label(&region),
            region,
            filled,
            mutated: read.is_some_and(|k| mutated.contains(&k)),
            vernier: read.is_some_and(|k| vernier.contains(&k)),
            liability: read.is_some_and(|k| liability.contains(&k)),
        }
    };
    if let Some(c) = r.completed.as_ref().filter(|c| !c.numbering.is_empty() && c.domain_end > c.domain_start) {
        let num: HashMap<usize, _> = c.numbering.iter().map(|n| (n.aa_index, n)).collect();
        let aa = c.aa.as_bytes();
        return Some(
            (c.domain_start..c.domain_end.min(aa.len()))
                .map(|s| {
                    let filled = c.filled.get(s).copied().unwrap_or(false);
                    let k = s as i64 - c.aa_offset;
                    let read = (!filled && k >= 0 && (k as usize) < r.aa.len()).then_some(k as usize);
                    residue(aa[s], num.get(&s).copied(), filled, read)
                })
                .collect(),
        );
    }
    let (first, last) = (r.numbering.first()?, r.numbering.last()?);
    let num: HashMap<usize, _> = r.numbering.iter().map(|n| (n.aa_index, n)).collect();
    let aa = r.aa.as_bytes();
    Some((first.aa_index..=last.aa_index.min(aa.len() - 1)).map(|s| residue(aa[s], num.get(&s).copied(), false, Some(s))).collect())
}

/// Whether `domain(r)` has a domain, without building it (checked for every chain).
fn has_domain(r: &Annotation) -> bool {
    r.completed.as_ref().is_some_and(|c| !c.numbering.is_empty() && c.domain_end > c.domain_start) || !r.numbering.is_empty()
}

/// Whether `rs[j]` can pair with `rs[i]`: same receptor kind, the other chain type, modellable.
fn can_pair(rs: &[Annotation], i: usize, j: usize) -> bool {
    let (r, x) = (&rs[i], &rs[j]);
    j != i && x.error.is_none() && is_tcr(x) == is_tcr(r) && heavy(x) != heavy(r) && has_domain(x)
}

/// Partners offered in the picker: at most this many, the closest names first.
const MAX_OFFERED: usize = 200;

/// Chains to offer as partner of `rs[i]`: those whose name shares the longest start with its
/// own (mAb7_HC → mAb7_LC), then input order; `keep` is always among them.
fn candidates(rs: &[Annotation], i: usize, keep: Option<usize>) -> Vec<usize> {
    let mine = crate::export::first_word(&rs[i].id).to_ascii_lowercase();
    let shared = |j: usize| crate::export::first_word(&rs[j].id).to_ascii_lowercase().chars().zip(mine.chars()).take_while(|(a, b)| a == b).count();
    let mut c: Vec<(usize, usize)> = (0..rs.len()).filter(|&j| can_pair(rs, i, j)).map(|j| (usize::MAX - shared(j), j)).collect();
    c.sort_unstable();
    let mut out: Vec<usize> = c.into_iter().take(MAX_OFFERED).map(|(_, j)| j).collect();
    if let Some(k) = keep.filter(|k| !out.contains(k)) {
        out.push(k);
    }
    out
}

pub fn model_label(model: &str) -> &'static str {
    match model {
        "antibody" => "ABodyBuilder2",
        "nanobody" => "NanoBodyBuilder2",
        "tcr" => "TCRBuilder2+",
        _ => "",
    }
}

/// What to model for `rs[i]`; `None` when it has no numbered domain.
pub fn plan(rs: &[Annotation], i: usize, partner: Partner) -> Option<Plan> {
    let r = rs.get(i)?;
    if r.error.is_some() {
        return None;
    }
    domain(r)?;
    let partner = match partner {
        Partner::Auto | Partner::None => None,
        Partner::Index(j) => (j < rs.len() && can_pair(rs, i, j)).then_some(j),
    };
    let cands = candidates(rs, i, partner);
    let mut idx = vec![i];
    idx.extend(partner);
    idx.sort_by_key(|&k| !heavy(&rs[k]));
    let chains: Vec<ModelChain> = idx
        .iter()
        .enumerate()
        .map(|(n, &k)| {
            let x = &rs[k];
            let role = if n == 0 && heavy(x) { 'H' } else { 'L' };
            let loc = locus(x).unwrap_or("").to_string();
            let id = if is_tcr(x) { loc.chars().nth(2).unwrap_or(role) } else { role };
            ModelChain { id, role, locus: loc, name: x.id.clone(), residues: domain(x).unwrap_or_default() }
        })
        .collect();
    let mut warnings = Vec::new();
    let mut info = Vec::new();
    let model = if is_tcr(r) {
        if chains.len() == 2 {
            if chains.iter().any(|c| c.locus == "TRG" || c.locus == "TRD") {
                info.push("TCRBuilder2+ was trained on αβ TCRs; γδ models are less reliable.".to_string());
            }
            Some("tcr")
        } else {
            warnings.push("A TCR structure needs both chains: add or choose the partner chain.".to_string());
            None
        }
    } else if chains.len() == 2 {
        Some("antibody")
    } else if heavy(r) {
        info.push("heavy chain only, so it is modelled as a single domain; add a light chain for the paired Fv".to_string());
        Some("nanobody")
    } else {
        warnings.push("A light chain alone cannot be modelled: add or choose a heavy-chain partner.".to_string());
        None
    };
    let filled: usize = chains.iter().map(|c| c.residues.iter().filter(|x| x.filled).count()).sum();
    if filled > 0 {
        info.push(format!("{filled} residue{} from the germline (shown faded)", if filled == 1 { " comes" } else { "s come" }));
    }
    let label = model.map_or("", model_label);
    let description = match model {
        Some(_) => {
            let who = chains.iter().map(|c| format!("{} {}", c.locus, c.name)).collect::<Vec<_>>().join(" + ");
            let extra = if info.is_empty() { String::new() } else { format!(" · {}", info.join("; ")) };
            format!("{who} · {label}{extra}")
        }
        None => String::new(),
    };
    let key = format!("{}|{}", model.unwrap_or(""), chains.iter().map(sequence).collect::<Vec<_>>().join("/"));
    let candidates = cands
        .iter()
        .map(|&j| {
            let x = &rs[j];
            Candidate { i: j, label: format!("{} · {} · {}", x.id, locus(x).unwrap_or(""), x.cdr3_aa.as_deref().unwrap_or("")) }
        })
        .collect();
    Some(Plan { candidates, partner, model, model_label: label, chains, warnings, description, key })
}

/// The chain's residues as one-letter codes (the model's input).
pub fn sequence(c: &ModelChain) -> String {
    c.residues.iter().map(|x| x.aa).collect()
}

/// Atom14 coordinates (x, y, z per atom slot, 14 slots per residue, NaN for absent atoms) → PDB.
/// `residue_atoms`: atom names per amino acid in slot order (from the model's metadata).
/// `numbered`: residue numbers from the antibody numbering with insertion codes, else 1..n.
/// B-factor 1.00 marks residues filled in from germline.
pub fn pdb(plan: &Plan, atoms: &[f32], residue_atoms: &HashMap<String, Vec<String>>, numbered: bool) -> String {
    let mut lines = vec![
        format!("REMARK   1 PREDICTED BY IMMUNEBUILDER ({}) IN RECEPTORVIEW", plan.model_label),
        "REMARK   1 SINGLE MODEL, NOT REFINED (NO ENERGY MINIMISATION). NOT AN EXPERIMENTAL STRUCTURE.".into(),
        "REMARK   1 B-FACTOR 1.00 = RESIDUE FILLED IN FROM GERMLINE, NOT PRESENT IN THE READ.".into(),
    ];
    let mut serial = 1;
    let mut res = 0;
    for c in &plan.chains {
        for (j, x) in c.residues.iter().enumerate() {
            let names = residue_atoms.get(&x.aa.to_string()).or_else(|| residue_atoms.get("A")).cloned().unwrap_or_default();
            let digits: String = x.pos.chars().take_while(|c| c.is_ascii_digit()).collect();
            let rest = &x.pos[digits.len()..];
            let ok = numbered && !digits.is_empty() && (rest.is_empty() || (rest.len() == 1 && rest.chars().all(|c| c.is_ascii_uppercase())));
            let (res_seq, icode) = if ok { (digits.parse::<usize>().unwrap_or(j + 1), rest.chars().next().unwrap_or(' ')) } else { (j + 1, ' ') };
            let mut seen = HashSet::new();
            for (a, name) in names.iter().enumerate() {
                // glycine lists "CA" twice (slot 3 stands in for CB): write each atom name once
                if !seen.insert(name) {
                    continue;
                }
                let o = (res * 14 + a) * 3;
                let Some(&[x_, y_, z_]) = atoms.get(o..o + 3).map(|s| <&[f32; 3]>::try_from(s).unwrap()) else { continue };
                if x_.is_nan() {
                    continue;
                }
                let atom_name = if name.len() < 4 { format!(" {name:<3}") } else { name.clone() };
                lines.push(format!(
                    "ATOM  {serial:>5} {atom_name} {} {}{res_seq:>4}{icode}   {x_:>8.3}{y_:>8.3}{z_:>8.3}{:>6}{:>6.2}          {:>2}",
                    x.three,
                    c.id,
                    "1.00",
                    if x.filled { 1.0 } else { 0.0 },
                    &name[..1]
                ));
                serial += 1;
            }
            res += 1;
        }
        let last = c.residues.last().map_or("UNK", |x| x.three);
        lines.push(format!("TER   {serial:>5}      {last} {}", c.id));
        serial += 1;
    }
    lines.push("END".into());
    lines.join("\n") + "\n"
}
