//! What the page shows, ready to draw: table rows, cell/clone pairs, and one sequence's detail
//! (alignment blocks, region strip, hydropathy curve, mutation lists, sequence list).
//! The page only turns these into HTML.

use crate::annotate::{region_label, Annotation, Column, GeneHit, Mutation, Numbered};
use serde::Serialize;
use std::collections::{BTreeMap, HashMap, HashSet};

const HEAVY_LIKE: [&str; 3] = ["IGH", "TRB", "TRD"];
const ALL_LOCI: [&str; 7] = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"];

pub fn is_heavy_like(locus: Option<&str>) -> bool {
    locus.is_some_and(|l| HEAVY_LIKE.contains(&l))
}

// ---------- table ----------

#[derive(Debug, Serialize)]
pub struct Call {
    pub call: String,
    pub forced: bool,
}

/// One row of the results table (and what the pairs view needs).
#[derive(Debug, Serialize)]
pub struct Row {
    pub id: String,
    pub cell_id: Option<String>,
    pub clone_id: Option<String>,
    pub locus: Option<String>,
    pub v: Option<Call>,
    pub d: Option<Call>,
    pub j: Option<Call>,
    pub c_call: Option<String>,
    pub isotype: Option<String>,
    pub cdr3_aa: Option<String>,
    pub productive: Option<bool>,
    pub error: Option<String>,
    pub v_shm: Option<f64>,
    /// "+1 nt 5′" (germline added), "full", or null without a completed sequence
    pub completed: Option<String>,
}

fn call(h: &Option<GeneHit>) -> Option<Call> {
    h.as_ref().map(|h| Call { call: h.call.clone(), forced: h.forced })
}

pub fn row(r: &Annotation) -> Row {
    Row {
        id: r.id.clone(),
        cell_id: r.meta.get("cell_id").cloned(),
        clone_id: r.meta.get("clone_id").cloned(),
        locus: r.locus.clone().or(r.chain.clone()),
        v: call(&r.v),
        d: call(&r.d),
        j: call(&r.j),
        c_call: r.c.as_ref().map(|c| c.call.clone()),
        isotype: r.isotype.clone(),
        cdr3_aa: r.cdr3_aa.clone(),
        productive: r.productive,
        error: r.error.clone(),
        v_shm: r.shm.as_ref().map(|s| s.v_frequency),
        completed: r.completed.as_ref().map(|c| {
            let mut parts = Vec::new();
            if c.added_5prime > 0 {
                parts.push(format!("+{} nt 5′", c.added_5prime));
            }
            if c.added_3prime > 0 {
                parts.push(format!("+{} nt 3′", c.added_3prime));
            }
            if parts.is_empty() { "full".into() } else { parts.join(", ") }
        }),
    }
}

// ---------- pairs ----------

/// Chains of one cell (or clone): heavy/β/δ on the left, light/α/γ on the right.
#[derive(Debug, Serialize)]
pub struct PairGroup {
    pub key: String,
    /// clone ids of a cell's chains
    pub clones: Vec<String>,
    pub heavy: Vec<usize>,
    pub light: Vec<usize>,
    /// "no light/α/γ chain", "2 heavy/β/δ chains" …
    pub flags: Vec<String>,
}

pub fn pairs(rs: &[Annotation]) -> Vec<PairGroup> {
    let mut order: Vec<String> = Vec::new();
    let mut groups: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, r) in rs.iter().enumerate() {
        let key = match (r.meta.get("cell_id"), r.meta.get("clone_id")) {
            (Some(c), _) => format!("cell {c}"),
            (None, Some(c)) => format!("clone {c}"),
            _ => continue,
        };
        if !groups.contains_key(&key) {
            order.push(key.clone());
        }
        groups.entry(key).or_default().push(i);
    }
    order
        .into_iter()
        .map(|key| {
            let idx = &groups[&key];
            let (heavy, light): (Vec<usize>, Vec<usize>) = idx.iter().partition(|&&i| is_heavy_like(rs[i].locus.as_deref()));
            let mut flags = Vec::new();
            if heavy.is_empty() {
                flags.push("no heavy/β/δ chain".to_string());
            }
            if light.is_empty() {
                flags.push("no light/α/γ chain".to_string());
            }
            if heavy.len() > 1 {
                flags.push(format!("{} heavy/β/δ chains", heavy.len()));
            }
            if light.len() > 1 {
                flags.push(format!("{} light/α/γ chains", light.len()));
            }
            let mut clones: Vec<String> = Vec::new();
            if key.starts_with("cell") {
                for &i in idx {
                    if let Some(c) = rs[i].meta.get("clone_id") {
                        if !clones.contains(c) {
                            clones.push(c.clone());
                        }
                    }
                }
            }
            PairGroup { key, clones, heavy, light, flags }
        })
        .collect()
}

// ---------- detail ----------

/// One character cell of the alignment or numbering view.
#[derive(Debug, Default, Serialize)]
pub struct Cell {
    /// text
    #[serde(skip_serializing_if = "String::is_empty")]
    pub t: String,
    /// CSS classes
    #[serde(skip_serializing_if = "String::is_empty")]
    pub c: String,
    /// tooltip
    #[serde(skip_serializing_if = "String::is_empty")]
    pub h: String,
    /// a label in small type that may run over the following blank cells
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub s: bool,
}

fn cell(t: impl Into<String>, c: impl Into<String>) -> Cell {
    Cell { t: t.into(), c: c.into(), ..Default::default() }
}

fn label(t: impl Into<String>, c: impl Into<String>) -> Cell {
    Cell { t: t.into(), c: c.into(), s: true, ..Default::default() }
}

#[derive(Debug, Serialize)]
pub struct ViewRow {
    pub label: String,
    /// row class: pos, reg, generow or ""
    pub class: &'static str,
    pub cells: Vec<Cell>,
}

#[derive(Debug, Serialize)]
pub struct AlignmentView {
    pub blocks: Vec<Vec<ViewRow>>,
    /// germline nucleotides added before / after the read
    pub filled_5: usize,
    pub filled_3: usize,
    pub vernier: bool,
}

#[derive(Debug, Serialize)]
pub struct StripPart {
    pub name: String,
    pub label: &'static str,
    /// residues in the full domain and how many of them are in the read
    pub n: usize,
    pub read: usize,
    pub aa: String,
}

#[derive(Debug, Serialize)]
pub struct Hydro {
    pub window: usize,
    /// smoothed Kyte–Doolittle values, one per residue
    pub values: Vec<f64>,
    /// CDR bands, as residue ranges into `values`
    pub bands: Vec<Band>,
}

#[derive(Debug, Serialize)]
pub struct Band {
    pub name: String,
    pub label: &'static str,
    pub start: usize,
    pub end: usize,
}

#[derive(Debug, Serialize)]
pub struct AaChange {
    pub label: String,
    pub region: &'static str,
    pub cdr: bool,
}

#[derive(Debug, Serialize)]
pub struct MutationRow {
    pub segment: char,
    pub g_pos: String,
    pub change: String,
    pub kind: &'static str,
    pub region: &'static str,
    pub position: String,
    pub aa: String,
}

#[derive(Debug, Serialize)]
pub struct LiabilityRow {
    pub kind: String,
    pub motif: String,
    pub position: String,
    pub region: &'static str,
    pub severity: String,
}

/// A sequence in the sequences card, with what the copy buttons copy.
#[derive(Debug, Serialize)]
pub struct SeqItem {
    pub label: String,
    pub nt: String,
    pub aa: String,
    pub note: String,
    /// per residue of `aa`: from germline, not the read (completed sequence only)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub filled: Option<Vec<bool>>,
}

#[derive(Debug, Serialize)]
pub struct Detail<'a> {
    pub r: &'a Annotation,
    /// added to the error, e.g. which loci the reference lacks
    pub hint: Option<String>,
    pub alignment: Option<AlignmentView>,
    pub numbered: Option<AlignmentView>,
    pub strip: Vec<StripPart>,
    pub hydro: Option<Hydro>,
    pub aa_changes: Vec<AaChange>,
    pub vernier_changed: Vec<String>,
    pub mutations: Vec<MutationRow>,
    pub liabilities: Vec<LiabilityRow>,
    pub sequences: Vec<SeqItem>,
    pub structure: Option<crate::structure::Plan>,
}

/// `per`: alignment columns per block (60 or 120, by page width).
pub fn detail<'a>(r: &'a Annotation, per: usize, reference_loci: &[String], reference_name: &str) -> Detail<'a> {
    let hint = r.error.as_deref().filter(|e| e.starts_with("No V gene")).and_then(|_| {
        let missing = ALL_LOCI.iter().any(|l| !reference_loci.iter().any(|x| x == l));
        missing.then(|| format!("The reference in use ({reference_name}) only has {} genes.", reference_loci.join(", ")))
    });
    let label_of = |m: &crate::annotate::AaMutation| format!("{}{}{}", m.from, if m.position.is_empty() { (m.aa_index + 1).to_string() } else { m.position.clone() }, m.to);
    let vset: HashSet<usize> = r.vernier.iter().copied().collect();
    Detail {
        r,
        hint,
        alignment: if r.input_type == "nt" && r.error.is_none() { alignment(r, per.max(10)) } else { None },
        numbered: if r.input_type == "aa" { numbered(r) } else { None },
        strip: strip(r),
        hydro: hydro(r),
        aa_changes: r
            .aa_mutations
            .iter()
            .map(|m| AaChange { label: label_of(m), region: region_label(&m.region), cdr: m.region.starts_with("cdr") })
            .collect(),
        vernier_changed: r.aa_mutations.iter().filter(|m| vset.contains(&m.aa_index)).map(label_of).collect(),
        mutations: r.mutations.iter().map(mutation_row).collect(),
        liabilities: r
            .liabilities
            .iter()
            .map(|l| LiabilityRow {
                kind: l.kind.to_string(),
                motif: l.motif.clone(),
                position: if l.position.is_empty() { (l.start + 1).to_string() } else { l.position.clone() },
                region: region_label(&l.region),
                severity: l.severity.to_string(),
            })
            .collect(),
        sequences: sequences(r),
        structure: None,
    }
}

fn mutation_row(m: &Mutation) -> MutationRow {
    MutationRow {
        segment: m.segment,
        g_pos: if m.g_pos > 0 { m.g_pos.to_string() } else { String::new() },
        change: format!("{}>{}", m.from, m.to),
        kind: match m.kind {
            'R' => "replacement",
            'S' => "silent",
            'I' => "insertion",
            'D' => "deletion",
            _ => "?",
        },
        region: region_label(&m.region),
        position: m.position.clone(),
        aa: m.aa_change.clone(),
    }
}

fn sequences(r: &Annotation) -> Vec<SeqItem> {
    let nt = r.input_type == "nt";
    let mut items = Vec::new();
    let item = |label: &str, nt: &str, aa: &str, note: &str| SeqItem { label: label.into(), nt: nt.into(), aa: aa.into(), note: note.into(), filled: None };
    if let Some(c) = &r.completed {
        let note = if c.notes.is_empty() { "nothing missing: the read covers the full V(D)J".to_string() } else { c.notes.join("; ") };
        let mut it = item("Completed V(D)J", &c.nt, &c.aa, &note);
        if c.filled.iter().any(|&f| f) {
            it.filled = Some(c.filled.clone());
        }
        items.push(it);
    }
    if let (Some(g), Some(ga)) = (&r.germline_nt, &r.germline_translation) {
        items.push(item("Germline-reverted", g, ga, "V/D/J replaced by germline; N/P nucleotides kept from the read"));
    }
    for g in &r.regions {
        items.push(item(region_label(&g.name), if nt { &g.nt } else { "" }, &g.aa, if g.partial { "only partly in the read" } else { "" }));
    }
    if let Some(j) = &r.junction {
        items.push(item("Junction", j, r.junction_aa.as_deref().unwrap_or(""), ""));
    }
    if nt {
        let label = if r.rev_comp { "Read (reverse complemented)" } else { "Read" };
        items.push(item(label, &r.sequence, &r.aa, &format!("translated in frame {}", r.frame + 1)));
    } else {
        items.push(item("Input protein", "", &r.sequence, ""));
    }
    items
}

/// The whole domain from the completed sequence; how much of each region the read covers.
fn strip(r: &Annotation) -> Vec<StripPart> {
    if r.regions.is_empty() {
        return vec![];
    }
    match r.completed.as_ref().filter(|c| !c.numbering.is_empty()) {
        Some(c) => {
            let mut parts: Vec<StripPart> = Vec::new();
            let aa = c.aa.as_bytes();
            for n in c.numbering.iter().filter(|n| !n.region.is_empty()) {
                if parts.last().is_none_or(|p| p.name != n.region) {
                    parts.push(StripPart { name: n.region.clone(), label: region_label(&n.region), n: 0, read: 0, aa: String::new() });
                }
                let p = parts.last_mut().unwrap();
                p.n += 1;
                p.aa.push(aa.get(n.aa_index).map_or('X', |&b| b as char));
                if !c.filled.get(n.aa_index).copied().unwrap_or(true) {
                    p.read += 1;
                }
            }
            parts
        }
        None => r
            .regions
            .iter()
            .map(|x| StripPart { name: x.name.clone(), label: region_label(&x.name), n: x.aa.len(), read: x.aa.len(), aa: x.aa.clone() })
            .collect(),
    }
}

fn hydro(r: &Annotation) -> Option<Hydro> {
    let h = &r.properties.as_ref()?.hydropathy;
    if h.len() < 10 {
        return None;
    }
    let window = 7;
    let half = window / 2;
    let values = (0..h.len())
        .map(|i| {
            let (a, b) = (i.saturating_sub(half), (i + half + 1).min(h.len()));
            h[a..b].iter().sum::<f64>() / (b - a) as f64
        })
        .collect();
    let offset = r.regions.first().map_or(0, |g| g.aa_start);
    let bands = r
        .regions
        .iter()
        .filter(|g| g.name.starts_with("cdr"))
        .map(|g| Band { name: g.name.clone(), label: region_label(&g.name), start: g.aa_start - offset, end: g.aa_end - offset })
        .collect();
    Some(Hydro { window, values, bands })
}

/// Numbering positions are labelled every 5, at insertions and at 1, when there is room.
fn labelled(pos: &str) -> bool {
    pos.ends_with(|c: char| c.is_ascii_uppercase()) || pos == "1" || pos.parse::<u32>().is_ok_and(|n| n % 5 == 0)
}

/// Protein input: the numbered sequence in rows of 60.
fn numbered(r: &Annotation) -> Option<AlignmentView> {
    if r.numbering.is_empty() {
        return None;
    }
    let by_aa: HashMap<usize, &Numbered> = r.numbering.iter().map(|n| (n.aa_index, n)).collect();
    let vern: HashSet<usize> = r.vernier.iter().copied().collect();
    let aa = r.aa.as_bytes();
    let scheme = r.scheme.to_uppercase();
    let blocks = (0..aa.len())
        .step_by(60)
        .map(|start| {
            let idx: Vec<usize> = (start..(start + 60).min(aa.len())).collect();
            let mut free = 0;
            let pos = idx
                .iter()
                .enumerate()
                .map(|(j, k)| match by_aa.get(k) {
                    Some(n) if j >= free && n.position != "1" && labelled(&n.position) => {
                        free = j + n.position.len() + 1;
                        cell(n.position.clone(), "")
                    }
                    _ => Cell::default(),
                })
                .collect();
            let seq = idx
                .iter()
                .map(|k| {
                    let n = by_aa.get(k);
                    let mut c = cell((aa[*k] as char).to_string(), n.map_or("dim".to_string(), |n| format!("r-{}", n.region)));
                    if vern.contains(k) {
                        c.c.push_str(" vernier");
                    }
                    c.h = format!("{}{}", n.map_or("", |n| n.position.as_str()), if vern.contains(k) { " · Vernier residue" } else { "" });
                    c
                })
                .collect();
            vec![ViewRow { label: scheme.clone(), class: "pos", cells: pos }, ViewRow { label: "Sequence".into(), class: "", cells: seq }]
        })
        .collect();
    Some(AlignmentView { blocks, filled_5: 0, filled_3: 0, vernier: !r.vernier.is_empty() })
}

/// One column of the alignment with everything needed to draw it.
struct Col {
    q: char,
    g: char,
    s: char,
    /// index into the read; -1 deletion, -2 germline-filled
    i: i64,
    filled: bool,
    /// residue index in the read's translation (may be outside it)
    k: i64,
    /// position in the codon, -1 outside the reading frame
    phase: i64,
    num: Option<Numbered>,
    region: Option<String>,
    aa: Option<char>,
    aa_filled: bool,
}

/// Nucleotide read: codon-aligned read and germline, with regions, numbering and gene track.
/// Bases the read lacks are added from the completed sequence as faded columns, so the
/// numbering starts at the domain's first residue.
fn alignment(r: &Annotation, per: usize) -> Option<AlignmentView> {
    if r.alignment.is_empty() {
        return None;
    }
    let frame = r.frame as i64;
    let raa = r.aa.as_bytes();
    let num_by_aa: HashMap<usize, &Numbered> = r.numbering.iter().map(|n| (n.aa_index, n)).collect();
    let mut_by_q: HashMap<i64, &Mutation> = r.mutations.iter().filter(|m| m.q_pos >= 0).map(|m| (m.q_pos, m)).collect();
    let vernier: HashSet<usize> = r.vernier.iter().copied().collect();
    let region_at_nt = |i: i64| r.regions.iter().find(|x| i >= x.nt_start as i64 && i < x.nt_end as i64).map(|x| x.name.clone());

    // completed-sequence coordinates for every column, including bases filled from germline
    let c5 = r.completed.as_ref().filter(|c| !c.numbering.is_empty());
    let c_num: HashMap<usize, &Numbered> = c5.map(|c| c.numbering.iter().map(|n| (n.aa_index, n)).collect()).unwrap_or_default();
    let seq_len = r.sequence.len();
    let (fill5, fill3, t_of): (Vec<(Column, usize)>, Vec<(Column, usize)>, Box<dyn Fn(i64) -> Option<usize>>) = match c5 {
        Some(c) => {
            let nt = c.nt.as_bytes();
            let read_len = seq_len.saturating_sub(c.trimmed_5prime + c.trimmed_3prime);
            let fill = |t: usize, s: char| (Column { q: (nt[t] as char).to_ascii_lowercase(), g: nt[t] as char, s, i: -2 }, t);
            let f5 = (0..c.added_5prime).map(|t| fill(t, 'V')).collect();
            let tail = nt.len().saturating_sub(c.added_5prime + read_len);
            let seg3 = if r.j.is_some() { 'J' } else { '3' };
            let f3 = (0..tail).map(|j| fill(c.added_5prime + read_len + j, seg3)).collect();
            let (t5, t3, a5) = (c.trimmed_5prime as i64, c.trimmed_3prime as i64, c.added_5prime as i64);
            let n = seq_len as i64;
            (f5, f3, Box::new(move |i: i64| (i >= t5 && i < n - t3).then(|| (i - t5 + a5) as usize)))
        }
        None => (vec![], vec![], Box::new(|_| None)),
    };
    let (filled_5, filled_3) = (fill5.len(), fill3.len());

    let mut last_q = -1i64;
    let mut cols: Vec<Col> = Vec::new();
    let sources = fill5
        .into_iter()
        .map(|(c, t)| (c, Some(t), true))
        .chain(r.alignment.iter().map(|c| (c.clone(), if c.i >= 0 { t_of(c.i) } else { None }, false)))
        .chain(fill3.into_iter().map(|(c, t)| (c, Some(t), true)));
    for (c, t, filled) in sources {
        let qi = if c.i >= 0 { c.i } else { last_q };
        if c.i >= 0 {
            last_q = c.i;
        }
        let region_nt = if qi >= 0 { region_at_nt(qi) } else { None };
        let col = match (t, c5) {
            (Some(t), Some(c5)) => {
                let s = t / 3;
                let n = c_num.get(&s).map(|n| (*n).clone());
                let region = n.as_ref().map(|n| n.region.clone()).filter(|x| !x.is_empty()).or(region_nt);
                Col {
                    q: c.q,
                    g: c.g,
                    s: c.s,
                    i: c.i,
                    filled,
                    k: s as i64 - c5.aa_offset,
                    phase: (t % 3) as i64,
                    num: n,
                    region,
                    aa: c5.aa.as_bytes().get(s).map(|&b| b as char),
                    aa_filled: c5.filled.get(s).copied().unwrap_or(false),
                }
            }
            _ => {
                let inframe = c.i >= frame;
                let k = if inframe { (c.i - frame) / 3 } else { -1 };
                Col {
                    q: c.q,
                    g: c.g,
                    s: c.s,
                    i: c.i,
                    filled,
                    k,
                    phase: if inframe { (c.i - frame) % 3 } else { -1 },
                    num: if k >= 0 { num_by_aa.get(&(k as usize)).map(|n| (*n).clone()) } else { None },
                    region: region_nt,
                    aa: if k >= 0 { raa.get(k as usize).map(|&b| b as char) } else { None },
                    aa_filled: false,
                }
            }
        };
        cols.push(col);
    }

    let gene_name = |s: char| -> String {
        let h = match s {
            'V' => &r.v,
            'D' => &r.d,
            'J' => &r.j,
            'C' => &r.c,
            'A' => return "adapter".into(),
            'N' => return "N".into(),
            '5' => return "5′".into(),
            '3' => return "3′".into(),
            _ => return s.to_string(),
        };
        h.as_ref().map_or(s.to_string(), |h| h.call.clone())
    };
    let scheme = r.scheme.to_uppercase();
    let mut prev_seg: Option<char> = None;
    let mut prev_region: Option<String> = None;
    let blocks = cols
        .chunks(per)
        .map(|blk| {
            let (mut pos, mut reg, mut qaa, mut qnt, mut gnt, mut gaa, mut gene) = (vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
            let mut pos_free = 0;
            let mut skip = 0usize;
            for (j, m) in blk.iter().enumerate() {
                // numbering, at codon starts
                match m.num.as_ref().filter(|_| m.phase == 0) {
                    Some(n) if j >= pos_free && labelled(&n.position) => {
                        pos.push(label(n.position.clone(), ""));
                        pos_free = j + n.position.len() + 1;
                    }
                    _ => pos.push(Cell::default()),
                }
                // region
                let first = m.region.is_some() && m.region != prev_region;
                reg.push(match &m.region {
                    Some(x) => Cell { t: if first { region_label(x).into() } else { String::new() }, c: format!("r-{x}"), s: first, ..Default::default() },
                    None => Cell::default(),
                });
                prev_region = m.region.clone();
                // amino acids, at codon middles
                let q_aa = if m.phase == 1 { m.aa } else { None };
                let in_read = m.k >= 0 && (m.k as usize) < raa.len() && !m.aa_filled;
                let g_aa = if m.phase != 1 {
                    None
                } else if in_read {
                    r.germline_aa.get(m.k as usize).copied().flatten()
                } else if m.aa_filled {
                    q_aa
                } else {
                    None
                };
                let aa_mut = matches!((q_aa, g_aa), (Some(a), Some(b)) if a != b);
                let is_v = q_aa.is_some() && in_read && vernier.contains(&(m.k as usize));
                let mut c = cell(q_aa.map_or(String::new(), |a| a.to_string()), "");
                if let Some(a) = q_aa {
                    let mut cls = vec![];
                    if a == '*' {
                        cls.push("stop");
                    } else if aa_mut {
                        cls.push("aa-mut");
                    }
                    if is_v {
                        cls.push("vernier");
                    }
                    if m.aa_filled {
                        cls.push("filled");
                    }
                    c.c = cls.join(" ");
                    c.h = format!(
                        "{} {a}{}{}",
                        m.num.as_ref().map_or("", |n| n.position.as_str()),
                        if is_v { " · Vernier residue" } else { "" },
                        if m.aa_filled { " · from germline, not in the read" } else { "" }
                    );
                }
                qaa.push(c);
                gaa.push(cell(
                    match g_aa {
                        Some(g) if aa_mut => g.to_string(),
                        Some(_) => "·".into(),
                        None => String::new(),
                    },
                    "dim",
                ));
                // nucleotides
                let mutation = if m.i >= 0 { mut_by_q.get(&m.i) } else { None };
                let flank = matches!(m.s, '5' | '3' | 'A');
                let q_cls = if m.filled {
                    "filled".to_string()
                } else if let Some(x) = mutation {
                    format!("m-{}", if x.kind == '?' { 'R' } else { x.kind })
                } else if flank {
                    "dim".into()
                } else {
                    String::new()
                };
                let title = if m.filled {
                    "from germline: not in the read (completed sequence)".to_string()
                } else if m.i >= 0 {
                    format!(
                        "query {}{}",
                        m.i + 1,
                        mutation.map_or(String::new(), |x| format!(
                            " · {}>{} ({}){}",
                            x.from,
                            x.to,
                            x.kind,
                            if x.aa_change.is_empty() { String::new() } else { format!(" {}", x.aa_change) }
                        ))
                    )
                } else {
                    "deletion".into()
                };
                qnt.push(Cell { t: m.q.to_string(), c: q_cls, h: title, s: false });
                let g = if m.g == ' ' {
                    String::new()
                } else if m.g == m.q && !m.filled {
                    ".".into()
                } else {
                    m.g.to_string()
                };
                gnt.push(cell(g, if m.g == m.q { "dim" } else { "" }));
                // gene track: a label where the segment changes, a line elsewhere
                let seg = m.s;
                if Some(seg) != prev_seg {
                    let name = gene_name(seg);
                    skip = (name.chars().count() as f64 * 0.85).ceil() as usize;
                    gene.push(label(name, format!("s-{seg}")));
                } else if skip > 0 {
                    skip -= 1;
                    gene.push(Cell::default());
                } else {
                    let t = match seg {
                        'N' => "·",
                        '5' | '3' => "",
                        'A' => "┄",
                        _ => "─",
                    };
                    gene.push(cell(t, format!("s-{seg}")));
                }
                prev_seg = Some(seg);
            }
            vec![
                ViewRow { label: scheme.clone(), class: "pos", cells: pos },
                ViewRow { label: "Region".into(), class: "reg", cells: reg },
                ViewRow { label: "Query aa".into(), class: "", cells: qaa },
                ViewRow { label: "Query nt".into(), class: "", cells: qnt },
                ViewRow { label: "Germline nt".into(), class: "", cells: gnt },
                ViewRow { label: "Germline aa".into(), class: "", cells: gaa },
                ViewRow { label: "Gene".into(), class: "generow", cells: gene },
            ]
        })
        .collect();
    Some(AlignmentView { blocks, filled_5, filled_3, vernier: !r.vernier.is_empty() })
}

/// Loci and the reference name, for the "reference lacks this locus" hint.
pub fn reference_loci() -> (Vec<String>, String) {
    let r = crate::refs::refs();
    let loci: BTreeMap<&str, ()> = r.alleles.iter().map(|a| (a.locus.as_str(), ())).collect();
    (loci.keys().map(|s| s.to_string()).collect(), r.info.name.clone())
}
