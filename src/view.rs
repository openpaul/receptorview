//! What the page shows, ready to draw: table rows and one sequence's detail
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
    /// the input's own call, when it differs from ours
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input: Option<String>,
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
    /// curation: status, the note, and what was changed by hand
    pub status: &'static str,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub note: String,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub edits: String,
}

fn call(r: &Annotation, seg: &str, h: &Option<GeneHit>) -> Option<Call> {
    let input = r.input_calls.iter().find(|c| c.segment == seg && c.agree != "same").map(|c| c.input.clone());
    h.as_ref().map(|h| Call { call: h.call.clone(), forced: h.forced, input })
}

pub fn row(r: &Annotation) -> Row {
    Row {
        id: r.id.clone(),
        cell_id: r.meta.get("cell_id").cloned(),
        clone_id: r.meta.get("clone_id").cloned(),
        locus: r.locus.clone().or(r.chain.clone()),
        v: call(r, "v", &r.v),
        d: call(r, "d", &r.d),
        j: call(r, "j", &r.j),
        c_call: r.c.as_ref().map(|c| c.call.clone()),
        isotype: r.isotype.clone(),
        cdr3_aa: r.cdr3_aa.clone(),
        productive: r.productive,
        error: r.error.clone(),
        // protein input: amino-acid changes
        v_shm: r.shm.as_ref().map(|s| if r.input_type == "aa" { s.v_aa_frequency } else { s.v_frequency }),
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
        status: r.curation.status.as_str(),
        note: r.curation.note.clone(),
        edits: r.edits.clone(),
    }
}

// ---------- detail ----------

/// One character cell of the alignment or numbering view.
#[derive(Debug, Default, Serialize)]
pub struct Cell {
    /// read position (into the annotated sequence) of a query base, for fixing it
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q: Option<usize>,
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
    /// end of the sequence ('5' or '3') of a germline-filled or cut base, for the end editor
    #[serde(skip_serializing_if = "Option::is_none")]
    pub e: Option<char>,
    /// index into AlignmentView.aa of this residue, for colouring by a per-residue score
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r: Option<usize>,
}

fn cell(t: impl Into<String>, c: impl Into<String>) -> Cell {
    Cell { q: None, t: t.into(), c: c.into(), ..Default::default() }
}

fn label(t: impl Into<String>, c: impl Into<String>) -> Cell {
    Cell { q: None, t: t.into(), c: c.into(), s: true, ..Default::default() }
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
    /// the protein shown (germline-filled residues included); Cell.r indexes it
    pub aa: String,
    /// per residue of `aa`: Kyte-Doolittle hydropathy and charge at pH 7, for colouring
    pub hydropathy: Vec<f64>,
    pub charge: Vec<f64>,
    pub vernier: bool,
    /// the scheme's name when its CDR3 and the IMGT CDR3 differ here (cells marked `cdr3-diff`)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cdr3_differs: Option<String>,
}

/// The chosen scheme's name, as the page writes it.
fn scheme_name(s: &str) -> String {
    match s {
        "aho" => "AHo".into(),
        "imgt" => "IMGT".into(),
        s => s[..1].to_uppercase() + &s[1..],
    }
}

/// Whether residue `k` (numbered-protein coordinates) is in the CDR3 of one definition only:
/// the chosen scheme's (`in_scheme`) or IMGT's (what is shown as CDR3 and exported). Returns
/// the tooltip for it.
fn cdr3_differs(r: &Annotation, k: i64, in_scheme: bool) -> Option<String> {
    let (a, b) = r.cdr3_imgt?;
    if r.scheme == "imgt" || k < 0 {
        return None;
    }
    let in_imgt = (a..b).contains(&(k as usize));
    let name = scheme_name(&r.scheme);
    (in_imgt != in_scheme).then(|| {
        if in_imgt {
            format!("In the IMGT CDR3 (the CDR3 shown and exported, as AIRR defines it), not in the {name} CDR3")
        } else {
            format!("In the {name} CDR3, not in the IMGT CDR3 (the CDR3 shown and exported, as AIRR defines it)")
        }
    })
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
    /// Phred score of the read base, when the input had quality (FASTQ, trace); not for fixed bases
    #[serde(skip_serializing_if = "Option::is_none")]
    pub quality: Option<u8>,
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
        numbered: if r.input_type == "aa" { numbered(r, per.max(10)) } else { None },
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
        quality: m.quality.filter(|&x| x != crate::quality::FIXED),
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
    } else if let (false, Some(ga)) = (nt, &r.germline_translation) {
        items.push(item("Germline-reverted", "", ga, "V and J residues replaced by the germline's; the rest kept"));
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
/// Protein input: the numbered sequence, `per` residues to a row.
fn numbered(r: &Annotation, per: usize) -> Option<AlignmentView> {
    if r.numbering.is_empty() {
        return None;
    }
    let by_aa: HashMap<usize, &Numbered> = r.numbering.iter().map(|n| (n.aa_index, n)).collect();
    let vern: HashSet<usize> = r.vernier.iter().copied().collect();
    let aa = r.aa.as_bytes();
    let scheme = r.scheme.to_uppercase();
    let mut differs = false;
    let blocks = (0..aa.len())
        .step_by(per)
        .map(|start| {
            let idx: Vec<usize> = (start..(start + per).min(aa.len())).collect();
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
                    if let Some(why) = n.and_then(|n| cdr3_differs(r, *k as i64, n.region == "cdr3")) {
                        c.c.push_str(" cdr3-diff");
                        c.h = format!("{} · {why}", c.h);
                        differs = true;
                    }
                    c.r = Some(*k);
                    c
                })
                .collect();
            vec![ViewRow { label: scheme.clone(), class: "pos", cells: pos }, ViewRow { label: "Sequence".into(), class: "", cells: seq }]
        })
        .collect();
    let aa_str = String::from_utf8_lossy(aa).into_owned();
    Some(AlignmentView {
        blocks,
        filled_5: 0,
        filled_3: 0,
        hydropathy: aa.iter().map(|&a| crate::props::kyte_doolittle(a)).collect(),
        charge: aa.iter().map(|&a| crate::props::charge(&[a], 7.0) - crate::props::charge(&[], 7.0)).collect(),
        aa: aa_str,
        vernier: !r.vernier.is_empty(),
        cdr3_differs: differs.then(|| scheme_name(&r.scheme)),
    })
}

/// One column of the alignment with everything needed to draw it.
struct Col {
    q: char,
    g: char,
    s: char,
    /// index into the read; -1 deletion, -2 germline-filled
    i: i64,
    filled: bool,
    /// index of this column's residue in the displayed protein (AlignmentView.aa)
    idx: i64,
    /// '5'/'3': germline-filled at that end, or a read base the user cut there
    end: Option<char>,
    cut: bool,
    /// residue index in the read's translation (may be outside it)
    k: i64,
    /// position in the codon, -1 outside the reading frame
    phase: i64,
    num: Option<Numbered>,
    region: Option<String>,
    aa: Option<char>,
    aa_filled: bool,
    /// quality of the read base (FASTQ, trace)
    qual: Option<u8>,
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
            // germline that stands in for cut read bases is drawn under those bases, not before them
            let cut5 = if c.added_5prime > 0 { c.cut_5.min(c.added_5prime) } else { 0 };
            let tail = nt.len().saturating_sub(c.added_5prime + read_len);
            let cut3 = if c.added_3prime > 0 { c.cut_3.min(tail) } else { 0 };
            let f5 = (0..c.added_5prime - cut5).map(|t| fill(t, 'V')).collect();
            let seg3 = if r.j.is_some() { 'J' } else { '3' };
            let f3 = (cut3..tail).map(|j| fill(c.added_5prime + read_len + j, seg3)).collect();
            let (t5, t3, a5) = (c.trimmed_5prime as i64, c.trimmed_3prime as i64, c.added_5prime as i64);
            let (n, len) = (seq_len as i64, nt.len() as i64);
            let (lo, hi) = (t5 - cut5 as i64, n - t3 + cut3 as i64);
            (f5, f3, Box::new(move |i: i64| (i >= lo && i < hi && i - t5 + a5 < len).then(|| (i - t5 + a5) as usize)))
        }
        None => (vec![], vec![], Box::new(|_| None)),
    };
    let (filled_5, filled_3) = (fill5.len(), fill3.len());
    let cut_at = |i: i64| -> Option<char> {
        let c = c5?;
        let i = usize::try_from(i).ok()?;
        if i >= c.read_from && i < c.read_from + c.cut_5 {
            Some('5')
        } else if i < c.read_to && i + c.cut_3 >= c.read_to {
            Some('3')
        } else {
            None
        }
    };

    // per-base quality of read bases (filled and deleted columns have none)
    let qual_at = |i: i64| -> Option<u8> { r.quality.as_ref()?.get(usize::try_from(i).ok()?).copied() };
    let low_q_cut = |end: char| c5.is_some_and(|c| if end == '5' { c.low_quality_5 > 0 } else { c.low_quality_3 > 0 });

    let mut last_q = -1i64;
    let mut cols: Vec<Col> = Vec::new();
    let sources = fill5
        .into_iter()
        .map(|(c, t)| (c, Some(t), Some('5')))
        .chain(r.alignment.iter().map(|c| (c.clone(), if c.i >= 0 { t_of(c.i) } else { None }, None)))
        .chain(fill3.into_iter().map(|(c, t)| (c, Some(t), Some('3'))));
    for (c, t, fill_end) in sources {
        let filled = fill_end.is_some();
        let cut_end = if filled { None } else { cut_at(c.i) };
        let (end, cut) = (fill_end.or(cut_end), cut_end.is_some());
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
                    end,
                    cut,
                    k: s as i64 - c5.aa_offset,
                    idx: s as i64,
                    phase: (t % 3) as i64,
                    num: n,
                    region,
                    aa: c5.aa.as_bytes().get(s).map(|&b| b as char),
                    aa_filled: c5.filled.get(s).copied().unwrap_or(false),
                    qual: qual_at(c.i),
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
                    end,
                    cut,
                    k,
                    idx: k,
                    phase: if inframe { (c.i - frame) % 3 } else { -1 },
                    num: if k >= 0 { num_by_aa.get(&(k as usize)).map(|n| (*n).clone()) } else { None },
                    region: region_nt,
                    aa: if k >= 0 { raa.get(k as usize).map(|&b| b as char) } else { None },
                    aa_filled: false,
                    qual: qual_at(c.i),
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
    let mut differs = false;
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
                    Some(x) => {
                        let mut c = Cell { q: None, t: if first { region_label(x).into() } else { String::new() }, c: format!("r-{x}"), s: first, ..Default::default() };
                        if let Some(why) = cdr3_differs(r, m.idx, x == "cdr3") {
                            c.c.push_str(" cdr3-diff");
                            c.h = why;
                            differs = true;
                        }
                        c
                    }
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
                c.r = (m.phase == 1 && m.idx >= 0).then(|| m.idx as usize);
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
                let mut q_cls = if m.filled {
                    "filled".to_string()
                } else if m.cut {
                    "cut".to_string()
                } else if let Some(x) = mutation {
                    format!("m-{}", if x.kind == '?' { 'R' } else { x.kind })
                } else if flank {
                    "dim".into()
                } else {
                    String::new()
                };
                let low = m.qual.is_some_and(|x| x < crate::quality::LOW);
                if low && !m.filled {
                    q_cls.push_str(" lowq");
                }
                let q_note = match m.qual {
                    Some(crate::quality::FIXED) => " · fixed by you".to_string(),
                    Some(x) => format!(" · Q{x}{}", if low { " (low quality)" } else { "" }),
                    None => String::new(),
                };
                let title = if m.filled {
                    "from germline: not in the read (completed sequence)".to_string()
                } else if m.cut {
                    let why = if m.end.is_some_and(low_q_cut) { "low-quality end" } else { "cut by you" };
                    format!("query {}{q_note} · {why}: not in the completed sequence", m.i + 1)
                } else if m.i >= 0 {
                    format!(
                        "query {}{}{q_note}",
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
                qnt.push(Cell { q: (m.i >= 0 && !m.filled).then_some(m.i as usize), t: m.q.to_string(), c: q_cls, h: title, s: false, e: m.end, r: None });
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
    let shown = c5.map_or_else(|| r.aa.clone(), |c| c.aa.clone());
    let b = shown.as_bytes();
    Some(AlignmentView {
        blocks,
        filled_5,
        filled_3,
        hydropathy: b.iter().map(|&a| crate::props::kyte_doolittle(a)).collect(),
        charge: b.iter().map(|&a| crate::props::charge(&[a], 7.0) - crate::props::charge(&[], 7.0)).collect(),
        aa: shown,
        vernier: !r.vernier.is_empty(),
        cdr3_differs: differs.then(|| scheme_name(&r.scheme)),
    })
}

/// Loci and the reference name, for the "reference lacks this locus" hint.
pub fn reference_loci() -> (Vec<String>, String) {
    let r = crate::refs::refs();
    let loci: BTreeMap<&str, ()> = r.alleles.iter().filter(|a| crate::refs::locus_on(&a.locus)).map(|a| (a.locus.as_str(), ())).collect();
    let off = crate::refs::loci_off();
    let name = if off.is_empty() { r.info.label() } else { format!("{}, with {} switched off", r.info.label(), off.join(", ")) };
    (loci.keys().map(|s| s.to_string()).collect(), name)
}
