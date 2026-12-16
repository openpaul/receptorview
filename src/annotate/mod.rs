//! The annotation pipeline: orientation, V(D)J assignment, alignment, numbering, mutations.

mod assign;
mod calls;
pub use calls::forget as forget_gene_calls;
pub use numbering::forget as forget_numbering;
mod complete;
mod mutations;
mod numbering;

use crate::align::Aln;
use crate::props::{Liability, Properties};
use crate::refs::refs;
use crate::seq::{clean, translate, Kind};
use complete::{complete, isotype};
use numbering::{chain_of, finish_numbering, ALL_CHAINS};
use immunum::{Chain, Scheme};
use serde::Serialize;
use std::collections::BTreeMap;

pub use numbering::region_label;

/// Below this many aligned V nucleotides, similar V genes cannot be told apart reliably.
const SHORT_V: usize = 60;
const MIN_J_SCORE: i32 = 35;
/// A short V hit that stands on its own
const SOLID_V_LEN: usize = 40;
const SOLID_V_IDENTITY: f64 = 0.9;
/// A J hit that can vouch for a short V hit
const SOLID_J_LEN: usize = 18;
const SOLID_J_IDENTITY: f64 = 0.8;
pub(crate) const NO_V: &str = "No V gene found. The sequence needs to cover part of a V gene (about 40 nt or more, or less with the J gene after it).";
/// At least ~12 matching nt of constant gene, starting near its 5' end
const MIN_C_SCORE: i32 = 55;
const MIN_C_LEN: usize = 12;
const MIN_D_MATCHES: usize = 5;

#[derive(Debug, Clone, Serialize)]
pub struct GeneHit {
    pub call: String,
    /// Alleles with the same best score (including `call`)
    pub ties: Vec<String>,
    pub score: i32,
    pub identity: f64,
    /// 0-based, end-exclusive, query coordinates (oriented sequence)
    pub q_start: usize,
    pub q_end: usize,
    /// 0-based, end-exclusive, germline coordinates
    pub g_start: usize,
    pub g_end: usize,
    pub germline_length: usize,
    pub functional: Option<bool>,
    /// The user chose this allele instead of the best hit
    pub forced: bool,
    /// Best-scoring alleles for this segment (for choosing another germline)
    pub alternatives: Vec<Alternative>,
    #[serde(skip)]
    pub aln: Option<Aln>,
    #[serde(skip)]
    pub allele: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct Alternative {
    pub call: String,
    pub score: i32,
    pub identity: f64,
    /// aligned length in nt
    pub length: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct Column {
    /// query base or '-'
    pub q: char,
    /// germline base, '-' (gap) or ' ' (no germline: flank or N nucleotides)
    pub g: char,
    /// '5', 'V', 'N', 'D', 'J', '3'
    pub s: char,
    /// index into the oriented query, -1 for a deletion
    pub i: i64,
}

#[derive(Debug, Clone, Serialize)]
pub struct RegionSpan {
    pub name: String,
    /// residue range in `aa` (0-based, end-exclusive)
    pub aa_start: usize,
    pub aa_end: usize,
    /// nucleotide range in `sequence`
    pub nt_start: usize,
    pub nt_end: usize,
    pub aa: String,
    pub nt: String,
    /// The read covers only part of this region
    pub partial: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct Mutation {
    pub segment: char,
    /// index into the oriented query (-1 for deletions)
    pub q_pos: i64,
    /// 1-based germline position
    pub g_pos: usize,
    pub from: char,
    pub to: char,
    /// 'R' replacement, 'S' silent, 'I' insertion, 'D' deletion, '?' undetermined
    pub kind: char,
    pub region: String,
    pub position: String,
    pub aa_change: String,
    /// quality of the read base (FASTQ, Sanger trace); `quality::FIXED` for a base fixed by hand
    #[serde(skip_serializing_if = "Option::is_none")]
    pub quality: Option<u8>,
}

#[derive(Debug, Clone, Serialize)]
pub struct AaMutation {
    pub aa_index: usize,
    pub position: String,
    pub region: String,
    pub from: char,
    pub to: char,
}

#[derive(Debug, Clone, Serialize, Default)]
pub struct Shm {
    pub v_mutations: usize,
    pub v_aligned: usize,
    pub v_frequency: f64,
    pub v_aa_mutations: usize,
    pub v_aa_aligned: usize,
    pub v_aa_frequency: f64,
    pub r_cdr: usize,
    pub s_cdr: usize,
    pub r_fr: usize,
    pub s_fr: usize,
    pub insertions: usize,
    pub deletions: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct Numbered {
    pub aa_index: usize,
    pub position: String,
    pub region: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct Completion {
    pub nt: String,
    pub aa: String,
    pub added_5prime: usize,
    pub added_3prime: usize,
    pub trimmed_5prime: usize,
    pub trimmed_3prime: usize,
    /// The read part before the user's cuts (read coordinates, end-exclusive)
    pub read_from: usize,
    pub read_to: usize,
    /// Read bases cut at each end, by the user or for low quality (as applied: at least 30 nt stay)
    pub cut_5: usize,
    pub cut_3: usize,
    /// Of those, cut for low quality (all of the end's cut, or 0 when the user's cut is longer)
    pub low_quality_5: usize,
    pub low_quality_3: usize,
    /// Per residue of `aa`: filled in from germline (true) or present in the read (false)
    pub filled: Vec<bool>,
    /// The numbered variable domain within `aa` (end-exclusive)
    pub domain_start: usize,
    pub domain_end: usize,
    /// Index in `aa` of the read's first translated residue (`Annotation.aa[0]`); may be negative
    pub aa_offset: i64,
    /// Numbering of `aa` (indices into `aa`), including germline-filled residues
    pub numbering: Vec<Numbered>,
    pub notes: Vec<String>,
}

/// A call the input already had (an AIRR file's v_call …) next to ours. We keep our calls:
/// mutations, CDRs and numbering need our alignment to the germline.
#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct InputCall {
    /// "v", "d", "j"
    pub segment: &'static str,
    pub input: String,
    /// our call; empty if we found none
    pub ours: String,
    /// "same": the input names one of our equally good alleles; "allele": same gene, another
    /// allele; "gene": another gene or another naming; "none": we found no gene
    pub agree: &'static str,
}

/// Compare the input's calls (meta `input_v_call` …, comma-separated) with ours.
pub fn input_calls(a: &Annotation) -> Vec<InputCall> {
    let gene = |s: &str| s.split('*').next().unwrap_or(s).trim().to_string();
    [("v", &a.v), ("d", &a.d), ("j", &a.j)]
        .into_iter()
        .filter_map(|(seg, hit)| {
            let input = a.meta.get(&format!("input_{seg}_call"))?.trim().to_string();
            if input.is_empty() {
                return None;
            }
            let theirs: Vec<&str> = input.split(',').map(str::trim).filter(|x| !x.is_empty()).collect();
            let agree = match hit {
                None => "none",
                Some(h) => {
                    let ours: Vec<&str> = std::iter::once(h.call.as_str()).chain(h.ties.iter().map(String::as_str)).collect();
                    if theirs.iter().any(|t| ours.contains(t)) {
                        "same"
                    } else if theirs.iter().any(|t| ours.iter().any(|o| gene(o) == gene(t))) {
                        "allele"
                    } else {
                        "gene"
                    }
                }
            };
            Some(InputCall { segment: seg, input, ours: hit.as_ref().map(|h| h.call.clone()).unwrap_or_default(), agree })
        })
        .collect()
}

#[derive(Debug, Clone, Serialize, Default)]
pub struct Annotation {
    pub id: String,
    /// Extra columns from the input: cell_id, clone_id, sample, input_locus
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub meta: BTreeMap<String, String>,
    /// Name of the germline reference set used, with its version ("Human 20260527")
    pub reference: String,
    /// The input's own V/D/J calls compared with ours (AIRR input)
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub input_calls: Vec<InputCall>,
    /// The user's curation of this chain, and its changes in one line
    #[serde(skip_serializing_if = "crate::curation::Curation::is_empty")]
    pub curation: crate::curation::Curation,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub edits: String,
    /// the user's choices for the ends of the completed sequence
    #[serde(skip_serializing_if = "Ends::is_auto")]
    pub ends: Ends,
    /// the read as it was input, when bases were fixed
    #[serde(skip_serializing_if = "Option::is_none")]
    pub original_sequence: Option<String>,
    /// Phred score per base of `sequence` (oriented like it); `quality::FIXED` for bases fixed
    /// by hand
    #[serde(skip)]
    pub quality: Option<Vec<u8>>,
    /// the input had per-base quality (the page offers to keep or leave out low-quality ends)
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub has_quality: bool,
    pub input_type: String,
    pub sequence: String,
    pub rev_comp: bool,
    pub locus: Option<String>,
    pub chain: Option<String>,
    pub v: Option<GeneHit>,
    pub d: Option<GeneHit>,
    pub j: Option<GeneHit>,
    /// Constant gene the read runs into after J
    pub c: Option<GeneHit>,
    /// Adapters, primers and poly-A/T found outside the V(D)J(C)
    pub adapters: Vec<crate::adapters::AdapterHit>,
    /// Isotype / constant region from `c` (IgG1, IgA2, κ, λ, TRBC1 …), "IgG (IgG1/IgG3)" if unresolved
    pub isotype: Option<String>,
    /// nt offset of the first codon in `sequence`
    pub frame: usize,
    pub aa: String,
    pub productive: Option<bool>,
    pub vj_in_frame: Option<bool>,
    pub stop_codon: Option<bool>,
    pub conserved_cys: Option<bool>,
    pub conserved_trp_phe: Option<bool>,
    pub scheme: String,
    pub numbering: Vec<Numbered>,
    pub numbering_confidence: Option<f32>,
    pub regions: Vec<RegionSpan>,
    pub junction: Option<String>,
    pub junction_aa: Option<String>,
    /// Junction residues taken from the germline because the read does not cover them
    pub junction_filled: usize,
    pub cdr3: Option<String>,
    pub cdr3_aa: Option<String>,
    /// The IMGT CDR3 as residues `start..end` of the numbered protein (the germline-completed
    /// one when `completed` has a numbering, else the read): for marking in the alignment
    /// where the chosen scheme's CDR3 differs from it.
    #[serde(skip)]
    pub cdr3_imgt: Option<(usize, usize)>,
    /// The junction as bases `start..end` of `sequence`, when the read holds all of it (also
    /// out of frame): where the IMGT CDR3 starts and ends in the exported regions.
    #[serde(skip)]
    pub junction_q: Option<(usize, usize)>,
    /// The regions by IMGT when another scheme is chosen (`regions` follows the scheme), for
    /// exporting IMGT regions.
    #[serde(skip)]
    pub regions_imgt: Vec<RegionSpan>,
    pub alignment: Vec<Column>,
    pub germline_aa: Vec<Option<char>>,
    pub mutations: Vec<Mutation>,
    pub aa_mutations: Vec<AaMutation>,
    pub shm: Option<Shm>,
    pub germline_nt: Option<String>,
    pub germline_translation: Option<String>,
    pub completed: Option<Completion>,
    pub properties: Option<Properties>,
    pub liabilities: Vec<Liability>,
    /// Residue indices (into `aa`) of Vernier-zone positions (antibodies only)
    pub vernier: Vec<usize>,
    pub notes: Vec<String>,
    pub error: Option<String>,
}

/// Alleles the user chose instead of the best hits, by segment.
#[derive(Debug, Clone, Default, PartialEq, serde::Deserialize, Serialize)]
pub struct Overrides {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub v: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub d: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub j: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub c: Option<String>,
    /// how the ends of the completed sequence are made (curation)
    #[serde(default, skip_serializing_if = "Ends::is_auto")]
    pub ends: Ends,
}

/// The user's choices for the ends of the completed sequence. By default the read is cut to
/// the V start and J end and missing germline bases are filled in.
#[derive(Debug, Clone, Default, PartialEq, serde::Deserialize, Serialize)]
pub struct Ends {
    /// don't fill missing 5′ V / 3′ J bases from germline
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub no_fill_5: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub no_fill_3: bool,
    /// further read bases to leave out at the 5′ / 3′ end (e.g. poor quality)
    #[serde(default, skip_serializing_if = "is_zero")]
    pub cut_5: usize,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub cut_3: usize,
    /// keep the read's low-quality ends (by default they are cut, and germline fills in)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub keep_low_quality: bool,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

impl Ends {
    pub fn is_auto(&self) -> bool {
        self == &Self::default()
    }
}

impl Overrides {
    pub fn is_empty(&self) -> bool {
        self == &Self::default()
    }
}

pub fn annotate_record(id: &str, raw: &str, scheme_name: &str) -> Annotation {
    annotate_record_with(id, raw, scheme_name, &Overrides::default())
}

pub fn annotate_record_with(id: &str, raw: &str, scheme_name: &str, ov: &Overrides) -> Annotation {
    annotate_record_q(id, raw, scheme_name, ov, None)
}

/// Like `annotate_record_with`, with the read's per-base quality (one score per letter of
/// `raw`; ignored for protein, or when it doesn't fit).
pub fn annotate_record_q(id: &str, raw: &str, scheme_name: &str, ov: &Overrides, quality: Option<&[u8]>) -> Annotation {
    let (seq, kind) = clean(raw);
    let mut out = Annotation { id: id.to_string(), reference: refs().info.label(), ..Default::default() };
    let scheme: Scheme = scheme_name.parse().unwrap_or(Scheme::IMGT);
    out.scheme = format!("{scheme:?}").to_lowercase();
    if seq.is_empty() {
        out.error = Some("empty sequence".into());
        return out;
    }
    match kind {
        Kind::Protein => annotate_protein(out, seq, scheme, ov),
        Kind::Nucleotide => {
            let quality = quality.filter(|q| q.len() == seq.len());
            annotate_nt(out, seq, scheme, ov, quality)
        }
    }
}

/// Protein input: V and J from the translated germline genes, then numbering (restricted to
/// the V gene's chain), amino-acid mutations and the germline-reverted protein. Coordinates
/// of the hits are residues. D genes, silent differences between alleles and nucleotide
/// mutations can't be seen in a protein.
fn annotate_protein(mut out: Annotation, seq: Vec<u8>, scheme: Scheme, ov: &Overrides) -> Annotation {
    out.input_type = "aa".into();
    out.aa = String::from_utf8_lossy(&seq).into_owned();
    out.sequence = out.aa.clone();
    let r = refs();
    let (v, j) = calls::aa(&seq, ov);
    let locus = v.as_ref().map(|v| r.alleles[v.allele].locus.clone());
    let chains: Vec<Chain> = locus.as_deref().and_then(chain_of).into_iter().collect();
    finish_numbering(&mut out, if chains.is_empty() { &ALL_CHAINS } else { &chains }, scheme, None, None, 0);
    if out.numbering.is_empty() && !chains.is_empty() {
        finish_numbering(&mut out, &ALL_CHAINS, scheme, None, None, 0);
    }
    if out.numbering.is_empty() {
        out.error = Some("Not recognised as an antibody or TCR variable domain: the protein could not be numbered.".into());
        return out;
    }
    match &v {
        Some(v) => {
            out.notes.push(format!(
                "Protein input: V and J called against the translated germline genes{}. Alleles that differ only by silent changes can't be told apart, and D genes and nucleotide mutations need a nucleotide sequence.",
                if v.ties.len() > 1 { format!(" ({} equally good V alleles)", v.ties.len()) } else { String::new() }
            ));
            out.locus = locus;
            protein_mutations(&mut out, &seq, v, j.as_ref());
        }
        None => out.notes.push("Protein input: no germline V gene of this set matches; gene calls and mutations need a nucleotide sequence or another germline set.".into()),
    }
    out.v = v;
    out.j = j;
    out
}

/// Amino-acid differences from the germline V and J, SHM counts, and the protein with V and J
/// residues reverted to germline.
fn protein_mutations(out: &mut Annotation, q: &[u8], v: &GeneHit, j: Option<&GeneHit>) {
    let r = refs();
    let region_at = |out: &Annotation, k: usize| out.regions.iter().find(|x| k >= x.aa_start && k < x.aa_end).map_or(String::new(), |x| x.name.clone());
    let pos_at = |out: &Annotation, k: usize| out.numbering.iter().find(|x| x.aa_index == k).map_or(String::new(), |x| x.position.clone());
    let mut shm = Shm::default();
    let mut muts = Vec::new();
    // germline residue per query residue (None: not in V/J or inserted), and deleted residues before a query index
    let mut germ: Vec<Option<u8>> = vec![None; q.len()];
    let mut deleted: Vec<Vec<u8>> = vec![Vec::new(); q.len() + 1];
    for (seg, hit) in [('V', Some(v)), ('J', j)] {
        let Some(h) = hit else { continue };
        let t = r.translated(h.allele);
        let Some(aln) = h.aln.as_ref() else { continue };
        let mut last = aln.q_start;
        for p in aln.pairs() {
            match p {
                (Some(a), Some(b)) => {
                    last = a + 1;
                    if germ[a].is_some() {
                        continue; // V and J overlap: V wins
                    }
                    germ[a] = Some(t[b]);
                    if seg == 'V' {
                        shm.v_aa_aligned += 1;
                    }
                    if q[a] != t[b] && t[b] != b'*' {
                        let region = region_at(out, a);
                        if seg == 'V' {
                            shm.v_aa_mutations += 1;
                            if region.starts_with("cdr") { shm.r_cdr += 1 } else { shm.r_fr += 1 }
                        }
                        muts.push(AaMutation { aa_index: a, position: pos_at(out, a), region, from: t[b] as char, to: q[a] as char });
                    }
                }
                (Some(a), None) => {
                    last = a + 1;
                    if seg == 'V' {
                        shm.insertions += 1;
                    }
                }
                (None, Some(b)) => {
                    deleted[last].push(t[b]);
                    if seg == 'V' {
                        shm.deletions += 1;
                    }
                }
                _ => {}
            }
        }
    }
    shm.v_aa_frequency = if shm.v_aa_aligned > 0 { shm.v_aa_mutations as f64 / shm.v_aa_aligned as f64 } else { 0.0 };
    muts.sort_by_key(|m| m.aa_index);
    let in_genes = |k: usize| (k >= v.q_start && k < v.q_end) || j.is_some_and(|j| k >= j.q_start && k < j.q_end);
    let mut reverted = Vec::new();
    for k in 0..q.len() {
        reverted.extend_from_slice(&deleted[k]);
        match germ[k] {
            Some(g) => reverted.push(g),
            None if in_genes(k) => {} // inserted relative to germline
            None => reverted.push(q[k]),
        }
    }
    reverted.extend_from_slice(&deleted[q.len()]);
    out.germline_translation = Some(String::from_utf8_lossy(&reverted).into_owned());
    out.aa_mutations = muts;
    out.shm = Some(shm);
}

fn annotate_nt(mut out: Annotation, seq: Vec<u8>, scheme: Scheme, ov: &Overrides, quality: Option<&[u8]>) -> Annotation {
    out.input_type = "nt".into();
    let r = refs();
    // the gene calls: nearly all the time, and the same for any numbering scheme
    let calls::NtCalls { q, rev_comp, v, j, d, c, unsure } = calls::nt(&seq, ov);
    out.rev_comp = rev_comp;
    out.sequence = String::from_utf8_lossy(&q).into_owned();
    out.quality = quality.map(|x| if rev_comp { x.iter().rev().copied().collect() } else { x.to_vec() });
    out.has_quality = out.quality.is_some();
    // the good part by quality; a read without a good stretch of 30 nt is left whole
    let good = out.quality.as_deref().map(crate::quality::good_part).filter(|(a, b)| b - a >= 30);
    if let Some(qs) = out.quality.as_deref() {
        let s = crate::quality::summary(qs);
        if !s.is_empty() {
            out.notes.push(format!(
                "Base quality: {s}.{}",
                if good.is_none() { " No stretch of good quality: the read is used as it is." } else { "" }
            ));
        }
    }

    let Some(v) = v else {
        out.error = Some(match &ov.v {
            Some(f) => format!("chosen V allele {f} not found"),
            None => NO_V.into(),
        });
        out.aa = translate(&q, 0);
        return out;
    };
    let v_allele = &r.alleles[v.allele];
    let locus = v_allele.locus.clone();
    if unsure {
        // a short V hit without a convincing J behind it: no call (see `calls::nt_calls`)
        out.error = Some(NO_V.into());
        out.aa = translate(&q, 0);
        return out;
    }
    let v_len = v.q_end - v.q_start;
    if v_len < SHORT_V {
        out.notes.push(format!(
            "Only {v_len} nt of V aligned: the V gene call is uncertain ({} equally good alleles, see the alternatives).",
            v.ties.len()
        ));
    }
    out.locus = Some(locus.clone());

    // germline base per query position, plus alignment columns
    let n = q.len();
    let (mut cols, gmap) = columns(&q, &v, d.as_ref(), j.as_ref(), c.as_ref());

    // library adapters, primers and poly-A/T outside the V(D)J(C)
    let end3 = c.as_ref().map(|c| c.q_end).or(j.as_ref().map(|j| j.q_end)).unwrap_or(v.q_end);
    let mut adapters = crate::adapters::find(&q, 0, v.q_start, "5'");
    adapters.extend(crate::adapters::find(&q, end3, n, "3'"));
    for h in &adapters {
        for col in cols.iter_mut().filter(|c| c.i >= h.q_start as i64 && c.i < h.q_end as i64 && matches!(c.s, '5' | '3')) {
            col.s = 'A';
        }
        out.notes.push(format!(
            "{} end: {} ({} nt{}{}).",
            if h.side == "5'" { "5′" } else { "3′" },
            h.name,
            h.q_end - h.q_start,
            if h.identity < 1.0 { format!(", {:.0}% identity", 100.0 * h.identity) } else { String::new() },
            if h.reverse { ", reverse complement" } else { "" }
        ));
    }
    out.adapters = adapters;

    // reading frame from the V alignment's 3' end (closest to the junction)
    let frame_at = |qpos: usize, gpos: usize| (qpos + 3 - gpos % 3) % 3;
    let v_pairs = v.aln.as_ref().unwrap().pairs();
    let last_m = v_pairs.iter().rev().find_map(|p| match p {
        (Some(a), Some(b)) => Some((*a, *b)),
        _ => None,
    });
    let first_m = v_pairs.iter().find_map(|p| match p {
        (Some(a), Some(b)) => Some((*a, *b)),
        _ => None,
    });
    let frame = last_m.map_or(0, |(a, b)| frame_at(a, b));
    if let (Some((a, b)), Some(_)) = (first_m, last_m) {
        if frame_at(a, b) != frame {
            out.notes.push("Frameshift inside the V gene (indel not a multiple of 3).".into());
        }
    }
    out.frame = frame;
    out.aa = translate(&q, frame);

    // in-frame J: the J anchor maps onto a codon start in our frame
    let j_anchor_q = j.as_ref().and_then(|j| anchor_in_query(j, r.alleles[j.allele].anchor?, n));
    if j.is_some() {
        out.vj_in_frame = Some(j_anchor_q.map_or(false, |p| p >= frame && (p - frame) % 3 == 0));
    }

    out.v = Some(v.clone());
    out.d = d.clone();
    out.j = j.clone();
    out.isotype = c.as_ref().map(|c| isotype(&c.ties));
    out.c = c;

    // numbering on the translated query, restricted to the V gene's chain
    let chains: Vec<Chain> = chain_of(&locus).into_iter().collect();
    let chains = if chains.is_empty() { ALL_CHAINS.to_vec() } else { chains };
    // complete the V(D)J from germline first and number that, so fragments get full numbering
    let mut completed = complete(&q, &v, j.as_ref(), v_allele, j.as_ref().map(|j| &r.alleles[j.allele]), &ov.ends, good);
    let off_nt = frame as i64 - completed.as_ref().map_or(0, |c| c.trimmed_5prime as i64) + completed.as_ref().map_or(0, |c| c.added_5prime as i64);
    if off_nt % 3 == 0 && completed.is_some() {
        finish_numbering(&mut out, &chains, scheme, Some(frame), completed.as_mut(), off_nt / 3);
    } else {
        finish_numbering(&mut out, &chains, scheme, Some(frame), None, 0);
    }
    // out of frame: the junction still runs from the V Cys104 codon to the end of the J
    // Trp/Phe118 codon in the read (AIRR), not to a codon of the V frame
    if out.vj_in_frame == Some(false) {
        let v_anchor_q = v_allele.anchor.and_then(|anchor| anchor_in_query(&v, anchor, n));
        if let (Some(a), Some(b)) = (v_anchor_q, j_anchor_q) {
            if b > a + 3 && b + 3 <= q.len() {
                let jn = String::from_utf8_lossy(&q[a..b + 3]).into_owned();
                out.cdr3 = Some(jn[3..jn.len() - 3].to_string());
                out.cdr3_aa = Some(translate(&q[a + 3..b], 0));
                out.junction_aa = Some(translate(&q[a..b + 3], 0));
                out.junction = Some(jn);
                out.junction_q = Some((a, b + 3));
            }
        }
    }

    // stop codon between V start and J end
    let span_end = j.as_ref().map_or(n, |j| j.q_end);
    let aa_from = v.q_start.saturating_sub(frame).div_ceil(3);
    let aa_to = (span_end.saturating_sub(frame) / 3).min(out.aa.len());
    out.stop_codon = Some(out.aa.get(aa_from..aa_to).map_or(false, |s| s.contains('*')));
    out.productive = match (out.vj_in_frame, out.stop_codon, out.conserved_cys, out.conserved_trp_phe) {
        (Some(f), Some(s), c, w) => Some(f && !s && c != Some(false) && w != Some(false)),
        _ => None,
    };

    mutations::mutations(&mut out, &q, &v, j.as_ref(), &gmap);
    if let Some(qs) = out.quality.as_deref() {
        for m in out.mutations.iter_mut().filter(|m| m.q_pos >= 0) {
            m.quality = qs.get(m.q_pos as usize).copied();
        }
        let low = out.mutations.iter().filter(|m| m.quality.is_some_and(|x| x < crate::quality::LOW)).count();
        if low > 0 {
            out.notes.push(format!(
                "{low} of the {} mutations {} at bases below Q{}: check them in the trace or read before trusting them.",
                out.mutations.len(),
                if low == 1 { "is" } else { "are" },
                crate::quality::LOW
            ));
        }
    }
    out.alignment = cols;

    let (germ_nt, germ_aa) = complete::germline_reverted(&out.alignment, &v, j.as_ref());
    out.germline_nt = Some(germ_nt);
    out.germline_translation = Some(germ_aa);

    out.completed = completed;
    out
}

/// Query position of germline position `anchor` in a gene hit. A local alignment of a mutated
/// read can stop short of the anchor codon (V 3' end, J 5' end); then it is placed from the
/// nearest aligned base, assuming no indel in between, if that is at most 12 nt away and
/// inside the read.
fn anchor_in_query(hit: &GeneHit, anchor: usize, n: usize) -> Option<usize> {
    let pairs = hit.aln.as_ref()?.pairs();
    let matched = || pairs.iter().filter_map(|p| match p {
        (Some(a), Some(b)) => Some((*a, *b)),
        _ => None,
    });
    if let Some((a, _)) = matched().find(|&(_, b)| b == anchor) {
        return Some(a);
    }
    let (a, b) = matched().min_by_key(|&(_, b)| b.abs_diff(anchor))?;
    if b.abs_diff(anchor) > 12 {
        return None;
    }
    let q = a as i64 + anchor as i64 - b as i64;
    (q >= 0 && q as usize + 3 <= n).then_some(q as usize)
}

pub fn annotate_text(text: &str, scheme: &str) -> Vec<Annotation> {
    crate::seq::parse_fasta(text)
        .iter()
        .map(|(id, s)| annotate_record(id, s, scheme))
        .collect()
}

/// Germline base per query position (segment, base, germline index) for the assigned genes.
pub(crate) type GermlineMap = Vec<Option<(char, u8, usize)>>;

/// Alignment columns over the whole read (flanks, V, N/D, J, C) and the germline base map.
fn columns(q: &[u8], v: &GeneHit, d: Option<&GeneHit>, j: Option<&GeneHit>, c: Option<&GeneHit>) -> (Vec<Column>, GermlineMap) {
    let r = refs();
    let n = q.len();
    let mut gmap: Vec<Option<(char, u8, usize)>> = vec![None; n]; // (segment, germline base, germline idx)
    let mut cols: Vec<Column> = Vec::new();
    for i in 0..v.q_start {
        cols.push(Column { q: q[i] as char, g: ' ', s: '5', i: i as i64 });
    }
    let push_aln = |hit: &GeneHit, seg: char, min_q: usize, max_q: usize, cols: &mut Vec<Column>, gmap: &mut Vec<Option<(char, u8, usize)>>| {
        let allele = &r.alleles[hit.allele];
        let aln = hit.aln.as_ref().unwrap();
        let mut last_q = aln.q_start;
        for (qi, ti) in aln.pairs() {
            let cur_q = qi.unwrap_or(last_q);
            if cur_q < min_q || cur_q >= max_q {
                if let Some(qi) = qi {
                    last_q = qi + 1;
                }
                continue;
            }
            match (qi, ti) {
                (Some(a), Some(b)) => {
                    gmap[a] = Some((seg, allele.seq[b], b));
                    cols.push(Column { q: q[a] as char, g: allele.seq[b] as char, s: seg, i: a as i64 });
                    last_q = a + 1;
                }
                (Some(a), None) => {
                    cols.push(Column { q: q[a] as char, g: '-', s: seg, i: a as i64 });
                    last_q = a + 1;
                }
                (None, Some(b)) => cols.push(Column { q: '-', g: allele.seq[b] as char, s: seg, i: -1 }),
                _ => {}
            }
        }
    };
    push_aln(v, 'V', 0, n, &mut cols, &mut gmap);
    let j_start = j.as_ref().map_or(n, |j| j.q_start.max(v.q_end));
    // N / D region
    let mut nd: Vec<Column> = (v.q_end..j_start)
        .map(|i| Column { q: q[i] as char, g: ' ', s: 'N', i: i as i64 })
        .collect();
    if let Some(d) = d {
        let allele = &r.alleles[d.allele];
        for (qi, ti) in d.aln.as_ref().unwrap().pairs() {
            if let (Some(a), Some(b)) = (qi, ti) {
                if a >= v.q_end && a < j_start {
                    gmap[a] = Some(('D', allele.seq[b], b));
                    let c = &mut nd[a - v.q_end];
                    c.g = allele.seq[b] as char;
                    c.s = 'D';
                }
            }
        }
    }
    cols.extend(nd);
    if let Some(j) = j {
        push_aln(j, 'J', v.q_end, n, &mut cols, &mut gmap);
    }
    let tail = j.as_ref().map_or(n, |j| j.q_end.max(v.q_end));
    let c_start = c.as_ref().map_or(n, |c| c.q_start.max(tail));
    for i in tail..c_start {
        cols.push(Column { q: q[i] as char, g: ' ', s: '3', i: i as i64 });
    }
    if let Some(c) = c {
        push_aln(c, 'C', tail, n, &mut cols, &mut gmap);
        for i in c.q_end.max(tail)..n {
            cols.push(Column { q: q[i] as char, g: ' ', s: '3', i: i as i64 });
        }
    }

    (cols, gmap)
}
