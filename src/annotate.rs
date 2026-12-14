//! The annotation pipeline: orientation, V(D)J assignment, numbering, mutations, properties.

use crate::align::{local, Aln, NT, NT_UNGAPPED};
use crate::props::{liabilities, properties, Liability, Properties};
use crate::refs::{refs, Allele, Segment};
use crate::seq::{clean, codon_to_aa, revcomp, translate, Kind};
use immunum::{Annotator, Chain, NumberingResult, Scheme};
use serde::Serialize;
use std::cell::RefCell;
use std::collections::HashMap;

const V_CANDIDATES: usize = 40;
/// Short, weak V hits (score below CONFIDENT_V_SCORE) must be near-identical: unrelated genes
/// (e.g. a TCR read against an IG-only reference) align locally over 35-45 nt at 60-71%
/// identity. Longer alignments are accepted at any identity, so heavily mutated V genes
/// (30% and more, as in VRC01-class antibodies) are still called.
const CONFIDENT_V_SCORE: i32 = 150;
const SHORT_V_IDENTITY: f64 = 0.8;
/// Below this many aligned V nucleotides, similar V genes cannot be told apart reliably.
const SHORT_V: usize = 60;
/// About 15 matching nt net; short reads (e.g. 100 bp of FR3-CDR3-FR4) carry little V.
const MIN_V_SCORE: i32 = 60;
const MIN_J_SCORE: i32 = 35;
/// A short V hit that stands on its own
const SOLID_V_LEN: usize = 40;
const SOLID_V_IDENTITY: f64 = 0.9;
/// A J hit that can vouch for a short V hit
const SOLID_J_LEN: usize = 18;
const SOLID_J_IDENTITY: f64 = 0.8;
const NO_V: &str = "No V gene found. The sequence needs to cover part of a V gene (about 40 nt or more, or less with the J gene after it).";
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

#[derive(Debug, Clone, Serialize, Default)]
pub struct Annotation {
    pub id: String,
    /// Name of the germline reference set used
    pub reference: String,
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

thread_local! {
    static ANNOTATORS: RefCell<HashMap<(String, String), Option<Annotator>>> = RefCell::new(HashMap::new());
}

fn chain_of(locus: &str) -> Option<Chain> {
    locus.parse().ok()
}

const ALL_CHAINS: [Chain; 7] = [Chain::IGH, Chain::IGK, Chain::IGL, Chain::TRA, Chain::TRB, Chain::TRG, Chain::TRD];

/// Numbering confidence needed when the chain is already known from the V gene call. A V-only
/// fragment (no FR4) of some loci scores below immunum's default of 0.5 but is numbered correctly.
const KNOWN_CHAIN_MIN_CONFIDENCE: f32 = 0.25;

fn with_annotator<T>(chains: &[Chain], scheme: Scheme, f: impl FnOnce(&Annotator) -> T) -> Option<T> {
    let key = (format!("{chains:?}"), format!("{scheme:?}"));
    let min_conf = (chains.len() == 1).then_some(KNOWN_CHAIN_MIN_CONFIDENCE);
    ANNOTATORS.with(|m| {
        let mut m = m.borrow_mut();
        let a = m
            .entry(key)
            .or_insert_with(|| Annotator::new(chains, scheme, min_conf).ok());
        a.as_ref().map(f)
    })
}

struct NumberingOut {
    result: NumberingResult,
    /// region name per residue index (in the numbered span)
    regions: Vec<(String, usize, usize)>,
}

fn number(aa: &str, chains: &[Chain], scheme: Scheme) -> Result<NumberingOut, String> {
    let clean: String = aa.chars().map(|c| if c == '*' { 'X' } else { c }).collect();
    with_annotator(chains, scheme, |ann| {
        let result = ann.number(&clean).map_err(|e| e.to_string())?;
        let seg = ann.segment(&clean).map_err(|e| e.to_string())?;
        let mut regions = Vec::new();
        let mut at = seg.prefix.len();
        for (name, s) in [
            ("fwr1", &seg.fr1),
            ("cdr1", &seg.cdr1),
            ("fwr2", &seg.fr2),
            ("cdr2", &seg.cdr2),
            ("fwr3", &seg.fr3),
            ("cdr3", &seg.cdr3),
            ("fwr4", &seg.fr4),
        ] {
            regions.push((name.to_string(), at, at + s.len()));
            at += s.len();
        }
        Ok(NumberingOut { result, regions })
    })
    .unwrap_or_else(|| Err(format!("scheme {scheme:?} does not support this chain")))
}

#[derive(Clone, Copy, PartialEq)]
enum Trim {
    None,
    End,
    Start,
}

const TRIM_RUN: usize = 4;

type Scored = (Aln, usize, &'static Allele);

/// Align `q` against every candidate; best first.
fn score_all(q: &[u8], cands: impl Iterator<Item = (usize, &'static Allele)>, scoring: &crate::align::Scoring, trim: Trim) -> Vec<Scored> {
    let mut hits: Vec<Scored> = cands
        .map(|(i, a)| {
            let mut aln = local(q, &a.seq, scoring);
            match trim {
                Trim::End => aln.trim_end(q, &a.seq, TRIM_RUN),
                Trim::Start => aln.trim_start(q, &a.seq, TRIM_RUN),
                Trim::None => {}
            }
            (aln, i, a)
        })
        .collect();
    hits.sort_by(|a, b| b.0.score.cmp(&a.0.score).then(a.1.cmp(&b.1)));
    hits
}

const MAX_ALTERNATIVES: usize = 30;

/// The best hit, or the allele named in `forced` when given (and aligned).
fn pick(q: &[u8], hits: &[Scored], forced: Option<&str>) -> Option<GeneHit> {
    let chosen = match forced {
        Some(f) => hits.iter().find(|h| h.2.name == f)?,
        None => hits.first()?,
    };
    let (aln, idx, allele) = chosen.clone();
    let ties = hits.iter().filter(|h| h.0.score == aln.score).map(|h| h.2.name.clone()).collect();
    let identity = |a: &Aln, al: &Allele| {
        let (m, n) = a.matches(q, &al.seq);
        if n > 0 { m as f64 / n as f64 } else { 0.0 }
    };
    let alternatives = hits
        .iter()
        .take(MAX_ALTERNATIVES)
        .map(|h| Alternative { call: h.2.name.clone(), score: h.0.score, identity: identity(&h.0, h.2), length: h.0.matches(q, &h.2.seq).1 })
        .collect();
    Some(GeneHit {
        call: allele.name.clone(),
        ties,
        score: aln.score,
        identity: identity(&aln, allele),
        q_start: aln.q_start,
        q_end: aln.q_end,
        g_start: aln.t_start,
        g_end: aln.t_end,
        germline_length: allele.seq.len(),
        functional: allele.functional,
        forced: forced.is_some(),
        alternatives,
        aln: Some(aln),
        allele: idx,
    })
}

/// Shift a hit's coordinates by `offset` (it was aligned against a sub-slice of the query).
fn offset_hit(mut h: GeneHit, offset: usize) -> GeneHit {
    h.q_start += offset;
    h.q_end += offset;
    if let Some(a) = h.aln.as_mut() {
        a.q_start += offset;
        a.q_end += offset;
    }
    h
}

fn assign_v(q: &[u8], forced: Option<&str>) -> Option<GeneHit> {
    let r = refs();
    let cands = r.v_candidates(q);
    let mut picked: Vec<usize> = if cands.is_empty() {
        r.alleles.iter().enumerate().filter(|(_, a)| a.segment == Segment::V).map(|(i, _)| i).collect()
    } else {
        cands.iter().take(V_CANDIDATES).map(|c| c.0).collect()
    };
    if let Some(f) = forced {
        if let Some(i) = r.alleles.iter().position(|a| a.segment == Segment::V && a.name == f) {
            if !picked.contains(&i) {
                picked.push(i);
            }
        }
    }
    let mut hits = score_all(q, picked.into_iter().map(|i| (i, &r.alleles[i])), &NT, Trim::End);
    rerank_on_common_span(q, &mut hits);
    pick(q, &hits, forced).filter(|h| forced.is_some() || (h.score >= MIN_V_SCORE && (h.score >= CONFIDENT_V_SCORE || h.identity >= SHORT_V_IDENTITY)))
}

/// Raw local scores favour alleles whose ends happen to run further into N nucleotides or
/// primers. Re-rank the near-best hits by their score over the query span they all cover.
fn rerank_on_common_span(q: &[u8], hits: &mut [Scored]) {
    const NEAR: i32 = 40;
    let Some(best) = hits.first().map(|h| h.0.score) else { return };
    let n = hits.iter().take_while(|h| h.0.score >= best - NEAR).count();
    if n < 2 {
        return;
    }
    let lo = hits[..n].iter().map(|h| h.0.q_start).max().unwrap();
    let hi = hits[..n].iter().map(|h| h.0.q_end).min().unwrap();
    if hi <= lo {
        return;
    }
    let span_score = |h: &Scored| -> i32 {
        h.0.pairs()
            .iter()
            .map(|p| match *p {
                (Some(a), Some(b)) if a >= lo && a < hi => if q[a] == h.2.seq[b] { NT.matched } else { NT.mismatch },
                (Some(a), None) if a >= lo && a < hi => -NT.gap_extend,
                _ => 0,
            })
            .sum()
    };
    let mut scored: Vec<(i32, usize)> = hits[..n].iter().enumerate().map(|(i, h)| (span_score(h), i)).collect();
    // stable: equal span scores keep the raw-score order
    scored.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    // Report the span score, so alleles that explain the shared span equally well become ties.
    // Hits outside the near-best set keep their raw score and stay below.
    let floor = hits[n..].first().map_or(i32::MIN, |h| h.0.score);
    let order: Vec<Scored> = scored
        .iter()
        .map(|&(sc, i)| {
            let mut h = hits[i].clone();
            h.0.score = sc.max(floor.saturating_add(1)).max(MIN_V_SCORE);
            h
        })
        .collect();
    hits[..n].clone_from_slice(&order);
}

/// Alleles the user chose instead of the best hits, by segment.
#[derive(Debug, Clone, Default, serde::Deserialize)]
pub struct Overrides {
    #[serde(default)]
    pub v: Option<String>,
    #[serde(default)]
    pub d: Option<String>,
    #[serde(default)]
    pub j: Option<String>,
    #[serde(default)]
    pub c: Option<String>,
}

pub fn annotate_record(id: &str, raw: &str, scheme_name: &str) -> Annotation {
    annotate_record_with(id, raw, scheme_name, &Overrides::default())
}

pub fn annotate_record_with(id: &str, raw: &str, scheme_name: &str, ov: &Overrides) -> Annotation {
    let (seq, kind) = clean(raw);
    let mut out = Annotation { id: id.to_string(), reference: refs().info.name.clone(), ..Default::default() };
    let scheme: Scheme = scheme_name.parse().unwrap_or(Scheme::IMGT);
    out.scheme = format!("{scheme:?}").to_lowercase();
    if seq.is_empty() {
        out.error = Some("empty sequence".into());
        return out;
    }
    match kind {
        Kind::Protein => annotate_protein(out, seq, scheme),
        Kind::Nucleotide => annotate_nt(out, seq, scheme, ov),
    }
}

fn annotate_protein(mut out: Annotation, seq: Vec<u8>, scheme: Scheme) -> Annotation {
    out.input_type = "aa".into();
    out.aa = String::from_utf8_lossy(&seq).into_owned();
    out.sequence = out.aa.clone();
    out.notes.push("Protein input: gene assignment and mutation analysis need a nucleotide sequence.".into());
    finish_numbering(&mut out, &ALL_CHAINS, scheme, None, None, 0);
    if out.numbering.is_empty() {
        out.error = Some("Not recognised as an antibody or TCR variable domain: the protein could not be numbered.".into());
    }
    out
}

fn annotate_nt(mut out: Annotation, seq: Vec<u8>, scheme: Scheme, ov: &Overrides) -> Annotation {
    out.input_type = "nt".into();
    let r = refs();
    // orientation: whichever strand shares more V k-mers
    let rc = revcomp(&seq);
    let fwd_best = r.v_candidates(&seq).first().map_or(0, |c| c.1);
    let rev_best = r.v_candidates(&rc).first().map_or(0, |c| c.1);
    let (q, is_rc) = if rev_best > fwd_best { (rc, true) } else { (seq, false) };
    out.rev_comp = is_rc;
    out.sequence = String::from_utf8_lossy(&q).into_owned();

    let Some(v) = assign_v(&q, ov.v.as_deref()) else {
        out.error = Some(match &ov.v {
            Some(f) => format!("chosen V allele {f} not found"),
            None => NO_V.into(),
        });
        out.aa = translate(&q, 0);
        return out;
    };
    let v_allele = &r.alleles[v.allele];
    let locus = v_allele.locus.clone();
    let v_len = v.q_end - v.q_start;
    if v_len < SHORT_V {
        out.notes.push(format!(
            "Only {v_len} nt of V aligned: the V gene call is uncertain ({} equally good alleles, see the alternatives).",
            v.ties.len()
        ));
    }
    out.locus = Some(locus.clone());

    // J: search downstream of the V alignment (allowing a little overlap)
    let j_from = v.q_end.saturating_sub(20);
    let j_hits = score_all(&q[j_from..], r.of(&locus, Segment::J), &NT, Trim::Start);
    let j = pick(&q[j_from..], &j_hits, ov.j.as_deref())
        .filter(|h| ov.j.is_some() || h.score >= MIN_J_SCORE)
        .map(|h| offset_hit(h, j_from));
    // A short V hit is only believable with a convincing J gene behind it: 10-25 nt can match
    // a V gene by chance (a primer, a repeat, or a TCR read against an antibody-only set), and
    // so can 10-15 nt of J.
    let solid_j = j.as_ref().is_some_and(|j| j.q_end - j.q_start >= SOLID_J_LEN && j.identity >= SOLID_J_IDENTITY);
    let solid_v = v_len >= SOLID_V_LEN && v.identity >= SOLID_V_IDENTITY;
    if v_len < SHORT_V && !solid_v && !solid_j && ov.v.is_none() && ov.j.is_none() {
        out.notes.clear();
        out.locus = None;
        out.error = Some(NO_V.into());
        out.aa = translate(&q, 0);
        return out;
    }

    // D: between V and J
    let d = if matches!(locus.as_str(), "IGH" | "TRB" | "TRD") {
        let d_from = v.q_end;
        let d_to = j.as_ref().map_or(q.len(), |j| j.q_start.max(d_from));
        if d_to > d_from {
            let sub = &q[d_from..d_to];
            let d_hits = score_all(sub, r.of(&locus, Segment::D), &NT_UNGAPPED, Trim::None);
            pick(sub, &d_hits, ov.d.as_deref())
                .filter(|h| ov.d.is_some() || h.aln.as_ref().map_or(0, |a| a.matches(sub, &r.alleles[h.allele].seq).0) >= MIN_D_MATCHES)
                .map(|h| offset_hit(h, d_from))
        } else {
            None
        }
    } else {
        None
    };

    // C: the constant gene a read may run into after J (10x, RACE and full-length reads)
    let c = j.as_ref().and_then(|j| {
        let from = j.q_end;
        if q.len() < from + MIN_C_LEN {
            return None;
        }
        let sub = &q[from..];
        let hits = score_all(sub, r.of(&locus, Segment::C), &NT, Trim::None);
        pick(sub, &hits, ov.c.as_deref())
            // must start close to the beginning of the C gene, right after J
            .filter(|h| ov.c.is_some() || (h.score >= MIN_C_SCORE && h.g_start <= 12 && h.q_start <= 30))
            .map(|h| offset_hit(h, from))
    });

    // germline base per query position, plus alignment columns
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
    push_aln(&v, 'V', 0, n, &mut cols, &mut gmap);
    let j_start = j.as_ref().map_or(n, |j| j.q_start.max(v.q_end));
    // N / D region
    let mut nd: Vec<Column> = (v.q_end..j_start)
        .map(|i| Column { q: q[i] as char, g: ' ', s: 'N', i: i as i64 })
        .collect();
    if let Some(d) = &d {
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
    if let Some(j) = &j {
        push_aln(j, 'J', v.q_end, n, &mut cols, &mut gmap);
    }
    let tail = j.as_ref().map_or(n, |j| j.q_end.max(v.q_end));
    let c_start = c.as_ref().map_or(n, |c| c.q_start.max(tail));
    for i in tail..c_start {
        cols.push(Column { q: q[i] as char, g: ' ', s: '3', i: i as i64 });
    }
    if let Some(c) = &c {
        push_aln(c, 'C', tail, n, &mut cols, &mut gmap);
        for i in c.q_end.max(tail)..n {
            cols.push(Column { q: q[i] as char, g: ' ', s: '3', i: i as i64 });
        }
    }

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
    let j_anchor_q = j.as_ref().and_then(|j| {
        let anchor = r.alleles[j.allele].anchor?;
        j.aln.as_ref().unwrap().pairs().iter().find_map(|p| match p {
            (Some(a), Some(b)) if *b == anchor => Some(*a),
            _ => None,
        })
    });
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
    let mut completed = complete(&q, &v, j.as_ref(), v_allele, j.as_ref().map(|j| &r.alleles[j.allele]));
    let off_nt = frame as i64 - completed.as_ref().map_or(0, |c| c.trimmed_5prime as i64) + completed.as_ref().map_or(0, |c| c.added_5prime as i64);
    if off_nt % 3 == 0 && completed.is_some() {
        finish_numbering(&mut out, &chains, scheme, Some(frame), completed.as_mut(), off_nt / 3);
    } else {
        finish_numbering(&mut out, &chains, scheme, Some(frame), None, 0);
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

    // mutations
    let aa_idx = |qpos: usize| if qpos >= frame { Some((qpos - frame) / 3) } else { None };
    let region_at = |out: &Annotation, aa: Option<usize>| -> String {
        aa.and_then(|k| out.regions.iter().find(|r| k >= r.aa_start && k < r.aa_end))
            .map_or(String::new(), |r| r.name.clone())
    };
    let pos_at = |out: &Annotation, aa: Option<usize>| -> String {
        aa.and_then(|k| out.numbering.iter().find(|x| x.aa_index == k))
            .map_or(String::new(), |x| x.position.clone())
    };
    let mut muts = Vec::new();
    let mut shm = Shm::default();
    for (seg, hit) in [('V', Some(&v)), ('J', j.as_ref())] {
        let Some(hit) = hit else { continue };
        let allele = &r.alleles[hit.allele];
        let mut last_q = hit.q_start;
        for (qi, ti) in hit.aln.as_ref().unwrap().pairs() {
            if seg == 'J' && qi.unwrap_or(last_q) < v.q_end {
                if let Some(a) = qi {
                    last_q = a + 1;
                }
                continue;
            }
            match (qi, ti) {
                (Some(a), Some(b)) => {
                    last_q = a + 1;
                    if seg == 'V' {
                        shm.v_aligned += 1;
                    }
                    let (qb, gb) = (q[a], allele.seq[b]);
                    if qb == gb || qb == b'N' {
                        continue;
                    }
                    let k = aa_idx(a);
                    let mut kind = '?';
                    let mut aa_change = String::new();
                    if let Some(k) = k {
                        let cs = frame + 3 * k;
                        if cs + 3 <= n {
                            let qc = &q[cs..cs + 3];
                            let mut gc = [qc[0], qc[1], qc[2]];
                            gc[a - cs] = gb;
                            let (qa, ga) = (codon_to_aa(qc), codon_to_aa(&gc));
                            kind = if qa == ga { 'S' } else { 'R' };
                            if kind == 'R' {
                                aa_change = format!("{}{}{}", ga as char, pos_at(&out, Some(k)), qa as char);
                            }
                        }
                    }
                    let region = region_at(&out, k);
                    if seg == 'V' {
                        shm.v_mutations += 1;
                        let cdr = region.starts_with("cdr");
                        match (kind, cdr) {
                            ('R', true) => shm.r_cdr += 1,
                            ('R', false) => shm.r_fr += 1,
                            ('S', true) => shm.s_cdr += 1,
                            ('S', false) => shm.s_fr += 1,
                            _ => {}
                        }
                    }
                    muts.push(Mutation {
                        segment: seg,
                        q_pos: a as i64,
                        g_pos: b + 1,
                        from: gb as char,
                        to: qb as char,
                        kind,
                        position: pos_at(&out, k),
                        region,
                        aa_change,
                    });
                }
                (Some(a), None) => {
                    last_q = a + 1;
                    if seg == 'V' {
                        shm.insertions += 1;
                    }
                    let k = aa_idx(a);
                    muts.push(Mutation { segment: seg, q_pos: a as i64, g_pos: 0, from: '-', to: q[a] as char, kind: 'I', region: region_at(&out, k), position: pos_at(&out, k), aa_change: String::new() });
                }
                (None, Some(b)) => {
                    if seg == 'V' {
                        shm.deletions += 1;
                    }
                    let k = aa_idx(last_q);
                    muts.push(Mutation { segment: seg, q_pos: -1, g_pos: b + 1, from: allele.seq[b] as char, to: '-', kind: 'D', region: region_at(&out, k), position: pos_at(&out, k), aa_change: String::new() });
                }
                _ => {}
            }
        }
    }

    // germline amino acid per query codon, and amino-acid mutations
    let n_codons = out.aa.len();
    let mut germline_aa = vec![None; n_codons];
    let mut aa_muts = Vec::new();
    for k in 0..n_codons {
        let cs = frame + 3 * k;
        let g: Option<Vec<u8>> = (cs..cs + 3).map(|p| gmap.get(p).copied().flatten().map(|x| x.1)).collect();
        if let Some(g) = g {
            let segs: Vec<char> = (cs..cs + 3).map(|p| gmap[p].unwrap().0).collect();
            let ga = codon_to_aa(&g) as char;
            germline_aa[k] = Some(ga);
            let qa = out.aa.as_bytes()[k] as char;
            if segs.iter().all(|s| *s == 'V') {
                shm.v_aa_aligned += 1;
                if qa != ga {
                    shm.v_aa_mutations += 1;
                }
            }
            if qa != ga && segs.iter().all(|s| *s == 'V' || *s == 'J') {
                aa_muts.push(AaMutation { aa_index: k, position: pos_at(&out, Some(k)), region: region_at(&out, Some(k)), from: ga, to: qa });
            }
        }
    }
    shm.v_frequency = if shm.v_aligned > 0 { shm.v_mutations as f64 / shm.v_aligned as f64 } else { 0.0 };
    shm.v_aa_frequency = if shm.v_aa_aligned > 0 { shm.v_aa_mutations as f64 / shm.v_aa_aligned as f64 } else { 0.0 };
    out.germline_aa = germline_aa;
    out.mutations = muts;
    out.aa_mutations = aa_muts;
    out.shm = Some(shm);
    out.alignment = cols;

    // germline-reverted V(D)J: germline where assigned, query in the N regions
    let span_cols: Vec<&Column> = out.alignment.iter().filter(|c| matches!(c.s, 'V' | 'N' | 'D' | 'J')).collect();
    let germ: String = span_cols
        .iter()
        .filter_map(|c| match (c.s, c.g) {
            (_, '-') => None,
            ('N', _) => Some(c.q),
            (_, ' ') => Some(c.q),
            (_, g) => Some(g),
        })
        .collect();
    // extend to the whole V(D)J: germline V before the alignment, germline J after it
    let ja = j.as_ref().map(|j| (&r.alleles[j.allele], j.g_end));
    let mut germ = format!(
        "{}{}{}",
        String::from_utf8_lossy(&v_allele.seq[..v.g_start]),
        germ,
        ja.map_or(String::new(), |(a, end)| String::from_utf8_lossy(&a.seq[end..]).into_owned())
    );
    germ.truncate(germ.len() - germ.len() % 3);
    out.germline_translation = Some(translate(germ.as_bytes(), 0));
    out.germline_nt = Some(germ);

    out.completed = completed;
    out
}

/// The V(D)J region with missing 5' V and 3' J bases restored from germline (e.g. 10x truncation),
/// from codon 1 of FR1 to the end of the J gene, trimmed to whole codons.
fn complete(q: &[u8], v: &GeneHit, j: Option<&GeneHit>, va: &Allele, ja: Option<&Allele>) -> Option<Completion> {
    let mut nt = Vec::new();
    let mut notes = Vec::new();
    // 5': germline bases before the V alignment. Query bases just upstream of the alignment
    // occupy those positions (local alignment drops mismatched end bases), so keep them and
    // only take germline for what the read really lacks.
    let k5 = v.g_start.min(v.q_start);
    let added_5 = v.g_start - k5;
    let read_start = v.q_start - k5;
    nt.extend_from_slice(&va.seq[..added_5]);
    if added_5 > 0 {
        notes.push(format!("added {} nt of {} at the 5' end", added_5, va.name));
    }
    let q_end = j.map_or(q.len(), |j| j.q_end);
    let mut read_end = q_end;
    let mut added_3 = 0;
    if let (Some(j), Some(ja)) = (j, ja) {
        let k3 = (ja.seq.len() - j.g_end).min(q.len() - j.q_end);
        read_end = j.q_end + k3;
        added_3 = ja.seq.len() - j.g_end - k3;
        nt.extend_from_slice(&q[read_start..read_end]);
        nt.extend_from_slice(&ja.seq[ja.seq.len() - added_3..]);
        if added_3 > 0 {
            notes.push(format!("added {} nt of {} at the 3' end", added_3, ja.name));
        }
    } else {
        nt.extend_from_slice(&q[read_start..read_end]);
        notes.push("no J gene: 3' end left as is".into());
    }
    let trimmed_3 = nt.len() % 3;
    nt.truncate(nt.len() - trimmed_3);
    if read_start > 0 {
        notes.push(format!("removed {} nt upstream of the V gene", read_start));
    }
    let trimmed_3prime = q.len() - read_end;
    if trimmed_3prime > 0 {
        notes.push(format!("removed {} nt downstream of the J gene", trimmed_3prime));
    }
    let aa = translate(&nt, 0);
    let observed = added_5..added_5 + (read_end - read_start);
    let filled = (0..aa.len()).map(|k| !(observed.contains(&(3 * k)) && observed.contains(&(3 * k + 2)))).collect();
    let n_aa = aa.len();
    Some(Completion {
        filled,
        domain_start: 0,
        domain_end: n_aa,
        aa_offset: 0,
        numbering: Vec::new(),
        nt: String::from_utf8(nt).ok()?,
        aa,
        added_5prime: added_5,
        added_3prime: added_3,
        trimmed_5prime: read_start,
        trimmed_3prime,
        notes,
    })
}

/// Isotype (IG heavy), light-chain type or TR constant gene from the tied C alleles.
fn isotype(ties: &[String]) -> String {
    let label = |name: &str| -> String {
        let gene = name.split('*').next().unwrap_or(name);
        match gene {
            "IGHM" => "IgM".into(),
            "IGHD" => "IgD".into(),
            "IGHE" => "IgE".into(),
            "IGHG4D" => "IgG4".into(),
            // mouse: C57BL/6 IgG2c and BALB/c IgG2a are allelic; only Ighg2c is in GRCm39
            "IGHG2C" => "IgG2a/c".into(),
            "IGKC" => "κ".into(),
            g if g.starts_with("IGHG") => format!("IgG{}", g[4..].to_lowercase()),
            g if g.starts_with("IGHA") => format!("IgA{}", &g[4..]),
            g if g.starts_with("IGLC") => format!("λ ({g})"),
            g => g.to_string(),
        }
    };
    let mut labels: Vec<String> = ties.iter().map(|t| label(t)).collect();
    labels.sort();
    labels.dedup();
    match labels.as_slice() {
        [one] => one.clone(),
        many => {
            let class: Vec<&str> = many.iter().map(|l| l.trim_end_matches(|c: char| c.is_ascii_digit())).collect();
            if class.iter().all(|c| *c == class[0]) && class[0].starts_with("Ig") {
                format!("{} ({})", class[0], many.join("/"))
            } else if many.iter().all(|l| l.starts_with('λ')) {
                "λ".into()
            } else {
                many.join(" / ")
            }
        }
    }
}

/// Number the sequence and map regions, positions, junction, properties, liabilities and Vernier
/// residues onto `out.aa`.
///
/// For nucleotide reads with a germline-completed V(D)J (`completed`), the completed protein is
/// numbered instead of the read, so a short fragment (e.g. end of FR3 + CDR3) still gets full
/// numbering; `off` is the completed-protein index of read residue 0. Results are reported in read
/// coordinates; residues that exist only in the completed sequence are counted as germline-filled.
fn finish_numbering(out: &mut Annotation, chains: &[Chain], scheme: Scheme, frame: Option<usize>, completed: Option<&mut Completion>, off: i64) {
    let read_aa = out.aa.clone();
    let read_nt = out.sequence.clone();
    let (src_aa, src_nt, src_frame, off, mut completed) = match completed {
        Some(c) => (c.aa.clone(), c.nt.clone(), Some(0usize), off, Some(c)),
        None => (read_aa.clone(), read_nt.clone(), frame, 0i64, None),
    };
    // IMGT numbering always (junction / CDR3 are IMGT-defined, as in AIRR)
    let imgt = match number(&src_aa, chains, Scheme::IMGT) {
        Ok(x) => x,
        Err(e) => {
            if completed.is_some() {
                // fall back to numbering the read itself
                return finish_numbering(out, chains, scheme, frame, None, 0);
            }
            out.notes.push(format!("numbering failed: {e}"));
            out.properties = Some(properties(read_aa.as_bytes()));
            return;
        }
    };
    out.chain = Some(format!("{:?}", imgt.result.chain));
    out.numbering_confidence = Some(imgt.result.confidence);
    let display = if scheme == Scheme::IMGT {
        None
    } else {
        match number(&src_aa, chains, scheme) {
            Ok(x) => Some(x),
            Err(e) => {
                out.notes.push(format!("{scheme:?} numbering unavailable ({e}); showing IMGT"));
                None
            }
        }
    };
    if display.is_none() {
        out.scheme = "imgt".into();
    }
    let disp = display.as_ref().unwrap_or(&imgt);
    let n_read = read_aa.len() as i64;
    let to_read = |s: usize| -> Option<usize> {
        let q = s as i64 - off;
        (q >= 0 && q < n_read).then_some(q as usize)
    };
    let region_of_src = |s: usize| disp.regions.iter().find(|r| s >= r.1 && s < r.2).map_or(String::new(), |r| r.0.clone());
    let pos_of_src: HashMap<usize, String> = disp
        .result
        .positions
        .iter()
        .enumerate()
        .map(|(i, p)| (disp.result.query_start + i, p.to_string()))
        .collect();

    out.numbering = pos_of_src
        .iter()
        .filter_map(|(&s, p)| to_read(s).map(|q| Numbered { aa_index: q, position: p.clone(), region: region_of_src(s) }))
        .collect();
    out.numbering.sort_by_key(|n| n.aa_index);

    let read_nt_of = |k: usize| frame.map(|f| f + 3 * k);
    out.regions = disp
        .regions
        .iter()
        .filter_map(|(name, s, e)| {
            // clip the region to the residues present in the read
            let qs = (*s as i64 - off).clamp(0, n_read) as usize;
            let qe = (*e as i64 - off).clamp(0, n_read) as usize;
            if qe <= qs {
                return None;
            }
            let (ns, ne) = match (read_nt_of(qs), read_nt_of(qe)) {
                (Some(a), Some(b)) => (a, b.min(read_nt.len())),
                _ => (0, 0),
            };
            Some(RegionSpan {
                name: name.clone(),
                aa_start: qs,
                aa_end: qe,
                nt_start: ns,
                nt_end: ne,
                aa: read_aa[qs..qe].to_string(),
                nt: read_nt.get(ns..ne).unwrap_or("").to_string(),
                partial: qe - qs < e - s,
            })
        })
        .collect();

    // IMGT anchors: 23/104 Cys, 118 Trp/Phe (source coordinates)
    let imgt_idx = |num: u8| {
        imgt.result
            .positions
            .iter()
            .position(|p| p.number == num && p.insertion.is_none())
            .map(|i| imgt.result.query_start + i)
    };
    let (c104, w118) = (imgt_idx(104), imgt_idx(118));
    let sb = src_aa.as_bytes();
    out.conserved_cys = c104.map(|k| sb[k] == b'C');
    out.conserved_trp_phe = w118.map(|k| matches!(sb[k], b'W' | b'F'));
    let src_nt_of = |k: usize| src_frame.map(|f| f + 3 * k);
    if let (Some(a), Some(b)) = (c104, w118) {
        if b > a {
            out.junction_aa = Some(src_aa[a..=b].to_string());
            out.cdr3_aa = Some(src_aa[a + 1..b].to_string());
            if let (Some(na), Some(nb)) = (src_nt_of(a), src_nt_of(b)) {
                out.junction = src_nt.get(na..nb + 3).map(str::to_string);
                out.cdr3 = src_nt.get(na + 3..nb).map(str::to_string);
            }
            out.junction_filled = (a..=b).filter(|&s| to_read(s).is_none()).count();
            if out.junction_filled > 0 {
                out.notes.push(if out.junction_filled == 1 {
                    "1 junction residue comes from the germline, not the read.".to_string()
                } else {
                    format!("{} junction residues come from the germline, not the read.", out.junction_filled)
                });
            }
        }
    }

    let (ds, de) = (imgt.result.query_start, imgt.result.query_end + 1);
    out.properties = Some(properties(&sb[ds..de]));
    let filled_in_domain = (ds..de).filter(|&s| to_read(s).is_none()).count();
    // only worth a note when a real part of the domain is not from the read
    if filled_in_domain * 10 >= de - ds {
        out.notes.push(format!(
            "Properties use the germline-completed domain ({filled_in_domain} of {} residues filled in from germline).",
            de - ds
        ));
    }
    let c23 = imgt_idx(23);
    let pos_label = |k: usize| pos_of_src.get(&k).cloned().unwrap_or_default();
    // liabilities and Vernier residues: only those present in the read
    out.liabilities = liabilities(sb, ds..de, &region_of_src, &pos_label, &|k| Some(k) == c23 || Some(k) == c104)
        .into_iter()
        .filter_map(|mut l| {
            let qs = to_read(l.start)?;
            to_read(l.end - 1)?;
            l.end = qs + (l.end - l.start);
            l.start = qs;
            Some(l)
        })
        .collect();
    out.vernier = vernier(&src_aa, imgt.result.chain).into_iter().filter_map(to_read).collect();

    if let Some(c) = completed.as_mut() {
        c.domain_start = ds;
        c.domain_end = de;
        c.aa_offset = off;
        let mut num: Vec<Numbered> = pos_of_src
            .iter()
            .map(|(&s, p)| Numbered { aa_index: s, position: p.clone(), region: region_of_src(s) })
            .collect();
        num.sort_by_key(|n| n.aa_index);
        c.numbering = num;
    }
}

/// Vernier zone (Foote & Winter 1992), in Kabat numbering.
const VERNIER_HEAVY: [u8; 16] = [2, 27, 28, 29, 30, 47, 48, 49, 67, 69, 71, 73, 78, 93, 94, 103];
const VERNIER_LIGHT: [u8; 14] = [2, 4, 35, 36, 46, 47, 48, 49, 64, 66, 68, 69, 71, 98];

/// Residue indices at Vernier positions, found by numbering the antibody with Kabat.
fn vernier(aa: &str, chain: Chain) -> Vec<usize> {
    let set: &[u8] = match chain {
        Chain::IGH => &VERNIER_HEAVY,
        Chain::IGK | Chain::IGL => &VERNIER_LIGHT,
        _ => return Vec::new(),
    };
    let Ok(k) = number(aa, &[chain], Scheme::Kabat) else { return Vec::new() };
    k.result
        .positions
        .iter()
        .enumerate()
        .filter(|(_, p)| p.insertion.is_none() && set.contains(&p.number))
        .map(|(i, _)| k.result.query_start + i)
        .collect()
}

#[derive(Debug, Clone, serde::Deserialize)]
pub struct InputRecord {
    pub id: String,
    pub sequence: String,
    #[serde(default)]
    pub overrides: Overrides,
}

pub fn annotate_records(records: &[InputRecord], scheme: &str) -> Vec<Annotation> {
    records
        .iter()
        .map(|r| annotate_record_with(&r.id, &r.sequence, scheme, &r.overrides))
        .collect()
}

pub fn annotate_text(text: &str, scheme: &str) -> Vec<Annotation> {
    crate::seq::parse_fasta(text)
        .iter()
        .map(|(id, s)| annotate_record(id, s, scheme))
        .collect()
}
