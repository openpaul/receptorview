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
const MIN_V_SCORE: i32 = 150;
const MIN_J_SCORE: i32 = 35;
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
    pub notes: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Default)]
pub struct Annotation {
    pub id: String,
    pub input_type: String,
    pub sequence: String,
    pub rev_comp: bool,
    pub locus: Option<String>,
    pub chain: Option<String>,
    pub v: Option<GeneHit>,
    pub d: Option<GeneHit>,
    pub j: Option<GeneHit>,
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

fn with_annotator<T>(chains: &[Chain], scheme: Scheme, f: impl FnOnce(&Annotator) -> T) -> Option<T> {
    let key = (format!("{chains:?}"), format!("{scheme:?}"));
    ANNOTATORS.with(|m| {
        let mut m = m.borrow_mut();
        let a = m
            .entry(key)
            .or_insert_with(|| Annotator::new(chains, scheme, None).ok());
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
        .map(|h| Alternative { call: h.2.name.clone(), score: h.0.score, identity: identity(&h.0, h.2) })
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
    let hits = score_all(q, picked.into_iter().map(|i| (i, &r.alleles[i])), &NT, Trim::End);
    pick(q, &hits, forced).filter(|h| forced.is_some() || h.score >= MIN_V_SCORE)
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
}

pub fn annotate_record(id: &str, raw: &str, scheme_name: &str) -> Annotation {
    annotate_record_with(id, raw, scheme_name, &Overrides::default())
}

pub fn annotate_record_with(id: &str, raw: &str, scheme_name: &str, ov: &Overrides) -> Annotation {
    let (seq, kind) = clean(raw);
    let mut out = Annotation { id: id.to_string(), ..Default::default() };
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
    finish_numbering(&mut out, &ALL_CHAINS, scheme, None);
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
            None => "no V gene found".into(),
        });
        out.aa = translate(&q, 0);
        return out;
    };
    let v_allele = &r.alleles[v.allele];
    let locus = v_allele.locus.clone();
    out.locus = Some(locus.clone());

    // J: search downstream of the V alignment (allowing a little overlap)
    let j_from = v.q_end.saturating_sub(20);
    let j_hits = score_all(&q[j_from..], r.of(&locus, Segment::J), &NT, Trim::Start);
    let j = pick(&q[j_from..], &j_hits, ov.j.as_deref())
        .filter(|h| ov.j.is_some() || h.score >= MIN_J_SCORE)
        .map(|h| offset_hit(h, j_from));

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
    for i in tail..n {
        cols.push(Column { q: q[i] as char, g: ' ', s: '3', i: i as i64 });
    }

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

    // numbering on the translated query, restricted to the V gene's chain
    let chains: Vec<Chain> = chain_of(&locus).into_iter().collect();
    let chains = if chains.is_empty() { ALL_CHAINS.to_vec() } else { chains };
    finish_numbering(&mut out, &chains, scheme, Some(frame));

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
    let gframe = (3 - v.g_start % 3) % 3;
    out.germline_translation = Some(translate(germ.as_bytes(), gframe));
    out.germline_nt = Some(germ);

    out.completed = complete(&q, &v, j.as_ref(), v_allele, j.as_ref().map(|j| &r.alleles[j.allele]));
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
    Some(Completion {
        nt: String::from_utf8(nt).ok()?,
        aa,
        added_5prime: added_5,
        added_3prime: added_3,
        trimmed_5prime: read_start,
        trimmed_3prime,
        notes,
    })
}

/// Number `out.aa`, fill regions, junction/CDR3, conserved residues, properties and liabilities.
fn finish_numbering(out: &mut Annotation, chains: &[Chain], scheme: Scheme, frame: Option<usize>) {
    let aa = out.aa.clone();
    let nt_of = |k: usize| frame.map(|f| f + 3 * k);
    // IMGT numbering always (junction / CDR3 are IMGT-defined, as in AIRR)
    let imgt = match number(&aa, chains, Scheme::IMGT) {
        Ok(x) => x,
        Err(e) => {
            out.notes.push(format!("numbering failed: {e}"));
            out.properties = Some(properties(aa.as_bytes()));
            return;
        }
    };
    out.chain = Some(format!("{:?}", imgt.result.chain));
    out.numbering_confidence = Some(imgt.result.confidence);
    let display = if scheme == Scheme::IMGT {
        None
    } else {
        match number(&aa, chains, scheme) {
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
    let region_name = |k: usize| {
        disp.regions.iter().find(|r| k >= r.1 && k < r.2).map_or(String::new(), |r| r.0.clone())
    };
    out.numbering = disp
        .result
        .positions
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let k = disp.result.query_start + i;
            Numbered { aa_index: k, position: p.to_string(), region: region_name(k) }
        })
        .collect();
    let seq = out.sequence.clone();
    out.regions = disp
        .regions
        .iter()
        .filter(|r| r.2 > r.1)
        .map(|(name, s, e)| {
            let (ns, ne) = match (nt_of(*s), nt_of(*e)) {
                (Some(a), Some(b)) => (a, b.min(seq.len())),
                _ => (0, 0),
            };
            RegionSpan {
                name: name.clone(),
                aa_start: *s,
                aa_end: *e,
                nt_start: ns,
                nt_end: ne,
                aa: aa[*s..*e].to_string(),
                nt: seq.get(ns..ne).unwrap_or("").to_string(),
            }
        })
        .collect();

    // IMGT anchors: 23/104 Cys, 118 Trp/Phe
    let imgt_idx = |num: u8| {
        imgt.result
            .positions
            .iter()
            .position(|p| p.number == num && p.insertion.is_none())
            .map(|i| imgt.result.query_start + i)
    };
    let (c104, w118) = (imgt_idx(104), imgt_idx(118));
    let ab = aa.as_bytes();
    out.conserved_cys = c104.map(|k| ab[k] == b'C');
    out.conserved_trp_phe = w118.map(|k| matches!(ab[k], b'W' | b'F'));
    if let (Some(a), Some(b)) = (c104, w118) {
        if b > a {
            out.junction_aa = Some(aa[a..=b].to_string());
            out.cdr3_aa = Some(aa[a + 1..b].to_string());
            if let (Some(na), Some(nb)) = (nt_of(a), nt_of(b)) {
                out.junction = seq.get(na..nb + 3).map(str::to_string);
                out.cdr3 = seq.get(na + 3..nb).map(str::to_string);
            }
        }
    }

    let (ds, de) = (imgt.result.query_start, imgt.result.query_end + 1);
    out.properties = Some(properties(&ab[ds..de]));
    let c23 = imgt_idx(23);
    let pos_label = |k: usize| out.numbering.iter().find(|x| x.aa_index == k).map_or(String::new(), |x| x.position.clone());
    out.liabilities = liabilities(ab, ds..de, &region_name, &pos_label, &|k| Some(k) == c23 || Some(k) == c104);
    out.vernier = vernier(&aa, imgt.result.chain);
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
