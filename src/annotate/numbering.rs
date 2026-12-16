//! Numbering (immunum) and everything mapped from it: regions, junction, anchors, properties,
//! liabilities and Vernier residues.

use super::{Annotation, Completion, Numbered, RegionSpan};
use crate::props::{liabilities, properties};
use immunum::{Annotator, Chain, NumberingResult, Scheme};
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

/// Display name of a region (`fwr1` → `FR1`).
pub fn region_label(name: &str) -> &'static str {
    match name {
        "fwr1" => "FR1",
        "cdr1" => "CDR1",
        "fwr2" => "FR2",
        "cdr2" => "CDR2",
        "fwr3" => "FR3",
        "cdr3" => "CDR3",
        "fwr4" => "FR4",
        _ => "",
    }
}

thread_local! {
    static ANNOTATORS: RefCell<HashMap<(String, String), Option<Annotator>>> = RefCell::new(HashMap::new());
}

pub(super) fn chain_of(locus: &str) -> Option<Chain> {
    locus.parse().ok()
}

pub(super) const ALL_CHAINS: [Chain; 7] = [Chain::IGH, Chain::IGK, Chain::IGL, Chain::TRA, Chain::TRB, Chain::TRG, Chain::TRD];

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

thread_local! {
    /// immunum's results by protein, chains and scheme: the same protein is numbered again
    /// when only the scheme changes (IMGT and the Vernier residues' Kabat stay the same) or the
    /// germline set does (the completed protein is mostly the same).
    static NUMBERED: RefCell<HashMap<(String, String, String), Rc<Result<Rc<NumberingOut>, String>>>> = RefCell::new(HashMap::new());
}

/// Numberings kept, at most (about 1 kB each); then the cache starts again.
const MAX_NUMBERED: usize = 60_000;

/// Forget the kept numberings (tests compare with numbering from scratch).
pub fn forget() {
    NUMBERED.with_borrow_mut(|k| k.clear());
}

fn number(aa: &str, chains: &[Chain], scheme: Scheme) -> Result<Rc<NumberingOut>, String> {
    let key = (aa.to_string(), format!("{chains:?}"), format!("{scheme:?}"));
    let kept = NUMBERED.with_borrow(|k| k.get(&key).cloned());
    let res = kept.unwrap_or_else(|| {
        let res = Rc::new(number_now(aa, chains, scheme).map(Rc::new));
        NUMBERED.with_borrow_mut(|k| {
            if k.len() >= MAX_NUMBERED {
                k.clear();
            }
            k.insert(key, res.clone());
        });
        res
    });
    match &*res {
        Ok(n) => Ok(n.clone()),
        Err(e) => Err(e.clone()),
    }
}

fn number_now(aa: &str, chains: &[Chain], scheme: Scheme) -> Result<NumberingOut, String> {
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

/// Number the sequence and map regions, positions, junction, properties, liabilities and Vernier
/// residues onto `out.aa`.
///
/// For nucleotide reads with a germline-completed V(D)J (`completed`), the completed protein is
/// numbered instead of the read, so a short fragment (e.g. end of FR3 + CDR3) still gets full
/// numbering; `off` is the completed-protein index of read residue 0. Results are reported in read
/// coordinates; residues that exist only in the completed sequence are counted as germline-filled.
pub(super) fn finish_numbering(out: &mut Annotation, chains: &[Chain], scheme: Scheme, frame: Option<usize>, completed: Option<&mut Completion>, off: i64) {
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
    let to_read_regions = |regions: &[(String, usize, usize)]| -> Vec<RegionSpan> {
        regions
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
        .collect()
    };
    out.regions = to_read_regions(&disp.regions);
    if display.is_some() {
        out.regions_imgt = to_read_regions(&imgt.regions);
    }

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
            out.cdr3_imgt = Some((a + 1, b));
            if let (Some(qa), Some(qb), Some(f)) = (to_read(a), to_read(b), frame) {
                let (na, nb) = (f + 3 * qa, f + 3 * qb + 3);
                out.junction_q = (nb <= read_nt.len()).then_some((na, nb));
            }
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
