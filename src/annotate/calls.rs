//! Gene calls: orientation and the V, D, J and C hits (protein: V and J). Nearly all of an
//! annotation's time goes into these alignments, and they don't depend on the numbering
//! scheme, so they are kept per sequence: a new scheme only numbers again.

use super::assign::{assign_aa, assign_v, offset_hit, pick, score_all, Trim};
use super::{GeneHit, Overrides, MIN_C_LEN, MIN_C_SCORE, MIN_D_MATCHES, MIN_J_SCORE, SHORT_V, SOLID_J_IDENTITY, SOLID_J_LEN, SOLID_V_IDENTITY, SOLID_V_LEN};
use crate::align::{NT, NT_UNGAPPED};
use crate::refs::{refs, Refs, Segment};
use crate::seq::revcomp;
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

#[derive(Clone)]
pub(super) struct NtCalls {
    /// the read as annotated (reverse-complemented if need be)
    pub q: Vec<u8>,
    pub rev_comp: bool,
    pub v: Option<GeneHit>,
    pub j: Option<GeneHit>,
    pub d: Option<GeneHit>,
    pub c: Option<GeneHit>,
    /// a short V hit without a convincing J behind it: reported as no V
    pub unsure: bool,
}

/// What the calls depend on: the germline set (sets are never freed, so its address names
/// it), the loci switched off, the sequence and the alleles chosen by hand.
#[derive(PartialEq, Eq, Hash)]
struct Key {
    refs: usize,
    off: Vec<String>,
    protein: bool,
    seq: Vec<u8>,
    chosen: [Option<String>; 4],
}

enum Calls {
    Nt(NtCalls),
    Aa(Option<GeneHit>, Option<GeneHit>),
}

/// Kept calls, at most this many (a few kB each); then the cache starts again.
const MAX_KEPT: usize = 20_000;

thread_local! {
    static KEPT: RefCell<HashMap<Key, Rc<Calls>>> = RefCell::new(HashMap::new());
}

/// Forget the kept calls (tests compare with annotating from scratch).
pub fn forget() {
    KEPT.with_borrow_mut(|k| k.clear());
}

fn kept(protein: bool, seq: &[u8], ov: &Overrides, make: impl FnOnce() -> Calls) -> Rc<Calls> {
    let key = Key {
        refs: refs() as *const Refs as usize,
        off: crate::refs::loci_off(),
        protein,
        seq: seq.to_vec(),
        chosen: [ov.v.clone(), ov.d.clone(), ov.j.clone(), ov.c.clone()],
    };
    if let Some(c) = KEPT.with_borrow(|k| k.get(&key).cloned()) {
        return c;
    }
    let c = Rc::new(make());
    KEPT.with_borrow_mut(|k| {
        if k.len() >= MAX_KEPT {
            k.clear();
        }
        k.insert(key, c.clone());
    });
    c
}

/// The calls for a nucleotide sequence.
pub(super) fn nt(seq: &[u8], ov: &Overrides) -> NtCalls {
    match &*kept(false, seq, ov, || Calls::Nt(nt_calls(seq, ov))) {
        Calls::Nt(c) => c.clone(),
        Calls::Aa(..) => unreachable!(),
    }
}

/// V and J for a protein.
pub(super) fn aa(seq: &[u8], ov: &Overrides) -> (Option<GeneHit>, Option<GeneHit>) {
    match &*kept(true, seq, ov, || {
        let v = assign_aa(seq, Segment::V, None, ov.v.as_deref());
        let locus = v.as_ref().map(|v| refs().alleles[v.allele].locus.clone());
        let j = v.as_ref().and_then(|v| {
            let from = v.q_end.saturating_sub(5);
            assign_aa(&seq[from..], Segment::J, locus.as_deref(), ov.j.as_deref()).map(|h| offset_hit(h, from))
        });
        Calls::Aa(v, j)
    }) {
        Calls::Aa(v, j) => (v.clone(), j.clone()),
        Calls::Nt(..) => unreachable!(),
    }
}

fn nt_calls(seq: &[u8], ov: &Overrides) -> NtCalls {
    let r = refs();
    // orientation: whichever strand shares more V k-mers
    let rc = revcomp(seq);
    let fwd_best = r.v_candidates(seq).first().map_or(0, |c| c.1);
    let rev_best = r.v_candidates(&rc).first().map_or(0, |c| c.1);
    let (q, rev_comp) = if rev_best > fwd_best { (rc, true) } else { (seq.to_vec(), false) };
    let mut out = NtCalls { q, rev_comp, v: None, j: None, d: None, c: None, unsure: false };
    let q = &out.q;

    let Some(v) = assign_v(q, ov.v.as_deref()) else { return out };
    let locus = r.alleles[v.allele].locus.clone();
    let v_len = v.q_end - v.q_start;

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
        out.unsure = true;
        out.v = Some(v);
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
    out.v = Some(v);
    out.j = j;
    out.d = d;
    out.c = c;
    out
}
