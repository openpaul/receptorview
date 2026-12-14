//! Gene assignment: align the query against candidate alleles and pick the best (or chosen) one.

use super::{Alternative, GeneHit};
use crate::align::{local, Aln, NT};
use crate::refs::{refs, Allele, Segment};

const V_CANDIDATES: usize = 40;
/// Short, weak V hits (score below CONFIDENT_V_SCORE) must be near-identical: unrelated genes
/// (e.g. a TCR read against an IG-only reference) align locally over 35-45 nt at 60-71%
/// identity. Longer alignments are accepted at any identity, so heavily mutated V genes
/// (30% and more, as in VRC01-class antibodies) are still called.
const CONFIDENT_V_SCORE: i32 = 150;
const SHORT_V_IDENTITY: f64 = 0.8;
/// About 15 matching nt net; short reads (e.g. 100 bp of FR3-CDR3-FR4) carry little V.
const MIN_V_SCORE: i32 = 60;

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Trim {
    None,
    End,
    Start,
}

const TRIM_RUN: usize = 4;

pub(super) type Scored = (Aln, usize, &'static Allele);

/// Align `q` against every candidate; best first.
pub(super) fn score_all(q: &[u8], cands: impl Iterator<Item = (usize, &'static Allele)>, scoring: &crate::align::Scoring, trim: Trim) -> Vec<Scored> {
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
pub(super) fn pick(q: &[u8], hits: &[Scored], forced: Option<&str>) -> Option<GeneHit> {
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
pub(super) fn offset_hit(mut h: GeneHit, offset: usize) -> GeneHit {
    h.q_start += offset;
    h.q_end += offset;
    if let Some(a) = h.aln.as_mut() {
        a.q_start += offset;
        a.q_end += offset;
    }
    h
}

pub(super) fn assign_v(q: &[u8], forced: Option<&str>) -> Option<GeneHit> {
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
