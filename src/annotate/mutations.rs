//! Somatic mutations against the assigned V and J genes, in nucleotides and amino acids.

use super::{AaMutation, Annotation, GeneHit, GermlineMap, Mutation, Shm};
use crate::refs::refs;
use crate::seq::codon_to_aa;

/// Fills `mutations`, `aa_mutations`, `germline_aa` and `shm` (needs `aa`, `frame`, `regions`
/// and `numbering` already set).
pub(super) fn mutations(out: &mut Annotation, q: &[u8], v: &GeneHit, j: Option<&GeneHit>, gmap: &GermlineMap) {
    let r = refs();
    let n = q.len();
    let frame = out.frame;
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
    for (seg, hit) in [('V', Some(v)), ('J', j)] {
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
                                aa_change = format!("{}{}{}", ga as char, pos_at(out, Some(k)), qa as char);
                            }
                        }
                    }
                    let region = region_at(out, k);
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
                        position: pos_at(out, k),
                        region,
                        aa_change,
                        quality: None,
                    });
                }
                (Some(a), None) => {
                    last_q = a + 1;
                    if seg == 'V' {
                        shm.insertions += 1;
                    }
                    let k = aa_idx(a);
                    muts.push(Mutation { segment: seg, q_pos: a as i64, g_pos: 0, from: '-', to: q[a] as char, kind: 'I', region: region_at(out, k), position: pos_at(out, k), aa_change: String::new(), quality: None });
                }
                (None, Some(b)) => {
                    if seg == 'V' {
                        shm.deletions += 1;
                    }
                    let k = aa_idx(last_q);
                    muts.push(Mutation { segment: seg, q_pos: -1, g_pos: b + 1, from: allele.seq[b] as char, to: '-', kind: 'D', region: region_at(out, k), position: pos_at(out, k), aa_change: String::new(), quality: None });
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
                aa_muts.push(AaMutation { aa_index: k, position: pos_at(out, Some(k)), region: region_at(out, Some(k)), from: ga, to: qa });
            }
        }
    }
    shm.v_frequency = if shm.v_aligned > 0 { shm.v_mutations as f64 / shm.v_aligned as f64 } else { 0.0 };
    shm.v_aa_frequency = if shm.v_aa_aligned > 0 { shm.v_aa_mutations as f64 / shm.v_aa_aligned as f64 } else { 0.0 };
    out.germline_aa = germline_aa;
    out.mutations = muts;
    out.aa_mutations = aa_muts;
    out.shm = Some(shm);

}
