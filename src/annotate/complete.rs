//! Germline completion of the V(D)J, the germline-reverted sequence and isotype labels.

use super::{Column, Completion, Ends, GeneHit};
use crate::refs::{refs, Allele};
use crate::seq::translate;

/// The V(D)J region with missing 5' V and 3' J bases restored from germline (e.g. 10x truncation),
/// from codon 1 of FR1 to the end of J, trimmed to whole codons. `ends`: the user's choices
/// (cut more read bases, don't fill from germline); without fill the 5' end starts at the
/// next whole codon. `good`: the read's good part by quality (`quality::good_part`); bases
/// outside it are cut like the user's cuts, unless the user keeps them.
pub(super) fn complete(q: &[u8], v: &GeneHit, j: Option<&GeneHit>, va: &Allele, ja: Option<&Allele>, ends: &Ends, good: Option<(usize, usize)>) -> Option<Completion> {
    let mut nt = Vec::new();
    let mut notes = Vec::new();
    // 5': germline bases before the V alignment. Query bases just upstream of the alignment
    // occupy those positions (local alignment drops mismatched end bases), so keep them and
    // only take germline for what the read really lacks.
    let k5 = v.g_start.min(v.q_start);
    let q_end = j.map_or(q.len(), |j| j.q_end);
    // the read part, before the user's cuts: read_start..read_end, at germline V position g5
    let g5 = v.g_start - k5;
    let mut read_start = v.q_start - k5;
    let (mut read_end, mut missing_3) = match (j, ja) {
        (Some(j), Some(ja)) => {
            let k3 = (ja.seq.len() - j.g_end).min(q.len() - j.q_end);
            (j.q_end + k3, ja.seq.len() - j.g_end - k3)
        }
        _ => (q_end, 0),
    };
    let (read_from, read_to) = (read_start, read_end);
    // low-quality read ends, cut unless the user keeps them (or cuts more)
    let (q5, q3) = match good.filter(|_| !ends.keep_low_quality) {
        Some((a, b)) => (a.saturating_sub(read_from), read_to.saturating_sub(b)),
        None => (0, 0),
    };
    let cut_5 = ends.cut_5.max(q5).min(read_end.saturating_sub(read_start + 30));
    read_start += cut_5;
    let cut_3 = ends.cut_3.max(q3).min(read_end.saturating_sub(read_start + 30));
    let low_quality_5 = if q5 > ends.cut_5 { cut_5 } else { 0 };
    let low_quality_3 = if q3 > ends.cut_3 { cut_3 } else { 0 };
    read_end -= cut_3;
    if ja.is_some() {
        missing_3 += cut_3;
    }
    let missing_5 = g5 + cut_5;
    let added_5 = if ends.no_fill_5 {
        read_start += (3 - missing_5 % 3) % 3; // start at a whole codon
        0
    } else {
        missing_5
    };
    let added_3 = if ends.no_fill_3 { 0 } else { missing_3 };
    nt.extend_from_slice(&va.seq[..added_5]);
    if added_5 > 0 {
        notes.push(format!("added {} nt of {} at the 5' end", added_5, va.name));
    }
    nt.extend_from_slice(&q[read_start..read_end]);
    if let Some(ja) = ja.filter(|_| added_3 > 0) {
        nt.extend_from_slice(&ja.seq[ja.seq.len() - added_3..]);
        notes.push(format!("added {} nt of {} at the 3' end", added_3, ja.name));
    }
    if j.is_none() {
        notes.push("no J gene: 3' end left as is".into());
    }
    if ends.no_fill_5 && missing_5 > 0 {
        notes.push(format!("5' end not filled from germline (you chose so): {missing_5} nt of V missing"));
    }
    if ends.no_fill_3 && missing_3 > 0 {
        notes.push(format!("3' end not filled from germline (you chose so): {missing_3} nt of J missing"));
    }
    if low_quality_5 + low_quality_3 > 0 {
        notes.push(format!("left out low-quality read ends: {low_quality_5} nt at the 5' end and {low_quality_3} nt at the 3' end"));
    }
    let (by_you_5, by_you_3) = (if low_quality_5 > 0 { 0 } else { cut_5 }, if low_quality_3 > 0 { 0 } else { cut_3 });
    if by_you_5 + by_you_3 > 0 {
        notes.push(format!("you cut {by_you_5} nt at the 5' end and {by_you_3} nt at the 3' end of the read"));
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
        read_from,
        read_to,
        cut_5,
        cut_3,
        low_quality_5,
        low_quality_3,
        notes,
    })
}

/// Isotype (IG heavy), light-chain type or TR constant gene from the tied C alleles.
pub(super) fn isotype(ties: &[String]) -> String {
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

/// Germline-reverted V(D)J: germline where a gene is assigned, the read in the N regions,
/// extended to the whole V(D)J (germline V before the alignment, germline J after it).
pub(super) fn germline_reverted(cols: &[Column], v: &GeneHit, j: Option<&GeneHit>) -> (String, String) {
    let r = refs();
    let v_allele = &r.alleles[v.allele];
    let span_cols: Vec<&Column> = cols.iter().filter(|c| matches!(c.s, 'V' | 'N' | 'D' | 'J')).collect();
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
    let aa = translate(germ.as_bytes(), 0);
    (germ, aa)

}
