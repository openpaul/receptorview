//! Germline completion of the V(D)J, the germline-reverted sequence and isotype labels.

use super::{Column, Completion, GeneHit};
use crate::refs::{refs, Allele};
use crate::seq::translate;

/// The V(D)J region with missing 5' V and 3' J bases restored from germline (e.g. 10x truncation),
/// from codon 1 of FR1 to the end of the J gene, trimmed to whole codons.
pub(super) fn complete(q: &[u8], v: &GeneHit, j: Option<&GeneHit>, va: &Allele, ja: Option<&Allele>) -> Option<Completion> {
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
