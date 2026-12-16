//! Downloads: AIRR rearrangement TSV, germline-completed FASTA and JSON.

use crate::annotate::{Annotation, GeneHit};
use crate::seq::revcomp;
use std::collections::HashMap;

const AIRR_COLUMNS: [&str; 82] = [
    "sequence_id", "sequence", "rev_comp", "productive", "locus", "v_call", "d_call", "j_call", "c_call", "cell_id", "clone_id",
    "sequence_alignment", "germline_alignment", "junction", "junction_aa", "junction_length", "v_cigar", "d_cigar", "j_cigar",
    "stop_codon", "vj_in_frame", "v_score", "v_identity", "d_score", "d_identity", "j_score", "j_identity",
    "v_sequence_start", "v_sequence_end", "v_germline_start", "v_germline_end",
    "d_sequence_start", "d_sequence_end", "d_germline_start", "d_germline_end",
    "j_sequence_start", "j_sequence_end", "j_germline_start", "j_germline_end",
    "c_score", "c_identity", "c_sequence_start", "c_sequence_end", "c_germline_start", "c_germline_end",
    "fwr1", "fwr1_aa", "cdr1", "cdr1_aa", "fwr2", "fwr2_aa", "cdr2", "cdr2_aa", "fwr3", "fwr3_aa", "cdr3", "cdr3_aa", "fwr4", "fwr4_aa",
    "sequence_aa", "germline_reverted", "germline_reverted_aa", "completed_sequence", "completed_sequence_aa", "completion_note",
    "v_mutations", "v_mutation_frequency", "v_mutations_aa", "r_cdr", "s_cdr", "r_fwr", "s_fwr", "numbering_scheme", "region_definition", "germline_reference", "input_v_call", "input_d_call", "input_j_call",
    "curation_status", "curation_note", "curation_edits", "sequence_original",
];

/// The first word of a sequence name: AIRR ids and FASTA headers stop at whitespace.
pub fn first_word(id: &str) -> &str {
    id.split_whitespace().next().unwrap_or("sequence")
}

/// A file-name-safe version of a sequence name.
pub fn file_stem(id: &str) -> String {
    let s: String = first_word(id).chars().map(|c| if c.is_alphanumeric() || matches!(c, '_' | '.' | '-') { c } else { '_' }).collect();
    if s.is_empty() { "sequence".into() } else { s }
}

fn tf(b: Option<bool>) -> String {
    b.map_or(String::new(), |b| if b { "T" } else { "F" }.into())
}

/// AIRR rearrangement TSV (plus cell_id, clone_id, completed and germline-reverted sequences).
/// `cell_ids`: one per record, the receptor's cell id (paired chains share one).
/// AIRR rearrangements; `imgt`: FR/CDR columns by IMGT, else by the chosen numbering scheme.
pub fn airr_tsv(rs: &[Annotation], cell_ids: &[Option<String>], imgt: bool) -> String {
    let mut out = AIRR_COLUMNS.join("\t");
    out.push('\n');
    for (k, r) in rs.iter().enumerate() {
        let mut o: HashMap<&str, String> = HashMap::new();
        let mut set = |k: &'static str, v: Option<String>| {
            if let Some(v) = v {
                o.insert(k, v);
            }
        };
        let nt = r.input_type == "nt";
        set("sequence_id", Some(first_word(&r.id).into()));
        set("cell_id", cell_ids.get(k).cloned().flatten().or_else(|| r.meta.get("cell_id").cloned()));
        set("clone_id", r.meta.get("clone_id").cloned());
        for k in ["input_v_call", "input_d_call", "input_j_call"] {
            set(k, r.meta.get(k).cloned());
        }
        set("curation_status", Some(r.curation.status.as_str().into()));
        set("curation_note", Some(r.curation.note.replace(['\t', '\n', '\r'], " ")).filter(|n| !n.is_empty()));
        set("curation_edits", Some(r.edits.clone()).filter(|e| !e.is_empty()));
        set("sequence_original", r.original_sequence.clone());
        set("sequence", Some(if nt && r.rev_comp { String::from_utf8(revcomp(r.sequence.as_bytes())).unwrap() } else { r.sequence.clone() }));
        set("rev_comp", Some(tf(Some(r.rev_comp))));
        set("productive", Some(tf(r.productive)));
        set("locus", r.locus.clone().or(r.chain.clone()));
        set("junction", r.junction.clone());
        set("junction_aa", r.junction_aa.clone());
        set("junction_length", r.junction.as_ref().map(|j| j.len().to_string()));
        set("stop_codon", Some(tf(r.stop_codon)));
        set("vj_in_frame", Some(tf(r.vj_in_frame)));
        set("sequence_aa", Some(r.aa.clone()));
        set("germline_reverted", r.germline_nt.clone());
        set("germline_reverted_aa", r.germline_translation.clone());
        set("completed_sequence", r.completed.as_ref().map(|c| c.nt.clone()));
        set("completed_sequence_aa", r.completed.as_ref().map(|c| c.aa.clone()));
        set("completion_note", r.completed.as_ref().map(|c| c.notes.join("; ")));
        if let Some(s) = &r.shm {
            set("v_mutations", Some(s.v_mutations.to_string()));
            set("v_mutation_frequency", Some(format!("{:.4}", s.v_frequency)));
            set("r_cdr", Some(s.r_cdr.to_string()));
            set("s_cdr", Some(s.s_cdr.to_string()));
            set("r_fwr", Some(s.r_fr.to_string()));
            set("s_fwr", Some(s.s_fr.to_string()));
        }
        if !r.aa_mutations.is_empty() {
            set("v_mutations_aa", Some(r.aa_mutations.iter().map(|m| format!("{}{}{}", m.from, m.position, m.to)).collect::<Vec<_>>().join(",")));
        }
        set("numbering_scheme", Some(r.scheme.clone()));
        // which numbering the FR/CDR columns follow
        set("region_definition", Some(if imgt || r.regions_imgt.is_empty() { "imgt".into() } else { r.scheme.clone() }));
        set("germline_reference", Some(r.reference.clone()));
        for (p, h) in [("v", &r.v), ("d", &r.d), ("j", &r.j), ("c", &r.c)] {
            if let Some(h) = h {
                hit(&mut o, p, h);
            }
        }
        let regions = export_regions(r, imgt);
        for (name, n, a) in &regions {
            let (k, ka) = region_keys(name);
            o.insert(k, n.clone());
            o.insert(ka, a.clone());
        }
        // a CDR3 the read doesn't cover (filled from germline) still gets its IMGT sequence
        if !regions.iter().any(|g| g.0 == "cdr3") && (imgt || r.scheme == "imgt") {
            o.insert("cdr3", r.cdr3.clone().unwrap_or_default());
            o.insert("cdr3_aa", r.cdr3_aa.clone().unwrap_or_default());
        }
        let row: Vec<String> = AIRR_COLUMNS.iter().map(|c| o.get(c).map_or(String::new(), |v| v.replace(['\t', '\n'], " "))).collect();
        out.push_str(&row.join("\t"));
        out.push('\n');
    }
    out
}

/// The FR/CDR columns of `r` as (region, nt, aa): all from one definition (the chosen scheme's,
/// or IMGT's when `imgt`), cut from the read one after another, so together they are the
/// V(D)J the read covers, without gaps or overlaps. With IMGT regions the CDR3 is the junction
/// without its anchors, as AIRR defines it, also when the junction is out of frame (FR4 is
/// then read in the J's frame).
pub fn export_regions(r: &Annotation, imgt: bool) -> Vec<(String, String, String)> {
    let use_imgt = imgt && !r.regions_imgt.is_empty();
    let spans = if use_imgt { &r.regions_imgt } else { &r.regions };
    if r.input_type != "nt" {
        return spans.iter().map(|g| (g.name.clone(), String::new(), g.aa.clone())).collect();
    }
    let mut b: Vec<(String, usize, usize)> = spans.iter().map(|g| (g.name.clone(), g.nt_start, g.nt_end)).collect();
    if use_imgt || r.scheme == "imgt" {
        if let (Some((ja, jb)), Some(k)) = (r.junction_q, b.iter().position(|g| g.0 == "cdr3")) {
            b[k].1 = ja + 3;
            b[k].2 = jb - 3;
            if k > 0 {
                b[k - 1].2 = ja + 3;
            }
            if k + 1 < b.len() {
                b[k + 1].1 = jb - 3;
            }
        }
    }
    // one after another: each region starts where the one before ends
    for k in 1..b.len() {
        b[k].1 = b[k - 1].2;
        b[k].2 = b[k].2.max(b[k].1);
    }
    let seq = r.sequence.as_bytes();
    b.into_iter()
        .filter(|g| g.2 > g.1)
        .map(|(name, s, e)| {
            let nt = seq.get(s..e.min(seq.len())).unwrap_or(&[]);
            (name, String::from_utf8_lossy(nt).into_owned(), crate::seq::translate(nt, 0))
        })
        .collect()
}

fn region_keys(name: &str) -> (&'static str, &'static str) {
    match name {
        "fwr1" => ("fwr1", "fwr1_aa"),
        "cdr1" => ("cdr1", "cdr1_aa"),
        "fwr2" => ("fwr2", "fwr2_aa"),
        "cdr2" => ("cdr2", "cdr2_aa"),
        "fwr3" => ("fwr3", "fwr3_aa"),
        "cdr3" => ("cdr3", "cdr3_aa"),
        _ => ("fwr4", "fwr4_aa"),
    }
}

fn hit(o: &mut HashMap<&'static str, String>, p: &str, h: &GeneHit) {
    let key = |k: &str| -> &'static str { AIRR_COLUMNS.iter().find(|c| **c == format!("{p}_{k}")).copied().unwrap() };
    o.insert(key("call"), h.ties.join(","));
    o.insert(key("score"), h.score.to_string());
    o.insert(key("identity"), format!("{:.2}", 100.0 * h.identity));
    o.insert(key("sequence_start"), (h.q_start + 1).to_string());
    o.insert(key("sequence_end"), h.q_end.to_string());
    o.insert(key("germline_start"), (h.g_start + 1).to_string());
    o.insert(key("germline_end"), h.g_end.to_string());
}

fn wrap(s: &str, n: usize) -> String {
    s.as_bytes().chunks(n).map(|c| String::from_utf8_lossy(c)).collect::<Vec<_>>().join("\n")
}

/// Germline-completed V(D)J, nucleotides and protein, for each annotated read.
pub fn completed_fasta(rs: &[Annotation]) -> String {
    rs.iter()
        .filter_map(|r| {
            let c = r.completed.as_ref()?;
            let desc = [&r.v, &r.d, &r.j].iter().filter_map(|h| h.as_ref().map(|h| h.call.as_str())).collect::<Vec<_>>().join(" ");
            let fix = if c.notes.is_empty() { String::new() } else { format!(" [{}]", c.notes.join("; ")) };
            let id = first_word(&r.id);
            Some(format!(">{id} {desc}{fix}\n{}\n>{id}_aa {desc}\n{}\n", wrap(&c.nt, 60), wrap(&c.aa, 60)))
        })
        .collect()
}
