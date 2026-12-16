//! Curation: what the user decided about each chain. Its status and note, corrections to the
//! locus and productivity, fixed bases (the original read is kept in the record), and a log
//! of every change. Allele choices and end choices live in `Overrides` (they change the
//! annotation); the log records those too.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Status {
    #[default]
    New,
    Flagged,
    Edited,
    Reviewed,
    Excluded,
}

impl Status {
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "new" => Self::New,
            "flagged" => Self::Flagged,
            "edited" => Self::Edited,
            "reviewed" => Self::Reviewed,
            "excluded" => Self::Excluded,
            _ => return None,
        })
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::New => "new",
            Self::Flagged => "flagged",
            Self::Edited => "edited",
            Self::Reviewed => "reviewed",
            Self::Excluded => "excluded",
        }
    }

    /// A receptor's status from its chains': flagged if any is, reviewed or excluded only
    /// if all are, else edited if any is, else new (still to look at).
    pub fn combine(all: &[Status]) -> Status {
        if all.contains(&Self::Flagged) {
            Self::Flagged
        } else if !all.is_empty() && all.iter().all(|s| *s == Self::Excluded) {
            Self::Excluded
        } else if !all.is_empty() && all.iter().all(|s| *s == Self::Reviewed) {
            Self::Reviewed
        } else if all.contains(&Self::Edited) {
            Self::Edited
        } else {
            Self::New
        }
    }
}

/// A fixed base (or bases): `from` at `pos` of the sequence as it was then became `to`.
/// Empty `from` is an insertion, empty `to` a deletion.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Fix {
    pub pos: usize,
    pub from: String,
    pub to: String,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Curation {
    #[serde(default, skip_serializing_if = "is_new")]
    pub status: Status,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
    /// corrected locus (IGH, IGK …)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub locus: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub productive: Option<bool>,
    /// the sequence after the fixes (oriented as annotated); the record keeps the original
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sequence: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub fixes: Vec<Fix>,
    /// `sequence` runs against the input record (it was reverse-complemented for annotation):
    /// the record's quality scores are read backwards for it
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub reversed: bool,
}

fn is_new(s: &Status) -> bool {
    *s == Status::New
}

impl Curation {
    pub fn is_empty(&self) -> bool {
        self == &Self::default()
    }

    /// Apply a fix to the current sequence (`current`: the annotated sequence when there is
    /// no fix yet). Checks the letters: nucleotides for nt input, amino acids for protein.
    pub fn fix(&mut self, current: &str, pos: usize, len: usize, to: &str, protein: bool) -> Result<Fix, String> {
        let seq = self.sequence.clone().unwrap_or_else(|| current.to_string());
        if pos + len > seq.len() || !seq.is_char_boundary(pos) {
            return Err(format!("position {} is outside the sequence ({} long)", pos + 1, seq.len()));
        }
        let to = to.trim().to_ascii_uppercase();
        let ok = |c: char| if protein { "ACDEFGHIKLMNPQRSTVWY*X".contains(c) } else { "ACGTN".contains(c) };
        if let Some(bad) = to.chars().find(|c| !ok(*c)) {
            return Err(format!("“{bad}” is not {}", if protein { "an amino acid" } else { "a base (A, C, G, T or N)" }));
        }
        if len == 0 && to.is_empty() {
            return Err("nothing to change".into());
        }
        let fix = Fix { pos, from: seq[pos..pos + len].to_string(), to: to.clone() };
        if fix.from == fix.to {
            return Err("that is already the base there".into());
        }
        self.sequence = Some(format!("{}{}{}", &seq[..pos], to, &seq[pos + len..]));
        self.fixes.push(fix.clone());
        Ok(fix)
    }

    /// Undo the last fix; the sequence goes back to the original after the first.
    pub fn undo_fix(&mut self) -> Option<Fix> {
        let f = self.fixes.pop()?;
        let seq = self.sequence.take()?;
        if self.fixes.is_empty() {
            self.reversed = false;
        } else {
            self.sequence = Some(format!("{}{}{}", &seq[..f.pos], f.from, &seq[f.pos + f.to.len()..]));
        }
        Some(f)
    }

    /// One line for the export: what was changed by hand.
    pub fn edits(&self, ov: &crate::annotate::Overrides) -> String {
        let mut out = Vec::new();
        if let Some(l) = &self.locus {
            out.push(format!("locus {l}"));
        }
        if let Some(p) = self.productive {
            out.push(format!("productive {}", if p { "T" } else { "F" }));
        }
        for (seg, c) in [("v", &ov.v), ("d", &ov.d), ("j", &ov.j), ("c", &ov.c)] {
            if let Some(c) = c {
                out.push(format!("{seg}_call {c}"));
            }
        }
        for f in &self.fixes {
            out.push(match (f.from.is_empty(), f.to.is_empty()) {
                (true, _) => format!("{}ins{}", f.pos + 1, f.to),
                (_, true) => format!("{}del{}", f.pos + 1, f.from),
                _ => format!("{}{}>{}", f.pos + 1, f.from, f.to),
            });
        }
        let e = &ov.ends;
        if e.cut_5 > 0 {
            out.push(format!("5' cut {} nt", e.cut_5));
        }
        if e.cut_3 > 0 {
            out.push(format!("3' cut {} nt", e.cut_3));
        }
        if e.no_fill_5 {
            out.push("5' not filled".into());
        }
        if e.no_fill_3 {
            out.push("3' not filled".into());
        }
        if e.keep_low_quality {
            out.push("low-quality ends kept".into());
        }
        out.join("; ")
    }
}

/// One entry of the change log.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Change {
    /// TT.MM.JJJJ HH:MM, as the page gives it
    pub when: String,
    pub sequence_id: String,
    pub change: String,
    #[serde(default)]
    pub before: String,
    #[serde(default)]
    pub after: String,
}

/// The change log as TSV.
pub fn log_tsv(log: &[Change]) -> String {
    let clean = |s: &str| s.replace(['\t', '\n', '\r'], " ");
    let mut out = String::from("when\tsequence_id\tchange\tbefore\tafter\n");
    for c in log {
        out.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", clean(&c.when), clean(&c.sequence_id), clean(&c.change), clean(&c.before), clean(&c.after)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixes_and_undo() {
        let mut c = Curation::default();
        assert!(c.fix("ACGTACGT", 2, 1, "g", false).is_err()); // already G
        c.fix("ACGTACGT", 2, 1, "t", false).unwrap();
        c.fix("ACGTACGT", 4, 0, "AA", false).unwrap();
        c.fix("ACGTACGT", 0, 1, "", false).unwrap();
        assert_eq!(c.sequence.as_deref(), Some("CTTAAACGT"));
        assert!(c.fix("x", 1, 1, "Z", false).unwrap_err().contains("not a base"));
        assert_eq!(c.edits(&Default::default()), "3G>T; 5insAA; 1delA");
        c.undo_fix();
        c.undo_fix();
        assert_eq!(c.sequence.as_deref(), Some("ACTTACGT"));
        c.undo_fix();
        assert_eq!(c.sequence, None);
        assert!(c.is_empty());
    }

    #[test]
    fn receptor_status() {
        use Status::*;
        assert_eq!(Status::combine(&[Reviewed, Reviewed]), Reviewed);
        assert_eq!(Status::combine(&[Reviewed, New]), New);
        assert_eq!(Status::combine(&[Reviewed, Edited]), Edited);
        assert_eq!(Status::combine(&[Reviewed, Flagged]), Flagged);
        assert_eq!(Status::combine(&[Excluded, Excluded]), Excluded);
        assert_eq!(Status::combine(&[New]), New);
    }
}
