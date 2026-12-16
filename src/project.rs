//! A project: everything needed to come back to a piece of work. The input records, the
//! user's choices (alleles, pairs) and the settings (numbering, germline set). Annotations
//! are not stored: they are recomputed on load.
//!
//! The page keeps the current project in the browser (IndexedDB) and can save it as a
//! `.receptorview.json` file. The format is versioned; newer fields must have defaults so
//! older files keep loading.

use crate::annotate::Overrides;
use crate::curation::{Change, Curation};
use crate::input::Record;
use crate::pairing::Manual;
use crate::refs;
use crate::session::Session;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Mutex;

pub const FORMAT: &str = "receptorview-project";
pub const VERSION: u32 = 1;

#[derive(Debug, Serialize, Deserialize, PartialEq)]
#[serde(tag = "kind", rename_all = "lowercase")]
pub enum Reference {
    Builtin {
        id: String,
        /// YYYYMMDD; missing in files from before versions: the latest
        #[serde(default, skip_serializing_if = "String::is_empty")]
        version: String,
    },
    /// an uploaded germline set, kept whole so the project is complete
    Custom { name: String, text: String },
}

#[derive(Debug, Serialize, Deserialize)]
pub struct ProjectRecord {
    pub id: String,
    pub sequence: String,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub meta: BTreeMap<String, String>,
    /// per-base quality as Phred+33 text (FASTQ, Sanger trace)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quality: Option<String>,
    #[serde(default, skip_serializing_if = "Overrides::is_empty")]
    pub alleles: Overrides,
    #[serde(default, skip_serializing_if = "Curation::is_empty")]
    pub curation: Curation,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct Project {
    pub format: String,
    pub version: u32,
    /// when it was saved, as the page says it (local time)
    #[serde(default)]
    pub saved: String,
    pub scheme: String,
    pub reference: Reference,
    pub records: Vec<ProjectRecord>,
    /// chains paired by the user
    #[serde(default)]
    pub pairs: Vec<(usize, usize)>,
    /// chains the user keeps alone
    #[serde(default)]
    pub single: Vec<usize>,
    /// the change log
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub log: Vec<Change>,
    /// loci switched off
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub loci_off: Vec<String>,
}

/// The text of an uploaded germline set, kept for saving: `(name, text)`.
static CUSTOM: Mutex<Option<(String, String)>> = Mutex::new(None);

pub fn remember_custom(name: &str, text: &str) {
    if let Ok(mut c) = CUSTOM.lock() {
        *c = Some((name.to_string(), text.to_string()));
    }
}

fn current_reference() -> Reference {
    let info = &refs::refs().info;
    match CUSTOM.lock().ok().and_then(|c| c.clone()) {
        Some((name, text)) if !info.builtin => Reference::Custom { name, text },
        _ => Reference::Builtin { id: info.id.clone(), version: info.version.clone() },
    }
}

impl Session {
    pub fn to_project(&self, saved: &str) -> Project {
        Project {
            format: FORMAT.into(),
            version: VERSION,
            saved: saved.into(),
            scheme: self.scheme.clone(),
            reference: current_reference(),
            records: self
                .records
                .iter()
                .enumerate()
                .map(|(k, (r, ov))| ProjectRecord {
                    id: r.id.clone(),
                    sequence: r.sequence.clone(),
                    meta: r.meta.clone(),
                    quality: r.quality.as_deref().map(crate::quality::to_phred33),
                    alleles: ov.clone(),
                    curation: self.curation.get(k).cloned().unwrap_or_default(),
                })
                .collect(),
            pairs: self.manual.pairs.clone(),
            single: self.manual.single.iter().copied().collect(),
            log: self.log.clone(),
            loci_off: refs::loci_off(),
        }
    }

    /// Replace the session with a project's input and choices (annotate afterwards).
    pub fn load_project(&mut self, p: Project) {
        self.curation = p.records.iter().map(|r| r.curation.clone()).collect();
        let records: Vec<_> = p
            .records
            .into_iter()
            .map(|r| {
                // scores that don't fit the sequence are dropped rather than misplaced
                let quality = r.quality.and_then(|q| crate::quality::from_phred33(&q).ok()).filter(|q| q.len() == r.sequence.len());
                (Record { id: r.id, sequence: r.sequence, meta: r.meta, quality }, r.alleles)
            })
            .collect();
        // The same sequences (undo, redo): keep the old results until the page has annotated
        // each chain again, so it can do the one on screen first (`Session::refresh`).
        let same = records.len() == self.records.len()
            && self.results.len() == records.len()
            && records.iter().zip(&self.records).all(|(a, b)| a.0.id == b.0.id && a.0.sequence == b.0.sequence);
        if !same {
            self.results.clear();
        }
        self.records = records;
        self.log = p.log;
        self.scheme = p.scheme;
        self.manual = Manual { pairs: p.pairs, single: p.single.into_iter().collect() };
    }
}

pub enum Opened {
    /// loaded; a one-line description
    Done(String),
    /// the project's germline version must be fetched and loaded first
    Need { id: String, version: String },
}

/// Read a project file: check it, switch to its germline set, and load it into the session.
pub fn open(text: &str) -> Result<Opened, String> {
    let head: serde_json::Value = serde_json::from_str(text).map_err(|e| format!("not a project file ({e})"))?;
    if head.get("format").and_then(|f| f.as_str()) != Some(FORMAT) {
        return Err("not a receptorview project file".into());
    }
    let version = head.get("version").and_then(|v| v.as_u64()).unwrap_or(0);
    if version > VERSION as u64 {
        return Err(format!("this project was saved by a newer receptorview (format {version}); reload the page to update it"));
    }
    let p: Project = serde_json::from_value(head).map_err(|e| format!("the project file is damaged ({e})"))?;
    match &p.reference {
        Reference::Builtin { id, version } if version.is_empty() => {
            if !refs::use_builtin(id) {
                return Err(format!("unknown germline set {id}"));
            }
        }
        Reference::Builtin { id, version } => {
            if !refs::use_version(id, version)? {
                return Ok(Opened::Need { id: id.clone(), version: version.clone() });
            }
        }
        Reference::Custom { name, text } => {
            refs::set_reference(Some(refs::parse_custom(text, name)?));
            remember_custom(name, text);
        }
    }
    refs::set_loci_off(&p.loci_off);
    let n = p.records.len();
    let chosen = p.records.iter().filter(|r| !r.alleles.is_empty()).count();
    let pairs = p.pairs.len();
    let saved = p.saved.clone();
    crate::session::with(|s| s.load_project(p));
    let mut info = format!("project with {}", if n == 1 { "1 sequence".into() } else { format!("{n} sequences") });
    if chosen > 0 {
        info.push_str(&format!(", alleles chosen for {chosen}"));
    }
    if pairs > 0 {
        info.push_str(&format!(", {pairs} pairs set by you"));
    }
    if !saved.is_empty() {
        info.push_str(&format!(" (saved {saved})"));
    }
    Ok(Opened::Done(info))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_other_files() {
        assert!(open("{\"format\":\"x\"}").err().unwrap().contains("not a receptorview project"));
        assert!(open("not json").err().unwrap().starts_with("not a project file"));
        let newer = format!("{{\"format\":\"{FORMAT}\",\"version\":99}}");
        assert!(open(&newer).err().unwrap().contains("newer receptorview"));
    }
}
