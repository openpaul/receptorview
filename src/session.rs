//! The page's working state, kept on the WASM side (in the worker): the input records, the
//! allele choices and the annotations. The page asks for rows, a detail or a download.

use crate::annotate::{annotate_record_q, Annotation, Overrides};
use crate::input::{self, Parsed, Record};
use crate::structure::{self, Partner};
use crate::pairing::{self, Manual, Receptor};
use crate::curation::{self, Change, Curation, Status};
use crate::{export, view};
use std::cell::RefCell;
use std::collections::HashMap;

#[derive(Default)]
pub struct Session {
    pub records: Vec<(Record, Overrides)>,
    pub results: Vec<Annotation>,
    pub scheme: String,
    /// the user's pairing choices
    pub manual: Manual,
    /// per record, like `records`
    pub curation: Vec<Curation>,
    pub log: Vec<Change>,
    /// the time to log changes with (TT.MM.JJJJ HH:MM), set by the page before a change
    pub now: String,
    /// FR/CDR columns of the AIRR exports by IMGT (AIRR's definition) instead of the chosen scheme
    pub export_imgt_regions: bool,
}

const LOCI: [&str; 7] = ["IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD"];

thread_local! {
    static SESSION: RefCell<Session> = RefCell::new(Session { scheme: "imgt".into(), ..Default::default() });
}

thread_local! {
    /// The receptors of the session as it is now. Pairing 50 000 chains takes about 0.1 s and
    /// the page asks for it several times per change (list, detail, partner picker), so it is
    /// made once per change: `with` (which may change anything) forgets it, `read` keeps it.
    static RECEPTORS: RefCell<Option<std::rc::Rc<Vec<Receptor>>>> = const { RefCell::new(None) };
}

/// The page's session, to change. Forgets the kept receptors.
pub fn with<T>(f: impl FnOnce(&mut Session) -> T) -> T {
    RECEPTORS.with_borrow_mut(|r| *r = None);
    SESSION.with(|s| f(&mut s.borrow_mut()))
}

/// The page's session, to change only what pairing doesn't look at (a chain's status or
/// note): the kept receptors stay, with their statuses brought up to date.
pub fn with_same_pairs<T>(f: impl FnOnce(&mut Session) -> T) -> T {
    SESSION.with(|s| {
        let mut s = s.borrow_mut();
        let out = f(&mut s);
        RECEPTORS.with_borrow_mut(|r| {
            if let Some(rec) = r.as_mut() {
                pairing::set_statuses(&s.results, std::rc::Rc::make_mut(rec).as_mut_slice());
            }
        });
        out
    })
}

/// The page's session, only to read.
pub fn read<T>(f: impl FnOnce(&Session) -> T) -> T {
    SESSION.with(|s| f(&s.borrow()))
}

/// The page's session, only to read, with its receptors (made once per change).
pub fn read_paired<T>(f: impl FnOnce(&Session, &[Receptor]) -> T) -> T {
    SESSION.with(|s| {
        let s = s.borrow();
        let rec = RECEPTORS.with_borrow_mut(|r| r.get_or_insert_with(|| std::rc::Rc::new(s.receptors())).clone());
        f(&s, &rec)
    })
}

impl Session {
    /// Replace the input with `parsed`; returns its description.
    pub fn set_input(&mut self, parsed: Parsed) -> String {
        self.records = parsed.records.into_iter().map(|r| (r, Overrides::default())).collect();
        self.results.clear();
        self.manual = Manual::default();
        self.curation = vec![Curation::default(); self.records.len()];
        self.log.clear();
        parsed.info
    }

    /// Add records from an opened file.
    pub fn add_input(&mut self, parsed: Parsed) -> String {
        self.records.extend(parsed.records.into_iter().map(|r| (r, Overrides::default())));
        self.curation.resize(self.records.len(), Curation::default());
        self.results.clear();
        self.manual = Manual::default();
        parsed.info
    }

    /// A new germline set starts the calls afresh: alleles picked by hand belong to the set they
    /// were picked from (curation of the read itself, like fixed bases, stays).
    pub fn forget_allele_choices(&mut self) {
        for (_, ov) in &mut self.records {
            (ov.v, ov.d, ov.j, ov.c) = (None, None, None, None);
        }
    }

    /// What the user has done by hand, as short phrases ("3 reviewed", "2 notes"…); empty when nothing.
    pub fn changes(&self) -> Vec<String> {
        let n = |k: usize, one: &str, many: &str| (k > 0).then(|| format!("{k} {}", if k == 1 { one } else { many }));
        let cur = || self.curation.iter();
        let picks: usize = self.records.iter().map(|(_, o)| [&o.v, &o.d, &o.j, &o.c].iter().filter(|x| x.is_some()).count()).sum();
        [
            n(cur().filter(|c| c.status != crate::curation::Status::New).count(), "chain with a review status", "chains with a review status"),
            n(cur().filter(|c| !c.note.trim().is_empty()).count(), "note", "notes"),
            n(cur().map(|c| c.fixes.len()).sum(), "fixed base", "fixed bases"),
            n(cur().filter(|c| c.locus.is_some() || c.productive.is_some()).count(), "corrected locus or productive call", "corrected locus or productive calls"),
            n(picks, "allele you picked", "alleles you picked"),
            n(self.records.iter().filter(|(_, o)| !o.ends.is_auto()).count(), "trimmed or untrimmed end", "trimmed or untrimmed ends"),
            n(self.manual.pairs.len() + self.manual.single.len(), "pairing you set", "pairings you set"),
        ]
        .into_iter()
        .flatten()
        .collect()
    }

    pub fn input_fasta(&self) -> String {
        input::to_fasta(&self.records.iter().map(|r| r.0.clone()).collect::<Vec<_>>())
    }

    fn annotate_one(&self, i: usize) -> Annotation {
        let (rec, ov) = &self.records[i];
        let cur = self.curation.get(i).cloned().unwrap_or_default();
        // an allele chosen under another germline set may not exist in this one: annotate by best
        // hit instead of failing (the choice stays in the project, so it returns with its set)
        let mut use_ov = ov.clone();
        let mut dropped = Vec::new();
        let known = |n: &str| crate::refs::refs().alleles.iter().any(|a| a.name == n);
        for slot in [&mut use_ov.v, &mut use_ov.d, &mut use_ov.j, &mut use_ov.c] {
            if slot.as_deref().is_some_and(|n| !known(n)) {
                dropped.extend(slot.take());
            }
        }
        let quality = Self::quality(rec, &cur);
        let mut a = annotate_record_q(&rec.id, cur.sequence.as_deref().unwrap_or(&rec.sequence), &self.scheme, &use_ov, quality.as_deref());
        if !dropped.is_empty() {
            a.notes.push(format!("Your choice of {} is not in this germline set, so the best hit is used.", dropped.join(", ")));
        }
        a.meta = rec.meta.clone();
        a.input_calls = crate::annotate::input_calls(&a);
        if cur.sequence.is_some() {
            a.original_sequence = Some(rec.sequence.clone());
        }
        if let Some(l) = &cur.locus {
            a.locus = Some(l.clone());
        }
        if let Some(p) = cur.productive {
            a.productive = Some(p);
        }
        a.edits = cur.edits(ov);
        a.ends = ov.ends.clone();
        a.curation = cur;
        a
    }

    /// The record's quality for the sequence annotated: the input's, or after the fixed bases
    /// (which run on the read as it was annotated, perhaps reverse-complemented).
    fn quality(rec: &Record, cur: &Curation) -> Option<Vec<u8>> {
        let q = rec.quality.as_deref()?;
        if cur.sequence.is_none() {
            return Some(q.to_vec());
        }
        let oriented: Vec<u8> = if cur.reversed { q.iter().rev().copied().collect() } else { q.to_vec() };
        crate::quality::after_fixes(&oriented, cur.fixes.iter().map(|f| (f.pos, f.from.len(), f.to.len())))
    }

    fn reannotate(&mut self, i: usize) -> view::Row {
        self.results[i] = self.annotate_one(i);
        view::row(&self.results[i])
    }

    fn cur(&mut self, i: usize) -> &mut Curation {
        if self.curation.len() < self.records.len() {
            self.curation.resize(self.records.len(), Curation::default());
        }
        &mut self.curation[i]
    }

    fn log(&mut self, i: usize, change: impl Into<String>, before: impl Into<String>, after: impl Into<String>) {
        let id = self.records.get(i).map(|r| crate::export::first_word(&r.0.id).to_string()).unwrap_or_default();
        self.log.push(Change { when: self.now.clone(), sequence_id: id, change: change.into(), before: before.into(), after: after.into() });
    }

    /// A change by hand makes a new chain "edited".
    fn touched(&mut self, i: usize) {
        let c = self.cur(i);
        if c.status == Status::New {
            c.status = Status::Edited;
        }
    }

    /// Set the status of chains (a receptor's). Returns their rows.
    pub fn set_status(&mut self, chains: &[usize], status: &str) -> Result<Vec<view::Row>, String> {
        let st = Status::parse(status).ok_or_else(|| format!("unknown status {status}"))?;
        let mut rows = Vec::new();
        for &i in chains {
            if i >= self.results.len() {
                return Err(format!("no sequence {i}"));
            }
            let before = self.cur(i).status;
            if before != st {
                self.cur(i).status = st;
                self.log(i, "status", before.as_str(), st.as_str());
            }
            rows.push(self.reannotate(i));
        }
        Ok(rows)
    }

    pub fn set_note(&mut self, i: usize, note: &str) -> Result<view::Row, String> {
        if i >= self.results.len() {
            return Err(format!("no sequence {i}"));
        }
        let note = note.trim().to_string();
        let before = std::mem::replace(&mut self.cur(i).note, note.clone());
        if before != note {
            self.log(i, "note", before, note);
        }
        Ok(self.reannotate(i))
    }

    /// Correct `field` (locus, productive) of chain `i`; an empty value takes the correction back.
    pub fn correct(&mut self, i: usize, field: &str, value: &str) -> Result<view::Row, String> {
        if i >= self.results.len() {
            return Err(format!("no sequence {i}"));
        }
        let shown = |a: &Annotation, f: &str| match f {
            "locus" => a.locus.clone().unwrap_or_default(),
            _ => a.productive.map_or(String::new(), |p| if p { "T" } else { "F" }.into()),
        };
        let before = shown(&self.results[i], field);
        match field {
            "locus" => {
                let v = value.trim().to_ascii_uppercase();
                if !v.is_empty() && !LOCI.contains(&v.as_str()) {
                    return Err(format!("unknown locus {value}"));
                }
                self.cur(i).locus = (!v.is_empty()).then_some(v);
            }
            "productive" => {
                self.cur(i).productive = match value {
                    "" => None,
                    "T" | "true" => Some(true),
                    "F" | "false" => Some(false),
                    _ => return Err(format!("productive is T or F, not {value}")),
                };
            }
            _ => return Err(format!("can't correct {field}")),
        }
        self.touched(i);
        let row = self.reannotate(i);
        let after = shown(&self.results[i], field);
        self.log(i, if value.is_empty() { format!("{field} back to receptorview's") } else { field.to_string() }, before, after);
        Ok(row)
    }

    /// Replace `len` letters at `pos` of chain `i`'s sequence with `to`, and annotate again.
    pub fn fix_base(&mut self, i: usize, pos: usize, len: usize, to: &str) -> Result<view::Row, String> {
        let a = self.results.get(i).ok_or_else(|| format!("no sequence {i}"))?;
        let (current, protein, rev) = (a.sequence.clone(), a.input_type == "aa", a.rev_comp);
        let cur = self.cur(i);
        let fix = cur.fix(&current, pos, len, to, protein)?;
        if cur.fixes.len() == 1 {
            cur.reversed = rev; // the first fix: the sequence starts from the read as annotated
        }
        self.touched(i);
        let what = match (fix.from.is_empty(), fix.to.is_empty()) {
            (true, _) => format!("insertion at {}", pos + 1),
            (_, true) => format!("deletion at {}", pos + 1),
            _ => format!("base {}", pos + 1),
        };
        self.log(i, what, fix.from, fix.to);
        Ok(self.reannotate(i))
    }

    pub fn undo_fix(&mut self, i: usize) -> Result<view::Row, String> {
        if i >= self.results.len() {
            return Err(format!("no sequence {i}"));
        }
        let f = self.cur(i).undo_fix().ok_or("no fixed bases to undo")?;
        self.log(i, format!("undo fix at {}", f.pos + 1), f.to, f.from);
        Ok(self.reannotate(i))
    }

    /// The ends of the completed sequence (see `annotate::Ends`).
    pub fn set_ends(&mut self, i: usize, ends: crate::annotate::Ends) -> Result<view::Row, String> {
        let ov = &mut self.records.get_mut(i).ok_or_else(|| format!("no sequence {i}"))?.1;
        if ov.ends == ends {
            return Ok(view::row(&self.results[i]));
        }
        let before = serde_json::to_string(&ov.ends).unwrap_or_default();
        ov.ends = ends;
        let after = serde_json::to_string(&ov.ends).unwrap_or_default();
        self.touched(i);
        self.log(i, "ends", before, after);
        Ok(self.reannotate(i))
    }

    /// Chains for the curated export: all but the excluded ones.
    pub fn curated(&self) -> Vec<usize> {
        (0..self.results.len()).filter(|&i| self.results[i].curation.status != Status::Excluded).collect()
    }

    /// Annotate records `start..end` (the page goes in chunks to show progress); returns their rows.
    pub fn annotate_range(&mut self, start: usize, end: usize, scheme: &str) -> Vec<view::Row> {
        self.scheme = scheme.to_string();
        let end = end.min(self.records.len());
        self.results.truncate(start);
        for i in self.results.len()..end {
            let a = self.annotate_one(i);
            self.results.push(a);
        }
        self.results[start.min(end)..end].iter().map(view::row).collect()
    }

    /// Annotate chains `idx` again, in that order, keeping the others' results meanwhile (a new
    /// numbering scheme or germline set: the page does the chain on screen first). Needs every
    /// record annotated already; `None` for an index that isn't.
    pub fn refresh(&mut self, idx: &[usize], scheme: &str) -> Vec<Option<view::Row>> {
        self.scheme = scheme.to_string();
        idx.iter().map(|&i| (i < self.results.len()).then(|| self.reannotate(i))).collect()
    }

    /// Use another allele for segment `seg` (v, d, j, c) of sequence `i`; empty `call` goes back to the best hit.
    pub fn choose_allele(&mut self, i: usize, seg: &str, call: &str) -> Option<view::Row> {
        let ov = &mut self.records.get_mut(i)?.1;
        let slot = match seg {
            "v" => &mut ov.v,
            "d" => &mut ov.d,
            "j" => &mut ov.j,
            "c" => &mut ov.c,
            _ => return None,
        };
        let before = std::mem::replace(slot, (!call.is_empty()).then(|| call.to_string()));
        self.results.get(i)?;
        let shown = |s: &Session| match seg {
            "v" => s.results[i].v.as_ref(),
            "d" => s.results[i].d.as_ref(),
            "j" => s.results[i].j.as_ref(),
            _ => s.results[i].c.as_ref(),
        }
        .map(|h| h.call.clone())
        .unwrap_or_default();
        let was = shown(self);
        if before.as_deref() != (!call.is_empty()).then_some(call) {
            self.touched(i);
        }
        let row = self.reannotate(i);
        let now = shown(self);
        if was != now {
            self.log(i, format!("{seg}_call"), was, now);
        }
        Some(row)
    }

    /// Chains grouped into receptors (see `pairing`).
    pub fn receptors(&self) -> Vec<Receptor> {
        pairing::receptors(&self.results, &self.manual)
    }

    /// Pair chain `i` with `j`; `j` = -1 keeps `i` alone, -2 lets the rules decide again.
    pub fn set_partner(&mut self, i: usize, j: i64) -> Option<()> {
        let n = self.results.len();
        if i >= n {
            return None;
        }
        match j {
            -1 => self.manual.split(i),
            -2 => self.manual.reset(i),
            j if j >= 0 && (j as usize) < n && pairing::compatible(&self.results[i], &self.results[j as usize]) => self.manual.pair(i, j as usize),
            _ => return None,
        }
        let id = |k: usize| crate::export::first_word(&self.results[k].id).to_string();
        let after = match j {
            -1 => "kept alone".to_string(),
            -2 => "automatic".to_string(),
            j => id(j as usize),
        };
        self.log(i, "partner", String::new(), after);
        Some(())
    }

    /// Chains that could pair with `i`, for the partner picker.
    pub fn candidates(&self, i: usize) -> Vec<pairing::Candidate> {
        self.candidates_in(&self.receptors(), i)
    }

    /// `candidates`, with the receptors already made.
    pub fn candidates_in(&self, receptors: &[Receptor], i: usize) -> Vec<pairing::Candidate> {
        pairing::candidates(&self.results, receptors, i)
    }

    /// The chain paired with `i`, if any.
    pub fn partner_of(&self, i: usize) -> Option<usize> {
        partner_in(&self.receptors(), i)
    }

    /// `Auto` is the chain's receptor partner.
    fn resolve(&self, i: usize, p: Partner) -> Partner {
        self.resolve_in(&self.receptors(), i, p)
    }

    fn resolve_in(&self, receptors: &[Receptor], i: usize, p: Partner) -> Partner {
        match p {
            Partner::Auto => partner_in(receptors, i).map_or(Partner::None, Partner::Index),
            p => p,
        }
    }

    pub fn detail(&self, i: usize, per: usize, partner: Partner) -> Option<String> {
        self.detail_in(&self.receptors(), i, per, partner)
    }

    /// `detail`, with the receptors already made.
    pub fn detail_in(&self, receptors: &[Receptor], i: usize, per: usize, partner: Partner) -> Option<String> {
        let r = self.results.get(i)?;
        let (loci, name) = view::reference_loci();
        let mut d = view::detail(r, per, &loci, &name);
        d.structure = structure::plan(&self.results, i, self.resolve_in(receptors, i, partner));
        serde_json::to_string(&d).ok()
    }

    /// `kind`: airr, completed or json; `one`: a single sequence, else all.
    /// `kind`: airr, curated, log, completed or json; `only`: these chains (a receptor's), else all.
    /// One file either way: an AIRR file has a row per chain, paired chains share a cell_id.
    pub fn export(&self, kind: &str, only: Option<&[usize]>) -> Option<(String, String)> {
        let idx: Vec<usize> = match only {
            Some(is) => {
                if is.is_empty() || is.iter().any(|&i| i >= self.results.len()) {
                    return None;
                }
                is.to_vec()
            }
            None => (0..self.results.len()).collect(),
        };
        // pairs get a shared cell_id in the AIRR file
        let mut cell = vec![None; self.results.len()];
        for r in self.receptors() {
            for k in r.chains() {
                cell[k] = r.cell_id.clone();
            }
        }
        let stem = match only {
            Some(is) => {
                let names: Vec<String> = is.iter().map(|&i| export::file_stem(&self.results[i].id)).collect();
                // "mAb1_HC" + "mAb1_LC" → the receptor's cell id or the names joined
                is.first().and_then(|&i| cell[i].clone()).filter(|_| is.len() > 1).map(|c| export::file_stem(&c)).unwrap_or_else(|| names.join("_"))
            }
            None => "receptorview".into(),
        };
        // excluded chains left out of the curated file
        let idx: Vec<usize> = if kind == "curated" { idx.into_iter().filter(|&i| self.results[i].curation.status != Status::Excluded).collect() } else { idx };
        let rs: Vec<Annotation> = idx.iter().map(|&i| self.results[i].clone()).collect();
        let cells: Vec<Option<String>> = idx.iter().map(|&i| cell[i].clone()).collect();
        Some(match kind {
            "airr" => (format!("{stem}_airr.tsv"), export::airr_tsv(&rs, &cells, self.export_imgt_regions)),
            "curated" => (format!("{stem}_curated_airr.tsv"), export::airr_tsv(&rs, &cells, self.export_imgt_regions)),
            "log" => (format!("{stem}_changes.tsv"), curation::log_tsv(&self.log)),
            "completed" => (format!("{stem}_completed.fasta"), export::completed_fasta(&rs)),
            "json" => (format!("{stem}.json"), if rs.len() == 1 && only.is_some() { serde_json::to_string_pretty(&rs[0]).ok()? } else { serde_json::to_string_pretty(&rs).ok()? }),
            _ => return None,
        })
    }

    pub fn pdb(&self, i: usize, partner: Partner, atoms: &[f32], residue_atoms: &HashMap<String, Vec<String>>, numbered: bool) -> Option<(String, String)> {
        let p = structure::plan(&self.results, i, self.resolve(i, partner))?;
        let stem = p.chains.iter().map(|c| export::file_stem(&c.name)).collect::<Vec<_>>().join("_");
        Some((format!("{stem}_{}.pdb", p.model?), structure::pdb(&p, atoms, residue_atoms, numbered)))
    }
}

/// The chain paired with `i` in `receptors`, if any.
fn partner_in(receptors: &[Receptor], i: usize) -> Option<usize> {
    let r = receptors.iter().find(|r| r.heavy == Some(i) || r.light == Some(i))?;
    if r.heavy == Some(i) { r.light } else { r.heavy }
}
