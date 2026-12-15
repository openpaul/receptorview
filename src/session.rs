//! The page's working state, kept on the WASM side (in the worker): the input records, the
//! allele choices and the annotations. The page asks for rows, a detail or a download.

use crate::annotate::{annotate_record_with, Annotation, Overrides};
use crate::input::{self, Parsed, Record};
use crate::structure::{self, Partner};
use crate::pairing::{self, Manual, Receptor};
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
}

thread_local! {
    static SESSION: RefCell<Session> = RefCell::new(Session { scheme: "imgt".into(), ..Default::default() });
}

pub fn with<T>(f: impl FnOnce(&mut Session) -> T) -> T {
    SESSION.with(|s| f(&mut s.borrow_mut()))
}

impl Session {
    /// Replace the input with `parsed`; returns its description.
    pub fn set_input(&mut self, parsed: Parsed) -> String {
        self.records = parsed.records.into_iter().map(|r| (r, Overrides::default())).collect();
        self.results.clear();
        self.manual = Manual::default();
        parsed.info
    }

    /// Add records from an opened file.
    pub fn add_input(&mut self, parsed: Parsed) -> String {
        self.records.extend(parsed.records.into_iter().map(|r| (r, Overrides::default())));
        self.results.clear();
        self.manual = Manual::default();
        parsed.info
    }

    pub fn input_fasta(&self) -> String {
        input::to_fasta(&self.records.iter().map(|r| r.0.clone()).collect::<Vec<_>>())
    }

    fn annotate_one(&self, i: usize) -> Annotation {
        let (rec, ov) = &self.records[i];
        let mut a = annotate_record_with(&rec.id, &rec.sequence, &self.scheme, ov);
        a.meta = rec.meta.clone();
        a.input_calls = crate::annotate::input_calls(&a);
        a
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
        *slot = (!call.is_empty()).then(|| call.to_string());
        let a = self.annotate_one(i);
        *self.results.get_mut(i)? = a;
        Some(view::row(&self.results[i]))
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
        Some(())
    }

    /// Chains that could pair with `i`, for the partner picker.
    pub fn candidates(&self, i: usize) -> Vec<pairing::Candidate> {
        pairing::candidates(&self.results, &self.receptors(), i)
    }

    /// The chain paired with `i`, if any.
    pub fn partner_of(&self, i: usize) -> Option<usize> {
        let r = self.receptors().into_iter().find(|r| r.heavy == Some(i) || r.light == Some(i))?;
        if r.heavy == Some(i) { r.light } else { r.heavy }
    }

    /// `Auto` is the chain's receptor partner.
    fn resolve(&self, i: usize, p: Partner) -> Partner {
        match p {
            Partner::Auto => self.partner_of(i).map_or(Partner::None, Partner::Index),
            p => p,
        }
    }

    pub fn detail(&self, i: usize, per: usize, partner: Partner) -> Option<String> {
        let r = self.results.get(i)?;
        let (loci, name) = view::reference_loci();
        let mut d = view::detail(r, per, &loci, &name);
        d.structure = structure::plan(&self.results, i, self.resolve(i, partner));
        serde_json::to_string(&d).ok()
    }

    /// `kind`: airr, completed or json; `one`: a single sequence, else all.
    pub fn export(&self, kind: &str, one: Option<usize>) -> Option<(String, String)> {
        let rs: &[Annotation] = match one {
            Some(i) => std::slice::from_ref(self.results.get(i)?),
            None => &self.results,
        };
        // pairs get a shared cell_id in the AIRR file
        let mut cell = vec![None; self.results.len()];
        for r in self.receptors() {
            for k in r.chains() {
                cell[k] = r.cell_id.clone();
            }
        }
        let cells: Vec<Option<String>> = match one {
            Some(i) => vec![cell[i].clone()],
            None => cell,
        };
        let stem = match one {
            Some(_) => export::file_stem(&rs[0].id),
            None => "receptorview".into(),
        };
        Some(match kind {
            "airr" => (format!("{stem}_airr.tsv"), export::airr_tsv(rs, &cells)),
            "completed" => (format!("{stem}_completed.fasta"), export::completed_fasta(rs)),
            "json" => (format!("{stem}.json"), if one.is_some() { serde_json::to_string_pretty(&rs[0]).ok()? } else { serde_json::to_string_pretty(rs).ok()? }),
            _ => return None,
        })
    }

    pub fn pdb(&self, i: usize, partner: Partner, atoms: &[f32], residue_atoms: &HashMap<String, Vec<String>>, numbered: bool) -> Option<(String, String)> {
        let p = structure::plan(&self.results, i, self.resolve(i, partner))?;
        let stem = p.chains.iter().map(|c| export::file_stem(&c.name)).collect::<Vec<_>>().join("_");
        Some((format!("{stem}_{}.pdb", p.model?), structure::pdb(&p, atoms, residue_atoms, numbered)))
    }
}
