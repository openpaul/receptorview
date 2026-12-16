//! Receptors: which chains belong together (heavy + light, β + α, δ + γ).
//!
//! Rules, strongest first; a chain is taken by the first rule that pairs it:
//! 1. the user's own choice (`Manual`);
//! 2. the same `cell_id`;
//! 3. the same `clone_id`, when the clone has exactly one chain of each type;
//! 4. names that are the same once a chain marker is removed (`mAb7_HC` / `mAb7_LC`,
//!    `x-VH` / `x-VL`, `x heavy` / `x kappa`);
//! 5. neighbours in the input (heavy then light, or the reverse): only a suggestion.
//!
//! Every chain ends up in exactly one receptor; chains without a partner are receptors of one.

use crate::annotate::Annotation;
use crate::export::first_word;
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

/// Chain type: which receptor kind, and heavy-like (IGH, TRB, TRD) or light-like.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Ig,
    AlphaBeta,
    GammaDelta,
}

pub fn side(r: &Annotation) -> Option<(Kind, bool)> {
    if r.error.is_some() {
        return None;
    }
    Some(match r.locus.as_deref().or(r.chain.as_deref())? {
        "IGH" => (Kind::Ig, true),
        "IGK" | "IGL" => (Kind::Ig, false),
        "TRB" => (Kind::AlphaBeta, true),
        "TRA" => (Kind::AlphaBeta, false),
        "TRD" => (Kind::GammaDelta, true),
        "TRG" => (Kind::GammaDelta, false),
        _ => return None,
    })
}

/// Whether `a` and `b` can form one receptor: same kind, one heavy-like and one light-like.
pub fn compatible(a: &Annotation, b: &Annotation) -> bool {
    matches!((side(a), side(b)), (Some((ka, ha)), Some((kb, hb))) if ka == kb && ha != hb)
}

/// The user's pairing choices, kept across re-annotation.
#[derive(Debug, Default, Clone)]
pub struct Manual {
    /// chains paired by hand
    pub pairs: Vec<(usize, usize)>,
    /// chains the user split off: they stay alone
    pub single: BTreeSet<usize>,
}

impl Manual {
    fn forget(&mut self, i: usize) {
        self.pairs.retain(|&(a, b)| a != i && b != i);
        self.single.remove(&i);
    }
    /// Pair `a` with `b`, undoing earlier choices for both.
    pub fn pair(&mut self, a: usize, b: usize) {
        self.forget(a);
        self.forget(b);
        self.pairs.push((a, b));
    }
    /// Keep `i` alone.
    pub fn split(&mut self, i: usize) {
        self.forget(i);
        self.single.insert(i);
    }
    /// Let the rules decide again for `i`.
    pub fn reset(&mut self, i: usize) {
        self.forget(i);
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct Receptor {
    /// shown name: the cell id, the shared name, or the chain's own
    pub name: String,
    /// heavy, β or δ chain
    pub heavy: Option<usize>,
    /// light, α or γ chain
    pub light: Option<usize>,
    /// further chains of the same cell
    pub extra: Vec<usize>,
    /// manual, cell, clone, name, order or none
    pub how: &'static str,
    /// why these chains are together, for people
    pub reason: String,
    /// false for pairs that are only a guess (neighbours in the input)
    pub confident: bool,
    pub flags: Vec<String>,
    /// cell_id for the AIRR export: the input's, or the receptor's name for pairs without one
    pub cell_id: Option<String>,
    /// curation status, from its chains' (see `curation::Status::combine`)
    pub status: &'static str,
}

impl Receptor {
    pub fn chains(&self) -> impl Iterator<Item = usize> + '_ {
        self.heavy.into_iter().chain(self.light).chain(self.extra.iter().copied())
    }
    fn first(&self) -> usize {
        self.chains().min().unwrap_or(usize::MAX)
    }
}

/// Words that say which chain a sequence is, not which antibody.
const MARKERS: [&str; 26] = [
    "h", "l", "hc", "lc", "vh", "vl", "vk", "heavy", "light", "kappa", "lambda", "k", "igh", "igk", "igl", "tra", "trb", "trd", "trg",
    "alpha", "beta", "gamma", "delta", "hv", "lv", "kv",
];

/// A name without its chain marker: `(key to compare, name to show)`. Uses the first word of the
/// id (FASTA convention); `None` when nothing is left.
pub fn name_key(id: &str) -> Option<(String, String)> {
    let word = first_word(id);
    let is_sep = |c: char| matches!(c, '_' | '-' | '.' | '|' | ':' | '/');
    let mut kept: Vec<&str> = Vec::new();
    let mut stripped = false;
    let tokens: Vec<&str> = word.split(is_sep).filter(|t| !t.is_empty()).collect();
    for (k, t) in tokens.iter().enumerate() {
        let lower = t.to_ascii_lowercase();
        if MARKERS.contains(&lower.as_str()) {
            stripped = true;
            continue;
        }
        // a marker glued to the end of the last word: mAb7HC, mAb7VL, 7H, 7L
        if k == tokens.len() - 1 {
            let suffix = ["hc", "lc", "vh", "vl", "vk"].iter().find(|s| lower.len() > s.len() + 1 && lower.ends_with(*s));
            if let Some(s) = suffix {
                kept.push(&t[..t.len() - s.len()]);
                stripped = true;
                continue;
            }
            let b = lower.as_bytes();
            if b.len() >= 2 && matches!(b[b.len() - 1], b'h' | b'l' | b'k') && b[b.len() - 2].is_ascii_digit() {
                kept.push(&t[..t.len() - 1]);
                stripped = true;
                continue;
            }
        }
        kept.push(t);
    }
    if kept.is_empty() {
        return None;
    }
    let show = kept.join("_");
    let key = kept.iter().map(|t| t.to_ascii_lowercase()).collect::<Vec<_>>().join("_");
    // without a marker the name only pairs with an identical name
    Some((if stripped { key } else { format!("={key}") }, show))
}

/// All receptors of `rs`, in input order.
pub fn receptors(rs: &[Annotation], manual: &Manual) -> Vec<Receptor> {
    let n = rs.len();
    let mut taken = vec![false; n];
    let mut out: Vec<Receptor> = Vec::new();
    let short = |i: usize| first_word(&rs[i].id).to_string();
    let heavy_first = |a: usize, b: usize| if side(&rs[a]).is_some_and(|s| s.1) { (a, b) } else { (b, a) };
    let free = |i: usize, taken: &[bool]| i < n && !taken[i] && !manual.single.contains(&i);

    let push_pair = |out: &mut Vec<Receptor>, taken: &mut [bool], a: usize, b: usize, how: &'static str, reason: String, name: String, confident: bool| {
        let (h, l) = heavy_first(a, b);
        taken[a] = true;
        taken[b] = true;
        out.push(Receptor { name, heavy: Some(h), light: Some(l), extra: vec![], how, reason, confident, flags: vec![], cell_id: None, status: "" });
    };

    // 1. the user's choices
    for &(a, b) in &manual.pairs {
        if a < n && b < n && a != b && !taken[a] && !taken[b] && compatible(&rs[a], &rs[b]) {
            let (h, l) = heavy_first(a, b);
            push_pair(&mut out, &mut taken, a, b, "manual", "paired by you".into(), format!("{} + {}", short(h), short(l)), true);
        }
    }

    // 2. the same cell
    let mut cells: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for i in 0..n {
        if free(i, &taken) {
            if let Some(c) = rs[i].meta.get("cell_id").filter(|c| !c.is_empty()) {
                cells.entry(c).or_default().push(i);
            }
        }
    }
    for (cell, idx) in cells {
        let pick = |want_heavy: bool, kind: Option<Kind>| {
            let mut c: Vec<usize> = idx.iter().copied().filter(|&i| side(&rs[i]).is_some_and(|(k, h)| h == want_heavy && kind.is_none_or(|x| x == k))).collect();
            c.sort_by_key(|&i| (rs[i].productive != Some(true), i)); // productive chains first
            c.first().copied()
        };
        let heavy = pick(true, None);
        let light = pick(false, heavy.and_then(|h| side(&rs[h])).map(|s| s.0));
        let extra: Vec<usize> = idx.iter().copied().filter(|&i| Some(i) != heavy && Some(i) != light).collect();
        let mut flags = Vec::new();
        if heavy.is_none() {
            flags.push("no heavy/β/δ chain".to_string());
        }
        if light.is_none() {
            flags.push("no light/α/γ chain".to_string());
        }
        let extra_h = extra.iter().filter(|&&i| side(&rs[i]).is_some_and(|s| s.1)).count();
        let extra_l = extra.iter().filter(|&&i| side(&rs[i]).is_some_and(|s| !s.1)).count();
        if extra_h > 0 {
            flags.push(format!("{} heavy/β/δ chains", extra_h + 1));
        }
        if extra_l > 0 {
            flags.push(format!("{} light/α/γ chains", extra_l + 1));
        }
        for &i in &idx {
            taken[i] = true;
        }
        out.push(Receptor {
            name: cell.to_string(),
            heavy,
            light,
            extra,
            how: "cell",
            reason: format!("same cell_id {cell}"),
            confident: true,
            flags,
            cell_id: Some(cell.to_string()),
            status: "",
        });
    }

    // 3. a clone with exactly one chain of each type
    let mut clones: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for i in 0..n {
        if free(i, &taken) {
            if let Some(c) = rs[i].meta.get("clone_id").filter(|c| !c.is_empty()) {
                clones.entry(c).or_default().push(i);
            }
        }
    }
    for (clone, idx) in clones {
        if let [a, b] = idx[..] {
            if compatible(&rs[a], &rs[b]) {
                push_pair(&mut out, &mut taken, a, b, "clone", format!("same clone_id {clone}"), format!("clone {clone}"), true);
            }
        }
    }

    // 4. names that match without their chain marker
    let mut names: BTreeMap<String, Vec<(usize, String)>> = BTreeMap::new();
    for i in 0..n {
        if free(i, &taken) && side(&rs[i]).is_some() {
            if let Some((key, show)) = name_key(&rs[i].id) {
                names.entry(key).or_default().push((i, show));
            }
        }
    }
    for idx in names.values() {
        if let [(a, show), (b, _)] = &idx[..] {
            if compatible(&rs[*a], &rs[*b]) {
                let reason = format!("names {} and {}", short(*a), short(*b));
                push_pair(&mut out, &mut taken, *a, *b, "name", reason, show.clone(), true);
            }
        }
    }

    // 5. neighbours in the input: a suggestion only
    let mut i = 0;
    while i + 1 < n {
        if free(i, &taken) && free(i + 1, &taken) && compatible(&rs[i], &rs[i + 1]) {
            let reason = "next to each other in the input; check that they belong together".to_string();
            let (h, l) = heavy_first(i, i + 1);
            push_pair(&mut out, &mut taken, i, i + 1, "order", reason, format!("{} + {}", short(h), short(l)), false);
            i += 2;
        } else {
            i += 1;
        }
    }

    // the rest: chains on their own
    for i in 0..n {
        if !taken[i] {
            let s = side(&rs[i]);
            let (how, reason) = if manual.single.contains(&i) {
                ("manual", "kept alone by you".to_string())
            } else if s.is_none() {
                ("none", "not annotated, so it can't be paired".to_string())
            } else {
                ("none", "no partner found".to_string())
            };
            let heavy = s.is_none_or(|s| s.1);
            out.push(Receptor {
                name: short(i),
                heavy: heavy.then_some(i),
                light: (!heavy).then_some(i),
                extra: vec![],
                how,
                reason,
                confident: true,
                flags: vec![],
                cell_id: rs[i].meta.get("cell_id").cloned(),
                status: "",
            });
        }
    }

    // pairs without a cell_id get their name as one in the export
    for r in &mut out {
        if r.cell_id.is_none() && r.heavy.is_some() && r.light.is_some() {
            r.cell_id = Some(r.name.replace(char::is_whitespace, "").replace('+', "_"));
        }
    }
    set_statuses(rs, &mut out);
    out.sort_by_key(|r| r.first());
    out
}

/// Each receptor's curation status, from its chains' (the only part of a receptor that a
/// status or note change can change).
pub fn set_statuses(rs: &[Annotation], receptors: &mut [Receptor]) {
    for r in receptors {
        let all: Vec<_> = r.chains().filter(|&k| k < rs.len()).map(|k| rs[k].curation.status).collect();
        r.status = crate::curation::Status::combine(&all).as_str();
    }
}

/// A chain that could be paired with another: for the partner picker.
#[derive(Debug, Serialize)]
pub struct Candidate {
    pub i: usize,
    pub id: String,
    pub locus: String,
    pub v: Option<String>,
    pub cdr3_aa: Option<String>,
    /// the receptor it is in now, when it has a partner there
    pub paired_in: Option<String>,
}

/// Chains that could pair with `i`: unpaired ones first, then by how much the names share.
pub fn candidates(rs: &[Annotation], receptors: &[Receptor], i: usize) -> Vec<Candidate> {
    let Some(me) = rs.get(i) else { return vec![] };
    let mine = first_word(&me.id).to_ascii_lowercase();
    let shared = |j: usize| first_word(&rs[j].id).to_ascii_lowercase().chars().zip(mine.chars()).take_while(|(a, b)| a == b).count();
    // the receptor (with both chains) each chain is in, looked up once for all chains
    let mut pair_of: Vec<Option<&str>> = vec![None; rs.len()];
    for r in receptors.iter().filter(|r| r.heavy.is_some() && r.light.is_some()) {
        for k in r.chains().filter(|&k| k < rs.len()) {
            pair_of[k].get_or_insert(r.name.as_str());
        }
    }
    let paired_in = |j: usize| pair_of[j].map(str::to_string);
    let mut c: Vec<(bool, usize, usize)> = (0..rs.len()).filter(|&j| j != i && compatible(me, &rs[j])).map(|j| (paired_in(j).is_some(), usize::MAX - shared(j), j)).collect();
    c.sort();
    c.into_iter()
        .take(200)
        .map(|(_, _, j)| {
            let r = &rs[j];
            Candidate {
                i: j,
                id: first_word(&r.id).to_string(),
                locus: r.locus.clone().or(r.chain.clone()).unwrap_or_default(),
                v: r.v.as_ref().map(|h| h.call.clone()),
                cdr3_aa: r.cdr3_aa.clone(),
                paired_in: paired_in(j),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(id: &str, locus: &str) -> Annotation {
        Annotation { id: id.into(), locus: Some(locus.into()), productive: Some(true), ..Default::default() }
    }
    fn with(mut a: Annotation, k: &str, v: &str) -> Annotation {
        a.meta.insert(k.into(), v.into());
        a
    }
    fn pairs(rs: &[Annotation], m: &Manual) -> Vec<(Option<usize>, Option<usize>, &'static str)> {
        receptors(rs, m).iter().map(|r| (r.heavy, r.light, r.how)).collect()
    }

    #[test]
    fn name_keys() {
        assert_eq!(name_key("mAb7_HC").unwrap().0, "mab7");
        assert_eq!(name_key("mAb7-LC some description").unwrap(), ("mab7".into(), "mAb7".into()));
        assert_eq!(name_key("mAb7VH").unwrap().0, "mab7");
        assert_eq!(name_key("Ab12.kappa").unwrap().0, "ab12");
        assert_eq!(name_key("clone7H").unwrap().0, "clone7");
        assert_eq!(name_key("P1_TRB_x").unwrap().0, "p1_x");
        // no marker: only identical names match
        assert_eq!(name_key("mAb7").unwrap().0, "=mab7");
        assert_eq!(name_key("heavy synthetic IGHV3-23"), None);
    }

    #[test]
    fn rules_in_order() {
        let rs = vec![
            with(chain("a", "IGH"), "cell_id", "c1"),
            chain("mAb7_HC", "IGH"),
            with(chain("b", "IGK"), "cell_id", "c1"),
            chain("x1", "TRB"),
            chain("x2", "TRA"),
            chain("mAb7_LC", "IGL"),
            chain("lonely", "IGH"),
            Annotation { id: "junk".into(), error: Some("no V".into()), ..Default::default() },
        ];
        let got = pairs(&rs, &Manual::default());
        assert_eq!(got, vec![
            (Some(0), Some(2), "cell"),
            (Some(1), Some(5), "name"),
            (Some(3), Some(4), "order"),
            (Some(6), None, "none"),
            (Some(7), None, "none"),
        ]);
        let r = receptors(&rs, &Manual::default());
        assert_eq!(r[1].name, "mAb7");
        assert_eq!(r[1].cell_id.as_deref(), Some("mAb7"));
        assert!(!r[2].confident);
        assert_eq!(r[3].cell_id, None);
    }

    #[test]
    fn cells_with_extra_chains() {
        let mut k2 = with(chain("k2", "IGK"), "cell_id", "c1");
        k2.productive = Some(false);
        let rs = vec![with(chain("h", "IGH"), "cell_id", "c1"), k2, with(chain("l", "IGL"), "cell_id", "c1"), with(chain("t", "TRB"), "cell_id", "c2")];
        let r = receptors(&rs, &Manual::default());
        // the productive light chain is the partner; the other stays with the cell
        assert_eq!((r[0].heavy, r[0].light, r[0].extra.clone()), (Some(0), Some(2), vec![1]));
        assert_eq!(r[0].flags, ["2 light/α/γ chains"]);
        assert_eq!(r[1].flags, ["no light/α/γ chain"]);
    }

    #[test]
    fn clone_needs_one_of_each() {
        let rs = vec![
            with(chain("a", "IGH"), "clone_id", "7"),
            with(chain("b", "IGK"), "clone_id", "7"),
            with(chain("c", "IGH"), "clone_id", "8"),
            with(chain("d", "IGH"), "clone_id", "8"),
        ];
        let got = pairs(&rs, &Manual::default());
        assert_eq!(got[0], (Some(0), Some(1), "clone"));
        assert_eq!(got[1], (Some(2), None, "none"));
    }

    #[test]
    fn manual_choices_win() {
        let rs = vec![chain("mAb1_H", "IGH"), chain("mAb1_L", "IGK"), chain("other", "IGL")];
        let mut m = Manual::default();
        m.pair(0, 2);
        assert_eq!(pairs(&rs, &m), vec![(Some(0), Some(2), "manual"), (None, Some(1), "none")]);
        m.split(0);
        assert_eq!(pairs(&rs, &m), vec![(Some(0), None, "manual"), (None, Some(1), "none"), (None, Some(2), "none")]);
        m.reset(0);
        assert_eq!(pairs(&rs, &m)[0], (Some(0), Some(1), "name"));
        // an incompatible manual pair is ignored
        let mut m = Manual::default();
        m.pair(1, 2);
        assert_eq!(pairs(&rs, &m)[0], (Some(0), Some(1), "name"));
    }

    #[test]
    fn candidates_unpaired_first() {
        // the TCR chain keeps mAb2_L and zz9 from being neighbours
        let rs = vec![chain("mAb1_H", "IGH"), chain("mAb1_L", "IGK"), chain("mAb2_L", "IGL"), chain("t", "TRA"), chain("zz9", "IGH")];
        let m = Manual::default();
        let r = receptors(&rs, &m);
        let c: Vec<usize> = candidates(&rs, &r, 4).iter().map(|c| c.i).collect();
        // mAb2_L is free, mAb1_L is paired; the TCR chain is not offered
        assert_eq!(c, vec![2, 1]);
    }
}
