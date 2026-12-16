//! The page's API: input, rows, detail view data, pairs, exports and the PDB writer.

use receptorview::session::{self, Session};
use receptorview::structure::Partner;
use receptorview::{input, structure};
use serde_json::Value;
use std::collections::HashMap;

/// The page's three examples (heavy, kappa, TRB), read from web/examples.js.
fn examples() -> String {
    let js = include_str!("../web/examples.js");
    let mut out = String::new();
    for line in js.lines().filter(|l| l.trim_start().starts_with(|c: char| c.is_ascii_lowercase()) && l.contains(": \"")) {
        let body = &line[line.find('"').unwrap()..line.rfind('"').unwrap() + 1];
        for part in body.split(" + ") {
            let s: String = serde_json::from_str(part.trim()).unwrap();
            out.push_str(&s);
        }
        out.push('\n');
    }
    out
}

fn annotated(text: &str) -> Session {
    let mut s = Session { scheme: "imgt".into(), ..Default::default() };
    s.set_input(input::parse_text(text));
    let n = s.records.len();
    s.annotate_range(0, n.min(2), "imgt");
    s.annotate_range(n.min(2), n, "imgt");
    s
}

#[test]
fn examples_give_rows_and_details() {
    let s = annotated(&examples());
    assert_eq!(s.results.len(), 3);
    let rows: Vec<Value> = s.results.iter().map(|r| serde_json::to_value(receptorview::view::row(r)).unwrap()).collect();
    assert_eq!(rows[0]["locus"], "IGH");
    assert_eq!(rows[0]["completed"], "+1 nt 5′");
    assert_eq!(rows[2]["completed"], "full");
    assert_eq!(rows[0]["v"]["call"], "IGHV3-23*01");

    let d: Value = serde_json::from_str(&s.detail(0, 120, Partner::Auto).unwrap()).unwrap();
    let aln = &d["alignment"];
    assert_eq!(aln["filled_5"], 1);
    let first = &aln["blocks"][0];
    assert_eq!(first.as_array().unwrap().len(), 7);
    // numbering starts at IMGT 1 thanks to the germline-filled first base
    assert_eq!(first[0]["cells"][0]["t"], "1");
    assert_eq!(first[3]["cells"][0]["c"], "filled");
    let regions: Vec<&str> = d["strip"].as_array().unwrap().iter().map(|p| p["label"].as_str().unwrap()).collect();
    assert_eq!(regions, ["FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4"]);
    assert!(d["hydro"]["values"].as_array().unwrap().len() > 100);
    assert_eq!(d["sequences"][0]["label"], "Completed V(D)J");
    assert!(d["aa_changes"].as_array().unwrap().len() > 3);
    // heavy + kappa are neighbours in the input, so they are paired (as a suggestion) and
    // modelled together by default; without the partner the heavy chain is a nanobody
    let st = &d["structure"];
    assert_eq!(st["model"], "antibody");
    assert_eq!(st["candidates"][0]["i"], 1);
    assert_eq!(st["chains"][1]["id"], "L");
    let alone: Value = serde_json::from_str(&s.detail(0, 120, Partner::None).unwrap()).unwrap();
    assert_eq!(alone["structure"]["model"], "nanobody");
    // a TCR needs both chains
    let trb: Value = serde_json::from_str(&s.detail(2, 120, Partner::Auto).unwrap()).unwrap();
    assert!(trb["structure"]["model"].is_null());
    assert_eq!(trb["structure"]["warnings"].as_array().unwrap().len(), 1);
}

#[test]
fn exports() {
    let s = annotated(&examples());
    let (name, tsv) = s.export("airr", None).unwrap();
    assert_eq!(name, "receptorview_airr.tsv");
    let lines: Vec<&str> = tsv.lines().collect();
    assert_eq!(lines.len(), 4);
    let head: Vec<&str> = lines[0].split('\t').collect();
    let row: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(head.len(), row.len());
    let col = |k: &str| row[head.iter().position(|h| *h == k).unwrap()];
    assert_eq!(col("sequence_id"), "heavy");
    assert_eq!(col("v_call"), "IGHV3-23*01,IGHV3-23D*01");
    assert_eq!(col("productive"), "T");
    assert_eq!(col("cdr3_aa"), "AKEVDITMIVVPNYFDY");
    // the suggested pair shares a cell_id; the TRB chain has none
    assert_eq!(col("cell_id"), "heavy_kappa");
    let cell = head.iter().position(|h| *h == "cell_id").unwrap();
    assert_eq!(lines[2].split('\t').nth(cell), Some("heavy_kappa"));
    assert_eq!(lines[3].split('\t').nth(cell), Some(""));
    // the kappa example is the reverse strand: AIRR keeps the input orientation
    let kappa: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(kappa[head.iter().position(|h| *h == "rev_comp").unwrap()], "T");
    let (name, fa) = s.export("completed", Some(&[0])).unwrap();
    assert_eq!(name, "heavy_completed.fasta");
    assert!(fa.starts_with(">heavy IGHV3-23*01 IGHD3-22*01 IGHJ4*02 [added 1 nt"));
    let (_, js) = s.export("json", Some(&[1])).unwrap();
    assert_eq!(serde_json::from_str::<Value>(&js).unwrap()["locus"], "IGK");
}

#[test]
fn allele_choice_reannotates() {
    let mut s = annotated(&examples());
    let row = serde_json::to_value(s.choose_allele(0, "v", "IGHV3-23D*01").unwrap()).unwrap();
    assert_eq!(row["v"]["call"], "IGHV3-23D*01");
    assert_eq!(row["v"]["forced"], true);
    let row = serde_json::to_value(s.choose_allele(0, "v", "").unwrap()).unwrap();
    assert_eq!(row["v"]["forced"], false);
}

#[test]
fn pairs_by_cell_and_partner_from_cell() {
    let ex = examples();
    let recs = input::parse_text(&ex).records;
    let table = format!(
        "sequence_id\tsequence\tcell_id\n{}\t{}\tc1\n{}\t{}\tc1\n{}\t{}\tc2\n",
        "h", recs[0].sequence, "k", recs[1].sequence, "b", recs[2].sequence
    );
    let mut s = annotated(&table);
    let groups = serde_json::to_value(s.receptors()).unwrap();
    assert_eq!(groups[0]["name"], "c1");
    assert_eq!(groups[0]["how"], "cell");
    assert_eq!(groups[0]["heavy"], 0);
    assert_eq!(groups[0]["light"], 1);
    assert_eq!(groups[1]["flags"][0], "no light/α/γ chain");
    assert_eq!(s.partner_of(0), Some(1));
    let d: Value = serde_json::from_str(&s.detail(0, 120, Partner::Auto).unwrap()).unwrap();
    assert_eq!(d["structure"]["partner"], 1);
    assert_eq!(d["structure"]["model"], "antibody");
    // splitting by hand wins over the cell, and can be undone
    s.set_partner(0, -1).unwrap();
    assert_eq!(s.partner_of(0), None);
    s.set_partner(0, -2).unwrap();
    assert_eq!(s.partner_of(0), Some(1));
    // a heavy chain can't be paired with a TCR chain
    assert!(s.set_partner(0, 2).is_none());
}

#[test]
fn pdb_from_atom14() {
    let s = annotated(&examples());
    let p = structure::plan(&s.results, 0, Partner::None).unwrap();
    let n: usize = p.chains.iter().map(|c| c.residues.len()).sum();
    let mut atoms = vec![f32::NAN; n * 14 * 3];
    for (i, a) in atoms.iter_mut().enumerate() {
        if i % (14 * 3) < 5 * 3 {
            *a = i as f32 / 100.0;
        }
    }
    let names = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    let mut ra: HashMap<String, Vec<String>> = HashMap::new();
    for aa in "ARNDCQEHILKMFPSTWYV".chars() {
        ra.insert(aa.to_string(), names(&["CA", "N", "C", "CB", "O"]));
    }
    ra.insert("G".into(), names(&["CA", "N", "C", "CA", "O"]));
    let text = structure::pdb(&p, &atoms, &ra, true);
    let atom_lines: Vec<&str> = text.lines().filter(|l| l.starts_with("ATOM")).collect();
    let glycines = p.chains[0].residues.iter().filter(|r| r.aa == 'G').count();
    assert_eq!(atom_lines.len(), 5 * n - glycines);
    assert!(atom_lines.iter().all(|l| l.len() == 78 && &l[21..22] == "H"));
    // first residue: IMGT 1, filled from germline (B-factor 1.00)
    assert_eq!(&atom_lines[0][22..27], "   1 ");
    assert_eq!(&atom_lines[0][60..66], "  1.00");
    assert!(text.contains("TER") && text.ends_with("END\n"));
}

#[test]
fn session_is_per_thread_state() {
    session::with(|s| {
        s.set_input(input::parse_text(&examples()));
        assert_eq!(s.records.len(), 3);
    });
}

#[test]
fn project_round_trip() {
    let mut s = annotated(&examples());
    s.choose_allele(0, "v", "IGHV3-23D*01").unwrap();
    s.set_partner(0, -1).unwrap(); // keep the heavy chain alone
    let p = s.to_project("15.12.2026 10:42");
    let text = serde_json::to_string(&p).unwrap();
    let v: Value = serde_json::from_str(&text).unwrap();
    assert_eq!(v["format"], "receptorview-project");
    let latest = receptorview::refs::manifest().species[0].versions[0].id.clone();
    assert_eq!(v["reference"], serde_json::json!({ "kind": "builtin", "id": "human", "version": latest }));
    assert_eq!(v["records"][0]["alleles"], serde_json::json!({ "v": "IGHV3-23D*01" }));
    assert!(v["records"][1].get("alleles").is_none());
    assert_eq!(v["single"], serde_json::json!([0]));

    // a new session from the file gives the same choices and receptors
    let mut t = Session::default();
    t.load_project(serde_json::from_str(&text).unwrap());
    t.annotate_range(0, 3, &t.scheme.clone());
    assert_eq!(t.results[0].v.as_ref().unwrap().call, "IGHV3-23D*01");
    let names = |s: &Session| s.receptors().iter().map(|r| r.name.clone()).collect::<Vec<_>>();
    assert_eq!(names(&t), names(&s));
    assert_eq!(t.partner_of(0), None);

    // and through the page's entry point, which also checks the file
    let Ok(receptorview::project::Opened::Done(info)) = receptorview::project::open(&text) else { panic!("not opened") };
    assert_eq!(info, "project with 3 sequences, alleles chosen for 1 (saved 15.12.2026 10:42)");
}

#[test]
fn input_calls_are_kept_and_compared() {
    // the examples as an AIRR table with their own calls: V agrees (one of our tied alleles),
    // allele differs, gene differs; we keep our calls and mark the differences
    let first = annotated(&examples());
    let seqs: Vec<&str> = first.records.iter().map(|r| r.0.sequence.as_str()).collect();
    let v0 = first.results[0].v.as_ref().unwrap().call.clone();
    let v1_gene = first.results[1].v.as_ref().unwrap().call.split('*').next().unwrap().to_string();
    let tsv = format!(
        "sequence_id\tsequence\tv_call\tj_call\nh\t{}\t{v0}\t\nk\t{}\t{v1_gene}*99\t\nt\t{}\tTRBV7-2*01,TRBV7-3*01\tIGHJ4*02\n",
        seqs[0], seqs[1], seqs[2]
    );
    let s = annotated(&tsv);
    let agree = |i: usize| s.results[i].input_calls.iter().map(|c| format!("{}:{}", c.segment, c.agree)).collect::<Vec<_>>().join(" ");
    assert_eq!(agree(0), "v:same");
    assert_eq!(agree(1), "v:allele", "{:?}", s.results[1].input_calls);
    assert_eq!(agree(2), "v:gene j:gene");
    // ours stay the calls; the list row carries the input's call only where it differs
    assert_eq!(s.results[1].v.as_ref().unwrap().call, first.results[1].v.as_ref().unwrap().call);
    let row = |i: usize| serde_json::to_value(receptorview::view::row(&s.results[i])).unwrap();
    assert!(row(0)["v"].get("input").is_none());
    assert_eq!(row(1)["v"]["input"], format!("{v1_gene}*99"));
    // and the AIRR export has both
    let (_, out) = s.export("airr", None).unwrap();
    let lines: Vec<Vec<&str>> = out.lines().map(|l| l.split('\t').collect()).collect();
    let col = |name: &str| lines[0].iter().position(|h| *h == name).unwrap();
    assert_eq!(lines[3][col("input_v_call")], "TRBV7-2*01,TRBV7-3*01");
    assert_ne!(lines[3][col("v_call")], "TRBV7-2*01,TRBV7-3*01");
}

#[test]
fn curation_changes_are_logged_and_exported() {
    let mut s = annotated(&examples());
    s.now = "15.12.2026 10:00".into();
    // status for a receptor's chains, a note, corrections
    s.set_status(&[0, 1], "reviewed").unwrap();
    s.set_note(1, "check FR1 by Sanger").unwrap();
    assert!(s.correct(2, "locus", "IGQ").is_err());
    s.correct(2, "productive", "F").unwrap();
    assert_eq!(s.results[2].productive, Some(false));
    assert_eq!(s.results[2].curation.status.as_str(), "edited");
    // a fixed base: re-annotated, the original read kept
    let orig = s.results[0].sequence.clone();
    let pos = s.results[0].v.as_ref().unwrap().q_start + 30;
    let base = &orig[pos..pos + 1];
    let to = if base == "A" { "G" } else { "A" };
    let before = s.results[0].v.as_ref().unwrap().identity;
    s.fix_base(0, pos, 1, to).unwrap();
    assert!(s.results[0].v.as_ref().unwrap().identity < before);
    assert_eq!(s.results[0].original_sequence.as_deref(), Some(s.records[0].0.sequence.as_str()));
    assert_eq!(s.results[0].edits, format!("{}{base}>{to}", pos + 1));
    assert_eq!(s.results[0].curation.status.as_str(), "reviewed"); // stays as set
    s.undo_fix(0).unwrap();
    assert_eq!(s.results[0].sequence, orig);
    // ends: don't fill the 5' end from germline
    let added = s.results[0].completed.as_ref().unwrap().added_5prime;
    assert!(added > 0);
    s.set_ends(0, receptorview::annotate::Ends { no_fill_5: true, ..Default::default() }).unwrap();
    let c = s.results[0].completed.as_ref().unwrap();
    assert_eq!(c.added_5prime, 0);
    assert_eq!(c.nt.len() % 3, 0);
    assert!(!c.numbering.is_empty(), "the shorter completed sequence is still numbered");
    // cut 6 more read bases at the 5' end: filled from germline instead
    s.set_ends(0, receptorview::annotate::Ends { cut_5: 6, ..Default::default() }).unwrap();
    assert_eq!(s.results[0].completed.as_ref().unwrap().added_5prime, added + 6);
    // the alignment shows the 6 cut read bases as cut (not as filled germline before them)
    let d: serde_json::Value = serde_json::from_str(&s.detail(0, 60, receptorview::structure::Partner::None).unwrap()).unwrap();
    let cells: Vec<&serde_json::Value> = d["alignment"]["blocks"].as_array().unwrap().iter().flat_map(|b| b.as_array().unwrap()).flat_map(|row| row["cells"].as_array().unwrap()).collect();
    let cut: Vec<&serde_json::Value> = cells.iter().copied().filter(|c| c["c"] == "cut").collect();
    assert_eq!(cut.len(), 6);
    assert!(cut.iter().all(|c| c["e"] == "5" && c["q"].is_u64()));
    assert_eq!(d["alignment"]["filled_5"], added);
    // per-residue values for colouring: the protein shown, with a value per residue
    let aln = &d["alignment"];
    let n = aln["aa"].as_str().unwrap().len();
    assert!(n > 100);
    assert_eq!(aln["hydropathy"].as_array().unwrap().len(), n);
    assert_eq!(aln["charge"].as_array().unwrap().len(), n);
    let indexed: Vec<&serde_json::Value> = cells.iter().copied().filter(|c| c["r"].is_u64()).collect();
    assert_eq!(indexed.len(), n, "every residue of the protein is a cell the page can colour");
    for c in indexed {
        let k = c["r"].as_u64().unwrap() as usize;
        assert_eq!(c["t"].as_str().unwrap(), &aln["aa"].as_str().unwrap()[k..k + 1]);
    }

    // receptor status from its chains
    let r = s.receptors().into_iter().find(|r| r.heavy == Some(0)).unwrap();
    assert_eq!(r.status, "reviewed");
    s.set_status(&[2], "excluded").unwrap();

    // the change log, and the curated export without the excluded chain
    let changes: Vec<String> = s.log.iter().map(|c| c.change.clone()).collect();
    let fixed = format!("base {}", pos + 1);
    let undone = format!("undo fix at {}", pos + 1);
    assert_eq!(changes, ["status", "status", "note", "productive", &fixed, &undone, "ends", "ends", "status"]);
    let (_, out) = s.export("curated", None).unwrap();
    let lines: Vec<Vec<&str>> = out.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(lines.len(), 3);
    let col = |n: &str| lines[0].iter().position(|h| *h == n).unwrap();
    assert_eq!(lines[2][col("curation_note")], "check FR1 by Sanger");
    assert_eq!(lines[1][col("curation_edits")], "5' cut 6 nt");
    let (_, log) = s.export("log", None).unwrap();
    // a receptor's chains: one file with a row per chain and their shared cell_id
    let (name, pair) = s.export("airr", Some(&[0, 1])).unwrap();
    let rows: Vec<Vec<&str>> = pair.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 3, "{name}");
    let cell = rows[0].iter().position(|h| *h == "cell_id").unwrap();
    assert_eq!(rows[1][cell], rows[2][cell]);
    assert!(name.ends_with("_airr.tsv") && !name.starts_with("receptorview"), "{name}");
    assert!(log.starts_with("when\tsequence_id\tchange\tbefore\tafter\n15.12.2026 10:00\t"));

    // and it all survives a project file
    let text = serde_json::to_string(&s.to_project("")).unwrap();
    let mut t = Session::default();
    t.load_project(serde_json::from_str(&text).unwrap());
    t.annotate_range(0, 3, "imgt");
    assert_eq!(t.log, s.log);
    assert_eq!(t.results[1].curation.note, "check FR1 by Sanger");
    assert_eq!(t.results[2].productive, Some(false));
    assert_eq!(t.results[0].completed.as_ref().unwrap().added_5prime, added + 6);
}

/// A new numbering scheme, chain on screen first: the same rows as annotating everything again,
/// and the chains not yet done keep their old results meanwhile.
#[test]
fn refresh_in_any_order_matches_a_full_run() {
    let mut s = annotated(&examples());
    let row = |s: &Session, i: usize| serde_json::to_value(receptorview::view::row(&s.results[i])).unwrap();
    let old0 = row(&s, 0);
    let got = s.refresh(&[2, 1], "kabat");
    assert!(got.iter().all(Option::is_some));
    assert_eq!(row(&s, 0), old0, "chain 0 not refreshed yet");
    s.refresh(&[0], "kabat");
    let want = annotated(&examples());
    let mut want = want;
    let n = want.records.len();
    want.annotate_range(0, n, "kabat");
    for i in 0..n {
        assert_eq!(row(&s, i), row(&want, i));
    }
    // nothing annotated yet: nothing to refresh
    let mut empty = Session { scheme: "imgt".into(), ..Default::default() };
    empty.set_input(input::parse_text(&examples()));
    assert!(empty.refresh(&[0], "imgt")[0].is_none());
}

/// A new numbering scheme reuses the gene calls (the alignments) and numbers again: the
/// result must be what annotating from scratch with that scheme gives, for nucleotide and
/// protein input. (Loci and germline sets are checked in tests/reference.rs.)
#[test]
fn new_scheme_reuses_gene_calls_with_the_same_result() {
    let all = |s: &Session| serde_json::to_value(&s.results).unwrap();
    let nt = annotated(&examples());
    let protein = nt.results[0].aa.trim_end_matches('*').to_string();
    let text = format!("{}>prot\n{protein}\n", examples());
    receptorview::annotate::forget_gene_calls();
    let mut s = annotated(&text);
    let n = s.records.len();
    for scheme in ["kabat", "chothia", "imgt"] {
        s.refresh(&(0..n).collect::<Vec<_>>(), scheme);
        receptorview::annotate::forget_gene_calls();
        receptorview::annotate::forget_numbering();
        let mut fresh = Session { scheme: scheme.into(), ..Default::default() };
        fresh.set_input(input::parse_text(&text));
        fresh.annotate_range(0, n, scheme);
        assert_eq!(all(&s), all(&fresh), "{scheme}");
    }
    assert_eq!(s.results[3].input_type, "aa");
    assert!(s.results[3].v.is_some(), "the protein gets a V call");
}

/// The page's receptors are made once per change and kept for reads; any change through
/// `session::with` must make them again (here: a receptor's status follows its chains').
#[test]
fn kept_receptors_follow_changes() {
    session::with(|s| {
        s.set_input(input::parse_text(&examples()));
        let n = s.records.len();
        s.annotate_range(0, n, "imgt");
    });
    let status = || session::read_paired(|_, rec| rec.iter().map(|r| serde_json::to_value(r).unwrap()["status"].clone()).collect::<Vec<_>>());
    assert!(status().iter().all(|st| st == "new"));
    let before = status();
    assert_eq!(status(), before, "reads keep them");
    session::with(|s| s.set_status(&[0, 1, 2], "flagged")).unwrap();
    assert!(status().iter().all(|st| st == "flagged"), "{:?}", status());
}

/// A status or note keeps the pairing and brings only the statuses up to date: the same
/// receptors as pairing everything again.
#[test]
fn status_changes_keep_the_pairing() {
    session::with(|s| {
        s.set_input(input::parse_text(&examples()));
        let n = s.records.len();
        s.annotate_range(0, n, "imgt");
    });
    let all = || session::read_paired(|_, rec| serde_json::to_value(rec).unwrap());
    all();
    session::with_same_pairs(|s| s.set_status(&[1], "flagged")).unwrap();
    session::with_same_pairs(|s| s.set_note(0, "odd CDR3")).unwrap();
    let kept = all();
    let fresh = session::read(|s| serde_json::to_value(s.receptors()).unwrap());
    assert_eq!(kept, fresh);
    assert!(kept.as_array().unwrap().iter().any(|r| r["status"] != "new"), "{kept}");
}

/// With Kabat the alignment marks where its CDR3 and the IMGT CDR3 (shown and exported)
/// differ: for the heavy chain the two residues before Kabat 95; with IMGT nothing.
#[test]
fn alignment_marks_cdr3_differences_from_imgt() {
    let mut s = annotated(&examples());
    let marked = |s: &Session| {
        let d: Value = serde_json::from_str(&s.detail(0, 120, Partner::Auto).unwrap()).unwrap();
        let cells: Vec<Value> = d["alignment"]["blocks"].as_array().unwrap().iter().flat_map(|b| b.as_array().unwrap().iter().flat_map(|row| row["cells"].as_array().unwrap().clone())).collect();
        let n = cells.iter().filter(|c| c["c"].as_str().is_some_and(|c| c.contains("cdr3-diff"))).count();
        (n, d["alignment"]["cdr3_differs"].clone(), cells.iter().find(|c| c["c"].as_str().is_some_and(|c| c.contains("cdr3-diff"))).map(|c| c["h"].clone()))
    };
    assert_eq!(marked(&s).0, 0);
    let n = s.records.len();
    s.annotate_range(0, n, "kabat");
    let (cells, name, tip) = marked(&s);
    assert_eq!(cells, 6, "two residues, three bases each");
    assert_eq!(name, "Kabat");
    assert!(tip.unwrap().as_str().unwrap().starts_with("In the IMGT CDR3"));
}

#[test]
fn fastq_quality_trims_ends_and_follows_the_read() {
    use receptorview::annotate::Ends;
    use receptorview::quality::{to_phred33, FIXED};
    use receptorview::seq::revcomp;
    let heavy = input::parse_text(&examples()).records[0].sequence.clone();
    let clean = annotated(&heavy).results[0].completed.as_ref().unwrap().nt.clone();
    // two mutations in a poor 5' stretch of the read (inside V)
    let mut read = heavy.clone().into_bytes();
    for k in [5, 10] {
        read[k] = if read[k] == b'A' { b'C' } else { b'A' };
    }
    let mut qual = vec![5u8; 15];
    qual.resize(read.len(), 38);
    let fwd = format!("@h\n{}\n+\n{}\n", String::from_utf8_lossy(&read), to_phred33(&qual));
    let rev_q: Vec<u8> = qual.iter().rev().copied().collect();
    let rev = format!("@h\n{}\n+\n{}\n", String::from_utf8_lossy(&revcomp(&read)), to_phred33(&rev_q));
    for (text, reversed) in [(fwd, false), (rev, true)] {
        let mut s = annotated(&text);
        let a = s.results[0].clone();
        assert_eq!(a.rev_comp, reversed);
        assert_eq!(a.quality.as_deref().unwrap()[..15], [5; 15], "quality follows the strand");
        let c = a.completed.clone().unwrap();
        assert!(c.low_quality_5 > 0 && c.low_quality_3 == 0, "{c:?}");
        // the poor bases are left out and germline fills in: as if the read had no mutations
        assert_eq!(c.nt, clean);
        let low: Vec<_> = a.mutations.iter().filter(|m| m.quality == Some(5)).map(|m| m.q_pos).collect();
        assert_eq!(low, [5, 10]);
        assert!(a.notes.iter().any(|n| n.starts_with("2 of the 16 mutations are at bases below Q20")), "{:?}", a.notes);
        // a fixed base gets no score of its own, the others stay in place
        s.fix_base(0, 20, 1, if a.sequence.as_bytes()[20] == b'A' { "C" } else { "A" }).unwrap();
        let q = s.results[0].quality.clone().unwrap();
        assert_eq!((q[14], q[15], q[20]), (5, 38, FIXED));
        assert_eq!(s.results[0].completed.as_ref().unwrap().low_quality_5, c.low_quality_5);
        // keeping the poor ends puts the read's bases (and mutations) back
        s.set_ends(0, Ends { keep_low_quality: true, ..Default::default() }).unwrap();
        let c = s.results[0].completed.as_ref().unwrap();
        assert_eq!((c.cut_5, c.low_quality_5), (0, 0));
        assert_ne!(c.nt, clean);
        // and the project (save, undo) keeps the scores
        let p = serde_json::to_string(&s.to_project("x")).unwrap();
        let mut t = Session::default();
        t.load_project(serde_json::from_str(&p).unwrap());
        assert_eq!(t.records[0].0.quality, s.records[0].0.quality);
    }
}
