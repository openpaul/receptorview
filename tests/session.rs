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
    s.annotate_range(0, 2, "imgt");
    s.annotate_range(2, n, "imgt");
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
    // heavy + kappa: the light chain is offered as the 3D partner, but not picked automatically (3 inputs)
    let st = &d["structure"];
    assert_eq!(st["model"], "nanobody");
    assert_eq!(st["candidates"][0]["i"], 1);
    let paired: Value = serde_json::from_str(&s.detail(0, 120, Partner::Index(1)).unwrap()).unwrap();
    assert_eq!(paired["structure"]["model"], "antibody");
    assert_eq!(paired["structure"]["chains"][1]["id"], "L");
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
    // the kappa example is the reverse strand: AIRR keeps the input orientation
    let kappa: Vec<&str> = lines[2].split('\t').collect();
    assert_eq!(kappa[head.iter().position(|h| *h == "rev_comp").unwrap()], "T");
    let (name, fa) = s.export("completed", Some(0)).unwrap();
    assert_eq!(name, "heavy_completed.fasta");
    assert!(fa.starts_with(">heavy IGHV3-23*01 IGHD3-22*01 IGHJ4*02 [added 1 nt"));
    let (_, js) = s.export("json", Some(1)).unwrap();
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
    let s = annotated(&table);
    let groups = serde_json::to_value(receptorview::view::pairs(&s.results)).unwrap();
    assert_eq!(groups[0]["key"], "cell c1");
    assert_eq!(groups[0]["heavy"], serde_json::json!([0]));
    assert_eq!(groups[0]["light"], serde_json::json!([1]));
    assert_eq!(groups[1]["flags"][0], "no light/α/γ chain");
    let p = structure::plan(&s.results, 0, Partner::Auto).unwrap();
    assert_eq!(p.partner, Some(1));
    assert_eq!(p.model, Some("antibody"));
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
