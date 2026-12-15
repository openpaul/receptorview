//! Swapping the germline reference. One test function: the reference is process-global.
use receptorview::annotate::annotate_record;
use receptorview::refs::{builtin, builtin_set, parse_custom, refs, set_reference, use_builtin, Segment};

#[test]
fn custom_fasta_reference_swaps_in_and_out() {
    // a tiny reference: one V, one J, IGHG1, written as IMGT-style FASTA (lowercase, gap dots)
    let get = |n: &str| String::from_utf8(builtin().alleles.iter().find(|a| a.name == n).unwrap().seq.clone()).unwrap();
    let v = get("IGHV3-23*01");
    let j = get("IGHJ4*02");
    let c = get("IGHG1*03");
    let gapped: String = v.to_lowercase().chars().enumerate().flat_map(|(i, ch)| if i == 30 { vec!['.', '.', '.', ch] } else { vec![ch] }).collect();
    let fasta = format!(">X1|IGHV3-23*01|Homo sapiens|F|V-REGION\n{gapped}\n>IGHJ4*02\n{j}\n>IGHG1*03 CH1\n{c}\n>weird_name\nACGT\n");
    let r = parse_custom(&fasta, "mini").unwrap();
    assert_eq!(r.alleles.len(), 3);
    assert_eq!(r.info.skipped, vec!["weird_name".to_string()]);
    assert!(parse_custom(">foo\nACGT\n", "bad").is_err());

    let read = format!("{v}GGGGAAA{}{}", &j[..], &c[..60]);
    set_reference(Some(r));
    let a = annotate_record("x", &read, "imgt");
    assert_eq!(a.reference, "mini");
    assert_eq!(a.v.as_ref().unwrap().ties, vec!["IGHV3-23*01".to_string()]);
    assert_eq!(a.j.as_ref().unwrap().call, "IGHJ4*02");
    assert_eq!(a.isotype.as_deref(), Some("IgG1"));
    assert_eq!(a.v.as_ref().unwrap().alternatives.len(), 1);
    assert_eq!(refs().alleles.len(), 3);
    // a TRB read against an IG-only reference: no V call rather than a wrong one
    let trb = format!("{}GGGG{}", get("TRBV20-1*01"), get("TRBJ2-7*01"));
    let t = annotate_record("t", &trb, "imgt");
    assert!(t.v.is_none(), "{:?}", t.v.as_ref().map(|h| (&h.call, h.identity)));

    // a project keeps an uploaded set whole, and opening it brings the set back
    receptorview::project::remember_custom("mini", &fasta);
    let mut sess = receptorview::session::Session { scheme: "imgt".into(), ..Default::default() };
    sess.set_input(receptorview::input::parse_text(&format!(">x\n{read}\n")));
    let saved = serde_json::to_string(&sess.to_project("")).unwrap();
    assert!(saved.contains("\"kind\":\"custom\",\"name\":\"mini\""));
    set_reference(None);
    assert_eq!(refs().info.name, "Human");
    receptorview::project::open(&saved).unwrap();
    assert_eq!(refs().info.name, "mini");
    assert_eq!(refs().alleles.len(), 3);

    set_reference(None);
    let a = annotate_record("x", &read, "imgt");
    assert!(a.reference.starts_with("Human 20"), "{}", a.reference);
    assert!(a.v.as_ref().unwrap().alternatives.len() > 1);

    // built-in mouse sets: synthetic heavy (with IgG constant) and kappa chains per strain
    for (id, igg, isotype) in [("mouse_c57bl6", "IGHG2C", "IgG2a/c"), ("mouse_balbc", "IGHG1", "IgG1")] {
        let m = builtin_set(id).unwrap();
        let first = |locus: &str, seg: Segment| m.alleles.iter().find(|a| a.locus == locus && a.segment == seg && a.anchor.is_some() && a.functional != Some(false)).unwrap();
        let c_of = |name: &str| String::from_utf8(m.alleles.iter().find(|a| a.name == name).unwrap().seq.clone()).unwrap();
        let rearr = |v: &receptorview::refs::Allele, j: &receptorview::refs::Allele| {
            let vs = String::from_utf8(v.seq[..v.anchor.unwrap() + 9].to_vec()).unwrap();
            let js = j.anchor.unwrap().saturating_sub(12);
            let mut mid = String::from("GGGGTC");
            while (vs.len() + mid.len() + j.anchor.unwrap() - js) % 3 != 0 {
                mid.push('A');
            }
            format!("{vs}{mid}{}", String::from_utf8(j.seq[js..].to_vec()).unwrap())
        };
        let (hv, hj) = (first("IGH", Segment::V), first("IGH", Segment::J));
        let heavy = format!("{}{}", rearr(hv, hj), &c_of(igg)[..80]);
        let (kv, kj) = (first("IGK", Segment::V), first("IGK", Segment::J));
        let kappa = format!("{}{}", rearr(kv, kj), &c_of("IGKC")[..80]);

        assert!(use_builtin(id));
        assert_eq!(refs().info.id, id);
        let h = annotate_record("h", &heavy, "imgt");
        assert_eq!(h.error, None, "{id}: {:?}", h.notes);
        assert!(h.v.as_ref().unwrap().ties.contains(&hv.name), "{id}: {:?}", h.v.as_ref().map(|v| &v.call));
        assert_eq!(h.v.as_ref().unwrap().identity, 1.0);
        assert_eq!(h.productive, Some(true), "{id}: {:?} {:?}", h.notes, h.junction_aa);
        assert_eq!(h.isotype.as_deref(), Some(isotype), "{id}");
        assert!(h.reference.starts_with("Mouse"));
        let k = annotate_record("k", &kappa, "imgt");
        assert_eq!(k.locus.as_deref(), Some("IGK"), "{id}");
        assert_eq!(k.productive, Some(true), "{id}: {:?}", k.notes);
        assert_eq!(k.isotype.as_deref(), Some("κ"), "{id}");
        // a TCR read against an antibody-only set: no chance V/J call
        let trb = format!("{}GGGG{}", String::from_utf8(builtin().alleles.iter().find(|a| a.name == "TRBV20-1*01").unwrap().seq.clone()).unwrap(),
            String::from_utf8(builtin().alleles.iter().find(|a| a.name == "TRBJ2-7*01").unwrap().seq.clone()).unwrap());
        for s in [trb.clone(), receptorview::seq::revcomp(trb.as_bytes()).into_iter().map(char::from).collect()] {
            let t = annotate_record("t", &s, "imgt");
            assert!(t.v.is_none(), "{id}: {:?}", t.v.as_ref().map(|h| (&h.call, h.q_end - h.q_start)));
        }
    }
    assert!(!use_builtin("rat"));
    assert!(use_builtin("human"));
    assert_eq!(refs().info.id, "human");
    versions_from_parts();
}

/// Versions; called from the test above (the reference is global), ends on the latest human set.
fn versions_from_parts() {
    use receptorview::refs::{assemble, load_version, manifest, use_version, version_files, BUILTINS};
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("web/refs");
    let read = |id: &str, v: &str| -> Vec<String> {
        version_files(id, v).unwrap().iter().map(|(f, _)| std::fs::read_to_string(dir.join(f)).unwrap()).collect()
    };
    // the latest version of every species, rebuilt from its parts, is the built-in data
    for sp in &manifest().species {
        let texts = read(&sp.id, &sp.versions[0].id);
        let texts: Vec<&str> = texts.iter().map(String::as_str).collect();
        let built = BUILTINS.iter().find(|b| b.0 == sp.id).unwrap().1;
        assert!(assemble(&texts) == built, "{} {}", sp.id, sp.versions[0].id);
    }
    let human = &manifest().species.iter().find(|s| s.id == "human").unwrap().versions;
    assert!(human.len() > 1);
    let old = &human[1].id;
    assert_eq!(use_version("human", old), Ok(false)); // not loaded yet
    assert!(use_version("human", "19990101").is_err());
    let texts = read("human", old);
    let texts: Vec<&str> = texts.iter().map(String::as_str).collect();
    assert!(load_version("human", old, &texts[1..]).is_err());
    load_version("human", old, &texts).unwrap();
    assert_eq!(&refs().info.version, old);
    assert!(!refs().info.latest);
    assert!(refs().info.parts.iter().any(|p| p.source == "OGRDB" && p.set == "IGH_VDJ"));
    let get = |n: &str| String::from_utf8(builtin().alleles.iter().find(|a| a.name == n).unwrap().seq.clone()).unwrap();
    let read_seq = format!("{}GGGGAAA{}", get("IGHV3-23*01"), get("IGHJ4*02"));
    assert_eq!(annotate_record("x", &read_seq, "imgt").reference, format!("Human {old}"));

    // a project saved with that version asks for its files once the set is switched away …
    let mut sess = receptorview::session::Session { scheme: "imgt".into(), ..Default::default() };
    sess.set_input(receptorview::input::parse_text(&format!(">x\n{read_seq}\n")));
    let saved = serde_json::to_string(&sess.to_project("")).unwrap();
    assert!(saved.contains(&format!("\"version\":\"{old}\"")));
    assert!(use_builtin("mouse_balbc"));
    // … no: it was loaded before, so it is switched to directly
    assert!(matches!(receptorview::project::open(&saved), Ok(receptorview::project::Opened::Done(_))));
    assert_eq!(&refs().info.version, old);
    // an older mouse version that was never loaded must be fetched
    let mouse = &manifest().species.iter().find(|s| s.id == "mouse_balbc").unwrap().versions;
    let p = saved.replace(&format!("\"id\":\"human\",\"version\":\"{old}\""), &format!("\"id\":\"mouse_balbc\",\"version\":\"{}\"", mouse[1].id));
    assert!(matches!(receptorview::project::open(&p), Ok(receptorview::project::Opened::Need { .. })));
    assert!(use_builtin("human"));
    assert!(refs().info.latest);

    // a locus switched off is not searched: a TRB read finds no V, and comes back when on
    let trb = format!("{}GGGG{}", get("TRBV20-1*01"), get("TRBJ2-7*01"));
    receptorview::refs::set_locus_on("TRB", false);
    assert_eq!(receptorview::refs::loci_off(), vec!["TRB".to_string()]);
    assert!(annotate_record("t", &trb, "imgt").v.is_none());
    assert_eq!(annotate_record("h", &read_seq, "imgt").locus.as_deref(), Some("IGH"));
    receptorview::refs::set_locus_on("TRB", true);
    assert_eq!(annotate_record("t", &trb, "imgt").locus.as_deref(), Some("TRB"));
}
