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
    assert_eq!(a.reference, "Human");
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
}
