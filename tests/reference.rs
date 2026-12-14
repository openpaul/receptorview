//! Swapping the germline reference. One test function: the reference is process-global.
use receptorview::annotate::annotate_record;
use receptorview::refs::{builtin, parse_custom, refs, set_reference};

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

    set_reference(None);
    let a = annotate_record("x", &read, "imgt");
    assert_eq!(a.reference, "Human (built-in)");
    assert!(a.v.as_ref().unwrap().alternatives.len() > 1);
}
