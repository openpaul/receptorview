//! End-to-end checks on synthetic rearrangements built from the embedded germlines.

use receptorview::annotate::annotate_record;
use receptorview::refs::refs;
use receptorview::seq::revcomp;

fn germ(name: &str) -> Vec<u8> {
    refs().alleles.iter().find(|a| a.name == name).unwrap_or_else(|| panic!("{name}")).seq.clone()
}

/// V (to Cys104 + 2 codons) + N + D + N + J, in frame.
fn rearrange(v: &str, d: Option<&str>, j: &str) -> Vec<u8> {
    let r = refs();
    let va = r.alleles.iter().find(|a| a.name == v).unwrap();
    let ja = r.alleles.iter().find(|a| a.name == j).unwrap();
    let vc = va.anchor.unwrap();
    let mut s = va.seq[..vc + 9].to_vec(); // C A R
    let mut mid = b"GGGG".to_vec(); // reads D genes in their stop-free frame
    if let Some(d) = d {
        mid.extend_from_slice(&germ(d));
    }
    mid.extend_from_slice(b"TC");
    // J: keep from anchor - 12 so the J is recognisable; fix frame so the anchor lands in frame
    let jstart = ja.anchor.unwrap().saturating_sub(12);
    let mut total = s.len() + mid.len() + (ja.anchor.unwrap() - jstart);
    while total % 3 != 0 {
        mid.push(b'A');
        total += 1;
    }
    s.extend_from_slice(&mid);
    s.extend_from_slice(&ja.seq[jstart..]);
    s
}

#[test]
fn heavy_chain_germline() {
    let s = rearrange("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02");
    let a = annotate_record("h", std::str::from_utf8(&s).unwrap(), "imgt");
    assert_eq!(a.error, None, "{:?}", a.notes);
    assert_eq!(a.locus.as_deref(), Some("IGH"));
    assert!(a.v.as_ref().unwrap().ties.contains(&"IGHV3-23*01".to_string()));
    assert!(a.j.as_ref().unwrap().call.starts_with("IGHJ4"), "{:?}", a.j);
    assert_eq!(a.productive, Some(true), "{a:#?}");
    assert_eq!(a.shm.as_ref().unwrap().v_mutations, 0);
    assert!(a.cdr3_aa.as_ref().unwrap().starts_with("AK"), "{:?}", a.cdr3_aa);
    assert!(a.junction_aa.as_ref().unwrap().starts_with("CAK"));
    assert!(a.junction_aa.as_ref().unwrap().ends_with('W'));
    let names: Vec<_> = a.regions.iter().map(|r| r.name.as_str()).collect();
    assert_eq!(names, ["fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4"]);
    assert!(a.aa.starts_with("EVQLLESGGG"), "{}", a.aa);
}

#[test]
fn mutations_truncation_and_reverse_complement() {
    let mut s = rearrange("IGHV1-69*01", Some("IGHD2-2*01"), "IGHJ6*02");
    // mutate: codon 31 position 2 and a silent third-position change in codon 10
    let c31 = 30 * 3 + 1;
    s[c31] = if s[c31] == b'A' { b'G' } else { b'A' };
    let trunc5 = 2; // 10x style 5' truncation
    let trunc3 = 4;
    let s: Vec<u8> = s[trunc5..s.len() - trunc3].to_vec();
    let rc = revcomp(&s);
    let a = annotate_record("m", std::str::from_utf8(&rc).unwrap(), "kabat");
    assert!(a.rev_comp);
    assert_eq!(a.v.as_ref().unwrap().call.split('*').next(), Some("IGHV1-69"));
    let shm = a.shm.as_ref().unwrap();
    assert_eq!(shm.v_mutations, 1, "{:?}", a.mutations);
    assert_eq!(a.scheme, "kabat");
    let c = a.completed.as_ref().unwrap();
    assert_eq!(c.added_5prime, trunc5);
    assert!(c.added_3prime >= trunc3);
    assert!(c.aa.starts_with("QVQLVQSG"), "{}", c.aa);
    assert!(c.aa.ends_with("TVSS"), "{}", c.aa);
    assert_eq!(c.nt.len() % 3, 0);
}

#[test]
fn tcr_beta() {
    let s = rearrange("TRBV20-1*01", Some("TRBD1*01"), "TRBJ2-7*01");
    let a = annotate_record("t", std::str::from_utf8(&s).unwrap(), "imgt");
    assert_eq!(a.locus.as_deref(), Some("TRB"), "{:?}", a.error);
    assert!(a.j.as_ref().unwrap().call.starts_with("TRBJ2-7"));
    assert_eq!(a.productive, Some(true), "{:?} {:?}", a.notes, a.junction_aa);
    assert!(a.cdr3_aa.is_some());
}

#[test]
fn light_chains() {
    for (v, j, locus) in [("IGKV1-39*01", "IGKJ1*01", "IGK"), ("IGLV2-14*01", "IGLJ2*01", "IGL"), ("TRAV12-2*01", "TRAJ33*01", "TRA")] {
        let s = rearrange(v, None, j);
        let a = annotate_record(v, std::str::from_utf8(&s).unwrap(), "imgt");
        assert_eq!(a.locus.as_deref(), Some(locus));
        assert_eq!(a.productive, Some(true), "{v}: {:?} {:?} {:?}", a.notes, a.junction_aa, a.j.as_ref().map(|j| &j.call));
    }
}

#[test]
fn protein_input() {
    let a = annotate_record("p", "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDRGYSSGWYFDYWGQGTLVTVSS", "imgt");
    assert_eq!(a.input_type, "aa");
    assert_eq!(a.cdr3_aa.as_deref(), Some("AKDRGYSSGWYFDY"));
    assert!(a.properties.unwrap().isoelectric_point > 4.0);
}

/// Print a one-line summary per record of the FASTA file in $FA (debug helper).
#[test]
#[ignore]
fn dump() {
    let text = std::fs::read_to_string(std::env::var("FA").unwrap()).unwrap();
    for a in receptorview::annotate::annotate_text(&text, "imgt") {
        println!(
            "{} {:?} V={:?} D={:?} J={:?} prod={:?} junction={:?} shm={:?} completed={:?} liabilities={:?} notes={:?} err={:?}",
            a.id, a.locus, a.v.as_ref().map(|h| (&h.call, h.identity)), a.d.as_ref().map(|h| &h.call),
            a.j.as_ref().map(|h| &h.call), a.productive, a.junction_aa,
            a.shm.as_ref().map(|s| (s.v_mutations, s.r_cdr, s.s_cdr, s.r_fr, s.s_fr)),
            a.completed.as_ref().map(|c| &c.notes), a.liabilities.iter().map(|l| (l.kind, l.position.clone())).collect::<Vec<_>>(),
            a.notes, a.error
        );
    }
}

/// A full-length read whose first V base and last J base are mutated must keep those bases:
/// completion only fills in bases that are actually missing from the read.
#[test]
fn completion_keeps_mismatched_end_bases() {
    let mut s = rearrange("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02");
    let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
    s[0] = flip(s[0]);
    let last = s.len() - 1;
    s[last] = flip(s[last]);
    let a = annotate_record("e", std::str::from_utf8(&s).unwrap(), "imgt");
    let c = a.completed.as_ref().unwrap();
    assert_eq!(c.added_5prime, 0, "{:?}", c.notes);
    assert_eq!(c.added_3prime, 0, "{:?}", c.notes);
    assert_eq!(c.nt.as_bytes()[0], s[0]);
    let full = &s[..s.len() - s.len() % 3];
    assert_eq!(c.nt.as_bytes(), full);
}

/// Bases upstream of the V gene (e.g. a leader) are not part of the V(D)J and are removed.
#[test]
fn completion_removes_leader_and_fills_truncation() {
    let s = rearrange("IGKV1-39*01", None, "IGKJ1*01");
    let mut with_leader = b"ATGAGGGTCCCCGCTCAGCTCCTGGGGCTCCTGCTGCTCTGGCTCCCAGGTGCCAGATGT".to_vec();
    with_leader.extend_from_slice(&s[..s.len() - 5]);
    let a = annotate_record("l", std::str::from_utf8(&with_leader).unwrap(), "imgt");
    let c = a.completed.as_ref().unwrap();
    assert_eq!(c.added_5prime, 0, "{:?}", c.notes);
    assert_eq!(c.added_3prime, 5, "{:?}", c.notes);
    assert!(c.aa.starts_with("DIQMTQ"), "{}", c.aa);
}

#[test]
fn germline_override_and_alternatives() {
    let s = rearrange("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02");
    let s = std::str::from_utf8(&s).unwrap();
    let a = annotate_record("o", s, "imgt");
    let v = a.v.as_ref().unwrap();
    assert!(!v.forced);
    assert!(v.alternatives.len() > 5);
    let other = v.alternatives.iter().find(|x| !x.call.starts_with("IGHV3-23")).unwrap().call.clone();
    let ov = receptorview::annotate::Overrides { v: Some(other.clone()), d: None, j: Some("IGHJ6*02".into()) };
    let b = receptorview::annotate::annotate_record_with("o", s, "imgt", &ov);
    assert_eq!(b.v.as_ref().unwrap().call, other);
    assert!(b.v.as_ref().unwrap().forced);
    assert_eq!(b.j.as_ref().unwrap().call, "IGHJ6*02");
    assert!(b.shm.unwrap().v_mutations > 0);
}

#[test]
fn vernier_positions() {
    let a = annotate_record("p", "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDRGYSSGWYFDYWGQGTLVTVSS", "imgt");
    // Kabat H2 = V, H94 = K (in ...YYCAK), H71 = R
    let res: String = a.vernier.iter().map(|&i| a.aa.as_bytes()[i] as char).collect();
    assert_eq!(a.vernier.len(), 16, "{res}");
    assert!(res.starts_with('V'), "{res}");
    let t = annotate_record("t", std::str::from_utf8(&rearrange("TRBV20-1*01", None, "TRBJ2-7*01")).unwrap(), "imgt");
    assert!(t.vernier.is_empty());
}
