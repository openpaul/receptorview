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
    // the germline-reverted sequence covers the whole V(D)J too, not only the read
    let g = a.germline_translation.as_ref().unwrap();
    assert!(g.starts_with("QVQLVQSG"), "{g}");
    assert!(g.ends_with("TVSS"), "{g}");
    assert_eq!(a.germline_nt.as_ref().unwrap().len(), c.nt.len());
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
fn text_that_is_not_a_receptor_is_an_error() {
    let a = annotate_record("x", "hello world this is not a sequence", "imgt");
    assert!(a.error.as_deref().unwrap_or("").starts_with("Not recognised"), "{:?}", a.error);
    let b = annotate_record("y", "GATTACAGATTACAGATTACAGATTACAGATTACA", "imgt");
    assert!(b.error.as_deref().unwrap_or("").starts_with("No V gene found"), "{:?}", b.error);
}

#[test]
fn protein_input() {
    let a = annotate_record("p", "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDRGYSSGWYFDYWGQGTLVTVSS", "imgt");
    assert_eq!(a.input_type, "aa");
    assert_eq!(a.cdr3_aa.as_deref(), Some("AKDRGYSSGWYFDY"));
    assert!(a.properties.unwrap().isoelectric_point > 4.0);
    // germline calls from the protein: this is IGHV3-23 / IGHJ4 with a few changes
    let v = a.v.as_ref().unwrap();
    assert!(v.ties.iter().any(|t| t.starts_with("IGHV3-23")), "{:?}", v.ties);
    assert!(a.j.as_ref().unwrap().call.starts_with("IGHJ4"), "{:?}", a.j.as_ref().map(|j| &j.call));
    assert_eq!(a.locus.as_deref(), Some("IGH"));
    let shm = a.shm.as_ref().unwrap();
    assert!(shm.v_aa_aligned > 90 && shm.v_aa_mutations < 6, "{shm:?}");
    let rev = a.germline_translation.as_deref().unwrap();
    assert!(rev.starts_with("EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMS"), "{rev}");
    // a protein that is not a receptor gets no calls
    let b = annotate_record("x", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWUAIIV", "imgt");
    assert!(b.v.is_none());
}

/// Protein input called like the nucleotide sequence it was translated from.
#[test]
fn protein_calls_match_nucleotide_calls() {
    let js = include_str!("../web/examples.js");
    for name in ["heavy", "kappa", "trb"] {
        let line = js.lines().find(|l| l.trim_start().starts_with(&format!("{name}:"))).unwrap();
        let body = &line[line.find('"').unwrap()..line.rfind('"').unwrap() + 1];
        let fasta: String = body.split(" + ").map(|p| serde_json::from_str::<String>(p.trim()).unwrap()).collect();
        let seq: String = fasta.lines().filter(|l| !l.starts_with('>')).collect();
        let nt = annotate_record(name, &seq, "imgt");
        let c = nt.completed.as_ref().unwrap();
        let aa = annotate_record(name, &c.aa, "imgt");
        assert_eq!(aa.input_type, "aa");
        assert_eq!(aa.locus, nt.locus, "{name}");
        let (nv, pv) = (nt.v.as_ref().unwrap(), aa.v.as_ref().unwrap());
        assert!(pv.ties.contains(&nv.call), "{name}: {} not in {:?}", nv.call, pv.ties);
        let (nj, pj) = (nt.j.as_ref().unwrap(), aa.j.as_ref().unwrap());
        assert!(pj.ties.contains(&nj.call), "{name}: {} not in {:?}", nj.call, pj.ties);
        assert_eq!(aa.cdr3_aa, nt.cdr3_aa, "{name}");
        assert_eq!(aa.shm.as_ref().unwrap().v_aa_mutations, nt.shm.as_ref().unwrap().v_aa_mutations, "{name}");
    }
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
    let ov = receptorview::annotate::Overrides { v: Some(other.clone()), d: None, j: Some("IGHJ6*02".into()), c: None, ..Default::default() };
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

/// A 100 bp read covering only the end of FR3, CDR3 and FR4 (either strand) still gets the
/// junction, regions and a germline-completed domain.
#[test]
fn short_fragments_100bp() {
    for (v, d, j) in [
        ("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02"),
        ("IGKV1-39*01", None, "IGKJ1*01"),
        ("TRBV20-1*01", Some("TRBD1*01"), "TRBJ2-7*01"),
    ] {
        let full = rearrange(v, d, j);
        let reference = annotate_record("full", std::str::from_utf8(&full).unwrap(), "imgt");
        let frag = full[full.len() - 100..].to_vec();
        for (strand, seq) in [("fwd", frag.clone()), ("rev", revcomp(&frag))] {
            let a = annotate_record("frag", std::str::from_utf8(&seq).unwrap(), "imgt");
            let ctx = format!("{v} {strand}: err={:?} notes={:?}", a.error, a.notes);
            assert_eq!(a.locus, reference.locus, "{ctx}");
            assert_eq!(a.j.as_ref().map(|h| h.call.clone()), reference.j.as_ref().map(|h| h.call.clone()), "{ctx}");
            assert_eq!(a.junction_aa, reference.junction_aa, "{ctx}");
            assert_eq!(a.junction_filled, 0, "{ctx}");
            assert_eq!(a.productive, Some(true), "{ctx}");
            let names: Vec<&str> = a.regions.iter().map(|r| r.name.as_str()).collect();
            assert_eq!(names.last(), Some(&"fwr4"), "{ctx} {names:?}");
            assert!(names.contains(&"cdr3") && names[0] == "fwr3", "{ctx} {names:?}");
            assert!(a.regions[0].partial, "{ctx}");
            let c = a.completed.as_ref().unwrap();
            assert!(c.added_5prime > 200, "{ctx}");
            assert_eq!(c.domain_end - c.domain_start, reference.completed.as_ref().unwrap().domain_end - reference.completed.as_ref().unwrap().domain_start, "{ctx}");
            assert!(c.filled[0] && !c.filled[c.filled.len() - 2], "{ctx}");
            // completed numbering covers the whole domain; read residues line up via aa_offset
            assert!(c.numbering.first().unwrap().aa_index <= c.domain_start && c.numbering.last().unwrap().aa_index + 1 >= c.domain_end, "{ctx}");
            let (ca, ra) = (c.aa.as_bytes(), a.aa.as_bytes());
            for n in &a.numbering {
                let k = n.aa_index as i64 + c.aa_offset;
                assert!(k >= 0 && !c.filled[k as usize], "{ctx}");
                assert_eq!(ca[k as usize], ra[n.aa_index], "{ctx} at {}", n.position);
            }
        }
    }
}

/// Any 100 bp window (start, middle or end of the V(D)J, either strand, with somatic mutations)
/// must be annotated: correct locus and V gene, regions numbered, J and the junction whenever the
/// window covers them.
#[test]
fn sliding_100bp_windows() {
    let mut failures = Vec::new();
    let mut checked = 0;
    for (v, d, j) in [
        ("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02"),
        ("IGHV1-69*01", Some("IGHD2-2*01"), "IGHJ6*02"),
        ("IGKV1-39*01", None, "IGKJ1*01"),
        ("IGLV2-14*01", None, "IGLJ2*01"),
        ("TRBV20-1*01", Some("TRBD1*01"), "TRBJ2-7*01"),
        ("TRAV12-2*01", None, "TRAJ33*01"),
    ] {
        let mut full = rearrange(v, d, j);
        // ~3% somatic mutations, deterministic, avoiding the first/last codon
        for p in (7..full.len() - 7).step_by(31) {
            full[p] = match full[p] { b'A' => b'G', b'G' => b'A', b'C' => b'T', _ => b'C' };
        }
        let reference = annotate_record("full", std::str::from_utf8(&full).unwrap(), "imgt");
        let jref = reference.j.as_ref().unwrap();
        let (j_start, junction_end) = (jref.q_start, jref.q_end);
        let vgene = v.split('*').next().unwrap();
        for start in (0..=full.len() - 100).step_by(5) {
            let win = &full[start..start + 100];
            for (strand, seq) in [("fwd", win.to_vec()), ("rev", revcomp(win))] {
                checked += 1;
                let a = annotate_record("w", std::str::from_utf8(&seq).unwrap(), "imgt");
                let mut why = Vec::new();
                if a.locus != reference.locus { why.push(format!("locus {:?}", a.locus)); }
                let v_in_window = reference.v.as_ref().unwrap().q_end.saturating_sub(start).min(100);
                if v_in_window >= 60 && !a.v.as_ref().map_or(false, |h| h.ties.iter().any(|t| t.starts_with(vgene))) {
                    why.push(format!("V {:?}", a.v.as_ref().map(|h| &h.call)));
                }
                if a.regions.is_empty() { why.push("no regions".into()); }
                let covers_j = start + 100 >= j_start + 30;
                if covers_j && a.j.as_ref().map(|h| &h.call) != Some(&jref.call) {
                    why.push(format!("J {:?}", a.j.as_ref().map(|h| &h.call)));
                }
                let covers_junction = start + 100 >= junction_end.min(j_start + 30) && start + 30 <= reference.v.as_ref().unwrap().q_end;
                if covers_junction && a.junction_aa != reference.junction_aa {
                    why.push(format!("junction {:?} vs {:?}", a.junction_aa, reference.junction_aa));
                }
                if !why.is_empty() {
                    failures.push(format!("{v} @{start} {strand}: {} | notes {:?} err {:?}", why.join("; "), a.notes, a.error));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{} of {checked} windows failed:\n{}", failures.len(), failures.join("\n"));
}

fn constant(name: &str, len: usize) -> Vec<u8> {
    let a = refs().alleles.iter().find(|a| a.name == name).unwrap_or_else(|| panic!("no {name}"));
    a.seq[..len.min(a.seq.len())].to_vec()
}

/// Reads running past J into the constant gene get a C call and an isotype.
#[test]
fn constant_region_and_isotype() {
    for (v, d, j, c, len, want) in [
        ("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02", "IGHG1*03", 150, "IgG1"),
        ("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02", "IGHM*03", 60, "IgM"),
        ("IGHV1-69*01", Some("IGHD2-2*01"), "IGHJ6*02", "IGHA2*01", 120, "IgA2"),
        ("IGKV1-39*01", None, "IGKJ1*01", "IGKC", 80, "κ"),
        ("TRBV20-1*01", Some("TRBD1*01"), "TRBJ2-7*01", "TRBC2", 80, "TRBC"),
    ] {
        let mut s = rearrange(v, d, j);
        s.extend(constant(c, len));
        for (strand, seq) in [("fwd", s.clone()), ("rev", revcomp(&s))] {
            let a = annotate_record("c", std::str::from_utf8(&seq).unwrap(), "imgt");
            let ctx = format!("{c} {strand}: {:?} {:?} {:?}", a.c.as_ref().map(|h| (&h.call, &h.ties)), a.isotype, a.notes);
            assert!(a.isotype.as_deref().unwrap_or("").starts_with(want), "{ctx}");
            assert!(a.c.as_ref().unwrap().ties.iter().any(|t| t.starts_with(c.split('*').next().unwrap())), "{ctx}");
            assert!(a.alignment.iter().any(|col| col.s == 'C'), "{ctx}");
            // the completed V(D)J still ends at J
            assert_eq!(a.completed.as_ref().unwrap().added_3prime, 0, "{ctx}");
            assert_eq!(a.productive, Some(true), "{ctx}");
        }
    }
    // no constant gene, or unrelated sequence after J
    let mut s = rearrange("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02");
    let a = annotate_record("x", std::str::from_utf8(&s).unwrap(), "imgt");
    assert!(a.c.is_none() && a.isotype.is_none());
    s.extend_from_slice(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCTCGTATGCCGTCTTCTGCTTG");
    let a = annotate_record("x", std::str::from_utf8(&s).unwrap(), "imgt");
    assert!(a.c.is_none(), "{:?}", a.c.as_ref().map(|c| &c.call));
}

/// 10x-style read: TSO before the V, constant gene and poly-A after J.
#[test]
fn adapters_and_constant_flanks() {
    let mut s = b"AAGCAGTGGTATCAACGCAGAGTACATGGG".to_vec();
    s.extend(rearrange("IGKV1-39*01", None, "IGKJ1*01"));
    s.extend(constant("IGKC", 90));
    s.extend_from_slice(b"AAAAAAAAAAAAAAAAAAAA");
    for (strand, seq) in [("fwd", s.clone()), ("rev", revcomp(&s))] {
        let a = annotate_record("x", std::str::from_utf8(&seq).unwrap(), "imgt");
        let names: Vec<(&str, &str)> = a.adapters.iter().map(|h| (h.side.as_str(), h.name.as_str())).collect();
        assert_eq!(names.len(), 2, "{strand} {names:?} {:?}", a.notes);
        assert!(names[0].0 == "5'" && names[0].1.contains("TSO"), "{strand} {names:?}");
        assert!(names[1].0 == "3'" && names[1].1 == "poly-A", "{strand} {names:?}");
        assert_eq!(a.isotype.as_deref(), Some("κ"), "{strand}");
        assert!(a.alignment.iter().filter(|c| c.s == 'A').count() >= 45, "{strand} {}", a.alignment.iter().filter(|c| c.s == 'A').count());
        assert_eq!(a.completed.as_ref().unwrap().added_5prime, 0, "{strand}");
    }
}

/// Heavily mutated V genes (30% of positions changed) are still called.
#[test]
fn heavily_mutated_v_is_called() {
    let g = |n: &str| refs().alleles.iter().find(|a| a.name == n).unwrap().seq.clone();
    let mut v = g("IGHV1-2*02");
    // pseudo-random 30% of positions (deterministic LCG)
    let mut x: u64 = 42;
    for b in v.iter_mut() {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        if (x >> 33) % 100 < 30 {
            *b = match *b { b'A' => b'G', b'G' => b'A', b'C' => b'T', _ => b'C' };
        }
    }
    let mut full = v.clone();
    full.extend_from_slice(b"GGGGAAA");
    full.extend(g("IGHJ2*01"));
    let a = annotate_record("m", std::str::from_utf8(&full).unwrap(), "imgt");
    let h = a.v.as_ref().expect("V call");
    assert!(h.ties.iter().any(|t| t.starts_with("IGHV1-2")), "{:?}", h.call);
    assert!(h.identity < 0.75, "{}", h.identity);
}

/// The exported FR/CDR columns are the V(D)J the read covers, cut into consecutive pieces
/// (no gaps, no overlaps), for every scheme, by the scheme or by IMGT. With IMGT the CDR3 is
/// the junction without its anchors (AIRR), also out of frame; with Kabat the heavy CDR3 is
/// two codons shorter.
#[test]
fn exported_regions_join_up() {
    use receptorview::export::export_regions;
    let heavy = rearrange("IGHV3-23*01", Some("IGHD3-10*01"), "IGHJ4*02");
    let kappa = rearrange("IGKV1-39*01", None, "IGKJ1*01");
    let mut out_of_frame = heavy.clone();
    let vc = refs().alleles.iter().find(|a| a.name == "IGHV3-23*01").unwrap().anchor.unwrap();
    out_of_frame.insert(vc + 10, b'A');
    let names = ["fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4"];
    for (what, s) in [("heavy", &heavy), ("kappa", &kappa), ("out of frame", &out_of_frame)] {
        for scheme in ["imgt", "kabat", "chothia", "martin", "aho"] {
            let a = annotate_record("x", std::str::from_utf8(s).unwrap(), scheme);
            assert_eq!(a.vj_in_frame, Some(what != "out of frame"), "{what}");
            for imgt in [false, true] {
                let g = export_regions(&a, imgt);
                let ctx = format!("{what}, {scheme}, imgt regions {imgt}: {g:?}");
                assert_eq!(g.iter().map(|x| x.0.as_str()).collect::<Vec<_>>(), names, "{ctx}");
                let nt: String = g.iter().map(|x| x.1.as_str()).collect();
                assert!(a.sequence.contains(&nt), "{ctx}");
                if what != "out of frame" {
                    let aa: String = g.iter().map(|x| x.2.as_str()).collect();
                    assert!(a.aa.contains(&aa), "{ctx}");
                }
                let cdr3 = &g[5];
                if imgt || scheme == "imgt" {
                    assert_eq!(Some(&cdr3.1), a.cdr3.as_ref(), "{ctx}");
                    assert_eq!(Some(&cdr3.2), a.cdr3_aa.as_ref(), "{ctx}");
                } else if what == "heavy" && scheme == "kabat" {
                    assert_eq!(cdr3.1.len() + 6, a.cdr3.as_ref().unwrap().len(), "{ctx}");
                }
            }
        }
    }
}
