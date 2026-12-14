//! Recognise common library adapters, primers and poly-A/T tails in the parts of a read that
//! lie outside the V(D)J(C) alignment.

use crate::align::{local, Scoring};
use crate::seq::revcomp;
use serde::Serialize;

/// (name, sequence). Matched on either strand.
pub const ADAPTERS: &[(&str, &str)] = &[
    ("10x / SMART template-switch oligo (TSO)", "AAGCAGTGGTATCAACGCAGAGTACATGGG"),
    ("Illumina TruSeq read 1 / 10x read 1", "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"),
    ("Illumina TruSeq adapter (read 1 3′)", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
    ("Illumina TruSeq adapter (read 2 3′)", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"),
    ("Nextera / Tn5 mosaic end", "CTGTCTCTTATACACATCT"),
    ("Illumina P5", "AATGATACGGCGACCACCGAGATCTACAC"),
    ("Illumina P7", "CAAGCAGAAGACGGCATACGAGAT"),
];

const MIN_MATCHES: usize = 12;
const MIN_IDENTITY: f64 = 0.85;
const MIN_POLY: usize = 10;

const ADAPTER_SCORING: Scoring = Scoring { matched: 2, mismatch: -3, gap_open: 5, gap_extend: 2 };

#[derive(Debug, Clone, Serialize)]
pub struct AdapterHit {
    pub name: String,
    /// "5'" or "3'"
    pub side: String,
    /// query coordinates (oriented read), end-exclusive
    pub q_start: usize,
    pub q_end: usize,
    pub identity: f64,
    /// matched the reverse complement of the adapter
    pub reverse: bool,
}

/// Adapters and poly-A/T runs within `q[from..to]`, best (longest) first, non-overlapping.
pub fn find(q: &[u8], from: usize, to: usize, side: &str) -> Vec<AdapterHit> {
    let mut hits = Vec::new();
    if to <= from {
        return hits;
    }
    let sub = &q[from..to];
    for (name, ad) in ADAPTERS {
        for (reverse, target) in [(false, ad.as_bytes().to_vec()), (true, revcomp(ad.as_bytes()))] {
            let aln = local(sub, &target, &ADAPTER_SCORING);
            let (m, n) = aln.matches(sub, &target);
            if m >= MIN_MATCHES && n > 0 && m as f64 / n as f64 >= MIN_IDENTITY {
                hits.push(AdapterHit {
                    name: name.to_string(),
                    side: side.into(),
                    q_start: from + aln.q_start,
                    q_end: from + aln.q_end,
                    identity: m as f64 / n as f64,
                    reverse,
                });
            }
        }
    }
    // poly-A / poly-T runs (allowing nothing else)
    for (base, name) in [(b'A', "poly-A"), (b'T', "poly-T")] {
        let mut i = 0;
        while i < sub.len() {
            if sub[i] == base {
                let j = sub[i..].iter().position(|&b| b != base).map_or(sub.len(), |k| i + k);
                if j - i >= MIN_POLY {
                    hits.push(AdapterHit { name: name.into(), side: side.into(), q_start: from + i, q_end: from + j, identity: 1.0, reverse: false });
                }
                i = j;
            } else {
                i += 1;
            }
        }
    }
    hits.sort_by(|a, b| (b.q_end - b.q_start).cmp(&(a.q_end - a.q_start)).then(a.q_start.cmp(&b.q_start)));
    let mut kept: Vec<AdapterHit> = Vec::new();
    for h in hits {
        if kept.iter().all(|k| h.q_end <= k.q_start || h.q_start >= k.q_end) {
            kept.push(h);
        }
    }
    kept.sort_by_key(|h| h.q_start);
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_tso_and_polya_on_either_strand() {
        let mut s = b"GG".to_vec();
        s.extend_from_slice(b"AAGCAGTGGTATCAACGCAGAGTACATGGG");
        s.extend_from_slice(b"CTCAGCGTGAC");
        let h = find(&s, 0, s.len(), "5'");
        assert_eq!(h.len(), 1, "{h:?}");
        assert!(h[0].name.contains("TSO") && h[0].q_start == 2 && h[0].q_end == 32 && !h[0].reverse);
        let r = revcomp(&s);
        let h = find(&r, 0, r.len(), "3'");
        assert!(h[0].reverse, "{h:?}");
        let tail = b"ACGTAAAAAAAAAAAAAAAGC";
        let h = find(tail, 0, tail.len(), "3'");
        assert_eq!((h[0].name.as_str(), h[0].q_end - h[0].q_start), ("poly-A", 15));
        // nothing in random sequence
        assert!(find(b"ACGTTGCAGTCAGTCAGGCATTACG", 0, 25, "3'").is_empty());
    }
}
