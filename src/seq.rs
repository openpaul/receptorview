//! Basic nucleotide/protein helpers.

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'G' => b'C',
            b'C' => b'G',
            _ => b'N',
        })
        .collect()
}

pub fn codon_to_aa(c: &[u8]) -> u8 {
    const AA: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    let idx = |b: u8| match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' | b'U' => Some(3),
        _ => None,
    };
    match (idx(c[0]), idx(c[1]), idx(c[2])) {
        (Some(a), Some(b), Some(d)) => AA[a * 16 + b * 4 + d],
        _ => b'X',
    }
}

/// Translate from `frame`; the incomplete trailing codon is dropped.
pub fn translate(nt: &[u8], frame: usize) -> String {
    nt.get(frame.min(nt.len())..)
        .unwrap_or(&[])
        .chunks_exact(3)
        .map(|c| codon_to_aa(c) as char)
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Nucleotide,
    Protein,
}

/// Clean a raw sequence: uppercase letters only (keeps '*' for protein), U -> T for nucleotides.
pub fn clean(raw: &str) -> (Vec<u8>, Kind) {
    let letters: Vec<u8> = raw
        .bytes()
        .filter(|b| b.is_ascii_alphabetic() || *b == b'*')
        .map(|b| b.to_ascii_uppercase())
        .collect();
    let nt = letters
        .iter()
        .filter(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'U' | b'N'))
        .count();
    if !letters.is_empty() && nt as f64 >= 0.9 * letters.len() as f64 {
        let s = letters
            .into_iter()
            .map(|b| match b {
                b'U' => b'T',
                b'A' | b'C' | b'G' | b'T' => b,
                _ => b'N',
            })
            .collect();
        (s, Kind::Nucleotide)
    } else {
        (letters, Kind::Protein)
    }
}

/// Split FASTA (or a bare sequence) into (id, sequence) records.
pub fn parse_fasta(text: &str) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if let Some(h) = line.strip_prefix('>') {
            out.push((h.trim().to_string(), String::new()));
        } else if !line.is_empty() {
            if out.is_empty() {
                out.push(("query".to_string(), String::new()));
            }
            out.last_mut().unwrap().1.push_str(line);
        }
    }
    let n = out.len();
    for (i, (id, _)) in out.iter_mut().enumerate() {
        if id.is_empty() {
            *id = if n > 1 { format!("query_{}", i + 1) } else { "query".into() };
        }
    }
    out.retain(|(_, s)| !s.trim().is_empty());
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translates_frames() {
        assert_eq!(translate(b"ATGGCCTAA", 0), "MA*");
        assert_eq!(translate(b"CATGGCC", 1), "MA");
        assert_eq!(translate(b"ATGNNN", 0), "MX");
        assert_eq!(translate(b"AT", 0), "");
    }

    #[test]
    fn cleans_and_detects() {
        assert_eq!(clean("acgu ng\n12").0, b"ACGTNG".to_vec());
        assert_eq!(clean("EVQLVESGGG").1, Kind::Protein);
    }

    #[test]
    fn fasta() {
        let r = parse_fasta(">a desc\nACGT\nAC\n>b\nGG\n");
        assert_eq!(r, vec![("a desc".into(), "ACGTAC".into()), ("b".into(), "GG".into())]);
        assert_eq!(parse_fasta("ACGT")[0].0, "query");
    }
}
