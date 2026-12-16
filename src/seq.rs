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

/// Translate one codon with the standard table. Lowercase and U are fine. IUPAC codes
/// (N, R, Y, …) give an amino acid when every base they stand for gives the same one, as
/// in Biopython (GCN → A, TAR → *); otherwise, and for anything else (gaps), X.
pub fn codon_to_aa(c: &[u8]) -> u8 {
    const AA: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    // the bases a letter can be: bit 0 A, 1 C, 2 G, 3 T
    let bases = |b: u8| -> u8 {
        match b.to_ascii_uppercase() {
            b'A' => 1,
            b'C' => 2,
            b'G' => 4,
            b'T' | b'U' => 8,
            b'R' => 1 | 4,
            b'Y' => 2 | 8,
            b'S' => 2 | 4,
            b'W' => 1 | 8,
            b'K' => 4 | 8,
            b'M' => 1 | 2,
            b'B' => 2 | 4 | 8,
            b'D' => 1 | 4 | 8,
            b'H' => 1 | 2 | 8,
            b'V' => 1 | 2 | 4,
            b'N' => 15,
            _ => 0,
        }
    };
    let (m0, m1, m2) = (bases(c[0]), bases(c[1]), bases(c[2]));
    // one base each (the usual case): look it up
    if m0.count_ones() == 1 && m1.count_ones() == 1 && m2.count_ones() == 1 {
        let i = |m: u8| m.trailing_zeros() as usize;
        return AA[i(m0) * 16 + i(m1) * 4 + i(m2)];
    }
    let mut aa = None;
    for x in (0..4).filter(|x| m0 >> x & 1 == 1) {
        for y in (0..4).filter(|y| m1 >> y & 1 == 1) {
            for z in (0..4).filter(|z| m2 >> z & 1 == 1) {
                let a = AA[x * 16 + y * 4 + z];
                if aa.is_some_and(|p| p != a) {
                    return b'X';
                }
                aa = Some(a);
            }
        }
    }
    aa.unwrap_or(b'X') // None: a letter that is no base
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
    out.retain(|(_, s)| !s.trim().is_empty());
    let n = out.len();
    for (i, (id, _)) in out.iter_mut().enumerate() {
        if id.is_empty() {
            *id = if n > 1 { format!("query_{}", i + 1) } else { "query".into() };
        }
    }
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

    /// The rules; tests/translate.rs checks all codons against Biopython.
    #[test]
    fn codons() {
        // every amino acid and stop codon of the standard table, in table order
        let all: String = ["A", "C", "G", "T"]
            .iter()
            .flat_map(|a| ["A", "C", "G", "T"].iter().flat_map(move |b| ["A", "C", "G", "T"].iter().map(move |c| format!("{a}{b}{c}"))))
            .map(|c| codon_to_aa(c.as_bytes()) as char)
            .collect();
        assert_eq!(all, "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF");
        // RNA and lowercase
        assert_eq!(codon_to_aa(b"AUG"), b'M');
        assert_eq!(codon_to_aa(b"UGA"), b'*');
        assert_eq!(codon_to_aa(b"atg"), b'M');
        assert_eq!(codon_to_aa(b"gcn"), b'A');
        // N or an IUPAC code: an amino acid when every reading agrees
        assert_eq!(codon_to_aa(b"GCN"), b'A'); // four-fold: Ala whatever the N
        assert_eq!(codon_to_aa(b"CTN"), b'L');
        assert_eq!(codon_to_aa(b"TTR"), b'L'); // TTA, TTG
        assert_eq!(codon_to_aa(b"YTR"), b'L'); // CTA CTG TTA TTG
        assert_eq!(codon_to_aa(b"MGR"), b'R'); // AGA AGG CGA CGG
        assert_eq!(codon_to_aa(b"TAR"), b'*'); // both stops
        assert_eq!(codon_to_aa(b"TRA"), b'*'); // TAA, TGA
        // ... and X when they don't
        assert_eq!(codon_to_aa(b"AAN"), b'X'); // K or N
        assert_eq!(codon_to_aa(b"TAN"), b'X'); // Y or stop
        assert_eq!(codon_to_aa(b"NGG"), b'X');
        assert_eq!(codon_to_aa(b"NNN"), b'X');
        // two-way amino acids: Biopython writes B / Z / J, we keep X
        assert_eq!(codon_to_aa(b"RAC"), b'X'); // D or N (B)
        assert_eq!(codon_to_aa(b"SAA"), b'X'); // E or Q (Z)
        assert_eq!(codon_to_aa(b"MTA"), b'X'); // I or L (J)
        // not a base at all
        assert_eq!(codon_to_aa(b"AT-"), b'X');
        assert_eq!(codon_to_aa(b"---"), b'X');
        assert_eq!(codon_to_aa(b"ATX"), b'X');
    }

    #[test]
    fn translates_ambiguous_and_partial() {
        assert_eq!(translate(b"ATGGCNTAR", 0), "MA*");
        assert_eq!(translate(b"atggcc", 0), "MA");
        // frame past the end, and the trailing partial codon dropped
        assert_eq!(translate(b"ATG", 3), "");
        assert_eq!(translate(b"ATG", 5), "");
        assert_eq!(translate(b"ATGGC", 0), "M");
        assert_eq!(translate(b"", 0), "");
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
