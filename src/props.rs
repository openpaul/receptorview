//! Sequence-based physicochemical properties and liability motifs.

use serde::Serialize;

pub fn kyte_doolittle(a: u8) -> f64 {
    match a {
        b'I' => 4.5, b'V' => 4.2, b'L' => 3.8, b'F' => 2.8, b'C' => 2.5, b'M' => 1.9, b'A' => 1.8,
        b'G' => -0.4, b'T' => -0.7, b'S' => -0.8, b'W' => -0.9, b'Y' => -1.3, b'P' => -1.6,
        b'H' => -3.2, b'E' => -3.5, b'Q' => -3.5, b'D' => -3.5, b'N' => -3.5, b'K' => -3.9, b'R' => -4.5,
        _ => 0.0,
    }
}

fn residue_mass(a: u8) -> f64 {
    match a {
        b'A' => 71.0788, b'R' => 156.1875, b'N' => 114.1038, b'D' => 115.0886, b'C' => 103.1388,
        b'E' => 129.1155, b'Q' => 128.1307, b'G' => 57.0519, b'H' => 137.1411, b'I' => 113.1594,
        b'L' => 113.1594, b'K' => 128.1741, b'M' => 131.1926, b'F' => 147.1766, b'P' => 97.1167,
        b'S' => 87.0782, b'T' => 101.1051, b'W' => 186.2132, b'Y' => 163.1760, b'V' => 99.1326,
        _ => 110.0,
    }
}

/// Net charge at `ph` (EMBOSS pKa values).
pub fn charge(aa: &[u8], ph: f64) -> f64 {
    let pos = |pka: f64| 1.0 / (1.0 + 10f64.powf(ph - pka));
    let neg = |pka: f64| -1.0 / (1.0 + 10f64.powf(pka - ph));
    let mut z = pos(8.6) + neg(3.6);
    for &a in aa {
        z += match a {
            b'K' => pos(10.8),
            b'R' => pos(12.5),
            b'H' => pos(6.5),
            b'D' => neg(3.9),
            b'E' => neg(4.1),
            b'C' => neg(8.5),
            b'Y' => neg(10.1),
            _ => 0.0,
        };
    }
    z
}

pub fn isoelectric_point(aa: &[u8]) -> f64 {
    let (mut lo, mut hi) = (0.0, 14.0);
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if charge(aa, mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

#[derive(Debug, Clone, Serialize)]
pub struct Properties {
    pub length: usize,
    pub molecular_weight: f64,
    pub isoelectric_point: f64,
    pub charge_ph7_4: f64,
    pub gravy: f64,
    /// M^-1 cm^-1, assuming all cysteines form cystines
    pub extinction_280: f64,
    pub hydropathy: Vec<f64>,
}

pub fn properties(aa: &[u8]) -> Properties {
    let aa: Vec<u8> = aa.iter().copied().filter(|a| *a != b'*' && *a != b'X').collect();
    let n = aa.len().max(1) as f64;
    let count = |c: u8| aa.iter().filter(|&&a| a == c).count() as f64;
    Properties {
        length: aa.len(),
        molecular_weight: aa.iter().map(|&a| residue_mass(a)).sum::<f64>() + 18.015,
        isoelectric_point: isoelectric_point(&aa),
        charge_ph7_4: charge(&aa, 7.4),
        gravy: aa.iter().map(|&a| kyte_doolittle(a)).sum::<f64>() / n,
        extinction_280: count(b'W') * 5500.0 + count(b'Y') * 1490.0 + (count(b'C') / 2.0).floor() * 125.0,
        hydropathy: aa.iter().map(|&a| kyte_doolittle(a)).collect(),
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct Liability {
    pub kind: &'static str,
    pub motif: String,
    /// 0-based index into the translated query
    pub start: usize,
    pub end: usize,
    pub severity: &'static str,
    pub region: String,
    pub position: String,
}

/// Find sequence liabilities. `region_of(i)` gives the region name of residue i;
/// `conserved_cys(i)` says whether residue i is a canonical disulfide cysteine.
pub fn liabilities(
    aa: &[u8],
    range: std::ops::Range<usize>,
    region_of: &dyn Fn(usize) -> String,
    position_of: &dyn Fn(usize) -> String,
    conserved_cys: &dyn Fn(usize) -> bool,
) -> Vec<Liability> {
    let mut out = Vec::new();
    let mut push = |kind, start: usize, len: usize, severity| {
        out.push(Liability {
            kind,
            motif: String::from_utf8_lossy(&aa[start..start + len]).into_owned(),
            start,
            end: start + len,
            severity,
            region: region_of(start),
            position: position_of(start),
        })
    };
    for i in range.clone() {
        let a = aa[i];
        let next = if i + 1 < range.end { aa[i + 1] } else { 0 };
        let next2 = if i + 2 < range.end { aa[i + 2] } else { 0 };
        let in_cdr = region_of(i).starts_with("cdr");
        if a == b'N' && next != 0 && next != b'P' && matches!(next2, b'S' | b'T') {
            push("N-glycosylation", i, 3, "high");
        }
        match (a, next) {
            (b'N', b'G') => push("Deamidation", i, 2, "high"),
            (b'N', b'S' | b'T' | b'N') if in_cdr => push("Deamidation", i, 2, "medium"),
            (b'D', b'G') => push("Isomerization", i, 2, "high"),
            (b'D', b'S' | b'T' | b'D') if in_cdr => push("Isomerization", i, 2, "medium"),
            (b'D', b'P') => push("Fragmentation", i, 2, "medium"),
            _ => {}
        }
        if a == b'C' && !conserved_cys(i) {
            push("Unpaired cysteine", i, 1, "high");
        }
        if in_cdr && a == b'M' {
            push("Oxidation (Met)", i, 1, "medium");
        }
        if in_cdr && a == b'W' {
            push("Oxidation (Trp)", i, 1, "low");
        }
        if a == b'*' {
            push("Stop codon", i, 1, "high");
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pi_and_mass() {
        // Lysozyme-like sanity checks: basic peptide has high pI, acidic one low
        assert!(isoelectric_point(b"KKKKRRR") > 11.0);
        assert!(isoelectric_point(b"DDDEEE") < 4.0);
        let p = properties(b"GG");
        assert!((p.molecular_weight - 132.12).abs() < 0.1);
    }
}
