//! Per-base quality (Phred scores) from FASTQ files and Sanger traces: reading and writing
//! them as text, and finding the read's good part (low-quality ends left out).

/// Bases below this are low quality (1 % error).
pub const LOW: u8 = 20;
/// Quality of a base fixed by hand: not a measured score, never low.
pub const FIXED: u8 = u8::MAX;

/// Phred+33 text (FASTQ) to scores.
pub fn from_phred33(text: &str) -> Result<Vec<u8>, String> {
    text.bytes()
        .map(|b| if (b'!'..=b'~').contains(&b) { Ok(b - 33) } else { Err(format!("“{}” is not a Phred+33 quality", b as char)) })
        .collect()
}

/// Scores to Phred+33 text (capped at Q93; a fixed base is written as Q93).
pub fn to_phred33(q: &[u8]) -> String {
    q.iter().map(|&x| (x.min(93) + 33) as char).collect()
}

/// The read's good part `start..end`: the stretch with the highest sum of `Q − 20` (Mott's
/// trimming at Q20, as BWA and Sanger tools trim), so low-quality ends fall outside it. Bases
/// fixed by hand count as good. An all-poor read gives an empty range at 0.
pub fn good_part(q: &[u8]) -> (usize, usize) {
    let (mut best, mut best_at) = (0i64, (0, 0));
    let (mut sum, mut from) = (0i64, 0);
    for (k, &x) in q.iter().enumerate() {
        let x = if x == FIXED { 40 } else { x.min(60) };
        if sum <= 0 {
            (sum, from) = (0, k);
        }
        sum += x as i64 - LOW as i64;
        if sum > best {
            (best, best_at) = (sum, (from, k + 1));
        }
    }
    best_at
}

/// The scores of a sequence after the fixes made to it (`(pos, removed, inserted)` in order):
/// replaced and inserted bases are `FIXED`.
pub fn after_fixes(q: &[u8], fixes: impl IntoIterator<Item = (usize, usize, usize)>) -> Option<Vec<u8>> {
    let mut q = q.to_vec();
    for (pos, from, to) in fixes {
        if pos + from > q.len() {
            return None;
        }
        q.splice(pos..pos + from, std::iter::repeat(FIXED).take(to));
    }
    Some(q)
}

/// A one-line summary: mean quality and the number of low-quality bases.
pub fn summary(q: &[u8]) -> String {
    let measured: Vec<u32> = q.iter().filter(|&&x| x != FIXED).map(|&x| x as u32).collect();
    if measured.is_empty() {
        return String::new();
    }
    let mean = measured.iter().sum::<u32>() as f64 / measured.len() as f64;
    let low = measured.iter().filter(|&&x| x < LOW as u32).count();
    format!("mean Q{mean:.0}, {low} of {} bases below Q{LOW}", measured.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phred33_round_trip() {
        let q = from_phred33("!+5?I").unwrap();
        assert_eq!(q, vec![0, 10, 20, 30, 40]);
        assert_eq!(to_phred33(&q), "!+5?I");
        assert!(from_phred33("II I").is_err());
    }

    #[test]
    fn trims_poor_ends() {
        let mut q = vec![5u8; 10];
        q.extend(vec![35; 50]);
        q.extend([5, 30, 5]); // one good base among poor ones doesn't hold the end
        q.extend(vec![3; 20]);
        assert_eq!(good_part(&q), (10, 60));
        assert_eq!(good_part(&[30; 8]), (0, 8));
        assert_eq!(good_part(&[2; 8]), (0, 0));
        // a short dip inside the read is kept
        let mut q = vec![35u8; 40];
        q[20] = 2;
        assert_eq!(good_part(&q), (0, 40));
    }

    #[test]
    fn fixes_follow_the_bases() {
        let q = vec![10, 20, 30, 40];
        // substitute base 1, insert two before base 3, delete the last
        let f = after_fixes(&q, [(1, 1, 1), (3, 0, 2), (5, 1, 0)]).unwrap();
        assert_eq!(f, vec![10, FIXED, 30, FIXED, FIXED]);
        assert!(after_fixes(&q, [(9, 1, 1)]).is_none());
    }
}
