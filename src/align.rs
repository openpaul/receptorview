//! Smith-Waterman local alignment with affine gaps (Gotoh) and traceback.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// Aligned pair (match or mismatch)
    M,
    /// Base present in the query only
    I,
    /// Base present in the target (germline) only
    D,
}

#[derive(Debug, Clone, Copy)]
pub struct Scoring {
    pub matched: i32,
    pub mismatch: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
}

pub const NT: Scoring = Scoring { matched: 5, mismatch: -4, gap_open: 25, gap_extend: 3 };
/// Protein against translated germline genes (identity scoring)
pub const AA: Scoring = Scoring { matched: 5, mismatch: -3, gap_open: 15, gap_extend: 2 };
/// Ungapped, for short D genes
pub const NT_UNGAPPED: Scoring = Scoring { matched: 5, mismatch: -4, gap_open: 1000, gap_extend: 1000 };

#[derive(Debug, Clone)]
pub struct Aln {
    pub score: i32,
    pub q_start: usize,
    pub q_end: usize,
    pub t_start: usize,
    pub t_end: usize,
    pub ops: Vec<Op>,
}

impl Aln {
    /// (query index, target index) for every op; None where the op skips that sequence.
    pub fn pairs(&self) -> Vec<(Option<usize>, Option<usize>)> {
        let (mut i, mut j) = (self.q_start, self.t_start);
        self.ops
            .iter()
            .map(|op| match op {
                Op::M => {
                    i += 1;
                    j += 1;
                    (Some(i - 1), Some(j - 1))
                }
                Op::I => {
                    i += 1;
                    (Some(i - 1), None)
                }
                Op::D => {
                    j += 1;
                    (None, Some(j - 1))
                }
            })
            .collect()
    }

    pub fn matches(&self, q: &[u8], t: &[u8]) -> (usize, usize) {
        let mut m = 0;
        let mut n = 0;
        for (a, b) in self.pairs() {
            if let (Some(a), Some(b)) = (a, b) {
                n += 1;
                if q[a] == t[b] {
                    m += 1;
                }
            }
        }
        (m, n)
    }
}

impl Aln {
    /// Drop a weak 3' tail: while the alignment ends with fewer than `min_run` matches after its last
    /// mismatch or gap, cut it there. Keeps V ends from running into N nucleotides.
    pub fn trim_end(&mut self, q: &[u8], t: &[u8], min_run: usize) {
        loop {
            let pairs = self.pairs();
            let Some(last_bad) = pairs.iter().rposition(|p| match p {
                (Some(a), Some(b)) => q[*a] != t[*b],
                _ => true,
            }) else { return };
            if pairs.len() - last_bad - 1 >= min_run {
                return;
            }
            for &(a, b) in &pairs[last_bad..] {
                if a.is_some() { self.q_end -= 1; }
                if b.is_some() { self.t_end -= 1; }
            }
            self.ops.truncate(last_bad);
            if self.ops.is_empty() { return; }
        }
    }

    /// Mirror of [`Aln::trim_end`] for the 5' start (used for J genes).
    pub fn trim_start(&mut self, q: &[u8], t: &[u8], min_run: usize) {
        loop {
            let pairs = self.pairs();
            let Some(first_bad) = pairs.iter().position(|p| match p {
                (Some(a), Some(b)) => q[*a] != t[*b],
                _ => true,
            }) else { return };
            if first_bad >= min_run {
                return;
            }
            for &(a, b) in &pairs[..=first_bad] {
                if a.is_some() { self.q_start += 1; }
                if b.is_some() { self.t_start += 1; }
            }
            self.ops.drain(..=first_bad);
            if self.ops.is_empty() { return; }
        }
    }
}

const STOP: u8 = 0;
const DIAG: u8 = 1;
const FROM_E: u8 = 2;
const FROM_F: u8 = 3;
const E_OPEN: u8 = 4;
const F_OPEN: u8 = 8;

pub fn local(q: &[u8], t: &[u8], s: &Scoring) -> Aln {
    let (n, m) = (q.len(), t.len());
    let w = m + 1;
    let neg = i32::MIN / 4;
    let mut h_prev = vec![0i32; w];
    let mut h_cur = vec![0i32; w];
    let mut f_col = vec![neg; w]; // F per column, carried across rows
    let mut tb = vec![0u8; (n + 1) * w];
    let (mut best, mut bi, mut bj) = (0, 0, 0);

    for i in 1..=n {
        let mut e = neg;
        h_cur[0] = 0;
        for j in 1..=m {
            let mut flags = 0u8;
            // E: gap in query (consume target)
            let e_open = h_cur[j - 1] - s.gap_open;
            let e_ext = e - s.gap_extend;
            e = if e_open >= e_ext {
                flags |= E_OPEN;
                e_open
            } else {
                e_ext
            };
            // F: gap in target (consume query)
            let f_open = h_prev[j] - s.gap_open;
            let f_ext = f_col[j] - s.gap_extend;
            f_col[j] = if f_open >= f_ext {
                flags |= F_OPEN;
                f_open
            } else {
                f_ext
            };
            let sub = if q[i - 1] == t[j - 1] && q[i - 1] != b'N' { s.matched } else { s.mismatch };
            let d = h_prev[j - 1] + sub;
            let (mut h, mut dir) = (0, STOP);
            if d > h {
                h = d;
                dir = DIAG;
            }
            if e > h {
                h = e;
                dir = FROM_E;
            }
            if f_col[j] > h {
                h = f_col[j];
                dir = FROM_F;
            }
            h_cur[j] = h;
            tb[i * w + j] = dir | flags;
            if h > best {
                best = h;
                bi = i;
                bj = j;
            }
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
    }

    let mut ops = Vec::new();
    let (mut i, mut j) = (bi, bj);
    #[derive(PartialEq)]
    enum St {
        H,
        E,
        F,
    }
    let mut st = St::H;
    while i > 0 || j > 0 {
        let cell = tb[i * w + j];
        match st {
            St::H => match cell & 3 {
                DIAG => {
                    ops.push(Op::M);
                    i -= 1;
                    j -= 1;
                }
                FROM_E => st = St::E,
                FROM_F => st = St::F,
                _ => break,
            },
            St::E => {
                ops.push(Op::D);
                j -= 1;
                if cell & E_OPEN != 0 {
                    st = St::H;
                }
            }
            St::F => {
                ops.push(Op::I);
                i -= 1;
                if cell & F_OPEN != 0 {
                    st = St::H;
                }
            }
        }
    }
    ops.reverse();
    Aln { score: best, q_start: i, q_end: bi, t_start: j, t_end: bj, ops }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_substring() {
        let a = local(b"TTTTACGTACGTGGG", b"ACGTACGT", &NT);
        assert_eq!((a.q_start, a.q_end, a.t_start, a.t_end), (4, 12, 0, 8));
        assert_eq!(a.score, 40);
        assert!(a.ops.iter().all(|o| *o == Op::M));
    }

    #[test]
    fn deletion_in_query() {
        let t = b"ACGTACGTACGTAAACCCGGGTTTACGTACGTAC";
        let q = b"ACGTACGTACGTAAAGGGTTTACGTACGTAC"; // CCC deleted
        let a = local(q, t, &NT);
        assert_eq!(a.ops.iter().filter(|o| **o == Op::D).count(), 3);
        assert_eq!((a.q_start, a.q_end, a.t_start, a.t_end), (0, q.len(), 0, t.len()));
    }

    #[test]
    fn trims_weak_ends() {
        let t = b"ACGTACGTACGTACGTAAAAAAAA";
        let q = b"ACGTACGTACGTACGTAAAAAAGA"; // mismatch then a single match at the 3' end
        let mut a = local(q, t, &NT);
        assert_eq!(a.q_end, 24);
        a.trim_end(q, t, 4);
        assert_eq!((a.q_end, a.t_end), (22, 22));
        let q2 = b"AGAAAAAACGTACGTACGTACGT";
        let t2 = b"AAAAAAAACGTACGTACGTACGT";
        let mut b = local(q2, t2, &NT);
        b.trim_start(q2, t2, 4);
        assert_eq!((b.q_start, b.t_start), (2, 2));
    }

    #[test]
    fn insertion_in_query() {
        let t = b"ACGTACGTACGTAAAGGGTTTACGTACGTAC";
        let q = b"ACGTACGTACGTAAACCCGGGTTTACGTACGTAC";
        let a = local(q, t, &NT);
        assert_eq!(a.ops.iter().filter(|o| **o == Op::I).count(), 3);
    }
}
