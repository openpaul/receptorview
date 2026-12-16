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

thread_local! {
    /// The traceback table, kept between calls: a V alignment needs about 120 kB and runs 40
    /// times per sequence.
    static TB: std::cell::RefCell<Vec<u8>> = const { std::cell::RefCell::new(Vec::new()) };
}

pub fn local(q: &[u8], t: &[u8], s: &Scoring) -> Aln {
    TB.with_borrow_mut(|tb| local_with(q, t, s, tb))
}

fn local_with(q: &[u8], t: &[u8], s: &Scoring, tb: &mut Vec<u8>) -> Aln {
    let (n, m) = (q.len(), t.len());
    let w = m + 1;
    let neg = i32::MIN / 4;
    // One H row, updated in place: before cell j is written it still holds the previous row's
    // value. F is carried per column across rows.
    let mut h_row = vec![0i32; w];
    let mut f_col = vec![neg; w];
    tb.clear();
    tb.resize((n + 1) * w, 0);
    let (mut best, mut bi, mut bj) = (0, 0, 0);
    let (go, ge, mat, mis) = (s.gap_open, s.gap_extend, s.matched, s.mismatch);

    for i in 1..=n {
        // N never matches: compare against a letter no germline holds
        let qi = match q[i - 1] {
            b'N' => 0,
            c => c,
        };
        let row = &mut tb[i * w + 1..(i + 1) * w];
        let mut e = neg;
        let mut h_left = 0; // H[i][j-1]
        let mut h_diag = 0; // H[i-1][j-1]
        let mut row_best = 0;
        let mut row_bj = 0;
        for (j, (((&tj, h), f), cell)) in t.iter().zip(&mut h_row[1..]).zip(&mut f_col[1..]).zip(row.iter_mut()).enumerate() {
            let h_up = *h; // H[i-1][j]
            let mut flags = 0u8;
            // E: gap in query (consume target)
            let e_open = h_left - go;
            let e_ext = e - ge;
            if e_open >= e_ext {
                flags |= E_OPEN;
                e = e_open;
            } else {
                e = e_ext;
            }
            // F: gap in target (consume query)
            let f_open = h_up - go;
            let f_ext = *f - ge;
            let fv = if f_open >= f_ext {
                flags |= F_OPEN;
                f_open
            } else {
                f_ext
            };
            *f = fv;
            let d = h_diag + if qi == tj { mat } else { mis };
            // ties prefer the diagonal, then E, then F (strict comparisons, in this order)
            let (mut hv, mut dir) = (0, STOP);
            if d > hv {
                hv = d;
                dir = DIAG;
            }
            if e > hv {
                hv = e;
                dir = FROM_E;
            }
            if fv > hv {
                hv = fv;
                dir = FROM_F;
            }
            *h = hv;
            *cell = dir | flags;
            if hv > row_best {
                row_best = hv;
                row_bj = j + 1;
            }
            h_diag = h_up;
            h_left = hv;
        }
        // the first cell of the earliest row wins ties, as a cell-by-cell scan would
        if row_best > best {
            best = row_best;
            bi = i;
            bj = row_bj;
        }
    }

    traceback(best, bi, bj, |i, j| tb[i * w + j])
}

/// Follow the traceback flags back from the best cell (`bi`, `bj`).
fn traceback(best: i32, bi: usize, bj: usize, cell_at: impl Fn(usize, usize) -> u8) -> Aln {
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
        let cell = cell_at(i, j);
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

/// Lanes of [`local_many`]: one query against this many targets at once.
const LANES: usize = 8;
/// Padding after a shorter target: matches no query letter (and not the 0 that stands for N).
const PAD: u8 = 0xFF;

thread_local! {
    static TB_LANES: std::cell::RefCell<Vec<[u8; LANES]>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// [`local`] of `q` against each target, the same results in the same order. Runs
/// [`LANES`] targets side by side, which the compiler turns into SIMD (SSE2 natively,
/// simd128 in WASM). A shorter target is padded with letters that match nothing: padded
/// cells always score below an earlier real cell, so they never become the best cell and
/// never change a real one (cells depend only on cells above and to the left).
pub fn local_many(q: &[u8], ts: &[&[u8]], s: &Scoring) -> Vec<Aln> {
    let mut out = Vec::with_capacity(ts.len());
    for group in ts.chunks(LANES) {
        let longest = group.iter().map(|t| t.len()).max().unwrap_or(0);
        // i16 scores and column indices must not overflow
        let fits = (q.len().min(longest) as i64) * (s.matched.max(0) as i64) < 30_000
            && longest < 30_000
            && s.gap_open.max(s.gap_extend).max(-s.mismatch) < 2_000;
        if group.len() < 2 || !fits {
            out.extend(group.iter().map(|t| local(q, t, s)));
        } else {
            TB_LANES.with_borrow_mut(|tb| out.extend(local_lanes(q, group, s, tb)));
        }
    }
    out
}

fn local_lanes(q: &[u8], ts: &[&[u8]], s: &Scoring, tb: &mut Vec<[u8; LANES]>) -> Vec<Aln> {
    use crate::lanes::I16x8 as V;
    const NEG: i16 = -12_000;
    let n = q.len();
    let m = ts.iter().map(|t| t.len()).max().unwrap_or(0);
    let w = m + 1;
    // the targets column by column, one lane each
    let profile: Vec<V> = (0..m)
        .map(|j| V::from_bytes(std::array::from_fn(|l| ts.get(l).and_then(|t| t.get(j)).copied().unwrap_or(PAD))))
        .collect();
    let (go, ge) = (V::splat(s.gap_open as i16), V::splat(s.gap_extend as i16));
    let (mat, mis) = (V::splat(s.matched as i16), V::splat(s.mismatch as i16));
    let (zero, diag, from_e, from_f) = (V::splat(0), V::splat(DIAG as i16), V::splat(FROM_E as i16), V::splat(FROM_F as i16));
    let (e_flag, f_flag) = (V::splat(E_OPEN as i16), V::splat(F_OPEN as i16));
    let mut h_row = vec![zero; w];
    let mut f_col = vec![V::splat(NEG); w];
    tb.clear();
    tb.resize((n + 1) * w, [0; LANES]);
    let mut best = [0i16; LANES];
    let mut bi = [0usize; LANES];
    let mut bj = [0i16; LANES];

    for i in 1..=n {
        // N never matches (no germline letter is 0)
        let qi = V::splat(match q[i - 1] {
            b'N' => 0,
            c => c as i16,
        });
        let row = &mut tb[i * w + 1..(i + 1) * w];
        let mut e = V::splat(NEG);
        let mut h_left = zero;
        let mut h_diag = zero;
        let mut row_best = zero;
        let mut row_bj = zero;
        let mut col = zero;
        let one = V::splat(1);
        // same recurrences and tie-breaking as `local_with`, written with masks
        for (((&tj, h), f), cell) in profile.iter().zip(&mut h_row[1..]).zip(&mut f_col[1..]).zip(row.iter_mut()) {
            col = col.add(one);
            let h_up = *h;
            let e_open = h_left.sub(go);
            let e_ext = e.sub(ge);
            let e_opened = e_ext.gt(e_open).eq(zero); // e_open >= e_ext
            e = e_open.max(e_ext);
            let f_open = h_up.sub(go);
            let f_ext = f.sub(ge);
            let f_opened = f_ext.gt(f_open).eq(zero);
            let fv = f_open.max(f_ext);
            *f = fv;
            let d = h_diag.add(V::select(qi.eq(tj), mat, mis));
            let d_pos = d.gt(zero);
            let hd = d.max(zero);
            let e_wins = e.gt(hd);
            let he = e.max(hd);
            let f_wins = fv.gt(he);
            let hv = fv.max(he);
            let dir = V::select(f_wins, from_f, V::select(e_wins, from_e, d_pos.and(diag)));
            *cell = dir.or(e_opened.and(e_flag)).or(f_opened.and(f_flag)).to_bytes();
            *h = hv;
            let better = hv.gt(row_best);
            row_best = hv.max(row_best);
            row_bj = V::select(better, col, row_bj);
            h_diag = h_up;
            h_left = hv;
        }
        let (rb, rj) = (row_best.to_array(), row_bj.to_array());
        for l in 0..LANES {
            if rb[l] > best[l] {
                best[l] = rb[l];
                bi[l] = i;
                bj[l] = rj[l];
            }
        }
    }
    let tb = &*tb;
    (0..ts.len()).map(|l| traceback(best[l] as i32, bi[l], bj[l] as usize, |i, j| tb[i * w + j][l])).collect()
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

    /// The SIMD lanes must give exactly what `local` gives, target by target: scores,
    /// coordinates and every op (ties included), whatever the lengths.
    #[test]
    fn many_equals_local() {
        let mut x = 12345u64;
        let mut rnd = |k: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % k
        };
        for round in 0..40 {
            let base: Vec<u8> = (0..300).map(|_| b"ACGT"[rnd(4) as usize]).collect();
            // targets: mutated pieces of `base` of uneven lengths, with an indel now and then
            let ts: Vec<Vec<u8>> = (0..(3 + round % 11))
                .map(|_| {
                    let from = rnd(40) as usize;
                    let to = 150 + rnd(150) as usize;
                    let mut t: Vec<u8> = base[from..to.max(from + 1)].iter().map(|&c| if rnd(8) == 0 { b"ACGT"[rnd(4) as usize] } else { c }).collect();
                    if rnd(2) == 0 {
                        let at = rnd(t.len() as u64) as usize;
                        t.drain(at..(at + 1 + rnd(5) as usize).min(t.len()));
                    }
                    t
                })
                .collect();
            let mut q: Vec<u8> = base.iter().map(|&c| if rnd(10) == 0 { b"ACGTN"[rnd(5) as usize] } else { c }).collect();
            q.truncate(100 + rnd(200) as usize);
            let refs: Vec<&[u8]> = ts.iter().map(|t| t.as_slice()).collect();
            for s in [&NT, &AA, &NT_UNGAPPED] {
                let many = local_many(&q, &refs, s);
                for (t, m) in ts.iter().zip(&many) {
                    let one = local(&q, t, s);
                    assert_eq!((one.score, one.q_start, one.q_end, one.t_start, one.t_end), (m.score, m.q_start, m.q_end, m.t_start, m.t_end));
                    assert_eq!(one.ops, m.ops);
                }
            }
        }
    }

    #[test]
    fn insertion_in_query() {
        let t = b"ACGTACGTACGTAAAGGGTTTACGTACGTAC";
        let q = b"ACGTACGTACGTAAACCCGGGTTTACGTACGTAC";
        let a = local(q, t, &NT);
        assert_eq!(a.ops.iter().filter(|o| **o == Op::I).count(), 3);
    }
}
