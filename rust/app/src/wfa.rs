//! Wavefront Alignment (WFA, Marco-Sola et al. 2021) gap-affine kernel:
//! computes furthest-reaching points per (penalty, diagonal) wavefront
//! instead of filling a DP matrix. Penalty formulation:
//!   mismatch (non-N) = match_+mis, N-involved diag = match_+ambi,
//!   gap run of length L = q + L*(e + match_/2)   (match_ must be even)
//! which maximizes exactly the classic score
//!   match_*(#matches) - mis*(#mismatches) - ambi*(#N-diag) - Σ(q + L*e)
//! (score = match_*(m+n)/2 - penalty). Single-piece affine gaps here
//! (the KSW2 path in `ksw2` uses the 2-piece extension).
//! Extension (LCP) steps are AVX2-vectorized where available; the
//! wavefront scheduling itself is scalar (cf. WFA2-lib's full
//! diagonal-vectorized kernel). Ops use the legacy encoding:
//! 7=match, 8=mismatch, 1=gap in ref (query-consuming), 2=gap in query.

pub const NEG: i32 = -1_000_000_000;

pub struct WfaParams {
    pub match_: i32,
    pub mis: i32,
    pub ambi: i32,
    pub q: i32,
    pub e: i32,
}

#[derive(Clone, Copy)]
struct Cell {
    i: i32,      // furthest ref coordinate (-1 = unreachable)
    base_i: i32, // ref coordinate after the costing step, before extension (M only)
    src: u8,     // predecessor state/kind (meaning depends on owning state array)
    prev_p: i32,
}

impl Cell {
    const UNREACH: Cell = Cell {
        i: -1,
        base_i: -1,
        src: 0,
        prev_p: -1,
    };
}

struct Wave {
    min_k: i32,
    m: Vec<Cell>,
    i: Vec<Cell>,
    d: Vec<Cell>,
    // Furthest-i arrays (padded with one sentinel at each end) for
    // vectorized loads in the AVX2 diagonal-vectorized kernel.
    fm: Vec<i32>,
    fi: Vec<i32>,
    fd: Vec<i32>,
}

#[derive(Default)]
struct WfaScratch {
    waves: Vec<Wave>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<WfaScratch> = const { std::cell::RefCell::new(WfaScratch { waves: Vec::new() }) };
}

/// Extend (i,j) along exact matches (codes equal and != 5).
fn extend_matches(r: &[u8], q: &[u8], mut i: usize, mut j: usize) -> (usize, usize) {
    // Fast path: most wavefront base points sit on a mismatch.
    if i >= r.len() || j >= q.len() || r[i] != q[j] || r[i] == 5 {
        return (i, j);
    }
    #[cfg(target_arch = "x86_64")]
    {
        static AVX2: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        if *AVX2.get_or_init(|| std::is_x86_feature_detected!("avx2")) {
            return unsafe { extend_matches_avx2(r, q, i, j) };
        }
    }
    while i < r.len() && j < q.len() && r[i] == q[j] && r[i] != 5 {
        i += 1;
        j += 1;
    }
    (i, j)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,sse2")]
unsafe fn extend_matches_avx2(r: &[u8], q: &[u8], mut i: usize, mut j: usize) -> (usize, usize) {
    use std::arch::x86_64::*;
    let five = _mm256_set1_epi8(5);
    while i + 32 <= r.len() && j + 32 <= q.len() {
        let rv = _mm256_loadu_si256(r.as_ptr().add(i) as *const __m256i);
        let qv = _mm256_loadu_si256(q.as_ptr().add(j) as *const __m256i);
        let eq = _mm256_cmpeq_epi8(rv, qv);
        let valid = _mm256_cmpgt_epi8(five, rv); // rv < 5 (codes 1..4)
        let m = _mm256_movemask_epi8(_mm256_and_si256(eq, valid)) as u32;
        let inv = !m;
        if inv == 0 {
            i += 32;
            j += 32;
            continue;
        }
        let tz = inv.trailing_zeros() as usize;
        i += tz;
        j += tz;
        break;
    }
    while i < r.len() && j < q.len() && r[i] == q[j] && r[i] != 5 {
        i += 1;
        j += 1;
    }
    (i, j)
}

fn wave_get(waves: &[Wave], p: i32, k: i32, arr: u8) -> Option<&Cell> {
    if p < 0 {
        return None;
    }
    let w = waves.get(p as usize)?;
    let idx = (k - w.min_k) as usize;
    let cells = match arr {
        0 => &w.m,
        1 => &w.i,
        _ => &w.d,
    };
    let c = cells.get(idx)?;
    if c.i < 0 {
        None
    } else {
        Some(c)
    }
}

/// Global WFA alignment of query `q` against reference `r`.
/// Returns (score, ops) in the classic scoring of `params`, or
/// (NEG, []) if the penalty cap is exceeded (caller may fall back).
/// Wavefronts are kept per penalty level with explicit M/I/D states:
/// M = last step diagonal, I = last step query-gap, D = last step
/// ref-gap. I/D transitions: extension within the same gap state costs
/// `ext`, opening from M or the opposite gap state costs `open`.
pub fn align_global_wfa(q: &[u8], r: &[u8], p: &WfaParams) -> (i32, Vec<(u8, u32)>) {
    let (m, n) = (r.len() as i32, q.len() as i32);
    if m == 0 || n == 0 {
        // Degenerate: single gap run.
        let l = m + n;
        if l == 0 {
            return (0, Vec::new());
        }
        let score = -(p.q + l * p.e);
        let op = if n > 0 && m == 0 { 1 } else { 2 };
        return (score, vec![(op, l as u32)]);
    }
    // Penalty units: unscaled when match is even; doubled (scaled)
    // otherwise so gap/mismatch penalties stay integral for odd match.
    let scaled = p.match_ % 2 != 0;
    let (mis_pen, ambi_pen, ext, open) = if scaled {
        (
            2 * (p.match_ + p.mis),
            2 * (p.match_ + p.ambi),
            2 * p.e + p.match_,
            2 * p.q + 2 * p.e + p.match_,
        )
    } else {
        (
            p.match_ + p.mis,
            p.match_ + p.ambi,
            p.e + p.match_ / 2,
            p.q + p.e + p.match_ / 2,
        )
    };
    let cap = (m + n) * (open + mis_pen) + mis_pen * m.min(n) + 64;
    // state ids: 0=M, 1=I (query-gap), 2=D (ref-gap)
    let mut scr = SCRATCH.with(|c| std::mem::take(&mut *c.borrow_mut()));
    // waves retained for reuse across calls (entries recomputed per pen)
    let mut answer: Option<(i32, i32, u8)> = None; // (penalty, k, state)
    'outer: for pen in 0..=cap {
        let dmax = pen / ext.max(1) + 2;
        let klo = (-n).max(-dmax);
        let khi = m.min(dmax);
        let width = (khi - klo + 1).max(0) as usize;
        if scr.waves.len() <= pen as usize {
            scr.waves.push(Wave {
                min_k: klo,
                m: vec![Cell::UNREACH; width],
                i: vec![Cell::UNREACH; width],
                d: vec![Cell::UNREACH; width],
                fm: Vec::new(),
                fi: Vec::new(),
                fd: Vec::new(),
            });
        } else {
            let w = &mut scr.waves[pen as usize];
            w.min_k = klo;
            w.m.clear();
            w.m.resize(width, Cell::UNREACH);
            w.i.clear();
            w.i.resize(width, Cell::UNREACH);
            w.d.clear();
            w.d.resize(width, Cell::UNREACH);
        }
        for k in klo..=khi {
            let idx = (k - klo) as usize;
            // --- I state (query-gap): predecessor diagonal k+1, step (0,+1)
            {
                let mut best: Option<(i32, u8, i32)> = None; // (base_i, src, prev_p)
                let consider =
                    |bi: i32, src: u8, prev_p: i32, best: &mut Option<(i32, u8, i32)>| {
                        if best.is_none_or(|(xi, _, _)| bi > xi) {
                            *best = Some((bi, src, prev_p));
                        }
                    };
                if let Some(c) = wave_get(&scr.waves, pen - ext, k + 1, 1).copied() {
                    consider(c.i, 0, pen - ext, &mut best); // src 0 = from I (extension)
                }
                if let Some(c) = wave_get(&scr.waves, pen - open, k + 1, 0).copied() {
                    consider(c.i, 1, pen - open, &mut best); // src 1 = from M (open)
                }
                if let Some(c) = wave_get(&scr.waves, pen - open, k + 1, 2).copied() {
                    consider(c.i, 2, pen - open, &mut best); // src 2 = from D (open)
                }
                if let Some((bi, src, prev_p)) = best {
                    let bj = bi - k;
                    if bj >= 0 && bj <= n {
                        scr.waves[pen as usize].i[idx] = Cell {
                            i: bi,
                            base_i: bi,
                            src,
                            prev_p,
                        };
                        if bi == m && bj == n {
                            answer = Some((pen, k, 1));
                            break 'outer;
                        }
                    }
                }
            }
            // --- D state (ref-gap): predecessor diagonal k-1, step (+1,0)
            {
                let mut best: Option<(i32, u8, i32)> = None;
                let consider =
                    |bi: i32, src: u8, prev_p: i32, best: &mut Option<(i32, u8, i32)>| {
                        if best.is_none_or(|(xi, _, _)| bi > xi) {
                            *best = Some((bi, src, prev_p));
                        }
                    };
                if let Some(c) = wave_get(&scr.waves, pen - ext, k - 1, 2).copied() {
                    consider(c.i + 1, 0, pen - ext, &mut best); // src 0 = from D (extension)
                }
                if let Some(c) = wave_get(&scr.waves, pen - open, k - 1, 0).copied() {
                    consider(c.i + 1, 1, pen - open, &mut best); // src 1 = from M (open)
                }
                if let Some(c) = wave_get(&scr.waves, pen - open, k - 1, 1).copied() {
                    consider(c.i + 1, 2, pen - open, &mut best); // src 2 = from I (open)
                }
                if let Some((bi, src, prev_p)) = best {
                    let bj = bi - k;
                    if bj >= 0 && bj <= n {
                        scr.waves[pen as usize].d[idx] = Cell {
                            i: bi,
                            base_i: bi,
                            src,
                            prev_p,
                        };
                        if bi == m && bj == n {
                            answer = Some((pen, k, 2));
                            break 'outer;
                        }
                    }
                }
            }
            // --- M state: diag mismatch from any state at pen-dep, or
            // extension from I/D points at same pen, then extend matches.
            {
                let mut best: Option<(i32, i32, u8, i32)> = None; // (base_i, base_j, src, prev_p)
                let consider =
                    |bi: i32,
                     bj: i32,
                     src: u8,
                     prev_p: i32,
                     best: &mut Option<(i32, i32, u8, i32)>| {
                        if bi < 0 || bj < 0 || bi > m || bj > n {
                            return;
                        }
                        if best.is_none_or(|(xi, _, _, _)| bi > xi) {
                            *best = Some((bi, bj, src, prev_p));
                        }
                    };
                if pen == 0 && k == 0 {
                    best = Some((0, 0, 5, -1));
                } else {
                    for dep in [ambi_pen, mis_pen] {
                        for st in 0..3u8 {
                            if let Some(c) = wave_get(&scr.waves, pen - dep, k, st).copied() {
                                let (pi, pj) = (c.i, c.i - k);
                                if pi >= m || pj < 0 || pj >= n {
                                    continue;
                                }
                                let (rb, qb) = (r[pi as usize], q[pj as usize]);
                                let is_match = rb == qb && rb != 5;
                                let is_n = rb == 5 || qb == 5;
                                let ok = if dep == ambi_pen {
                                    is_n && !is_match
                                } else {
                                    !is_match && !is_n
                                };
                                if ok {
                                    // src: 0=from M, 1=from I, 2=from D (diag mismatch)
                                    consider(pi + 1, pj + 1, st, pen - dep, &mut best);
                                }
                            }
                        }
                    }
                    // extension from I/D points at this penalty (diag matches are free)
                    if let Some(c) = wave_get(&scr.waves, pen, k, 1).copied() {
                        consider(c.i, c.i - k, 3, pen, &mut best); // src 3 = extend from I
                    }
                    if let Some(c) = wave_get(&scr.waves, pen, k, 2).copied() {
                        consider(c.i, c.i - k, 4, pen, &mut best); // src 4 = extend from D
                    }
                }
                if let Some((bi, bj, src, prev_p)) = best {
                    let (ei, ej) = extend_matches(r, q, bi as usize, bj as usize);
                    scr.waves[pen as usize].m[idx] = Cell {
                        i: ei as i32,
                        base_i: bi,
                        src,
                        prev_p,
                    };
                    if ei as i32 == m && ej as i32 == n {
                        answer = Some((pen, k, 0));
                        break 'outer;
                    }
                }
            }
        }
    }
    let Some((final_pen, mut k, mut state)) = answer else {
        SCRATCH.with(|c| *c.borrow_mut() = scr);
        return (NEG, Vec::new());
    };
    // Traceback.
    let mut rev: Vec<u8> = Vec::new();
    let (mut pen, mut i) = (final_pen, m);
    loop {
        let w = &scr.waves[pen as usize];
        let idx = (k - w.min_k) as usize;
        let cell = match state {
            0 => w.m[idx],
            1 => w.i[idx],
            _ => w.d[idx],
        };
        match state {
            0 => {
                // M: extension matches from base point to (i,j), then one costing step
                let ext_len = (i - cell.base_i).max(0);
                rev.resize(rev.len() + ext_len as usize, 7);
                match cell.src {
                    5 => break,
                    3 => {
                        // came from I point at same pen/k (no costing step)
                        state = 1;
                        i = cell.base_i;
                    }
                    4 => {
                        state = 2;
                        i = cell.base_i;
                    }
                    src => {
                        // diag mismatch step from state `src` at prev_p
                        rev.push(8);
                        pen = cell.prev_p;
                        state = src;
                        i = cell.base_i - 1;
                    }
                }
            }
            1 => {
                // I: one query-gap step into (i,j) from predecessor point
                rev.push(1);
                pen = cell.prev_p;
                state = match cell.src {
                    0 => 1,
                    1 => 0,
                    _ => 2,
                };
                k += 1;
                i = cell.base_i;
            }
            _ => {
                // D: one ref-gap step into (i,j)
                rev.push(2);
                pen = cell.prev_p;
                state = match cell.src {
                    0 => 2,
                    1 => 0,
                    _ => 1,
                };
                k -= 1;
                i = cell.base_i - 1;
            }
        }
        if pen < 0 {
            break;
        }
    }
    SCRATCH.with(|c| *c.borrow_mut() = scr);
    rev.reverse();
    let mut ops: Vec<(u8, u32)> = Vec::new();
    for op in rev {
        if let Some(last) = ops.last_mut() {
            if last.0 == op {
                last.1 += 1;
                continue;
            }
        }
        ops.push((op, 1));
    }
    let score = if scaled {
        (p.match_ * (m + n) - final_pen) / 2
    } else {
        p.match_ * (m + n) / 2 - final_pen
    };
    (score, ops)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn subst(q: u8, r: u8, p: &WfaParams) -> i32 {
        if q == r && q != 5 {
            p.match_
        } else if q == 5 || r == 5 {
            -p.ambi
        } else {
            -p.mis
        }
    }

    fn brute(q: &[u8], r: &[u8], p: &WfaParams) -> i32 {
        let m = r.len() as i32;
        let n = q.len() as i32;
        let w = (n + 1) as usize;
        let rows = (m + 1) as usize;
        let mut h = vec![NEG; rows * w];
        let mut e = vec![NEG; rows * w];
        let mut f = vec![NEG; rows * w];
        let at = |i: i32, j: i32| (i as usize) * w + j as usize;
        for i in 0..=m {
            for j in 0..=n {
                let id = at(i, j);
                if j > 0 && h[at(i, j - 1)] > NEG / 2 {
                    let hl = h[at(i, j - 1)];
                    e[id] = (hl - p.q).max(e[at(i, j - 1)]) - p.e;
                }
                if i > 0 && h[at(i - 1, j)] > NEG / 2 {
                    let ht = h[at(i - 1, j)];
                    f[id] = (ht - p.q).max(f[at(i - 1, j)]) - p.e;
                }
                if i == 0 && j == 0 {
                    h[id] = 0;
                    continue;
                }
                let mut best = NEG;
                if i > 0 && j > 0 && h[at(i - 1, j - 1)] > NEG / 2 {
                    best = h[at(i - 1, j - 1)] + subst(q[(j - 1) as usize], r[(i - 1) as usize], p);
                }
                best = best.max(e[id]).max(f[id]);
                h[id] = best;
            }
        }
        h[at(m, n)]
    }

    fn score_ops(q: &[u8], r: &[u8], ops: &[(u8, u32)], p: &WfaParams) -> i32 {
        let (mut i, mut j, mut sc) = (0usize, 0usize, 0i32);
        for &(op, len) in ops {
            let len = len as usize;
            match op {
                7 | 8 => {
                    for _ in 0..len {
                        sc += subst(q[j], r[i], p);
                        i += 1;
                        j += 1;
                    }
                }
                1 => {
                    sc -= p.q + (len as i32) * p.e;
                    j += len;
                }
                2 => {
                    sc -= p.q + (len as i32) * p.e;
                    i += len;
                }
                _ => panic!("bad op {op}"),
            }
        }
        assert_eq!((i, j), (r.len(), q.len()));
        sc
    }

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
    }

    #[test]
    fn wfa_matches_bruteforce() {
        let param_sets = [
            WfaParams {
                match_: 2,
                mis: 4,
                ambi: 1,
                q: 4,
                e: 2,
            },
            WfaParams {
                match_: 2,
                mis: 3,
                ambi: 1,
                q: 5,
                e: 2,
            },
            WfaParams {
                match_: 4,
                mis: 2,
                ambi: 1,
                q: 3,
                e: 1,
            },
            WfaParams {
                match_: 2,
                mis: 4,
                ambi: 2,
                q: 6,
                e: 3,
            },
        ];
        let mut rng = Lcg(0x5eed);
        for case in 0..400 {
            let m = (rng.next() % 25) as usize;
            let n = (rng.next() % 25) as usize;
            let r: Vec<u8> = (0..m).map(|_| 1 + (rng.next() % 5) as u8).collect();
            let mut q: Vec<u8> = Vec::new();
            if case % 2 == 0 {
                for &b in &r {
                    if rng.next() % 10 == 0 {
                        continue;
                    }
                    q.push(if rng.next() % 8 == 0 {
                        1 + (rng.next() % 5) as u8
                    } else {
                        b
                    });
                    if rng.next() % 12 == 0 {
                        q.push(1 + (rng.next() % 5) as u8);
                    }
                }
            } else {
                q = (0..n).map(|_| 1 + (rng.next() % 5) as u8).collect();
            }
            if q.is_empty() || r.is_empty() {
                continue;
            }
            for p in &param_sets {
                let (sc, ops) = align_global_wfa(&q, &r, p);
                assert_eq!(
                    sc,
                    brute(&q, &r, p),
                    "case {case} ops={ops:?} q={q:?} r={r:?}"
                );
                assert_eq!(score_ops(&q, &r, &ops, p), sc, "rescore case {case}");
            }
        }
    }

    #[test]
    fn wfa2_matches_bruteforce() {
        let param_sets = [
            WfaParams {
                match_: 2,
                mis: 4,
                ambi: 1,
                q: 4,
                e: 2,
            },
            WfaParams {
                match_: 2,
                mis: 3,
                ambi: 1,
                q: 5,
                e: 2,
            },
            WfaParams {
                match_: 4,
                mis: 2,
                ambi: 1,
                q: 3,
                e: 1,
            },
            WfaParams {
                match_: 2,
                mis: 4,
                ambi: 2,
                q: 6,
                e: 3,
            },
        ];
        let mut rng = Lcg(0xbeef);
        for case in 0..400 {
            let m = (rng.next() % 60) as usize;
            let n = (rng.next() % 60) as usize;
            let r: Vec<u8> = (0..m).map(|_| 1 + (rng.next() % 5) as u8).collect();
            let mut q: Vec<u8> = Vec::new();
            if case % 2 == 0 {
                for &b in &r {
                    if rng.next() % 10 == 0 {
                        continue;
                    }
                    q.push(if rng.next() % 8 == 0 {
                        1 + (rng.next() % 5) as u8
                    } else {
                        b
                    });
                    if rng.next() % 12 == 0 {
                        q.push(1 + (rng.next() % 5) as u8);
                    }
                }
            } else {
                q = (0..n).map(|_| 1 + (rng.next() % 5) as u8).collect();
            }
            if q.is_empty() || r.is_empty() {
                continue;
            }
            for p in &param_sets {
                let (sc, ops) = align_global_wfa2(&q, &r, p);
                assert_eq!(sc, brute(&q, &r, p), "wfa2 case {case}");
                assert_eq!(score_ops(&q, &r, &ops, p), sc, "wfa2 rescore case {case}");
            }
        }
    }

    #[test]
    fn minimize_debug() {
        let p = WfaParams {
            match_: 2,
            mis: 4,
            ambi: 1,
            q: 4,
            e: 2,
        };
        let mut rng = Lcg(0x5eed);
        for case in 0..4000 {
            let m = (rng.next() % 25) as usize;
            let n = (rng.next() % 25) as usize;
            let r: Vec<u8> = (0..m).map(|_| 1 + (rng.next() % 5) as u8).collect();
            let mut q: Vec<u8> = Vec::new();
            if case % 2 == 0 {
                for &b in &r {
                    if rng.next() % 10 == 0 {
                        continue;
                    }
                    q.push(if rng.next() % 8 == 0 {
                        1 + (rng.next() % 5) as u8
                    } else {
                        b
                    });
                    if rng.next() % 12 == 0 {
                        q.push(1 + (rng.next() % 5) as u8);
                    }
                }
            } else {
                q = (0..n).map(|_| 1 + (rng.next() % 5) as u8).collect();
            }
            if q.is_empty() || r.is_empty() {
                continue;
            }
            let (sc, ops) = align_global_wfa(&q, &r, &p);
            let bs = brute(&q, &r, &p);
            if sc != bs {
                panic!("mismatch case={case} wfa={sc} brute={bs} ops={ops:?} q={q:?} r={r:?}");
            }
            assert_eq!(score_ops(&q, &r, &ops, &p), sc, "rescore case {case}");
        }
    }
}

/// Diagonal-vectorized WFA2 kernel: wavefront transitions computed with
/// AVX2 over groups of 8 diagonals (epi32 lanes = diagonals, furthest-i
/// values), M/I/D states as in `align_global_wfa`; extension (LCP) per
/// lane via the AVX2 `extend_matches`. Falls back to the scalar kernel
/// when AVX2 is unavailable. Same scoring/ops contract.
pub fn align_global_wfa2(q: &[u8], r: &[u8], p: &WfaParams) -> (i32, Vec<(u8, u32)>) {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx2") {
            return unsafe { align_global_wfa2_avx2(q, r, p) };
        }
    }
    align_global_wfa(q, r, p)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,sse2")]
unsafe fn align_global_wfa2_avx2(q: &[u8], r: &[u8], p: &WfaParams) -> (i32, Vec<(u8, u32)>) {
    use std::arch::x86_64::*;
    static SENT: [i32; 32] = [-1; 32];
    #[inline(always)]
    unsafe fn load8(waves: &[Wave], pen: i32, arr: u8, diag0: i32) -> __m256i {
        if pen < 0 || pen as usize >= waves.len() {
            return _mm256_loadu_si256(SENT.as_ptr() as *const __m256i);
        }
        let w = &waves[pen as usize];
        let arrv: &[i32] = match arr {
            0 => &w.fm,
            1 => &w.fi,
            _ => &w.fd,
        };
        if arrv.is_empty() {
            return _mm256_loadu_si256(SENT.as_ptr() as *const __m256i);
        }
        let start = diag0 - w.min_k + 1;
        if start >= 0 && (start as usize) + 8 <= arrv.len() {
            _mm256_loadu_si256(arrv.as_ptr().add(start as usize) as *const __m256i)
        } else {
            let mut tmp = [-1i32; 8];
            for l in 0..8 {
                let idx = start + l as i32;
                if idx >= 0 && (idx as usize) < arrv.len() {
                    tmp[l] = arrv[idx as usize];
                }
            }
            _mm256_loadu_si256(tmp.as_ptr() as *const __m256i)
        }
    }
    #[inline(always)]
    unsafe fn blendv(mask: __m256i, if_true: __m256i, if_false: __m256i) -> __m256i {
        _mm256_blendv_epi8(if_false, if_true, mask)
    }
    let (m, n) = (r.len() as i32, q.len() as i32);
    if m == 0 || n == 0 {
        let l = m + n;
        if l == 0 {
            return (0, Vec::new());
        }
        let score = -(p.q + l * p.e);
        let op = if n > 0 && m == 0 { 1 } else { 2 };
        return (score, vec![(op, l as u32)]);
    }
    let scaled = p.match_ % 2 != 0;
    let (mis_pen, ambi_pen, ext, open) = if scaled {
        (
            2 * (p.match_ + p.mis),
            2 * (p.match_ + p.ambi),
            2 * p.e + p.match_,
            2 * p.q + 2 * p.e + p.match_,
        )
    } else {
        (
            p.match_ + p.mis,
            p.match_ + p.ambi,
            p.e + p.match_ / 2,
            p.q + p.e + p.match_ / 2,
        )
    };
    let cap = (m + n) * (open + mis_pen) + mis_pen * m.min(n) + 64;
    let mut scr = SCRATCH.with(|c| std::mem::take(&mut *c.borrow_mut()));
    // waves retained for reuse across calls (entries recomputed per pen)
    let neg1 = _mm256_set1_epi32(-1);
    let mut answer: Option<(i32, i32, u8)> = None;
    'outer: for pen in 0..=cap {
        let dmax = pen / ext.max(1) + 2;
        let klo = (-n).max(-dmax);
        let khi = m.min(dmax);
        let width = (khi - klo + 1).max(0) as usize;
        if scr.waves.len() <= pen as usize {
            scr.waves.push(Wave {
                min_k: klo,
                m: vec![Cell::UNREACH; width],
                i: vec![Cell::UNREACH; width],
                d: vec![Cell::UNREACH; width],
                fm: vec![-1; width + 2],
                fi: vec![-1; width + 2],
                fd: vec![-1; width + 2],
            });
        } else {
            let w = &mut scr.waves[pen as usize];
            w.min_k = klo;
            w.m.clear();
            w.m.resize(width, Cell::UNREACH);
            w.i.clear();
            w.i.resize(width, Cell::UNREACH);
            w.d.clear();
            w.d.resize(width, Cell::UNREACH);
            w.fm.clear();
            w.fm.resize(width + 2, -1);
            w.fi.clear();
            w.fi.resize(width + 2, -1);
            w.fd.clear();
            w.fd.resize(width + 2, -1);
        }
        let mut ks = klo;
        while ks <= khi {
            // ---- I state (query-gap): predecessors at diagonal k+1
            {
                let cand_ext = load8(&scr.waves, pen - ext, 1, ks + 1);
                let cand_om = load8(&scr.waves, pen - open, 0, ks + 1);
                let cand_od = load8(&scr.waves, pen - open, 2, ks + 1);
                let mut best = cand_ext;
                let mut srcv = _mm256_set1_epi32(0);
                let mask = _mm256_cmpgt_epi32(cand_om, best);
                best = blendv(mask, cand_om, best);
                srcv = blendv(mask, _mm256_set1_epi32(1), srcv);
                let mask = _mm256_cmpgt_epi32(cand_od, best);
                best = blendv(mask, cand_od, best);
                srcv = blendv(mask, _mm256_set1_epi32(2), srcv);
                let mut bt = [0i32; 8];
                let mut st = [0i32; 8];
                _mm256_storeu_si256(bt.as_mut_ptr() as *mut __m256i, best);
                _mm256_storeu_si256(st.as_mut_ptr() as *mut __m256i, srcv);
                for lane in 0..8 {
                    let k = ks + lane as i32;
                    if k > khi {
                        break;
                    }
                    let bi = bt[lane];
                    if bi < 0 {
                        continue;
                    }
                    let bj = bi - k;
                    if bj < 0 || bj > n {
                        continue;
                    }
                    let src = st[lane] as u8;
                    let prev_p = if src == 0 { pen - ext } else { pen - open };
                    let idx = (k - klo) as usize;
                    scr.waves[pen as usize].i[idx] = Cell {
                        i: bi,
                        base_i: bi,
                        src,
                        prev_p,
                    };
                    scr.waves[pen as usize].fi[idx + 1] = bi;
                    if bi == m && bj == n {
                        answer = Some((pen, k, 1));
                        break 'outer;
                    }
                }
            }
            // ---- D state (ref-gap): predecessors at diagonal k-1, step (+1,0)
            {
                let raw_ext = load8(&scr.waves, pen - ext, 2, ks - 1);
                let raw_om = load8(&scr.waves, pen - open, 0, ks - 1);
                let raw_oi = load8(&scr.waves, pen - open, 1, ks - 1);
                let fix = |raw: __m256i| {
                    let un = _mm256_cmpgt_epi32(_mm256_setzero_si256(), raw);
                    blendv(un, neg1, _mm256_add_epi32(raw, _mm256_set1_epi32(1)))
                };
                let cand_ext = fix(raw_ext);
                let cand_om = fix(raw_om);
                let cand_oi = fix(raw_oi);
                let mut best = cand_ext;
                let mut srcv = _mm256_set1_epi32(0);
                let mask = _mm256_cmpgt_epi32(cand_om, best);
                best = blendv(mask, cand_om, best);
                srcv = blendv(mask, _mm256_set1_epi32(1), srcv);
                let mask = _mm256_cmpgt_epi32(cand_oi, best);
                best = blendv(mask, cand_oi, best);
                srcv = blendv(mask, _mm256_set1_epi32(2), srcv);
                let mut bt = [0i32; 8];
                let mut st = [0i32; 8];
                _mm256_storeu_si256(bt.as_mut_ptr() as *mut __m256i, best);
                _mm256_storeu_si256(st.as_mut_ptr() as *mut __m256i, srcv);
                for lane in 0..8 {
                    let k = ks + lane as i32;
                    if k > khi {
                        break;
                    }
                    let bi = bt[lane];
                    if bi < 0 {
                        continue;
                    }
                    let bj = bi - k;
                    if bj < 0 || bj > n {
                        continue;
                    }
                    let src = st[lane] as u8;
                    let prev_p = if src == 0 { pen - ext } else { pen - open };
                    let idx = (k - klo) as usize;
                    scr.waves[pen as usize].d[idx] = Cell {
                        i: bi,
                        base_i: bi,
                        src,
                        prev_p,
                    };
                    scr.waves[pen as usize].fd[idx + 1] = bi;
                    if bi == m && bj == n {
                        answer = Some((pen, k, 2));
                        break 'outer;
                    }
                }
            }
            // ---- M state
            {
                let kvec =
                    _mm256_setr_epi32(ks, ks + 1, ks + 2, ks + 3, ks + 4, ks + 5, ks + 6, ks + 7);
                let mut best = neg1;
                let mut srcv = _mm256_setzero_si256();
                let mut depv = _mm256_setzero_si256();
                let mut basejv = _mm256_setzero_si256();
                for dep in [ambi_pen, mis_pen] {
                    for st in 0..3u8 {
                        let v = load8(&scr.waves, pen - dep, st, ks);
                        let mut pitmp = [0i32; 8];
                        _mm256_storeu_si256(pitmp.as_mut_ptr() as *mut __m256i, v);
                        let mut cand = [-1i32; 8];
                        let mut dept = [0i32; 8];
                        let mut bjt = [0i32; 8];
                        for lane in 0..8 {
                            let pi = pitmp[lane];
                            if pi < 0 {
                                continue;
                            }
                            let pj = pi - (ks + lane as i32);
                            if pi >= m || pj < 0 || pj >= n {
                                continue;
                            }
                            let (rb, qb) = (r[pi as usize], q[pj as usize]);
                            let is_match = rb == qb && rb != 5;
                            let is_n = rb == 5 || qb == 5;
                            let ok = if dep == ambi_pen {
                                is_n && !is_match
                            } else {
                                !is_match && !is_n
                            };
                            if ok {
                                cand[lane] = pi + 1;
                                dept[lane] = dep;
                                bjt[lane] = pj + 1;
                            }
                        }
                        let candv = _mm256_loadu_si256(cand.as_ptr() as *const __m256i);
                        let mask = _mm256_cmpgt_epi32(candv, best);
                        best = blendv(mask, candv, best);
                        srcv = blendv(mask, _mm256_set1_epi32(st as i32), srcv);
                        depv = blendv(
                            mask,
                            _mm256_loadu_si256(dept.as_ptr() as *const __m256i),
                            depv,
                        );
                        basejv = blendv(
                            mask,
                            _mm256_loadu_si256(bjt.as_ptr() as *const __m256i),
                            basejv,
                        );
                    }
                }
                // extension bases from I/D points at this penalty
                for (arr, src_const) in [(1u8, 3i32), (2u8, 4i32)] {
                    let v = load8(&scr.waves, pen, arr, ks);
                    let mask = _mm256_cmpgt_epi32(v, best);
                    best = blendv(mask, v, best);
                    srcv = blendv(mask, _mm256_set1_epi32(src_const), srcv);
                    depv = blendv(mask, _mm256_setzero_si256(), depv);
                    basejv = blendv(mask, _mm256_sub_epi32(v, kvec), basejv);
                }
                let mut bt = [0i32; 8];
                let mut bjt = [0i32; 8];
                let mut stt = [0i32; 8];
                let mut det = [0i32; 8];
                _mm256_storeu_si256(bt.as_mut_ptr() as *mut __m256i, best);
                _mm256_storeu_si256(bjt.as_mut_ptr() as *mut __m256i, basejv);
                _mm256_storeu_si256(stt.as_mut_ptr() as *mut __m256i, srcv);
                _mm256_storeu_si256(det.as_mut_ptr() as *mut __m256i, depv);
                for lane in 0..8 {
                    let k = ks + lane as i32;
                    if k > khi {
                        break;
                    }
                    let (mut bi, mut bj, mut src) = (bt[lane], bjt[lane], stt[lane] as u8);
                    if pen == 0 && k == 0 {
                        bi = 0;
                        bj = 0;
                        src = 5;
                    }
                    if bi < 0 || bj < 0 || bi > m || bj > n {
                        continue;
                    }
                    let (ei, ej) = extend_matches(r, q, bi as usize, bj as usize);
                    let prev_p = if src == 5 {
                        -1
                    } else if src >= 3 {
                        pen
                    } else {
                        pen - det[lane]
                    };
                    let idx = (k - klo) as usize;
                    scr.waves[pen as usize].m[idx] = Cell {
                        i: ei as i32,
                        base_i: bi,
                        src,
                        prev_p,
                    };
                    scr.waves[pen as usize].fm[idx + 1] = ei as i32;
                    if ei as i32 == m && ej as i32 == n {
                        answer = Some((pen, k, 0));
                        break 'outer;
                    }
                }
            }
            ks += 8;
        }
    }
    let Some((final_pen, mut k, mut state)) = answer else {
        SCRATCH.with(|c| *c.borrow_mut() = scr);
        return (NEG, Vec::new());
    };
    let mut rev: Vec<u8> = Vec::new();
    let (mut pen, mut i) = (final_pen, m);
    loop {
        let w = &scr.waves[pen as usize];
        let idx = (k - w.min_k) as usize;
        let cell = match state {
            0 => w.m[idx],
            1 => w.i[idx],
            _ => w.d[idx],
        };
        let bj = cell.base_i - k;
        match state {
            0 => {
                let ext_len = (i - cell.base_i).max(0);
                rev.resize(rev.len() + ext_len as usize, 7);
                match cell.src {
                    5 => break,
                    3 => {
                        state = 1;
                        i = cell.base_i;
                    }
                    4 => {
                        state = 2;
                        i = cell.base_i;
                    }
                    src => {
                        rev.push(8);
                        pen = cell.prev_p;
                        state = src;
                        i = cell.base_i - 1;
                    }
                }
            }
            1 => {
                rev.push(1);
                pen = cell.prev_p;
                state = match cell.src {
                    0 => 1,
                    1 => 0,
                    _ => 2,
                };
                k += 1;
                i = cell.base_i;
            }
            _ => {
                rev.push(2);
                pen = cell.prev_p;
                state = match cell.src {
                    0 => 2,
                    1 => 0,
                    _ => 1,
                };
                k -= 1;
                i = cell.base_i - 1;
            }
        }
        let _ = bj;
        if pen < 0 {
            break;
        }
    }
    SCRATCH.with(|c| *c.borrow_mut() = scr);
    rev.reverse();
    let mut ops: Vec<(u8, u32)> = Vec::new();
    for op in rev {
        if let Some(last) = ops.last_mut() {
            if last.0 == op {
                last.1 += 1;
                continue;
            }
        }
        ops.push((op, 1));
    }
    let score = if scaled {
        (p.match_ * (m + n) - final_pen) / 2
    } else {
        p.match_ * (m + n) / 2 - final_pen
    };
    (score, ops)
}
