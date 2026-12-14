//! Minimap2-style seed-chain-align on the ropebwt3 FM-index ("sw2"):
//! SMEM anchors located via sampled-SA single-row walks -> colinear chaining DP over
//! anchors (Li 2018 Eq. 1, simplified) -> banded 2-piece-affine Gotoh DP
//! between anchors (see `ksw2`). This is an alternative to the legacy
//! BWA-SW DAWG DP (`bwa_sw_legacy`), kept alongside it; outputs differ
//! by design (multiple chained hits per query; right end clipped at the
//! last anchor/probe).

use crate::bwa_sw_legacy::{build_cs, SwHit, SwOpt, SwRst, SWF_KEEP_RS};
use crate::fm_index::{smem_tg, Fmi, Pos};
use crate::ksw2::{align_global, KswParams};
use crate::ssa;

pub static PROF_ON: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
pub static PROF_INIT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
pub static T_SMEN: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static T_CHAIN: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static T_EXTRACT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static T_KERNEL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static N_ANCHOR: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static N_SEED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static N_SEG: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static N_ABSTAIN: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

pub fn prof_on() -> bool {
    if !PROF_INIT.swap(true, std::sync::atomic::Ordering::Relaxed) {
        PROF_ON.store(
            std::env::var_os("SW2_PROFILE").is_some(),
            std::sync::atomic::Ordering::Relaxed,
        );
    }
    PROF_ON.load(std::sync::atomic::Ordering::Relaxed)
}
pub fn add_t(c: &std::sync::atomic::AtomicU64, t: std::time::Instant) {
    c.fetch_add(
        t.elapsed().as_nanos() as u64,
        std::sync::atomic::Ordering::Relaxed,
    );
}
pub fn print_profile() {
    use std::sync::atomic::Ordering::Relaxed;
    let f = |c: &std::sync::atomic::AtomicU64| c.load(Relaxed) as f64 / 1e9;
    eprintln!("[sw2-profile] seed+locate={:.3}s chain={:.3}s extract={:.3}s kernel={:.3}s anchors={} seeds={} segs={} abstain={}",
        f(&T_SMEN), f(&T_CHAIN), f(&T_EXTRACT), f(&T_KERNEL),
        N_ANCHOR.load(Relaxed), N_SEED.load(Relaxed), N_SEG.load(Relaxed), N_ABSTAIN.load(Relaxed));
}

#[derive(Clone)]
struct Anchor {
    sid: i64,  // encoded stored-seq id (seq*2 + strand), as in ssa::Pos
    spos: i64, // start on the stored sequence
    qstart: i32,
    qend: i32,
    lo: i64,
    hi: i64,
    row: i64, // SA row of this occurrence (for LF-walk extraction)
}

impl Anchor {
    fn len(&self) -> i32 {
        self.qend - self.qstart
    }
    fn diagonal(&self) -> i64 {
        self.spos - self.qstart as i64
    }
}

/// Stored-sequence substring [pos-len, pos) ending just before the
/// suffix at SA row `row`, by backward LF walks (like `retrieve`).
fn backward_extract(f: &Fmi, row: i64, len: i64) -> Vec<u8> {
    let mut out: Vec<u8> = Vec::with_capacity(len.max(0) as usize);
    let mut k = row;
    let mut ok = [0i64; 6];
    for _ in 0..len {
        let c = f.rank1a(k, &mut ok);
        if c <= 0 {
            break;
        }
        out.push(c as u8);
        k = f.acc[c as usize] + ok[c as usize];
    }
    out.reverse();
    out
}

/// Shared cache for backward-extracted reference segments within one
/// align() call (ADR-062): the _h prescore and build_hit extract the
/// same (row, len) gaps repeatedly, and several candidate chains on
/// one sid share gaps. Keyed by (row, len); total cached bytes are
/// capped so a huge query cannot grow it without bound. Extraction
/// itself happens outside the lock (duplicate concurrent extracts of
/// the same key are harmless and simply race to insert).
pub(crate) struct ExtractCache {
    state: std::sync::Mutex<(std::collections::HashMap<(i64, i64), std::sync::Arc<Vec<u8>>>, usize)>,
}

impl ExtractCache {
    fn new() -> Self {
        ExtractCache {
            state: std::sync::Mutex::new((std::collections::HashMap::new(), 0)),
        }
    }

    fn get(&self, f: &Fmi, row: i64, len: i64) -> std::sync::Arc<Vec<u8>> {
        const CAP_BYTES: usize = 64 << 20;
        if len <= 0 {
            return std::sync::Arc::new(Vec::new());
        }
        let key = (row, len);
        if let Some(v) = self.state.lock().unwrap().0.get(&key) {
            return v.clone();
        }
        let v = std::sync::Arc::new(backward_extract(f, row, len));
        let mut st = self.state.lock().unwrap();
        // Charge payload + per-entry overhead (ADR-063).
        if st.1 + v.len() + 64 <= CAP_BYTES {
            st.1 += v.len() + 64;
            st.0.entry(key).or_insert_with(|| v.clone());
        }
        v
    }
}

/// Row of the suffix starting one base later (inverse LF step via select
/// on BWT occurrence counts).
fn lf_forward(f: &Fmi, k: i64) -> i64 {
    let mut c: usize = 0;
    for cc in 1..=5usize {
        if k >= f.acc[cc] {
            c = cc;
        }
    }
    let t = k - f.acc[c];
    let (mut lo, mut hi) = (0i64, f.acc[6] - 1);
    let mut ok = [0i64; 6];
    while lo < hi {
        let mid = (lo + hi) / 2;
        f.rank1a(mid + 1, &mut ok);
        if ok[c] > t {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

/// Stored-sequence substring starting `skip` bases after the suffix at
/// SA row, of length up to `take` (stops at stored-seq end).
fn forward_extract(f: &Fmi, mut row: i64, skip: usize, take: usize) -> Vec<u8> {
    for _ in 0..skip {
        row = lf_forward(f, row);
    }
    let mut out = Vec::with_capacity(take);
    for _ in 0..take {
        let mut c: usize = 0;
        for cc in 1..=5usize {
            if row >= f.acc[cc] {
                c = cc;
            }
        }
        if c == 0 {
            break;
        }
        out.push(c as u8);
        row = lf_forward(f, row);
    }
    out
}

fn seg_bw(qlen: usize, rlen: usize) -> i32 {
    // Band must cover the end diagonal plus expected indel drift over the
    // segment; wider bands only waste cells on short segments.
    let base = (qlen as i32 - rlen as i32).abs();
    let drift = 64 + (qlen.min(rlen) as i32) / 16;
    let mut bw = (base + drift).clamp(50, 500);
    // Bound the band matrix for very long segments.
    let cells = (rlen as i64 + 1) * (2 * bw as i64 + 1);
    let lo = (base as i64).max(50);
    if cells > 8_000_000 && lo <= bw as i64 {
        bw = (8_000_000 / (2 * (rlen as i64 + 1)) - 1).clamp(lo, bw as i64) as i32;
    }
    bw
}

fn ops_consume(ops: &[(u8, u32)]) -> (i64, i64) {
    let (mut qc, mut rc) = (0i64, 0i64);
    for &(op, l) in ops {
        match op {
            7 | 8 => {
                qc += l as i64;
                rc += l as i64;
            }
            1 => qc += l as i64,
            2 => rc += l as i64,
            _ => {}
        }
    }
    (qc, rc)
}

fn push_op(ops: &mut Vec<(u8, u32)>, op: u8, len: u32) {
    if len == 0 {
        return;
    }
    if let Some(last) = ops.last_mut() {
        if last.0 == op {
            last.1 += len;
            return;
        }
    }
    ops.push((op, len));
}

pub const SEED_K: usize = 15;
pub const SEED_W: usize = 10;

fn hash64(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51afd7ed558ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ceb9fe1a85ec53);
    x ^= x >> 33;
    x
}

/// Minimizer (pos, key) pairs in nt6 seq: canonical k-mer keys, window of
/// w consecutive k-mers; invalid k-mers (codes outside 1..=4) reset.
fn minimizer_positions(seq: &[u8], k: usize, w: usize) -> Vec<(usize, u64)> {
    use std::collections::VecDeque;
    let mut out = Vec::new();
    let n = seq.len();
    if n < k {
        return out;
    }
    // ADR-067: k>31 cannot use the packed 2-bit encoding below;
    // use the rolling-hash sketch (heuristic sampling only -- the
    // FM backward search still verifies the exact k-mer).
    if k > 31 {
        return minimizer_positions_large(seq, k, w);
    }
    // Rolling 2-bit encodings + invalid-base count per k-mer window.
    let mask2: u64 = if k >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let enc = |c: u8| -> u64 {
        if (1..=4).contains(&c) {
            (c - 1) as u64
        } else {
            0
        }
    };
    let bad = |c: u8| -> i32 {
        if (1..=4).contains(&c) {
            0
        } else {
            1
        }
    };
    let (mut fwd, mut rc, mut nbad): (u64, u64, i32) = (0, 0, 0);
    for t in 0..k {
        let c = seq[t];
        nbad += bad(c);
        fwd = ((fwd << 2) | enc(c)) & mask2;
        rc |= (3 - enc(c)) << (2 * t);
    }
    let mut dq: VecDeque<(u64, usize)> = VecDeque::new();
    let mut streak = 0usize;
    let mut last: Option<usize> = None;
    for p in 0..=(n - k) {
        if nbad == 0 {
            streak += 1;
            let key = hash64(fwd.min(rc));
            while let Some(&(bk, _)) = dq.back() {
                if bk > key {
                    dq.pop_back();
                } else {
                    break;
                }
            }
            dq.push_back((key, p));
            while dq.front().map(|&(_, fp)| fp + w <= p).unwrap_or(false) {
                dq.pop_front();
            }
            if streak >= w {
                let sel = dq.front().unwrap();
                if last != Some(sel.1) {
                    out.push((sel.1, sel.0));
                    last = Some(sel.1);
                }
            }
        } else {
            dq.clear();
            streak = 0;
        }
        if p + k < n {
            let co = seq[p];
            let ci = seq[p + k];
            nbad += bad(ci) - bad(co);
            fwd = ((fwd << 2) | enc(ci)) & mask2;
            rc = (rc >> 2) | ((3 - enc(ci)) << (2 * (k - 1)));
        }
    }
    out
}

/// Minimizer sketch for k>31 (ADR-067): polynomial rolling hashes
/// (mod 2^64, odd base with modular inverse for O(1) slides) for
/// the forward and reverse-complement windows; canonical key is
/// hash64(min(fwd, rc) ^ k*C). Same deque/window semantics and
/// invalid-base reset as `minimizer_positions`.
fn minimizer_positions_large(seq: &[u8], k: usize, w: usize) -> Vec<(usize, u64)> {
    use std::collections::VecDeque;
    let n = seq.len();
    let mut out = Vec::new();
    if n < k {
        return out;
    }
    const B: u64 = 131;
    let mut inv_b = B;
    for _ in 0..6 {
        inv_b = inv_b.wrapping_mul(2u64.wrapping_sub(B.wrapping_mul(inv_b)));
    }
    let powmod = |mut base: u64, mut e: usize| -> u64 {
        let mut r = 1u64;
        while e > 0 {
            if e & 1 == 1 {
                r = r.wrapping_mul(base);
            }
            base = base.wrapping_mul(base);
            e >>= 1;
        }
        r
    };
    let pow_b_km1 = powmod(B, k - 1);
    let pow_b_k = pow_b_km1.wrapping_mul(B);
    let code = |c: u8| -> u64 {
        if (1..=4).contains(&c) {
            c as u64
        } else {
            1
        }
    };
    let comp_code = |c: u8| -> u64 {
        if (1..=4).contains(&c) {
            (5 - c) as u64
        } else {
            4
        }
    };
    let bad = |c: u8| -> i32 {
        if (1..=4).contains(&c) {
            0
        } else {
            1
        }
    };
    let mut fwd: u64 = 0;
    let mut pow = 1u64;
    for &c in &seq[..k] {
        fwd = fwd.wrapping_add(code(c).wrapping_mul(pow));
        pow = pow.wrapping_mul(B);
    }
    let mut rc: u64 = 0;
    let mut pow = 1u64;
    for i in 0..k {
        rc = rc.wrapping_add(comp_code(seq[k - 1 - i]).wrapping_mul(pow));
        pow = pow.wrapping_mul(B);
    }
    let mut nbad: i32 = seq[..k].iter().map(|&c| bad(c)).sum();
    let mut dq: VecDeque<(u64, usize)> = VecDeque::new();
    let mut streak = 0usize;
    let mut last: Option<usize> = None;
    for p in 0..=(n - k) {
        if nbad == 0 {
            streak += 1;
            let key = hash64(
                fwd.min(rc) ^ (k as u64).wrapping_mul(0x9e3779b97f4a7c15),
            );
            while let Some(&(bk, _)) = dq.back() {
                if bk > key {
                    dq.pop_back();
                } else {
                    break;
                }
            }
            dq.push_back((key, p));
            while dq.front().map(|&(_, fp)| fp + w <= p).unwrap_or(false) {
                dq.pop_front();
            }
            if streak >= w {
                let sel = dq.front().unwrap();
                if last != Some(sel.1) {
                    out.push((sel.1, sel.0));
                    last = Some(sel.1);
                }
            }
        } else {
            dq.clear();
            streak = 0;
        }
        if p + k < n {
            let co = seq[p];
            let ci = seq[p + k];
            nbad += bad(ci) - bad(co);
            fwd = fwd
                .wrapping_sub(code(co))
                .wrapping_mul(inv_b)
                .wrapping_add(code(ci).wrapping_mul(pow_b_km1));
            rc = rc
                .wrapping_mul(B)
                .wrapping_sub(comp_code(co).wrapping_mul(pow_b_k))
                .wrapping_add(comp_code(ci));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive_positions(seq: &[u8], k: usize, w: usize) -> Vec<(usize, u64)> {
        use std::collections::VecDeque;
        let mut out = Vec::new();
        if seq.len() < k {
            return out;
        }
        let mut dq: VecDeque<(u64, usize)> = VecDeque::new();
        let mut streak = 0usize;
        let mut last: Option<usize> = None;
        for p in 0..=(seq.len() - k) {
            let (mut fwd, mut rc, mut valid) = (0u64, 0u64, true);
            for t in 0..k {
                let c = seq[p + t];
                if !(1..=4).contains(&c) {
                    valid = false;
                    break;
                }
                fwd = (fwd << 2) | ((c - 1) & 3) as u64;
            }
            if valid {
                for t in (0..k).rev() {
                    let c = seq[p + t];
                    rc = (rc << 2) | (3 - ((c - 1) & 3)) as u64;
                }
            }
            if !valid {
                dq.clear();
                streak = 0;
                continue;
            }
            streak += 1;
            let key = hash64(fwd.min(rc));
            while let Some(&(bk, _)) = dq.back() {
                if bk > key {
                    dq.pop_back();
                } else {
                    break;
                }
            }
            dq.push_back((key, p));
            while dq.front().map(|&(_, fp)| fp + w <= p).unwrap_or(false) {
                dq.pop_front();
            }
            if streak >= w {
                let sel = dq.front().unwrap();
                if last != Some(sel.1) {
                    out.push((sel.1, sel.0));
                    last = Some(sel.1);
                }
            }
        }
        out
    }

    #[test]
    fn rolling_matches_naive() {
        let mut seed = 0xabcdefu64;
        let mut rnd = move || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) as u8
        };
        for _ in 0..200 {
            let len = (rnd() % 200) as usize;
            let seq: Vec<u8> = (0..len).map(|_| 1 + (rnd() % 6)).collect(); // incl. N=5
            for k in [11usize, 15, 19] {
                assert_eq!(
                    minimizer_positions(&seq, k, 10),
                    naive_positions(&seq, k, 10)
                );
            }
        }
    }

    #[test]
    fn large_k_rolling_matches_direct() {
        // ADR-067: k>31 rolling-hash sketch vs direct per-window
        // polynomial computation (validates slide updates).
        use std::collections::VecDeque;
        let mut seed = 0x5eed1234u64;
        let mut rnd = move || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) as u8
        };
        let code = |c: u8| -> u64 {
            if (1..=4).contains(&c) {
                c as u64
            } else {
                1
            }
        };
        let comp = |c: u8| -> u64 {
            if (1..=4).contains(&c) {
                (5 - c) as u64
            } else {
                4
            }
        };
        for (len, k, w) in [(600usize, 37usize, 5usize), (500, 100, 10), (300, 40, 3)] {
            let seq: Vec<u8> = (0..len).map(|_| 1 + (rnd() % 6)).collect();
            // direct reference
            let mut expect: Vec<(usize, u64)> = Vec::new();
            let mut dq: VecDeque<(u64, usize)> = VecDeque::new();
            let mut streak = 0usize;
            let mut last: Option<usize> = None;
            for p in 0..=(len - k) {
                let win = &seq[p..p + k];
                if win.iter().any(|&c| !(1..=4).contains(&c)) {
                    dq.clear();
                    streak = 0;
                    continue;
                }
                streak += 1;
                let (mut f, mut r, mut pow) = (0u64, 0u64, 1u64);
                for i in 0..k {
                    f = f.wrapping_add(code(win[i]).wrapping_mul(pow));
                    r = r.wrapping_add(comp(win[k - 1 - i]).wrapping_mul(pow));
                    pow = pow.wrapping_mul(131);
                }
                let key = hash64(f.min(r) ^ (k as u64).wrapping_mul(0x9e3779b97f4a7c15));
                while let Some(&(bk, _)) = dq.back() {
                    if bk > key {
                        dq.pop_back();
                    } else {
                        break;
                    }
                }
                dq.push_back((key, p));
                while dq.front().map(|&(_, fp)| fp + w <= p).unwrap_or(false) {
                    dq.pop_front();
                }
                if streak >= w {
                    let sel = *dq.front().unwrap();
                    if last != Some(sel.1) {
                        expect.push((sel.1, sel.0));
                        last = Some(sel.1);
                    }
                }
            }
            assert_eq!(minimizer_positions(&seq, k, w), expect, "k={} w={}", k, w);
            assert_eq!(minimizer_positions_large(&seq, k, w), expect);
        }
        // k longer than the sequence: no seeds, no panic.
        assert!(minimizer_positions(&[1, 2, 3], 1000, 10).is_empty());
    }

    #[test]
    fn seg_bw_never_panics_and_covers_drift() {
        // Length diff above the 500 cap with a big cell count used to hit
        // clamp(min > max) in the budget branch.
        assert_eq!(seg_bw(3000, 9000), 500);
        assert_eq!(seg_bw(9000, 3000), 500);
        assert_eq!(seg_bw(100, 100), 70);
        assert_eq!(seg_bw(0, 0), 64);
    }
}

/// Backward-search interval for seq[p..p+SEED_K]; None if absent.
fn backward_search(f: &Fmi, seq: &[u8], p: usize, k: usize) -> Option<(i64, i64)> {
    let (mut kk, mut ll) = (0i64, f.acc[6]);
    for t in (0..k).rev() {
        if f.extend1(&mut kk, &mut ll, seq[p + t] as usize) == 0 {
            return None;
        }
    }
    Some((kk, ll))
}

/// Best colinear chain (indices into `anchors`, in order) within one
/// stored sequence, by minimap2-style chaining DP. Returns (score, idxs).
fn best_chain_idx(anchors: &[Anchor], idx: &[usize]) -> (i32, Vec<usize>) {
    // ADR-068: index-based (no anchor clones); returned indices are
    // positions into `idx`.
    let n = idx.len();
    if n == 0 {
        return (0, Vec::new());
    }
    let mut f = vec![0i32; n];
    let mut pred: Vec<i64> = vec![-1; n];
    let mut best_i = 0usize;
    for i in 0..n {
        let a = &anchors[idx[i]];
        let mut best = a.len();
        let mut bp: i64 = -1;
        // ADR-066: widen predecessor window for large anchor sets
        // (false anchors on the same sid can push the true
        // predecessor beyond 64 places in spos order).
        let win = if n > 4096 { 256 } else { 64 };
        let lo = i.saturating_sub(win);
        for j in (lo..i).rev() {
            let b = &anchors[idx[j]];
            let dr_end = (a.spos + a.len() as i64) - (b.spos + b.len() as i64);
            let dq_end = a.qend as i64 - b.qend as i64;
            if dr_end <= 0 || dq_end <= 0 {
                continue;
            }
            let dd = (a.diagonal() - b.diagonal()).abs();
            // ADR-066: drift cap grows with gap length (cumulative
            // indel drift over long gaps at low identity exceeds a
            // fixed 500bp budget and fragmented true chains).
            let dd_cap = 500 + (dq_end.min(dr_end) / 20).min(1500);
            if dd > dd_cap {
                continue;
            }
            let alpha = (dq_end.min(dr_end) as i32).min(a.len());
            let beta = if dd == 0 {
                0
            } else {
                (0.01 * 15.0 * dd as f32 + 0.5 * (dd as f32).log2()) as i32
            };
            let cand = f[j] + alpha - beta;
            if cand > best {
                best = cand;
                bp = j as i64;
            }
        }
        f[i] = best;
        pred[i] = bp;
        if best > f[best_i] {
            best_i = i;
        }
    }
    let mut idxs = Vec::new();
    let mut cur = best_i as i64;
    while cur >= 0 {
        idxs.push(cur as usize);
        cur = pred[cur as usize];
    }
    idxs.reverse();
    (f[best_i], idxs)
}

/// Max number of anchors sharing a stored seq and diagonal (+-500bp):
/// true-locus anchors concentrate in one diagonal bin even at low
/// identity; random anchors do not. Used as an abstention signal.
fn max_diag_bin(anchors_in: &[Anchor]) -> usize {
    let mut diags: Vec<(i64, i64)> = anchors_in.iter().map(|a| (a.sid, a.diagonal())).collect();
    diags.sort();
    let mut best = 0usize;
    let mut lo = 0usize;
    for hi in 0..diags.len() {
        while diags[lo].0 != diags[hi].0 || diags[hi].1 - diags[lo].1 > 1000 {
            lo += 1;
        }
        best = best.max(hi - lo + 1);
    }
    best
}

/// Sorted, deduped anchor indices (ADR-068: index-based chaining
/// avoids cloning the full anchor vec on every call).
fn sorted_anchor_idx(anchors_in: &[Anchor]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..anchors_in.len()).collect();
    idx.sort_unstable_by_key(|&i| {
        let a = &anchors_in[i];
        (a.sid, a.spos, a.qstart)
    });
    idx.dedup_by(|a, b| {
        let (x, y) = (&anchors_in[*a], &anchors_in[*b]);
        x.sid == y.sid && x.spos == y.spos && x.qstart == y.qstart
    });
    idx
}

/// Best chain over all stored sequences among `anchors`.
fn best_chain_overall(anchors_in: &[Anchor]) -> (i32, Vec<Anchor>) {
    let idx = sorted_anchor_idx(anchors_in);
    let mut best: (i32, Vec<Anchor>) = (0, Vec::new());
    let mut start = 0usize;
    while start < idx.len() {
        let mut end = start + 1;
        while end < idx.len() && anchors_in[idx[end]].sid == anchors_in[idx[start]].sid {
            end += 1;
        }
        let (sc, idxs) = best_chain_idx(anchors_in, &idx[start..end]);
        if sc > best.0 {
            best = (
                sc,
                idxs.iter().map(|&p| anchors_in[idx[start + p]].clone()).collect(),
            );
        }
        start = end;
    }
    best
}

/// Whether a chain spans at least 90% of the query. Always true for
/// short queries (<10kb), where the original score-only acceptance
/// behavior is preserved byte-for-byte.
fn chain_coverage_ok(chain: &[Anchor], len: i32) -> bool {
    if len < 10_000 {
        return true;
    }
    if chain.is_empty() {
        return false;
    }
    let span = chain.last().unwrap().qend as i64 - chain.first().unwrap().qstart as i64;
    span as f64 >= 0.9 * len as f64
}

/// Prefer a coverage-complete chain over a higher-scoring partial one
/// (long queries); otherwise prefer the higher chain score.
fn chain_better(
    sc: i32,
    chain: &[Anchor],
    best_sc: i32,
    best_chain: &[Anchor],
    len: i32,
) -> bool {
    let (a, b) = (
        chain_coverage_ok(chain, len),
        chain_coverage_ok(best_chain, len),
    );
    if a != b {
        return a;
    }
    sc > best_sc
}

/// All chains found by iterative best-chain extraction per stored
/// sequence (up to `max_per_sid` disjoint chains per seq), as
/// (chain_score, anchors) pairs.
fn all_chains(anchors_in: &[Anchor], max_per_sid: usize) -> Vec<(i32, Vec<Anchor>)> {
    let idx = sorted_anchor_idx(anchors_in);
    let mut out: Vec<(i32, Vec<Anchor>)> = Vec::new();
    let mut start = 0usize;
    while start < idx.len() {
        let mut end = start + 1;
        while end < idx.len() && anchors_in[idx[end]].sid == anchors_in[idx[start]].sid {
            end += 1;
        }
        // ADR-068: working set is global anchor indices (8B/entry),
        // compacted in place via retain instead of re-cloning anchors.
        let mut rem: Vec<usize> = idx[start..end].to_vec();
        for _ in 0..max_per_sid {
            if rem.is_empty() {
                break;
            }
            let (sc, pidxs) = best_chain_idx(anchors_in, &rem);
            if sc < 40 {
                break;
            }
            let chain: Vec<Anchor> =
                pidxs.iter().map(|&p| anchors_in[rem[p]].clone()).collect();
            out.push((sc, chain));
            let used: std::collections::HashSet<usize> =
                pidxs.iter().map(|&p| rem[p]).collect();
            rem.retain(|gi| !used.contains(gi));
        }
        start = end;
    }
    out
}

/// Shared intra-query thread budget (ADR-047): counts *extra* threads
/// spawned beyond the calling/query worker threads, capped at `limit`.
/// Parallel stages acquire non-blocking grants; when the pool is
/// exhausted they fall back to the original sequential code. This lets
/// a long query in the tail of a many-sequence batch borrow idle
/// threads (strand/build parallelism) without nested oversubscription
/// beyond `limit` extra threads in total.
pub struct ThreadBudget {
    limit: usize,
    in_use: std::sync::atomic::AtomicUsize,
    // One extraction cache per batch (ADR-063): previously each
    // align() owned a 64MiB cache, so peak cache memory scaled with
    // concurrent workers (t x 64MiB). Shared here, the cap is global.
    pub(crate) extract_cache: std::sync::Arc<ExtractCache>,
}

impl ThreadBudget {
    pub fn new(limit: usize) -> Self {
        ThreadBudget {
            limit: limit.max(1),
            in_use: std::sync::atomic::AtomicUsize::new(0),
            extract_cache: std::sync::Arc::new(ExtractCache::new()),
        }
    }

    /// Grant up to `want` extra threads; returns the granted count.
    pub fn acquire(&self, want: usize) -> usize {
        loop {
            let cur = self.in_use.load(std::sync::atomic::Ordering::Relaxed);
            let grant = want.min(self.limit.saturating_sub(cur));
            if grant == 0 {
                return 0;
            }
            if self
                .in_use
                .compare_exchange_weak(
                    cur,
                    cur + grant,
                    std::sync::atomic::Ordering::Relaxed,
                    std::sync::atomic::Ordering::Relaxed,
                )
                .is_ok()
            {
                return grant;
            }
        }
    }

    pub fn release(&self, n: usize) {
        if n > 0 {
            self.in_use
                .fetch_sub(n, std::sync::atomic::Ordering::Relaxed);
        }
    }

    /// Fair-share grant: at most half the budget (minus the calling
    /// thread), so two concurrent align() calls (e.g. both strands)
    /// cannot monopolize the pool the way a greedy full-budget
    /// acquisition does.
    pub fn fair_extra(&self) -> usize {
        self.acquire((self.limit / 2).saturating_sub(1))
    }

    /// Account one query-level worker thread as in use (called by the
    /// batch pipeline around compute_seq). Intra-query spawns only
    /// draw from capacity genuinely idle beyond the active workers,
    /// so saturated batches behave exactly as the sequential stages
    /// did before intra-query parallelism existed (ADR-048).
    pub fn enter(&self) {
        self.in_use.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }

    pub fn exit(&self) {
        self.in_use
            .fetch_sub(1, std::sync::atomic::Ordering::Relaxed);
    }
}

/// Order-preserving parallel map over task indices using scoped
/// workers with dynamic claiming. With `workers <= 1` this is the
/// plain sequential map (original code path semantics).
fn parallel_map_indexed<T: Send, F>(n_tasks: usize, workers: usize, task: F) -> Vec<T>
where
    F: Fn(usize) -> T + Sync,
{
    if workers <= 1 || n_tasks == 0 {
        return (0..n_tasks).map(&task).collect();
    }
    let workers = workers.min(n_tasks);
    let counter = std::sync::atomic::AtomicUsize::new(0);
    let results: std::sync::Mutex<Vec<Option<T>>> =
        std::sync::Mutex::new((0..n_tasks).map(|_| None).collect());
    std::thread::scope(|scope| {
        for _ in 0..workers {
            let counter = &counter;
            let results = &results;
            let task = &task;
            scope.spawn(move || loop {
                let i = counter.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                if i >= n_tasks {
                    break;
                }
                let r = task(i);
                results.lock().unwrap()[i] = Some(r);
            });
        }
    });
    results
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|o| o.unwrap())
        .collect()
}

/// Order seed candidates by occurrence ascending (cheapest first),
/// then spread equal-cost seeds across the query (bit-reversed index
/// order) so early locates cover the full span even when occurrence
/// counts tie (exact-copy databases).
fn spread_order(level: &mut Vec<(i64, usize, i64, i64)>) {
    level.sort_unstable_by_key(|&(occ, p, _, _)| (occ, p));
    if level.len() > 1 {
        let bits = 64 - (level.len() as u64).leading_zeros();
        let revbits = |mut x: u64| -> u64 {
            let mut r = 0u64;
            for _ in 0..bits {
                r = (r << 1) | (x & 1);
                x >>= 1;
            }
            r
        };
        let mut order: Vec<usize> = (0..level.len()).collect();
        order.sort_unstable_by_key(|&i| (revbits(i as u64), i));
        let sorted = level.clone();
        for (dst, &src) in order.iter().enumerate() {
            level[dst] = sorted[src];
        }
    }
}

/// Ungapped X-drop HSP prescore for a candidate chain (BLAST-style
/// heuristic stage, sw2_h/sw3_h/sw4_h only): scan the chain span
/// ungapped along its diagonal(s) segment by segment, scoring
/// matches/mismatches (N = -1), tracking the best running score and
/// stopping when it falls more than XDROPOFF below the best.
/// Anchor spans score as exact matches (trimmed like build_hit).
/// Returns the best running score reached (>= 0).
fn ungapped_hsp_score(
    chain: &[Anchor],
    f: &Fmi,
    seq: &[u8],
    pmatch: i32,
    pmis: i32,
    cache: &ExtractCache,
) -> i32 {
    const XDROPOFF: i32 = 50; // ADR-066 (was 20: truncated divergent chains too early)
    let (mut running, mut best) = (0i32, 0i32);
    let mut q_cur = chain[0].qstart;
    let mut ref_cur = chain[0].spos;
    for a in chain {
        if a.qstart > q_cur || a.spos > ref_cur {
            let qgap = &seq[q_cur.max(0) as usize..a.qstart.max(q_cur) as usize];
            let rlen_gap = (a.spos - ref_cur).max(0);
            if !qgap.is_empty() && rlen_gap > 0 {
                let rseg = cache.get(f, a.row, rlen_gap);
                for i in 0..qgap.len().min(rseg.len()) {
                    let (qq, rr) = (qgap[i], rseg[i]);
                    let s = if qq == rr && qq != 5 {
                        pmatch
                    } else if qq == 5 || rr == 5 {
                        -1
                    } else {
                        -pmis
                    };
                    running += s;
                    if running > best {
                        best = running;
                    }
                    if best - running > XDROPOFF {
                        return best;
                    }
                }
            }
            ref_cur = ref_cur.max(a.spos);
            q_cur = q_cur.max(a.qstart);
        }
        let aq = a.qstart.max(q_cur);
        let ar = a.spos.max(ref_cur);
        let l = (a.qend - aq).min((a.spos + a.len() as i64 - ar) as i32);
        if l > 0 {
            running += pmatch * l;
            if running > best {
                best = running;
            }
            q_cur = aq + l;
            ref_cur = ar + l as i64;
        }
    }
    best
}

pub fn align(
    opt: &SwOpt,
    f: &Fmi,
    len: i32,
    seq: &[u8],
    min_len: i64,
    max_pos: i32,
    kernel: u8,
    budget: &ThreadBudget,
    heuristic: bool,
) -> SwRst {
    let mut rst = SwRst::default();
    let Some(sa) = f.ssa.as_deref() else {
        return rst;
    };
    let prof = prof_on();
    // Seed occurrence cap for normal seeding. Floored at 256 so a small
    // -p (output hit cap, e.g. -p1) cannot starve seeding to occ<=1 and
    // force the expensive fallback/retry cascade (ADR-042).
    let occ_cap: i64 = if max_pos > 0 {
        (max_pos as i64).max(256)
    } else {
        256
    };
    // High-occurrence retry cap: default 8192, user-overridable with -H
    // (floored by occ_cap so the retry never accepts fewer occurrences
    // than normal seeding already would).
    let occ_cap_hi: i64 = if opt.hi_occ_cap >= 0 {
        occ_cap.max(opt.hi_occ_cap)
    } else {
        occ_cap.max(8192)
    };
    // ADR-066: SMEM/k=11 rescue occurrence cap (1024, bounded by
    // occ_cap_hi so -H0 still disables the raise; fallback anchor
    // budgets below bound total locate work per rescue path).
    let fb_cap: i64 = occ_cap.max(1024).min(occ_cap_hi);
    let t0 = std::time::Instant::now();
    // Fast path: hash-subsampled minimizers (1/16, then 1/8, 1/4),
    // backward-searched in the FM-index. Falls back to SMEM TG seeding for
    // reads where sparse seeds do not anchor (short/high-error reads).
    // Seed k-mer size: -k if explicitly set (legacy end_len semantics do
    // not apply to seed-chain aligners), else minimap2-style default 15.
    let seed_k: usize = if opt.k_set {
        // ADR-067: no upper clamp (was 31, limited by the packed
        // 2-bit encoding; large k now uses the rolling-hash sketch).
        opt.end_len.max(5) as usize
    } else {
        SEED_K
    };
    let seed_w: usize = if opt.seed_w >= 1 {
        (opt.seed_w as usize).min(200)
    } else if seed_k <= 12 {
        4
    } else {
        SEED_W
    };
    let sketched = minimizer_positions(seq, seed_k, seed_w);
    // Backward-search intervals from the primary pass, reused by the
    // hi-occ retry search phase instead of re-searching the same
    // sketched seeds (ADR-049).
    let mut interval_cache: Vec<Option<(i64, i64)>> = vec![None; sketched.len()];
    if prof {
        N_SEED.fetch_add(sketched.len() as u64, std::sync::atomic::Ordering::Relaxed);
    }
    let mut anchors: Vec<Anchor> = Vec::new();
    let mut best: (i32, Vec<Anchor>) = (0, Vec::new());
    let mut abstain = false;
    let mut searched_cnt: usize = 0;
    // Seeds whose occurrence count exceeded occ_cap: if every seed of a
    // query is high-occurrence (e.g. a gene present in hundreds of exact
    // copies in a huge database), normal seeding finds nothing although
    // the query is present. Tracked to trigger the bounded
    // high-occurrence retry below (and to suppress abstention).
    let mut hi_occ_seen = false;
    // Nested density levels (1/64..1/1 of minimizers): each level only
    // searches positions not already searched at sparser levels.
    let masks = [63u64, 31, 15, 7, 3, 0];
    for (li, &mask) in masks.iter().enumerate() {
        // Collect this level's seed positions first (cheap filters
        // only), then search+locate them in parallel over indexed
        // tasks; merged in task order, identical to the sequential
        // loop when no thread budget is granted.
        let mut task_pos: Vec<usize> = Vec::new();
        for (si, &(_p, key)) in sketched.iter().enumerate() {
            if key & mask != 0 {
                continue;
            }
            if li > 0 && key & masks[li - 1] == 0 {
                continue; // already searched at a sparser level
            }
            task_pos.push(si);
        }
        searched_cnt += task_pos.len();
        // Seed search+locate stays sequential: parallel random-access
        // locates thrash page-cache locality on huge mmap indexes and
        // regressed wall time there (ADR-050). Strand/build/probe
        // parallelism is unaffected.
        let granted = 0usize;
        let hi_flag = std::sync::atomic::AtomicBool::new(false);
        let per_seed = parallel_map_indexed(task_pos.len(), granted + 1, |ti| {
            let si = task_pos[ti];
            let p = sketched[si].0;
            let Some((kk, ll)) = backward_search(f, seq, p, seed_k) else {
                return (None, Vec::new());
            };
            let occ = ll - kk;
            if occ <= 0 {
                return (Some((kk, ll)), Vec::new());
            }
            if occ > occ_cap {
                hi_flag.store(true, std::sync::atomic::Ordering::Relaxed);
                return (Some((kk, ll)), Vec::new());
            }
            let anchors_v = ssa::locate_rows(f, sa, kk, ll, occ_cap)
                .into_iter()
                .map(|(pos, row)| Anchor {
                    sid: pos.sid,
                    spos: pos.pos,
                    qstart: p as i32,
                    qend: (p + seed_k) as i32,
                    lo: kk,
                    hi: ll,
                    row,
                })
                .collect();
            (Some((kk, ll)), anchors_v)
        });
        budget.release(granted);
        if hi_flag.load(std::sync::atomic::Ordering::Relaxed) {
            hi_occ_seen = true;
        }
        for (ti, (interval, v)) in per_seed.into_iter().enumerate() {
            if let Some(iv) = interval {
                interval_cache[task_pos[ti]] = Some(iv);
            }
            anchors.extend(v);
        }
        if anchors.len() >= 4 {
            let tc = std::time::Instant::now();
            let (sc, chain) = best_chain_overall(&anchors);
            if prof {
                add_t(&T_CHAIN, tc);
            }
            if chain_better(sc, &chain, best.0, &best.1, len) {
                best = (sc, chain);
            }
            if best.0 >= 40
                && chain_coverage_ok(&best.1, len)
                && searched_cnt >= 64
                && best.1.len() >= 4
            {
                // Require a minimum searched-seed pool before accepting:
                // for short reads the sparsest level searches only a
                // handful of seeds, yielding anchors on few loci only.
                // For long queries also require span coverage: a sparse
                // partial chain must not suppress denser seeding (which
                // would extend it) or the fallback passes (ADR-043).
                break;
            }
        }
        // Abstention gate (ADR-066/068): partial density (1/32 for
        // >200kb, 1/4 otherwise) but only when no acceptable chain
        // exists yet and with the low threshold below. Full-density
        // gating (ADR-066) rescued diverged queries but made every
        // absent/diverged long query pay full-density seeding plus
        // all fallbacks (anchor floods -> RAM/time blow-up).
        let gate_now = (len > 200_000 && mask == 31) || (len <= 200_000 && mask == 3);
        // High-occurrence seeds are positive evidence of presence (the
        // query may be present in many copies); do not abstain then.
        if gate_now && len > 5000 && !hi_occ_seen && best.0 < 40 {
            let nbins = (f.acc[6] / 1000).max(1) as f64;
            let lam = anchors.len() as f64 / nbins;
            // ADR-066b: abstain only with essentially no diagonal
            // concentration (bin < 2) at full density; the old
            // Poisson threshold (~6) false-abstained diverged
            // present queries whose true anchors number only a
            // handful in any 1kb diagonal window.
            let thresh = if lam < 5.0 {
                2usize
            } else {
                (lam + 4.0 * (lam + 1.0).sqrt()).ceil() as usize
            };
            if max_diag_bin(&anchors) < thresh {
                abstain = true;
                N_ABSTAIN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                break;
            }
        }
    }
    // ADR-066: hi-occ pool widening (2000) also applies when a
    // fallback located >occ_cap anchors and supplied the chain set.
    let mut hi_occ_mode = false;
    // ADR-068: one shared locate budget (anchors) across SMEM +
    // k11 + hi-occ retry passes per align, instead of 262k fresh
    // per path (peak fallback anchor memory ~4x lower).
    let mut fb_budget: usize = 262_144;
    if (best.0 < 40 || !chain_coverage_ok(&best.1, len))
        && !abstain
        && !(len >= 100_000 && best.0 >= 40 && hi_occ_seen)
    {
        // SMEM fallback with short MEMs: rescues anchors at identities
        // where 15-mer minimizers vanish (~65% identity over kb-scale).
        // Independent of -k: -k governs only the primary minimizer
        // seeding pass; fallbacks keep their own fixed parameters.
        // Skipped for long (>=100kb) coverage-rescue queries with
        // hi-occ evidence: the retry below anchors across the span
        // far cheaper than an SMEM walk over megabases. Shorter
        // queries keep the SMEM rescue (ADR-052: generalizing this
        // skip to all lengths forced expensive retry locates on
        // medium queries that SMEM rescues cheaply).
        let smem_min: i64 = min_len.clamp(5, 11);
        let mems = smem_tg(f, len as i64, seq, 1, smem_min);
        let mut anchors2: Vec<Anchor> = Vec::new();
        let mut mem_tasks: Vec<(i32, i32, i64, i64)> = Vec::new();
        let mut mem_occ_sum: i64 = 0;
        for m in &mems {
            if m.size <= 0 {
                continue;
            }
            if m.size > fb_cap {
                hi_occ_seen = true;
                continue;
            }
            // ADR-066: bound total fallback locate work per query.
            mem_occ_sum += m.size.min(fb_cap);
            if mem_occ_sum > fb_budget as i64 {
                break;
            }
            let qs = (m.info >> 32) as i32;
            let qe = m.info as i32;
            if qe <= qs {
                continue;
            }
            mem_tasks.push((qs, qe, m.x[0], m.x[0] + m.size));
        }
        let granted = 0usize; // sequential seed locates (ADR-050)
        let per_mem = parallel_map_indexed(mem_tasks.len(), granted + 1, |ti| {
            let (qs, qe, lo, hi) = mem_tasks[ti];
            ssa::locate_rows(f, sa, lo, hi, fb_cap)
                .into_iter()
                .map(|(pos, row)| Anchor {
                    sid: pos.sid,
                    spos: pos.pos,
                    qstart: qs,
                    qend: qe,
                    lo,
                    hi,
                    row,
                })
                .collect::<Vec<Anchor>>()
        });
        budget.release(granted);
        for v in per_mem {
            anchors2.extend(v);
        }
        let tc = std::time::Instant::now();
        let (sc2, chain2) = best_chain_overall(&anchors2);
        if prof {
            add_t(&T_CHAIN, tc);
        }
        let n_smem = anchors2.len();
        if chain_better(sc2, &chain2, best.0, &best.1, len) {
            best = (sc2, chain2);
            if anchors2.iter().any(|a| a.hi - a.lo > occ_cap) {
                hi_occ_mode = true;
            }
            anchors = anchors2;
        }
        fb_budget = fb_budget.saturating_sub(n_smem);
    }
    if (best.0 < 40 || !chain_coverage_ok(&best.1, len))
        && !abstain
        && fb_budget > 0
        && !(len >= 100_000 && best.0 >= 40 && hi_occ_seen)
    {
        // k=11 minimizer retry (BLASTN-word-size seeding): at ~65% identity
        // exact 15-mers are too rare, 11-mers are not.
        let sketched11 = minimizer_positions(seq, 11, 4);
        let mut anchors11: Vec<Anchor> = Vec::new();
        let masks11 = [31u64, 15, 7, 3, 0];
        let mut accepted = false;
        for (li, &mask) in masks11.iter().enumerate() {
            let mut task_pos11: Vec<usize> = Vec::new();
            for &(p, key) in &sketched11 {
                if key & mask != 0 {
                    continue;
                }
                if li > 0 && key & masks11[li - 1] == 0 {
                    continue;
                }
                task_pos11.push(p);
            }
            let granted = 0usize; // sequential seed locates (ADR-050)
            let hi_flag = std::sync::atomic::AtomicBool::new(false);
            let per_seed = parallel_map_indexed(task_pos11.len(), granted + 1, |ti| {
                let p = task_pos11[ti];
                let Some((kk, ll)) = backward_search(f, seq, p, 11) else {
                    return Vec::new();
                };
                let occ = ll - kk;
                if occ <= 0 {
                    return Vec::new();
                }
                if occ > fb_cap {
                    hi_flag.store(true, std::sync::atomic::Ordering::Relaxed);
                    return Vec::new();
                }
                ssa::locate_rows(f, sa, kk, ll, fb_cap)
                    .into_iter()
                    .map(|(pos, row)| Anchor {
                        sid: pos.sid,
                        spos: pos.pos,
                        qstart: p as i32,
                        qend: (p + 11) as i32,
                        lo: kk,
                        hi: ll,
                        row,
                    })
                    .collect()
            });
            budget.release(granted);
            if hi_flag.load(std::sync::atomic::Ordering::Relaxed) {
                hi_occ_seen = true;
            }
            for v in per_seed {
                anchors11.extend(v);
            }
            if anchors11.len() >= 4 {
                let tc = std::time::Instant::now();
                let (sc, chain) = best_chain_overall(&anchors11);
                if prof {
                    add_t(&T_CHAIN, tc);
                }
                if chain_better(sc, &chain, best.0, &best.1, len) {
                    best = (sc, chain);
                    accepted = true;
                }
                if accepted && chain_coverage_ok(&best.1, len) {
                    break;
                }
            }
            if anchors11.len() >= fb_budget {
                break;
            }
        }
        let n11 = anchors11.len();
        if accepted {
            if anchors11.iter().any(|a| a.hi - a.lo > occ_cap) {
                hi_occ_mode = true;
            }
            anchors = anchors11;
        } else if best.0 < 40 && anchors11.len() >= 4 {
            let (sc, chain) = best_chain_overall(&anchors11);
            if chain_better(sc, &chain, best.0, &best.1, len) {
                best = (sc, chain);
                if anchors11.iter().any(|a| a.hi - a.lo > occ_cap) {
                    hi_occ_mode = true;
                }
                anchors = anchors11;
            }
        }
        fb_budget = fb_budget.saturating_sub(n11);
    }
    // High-occurrence retry: every seed of this query occurred more than
    // occ_cap times (e.g. a gene with hundreds of exact copies in the
    // index), so all seeding passes above discarded it and legacy `sw`
    // finds it while sw2/sw3/sw4 missed it entirely. Re-seed sparsely
    // with a raised per-seed occurrence cap, bounded by a total anchor
    // budget; escalate seed density only until some copy chains >= 40.
    // Runs only when nothing else anchored, so normal queries (and the
    // abstention fast path for queries without high-occurrence seeds)
    // are unaffected.
    // ADR-063/065: with an explicit multi-hit cap (-p>1), also run
    // the retry when the best chain already looks complete IF the
    // primary anchors still yield fewer than max_pos distinct sids
    // with a >=40 chain (locus deficit, long queries only): primary
    // acceptance is global (one locus), and secondary copies are
    // mostly filtered by occ_cap=256, so without this only the top
    // locus (e.g. the exact NC_000913.3 record in core_nt) ever
    // chains, and -p128 still reports a single hit. The deficit
    // gate (ADR-065) prevents the retry from firing on every
    // hi-occ-seen query at -p>=2 when primary already produced
    // enough loci (the -p1-fast / -p2-crawl regression on E. coli).
    let locus_deficit = max_pos > 1
        && len >= 10_000
        && hi_occ_seen
        && !abstain
        && best.0 >= 40
        && chain_coverage_ok(&best.1, len)
        && all_chains(&anchors, 1).len() < max_pos as usize;
    if ((best.0 < 40 || !chain_coverage_ok(&best.1, len)) || locus_deficit)
        && !abstain
        && hi_occ_seen
    {
        // Budget scales with the cap (x8) so a copy occurring occ_cap_hi
        // times can still collect several anchors per seed pass; at the
        // default cap this is below the 262k floor and unchanged.
        // ADR-068: retry shares the per-align fallback budget.
        let total_budget: usize = fb_budget.min(
            262_144usize.max(occ_cap_hi.saturating_mul(8).max(0) as usize),
        );
        let mut anchors_hi: Vec<Anchor> = Vec::new();
        // Locate seeds in occurrence order (cheapest first) and stop
        // early once enough distinct sids have enough anchors to chain
        // across most of the query. The previous position-order loop
        // spent the whole budget on the first seeds' occurrences,
        // leaving no anchors beyond an early frontier of the query
        // (truncated hits on long queries; ADR-042).
        let need_per_sid: usize = (40 + seed_k - 1) / seed_k;
        let cap_out: usize = if max_pos > 0 {
            (max_pos as usize).min(2000)
        } else {
            2000
        };
        // ADR-061: do not scale the retry early-stop quota linearly
        // with an explicit -p beyond 256 distinct sids. -p is an
        // output cap, not evidence that 2*cap distinct references
        // exist; at -p>128 the uncapped quota (e.g. 258 for a gene
        // with 257 copies, 4000 at -p2000) is often unreachable, so
        // the retry burned its full sequential locate budget on
        // every query. Unset -p (cap_out=2000) keeps prior behavior.
        let need_sids: usize = if max_pos > 0 {
            cap_out.saturating_mul(2).max(64).min(256)
        } else {
            cap_out.saturating_mul(2).max(64)
        }
        // ADR-065: quota cannot exceed the number of distinct sids
        // in the index (acc[1] encoded sids); on few-record indexes
        // the uncapped quota was unreachable and the retry burned
        // its full locate budget on every query.
        .min(f.acc[1].max(1) as usize);
        let mut sid_counts: std::collections::HashMap<i64, usize> =
            std::collections::HashMap::new();
        let mut quota_sids: usize = 0;
        let (mut span_lo, mut span_hi) = (i64::MAX, i64::MIN);
        let masks_hi = [63u64, 31, 15, 7, 3, 0];
        for (li, &mask) in masks_hi.iter().enumerate() {
            // Collect this level's seed positions, then search them in
            // parallel (occurrence counts needed for ordering).
            let mut seed_pos: Vec<usize> = Vec::new();
            for (si, &(_p, key)) in sketched.iter().enumerate() {
                if key & mask != 0 {
                    continue;
                }
                if li > 0 && key & masks_hi[li - 1] == 0 {
                    continue; // already searched at a sparser level
                }
                if anchors_hi.len() >= total_budget {
                    break;
                }
                seed_pos.push(si);
            }
            let granted_s = 0usize; // sequential seed searches (ADR-050)
            let searched = parallel_map_indexed(seed_pos.len(), granted_s + 1, |ti| {
                let si = seed_pos[ti];
                let p = sketched[si].0;
                // Reuse the primary pass's interval when available
                // (the retry otherwise re-searches every sketched seed).
                let interval = match interval_cache[si] {
                    Some(iv) => Some(iv),
                    None => backward_search(f, seq, p, seed_k),
                };
                match interval {
                    Some((kk, ll)) => {
                        let occ = ll - kk;
                        if occ > 0 && occ <= occ_cap_hi {
                            Some((occ, p, kk, ll))
                        } else {
                            None
                        }
                    }
                    None => None,
                }
            });
            budget.release(granted_s);
            let mut level: Vec<(i64, usize, i64, i64)> =
                searched.into_iter().flatten().collect();
            spread_order(&mut level);
            // Precompute per-seed locate caps in level order
            // (deterministic budget allocation), locate in parallel,
            // then merge in level order applying the quota/coverage
            // early-stop truncation deterministically.
            let mut caps: Vec<i64> = Vec::with_capacity(level.len());
            {
                let mut remaining = total_budget - anchors_hi.len();
                for &(occ, _, _, _) in &level {
                    if remaining == 0 {
                        break;
                    }
                    let c = occ.min(remaining as i64);
                    caps.push(c);
                    remaining -= c as usize;
                }
            }
            let granted = 0usize; // sequential seed locates (ADR-050)
            if granted > 0 {
                let per_seed = parallel_map_indexed(caps.len(), granted + 1, |ti| {
                    let (_occ, p, kk, ll) = level[ti];
                    let cap_i = caps[ti];
                    ssa::locate_rows(f, sa, kk, ll, cap_i)
                        .into_iter()
                        .map(|(pos, row)| Anchor {
                            sid: pos.sid,
                            spos: pos.pos,
                            qstart: p as i32,
                            qend: (p + seed_k) as i32,
                            lo: kk,
                            hi: ll,
                            row,
                        })
                        .collect::<Vec<Anchor>>()
                });
                budget.release(granted);
                'merge: for v in per_seed {
                    for a in v {
                        let c = sid_counts.entry(a.sid).or_insert(0);
                        *c += 1;
                        if *c == need_per_sid {
                            quota_sids += 1;
                        }
                        span_lo = span_lo.min(a.qstart as i64);
                        span_hi = span_hi.max(a.qend as i64);
                        anchors_hi.push(a);
                    }
                    if quota_sids >= need_sids
                        && span_hi != i64::MIN
                        && (span_hi - span_lo) as f64 >= 0.9 * len as f64
                    {
                        break 'merge;
                    }
                }
            } else {
                for (ti, &(_occ, p, kk, ll)) in level.iter().enumerate().take(caps.len()) {
                    let cap_i = caps[ti];
                    for (pos, row) in ssa::locate_rows(f, sa, kk, ll, cap_i) {
                        let c = sid_counts.entry(pos.sid).or_insert(0);
                        *c += 1;
                        if *c == need_per_sid {
                            quota_sids += 1;
                        }
                        span_lo = span_lo.min(p as i64);
                        span_hi = span_hi.max(p as i64 + seed_k as i64);
                        anchors_hi.push(Anchor {
                            sid: pos.sid,
                            spos: pos.pos,
                            qstart: p as i32,
                            qend: (p + seed_k) as i32,
                            lo: kk,
                            hi: ll,
                            row,
                        });
                    }
                    if quota_sids >= need_sids
                        && span_hi != i64::MIN
                        && (span_hi - span_lo) as f64 >= 0.9 * len as f64
                    {
                        break;
                    }
                }
            }
            if anchors_hi.len() >= 4 {
                let tc = std::time::Instant::now();
                let (sc, chain_hi) = best_chain_overall(&anchors_hi);
                if prof {
                    add_t(&T_CHAIN, tc);
                }
                if sc >= 40 && chain_coverage_ok(&chain_hi, len) {
                    break;
                }
            }
        }
        let pass1_len = anchors_hi.len();
        if !anchors_hi.is_empty() {
            anchors.extend(anchors_hi);
            let (sc, chain) = best_chain_overall(&anchors);
            if chain_better(sc, &chain, best.0, &best.1, len) {
                best = (sc, chain);
                hi_occ_mode = true;
            }
        }
        if best.0 < 40 && opt.hi_occ_cap != 0 {
            // Second pass (ADR-059): every sketched seed may exceed
            // occ_cap_hi (e.g. conserved 15-mers occurring >8192 times
            // in core_nt-scale indexes), leaving pass 1 with no
            // anchors. Locate the cheapest such seeds anyway (cached
            // primary intervals), bounded by a fresh per-pass budget
            // of total_budget anchors, until the sid quota + coverage
            // span is met. An explicit -H0 disables both retry passes
            // (ADR-039 contract). Quota/span are tracked fresh for
            // this pass so scattered pass-1 anchors cannot trigger
            // an early stop after a single seed. Per-seed locates are
            // capped at total_budget/8 so one huge-occurrence seed
            // cannot exhaust the budget at a single query position.
            let mut level2: Vec<(i64, usize, i64, i64)> = Vec::new();
            for (si, &(p, _key)) in sketched.iter().enumerate() {
                let Some((kk, ll)) = interval_cache[si] else {
                    continue;
                };
                let occ = ll - kk;
                if occ > occ_cap_hi {
                    level2.push((occ, p, kk, ll));
                }
            }
            if !level2.is_empty() {
                spread_order(&mut level2);
                let mut anchors_hi2: Vec<Anchor> = Vec::new();
                let mut sid_counts2: std::collections::HashMap<i64, usize> =
                    std::collections::HashMap::new();
                let mut quota_sids2: usize = 0;
                let (mut span2_lo, mut span2_hi) = (i64::MAX, i64::MIN);
                let per_seed_cap: i64 = (total_budget / 8).max(4096) as i64;
                let mut remaining2 = total_budget.saturating_sub(pass1_len);
                for &(occ, p, kk, ll) in &level2 {
                    if remaining2 == 0 {
                        break;
                    }
                    let cap_i = occ.min(per_seed_cap).min(remaining2 as i64);
                    for (pos, row) in ssa::locate_rows(f, sa, kk, ll, cap_i) {
                        let c = sid_counts2.entry(pos.sid).or_insert(0);
                        *c += 1;
                        if *c == need_per_sid {
                            quota_sids2 += 1;
                        }
                        span2_lo = span2_lo.min(p as i64);
                        span2_hi = span2_hi.max(p as i64 + seed_k as i64);
                        anchors_hi2.push(Anchor {
                            sid: pos.sid,
                            spos: pos.pos,
                            qstart: p as i32,
                            qend: (p + seed_k) as i32,
                            lo: kk,
                            hi: ll,
                            row,
                        });
                    }
                    remaining2 -= cap_i as usize;
                    if quota_sids2 >= need_sids
                        && span2_hi != i64::MIN
                        && (span2_hi - span2_lo) as f64 >= 0.9 * len as f64
                    {
                        break;
                    }
                }
                if !anchors_hi2.is_empty() {
                    anchors.extend(anchors_hi2);
                    let (sc, chain) = best_chain_overall(&anchors);
                    if chain_better(sc, &chain, best.0, &best.1, len) {
                        best = (sc, chain);
                        hi_occ_mode = true;
                    }
                }
            }
        }
    }
    if prof {
        add_t(&T_SMEN, t0);
        N_ANCHOR.fetch_add(anchors.len() as u64, std::sync::atomic::Ordering::Relaxed);
    }
    // ADR-068: sketch state is dead after the retry; free it before
    // the memory-heavier candidate/build stages.
    drop(sketched);
    drop(interval_cache);
    if best.0 < 40 {
        return rst;
    }
    // Scoring: minimap2 defaults unless -A/-B/-O/-E given per-parameter.
    let pmatch = if opt.score_mask & 1 != 0 && opt.match_ >= 1 {
        opt.match_
    } else {
        2
    };
    let pmis = if opt.score_mask & 2 != 0 && opt.mis >= 0 {
        opt.mis
    } else {
        4
    };
    let pgq = if opt.score_mask & 4 != 0 && opt.gap_open >= 0 {
        opt.gap_open
    } else {
        4
    };
    let pge = if opt.score_mask & 8 != 0 && opt.gap_ext >= 0 {
        opt.gap_ext
    } else {
        2
    };
    let params = |bw: i32| KswParams {
        match_: pmatch,
        mis: pmis,
        ambi: 1,
        q1: pgq,
        e1: pge,
        q2: pgq + 20,
        e2: 1,
        bw,
    };
    // Segment kernel dispatch: 0=KSW2 (2-piece affine), 1=WFA (scalar
    // wavefront), 2=WFA2 (AVX2 diagonal-vectorized wavefront). WFA/WFA2
    // fall back to KSW2 past their penalty caps.
    let seg_align = |qseg: &[u8], rseg: &[u8]| -> (i32, Vec<(u8, u32)>) {
        // Exact-match fast path (ADR-051): for identical segments the
        // global DP optimum is the all-match run, so returning it
        // directly is output-identical to every kernel below while
        // skipping O(len x band) DP on exact gaps/flanks (common for
        // self/similar-copy hits). Kernels untouched as fallback.
        if !qseg.is_empty() && qseg == rseg {
            return (
                pmatch * qseg.len() as i32,
                vec![(7u8, qseg.len() as u32)],
            );
        }
        if kernel == 2 && qseg.len() + rseg.len() <= 1200 {
            let wp = crate::wfa::WfaParams {
                match_: pmatch,
                mis: pmis,
                ambi: 1,
                q: pgq,
                e: pge,
            };
            let (sc, ops) = crate::wfa::align_global_wfa2(qseg, rseg, &wp);
            if sc != crate::wfa::NEG {
                return (sc, ops);
            }
        } else if kernel == 1 && qseg.len() + rseg.len() <= 1200 {
            let wp = crate::wfa::WfaParams {
                match_: pmatch,
                mis: pmis,
                ambi: 1,
                q: pgq,
                e: pge,
            };
            let (sc, ops) = crate::wfa::align_global_wfa(qseg, rseg, &wp);
            if sc != crate::wfa::NEG {
                return (sc, ops);
            }
        }
        let first_bw = seg_bw(qseg.len(), rseg.len());
        let (sc, ops) = align_global(qseg, rseg, &params(first_bw));
        if sc == crate::ksw2::NEG {
            // Band unreachable (net length drift > band cap): retry wider,
            // but cap the band by the same 8M-cell budget as seg_bw
            // (floored at the first-attempt band). The previous uncapped
            // retry (bw ~ min_len/16) allocated multi-GB thread-local
            // kernel scratch on long drifted segments -- x24 threads
            // that was ~175GB RSS. If the capped band cannot even reach
            // the end diagonal (or is no wider than the first attempt),
            // return NEG and let the caller's consumption check
            // soft-clip/drop the segment instead.
            let diff = (qseg.len() as i64 - rseg.len() as i64).abs();
            let want = diff
                + 64
                + ((qseg.len().min(rseg.len()) as i64) / 16).min(500);
            let rlen_i = rseg.len() as i64;
            let bw_by_cells = ((8_000_000 / (rlen_i + 1) - 1) / 2).max(0);
            let bw_cap = bw_by_cells.max(first_bw as i64);
            let bw2 = want.min(bw_cap);
            if bw2 <= first_bw as i64 || bw2 < diff {
                return (crate::ksw2::NEG, Vec::new());
            }
            return align_global(qseg, rseg, &params(bw2.min(i32::MAX as i64) as i32));
        }
        (sc, ops)
    };
    // Terminal-k-mer occurrence rows grouped by stored seq (located
    // once here, not per chain), for the probe. Built purely from the
    // terminal k-mer's own occurrence count (ADR-044): whenever it
    // exceeds occ_cap (the normal probe would skip it) its rows are
    // located up to a dedicated probe cap decoupled from -H, so a
    // conserved query terminus in a huge index cannot truncate hits.
    let probe_cap: i64 = occ_cap_hi.max(1 << 20);
    let probe_rows_hi: std::collections::HashMap<i64, Vec<(i64, i64)>> =
        if len >= SEED_K as i32 {
        let mut m: std::collections::HashMap<i64, Vec<(i64, i64)>> =
            std::collections::HashMap::new();
        if let Some((kk, ll)) =
            backward_search(f, seq, (len - SEED_K as i32) as usize, SEED_K)
        {
            let occ = ll - kk;
            if occ > occ_cap && occ <= probe_cap {
                let granted = if occ > 4096 {
                    budget.fair_extra()
                } else {
                    0
                };
                if granted > 0 {
                    // Parallel locate over row chunks (indexed merge keeps
                    // the sequential row order); sequential path below is
                    // preserved verbatim when no budget is granted.
                    let n_chunks = (granted + 1).min((occ / 1024).max(1) as usize);
                    let chunk_len = ((occ + n_chunks as i64 - 1) / n_chunks as i64).max(1);
                    let chunks: Vec<(i64, i64)> = (0..n_chunks)
                        .map(|i| {
                            let lo = kk + i as i64 * chunk_len;
                            (lo, (lo + chunk_len).min(ll))
                        })
                        .filter(|&(lo, hi)| lo < hi)
                        .collect();
                    let results: std::sync::Mutex<Vec<Option<Vec<(crate::fm_index::Pos, i64)>>>> =
                        std::sync::Mutex::new((0..chunks.len()).map(|_| None).collect());
                    std::thread::scope(|scope| {
                        for (ci, &(clo, chi)) in chunks.iter().enumerate() {
                            if ci == 0 {
                                continue; // main thread takes chunk 0 below
                            }
                            let results = &results;
                            scope.spawn(move || {
                                let rows =
                                    ssa::locate_rows(f, sa, clo, chi, chi - clo);
                                results.lock().unwrap()[ci] = Some(rows);
                            });
                        }
                        let rows = ssa::locate_rows(f, sa, chunks[0].0, chunks[0].1, chunks[0].1 - chunks[0].0);
                        results.lock().unwrap()[0] = Some(rows);
                    });
                    for rows in results.into_inner().unwrap().into_iter().flatten() {
                        for (pos, row) in rows {
                            m.entry(pos.sid).or_default().push((pos.pos, row));
                        }
                    }
                    budget.release(granted);
                } else {
                    for (pos, row) in ssa::locate_rows(f, sa, kk, ll, occ) {
                        m.entry(pos.sid).or_default().push((pos.pos, row));
                    }
                }
                for v in m.values_mut() {
                    v.sort_unstable();
                }
            }
        }
        m
    } else {
        std::collections::HashMap::new()
    };
    // Shared extraction cache for prescore + build_hit: one global
    // cache per batch via ThreadBudget (ADR-062/063).
    let extract_cache = &budget.extract_cache;
    let build_hit = |chain: &[Anchor], chain_score: i32| -> Option<SwHit> {
        let mut ops: Vec<(u8, u32)> = Vec::new();
        let mut rseq: Vec<u8> = Vec::new();
        let mut score: i32 = 0;
        let mut qoff0: i32 = 0;
        let mut q_cur: i32 = 0;
        let mut ref_start_on_seq: i64 = chain[0].spos;
        // Block boundaries for optional local trimming (--local-trim):
        // (ops_len, qpos, ref_pos, rseq_len, cum_score) at block edges.
        let mut bounds: Vec<(usize, i32, i64, i64, i32)> = Vec::new();
        if opt.local_trim {
            bounds.push((0, 0, ref_start_on_seq, 0, 0));
        }
        // Left segment: query prefix before the first anchor.
        let a0 = &chain[0];
        let row0 = a0.row;
        if a0.qstart > 0 {
            if opt.zdrop >= 0 {
                // Z-drop left extension: local DP on reversed tails.
                let rlen_left = (a0.spos.min(a0.qstart as i64 + 1000)).max(0) as usize;
                let t0 = std::time::Instant::now();
                let rseg_full = extract_cache.get(f, row0, rlen_left as i64);
                if prof {
                    add_t(&T_EXTRACT, t0);
                }
                if !rseg_full.is_empty() {
                    let qseg_full = &seq[0..a0.qstart as usize];
                    let rq: Vec<u8> = qseg_full.iter().rev().copied().collect();
                    let rr: Vec<u8> = rseg_full.iter().rev().copied().collect();
                    let t0 = std::time::Instant::now();
                    let (sc2, ops_rev, qc, rc) = crate::ksw2::align_extend_local(
                        &rq,
                        &rr,
                        &params(seg_bw(qseg_full.len(), rseg_full.len())),
                        opt.zdrop,
                    );
                    if prof {
                        add_t(&T_KERNEL, t0);
                        N_SEG.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    }
                    let (cqc, crc) = ops_consume(&ops_rev);
                    if cqc as usize == qc && crc as usize == rc {
                        score += sc2;
                        // Flip back to forward orientation: reverse order only
                        // (consuming reversed-query = consuming query, etc.).
                        for &(op, l) in ops_rev.iter().rev() {
                            push_op(&mut ops, op, l);
                        }
                        rseq.extend_from_slice(&rseg_full[rseg_full.len() - rc..]);
                        ref_start_on_seq = a0.spos - rc as i64;
                        qoff0 = a0.qstart - qc as i32;
                    } else {
                        // Kernel ops do not match its claimed consumption:
                        // soft-clip the left part instead of emitting an
                        // inconsistent hit.
                        qoff0 = a0.qstart;
                    }
                } else {
                    qoff0 = a0.qstart; // soft-clip the left part
                }
                q_cur = a0.qstart;
            } else {
                let rlen_left = (a0.spos.min(a0.qstart as i64)).max(0) as usize;
                let t0 = std::time::Instant::now();
                let rseg = extract_cache.get(f, row0, rlen_left as i64);
                if prof {
                    add_t(&T_EXTRACT, t0);
                }
                if !rseg.is_empty() {
                    let qseg = &seq[0..a0.qstart as usize];
                    let t0 = std::time::Instant::now();
                    let (sc, sops) = seg_align(qseg, &rseg);
                    if prof {
                        add_t(&T_KERNEL, t0);
                        N_SEG.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    }
                    let (cqc, crc) = ops_consume(&sops);
                    if cqc as usize == qseg.len() && crc as usize == rseg.len() {
                        score += sc;
                        for &(op, l) in &sops {
                            push_op(&mut ops, op, l);
                        }
                        rseq.extend_from_slice(&rseg);
                        ref_start_on_seq = a0.spos - rseg.len() as i64;
                    } else {
                        // ADR-066: global segment failed (band/drift):
                        // fall back to reversed-tail local extension
                        // (the -z machinery at a fixed 400 threshold)
                        // instead of soft-clipping the whole left tail.
                        let rq: Vec<u8> = qseg.iter().rev().copied().collect();
                        let rr: Vec<u8> = rseg.iter().rev().copied().collect();
                        let t0 = std::time::Instant::now();
                        let (sc2, ops_rev, qc, rc) = crate::ksw2::align_extend_local(
                            &rq,
                            &rr,
                            &params(seg_bw(qseg.len(), rseg.len())),
                            400,
                        );
                        if prof {
                            add_t(&T_KERNEL, t0);
                            N_SEG.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        }
                        let (cqc, crc) = ops_consume(&ops_rev);
                        if cqc as usize == qc && crc as usize == rc && qc > 0 {
                            score += sc2;
                            for &(op, l) in ops_rev.iter().rev() {
                                push_op(&mut ops, op, l);
                            }
                            rseq.extend_from_slice(&rseg[rseg.len() - rc..]);
                            ref_start_on_seq = a0.spos - rc as i64;
                            qoff0 = a0.qstart - qc as i32;
                        } else {
                            qoff0 = a0.qstart; // soft-clip the left part
                        }
                    }
                } else {
                    qoff0 = a0.qstart; // soft-clip the left part
                }
                q_cur = a0.qstart;
            }
        }
        if opt.local_trim {
            bounds[0].1 = qoff0;
            bounds[0].2 = ref_start_on_seq;
            bounds.push((ops.len(), q_cur, a0.spos, rseq.len() as i64, score));
        }
        // Segment salvage (ADR-063): track the current buildable
        // segment so a gap whose DP cannot consume within band
        // splits the hit (best segment wins) instead of dropping
        // the whole hit at the assembly invariant below. Disabled
        // under --local-trim, whose bounds assume cumulative ops.
        let seg_ops_start = 0usize;
        let seg_rseq_start = 0usize;
        let seg_score_start = 0i32;
        let mut seg_qoff0 = qoff0;
        let mut seg_ref_start = ref_start_on_seq;
        let mut best_snapshot: Option<(i32, Vec<(u8, u32)>, Vec<u8>, i32, i64, i32)> = None;
        // Anchors with inter-anchor DP gaps.
        let mut ref_cur: i64 = a0.spos;
        for a in chain.iter() {
            if a.qstart > q_cur || a.spos > ref_cur {
                // Gap segment ending at this anchor.
                let qgap = &seq[q_cur.max(0) as usize..a.qstart.max(q_cur) as usize];
                let rlen_gap = (a.spos - ref_cur).max(0) as usize;
                if !qgap.is_empty() || rlen_gap > 0 {
                    let row = a.row;
                    let t0 = std::time::Instant::now();
                    let rseg = extract_cache.get(f, row, rlen_gap as i64);
                    if prof {
                        add_t(&T_EXTRACT, t0);
                    }
                    let t0 = std::time::Instant::now();
                    let (sc, sops) = seg_align(qgap, &rseg);
                    if prof {
                        add_t(&T_KERNEL, t0);
                        N_SEG.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    }
                    let (cqc, crc) = ops_consume(&sops);
                    if cqc as usize == qgap.len() && crc as usize == rseg.len() {
                        score += sc;
                        for &(op, l) in &sops {
                            push_op(&mut ops, op, l);
                        }
                        rseq.extend_from_slice(&rseg);
                    } else if !opt.local_trim {
                        // Gap DP failed to consume within band:
                        // snapshot the buildable segment so far and
                        // restart a new segment at this anchor.
                        let seg_score = score - seg_score_start;
                        if best_snapshot
                            .as_ref()
                            .map_or(true, |(bs, _, _, _, _, _)| seg_score > *bs)
                        {
                            best_snapshot = Some((
                                seg_score,
                                ops[seg_ops_start..].to_vec(),
                                rseq[seg_rseq_start..].to_vec(),
                                seg_qoff0,
                                seg_ref_start,
                                q_cur,
                            ));
                        }
                        ops.truncate(seg_ops_start);
                        rseq.truncate(seg_rseq_start);
                        score = seg_score_start;
                        qoff0 = a.qstart.max(q_cur);
                        ref_start_on_seq = a.spos.max(ref_cur);
                        seg_qoff0 = qoff0;
                        seg_ref_start = ref_start_on_seq;
                    }
                    // Cursors only move forward: an anchor may overlap the
                    // previous one on one axis while advancing on the other
                    // (indel drift between anchors), so assignment here
                    // would rewind the lagging cursor and double-count the
                    // overlapped query/ref bases in the ops.
                    ref_cur = ref_cur.max(a.spos);
                    q_cur = q_cur.max(a.qstart);
                }
            }
            // Anchor exact-match span (trimmed against cursors on overlap).
            let aq = a.qstart.max(q_cur);
            let ar = a.spos.max(ref_cur);
            let l = (a.qend - aq).min((a.spos + a.len() as i64 - ar) as i32);
            if l > 0 {
                push_op(&mut ops, 7, l as u32);
                rseq.extend_from_slice(&seq[aq as usize..(aq + l) as usize]);
                score += pmatch * l;
                q_cur = aq + l;
                ref_cur = ar + l as i64;
            }
            if opt.local_trim {
                bounds.push((ops.len(), q_cur, ref_cur, rseq.len() as i64, score));
            }
        }
        let (roff_before_right, rpos_before_right) = (rseq.len() as i64, ref_cur);
        // Right-end extension: probe the read's last k-mer; if it occurs on
        // the chain's stored sequence at the expected continuation, extract
        // the ref tail and DP-align the remaining query tail.
        if opt.zdrop >= 0 && q_cur < len {
            // Z-drop right extension from the last anchor end.
            let last = &chain[chain.len() - 1];
            let skip = (ref_cur - last.spos).max(0) as usize;
            let take_max = ((len - q_cur) as usize).min(5000);
            let t0 = std::time::Instant::now();
            let rseg = forward_extract(f, last.row, skip, take_max);
            if prof {
                add_t(&T_EXTRACT, t0);
            }
            if !rseg.is_empty() {
                let qseg = &seq[q_cur as usize..q_cur as usize + take_max];
                let t0 = std::time::Instant::now();
                let (sc2, sops, qc, rc) = crate::ksw2::align_extend_local(
                    qseg,
                    &rseg,
                    &params(seg_bw(qseg.len(), rseg.len())),
                    opt.zdrop,
                );
                if prof {
                    add_t(&T_KERNEL, t0);
                    N_SEG.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
                let (cqc, crc) = ops_consume(&sops);
                if cqc as usize == qc && crc as usize == rc {
                    score += sc2;
                    for &(op, l) in &sops {
                        push_op(&mut ops, op, l);
                    }
                    rseq.extend_from_slice(&rseg[..rc]);
                    q_cur += qc as i32;
                }
            }
        } else if q_cur < len && (len - q_cur) >= SEED_K as i32 {
            // High-occurrence mode: the terminal k-mer's occurrence count
            // exceeds occ_cap, so the search-based probe below would skip
            // it and truncate every hit. Look up the terminal k-mer row
            // for this chain's stored seq at the expected continuation
            // locus in the precomputed map instead.
            let p_end = (len - SEED_K as i32) as usize;
            let mut probed = false;
            if hi_occ_mode || !probe_rows_hi.is_empty() {
                if let Some(v) = probe_rows_hi.get(&chain[0].sid) {
                    let q_tail = (len - q_cur) as i64;
                    let expected = ref_cur + q_tail - SEED_K as i64;
                    let idx = v.partition_point(|&(p, _)| p < expected);
                    let mut chosen: Option<(i64, i64)> = None;
                    if idx > 0 {
                        chosen = Some(v[idx - 1]);
                    }
                    if idx < v.len() {
                        let c = v[idx];
                        if chosen.map_or(true, |(p0, _)| (c.0 - expected).abs() < (p0 - expected).abs()) {
                            chosen = Some(c);
                        }
                    }
                    if let Some((ppos, row)) = chosen {
                        if (ppos - expected).abs() <= 500 {
                            let mut rseg =
                                (*extract_cache.get(f, row, (ppos - ref_cur).max(0))).clone();
                            rseg.extend_from_slice(&seq[p_end..p_end + SEED_K]);
                            let qseg = &seq[q_cur as usize..];
                            let t0 = std::time::Instant::now();
                            let (sc, sops) = seg_align(qseg, &rseg);
                            if prof {
                                add_t(&T_KERNEL, t0);
                            }
                            let (cqc, crc) = ops_consume(&sops);
                            if cqc as usize == qseg.len() && crc as usize == rseg.len() {
                                score += sc;
                                for &(op, l) in &sops {
                                    push_op(&mut ops, op, l);
                                }
                                rseq.extend_from_slice(&rseg);
                                q_cur = len;
                                probed = true;
                            }
                        }
                    }
                }
            }
            if !probed {
                if let Some((kk, ll)) = backward_search(f, seq, p_end, SEED_K) {
                if ll - kk <= occ_cap {
                    for (pos, row) in ssa::locate_rows(f, sa, kk, ll, occ_cap) {
                        if pos.sid == chain[0].sid {
                            let ref_ext_len = pos.pos + SEED_K as i64 - ref_cur;
                            let q_ext_len = (len - q_cur) as i64;
                            if ref_ext_len > 0 && (ref_ext_len - q_ext_len).abs() <= 500 {
                                let mut rseg = (*extract_cache.get(f, row, (pos.pos - ref_cur).max(0))).clone();
                                rseg.extend_from_slice(&seq[p_end..p_end + SEED_K]);
                                let qseg = &seq[q_cur as usize..];
                                let t0 = std::time::Instant::now();
                                let (sc, sops) = seg_align(qseg, &rseg);
                                if prof {
                                    add_t(&T_KERNEL, t0);
                                }
                                let (cqc, crc) = ops_consume(&sops);
                                if cqc as usize == qseg.len() && crc as usize == rseg.len() {
                                    score += sc;
                                    for &(op, l) in &sops {
                                        push_op(&mut ops, op, l);
                                    }
                                    rseq.extend_from_slice(&rseg);
                                    q_cur = len;
                                    break;
                                }
                            }
                        }
                    }
                }
                }
            }
            if !probed && q_cur < len {
                // ADR-066: no exact terminal-kmer probe locus (the
                // norm at low identity): forward local extension
                // from the last anchor instead of soft-clipping tail.
                let last = &chain[chain.len() - 1];
                let skip = (ref_cur - last.spos).max(0) as usize;
                let take_max = ((len - q_cur) as usize).min(10000);
                let t0 = std::time::Instant::now();
                let rseg = forward_extract(f, last.row, skip, take_max);
                if prof {
                    add_t(&T_EXTRACT, t0);
                }
                if !rseg.is_empty() {
                    let qseg = &seq[q_cur as usize..q_cur as usize + take_max];
                    let t0 = std::time::Instant::now();
                    let (sc2, sops, qc, rc) = crate::ksw2::align_extend_local(
                        qseg,
                        &rseg,
                        &params(seg_bw(qseg.len(), rseg.len())),
                        400,
                    );
                    if prof {
                        add_t(&T_KERNEL, t0);
                        N_SEG.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    }
                    let (cqc, crc) = ops_consume(&sops);
                    if cqc as usize == qc && crc as usize == rc && qc > 0 {
                        score += sc2;
                        for &(op, l) in &sops {
                            push_op(&mut ops, op, l);
                        }
                        rseq.extend_from_slice(&rseg[..rc]);
                        q_cur += qc as i32;
                    }
                }
            }
        }
        if opt.local_trim {
            bounds.push((
                ops.len(),
                q_cur,
                rpos_before_right + (rseq.len() as i64 - roff_before_right),
                rseq.len() as i64,
                score,
            ));
            // Local conversion: keep only the max-scoring contiguous
            // block range that includes at least one anchor block
            // (blocks: 0=left, 1..=n=anchors, n+1=right tail). Weak
            // ends are trimmed; weak middles flanked by strong blocks
            // stay, as in true local alignment. Candidates: full
            // range, Kadane over left+anchors, anchors+right, and
            // anchors only (any valid range is covered by one).
            let n_ab = chain.len();
            let total_blocks = bounds.len() - 1;
            let cum = |bi: usize| bounds[bi].4;
            let kadane = |blo: usize, bhi: usize| -> (usize, usize, i32) {
                let (mut best_s, mut best_e, mut best_sum) =
                    (blo, blo + 1, cum(blo + 1) - cum(blo));
                let (mut cur_s, mut cur_sum) = (blo, best_sum);
                for b in blo + 1..bhi {
                    let bs = cum(b + 1) - cum(b);
                    if cur_sum < 0 {
                        cur_s = b;
                        cur_sum = bs;
                    } else {
                        cur_sum += bs;
                    }
                    if cur_sum > best_sum
                        || (cur_sum == best_sum && (b + 1 - cur_s) > (best_e - best_s))
                    {
                        best_s = cur_s;
                        best_e = b + 1;
                        best_sum = cur_sum;
                    }
                }
                (best_s, best_e, best_sum)
            };
            let mut best_range = (0usize, total_blocks, cum(total_blocks) - cum(0));
            for cand in [
                kadane(0, n_ab + 1),
                kadane(1, total_blocks),
                kadane(1, n_ab + 1),
            ] {
                let better = cand.2 > best_range.2
                    || (cand.2 == best_range.2
                        && (cand.1 - cand.0) > (best_range.1 - best_range.0));
                if better {
                    best_range = cand;
                }
            }
            let (bs, be) = (best_range.0, best_range.1);
            if bs != 0 || be != total_blocks {
                let (op_s, op_e) = (bounds[bs].0, bounds[be].0);
                let (ro_s, ro_e) = (bounds[bs].3 as usize, bounds[be].3 as usize);
                ops.drain(..op_s);
                ops.truncate(op_e - op_s);
                rseq.drain(..ro_s);
                rseq.truncate(ro_e - ro_s);
                score = bounds[be].4 - bounds[bs].4;
                qoff0 = bounds[bs].1;
                q_cur = bounds[be].1;
                ref_start_on_seq = bounds[bs].2;
            }
        }
        // Segment salvage choice (ADR-063): if a gap failure split
        // the hit, keep the highest-scoring buildable segment.
        if let Some((bs, bops, brseq, bqoff, bref, bqend)) = best_snapshot.take() {
            let cur_seg_score = score - seg_score_start;
            if bs > cur_seg_score {
                ops = bops;
                rseq = brseq;
                score = bs;
                qoff0 = bqoff;
                ref_start_on_seq = bref;
                q_cur = bqend;
            } else {
                ops.drain(..seg_ops_start);
                rseq.drain(..seg_rseq_start);
                score = cur_seg_score;
                qoff0 = seg_qoff0;
                ref_start_on_seq = seg_ref_start;
            }
        }
        // Accept on DP score, or on strong colinear chain evidence alone
        // (minimap2-style): at ~65% identity the global DP score under
        // match2/mis4 is negative although the chained alignment is real.
        if score < opt.min_sc && chain_score < 40 {
            return None;
        }
        let mut hit = SwHit::default();
        hit.score = score;
        hit.qlen = q_cur - qoff0;
        hit.rlen = rseq.len() as i32;
        hit.qoff = vec![qoff0];
        hit.n_qoff = 1;
        hit.lo = chain[chain.len() - 1].lo;
        hit.hi = chain[chain.len() - 1].hi;
        hit.cigar = ops.iter().map(|&(op, l)| (l << 4) | op as u32).collect();
        hit.n_cigar = hit.cigar.len() as i32;
        // Assembly invariant: ops must consume exactly the hit query span
        // and exactly rseq, starting at qoff0 within the query. A segment
        // kernel that failed to consume its segment (or any residual
        // accounting bug) breaks it; drop this hit rather than panicking
        // in build_cs and losing the whole run.
        let (qc_ops, rc_ops) = ops_consume(&ops);
        if qoff0 < 0
            || qc_ops != hit.qlen as i64
            || rc_ops != rseq.len() as i64
            || qoff0 as i64 + qc_ops > seq.len() as i64
        {
            if std::env::var_os("SW2_DEBUG_ASSERT").is_some() {
                eprintln!(
                    "INCONSISTENT ops_q={qc_ops} hit_qlen={} ops_r={rc_ops} rseq={} qoff0={qoff0} seqlen={}",
                    hit.qlen,
                    rseq.len(),
                    seq.len()
                );
            }
            return None;
        }
        hit.rseq = Some(rseq);
        hit.cs = build_cs(&hit, seq);
        hit.cs_len = hit.cs.len() as i32;
        if opt.flag & SWF_KEEP_RS == 0 {
            hit.rseq = None;
        }
        for k in 0..hit.n_cigar as usize {
            let op = hit.cigar[k] & 0xf;
            let l = (hit.cigar[k] >> 4) as i32;
            hit.blen += l;
            if op == 7 {
                hit.mlen += l;
            }
        }
        hit.pos = vec![Pos {
            sid: chain[0].sid,
            pos: ref_start_on_seq,
        }];
        hit.n_pos = 1;
        hit.located = true;
        Some(hit)
    };
    // Multi-chain hits: iterative per-seq chaining above, score-ordered,
    // fork-style dedup (query overlap > 1/2 of min qlen + shared stored
    // seq), -p caps total hits (each hit carries one position here).
    let mut cand = all_chains(&anchors, 10);
    cand.sort_by_key(|(sc, _)| std::cmp::Reverse(*sc));
    // High-occurrence hits legitimately have hundreds of exact copies;
    // the usual 200-chain candidate cap would silently drop most (and
    // possibly the reported) copies, so widen it on that path only.
    cand.truncate(if hi_occ_mode { 2000 } else { 200 });
    if heuristic && cand.len() > 1 {
        // BLAST-style heuristic stage (sw2_h/sw3_h/sw4_h only): score
        // each candidate by ungapped X-drop HSP extension, rank
        // descending (ties: chain score, then candidate order), and
        // DP-build only the top N. N derives from the output cap:
        // max(64, 8*max_pos) when -p is set, else 250. When the pool
        // fits within N this is a no-op (identical to sw2-sw4).
        let n_dp = if opt.top_n_dp > 0 {
            (opt.top_n_dp as usize).min(cand.len())
        } else if opt.top_n_dp == 0 {
            cand.len()
        } else if max_pos > 0 {
            ((max_pos as usize).saturating_mul(8)).max(64).min(cand.len())
        } else {
            cand.len().min(250)
        };
        // (ADR-066 n_dp boost for weak chains was reverted during
        // validation: it slowed exact-copy cases ~2x without
        // changing top hits; combined HSP+chain ranking below
        // addresses the noisy-ranking concern instead.)
        if n_dp < cand.len() || opt.hsp_threshold >= 0 {
            // ADR-062 prescore shortlist: when no -T cutoff is set,
            // only prescore the top `pool_len` candidates by chain
            // score (cand is already sorted by chain desc). Prescoring
            // extracts every candidate's ref gaps via LF walks, so
            // prescoring a 2000-candidate hi-occ pool to keep 64 DP
            // builds dominated _h runtime on repetitive indexes.
            // With -T set, prescore the full pool so the cutoff
            // semantics are preserved exactly.
            let pool_len = if opt.hsp_threshold >= 0 {
                cand.len()
            } else {
                (n_dp.saturating_mul(4)).max(256).min(cand.len())
            };
            let granted_h = if cand.len() >= 8 {
                budget.fair_extra()
            } else {
                0
            };
            let extract_cache_ref = &extract_cache;
            let scores = parallel_map_indexed(pool_len, granted_h + 1, |ci| {
                ungapped_hsp_score(&cand[ci].1, f, seq, pmatch, pmis, extract_cache_ref)
            });
            budget.release(granted_h);
            let mut ranked: Vec<(usize, i32, i32)> = scores
                .iter()
                .enumerate()
                .map(|(ci, &hs)| (ci, cand[ci].0, hs))
                .collect();
            // ADR-066: rank by HSP+chain combined (HSP alone is
            // noisy at low identity where X-drop truncates scores).
            ranked.sort_by(|a, b| {
                (b.2 as i64 + b.1 as i64)
                    .cmp(&(a.2 as i64 + a.1 as i64))
                    .then(b.2.cmp(&a.2))
                    .then(a.0.cmp(&b.0))
            });
            if opt.hsp_threshold >= 0 {
                // BLAST-style HSP cutoff: never DP a candidate whose
                // ungapped HSP score is below the threshold (ADR-055).
                // Unset (-1) skips this filter, preserving the prior
                // heuristic behavior exactly.
                ranked.retain(|&(_, _, hs)| hs as i64 >= opt.hsp_threshold);
            }
            ranked.truncate(n_dp);
            let old_cand = std::mem::take(&mut cand);
            cand = ranked.iter().map(|&(ci, _, _)| old_cand[ci].clone()).collect();
        }
    }
    // Build hits for every truncated candidate. Extra workers are
    // drawn from the shared thread budget (granted = 0 keeps the
    // sequential code below verbatim); results are merged in
    // candidate order, so the stable score sort below sees identical
    // input to the sequential path.
    let granted = if cand.len() >= 8 {
        budget.fair_extra()
    } else {
        0
    };
    let mut hits: Vec<SwHit> = if granted > 0 && cand.len() > 1 {
        // Streaming parallel build: workers send finished hits over a
        // bounded channel to a collector that maintains the deduped,
        // score-ordered kept set incrementally (priority = (-score,
        // cand_idx), exactly the order the sequential sort+dedup below
        // uses). Retained hits are therefore bounded by the output cap
        // plus in-flight builds, instead of every built candidate's
        // rseq/cs being held until dedup. The sort+dedup below then
        // runs unchanged (idempotent) on the streamed kept set.
        let n_threads = (granted + 1).min(cand.len());
        let hard_cap: usize = if hi_occ_mode { 2000 } else { 1000 };
        let cap_out: usize = if max_pos > 0 {
            (max_pos as usize).min(hard_cap)
        } else {
            hard_cap
        };
        let dup_pair = |a: &SwHit, b: &SwHit| -> bool {
            if a.pos.is_empty() || b.pos.is_empty() {
                return false;
            }
            let (qs, qe) = (b.qoff[0], b.qoff[0] + b.qlen);
            let (es, ee) = (a.qoff[0], a.qoff[0] + a.qlen);
            let ov = (qe.min(ee) - qs.max(es)).max(0);
            ov as f64 > 0.5 * (b.qlen.min(a.qlen) as f64)
                && (b.pos[0].sid >> 1) == (a.pos[0].sid >> 1)
        };
        // Lazy early-stop (only when -p caps output): once the kept
        // set is full and enough candidates have been built, workers
        // stop claiming new ones when no remaining candidate's chain
        // score (x2 safety factor x pmatch) can beat the weakest kept
        // DP score. Bounds builds for -p1/-Q0-style runs instead of
        // building the whole 2000-candidate pool to keep one hit.
        let lazy_stop = max_pos > 0;
        // ADR-061: cap the lazy-stop sample floor at 256 builds for
        // large -p (kept.len() >= cap_out already implies at least
        // cap_out hits received); otherwise -p1000 forced 4000
        // builds before the stop could ever fire.
        let min_builds: usize = if cap_out > 128 {
            256
        } else {
            (4 * cap_out).max(64)
        };
        let suffix_max: Vec<i32> = if lazy_stop {
            let mut v = vec![0i32; cand.len() + 1];
            for i in (0..cand.len()).rev() {
                v[i] = v[i + 1].max(cand[i].0);
            }
            v
        } else {
            Vec::new()
        };
        let stop_flag = std::sync::atomic::AtomicBool::new(false);
        let counter = std::sync::atomic::AtomicUsize::new(0);
        let (tx, rx) =
            std::sync::mpsc::sync_channel::<(usize, Option<SwHit>)>(2 * n_threads);
        let streamed = std::thread::scope(|scope| {
            for _ in 0..n_threads {
                let tx = tx.clone();
                let counter = &counter;
                let cand = &cand;
                let build_hit = &build_hit;
                let stop_flag = &stop_flag;
                scope.spawn(move || loop {
                    if stop_flag.load(std::sync::atomic::Ordering::Relaxed) {
                        break;
                    }
                    let i = counter.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if i >= cand.len() {
                        break;
                    }
                    if stop_flag.load(std::sync::atomic::Ordering::Relaxed) {
                        break;
                    }
                    let r = build_hit(&cand[i].1, cand[i].0);
                    if tx.send((i, r)).is_err() {
                        break;
                    }
                });
            }
            drop(tx);
            let mut kept: Vec<(usize, SwHit)> = Vec::new();
            let mut received: usize = 0;
            while let Ok((idx, opt_hit)) = rx.recv() {
                let Some(hit) = opt_hit else { continue };
                received += 1;
                let blocked = kept.iter().any(|(ei, eh)| {
                    (eh.score > hit.score || (eh.score == hit.score && *ei < idx))
                        && dup_pair(eh, &hit)
                });
                if blocked {
                    continue;
                }
                kept.retain(|(ei, eh)| {
                    !((hit.score > eh.score || (hit.score == eh.score && idx < *ei))
                        && dup_pair(&hit, eh))
                });
                let pos = kept
                    .iter()
                    .position(|(ei, eh)| {
                        eh.score < hit.score || (eh.score == hit.score && *ei > idx)
                    })
                    .unwrap_or(kept.len());
                kept.insert(pos, (idx, hit));
                kept.truncate(cap_out);
                if lazy_stop && kept.len() >= cap_out && received >= min_builds {
                    let next_idx = counter.load(std::sync::atomic::Ordering::Relaxed).min(cand.len());
                    let weakest = kept.last().map(|(_, h)| h.score).unwrap_or(0);
                    if (suffix_max[next_idx] as i64) * 2 * (pmatch as i64) <= weakest as i64 {
                        stop_flag.store(true, std::sync::atomic::Ordering::Relaxed);
                    }
                }
            }
            kept.into_iter().map(|(_, h)| h).collect::<Vec<SwHit>>()
        });
        budget.release(granted);
        streamed
    } else {
        cand.iter()
            .filter_map(|(csc, ch)| build_hit(ch, *csc))
            .collect()
    };
    hits.sort_by_key(|h| std::cmp::Reverse(h.score));
    let mut kept: Vec<SwHit> = Vec::new();
    for h in hits {
        if max_pos > 0 && kept.len() >= max_pos as usize {
            break;
        }
        if kept.len() >= if hi_occ_mode { 2000 } else { 1000 } {
            break;
        }
        let qs = h.qoff[0];
        let qe = qs + h.qlen;
        let dup = kept.iter().any(|e| {
            let es = e.qoff[0];
            let ee = es + e.qlen;
            let ov = (qe.min(ee) - qs.max(es)).max(0);
            ov as f64 > 0.5 * (h.qlen.min(e.qlen) as f64)
                && !h.pos.is_empty()
                && !e.pos.is_empty()
                && (h.pos[0].sid >> 1) == (e.pos[0].sid >> 1)
        });
        if !dup {
            kept.push(h);
        }
    }
    rst.n = kept.len() as i32;
    rst.a = kept;
    rst

}
