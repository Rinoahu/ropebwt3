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
fn best_chain(anchors: &[Anchor]) -> (i32, Vec<usize>) {
    let n = anchors.len();
    if n == 0 {
        return (0, Vec::new());
    }
    let mut f = vec![0i32; n];
    let mut pred: Vec<i64> = vec![-1; n];
    let mut best_i = 0usize;
    for i in 0..n {
        let a = &anchors[i];
        let mut best = a.len();
        let mut bp: i64 = -1;
        let lo = i.saturating_sub(64);
        for j in (lo..i).rev() {
            let b = &anchors[j];
            let dr_end = (a.spos + a.len() as i64) - (b.spos + b.len() as i64);
            let dq_end = a.qend as i64 - b.qend as i64;
            if dr_end <= 0 || dq_end <= 0 {
                continue;
            }
            let dd = (a.diagonal() - b.diagonal()).abs();
            if dd > 500 {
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

/// Best chain over all stored sequences among `anchors` (sorted/deduped copy).
fn best_chain_overall(anchors_in: &[Anchor]) -> (i32, Vec<Anchor>) {
    let mut anchors: Vec<Anchor> = anchors_in.to_vec();
    anchors.sort_by_key(|a| (a.sid, a.spos, a.qstart));
    anchors.dedup_by(|a, b| a.sid == b.sid && a.spos == b.spos && a.qstart == b.qstart);
    let mut best: (i32, Vec<Anchor>) = (0, Vec::new());
    let mut start = 0usize;
    while start < anchors.len() {
        let mut end = start + 1;
        while end < anchors.len() && anchors[end].sid == anchors[start].sid {
            end += 1;
        }
        let (sc, idxs) = best_chain(&anchors[start..end]);
        if sc > best.0 {
            best = (
                sc,
                idxs.iter().map(|&i| anchors[start + i].clone()).collect(),
            );
        }
        start = end;
    }
    best
}

/// All chains found by iterative best-chain extraction per stored
/// sequence (up to `max_per_sid` disjoint chains per seq), as
/// (chain_score, anchors) pairs.
fn all_chains(anchors_in: &[Anchor], max_per_sid: usize) -> Vec<(i32, Vec<Anchor>)> {
    let mut anchors: Vec<Anchor> = anchors_in.to_vec();
    anchors.sort_by_key(|a| (a.sid, a.spos, a.qstart));
    anchors.dedup_by(|a, b| a.sid == b.sid && a.spos == b.spos && a.qstart == b.qstart);
    let mut out: Vec<(i32, Vec<Anchor>)> = Vec::new();
    let mut start = 0usize;
    while start < anchors.len() {
        let mut end = start + 1;
        while end < anchors.len() && anchors[end].sid == anchors[start].sid {
            end += 1;
        }
        let mut rem: Vec<Anchor> = anchors[start..end].to_vec();
        for _ in 0..max_per_sid {
            if rem.is_empty() {
                break;
            }
            let (sc, idxs) = best_chain(&rem);
            if sc < 40 {
                break;
            }
            let chain: Vec<Anchor> = idxs.iter().map(|&i| rem[i].clone()).collect();
            out.push((sc, chain));
            let used: std::collections::HashSet<usize> = idxs.iter().copied().collect();
            rem = rem
                .iter()
                .enumerate()
                .filter(|(i, _)| !used.contains(i))
                .map(|(_, a)| a.clone())
                .collect();
        }
        start = end;
    }
    out
}

pub fn align(
    opt: &SwOpt,
    f: &Fmi,
    len: i32,
    seq: &[u8],
    min_len: i64,
    max_pos: i32,
    kernel: u8,
) -> SwRst {
    let mut rst = SwRst::default();
    let Some(sa) = f.ssa.as_deref() else {
        return rst;
    };
    let prof = prof_on();
    let occ_cap: i64 = if max_pos > 0 { max_pos as i64 } else { 256 };
    let t0 = std::time::Instant::now();
    // Fast path: hash-subsampled minimizers (1/16, then 1/8, 1/4),
    // backward-searched in the FM-index. Falls back to SMEM TG seeding for
    // reads where sparse seeds do not anchor (short/high-error reads).
    // Seed k-mer size: -k if explicitly set (legacy end_len semantics do
    // not apply to seed-chain aligners), else minimap2-style default 15.
    let seed_k: usize = if opt.k_set {
        (opt.end_len.max(5) as usize).min(31)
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
    if prof {
        N_SEED.fetch_add(sketched.len() as u64, std::sync::atomic::Ordering::Relaxed);
    }
    let mut anchors: Vec<Anchor> = Vec::new();
    let mut best: (i32, Vec<Anchor>) = (0, Vec::new());
    let mut abstain = false;
    let mut searched_cnt: usize = 0;
    // Nested density levels (1/64..1/1 of minimizers): each level only
    // searches positions not already searched at sparser levels.
    let masks = [63u64, 31, 15, 7, 3, 0];
    for (li, &mask) in masks.iter().enumerate() {
        for &(p, key) in &sketched {
            if key & mask != 0 {
                continue;
            }
            if li > 0 && key & masks[li - 1] == 0 {
                continue; // already searched at a sparser level
            }
            searched_cnt += 1;
            let Some((kk, ll)) = backward_search(f, seq, p, seed_k) else {
                continue;
            };
            let occ = ll - kk;
            if occ <= 0 || occ > occ_cap {
                continue;
            }
            for (pos, row) in ssa::locate_rows(f, sa, kk, ll, occ_cap) {
                anchors.push(Anchor {
                    sid: pos.sid,
                    spos: pos.pos,
                    qstart: p as i32,
                    qend: (p + seed_k) as i32,
                    lo: kk,
                    hi: ll,
                    row,
                });
            }
        }
        if anchors.len() >= 4 {
            let tc = std::time::Instant::now();
            let (sc, chain) = best_chain_overall(&anchors);
            if prof {
                add_t(&T_CHAIN, tc);
            }
            if sc >= 40 && searched_cnt >= 64 {
                // Require a minimum searched-seed pool before accepting:
                // for short reads the sparsest level searches only a
                // handful of seeds, yielding anchors on few loci only.
                best = (sc, chain);
                break;
            }
        }
        // Abstention gate: long reads gate after the 1/32 level, shorter
        // reads at quarter density. Threshold scales with expected random
        // bin occupancy so long reads on small references still abstain.
        let gate_now = (len > 200_000 && mask == 31) || (len <= 200_000 && mask == 3);
        if gate_now && len > 5000 {
            let nbins = (f.acc[6] / 1000).max(1) as f64;
            let lam = anchors.len() as f64 / nbins;
            let thresh = (3.0f64).max((lam + 6.0 * (lam + 1.0).sqrt()).ceil()) as usize;
            if max_diag_bin(&anchors) < thresh {
                abstain = true;
                N_ABSTAIN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                break;
            }
        }
    }
    if best.0 < 40 && !abstain {
        // SMEM fallback with short MEMs: rescues anchors at identities
        // where 15-mer minimizers vanish (~65% identity over kb-scale).
        // Independent of -k: -k governs only the primary minimizer
        // seeding pass; fallbacks keep their own fixed parameters.
        let smem_min: i64 = min_len.clamp(5, 11);
        let mems = smem_tg(f, len as i64, seq, 1, smem_min);
        let mut anchors2: Vec<Anchor> = Vec::new();
        for m in &mems {
            if m.size <= 0 || m.size > occ_cap {
                continue;
            }
            let qs = (m.info >> 32) as i32;
            let qe = m.info as i32;
            if qe <= qs {
                continue;
            }
            for (pos, row) in ssa::locate_rows(f, sa, m.x[0], m.x[0] + m.size, occ_cap) {
                anchors2.push(Anchor {
                    sid: pos.sid,
                    spos: pos.pos,
                    qstart: qs,
                    qend: qe,
                    lo: m.x[0],
                    hi: m.x[0] + m.size,
                    row,
                });
            }
        }
        let tc = std::time::Instant::now();
        let (sc2, chain2) = best_chain_overall(&anchors2);
        if prof {
            add_t(&T_CHAIN, tc);
        }
        if sc2 > best.0 {
            best = (sc2, chain2);
            anchors = anchors2;
        }
    }
    if best.0 < 40 && !abstain {
        // k=11 minimizer retry (BLASTN-word-size seeding): at ~65% identity
        // exact 15-mers are too rare, 11-mers are not.
        let sketched11 = minimizer_positions(seq, 11, 4);
        let mut anchors11: Vec<Anchor> = Vec::new();
        let masks11 = [31u64, 15, 7, 3, 0];
        let mut accepted = false;
        for (li, &mask) in masks11.iter().enumerate() {
            for &(p, key) in &sketched11 {
                if key & mask != 0 {
                    continue;
                }
                if li > 0 && key & masks11[li - 1] == 0 {
                    continue;
                }
                let Some((kk, ll)) = backward_search(f, seq, p, 11) else {
                    continue;
                };
                let occ = ll - kk;
                if occ <= 0 || occ > occ_cap {
                    continue;
                }
                for (pos, row) in ssa::locate_rows(f, sa, kk, ll, occ_cap) {
                    anchors11.push(Anchor {
                        sid: pos.sid,
                        spos: pos.pos,
                        qstart: p as i32,
                        qend: (p + 11) as i32,
                        lo: kk,
                        hi: ll,
                        row,
                    });
                }
            }
            if anchors11.len() >= 4 {
                let tc = std::time::Instant::now();
                let (sc, chain) = best_chain_overall(&anchors11);
                if prof {
                    add_t(&T_CHAIN, tc);
                }
                if sc >= 40 {
                    if sc > best.0 {
                        best = (sc, chain);
                        anchors = std::mem::take(&mut anchors11);
                    }
                    accepted = true;
                    break;
                }
            }
        }
        if !accepted && best.0 < 40 {
            let (sc, chain) = best_chain_overall(&anchors11);
            if sc > best.0 {
                best = (sc, chain);
                anchors = anchors11;
            }
        }
    }
    if prof {
        add_t(&T_SMEN, t0);
        N_ANCHOR.fetch_add(anchors.len() as u64, std::sync::atomic::Ordering::Relaxed);
    }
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
        let (sc, ops) = align_global(qseg, rseg, &params(seg_bw(qseg.len(), rseg.len())));
        if sc == crate::ksw2::NEG {
            // Band unreachable (net length drift > band cap): retry wide.
            let bw2 = (qseg.len() as i32 - rseg.len() as i32).abs()
                + 64
                + (qseg.len().min(rseg.len()) as i32) / 16;
            return align_global(qseg, rseg, &params(bw2));
        }
        (sc, ops)
    };
    let build_hit = |chain: &[Anchor], chain_score: i32| -> Option<SwHit> {
        let mut ops: Vec<(u8, u32)> = Vec::new();
        let mut rseq: Vec<u8> = Vec::new();
        let mut score: i32 = 0;
        let mut qoff0: i32 = 0;
        let mut q_cur: i32 = 0;
        let mut ref_start_on_seq: i64 = chain[0].spos;
        // Left segment: query prefix before the first anchor.
        let a0 = &chain[0];
        let row0 = a0.row;
        if a0.qstart > 0 {
            if opt.zdrop >= 0 {
                // Z-drop left extension: local DP on reversed tails.
                let rlen_left = (a0.spos.min(a0.qstart as i64 + 1000)).max(0) as usize;
                let t0 = std::time::Instant::now();
                let rseg_full = backward_extract(f, row0, rlen_left as i64);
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
                let rseg = backward_extract(f, row0, rlen_left as i64);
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
                        // Segment kernel failed to consume the segment
                        // (e.g. unreachable band): soft-clip the left part.
                        qoff0 = a0.qstart;
                    }
                } else {
                    qoff0 = a0.qstart; // soft-clip the left part
                }
                q_cur = a0.qstart;
            }
        }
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
                    let rseg = backward_extract(f, row, rlen_gap as i64);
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
        }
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
            let p_end = (len - SEED_K as i32) as usize;
            if let Some((kk, ll)) = backward_search(f, seq, p_end, SEED_K) {
                if ll - kk <= occ_cap {
                    for (pos, row) in ssa::locate_rows(f, sa, kk, ll, occ_cap) {
                        if pos.sid == chain[0].sid {
                            let ref_ext_len = pos.pos + SEED_K as i64 - ref_cur;
                            let q_ext_len = (len - q_cur) as i64;
                            if ref_ext_len > 0 && (ref_ext_len - q_ext_len).abs() <= 500 {
                                let mut rseg = backward_extract(f, row, (pos.pos - ref_cur).max(0));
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
    cand.truncate(200);
    let mut hits: Vec<SwHit> = cand
        .iter()
        .filter_map(|(csc, ch)| build_hit(ch, *csc))
        .collect();
    hits.sort_by_key(|h| std::cmp::Reverse(h.score));
    let mut kept: Vec<SwHit> = Vec::new();
    for h in hits {
        if max_pos > 0 && kept.len() >= max_pos as usize {
            break;
        }
        if kept.len() >= 1000 {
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
