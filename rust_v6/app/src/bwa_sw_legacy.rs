//! bwa-sw.c (legacy): BWA-SW DP over the query DAWG, backtracking/CIGAR/CS,
//! and the Rinoahu fork's local-mode multi-hit peak logic (dfbee23, ported
//! literally). Renamed from `bwa_sw` when the minimap2-style DP (`minidp` +
//! `ksw2`) was added as `sw2`; this implementation is kept intact and is
//! still what the `sw` command uses.

use std::rc::Rc;

use crate::dawg::{dawg_gen, dawg_gen_linear, Dawg};
use crate::fm_index::{Fmi, Pos, Sai};
use crate::khash::{kh_hash_uint64, Khash};
use crate::ksort;
use crate::log;
use crate::ssa;

pub const SWF_E2E: u32 = 0x1;
pub const SWF_HAPDIV: u32 = 0x2;
pub const SWF_KEEP_RS: u32 = 0x4;

pub const FROM_H: u8 = 0;
pub const FROM_E: u8 = 1;
pub const FROM_F: u8 = 2;
const F_UNSET: u32 = 0x3ffffff;

#[derive(Clone)]
pub struct SwOpt {
    pub flag: u32,
    pub n_best: i32,
    pub min_sc: i32,
    pub end_len: i32,
    pub min_mem_len: i32,
    pub max_pos: i32,
    pub match_: i32,
    pub mis: i32,
    pub e2e_drop: i32,
    pub gap_open: i32,
    pub gap_ext: i32,
    pub r2cache_size: i32,
    /// Bits 1/2/4/8: -A/-B/-O/-E explicitly set (minidp scoring override).
    pub score_mask: u8,
    /// Z-drop score for seed-chain end extension (-z); -1 = off.
    pub zdrop: i32,
    /// True when -k was explicitly given (seed k-mer size for sw2-sw4;
    /// end_len for legacy sw).
    pub k_set: bool,
    /// Seed window size for sw2-sw4 sketching (-w); -1 = derive from seed_k.
    pub seed_w: i32,
    /// High-occurrence seed cap for sw2-sw4 retry seeding (-H);
    /// -1 = default (8192, floored by occ_cap).
    pub hi_occ_cap: i64,
    /// Trim weak alignment ends to the best-scoring subsegment
    /// (--local-trim, sw2-sw4 only); off by default.
    pub local_trim: bool,
    /// Top-N DP candidate cap for heuristic variants (-Q);
    /// -1 = derive (max(64, 8*max_pos) or 250), 0 = all pool candidates.
    pub top_n_dp: i64,
    /// Minimum ungapped X-drop HSP score required to trigger DP in
    /// heuristic variants (-T); -1 = no threshold (legacy behavior).
    pub hsp_threshold: i64,
}

impl Default for SwOpt {
    fn default() -> Self {
        SwOpt {
            flag: 0,
            n_best: 25,
            min_sc: 30,
            end_len: 11,
            min_mem_len: 0,
            max_pos: 0,
            match_: 1,
            mis: 3,
            e2e_drop: -1,
            gap_open: 5,
            gap_ext: 2,
            r2cache_size: 0x10000,
            score_mask: 0,
            zdrop: -1,
            k_set: false,
            seed_w: -1,
            hi_occ_cap: -1,
            local_trim: false,
            top_n_dp: -1,
            hsp_threshold: -1,
        }
    }
}

#[derive(Default, Clone)]
pub struct SwHit {
    pub score: i32,
    pub qlen: i32,
    pub rlen: i32,
    pub n_cigar: i32,
    pub cs_len: i32,
    pub n_qoff: i32,
    pub n_pos: i32,
    pub blen: i32,
    pub mlen: i32,
    pub lo: i64,
    pub hi: i64,
    pub rseq: Option<Vec<u8>>,
    pub cigar: Vec<u32>,
    pub qoff: Vec<i32>,
    pub cs: Vec<u8>,
    pub pos: Vec<Pos>,
    /// Set when the fork local branch already located this hit (used to
    /// skip the identical re-locate in sw() when max_pos is unset).
    pub located: bool,
}

#[derive(Default)]
pub struct SwRst {
    pub n: i32,
    pub a: Vec<SwHit>,
}

#[derive(Default, Clone, PartialEq)]
pub struct Hapdiv {
    pub n_al: i32,
    pub max_ed: i32,
    pub n_hap: [i32; 7],
}

#[derive(Clone, Default)]
pub struct SwCell {
    pub h: i32,
    pub e: i32,
    pub f: i32,
    pub flt: bool,
    pub h_from: u8,
    pub e_from: u8,
    pub f_from: u8,
    pub f_from_off: u32,
    pub f_off_set: bool,
    pub h_from_pos: u32,
    pub e_from_pos: u32,
    pub rlen: i32,
    pub qlen: i32,
    pub lo: i64,
    pub hi: i64,
    pub lo_rc: i64,
}

fn cell_hash(c: &SwCell) -> u32 {
    kh_hash_uint64(c.lo as u64).wrapping_add(kh_hash_uint64(c.hi as u64))
}
fn cell_eq(a: &SwCell, b: &SwCell) -> bool {
    a.lo == b.lo && a.hi == b.hi
}

type CandSet = Khash<SwCell, ()>;

fn update_candset(h: &mut CandSet, p: &SwCell) -> (usize, i32) {
    let (idx, absent) = h.put_entry(p, &());
    if absent {
        return (idx, 7);
    }
    let mut changed = 0i32;
    let q = &mut h.entry_mut(idx).0;
    if q.rlen < p.rlen {
        q.rlen = p.rlen;
    }
    if q.qlen < p.qlen {
        q.qlen = p.qlen;
    }
    if q.e < p.e {
        q.e = p.e;
        q.e_from = p.e_from;
        q.e_from_pos = p.e_from_pos;
        changed |= 1 << 1;
    }
    if q.f < p.f {
        q.f = p.f;
        q.f_from = p.f_from;
        changed |= 1 << 2;
    }
    if q.h < p.h {
        q.h = p.h;
        q.h_from = p.h_from;
        changed |= 1 << 0;
        if p.h_from == FROM_H {
            q.h_from_pos = p.h_from_pos;
        }
    }
    (idx, changed)
}

fn heap_insert1(heap: &mut [u64], max: i32, sz: &mut i32, score: u32, id: u32) -> bool {
    let x = ((score as u64) << 32) | id as u64;
    if *sz < max {
        heap[*sz as usize] = x;
        *sz += 1;
        ksort::heapup(*sz as usize, heap, &|a: &u64, b: &u64| a > b);
        true
    } else if x > heap[0] {
        heap[0] = x;
        ksort::heapdown(0, *sz as usize, heap, &|a: &u64, b: &u64| a > b);
        true
    } else {
        false
    }
}

fn sw_push_state(last_op: i32, op: i32, c: i32, hit: &mut SwHit, len_only: bool) {
    if !len_only {
        hit.rseq.as_mut().unwrap()[hit.rlen as usize] = c as u8;
        if last_op == op {
            let idx = (hit.n_cigar - 1) as usize;
            hit.cigar[idx] += 1 << 4;
        } else {
            hit.cigar[hit.n_cigar as usize] = (1 << 4) | op as u32;
            hit.n_cigar += 1;
        }
    } else if last_op != op {
        hit.n_cigar += 1;
    }
    if op == 7 || op == 8 {
        hit.qlen += 1;
        hit.rlen += 1;
    } else if op == 1 {
        hit.qlen += 1;
    } else if op == 2 {
        hit.rlen += 1;
    }
}

/// Physical index of logical cell (row, col) in sparse row storage.
#[inline(always)]
fn phys(row_offsets: &[usize], row: usize, col: usize) -> usize {
    row_offsets[row] + col
}

fn backtrack1_core(
    _opt: &SwOpt,
    f: &Fmi,
    g: &Dawg,
    matrix: &[SwCell],
    row_offsets: &[usize],
    n_col: i32,
    pos_in: u32,
    hit: &mut SwHit,
    len_only: bool,
) -> i32 {
    let n_col_u = n_col as u32;
    hit.score = matrix[phys(
        row_offsets,
        (pos_in / n_col_u) as usize,
        (pos_in % n_col_u) as usize,
    )]
    .h;
    hit.n_cigar = 0;
    hit.rlen = 0;
    hit.qlen = 0;
    let mut last: i32 = 0;
    let mut last_op: i32 = -1;
    let mut ed: i32 = 0;
    let mut pos = pos_in;
    while pos > 0 {
        let r = (pos / n_col_u) as usize;
        let col = (pos % n_col_u) as usize;
        let p = matrix[phys(row_offsets, r, col)].clone();
        let x = p.h_from as i32 | (p.e_from as i32) << 2 | (p.f_from as i32) << 3;
        let state = if last == 0 { x & 0x3 } else { last };
        let ext = if state == 1 || state == 2 {
            (x >> (state + 1)) & 1
        } else {
            0
        };
        let mut op = state;
        if log::dbg_flag() & log::DBG_BT != 0 {
            log::elog(format!("BT\t{}\t{}\t{}\n", r, col, p.h).as_bytes());
        }
        let mut c: i32 = 1;
        while c < 7 {
            if f.acc[c as usize] > p.lo {
                break;
            }
            c += 1;
        }
        c -= 1;
        if state == FROM_H as i32 {
            op = if c == g.nodes[r].c { 7 } else { 8 };
            pos = p.h_from_pos;
            if op == 8 {
                ed += 1;
            }
        } else if state == FROM_E as i32 {
            if !(p.e > 0 && p.e_from_pos != u32::MAX) {
                log::crash_abort();
            }
            pos = p.e_from_pos;
            ed += 1;
        } else if state == FROM_F as i32 {
            if p.f == 0 || !p.f_off_set {
                let mut msg = format!(
                    "BUG: pos=({},{}) ; F={}; F_off_set={}; seq=",
                    r,
                    col,
                    p.f,
                    if p.f_off_set { 1 } else { 0 }
                )
                .replace(" ;", ";");
                for i in (1..g.nodes.len()).rev() {
                    let nc = g.nodes[i].c;
                    msg.push(b"$ACGTN"[(nc.max(0) as usize).min(5)] as char);
                }
                msg.push('\n');
                log::elog(msg.as_bytes());
                log::crash_abort();
            }
            pos = (r as u32) * n_col_u + p.f_from_off;
            ed += 1;
        }
        sw_push_state(last_op, op, c, hit, len_only);
        last_op = op;
        last = if (state == 1 || state == 2) && ext != 0 {
            state
        } else {
            0
        };
    }
    ed
}

pub(crate) fn build_cs(hit: &SwHit, qseq: &[u8]) -> Vec<u8> {
    let mut out: Vec<u8> = Vec::new();
    let rseq = hit
        .rseq
        .as_ref()
        .expect("rseq present during cs build (or len-only path skips)");
    let mut x: usize = 0;
    let mut y: usize = hit.qoff[0] as usize;
    for k in 0..hit.n_cigar as usize {
        let op = hit.cigar[k] & 0xf;
        let len = (hit.cigar[k] >> 4) as usize;
        match op {
            7 => {
                out.extend_from_slice(format!(":{}", len).as_bytes());
                x += len;
                y += len;
            }
            8 => {
                for i in 0..len {
                    out.push(b'*');
                    out.push(b"$acgtn"[qseq[y + i] as usize]);
                    out.push(b"$acgtn"[rseq[x + i] as usize]);
                }
                x += len;
                y += len;
            }
            1 => {
                out.push(b'+');
                for i in 0..len {
                    out.push(b"$acgtn"[qseq[y + i] as usize]);
                }
                y += len;
            }
            2 => {
                out.push(b'-');
                for i in 0..len {
                    out.push(b"$acgtn"[rseq[x + i] as usize]);
                }
                x += len;
            }
            _ => log::crash_abort(),
        }
    }
    out
}

fn backtrack1(
    opt: &SwOpt,
    f: &Fmi,
    g: &Dawg,
    qseq: &[u8],
    matrix: &[SwCell],
    row_offsets: &[usize],
    pos: u32,
    hit: &mut SwHit,
) {
    let n_col = opt.n_best as u32;
    let r = (pos / n_col) as usize;
    let node = &g.nodes[r];
    let cell = &matrix[phys(row_offsets, r, (pos % n_col) as usize)];
    hit.lo = cell.lo;
    hit.hi = cell.hi;
    if node.hi >= 0 {
        hit.n_qoff = node.hi - node.lo;
        let bwt = g.bwt.as_ref().unwrap();
        hit.qoff = bwt.sa[node.lo as usize..node.hi as usize].to_vec();
    } else {
        hit.n_qoff = 1;
        hit.qoff = vec![node.lo];
    }
    backtrack1_core(opt, f, g, matrix, row_offsets, opt.n_best, pos, hit, true);
    hit.rseq = Some(vec![0u8; hit.rlen.max(0) as usize]);
    hit.cigar = vec![0u32; hit.n_cigar.max(0) as usize];
    backtrack1_core(opt, f, g, matrix, row_offsets, opt.n_best, pos, hit, false);
    hit.cs = build_cs(hit, qseq);
    hit.cs_len = hit.cs.len() as i32;
    if !(opt.flag & SWF_KEEP_RS != 0) {
        hit.rseq = None;
    }
    hit.mlen = 0;
    hit.blen = 0;
    for k in 0..hit.n_cigar as usize {
        let op = hit.cigar[k] & 0xf;
        let len = (hit.cigar[k] >> 4) as i32;
        hit.blen += len;
        if op == 7 {
            hit.mlen += len;
        }
    }
}

fn cell_dedup_row(matrix: &mut [SwCell], n: usize) {
    if n <= 1 {
        return;
    }
    let mut kept: Vec<usize> = vec![0];
    for i in 1..n {
        let (plo, phi, plo_rc) = (matrix[i].lo, matrix[i].hi, matrix[i].lo_rc);
        let mut j = 0usize;
        let mut dup = false;
        while j < kept.len() {
            let q = &matrix[kept[j]];
            if q.lo_rc <= plo_rc && q.lo_rc + (q.hi - q.lo) >= plo_rc + (phi - plo) {
                dup = true;
                break;
            }
            if q.lo <= plo && q.hi >= phi {
                dup = true;
                break;
            }
            j += 1;
        }
        if !dup {
            kept.push(i);
        } else {
            matrix[i].flt = true;
        }
    }
}

fn track_f(
    h: &mut CandSet,
    fpar: &[(i64, i64)],
    matrix: &mut [SwCell],
    row_start: usize,
    row_n: usize,
) {
    h.clear();
    for j in 0..row_n {
        let mut r = matrix[row_start + j].clone();
        r.h = j as i32;
        h.put_entry(&r, &());
    }
    for j in 0..row_n {
        let (fv, foff) = (matrix[row_start + j].f, matrix[row_start + j].f_from_off);
        if fv == 0 || foff == F_UNSET {
            continue;
        }
        let (lo, hi) = fpar[foff as usize];
        let mut tmpl = SwCell::default();
        tmpl.lo = lo;
        tmpl.hi = hi;
        match h.get(&tmpl) {
            Some(idx) => {
                let nv = h.key_at(idx).h as u32;
                matrix[row_start + j].f_from_off = nv;
                matrix[row_start + j].f_off_set = true;
            }
            None => {
                matrix[row_start + j].f_from_off = F_UNSET;
            }
        }
    }
}

fn sw_backtrack_legacy(
    opt: &SwOpt,
    f: &Fmi,
    g: &Dawg,
    qseq: &[u8],
    matrix: &[SwCell],
    row_offsets: &[usize],
    row_n: &[usize],
    best_pos: u32,
    r: Option<&mut SwRst>,
    a: Option<&mut Hapdiv>,
) {
    let n_col = opt.n_best as usize;
    if opt.flag & (SWF_E2E | SWF_HAPDIV) != 0 {
        let last = g.nodes.len() - 1;
        if row_n[last] == 0 {
            return;
        }
        let last_off = row_offsets[last];
        let h0 = matrix[last_off].h;
        let count_hits = |matrix: &[SwCell]| -> i32 {
            let mut n = 0;
            for i in 0..row_n[last] {
                let q = &matrix[last_off + i];
                if !q.flt
                    && q.h_from == FROM_H
                    && q.h >= opt.min_sc
                    && (opt.e2e_drop < 0 || h0 - q.h <= opt.e2e_drop)
                {
                    n += 1;
                }
            }
            n
        };
        let n = count_hits(matrix);
        if n == 0 {
            return;
        }
        let mut r = r;
        let mut a = a;
        if let Some(rst) = r.as_deref_mut() {
            rst.n = n;
            rst.a = vec![SwHit::default(); n as usize];
        }
        if let Some(hd) = a.as_deref_mut() {
            *hd = Hapdiv::default();
            hd.n_al = n;
        }
        let mut cnt = 0usize;
        let mut tmp = SwHit::default();
        for i in 0..row_n[last] {
            let q = matrix[last_off + i].clone();
            if !q.flt
                && q.h_from == FROM_H
                && q.h >= opt.min_sc
                && (opt.e2e_drop < 0 || h0 - q.h <= opt.e2e_drop)
            {
                let pos = ((last * n_col) + i) as u32;
                if let Some(rst) = r.as_deref_mut() {
                    let hit = &mut rst.a[cnt];
                    backtrack1(opt, f, g, qseq, matrix, row_offsets, pos, hit);
                    cnt += 1;
                } else if let Some(hd) = a.as_deref_mut() {
                    let mut ed = backtrack1_core(
                        opt,
                        f,
                        g,
                        matrix,
                        row_offsets,
                        opt.n_best,
                        pos,
                        &mut tmp,
                        true,
                    );
                    if ed > hd.max_ed {
                        hd.max_ed = ed;
                    }
                    if ed > 6 {
                        ed = 6;
                    }
                    hd.n_hap[ed as usize] += (q.hi - q.lo) as i32;
                }
            }
        }
        return;
    }
    // ---- fork local multi-hit branch ----
    let Some(r) = r else { return };
    let n_node = g.nodes.len();
    let total_cells = matrix.len();
    let h0 = matrix[phys(
        row_offsets,
        (best_pos as usize) / n_col,
        (best_pos as usize) % n_col,
    )]
    .h;
    let pred_of = |q: &SwCell, i: usize| -> u32 {
        if q.h_from == FROM_H {
            q.h_from_pos
        } else if q.h_from == FROM_E {
            q.e_from_pos
        } else if q.h_from == FROM_F && q.f_off_set {
            (i * n_col) as u32 + q.f_from_off
        } else {
            u32::MAX
        }
    };
    let mut max_anc = vec![0i32; total_cells];
    let mut max_desc = vec![0i32; total_cells];
    for i in 1..n_node {
        for j in 0..row_n[i] {
            let q = matrix[row_offsets[i] + j].clone();
            let pos = row_offsets[i] + j;
            let pred = pred_of(&q, i);
            if pred != u32::MAX && (pred as usize) < n_node * n_col {
                let pr = (pred as usize) / n_col;
                let pc = (pred as usize) % n_col;
                if pr < n_node && pc < row_n[pr] {
                    let pp = row_offsets[pr] + pc;
                    let mut sc = matrix[pp].h;
                    if max_anc[pp] > sc {
                        sc = max_anc[pp];
                    }
                    max_anc[pos] = sc;
                }
            }
        }
    }
    for i in (1..n_node).rev() {
        for j in 0..row_n[i] {
            let q = matrix[row_offsets[i] + j].clone();
            let pos = row_offsets[i] + j;
            let pred = pred_of(&q, i);
            if pred != u32::MAX && (pred as usize) < n_node * n_col {
                let pp = phys(
                    row_offsets,
                    (pred as usize) / n_col,
                    (pred as usize) % n_col,
                );
                let mut sc = q.h;
                if max_desc[pos] > sc {
                    sc = max_desc[pos];
                }
                if sc > max_desc[pp] {
                    max_desc[pp] = sc;
                }
            }
        }
    }
    let mut is_peak = vec![0u8; total_cells];
    let mut n_peaks = 0i32;
    for i in 1..n_node {
        for j in 0..row_n[i] {
            let q = matrix[row_offsets[i] + j].clone();
            let pos = row_offsets[i] + j;
            if !q.flt
                && q.h_from == FROM_H
                && q.h >= opt.min_sc
                && (opt.e2e_drop < 0 || h0 - q.h <= opt.e2e_drop)
                && max_anc[pos] <= q.h
                && max_desc[pos] <= q.h
            {
                is_peak[pos] = 1;
                n_peaks += 1;
            }
        }
    }
    if n_peaks == 0 {
        r.n = 0;
        r.a = Vec::new();
        return;
    }
    let mut peaks: Vec<u64> = Vec::with_capacity(n_peaks as usize);
    for i in 1..n_node {
        for j in 0..row_n[i] {
            let pos = row_offsets[i] + j;
            if is_peak[pos] != 0 {
                peaks.push(((matrix[pos].h as i64 as u64) << 32) | ((i * n_col + j) as u64));
            }
        }
    }
    // NOTE: C uses ks_heapsort_rb3_64 (reverse_lt), which is NOT a correct
    // descending sort (it permutes in a characteristic buggy way); the
    // resulting peak order is observable via dedup survival. Port literally.
    ksort::heapsort(&mut peaks, &|a: &u64, b: &u64| a > b);
    let mut hits: Vec<SwHit> = Vec::new();
    let mut tot_pos: i64 = 0;
    'outer: for &pk in peaks.iter() {
        let pos = pk as u32;
        let mut thit = SwHit::default();
        backtrack1(opt, f, g, qseq, matrix, row_offsets, pos, &mut thit);
        if let Some(sa) = f.ssa.as_deref() {
            let diff = thit.hi - thit.lo;

            let n: i64 = if opt.max_pos > 0 {
                let rem = opt.max_pos as i64 - tot_pos;
                if rem <= 0 {
                    break 'outer;
                }
                rem.min(diff)
            } else {
                let lim = if f.acc[1] > 0 && f.acc[1] / 2 > 1000 {
                    f.acc[1] / 2
                } else {
                    1000
                };
                diff.min(lim)
            };
            let n = n.max(1).min(i32::MAX as i64);
            thit.pos = ssa::multi(f, sa, thit.lo, thit.hi, n);
            thit.n_pos = thit.pos.len() as i32;
            thit.located = true;
        }
        let mut is_dup = false;
        let qst = thit.qoff[0];
        let qen = qst + thit.qlen;
        for eh in hits.iter() {
            let eqst = eh.qoff[0];
            let eqen = eqst + eh.qlen;
            let st = qst.max(eqst);
            let en = qen.min(eqen);
            let o_q = if en > st { en - st } else { 0 };
            let min_qlen = thit.qlen.min(eh.qlen);
            if (o_q as f64) > 0.5 * (min_qlen as f64) {
                if f.ssa.is_some() && thit.n_pos > 0 && eh.n_pos > 0 {
                    let mut match_ref = false;
                    'p1: for p1 in &thit.pos {
                        for p2 in &eh.pos {
                            if (p1.sid >> 1) == (p2.sid >> 1) {
                                match_ref = true;
                                break 'p1;
                            }
                        }
                    }
                    if match_ref {
                        is_dup = true;
                        break;
                    }
                } else if f.ssa.is_none() && thit.lo < eh.hi && eh.lo < thit.hi {
                    is_dup = true;
                    break;
                }
            }
        }
        if !is_dup {
            let add_pos = thit.n_pos as i64;
            hits.push(thit);
            if opt.max_pos > 0 && f.ssa.is_some() {
                tot_pos += add_pos;
                if tot_pos >= opt.max_pos as i64 {
                    break;
                }
            }
        }
    }
    r.n = hits.len() as i32;
    r.a = hits;
}

fn sw_core_legacy(
    opt: &SwOpt,
    f: &Fmi,
    g: &Dawg,
    qseq: &[u8],
    rst: Option<&mut SwRst>,
    anno: Option<&mut Hapdiv>,
) {
    let mut rst = rst;
    if let Some(rst) = rst.as_deref_mut() {
        rst.n = 0;
        rst.a = Vec::new();
    }
    let n_best = opt.n_best;
    if n_best <= 0 {
        return;
    }
    let n_col = n_best as usize;
    let n_node = g.nodes.len();
    // Sparse row storage: physical cells are appended per row (only
    // populated rows/cells take memory); logical positions
    // row*n_col+col are still used for backtrack encoding.
    let mut matrix: Vec<SwCell> = Vec::new();
    let mut row_offsets: Vec<usize> = vec![0; n_node];
    let mut row_n: Vec<usize> = vec![0; n_node];
    matrix.push(SwCell::default());
    {
        let p = &mut matrix[0];
        p.lo = 0;
        p.hi = f.acc[6];
        p.lo_rc = 0;
        p.h_from = FROM_H;
        row_n[0] = 1;
    }
    let mut best_score: i32 = 0;
    let mut best_pos: u32 = 0;
    let mut candset: CandSet = Khash::new(cell_hash, cell_eq);
    candset.resize((n_best.wrapping_mul(4)) as u32);
    let mut heap: Vec<u64> = vec![0u64; n_best as usize];
    let mut p_left_qlen: i32 = matrix[0].qlen;
    let mut fstack_buf: Vec<SwCell> = Vec::new();
    let mut ks_buf: Vec<i32> = Vec::new();
    for i in 1..n_node {
        row_offsets[i] = matrix.len();
        let t_pre: &Vec<i32> = &g.nodes[i].pre;
        let t_c = g.nodes[i].c;
        candset.clear();
        let mut max_min_sc: i32 = 0;
        if t_pre.len() > 1 {
            let n_cell: usize = t_pre.iter().map(|&pid| row_n[pid as usize]).sum();
            if (n_cell as i32) > n_best {
                ks_buf.clear();
                for &pid in t_pre.iter() {
                    for k in 0..row_n[pid as usize] {
                        ks_buf.push(matrix[row_offsets[pid as usize] + k].h);
                    }
                }
                max_min_sc = ksort::ksmall(&mut ks_buf, n_best as usize, &|a: &i32, b: &i32| a > b);
            }
            let pen = std::cmp::max(opt.gap_open + opt.gap_ext, opt.mis);
            max_min_sc -= pen;
            if max_min_sc < 0 {
                max_min_sc = 0;
            }
        }
        // H and E
        for &pid_i in t_pre.iter() {
            let pid = pid_i as usize;
            if row_n[pid] == 0 {
                continue;
            }
            let row_slice = &matrix[row_offsets[pid]..row_offsets[pid] + row_n[pid]];
            for (k, p) in row_slice.iter().enumerate() {
                let p = p.clone();
                p_left_qlen = p.qlen;
                if p.h + opt.match_ < max_min_sc {
                    continue;
                }
                let mut r = SwCell::default();
                r.f_from_off = F_UNSET;
                r.h_from = FROM_H;
                r.h_from_pos = (pid * n_col + k) as u32;
                r.e_from_pos = u32::MAX;
                let ik = Sai {
                    x: [p.lo, p.lo_rc],
                    size: p.hi - p.lo,
                    info: 0,
                };
                let ok = f.extend(&ik, true);
                for c in 1..6 {
                    let sc = if c == t_c && c != 5 {
                        opt.match_
                    } else {
                        -opt.mis
                    };
                    if ok[c as usize].size == 0 {
                        continue;
                    }
                    if p.h + sc <= 0 || p.h + sc < max_min_sc {
                        continue;
                    }
                    if c != t_c && p.qlen < opt.end_len {
                        continue;
                    }
                    r.lo = ok[c as usize].x[0];
                    r.hi = ok[c as usize].x[0] + ok[c as usize].size;
                    r.lo_rc = ok[c as usize].x[1];
                    r.h = p.h + sc;
                    r.rlen = p.rlen + 1;
                    r.qlen = p.qlen + 1;
                    update_candset(&mut candset, &r);
                }
                if p.h - opt.gap_open > p.e {
                    r.e_from = 0;
                    r.e = p.h - opt.gap_open;
                } else {
                    r.e_from = 1;
                    r.e = p.e;
                }
                r.e -= opt.gap_ext;
                if r.e > 0 && r.e >= max_min_sc && p.qlen >= opt.end_len {
                    r.lo = p.lo;
                    r.hi = p.hi;
                    // NOTE: lo_rc intentionally not set (stale from H loop), as in C
                    r.h = r.e;
                    r.h_from = FROM_E;
                    r.e_from_pos = (pid * n_col + k) as u32;
                    r.h_from_pos = u32::MAX;
                    r.rlen = p.rlen;
                    r.qlen = p.qlen + 1;
                    update_candset(&mut candset, &r);
                }
            }
        }
        row_n[i] = 0;
        if candset.size() == 0 {
            continue;
        }
        // top-N (first)
        let mut heap_sz: i32 = 0;
        candset.for_each_used(|idx| {
            let hv = candset.key_at(idx).h as u32;
            heap_insert1(&mut heap, n_best, &mut heap_sz, hv, idx as u32);
        });
        ksort::heapsort(&mut heap[..heap_sz as usize], &|a: &u64, b: &u64| a > b);
        row_n[i] = heap_sz as usize;
        for j in 0..row_n[i] {
            let idx = heap[j] as u32 as usize;
            matrix.push(candset.key_at(idx).clone());
        }
        for j in 0..(heap_sz as usize) / 2 {
            heap.swap(j, heap_sz as usize - 1 - j);
        }
        // F (deletion) — gated on leftover p as in C
        let mut fpar: Vec<(i64, i64)> = Vec::new();
        if p_left_qlen >= opt.end_len {
            let fstack: &mut Vec<SwCell> = &mut fstack_buf;
            fstack.clear();
            for j in (0..row_n[i]).rev() {
                let cell = matrix[row_offsets[i] + j].clone();
                if cell.h > opt.gap_open + opt.gap_ext {
                    fstack.push(cell);
                }
            }
            while let Some(z) = fstack.pop() {
                let min_h = if heap_sz < n_best {
                    0
                } else {
                    (heap[0] >> 32) as i32
                };
                let mut r = SwCell::default();
                r.h_from_pos = u32::MAX;
                r.e_from_pos = u32::MAX;
                r.f_from_off = F_UNSET;
                if z.h - opt.gap_open > z.f {
                    r.f_from = 0;
                    r.f = z.h - opt.gap_open;
                } else {
                    r.f_from = 1;
                    r.f = z.f;
                }
                r.f -= opt.gap_ext;
                r.h = r.f;
                r.h_from = FROM_F;
                r.rlen = z.rlen + 1;
                r.qlen = z.qlen;
                if r.h <= min_h {
                    continue;
                }
                let ik = Sai {
                    x: [z.lo, z.lo_rc],
                    size: z.hi - z.lo,
                    info: 0,
                };
                let ok = f.extend(&ik, true);
                for c in 1..6 {
                    if ok[c as usize].size == 0 {
                        continue;
                    }
                    r.lo = ok[c as usize].x[0];
                    r.hi = ok[c as usize].x[0] + ok[c as usize].size;
                    r.lo_rc = ok[c as usize].x[1];
                    let (qidx, changed) = update_candset(&mut candset, &r);
                    if changed & (1 << 2) != 0 {
                        heap_insert1(&mut heap, n_best, &mut heap_sz, r.h as u32, u32::MAX);
                        fpar.push((z.lo, z.hi));
                        let fidx = fpar.len() - 1;
                        {
                            let q = &mut candset.entry_mut(qidx).0;
                            q.f_from = r.f_from;
                            q.f_from_off = fidx as u32;
                        }
                        if r.h - opt.gap_ext > min_h {
                            fstack.push(candset.key_at(qidx).clone());
                        }
                    }
                }
            }
        }
        // rebuild top-N
        heap_sz = 0;
        candset.for_each_used(|idx| {
            let hv = candset.key_at(idx).h as u32;
            heap_insert1(&mut heap, n_best, &mut heap_sz, hv, idx as u32);
        });
        ksort::heapsort(&mut heap[..heap_sz as usize], &|a: &u64, b: &u64| a > b);
        row_n[i] = heap_sz as usize;
        {
            let roff = row_offsets[i];
            for j in 0..row_n[i] {
                let idx = heap[j] as u32 as usize;
                if roff + j < matrix.len() {
                    matrix[roff + j] = candset.key_at(idx).clone();
                } else {
                    matrix.push(candset.key_at(idx).clone());
                }
            }
            matrix.truncate(roff + row_n[i]);
        }
        if !fpar.is_empty() {
            track_f(&mut candset, &fpar, &mut matrix, row_offsets[i], row_n[i]);
        }
        if row_n[i] > 0 && matrix[row_offsets[i]].h > best_score {
            best_score = matrix[row_offsets[i]].h;
            best_pos = (i * n_col) as u32;
        }
        if i == n_node - 1 {
            let roff = row_offsets[i];
            cell_dedup_row(&mut matrix[roff..roff + row_n[i]], row_n[i]);
        }
        if log::dbg_flag() & log::DBG_SW != 0 {
            let mut line = format!(
                "SW\t{}\t[{},{} )\t{}\t",
                i, g.nodes[i].lo, g.nodes[i].hi, row_n[i]
            )
            .replace(" )", ")");
            for (j, &pv) in t_pre.iter().enumerate() {
                if j > 0 {
                    line.push(',');
                }
                line.push_str(&pv.to_string());
            }
            line.push('\t');
            for j in 0..row_n[i] {
                if j > 0 {
                    line.push(',');
                }
                let cell = &matrix[row_offsets[i] + j];
                line.push_str(&format!("{}({})", cell.h, cell.qlen - cell.rlen));
            }
            line.push('\n');
            log::elog(line.as_bytes());
        }
    }
    if best_score >= opt.min_sc {
        sw_backtrack_legacy(
            opt,
            f,
            g,
            qseq,
            &matrix,
            &row_offsets,
            &row_n,
            best_pos,
            rst,
            anno,
        );
    }
}

pub fn sw(opt: &SwOpt, f: &Fmi, len: i32, seq: &[u8], rst: &mut SwRst) {
    if opt.min_mem_len > 0
        && opt.min_mem_len > opt.end_len
        && !crate::fm_index::smem_present(f, len as i64, seq, opt.min_mem_len as i64)
    {
        return;
    }
    let g: Dawg = if opt.flag & SWF_E2E != 0 {
        dawg_gen_linear(len, seq)
    } else {
        let q = Rc::new(crate::dawg::bwtl_gen(seq));
        dawg_gen(&q)
    };
    sw_core_legacy(opt, f, &g, seq, Some(rst), None);
    if let Some(sa) = f.ssa.as_deref() {
        let mut rest: i64 = opt.max_pos as i64;
        for hit in rst.a.iter_mut() {
            if opt.max_pos <= 0 && hit.located {
                continue; // identical locate already done in the local branch
            }
            let diff = hit.hi - hit.lo;
            let n: i64 = if rest > 0 {
                rest.min(diff)
            } else if opt.max_pos <= 0 {
                let lim = if f.acc[1] > 0 && f.acc[1] / 2 > 1000 {
                    f.acc[1] / 2
                } else {
                    1000
                };
                diff.min(lim)
            } else {
                1
            };
            let n = n.max(1).min(i32::MAX as i64);
            hit.pos = ssa::multi(f, sa, hit.lo, hit.hi, n);
            hit.n_pos = hit.pos.len() as i32;
            if rest > 0 {
                rest -= hit.n_pos as i64;
            }
        }
    }
    rst.n = rst.a.len() as i32;
}

pub fn hapdiv(opt: &SwOpt, f: &Fmi, len: i32, seq: &[u8], hd: &mut Hapdiv) {
    let g = dawg_gen_linear(len, seq);
    sw_core_legacy(opt, f, &g, seq, None, Some(hd));
}
