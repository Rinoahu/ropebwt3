//! fm-index.c/h: FM-index facade over FMD/FMR, conversions, merges, SMEM algorithms.

use crate::io::Sid;
use crate::log;
use crate::mrope::MRope;
use crate::rld0::{Dec, Rld, RldEnc};
use crate::rope::Cursor;
use crate::ssa::Ssa;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

/// ADR-077: process-cached persistent rayon pools per thread count
/// (replaces per-phase std::thread::scope spawns in merge phases;
/// pools live until process exit, workers park between phases).
fn pool_for(threads: usize) -> Arc<rayon::ThreadPool> {
    static POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();
    let pools = POOLS.get_or_init(|| Mutex::new(HashMap::new()));
    let mut map = pools.lock().unwrap();
    map.entry(threads)
        .or_insert_with(|| {
            Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .expect("rayon pool build"),
            )
        })
        .clone()
}

pub const ASIZE: usize = 6;

#[derive(Clone, Copy, Debug, Default)]
pub struct Sai {
    pub x: [i64; 2],
    pub size: i64,
    pub info: i64,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Pos {
    pub sid: i64,
    pub pos: i64,
}

pub enum FmiKind {
    Fmd(Rld),
    Fmr(MRope),
}

pub struct Fmi {
    pub kind: FmiKind,
    pub ssa: Option<Box<Ssa>>,
    pub sid: Option<Sid>,
    pub acc: [i64; 7],
}

/// Rank-cache slot count per thread (C -C / r2cache_size; this cache is
/// transparent, any size is correct). Default 1<<16 like C's 0x10000 cap.
pub static RANK_CACHE_SLOTS: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(1 << 16);

pub fn set_rank_cache_size(max: i32) {
    use std::sync::atomic::Ordering::Relaxed;
    let n = if max <= 2 {
        1024 // C RB3_DEFAULT_CACHE
    } else {
        (max as usize).clamp(1024, 1 << 20).next_power_of_two()
    };
    RANK_CACHE_SLOTS.store(n, Relaxed);
}

thread_local! {
    /// Direct-mapped occ cache: (position tag, occ array, valid).
    /// Transparent like C's r2cache (any eviction policy is correct).
    static RANK_CACHE: std::cell::RefCell<Vec<(i64, [i64; 6], bool)>> =
        std::cell::RefCell::new(vec![
            (0, [0; 6], false);
            RANK_CACHE_SLOTS.load(std::sync::atomic::Ordering::Relaxed)
        ]);
}

fn occ_slot(pos: i64) -> usize {
    let mut x = (pos as u64).wrapping_add(0x9e3779b97f4a7c15);
    x ^= x >> 29;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 32;
    x as usize
}

pub fn comp(c: i32) -> i32 {
    if (1..=4).contains(&c) {
        5 - c
    } else {
        c
    }
}

impl Fmi {
    pub fn from_rld(e: Rld) -> Fmi {
        let mut f = Fmi {
            kind: FmiKind::Fmd(e),
            ssa: None,
            sid: None,
            acc: [0; 7],
        };
        f.acc = f.get_acc();
        f
    }

    pub fn from_mrope(r: MRope) -> Fmi {
        let mut f = Fmi {
            kind: FmiKind::Fmr(r),
            ssa: None,
            sid: None,
            acc: [0; 7],
        };
        f.acc = f.get_acc();
        f
    }

    pub fn get_acc(&self) -> [i64; 7] {
        match &self.kind {
            FmiKind::Fmd(e) => {
                let mut acc = [0i64; 7];
                for i in 0..7.min(e.cnt.len()) {
                    acc[i] = e.cnt[i] as i64;
                }
                acc
            }
            FmiKind::Fmr(r) => r.get_ac().0,
        }
    }

    pub fn rank2a(&self, k: i64, l: i64, ok: &mut [i64; 6], ol: &mut [i64; 6]) {
        match &self.kind {
            FmiKind::Fmd(e) => {
                let (mut oku, mut olu) = ([0u64; 6], [0u64; 6]);
                e.rank2a(k as u64, l as u64, &mut oku, &mut olu);
                for a in 0..6 {
                    ok[a] = oku[a] as i64;
                    ol[a] = olu[a] as i64;
                }
            }
            FmiKind::Fmr(r) => {
                r.rank2a(k, l, ok, Some(ol));
            }
        }
    }

    pub fn rank1a(&self, k: i64, ok: &mut [i64; 6]) -> i32 {
        match &self.kind {
            FmiKind::Fmd(e) => {
                let mut oku = [0u64; 6];
                let sym = e.rank1a(k as u64, &mut oku);
                for a in 0..6 {
                    ok[a] = oku[a] as i64;
                }
                sym
            }
            FmiKind::Fmr(r) => r.rank1a(k, ok),
        }
    }

    pub fn extend1(&self, k: &mut i64, l: &mut i64, c: usize) -> i64 {
        let (mut tk, mut tl) = ([0i64; 6], [0i64; 6]);
        self.rank2a(*k, *l, &mut tk, &mut tl);
        *k = self.acc[c] + tk[c];
        *l = self.acc[c] + tl[c];
        *l - *k
    }

    pub fn set_intv(&self, c: usize) -> Sai {
        Sai {
            x: [self.acc[c], self.acc[comp(c as i32) as usize]],
            size: self.acc[c + 1] - self.acc[c],
            info: 0,
        }
    }

    fn occ1_cached(&self, pos: i64, out: &mut [i64; 6]) {
        let slot = occ_slot(pos);
        RANK_CACHE.with(|c| {
            let slot = slot & (c.borrow().len() - 1);
            if let Ok(mut c) = c.try_borrow_mut() {
                if c[slot].2 && c[slot].0 == pos {
                    *out = c[slot].1;
                    return;
                }
                let mut tmp = [0i64; 6];
                self.rank1a(pos, &mut tmp);
                c[slot] = (pos, tmp, true);
                *out = tmp;
            } else {
                self.rank1a(pos, out);
            }
        });
    }

    /// rank2a with a thread-local occ cache (mirrors C rb3_fmi_rank2a_cached,
    /// which caches occ arrays by position; results are cache-transparent).
    pub fn rank2a_cached(&self, k: i64, l: i64, ok: &mut [i64; 6], ol: &mut [i64; 6]) {
        self.occ1_cached(k, ok);
        self.occ1_cached(l, ol);
    }


    pub fn extend(&self, ik: &Sai, is_back: bool) -> [Sai; 6] {
        self.extend_impl(ik, is_back, true)
    }

    pub fn extend_plain(&self, ik: &Sai, is_back: bool) -> [Sai; 6] {
        self.extend_impl(ik, is_back, false)
    }

    fn extend_impl(&self, ik: &Sai, is_back: bool, cached: bool) -> [Sai; 6] {
        let ib = if is_back { 1usize } else { 0usize };
        let (mut tk, mut tl) = ([0i64; 6], [0i64; 6]);
        if cached {
            self.rank2a_cached(ik.x[1 - ib], ik.x[1 - ib] + ik.size, &mut tk, &mut tl);
        } else {
            self.rank2a(ik.x[1 - ib], ik.x[1 - ib] + ik.size, &mut tk, &mut tl);
        }
        let mut ok = [Sai::default(); 6];
        for c in 0..6 {
            ok[c].x[1 - ib] = self.acc[c] + tk[c];
            ok[c].size = tl[c] - tk[c];
        }
        ok[0].x[ib] = ik.x[ib];
        ok[4].x[ib] = ok[0].x[ib] + ok[0].size;
        ok[3].x[ib] = ok[4].x[ib] + ok[4].size;
        ok[2].x[ib] = ok[3].x[ib] + ok[3].size;
        ok[1].x[ib] = ok[2].x[ib] + ok[2].size;
        ok[5].x[ib] = ok[1].x[ib] + ok[1].size;
        ok
    }

    pub fn retrieve(&self, k_in: i64, s: &mut Vec<u8>) -> i64 {
        s.clear();
        if k_in < 0 || k_in >= self.acc[6] {
            return -1;
        }
        let mut k = k_in;
        let mut ok = [0i64; 6];
        loop {
            let c = self.rank1a(k, &mut ok);
            if c <= 0 {
                break;
            }
            s.push(b"$ACGTN"[c as usize]);
            k = self.acc[c as usize] + ok[c as usize];
        }
        if s.is_empty() && s.capacity() == 0 {
            // C: s->s[s->l] = 0 writes through NULL when the retrieved
            // sequence is empty and the buffer was never allocated.
            crate::log::crash_segv();
        }
        s.reverse();
        k
    }

    pub fn get_r(&self) -> i64 {
        match &self.kind {
            FmiKind::Fmd(e) => {
                let mut d = Dec::new(e);
                let mut r = 0i64;
                loop {
                    let (l, _c) = d.dec();
                    if l <= 0 {
                        break;
                    }
                    r += 1;
                }
                r
            }
            FmiKind::Fmr(r) => {
                let mut count = 0i64;
                let mut last_c: i32 = -1;
                r.for_each_leaf(&mut |block| {
                    for (c, _l) in crate::rle::decode_runs(block) {
                        if (c as i32) != last_c {
                            count += 1;
                            last_c = c as i32;
                        }
                    }
                });
                count
            }
        }
    }

    pub fn is_symmetric(&self) -> bool {
        (self.acc[1] & 1) == 0
            && self.acc[2] - self.acc[1] == self.acc[5] - self.acc[4]
            && self.acc[3] - self.acc[2] == self.acc[4] - self.acc[3]
    }

    pub fn restore(path: &[u8], use_mmap: bool) -> Option<Fmi> {
        if use_mmap {
            if let Some(e) = Rld::restore_mmap_file(path) {
                return Some(Fmi::from_rld(e));
            }
            // fall through to owned read (graceful; C crashes on these inputs)
        }
        if path != b"-" {
            if let Some(e) = Rld::restore_file(path) {
                return Some(Fmi::from_rld(e));
            }
        }
        let data = crate::mrope::read_all_file_or_stdin(path)?;
        if let Some(e) = Rld::restore_auto(&data) {
            return Some(Fmi::from_rld(e));
        }
        let mut cur = Cursor::new(&data);
        if let Some(r) = MRope::restore(&mut cur) {
            return Some(Fmi::from_mrope(r));
        }
        None
    }

    /// rb3_fmi_load_all: restore + optional .ssa/.len.gz sidecars, with C log lines.
    pub fn load_all(path: &[u8], load_flag: i32) -> Result<Fmi, i32> {
        const LOAD_MMAP: i32 = 0x1;
        const LOAD_SSA: i32 = 0x2;
        const LOAD_SID: i32 = 0x4;
        let mut f = match Fmi::restore(path, load_flag & LOAD_MMAP != 0) {
            Some(f) => f,
            None => {
                if log::VERBOSE >= 1 {
                    let mut msg = b"ERROR: failed to load BWT from file \"".to_vec();
                    msg.extend_from_slice(path);
                    msg.extend_from_slice(b"\"\n");
                    log::elog(&msg);
                }
                return Err(-1);
            }
        };
        if log::VERBOSE >= 3 {
            log::mlog("rb3_fmi_load_all", b"loaded the BWT");
        }
        // Load SSA + sid sidecars concurrently when both are requested
        // and present (independent files); the original sequential
        // blocks below are preserved verbatim as the fallback path.
        let mut parallel_done = false;
        {
            let ssa_buf = {
                let mut b = path.to_vec();
                b.extend_from_slice(b".ssa");
                b
            };
            let sid_buf = {
                let mut b = path.to_vec();
                b.extend_from_slice(b".len.gz");
                b
            };
            if load_flag & LOAD_SSA != 0
                && load_flag & LOAD_SID != 0
                && file_readable(&ssa_buf)
                && file_readable(&sid_buf)
            {
                parallel_done = true;
                let (ssa_r, sid_r) = std::thread::scope(|scope| {
                    let sid_h =
                        scope.spawn(|| crate::io::sid_read(&sid_buf));
                    let ssa_r = Ssa::restore_mmap_or_file(&ssa_buf);
                    (ssa_r, sid_h.join().unwrap())
                });
                match ssa_r {
                    None => {
                        if log::VERBOSE >= 1 {
                            let mut msg = b"ERROR: failed to load sampled suffix array from file \"".to_vec();
                            msg.extend_from_slice(&ssa_buf);
                            msg.extend_from_slice(b"\"\n");
                            log::elog(&msg);
                            log_ssa_header_info(&ssa_buf);
                        }
                    }
                    Some(sa) => {
                        if sa.m != f.acc[1] {
                            if log::VERBOSE >= 1 {
                                log::elog(b"ERROR: number of sequences do not match between BWT and sampled suffix array\n");
                            }
                        } else {
                            f.ssa = Some(Box::new(sa));
                        }
                    }
                }
                if log::VERBOSE >= 3 {
                    log::mlog("rb3_fmi_load_all", b"loaded the sampled suffix array");
                }
                match sid_r {
                    None => {
                        if log::VERBOSE >= 1 {
                            let mut msg = b"ERROR: failed to load sequence names and lengths from file \"".to_vec();
                            msg.extend_from_slice(&sid_buf);
                            msg.extend_from_slice(b"\"\n");
                            log::elog(&msg);
                        }
                    }
                    Some(sid) => {
                        if sid.n_seq * 2 != f.acc[1] {
                            if log::VERBOSE >= 1 {
                                log::elog(b"ERROR: number of sequences do not match between BWT and the sequence list\n");
                            }
                        } else {
                            f.sid = Some(sid);
                        }
                    }
                }
                if log::VERBOSE >= 3 {
                    log::mlog("rb3_fmi_load_all", b"loaded the sequence names and lengths");
                }
            }
        }
        if !parallel_done && load_flag & LOAD_SSA != 0 {
            let mut buf = path.to_vec();
            buf.extend_from_slice(b".ssa");
            if file_readable(&buf) {
                match Ssa::restore_mmap_or_file(&buf) {
                    None => {
                        if log::VERBOSE >= 1 {
                            let mut msg =
                                b"ERROR: failed to load sampled suffix array from file \"".to_vec();
                            msg.extend_from_slice(&buf);
                            msg.extend_from_slice(b"\"\n");
                            log::elog(&msg);
                            log_ssa_header_info(&buf);
                        }
                    }
                    Some(sa) => {
                        if sa.m != f.acc[1] {
                            if log::VERBOSE >= 1 {
                                log::elog(b"ERROR: number of sequences do not match between BWT and sampled suffix array\n");
                            }
                        } else {
                            f.ssa = Some(Box::new(sa));
                        }
                    }
                }
                if log::VERBOSE >= 3 {
                    log::mlog("rb3_fmi_load_all", b"loaded the sampled suffix array");
                }
            }
        }
        if !parallel_done && load_flag & LOAD_SSA != 0 && load_flag & LOAD_SID != 0 {
            let mut buf = path.to_vec();
            buf.extend_from_slice(b".len.gz");
            if file_readable(&buf) {
                match crate::io::sid_read(&buf) {
                    None => {
                        if log::VERBOSE >= 1 {
                            let mut msg =
                                b"ERROR: failed to load sequence names and lengths from file \""
                                    .to_vec();
                            msg.extend_from_slice(&buf);
                            msg.extend_from_slice(b"\"\n");
                            log::elog(&msg);
                        }
                    }
                    Some(sid) => {
                        if sid.n_seq * 2 != f.acc[1] {
                            if log::VERBOSE >= 1 {
                                log::elog(b"ERROR: number of sequences do not match between BWT and the sequence list\n");
                            }
                        } else {
                            f.sid = Some(sid);
                        }
                    }
                }
                if log::VERBOSE >= 3 {
                    log::mlog("rb3_fmi_load_all", b"loaded the sequence names and lengths");
                }
            }
        }
        Ok(f)
    }
}

/// On SSA load failure, report the on-disk header (28-byte read only)
/// so a truncated/invalid huge sidecar is diagnosable without
/// re-reading the file (ADR-060).
fn log_ssa_header_info(path: &[u8]) {
    if let Some((m, n_ssa, file_len)) = Ssa::header_info(path) {
        let need: i128 = 28 + 8 * (m as i128) + 8 * (n_ssa as i128);
        let msg = format!(
            "ERROR: SSA header m={} n_ssa={} file_len={} expected_len={}\n",
            m, n_ssa, file_len, need
        )
        .into_bytes();
        log::elog(&msg);
    } else if log::VERBOSE >= 1 {
        log::elog(b"ERROR: SSA header unreadable or bad magic (first 28 bytes)\n");
    }
}

fn file_readable(path: &[u8]) -> bool {
    use std::os::unix::ffi::OsStrExt;
    let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
    p.exists()
}

// ---------------- conversions ----------------

pub fn enc_fmr2fmd(r: &MRope, cbits: i32) -> Rld {
    let cbits = if cbits <= 0 { 3 } else { cbits };
    let mut enc = RldEnc::new(ASIZE, cbits);
    r.for_each_leaf(&mut |block| {
        let mut pos = 0usize;
        while pos < block.len() {
            let (c, l) = crate::rle::dec1(block, &mut pos);
            enc.enc(l, c);
        }
    });
    enc.into_rld()
}

pub fn enc_fmd2fmr(e: &Rld, max_nodes: i32, block_len: i32) -> MRope {
    let max_nodes = if max_nodes <= 0 {
        crate::rope::ROPE_DEF_MAX_NODES
    } else {
        max_nodes
    };
    let block_len = if block_len <= 0 {
        crate::rope::ROPE_DEF_BLOCK_LEN
    } else {
        block_len
    };
    let mut r = MRope::new(max_nodes, block_len, crate::mrope::MR_SO_IO);
    let cnt: Vec<i64> = (0..7)
        .map(|i| if i < e.cnt.len() { e.cnt[i] as i64 } else { 0 })
        .collect();
    let mut d = Dec::new(e);
    let mut a: usize = 0;
    let mut off: i64 = 0;
    loop {
        let (l0, c) = d.dec();
        if l0 <= 0 {
            break;
        }
        let mut l = l0;
        while l > 0 && off + l > cnt[a + 1] && off <= cnt[a + 1] {
            let t = cnt[a + 1] - off;
            if t > 0 {
                r.r[a].insert_run(off - cnt[a], c as usize, t);
            }
            off += t;
            l -= t;
            a += 1;
        }
        if off + l <= cnt[a + 1] {
            r.r[a].insert_run(off - cnt[a], c as usize, l);
            off += l;
            while a < ASIZE && off == cnt[a + 1] {
                a += 1;
            }
        }
    }
    r
}

pub fn enc_plain2fmr(bwt: &[u8], max_nodes: i32, block_len: i32, n_threads: i32) -> MRope {
    let max_nodes = if max_nodes <= 0 {
        crate::rope::ROPE_DEF_MAX_NODES
    } else {
        max_nodes
    };
    let block_len = if block_len <= 0 {
        crate::rope::ROPE_DEF_BLOCK_LEN
    } else {
        block_len
    };
    let mut cnt = [0i64; 256];
    if n_threads > 1 && bwt.len() >= (1 << 20) {
        // ADR-069: chunked parallel counting (integer sums identical).
        let nch = (n_threads as usize).min(64);
        let cs = (bwt.len() + nch - 1) / nch;
        let partials: Vec<[i64; 256]> = pool_for(n_threads as usize).install(|| {
            bwt.par_chunks(cs)
                .map(|chunk| {
                    let mut c = [0i64; 256];
                    for &b in chunk {
                        c[b as usize] += 1;
                    }
                    c
                })
                .collect()
        });
        for p in &partials {
            for i in 0..256 {
                cnt[i] += p[i];
            }
        }
    } else {
        for &b in bwt {
            cnt[b as usize] += 1;
        }
    }
    let c6: i64 = cnt[6..].iter().sum();
    if c6 != 0 {
        log::assert_fail("fm-index.c:125: rb3_enc_plain2fmr: Assertion `c6 == 0'");
    }
    let mut r = MRope::new(max_nodes, block_len, crate::mrope::MR_SO_IO);
    let fill = |rope: &mut crate::rope::Rope, seg: &[u8]| {
        let mut i0 = 0usize;
        let mut i = 1usize;
        while i <= seg.len() {
            if i == seg.len() || seg[i0] != seg[i] {
                rope.insert_run(i0 as i64, seg[i0] as usize, (i - i0) as i64);
                i0 = i;
            }
            i += 1;
        }
    };
    if n_threads > 1 {
        // Buckets are disjoint ropes: fill in parallel like C's kt_for(6).
        let mut offsets = [0i64; 7];
        for c in 0..6 {
            offsets[c + 1] = offsets[c] + cnt[c];
        }
        pool_for(n_threads as usize).install(|| {
            r.r.par_iter_mut().enumerate().for_each(|(c, rope)| {
                let seg = &bwt[offsets[c] as usize..offsets[c + 1] as usize];
                fill(rope, seg);
            })
        });
    } else {
        for c in 0..6usize {
            let off: i64 = cnt[..c].iter().sum();
            let seg = &bwt[off as usize..(off + cnt[c]) as usize];
            fill(&mut r.r[c], seg);
        }
    }
    r
}

/// Shared raw pointer to the merge-rank array for parallel walks.
/// SAFETY: walks from distinct sentinel starts traverse disjoint LF-chain
/// segments (LF is a permutation; each position is visited by exactly one
/// walk), so concurrent accesses touch distinct elements only.
struct RbSync(*mut i64);
unsafe impl Send for RbSync {}
unsafe impl Sync for RbSync {}

// ---------------- merge ----------------

pub fn merge_plain(r: &mut MRope, seq: &[u8], n_threads: i32, coalesce: bool) {
    let aca = r.get_ac().0;
    let len = seq.len() as i64;
    let mut rb = vec![0i64; len as usize];
    // mg_rank_plain
    let mut acb = [0i64; 7];
    if n_threads > 1 && len >= (1 << 20) {
        // ADR-069: parallel pre-rank -- per-chunk symbol counts,
        // prefix bases, then parallel rb fill (identical values).
        let nch = (n_threads as usize).min(((len as usize) + (1 << 20) - 1) / (1 << 20));
        let cs = (seq.len() + nch - 1) / nch;
        let counts: Vec<[i64; 6]> = pool_for(n_threads as usize).install(|| {
            seq.par_chunks(cs)
                .map(|chunk| {
                    let mut c = [0i64; 6];
                    for &b in chunk {
                        c[b as usize] += 1;
                    }
                    c
                })
                .collect()
        });
        for a in 0..6 {
            acb[a + 1] = acb[a] + counts.iter().map(|c| c[a]).sum::<i64>();
        }
        let mut bases: Vec<[i64; 6]> = Vec::with_capacity(counts.len());
        let mut running = acb;
        for c in &counts {
            bases.push(running[..6].try_into().unwrap());
            for a in 0..6 {
                running[a] += c[a];
            }
        }
        pool_for(n_threads as usize).install(|| {
            rb.par_chunks_mut(cs)
                .zip(seq.par_chunks(cs))
                .zip(bases.par_iter())
                .for_each(|((rbchunk, seqchunk), base)| {
                    let mut cc = *base;
                    for (i, &b) in seqchunk.iter().enumerate() {
                        let a = b as usize;
                        rbchunk[i] = ((cc[a]) << 3) | a as i64;
                        cc[a] += 1;
                    }
                })
        });
    } else {
        let mut c = [0i64; 6];
        for &b in seq {
            c[b as usize] += 1;
        }
        for a in 0..6 {
            acb[a + 1] = acb[a] + c[a];
        }
        let mut cc = [0i64; 6];
        for (i, &b) in seq.iter().enumerate() {
            let a = b as usize;
            rb[i] = ((acb[a] + cc[a]) << 3) | a as i64;
            cc[a] += 1;
        }
    }
    let aca1 = aca[1];
    let do_walk = |rb_ptr: &RbSync, r: &MRope, p: i64, aca: &[i64; 7]| {
        let mut ka = aca1;
        let mut kb = p;
        let mut last_c: i64 = 0;
        loop {
            // SAFETY: disjoint LF chains (see RbSync).
            let cur = unsafe { *rb_ptr.0.add(kb as usize) };
            let c = (cur & 7) as i32;
            let rr = cur >> 3;
            unsafe {
                *rb_ptr.0.add(kb as usize) = ((ka + kb) << 6) | ((c as i64) << 3) | last_c;
            }
            last_c = c as i64;
            if c == 0 {
                break;
            }
            kb = rr;
            let mut oa = [0i64; 6];
            r.rank1a(ka, &mut oa);
            ka = aca[c as usize] + oa[c as usize];
        }
    };
    if n_threads > 1 && acb[1] > 1 {
        let rb_ptr = RbSync(rb.as_mut_ptr());
        let r_ref = &*r;
        pool_for(n_threads as usize).install(|| {
            (0..acb[1]).into_par_iter().for_each(|p| {
                do_walk(&rb_ptr, r_ref, p, &aca);
            })
        });
    } else {
        let rb_ptr = RbSync(rb.as_mut_ptr());
        for p in 0..acb[1] {
            do_walk(&rb_ptr, r, p, &aca);
        }
    }
    if log::VERBOSE >= 3 {
        log::mlog(
            "rb3_fmi_merge_plain",
            format!("caculated ranks for {} symbols", acb[6]).as_bytes(),
        );
    }
    let do_insert = |rope: &mut crate::rope::Rope, c: usize, rb: &[i64]| {
        let mut i = acb[c];
        while i < acb[c + 1] {
            let x = rb[i as usize];
            if (x & 7) as usize != c {
                log::assert_fail("fm-index.c:246: worker_mgins: Assertion `(x&7) == c'");
            }
            // ADR-071: coalesce consecutive same-char contiguous
            // inserts into one insert_run (canonical FMD/Plain
            // outputs only; tree shape may differ from per-symbol
            // inserts, sequence identical).
            let pos = (x >> 6) - (aca[c] + acb[c]);
            let ch = ((x >> 3) & 7) as usize;
            let mut len: i64 = 1;
            i += 1;
            if coalesce {
                while i < acb[c + 1] {
                    let x2 = rb[i as usize];
                    if ((x2 >> 3) & 7) as usize != ch
                        || (x2 >> 6) - (aca[c] + acb[c]) != pos + len
                    {
                        break;
                    }
                    len += 1;
                    i += 1;
                }
            }
            rope.insert_run(pos, ch, len);
        }
    };
    if n_threads > 1 {
        let rb_ref = &rb;
        pool_for(n_threads as usize).install(|| {
            r.r.par_iter_mut()
                .enumerate()
                .for_each(|(c, rope)| do_insert(rope, c, rb_ref))
        });
    } else {
        for c in 0..6usize {
            do_insert(&mut r.r[c], c, &rb);
        }
    }
    if log::VERBOSE >= 3 {
        log::mlog(
            "rb3_fmi_merge_plain",
            format!("inserted {} symbols", acb[6]).as_bytes(),
        );
    }
}

pub fn merge_fmi(r: &mut MRope, fb: &Fmi, n_threads: i32) {
    let aca = r.get_ac().0;
    let acb = fb.acc;
    let mut rb = vec![0i64; acb[6] as usize];
    let do_walk = |rb_ptr: &RbSync, r: &MRope, fb: &Fmi, p: i64, aca: &[i64; 7]| {
        let mut ka = aca[1];
        let mut kb = p;
        let mut last_c: i64 = 0;
        loop {
            let mut ob = [0i64; 6];
            let c = fb.rank1a(kb, &mut ob);
            // SAFETY: disjoint LF chains (see RbSync).
            unsafe {
                *rb_ptr.0.add(kb as usize) = ((ka + kb) << 6) | ((c as i64) << 3) | last_c;
            }
            last_c = c as i64;
            if c == 0 {
                break;
            }
            kb = fb.acc[c as usize] + ob[c as usize];
            let mut oa = [0i64; 6];
            r.rank1a(ka, &mut oa);
            ka = aca[c as usize] + oa[c as usize];
        }
    };
    if n_threads > 1 && acb[1] > 1 {
        let rb_ptr = RbSync(rb.as_mut_ptr());
        let r_ref = &*r;
        pool_for(n_threads as usize).install(|| {
            (0..acb[1]).into_par_iter().for_each(|p| {
                do_walk(&rb_ptr, r_ref, fb, p, &aca);
            })
        });
    } else {
        let rb_ptr = RbSync(rb.as_mut_ptr());
        for p in 0..acb[1] {
            do_walk(&rb_ptr, r, fb, p, &aca);
        }
    }
    if log::VERBOSE >= 3 {
        log::mlog(
            "rb3_fmi_merge",
            format!("caculated ranks for {} symbols", acb[6]).as_bytes(),
        );
    }
    let do_insert = |rope: &mut crate::rope::Rope, c: usize, rb: &[i64]| {
        let mut i = acb[c];
        while i < acb[c + 1] {
            let x = rb[i as usize];
            if (x & 7) as usize != c {
                log::assert_fail("fm-index.c:246: worker_mgins: Assertion `(x&7) == c'");
            }
            rope.insert_run((x >> 6) - (aca[c] + acb[c]), ((x >> 3) & 7) as usize, 1);
            i += 1;
        }
    };
    if n_threads > 1 {
        let rb_ref = &rb;
        pool_for(n_threads as usize).install(|| {
            r.r.par_iter_mut()
                .enumerate()
                .for_each(|(c, rope)| do_insert(rope, c, rb_ref))
        });
    } else {
        for c in 0..6usize {
            do_insert(&mut r.r[c], c, &rb);
        }
    }
    if log::VERBOSE >= 3 {
        log::mlog(
            "rb3_fmi_merge",
            format!("inserted {} symbols", acb[6]).as_bytes(),
        );
    }
}

// ---------------- SMEM (original / ORI) ----------------

pub fn smem1_ori(
    f: &Fmi,
    min_occ: i64,
    min_len: i64,
    len: i64,
    q: &[u8],
    x: i64,
    mem: &mut Vec<Sai>,
    curr: &mut Vec<Sai>,
    prev: &mut Vec<Sai>,
) -> i64 {
    if len > i32::MAX as i64 {
        log::assert_fail("fm-index.c:422: rb3_fmd_smem1: Assertion `len <= INT32_MAX'");
    }
    if x < 0 || x >= len {
        // C reads q[x] out of bounds / dereferences empty curr on len==0 queries
        crate::log::crash_segv();
    }
    let oldn = mem.len();
    let mut ik = f.set_intv(q[x as usize] as usize);
    ik.info = x + 1;
    if ik.size == 0 {
        return x + 1;
    }
    curr.clear();
    let mut i = x + 1;
    while i < len {
        let c = comp(q[i as usize] as i32) as usize;
        let ok = f.extend(&ik, false);
        if ok[c].size != ik.size {
            curr.push(ik);
            if ok[c].size < min_occ {
                break;
            }
        }
        ik = ok[c];
        ik.info = i + 1;
        i += 1;
    }
    if i == len {
        curr.push(ik);
    }
    curr.reverse();
    if curr.is_empty() {
        crate::log::crash_segv();
    }
    let ret = curr[0].info;
    std::mem::swap(&mut *curr, &mut *prev);
    // now curr = old curr (reversed candidates), prev = old prev (empty-ish); C swaps pointers:
    // after swap, C's curr points to the reversed list, prev to the other buffer.
    // In Rust we swapped contents: curr(now) holds candidates; prev holds stale. Next loop uses prev as source.
    // To match C variable roles post-swap, we need curr=source list. Our swap exchanged buffers so
    // the *variables* curr/prev still refer to same buffers as C's pointers after swap. Good.
    let mut i = x - 1;
    loop {
        let c: i32 = if i < 0 { 0 } else { q[i as usize] as i32 };
        curr.clear();
        for j in 0..prev.len() {
            let p = prev[j];
            let ok = f.extend_plain(&p, true);
            if c == 0 || ok[c as usize].size < min_occ {
                if curr.is_empty()
                    && (p.info as i32) as i64 - i > min_len
                    && (mem.len() == oldn || i + 1 < (mem[mem.len() - 1].info >> 32))
                {
                    let mut qq = p;
                    qq.info |= (i + 1) << 32;
                    mem.push(qq);
                }
            } else if curr.is_empty() || ok[c as usize].size != curr[curr.len() - 1].size {
                let mut oc = ok[c as usize];
                oc.info = p.info;
                curr.push(oc);
            }
        }
        if curr.is_empty() {
            break;
        }
        std::mem::swap(&mut *curr, &mut *prev);
        i -= 1;
        if i < -1 {
            break;
        }
    }
    mem[oldn..].reverse();
    ret
}

pub fn smem_ori(f: &Fmi, len: i64, q: &[u8], min_occ: i64, min_len: i64) -> Vec<Sai> {
    let mut mem: Vec<Sai> = Vec::new();
    let mut curr: Vec<Sai> = Vec::new();
    let mut prev: Vec<Sai> = Vec::new();
    let mut x: i64 = 0;
    loop {
        x = smem1_ori(
            f, min_occ, min_len, len, q, x, &mut mem, &mut curr, &mut prev,
        );
        if x >= len {
            break;
        }
    }
    mem
}

// ---------------- SMEM TG ----------------

pub fn smem1_tg(
    f: &Fmi,
    min_occ: i64,
    min_len: i64,
    len: i64,
    q: &[u8],
    x: i64,
    mem: &mut Vec<Sai>,
    check_long: bool,
) -> i64 {
    if len > i32::MAX as i64 {
        log::assert_fail("fm-index.c:488: rb3_fmd_smem1_TG: Assertion `len <= INT32_MAX'");
    }
    if len - x < min_len {
        return len;
    }
    let mut ik = f.set_intv(q[(x + min_len - 1) as usize] as usize);
    let mut i = x + min_len - 2;
    while i >= x {
        let c = q[i as usize] as usize;
        let ok = f.extend(&ik, true);
        if ok[c].size < min_occ {
            break;
        }
        ik = ok[c];
        i -= 1;
    }
    if i >= x {
        return i + 1;
    }
    if check_long {
        return -1;
    }
    let mut j = x + min_len;
    while j < len {
        let c = comp(q[j as usize] as i32) as usize;
        let ok = f.extend(&ik, false);
        if ok[c].size < min_occ {
            break;
        }
        ik = ok[c];
        j += 1;
    }
    let mut p = ik;
    p.info = (((x as u64) << 32) | (j as u64)) as i64;
    mem.push(p);
    if j == len {
        return len;
    }
    let mut ik2 = f.set_intv(q[j as usize] as usize);
    let mut i2 = j - 1;
    while i2 > x {
        let c = q[i2 as usize] as usize;
        let ok = f.extend_plain(&ik2, true);
        if ok[c].size < min_occ {
            break;
        }
        ik2 = ok[c];
        i2 -= 1;
    }
    i2 + 1
}

pub fn smem_tg(f: &Fmi, len: i64, q: &[u8], min_occ: i64, min_len: i64) -> Vec<Sai> {
    let mut mem: Vec<Sai> = Vec::new();
    let mut x: i64 = 0;
    loop {
        x = smem1_tg(f, min_occ, min_len, len, q, x, &mut mem, false);
        if x >= len {
            break;
        }
    }
    mem
}

pub fn smem_present(f: &Fmi, len: i64, q: &[u8], min_len: i64) -> bool {
    let mut mem: Vec<Sai> = Vec::new();
    let mut x: i64 = 0;
    loop {
        x = smem1_tg(f, 1, min_len, len, q, x, &mut mem, true);
        if x < 0 {
            return true;
        }
        if x >= len {
            break;
        }
    }
    false
}
