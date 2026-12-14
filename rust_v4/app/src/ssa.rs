//! ssa.c: sampled suffix array generation, I/O, single/multi locate.

use crate::fm_index::{Fmi, Pos};
use crate::ksort;

type SsaWrites = (Vec<(usize, u64)>, Vec<(usize, u64)>);

pub struct Ssa {
    pub ss: i32,
    pub ms: i32,
    pub m: i64,
    pub n_ssa: i64,
    pub r2i: SsaArr,
    pub ssa: SsaArr,
}

/// Sampled-SA array storage: owned `Vec<u64>` (generated or owned
/// restore, the original path) or an mmap-backed byte slice
/// (`restore_mmap_file`, ADR-058) with unaligned LE reads.
pub enum SsaArr {
    Owned(Vec<u64>),
    Mapped(std::sync::Arc<memmap2::Mmap>, usize, usize),
}

impl SsaArr {
    pub fn len(&self) -> usize {
        match self {
            SsaArr::Owned(v) => v.len(),
            SsaArr::Mapped(_, _, n) => *n,
        }
    }

    pub fn get(&self, i: usize) -> u64 {
        match self {
            SsaArr::Owned(v) => v[i],
            SsaArr::Mapped(m, off, _) => {
                let b = &m[*off + i * 8..*off + i * 8 + 8];
                u64::from_le_bytes(b.try_into().unwrap())
            }
        }
    }

    pub fn set(&mut self, i: usize, val: u64) {
        match self {
            SsaArr::Owned(v) => v[i] = val,
            SsaArr::Mapped(_, _, _) => panic!("set on mmap-backed SsaArr"),
        }
    }
}

/// Outcome of an mmap restore attempt: the mapping could not be
/// created (`Unavailable`, owned fallback applies), the mapping was
/// created but the header is invalid (`Invalid`, owned fallback
/// would reject the same header), or the SSA loaded.
enum MmapAttempt {
    Loaded(Ssa),
    Invalid,
    Unavailable,
}

fn mask_of(ss: i32) -> i64 {
    // C: (1<<ss)-1 in i32
    (1i32.wrapping_shl(ss as u32).wrapping_sub(1)) as i64
}

pub fn gen(f: &Fmi, ssa_shift: i32, n_threads: i32) -> Ssa {
    let m = f.acc[1];
    let mut ms: i32 = 1;
    while (1i64.wrapping_shl(ms as u32)) < m {
        ms += 1;
    }
    let n_ssa = (f.acc[6] - f.acc[1] + (1i64.wrapping_shl(ssa_shift as u32)) - 1)
        >> (ssa_shift as u32 & 63);
    let mut sa = Ssa {
        ss: ssa_shift,
        ms,
        m,
        n_ssa,
        r2i: SsaArr::Owned(vec![0u64; m.max(0) as usize]),
        ssa: SsaArr::Owned(vec![0u64; n_ssa.max(0) as usize]),
    };
    let mask = mask_of(ssa_shift);
    // Permutation path for large indexes: build LF perm in one sequential
    // pass over the BWT (runs), then walks are O(1) array lookups.
    // BWT[k]==0 iff LF(k) < acc[1], so no symbol array is needed.
    let total = f.acc[6];
    if (1_000_000..=64_000_000).contains(&total) {
        let mut perm = vec![0u32; total as usize];
        {
            let mut occ = [0i64; 6];
            let mut pos: usize = 0;
            let acc = f.acc;
            macro_rules! fill_run {
                ($c:expr, $l:expr) => {{
                    let c = $c as usize;
                    let l = $l as i64;
                    let base = (acc[c] + occ[c]) as u32;
                    for j in 0..l as u32 {
                        perm[pos + j as usize] = base + j;
                    }
                    occ[c] += l;
                    pos += l as usize;
                }};
            }
            match &f.kind {
                crate::fm_index::FmiKind::Fmd(e) => {
                    let mut d = crate::rld0::Dec::new(e);
                    loop {
                        let (l, c) = d.dec();
                        if l <= 0 {
                            break;
                        }
                        fill_run!(c, l);
                    }
                }
                crate::fm_index::FmiKind::Fmr(r) => {
                    r.for_each_leaf(&mut |block| {
                        let mut ppos = 0usize;
                        while ppos < block.len() {
                            let (c, l) = crate::rle::dec1(block, &mut ppos);
                            fill_run!(c, l);
                        }
                    });
                }
            }
        }
        let acc1 = f.acc[1];
        // Interleaved walks: 8 independent LF chains stepped round-robin
        // per thread to hide perm[] latency (memory-level parallelism).
        struct Walker {
            k0: i64,
            k: i64,
            l: i64,
            buf: Vec<(usize, i64)>,
        }
        let run_range = |lo: i64,
                         hi: i64,
                         ssa_local: &mut Vec<(usize, u64)>,
                         r2i_local: &mut Vec<(usize, u64)>| {
            let mut active: Vec<Walker> = Vec::new();
            let mut next_k0 = lo;
            while next_k0 < hi || !active.is_empty() {
                while active.len() < 8 && next_k0 < hi {
                    active.push(Walker {
                        k0: next_k0,
                        k: next_k0,
                        l: 0,
                        buf: Vec::new(),
                    });
                    next_k0 += 1;
                }
                let mut i = 0usize;
                while i < active.len() {
                    let done = {
                        let w = &mut active[i];
                        w.l += 1;
                        let knew = perm[w.k as usize] as i64;
                        let c_zero = knew < acc1;
                        w.k = knew;
                        if !c_zero {
                            if ((knew - acc1) & mask) == 0 {
                                let x = (knew - acc1) >> (ssa_shift as u32 & 63);
                                if x >= sa.n_ssa {
                                    crate::log::assert_fail(
                                        "ssa.c:30: ssa_gen1: Assertion `x < sa->n_ssa'",
                                    );
                                }
                                if x >= 0 {
                                    w.buf.push((x as usize, w.l));
                                }
                            }
                        } else {
                            r2i_local.push((knew as usize, w.k0 as u64));
                        }
                        c_zero
                    };
                    if done {
                        let w = active.swap_remove(i);
                        for (x, stored) in w.buf {
                            ssa_local.push((
                                x,
                                (((w.l - 1 - stored).wrapping_shl(ms as u32)) | w.k0) as u64,
                            ));
                        }
                    } else {
                        i += 1;
                    }
                }
            }
        };
        let n_thr = (n_threads.max(1) as usize).min(m.max(0) as usize);
        if n_thr > 1 {
            let chunk = (m as usize).div_ceil(n_thr);
            let results: Vec<SsaWrites> = std::thread::scope(|scope| {
                let mut handles = Vec::new();
                for t in 0..n_thr {
                    let lo = (t * chunk) as i64;
                    let hi = ((t + 1) * chunk).min(m as usize) as i64;
                    if lo >= hi {
                        continue;
                    }
                    handles.push(scope.spawn(move || {
                        let mut sw_: Vec<(usize, u64)> = Vec::new();
                        let mut rw_: Vec<(usize, u64)> = Vec::new();
                        run_range(lo, hi, &mut sw_, &mut rw_);
                        (sw_, rw_)
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            for (sw_, rw_) in results {
                for (x, v) in sw_ {
                    sa.ssa.set(x, v);
                }
                for (x, v) in rw_ {
                    sa.r2i.set(x, v);
                }
            }
        } else {
            let mut sw_: Vec<(usize, u64)> = Vec::new();
            let mut rw_: Vec<(usize, u64)> = Vec::new();
            run_range(0, m, &mut sw_, &mut rw_);
            for (x, v) in sw_ {
                sa.ssa.set(x, v);
            }
            for (x, v) in rw_ {
                sa.r2i.set(x, v);
            }
        }
        return sa;
    }
    // Parallel path (C uses kt_for): walks from distinct sentinel starts
    // write disjoint ssa[]/r2i[] slots (LF cycles partition SA positions),
    // so per-thread write lists merge identically in any order.
    let n_thr = (n_threads.max(1) as usize).min(m.max(0) as usize);
    if n_thr > 1 && f.acc[6] - f.acc[1] >= 1_000_000 {
        let chunk = (m as usize).div_ceil(n_thr);
        let n_ssa_local = sa.n_ssa;
        let acc1 = f.acc[1];
        let results: Vec<SsaWrites> = std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for t in 0..n_thr {
                let lo = (t * chunk) as i64;
                let hi = ((t + 1) * chunk).min(m as usize) as i64;
                if lo >= hi {
                    continue;
                }
                handles.push(scope.spawn(move || {
                    let mut ok = [0i64; 6];
                    let mut ssa_w: Vec<(usize, u64)> = Vec::new();
                    let mut r2i_w: Vec<(usize, u64)> = Vec::new();
                    for k0 in lo..hi {
                        let mut buf: Vec<(usize, i64)> = Vec::new();
                        let mut k = k0;
                        let mut l: i64 = 0;
                        loop {
                            l += 1;
                            let c = f.rank1a(k, &mut ok);
                            k = f.acc[c as usize] + ok[c as usize];
                            if c != 0 {
                                if ((k - acc1) & mask) == 0 {
                                    let x = (k - acc1) >> (ssa_shift as u32 & 63);
                                    if x >= n_ssa_local {
                                        crate::log::assert_fail(
                                            "ssa.c:30: ssa_gen1: Assertion `x < sa->n_ssa'",
                                        );
                                    }
                                    if x >= 0 {
                                        buf.push((x as usize, l));
                                    }
                                }
                            } else {
                                r2i_w.push((k as usize, k0 as u64));
                            }
                            if c == 0 {
                                break;
                            }
                        }
                        for (x, stored) in buf {
                            ssa_w.push((
                                x,
                                (((l - 1 - stored).wrapping_shl(ms as u32)) | k0) as u64,
                            ));
                        }
                    }
                    (ssa_w, r2i_w)
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for (ssa_w, r2i_w) in results {
            for (x, v) in ssa_w {
                sa.ssa.set(x, v);
            }
            for (x, v) in r2i_w {
                sa.r2i.set(x, v);
            }
        }
        return sa;
    }
    let mut ok = [0i64; 6];
    for k0 in 0..m {
        let mut buf: Vec<usize> = Vec::new();
        let mut k = k0;
        let mut l: i64 = 0;
        loop {
            l += 1;
            let c = f.rank1a(k, &mut ok);
            k = f.acc[c as usize] + ok[c as usize];
            if c != 0 {
                if ((k - f.acc[1]) & mask) == 0 {
                    let x = (k - f.acc[1]) >> (ssa_shift as u32 & 63);
                    if x >= sa.n_ssa {
                        crate::log::assert_fail("ssa.c:30: ssa_gen1: Assertion `x < sa->n_ssa'");
                    }
                    if x >= 0 {
                        sa.ssa.set(x as usize, l as u64);
                        buf.push(x as usize);
                    }
                }
            } else {
                sa.r2i.set(k as usize, k0 as u64);
            }
            if c == 0 {
                break;
            }
        }
        for &x in &buf {
            let stored = sa.ssa.get(x) as i64;
            sa.ssa.set(x, (((l - 1 - stored).wrapping_shl(ms as u32)) | k0) as u64);
        }
    }
    sa
}

impl Ssa {
    pub fn dump_bytes(&self) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(b"SSA\x01");
        out.extend_from_slice(&(self.ss as u32).to_le_bytes());
        out.extend_from_slice(&(self.ms as u32).to_le_bytes());
        out.extend_from_slice(&self.m.to_le_bytes());
        out.extend_from_slice(&self.n_ssa.to_le_bytes());
        for i in 0..self.r2i.len() {
            out.extend_from_slice(&self.r2i.get(i).to_le_bytes());
        }
        for i in 0..self.ssa.len() {
            out.extend_from_slice(&self.ssa.get(i).to_le_bytes());
        }
        out
    }

    pub fn restore_data(data: &[u8]) -> Option<Ssa> {
        if data.len() < 4 || &data[..4] != b"SSA\x01" {
            return None;
        }
        let rd32 = |pos: usize| -> u32 {
            let mut b = [0u8; 4];
            if pos + 4 <= data.len() {
                b.copy_from_slice(&data[pos..pos + 4]);
            }
            u32::from_le_bytes(b)
        };
        let rd64 = |pos: usize| -> u64 {
            let mut b = [0u8; 8];
            if pos + 8 <= data.len() {
                b.copy_from_slice(&data[pos..pos + 8]);
            }
            u64::from_le_bytes(b)
        };
        let ss = rd32(4) as i32;
        let ms = rd32(8) as i32;
        let m = rd64(12) as i64;
        let n_ssa = rd64(20) as i64;
        if m < 0 || n_ssa < 0 {
            return None;
        }
        // No arbitrary size cap (the previous 1e9 limit rejected valid
        // core_nt-scale SSA files, ADR-060); instead require the
        // declared arrays to fit in the input, which also bounds the
        // allocations below by the input size.
        let need = 28usize
            .checked_add((m as usize).checked_mul(8)?)?
            .checked_add((n_ssa as usize).checked_mul(8)?)?;
        if data.len() < need {
            return None;
        }
        let mut r2i = vec![0u64; m as usize];
        for i in 0..m as usize {
            r2i[i] = rd64(28 + i * 8);
        }
        let mut ssa = vec![0u64; n_ssa as usize];
        for i in 0..n_ssa as usize {
            ssa[i] = rd64(28 + (m as usize) * 8 + i * 8);
        }
        Some(Ssa {
            ss,
            ms,
            m,
            n_ssa,
            r2i: SsaArr::Owned(r2i),
            ssa: SsaArr::Owned(ssa),
        })
    }

    pub fn restore_file(path: &[u8]) -> Option<Ssa> {
        let data = crate::mrope::read_all_file_or_stdin(path)?;
        Ssa::restore_data(&data)
    }

    /// mmap-backed restore (ADR-058): header parse only, arrays are
    /// slices over the mapping; pages fault in on demand during
    /// locates instead of a full single-threaded read+copy at load.
    /// No arbitrary size cap (ADR-060): the declared arrays must fit
    /// in the mapping, checked with overflow-checked arithmetic.
    #[allow(dead_code)] // exercised by tests; load path uses _or_file
    pub fn restore_mmap_file(path: &[u8]) -> Option<Ssa> {
        match Self::restore_mmap_attempt(path) {
            MmapAttempt::Loaded(sa) => Some(sa),
            _ => None,
        }
    }

    fn restore_mmap_attempt(path: &[u8]) -> MmapAttempt {
        if cfg!(not(target_endian = "little")) || path == b"-" {
            return MmapAttempt::Unavailable;
        }
        use std::os::unix::ffi::OsStrExt;
        let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
        let file = match std::fs::File::open(p) {
            Ok(f) => f,
            Err(_) => return MmapAttempt::Unavailable,
        };
        let mmap = match unsafe { memmap2::Mmap::map(&file) } {
            Ok(m) => m,
            Err(_) => return MmapAttempt::Unavailable,
        };
        if mmap.len() < 28 || &mmap[0..4] != b"SSA\x01" {
            return MmapAttempt::Invalid;
        }
        let rd32 = |pos: usize| -> u32 {
            u32::from_le_bytes(mmap[pos..pos + 4].try_into().unwrap())
        };
        let rd64 = |pos: usize| -> u64 {
            u64::from_le_bytes(mmap[pos..pos + 8].try_into().unwrap())
        };
        let ss = rd32(4) as i32;
        let ms = rd32(8) as i32;
        let m = rd64(12) as i64;
        let n_ssa = rd64(20) as i64;
        if m < 0 || n_ssa < 0 {
            return MmapAttempt::Invalid;
        }
        let need = match 28usize
            .checked_add((m as usize).checked_mul(8).unwrap_or(usize::MAX))
            .and_then(|x| x.checked_add((n_ssa as usize).checked_mul(8).unwrap_or(usize::MAX)))
        {
            Some(n) => n,
            None => return MmapAttempt::Invalid,
        };
        if mmap.len() < need {
            return MmapAttempt::Invalid;
        }
        let map = std::sync::Arc::new(mmap);
        MmapAttempt::Loaded(Ssa {
            ss,
            ms,
            m,
            n_ssa,
            r2i: SsaArr::Mapped(map.clone(), 28, m as usize),
            ssa: SsaArr::Mapped(map, 28 + (m as usize) * 8, n_ssa as usize),
        })
    }

    /// mmap restore with the original owned restore as fallback
    /// (legacy code path preserved verbatim above). When the mapping
    /// was created but the header is invalid, the owned parser would
    /// reject the same header, so fail fast instead of re-reading a
    /// multi-GB file only to reject it again (ADR-060).
    pub fn restore_mmap_or_file(path: &[u8]) -> Option<Ssa> {
        if path != b"-" {
            match Self::restore_mmap_attempt(path) {
                MmapAttempt::Loaded(sa) => return Some(sa),
                MmapAttempt::Invalid => return None,
                MmapAttempt::Unavailable => {}
            }
        }
        Self::restore_file(path)
    }

    /// Header-only diagnostics for load-failure reporting: reads the
    /// first 28 bytes (never the whole file) and returns
    /// (m, n_ssa, file_len) when the magic matches.
    pub fn header_info(path: &[u8]) -> Option<(i64, i64, u64)> {
        use std::io::Read;
        use std::os::unix::ffi::OsStrExt;
        let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
        let mut f = std::fs::File::open(p).ok()?;
        let file_len = f.metadata().ok()?.len();
        let mut h = [0u8; 28];
        f.read_exact(&mut h).ok()?;
        if &h[0..4] != b"SSA\x01" {
            return None;
        }
        let m = i64::from_le_bytes(h[12..20].try_into().ok()?);
        let n_ssa = i64::from_le_bytes(h[20..28].try_into().ok()?);
        Some((m, n_ssa, file_len))
    }
}

#[derive(Clone, Copy)]
struct Intv {
    off: i64,
    lo: i64,
    hi: i64,
}

fn intv_lt(a: &Intv, b: &Intv) -> bool {
    (a.hi - a.lo) < (b.hi - b.lo)
}

fn add_intv(
    ssa: &Ssa,
    heap: &mut Vec<Intv>,
    out: &mut Vec<Pos>,
    max_sa: i64,
    n0: i64,
    lo_in: i64,
    hi: i64,
    off: i64,
) {
    let ss = ssa.ss as u32 & 63;
    let mut lo = lo_in;
    let mut k = ((lo - n0) >> ss << ss) + n0;
    if out.len() as i64 == max_sa {
        return;
    }
    while k < hi {
        let l = ((k - n0) >> ss) as usize;
        if k >= lo {
            if l < ssa.ssa.len() {
                let sid_mask: u64 = (1u64.wrapping_shl(ssa.ms as u32)).wrapping_sub(1);
                let sv = ssa.ssa.get(l);
                out.push(Pos {
                    sid: (sv & sid_mask) as i64,
                    pos: off + (sv >> (ssa.ms as u32 & 63)) as i64,
                });
            }
            if out.len() as i64 == max_sa {
                return;
            }
            if lo < k {
                heap.push(Intv { off, lo, hi: k });
                let n = heap.len();
                ksort::heapup(n, heap, &intv_lt);
            }
            lo = k + 1;
        }
        k += 1i64.wrapping_shl(ss);
    }
    heap.push(Intv { off, lo, hi });
    let n = heap.len();
    ksort::heapup(n, heap, &intv_lt);
}

/// Single-row locate (C rb3_ssa): Pos for SA row k, or None if out of range.
pub fn single(f: &Fmi, sa: &Ssa, k_in: i64) -> Option<Pos> {
    if k_in < 0 || k_in >= f.acc[6] {
        return None;
    }
    let ss = (sa.ss as u32) & 63;
    let mask: i64 = (1i64.wrapping_shl(ss)).wrapping_sub(1);
    let mut k = k_in;
    let mut x: i64 = 0;
    let mut ok = [0i64; 6];
    while k < f.acc[1] || ((k - f.acc[1]) & mask) != 0 {
        let c = f.rank1a(k, &mut ok);
        if c < 0 {
            return None;
        }
        x += 1;
        k = f.acc[c as usize] + ok[c as usize];
        if c == 0 {
            return Some(Pos {
                sid: sa.r2i.get(k as usize) as i64,
                pos: x - 1,
            });
        }
    }
    let l = ((k - f.acc[1]) >> ss) as usize;
    let sid_mask: u64 = (1u64.wrapping_shl((sa.ms as u32) & 63)).wrapping_sub(1);
    let sv = sa.ssa.get(l);
    Some(Pos {
        sid: (sv & sid_mask) as i64,
        pos: x + (sv >> ((sa.ms as u32) & 63)) as i64,
    })
}

/// Locate every row in [lo, hi) (up to cap rows), returning (Pos, row) pairs.
pub fn locate_rows(f: &Fmi, sa: &Ssa, lo: i64, hi: i64, cap: i64) -> Vec<(Pos, i64)> {
    let mut out = Vec::new();
    let end = hi.min(lo + cap.max(0));
    for k in lo..end {
        if let Some(p) = single(f, sa, k) {
            out.push((p, k));
        }
    }
    out
}


pub fn multi(f: &Fmi, sa: &Ssa, lo: i64, hi: i64, max_sa: i64) -> Vec<Pos> {
    if max_sa == 0 || lo >= hi {
        return Vec::new();
    }
    let max_sa = max_sa.min(hi - lo);
    let mut out: Vec<Pos> = Vec::new();
    let mut heap: Vec<Intv> = Vec::new();
    let n0 = f.acc[1];
    add_intv(sa, &mut heap, &mut out, max_sa, n0, lo, hi, 0);
    while !heap.is_empty() && (out.len() as i64) < max_sa {
        let x = heap[0];
        let last = heap.pop().unwrap();
        if !heap.is_empty() {
            heap[0] = last;
            let n = heap.len();
            ksort::heapdown(0, n, &mut heap, &intv_lt);
        }
        let (mut ok, mut ol) = ([0i64; 6], [0i64; 6]);
        f.rank2a_cached(x.lo, x.hi, &mut ok, &mut ol);
        let mut l = ok[0];
        while l < ol[0] {
            out.push(Pos {
                sid: sa.r2i.get(l as usize) as i64,
                pos: x.off,
            });
            if out.len() as i64 == max_sa {
                return out;
            }
            l += 1;
        }
        for c in 1..6i32 {
            if ok[c as usize] < ol[c as usize] {
                add_intv(
                    sa,
                    &mut heap,
                    &mut out,
                    max_sa,
                    n0,
                    f.acc[c as usize] + ok[c as usize],
                    f.acc[c as usize] + ol[c as usize],
                    x.off + 1,
                );
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Seek, SeekFrom, Write};

    fn header(m: i64, n_ssa: i64) -> Vec<u8> {
        let mut h = Vec::with_capacity(28);
        h.extend_from_slice(b"SSA\x01");
        h.extend_from_slice(&8u32.to_le_bytes());
        h.extend_from_slice(&31u32.to_le_bytes());
        h.extend_from_slice(&m.to_le_bytes());
        h.extend_from_slice(&n_ssa.to_le_bytes());
        h
    }

    fn tmp_path(tag: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("rb3_ssa_test_{}_{}.ssa", tag, std::process::id()))
    }

    /// ADR-060: a valid SSA claiming more than the old 1e9-entry cap
    /// must mmap-load (sparse file; only header/edge pages touched).
    #[test]
    fn mmap_restore_accepts_over_cap_sizes() {
        let m: i64 = 1_000_000_001;
        let n_ssa: i64 = 3;
        let need = 28u64 + 8 * m as u64 + 8 * n_ssa as u64;
        let path = tmp_path("big");
        {
            let mut f = std::fs::File::create(&path).unwrap();
            f.write_all(&header(m, n_ssa)).unwrap();
            f.set_len(need).unwrap();
            f.seek(SeekFrom::Start(28)).unwrap();
            f.write_all(&42u64.to_le_bytes()).unwrap();
            f.seek(SeekFrom::Start(28 + 8 * (m as u64 - 1))).unwrap();
            f.write_all(&43u64.to_le_bytes()).unwrap();
            f.seek(SeekFrom::Start(28 + 8 * m as u64)).unwrap();
            f.write_all(&44u64.to_le_bytes()).unwrap();
        }
        let pb = path.as_os_str().as_encoded_bytes();
        let sa = Ssa::restore_mmap_file(pb).expect("over-cap mmap restore");
        assert_eq!(sa.m, m);
        assert_eq!(sa.n_ssa, n_ssa);
        assert_eq!(sa.r2i.len(), m as usize);
        assert_eq!(sa.r2i.get(0), 42);
        assert_eq!(sa.r2i.get(m as usize - 1), 43);
        assert_eq!(sa.ssa.get(0), 44);
        assert_eq!(Ssa::header_info(pb), Some((m, n_ssa, need)));
        drop(sa);
        let _ = std::fs::remove_file(&path);
    }

    /// ADR-060: truncated/inconsistent headers fail fast (no huge
    /// allocation, no whole-file owned re-read on the mmap path).
    #[test]
    fn restore_rejects_truncated_headers() {
        // Owned parser: header claims 2e9 entries, input is 28 bytes.
        assert!(Ssa::restore_data(&header(2_000_000_000, 5)).is_none());
        // Negative counts.
        assert!(Ssa::restore_data(&header(-1, 5)).is_none());
        // Mmap path: small file, huge claim -> Invalid -> None, and
        // header_info reports the mismatch for diagnostics.
        let path = tmp_path("trunc");
        {
            let mut f = std::fs::File::create(&path).unwrap();
            f.write_all(&header(2_000_000_000, 5)).unwrap();
        }
        let pb = path.as_os_str().as_encoded_bytes();
        assert!(Ssa::restore_mmap_or_file(pb).is_none());
        assert_eq!(Ssa::header_info(pb), Some((2_000_000_000, 5, 28)));
        let _ = std::fs::remove_file(&path);
    }
}
