//! Suffix array construction replacing libsais (see rust/research/libsais-gsa.md).
//!
//! Generalized SA: separators (0) in `t` become unique ranks sep_j = j in
//! increasing string order; symbols b>=1 become m+b-1. The ordinary SA of
//! this transformed integer string orders suffixes exactly like
//! libsais_gsa: suffixes are decided before/at their unique separator, and
//! equal suffixes / empty suffixes are ordered by separator rank =
//! position ascending, which is libsais_gsa's tie-break (verified against
//! the original binary on random collections).
//!
//! Bug compatibility: libsais_gsa FAILS (-1) when any string is empty and
//! sais-ss.c ignores the return, leaving a zeroed SA buffer -> all bytes
//! become T[n-1] (0 for valid batches). We reproduce that here.

pub trait Idx: Copy + PartialEq + PartialOrd + Ord {
    fn from_usize(v: usize) -> Self;
    fn to_usize(self) -> usize;
}

impl Idx for u32 {
    fn from_usize(v: usize) -> Self {
        v as u32
    }
    fn to_usize(self) -> usize {
        self as usize
    }
}

impl Idx for u64 {
    fn from_usize(v: usize) -> Self {
        v as u64
    }
    fn to_usize(self) -> usize {
        self as usize
    }
}

fn counting_sort<T: Idx>(sa: &mut [T], tmp: &mut [T], maxv: usize, key: &dyn Fn(usize) -> usize) {
    let mut cnt = vec![0usize; maxv + 1];
    for &i in sa.iter() {
        cnt[key(i.to_usize())] += 1;
    }
    let mut sum = 0usize;
    for c in cnt.iter_mut() {
        let t = *c;
        *c = sum;
        sum += t;
    }
    for &i in sa.iter() {
        let k = key(i.to_usize());
        tmp[cnt[k]] = i;
        cnt[k] += 1;
    }
    sa.copy_from_slice(tmp);
}

/// Prefix-doubling SA for integer alphabet; a[i] < sigma. Stable counting sorts.
pub fn sa_int<T: Idx>(a: &[T], sigma: usize) -> Vec<T> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    let mut sa: Vec<T> = (0..n).map(T::from_usize).collect();
    if n == 1 {
        return sa;
    }
    let mut rank: Vec<T> = a.to_vec();
    let mut tmp: Vec<T> = vec![rank[0]; n];
    let idx0 = T::from_usize(0);
    let _ = idx0;
    // initial sort by single symbol
    counting_sort(&mut sa, &mut tmp, sigma, &|i: usize| a[i].to_usize());
    let mut maxrank = sigma; // upper bound for key ranges (rank+1 <= sigma)
    let mut k: usize = 1;
    loop {
        // sort by second key, then first key (LSD radix)
        let key2 = |i: usize, rank: &[T], k: usize, n: usize| -> usize {
            if i + k < n {
                rank[i + k].to_usize() + 1
            } else {
                0
            }
        };
        counting_sort(&mut sa, &mut tmp, maxrank + 1, &|i: usize| {
            key2(i, &rank, k, n)
        });
        counting_sort(&mut sa, &mut tmp, maxrank + 1, &|i: usize| {
            rank[i].to_usize() + 1
        });
        tmp[sa[0].to_usize()] = T::from_usize(0);
        let mut r: usize = 0;
        for w in 1..n {
            let cur = sa[w].to_usize();
            let prev = sa[w - 1].to_usize();
            if rank[cur] != rank[prev] || key2(cur, &rank, k, n) != key2(prev, &rank, k, n) {
                r += 1;
            }
            tmp[cur] = T::from_usize(r);
        }
        rank.copy_from_slice(&tmp);
        maxrank = r + 1;
        if r == n - 1 {
            break;
        }
        k <<= 1;
        if k >= n {
            break;
        }
    }
    sa
}

/// Induced-sorting step of SA-IS: given LMS positions in the desired order,
/// produce the full sorted SA. `s` ends with unique sentinel 0.
fn induced_sort(s: &[u32], types: &[u8], lms_ordered: &[u32], sigma: usize) -> Vec<u32> {
    let n = s.len();
    let mut sa = vec![u32::MAX; n];
    let mut cnt = vec![0u32; sigma];
    for &c in s {
        cnt[c as usize] += 1;
    }
    let mut starts = vec![0u32; sigma];
    let mut sum = 0u32;
    for c in 0..sigma {
        starts[c] = sum;
        sum += cnt[c];
    }
    let ends: Vec<u32> = starts
        .iter()
        .zip(cnt.iter())
        .map(|(&st, &ct)| st + ct)
        .collect();
    let mut e = ends.clone();
    for &pp in lms_ordered.iter().rev() {
        let c = s[pp as usize] as usize;
        e[c] -= 1;
        sa[e[c] as usize] = pp;
    }
    let mut st = starts;
    for i in 0..n {
        let pp = sa[i];
        if pp != u32::MAX && pp > 0 && types[(pp - 1) as usize] == 0 {
            let c = s[(pp - 1) as usize] as usize;
            sa[st[c] as usize] = pp - 1;
            st[c] += 1;
        }
    }
    let mut e = ends;
    for i in (0..n).rev() {
        let pp = sa[i];
        if pp != u32::MAX && pp > 0 && types[(pp - 1) as usize] == 1 {
            let c = s[(pp - 1) as usize] as usize;
            e[c] -= 1;
            sa[e[c] as usize] = pp - 1;
        }
    }
    sa
}

/// SA-IS suffix array. `s` must end with unique smallest sentinel (0) and
/// all other values >= 1. Returns SA of s (positions 0..s.len()).
pub fn sais_sa(s: &[u32]) -> Vec<u32> {
    let n = s.len();
    if n <= 1 {
        return (0..n as u32).collect();
    }
    let sigma = s.iter().max().copied().unwrap_or(0) as usize + 1;
    let mut types = vec![0u8; n];
    types[n - 1] = 1;
    for i in (0..n - 1).rev() {
        types[i] = if s[i] < s[i + 1] || (s[i] == s[i + 1] && types[i + 1] == 1) {
            1
        } else {
            0
        };
    }
    let lms: Vec<u32> = (1..n)
        .filter(|&i| types[i - 1] == 0 && types[i] == 1)
        .map(|i| i as u32)
        .collect();
    let sa1 = induced_sort(s, &types, &lms, sigma);
    let mut lms_sorted: Vec<u32> = Vec::with_capacity(lms.len());
    for &pp in &sa1 {
        if pp != u32::MAX && pp > 0 && types[(pp - 1) as usize] == 0 && types[pp as usize] == 1 {
            lms_sorted.push(pp);
        }
    }
    // next LMS position (inclusive) for substring comparisons
    let mut is_lms = vec![false; n];
    for &pp in &lms {
        is_lms[pp as usize] = true;
    }
    // next_lms[i] = first LMS position strictly greater than i (for the
    // sentinel position itself, itself); LMS substring of p ends there incl.
    let mut next_lms = vec![0u32; n];
    let mut nxt = (n - 1) as u32;
    for i in (0..n).rev() {
        next_lms[i] = nxt;
        if is_lms[i] {
            nxt = i as u32;
        }
    }
    let substr_eq = |p1: u32, p2: u32| -> bool {
        let (a, b) = (p1 as usize, p2 as usize);
        let la = next_lms[a] as usize - a + 1;
        let lb = next_lms[b] as usize - b + 1;
        la == lb && s[a..a + la] == s[b..b + lb]
    };
    let mut name_of = vec![0u32; n];
    let mut cur_name = 0u32;
    for w in 0..lms_sorted.len() {
        let pp = lms_sorted[w];
        if w > 0 && !substr_eq(pp, lms_sorted[w - 1]) {
            cur_name += 1;
        }
        name_of[pp as usize] = cur_name;
    }
    let n_names = if lms_sorted.is_empty() {
        0
    } else {
        cur_name + 1
    };
    let sa_reduced: Vec<u32> = if n_names as usize == lms.len() {
        // all names unique: SA of reduced string = order by name
        let mut inv = vec![0u32; lms.len()];
        for (sorted_idx, &pp) in lms_sorted.iter().enumerate() {
            let pos_in_lms = lms.binary_search(&pp).unwrap() as u32;
            inv[sorted_idx] = pos_in_lms;
        }
        inv
    } else {
        let reduced: Vec<u32> = lms.iter().map(|&pp| name_of[pp as usize]).collect();
        sais_sa(&reduced)
    };
    let lms_final: Vec<u32> = sa_reduced.iter().map(|&idx| lms[idx as usize]).collect();
    induced_sort(s, &types, &lms_final, sigma)
}

fn gsa_bwt_impl<T: Idx>(t: &mut [u8]) {
    let n = t.len();
    let m = t.iter().filter(|&&b| b == 0).count();
    let mut a: Vec<T> = Vec::with_capacity(n);
    let mut j = 0usize;
    for &b in t.iter() {
        if b == 0 {
            a.push(T::from_usize(j));
            j += 1;
        } else {
            a.push(T::from_usize(m + (b as usize - 1)));
        }
    }
    let sigma = m + 255;
    let sa = sa_int(&a, sigma);
    let orig: Vec<u8> = t.to_vec();
    for (i, &p) in sa.iter().enumerate() {
        let p = p.to_usize();
        t[i] = if p == 0 { orig[n - 1] } else { orig[p - 1] };
    }
}

/// Fast empty-string detection for a 0-separated batch (ADR-069):
/// an empty string exists iff the batch starts with 0 or contains
/// consecutive 0s (the t[n-1] != 0 and n<=1 cases are handled by
/// the caller). This is the exact condition under which
/// libsais_gsa's bucket validity check fails, so the full gather
/// simulation below only runs to reproduce the partial SA buffer
/// when this returns true.
fn batch_has_empty_string(t: &[u8], threads: i32) -> bool {
    if t.len() <= 1 {
        return false;
    }
    if t[0] == 0 {
        return true;
    }
    if threads > 1 && t.len() >= (1 << 20) {
        let nch = threads as usize;
        let cs = (t.len() + nch - 1) / nch;
        let found = std::sync::atomic::AtomicBool::new(false);
        std::thread::scope(|scope| {
            for chunk in t.chunks(cs) {
                let found = &found;
                scope.spawn(move || {
                    if found.load(std::sync::atomic::Ordering::Relaxed) {
                        return;
                    }
                    for w in chunk.windows(2) {
                        if w == [0, 0] {
                            found.store(true, std::sync::atomic::Ordering::Relaxed);
                            return;
                        }
                    }
                });
            }
        });
        if found.load(std::sync::atomic::Ordering::Relaxed) {
            return true;
        }
        for start in (cs..t.len()).step_by(cs) {
            if t[start - 1] == 0 && t[start] == 0 {
                return true;
            }
        }
        false
    } else {
        t.windows(2).any(|w| w == [0, 0])
    }
}

/// Literal simulation of libsais' count_and_gather_lms_suffixes_8u (+ omp
/// block partitioning) and the GSA buckets validity check in
/// libsais_main_8u. Returns Some(SA buffer) iff libsais_gsa would return -1
/// after writing SA (buffer assumed zero-initialized, as in a fresh malloc
/// in the reference process): the buffer then holds the LMS suffix
/// positions gathered into its tail, zeros elsewhere.
fn gsa_failure_sa(t: &[u8], threads: i32) -> Option<Vec<i64>> {
    let n = t.len();
    if n <= 1 {
        if n == 1 && t[0] != 0 {
            return Some(vec![0]);
        }
        return None;
    }
    if t[n - 1] != 0 {
        return Some(vec![0i64; n]);
    }
    if !batch_has_empty_string(t, threads) {
        return None;
    }
    fn gather_block(
        t: &[u8],
        start: i64,
        size: i64,
        mut sa: Option<&mut [i64]>,
    ) -> (i64, [i64; 1024]) {
        let n = t.len() as i64;
        let mut buckets = [0i64; 1024];
        if size == 0 {
            return (0, buckets);
        }
        let idx = |c: i64, s: i64| -> usize { ((c << 2) + s) as usize };
        let mut m = start + size - 1;
        let mut j = m + 1;
        let mut c0 = t[m as usize] as i64;
        let mut c1: i64 = -1;
        while j < n {
            c1 = t[j as usize] as i64;
            if c1 != c0 {
                break;
            }
            j += 1;
        }
        let mut f0: i64 = if c0 >= c1 { 1 } else { 0 };
        let mut f1: i64;
        let mut i = m - 1;
        j = start + 3;
        while i >= j {
            c1 = t[i as usize] as i64;
            f1 = if c1 > (c0 - f0) { 1 } else { 0 };
            if let Some(sa_mut) = sa.as_deref_mut() { sa_mut[m as usize] = i + 1; }
            m -= f1 & !f0;
            buckets[idx(c0, f0 + f0 + f1)] += 1;
            c0 = t[(i - 1) as usize] as i64;
            f0 = if c0 > (c1 - f1) { 1 } else { 0 };
            if let Some(sa_mut) = sa.as_deref_mut() { sa_mut[m as usize] = i; }
            m -= f0 & !f1;
            buckets[idx(c1, f1 + f1 + f0)] += 1;
            c1 = t[(i - 2) as usize] as i64;
            f1 = if c1 > (c0 - f0) { 1 } else { 0 };
            if let Some(sa_mut) = sa.as_deref_mut() { sa_mut[m as usize] = i - 1; }
            m -= f1 & !f0;
            buckets[idx(c0, f0 + f0 + f1)] += 1;
            c0 = t[(i - 3) as usize] as i64;
            f0 = if c0 > (c1 - f1) { 1 } else { 0 };
            if let Some(sa_mut) = sa.as_deref_mut() { sa_mut[m as usize] = i - 2; }
            m -= f0 & !f1;
            buckets[idx(c1, f1 + f1 + f0)] += 1;
            i -= 4;
        }
        j -= 3;
        while i >= j {
            c1 = c0;
            c0 = t[i as usize] as i64;
            f1 = f0;
            f0 = if c0 > (c1 - f1) { 1 } else { 0 };
            if let Some(sa_mut) = sa.as_deref_mut() { sa_mut[m as usize] = i + 1; }
            m -= f0 & !f1;
            buckets[idx(c1, f1 + f1 + f0)] += 1;
            i -= 1;
        }
        c1 = if i >= 0 { t[i as usize] as i64 } else { -1 };
        f1 = if c1 > (c0 - f0) { 1 } else { 0 };
        if let Some(sa_mut) = sa.as_deref_mut() { sa_mut[m as usize] = (i + 1).max(0); }
        m -= f1 & !f0;
        buckets[idx(c0, f0 + f0 + f1)] += 1;
        (start + size - 1 - m, buckets)
    }
    // Phase 1 (ADR-064): bucket validity only, no SA writes or
    // n-sized allocation. Blocks are independent reads of `t`, so
    // the threaded partition is computed in parallel when requested.
    let mut buckets_total = [0i64; 1024];
    let mut blocks: Vec<(i64, i64, i64)> = Vec::new();
    if threads > 1 && n >= 65536 {
        let num = threads as i64;
        let stride = ((n as i64 / num) & !15).max(0);
        let results: Vec<(i64, i64, i64, [i64; 1024])> = std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for th in 0..num {
                let start = th * stride;
                let size = if th < num - 1 {
                    stride
                } else {
                    n as i64 - start
                };
                handles.push(scope.spawn(move || {
                    let (mth, bb) = gather_block(t, start, size, None);
                    (start, size, mth, bb)
                }));
            }
            handles
                .into_iter()
                .map(|h| h.join().unwrap())
                .collect::<Vec<_>>()
        });
        for (start, size, mth, bb) in results {
            blocks.push((start, size, mth));
            for s in 0..1024 {
                buckets_total[s] += bb[s];
            }
        }
    } else {
        let (_m, bb) = gather_block(t, 0, n as i64, None);
        buckets_total = bb;
    }
    if buckets_total[0] == 0 && buckets_total[2] == 0 && buckets_total[3] == 1 {
        return None;
    }
    // Phase 2: failure reproduced exactly as before -- allocate the
    // SA buffer and re-gather with writes (plus the master copy).
    let mut sa = vec![0i64; n];
    if threads > 1 && n >= 65536 {
        let num = threads as i64;
        for &(start, size, _mth) in &blocks {
            gather_block(t, start, size, Some(&mut sa));
        }
        // master copy phase (t descending; last thread's segment stays)
        let mut macc: i64 = 0;
        for th in (0..num).rev() {
            let (start, size, mth) = blocks[th as usize];
            macc += mth;
            if th != num - 1 && mth > 0 {
                let src = (start + size - mth) as usize;
                let dst = (n as i64 - macc) as usize;
                let seg: Vec<i64> = sa[src..src + mth as usize].to_vec();
                sa[dst..dst + mth as usize].copy_from_slice(&seg);
            }
        }
    } else {
        gather_block(t, 0, n as i64, Some(&mut sa));
    }
    Some(sa)
}

/// SA -> predecessor-byte BWT conversion, C in-place trick
/// (ADR-070): pass 1 stores predecessor bytes into the SA slots
/// themselves (reading `t`, still untouched); pass 2 streams them
/// back into `t`. No batch copy (`orig`) is allocated. Disjoint
/// chunks in parallel when threads>1, 1024-entry prefetch pattern
/// retained. `get` maps an SA slot to its suffix position.
fn sa_pack_bwt<T: Copy + Send + Sync>(
    t: &mut [u8],
    sa: &mut [T],
    threads: i32,
    get: &(dyn Fn(&T) -> usize + Sync),
    pack: &(dyn Fn(u8) -> T + Sync),
    unpack: &(dyn Fn(&T) -> u8 + Sync),
) {
    let n = t.len();
    if threads <= 1 || n < (1 << 20) {
        for i in 0..n {
            let p = get(&sa[i]);
            let q = if p == 0 { n - 1 } else { p - 1 };
            sa[i] = pack(t[q]);
        }
        for i in 0..n {
            t[i] = unpack(&sa[i]);
        }
        return;
    }
    let nch = (threads as usize).min(n);
    let cs = (n + nch - 1) / nch;
    // Pass 1: SA slots <- predecessor bytes (t read-only).
    let t_shared: &[u8] = t;
    std::thread::scope(|scope| {
        for sachunk in sa[..n].chunks_mut(cs) {
            let get = &*get;
            let pack = &*pack;
            scope.spawn(move || {
                for start in (0..sachunk.len()).step_by(1024) {
                    let end = (start + 1024).min(sachunk.len());
                    #[cfg(target_arch = "x86_64")]
                    for sv in &sachunk[start..end] {
                        let p = get(sv);
                        let q = if p == 0 {
                            t_shared.len() - 1
                        } else {
                            p - 1
                        };
                        unsafe {
                            std::arch::asm!(
                                "prefetcht0 [{0}]",
                                in(reg) t_shared.as_ptr().add(q),
                                options(nostack, readonly)
                            );
                        }
                    }
                    for dst in &mut sachunk[start..end] {
                        let p = get(dst);
                        let q = if p == 0 {
                            t_shared.len() - 1
                        } else {
                            p - 1
                        };
                        *dst = pack(t_shared[q]);
                    }
                }
            });
        }
    });
    // Pass 2: t <- packed bytes from SA slots (streaming).
    std::thread::scope(|scope| {
        for (tchunk, sachunk) in t.chunks_mut(cs).zip(sa[..n].chunks(cs)) {
            let unpack = &*unpack;
            scope.spawn(move || {
                for (dst, sv) in tchunk.iter_mut().zip(sachunk.iter()) {
                    *dst = unpack(sv);
                }
            });
        }
    });
}

/// In-place batch transformation identical to rb3_build_sais (sais-ss.c):
/// generalized SA of the 0-separated batch, then SA[i] -> predecessor byte.
/// `threads` is the OpenMP thread count the C code would pass (affects only
/// the failure-path partial SA writes for n>=65536).
pub fn build_sais_inplace(t: &mut [u8], threads: i32) {
    let n = t.len();
    if n == 0 {
        return;
    }
    if let Some(sa) = gsa_failure_sa(t, threads) {
        // sais-ss.c ignores the -1 return and converts the (partially
        // written, otherwise zero) SA buffer to BWT bytes.
        let orig: Vec<u8> = t.to_vec();
        for (i, &p) in sa.iter().enumerate() {
            t[i] = if p == 0 {
                orig[n - 1]
            } else {
                orig[(p - 1) as usize]
            };
        }
        return;
    }
    if n + 10000 < i32::MAX as usize {
        // Fast path: libsais-rs (pure-Rust SA-IS translation of libsais),
        // verified to produce identical SA (incl. tie-breaks) to C libsais.
        let mut sa = vec![0i32; n + 10000];
        let r = if threads > 1 {
            libsais_rs::libsais_gsa_omp(t, &mut sa, 10000, None, threads)
        } else {
            libsais_rs::libsais_gsa(t, &mut sa, 10000, None)
        };
        debug_assert_eq!(r, 0);
        if r == 0 {
            // On success libsais returns a permutation SA of [0,n).
            sa_pack_bwt(
                t,
                &mut sa,
                threads,
                &|p: &i32| *p as usize,
                &|b: u8| b as i32,
                &|v: &i32| *v as u8,
            );
        } else {
            let orig: Vec<u8> = t.to_vec();
            for i in 0..n {
                let p = sa[i];
                t[i] = if p == 0 {
                    orig[n - 1]
                } else {
                    orig[(p - 1) as usize]
                };
            }
        }
    } else {
        // Large batch (n >= i32::MAX-10000): 64-bit libsais GSA,
        // parallel when threads>1 (ADR-064). This replaces the
        // serial prefix-doubling fallback that made multi-GB
        // batches (default -m 7G) build on one thread.
        let mut sa = vec![0i64; n + 10000];
        let r = if threads > 1 {
            libsais_rs::libsais64::libsais64_gsa_omp(t, &mut sa, 10000, None, threads as i64)
        } else {
            libsais_rs::libsais64::libsais64_gsa(t, &mut sa, 10000, None)
        };
        if r == 0 {
            sa_pack_bwt(
                t,
                &mut sa,
                threads,
                &|p: &i64| *p as usize,
                &|b: u8| b as i64,
                &|v: &i64| *v as u8,
            );
        } else {
            gsa_bwt_impl::<u64>(t);
        }
    }
}

/// Single-string SA (libsais() equivalent for DAWG): returns sorted suffix
/// positions of `t` (values are bytes). Sentinel position len is excluded.
pub fn sa_single(t: &[u8]) -> Vec<i32> {
    let n = t.len();
    if n < i32::MAX as usize {
        if n == 0 {
            return Vec::new();
        }
        let mut s: Vec<u32> = t.iter().map(|&b| b as u32 + 1).collect();
        s.push(0);
        let sa = sais_sa(&s);
        return sa[1..].iter().map(|&x| x as i32).collect();
    }
    let mut a: Vec<u32> = Vec::with_capacity(n + 1);
    for &b in t.iter() {
        a.push(b as u32 + 1);
    }
    a.push(0);
    let sa = sa_int::<u32>(&a, 257);
    let mut out: Vec<i32> = Vec::with_capacity(n);
    for &p in sa.iter() {
        if (p as usize) != n {
            out.push(p as i32);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gsa_tie_break() {
        // AAA/AA/A -> BWT over codes: strings [1,1,1],[1,1],[1]
        let mut t = vec![1u8, 1, 1, 0, 1, 1, 0, 1, 0];
        build_sais_inplace(&mut t, 1);
        // SA=[3,6,8,2,5,7,1,4,0] (libsais_gsa, verified by harness);
        // BWT[i]=T[SA-1] (0->T[8]=0): [1,1,1,1,1,0,1,0,0]
        assert_eq!(t, vec![1, 1, 1, 1, 1, 0, 1, 0, 0]);
    }

    fn brute_sa(s: &[u32]) -> Vec<u32> {
        let mut v: Vec<u32> = (0..s.len() as u32).collect();
        v.sort_by(|&a, &b| s[a as usize..].cmp(&s[b as usize..]));
        v
    }

    #[test]
    fn sais_exhaustive_small() {
        // all strings over alphabet {1,2,3} up to length 7 (+sentinel 0)
        for len in 0..8usize {
            let total = 3usize.pow(len as u32);
            for mut code in 0..total {
                let mut s: Vec<u32> = Vec::with_capacity(len + 1);
                for _ in 0..len {
                    s.push((code % 3 + 1) as u32);
                    code /= 3;
                }
                s.push(0);
                assert_eq!(sais_sa(&s), brute_sa(&s), "s={:?}", s);
            }
        }
    }

    #[test]
    fn sais_random_vs_libsais() {
        let mut seed: u64 = 0xabcdef;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _ in 0..300 {
            let len = (rnd() % 400) as usize;
            let alpha = 1 + (rnd() % 5) as u32;
            let t: Vec<u8> = (0..len).map(|_| (rnd() % alpha as u64) as u8 + 1).collect();
            let mut expect = vec![0i32; len];
            if len > 0 {
                let r = libsais_rs::libsais(&t, &mut expect, 0, None);
                assert_eq!(r, 0);
            }
            let mut s: Vec<u32> = t.iter().map(|&b| b as u32 + 1).collect();
            s.push(0);
            let got = sais_sa(&s);
            let got: Vec<i32> = got[1..].iter().map(|&x| x as i32).collect();
            assert_eq!(got, expect, "len={} alpha={}", len, alpha);
        }
    }

    #[test]
    fn gsa_random_vs_brute() {
        // Model: generalized SA, suffixes truncated at separator, ties by
        // position ascending; empty string anywhere (n>1) -> failure path
        // handled separately (simulated SA), so only test non-empty here.
        let mut seed: u64 = 0x777;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _ in 0..400 {
            let k = 1 + (rnd() % 5) as usize;
            let mut t: Vec<u8> = Vec::new();
            let mut strings: Vec<Vec<u8>> = Vec::new();
            for _ in 0..k {
                let len = 1 + (rnd() % 12) as usize;
                let s: Vec<u8> = (0..len).map(|_| (rnd() % 5 + 1) as u8).collect();
                t.extend_from_slice(&s);
                t.push(0);
                strings.push(s);
            }
            // brute GSA
            let n = t.len();
            let mut starts = Vec::new();
            let mut pos = 0usize;
            for s in &strings {
                starts.push(pos);
                pos += s.len() + 1;
            }
            let sep_of = |p: usize| -> usize {
                // end of string containing p (index of its separator)
                let mut acc = 0usize;
                for s in &strings {
                    if p < acc + s.len() + 1 {
                        return acc + s.len();
                    }
                    acc += s.len() + 1;
                }
                unreachable!()
            };
            let mut items: Vec<usize> = (0..n).collect();
            items.sort_by(|&a, &b| {
                let ka = &t[a..=sep_of(a)];
                let kb = &t[b..=sep_of(b)];
                ka.cmp(kb).then(a.cmp(&b))
            });
            let expect: Vec<u8> = items
                .iter()
                .map(|&p| if p == 0 { t[n - 1] } else { t[p - 1] })
                .collect();
            let mut got = t.clone();
            build_sais_inplace(&mut got, 4);
            assert_eq!(got, expect, "t={:?}", t);
        }
    }

    #[test]
    fn libsais64_path_matches_32bit() {
        // ADR-064: the 64-bit GSA used for batches >= i32::MAX must
        // produce the identical BWT as the 32-bit path (incl. ties),
        // at every thread count. Exercise it directly on a medium
        // multi-string batch (the branch itself is size-selected).
        let mut seed: u64 = 0x1234567;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut orig: Vec<u8> = Vec::new();
        for _ in 0..200 {
            for _ in 0..1000 {
                orig.push((rnd() % 5 + 1) as u8);
            }
            orig.push(0);
        }
        let mut expect = orig.clone();
        build_sais_inplace(&mut expect, 1);
        let n = orig.len();
        for threads in [1i64, 2, 4, 8] {
            let mut sa = vec![0i64; n + 10000];
            let r = libsais_rs::libsais64::libsais64_gsa_omp(
                &orig,
                &mut sa,
                10000,
                None,
                threads,
            );
            assert_eq!(r, 0, "threads={}", threads);
            let got: Vec<u8> = (0..n)
                .map(|i| {
                    let p = sa[i] as usize;
                    if p == 0 {
                        orig[n - 1]
                    } else {
                        orig[p - 1]
                    }
                })
                .collect();
            assert_eq!(got, expect, "threads={}", threads);
        }
        // Failure simulation (empty string in batch) must agree
        // between threaded and serial entry points after the
        // two-phase refactor.
        let mut a = vec![1u8, 2, 0, 0, 3, 0];
        let mut b = a.clone();
        build_sais_inplace(&mut a, 1);
        build_sais_inplace(&mut b, 4);
        assert_eq!(a, b);
        // Large failure case: threaded partial-SA buffer legitimately
        // differs from serial (block partitioning), but must be
        // deterministic across repeated threaded runs.
        let mut c: Vec<u8> = (0..70000u32).map(|i| (i % 5 + 1) as u8).collect();
        c.push(0);
        c.extend_from_slice(&[0, 1, 0]);
        let mut d = c.clone();
        let mut e = c.clone();
        build_sais_inplace(&mut d, 4);
        build_sais_inplace(&mut e, 4);
        assert_eq!(d, e);
    }

    #[test]
    fn empty_string_fast_scan_matches_simulation() {
        // ADR-069: fast scan must agree with the full bucket
        // simulation on failure detection (batches ending in 0).
        let mut seed: u64 = 0x99aa55;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for trial in 0..300 {
            let nstrings = 1 + (rnd() % 6) as usize;
            let mut t: Vec<u8> = Vec::new();
            for _ in 0..nstrings {
                let len = (rnd() % 40) as usize; // may be 0 (empty)
                for _ in 0..len {
                    t.push((rnd() % 5 + 1) as u8);
                }
                t.push(0);
            }
            if trial % 3 == 0 {
                // larger batches exercise the threaded scan path
                let base = t.clone();
                t = Vec::with_capacity(base.len() * 8000);
                for _ in 0..8000 {
                    t.extend_from_slice(&base);
                }
            }
            let expect_fail = gsa_failure_sa(&t, 1).is_some();
            assert_eq!(
                batch_has_empty_string(&t, 4),
                expect_fail,
                "trial={} tlen={}",
                trial,
                t.len()
            );
            assert_eq!(batch_has_empty_string(&t, 1), expect_fail);
        }
    }

    #[test]
    fn empty_string_failure() {
        let mut t = vec![0u8, 1, 0];
        build_sais_inplace(&mut t, 1);
        assert_eq!(t, vec![0, 0, 0]);
    }
}
