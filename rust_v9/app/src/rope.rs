//! rope.c: B+-tree over RLE leaf blocks.
//!
//! ADR-078: C-style direct-pointer layout. `Slot` mirrors C's
//! `rpnode_t` (exactly 64 bytes: child pointer, packed
//! l/n/is_bottom word, counts[6]); bucket children are raw
//! pointers to stable `Box<[Slot]>` segments and leaf children
//! are raw pointers to fixed-stride leaf blocks in bump chunks,
//! so descent is pointer chasing like C instead of
//! bucket-id -> header -> arena-offset indexing. Split timing
//! and tree shape replicate C exactly (FMR byte identity).

use crate::rle;

/// Packed word layout (mirrors C's `uint64_t l:54, n:9, is_bottom:1`,
/// read only on the first slot of each bucket for n/is_bottom):
/// bits 0..54 = l, bits 54..63 = n, bit 63 = is_bottom.
const L_MASK: u64 = (1u64 << 54) - 1;
const N_SHIFT: u32 = 54;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Slot {
    /// Child bucket's first slot, or leaf block pointer (cast via
    /// `as *mut u8`) when the containing bucket is_bottom.
    pub p: *mut Slot,
    pub lm: u64,
    pub c: [i64; 6],
}

impl Default for Slot {
    fn default() -> Self {
        Slot {
            p: std::ptr::null_mut(),
            lm: 0,
            c: [0; 6],
        }
    }
}

impl Slot {
    #[inline(always)]
    pub fn l(&self) -> i64 {
        (self.lm & L_MASK) as i64
    }
    #[inline(always)]
    pub fn set_l(&mut self, v: i64) {
        self.lm = (self.lm & !L_MASK) | ((v as u64) & L_MASK);
    }
    #[inline(always)]
    pub fn add_l(&mut self, d: i64) {
        self.set_l(self.l() + d);
    }
    /// Only meaningful on a bucket's first slot.
    #[inline(always)]
    pub fn n(&self) -> usize {
        ((self.lm >> N_SHIFT) & 0x1FF) as usize
    }
    #[inline(always)]
    pub fn set_n(&mut self, v: usize) {
        self.lm = (self.lm & !(0x1FFu64 << N_SHIFT)) | (((v as u64) & 0x1FF) << N_SHIFT);
    }
    #[inline(always)]
    pub fn is_bottom(&self) -> bool {
        (self.lm >> 63) != 0
    }
    #[inline(always)]
    pub fn set_bottom(&mut self, b: bool) {
        if b {
            self.lm |= 1u64 << 63;
        } else {
            self.lm &= !(1u64 << 63);
        }
    }
    #[inline(always)]
    pub fn leaf(&self) -> *mut u8 {
        self.p as *mut u8
    }
}

// SAFETY (accessors below): bucket/leaf pointers are issued only by
// alloc_bucket/alloc_leaf/split_node/restore, which allocate stable
// Box segments / chunk blocks that never move for the rope's
// lifetime (the owning Vecs only grow their pointer arrays). Slot
// indices are bounded by bucket n (<= segment capacity) at every
// scan/descent site before access. Corrupt restore files that
// violate these invariants crashed in C as well.
#[inline(always)]
unsafe fn slot_at<'a>(b: *const Slot, i: usize) -> &'a Slot {
    unsafe { &*b.add(i) }
}
#[inline(always)]
unsafe fn slot_at_mut<'a>(b: *mut Slot, i: usize) -> &'a mut Slot {
    unsafe { &mut *b.add(i) }
}
#[inline(always)]
unsafe fn bucket_n(b: *const Slot) -> usize {
    unsafe { (*b).n() }
}
#[inline(always)]
unsafe fn bucket_bottom(b: *const Slot) -> bool {
    unsafe { (*b).is_bottom() }
}
#[inline(always)]
unsafe fn bucket_slice<'a>(b: *const Slot, n: usize) -> &'a [Slot] {
    unsafe { std::slice::from_raw_parts(b, n) }
}

pub struct Rope {
    pub max_nodes: i32,
    pub block_len: i32,
    pub c: [i64; 6],
    // Ownership only: bucket segments are addressed by the raw
    // pointers stored in slots/root. Box allocations never move,
    // so pointers stay valid while the rope lives.
    buckets: Vec<Box<[Slot]>>,
    leaf_chunks: Vec<Box<[u8]>>,
    leaf_count: usize,
    leaf_stride: usize,
    leaf_chunk_shift: u32,
    leaf_chunk_mask: usize,
    leaf_chunk_bytes: usize,
    root: *mut Slot,
    cache: Option<(*mut u8, rle::LeafCache)>,
    // ADR-077: descent hint inlined in Rope. Valid trees have
    // depth << HINT_PATH_CAP; deeper (pathological -n) trees
    // simply never set the hint.
    hint_valid: bool,
    hint_path: [(*mut Slot, usize); HINT_PATH_CAP],
    hint_path_len: usize,
    hint_leaf: *mut u8,
    hint_leaf_start_y: i64,
    hint_occ_before: [i64; 6],
}

// SAFETY: all mutation goes through &mut self methods; shared
// &Rope use is read-only tree traversal (merge rank walks share
// &MRope across threads exactly as C shares const mrope_t).
// Ownership of the boxes/chunks moves only with the Rope itself.
unsafe impl Send for Rope {}
unsafe impl Sync for Rope {}

pub const HINT_PATH_CAP: usize = 32;

pub const ROPE_MAX_DEPTH: usize = 80;
pub const ROPE_DEF_MAX_NODES: i32 = 64;
pub const ROPE_DEF_BLOCK_LEN: i32 = 512;

impl Rope {
    fn slot_cap(&self) -> usize {
        std::cmp::max(self.max_nodes, 1) as usize
    }

    fn seg_len(&self) -> usize {
        // +2 slack: split shifts need index n (<= max_nodes) valid.
        self.slot_cap() + 2
    }

    fn alloc_bucket(&mut self, is_bottom: bool) -> *mut Slot {
        self.alloc_bucket_cap(is_bottom, self.seg_len())
    }

    fn alloc_bucket_cap(&mut self, is_bottom: bool, cap: usize) -> *mut Slot {
        let mut v: Box<[Slot]> = vec![Slot::default(); cap].into_boxed_slice();
        let p = v.as_mut_ptr();
        // SAFETY: fresh segment, cap >= 1 by construction at call sites.
        unsafe {
            (*p).set_bottom(is_bottom);
            (*p).set_n(0);
        }
        self.buckets.push(v);
        p
    }

    /// (stride, leaves-per-chunk, chunk bytes) for a block_len value.
    /// Stride includes a 4-byte internal length header plus >=32B of
    /// splice slack beyond block_len (valid payloads satisfy
    /// len <= block_len+5 by the split invariant).
    fn leaf_layout(block_len: i32) -> (usize, usize, usize) {
        const TARGET: usize = 1 << 20;
        let bl = if block_len < 32 { 32 } else { block_len };
        let bl = ((bl + 7) >> 3 << 3) as usize;
        let stride = bl + 64;
        if stride >= TARGET {
            (stride, 1, stride)
        } else {
            // Power-of-two leaves/chunk so addressing is shift+mask.
            let mut per = 1usize;
            while per * 2 <= TARGET / stride {
                per *= 2;
            }
            (stride, per, per * stride)
        }
    }

    fn leaf_pos(&self, l: usize) -> (usize, usize) {
        (
            l >> self.leaf_chunk_shift,
            (l & self.leaf_chunk_mask) * self.leaf_stride,
        )
    }

    fn ensure_leaf_chunk(&mut self, l: usize) -> (usize, usize) {
        let (ci, off) = self.leaf_pos(l);
        while self.leaf_chunks.len() <= ci {
            self.leaf_chunks
                .push(vec![0u8; self.leaf_chunk_bytes].into_boxed_slice());
        }
        (ci, off)
    }

    fn alloc_leaf(&mut self) -> *mut u8 {
        let id = self.leaf_count;
        self.leaf_count += 1;
        let (ci, off) = self.ensure_leaf_chunk(id);
        let p = unsafe { self.leaf_chunks[ci].as_mut_ptr().add(off) };
        Self::leaf_set_len(p, 0);
        p
    }

    #[inline(always)]
    fn leaf_len_at(p: *const u8) -> usize {
        // SAFETY: p points at a leaf block (every block starts with
        // its 4-byte length header); read_unaligned tolerates the
        // chunk base alignment.
        unsafe { std::ptr::read_unaligned(p as *const u32) as usize }
    }

    #[inline(always)]
    fn leaf_set_len(p: *mut u8, len: usize) {
        unsafe { std::ptr::write_unaligned(p as *mut u32, len as u32) };
    }

    // SAFETY: p is a leaf block pointer; header len <= stride-4 by
    // the split invariant (or a checked copy at restore).
    #[inline(always)]
    fn leaf_slice(p: *const u8) -> &'static [u8] {
        let len = Self::leaf_len_at(p);
        unsafe { std::slice::from_raw_parts(p.add(4), len) }
    }

    fn set_leaf_payload(&mut self, p: *mut u8, bytes: &[u8]) {
        let cap = self.leaf_stride - 4;
        // Checked copy: panics (not UB) if a corrupt restore payload
        // exceeds the fixed stride.
        let dst = unsafe { std::slice::from_raw_parts_mut(p.add(4), cap) };
        dst[..bytes.len()].copy_from_slice(bytes);
        Self::leaf_set_len(p, bytes.len());
    }

    fn insert_leaf_run(
        &mut self,
        p: *mut u8,
        x: i64,
        a: u8,
        rl: i64,
        cntb: &mut [i64; 6],
        lc: &mut Option<rle::LeafCache>,
    ) -> usize {
        let cap = self.leaf_stride - 4;
        let mut llen = Self::leaf_len_at(p);
        let nl = {
            // SAFETY: p is a leaf block in an owned chunk; cap is
            // the fixed payload capacity of every block.
            let buf = unsafe { std::slice::from_raw_parts_mut(p.add(4), cap) };
            rle::insert_run_cached_slice(buf, &mut llen, x, a, rl, cntb, lc)
        };
        Self::leaf_set_len(p, nl);
        nl
    }

    pub fn new(max_nodes: i32, block_len: i32) -> Rope {
        let block_len = if block_len < 32 { 32 } else { block_len };
        let max_nodes = ((max_nodes + 1) >> 1) << 1;
        let block_len = (block_len + 7) >> 3 << 3;
        let (leaf_stride, leaf_per_chunk, leaf_chunk_bytes) = Self::leaf_layout(block_len);
        let mut r = Rope {
            max_nodes,
            block_len,
            c: [0; 6],
            buckets: Vec::new(),
            leaf_chunks: Vec::new(),
            leaf_count: 0,
            leaf_stride,
            leaf_chunk_shift: leaf_per_chunk.trailing_zeros(),
            leaf_chunk_mask: leaf_per_chunk - 1,
            leaf_chunk_bytes,
            root: std::ptr::null_mut(),
            cache: None,
            hint_valid: false,
            hint_path: [(std::ptr::null_mut(), 0); HINT_PATH_CAP],
            hint_path_len: 0,
            hint_leaf: std::ptr::null_mut(),
            hint_leaf_start_y: 0,
            hint_occ_before: [0; 6],
        };
        let root = r.alloc_bucket(true);
        unsafe {
            (*root).set_n(1);
        }
        let leaf = r.alloc_leaf();
        unsafe {
            (*root).p = leaf as *mut Slot;
        }
        r.root = root;
        r
    }

    fn empty_with_params(max_nodes: i32, block_len: i32) -> Rope {
        let (leaf_stride, leaf_per_chunk, leaf_chunk_bytes) = Self::leaf_layout(block_len);
        Rope {
            max_nodes,
            block_len,
            c: [0; 6],
            buckets: Vec::new(),
            leaf_chunks: Vec::new(),
            leaf_count: 0,
            leaf_stride,
            leaf_chunk_shift: leaf_per_chunk.trailing_zeros(),
            leaf_chunk_mask: leaf_per_chunk - 1,
            leaf_chunk_bytes,
            root: std::ptr::null_mut(),
            cache: None,
            hint_valid: false,
            hint_path: [(std::ptr::null_mut(), 0); HINT_PATH_CAP],
            hint_path_len: 0,
            hint_leaf: std::ptr::null_mut(),
            hint_leaf_start_y: 0,
            hint_occ_before: [0; 6],
        }
    }

    /// split_node(rope, u, v): split the child bucket of slot v (in bucket u).
    /// Returns the slot (bucket, idx) for v (in the new root in the root case).
    fn split_node(
        &mut self,
        u: Option<*mut Slot>,
        v_in: Option<(*mut Slot, usize)>,
    ) -> (*mut Slot, usize) {
        let (u_b, mut v) = (u, v_in);
        if u_b.is_none() {
            // only at root: add a new root whose only child is the old root
            let old_root = self.root;
            let new_root = self.alloc_bucket(false);
            unsafe {
                let s0 = &mut *new_root;
                s0.set_n(1);
                s0.p = old_root;
                s0.c = self.c;
                let s: i64 = self.c.iter().sum();
                s0.set_l(s);
            }
            self.root = new_root;
            v = Some((new_root, 0));
        }
        let (v_b, v_i) = v.unwrap();
        let is_bottom = unsafe { bucket_bottom(v_b) };
        let half = (self.max_nodes.max(0) / 2) as usize;
        let n = unsafe { bucket_n(v_b) };
        // make room for a new slot after v (memmove, like C)
        if v_i != n - 1 {
            unsafe {
                std::ptr::copy(v_b.add(v_i + 1), v_b.add(v_i + 2), n - v_i - 1);
            }
        }
        unsafe {
            (*v_b).set_n(n + 1);
        }
        let w_i = v_i + 1;
        let w_slot = unsafe { &mut *v_b.add(w_i) };
        *w_slot = Slot::default();
        // w child allocation
        let w_child: *mut Slot = if is_bottom {
            self.alloc_leaf() as *mut Slot
        } else {
            self.alloc_bucket(false)
        };
        w_slot.p = w_child;
        let mut w_c = [0i64; 6];
        if is_bottom {
            let v_leaf = unsafe { slot_at(v_b, v_i) }.leaf();
            let w_leaf = w_child as *mut u8;
            // Left half stays in place (len shrinks); right half is
            // copied into the new leaf's fixed block. Stack temp
            // for the common case; heap fallback for huge payloads.
            let vlen = Self::leaf_len_at(v_leaf);
            let q = rle::split_point(Self::leaf_slice(v_leaf));
            let right_len = vlen - q;
            if right_len <= 8192 {
                let mut tmp = [0u8; 8192];
                tmp[..right_len].copy_from_slice(&Self::leaf_slice(v_leaf)[q..]);
                Self::leaf_set_len(v_leaf, q);
                w_c = rle::count_runs(&tmp[..right_len]);
                self.set_leaf_payload(w_leaf, &tmp[..right_len]);
            } else {
                let right_bytes: Vec<u8> = Self::leaf_slice(v_leaf)[q..].to_vec();
                Self::leaf_set_len(v_leaf, q);
                w_c = rle::count_runs(&right_bytes);
                self.set_leaf_payload(w_leaf, &right_bytes);
            }
        } else {
            let p_b = unsafe { slot_at(v_b, v_i) }.p;
            let q_b = w_child;
            let p_is_bottom = unsafe { bucket_bottom(p_b) };
            let p_n = unsafe { bucket_n(p_b) };
            let src = p_n - half;
            unsafe {
                (*p_b).set_n(src);
                std::ptr::copy_nonoverlapping(p_b.add(src), q_b, half);
                let q0 = &mut *q_b;
                q0.set_n(half);
                q0.set_bottom(p_is_bottom);
            }
            for t in 0..half {
                let s = unsafe { slot_at(q_b, t) }.c;
                for a in 0..6 {
                    w_c[a] += s[a];
                }
            }
        }
        let w_l: i64 = w_c.iter().sum();
        let (wv, vv) = (unsafe { slot_at_mut(v_b, w_i) }, unsafe { slot_at_mut(v_b, v_i) });
        wv.c = w_c;
        wv.set_l(w_l);
        for a in 0..6 {
            vv.c[a] -= w_c[a];
        }
        vv.add_l(-w_l);
        (v_b, v_i)
    }

    /// rope_insert_run: insert (a, rl) after x symbols; returns rank of a at x.
    pub fn insert_run(&mut self, x_in: i64, a: usize, rl: i64) -> i64 {
        let x = x_in;
        // Descent-path hint fast path: if the previous insert targeted the
        // same leaf and x still falls in it, skip slot scanning (validity
        // rechecked against current bucket structure; falls back otherwise).
        if self.hint_valid {
            let h_leaf = self.hint_leaf;
            let h_y = self.hint_leaf_start_y;
            let h_occ = self.hint_occ_before;
            let h_len = self.hint_path_len;
            if x >= h_y && h_len > 0 {
                let mut cur = self.root;
                let mut ok = self.hint_path[0].0 == cur;
                let mut leaf_slot: Option<(*mut Slot, usize)> = None;
                if ok {
                    for lvl in 0..h_len {
                        let (bk, si) = self.hint_path[lvl];
                        let bn = unsafe { bucket_n(bk) };
                        if bk != cur || si >= bn || bn as i32 == self.max_nodes {
                            ok = false;
                            break;
                        }
                        let child = unsafe { slot_at(bk, si) }.p;
                        if lvl + 1 == h_len {
                            if child == h_leaf as *mut Slot {
                                leaf_slot = Some((bk, si));
                            } else {
                                ok = false;
                            }
                        } else if child == self.hint_path[lvl + 1].0 {
                            cur = child;
                        } else {
                            ok = false;
                        }
                        if !ok {
                            break;
                        }
                    }
                }
                if ok {
                    let (bk, si) = leaf_slot.unwrap();
                    let leaf_l = unsafe { slot_at(bk, si) }.l();
                    if x <= h_y + leaf_l {
                        for idx in 0..h_len - 1 {
                            let (abk, asi) = self.hint_path[idx];
                            let sl = unsafe { slot_at_mut(abk, asi) };
                            sl.c[a] += rl;
                            sl.add_l(rl);
                        }
                        self.c[a] += rl;
                        let mut cntb = [0i64; 6];
                        let new_len = {
                            let mut lc: Option<rle::LeafCache> = match self.cache {
                                Some((lid, c)) if lid == h_leaf => Some(c),
                                _ => None,
                            };
                            let nl = self.insert_leaf_run(h_leaf, x - h_y, a as u8, rl, &mut cntb, &mut lc);
                            self.cache = lc.map(|c| (h_leaf, c));
                            nl
                        };
                        let zret = h_occ[a] + cntb[a];
                        let lsl = unsafe { slot_at_mut(bk, si) };
                        lsl.c[a] += rl;
                        lsl.add_l(rl);
                        if (new_len as i64) + rle::RLE_MIN_SPACE > self.block_len as i64 {
                            self.split_node(Some(bk), Some((bk, si)));
                            self.cache = None;
                            self.hint_valid = false;
                        }
                        return zret;
                    }
                }
            }
            self.hint_valid = false;
        }
        // Descent recorded directly into the inlined hint array.
        // hint_valid stays false until the store at the end, so
        // partially-written entries are never read.
        let mut path_len: usize = 0;
        let mut path_overflow = false;
        let mut split_happened = false;
        let mut u: Option<*mut Slot> = None;
        let mut v: Option<(*mut Slot, usize)> = None;
        let mut p: *mut Slot = self.root;
        let (mut y, mut z) = (0i64, 0i64);
        let mut zc = [0i64; 6];
        loop {
            if unsafe { bucket_n(p) } == self.max_nodes as usize {
                split_happened = true;
                let vs = self.split_node(u, v);
                v = Some(vs);
                let vl = unsafe { slot_at(vs.0, vs.1) }.l();
                if y + vl < x {
                    y += vl;
                    z += unsafe { slot_at(vs.0, vs.1) }.c[a];
                    for t in 0..6 {
                        zc[t] += unsafe { slot_at(vs.0, vs.1) }.c[t];
                    }
                    let nv = (vs.0, vs.1 + 1);
                    v = Some(nv);
                    p = unsafe { slot_at(nv.0, nv.1) }.p;
                }
            }
            u = Some(p);
            let bk = p;
            let bn = unsafe { bucket_n(bk) };
            let v_l = v.map(|vs| unsafe { slot_at(vs.0, vs.1) }.l()).unwrap_or(0);
            let mut si: i64 = 0;
            {
                let slots: &[Slot] = unsafe { bucket_slice(bk, bn) };
                if let Some(vs) = v {
                    let vc_a = unsafe { slot_at(vs.0, vs.1) }.c[a];
                    if x - y > (v_l >> 1) {
                        // search backward from bucket end
                        y += v_l;
                        z += vc_a;
                        if let Some(vs2) = v {
                            for t in 0..6 {
                                zc[t] += unsafe { slot_at(vs2.0, vs2.1) }.c[t];
                            }
                        }
                        let mut found: i64 = 0;
                        for (idx, sl) in slots.iter().enumerate().rev() {
                            if y < x {
                                found = idx as i64 + 1;
                                break;
                            }
                            y -= sl.l();
                            z -= sl.c[a];
                            for t in 0..6 {
                                zc[t] -= sl.c[t];
                            }
                            found = idx as i64;
                        }
                        si = found;
                    } else {
                        for (idx, sl) in slots.iter().enumerate() {
                            if y + sl.l() < x {
                                y += sl.l();
                                z += sl.c[a];
                                for t in 0..6 {
                                    zc[t] += sl.c[t];
                                }
                                si = idx as i64 + 1;
                            } else {
                                si = idx as i64;
                                break;
                            }
                        }
                    }
                } else {
                    for (idx, sl) in slots.iter().enumerate() {
                        if y + sl.l() < x {
                            y += sl.l();
                            z += sl.c[a];
                            for t in 0..6 {
                                zc[t] += sl.c[t];
                            }
                            si = idx as i64 + 1;
                        } else {
                            si = idx as i64;
                            break;
                        }
                    }
                }
            }
            if !(si >= 0 && (si as usize) < bn) {
                crate::log::assert_fail("rope.c:131: rope_insert_run: Assertion `p - u < u->n'");
            }
            if let Some(vs) = v {
                let sl = unsafe { slot_at_mut(vs.0, vs.1) };
                sl.c[a] += rl;
                sl.add_l(rl);
            }
            if path_len < HINT_PATH_CAP {
                self.hint_path[path_len] = (bk, si as usize);
                path_len += 1;
            } else {
                path_overflow = true;
            }
            let child = unsafe { slot_at(bk, si as usize) }.p;
            v = Some((bk, si as usize));
            let is_bottom = unsafe { bucket_bottom(bk) };
            p = child;
            if is_bottom {
                break;
            }
        }
        self.c[a] += rl;
        let vs = v.unwrap();
        let leaf_ptr = unsafe { slot_at(vs.0, vs.1) }.leaf();
        let mut cntb = [0i64; 6];
        let new_len = {
            let mut lc: Option<rle::LeafCache> = match self.cache {
                Some((lid, c)) if lid == leaf_ptr => Some(c),
                _ => None,
            };
            let nl = self.insert_leaf_run(leaf_ptr, x - y, a as u8, rl, &mut cntb, &mut lc);
            self.cache = lc.map(|c| (leaf_ptr, c));
            nl
        };
        z += cntb[a];
        let lsl = unsafe { slot_at_mut(vs.0, vs.1) };
        lsl.c[a] += rl;
        lsl.add_l(rl);
        if (new_len as i64) + rle::RLE_MIN_SPACE > self.block_len as i64 {
            self.split_node(u, v);
            self.cache = None;
            self.hint_valid = false;
        } else if !split_happened && !path_overflow {
            self.hint_path_len = path_len;
            self.hint_leaf = leaf_ptr;
            self.hint_leaf_start_y = y;
            self.hint_occ_before = zc;
            self.hint_valid = true;
        } else {
            self.hint_valid = false;
        }
        z
    }

    fn count_to_leaf(&self, x: i64) -> ((*mut Slot, usize), [i64; 6], i64) {
        let mut cx = [0i64; 6];
        let mut y: i64 = 0;
        let mut bk = self.root;
        // ADR-072: bidirectional slot scan like C rope_count_to_leaf:
        // when the target is in the far half of this bucket (judged
        // by the previous level's chosen slot length), scan from the
        // end subtracting counts instead of from the start.
        let mut prev: Option<(i64, [i64; 6])> = None;
        loop {
            let n = unsafe { bucket_n(bk) };
            let si = if let Some((vl, vc)) = prev.filter(|(vl, _)| x - y > (*vl >> 1)) {
                y += vl;
                for a in 0..6 {
                    cx[a] += vc[a];
                }
                // C semantics: s starts at last slot; subtract it, then
                // step down while the new y still exceeds x; target is
                // s+1 (s may reach -1 as sentinel when x is in slot 0).
                let mut s: i64 = n as i64 - 1;
                let slots = unsafe { bucket_slice(bk, n) };
                while y > x {
                    // SAFETY: s in [0, n) here (loop guard y > x >= 0
                    // with slot lengths >= 0 implies s has not passed 0
                    // while the condition still holds; same invariant
                    // as the C backward scan).
                    let sl = unsafe { slots.get_unchecked(s as usize) };
                    y -= sl.l();
                    for a in 0..6 {
                        cx[a] -= sl.c[a];
                    }
                    s -= 1;
                }
                (s + 1) as usize
            } else {
                let mut si = 0usize;
                let slots = unsafe { bucket_slice(bk, n) };
                for (idx, sl) in slots.iter().enumerate() {
                    if y + sl.l() <= x {
                        y += sl.l();
                        for a in 0..6 {
                            cx[a] += sl.c[a];
                        }
                        si = idx + 1;
                    } else {
                        si = idx;
                        break;
                    }
                }
                si
            };
            let chosen = unsafe { slot_at(bk, si) };
            prev = Some((chosen.l(), chosen.c));
            if unsafe { bucket_bottom(bk) } {
                return ((bk, si), cx, x - y);
            }
            bk = chosen.p;
        }
    }

    /// rope_rank2a: cx/cy get occ counts before x/y; returns B[x] or -1.
    pub fn rank2a(&self, x: i64, y: i64, cx: &mut [i64; 6], cy: Option<&mut [i64; 6]>) -> i32 {
        let tot: i64 = self.c.iter().sum();
        if x >= tot {
            *cx = self.c;
            if let Some(cy) = cy {
                *cy = self.c;
            }
            return -1;
        }
        let (slot, cx0, rest) = self.count_to_leaf(x);
        *cx = cx0;
        let chosen = unsafe { slot_at(slot.0, slot.1) };
        let leaf_ptr = chosen.leaf();
        let leaf_l = chosen.l();
        let leaf_c = chosen.c;
        let payload = Self::leaf_slice(leaf_ptr);
        match cy {
            None => {
                let _ = y;
                rle::rank2a(payload, rest, rest, cx, None, &leaf_c)
            }
            Some(cy) if y >= x && rest + (y - x) <= leaf_l => {
                *cy = cx0;
                rle::rank2a(payload, rest, rest + (y - x), cx, Some(cy), &leaf_c)
            }
            Some(cy) => {
                let ret = rle::rank2a(payload, rest, rest, cx, None, &leaf_c);
                if y >= tot {
                    *cy = self.c;
                } else {
                    let (slot2, cy0, rest2) = self.count_to_leaf(y);
                    *cy = cy0;
                    let chosen2 = unsafe { slot_at(slot2.0, slot2.1) };
                    let leaf_c2 = chosen2.c;
                    rle::rank2a(
                        Self::leaf_slice(chosen2.leaf()),
                        rest2,
                        rest2,
                        cy,
                        None,
                        &leaf_c2,
                    );
                }
                ret
            }
        }
    }

    pub fn rank1a(&self, x: i64, cx: &mut [i64; 6]) -> i32 {
        self.rank2a(x, -1, cx, None)
    }

    pub fn for_each_leaf(&self, f: &mut dyn FnMut(&[u8])) {
        fn walk(b: *mut Slot, depth: usize, f: &mut dyn FnMut(&[u8])) {
            let n = unsafe { bucket_n(b) };
            if unsafe { bucket_bottom(b) } {
                if depth >= ROPE_MAX_DEPTH {
                    crate::log::assert_fail(
                        "rope.c:223: rope_itr_next_block: Assertion `i->d < ROPE_MAX_DEPTH'",
                    );
                }
                let slots = unsafe { bucket_slice(b, n) };
                for sl in slots.iter() {
                    f(Rope::leaf_slice(sl.leaf()));
                }
            } else {
                let slots = unsafe { bucket_slice(b, n) };
                for sl in slots.iter() {
                    walk(sl.p, depth + 1, f);
                }
            }
        }
        walk(self.root, 0, f);
    }

    pub fn print_node(&self, out: &mut Vec<u8>) {
        fn rec(b: *mut Slot, out: &mut Vec<u8>) {
            out.push(b'(');
            let n = unsafe { bucket_n(b) };
            let slots = unsafe { bucket_slice(b, n) };
            if unsafe { bucket_bottom(b) } {
                for (i, sl) in slots.iter().enumerate() {
                    if i > 0 {
                        out.push(b',');
                    }
                    for (c, len) in rle::decode_runs(Rope::leaf_slice(sl.leaf())) {
                        for _ in 0..len {
                            out.push(b"$ACGTN"[c as usize]);
                        }
                    }
                }
            } else {
                for (i, sl) in slots.iter().enumerate() {
                    if i > 0 {
                        out.push(b',');
                    }
                    rec(sl.p, out);
                }
            }
            out.push(b')');
        }
        rec(self.root, out);
    }

    pub fn dump(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(&self.max_nodes.to_le_bytes());
        out.extend_from_slice(&self.block_len.to_le_bytes());
        self.dump_node(self.root, out);
    }

    fn dump_node(&self, b: *mut Slot, out: &mut Vec<u8>) {
        let n = unsafe { bucket_n(b) };
        let bottom = unsafe { bucket_bottom(b) };
        out.push(if bottom { 1 } else { 0 });
        out.extend_from_slice(&(n as i16).to_le_bytes());
        let slots = unsafe { bucket_slice(b, n) };
        if bottom {
            for sl in slots.iter() {
                for a in 0..6 {
                    out.extend_from_slice(&sl.c[a].to_le_bytes());
                }
                let payload = Self::leaf_slice(sl.leaf());
                out.extend_from_slice(&(payload.len() as u16).to_le_bytes());
                out.extend_from_slice(payload);
            }
        } else {
            for sl in slots.iter() {
                self.dump_node(sl.p, out);
            }
        }
    }
}

// ---------------- restore ----------------

pub struct Cursor<'a> {
    pub data: &'a [u8],
    pub pos: usize,
}

impl<'a> Cursor<'a> {
    pub fn new(data: &'a [u8]) -> Self {
        Cursor { data, pos: 0 }
    }
    pub fn read_bytes(&mut self, n: usize) -> Vec<u8> {
        let mut v = vec![0u8; n];
        let avail = self.data.len().saturating_sub(self.pos);
        let take = avail.min(n);
        v[..take].copy_from_slice(&self.data[self.pos..self.pos + take]);
        self.pos += take;
        v
    }
    pub fn u8(&mut self) -> u8 {
        self.read_bytes(1)[0]
    }
    pub fn i16(&mut self) -> i16 {
        let b = self.read_bytes(2);
        i16::from_le_bytes([b[0], b[1]])
    }
    pub fn u16(&mut self) -> u16 {
        let b = self.read_bytes(2);
        u16::from_le_bytes([b[0], b[1]])
    }
    pub fn i32(&mut self) -> i32 {
        let b = self.read_bytes(4);
        i32::from_le_bytes([b[0], b[1], b[2], b[3]])
    }
    pub fn i64(&mut self) -> i64 {
        let b = self.read_bytes(8);
        i64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
    }
}

impl Rope {
    fn restore_node(&mut self, cur: &mut Cursor) -> (*mut Slot, [i64; 6]) {
        let is_bottom = cur.u8() != 0;
        let n_i16 = cur.i16();
        let n = n_i16 as usize;
        // Oversized/corrupt n: allocate enough capacity for the
        // claimed slots (C would overflow its fixed bucket).
        let cap = self.seg_len().max((n_i16.max(0) as usize) + 2);
        let b = self.alloc_bucket_cap(is_bottom, cap);
        unsafe {
            (*b).set_n(n);
        }
        if is_bottom {
            for i in 0..n {
                let mut c = [0i64; 6];
                for a in 0..6 {
                    c[a] = cur.i64();
                }
                let len = cur.u16() as usize;
                let payload = cur.read_bytes(len);
                let leaf = self.alloc_leaf();
                self.set_leaf_payload(leaf, &payload);
                let sl = unsafe { slot_at_mut(b, i) };
                sl.c = c;
                sl.p = leaf as *mut Slot;
            }
        } else {
            for i in 0..n {
                let (cb, cc) = self.restore_node(cur);
                let sl = unsafe { slot_at_mut(b, i) };
                sl.p = cb;
                sl.c = cc;
            }
        }
        let mut c = [0i64; 6];
        for i in 0..n {
            let sl = unsafe { slot_at_mut(b, i) };
            sl.set_l(sl.c.iter().sum());
            for a in 0..6 {
                c[a] += sl.c[a];
            }
        }
        (b, c)
    }

    pub fn restore(cur: &mut Cursor) -> Rope {
        let max_nodes = cur.i32();
        let block_len = cur.i32();
        let mut r = Rope::empty_with_params(max_nodes, block_len);
        let (root, c) = r.restore_node(cur);
        r.root = root;
        r.c = c;
        r
    }
}
