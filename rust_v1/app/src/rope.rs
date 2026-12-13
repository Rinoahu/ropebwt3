//! rope.c: B+-tree over RLE leaf blocks, ported with arena indices instead of
//! pointers. Split timing and tree shape replicate C exactly (FMR byte identity).

use crate::rle;

#[derive(Clone, Copy, PartialEq)]
pub enum Child {
    Bucket(usize),
    Leaf(usize),
}

#[derive(Clone, Copy)]
pub struct Slot {
    pub c: [i64; 6],
    pub l: i64,
    pub child: Child,
}

impl Default for Slot {
    fn default() -> Self {
        Slot {
            c: [0; 6],
            l: 0,
            child: Child::Leaf(usize::MAX),
        }
    }
}

pub struct Bucket {
    pub n: usize,
    pub is_bottom: bool,
    pub slots: Vec<Slot>,
}

pub struct Rope {
    pub max_nodes: i32,
    pub block_len: i32,
    pub c: [i64; 6],
    buckets: Vec<Bucket>,
    leaves: Vec<Vec<u8>>,
    root: usize,
    cache: Option<(usize, rle::LeafCache)>,
    hint: Option<Hint>,
}

struct Hint {
    path: Vec<(usize, usize)>,
    leaf: usize,
    leaf_start_y: i64,
    occ_before: [i64; 6],
}

pub const ROPE_MAX_DEPTH: usize = 80;
pub const ROPE_DEF_MAX_NODES: i32 = 64;
pub const ROPE_DEF_BLOCK_LEN: i32 = 512;

impl Rope {
    fn slot_cap(&self) -> usize {
        std::cmp::max(self.max_nodes, 1) as usize
    }

    fn alloc_bucket(&mut self, is_bottom: bool) -> usize {
        let cap = self.slot_cap();
        self.buckets.push(Bucket {
            n: 0,
            is_bottom,
            slots: vec![Slot::default(); cap],
        });
        self.buckets.len() - 1
    }

    fn alloc_leaf(&mut self) -> usize {
        self.leaves.push(Vec::new());
        self.leaves.len() - 1
    }

    fn ensure_slot(&mut self, b: usize, idx: usize) {
        while self.buckets[b].slots.len() <= idx {
            self.buckets[b].slots.push(Slot::default());
        }
    }

    pub fn new(max_nodes: i32, block_len: i32) -> Rope {
        let block_len = if block_len < 32 { 32 } else { block_len };
        let max_nodes = ((max_nodes + 1) >> 1) << 1;
        let block_len = (block_len + 7) >> 3 << 3;
        let mut r = Rope {
            max_nodes,
            block_len,
            c: [0; 6],
            buckets: Vec::new(),
            leaves: Vec::new(),
            root: 0,
            cache: None,
            hint: None,
        };
        let root = r.alloc_bucket(true);
        r.buckets[root].n = 1;
        let leaf = r.alloc_leaf();
        r.buckets[root].slots[0].child = Child::Leaf(leaf);
        r.root = root;
        r
    }

    fn empty_with_params(max_nodes: i32, block_len: i32) -> Rope {
        Rope {
            max_nodes,
            block_len,
            c: [0; 6],
            buckets: Vec::new(),
            leaves: Vec::new(),
            root: 0,
            cache: None,
            hint: None,
        }
    }

    fn child_bucket(&self, ch: Child) -> usize {
        match ch {
            Child::Bucket(b) => b,
            Child::Leaf(_) => usize::MAX,
        }
    }

    /// split_node(rope, u, v): split the child bucket of slot v (in bucket u).
    /// Returns the slot (bucket, idx) for v (in the new root in the root case).
    fn split_node(&mut self, u: Option<usize>, v_in: Option<(usize, usize)>) -> (usize, usize) {
        let (u_b, mut v) = (u, v_in);
        if u_b.is_none() {
            // only at root: add a new root whose only child is the old root
            let old_root = self.root;
            let new_root = self.alloc_bucket(false);
            self.buckets[new_root].n = 1;
            self.buckets[new_root].slots[0].child = Child::Bucket(old_root);
            self.buckets[new_root].slots[0].c = self.c;
            let s: i64 = self.c.iter().sum();
            self.buckets[new_root].slots[0].l = s;
            self.root = new_root;
            v = Some((new_root, 0));
        }
        let (v_b, v_i) = v.unwrap();
        let is_bottom = self.buckets[v_b].is_bottom;
        let half = (self.max_nodes.max(0) / 2) as usize;
        // make room for a new slot after v
        if v_i != self.buckets[v_b].n - 1 {
            let n = self.buckets[v_b].n;
            // memmove slots[i+1..n] -> slots[i+2..n+1]
            self.ensure_slot(v_b, n);
            self.buckets[v_b].slots.copy_within(v_i + 1..n, v_i + 2);
        }
        self.buckets[v_b].n += 1;
        let w_i = v_i + 1;
        self.ensure_slot(v_b, w_i);
        self.buckets[v_b].slots[w_i] = Slot::default();
        // w child allocation
        let w_child = if is_bottom {
            Child::Leaf(self.alloc_leaf())
        } else {
            Child::Bucket(self.alloc_bucket(false))
        };
        self.buckets[v_b].slots[w_i].child = w_child;
        let mut w_c = [0i64; 6];
        if is_bottom {
            let v_leaf = match self.buckets[v_b].slots[v_i].child {
                Child::Leaf(l) => l,
                _ => unreachable!(),
            };
            let w_leaf = match w_child {
                Child::Leaf(l) => l,
                _ => unreachable!(),
            };
            let (left, right) = rle::split(&self.leaves[v_leaf].clone());
            self.leaves[v_leaf] = left;
            self.leaves[w_leaf] = right.clone();
            w_c = rle::count_runs(&right);
        } else {
            let p_b = self.child_bucket(self.buckets[v_b].slots[v_i].child);
            let q_b = self.child_bucket(w_child);
            let p_is_bottom = self.buckets[p_b].is_bottom;
            self.buckets[p_b].n -= half;
            let src = self.buckets[p_b].n;
            self.ensure_slot(q_b, half.saturating_sub(1));
            for t in 0..half {
                let s = self.buckets[p_b].slots[src + t];
                self.buckets[q_b].slots[t] = s;
            }
            self.buckets[q_b].n = half;
            self.buckets[q_b].is_bottom = p_is_bottom;
            for t in 0..half {
                for a in 0..6 {
                    w_c[a] += self.buckets[q_b].slots[t].c[a];
                }
            }
        }
        let w_l: i64 = w_c.iter().sum();
        self.buckets[v_b].slots[w_i].c = w_c;
        self.buckets[v_b].slots[w_i].l = w_l;
        for a in 0..6 {
            self.buckets[v_b].slots[v_i].c[a] -= w_c[a];
        }
        self.buckets[v_b].slots[v_i].l -= w_l;
        (v_b, v_i)
    }

    /// rope_insert_run: insert (a, rl) after x symbols; returns rank of a at x.
    pub fn insert_run(&mut self, x_in: i64, a: usize, rl: i64) -> i64 {
        let x = x_in;
        // Descent-path hint fast path: if the previous insert targeted the
        // same leaf and x still falls in it, skip slot scanning (validity
        // rechecked against current bucket structure; falls back otherwise).
        if let Some(h) = self.hint.take() {
            if x >= h.leaf_start_y && !h.path.is_empty() {
                let mut cur = self.root;
                let mut ok = h.path[0].0 == cur;
                let mut leaf_slot: Option<(usize, usize)> = None;
                if ok {
                    for (lvl, &(bk, si)) in h.path.iter().enumerate() {
                        if bk != cur
                            || si >= self.buckets[bk].n
                            || self.buckets[bk].n as i32 == self.max_nodes
                        {
                            ok = false;
                            break;
                        }
                        let child = self.buckets[bk].slots[si].child;
                        if lvl + 1 == h.path.len() {
                            match child {
                                Child::Leaf(l) if l == h.leaf => leaf_slot = Some((bk, si)),
                                _ => {
                                    ok = false;
                                }
                            }
                        } else {
                            match child {
                                Child::Bucket(cb) if cb == h.path[lvl + 1].0 => cur = cb,
                                _ => {
                                    ok = false;
                                }
                            }
                        }
                        if !ok {
                            break;
                        }
                    }
                }
                if ok {
                    let (bk, si) = leaf_slot.unwrap();
                    let leaf_l = self.buckets[bk].slots[si].l;
                    if x <= h.leaf_start_y + leaf_l {
                        for &(abk, asi) in &h.path[..h.path.len() - 1] {
                            self.buckets[abk].slots[asi].c[a] += rl;
                            self.buckets[abk].slots[asi].l += rl;
                        }
                        self.c[a] += rl;
                        let mut cntb = [0i64; 6];
                        let new_len = {
                            let mut lc: Option<rle::LeafCache> = match self.cache {
                                Some((lid, c)) if lid == h.leaf => Some(c),
                                _ => None,
                            };
                            let payload = &mut self.leaves[h.leaf];
                            let nl = rle::insert_run_cached(
                                payload,
                                x - h.leaf_start_y,
                                a as u8,
                                rl,
                                &mut cntb,
                                &mut lc,
                            );
                            self.cache = lc.map(|c| (h.leaf, c));
                            nl
                        };
                        let zret = h.occ_before[a] + cntb[a];
                        self.buckets[bk].slots[si].c[a] += rl;
                        self.buckets[bk].slots[si].l += rl;
                        if (new_len as i64) + rle::RLE_MIN_SPACE > self.block_len as i64 {
                            self.split_node(Some(bk), Some((bk, si)));
                            self.cache = None;
                            self.hint = None;
                        } else {
                            self.hint = Some(h);
                        }
                        return zret;
                    }
                }
            }
        }
        let mut path: Vec<(usize, usize)> = Vec::new();
        let mut split_happened = false;
        let mut u: Option<usize> = None;
        let mut v: Option<(usize, usize)> = None;
        let mut p: usize = self.root;
        let (mut y, mut z) = (0i64, 0i64);
        let mut zc = [0i64; 6];
        loop {
            if self.buckets[p].n == self.max_nodes as usize {
                split_happened = true;
                let vs = self.split_node(u, v);
                v = Some(vs);
                let vl = self.buckets[vs.0].slots[vs.1].l;
                if y + vl < x {
                    y += vl;
                    z += self.buckets[vs.0].slots[vs.1].c[a];
                    for t in 0..6 {
                        zc[t] += self.buckets[vs.0].slots[vs.1].c[t];
                    }
                    let nv = (vs.0, vs.1 + 1);
                    v = Some(nv);
                    p = self.child_bucket(self.buckets[nv.0].slots[nv.1].child);
                }
            }
            u = Some(p);
            let bk = p;
            let v_l = v.map(|vs| self.buckets[vs.0].slots[vs.1].l).unwrap_or(0);
            let mut si: i64 = 0;
            {
                let slots = &self.buckets[bk].slots[..self.buckets[bk].n];
                if let Some(vs) = v {
                    let vc_a = self.buckets[vs.0].slots[vs.1].c[a];
                    if x - y > (v_l >> 1) {
                        // search backward from bucket end
                        y += v_l;
                        z += vc_a;
                        if let Some(vs2) = v {
                            for t in 0..6 {
                                zc[t] += self.buckets[vs2.0].slots[vs2.1].c[t];
                            }
                        }
                        let mut found: i64 = 0;
                        for (idx, sl) in slots.iter().enumerate().rev() {
                            if y < x {
                                found = idx as i64 + 1;
                                break;
                            }
                            y -= sl.l;
                            z -= sl.c[a];
                            for t in 0..6 {
                                zc[t] -= sl.c[t];
                            }
                            found = idx as i64;
                        }
                        si = found;
                    } else {
                        for (idx, sl) in slots.iter().enumerate() {
                            if y + sl.l < x {
                                y += sl.l;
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
                        if y + sl.l < x {
                            y += sl.l;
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
            if !(si >= 0 && (si as usize) < self.buckets[bk].n) {
                crate::log::assert_fail("rope.c:131: rope_insert_run: Assertion `p - u < u->n'");
            }
            if let Some(vs) = v {
                self.buckets[vs.0].slots[vs.1].c[a] += rl;
                self.buckets[vs.0].slots[vs.1].l += rl;
            }
            path.push((bk, si as usize));
            let child = self.buckets[bk].slots[si as usize].child;
            v = Some((bk, si as usize));
            let is_bottom = self.buckets[bk].is_bottom;
            p = self.child_bucket(child);
            if is_bottom {
                break;
            }
        }
        self.c[a] += rl;
        let vs = v.unwrap();
        let leaf_id = match self.buckets[vs.0].slots[vs.1].child {
            Child::Leaf(l) => l,
            _ => unreachable!(),
        };
        let mut cntb = [0i64; 6];
        let new_len = {
            let mut lc: Option<rle::LeafCache> = match self.cache {
                Some((lid, c)) if lid == leaf_id => Some(c),
                _ => None,
            };
            let payload = &mut self.leaves[leaf_id];
            let nl = rle::insert_run_cached(payload, x - y, a as u8, rl, &mut cntb, &mut lc);
            self.cache = lc.map(|c| (leaf_id, c));
            nl
        };
        z += cntb[a];
        self.buckets[vs.0].slots[vs.1].c[a] += rl;
        self.buckets[vs.0].slots[vs.1].l += rl;
        if (new_len as i64) + rle::RLE_MIN_SPACE > self.block_len as i64 {
            self.split_node(u, v);
            self.cache = None;
            self.hint = None;
        } else if !split_happened {
            self.hint = Some(Hint {
                path,
                leaf: leaf_id,
                leaf_start_y: y,
                occ_before: zc,
            });
        } else {
            self.hint = None;
        }
        z
    }

    fn count_to_leaf(&self, x: i64) -> ((usize, usize), [i64; 6], i64) {
        let mut cx = [0i64; 6];
        let mut y: i64 = 0;
        let mut bk = self.root;
        loop {
            let mut si = 0usize;
            for (idx, sl) in self.buckets[bk].slots[..self.buckets[bk].n]
                .iter()
                .enumerate()
            {
                if y + sl.l <= x {
                    y += sl.l;
                    for a in 0..6 {
                        cx[a] += sl.c[a];
                    }
                    si = idx + 1;
                } else {
                    si = idx;
                    break;
                }
            }
            if self.buckets[bk].is_bottom {
                return ((bk, si), cx, x - y);
            }
            bk = self.child_bucket(self.buckets[bk].slots[si].child);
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
        let leaf_id = match self.buckets[slot.0].slots[slot.1].child {
            Child::Leaf(l) => l,
            _ => unreachable!(),
        };
        let leaf_l = self.buckets[slot.0].slots[slot.1].l;
        let leaf_c = self.buckets[slot.0].slots[slot.1].c;
        let payload = &self.leaves[leaf_id];
        match cy {
            None => {
                let _ = leaf_c;
                let _ = y;
                rle::rank2a(payload, rest, rest, cx, None)
            }
            Some(cy) if y >= x && rest + (y - x) <= leaf_l => {
                *cy = cx0;
                rle::rank2a(payload, rest, rest + (y - x), cx, Some(cy))
            }
            Some(cy) => {
                let ret = rle::rank2a(payload, rest, rest, cx, None);
                if y >= tot {
                    *cy = self.c;
                } else {
                    let (slot2, cy0, rest2) = self.count_to_leaf(y);
                    *cy = cy0;
                    let leaf2 = match self.buckets[slot2.0].slots[slot2.1].child {
                        Child::Leaf(l) => l,
                        _ => unreachable!(),
                    };
                    rle::rank2a(&self.leaves[leaf2], rest2, rest2, cy, None);
                }
                ret
            }
        }
    }

    pub fn rank1a(&self, x: i64, cx: &mut [i64; 6]) -> i32 {
        self.rank2a(x, -1, cx, None)
    }

    pub fn for_each_leaf(&self, f: &mut dyn FnMut(&[u8])) {
        fn walk(r: &Rope, b: usize, depth: usize, f: &mut dyn FnMut(&[u8])) {
            let bk = &r.buckets[b];
            if bk.is_bottom {
                if depth >= ROPE_MAX_DEPTH {
                    crate::log::assert_fail(
                        "rope.c:223: rope_itr_next_block: Assertion `i->d < ROPE_MAX_DEPTH'",
                    );
                }
                for i in 0..bk.n {
                    if let Child::Leaf(l) = bk.slots[i].child {
                        f(&r.leaves[l]);
                    }
                }
            } else {
                for i in 0..bk.n {
                    let cb = r.child_bucket(bk.slots[i].child);
                    walk(r, cb, depth + 1, f);
                }
            }
        }
        walk(self, self.root, 0, f);
    }

    pub fn print_node(&self, out: &mut Vec<u8>) {
        fn rec(r: &Rope, b: usize, out: &mut Vec<u8>) {
            let bk = &r.buckets[b];
            out.push(b'(');
            if bk.is_bottom {
                for i in 0..bk.n {
                    if i > 0 {
                        out.push(b',');
                    }
                    if let Child::Leaf(l) = bk.slots[i].child {
                        for (c, len) in rle::decode_runs(&r.leaves[l]) {
                            for _ in 0..len {
                                out.push(b"$ACGTN"[c as usize]);
                            }
                        }
                    }
                }
            } else {
                for i in 0..bk.n {
                    if i > 0 {
                        out.push(b',');
                    }
                    let cb = r.child_bucket(bk.slots[i].child);
                    rec(r, cb, out);
                }
            }
            out.push(b')');
        }
        rec(self, self.root, out);
    }

    pub fn dump(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(&self.max_nodes.to_le_bytes());
        out.extend_from_slice(&self.block_len.to_le_bytes());
        self.dump_node(self.root, out);
    }

    fn dump_node(&self, b: usize, out: &mut Vec<u8>) {
        let bk = &self.buckets[b];
        out.push(if bk.is_bottom { 1 } else { 0 });
        out.extend_from_slice(&(bk.n as i16).to_le_bytes());
        if bk.is_bottom {
            for i in 0..bk.n {
                for a in 0..6 {
                    out.extend_from_slice(&bk.slots[i].c[a].to_le_bytes());
                }
                if let Child::Leaf(l) = bk.slots[i].child {
                    let payload = &self.leaves[l];
                    out.extend_from_slice(&(payload.len() as u16).to_le_bytes());
                    out.extend_from_slice(payload);
                }
            }
        } else {
            for i in 0..bk.n {
                let cb = self.child_bucket(bk.slots[i].child);
                self.dump_node(cb, out);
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
    fn restore_node(&mut self, cur: &mut Cursor) -> (usize, [i64; 6]) {
        let is_bottom = cur.u8() != 0;
        let n_i16 = cur.i16();
        let n = n_i16 as usize;
        let b = self.alloc_bucket(is_bottom);
        self.buckets[b].n = n;
        self.buckets[b].is_bottom = is_bottom;
        if n > self.slot_cap() {
            // corrupt/oversized file: grow slot storage (C would overflow)
            self.buckets[b].slots.resize(n, Slot::default());
        }
        if is_bottom {
            for i in 0..n {
                self.ensure_slot(b, i);
                let mut c = [0i64; 6];
                for a in 0..6 {
                    c[a] = cur.i64();
                }
                let len = cur.u16() as usize;
                let payload = cur.read_bytes(len);
                let leaf = self.alloc_leaf();
                self.leaves[leaf] = payload;
                self.buckets[b].slots[i].c = c;
                self.buckets[b].slots[i].child = Child::Leaf(leaf);
            }
        } else {
            for i in 0..n {
                self.ensure_slot(b, i);
                let (cb, cc) = self.restore_node(cur);
                self.buckets[b].slots[i].child = Child::Bucket(cb);
                self.buckets[b].slots[i].c = cc;
            }
        }
        let mut c = [0i64; 6];
        for i in 0..n {
            self.buckets[b].slots[i].l = self.buckets[b].slots[i].c.iter().sum();
            for a in 0..6 {
                c[a] += self.buckets[b].slots[i].c[a];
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
