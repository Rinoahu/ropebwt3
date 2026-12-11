//! mrope.c: six-rope BWT (FMR), rank, print/dump/restore, mr_insert1,
//! mr_insert_multi (ropebwt2 column insertion; threaded version equivalent
//! per-rope sequences are reproduced serially, with the same log line).

use crate::log;
use crate::rope::{Cursor, Rope};

pub const MR_SO_IO: u8 = 0;
pub const MR_SO_RLO: u8 = 1;
pub const MR_SO_RCLO: u8 = 2;

pub struct MRope {
    pub so: u8,
    pub thr_min: i32,
    pub r: Vec<Rope>,
}

impl MRope {
    pub fn new(max_nodes: i32, block_len: i32, sorting_order: u8) -> MRope {
        MRope {
            so: sorting_order,
            thr_min: 1000,
            r: (0..6).map(|_| Rope::new(max_nodes, block_len)).collect(),
        }
    }

    pub fn get_c(&self) -> [i64; 6] {
        let mut c = [0i64; 6];
        for a in 0..6 {
            for b in 0..6 {
                c[b] += self.r[a].c[b];
            }
        }
        c
    }

    /// mr_get_ac: note C's tot return value uses the buggy cumulative loop in
    /// mr_get_c (tot += c[a] after each rope). Reproduced for return-value fidelity.
    pub fn get_ac(&self) -> ([i64; 7], i64) {
        let mut c = [0i64; 6];
        let mut tot: i64 = 0;
        for a in 0..6 {
            for b in 0..6 {
                c[b] += self.r[a].c[b];
            }
            tot += c[a];
        }
        let mut ac = [0i64; 7];
        for a in 1..=6 {
            ac[a] = ac[a - 1] + c[a - 1];
        }
        (ac, tot)
    }

    pub fn rank2a(&self, x: i64, y_in: i64, cx: &mut [i64; 6], cy: Option<&mut [i64; 6]>) -> i32 {
        let mut cy_opt = cy;
        let y = if cy_opt.is_none() { -1 } else { y_in };
        let mut c = [0i64; 6];
        let (mut a, mut z, mut l) = (0usize, 0i64, 0i64);
        while a < 6 && z < x {
            let ca = self.r[a].c;
            l = ca.iter().sum();
            if z + l > x {
                break;
            }
            for b in 0..6 {
                c[b] += ca[b];
            }
            z += l;
            a += 1;
        }
        while a < 6 {
            let ca = self.r[a].c;
            l = ca.iter().sum();
            if l != 0 {
                break;
            }
            a += 1;
        }
        if a == 6 {
            *cx = c;
            if y >= x {
                if let Some(cy) = cy_opt.as_deref_mut() {
                    *cy = c;
                }
            }
            return -1;
        }
        if y >= x && z + l >= y {
            let ret = match cy_opt.as_deref_mut() {
                Some(cy) => self.r[a].rank2a(x - z, y - z, cx, Some(cy)),
                None => self.r[a].rank1a(x - z, cx),
            };
            for b in 0..6 {
                cx[b] += c[b];
            }
            if let Some(cy) = cy_opt.as_deref_mut() {
                for b in 0..6 {
                    cy[b] += c[b];
                }
            }
            return ret;
        }
        let ret = self.r[a].rank1a(x - z, cx);
        for b in 0..6 {
            cx[b] += c[b];
            c[b] += self.r[a].c[b];
        }
        if y < x {
            return ret;
        }
        a += 1;
        z += l;
        while a < 6 {
            let ca = self.r[a].c;
            l = ca.iter().sum();
            if z + l > y {
                break;
            }
            for b in 0..6 {
                c[b] += ca[b];
            }
            z += l;
            a += 1;
        }
        let cy = cy_opt.unwrap();
        if a == 6 {
            *cy = c;
            return ret;
        }
        if y != z + l {
            self.r[a].rank1a(y - z, cy);
        } else {
            *cy = self.r[a].c;
        }
        for b in 0..6 {
            cy[b] += c[b];
        }
        ret
    }

    pub fn rank1a(&self, x: i64, cx: &mut [i64; 6]) -> i32 {
        self.rank2a(x, -1, cx, None)
    }

    pub fn for_each_leaf(&self, f: &mut dyn FnMut(&[u8])) {
        for a in 0..6 {
            self.r[a].for_each_leaf(f);
        }
    }

    pub fn print_bwt(&self, out: &mut Vec<u8>) {
        self.for_each_leaf(&mut |block| {
            for (c, l) in crate::rle::decode_runs(block) {
                for _ in 0..l {
                    out.push(b"$ACGTN"[c as usize]);
                }
            }
        });
        out.push(b'\n');
    }

    pub fn print_tree(&self, out: &mut Vec<u8>) {
        for a in 0..6 {
            self.r[a].print_node(out);
        }
        out.push(b'\n');
    }

    pub fn dump(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(b"RB\x02");
        out.push(self.so);
        for a in 0..6 {
            self.r[a].dump(out);
        }
    }

    pub fn restore(cur: &mut Cursor) -> Option<MRope> {
        let magic = cur.read_bytes(4);
        if magic.len() < 3 || &magic[..3] != b"RB\x02" {
            return None;
        }
        let so = magic[3];
        let mut ropes = Vec::with_capacity(6);
        for _ in 0..6 {
            ropes.push(Rope::restore(cur));
        }
        let mr = MRope {
            so,
            thr_min: 1000,
            r: ropes,
        };
        let c = mr.get_c();
        log::elog(
            format!(
                "[M::mr_restore] ($, A, C, G, T, N) = ({}, {}, {}, {}, {}, {})\n",
                c[0], c[1], c[2], c[3], c[4], c[5]
            )
            .as_bytes(),
        );
        Some(mr)
    }

    pub fn insert_multi(&mut self, s: &[u8], is_thr: bool) {
        if self.thr_min < 0 {
            self.thr_min = 0;
        }
        let len = s.len();
        if len == 0 || s[len - 1] != 0 {
            // C asserts; valid build batches always end with 0
            debug_assert!(len > 0 && s[len - 1] == 0);
            if len == 0 {
                return;
            }
        }
        let is_srt = self.so != MR_SO_IO;
        let is_comp = self.so == MR_SO_RCLO;
        // split into strings
        let m = s.iter().filter(|&&b| b == 0).count();
        let mut prev: Vec<Triple> = Vec::with_capacity(m);
        {
            let mut q = 0usize;
            for p in 0..len {
                if s[p] == 0 {
                    prev.push(Triple {
                        l: 0,
                        u: 0,
                        c: 0,
                        p: q,
                    });
                    q = p + 1;
                }
            }
        }
        let mut n0: i64 = 0;
        for k in 0..6 {
            n0 += self.r[k].c[0];
        }
        for k in 0..m {
            if is_srt {
                prev[k].l = 0;
                prev[k].u = n0;
            } else {
                prev[k].l = n0 + k as i64;
                prev[k].u = n0 + k as i64;
            }
            prev[k].c = 0;
        }
        // first (last) column into rope 0
        {
            let mut first: Vec<Triple> = prev.clone();
            self.insert_multi_aux(0, &mut first, s, is_comp);
            // aux mutated records in place; copy back l/u/c/p
            prev = first;
        }
        let mut curr: Vec<Triple> = vec![Triple::default(); m];
        let mut n_ins: i64 = 0; // C's reused n0 counter in the loop
        let mut stop_thr = false;
        while (m as i64) > n_ins {
            // counting over prev[n_ins..m]
            let mut c = [0i64; 6];
            for k in n_ins as usize..m {
                c[prev[k].c as usize] += 1;
            }
            // segment offsets in curr
            let mut seg = [0usize; 6];
            {
                let mut off = n_ins as usize;
                for b in 0..6 {
                    seg[b] = off;
                    off += c[b] as usize;
                }
            }
            if n_ins + c[0] < m as i64 {
                let mut cur_off = seg;
                for k in n_ins as usize..m {
                    let rec = prev[k];
                    let b = rec.c as usize;
                    curr[cur_off[b]] = rec;
                    cur_off[b] += 1;
                }
            }
            n_ins += c[0];

            if is_thr && !stop_thr {
                stop_thr = (m as i64) - n_ins <= self.thr_min as i64;
                for b in 1..6usize {
                    if c[b] > 0 {
                        let (lo, hi) = (seg[b], seg[b] + c[b] as usize);
                        let mut part: Vec<Triple> = curr[lo..hi].to_vec();
                        self.insert_multi_aux(b, &mut part, s, is_comp);
                        curr[lo..hi].copy_from_slice(&part);
                    }
                }
                if stop_thr && n_ins < m as i64 {
                    log::elog(b"[M::mr_insert_multi] Turn off parallelization for this batch as too few strings are left.\n");
                }
            } else {
                for b in 1..6usize {
                    if c[b] > 0 {
                        let (lo, hi) = (seg[b], seg[b] + c[b] as usize);
                        let mut part: Vec<Triple> = curr[lo..hi].to_vec();
                        self.insert_multi_aux(b, &mut part, s, is_comp);
                        curr[lo..hi].copy_from_slice(&part);
                    }
                }
            }
            if n_ins == m as i64 {
                break;
            }
            // update intervals to global coordinates (literal port):
            // for b in 1..6 { ac += r[b-1].c; for rec in curr-seg b: rec.l += ac[rec.c]; rec.u += ac[rec.c] }
            let mut ac = [0i64; 6];
            for b in 1..6usize {
                for a in 0..6 {
                    ac[a] += self.r[b - 1].c[a];
                }
                let lo = seg[b];
                let hi = seg[b] + c[b] as usize;
                for rec in curr[lo..hi].iter_mut() {
                    let cc = rec.c as usize;
                    rec.l += ac[cc];
                    rec.u += ac[cc];
                }
            }
            std::mem::swap(&mut curr, &mut prev);
        }
    }

    fn insert_multi_aux(&mut self, rope_idx: usize, a: &mut [Triple], s: &[u8], is_comp: bool) {
        let m = a.len();
        for k in 0..m {
            let p = a[k].p;
            a[k].c = if p < s.len() { s[p] } else { 0 };
            a[k].p = p + 1;
        }
        let mut beg = 0usize;
        let mut k = 1usize;
        while k <= m {
            if k == m || a[k].u != a[k - 1].u {
                let (l, u) = (a[beg].l, a[beg].u);
                let mut tl = [0i64; 6];
                let mut tu = [0i64; 6];
                if l == u && k == beg + 1 {
                    let v = self.r[rope_idx].insert_run(l, a[beg].c as usize, 1);
                    a[beg].l = v;
                    a[beg].u = v;
                    beg = k;
                    k += 1;
                    continue;
                } else if l != u {
                    self.r[rope_idx].rank2a(l, u, &mut tl, Some(&mut tu));
                }
                let mut c = [0i64; 6];
                for i in beg..k {
                    c[a[i].c as usize] += 1;
                }
                if c[0] > 0 {
                    self.r[rope_idx].insert_run(l, 0, c[0]);
                }
                let mut x = l + c[0] + (tu[0] - tl[0]);
                let (start, end, step): (i32, i32, i32) =
                    if is_comp { (4, 0, -1) } else { (1, 5, 1) };
                let mut b = start;
                while b != end {
                    let size = tu[b as usize] - tl[b as usize];
                    if c[b as usize] > 0 {
                        tl[b as usize] = self.r[rope_idx].insert_run(x, b as usize, c[b as usize]);
                        tu[b as usize] = tl[b as usize] + size;
                    }
                    x += c[b as usize] + size;
                    b += step;
                }
                if c[5] > 0 {
                    tu[5] -= tl[5];
                    tl[5] = self.r[rope_idx].insert_run(x, 5, c[5]);
                    tu[5] += tl[5];
                }
                for i in beg..k {
                    let cc = a[i].c as usize;
                    let (nl, nu) = (tl[cc], tu[cc]);
                    a[i].l = nl;
                    a[i].u = nu;
                }
                beg = k;
            }
            k += 1;
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Triple {
    l: i64,
    u: i64,
    c: u8,
    p: usize,
}

pub fn read_all_file_or_stdin(path: &[u8]) -> Option<Vec<u8>> {
    use std::io::Read;
    use std::os::unix::ffi::OsStrExt;
    if path == b"-" {
        let mut v = Vec::new();
        let _ = std::io::stdin().read_to_end(&mut v);
        Some(v)
    } else {
        let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
        std::fs::read(p).ok()
    }
}
