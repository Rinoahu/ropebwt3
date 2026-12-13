//! dawg.c: lightweight query BWT + DAWG construction (node ids observable), linear DAWG.

use std::collections::HashMap;
use std::rc::Rc;

use crate::io::nt6_of;
use crate::log;

pub struct Bwtl {
    pub seq_len: i32,
    pub primary: i32,
    pub occ: Vec<i32>,
    pub sa: Vec<i32>,
    pub acc: [i32; 5],
    pub bwt: Vec<u32>,
    cnt_table: [u32; 256],
}

fn b0(b: &Bwtl, k: i32) -> i32 {
    ((b.bwt[(k >> 4) as usize] >> (((!k & 0xf) << 1) as u32)) & 3) as i32
}

pub fn bwtl_gen(seq: &[u8]) -> Bwtl {
    let len = seq.len() as i32;
    let mut s8: Vec<u8> = Vec::with_capacity(seq.len());
    for &b in seq {
        let mut v = nt6_of(b);
        if v == 5 {
            v = 1;
        }
        s8.push(v);
    }
    let sa_sorted = crate::sais::sa_single(&s8);
    let mut sa: Vec<i32> = Vec::with_capacity(seq.len() + 1);
    sa.push(len);
    sa.extend_from_slice(&sa_sorted);
    let mut primary: i32 = 0;
    let mut s: Vec<u8> = vec![0u8; (len + 1) as usize];
    for i in 0..=len {
        if sa[i as usize] == 0 {
            primary = i;
        } else {
            s[i as usize] = s8[(sa[i as usize] - 1) as usize] - 1;
        }
    }
    for i in primary..len {
        s[i as usize] = s[(i + 1) as usize];
    }
    let bwt_size = ((len + 15) / 16).max(0) as usize;
    let mut bwt = vec![0u32; bwt_size];
    for i in 0..len {
        bwt[(i >> 4) as usize] |= (s[i as usize] as u32) << (((15 - (i & 15)) << 1) as u32);
    }
    // occ checkpoints
    let n_occ = (((len + 16) / 16) * 4).max(0) as usize;
    let mut occ = vec![0i32; n_occ];
    let mut c = [0i32; 4];
    // temporary Bwtl-like access for B0 during occ build: use packed bwt directly
    let b0_at = |bwtv: &[u32], k: i32| -> i32 {
        ((bwtv[(k >> 4) as usize] >> (((!k & 0xf) << 1) as u32)) & 3) as i32
    };
    let mut i = 0i32;
    while i < len {
        if i % 16 == 0 {
            let base = ((i / 16) * 4) as usize;
            occ[base..base + 4].copy_from_slice(&c);
        }
        c[b0_at(&bwt, i) as usize] += 1;
        i += 1;
    }
    if i % 16 == 0 {
        let base = ((i / 16) * 4) as usize;
        occ[base..base + 4].copy_from_slice(&c);
    }
    let mut acc = [0i32; 5];
    acc[1..5].copy_from_slice(&c);
    acc[0] = 1;
    for j in 1..5 {
        acc[j as usize] += acc[(j - 1) as usize];
    }
    // cnt table
    let mut cnt_table = [0u32; 256];
    for (idx, x) in cnt_table.iter_mut().enumerate() {
        let mut v: u32 = 0;
        for a in 0..4u32 {
            let ssum = (((idx & 3) as u32 == a) as u32)
                + ((((idx >> 2) & 3) as u32 == a) as u32)
                + ((((idx >> 4) & 3) as u32 == a) as u32)
                + ((idx >> 6) as u32 == a) as u32;
            v |= ssum << (a << 3);
        }
        *x = v;
    }
    let _ = b0;
    Bwtl {
        seq_len: len,
        primary,
        occ,
        sa,
        acc,
        bwt,
        cnt_table,
    }
}

impl Bwtl {
    pub fn rank1a(&self, k_in: i32, cnt: &mut [i32; 4]) {
        let mut k = k_in;
        if k > self.primary {
            k -= 1;
        }
        let base = ((k >> 4) << 2) as usize;
        cnt.copy_from_slice(&self.occ[base..base + 4]);
        if k % 16 == 0 {
            return;
        }
        k -= 1;
        let mask: u32 = !((1u32 << (((!k & 15) << 1) as u32)).wrapping_sub(1));
        let b = self.bwt[(k >> 4) as usize] & mask;
        let mut x = self.cnt_table[(b & 0xff) as usize]
            .wrapping_add(self.cnt_table[((b >> 8) & 0xff) as usize])
            .wrapping_add(self.cnt_table[((b >> 16) & 0xff) as usize])
            .wrapping_add(self.cnt_table[((b >> 24) & 0xff) as usize]);
        x = x.wrapping_sub((15 - (k & 15)) as u32);
        cnt[0] += (x & 0xff) as i32;
        cnt[1] += ((x >> 8) & 0xff) as i32;
        cnt[2] += ((x >> 16) & 0xff) as i32;
        cnt[3] += ((x >> 24) & 0xff) as i32;
    }

    pub fn rank2a(&self, k: i32, l: i32, cntk: &mut [i32; 4], cntl: &mut [i32; 4]) {
        self.rank1a(k, cntk);
        self.rank1a(l, cntl);
    }
}

#[derive(Clone, Default)]
pub struct DegCell {
    pub deg: i32,
    pub cnt: i32,
    pub id: i32,
}

#[derive(Clone, Default)]
pub struct DawgNode {
    pub pre: Vec<i32>,
    pub c: i32,
    pub lo: i32,
    pub hi: i32,
}

pub struct Dawg {
    pub nodes: Vec<DawgNode>,
    pub bwt: Option<Rc<Bwtl>>,
}

pub fn dawg_gen(q: &Rc<Bwtl>) -> Dawg {
    // sw_cal_deg
    let mut deg: HashMap<u64, DegCell> = HashMap::new();
    let root_key: u64 = (q.seq_len + 1) as u64; // lo=0, hi=seq_len+1
    deg.insert(
        root_key,
        DegCell {
            deg: 0,
            cnt: 0,
            id: 0,
        },
    );
    let mut stack: Vec<u64> = vec![root_key];
    while let Some(x) = stack.pop() {
        let (mut rlo, mut rhi) = ([0i32; 4], [0i32; 4]);
        q.rank2a((x >> 32) as i32, x as i32, &mut rlo, &mut rhi);
        for c in (0..4).rev() {
            let lo = q.acc[c as usize] + rlo[c as usize];
            let hi = q.acc[c as usize] + rhi[c as usize];
            if lo == hi {
                continue;
            }
            let key = ((lo as u64) << 32) | (hi as u32 as u64);
            match deg.get_mut(&key) {
                None => {
                    deg.insert(
                        key,
                        DegCell {
                            deg: 1,
                            cnt: 0,
                            id: 0,
                        },
                    );
                    stack.push(key);
                }
                Some(cell) => {
                    cell.deg += 1;
                }
            }
        }
    }
    let n_node = deg.len();
    let mut nodes: Vec<DawgNode> = vec![
        DawgNode {
            pre: Vec::new(),
            c: 0,
            lo: 0,
            hi: q.seq_len + 1
        };
        n_node
    ];
    for cell in deg.values_mut() {
        cell.cnt = 0;
        cell.id = 0;
    }
    let mut stack2: Vec<u64> = vec![root_key];
    let mut next_id: i32 = 1;
    while let Some(x) = stack2.pop() {
        let (mut rlo, mut rhi) = ([0i32; 4], [0i32; 4]);
        q.rank2a((x >> 32) as i32, x as i32, &mut rlo, &mut rhi);
        for c in (0..4).rev() {
            let lo = q.acc[c as usize] + rlo[c as usize];
            let hi = q.acc[c as usize] + rhi[c as usize];
            if lo == hi {
                continue;
            }
            let key = ((lo as u64) << 32) | (hi as u32 as u64);
            let cell = deg.get_mut(&key).expect("deg key present");
            cell.cnt += 1;
            if cell.cnt == cell.deg {
                cell.id = next_id;
                nodes[next_id as usize] = DawgNode {
                    pre: Vec::new(),
                    c: c + 1,
                    lo,
                    hi,
                };
                next_id += 1;
                stack2.push(key);
            }
        }
    }
    // populate predecessors
    let mut pres: Vec<Vec<i32>> = vec![Vec::new(); n_node];
    for i in 0..n_node {
        let (node_lo, node_hi) = (nodes[i].lo, nodes[i].hi);
        let (mut rlo, mut rhi) = ([0i32; 4], [0i32; 4]);
        q.rank2a(node_lo, node_hi, &mut rlo, &mut rhi);
        for c in 0..4 {
            let lo = q.acc[c as usize] + rlo[c as usize];
            let hi = q.acc[c as usize] + rhi[c as usize];
            if lo == hi {
                continue;
            }
            let key = ((lo as u64) << 32) | (hi as u32 as u64);
            let cid = deg.get(&key).unwrap().id as usize;
            pres[cid].push(i as i32);
        }
    }
    for i in 0..n_node {
        nodes[i].pre = std::mem::take(&mut pres[i]);
    }
    if log::dbg_flag() & log::DBG_DAWG != 0 {
        for (i, p) in nodes.iter().enumerate() {
            let mut line = format!("DG\t{}\t[{},{} )\t", i, p.lo, p.hi).replace(" )", ")");
            for (j, v) in p.pre.iter().enumerate() {
                if j > 0 {
                    line.push(',');
                }
                line.push_str(&v.to_string());
            }
            line.push('\n');
            log::elog(line.as_bytes());
        }
    }
    Dawg {
        nodes,
        bwt: Some(q.clone()),
    }
}

pub fn dawg_gen_linear(len: i32, seq: &[u8]) -> Dawg {
    let mut nodes: Vec<DawgNode> = Vec::with_capacity((len + 1).max(0) as usize);
    nodes.push(DawgNode {
        pre: Vec::new(),
        c: -1,
        lo: len,
        hi: -1,
    });
    for i in 0..len {
        let lo = len - 1 - i;
        nodes.push(DawgNode {
            pre: vec![i],
            c: nt6_of(seq[lo as usize]) as i32,
            lo,
            hi: -1,
        });
    }
    Dawg { nodes, bwt: None }
}
