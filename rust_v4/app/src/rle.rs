//! RLE leaf blocks: "43+3" codec (rle.h/rle.c), logical insert/split/rank.

pub const RLE_MIN_SPACE: i64 = 18;

pub fn enc1(out: &mut Vec<u8>, c: u8, l: i64) {
    if l < (1 << 4) {
        out.push(((l << 3) | c as i64) as u8);
    } else if l < (1 << 8) {
        out.push((0xC0 | (l >> 6 << 3) | c as i64) as u8);
        out.push((0x80 | (l & 0x3f)) as u8);
    } else if l < (1 << 19) {
        out.push((0xE0 | (l >> 18 << 3) | c as i64) as u8);
        out.push((0x80 | (l >> 12 & 0x3f)) as u8);
        out.push((0x80 | (l >> 6 & 0x3f)) as u8);
        out.push((0x80 | (l & 0x3f)) as u8);
    } else {
        out.push((0xF0 | (l >> 42 << 3) | c as i64) as u8);
        let mut shift = 36;
        for _ in 1..8 {
            out.push((0x80 | ((l >> shift) & 0x3f)) as u8);
            shift -= 6;
        }
    }
}

pub fn dec1(p: &[u8], pos: &mut usize) -> (u8, i64) {
    let b0 = p[*pos];
    let c = b0 & 7;
    if b0 & 0x80 == 0 {
        let l = (b0 >> 3) as i64;
        *pos += 1;
        (c, l)
    } else if b0 >> 5 == 6 {
        let l = (((b0 & 0x18) as i64) << 3) | ((p[*pos + 1] & 0x3f) as i64);
        *pos += 2;
        (c, l)
    } else {
        let mut n = ((b0 & 0x10) >> 2) as i32 + 4;
        let mut l: i64 = ((b0 >> 3) & 1) as i64;
        *pos += 1;
        while n > 1 {
            n -= 1;
            l = (l << 6) | ((p[*pos] & 0x3f) as i64);
            *pos += 1;
        }
        (c, l)
    }
}

pub fn decode_runs(payload: &[u8]) -> Vec<(u8, i64)> {
    let mut runs = Vec::new();
    let mut pos = 0usize;
    while pos < payload.len() {
        runs.push(dec1(payload, &mut pos));
    }
    runs
}

#[cfg(test)]
pub fn encode_runs(runs: &[(u8, i64)]) -> Vec<u8> {
    let mut out = Vec::new();
    for &(c, l) in runs {
        if l > 0 {
            enc1(&mut out, c, l);
        }
    }
    out
}

pub fn count_runs(payload: &[u8]) -> [i64; 6] {
    let mut cnt = [0i64; 6];
    for (c, l) in decode_runs(payload) {
        cnt[c as usize] += l;
    }
    cnt
}

/// Cache of the last modified run in a leaf (mirrors C rpcache): byte offset
/// of a run start, symbols before it, and occ counts before it.
#[derive(Clone, Copy)]
pub struct LeafCache {
    pub beg_byte: usize,
    pub beg_z: i64,
    pub bc: [i64; 6],
}

/// Insert run (a, rl) after x symbols; fill cnt_before with occ counts of the
/// first x symbols (before insertion). Returns new payload byte length.
/// Byte-splice implementation with optional run cache; logically identical
/// to insert_run_ref. The cache (when supplied by the caller for the same
/// leaf) is updated to the modified run.
#[cfg(test)]
pub fn insert_run(
    payload: &mut Vec<u8>,
    x: i64,
    a: u8,
    rl: i64,
    cnt_before: &mut [i64; 6],
) -> usize {
    let mut none: Option<LeafCache> = None;
    insert_run_cached(payload, x, a, rl, cnt_before, &mut none)
}

pub fn insert_run_cached(
    payload: &mut Vec<u8>,
    x: i64,
    a: u8,
    rl: i64,
    cnt_before: &mut [i64; 6],
    cache: &mut Option<LeafCache>,
) -> usize {
    *cnt_before = [0; 6];
    if payload.is_empty() {
        let mut out = Vec::new();
        enc1(&mut out, a, rl);
        *payload = out;
        *cache = Some(LeafCache {
            beg_byte: 0,
            beg_z: 0,
            bc: [0; 6],
        });
        return payload.len();
    }
    // Scan state; may start from cache, with one full restart if prev needed.
    let (mut pos_byte, mut z, mut bc, mut from_cache) = match cache {
        Some(c) if x >= c.beg_z && c.beg_byte <= payload.len() => (c.beg_byte, c.beg_z, c.bc, true),
        _ => (0usize, 0i64, [0i64; 6], false),
    };
    let mut prev: Option<(usize, u8, i64, usize)> = None;
    'scan: loop {
        if pos_byte > 0 && pos_byte >= payload.len() {
            // append at end (x == total); prev is last run if we scanned it,
            // otherwise (cache pointed at end) fall through to restart logic below via prev=last from scan
            if prev.is_none() && from_cache {
                pos_byte = 0;
                z = 0;
                bc = [0; 6];
                from_cache = false;
                prev = None;
                continue 'scan;
            }
            *cnt_before = bc;
            let (p_start, pc, pl, p_end) = prev.unwrap();
            let mut mid: Vec<u8> = Vec::new();
            let (rep_start, rep_end) = if pc == a {
                enc1(&mut mid, a, pl + rl);
                (p_start, p_end)
            } else {
                enc1(&mut mid, a, rl);
                (payload.len(), payload.len())
            };
            let mod_info = if pc == a {
                let mut bc_at = bc;
                bc_at[pc as usize] -= pl;
                (p_start, z - pl, bc_at)
            } else {
                (payload.len(), z, bc)
            };
            // In-place replace [rep_start,rep_end) with mid (memmove tail).
            let old_len = payload.len();
            let new_len = old_len - (rep_end - rep_start) + mid.len();
            if mid.len() > rep_end - rep_start {
                payload.resize(new_len, 0);
            }
            payload.copy_within(rep_end..old_len, rep_start + mid.len());
            payload[rep_start..rep_start + mid.len()].copy_from_slice(&mid);
            payload.truncate(new_len);
            *cache = Some(LeafCache {
                beg_byte: mod_info.0,
                beg_z: mod_info.1,
                bc: mod_info.2,
            });
            return payload.len();
        }
        let run_start = pos_byte;
        let (c, l) = dec1(payload, &mut pos_byte);
        let run_end = pos_byte;
        if x < z + l {
            let pre = x - z;
            if pre == 0 && a != c && prev.is_none() && from_cache {
                // need previous run to decide merge; restart from leaf start
                pos_byte = 0;
                z = 0;
                bc = [0; 6];
                from_cache = false;
                continue 'scan;
            }
            let bc_at_run = bc;
            *cnt_before = bc;
            cnt_before[c as usize] += pre;
            let mut mid: Vec<u8> = Vec::new();
            let (rep_start, rep_end, mod_info) = if a == c {
                enc1(&mut mid, c, l + rl);
                (run_start, run_end, (run_start, z, bc_at_run))
            } else if pre == 0 {
                match prev {
                    Some((p_start, pc, pl, p_end)) if pc == a => {
                        enc1(&mut mid, a, pl + rl);
                        let mut bc_prev = bc;
                        bc_prev[pc as usize] -= pl;
                        (p_start, p_end, (p_start, z - pl, bc_prev))
                    }
                    _ => {
                        enc1(&mut mid, a, rl);
                        (run_start, run_start, (run_start, z, bc_at_run))
                    }
                }
            } else {
                enc1(&mut mid, c, pre);
                enc1(&mut mid, a, rl);
                enc1(&mut mid, c, l - pre);
                (run_start, run_end, (run_start, z, bc_at_run))
            };
            // In-place replace [rep_start,rep_end) with mid (memmove tail).
            let old_len = payload.len();
            let new_len = old_len - (rep_end - rep_start) + mid.len();
            if mid.len() > rep_end - rep_start {
                payload.resize(new_len, 0);
            }
            payload.copy_within(rep_end..old_len, rep_start + mid.len());
            payload[rep_start..rep_start + mid.len()].copy_from_slice(&mid);
            payload.truncate(new_len);
            *cache = Some(LeafCache {
                beg_byte: mod_info.0,
                beg_z: mod_info.1,
                bc: mod_info.2,
            });
            return payload.len();
        }
        bc[c as usize] += l;
        z += l;
        prev = Some((run_start, c, l, run_end));
    }
}

/// Reference logical insert (decode-all-runs), kept for testing.
#[cfg(test)]
pub fn insert_run_ref(
    payload: &mut Vec<u8>,
    x: i64,
    a: u8,
    rl: i64,
    cnt_before: &mut [i64; 6],
) -> usize {
    let mut runs = decode_runs(payload);
    *cnt_before = [0; 6];
    // find run containing position x (or append at end)
    let mut z: i64 = 0; // start of current run
    let mut idx: Option<usize> = None;
    for (i, &(c, l)) in runs.iter().enumerate() {
        if x < z + l {
            idx = Some(i);
            break;
        }
        z += l;
        cnt_before[c as usize] += l;
    }
    if runs.is_empty() {
        runs.push((a, rl));
    } else if let Some(i) = idx {
        let (c, l) = runs[i];
        let pre = x - z;
        cnt_before[c as usize] += pre;
        if a == c {
            runs[i].1 = l + rl;
        } else if pre == 0 {
            // insert new run before i; coalesce with previous run if same symbol
            if i > 0 && runs[i - 1].0 == a {
                runs[i - 1].1 += rl;
            } else {
                runs.insert(i, (a, rl));
            }
        } else {
            // split run c into pre + new + (l-pre)
            runs[i] = (c, pre);
            runs.insert(i + 1, (a, rl));
            runs.insert(i + 2, (c, l - pre));
        }
    } else {
        // x == total (append at end); cnt_before already includes all runs
        if let Some(last) = runs.last_mut() {
            if last.0 == a {
                last.1 += rl;
            } else {
                runs.push((a, rl));
            }
        } else {
            runs.push((a, rl));
        }
    }
    *payload = encode_runs(&runs);
    payload.len()
}

/// rle_split: split at payload byte n>>1 backed over continuation bytes to a run boundary.
pub fn split(payload: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let n = payload.len();
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut q = n >> 1;
    while q > 0 && (payload[q] >> 6) == 2 {
        q -= 1;
    }
    (payload[..q].to_vec(), payload[q..].to_vec())
}

fn occ_before(runs: &[(u8, i64)], pos: i64) -> [i64; 6] {
    let mut cnt = [0i64; 6];
    let mut z: i64 = 0;
    for &(c, l) in runs {
        if z + l <= pos {
            cnt[c as usize] += l;
            z += l;
        } else {
            cnt[c as usize] += pos - z;
            break;
        }
    }
    cnt
}

/// rle_rank2a: add occ counts before x (and y if cy given) into cx/cy; return symbol at x (-1 if x>=tot or empty).
pub fn rank2a(payload: &[u8], x: i64, y: i64, cx: &mut [i64; 6], cy: Option<&mut [i64; 6]>) -> i32 {
    let runs = decode_runs(payload);
    let tot: i64 = runs.iter().map(|&(_, l)| l).sum();
    if tot == 0 {
        return -1;
    }
    let yy = if y >= x { y } else { x };
    let ox = occ_before(&runs, x);
    for a in 0..6 {
        cx[a] += ox[a];
    }
    if let Some(cy) = cy {
        let oy = occ_before(&runs, yy);
        for a in 0..6 {
            cy[a] += oy[a];
        }
    }
    if x >= tot {
        return -1;
    }
    let mut z: i64 = 0;
    for &(c, l) in runs.iter() {
        if x < z + l {
            return c as i32;
        }
        z += l;
    }
    -1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn insert_matches_ref() {
        let mut seed: u64 = 0x12345678;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _trial in 0..200 {
            let mut p1: Vec<u8> = Vec::new();
            let mut p2: Vec<u8> = Vec::new();
            let mut p3: Vec<u8> = Vec::new();
            let mut cache3: Option<LeafCache> = None;
            let mut tot: i64 = 0;
            for _step in 0..120 {
                let x = if tot == 0 {
                    0
                } else {
                    (rnd() % ((tot + 1) as u64)) as i64
                };
                let a = (rnd() % 6) as u8;
                let rl = (rnd() % 20 + 1) as i64;
                let (mut c1, mut c2, mut c3) = ([0i64; 6], [0i64; 6], [0i64; 6]);
                let l1 = insert_run(&mut p1, x, a, rl, &mut c1);
                let l2 = insert_run_ref(&mut p2, x, a, rl, &mut c2);
                let l3 = insert_run_cached(&mut p3, x, a, rl, &mut c3, &mut cache3);
                assert_eq!(
                    p3, p2,
                    "cached trial={} step={} x={} a={} rl={}",
                    _trial, _step, x, a, rl
                );
                assert_eq!(c3, c2);
                assert_eq!(l3, l2);
                assert_eq!(
                    p1, p2,
                    "trial={} step={} x={} a={} rl={} tot_before={}",
                    _trial, _step, x, a, rl, tot
                );
                assert_eq!(c1, c2);
                assert_eq!(l1, l2);
                tot += rl;
            }
        }
    }
}
