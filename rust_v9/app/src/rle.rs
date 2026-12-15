//! RLE leaf blocks: "43+3" codec (rle.h/rle.c), logical insert/split/rank.

pub const RLE_MIN_SPACE: i64 = 18;

#[allow(dead_code)] // test-only via encode_runs after slice-core refactor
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

#[inline(always)]
pub fn dec1(p: &[u8], pos: &mut usize) -> (u8, i64) {
    // ADR-077: unchecked reads. SAFETY: callers only decode valid
    // encoder-produced payloads (leaf contents / file payloads that
    // passed restore length framing); a leading byte with the 0x80
    // bit set is always followed by its continuation bytes within
    // the payload, and *pos < p.len() at entry (loop conditions).
    unsafe {
        let b0 = *p.get_unchecked(*pos);
        let c = b0 & 7;
        if b0 & 0x80 == 0 {
            let l = (b0 >> 3) as i64;
            *pos += 1;
            (c, l)
        } else if b0 >> 5 == 6 {
            let l = (((b0 & 0x18) as i64) << 3) | ((*p.get_unchecked(*pos + 1) & 0x3f) as i64);
            *pos += 2;
            (c, l)
        } else {
            let mut n = ((b0 & 0x10) >> 2) as i32 + 4;
            let mut l: i64 = ((b0 >> 3) & 1) as i64;
            *pos += 1;
            while n > 1 {
                n -= 1;
                l = (l << 6) | ((*p.get_unchecked(*pos) & 0x3f) as i64);
                *pos += 1;
            }
            (c, l)
        }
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
    // ADR-071: stream dec1 without allocating the decoded run vec.
    let mut cnt = [0i64; 6];
    let mut pos = 0usize;
    while pos < payload.len() {
        let (c, l) = dec1(payload, &mut pos);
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

/// enc1 into a fixed stack buffer (max encoded run = 8 bytes);
/// returns via `n` the bytes written. Mirrors `enc1` exactly.
#[inline]
fn enc1_buf(out: &mut [u8; 32], n: &mut usize, c: u8, l: i64) {
    if l < (1 << 4) {
        out[*n] = ((l << 3) | c as i64) as u8;
        *n += 1;
    } else if l < (1 << 8) {
        out[*n] = (0xC0 | (l >> 6 << 3) | c as i64) as u8;
        out[*n + 1] = (0x80 | (l & 0x3f)) as u8;
        *n += 2;
    } else if l < (1 << 19) {
        out[*n] = (0xE0 | (l >> 18 << 3) | c as i64) as u8;
        out[*n + 1] = (0x80 | (l >> 12 & 0x3f)) as u8;
        out[*n + 2] = (0x80 | (l >> 6 & 0x3f)) as u8;
        out[*n + 3] = (0x80 | (l & 0x3f)) as u8;
        *n += 4;
    } else {
        out[*n] = (0xF0 | (l >> 42 << 3) | c as i64) as u8;
        let mut shift = 36;
        for k in 1..8 {
            out[*n + k] = (0x80 | ((l >> shift) & 0x3f)) as u8;
            shift -= 6;
        }
        *n += 8;
    }
}

/// Vec wrapper around the slice core (kept for tests/callers with
/// owned payloads; the rope arena uses the slice core directly).
#[allow(dead_code)] // rope arena uses the slice core directly
pub fn insert_run_cached(
    payload: &mut Vec<u8>,
    x: i64,
    a: u8,
    rl: i64,
    cnt_before: &mut [i64; 6],
    cache: &mut Option<LeafCache>,
) -> usize {
    payload.reserve(32);
    let orig_len = payload.len();
    let cap = payload.capacity();
    payload.resize(cap, 0);
    let mut llen = orig_len;
    let nl = insert_run_cached_slice(&mut payload[..], &mut llen, x, a, rl, cnt_before, cache);
    payload.truncate(nl);
    nl
}

/// Slice core: `buf` is a capacity slice (buf.len() = capacity),
/// `*len` is the current payload length. Caller guarantees
/// capacity >= *len + 32 (max splice growth). (ADR-075.)
pub fn insert_run_cached_slice(
    buf: &mut [u8],
    len: &mut usize,
    x: i64,
    a: u8,
    rl: i64,
    cnt_before: &mut [i64; 6],
    cache: &mut Option<LeafCache>,
) -> usize {
    *cnt_before = [0; 6];
    if *len == 0 {
        let mut tmp = [0u8; 32];
        let mut bl = 0usize;
        enc1_buf(&mut tmp, &mut bl, a, rl);
        buf[..bl].copy_from_slice(&tmp[..bl]);
        *len = bl;
        *cache = Some(LeafCache {
            beg_byte: 0,
            beg_z: 0,
            bc: [0; 6],
        });
        return *len;
    }
    // Scan state; may start from cache, with one full restart if prev needed.
    let (mut pos_byte, mut z, mut bc, mut from_cache) = match cache {
        Some(c) if x >= c.beg_z && c.beg_byte <= *len => (c.beg_byte, c.beg_z, c.bc, true),
        _ => (0usize, 0i64, [0i64; 6], false),
    };
    let mut prev: Option<(usize, u8, i64, usize)> = None;
    'scan: loop {
        if pos_byte > 0 && pos_byte >= *len {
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
            let mut mid = [0u8; 32];
            let mut mid_len = 0usize;
            let (rep_start, rep_end) = if pc == a {
                enc1_buf(&mut mid, &mut mid_len, a, pl + rl);
                (p_start, p_end)
            } else {
                enc1_buf(&mut mid, &mut mid_len, a, rl);
                (*len, *len)
            };
            let mod_info = if pc == a {
                let mut bc_at = bc;
                bc_at[pc as usize] -= pl;
                (p_start, z - pl, bc_at)
            } else {
                (*len, z, bc)
            };
            // In-place replace [rep_start,rep_end) with mid (memmove tail).
            let old_len = *len;
            let new_len = old_len - (rep_end - rep_start) + mid_len;
            if mid_len > rep_end - rep_start {
                debug_assert!(new_len <= buf.len());
            }
            buf.copy_within(rep_end..old_len, rep_start + mid_len);
            buf[rep_start..rep_start + mid_len].copy_from_slice(&mid[..mid_len]);
            *len = new_len;
            *cache = Some(LeafCache {
                beg_byte: mod_info.0,
                beg_z: mod_info.1,
                bc: mod_info.2,
            });
            return *len;
        }
        let run_start = pos_byte;
        let (c, l) = dec1(buf, &mut pos_byte);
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
            let mut mid = [0u8; 32];
            let mut mid_len = 0usize;
            let (rep_start, rep_end, mod_info) = if a == c {
                enc1_buf(&mut mid, &mut mid_len, c, l + rl);
                (run_start, run_end, (run_start, z, bc_at_run))
            } else if pre == 0 {
                match prev {
                    Some((p_start, pc, pl, p_end)) if pc == a => {
                        enc1_buf(&mut mid, &mut mid_len, a, pl + rl);
                        let mut bc_prev = bc;
                        bc_prev[pc as usize] -= pl;
                        (p_start, p_end, (p_start, z - pl, bc_prev))
                    }
                    _ => {
                        enc1_buf(&mut mid, &mut mid_len, a, rl);
                        (run_start, run_start, (run_start, z, bc_at_run))
                    }
                }
            } else {
                enc1_buf(&mut mid, &mut mid_len, c, pre);
                enc1_buf(&mut mid, &mut mid_len, a, rl);
                enc1_buf(&mut mid, &mut mid_len, c, l - pre);
                (run_start, run_end, (run_start, z, bc_at_run))
            };
            // In-place replace [rep_start,rep_end) with mid (memmove tail).
            let old_len = *len;
            let new_len = old_len - (rep_end - rep_start) + mid_len;
            if mid_len > rep_end - rep_start {
                debug_assert!(new_len <= buf.len());
            }
            buf.copy_within(rep_end..old_len, rep_start + mid_len);
            buf[rep_start..rep_start + mid_len].copy_from_slice(&mid[..mid_len]);
            *len = new_len;
            *cache = Some(LeafCache {
                beg_byte: mod_info.0,
                beg_z: mod_info.1,
                bc: mod_info.2,
            });
            return *len;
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
/// Byte offset where `split` halves the payload (ADR-075).
pub fn split_point(payload: &[u8]) -> usize {
    let n = payload.len();
    if n == 0 {
        return 0;
    }
    let mut q = n >> 1;
    while q > 0 && (payload[q] >> 6) == 2 {
        q -= 1;
    }
    q
}

#[allow(dead_code)] // rope split uses split_point + arena move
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

/// rle_rank2a: add occ counts before x (and y if cy given) into cx/cy; return symbol at x (-1 if x>=tot or empty).
/// ADR-071/072: single streaming pass over runs (no decoded Vec
/// allocation); snapshots occ-before at x and yy while scanning.
/// When x is in the far half of the leaf (C's condition), decode
/// backward from the end instead (run starts found by scanning
/// back over continuation bytes), deriving occ-before from the
/// leaf totals `ec` minus suffix counts.
pub fn rank2a(
    payload: &[u8],
    x: i64,
    y: i64,
    cx: &mut [i64; 6],
    cy: Option<&mut [i64; 6]>,
    ec: &[i64; 6],
) -> i32 {
    let yy = if y >= x { y } else { x };
    let tot: i64 = ec.iter().sum();
    if tot == 0 {
        return -1;
    }
    if x > (tot - yy) + (tot >> 3) {
        // Backward path.
        let mut suffix = [0i64; 6];
        let mut ox = *ec;
        let mut oy = *ec;
        let mut ox_done = false;
        let mut oy_done = false;
        let mut sym: i32 = -1;
        let mut z: i64 = tot; // start symbol index of the run ending at pend
        let mut pend = payload.len();
        while pend > 0 {
            let mut q = pend - 1;
            while q > 0 && (payload[q] >> 6) == 2 {
                q -= 1;
            }
            let mut qq = q;
            let (c, l) = dec1(payload, &mut qq);
            let ci = c as usize;
            let z0 = z - l;
            if !ox_done && x >= z0 && x < z {
                ox = *ec;
                for a in 0..6 {
                    ox[a] -= suffix[a];
                }
                ox[ci] -= z - x;
                sym = c as i32;
                ox_done = true;
            }
            if !oy_done && yy >= z0 && yy < z {
                oy = *ec;
                for a in 0..6 {
                    oy[a] -= suffix[a];
                }
                oy[ci] -= z - yy;
                oy_done = true;
            }
            suffix[ci] += l;
            z = z0;
            pend = q;
            if ox_done && oy_done {
                break;
            }
        }
        for a in 0..6 {
            cx[a] += ox[a];
        }
        if let Some(cy) = cy {
            for a in 0..6 {
                cy[a] += oy[a];
            }
        }
        return sym;
    }
    let mut cur = [0i64; 6];
    let mut ox = [0i64; 6];
    let mut oy = [0i64; 6];
    let mut ox_done = false;
    let mut oy_done = false;
    let mut sym: i32 = -1;
    let mut z: i64 = 0;
    let mut pos = 0usize;
    while pos < payload.len() {
        let (c, l) = dec1(payload, &mut pos);
        let ci = c as usize;
        if !ox_done && x < z + l {
            ox = cur;
            ox[ci] += x - z;
            sym = c as i32;
            ox_done = true;
        }
        if !oy_done && yy < z + l {
            oy = cur;
            oy[ci] += yy - z;
            oy_done = true;
        }
        cur[ci] += l;
        z += l;
        if ox_done && oy_done {
            break;
        }
    }
    if z == 0 && !ox_done {
        // Empty payload (tot == 0): original returns -1 untouched.
        // (ox_done with z>0 handled below; z==0 here means no runs
        // or a zero-length first run already consumed... payloads
        // from rope leaves always have l>=1 runs, so z==0 iff empty.)
        if payload.is_empty() {
            return -1;
        }
    }
    if !ox_done {
        ox = cur;
    }
    if !oy_done {
        oy = cur;
    }
    for a in 0..6 {
        cx[a] += ox[a];
    }
    if let Some(cy) = cy {
        for a in 0..6 {
            cy[a] += oy[a];
        }
    }
    sym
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

    #[test]
    fn rank2a_matches_naive_all_positions() {
        // ADR-072: forward and backward leaf decode paths must agree
        // with a naive runs-based reference at every position.
        let mut seed: u64 = 0x2468ace0;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _trial in 0..60 {
            let nruns = 1 + (rnd() % 40) as usize;
            let mut runs: Vec<(u8, i64)> = Vec::new();
            for _ in 0..nruns {
                // run lengths incl. multi-byte encodings (16/256/70000-scale)
                let l = match rnd() % 4 {
                    0 => (rnd() % 15 + 1) as i64,
                    1 => (rnd() % 300 + 1) as i64,
                    2 => (rnd() % 5000 + 1) as i64,
                    _ => (rnd() % 3 + 1) as i64,
                };
                runs.push(((rnd() % 6) as u8, l));
            }
            let payload = encode_runs(&runs);
            let mut ec = [0i64; 6];
            for &(c, l) in &runs {
                ec[c as usize] += l;
            }
            let tot: i64 = ec.iter().sum();
            let occ_before = |pos: i64| -> [i64; 6] {
                let mut cnt = [0i64; 6];
                let mut z = 0i64;
                for &(c, l) in &runs {
                    if z + l <= pos {
                        cnt[c as usize] += l;
                        z += l;
                    } else {
                        cnt[c as usize] += pos - z;
                        break;
                    }
                }
                cnt
            };
            let sym_at = |pos: i64| -> i32 {
                if pos >= tot {
                    return -1;
                }
                let mut z = 0i64;
                for &(c, l) in &runs {
                    if pos < z + l {
                        return c as i32;
                    }
                    z += l;
                }
                -1
            };
            for x in 0..=(tot + 2) {
                for yy in [x - 1, x, x + 7, tot + 3] {
                    let (mut cx, mut cy) = ([0i64; 6], [0i64; 6]);
                    let y = if yy < x { x - 1 } else { yy };
                    let ret = rank2a(&payload, x, y, &mut cx, Some(&mut cy), &ec);
                    assert_eq!(ret, sym_at(x), "x={} y={} runs={:?}", x, y, runs);
                    assert_eq!(cx, occ_before(x), "cx x={} y={}", x, y);
                    assert_eq!(cy, occ_before(y.max(x)), "cy x={} y={}", x, y);
                    let mut cx1 = [0i64; 6];
                    let ret1 = rank2a(&payload, x, -1, &mut cx1, None, &ec);
                    assert_eq!(ret1, sym_at(x));
                    assert_eq!(cx1, occ_before(x));
                }
            }
        }
        // empty payload
        let mut cx = [7i64; 6];
        assert_eq!(rank2a(&[], 0, -1, &mut cx, None, &[0; 6]), -1);
        assert_eq!(cx, [7; 6]);
    }
}
