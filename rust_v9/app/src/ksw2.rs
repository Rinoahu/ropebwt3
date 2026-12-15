//! Banded global alignment DP with 2-piece affine gap costs, following
//! minimap2's alignment stage (Li 2018, Eq. 3-4; `ksw2_extd2_sse`).
//!
//! Minimap2 computes this recurrence with the Suzuki-Kasahara difference
//! formulation in 16-way SSE; here it is evaluated with the equivalent
//! classic H/E/F/Ẽ/F̃ recurrences: scores use rolling rows (O(band)
//! state), while per-cell predecessor choices are stored in reused
//! thread-local scratch for traceback. Sequences are nt6 codes
//! (0=$,1=A,2=C,3=G,4=T,5=N): match = equal and != 5, ambiguous (either
//! base N) scores -ambi, otherwise mismatch scores -mis. Ops use the
//! legacy BWA-SW encoding: 7=match, 8=mismatch, 1=gap in reference
//! (consumes query), 2=gap in query (consumes reference).

pub struct KswParams {
    pub match_: i32,
    pub mis: i32,
    pub ambi: i32,
    pub q1: i32,
    pub e1: i32,
    pub q2: i32,
    pub e2: i32,
    pub bw: i32,
}

pub(crate) const NEG: i32 = -1_000_000_000;

fn subst(q: u8, r: u8, p: &KswParams) -> i32 {
    if q == r && q != 5 {
        p.match_
    } else if q == 5 || r == 5 {
        -p.ambi
    } else {
        -p.mis
    }
}

#[derive(Default)]
struct Scratch {
    // Packed per-cell choices: bits0-2 = H choice, bit3 = E from-H,
    // bit4 = F from-H, bit5 = Ẽ from-H, bit6 = F̃ from-H (1 = from prev state).
    ch: Vec<u8>,
    h_prev: Vec<i32>,
    h_cur: Vec<i32>,
    e_cur: Vec<i32>,
    f_cur: Vec<i32>,
    e2_cur: Vec<i32>,
    f2_cur: Vec<i32>,
    f_prev: Vec<i32>,
    f2_prev: Vec<i32>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = const { std::cell::RefCell::new(Scratch {
        ch: Vec::new(),
        h_prev: Vec::new(), h_cur: Vec::new(), e_cur: Vec::new(), f_cur: Vec::new(),
        e2_cur: Vec::new(), f2_cur: Vec::new(), f_prev: Vec::new(), f2_prev: Vec::new(),
    }) };
}

/// Global alignment of query `q` against reference `r` with diagonal
/// band `bw` (cells must satisfy |diag| <= bw and |end_diag - diag| <= bw,
/// diag = j - i over reference index i, query index j). Returns
/// (score, merged ops in forward order). Caller should ensure
/// bw >= |n - m| for the end cell to be reachable.
fn align_global_scalar(q: &[u8], r: &[u8], p: &KswParams) -> (i32, Vec<(u8, u32)>) {
    let (s, ops, _, _) = align_banded(q, r, p, None);
    (s, ops)
}

/// Local extension from corner (0,0) with Z-drop: tracks the best cell
/// per anti-diagonal row and stops when the row best falls more than
/// `zdrop + drift*e2` below the global best (minimap2 `ksw_apply_zdrop`
/// semantics). Returns (score, ops, q_consumed, r_consumed) for the
/// best-scoring prefix alignment from the corner.
pub fn align_extend_local(
    q: &[u8],
    r: &[u8],
    p: &KswParams,
    zdrop: i32,
) -> (i32, Vec<(u8, u32)>, usize, usize) {
    align_banded(q, r, p, Some((zdrop, p.e2)))
}

fn align_banded(
    q: &[u8],
    r: &[u8],
    p: &KswParams,
    local: Option<(i32, i32)>,
) -> (i32, Vec<(u8, u32)>, usize, usize) {
    let m = r.len() as i32;
    let n = q.len() as i32;
    let bw = p.bw.max(0);
    let end_d = n - m;
    if local.is_none() && end_d.abs() > bw {
        return (NEG, Vec::new(), 0, 0);
    }
    let band_center = if local.is_some() { 0 } else { end_d };
    let w = (2 * bw + 1) as usize;
    let rows = (m + 1) as usize;
    let cells = rows * w;
    let mut scr = SCRATCH.with(|c| std::mem::take(&mut *c.borrow_mut()));
    scr.ch.resize(cells, 0);
    scr.h_prev.resize(w, NEG);
    scr.h_cur.resize(w, NEG);
    scr.e_cur.resize(w, NEG);
    scr.f_cur.resize(w, NEG);
    scr.e2_cur.resize(w, NEG);
    scr.f2_cur.resize(w, NEG);
    scr.f_prev.resize(w, NEG);
    scr.f2_prev.resize(w, NEG);
    scr.h_prev.fill(NEG);
    scr.f_prev.fill(NEG);
    scr.f2_prev.fill(NEG);
    let dlo = (-bw).max(band_center - bw);
    let dhi = bw.min(band_center + bw);
    let mut best_score: i32 = 0;
    let (mut best_i, mut best_j) = (0i32, 0i32);
    // Row-major banded DP with rolling scores; choices kept per cell.
    for i in 0..=m {
        scr.h_cur.fill(NEG);
        scr.e_cur.fill(NEG);
        scr.f_cur.fill(NEG);
        scr.e2_cur.fill(NEG);
        scr.f2_cur.fill(NEG);
        let mut d = dlo;
        while d <= dhi {
            let j = i + d;
            if j >= 0 && j <= n {
                let di = (d + bw) as usize;
                let id = (i as usize) * w + di;
                let mut chb: u8 = 0;
                // E / Ẽ: consume query, from the left (same row, d-1).
                if j > 0 && d > dlo {
                    let hl = scr.h_cur[di - 1];
                    if hl > NEG / 2 {
                        let el = scr.e_cur[di - 1];
                        if hl - p.q1 >= el {
                            scr.e_cur[di] = hl - p.q1 - p.e1;
                        } else {
                            scr.e_cur[di] = el - p.e1;
                            chb |= 1 << 3;
                        }
                        let el2 = scr.e2_cur[di - 1];
                        if hl - p.q2 >= el2 {
                            scr.e2_cur[di] = hl - p.q2 - p.e2;
                        } else {
                            scr.e2_cur[di] = el2 - p.e2;
                            chb |= 1 << 5;
                        }
                    }
                }
                // F / F̃: consume reference, from above (prev row, d+1).
                if i > 0 && d < dhi {
                    let ht = scr.h_prev[di + 1];
                    if ht > NEG / 2 {
                        let ft = scr.f_prev[di + 1];
                        if ht - p.q1 >= ft {
                            scr.f_cur[di] = ht - p.q1 - p.e1;
                        } else {
                            scr.f_cur[di] = ft - p.e1;
                            chb |= 1 << 4;
                        }
                        let ft2 = scr.f2_prev[di + 1];
                        if ht - p.q2 >= ft2 {
                            scr.f2_cur[di] = ht - p.q2 - p.e2;
                        } else {
                            scr.f2_cur[di] = ft2 - p.e2;
                            chb |= 1 << 6;
                        }
                    }
                }
                if i == 0 && j == 0 {
                    scr.h_cur[di] = 0;
                    scr.ch[id] = 0;
                } else {
                    // H: max of diag-H, E, F, Ẽ, F̃ (preference order on ties).
                    let mut best = NEG;
                    let mut choice = 0u8;
                    if i > 0 && j > 0 {
                        let d0 = scr.h_prev[di];
                        if d0 > NEG / 2 {
                            best = d0 + subst(q[(j - 1) as usize], r[(i - 1) as usize], p);
                            choice = 0;
                        }
                    }
                    for (cand, ch) in [
                        (scr.e_cur[di], 1u8),
                        (scr.f_cur[di], 2u8),
                        (scr.e2_cur[di], 3u8),
                        (scr.f2_cur[di], 4u8),
                    ] {
                        if cand > best {
                            best = cand;
                            choice = ch;
                        }
                    }
                    scr.h_cur[di] = best;
                    scr.ch[id] = chb | choice;
                }
            }
            d += 1;
        }
        if let Some((zdrop, e2d)) = local {
            // Row best over band (h_cur still holds this row here).
            let mut row_best = NEG;
            let mut row_bj = 0i32;
            let mut d = dlo;
            while d <= dhi {
                let j = i + d;
                if j >= 0 && j <= n {
                    let v = scr.h_cur[(d + bw) as usize];
                    if v > row_best {
                        row_best = v;
                        row_bj = j;
                    }
                }
                d += 1;
            }
            if row_best > best_score {
                best_score = row_best;
                best_i = i;
                best_j = row_bj;
            }
            if i > 0 {
                let l = ((best_i - best_j) - (i - row_bj)).abs();
                if best_score - row_best > zdrop + l * e2d {
                    break;
                }
            }
        }
        std::mem::swap(&mut scr.h_prev, &mut scr.h_cur);
        std::mem::swap(&mut scr.f_prev, &mut scr.f_cur);
        std::mem::swap(&mut scr.f2_prev, &mut scr.f2_cur);
    }
    let (score, start_i, start_j) = if local.is_some() {
        (best_score, best_i, best_j)
    } else {
        (scr.h_prev[(end_d + bw) as usize], m, n)
    };
    // Traceback over stored choices.
    let mut rev: Vec<u8> = Vec::new();
    let (mut i, mut j, mut state) = (start_i, start_j, 0u8);
    while i > 0 || j > 0 {
        let id = (i as usize) * w + ((j - i) + bw) as usize;
        match state {
            0 => match scr.ch[id] & 7 {
                0 => {
                    let op =
                        if r[(i - 1) as usize] == q[(j - 1) as usize] && r[(i - 1) as usize] != 5 {
                            7
                        } else {
                            8
                        };
                    rev.push(op);
                    i -= 1;
                    j -= 1;
                }
                c => state = c,
            },
            1 | 3 => {
                rev.push(1);
                let c = if state == 1 {
                    (scr.ch[id] >> 3) & 1
                } else {
                    (scr.ch[id] >> 5) & 1
                };
                j -= 1;
                if c == 0 {
                    state = 0;
                }
            }
            _ => {
                rev.push(2);
                let c = if state == 2 {
                    (scr.ch[id] >> 4) & 1
                } else {
                    (scr.ch[id] >> 6) & 1
                };
                i -= 1;
                if c == 0 {
                    state = 0;
                }
            }
        }
    }
    SCRATCH.with(|c| *c.borrow_mut() = scr);
    rev.reverse();
    let mut ops: Vec<(u8, u32)> = Vec::new();
    for op in rev {
        if let Some(last) = ops.last_mut() {
            if last.0 == op {
                last.1 += 1;
                continue;
            }
        }
        ops.push((op, 1));
    }
    (score, ops, start_j as usize, start_i as usize)
}

/// Dispatcher: SSE Suzuki-Kasahara kernel on x86_64 (like minimap2's
/// `ksw_extd2_sse`, global mode), scalar banded Gotoh elsewhere or when
/// parameters fall outside the bounded int8 range.
pub fn align_global(q: &[u8], r: &[u8], p: &KswParams) -> (i32, Vec<(u8, u32)>) {
    #[cfg(target_arch = "x86_64")]
    {
        let safe = p.q1 + p.e1 <= 120
            && p.q2 + p.e2 <= 120
            && p.match_ <= 60
            && p.mis <= 60
            && p.ambi <= 60
            && !q.is_empty()
            && !r.is_empty();
        if safe {
            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") {
                return unsafe { align_global_avx2(q, r, p) };
            }
            return unsafe { align_global_sse(q, r, p) };
        }
    }
    align_global_scalar(q, r, p)
}

#[cfg(target_arch = "x86_64")]
#[derive(Default)]
struct SseScratch {
    buf: Vec<u8>,
    buf_p: Vec<u8>,
    off: Vec<i32>,
    off_end: Vec<i32>,
    h: Vec<i32>,
}

#[cfg(target_arch = "x86_64")]
thread_local! {
    static SSE_SCRATCH: std::cell::RefCell<SseScratch> =
        const { std::cell::RefCell::new(SseScratch { buf: Vec::new(), buf_p: Vec::new(), off: Vec::new(), off_end: Vec::new(), h: Vec::new() }) };
}

/// SSE port of minimap2 `ksw_extd2_sse` (global alignment, left-aligned
/// gap directions), restricted to our subst scheme (match/mismatch/N).
/// Coordinates: anti-diagonal r (0..qlen+tlen-2), t = target index,
/// query index = r - t. Direction codes: 0=diag, 1=E(target-consuming),
/// 2=F(query-consuming), 3=Ẽ, 4=F̃; bits 3..6 = continuation flags.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse2")]
unsafe fn align_global_sse(q: &[u8], rseq: &[u8], p: &KswParams) -> (i32, Vec<(u8, u32)>) {
    use std::arch::x86_64::*;
    #[inline(always)]
    unsafe fn vblend(mask: __m128i, if_true: __m128i, if_false: __m128i) -> __m128i {
        _mm_or_si128(
            _mm_and_si128(mask, if_true),
            _mm_andnot_si128(mask, if_false),
        )
    }
    let qlen = q.len() as i32;
    let tlen = rseq.len() as i32;
    let (mut qq, mut ee, mut qq2, mut ee2) = (p.q1, p.e1, p.q2, p.e2);
    if qq2 + ee2 < qq + ee {
        std::mem::swap(&mut qq, &mut qq2);
        std::mem::swap(&mut ee, &mut ee2);
    }
    let q_ = _mm_set1_epi8(qq as i8);
    let q2_ = _mm_set1_epi8(qq2 as i8);
    let qe_ = _mm_set1_epi8((qq + ee) as i8);
    let qe2_ = _mm_set1_epi8((qq2 + ee2) as i8);
    let zero_ = _mm_set1_epi8(0);
    let sc_mch_ = _mm_set1_epi8(p.match_ as i8);
    let sc_mis_ = _mm_set1_epi8((-p.mis) as i8);
    let sc_n_ = _mm_set1_epi8((-p.ambi) as i8);
    let five_ = _mm_set1_epi8(5);
    let w = p.bw.max(0);
    let (wl, wr) = (w, w);
    let tlen_ = ((tlen + 15) / 16).max(1);
    let qlen_ = ((qlen + 15) / 16).max(1);
    let n_col_ = ((qlen.min(tlen).min(w + 1)) + 15) / 16 + 1;
    let mut long_thres: i32 = if ee != ee2 {
        (qq2 - qq) / (ee - ee2) - 1
    } else {
        0
    };
    if qq2 + ee2 + long_thres * ee2 > qq + ee + long_thres * ee {
        long_thres += 1;
    }
    let long_diff = long_thres * (ee - ee2) - (qq2 - qq) - ee2;

    let mut scr = SSE_SCRATCH.with(|c| std::mem::take(&mut *c.borrow_mut()));
    // buf layout mirrors C: [u v x y x2 y2 s] each tlen_ vec128, sf tlen_ vec128, qr (qlen_+1) vec128
    let buf_units = (tlen_ * 8 + qlen_ + 1) as usize;
    scr.buf.resize(buf_units * 16 + 32, 0);
    let align_off = (16 - (scr.buf.as_ptr() as usize) % 16) % 16;
    let base = scr.buf.as_mut_ptr().add(align_off);
    let u = base as *mut __m128i;
    let v = u.add(tlen_ as usize);
    let x = v.add(tlen_ as usize);
    let y = x.add(tlen_ as usize);
    let x2 = y.add(tlen_ as usize);
    let y2 = x2.add(tlen_ as usize);
    let sarr = y2.add(tlen_ as usize);
    let sf = sarr.add(tlen_ as usize) as *mut u8;
    let qr = sf.add((tlen_ * 16) as usize);
    let tbytes = (tlen_ * 16) as usize;
    std::ptr::write_bytes(u as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(v as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(x as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(y as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(x2 as *mut u8, ((-(qq2 + ee2)) as i8) as u8, tbytes);
    std::ptr::write_bytes(y2 as *mut u8, ((-(qq2 + ee2)) as i8) as u8, tbytes);
    std::ptr::copy_nonoverlapping(rseq.as_ptr(), sf, tlen as usize);
    for t in 0..qlen as usize {
        *qr.add(t) = q[(qlen - 1) as usize - t];
    }
    let pbytes = (((qlen + tlen - 1) * n_col_) as usize) * 16;
    scr.buf_p.resize(pbytes + 32, 0);
    let poff = (16 - (scr.buf_p.as_ptr() as usize) % 16) % 16;
    let pbase = scr.buf_p.as_mut_ptr().add(poff);
    let n_anti = (qlen + tlen - 1) as usize;
    scr.off.resize(n_anti, 0);
    scr.off_end.resize(n_anti, 0);
    scr.h.resize(tlen_ as usize * 16, -0x4000_0000);
    scr.h.fill(-0x4000_0000);
    let u8p = u as *mut i8;
    let v8p = v as *mut i8;
    let x8p = x as *mut i8;
    let x28p = x2 as *mut i8;
    let mut final_score = NEG;
    let mut last_st: i32 = -1;
    let mut last_en: i32 = -1;
    let mut broke = false;
    for r in 0..(qlen + tlen - 1) {
        let (mut st, mut en) = (0i32, tlen - 1);
        if st < r - qlen + 1 {
            st = r - qlen + 1;
        }
        if en > r {
            en = r;
        }
        if st < (r - wr + 1) >> 1 {
            st = (r - wr + 1) >> 1;
        }
        if en > (r + wl) >> 1 {
            en = (r + wl) >> 1;
        }
        if st > en {
            broke = true;
            break;
        }
        let (st0, en0) = (st, en);
        st = st / 16 * 16;
        en = (en + 16) / 16 * 16 - 1;
        let (x1v, x21v, v1v): (i8, i8, i8);
        if st > 0 {
            if st > last_st && st - 1 <= last_en {
                x1v = *x8p.add((st - 1) as usize);
                x21v = *x28p.add((st - 1) as usize);
                v1v = *v8p.add((st - 1) as usize);
            } else {
                x1v = (-(qq + ee)) as i8;
                x21v = (-(qq2 + ee2)) as i8;
                v1v = (-(qq + ee)) as i8;
            }
        } else {
            x1v = (-(qq + ee)) as i8;
            x21v = (-(qq2 + ee2)) as i8;
            v1v = if r == 0 {
                (-(qq + ee)) as i8
            } else if r < long_thres {
                (-ee) as i8
            } else if r == long_thres {
                long_diff as i8
            } else {
                (-ee2) as i8
            };
        }
        if en >= r {
            *((y as *mut i8).add(r as usize)) = (-(qq + ee)) as i8;
            *((y2 as *mut i8).add(r as usize)) = (-(qq2 + ee2)) as i8;
            *u8p.add(r as usize) = if r == 0 {
                (-(qq + ee)) as i8
            } else if r < long_thres {
                (-ee) as i8
            } else if r == long_thres {
                long_diff as i8
            } else {
                (-ee2) as i8
            };
        }
        let qrr = qr.offset((qlen - 1 - r) as isize);
        // substitution scores for this anti-diagonal
        {
            let mut t = st0;
            while t <= en0 {
                let sq = _mm_loadu_si128(sf.add(t as usize) as *const __m128i);
                let stv = _mm_loadu_si128(qrr.add(t as usize) as *const __m128i);
                let mask = _mm_or_si128(_mm_cmpeq_epi8(sq, five_), _mm_cmpeq_epi8(stv, five_));
                let eq = _mm_cmpeq_epi8(sq, stv);
                let tmp = vblend(eq, sc_mch_, sc_mis_);
                let tmp = vblend(mask, sc_n_, tmp);
                _mm_storeu_si128((sarr as *mut u8).add(t as usize) as *mut __m128i, tmp);
                t += 16;
            }
        }
        let mut x1_ = _mm_cvtsi32_si128((x1v as u8) as i32);
        let mut x21_ = _mm_cvtsi32_si128((x21v as u8) as i32);
        let mut v1_ = _mm_cvtsi32_si128((v1v as u8) as i32);
        let (st_, en_) = (st / 16, en / 16);
        let pr = pbase
            .add(((r as usize) * (n_col_ as usize)) * 16)
            .offset(-((st_ as isize) * 16)) as *mut __m128i;
        scr.off[r as usize] = st;
        scr.off_end[r as usize] = en;
        for tb in st_..=en_ {
            let t = (tb * 16) as usize;
            // block1
            let z = _mm_load_si128((sarr as *const u8).add(t) as *const __m128i);
            let mut xt1 = _mm_load_si128(x.add(tb as usize));
            let tmp0 = _mm_srli_si128(xt1, 15);
            xt1 = _mm_or_si128(_mm_slli_si128(xt1, 1), x1_);
            x1_ = tmp0;
            let mut vt1 = _mm_load_si128(v.add(tb as usize));
            let tmp0 = _mm_srli_si128(vt1, 15);
            vt1 = _mm_or_si128(_mm_slli_si128(vt1, 1), v1_);
            v1_ = tmp0;
            let a = _mm_add_epi8(xt1, vt1);
            let ut = _mm_load_si128(u.add(tb as usize));
            let b = _mm_add_epi8(_mm_load_si128(y.add(tb as usize)), ut);
            let mut x2t1 = _mm_load_si128(x2.add(tb as usize));
            let tmp0 = _mm_srli_si128(x2t1, 15);
            x2t1 = _mm_or_si128(_mm_slli_si128(x2t1, 1), x21_);
            x21_ = tmp0;
            let a2 = _mm_add_epi8(x2t1, vt1);
            let b2 = _mm_add_epi8(_mm_load_si128(y2.add(tb as usize)), ut);
            // z = max(z,a,b,a2,b2) capped at match; d = argmax (strict >)
            let mut z = z;
            let mut d = _mm_and_si128(_mm_cmpgt_epi8(a, z), _mm_set1_epi8(1));
            z = _mm_max_epi8(z, a);
            d = vblend(_mm_cmpgt_epi8(b, z), _mm_set1_epi8(2), d);
            z = _mm_max_epi8(z, b);
            d = vblend(_mm_cmpgt_epi8(a2, z), _mm_set1_epi8(3), d);
            z = _mm_max_epi8(z, a2);
            d = vblend(_mm_cmpgt_epi8(b2, z), _mm_set1_epi8(4), d);
            z = _mm_max_epi8(z, b2);
            z = _mm_min_epi8(z, sc_mch_);
            // block2: save u, v; a -= (z-q), etc.
            _mm_store_si128(u.add(tb as usize), _mm_sub_epi8(z, vt1));
            _mm_store_si128(v.add(tb as usize), _mm_sub_epi8(z, ut));
            let a = _mm_sub_epi8(a, _mm_sub_epi8(z, q_));
            let b = _mm_sub_epi8(b, _mm_sub_epi8(z, q_));
            let a2 = _mm_sub_epi8(a2, _mm_sub_epi8(z, q2_));
            let b2 = _mm_sub_epi8(b2, _mm_sub_epi8(z, q2_));
            let tmp = _mm_cmpgt_epi8(a, zero_);
            _mm_store_si128(x.add(tb as usize), _mm_sub_epi8(_mm_and_si128(tmp, a), qe_));
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x08)));
            let tmp = _mm_cmpgt_epi8(b, zero_);
            _mm_store_si128(y.add(tb as usize), _mm_sub_epi8(_mm_and_si128(tmp, b), qe_));
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x10)));
            let tmp = _mm_cmpgt_epi8(a2, zero_);
            _mm_store_si128(
                x2.add(tb as usize),
                _mm_sub_epi8(_mm_and_si128(tmp, a2), qe2_),
            );
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x20)));
            let tmp = _mm_cmpgt_epi8(b2, zero_);
            _mm_store_si128(
                y2.add(tb as usize),
                _mm_sub_epi8(_mm_and_si128(tmp, b2), qe2_),
            );
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x40)));
            _mm_store_si128(pr.add(tb as usize), d);
        }
        // H[] update (exact score), 4-wide + scalar tail; en0 handled first.
        if r > 0 {
            let hbase = scr.h.as_mut_ptr();
            let en0v = if en0 > 0 {
                *hbase.add((en0 - 1) as usize) + (*u8p.add(en0 as usize)) as i32
            } else {
                *hbase.add(en0 as usize) + (*v8p.add(en0 as usize)) as i32
            };
            *hbase.add(en0 as usize) = en0v;
            let en1 = st0 + (en0 - st0) / 4 * 4;
            let mut t = st0;
            while t < en1 {
                let hv = _mm_loadu_si128(hbase.add(t as usize) as *const __m128i);
                let vv = _mm_setr_epi32(
                    (*v8p.add(t as usize)) as i32,
                    (*v8p.add((t + 1) as usize)) as i32,
                    (*v8p.add((t + 2) as usize)) as i32,
                    (*v8p.add((t + 3) as usize)) as i32,
                );
                _mm_storeu_si128(hbase.add(t as usize) as *mut __m128i, _mm_add_epi32(hv, vv));
                t += 4;
            }
            while t < en0 {
                *hbase.add(t as usize) += (*v8p.add(t as usize)) as i32;
                t += 1;
            }
            if r == qlen + tlen - 2 {
                final_score = scr.h[(tlen - 1) as usize];
            }
        } else {
            scr.h[0] = (*v8p as i32) - (qq + ee);
            if qlen + tlen - 2 == 0 {
                final_score = scr.h[0];
            }
        }
        last_st = st;
        last_en = en;
    }
    if broke {
        SSE_SCRATCH.with(|c| *c.borrow_mut() = scr);
        return (NEG, Vec::new());
    }
    // Backtrack (is_rot=1) from (tlen-1, qlen-1), left-aligned gaps.
    let n_col_bytes = (n_col_ * 16) as usize;
    let (mut i, mut j, mut state) = (tlen - 1, qlen - 1, 7i32);
    let mut rev: Vec<u8> = Vec::new();
    while i >= 0 && j >= 0 {
        let r = (i + j) as usize;
        let (off_r, off_end_r) = (scr.off[r], scr.off_end[r]);
        let mut force: i32 = -1;
        if i < off_r {
            force = 2;
        }
        if i > off_end_r {
            force = 1;
        }
        let tmp: i32 = if force < 0 {
            *pbase.add(r * n_col_bytes + (i - off_r) as usize) as i32
        } else {
            0
        };
        if state == 0 {
            state = tmp & 7;
        } else if (tmp >> (state as u32 + 2)) & 1 == 0 {
            state = 0;
        }
        if state == 0 {
            state = tmp & 7;
        }
        if force >= 0 {
            state = force;
        }
        if state == 0 {
            let op = if rseq[i as usize] == q[j as usize] && rseq[i as usize] != 5 {
                7
            } else {
                8
            };
            rev.push(op);
            i -= 1;
            j -= 1;
        } else if state == 1 || state == 3 {
            rev.push(2); // consume target (paper E)
            i -= 1;
        } else {
            rev.push(1); // consume query (paper F)
            j -= 1;
        }
    }
    if i >= 0 {
        rev.resize(rev.len() + (i + 1) as usize, 2);
    }
    if j >= 0 {
        rev.resize(rev.len() + (j + 1) as usize, 1);
    }
    SSE_SCRATCH.with(|c| *c.borrow_mut() = scr);
    rev.reverse();
    let mut ops: Vec<(u8, u32)> = Vec::new();
    for op in rev {
        if let Some(last) = ops.last_mut() {
            if last.0 == op {
                last.1 += 1;
                continue;
            }
        }
        ops.push((op, 1));
    }
    (final_score, ops)
}

/// AVX2 version of the Suzuki-Kasahara anti-diagonal kernel: 32 int8
/// lanes per iteration (two SSE blocks). The cross-block byte shift is
/// emulated by blending carry bytes read from memory (pre-store values).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,sse2")]
unsafe fn align_global_avx2(q: &[u8], rseq: &[u8], p: &KswParams) -> (i32, Vec<(u8, u32)>) {
    use std::arch::x86_64::*;
    #[inline(always)]
    unsafe fn shift1_256(v: __m256i, c0: i8, c1: i8) -> __m256i {
        let shifted = _mm256_bslli_epi128(v, 1);
        let mask = _mm256_setr_epi8(
            -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0,
        );
        let carry = _mm256_setr_epi8(
            c0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, c1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0,
        );
        _mm256_blendv_epi8(shifted, carry, mask)
    }
    let qlen = q.len() as i32;
    let tlen = rseq.len() as i32;
    let (mut qq, mut ee, mut qq2, mut ee2) = (p.q1, p.e1, p.q2, p.e2);
    if qq2 + ee2 < qq + ee {
        std::mem::swap(&mut qq, &mut qq2);
        std::mem::swap(&mut ee, &mut ee2);
    }
    let q_ = _mm256_set1_epi8(qq as i8);
    let q2_ = _mm256_set1_epi8(qq2 as i8);
    let qe_ = _mm256_set1_epi8((qq + ee) as i8);
    let qe2_ = _mm256_set1_epi8((qq2 + ee2) as i8);
    let zero_ = _mm256_set1_epi8(0);
    let sc_mch_ = _mm256_set1_epi8(p.match_ as i8);
    let sc_mis_ = _mm256_set1_epi8((-p.mis) as i8);
    let sc_n_ = _mm256_set1_epi8((-p.ambi) as i8);
    let five_ = _mm256_set1_epi8(5);
    let w = p.bw.max(0);
    let (wl, wr) = (w, w);
    let tlen_ = ((tlen + 15) / 16).max(1);
    let qlen_ = ((qlen + 15) / 16).max(1);
    let n_col_ = ((qlen.min(tlen).min(w + 1)) + 15) / 16 + 1;
    let mut long_thres: i32 = if ee != ee2 {
        (qq2 - qq) / (ee - ee2) - 1
    } else {
        0
    };
    if qq2 + ee2 + long_thres * ee2 > qq + ee + long_thres * ee {
        long_thres += 1;
    }
    let long_diff = long_thres * (ee - ee2) - (qq2 - qq) - ee2;

    let mut scr = SSE_SCRATCH.with(|c| std::mem::take(&mut *c.borrow_mut()));
    let buf_units = (tlen_ * 8 + qlen_ + 1) as usize;
    scr.buf.resize(buf_units * 16 + 32, 0);
    let align_off = (16 - (scr.buf.as_ptr() as usize) % 16) % 16;
    let base = scr.buf.as_mut_ptr().add(align_off);
    let u = base as *mut __m128i;
    let v = u.add(tlen_ as usize);
    let x = v.add(tlen_ as usize);
    let y = x.add(tlen_ as usize);
    let x2 = y.add(tlen_ as usize);
    let y2 = x2.add(tlen_ as usize);
    let sarr = y2.add(tlen_ as usize);
    let sf = sarr.add(tlen_ as usize) as *mut u8;
    let qr = sf.add((tlen_ * 16) as usize);
    let tbytes = (tlen_ * 16) as usize;
    std::ptr::write_bytes(u as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(v as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(x as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(y as *mut u8, ((-(qq + ee)) as i8) as u8, tbytes);
    std::ptr::write_bytes(x2 as *mut u8, ((-(qq2 + ee2)) as i8) as u8, tbytes);
    std::ptr::write_bytes(y2 as *mut u8, ((-(qq2 + ee2)) as i8) as u8, tbytes);
    std::ptr::copy_nonoverlapping(rseq.as_ptr(), sf, tlen as usize);
    for t in 0..qlen as usize {
        *qr.add(t) = q[(qlen - 1) as usize - t];
    }
    let pbytes = (((qlen + tlen - 1) * n_col_) as usize) * 16;
    scr.buf_p.resize(pbytes + 32, 0);
    let poff = (16 - (scr.buf_p.as_ptr() as usize) % 16) % 16;
    let pbase = scr.buf_p.as_mut_ptr().add(poff);
    let n_anti = (qlen + tlen - 1) as usize;
    scr.off.resize(n_anti, 0);
    scr.off_end.resize(n_anti, 0);
    scr.h.resize(tlen_ as usize * 16, -0x4000_0000);
    scr.h.fill(-0x4000_0000);
    let u8p = u as *mut i8;
    let v8p = v as *mut i8;
    let x8p = x as *mut i8;
    let x28p = x2 as *mut i8;
    let mut final_score = NEG;
    let mut last_st: i32 = -1;
    let mut last_en: i32 = -1;
    let mut broke = false;
    for r in 0..(qlen + tlen - 1) {
        let (mut st, mut en) = (0i32, tlen - 1);
        if st < r - qlen + 1 {
            st = r - qlen + 1;
        }
        if en > r {
            en = r;
        }
        if st < (r - wr + 1) >> 1 {
            st = (r - wr + 1) >> 1;
        }
        if en > (r + wl) >> 1 {
            en = (r + wl) >> 1;
        }
        if st > en {
            broke = true;
            break;
        }
        let (st0, en0) = (st, en);
        st = st / 16 * 16;
        en = (en + 16) / 16 * 16 - 1;
        let (x1v, x21v, v1v): (i8, i8, i8);
        if st > 0 {
            if st > last_st && st - 1 <= last_en {
                x1v = *x8p.add((st - 1) as usize);
                x21v = *x28p.add((st - 1) as usize);
                v1v = *v8p.add((st - 1) as usize);
            } else {
                x1v = (-(qq + ee)) as i8;
                x21v = (-(qq2 + ee2)) as i8;
                v1v = (-(qq + ee)) as i8;
            }
        } else {
            x1v = (-(qq + ee)) as i8;
            x21v = (-(qq2 + ee2)) as i8;
            v1v = if r == 0 {
                (-(qq + ee)) as i8
            } else if r < long_thres {
                (-ee) as i8
            } else if r == long_thres {
                long_diff as i8
            } else {
                (-ee2) as i8
            };
        }
        if en >= r {
            *((y as *mut i8).add(r as usize)) = (-(qq + ee)) as i8;
            *((y2 as *mut i8).add(r as usize)) = (-(qq2 + ee2)) as i8;
            *u8p.add(r as usize) = if r == 0 {
                (-(qq + ee)) as i8
            } else if r < long_thres {
                (-ee) as i8
            } else if r == long_thres {
                long_diff as i8
            } else {
                (-ee2) as i8
            };
        }
        let qrr = qr.offset((qlen - 1 - r) as isize);
        // substitution scores: AVX2 32-wide, then SSE 16-wide tail
        {
            let mut t = st0;
            while t + 32 <= en0 + 16 {
                let sq = _mm256_loadu_si256(sf.add(t as usize) as *const __m256i);
                let stv = _mm256_loadu_si256(qrr.add(t as usize) as *const __m256i);
                let mask =
                    _mm256_or_si256(_mm256_cmpeq_epi8(sq, five_), _mm256_cmpeq_epi8(stv, five_));
                let eq = _mm256_cmpeq_epi8(sq, stv);
                let tmp = _mm256_blendv_epi8(sc_mis_, sc_mch_, eq);
                let tmp = _mm256_blendv_epi8(tmp, sc_n_, mask);
                _mm256_storeu_si256((sarr as *mut u8).add(t as usize) as *mut __m256i, tmp);
                t += 32;
            }
            while t <= en0 {
                let sq = _mm_loadu_si128(sf.add(t as usize) as *const __m128i);
                let stv = _mm_loadu_si128(qrr.add(t as usize) as *const __m128i);
                let mask = _mm_or_si128(
                    _mm_cmpeq_epi8(sq, _mm_set1_epi8(5)),
                    _mm_cmpeq_epi8(stv, _mm_set1_epi8(5)),
                );
                let eq = _mm_cmpeq_epi8(sq, stv);
                let tmp128 = _mm_or_si128(
                    _mm_andnot_si128(eq, _mm_set1_epi8((-p.mis) as i8)),
                    _mm_and_si128(eq, _mm_set1_epi8(p.match_ as i8)),
                );
                let tmp128 = _mm_or_si128(
                    _mm_andnot_si128(mask, tmp128),
                    _mm_and_si128(mask, _mm_set1_epi8((-p.ambi) as i8)),
                );
                _mm_storeu_si128((sarr as *mut u8).add(t as usize) as *mut __m128i, tmp128);
                t += 16;
            }
        }
        let (mut cx1, mut cx21, mut cv1) = (x1v, x21v, v1v);
        let (st_, en_) = (st / 16, en / 16);
        let pr_base = pbase
            .add(((r as usize) * (n_col_ as usize)) * 16)
            .offset(-((st_ as isize) * 16));
        scr.off[r as usize] = st;
        scr.off_end[r as usize] = en;
        let mut tb = st_;
        while tb < en_ {
            let t = (tb * 16) as usize;
            // carry bytes from pre-store memory
            let (cx_mid, cx_end) = (*x8p.add(t + 15), *x8p.add(t + 31));
            let (cv_mid, cv_end) = (*v8p.add(t + 15), *v8p.add(t + 31));
            let (cx2_mid, cx2_end) = (*x28p.add(t + 15), *x28p.add(t + 31));
            let z0 = _mm256_loadu_si256((sarr as *const u8).add(t) as *const __m256i);
            let xt1 = shift1_256(
                _mm256_loadu_si256(x8p.add(t) as *const __m256i),
                cx1,
                cx_mid,
            );
            let vt1 = shift1_256(
                _mm256_loadu_si256(v8p.add(t) as *const __m256i),
                cv1,
                cv_mid,
            );
            let a = _mm256_add_epi8(xt1, vt1);
            let ut = _mm256_loadu_si256(u8p.add(t) as *const __m256i);
            let b = _mm256_add_epi8(
                _mm256_loadu_si256((y as *const u8).add(t) as *const __m256i),
                ut,
            );
            let x2t1 = shift1_256(
                _mm256_loadu_si256(x28p.add(t) as *const __m256i),
                cx21,
                cx2_mid,
            );
            let a2 = _mm256_add_epi8(x2t1, vt1);
            let b2 = _mm256_add_epi8(
                _mm256_loadu_si256((y2 as *const u8).add(t) as *const __m256i),
                ut,
            );
            cx1 = cx_end;
            cv1 = cv_end;
            cx21 = cx2_end;
            let mut z = z0;
            let mut d = _mm256_and_si256(_mm256_cmpgt_epi8(a, z), _mm256_set1_epi8(1));
            z = _mm256_max_epi8(z, a);
            d = _mm256_blendv_epi8(d, _mm256_set1_epi8(2), _mm256_cmpgt_epi8(b, z));
            z = _mm256_max_epi8(z, b);
            d = _mm256_blendv_epi8(d, _mm256_set1_epi8(3), _mm256_cmpgt_epi8(a2, z));
            z = _mm256_max_epi8(z, a2);
            d = _mm256_blendv_epi8(d, _mm256_set1_epi8(4), _mm256_cmpgt_epi8(b2, z));
            z = _mm256_max_epi8(z, b2);
            z = _mm256_min_epi8(z, sc_mch_);
            _mm256_storeu_si256(u8p.add(t) as *mut __m256i, _mm256_sub_epi8(z, vt1));
            _mm256_storeu_si256(v8p.add(t) as *mut __m256i, _mm256_sub_epi8(z, ut));
            let a = _mm256_sub_epi8(a, _mm256_sub_epi8(z, q_));
            let b = _mm256_sub_epi8(b, _mm256_sub_epi8(z, q_));
            let a2 = _mm256_sub_epi8(a2, _mm256_sub_epi8(z, q2_));
            let b2 = _mm256_sub_epi8(b2, _mm256_sub_epi8(z, q2_));
            let tmp = _mm256_cmpgt_epi8(a, zero_);
            _mm256_storeu_si256(
                x8p.add(t) as *mut __m256i,
                _mm256_sub_epi8(_mm256_and_si256(tmp, a), qe_),
            );
            d = _mm256_or_si256(d, _mm256_and_si256(tmp, _mm256_set1_epi8(0x08)));
            let tmp = _mm256_cmpgt_epi8(b, zero_);
            _mm256_storeu_si256(
                (y as *mut u8).add(t) as *mut __m256i,
                _mm256_sub_epi8(_mm256_and_si256(tmp, b), qe_),
            );
            d = _mm256_or_si256(d, _mm256_and_si256(tmp, _mm256_set1_epi8(0x10)));
            let tmp = _mm256_cmpgt_epi8(a2, zero_);
            _mm256_storeu_si256(
                x28p.add(t) as *mut __m256i,
                _mm256_sub_epi8(_mm256_and_si256(tmp, a2), qe2_),
            );
            d = _mm256_or_si256(d, _mm256_and_si256(tmp, _mm256_set1_epi8(0x20)));
            let tmp = _mm256_cmpgt_epi8(b2, zero_);
            _mm256_storeu_si256(
                (y2 as *mut u8).add(t) as *mut __m256i,
                _mm256_sub_epi8(_mm256_and_si256(tmp, b2), qe2_),
            );
            d = _mm256_or_si256(d, _mm256_and_si256(tmp, _mm256_set1_epi8(0x40)));
            _mm256_storeu_si256(pr_base.add(t) as *mut __m256i, d);
            tb += 2;
        }
        if tb <= en_ {
            // SSE tail block (single 16-wide block)
            let t = (tb * 16) as usize;
            let z0 = _mm_loadu_si128((sarr as *const u8).add(t) as *const __m128i);
            let mut xt1 = _mm_load_si128(x.add(tb as usize));
            let tmp0 = _mm_srli_si128(xt1, 15);
            xt1 = _mm_or_si128(
                _mm_slli_si128(xt1, 1),
                _mm_cvtsi32_si128((cx1 as u8) as i32),
            );
            let mut vt1 = _mm_load_si128(v.add(tb as usize));
            let tmp1 = _mm_srli_si128(vt1, 15);
            vt1 = _mm_or_si128(
                _mm_slli_si128(vt1, 1),
                _mm_cvtsi32_si128((cv1 as u8) as i32),
            );
            let a = _mm_add_epi8(xt1, vt1);
            let ut = _mm_load_si128(u.add(tb as usize));
            let b = _mm_add_epi8(_mm_load_si128(y.add(tb as usize)), ut);
            let mut x2t1 = _mm_load_si128(x2.add(tb as usize));
            let tmp2 = _mm_srli_si128(x2t1, 15);
            x2t1 = _mm_or_si128(
                _mm_slli_si128(x2t1, 1),
                _mm_cvtsi32_si128((cx21 as u8) as i32),
            );
            let a2 = _mm_add_epi8(x2t1, vt1);
            let b2 = _mm_add_epi8(_mm_load_si128(y2.add(tb as usize)), ut);
            let mut z = z0;
            let mut d = _mm_and_si128(_mm_cmpgt_epi8(a, z), _mm_set1_epi8(1));
            z = _mm_max_epi8(z, a);
            let cmb = _mm_cmpgt_epi8(b, z);
            d = _mm_or_si128(
                _mm_andnot_si128(cmb, d),
                _mm_and_si128(cmb, _mm_set1_epi8(2)),
            );
            z = _mm_max_epi8(z, b);
            let cma = _mm_cmpgt_epi8(a2, z);
            d = _mm_or_si128(
                _mm_andnot_si128(cma, d),
                _mm_and_si128(cma, _mm_set1_epi8(3)),
            );
            z = _mm_max_epi8(z, a2);
            let cmb2 = _mm_cmpgt_epi8(b2, z);
            d = _mm_or_si128(
                _mm_andnot_si128(cmb2, d),
                _mm_and_si128(cmb2, _mm_set1_epi8(4)),
            );
            z = _mm_max_epi8(z, b2);
            let mlt = _mm_cmplt_epi8(_mm_set1_epi8(p.match_ as i8), z);
            z = _mm_or_si128(
                _mm_and_si128(mlt, _mm_set1_epi8(p.match_ as i8)),
                _mm_andnot_si128(mlt, z),
            );
            _mm_store_si128(u.add(tb as usize), _mm_sub_epi8(z, vt1));
            _mm_store_si128(v.add(tb as usize), _mm_sub_epi8(z, ut));
            let a = _mm_sub_epi8(a, _mm_sub_epi8(z, _mm_set1_epi8(qq as i8)));
            let b = _mm_sub_epi8(b, _mm_sub_epi8(z, _mm_set1_epi8(qq as i8)));
            let a2 = _mm_sub_epi8(a2, _mm_sub_epi8(z, _mm_set1_epi8(qq2 as i8)));
            let b2 = _mm_sub_epi8(b2, _mm_sub_epi8(z, _mm_set1_epi8(qq2 as i8)));
            let tmp = _mm_cmpgt_epi8(a, _mm_setzero_si128());
            _mm_store_si128(
                x.add(tb as usize),
                _mm_sub_epi8(_mm_and_si128(tmp, a), _mm_set1_epi8((qq + ee) as i8)),
            );
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x08)));
            let tmp = _mm_cmpgt_epi8(b, _mm_setzero_si128());
            _mm_store_si128(
                y.add(tb as usize),
                _mm_sub_epi8(_mm_and_si128(tmp, b), _mm_set1_epi8((qq + ee) as i8)),
            );
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x10)));
            let tmp = _mm_cmpgt_epi8(a2, _mm_setzero_si128());
            _mm_store_si128(
                x2.add(tb as usize),
                _mm_sub_epi8(_mm_and_si128(tmp, a2), _mm_set1_epi8((qq2 + ee2) as i8)),
            );
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x20)));
            let tmp = _mm_cmpgt_epi8(b2, _mm_setzero_si128());
            _mm_store_si128(
                y2.add(tb as usize),
                _mm_sub_epi8(_mm_and_si128(tmp, b2), _mm_set1_epi8((qq2 + ee2) as i8)),
            );
            d = _mm_or_si128(d, _mm_and_si128(tmp, _mm_set1_epi8(0x40)));
            _mm_storeu_si128(pr_base.add(t) as *mut __m128i, d);
            let _ = (tmp0, tmp1, tmp2);
        }
        // H[] update (exact score), 4-wide + scalar tail; en0 handled first.
        if r > 0 {
            let hbase = scr.h.as_mut_ptr();
            let en0v = if en0 > 0 {
                *hbase.add((en0 - 1) as usize) + (*u8p.add(en0 as usize)) as i32
            } else {
                *hbase.add(en0 as usize) + (*v8p.add(en0 as usize)) as i32
            };
            *hbase.add(en0 as usize) = en0v;
            let en1 = st0 + (en0 - st0) / 4 * 4;
            let mut t = st0;
            while t < en1 {
                let hv = _mm_loadu_si128(hbase.add(t as usize) as *const __m128i);
                let vv = _mm_setr_epi32(
                    (*v8p.add(t as usize)) as i32,
                    (*v8p.add((t + 1) as usize)) as i32,
                    (*v8p.add((t + 2) as usize)) as i32,
                    (*v8p.add((t + 3) as usize)) as i32,
                );
                _mm_storeu_si128(hbase.add(t as usize) as *mut __m128i, _mm_add_epi32(hv, vv));
                t += 4;
            }
            while t < en0 {
                *hbase.add(t as usize) += (*v8p.add(t as usize)) as i32;
                t += 1;
            }
            if r == qlen + tlen - 2 {
                final_score = scr.h[(tlen - 1) as usize];
            }
        } else {
            scr.h[0] = (*v8p as i32) - (qq + ee);
            if qlen + tlen - 2 == 0 {
                final_score = scr.h[0];
            }
        }
        last_st = st;
        last_en = en;
    }
    if broke {
        SSE_SCRATCH.with(|c| *c.borrow_mut() = scr);
        return (NEG, Vec::new());
    }
    let n_col_bytes = (n_col_ * 16) as usize;
    let (mut i, mut j, mut state) = (tlen - 1, qlen - 1, 7i32);
    let mut rev: Vec<u8> = Vec::new();
    while i >= 0 && j >= 0 {
        let r = (i + j) as usize;
        let (off_r, off_end_r) = (scr.off[r], scr.off_end[r]);
        let mut force: i32 = -1;
        if i < off_r {
            force = 2;
        }
        if i > off_end_r {
            force = 1;
        }
        let tmp: i32 = if force < 0 {
            *pbase.add(r * n_col_bytes + (i - off_r) as usize) as i32
        } else {
            0
        };
        if state == 0 {
            state = tmp & 7;
        } else if (tmp >> (state as u32 + 2)) & 1 == 0 {
            state = 0;
        }
        if state == 0 {
            state = tmp & 7;
        }
        if force >= 0 {
            state = force;
        }
        if state == 0 {
            let op = if rseq[i as usize] == q[j as usize] && rseq[i as usize] != 5 {
                7
            } else {
                8
            };
            rev.push(op);
            i -= 1;
            j -= 1;
        } else if state == 1 || state == 3 {
            rev.push(2);
            i -= 1;
        } else {
            rev.push(1);
            j -= 1;
        }
    }
    if i >= 0 {
        rev.resize(rev.len() + (i + 1) as usize, 2);
    }
    if j >= 0 {
        rev.resize(rev.len() + (j + 1) as usize, 1);
    }
    SSE_SCRATCH.with(|c| *c.borrow_mut() = scr);
    rev.reverse();
    let mut ops: Vec<(u8, u32)> = Vec::new();
    for op in rev {
        if let Some(last) = ops.last_mut() {
            if last.0 == op {
                last.1 += 1;
                continue;
            }
        }
        ops.push((op, 1));
    }
    (final_score, ops)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Brute-force full-matrix 2-piece Gotoh (same recurrences, no band).
    fn brute(q: &[u8], r: &[u8], p: &KswParams) -> i32 {
        let m = r.len() as i32;
        let n = q.len() as i32;
        let w = (n + 1) as usize;
        let rows = (m + 1) as usize;
        let mut h = vec![NEG; rows * w];
        let mut e = vec![NEG; rows * w];
        let mut f = vec![NEG; rows * w];
        let mut e2 = vec![NEG; rows * w];
        let mut f2 = vec![NEG; rows * w];
        let at = |i: i32, j: i32| (i as usize) * w + j as usize;
        for i in 0..=m {
            for j in 0..=n {
                let id = at(i, j);
                if j > 0 && h[at(i, j - 1)] > NEG / 2 {
                    let hl = h[at(i, j - 1)];
                    e[id] = (hl - p.q1).max(e[at(i, j - 1)]) - p.e1;
                    e2[id] = (hl - p.q2).max(e2[at(i, j - 1)]) - p.e2;
                }
                if i > 0 && h[at(i - 1, j)] > NEG / 2 {
                    let ht = h[at(i - 1, j)];
                    f[id] = (ht - p.q1).max(f[at(i - 1, j)]) - p.e1;
                    f2[id] = (ht - p.q2).max(f2[at(i - 1, j)]) - p.e2;
                }
                if i == 0 && j == 0 {
                    h[id] = 0;
                    continue;
                }
                let mut best = NEG;
                if i > 0 && j > 0 && h[at(i - 1, j - 1)] > NEG / 2 {
                    best = h[at(i - 1, j - 1)] + subst(q[(j - 1) as usize], r[(i - 1) as usize], p);
                }
                best = best.max(e[id]).max(f[id]).max(e2[id]).max(f2[id]);
                h[id] = best;
            }
        }
        h[at(m, n)]
    }

    fn score_ops(q: &[u8], r: &[u8], ops: &[(u8, u32)], p: &KswParams) -> i32 {
        let (mut i, mut j, mut sc) = (0usize, 0usize, 0i32);
        for &(op, len) in ops {
            let len = len as usize;
            match op {
                7 | 8 => {
                    for _ in 0..len {
                        sc += subst(q[j], r[i], p);
                        i += 1;
                        j += 1;
                    }
                }
                1 => {
                    sc -= (p.q1 + (len as i32) * p.e1).min(p.q2 + (len as i32) * p.e2);
                    j += len;
                }
                2 => {
                    sc -= (p.q1 + (len as i32) * p.e1).min(p.q2 + (len as i32) * p.e2);
                    i += len;
                }
                _ => panic!("bad op {op}"),
            }
        }
        assert_eq!((i, j), (r.len(), q.len()), "ops must consume both seqs");
        sc
    }

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            self.0 >> 33
        }
    }

    #[test]
    fn banded_matches_bruteforce() {
        let param_sets = [
            KswParams {
                match_: 2,
                mis: 4,
                ambi: 1,
                q1: 4,
                e1: 2,
                q2: 24,
                e2: 1,
                bw: 0,
            },
            KswParams {
                match_: 1,
                mis: 3,
                ambi: 1,
                q1: 5,
                e1: 2,
                q2: 9,
                e2: 1,
                bw: 0,
            },
            KswParams {
                match_: 2,
                mis: 4,
                ambi: 1,
                q1: 4,
                e1: 2,
                q2: 4,
                e2: 2,
                bw: 0,
            },
            KswParams {
                match_: 1,
                mis: 4,
                ambi: 1,
                q1: 6,
                e1: 2,
                q2: 26,
                e2: 1,
                bw: 0,
            },
        ];
        let mut rng = Lcg(0x12345678);
        for case in 0..600 {
            let m = (rng.next() % 13) as usize;
            let n = (rng.next() % 13) as usize;
            let r: Vec<u8> = (0..m).map(|_| 1 + (rng.next() % 5) as u8).collect();
            // query = mutated copy of r (plus length drift), like real segments
            let mut q: Vec<u8> = Vec::new();
            if case % 2 == 0 {
                for &b in &r {
                    if rng.next() % 10 == 0 {
                        continue;
                    }
                    q.push(if rng.next() % 8 == 0 {
                        1 + (rng.next() % 5) as u8
                    } else {
                        b
                    });
                    if rng.next() % 12 == 0 {
                        q.push(1 + (rng.next() % 5) as u8);
                    }
                }
            } else {
                q = (0..n).map(|_| 1 + (rng.next() % 5) as u8).collect();
            }
            for p0 in &param_sets {
                let p = KswParams {
                    bw: ((m + n + 2) as i32),
                    ..KswParams {
                        match_: p0.match_,
                        mis: p0.mis,
                        ambi: p0.ambi,
                        q1: p0.q1,
                        e1: p0.e1,
                        q2: p0.q2,
                        e2: p0.e2,
                        bw: 0,
                    }
                };
                let (sc, ops) = align_global(&q, &r, &p);
                assert_eq!(
                    sc,
                    brute(&q, &r, &p),
                    "case {case} m={m} n={} q={q:?} r={r:?}",
                    q.len()
                );
                assert_eq!(score_ops(&q, &r, &ops, &p), sc, "ops rescore case {case}");
            }
        }
    }

    #[test]
    fn banded_small_band_respected() {
        // Deleting 6 ref bases needs end-diagonal drift 6 > bw=2: banded
        // must report unreachable, full band scores 14*2 - (4+6*2) = 12.
        let r: Vec<u8> = std::iter::repeat(1u8).take(20).collect();
        let q: Vec<u8> = std::iter::repeat(1u8).take(14).collect();
        let p2 = KswParams {
            match_: 2,
            mis: 4,
            ambi: 1,
            q1: 4,
            e1: 2,
            q2: 24,
            e2: 1,
            bw: 2,
        };
        let pfull = KswParams {
            bw: 100,
            ..KswParams {
                match_: 2,
                mis: 4,
                ambi: 1,
                q1: 4,
                e1: 2,
                q2: 24,
                e2: 1,
                bw: 0,
            }
        };
        let (s2, ops2) = align_global(&q, &r, &p2);
        assert!(
            s2 == NEG && ops2.is_empty(),
            "banded should be unreachable, got {s2}"
        );
        let (sf, opsf) = align_global(&q, &r, &pfull);
        assert_eq!(sf, 12);
        assert_eq!(score_ops(&q, &r, &opsf, &pfull), 12);
    }

    #[test]
    fn extend_local_matches_semiglobal() {
        // Brute semi-global: same recurrences, answer = max over all cells.
        fn brute_semi(q: &[u8], r: &[u8], p: &KswParams) -> i32 {
            let m = r.len() as i32;
            let n = q.len() as i32;
            let w = (n + 1) as usize;
            let rows = (m + 1) as usize;
            let mut h = vec![NEG; rows * w];
            let mut e = vec![NEG; rows * w];
            let mut f_ = vec![NEG; rows * w];
            let mut e2 = vec![NEG; rows * w];
            let mut f2 = vec![NEG; rows * w];
            let at = |i: i32, j: i32| (i as usize) * w + j as usize;
            let mut best = 0i32;
            for i in 0..=m {
                for j in 0..=n {
                    let id = at(i, j);
                    if j > 0 && h[at(i, j - 1)] > NEG / 2 {
                        let hl = h[at(i, j - 1)];
                        e[id] = (hl - p.q1).max(e[at(i, j - 1)]) - p.e1;
                        e2[id] = (hl - p.q2).max(e2[at(i, j - 1)]) - p.e2;
                    }
                    if i > 0 && h[at(i - 1, j)] > NEG / 2 {
                        let ht = h[at(i - 1, j)];
                        f_[id] = (ht - p.q1).max(f_[at(i - 1, j)]) - p.e1;
                        f2[id] = (ht - p.q2).max(f2[at(i - 1, j)]) - p.e2;
                    }
                    if i == 0 && j == 0 {
                        h[id] = 0;
                        continue;
                    }
                    let mut b = NEG;
                    if i > 0 && j > 0 && h[at(i - 1, j - 1)] > NEG / 2 {
                        b = h[at(i - 1, j - 1)]
                            + subst(q[(j - 1) as usize], r[(i - 1) as usize], p);
                    }
                    b = b.max(e[id]).max(f_[id]).max(e2[id]).max(f2[id]);
                    h[id] = b;
                    if b > best {
                        best = b;
                    }
                }
            }
            best
        }
        let param_sets = [
            KswParams {
                match_: 2,
                mis: 4,
                ambi: 1,
                q1: 4,
                e1: 2,
                q2: 24,
                e2: 1,
                bw: 0,
            },
            KswParams {
                match_: 1,
                mis: 3,
                ambi: 1,
                q1: 5,
                e1: 2,
                q2: 9,
                e2: 1,
                bw: 0,
            },
        ];
        let mut rng = Lcg(0x10ca1);
        for case in 0..300 {
            let m = (rng.next() % 16) as usize;
            let n = (rng.next() % 16) as usize;
            if m == 0 || n == 0 {
                continue;
            }
            let r: Vec<u8> = (0..m).map(|_| 1 + (rng.next() % 5) as u8).collect();
            let mut q: Vec<u8> = Vec::new();
            if case % 2 == 0 {
                for &b in &r {
                    if rng.next() % 10 == 0 {
                        continue;
                    }
                    q.push(if rng.next() % 8 == 0 {
                        1 + (rng.next() % 5) as u8
                    } else {
                        b
                    });
                    if rng.next() % 12 == 0 {
                        q.push(1 + (rng.next() % 5) as u8);
                    }
                }
            } else {
                q = (0..n).map(|_| 1 + (rng.next() % 5) as u8).collect();
            }
            if q.is_empty() {
                continue;
            }
            for p0 in &param_sets {
                let p = KswParams {
                    bw: ((m + n + 2) as i32),
                    ..KswParams {
                        match_: p0.match_,
                        mis: p0.mis,
                        ambi: p0.ambi,
                        q1: p0.q1,
                        e1: p0.e1,
                        q2: p0.q2,
                        e2: p0.e2,
                        bw: 0,
                    }
                };
                let (sc, ops, qc, rc) = align_extend_local(&q, &r, &p, 1_000_000_000);
                assert_eq!(sc, brute_semi(&q, &r, &p), "semi case {case}");
                assert_eq!(
                    score_ops(&q[..qc], &r[..rc], &ops, &p),
                    sc,
                    "semi rescore case {case}"
                );
            }
        }
    }
}
