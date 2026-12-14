//! search.c: main_search (sw/mem/hapdiv/search), batch pipeline, writers
//! including the fork's write_paf (one PAF line per distinct reference).

use std::sync::atomic::{AtomicUsize, Ordering};

use crate::bwa_sw_legacy::{self, Hapdiv, SwRst};
use crate::fm_index::{Fmi, Pos, Sai};
use crate::io::{self};
use crate::ketopt::{Ketopt, LongOpt, KO_NO_ARGUMENT, KO_REQUIRED_ARGUMENT};
use crate::log;

#[derive(Clone, Copy, PartialEq)]
pub enum Algo {
    MemTg,
    MemOri,
    Sw,
    Sw2,
    Sw3,
    Sw4,
    Sw2H,
    Sw3H,
    Sw4H,
    Hapdiv,
}

pub const MF_NO_KALLOC: u32 = 0x1;
pub const MF_WRITE_UNMAP: u32 = 0x2;
pub const MF_WRITE_COV: u32 = 0x4;
pub const MF_WRITE_ALL: u32 = 0x8;
pub const MF_BOTH_DIR: u32 = 0x10;
pub const MF_GAP_SEQ: u32 = 0x20;
pub const MF_SAM: u32 = 0x40;

pub struct MOpt {
    pub flag: u32,
    pub n_threads: i32,
    pub min_gap_len: i32,
    pub hapdiv_k: i32,
    pub hapdiv_w: i32,
    pub max_pos: i32,
    pub algo: Algo,
    pub min_occ: i64,
    pub min_len: i64,
    pub max_all_out: i64,
    pub batch_size: i64,
    pub swo: bwa_sw_legacy::SwOpt,
}

impl Default for MOpt {
    fn default() -> Self {
        MOpt {
            flag: 0,
            n_threads: 4,
            min_gap_len: 0,
            hapdiv_k: 101,
            hapdiv_w: 50,
            max_pos: 0,
            algo: Algo::MemTg,
            min_occ: 1,
            min_len: 19,
            max_all_out: 0,
            batch_size: 100000000,
            swo: bwa_sw_legacy::SwOpt::default(),
        }
    }
}

pub struct RawSeq {
    pub name: Option<Vec<u8>>,
    pub seq: Vec<u8>,
    pub id: i64,
    pub len: i32,
}

struct MemPos {
    sai: Sai,
    pos: Vec<Pos>,
}

struct Computed {
    gaps: Vec<(i32, i32)>,
    mems: Vec<MemPos>,
    rst: SwRst,
    rst_rev: Option<SwRst>,
    seq_nt6: Vec<u8>, // nt6-converted seq retained for --gap-seq
}

fn compute_seq(
    opt: &MOpt,
    f: &Fmi,
    raw: &RawSeq,
    tid: usize,
    budget: &crate::minidp::ThreadBudget,
) -> Computed {
    if log::dbg_flag() & log::DBG_QNAME != 0 {
        let mut msg = b"Q\t".to_vec();
        match &raw.name {
            Some(n) => msg.extend_from_slice(n),
            None => msg.extend_from_slice(b"(null)"),
        }
        msg.extend_from_slice(format!("\t{}\n", tid).as_bytes());
        log::elog(&msg);
    }
    let mut seq = raw.seq.clone();
    io::char2nt6(&mut seq);
    let len = raw.len as i64;
    if matches!(opt.algo, Algo::Sw | Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) {
        let heuristic = matches!(opt.algo, Algo::Sw2H | Algo::Sw3H | Algo::Sw4H);
        let run_one = |opt: &MOpt, f: &Fmi, len: i32, seq: &[u8]| -> SwRst {
            if matches!(opt.algo, Algo::Sw2 | Algo::Sw2H) {
                crate::minidp::align(&opt.swo, f, len, seq, opt.min_len, opt.max_pos, 0, budget, heuristic)
            } else if matches!(opt.algo, Algo::Sw3 | Algo::Sw3H) {
                crate::minidp::align(&opt.swo, f, len, seq, opt.min_len, opt.max_pos, 1, budget, heuristic)
            } else if matches!(opt.algo, Algo::Sw4 | Algo::Sw4H) {
                crate::minidp::align(&opt.swo, f, len, seq, opt.min_len, opt.max_pos, 2, budget, heuristic)
            } else {
                let mut rst = SwRst::default();
                bwa_sw_legacy::sw(&opt.swo, f, len, seq, &mut rst);
                rst
            }
        };
        // Both-strand runs are independent align() calls: for long
        // sequences they run concurrently when the shared thread
        // budget grants one extra thread (each strand's align() then
        // draws further stage workers from the same pool); otherwise
        // the original sequential code path is preserved verbatim
        // (including the in-place revcomp of `seq`).
        let both_dir = opt.flag & MF_BOTH_DIR != 0;
        let strand_granted = both_dir && raw.len >= 512 && budget.acquire(1) == 1;
        let (rst, rst_rev) = if strand_granted {
            let mut rev_seq = seq.clone();
            io::revcomp6(&mut rev_seq);
            let (fwd, rev) = std::thread::scope(|scope| {
                let rev_handle = scope.spawn(|| run_one(opt, f, raw.len, &rev_seq));
                let fwd = run_one(opt, f, raw.len, &seq);
                (fwd, rev_handle.join().unwrap())
            });
            budget.release(1);
            io::revcomp6(&mut seq); // match sequential post-state of `seq`
            (fwd, Some(rev))
        } else {
            let rst = run_one(opt, f, raw.len, &seq);
            let rst_rev = if both_dir {
                io::revcomp6(&mut seq);
                let rr = run_one(opt, f, raw.len, &seq);
                io::revcomp6(&mut seq);
                Some(rr)
            } else {
                None
            };
            (rst, rst_rev)
        };
        Computed {
            gaps: Vec::new(),
            mems: Vec::new(),
            rst,
            rst_rev,
            seq_nt6: seq,
        }
    } else {
        let mem: Vec<Sai> = if opt.algo == Algo::MemTg {
            crate::fm_index::smem_tg(f, len, &seq, opt.min_occ, opt.min_len)
        } else {
            crate::fm_index::smem_ori(f, len, &seq, opt.min_occ, opt.min_len)
        };
        let mut gaps: Vec<(i32, i32)> = Vec::new();
        let mut mems: Vec<MemPos> = Vec::with_capacity(mem.len());
        if opt.min_gap_len > 0 {
            let mut last: i32 = 0;
            for m in &mem {
                let st = (m.info >> 32) as i32;
                let en = m.info as i32;
                if st > last {
                    if st - last >= opt.min_gap_len {
                        gaps.push((last, st));
                    }
                    last = en;
                } else if en > last {
                    last = en;
                }
            }
            if raw.len - last >= opt.min_gap_len {
                gaps.push((last, raw.len));
            }
            for m in mem {
                mems.push(MemPos {
                    sai: m,
                    pos: Vec::new(),
                });
            }
        } else if opt.max_pos > 0 {
            for m in mem {
                let pos = match f.ssa.as_deref() {
                    Some(sa) => {
                        crate::ssa::multi(f, sa, m.x[0], m.x[0] + m.size, opt.max_pos as i64)
                    }
                    None => Vec::new(),
                };
                mems.push(MemPos { sai: m, pos });
            }
        } else {
            for m in mem {
                mems.push(MemPos {
                    sai: m,
                    pos: Vec::new(),
                });
            }
        }
        Computed {
            gaps,
            mems,
            rst: SwRst::default(),
            rst_rev: None,
            seq_nt6: seq,
        }
    }
}

/// Approximate retained bytes of a Computed result (seq + hit payloads),
/// used to bound completed-but-unwritten results in the pipeline.
fn computed_retained_bytes(c: &Computed) -> usize {
    let hits_bytes = |r: &SwRst| -> usize {
        r.a.iter()
            .map(|h| {
                h.cs.len()
                    + h.cigar.len() * 4
                    + h.rseq.as_ref().map_or(0, |v| v.len())
                    + h.pos.len() * 16
                    + 256
            })
            .sum()
    };
    c.seq_nt6.len() + hits_bytes(&c.rst) + c.rst_rev.as_ref().map_or(0, hits_bytes)
}

fn compute_and_write_batch(opt: &MOpt, f: &Fmi, batch: &[RawSeq]) {
    let n = batch.len();
    let n_threads = opt.n_threads.max(1) as usize;
    if n_threads <= 1 || n <= 1 {
        // Single-sequence batches still use the full intra-query budget
        // so one long query can occupy all threads; multi-sequence
        // batches at -t1 keep the original sequential loop verbatim
        // (budget limit 1 grants no extra workers).
        let budget = crate::minidp::ThreadBudget::new(n_threads);
        for sq in batch {
            budget.enter();
            let c = compute_seq(opt, f, sq, 0, &budget);
            budget.exit();
            write_one_seq(opt, f, sq, &c);
        }
        return;
    }
    // Shared intra-query thread budget (ADR-047): query workers are
    // the pool threads; parallel stages inside align()/strand runs
    // draw extra workers from this budget only when grants remain, so
    // a long query in the tail can borrow idle capacity while busy
    // periods degrade gracefully to sequential stages.
    let budget = crate::minidp::ThreadBudget::new(n_threads);
    // Bounded ordered pipeline with length-aware scheduling (ADR-046):
    // workers claim sequences longest-first (length is known upfront
    // and dominates per-query cost), results are written strictly in
    // input order, and claiming stalls only when completed-but-
    // unwritten results exceed a retained-bytes cap -- a long head
    // sequence still computing no longer blocks short ones behind it
    // (the previous fixed 2*n_threads sequence window did, leaving
    // most threads idle on mixed-length batches). The head sequence
    // itself always bypasses the gate, guaranteeing progress.
    const WINDOW_BYTES: usize = 256 << 20;
    // Hard retained-bytes cap for the gate bypass below (ADR-061):
    // while the head sequence is already being computed by another
    // worker, gated workers may keep computing their claimed
    // sequences until retained bytes reach this cap, instead of
    // idling on the condvar until the head drains. Without this,
    // large per-query payloads (e.g. -p>128 hits retained per
    // completed query) closed the soft window constantly and the
    // pipeline convoyed onto one head-computing worker at a time.
    const HARD_CAP_BYTES: usize = 2 * WINDOW_BYTES;
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| batch[b].len.cmp(&batch[a].len).then(a.cmp(&b)));
    // Claim flags for out-of-order head claims (deadlock fix, ADR-057):
    // a worker blocked at the retained-bytes gate may claim the head
    // sequence (next_write) directly instead of waiting forever for
    // the claim counter to reach its late longest-first position.
    let taken: Vec<std::sync::atomic::AtomicBool> =
        (0..n).map(|_| std::sync::atomic::AtomicBool::new(false)).collect();
    struct PipeState {
        done: std::collections::HashMap<usize, (usize, Computed)>,
        // Retained bytes of completed-but-unwritten results,
        // including chunks already extracted for writing (ADR-061).
        done_bytes: usize,
        // Next index to extract from `done` (contiguous completions).
        next_write: usize,
        // Next index allowed to write (ordered write turn, ADR-061).
        write_next: usize,
        // Indices whose claimer has passed the gate and is computing.
        in_flight: std::collections::HashSet<usize>,
    }
    let counter = AtomicUsize::new(0);
    let state = std::sync::Mutex::new(PipeState {
        done: std::collections::HashMap::new(),
        done_bytes: 0,
        next_write: 0,
        write_next: 0,
        in_flight: std::collections::HashSet::new(),
    });
    let cvar = std::sync::Condvar::new();
    std::thread::scope(|scope| {
        for tid in 0..n_threads.min(n) {
            let counter = &counter;
            let state = &state;
            let cvar = &cvar;
            let order = &order;
            let budget = &budget;
            let taken = &taken;
            scope.spawn(move || {
                // Completion path (ADR-061): insert under the state
                // lock, extract the contiguous chunk starting at
                // next_write, then write it *outside* the lock in
                // index order (write_next turn), so a long drain no
                // longer blocks other workers from inserting or
                // checking the gate. Extracted bytes stay counted in
                // done_bytes until written, preserving the retained
                // bound. `finish` is called with no locks/budget held.
                let finish = |idx: usize, c: Computed| {
                    let cb = computed_retained_bytes(&c);
                    let mut chunk: Vec<(usize, usize, Computed)> = Vec::new();
                    {
                        let mut st = state.lock().unwrap();
                        st.done_bytes += cb;
                        st.done.insert(idx, (cb, c));
                        st.in_flight.remove(&idx);
                        let mut nw = st.next_write;
                        while let Some((cb2, c2)) = st.done.remove(&nw) {
                            chunk.push((nw, cb2, c2));
                            nw += 1;
                        }
                        st.next_write = nw;
                        cvar.notify_all();
                        if chunk.is_empty() {
                            return;
                        }
                        let first = chunk[0].0;
                        while st.write_next != first {
                            st = cvar.wait(st).unwrap();
                        }
                    }
                    let mut chunk_bytes = 0usize;
                    let mut last = chunk[0].0;
                    for (wi, cb2, c2) in &chunk {
                        write_one_seq(opt, f, &batch[*wi], c2);
                        chunk_bytes += *cb2;
                        last = *wi;
                    }
                    let mut st = state.lock().unwrap();
                    st.done_bytes = st.done_bytes.saturating_sub(chunk_bytes);
                    st.write_next = last + 1;
                    cvar.notify_all();
                };
                'outer: loop {
                // Claim the next unclaimed sequence in LPT order
                // (skipping any already claimed as an out-of-order head).
                let idx = loop {
                    let oi = counter.fetch_add(1, Ordering::Relaxed);
                    if oi >= n {
                        break 'outer;
                    }
                    let cand_idx = order[oi];
                    if !taken[cand_idx].swap(true, Ordering::Relaxed) {
                        break cand_idx;
                    }
                };
                // Retained-bytes gate with head-claim fallback: if
                // blocked, try to claim next_write out of order and
                // compute it first (its completion unblocks the
                // drain); otherwise wait for a completion notification.
                // ADR-061: while the head is already in flight, gated
                // workers may also compute their claimed sequences
                // until the hard cap, instead of convoying onto the
                // single head computer.
                'gate: loop {
                    let mut st = state.lock().unwrap();
                    if idx == st.next_write
                        || st.done_bytes < WINDOW_BYTES
                        || (st.in_flight.contains(&st.next_write)
                            && st.done_bytes < HARD_CAP_BYTES)
                    {
                        st.in_flight.insert(idx);
                        break 'gate;
                    }
                    let head = st.next_write;
                    if !taken[head].swap(true, Ordering::Relaxed) {
                        st.in_flight.insert(head);
                        drop(st);
                        budget.enter();
                        let c = compute_seq(opt, f, &batch[head], tid, &budget);
                        budget.exit();
                        finish(head, c);
                        continue 'gate;
                    }
                    st = cvar.wait(st).unwrap();
                }
                budget.enter();
                let c = compute_seq(opt, f, &batch[idx], tid, &budget);
                budget.exit();
                finish(idx, c);
                }
            });
        }
    });
}

fn write_name(out: &mut Vec<u8>, name: &Option<Vec<u8>>, id: i64) {
    match name {
        Some(n) => out.extend_from_slice(n),
        None => out.extend_from_slice(format!("seq{}", id + 1).as_bytes()),
    }
}

fn pos_stranded(f: &Fmi, pos: &Pos, rlen: i32) -> (i64, i64, i64) {
    let sid = f.sid.as_ref().unwrap();
    let clen = sid.len[(pos.sid >> 1) as usize] as i64;
    if pos.sid & 1 == 0 {
        (clen, pos.pos, pos.pos + rlen as i64)
    } else {
        (clen, clen - (pos.pos + rlen as i64), clen - pos.pos)
    }
}

fn write_paf(out: &mut Vec<u8>, f: &Fmi, h: &bwa_sw_legacy::SwHit, s: &RawSeq) {
    if h.n_pos > 0 {
        for p in 0..h.n_pos as usize {
            let pos = &h.pos[p];
            let mut dup = false;
            for q in &h.pos[..p] {
                if (q.sid >> 1) == (pos.sid >> 1) {
                    dup = true;
                    break;
                }
            }
            if dup {
                continue;
            }
            write_name(out, &s.name, s.id);
            out.extend_from_slice(
                format!("\t{}\t{}\t{}", s.len, h.qoff[0], h.qoff[0] + h.qlen).as_bytes(),
            );
            if let Some(sid) = f.sid.as_ref() {
                let (clen, st, en) = pos_stranded(f, pos, h.rlen);
                out.push(b'\t');
                out.push(b"+-"[(pos.sid & 1) as usize]);
                out.push(b'\t');
                out.extend_from_slice(&sid.name[(pos.sid >> 1) as usize]);
                out.extend_from_slice(format!("\t{}\t{}\t{}", clen, st, en).as_bytes());
            } else {
                out.extend_from_slice(
                    format!(
                        "\t+\t{}\t*\t{}\t{}",
                        pos.sid,
                        pos.pos,
                        pos.pos + h.rlen as i64
                    )
                    .as_bytes(),
                );
            }
            write_paf_tail(out, h);
        }
    } else {
        write_name(out, &s.name, s.id);
        out.extend_from_slice(
            format!("\t{}\t{}\t{}", s.len, h.qoff[0], h.qoff[0] + h.qlen).as_bytes(),
        );
        out.extend_from_slice(format!("\t*\t*\t{}\t*\t*", h.rlen).as_bytes());
        write_paf_tail(out, h);
    }
}

fn write_paf_tail(out: &mut Vec<u8>, h: &bwa_sw_legacy::SwHit) {
    out.extend_from_slice(format!("\t{}\t{}\t0", h.mlen, h.blen).as_bytes());
    out.extend_from_slice(
        format!(
            "\tAS:i:{}\tqh:i:{}\trh:i:{}\tcg:Z:",
            h.score,
            h.n_qoff,
            h.hi - h.lo
        )
        .as_bytes(),
    );
    for k in 0..h.n_cigar as usize {
        out.extend_from_slice(format!("{}", h.cigar[k] >> 4).as_bytes());
        out.push(b"MIDNSHP=X"[(h.cigar[k] & 0xf) as usize]);
    }
    out.extend_from_slice(b"\tcs:Z:");
    out.extend_from_slice(&h.cs);
    if let Some(rseq) = &h.rseq {
        out.extend_from_slice(b"\trs:Z:");
        for k in 0..h.rlen as usize {
            out.push(b"$ACGTN"[rseq[k] as usize]);
        }
    }
    out.push(b'\n');
}

fn write_all_hits(out: &mut Vec<u8>, s: &RawSeq, r: &SwRst, strand: u8, max_all_out_in: i64) {
    let max_all_out = if max_all_out_in <= 0 {
        i64::MAX
    } else {
        max_all_out_in
    };
    let mut tot: i64 = 0;
    for h in &r.a {
        tot += h.hi - h.lo;
    }
    let mut n_out: i64 = 0;
    for h in &r.a {
        n_out += h.hi - h.lo;
        if n_out >= max_all_out {
            break;
        }
    }
    out.extend_from_slice(b"QS\t");
    write_name(out, &s.name, s.id);
    out.extend_from_slice(
        format!(
            "\t{}\t{}\t{}\t{}\t{}\n",
            s.len, r.n, strand as char, n_out, tot
        )
        .as_bytes(),
    );
    let mut n_out2: i64 = 0;
    for h in &r.a {
        out.extend_from_slice(b"QH\t");
        out.extend_from_slice(
            format!("{}\t{}\t{}\t", h.hi - h.lo, h.score, h.blen - h.mlen).as_bytes(),
        );
        out.extend_from_slice(&h.cs);
        out.push(b'\n');
        n_out2 += h.hi - h.lo;
        if n_out2 >= max_all_out {
            break;
        }
    }
    out.extend_from_slice(b"//\n");
}

fn sam_seq_bases(nt6: &[u8], rev: bool) -> Vec<u8> {
    let mut v: Vec<u8> = nt6.to_vec();
    if rev {
        crate::io::revcomp6(&mut v);
    }
    v.iter().map(|&c| b"$ACGTN"[c as usize]).collect()
}

fn write_sam_hit(
    out: &mut Vec<u8>,
    f: &Fmi,
    s: &RawSeq,
    h: &bwa_sw_legacy::SwHit,
    pos: &Pos,
    secondary: bool,
    base_nt6: &[u8],
) {
    let sidtab = f
        .sid
        .as_ref()
        .expect("SAM mode requires sid (checked by caller)");
    let rev = pos.sid & 1 == 1;
    let (clen, st, _en) = pos_stranded(f, pos, h.rlen);
    let _ = clen;
    let mut flag: i32 = if rev { 16 } else { 0 };
    if secondary {
        flag |= 0x100;
    }
    // CIGAR from stored-orientation ops, with soft clips.
    let left_clip = h.qoff.first().copied().unwrap_or(0).max(0) as usize;
    let right_clip = (s.len as i64 - (left_clip as i64 + h.qlen as i64)).max(0) as usize;
    let opch = |op: u32| -> u8 {
        match op {
            7 => b'=',
            8 => b'X',
            1 => b'I',
            2 => b'D',
            _ => b'M',
        }
    };
    let mut cigar: Vec<u8> = Vec::new();
    let (clip_l, clip_r) = if rev {
        (right_clip, left_clip)
    } else {
        (left_clip, right_clip)
    };
    if clip_l > 0 {
        cigar.extend_from_slice(format!("{clip_l}S").as_bytes());
    }
    let mut nm: i64 = 0;
    let mut push_ops = |cigar: &mut Vec<u8>, rev_ops: bool| {
        let n = h.n_cigar as usize;
        for idx in 0..n {
            let k = if rev_ops { n - 1 - idx } else { idx };
            let op = h.cigar[k] & 0xf;
            let l = h.cigar[k] >> 4;
            if op == 8 || op == 1 || op == 2 {
                nm += l as i64;
            }
            cigar.extend_from_slice(format!("{}{}", l, opch(op) as char).as_bytes());
        }
    };
    push_ops(&mut cigar, rev);
    if clip_r > 0 {
        cigar.extend_from_slice(format!("{clip_r}S").as_bytes());
    }
    if cigar.is_empty() {
        cigar = b"*".to_vec();
    }
    write_name(out, &s.name, s.id);
    out.push(b'\t');
    out.extend_from_slice(format!("{flag}").as_bytes());
    out.push(b'\t');
    out.extend_from_slice(&sidtab.name[(pos.sid >> 1) as usize]);
    out.push(b'\t');
    out.extend_from_slice(format!("{}	0	", st + 1).as_bytes());
    out.extend_from_slice(&cigar);
    out.push(b'\t');
    out.extend_from_slice(b"*	0	0	");
    out.extend_from_slice(&sam_seq_bases(base_nt6, rev));
    out.extend_from_slice(b"	*	AS:i:");
    out.extend_from_slice(format!("{}", h.score).as_bytes());
    out.extend_from_slice(format!("	NM:i:{nm}").as_bytes());
    if !h.cs.is_empty() {
        out.extend_from_slice(b"	cs:Z:");
        out.extend_from_slice(&h.cs);
    }
    out.push(b'\n');
}

fn write_sam(out: &mut Vec<u8>, f: &Fmi, s: &RawSeq, c: &Computed) {
    let mut emitted = false;
    let emit_hits =
        |out: &mut Vec<u8>, hits: &[bwa_sw_legacy::SwHit], base_nt6: &[u8], emitted: &mut bool| {
            for h in hits {
                if h.n_pos == 0 {
                    continue;
                }
                let mut seen: Vec<i64> = Vec::new();
                for pos in &h.pos {
                    if seen.contains(&(pos.sid >> 1)) {
                        continue;
                    }
                    seen.push(pos.sid >> 1);
                    write_sam_hit(out, f, s, h, pos, *emitted, base_nt6);
                    *emitted = true;
                }
            }
        };
    emit_hits(out, &c.rst.a, &c.seq_nt6, &mut emitted);
    if let Some(rr) = &c.rst_rev {
        let mut rev_nt6 = c.seq_nt6.clone();
        crate::io::revcomp6(&mut rev_nt6);
        emit_hits(out, &rr.a, &rev_nt6, &mut emitted);
    }
    if !emitted {
        // Unmapped record (SAM mode always emits one per query).
        write_name(out, &s.name, s.id);
        out.extend_from_slice(b"	4	*	0	0	*	*	0	0	");
        out.extend_from_slice(&sam_seq_bases(&c.seq_nt6, false));
        out.extend_from_slice(
            b"	*
",
        );
    }
}

fn write_one_seq(opt: &MOpt, f: &Fmi, s: &RawSeq, c: &Computed) {
    let mut out: Vec<u8> = Vec::new();
    if (opt.flag & MF_SAM != 0) && matches!(opt.algo, Algo::Sw | Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H)
    {
        write_sam(&mut out, f, s, c);
        log::out_write(&out);
    } else if matches!(opt.algo, Algo::Sw | Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H)
        && (opt.flag & MF_WRITE_ALL != 0)
    {
        write_all_hits(&mut out, s, &c.rst, b'+', opt.max_all_out);
        if let Some(rr) = &c.rst_rev {
            write_all_hits(&mut out, s, rr, b'-', opt.max_all_out);
        }
        log::out_write(&out);
    } else if matches!(opt.algo, Algo::Sw | Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) {
        if c.rst.n > 0 {
            for h in &c.rst.a {
                out.clear();
                write_paf(&mut out, f, h, s);
                log::out_write(&out);
            }
        } else if opt.flag & MF_WRITE_UNMAP != 0 {
            write_name(&mut out, &s.name, s.id);
            out.extend_from_slice(
                format!("\t{}\t*\t*\t*\t*\t*\t*\t*\t0\t0\t0\n", s.len).as_bytes(),
            );
            log::out_write(&out);
        }
    } else if opt.min_gap_len > 0 {
        let mut seq_disp: Vec<u8> = Vec::new();
        if opt.flag & MF_GAP_SEQ != 0 && !c.gaps.is_empty() {
            seq_disp = c.seq_nt6.iter().map(|&b| b"$ACGTN"[b as usize]).collect();
        }
        for &(st, en) in &c.gaps {
            out.clear();
            write_name(&mut out, &s.name, s.id);
            out.extend_from_slice(format!("\t{}\t{}\t{}", st, en, s.len).as_bytes());
            if opt.flag & MF_GAP_SEQ != 0 {
                out.push(b'\t');
                out.extend_from_slice(&seq_disp[st as usize..en as usize]);
            }
            out.push(b'\n');
            log::out_write(&out);
        }
    } else if opt.flag & MF_WRITE_COV != 0 {
        let (mut st0, mut en0, mut cov) = (0i32, 0i32, 0i32);
        for m in &c.mems {
            let st = (m.sai.info >> 32) as i32;
            let en = m.sai.info as i32;
            if st > en0 {
                cov += en0 - st0;
                st0 = st;
                en0 = en;
            } else if en > en0 {
                en0 = en;
            }
        }
        cov += en0 - st0;
        if cov > 0 {
            write_name(&mut out, &s.name, s.id);
            out.extend_from_slice(format!("\t{}\t{}\n", s.len, cov).as_bytes());
            log::out_write(&out);
        }
    } else {
        for m in &c.mems {
            out.clear();
            let st = (m.sai.info >> 32) as i32;
            let en = m.sai.info as i32;
            write_name(&mut out, &s.name, s.id);
            out.extend_from_slice(format!("\t{}\t{}\t{}", st, en, m.sai.size).as_bytes());
            if !m.pos.is_empty() {
                out.extend_from_slice(format!("\t{}", m.pos.len()).as_bytes());
                let sidtab = f.sid.as_ref().unwrap();
                for t in &m.pos {
                    let rlen = sidtab.len[(t.sid >> 1) as usize] as i64;
                    let pos = if t.sid & 1 != 0 {
                        rlen - (t.pos + (en - st) as i64)
                    } else {
                        t.pos
                    };
                    out.push(b'\t');
                    out.extend_from_slice(&sidtab.name[(t.sid >> 1) as usize]);
                    out.push(b':');
                    out.push(b"+-"[(t.sid & 1) as usize]);
                    out.push(b':');
                    out.extend_from_slice(format!("{}", pos).as_bytes());
                }
            }
            out.push(b'\n');
            log::out_write(&out);
        }
    }
}

struct HapWindow {
    seq_idx: usize,
    offset: i32,
    result: Hapdiv,
}

fn write_hapdiv(opt: &MOpt, batch: &[RawSeq], windows: &[HapWindow]) {
    if windows.is_empty() {
        return;
    }
    let mut p = 0usize;
    for j in 1..=windows.len() {
        let flush = j == windows.len()
            || windows[p].seq_idx != windows[j].seq_idx
            || windows[p].result != windows[j].result;
        if flush {
            let mut out: Vec<u8> = Vec::new();
            let s = &batch[windows[p].seq_idx];
            write_name(&mut out, &s.name, s.id);
            out.extend_from_slice(
                format!(
                    "\t{}\t{}\t{}\t{}",
                    windows[p].offset,
                    windows[j - 1].offset + opt.hapdiv_k,
                    windows[p].result.n_al,
                    windows[p].result.max_ed
                )
                .as_bytes(),
            );
            for ed in 0..=6 {
                out.extend_from_slice(format!("\t{}", windows[p].result.n_hap[ed]).as_bytes());
            }
            out.push(b'\n');
            log::out_write(&out);
            p = j;
        }
    }
}

const LONG_OPTS: &[LongOpt] = &[
    LongOpt {
        name: "no-ssa",
        has_arg: KO_NO_ARGUMENT,
        val: 301,
    },
    LongOpt {
        name: "seq",
        has_arg: KO_NO_ARGUMENT,
        val: 302,
    },
    LongOpt {
        name: "gap",
        has_arg: KO_REQUIRED_ARGUMENT,
        val: 303,
    },
    LongOpt {
        name: "cov",
        has_arg: KO_NO_ARGUMENT,
        val: 304,
    },
    LongOpt {
        name: "old-mem",
        has_arg: KO_NO_ARGUMENT,
        val: 305,
    },
    LongOpt {
        name: "all-e2e",
        has_arg: KO_NO_ARGUMENT,
        val: 306,
    },
    LongOpt {
        name: "gap-seq",
        has_arg: KO_NO_ARGUMENT,
        val: 307,
    },
    LongOpt {
        name: "sam",
        has_arg: KO_NO_ARGUMENT,
        val: 308,
    },
    LongOpt {
        name: "hi-occ-cap",
        has_arg: KO_REQUIRED_ARGUMENT,
        val: 309,
    },
    LongOpt {
        name: "local-trim",
        has_arg: KO_NO_ARGUMENT,
        val: 310,
    },
    LongOpt {
        name: "dp-topn",
        has_arg: KO_REQUIRED_ARGUMENT,
        val: 311,
    },
    LongOpt {
        name: "hsp-threshold",
        has_arg: KO_REQUIRED_ARGUMENT,
        val: 312,
    },
    LongOpt {
        name: "no-kalloc",
        has_arg: KO_NO_ARGUMENT,
        val: 501,
    },
    LongOpt {
        name: "dbg-dawg",
        has_arg: KO_NO_ARGUMENT,
        val: 502,
    },
    LongOpt {
        name: "dbg-sw",
        has_arg: KO_NO_ARGUMENT,
        val: 503,
    },
    LongOpt {
        name: "dbg-qname",
        has_arg: KO_NO_ARGUMENT,
        val: 504,
    },
    LongOpt {
        name: "dbg-bt",
        has_arg: KO_NO_ARGUMENT,
        val: 505,
    },
];

pub fn main_search(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut opt = MOpt::default();
    let mut is_line = false;
    let mut load_flag: i32 = 0;
    let mut no_ssa = false;
    let mut o = Ketopt::new();
    loop {
        let c = o.next(
            argv,
            b"Ll:c:t:K:MdN:A:B:O:E:C:m:k:uj:ey:a:w:z:p:H:Q:T:bg:",
            Some(LONG_OPTS),
        );
        if c < 0 {
            break;
        }
        match c as u8 {
            b'L' => is_line = true,
            b'a' => {
                opt.algo = Algo::Hapdiv;
                opt.hapdiv_k = log::c_atoi(o.arg_bytes());
            }
            b'w' => {
                opt.algo = Algo::Hapdiv;
                opt.hapdiv_w = log::c_atoi(o.arg_bytes());
                opt.swo.seed_w = opt.hapdiv_w;
            }
            b'z' => opt.swo.zdrop = log::c_atoi(o.arg_bytes()),
            b'H' => opt.swo.hi_occ_cap = log::c_atol(o.arg_bytes()),
            b'Q' => opt.swo.top_n_dp = log::c_atol(o.arg_bytes()),
            b'T' => opt.swo.hsp_threshold = log::c_atol(o.arg_bytes()),
            b'd' => {
                opt.algo = Algo::Sw;
                load_flag |= 0x2 | 0x4;
            }
            b'l' => opt.min_len = log::c_atol(o.arg_bytes()),
            b'c' => opt.min_occ = log::c_atol(o.arg_bytes()),
            b'g' => {
                opt.max_all_out = log::c_atol(o.arg_bytes());
                opt.flag |= MF_WRITE_ALL;
                opt.swo.flag |= bwa_sw_legacy::SWF_E2E;
                opt.swo.end_len = 1;
                no_ssa = true;
            }
            b't' => opt.n_threads = log::c_atoi(o.arg_bytes()),
            b'K' => opt.batch_size = log::parse_num(o.arg_bytes()),
            b'p' => {
                opt.max_pos = log::c_atoi(o.arg_bytes());
                opt.swo.max_pos = opt.max_pos;
            }
            b'N' => opt.swo.n_best = log::c_atoi(o.arg_bytes()),
            b'M' => load_flag |= 0x1,
            b'A' => {
                opt.swo.match_ = log::c_atoi(o.arg_bytes());
                opt.swo.score_mask |= 1;
            }
            b'B' => {
                opt.swo.mis = log::c_atoi(o.arg_bytes());
                opt.swo.score_mask |= 2;
            }
            b'O' => {
                opt.swo.gap_open = log::c_atoi(o.arg_bytes());
                opt.swo.score_mask |= 4;
            }
            b'E' => {
                opt.swo.gap_ext = log::c_atoi(o.arg_bytes());
                opt.swo.score_mask |= 8;
            }
            b'C' => opt.swo.r2cache_size = log::parse_num(o.arg_bytes()) as i32,
            b'm' => opt.swo.min_sc = log::c_atoi(o.arg_bytes()),
            b'k' => {
                opt.swo.end_len = log::c_atoi(o.arg_bytes());
                opt.swo.k_set = true;
            }
            b'j' => opt.swo.min_mem_len = log::c_atoi(o.arg_bytes()),
            b'e' => {
                opt.swo.flag |= bwa_sw_legacy::SWF_E2E;
                opt.swo.end_len = 1;
            }
            b'y' => opt.swo.e2e_drop = log::c_atoi(o.arg_bytes()),
            b'u' => opt.flag |= MF_WRITE_UNMAP,
            b'b' => opt.flag |= MF_BOTH_DIR,
            _ => match c {
                301 => no_ssa = true,
                302 => opt.swo.flag |= bwa_sw_legacy::SWF_KEEP_RS,
                303 => opt.min_gap_len = log::parse_num(o.arg_bytes()) as i32,
                304 => opt.flag |= MF_WRITE_COV,
                305 => opt.algo = Algo::MemOri,
                306 => {
                    opt.flag |= MF_WRITE_ALL;
                    opt.swo.flag |= bwa_sw_legacy::SWF_E2E;
                    opt.swo.end_len = 1;
                    no_ssa = true;
                }
                307 => opt.flag |= MF_GAP_SEQ,
                308 => opt.flag |= MF_SAM,
                309 => opt.swo.hi_occ_cap = log::c_atol(o.arg_bytes()),
                310 => opt.swo.local_trim = true,
                311 => opt.swo.top_n_dp = log::c_atol(o.arg_bytes()),
                312 => opt.swo.hsp_threshold = log::c_atol(o.arg_bytes()),
                501 => opt.flag |= MF_NO_KALLOC,
                502 => log::dbg_set(log::DBG_DAWG),
                503 => log::dbg_set(log::DBG_SW),
                504 => log::dbg_set(log::DBG_QNAME),
                505 => log::dbg_set(log::DBG_BT),
                _ => {
                    log::elog(b"ERROR: unknown option\n");
                    return 1;
                }
            },
        }
    }
    if opt.min_gap_len > 0 {
        opt.max_pos = 0;
    }
    let argv0 = argv[0].clone();
    if argv0 == b"sw" {
        opt.algo = Algo::Sw;
        if !no_ssa {
            load_flag |= 0x2 | 0x4;
        }
    } else if argv0 == b"sw2" {
        opt.algo = Algo::Sw2;
        if !no_ssa {
            load_flag |= 0x2 | 0x4;
        }
    } else if argv0 == b"sw3" {
        opt.algo = Algo::Sw3;
        if !no_ssa {
            load_flag |= 0x2 | 0x4;
        }
    } else if argv0 == b"sw4" {
        opt.algo = Algo::Sw4;
        if !no_ssa {
            load_flag |= 0x2 | 0x4;
        }
    } else if argv0 == b"sw2_h" {
        opt.algo = Algo::Sw2H;
        if !no_ssa {
            load_flag |= 0x2 | 0x4;
        }
    } else if argv0 == b"sw3_h" {
        opt.algo = Algo::Sw3H;
        if !no_ssa {
            load_flag |= 0x2 | 0x4;
        }
    } else if argv0 == b"sw4_h" {
        opt.algo = Algo::Sw4H;
        if !no_ssa {
            load_flag |= 0x2 | 0x4;
        }
    } else if argv0 == b"hapdiv" {
        opt.algo = Algo::Hapdiv;
        opt.swo.end_len = 1;
    } else if argv0 == b"mem" && opt.max_pos > 0 {
        load_flag |= 0x2 | 0x4;
    }
    if opt.swo.zdrop >= 0 && !matches!(opt.algo, Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) {
        // -z is only implemented for the seed-chain aligners; legacy sw/mem
        // keep C behaviour (unknown option).
        log::elog(b"ERROR: unknown option\n");
        return 1;
    }
    if opt.swo.hi_occ_cap >= 0 && !matches!(opt.algo, Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) {
        // -H is only implemented for the seed-chain aligners; legacy sw/mem
        // keep C behaviour (unknown option).
        log::elog(b"ERROR: unknown option\n");
        return 1;
    }
    if opt.swo.local_trim && !matches!(opt.algo, Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) {
        // --local-trim is only implemented for the seed-chain aligners;
        // legacy sw/mem keep C behaviour (unknown option).
        log::elog(b"ERROR: unknown option\n");
        return 1;
    }
    if opt.swo.top_n_dp >= 0 && !matches!(opt.algo, Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) {
        // -Q/--dp-topn is only implemented for the heuristic variants;
        // other commands keep C behaviour (unknown option).
        log::elog(b"ERROR: unknown option\n");
        return 1;
    }
    if opt.swo.hsp_threshold >= 0 && !matches!(opt.algo, Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) {
        // -T/--hsp-threshold is only implemented for the heuristic
        // variants; other commands keep C behaviour (unknown option).
        log::elog(b"ERROR: unknown option\n");
        return 1;
    }
    if opt.algo == Algo::Hapdiv {
        opt.swo.flag |= bwa_sw_legacy::SWF_E2E | bwa_sw_legacy::SWF_HAPDIV;
    }
    if (argc as i32) - (o.ind as i32) < 2 {
        let u = format!(
            "Usage: ropebwt3 {} [options] <idx.fmr> <seq.fa> [...]\n",
            String::from_utf8_lossy(&argv0)
        )
        .into_bytes();
        log::out_write(&u);
        log::elog(b"Options:\n");
        if argv0 == b"mem" || argv0 == b"search" {
            log::elog(format!("  -l INT      min MEM length [{}]\n", opt.min_len).as_bytes());
            log::elog(format!("  -c INT      min interval size [{}]\n", opt.min_occ).as_bytes());
            log::elog(b"  --old-mem   use the original MEM algorithm (for testing)\n");
            log::elog(
                format!(
                    "  --gap=NUM   output regions >=NUM that are not covered by MEMs [{}]\n",
                    opt.min_gap_len
                )
                .as_bytes(),
            );
            log::elog(b"  --gap-seq   output uncovered regions\n");
            log::elog(b"  --cov       output breadth of coverage\n");
        }
        if argv0 == b"search" {
            log::elog(b"  -d          use BWA-SW for local alignment\n");
        }
        if argv0 == b"hapdiv" || argv0 == b"search" {
            log::elog(
                format!(
                    "  -a INT      annotate sliding INT-mers [{}]\n",
                    opt.hapdiv_k
                )
                .as_bytes(),
            );
            log::elog(
                format!(
                    "  -w INT      k-mer step size for annotation [{}]\n",
                    opt.hapdiv_w
                )
                .as_bytes(),
            );
        }
        if argv0 == b"sw" || argv0 == b"hapdiv" || argv0 == b"search" {
            log::elog(
                format!(
                    "  -N INT      keep up to INT hits per DAWG node [{}]\n",
                    opt.swo.n_best
                )
                .as_bytes(),
            );
            log::elog(
                format!("  -m INT      min alignment score [{}]\n", opt.swo.min_sc).as_bytes(),
            );
            log::elog(format!("  -A INT      match score [{}]\n", opt.swo.match_).as_bytes());
            log::elog(format!("  -B INT      mismatch penalty [{}]\n", opt.swo.mis).as_bytes());
            log::elog(
                format!("  -O INT      gap open penalty [{}]\n", opt.swo.gap_open).as_bytes(),
            );
            log::elog(
                format!(
                    "  -E INT      gap extension penalty; a k-long gap costs O+k*E [{}]\n",
                    opt.swo.gap_ext
                )
                .as_bytes(),
            );
            log::elog(
                format!(
                    "  -C NUM      size of the ranking cache [{}]\n",
                    opt.swo.r2cache_size
                )
                .as_bytes(),
            );
            log::elog(
                format!(
                    "  -y INT      ignore secondary hits scored INT lower than the best [{}]\n",
                    opt.swo.e2e_drop
                )
                .as_bytes(),
            );
        }
        if argv0 == b"sw" || argv0 == b"search" {
            log::elog(b"  -e          end-to-end mode (forcing -k to 1)\n");
            log::elog(
                format!(
                    "  -j INT      min MEM length to initiate alignment [{}]\n",
                    opt.swo.min_mem_len
                )
                .as_bytes(),
            );
            log::elog(
                format!(
                    "  -k INT      require INT-mer match at the end of alignment [{}]\n",
                    opt.swo.end_len
                )
                .as_bytes(),
            );
            log::elog(b"  -b          align both strands (effective with --all-e2e)\n");
            log::elog(b"  -u          write unmapped queries to PAF\n");
            log::elog(b"  --seq       write reference sequence to the rs tag\n");
            log::elog(
                b"  --all-e2e   write all end-to-end hits in a compact format (forcing -e)\n",
            );
            log::elog(
                b"  -g INT      cap the number of --all-e2e output to INT (forcing --all-e2e)\n",
            );
            log::elog(b"  --no-ssa    ignore the sampled suffix array\n");
        }
        if matches!(argv0.as_slice(), b"sw2" | b"sw3" | b"sw4" | b"sw2_h" | b"sw3_h" | b"sw4_h") {
            let (algo_name, dp_desc) = match argv0.as_slice() {
                b"sw2" => (
                    "sw2: seed-chain-align with KSW2 DP (minimap2-style)",
                    "banded 2-piece affine-gap DP between chained anchors",
                ),
                b"sw3" => (
                    "sw3: seed-chain-align with WFA DP",
                    "wavefront gap-affine DP between chained anchors",
                ),
                b"sw2_h" => (
                    "sw2_h: heuristic sw2 (ungapped X-drop HSP ranking, DP top-N only)",
                    "banded 2-piece affine-gap DP between chained anchors",
                ),
                b"sw3_h" => (
                    "sw3_h: heuristic sw3 (ungapped X-drop HSP ranking, DP top-N only)",
                    "wavefront gap-affine DP between chained anchors",
                ),
                b"sw4_h" => (
                    "sw4_h: heuristic sw4 (ungapped X-drop HSP ranking, DP top-N only)",
                    "diagonal-vectorized wavefront DP between chained anchors",
                ),
                _ => (
                    "sw4: seed-chain-align with WFA2 DP (AVX2-vectorized)",
                    "diagonal-vectorized wavefront DP between chained anchors",
                ),
            };
            log::elog(format!("Algorithm ({algo_name}):\n").as_bytes());
            log::elog(
                format!(
                    "  minimizer seeds (k=15,w=10, density-escalated) -> colinear chaining ->\n  {dp_desc}; multiple hits per query (score-ordered, deduped; -p caps hit count).\n"
                )
                .as_bytes(),
            );
            log::elog(
                b"  Requires the <idx>.ssa sidecar (see `ssa` command); DP scoring defaults\n  to match 2, mismatch 4, gaps 4/2 + 24/1 (sw2) / 4/2 (sw3/sw4),\n  overridable per-parameter with -A/-B/-O/-E (sw2 second piece: open+20, ext 1).\n",
            );
            log::elog(
                format!(
                    "  -l INT      min MEM length for SMEM fallback seeding [{}]\n",
                    opt.min_len
                )
                .as_bytes(),
            );
            log::elog(
                format!("  -m INT      min alignment score [{}]\n", opt.swo.min_sc).as_bytes(),
            );
            log::elog(
                format!(
                    "  -C NUM      size of the ranking cache [{}]\n",
                    opt.swo.r2cache_size
                )
                .as_bytes(),
            );
            {
                let ea = if opt.swo.score_mask & 1 != 0 {
                    opt.swo.match_
                } else {
                    2
                };
                let eb = if opt.swo.score_mask & 2 != 0 {
                    opt.swo.mis
                } else {
                    4
                };
                let eo = if opt.swo.score_mask & 4 != 0 {
                    opt.swo.gap_open
                } else {
                    4
                };
                let ee = if opt.swo.score_mask & 8 != 0 {
                    opt.swo.gap_ext
                } else {
                    2
                };
                log::elog(format!("  -A INT      match score [{ea}]\n").as_bytes());
                log::elog(format!("  -B INT      mismatch penalty [{eb}]\n").as_bytes());
                log::elog(format!("  -O INT      gap open penalty [{eo}]\n").as_bytes());
                log::elog(format!("  -E INT      gap extension penalty [{ee}]\n").as_bytes());
                let ek = if opt.swo.k_set {
                    opt.swo.end_len.clamp(5, 31)
                } else {
                    15
                };
                log::elog(format!("  -k INT      seed k-mer size [{ek}]\n").as_bytes());
                let ew = if opt.swo.seed_w >= 1 {
                    opt.swo.seed_w.min(200)
                } else if ek <= 12 {
                    4
                } else {
                    10
                };
                log::elog(format!("  -w INT      seed window size [{ew}]\n").as_bytes());
            }
            log::elog(b"  -p INT      output up to INT hits (seed occurrence cap floor 256)\n");
            {
                let base = if opt.max_pos > 0 {
                    (opt.max_pos as i64).max(256)
                } else {
                    256
                };
                let eh = if opt.swo.hi_occ_cap >= 0 {
                    base.max(opt.swo.hi_occ_cap)
                } else {
                    base.max(8192)
                };
                log::elog(
                    format!(
                        "  -H INT      high-occurrence seed cap for retry seeding [{eh}]\n"
                    )
                    .as_bytes(),
                );
                let eq = if opt.swo.top_n_dp > 0 {
                    opt.swo.top_n_dp.to_string()
                } else if opt.swo.top_n_dp == 0 {
                    "all".to_string()
                } else if opt.max_pos > 0 {
                    ((opt.max_pos as i64) * 8).max(64).to_string()
                } else {
                    "250".to_string()
                };
                log::elog(
                    format!("  -Q INT      heuristic DP top-N candidates [{eq}]\n").as_bytes(),
                );
                let et = if opt.swo.hsp_threshold >= 0 {
                    opt.swo.hsp_threshold.to_string()
                } else {
                    "off".to_string()
                };
                log::elog(
                    format!("  -T INT      min HSP score to trigger DP (heuristic only) [{et}]\n")
                        .as_bytes(),
                );
            }
            log::elog(b"  -b          align both strands\n");
            log::elog(b"  -u          write unmapped queries to PAF\n");
            log::elog(b"  --seq       write reference sequence to the rs tag\n");
            log::elog(b"  --no-ssa    ignore the sampled suffix array (no hits without it)\n");
            {
                let zd = if opt.swo.zdrop < 0 {
                    "off".to_string()
                } else {
                    opt.swo.zdrop.to_string()
                };
                log::elog(
                    format!("  -z INT      Z-drop score for end extension [{zd}]\n").as_bytes(),
                );
            }
            log::elog(b"  --local-trim trim weak alignment ends to best-scoring subsegment [off]\n");
            log::elog(
                b"  --sam       output SAM (with @HD/@SQ header; requires .len.gz sidecar)\n",
            );
            log::elog(b"  Legacy `sw` command: BWA-SW DAWG DP (multi-hit local alignment).\n");
        }
        log::elog(format!("  -t INT      number of threads [{}]\n", opt.n_threads).as_bytes());
        log::elog(
            format!(
                "  -p INT      output up to INT positions [{}]\n",
                opt.max_pos
            )
            .as_bytes(),
        );
        log::elog(b"  -L          one sequence per line in the input\n");
        log::elog(b"  -K NUM      query batch size [100m]\n");
        log::elog(b"  -M          use mmap to load FMD\n");
        return 0;
    }
    crate::fm_index::set_rank_cache_size(opt.swo.r2cache_size);
    let fmi = match Fmi::load_all(&argv[o.ind].clone(), load_flag) {
        Ok(f) => f,
        Err(_) => return 1,
    };
    // SSA samples are required by every seed-chain aligner and by -p
    // locate caps; fail loudly instead of silently returning no hits
    // (ADR-059). For the sw family the sid table is only needed for
    // names (the PAF writer falls back to numeric sids), so -p no
    // longer requires it there; mem still requires it because its
    // writer dereferences sid lengths for every located position
    // (mirrors the C precondition for mem).
    let seed_chain = matches!(
        opt.algo,
        Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H
    );
    let sw_family = seed_chain || opt.algo == Algo::Sw;
    if fmi.ssa.is_none() && (seed_chain || opt.max_pos > 0) {
        if log::VERBOSE >= 1 {
            log::elog(b"ERROR: failed to load suffix array samples (required for sw2-sw4 and -p)\n");
        }
        return 1;
    }
    if fmi.sid.is_none() && opt.max_pos > 0 && !sw_family {
        if log::VERBOSE >= 1 {
            log::elog(b"ERROR: failed to load sequence names/lengths (required for mem -p)\n");
        }
        return 1;
    }
    if !fmi.is_symmetric() {
        if log::VERBOSE >= 1 {
            log::elog(b"ERROR: BWT doesn't contain both strands\n");
        }
        return 1;
    }
    if (opt.flag & MF_SAM != 0) && matches!(opt.algo, Algo::Sw | Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H)
    {
        match fmi.sid.as_ref() {
            Some(sidtab) => {
                let mut hdr: Vec<u8> = Vec::new();
                hdr.extend_from_slice(b"@HD\tVN:1.6\tSO:unsorted\n");
                for i in 0..sidtab.name.len() {
                    hdr.extend_from_slice(b"@SQ\tSN:");
                    hdr.extend_from_slice(&sidtab.name[i]);
                    hdr.extend_from_slice(format!("\tLN:{}\n", sidtab.len[i]).as_bytes());
                }
                log::out_write(&hdr);
            }
            None => {
                log::elog(b"ERROR: --sam requires the .len.gz sidecar (sequence names/lengths)\n");
                return 1;
            }
        }
    }
    if opt.flag & MF_WRITE_ALL != 0 {
        log::out_write(b"CC\tQS  queryName  queryLen  numHap\n");
        log::out_write(b"CC\tQH  refCount   score     editDist   cs   strand   nOut   totAln\n");
        log::out_write(b"CC\n");
    }
    let mut global_id: i64 = 0;
    for j in (o.ind + 1)..argc {
        let path = argv[j].clone();
        let mut fp = match io::seq_open(&path, is_line) {
            Some(f) => f,
            None => {
                if log::VERBOSE >= 1 {
                    let mut msg = b"ERROR: failed to load the sequence file '".to_vec();
                    msg.extend_from_slice(&path);
                    msg.extend_from_slice(b"'\n");
                    log::elog(&msg);
                }
                break;
            }
        };
        loop {
            // One outer batch (<= batch_size bases). Batches are processed
            // in bounded sub-batches (<=65536 seqs / 64M bases) so retained
            // seqs stay bounded even against huge many-sequence
            // references; per-hit results are bounded separately by the
            // pipeline's retained-bytes window. Output order and the
            // single aggregate "processed N sequences" log are unchanged.
            let mut n_batch: i64 = 0;
            let mut tot_outer: i64 = 0;
            loop {
                let mut batch: Vec<RawSeq> = Vec::new();
                let mut tot: i64 = 0;
                while let Some((seq, name)) = fp.read1() {
                    tot += seq.len() as i64;
                    let len = seq.len() as i32;
                    batch.push(RawSeq {
                        name,
                        seq,
                        id: global_id,
                        len,
                    });
                    global_id += 1;
                    if tot >= 64_000_000 || batch.len() >= 65536 || tot_outer + tot >= opt.batch_size
                    {
                        break;
                    }
                }
                if batch.is_empty() {
                    break;
                }
                n_batch += batch.len() as i64;
                tot_outer += tot;
                if opt.algo == Algo::Hapdiv {
                    let step_w = opt.hapdiv_w.max(1);
                    let mut windows: Vec<HapWindow> = Vec::new();
                    for (idx, sq) in batch.iter().enumerate() {
                        let mut off = 0i32;
                        while off + opt.hapdiv_k <= sq.len {
                            windows.push(HapWindow {
                                seq_idx: idx,
                                offset: off,
                                result: Hapdiv::default(),
                            });
                            off += step_w;
                        }
                    }
                    let wig: Vec<HapWindow> = windows;
                    let computed: Vec<Hapdiv> = compute_hapdiv_batch(&opt, &fmi, &batch, &wig);
                    let mut windows = wig;
                    for (w, r) in windows.iter_mut().zip(computed) {
                        w.result = r;
                    }
                    write_hapdiv(&opt, &batch, &windows);
                } else {
                    compute_and_write_batch(&opt, &fmi, &batch);
                }
                if tot_outer >= opt.batch_size {
                    break;
                }
            }
            if n_batch == 0 {
                break;
            }
            if log::VERBOSE >= 3 {
                log::mlog(
                    "worker_pipeline",
                    format!("processed {} sequences", n_batch).as_bytes(),
                );
            }
        }
    }
    if matches!(opt.algo, Algo::Sw2 | Algo::Sw3 | Algo::Sw4 | Algo::Sw2H | Algo::Sw3H | Algo::Sw4H) && crate::minidp::prof_on() {
        crate::minidp::print_profile();
    }
    0
}

fn compute_hapdiv_batch(
    opt: &MOpt,
    f: &Fmi,
    batch: &[RawSeq],
    windows: &[HapWindow],
) -> Vec<Hapdiv> {
    let n = windows.len();
    let n_threads = opt.n_threads.max(1) as usize;
    let run_one = |w: &HapWindow| -> Hapdiv {
        let s = &batch[w.seq_idx];
        let start = w.offset as usize;
        let seq_slice = &s.seq[start..start + opt.hapdiv_k.max(0) as usize];
        let mut hd = Hapdiv::default();
        bwa_sw_legacy::hapdiv(&opt.swo, f, opt.hapdiv_k, seq_slice, &mut hd);
        hd
    };
    if n_threads <= 1 || n <= 1 {
        return windows.iter().map(&run_one).collect();
    }
    let counter = AtomicUsize::new(0);
    let results: std::sync::Mutex<Vec<Option<Hapdiv>>> = std::sync::Mutex::new(vec![None; n]);
    std::thread::scope(|scope| {
        for _tid in 0..n_threads.min(n) {
            let counter = &counter;
            let results = &results;
            scope.spawn(move || loop {
                let i = counter.fetch_add(1, Ordering::Relaxed);
                if i >= n {
                    break;
                }
                let r = run_one(&windows[i]);
                results.lock().unwrap()[i] = Some(r);
            });
        }
    });
    results
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|o| o.unwrap())
        .collect()
}
