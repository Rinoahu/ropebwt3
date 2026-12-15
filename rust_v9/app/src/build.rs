//! build.c: main_build — BWT construction (libsais path and ropebwt2 path),
//! sequential and pipelined (-p) modes (same outputs), output formats.

use crate::bre::BreWriter;
use crate::fm_index::{enc_fmd2fmr, enc_plain2fmr, merge_plain, Fmi};
use crate::io::{self};
use crate::ketopt::Ketopt;
use crate::log;
use crate::mrope::MRope;
use crate::rld0::RldEnc;
use crate::sais;
use std::io::Write;

pub const BF_NO_FOR: i64 = 0x1;
pub const BF_NO_REV: i64 = 0x2;
pub const BF_LINE: i64 = 0x4;
pub const BF_USE_RB2: i64 = 0x8;

#[derive(Clone, Copy, PartialEq)]
pub enum Fmt {
    Plain,
    Fmd,
    Fmr,
    Tree,
    Bre,
}

pub struct Bopt {
    pub flag: i64,
    pub fmt: Fmt,
    pub n_threads: i32,
    pub sais_threads: i32,
    pub block_len: i32,
    pub max_nodes: i32,
    pub sort_order: u8,
    pub batch_size: i64,
}

impl Default for Bopt {
    fn default() -> Self {
        Bopt {
            flag: 0,
            fmt: Fmt::Plain,
            n_threads: 4,
            sais_threads: 0,
            block_len: crate::rope::ROPE_DEF_BLOCK_LEN,
            max_nodes: crate::rope::ROPE_DEF_MAX_NODES,
            sort_order: crate::mrope::MR_SO_IO,
            batch_size: 7000000000,
        }
    }
}

fn usage_build(opt: &Bopt) -> i32 {
    let mut s = String::new();
    s.push_str("Usage: ropebwt3 build [options] <in.fa> [...]\n");
    s.push_str("Options:\n");
    s.push_str("  Algorithm:\n");
    s.push_str("    -m NUM      batch size [7G]\n");
    s.push_str(&format!(
        "    -t INT      total number of threads [{}]\n",
        opt.n_threads
    ));
    s.push_str(&format!(
        "    -p INT      #threads for sais and run sais and merge together (more RAM) [{}]\n",
        opt.sais_threads
    ));
    s.push_str(&format!(
        "    -l INT      leaf block size in B+-tree [{}]\n",
        opt.block_len
    ));
    s.push_str(&format!(
        "    -n INT      max number children per internal node [{}]\n",
        opt.max_nodes
    ));
    s.push_str("    -2          use the ropebwt2 algorithm (libsais by default)\n");
    s.push_str("    -s          build BWT in the reverse lexicographical order (RLO; force -2)\n");
    s.push_str("    -r          build BWT in RCLO (force -2)\n");
    s.push_str("  Input:\n");
    s.push_str("    -i FILE     read existing index from FILE []\n");
    s.push_str("    -L          one sequence per line in the input\n");
    s.push_str("    -F          no forward strand\n");
    s.push_str("    -R          no reverse strand\n");
    s.push_str("  Output:\n");
    s.push_str("    -o FILE     output to FILE [stdout]\n");
    s.push_str("    -d          dump in the fermi-delta format (FMD)\n");
    s.push_str("    -b          dump in the ropebwt format (FMR)\n");
    s.push_str("    -e          dump in the BRE format\n");
    s.push_str("    -T          output the index in the Newick format (for debugging)\n");
    s.push_str("    -S FILE     save the current index to FILE after each input file []\n");
    log::elog(s.as_bytes());
    1
}

fn snapshot(r: &MRope, fn_tmp: &[u8]) {
    use std::os::unix::ffi::OsStrExt;
    let p = std::path::Path::new(std::ffi::OsStr::from_bytes(fn_tmp));
    match std::fs::File::create(p) {
        Ok(mut f) => {
            let mut bytes = Vec::new();
            r.dump(&mut bytes);
            let _ = f.write_all(&bytes);
        }
        Err(_) => log::crash_segv(), // fclose(NULL) in C
    }
}

pub fn main_build(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut opt = Bopt::default();
    let mut o = Ketopt::new();
    let mut fn_in: Option<Vec<u8>> = None;
    let mut fn_tmp: Option<Vec<u8>> = None;
    loop {
        let c = o.next(argv, b"l:n:m:t:2sri:LFRo:dbTS:p:e", None);
        if c < 0 {
            break;
        }
        match c as u8 {
            b'm' => opt.batch_size = log::parse_num(o.arg_bytes()),
            b't' => opt.n_threads = log::c_atoi(o.arg_bytes()),
            b'p' => opt.sais_threads = log::c_atoi(o.arg_bytes()),
            b'l' => opt.block_len = log::c_atoi(o.arg_bytes()),
            b'n' => opt.max_nodes = log::c_atoi(o.arg_bytes()),
            b'2' => opt.flag |= BF_USE_RB2,
            b's' => {
                opt.flag |= BF_USE_RB2;
                opt.sort_order = crate::mrope::MR_SO_RLO;
            }
            b'r' => {
                opt.flag |= BF_USE_RB2;
                opt.sort_order = crate::mrope::MR_SO_RCLO;
            }
            b'i' => fn_in = Some(o.arg_bytes().to_vec()),
            b'L' => opt.flag |= BF_LINE,
            b'F' => opt.flag |= BF_NO_FOR,
            b'R' => opt.flag |= BF_NO_REV,
            b'o' => log::redirect_stdout(o.arg_bytes()),
            b'd' => opt.fmt = Fmt::Fmd,
            b'b' => opt.fmt = Fmt::Fmr,
            b'T' => opt.fmt = Fmt::Tree,
            b'e' => opt.fmt = Fmt::Bre,
            b'S' => fn_tmp = Some(o.arg_bytes().to_vec()),
            _ => {}
        }
    }
    if argc == o.ind && fn_in.is_none() {
        return usage_build(&opt);
    }
    let mut r: Option<MRope> = None;
    if let Some(fin) = &fn_in {
        match Fmi::restore(fin, false) {
            None => {
                if log::VERBOSE >= 1 {
                    let mut msg = b"ERROR: failed to open index file '".to_vec();
                    msg.extend_from_slice(fin);
                    msg.extend_from_slice(b"'\n");
                    log::elog(&msg);
                }
                return 1;
            }
            Some(fmi) => {
                r = Some(match fmi.kind {
                    crate::fm_index::FmiKind::Fmd(e) => {
                        enc_fmd2fmr(&e, opt.max_nodes, opt.block_len)
                    }
                    crate::fm_index::FmiKind::Fmr(mr) => mr,
                });
            }
        }
        if log::VERBOSE >= 3 {
            let mut msg = b"loaded the index from file '".to_vec();
            msg.extend_from_slice(fn_in.as_ref().unwrap());
            msg.extend_from_slice(b"'");
            log::mlog("main_build", &msg);
        }
    }
    let is_line = opt.flag & BF_LINE != 0;
    let is_for = opt.flag & BF_NO_FOR == 0;
    let is_rev = opt.flag & BF_NO_REV == 0;
    let mut direct: Option<RldEnc> = None;
    let mut direct_bwt: Vec<u8> = Vec::new();
    let mut direct_batches = 0usize;
    // ADR-071: coalescing merge inserts preserves the canonical
    // FMD/Plain byte sequences but may change rope tree shape, so
    // only enable it for those formats (FMR/tree/BRE stay per-symbol).
    let merge_coalesce = matches!(opt.fmt, Fmt::Fmd | Fmt::Plain);
    let pipeline_mode =
        (argc - o.ind == 1) && opt.sais_threads > 0 && (opt.n_threads - opt.sais_threads) > 0;
    if pipeline_mode {
        let path = argv[o.ind].clone();
        match io::seq_open(&path, is_line) {
            None => {
                if log::VERBOSE >= 1 {
                    let mut msg = b"ERROR: failed to open file '".to_vec();
                    msg.extend_from_slice(&path);
                    msg.extend_from_slice(b"'\n");
                    log::elog(&msg);
                }
            }
            Some(mut fp) => {
                // ADR-069: true 2-stage pipeline overlap (like C's
                // kt_pipeline): producer thread reads + SA-constructs
                // batch i+1 while the main thread encodes/merges
                // batch i. Bounded channels (1 in flight each way)
                // with buffer recycling limit extra memory to ~2
                // batch buffers. Batch order (and output) unchanged.
                let (tx, rx) = std::sync::mpsc::sync_channel::<Option<Vec<u8>>>(1);
                // ADR-070: exactly 2 rotating buffers (seeded below);
                // the producer blocks on recv instead of allocating a
                // fresh batch buffer whenever the return channel is
                // momentarily empty.
                let (ret_tx, ret_rx) = std::sync::mpsc::sync_channel::<Vec<u8>>(2);
                let _ = ret_tx.send(Vec::new());
                let _ = ret_tx.send(Vec::new());
                let batch_size = opt.batch_size;
                let n_threads_cfg = opt.n_threads;
                let sais_threads_cfg = opt.sais_threads;
                std::thread::scope(|scope| {
                    scope.spawn(move || {
                        let mut batch_id: i64 = 0;
                        loop {
                            let mut seq: Vec<u8> = ret_rx.recv().unwrap_or_default();
                            let n_seq =
                                fp.read_bulk(&mut seq, batch_size, is_for, is_rev);
                            if n_seq <= 0 {
                                break;
                            }
                            if log::VERBOSE >= 3 {
                                log::mlog(
                                    "worker_pipeline",
                                    format!("read {} symbols", seq.len()).as_bytes(),
                                );
                            }
                            let sais_threads = if batch_id == 0 {
                                n_threads_cfg
                            } else {
                                sais_threads_cfg
                            };
                            batch_id += 1;
                            sais::build_sais_inplace(&mut seq, sais_threads);
                            if log::VERBOSE >= 3 {
                                log::mlog(
                                    "worker_pipeline",
                                    format!(
                                        "constructed partial BWT for {} symbols",
                                        seq.len()
                                    )
                                    .as_bytes(),
                                );
                            }
                            if tx.send(Some(seq)).is_err() {
                                break;
                            }
                        }
                        let _ = tx.send(None);
                    });
                    let merge_threads = opt.n_threads - opt.sais_threads;
                    loop {
                        let item = match rx.recv() {
                            Ok(v) => v,
                            Err(_) => break,
                        };
                        let seq = match item {
                            Some(s) => s,
                            None => break,
                        };
                        match &mut r {
                            None => {
                                r = Some(enc_plain2fmr(
                                    &seq,
                                    opt.max_nodes,
                                    opt.block_len,
                                    merge_threads,
                                ));
                            }
                            Some(mr) => merge_plain(mr, &seq, merge_threads, merge_coalesce),
                        }
                        if log::VERBOSE >= 3 {
                            log::mlog(
                                "worker_pipeline",
                                format!(
                                    "encoded/merged the partial BWT for {} symbols",
                                    seq.len()
                                )
                                .as_bytes(),
                            );
                        }
                        let _ = ret_tx.send(seq);
                    }
                });
            }
        }
    } else {
        let mut seq: Vec<u8> = Vec::new();
        // Direct-FMD shortcut: with -d, no -i/-S/RB2, a single batch's FMD is
        // canonical from its BWT, so skip building a rope (fall back to the
        // rope path if a second batch ever arrives).
        direct = if opt.fmt == Fmt::Fmd
            && fn_in.is_none()
            && fn_tmp.is_none()
            && (opt.flag & BF_USE_RB2) == 0
            && ((opt.max_nodes + 1) >> 1 << 1) >= 4
        {
            Some(RldEnc::new(6, 3))
        } else {
            None
        };
        for i in o.ind..argc {
            let path = argv[i].clone();
            let mut fp = match io::seq_open(&path, is_line) {
                Some(f) => f,
                None => {
                    if log::VERBOSE >= 1 {
                        let mut msg = b"ERROR: failed to open file '".to_vec();
                        msg.extend_from_slice(&path);
                        msg.extend_from_slice(b"'\n");
                        log::elog(&msg);
                    }
                    continue;
                }
            };
            loop {
                let n_seq = fp.read_bulk(&mut seq, opt.batch_size, is_for, is_rev);
                if n_seq <= 0 {
                    break;
                }
                if log::VERBOSE >= 3 {
                    let mut msg = format!("read {} symbols from file '", seq.len()).into_bytes();
                    msg.extend_from_slice(&path);
                    msg.push(b'\'');
                    log::mlog("main_build", &msg);
                }
                if opt.flag & BF_USE_RB2 != 0 {
                    if r.is_none() {
                        r = Some(MRope::new(opt.max_nodes, opt.block_len, opt.sort_order));
                    }
                    io::reverse_all(&mut seq);
                    let is_thr = opt.n_threads > 1;
                    r.as_mut().unwrap().insert_multi(&seq, is_thr);
                    if log::VERBOSE >= 3 {
                        log::mlog(
                            "main_build",
                            format!("inserted {} symbols", seq.len()).as_bytes(),
                        );
                    }
                } else {
                    sais::build_sais_inplace(&mut seq, opt.n_threads);
                    if log::VERBOSE >= 3 {
                        log::mlog(
                            "main_build",
                            format!("constructed partial BWT for {} symbols", seq.len()).as_bytes(),
                        );
                    }
                    if direct.is_some() && direct_batches == 0 {
                        let enc = match direct.as_mut() {
                            Some(e) => e,
                            None => unreachable!(),
                        };
                        let mut i0 = 0usize;
                        for i in 1..=seq.len() {
                            if i == seq.len() || seq[i0] != seq[i] {
                                enc.enc((i - i0) as i64, seq[i0]);
                                i0 = i;
                            }
                        }
                        direct_bwt = seq.clone();
                        direct_batches += 1;
                        if log::VERBOSE >= 3 {
                            log::mlog(
                                "main_build",
                                format!("encoded the partial BWT for {} symbols", seq.len())
                                    .as_bytes(),
                            );
                        }
                    } else if direct.is_some() {
                        direct = None;
                        r = Some(enc_plain2fmr(
                            &direct_bwt,
                            opt.max_nodes,
                            opt.block_len,
                            opt.n_threads,
                        ));
                        direct_bwt = Vec::new();
                        merge_plain(r.as_mut().unwrap(), &seq, opt.n_threads, merge_coalesce);
                        if log::VERBOSE >= 3 {
                            log::mlog(
                                "main_build",
                                format!("merged the partial BWT for {} symbols", seq.len())
                                    .as_bytes(),
                            );
                        }
                    } else if r.is_none() {
                        r = Some(enc_plain2fmr(
                            &seq,
                            opt.max_nodes,
                            opt.block_len,
                            opt.n_threads,
                        ));
                        if log::VERBOSE >= 3 {
                            log::mlog(
                                "main_build",
                                format!("encoded the partial BWT for {} symbols", seq.len())
                                    .as_bytes(),
                            );
                        }
                    } else if let Some(mr) = r.as_mut() {
                        merge_plain(mr, &seq, opt.n_threads, merge_coalesce);
                        if log::VERBOSE >= 3 {
                            log::mlog(
                                "main_build",
                                format!("merged the partial BWT for {} symbols", seq.len())
                                    .as_bytes(),
                            );
                        }
                    }
                }
            }
            if let Some(tmp) = &fn_tmp {
                match &r {
                    Some(mr) => snapshot(mr, tmp),
                    None => {
                        // C: mr_dump(NULL, fp) crashes; snapshot() with a dummy is not possible here,
                        // emulate the crash after creating the file.
                        use std::os::unix::ffi::OsStrExt;
                        let p = std::path::Path::new(std::ffi::OsStr::from_bytes(tmp));
                        let _ = std::fs::File::create(p);
                        log::crash_segv();
                    }
                }
                if log::VERBOSE >= 3 {
                    let mut msg = b"saved the current index to '".to_vec();
                    msg.extend_from_slice(tmp);
                    msg.push(b'\'');
                    log::mlog("main_build", &msg);
                }
            }
        }
    }
    if let Some(enc) = direct.take() {
        if direct_batches == 0 {
            return 1;
        }
        let e = enc.into_rld();
        // ADR-070: stream instead of materializing the whole file.
        crate::log::out_stream(|w| {
            let _ = e.dump_to(w);
        });
        return 0;
    }
    let r = match r {
        Some(r) => r,
        None => return 1,
    };
    match opt.fmt {
        Fmt::Fmr => {
            let mut bytes = Vec::new();
            r.dump(&mut bytes);
            log::out_write(&bytes);
        }
        Fmt::Fmd => {
            let e = crate::fm_index::enc_fmr2fmd(&r, 0);
            // ADR-070: free the rope before writing, and stream the
            // dump (previously rope + words + whole-file Vec were
            // all live simultaneously, ~3x index size at peak).
            drop(r);
            crate::log::out_stream(|w| {
                let _ = e.dump_to(w);
            });
            return 0;
        }
        Fmt::Plain => {
            let mut bytes = Vec::new();
            r.print_bwt(&mut bytes);
            log::out_write(&bytes);
        }
        Fmt::Tree => {
            let mut bytes = Vec::new();
            r.print_tree(&mut bytes);
            log::out_write(&bytes);
        }
        Fmt::Bre => {
            let mut w = BreWriter::new(crate::bre::BRE_AT_DNA6, 2);
            r.for_each_leaf(&mut |block| {
                for (c, l) in crate::rle::decode_runs(block) {
                    w.write_run(c as i64, l);
                }
            });
            let bytes = w.close();
            log::out_write(&bytes);
        }
    }
    0
}
