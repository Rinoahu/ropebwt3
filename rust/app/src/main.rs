#![expect(
    clippy::needless_range_loop,
    reason = "indexed loops transliterate C array walks; index arithmetic is the semantics"
)]
#![expect(
    clippy::too_many_arguments,
    reason = "signatures mirror the C functions in fm-index.c/bwa-sw.c"
)]
#![expect(
    clippy::field_reassign_with_default,
    reason = "cells are memset-then-filled exactly like C sw_cell_t"
)]
//! main.c: dispatch, top-level usage, and the misc subcommands
//! (merge/get/suffix/fa2line/fa2kmer/plain2fmd/kount/stat/ssa).
//! Exit-code behaviour replicates C main(): recognised commands exit 0
//! regardless of subcommand return (masked); unknown command exits 1.

mod bre;
mod build;
mod bwa_sw_legacy;
mod dawg;
mod fm_index;
mod io;
mod ketopt;
mod khash;
mod ksort;
mod ksw2;
mod log;
mod minidp;
mod mrope;
mod rld0;
mod rle;
mod rope;
mod sais;
mod search;
mod ssa;
mod wfa;

use std::io::{Read, Write};

use fm_index::{enc_fmd2fmr, merge_fmi, Fmi};
use ketopt::Ketopt;
use mrope::MRope;
use rld0::{RldEnc, RLD_LSIZE};

const VERSION: &str = "3.10-r285-dirty";

fn usage_top() {
    log::out_write_str(
        "Usage: ropebwt3 <command> <arguments>\n\
         Commands:\n\
         \x20 Search:\n\
         \x20   sw         find local alignment\n\
         \x20   sw2        seed-chain-align with KSW2 DP (minimap2-style)\n\
         \x20   sw3        seed-chain-align with WFA DP\n\
         \x20   sw4        seed-chain-align with WFA2 DP (AVX2)\n\
         \x20   sw2_h      heuristic sw2: ungapped X-drop HSP ranking, DP top-N only\n\
         \x20   sw3_h      heuristic sw3: ungapped X-drop HSP ranking, DP top-N only\n\
         \x20   sw4_h      heuristic sw4: ungapped X-drop HSP ranking, DP top-N only\n\
         \x20   mem        find maximal exact matches\n\
         \x20   hapdiv     haplotype diversity with sliding k-mers\n\
         \x20   suffix     find the longest matching suffix\n\
         \x20 Construction:\n\
         \x20   build      construct a BWT\n\
         \x20   merge      merge BWTs\n\
         \x20   plain2fmd  convert BWT in plain text to FMD\n\
         \x20   ssa        generate sampled suffix array\n\
         \x20 Miscellaneous:\n\
         \x20   get        retrieve the i-th sequence from BWT\n\
         \x20   stat       basic statistics of BWT\n\
         \x20   kount      count (high-occurrence) k-mers\n\
         \x20   fa2line    convert FASTX to lines\n\
         \x20   fa2kmer    extract k-mers from FASTX\n\
         \x20   version    print the version number\n",
    );
}

fn main_merge(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut n_threads: i32 = 1;
    let mut fn_tmp: Option<Vec<u8>> = None;
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"t:o:S:", None);
        if c < 0 {
            break;
        }
        match c as u8 {
            b't' => n_threads = log::c_atoi(o.arg_bytes()),
            b'o' => log::redirect_stdout(o.arg_bytes()),
            b'S' => fn_tmp = Some(o.arg_bytes().to_vec()),
            _ => {}
        }
    }
    if (argc - o.ind) < 2 {
        log::out_write_str("Usage: ropebwt3 merge [options] <base.fmr> <other1.fmr> [...]\n");
        log::out_write_str("Options:\n");
        log::out_write_str(&format!("  -t INT     number of threads [{}]\n", n_threads));
        log::out_write_str("  -o FILE    output FMR to FILE [stdout]\n");
        log::elog(b"  -S FILE    save the current index to FILE after each input file []\n");
        return 1;
    }
    let base = argv[o.ind].clone();
    let r: Option<MRope> = match Fmi::restore(&base, false) {
        Some(fmi) => Some(match fmi.kind {
            fm_index::FmiKind::Fmd(e) => enc_fmd2fmr(&e, 0, 0),
            fm_index::FmiKind::Fmr(mr) => mr,
        }),
        None => None,
    };
    if r.is_none() {
        if log::VERBOSE >= 1 {
            let mut msg = b"ERROR: failed to load FMR file '".to_vec();
            msg.extend_from_slice(&base);
            msg.extend_from_slice(b"'\n");
            log::elog(&msg);
        }
        return 1;
    }
    let mut r = r.unwrap();
    for i in (o.ind + 1)..argc {
        let path = argv[i].clone();
        let fb = match Fmi::restore(&path, false) {
            Some(fb) => fb,
            None => {
                if log::VERBOSE >= 1 {
                    let mut msg = b"ERROR: failed to load FMR/FMD file '".to_vec();
                    msg.extend_from_slice(&path);
                    msg.extend_from_slice(b"'\n");
                    log::elog(&msg);
                }
                break;
            }
        };
        merge_fmi(&mut r, &fb, n_threads);
        if let Some(tmp) = &fn_tmp {
            use std::os::unix::ffi::OsStrExt;
            let p = std::path::Path::new(std::ffi::OsStr::from_bytes(tmp));
            match std::fs::File::create(p) {
                Ok(mut f) => {
                    let mut bytes = Vec::new();
                    r.dump(&mut bytes);
                    let _ = f.write_all(&bytes);
                }
                Err(_) => log::crash_segv(),
            }
            if log::VERBOSE >= 3 {
                let mut msg = b"saved the current index to '".to_vec();
                msg.extend_from_slice(tmp);
                msg.extend_from_slice(b"'");
                log::mlog("main_merge", &msg);
            }
        }
    }
    let mut bytes = Vec::new();
    r.dump(&mut bytes);
    log::out_write(&bytes);
    0
}

fn main_get(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"", None);
        if c < 0 {
            break;
        }
    }
    if (argc - o.ind) < 2 {
        log::out_write_str("Usage: ropebwt3 get <idx.fmr> <int> [...]\n");
        return 0;
    }
    let fmi = match Fmi::restore(&argv[o.ind].clone(), false) {
        Some(f) => f,
        None => {
            if log::VERBOSE >= 1 {
                let mut msg = b"ERROR: failed to load index file '".to_vec();
                msg.extend_from_slice(&argv[o.ind]);
                msg.extend_from_slice(b"'\n");
                log::elog(&msg);
            }
            return 1;
        }
    };
    let mut s: Vec<u8> = Vec::new();
    for i in (o.ind + 1)..argc {
        let k = log::c_atol(&argv[i]);
        let r = fmi.retrieve(k, &mut s);
        if r >= 0 {
            log::out_write(format!(">{} {}\n", k, r).as_bytes());
            log::out_write(&s);
            log::out_write(b"\n");
        }
    }
    0
}

fn main_suffix(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut is_line = false;
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"L", None);
        if c < 0 {
            break;
        }
        if c as u8 == b'L' {
            is_line = true;
        }
    }
    if (argc - o.ind) < 2 {
        log::out_write_str("Usage: ropebwt3 suffix [options] <idx.fmr> <seq.fa> [...]\n");
        log::elog(b"Options:\n");
        log::elog(b"  -L        one sequence per line in the input\n");
        return 0;
    }
    let fmi = match Fmi::restore(&argv[o.ind].clone(), false) {
        Some(f) => f,
        None => {
            if log::VERBOSE >= 1 {
                let mut msg = b"ERROR: failed to load index file '".to_vec();
                msg.extend_from_slice(&argv[o.ind]);
                msg.extend_from_slice(b"'\n");
                log::elog(&msg);
            }
            return 1;
        }
    };
    let mut rec_num: i64 = 0;
    for j in (o.ind + 1)..argc {
        let mut fp = match io::seq_open(&argv[j].clone(), is_line) {
            Some(f) => f,
            None => log::crash_segv(),
        };
        while let Some((seq, name)) = fp.read1() {
            let len = seq.len() as i64;
            rec_num += 1;
            let mut k: i64 = 0;
            let mut l: i64 = fmi.acc[6];
            let mut last_size: i64 = 0;
            let mut i: i64 = len - 1;
            while i >= 0 {
                let c = io::nt6_of(seq[i as usize]) as usize;
                let size = fmi.extend1(&mut k, &mut l, c);
                if size == 0 {
                    break;
                }
                last_size = size;
                i -= 1;
            }
            let mut out: Vec<u8> = Vec::new();
            match &name {
                Some(n) => out.extend_from_slice(n),
                None => out.extend_from_slice(format!("seq{}", rec_num).as_bytes()),
            }
            out.extend_from_slice(format!("\t{}\t{}\t{}\n", i + 1, len, last_size).as_bytes());
            log::out_write(&out);
        }
    }
    0
}

fn main_fa2line(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut no_rev = false;
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"R", None);
        if c < 0 {
            break;
        }
        if c as u8 == b'R' {
            no_rev = true;
        }
    }
    if (argc - o.ind) < 1 {
        log::out_write_str("Usage: ropebwt3 fa2line [options] <seq.fa> [...]\n");
        log::elog(b"Options:\n");
        log::elog(b"  -R        no reverse strand\n");
        return 0;
    }
    for j in o.ind..argc {
        let mut fp = match io::seq_open(&argv[j].clone(), false) {
            Some(f) => f,
            None => log::crash_segv(),
        };
        while let Some((seq, _name)) = fp.read1() {
            let mut codes = seq.clone();
            io::char2nt6(&mut codes);
            let line1: Vec<u8> = codes.iter().map(|&b| b"\nACGTX"[b as usize]).collect();
            log::out_write(&line1);
            log::out_write(b"\n");
            if !no_rev {
                let mut codes2 = line1.clone();
                io::char2nt6(&mut codes2);
                io::revcomp6(&mut codes2);
                let line2: Vec<u8> = codes2.iter().map(|&b| b"\nACGTX"[b as usize]).collect();
                log::out_write(&line2);
                log::out_write(b"\n");
            }
        }
    }
    0
}

fn main_fa2kmer(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut kmer: i64 = 151;
    let mut step: i64 = 50;
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"k:w:", None);
        if c < 0 {
            break;
        }
        match c as u8 {
            b'k' => kmer = log::c_atoi(o.arg_bytes()) as i64,
            b'w' => step = log::c_atoi(o.arg_bytes()) as i64,
            _ => {
                log::elog(b"ERROR: unknown option\n");
                return 1;
            }
        }
    }
    if (argc - o.ind) < 1 {
        log::out_write_str("Usage: ropebwt3 fa2kmer [options] <seq.fa> [...]\n");
        log::elog(b"Options:\n");
        log::elog(format!("  -k INT      k-mer size [{}]\n", kmer).as_bytes());
        log::elog(format!("  -w INT      step size [{}]\n", step).as_bytes());
        return 0;
    }
    let step_eff = step.max(1);
    for j in o.ind..argc {
        let mut fp = match io::seq_open(&argv[j].clone(), false) {
            Some(f) => f,
            None => log::crash_segv(),
        };
        while let Some((seq, name)) = fp.read1() {
            let len = seq.len() as i64;
            let name = name.unwrap_or_default();
            let mut i: i64 = 0;
            loop {
                let en = if i + step + kmer > len { len } else { i + kmer };
                let mut out: Vec<u8> = Vec::new();
                out.push(b'>');
                out.extend_from_slice(&name);
                out.extend_from_slice(format!(":{}-{}\n", i + 1, en).as_bytes());
                log::out_write(&out);
                if en > i {
                    log::out_write(&seq[i as usize..en as usize]);
                }
                log::out_write(b"\n");
                if en == len {
                    break;
                }
                i += step_eff;
            }
        }
    }
    0
}

fn main_plain2fmd(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"o:", None);
        if c < 0 {
            break;
        }
        if c as u8 == b'o' {
            log::redirect_stdout(o.arg_bytes());
        }
    }
    if (argc - o.ind) < 1 {
        log::out_write_str("Usage: ropebwt3 plain2fmd [-o output.fmd] <in.txt>\n");
        return 0;
    }
    let mut enc = RldEnc::new(6, 3);
    for j in o.ind..argc {
        let path = argv[j].clone();
        let data: Option<Vec<u8>> = if path == b"-" {
            let mut v = Vec::new();
            let _ = std::io::stdin().read_to_end(&mut v);
            Some(v)
        } else {
            use std::os::unix::ffi::OsStrExt;
            let p = std::path::Path::new(std::ffi::OsStr::from_bytes(&path));
            std::fs::read(p).ok()
        };
        let data = match data {
            Some(d) => d,
            None => continue,
        };
        for &b in &data {
            let c = if b == b'\n' || b == b'$' {
                0
            } else if b >= 128 {
                5
            } else {
                io::NT6_TABLE[b as usize]
            };
            enc.enc(1, c);
        }
    }
    let e = enc.into_rld();
    log::out_write(&e.dump_bytes());
    let _ = RLD_LSIZE;
    0
}

#[derive(Clone, Copy)]
struct CountPair {
    k: i64,
    l: i64,
    d: i32,
    c: i32,
}

fn main_kount(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut depth: i32 = 51;
    let mut min_occ: i64 = 100;
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"k:m:", None);
        if c < 0 {
            break;
        }
        match c as u8 {
            b'k' => depth = log::c_atol(o.arg_bytes()) as i32,
            b'm' => min_occ = log::c_atol(o.arg_bytes()),
            _ => {}
        }
    }
    if o.ind == argc {
        log::elog(b"Usage: ropebwt3 kount [options] <in1.fmd> [in2.fmd [...]]\n");
        log::elog(format!("Options:\n  -k INT       k-mer length [{}]\n", depth).as_bytes());
        log::elog(format!("  -m INT       min k-mer occurrence [{}]\n", min_occ).as_bytes());
        return 1;
    }
    let n = argc - o.ind;
    let mut fmis: Vec<Fmi> = Vec::with_capacity(n);
    let mut stacks: Vec<Vec<CountPair>> = Vec::with_capacity(n);
    for i in 0..n {
        let p = argv[o.ind + i].clone();
        match Fmi::restore(&p, false) {
            Some(f) => {
                let root = CountPair {
                    k: 0,
                    l: f.acc[6],
                    d: 0,
                    c: 0,
                };
                fmis.push(f);
                stacks.push(vec![root]);
            }
            None => {
                if log::VERBOSE >= 1 {
                    let mut msg = b"ERROR: failed to load index '".to_vec();
                    msg.extend_from_slice(&p);
                    msg.extend_from_slice(b"'\n");
                    log::elog(&msg);
                }
                return 1;
            }
        }
    }
    let depth_usize = depth.max(0) as usize;
    let mut str_buf = vec![0u8; depth_usize + 1];
    let mut tops: Vec<CountPair> = vec![
        CountPair {
            k: 0,
            l: 0,
            d: 0,
            c: 0
        };
        n
    ];
    let mut oks: Vec<[i64; 6]> = vec![[0; 6]; n];
    let mut ols: Vec<[i64; 6]> = vec![[0; 6]; n];
    'outer: loop {
        for i in 0..n {
            if stacks[i].is_empty() {
                break 'outer;
            }
            tops[i] = stacks[i].pop().unwrap();
        }
        if tops[0].d > 0 {
            str_buf[(depth - tops[0].d) as usize] = b"$ACGTN"[tops[0].c as usize];
        }
        for i in 0..n {
            fmis[i].rank2a(
                tops[i].k,
                tops[i].l,
                &mut oks[i].clone(),
                &mut ols[i].clone(),
            );
            // rank2a needs &mut arrays: redo with proper borrows
            let (mut ok, mut ol) = (oks[i], ols[i]);
            fmis[i].rank2a(tops[i].k, tops[i].l, &mut ok, &mut ol);
            oks[i] = ok;
            ols[i] = ol;
        }
        for a in 1..=4i32 {
            let mut any = false;
            for i in 0..n {
                if ols[i][a as usize] - oks[i][a as usize] >= min_occ {
                    any = true;
                    break;
                }
            }
            if !any {
                continue;
            }
            str_buf[(depth - tops[0].d - 1) as usize] = b"$ACGTN"[a as usize];
            if tops[0].d != depth - 1 {
                for i in 0..n {
                    stacks[i].push(CountPair {
                        k: fmis[i].acc[a as usize] + oks[i][a as usize],
                        l: fmis[i].acc[a as usize] + ols[i][a as usize],
                        d: tops[i].d + 1,
                        c: a,
                    });
                }
            } else {
                let mut out: Vec<u8> = str_buf[..depth_usize].to_vec();
                for i in 0..n {
                    out.extend_from_slice(
                        format!("\t{}", ols[i][a as usize] - oks[i][a as usize]).as_bytes(),
                    );
                }
                out.push(b'\n');
                // C string stops at embedded NUL; our str_buf has no NULs except possibly unset positions (0)
                // Replicate %s semantics:
                let nul = out.iter().position(|&b| b == 0).unwrap_or(out.len());
                // NOTE: %s stops at first NUL in the k-mer itself (positions before nul include it)
                let mut line = out[..nul].to_vec();
                if line.len() < out.len() {
                    line = out.clone();
                }
                log::out_write(&line);
            }
        }
    }
    0
}

fn main_stat(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"M", None);
        if c < 0 {
            break;
        }
    }
    if argc - o.ind == 0 {
        log::out_write_str("Usage: ropebwt3 stat [-M] <idx.fmd>\n");
        return 0;
    }
    let fmi = match Fmi::restore(&argv[o.ind].clone(), false) {
        Some(f) => f,
        None => {
            if log::VERBOSE >= 1 {
                let mut msg = b"ERROR: failed to load index file '".to_vec();
                msg.extend_from_slice(&argv[o.ind]);
                msg.extend_from_slice(b"'\n");
                log::elog(&msg);
            }
            return 1;
        }
    };
    let acc = fmi.acc;
    let mut out = String::new();
    out.push_str(&format!("{} sequences\n", acc[1]));
    out.push_str(&format!("{} symbols\n", acc[6]));
    out.push_str(&format!("{} runs\n", fmi.get_r()));
    out.push_str(&format!("{} A\n", acc[2] - acc[1]));
    out.push_str(&format!("{} C\n", acc[3] - acc[2]));
    out.push_str(&format!("{} G\n", acc[4] - acc[3]));
    out.push_str(&format!("{} T\n", acc[5] - acc[4]));
    out.push_str(&format!("{} N\n", acc[6] - acc[5]));
    log::out_write(out.as_bytes());
    0
}

fn main_ssa(argv: &mut [Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut n_threads: i32 = 4;
    let mut ssa_shift: i32 = 8;
    let mut fn_out: Option<Vec<u8>> = None;
    let mut o = Ketopt::new();
    loop {
        let c = o.next(argv, b"t:s:o:", None);
        if c < 0 {
            break;
        }
        match c as u8 {
            b't' => n_threads = log::c_atoi(o.arg_bytes()),
            b's' => ssa_shift = log::c_atoi(o.arg_bytes()),
            b'o' => fn_out = Some(o.arg_bytes().to_vec()),
            _ => {}
        }
    }
    if argc == o.ind {
        log::elog(b"Usage: ropebwt3 ssa [options] <in.fmd>\n");
        log::elog(b"Options:\n");
        log::elog(format!("  -t INT     number of threads [{}]\n", n_threads).as_bytes());
        log::elog(
            format!(
                "  -s INT     sample rate one SA per 2**INT bases [{}]\n",
                ssa_shift
            )
            .as_bytes(),
        );
        log::elog(b"  -o FILE    output to file [stdout]\n");
        return 1;
    }
    let fmi = match Fmi::restore(&argv[o.ind].clone(), false) {
        Some(f) => f,
        None => {
            log::elog(b"[E::main_ssa] failed to load the FM-index\n");
            return 1;
        }
    };
    let sa = ssa::gen(&fmi, ssa_shift, n_threads);
    let bytes = sa.dump_bytes();
    match &fn_out {
        None => log::out_write(&bytes),
        Some(p) if p == b"-" => log::out_write(&bytes),
        Some(p) => {
            use std::os::unix::ffi::OsStrExt;
            let path = std::path::Path::new(std::ffi::OsStr::from_bytes(p));
            if let Ok(mut f) = std::fs::File::create(path) {
                let _ = f.write_all(&bytes);
            }
        }
    }
    0
}

fn run_with_argv(argv: &mut [Vec<u8>]) -> i32 {
    if argv.len() == 1 {
        usage_top();
        return 0;
    }
    let cmd = argv[1].clone();
    let mut sub: Vec<Vec<u8>> = argv[1..].to_vec();
    // NOTE: handlers mutate the sub-slice via ketopt permutation; to reflect
    // permutation in the trailer CMD line we pass argv[1..] directly below.
    let ret = match cmd.as_slice() {
        b"search" | b"sw" | b"sw2" | b"sw3" | b"sw4" | b"sw2_h" | b"sw3_h" | b"sw4_h" | b"mem" | b"hapdiv" => {
            search::main_search(&mut argv[1..])
        }
        b"build" => build::main_build(&mut argv[1..]),
        b"merge" => main_merge(&mut argv[1..]),
        b"ssa" => main_ssa(&mut argv[1..]),
        b"stat" => main_stat(&mut argv[1..]),
        b"suffix" => main_suffix(&mut argv[1..]),
        b"get" => main_get(&mut argv[1..]),
        b"kount" => main_kount(&mut argv[1..]),
        b"fa2line" => main_fa2line(&mut argv[1..]),
        b"fa2kmer" => main_fa2kmer(&mut argv[1..]),
        b"plain2fmd" => main_plain2fmd(&mut argv[1..]),
        b"version" => {
            log::out_write_str("3.10-r285-dirty\n");
            log::flush_stdout();
            std::process::exit(0);
        }
        _ => {
            let mut msg = b"ERROR: unknown command '".to_vec();
            msg.extend_from_slice(&cmd);
            msg.extend_from_slice(b"'\n");
            log::elog(&msg);
            return 1;
        }
    };
    let _ = &mut sub;
    ret
}

fn main() {
    log::init();
    let argv: Vec<Vec<u8>> = std::env::args_os()
        .map(|a| {
            use std::os::unix::ffi::OsStrExt;
            a.as_os_str().as_bytes().to_vec()
        })
        .collect();
    let argc = argv.len();
    let mut argv = argv;
    let mut exit_code = 0i32;
    if argc == 1 {
        usage_top();
    } else {
        let ret = run_with_argv(&mut argv);
        // C: unknown command returns 1 directly; all other paths masked to 0.
        let known = matches!(
            argv[1].as_slice(),
            b"search"
                | b"sw"
                | b"sw2"
                | b"sw3"
                | b"sw4"
                | b"sw2_h"
                | b"sw3_h"
                | b"sw4_h"
                | b"mem"
                | b"hapdiv"
                | b"build"
                | b"merge"
                | b"ssa"
                | b"stat"
                | b"suffix"
                | b"get"
                | b"kount"
                | b"fa2line"
                | b"fa2kmer"
                | b"plain2fmd"
                | b"version"
        );
        if !known {
            exit_code = 1;
        } else {
            if log::VERBOSE >= 3 && argc > 2 && ret == 0 {
                let mut t = Vec::new();
                t.extend_from_slice(format!("[M::main] Version: {}\n", VERSION).as_bytes());
                t.extend_from_slice(b"[M::main] CMD:");
                for a in argv.iter() {
                    t.push(b' ');
                    t.extend_from_slice(a);
                }
                t.push(b'\n');
                t.extend_from_slice(
                    format!(
                        "[M::main] Real time: {:.3} sec; CPU: {:.3} sec; Peak RSS: {:.3} GB\n",
                        log::realtime(),
                        log::cputime(),
                        log::peakrss() as f64 / 1024.0 / 1024.0 / 1024.0
                    )
                    .as_bytes(),
                );
                log::elog(&t);
            }
            exit_code = 0;
        }
    }
    log::flush_stdout();
    std::process::exit(exit_code);
}
