//! misc.c + rb3priv.h: globals, timing, logging, stdout redirection (freopen),
//! C-compatible number parsing (atoi/atol/strtod-based rb3_parse_num).

use std::io::{self, Write};
use std::sync::atomic::{AtomicI32, Ordering};
use std::sync::Mutex;
use std::sync::OnceLock;
use std::time::Instant;

pub const VERBOSE: i32 = 3;
pub static DBG_FLAG: AtomicI32 = AtomicI32::new(0);

pub const DBG_DAWG: i32 = 0x1;
pub const DBG_SW: i32 = 0x2;
pub const DBG_QNAME: i32 = 0x4;
pub const DBG_BT: i32 = 0x8;

pub fn dbg_flag() -> i32 {
    DBG_FLAG.load(Ordering::Relaxed)
}
pub fn dbg_set(bit: i32) {
    DBG_FLAG.fetch_or(bit, Ordering::Relaxed);
}

static START: OnceLock<Instant> = OnceLock::new();

pub fn init() {
    let _ = START.set(Instant::now());
    let _ = realtime();
}

pub fn realtime() -> f64 {
    START.get_or_init(Instant::now).elapsed().as_secs_f64()
}

pub fn cputime() -> f64 {
    // /proc/self/stat: utime+stime in clock ticks (USER_HZ=100 on Linux).
    let Ok(stat) = std::fs::read_to_string("/proc/self/stat") else {
        return 0.0;
    };
    let Some(close) = stat.rfind(')') else {
        return 0.0;
    };
    let fields: Vec<&str> = stat[close + 2..].split_whitespace().collect();
    // fields[0]=state(field3); utime=field14 -> idx 11, stime=field15 -> idx 12
    let ut: f64 = fields.get(11).and_then(|v| v.parse().ok()).unwrap_or(0.0);
    let st: f64 = fields.get(12).and_then(|v| v.parse().ok()).unwrap_or(0.0);
    (ut + st) / 100.0
}

pub fn peakrss() -> i64 {
    // VmHWM (peak RSS, kB) from /proc/self/status; 0 if unavailable.
    let Ok(status) = std::fs::read_to_string("/proc/self/status") else {
        return 0;
    };
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb: i64 = rest
                .split_whitespace()
                .next()
                .and_then(|v| v.parse().ok())
                .unwrap_or(0);
            return kb * 1024;
        }
    }
    0
}

/// MemAvailable from /proc/meminfo in bytes (0 if unavailable). Linux only;
/// 0 elsewhere (callers must treat 0 as "unknown", not "no memory").
pub fn mem_available_bytes() -> u64 {
    let Ok(meminfo) = std::fs::read_to_string("/proc/meminfo") else {
        return 0;
    };
    for line in meminfo.lines() {
        if let Some(rest) = line.strip_prefix("MemAvailable:") {
            let kb: u64 = rest
                .split_whitespace()
                .next()
                .and_then(|v| v.parse().ok())
                .unwrap_or(0);
            return kb * 1024;
        }
    }
    0
}

pub fn percent_cpu() -> f64 {
    (cputime() + 1e-6) / (realtime() + 1e-6)
}

/// `[M::<func>::<realtime:%.3f>*<percent_cpu:%.2f>] <msg>` to stderr (verbose>=3 gate handled by caller sites in C;
/// here msg is the already-formatted remainder after the prefix).
pub fn mlog(func: &str, msg: &[u8]) {
    if VERBOSE < 3 {
        return;
    }
    let mut line = Vec::with_capacity(msg.len() + 40);
    line.extend_from_slice(
        format!("[M::{}::{:.3}*{:.2}] ", func, realtime(), percent_cpu()).as_bytes(),
    );
    line.extend_from_slice(msg);
    line.push(b'\n');
    let _ = io::stderr().write_all(&line);
}

pub fn elog(msg: &[u8]) {
    let _ = io::stderr().write_all(msg);
}

/// Emulate a C crash (segfault) at unchecked-NULL deref sites: stdout buffer
/// is discarded (not flushed), matching C stdio behaviour on signal death.
pub fn crash_segv() -> ! {
    // Faulting volatile load through a null pointer -> SIGSEGV, exactly as
    // the C NULL dereference this emulates (no FFI involved).
    unsafe {
        let v = std::ptr::null::<u8>().read_volatile();
        std::hint::black_box(v);
    }
    std::process::abort();
}

/// Emulate a glibc assert() failure: print
/// "<prog>: <file>:<line>: <func>: Assertion `<expr>' failed." then abort (SIGABRT).
pub fn assert_fail(loc: &str) -> ! {
    let argv0 = std::env::args_os().next().unwrap_or_default();
    use std::os::unix::ffi::OsStrExt;
    let bytes = argv0.as_os_str().as_bytes();
    let prog = match bytes.iter().rposition(|&b| b == b'/') {
        Some(i) => &bytes[i + 1..],
        None => bytes,
    };
    let mut msg = prog.to_vec();
    msg.extend_from_slice(b": ");
    msg.extend_from_slice(loc.as_bytes());
    msg.extend_from_slice(b" failed.\n");
    let _ = io::stderr().write_all(&msg);
    let _ = io::stderr().flush();
    std::process::abort();
}

/// Emulate a C assert() failure (abort).
pub fn crash_abort() -> ! {
    let _ = io::stderr().flush();
    std::process::abort();
}

// ---------------- stdout sink (freopen semantics) ----------------

enum Sink {
    Stdout(io::BufWriter<io::Stdout>),
    File(io::BufWriter<std::fs::File>),
    Null,
}

impl Write for Sink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Sink::Stdout(w) => w.write(buf),
            Sink::File(w) => w.write(buf),
            Sink::Null => Ok(buf.len()),
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        match self {
            Sink::Stdout(w) => w.flush(),
            Sink::File(w) => w.flush(),
            Sink::Null => Ok(()),
        }
    }
}

static SINK: Mutex<Option<Sink>> = Mutex::new(None);

fn with_sink<R>(f: impl FnOnce(&mut Sink) -> R) -> R {
    let mut g = SINK.lock().unwrap();
    if g.is_none() {
        *g = Some(Sink::Stdout(io::BufWriter::with_capacity(
            65536,
            io::stdout(),
        )));
    }
    f(g.as_mut().unwrap())
}

/// freopen(path, "wb", stdout) during option parsing. On failure C leaves
/// stdout closed: subsequent writes vanish. We switch to a null sink.
pub fn redirect_stdout(path: &[u8]) {
    use std::os::unix::ffi::OsStrExt;
    let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
    // Flush current sink first (freopen closes the old stream, flushing it).
    flush_stdout();
    let res = std::fs::File::create(p);
    with_sink(|s| {
        *s = match res {
            Ok(f) => Sink::File(io::BufWriter::with_capacity(65536, f)),
            Err(_) => Sink::Null,
        };
    });
}

pub fn out_write(bytes: &[u8]) {
    with_sink(|s| {
        let _ = s.write_all(bytes);
    });
}

pub fn out_write_str(s: &str) {
    out_write(s.as_bytes());
}

/// Stream a large output through the sink without materializing it
/// (ADR-070: avoids whole-file Vec copies at the end of build).
pub fn out_stream<F: FnOnce(&mut dyn std::io::Write)>(f: F) {
    with_sink(|s| f(s));
}

pub fn flush_stdout() {
    with_sink(|s| {
        let _ = s.flush();
    });
}

// ---------------- C number parsing ----------------

pub fn c_isspace(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

pub fn c_atoi(s: &[u8]) -> i32 {
    let mut i = 0usize;
    while i < s.len() && c_isspace(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'-' || s[i] == b'+') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut v: i32 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add((s[i] - b'0') as i32);
        i += 1;
    }
    if neg {
        v = v.wrapping_neg();
    }
    v
}

pub fn c_atol(s: &[u8]) -> i64 {
    let mut i = 0usize;
    while i < s.len() && c_isspace(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'-' || s[i] == b'+') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut v: i64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add((s[i] - b'0') as i64);
        i += 1;
    }
    if neg {
        v = v.wrapping_neg();
    }
    v
}

/// rb3_parse_num: strtod then suffix G/g x1e9, M/m x1e6, K/k x1e3; (x+.499) truncated.
pub fn parse_num(s: &[u8]) -> i64 {
    // C strtod prefix parse.
    let mut i = 0usize;
    while i < s.len() && c_isspace(s[i]) {
        i += 1;
    }
    let start = i;
    if i < s.len() && (s[i] == b'-' || s[i] == b'+') {
        i += 1;
    }
    // inf/nan words
    let rest_lower: Vec<u8> = s[i..].iter().map(|b| b.to_ascii_lowercase()).collect();
    let (x, adv) = if rest_lower.starts_with(b"infinity") || rest_lower.starts_with(b"inf") {
        (
            f64::INFINITY,
            if rest_lower.starts_with(b"infinity") {
                8
            } else {
                3
            },
        )
    } else if rest_lower.starts_with(b"nan") {
        (f64::NAN, 3)
    } else {
        // decimal float prefix
        let mut j = i;
        let mut seen_digit = false;
        while j < s.len() && s[j].is_ascii_digit() {
            j += 1;
            seen_digit = true;
        }
        if j < s.len() && s[j] == b'.' {
            j += 1;
            while j < s.len() && s[j].is_ascii_digit() {
                seen_digit = true;
                j += 1;
            }
        }
        if seen_digit {
            // exponent only if digits follow
            let mut k = j;
            if k < s.len() && (s[k] == b'e' || s[k] == b'E') {
                let mut m = k + 1;
                if m < s.len() && (s[m] == b'-' || s[m] == b'+') {
                    m += 1;
                }
                if m < s.len() && s[m].is_ascii_digit() {
                    while m < s.len() && s[m].is_ascii_digit() {
                        m += 1;
                    }
                    k = m;
                }
            }
            let txt = std::str::from_utf8(&s[start..k]).unwrap_or("0");
            (txt.parse::<f64>().unwrap_or(0.0), k - i)
        } else {
            (0.0, 0usize)
        }
    };
    let mut x = x;
    if rest_lower.starts_with(b"inf") || rest_lower.starts_with(b"nan") {
        let signed = if s.get(start) == Some(&b'-') { -x } else { x };
        x = signed;
    }
    let pidx = i + adv;
    if pidx < s.len() {
        match s[pidx] {
            b'G' | b'g' => x *= 1e9,
            b'M' | b'm' => x *= 1e6,
            b'K' | b'k' => x *= 1e3,
            _ => {}
        }
    }
    (x + 0.499) as i64
}
