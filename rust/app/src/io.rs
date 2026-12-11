//! io.c + kseq.h: nt6 conversion, revcomp, gz-transparent FASTX/LINE readers,
//! .sid sidecar reader. KStream/KSeq logic ported literally from kseq.h.

use std::io::{self, Read};

use crate::log;

pub const NT6_TABLE: [u8; 128] = {
    let mut t = [5u8; 128];
    t[0] = 0;
    t[1] = 1;
    t[2] = 2;
    t[3] = 3;
    t[4] = 4;
    t[5] = 5;
    t[b'A' as usize] = 1;
    t[b'C' as usize] = 2;
    t[b'G' as usize] = 3;
    t[b'T' as usize] = 4;
    t[b'a' as usize] = 1;
    t[b'c' as usize] = 2;
    t[b'g' as usize] = 3;
    t[b't' as usize] = 4;
    t
};

pub fn nt6_of(b: u8) -> u8 {
    if b < 128 {
        NT6_TABLE[b as usize]
    } else {
        5
    }
}

pub fn char2nt6(s: &mut [u8]) {
    for x in s.iter_mut() {
        *x = nt6_of(*x);
    }
}

pub fn comp6(c: i32) -> i32 {
    if (1..=4).contains(&c) {
        5 - c
    } else {
        c
    }
}

pub fn revcomp6(s: &mut [u8]) {
    let l = s.len();
    let mut i = 0usize;
    while i < l / 2 {
        let tmp = s[l - 1 - i] as i32;
        let tmp = comp6(tmp);
        s[l - 1 - i] = comp6(s[i] as i32) as u8;
        s[i] = tmp as u8;
        i += 1;
    }
    if l % 2 == 1 {
        s[i] = comp6(s[i] as i32) as u8;
    }
}

fn reverse_seg(s: &mut [u8]) {
    s.reverse();
}

pub fn reverse_all(seq: &mut [u8]) {
    let mut i = 0usize;
    for j in 0..seq.len() {
        if seq[j] == 0 {
            if j > i {
                reverse_seg(&mut seq[i..j]);
            }
            i = j + 1;
        }
    }
}

// ---------------- gz-transparent raw reader ----------------

pub fn open_gz_raw(path: &[u8]) -> Option<Box<dyn Read + Send>> {
    use std::os::unix::ffi::OsStrExt;
    let mut raw: Box<dyn Read + Send> = if path == b"-" {
        Box::new(io::stdin())
    } else {
        let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
        match std::fs::File::open(p) {
            Ok(f) => Box::new(f),
            Err(_) => return None,
        }
    };
    // peek 2 bytes for gzip magic
    let mut head = [0u8; 2];
    let mut n = 0usize;
    while n < 2 {
        match raw.read(&mut head[n..2]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(_) => break,
        }
    }
    let chained = io::Cursor::new(head[..n].to_vec()).chain(raw);
    if n == 2 && head == [0x1f, 0x8b] {
        Some(Box::new(flate2::read::MultiGzDecoder::new(chained)))
    } else {
        Some(Box::new(chained))
    }
}

// ---------------- kstream ----------------

pub const KS_SEP_SPACE: u8 = 0;
// pub const KS_SEP_TAB: u8 = 1;
pub const KS_SEP_LINE: u8 = 2;

pub struct KStream {
    begin: usize,
    end: usize,
    is_eof: bool,
    buf: Vec<u8>,
    reader: Box<dyn Read + Send>,
}

impl KStream {
    pub fn new(reader: Box<dyn Read + Send>) -> Self {
        KStream {
            begin: 0,
            end: 0,
            is_eof: false,
            buf: vec![0u8; 16384],
            reader,
        }
    }

    fn fill(&mut self) {
        // fill buffer as much as possible (zlib-like); short result only at EOF
        let mut filled = 0usize;
        while filled < self.buf.len() {
            match self.reader.read(&mut self.buf[filled..]) {
                Ok(0) => break,
                Ok(k) => filled += k,
                Err(_) => break,
            }
        }
        self.end = filled;
        if filled < self.buf.len() {
            self.is_eof = true;
        }
    }

    pub fn getc(&mut self) -> i32 {
        if self.is_eof && self.begin >= self.end {
            return -1;
        }
        if self.begin >= self.end {
            self.begin = 0;
            self.fill();
            if self.end == 0 {
                return -1;
            }
        }
        let c = self.buf[self.begin];
        self.begin += 1;
        c as i32
    }

    pub fn getuntil(&mut self, delim: u8, s: &mut Vec<u8>, dret: &mut i32) -> i64 {
        self.getuntil2(delim, s, dret, false)
    }

    pub fn getuntil2(&mut self, delim: u8, s: &mut Vec<u8>, dret: &mut i32, append: bool) -> i64 {
        *dret = 0;
        if !append {
            s.clear();
        }
        if self.begin >= self.end && self.is_eof {
            return -1;
        }
        loop {
            if self.begin >= self.end {
                if !self.is_eof {
                    self.begin = 0;
                    self.fill();
                    if self.end == 0 {
                        break;
                    }
                } else {
                    break;
                }
            }
            let mut i = self.begin;
            if delim == KS_SEP_LINE {
                while i < self.end && self.buf[i] != b'\n' {
                    i += 1;
                }
            } else if delim == KS_SEP_SPACE {
                while i < self.end
                    && !matches!(self.buf[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
                {
                    i += 1;
                }
            } else {
                while i < self.end && self.buf[i] != delim {
                    i += 1;
                }
            }
            let seg: Vec<u8> = self.buf[self.begin..i].to_vec();
            s.extend_from_slice(&seg);
            self.begin = i + 1;
            if i < self.end {
                *dret = self.buf[i] as i32;
                break;
            }
        }
        if delim == KS_SEP_LINE && s.len() > 1 && s[s.len() - 1] == b'\r' {
            s.pop();
        }
        s.len() as i64
    }
}

// ---------------- kseq ----------------

pub struct KSeq {
    pub f: KStream,
    pub name: Vec<u8>,
    pub comment: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    last_char: i32,
}

impl KSeq {
    pub fn new(reader: Box<dyn Read + Send>) -> Self {
        KSeq {
            f: KStream::new(reader),
            name: Vec::new(),
            comment: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            last_char: 0,
        }
    }

    pub fn read(&mut self) -> i32 {
        let mut c: i32;
        if self.last_char == 0 {
            loop {
                c = self.f.getc();
                if c == -1 {
                    return -1;
                }
                if c == b'>' as i32 || c == b'@' as i32 {
                    break;
                }
            }
            self.last_char = c;
        }
        self.comment.clear();
        self.seq.clear();
        self.qual.clear();
        let mut dret: i32 = 0;
        if self.f.getuntil(KS_SEP_SPACE, &mut self.name, &mut dret) < 0 {
            return -1;
        }
        if dret != b'\n' as i32 {
            let mut dr = 0;
            self.f.getuntil(KS_SEP_LINE, &mut self.comment, &mut dr);
        }
        loop {
            c = self.f.getc();
            if c == -1 || c == b'>' as i32 || c == b'+' as i32 || c == b'@' as i32 {
                break;
            }
            if c == b'\n' as i32 {
                continue;
            }
            self.seq.push(c as u8);
            let mut dr = 0;
            self.f.getuntil2(KS_SEP_LINE, &mut self.seq, &mut dr, true);
        }
        if c == b'>' as i32 || c == b'@' as i32 {
            self.last_char = c;
        }
        if c != b'+' as i32 {
            return self.seq.len() as i32;
        }
        loop {
            c = self.f.getc();
            if c == -1 || c == b'\n' as i32 {
                break;
            }
        }
        if c == -1 {
            return -2;
        }
        loop {
            let mut dr = 0;
            let r = self.f.getuntil2(KS_SEP_LINE, &mut self.qual, &mut dr, true);
            if !(r >= 0 && (self.qual.len() as i64) < (self.seq.len() as i64)) {
                break;
            }
        }
        self.last_char = 0;
        if self.seq.len() != self.qual.len() {
            return -2;
        }
        self.seq.len() as i32
    }
}

// ---------------- seqio ----------------

pub enum SeqIo {
    Line(KStream, Vec<u8>),
    Fasta(KSeq),
}

pub fn seq_open(path: &[u8], is_line: bool) -> Option<SeqIo> {
    let raw = open_gz_raw(path)?;
    if is_line {
        Some(SeqIo::Line(KStream::new(raw), Vec::new()))
    } else {
        Some(SeqIo::Fasta(KSeq::new(raw)))
    }
}

fn seq_add(seq: &mut Vec<u8>, is_for: bool, is_rev: bool, s: &mut [u8]) -> i64 {
    let mut n_added = 0i64;
    char2nt6(s);
    if is_for {
        seq.extend_from_slice(s);
        seq.push(0);
        n_added += 1;
    }
    if is_rev {
        revcomp6(s);
        seq.extend_from_slice(s);
        seq.push(0);
        n_added += 1;
    }
    n_added
}

impl SeqIo {
    /// Bulk read: appends batches to `seq` (cleared first), returns n_seq added (records x strands).
    pub fn read_bulk(
        &mut self,
        seq: &mut Vec<u8>,
        max_len: i64,
        is_for: bool,
        is_rev: bool,
    ) -> i64 {
        if !is_for && !is_rev {
            log::assert_fail("io.c:108: rb3_seq_read: Assertion `is_for || is_rev'");
        }
        let mut n_seq: i64 = 0;
        seq.clear();
        match self {
            SeqIo::Line(ks, line_buf) => loop {
                let mut dret = 0;
                let ret = ks.getuntil(KS_SEP_LINE, line_buf, &mut dret);
                if ret < 0 {
                    break;
                }
                let mut rec = line_buf.clone();
                n_seq += seq_add(seq, is_for, is_rev, &mut rec);
                if max_len > 0 && (seq.len() as i64) > max_len {
                    break;
                }
            },
            SeqIo::Fasta(fx) => {
                let mut ret: i32;
                loop {
                    ret = fx.read();
                    if ret < 0 {
                        break;
                    }
                    let mut rec = fx.seq.clone();
                    n_seq += seq_add(seq, is_for, is_rev, &mut rec);
                    if max_len > 0 && (seq.len() as i64) > max_len {
                        break;
                    }
                }
                if ret < -1 && log::VERBOSE >= 1 {
                    log::elog(format!("ERROR: FASTX parsing error (code {})\n", ret).as_bytes());
                }
            }
        }
        n_seq
    }

    /// Single-record read: returns (raw_seq, name) ; name None in LINE mode.
    pub fn read1(&mut self) -> Option<(Vec<u8>, Option<Vec<u8>>)> {
        match self {
            SeqIo::Line(ks, line_buf) => {
                let mut dret = 0;
                let ret = ks.getuntil(KS_SEP_LINE, line_buf, &mut dret);
                if ret < 0 {
                    None
                } else {
                    Some((line_buf.clone(), None))
                }
            }
            SeqIo::Fasta(fx) => {
                let ret = fx.read();
                if ret < 0 {
                    None
                } else {
                    Some((fx.seq.clone(), Some(fx.name.clone())))
                }
            }
        }
    }
}

// ---------------- .sid sidecar ----------------

pub struct Sid {
    pub n_seq: i64,
    pub name: Vec<Vec<u8>>,
    pub len: Vec<i32>,
}

pub fn sid_read(path: &[u8]) -> Option<Sid> {
    let raw = open_gz_raw(path)?;
    let mut ks = KStream::new(raw);
    let mut sl = Sid {
        n_seq: 0,
        name: Vec::new(),
        len: Vec::new(),
    };
    let mut s: Vec<u8> = Vec::new();
    loop {
        let mut dret = 0;
        let l = ks.getuntil(KS_SEP_LINE, &mut s, &mut dret);
        if l < 0 {
            break;
        }
        // parse first two fields split by space/tab
        let mut name: Vec<u8> = Vec::new();
        let mut len: i64 = -1;
        let mut i = 0i32;
        let mut q = 0usize;
        let mut p = 0usize;
        loop {
            let c: u8 = if p < s.len() { s[p] } else { 0 };
            if p >= s.len() || c == b' ' || c == b'\t' {
                let field = &s[q..p.min(s.len())];
                if i == 0 {
                    name = field.to_vec();
                } else if i == 1 {
                    len = log::c_atol(field);
                }
                i += 1;
                q = p + 1;
                if c == 0 || i == 2 {
                    break;
                }
            }
            p += 1;
        }
        if i == 2 && len > 0 {
            if len > i32::MAX as i64 {
                log::assert_fail("io.c:193: rb3_sid_read: Assertion `len <= INT32_MAX'");
            }
            sl.name.push(name);
            sl.len.push(len as i32);
            sl.n_seq += 1;
        }
    }
    Some(sl)
}
