//! bre.c: BRE run-record format (writer used by build -e, reader for BRE inputs to FMD restore).

pub const BRE_AT_DNA6: u8 = 2;

pub struct BreWriter {
    pub b_per_sym: u8,
    pub b_per_run: u8,
    pub atype: u8,
    pub mtype: u8,
    pub asize: i64,
    pub l_aux: i64,
    buf: Vec<u8>,
    c: i64,
    l: i64,
    n_rec: i64,
    n_sym: i64,
    n_run: i64,
}

fn write_uint(buf: &mut Vec<u8>, n: u8, x: u64) {
    for i in 0..n {
        buf.push(((x >> (8 * i as u32)) & 0xff) as u8);
    }
}

impl BreWriter {
    pub fn new(atype: u8, b_per_run: u8) -> BreWriter {
        let asize = match atype {
            1 => 128,
            2 => 6,
            3 => 16,
            _ => 256,
        };
        let mut w = BreWriter {
            b_per_sym: 1,
            b_per_run,
            atype,
            mtype: 0,
            asize,
            l_aux: 0,
            buf: Vec::new(),
            c: -1,
            l: 0,
            n_rec: 0,
            n_sym: 0,
            n_run: 0,
        };
        w.buf.extend_from_slice(b"BRE\x01");
        w.buf.push(w.b_per_sym);
        w.buf.push(w.b_per_run);
        w.buf.push(w.atype);
        w.buf.push(w.mtype);
        write_uint(&mut w.buf, 8, w.asize as u64);
        write_uint(&mut w.buf, 8, w.l_aux as u64);
        w
    }

    pub fn write_run(&mut self, c: i64, l: i64) {
        if self.c == c {
            self.l += l;
        } else {
            let mut rest = self.l;
            let max: i64 = (1i64 << (8 * self.b_per_run as u32)) - 1;
            while rest > 0 {
                let len = rest.min(max);
                write_uint(&mut self.buf, self.b_per_sym, self.c as u64);
                write_uint(&mut self.buf, self.b_per_run, len as u64);
                self.n_rec += 1;
                self.n_sym += len;
                rest -= len;
            }
            self.c = c;
            self.l = l;
            if l > 0 {
                self.n_run += 1;
            }
        }
    }

    pub fn close(mut self) -> Vec<u8> {
        self.write_run(-1, 0);
        write_uint(&mut self.buf, self.b_per_sym, 0);
        write_uint(&mut self.buf, self.b_per_run, 0);
        write_uint(&mut self.buf, 8, self.n_rec as u64);
        write_uint(&mut self.buf, 8, self.n_sym as u64);
        write_uint(&mut self.buf, 8, self.n_run as u64);
        self.buf
    }
}

pub struct BreReader<'a> {
    data: &'a [u8],
    pos: usize,
    pub b_per_sym: u8,
    pub b_per_run: u8,
    pub asize: i64,
    c: i64,
    l: i64,
    n_rec: i64,
    n_sym: i64,
    n_run: i64,
    error: i32,
    read_eof: bool,
}

impl<'a> BreReader<'a> {
    fn read_uint(&mut self, n: u8) -> i64 {
        if self.pos + n as usize > self.data.len() {
            self.pos = self.data.len();
            return -1;
        }
        let mut x: u64 = 0;
        for i in 0..n as usize {
            x |= (self.data[self.pos + i] as u64) << (8 * i);
        }
        self.pos += n as usize;
        x as i64
    }

    fn read_byte(&mut self) -> u8 {
        if self.pos >= self.data.len() {
            return 0;
        }
        let b = self.data[self.pos];
        self.pos += 1;
        b
    }

    /// Header after the 4 magic bytes already consumed. None on truncation (C returns NULL handle).
    pub fn open_no_magic(data: &'a [u8], start_pos: usize) -> Option<BreReader<'a>> {
        let mut r = BreReader {
            data,
            pos: start_pos,
            b_per_sym: 0,
            b_per_run: 0,
            asize: 0,
            c: -1,
            l: 0,
            n_rec: 0,
            n_sym: 0,
            n_run: 0,
            error: 0,
            read_eof: false,
        };
        r.b_per_sym = r.read_byte();
        r.b_per_run = r.read_byte();
        let _atype = r.read_byte();
        let _mtype = r.read_byte();
        r.asize = r.read_uint(8);
        let l_aux = r.read_uint(8);
        if l_aux < 0 {
            return None;
        }
        if l_aux > 0 {
            if r.pos + l_aux as usize > data.len() {
                if crate::log::VERBOSE >= 1 {
                    crate::log::elog(b"[bre_hdr_read_no_magic] failed to read the auxliary data\n");
                }
                return None;
            }
            r.pos += l_aux as usize;
        }
        Some(r)
    }

    fn ftr_check(&mut self) {
        let n_rec = self.read_uint(8);
        let n_sym = self.read_uint(8);
        let n_run = self.read_uint(8);
        if self.n_rec != n_rec || self.n_sym != n_sym || self.n_run != n_run {
            crate::log::elog(
                format!(
                    "n_rec={}, n_sym={}, n_run={}\n",
                    self.n_rec, self.n_sym, self.n_run
                )
                .as_bytes(),
            );
            if crate::log::VERBOSE >= 1 {
                crate::log::elog(b"[bre_ftr_check] inconsistent counts in the footer\n");
            }
            self.error = -2;
        }
    }

    /// bre_read: returns (length, symbol). length<=0 at end/error; symbol valid when length>0.
    pub fn read(&mut self) -> (i64, i64) {
        if self.error < 0 || self.read_eof {
            return (-1, self.c);
        }
        loop {
            if self.pos < self.data.len() {
                let c = self.read_uint(self.b_per_sym);
                let l = self.read_uint(self.b_per_run);
                if c < 0 || l < 0 {
                    if crate::log::VERBOSE >= 1 {
                        crate::log::elog(
                            format!("[bre_read] failed to read record {}\n", self.n_rec).as_bytes(),
                        );
                    }
                    self.error = -1;
                    let ret = self.l;
                    let out_c = self.c;
                    self.c = -1;
                    self.l = 0;
                    return (ret, out_c);
                }
                if c == 0 && l == 0 {
                    self.n_run += 1;
                    self.read_eof = true;
                    self.ftr_check();
                    let ret = self.l;
                    let out_c = self.c;
                    self.c = -1;
                    self.l = 0;
                    return (ret, out_c);
                }
                self.n_rec += 1;
                self.n_sym += l;
                if self.c < 0 {
                    self.c = c;
                    self.l = l;
                } else if c == self.c {
                    self.l += l;
                } else {
                    let ret = self.l;
                    let out_c = self.c;
                    self.c = c;
                    self.l = l;
                    self.n_run += 1;
                    return (ret, out_c);
                }
            } else {
                let ret = self.l;
                let out_c = self.c;
                self.c = -1;
                self.l = 0;
                return (ret, out_c);
            }
        }
    }
}
