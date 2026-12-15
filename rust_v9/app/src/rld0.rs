//! rld0.c/h: FMD (RLD\3) delta-encoded RLE BWT. Encoder is a literal port
//! (canonical bytes); decoder/rank port rld_locate_blk + rank1a/rank2a.

pub const RLD_LSIZE: usize = 1 << 23;

pub fn ilog2_u64(v: u64) -> i32 {
    if v == 0 {
        -1
    } else {
        63 - v.leading_zeros() as i32
    }
}

fn delta_enc1(x: u64) -> (u64, i32) {
    let y = ilog2_u64(x);
    let z = ilog2_u64((y + 1) as u64);
    let width = (z << 1) + 1 + y;
    let code = (x ^ (1u64 << y)) | (((y + 1) as u64) << y);
    (code, width)
}

#[derive(Default)]
pub struct Rld {
    pub asize: usize,
    pub asize1: usize,
    pub abits: i32,
    pub sbits: i32,
    pub ibits: i32,
    pub offset0: [i32; 3],
    pub ssize: usize,
    pub n_chunks: usize,
    pub n_bytes: u64,
    pub words: Vec<u64>,
    pub cnt: Vec<u64>,  // cumulative acc after finish/restore (cnt[0]=0)
    pub mcnt: Vec<u64>, // mcnt[0]=total, mcnt[1..]=marginals
    pub n_frames: u64,
    pub frame: Vec<u64>,
    /// mmap backing store (search -M path); when Some, words are read from
    /// the mapping at mapped_data_start and `words` stays empty.
    pub mapped: Option<memmap2::Mmap>,
    pub mapped_data_start: usize,
    pub mapped_n_words: usize,
}

impl Rld {
    pub fn word(&self, i: usize) -> u64 {
        if let Some(m) = &self.mapped {
            if i >= self.mapped_n_words {
                return 0;
            }
            // SAFETY: i < mapped_n_words; mapping covers the whole file;
            // data_start is 8-aligned ((4+asize)*8), unaligned read anyway.
            return unsafe {
                (m.as_ptr().add(self.mapped_data_start + i * 8) as *const u64).read_unaligned()
            };
        }
        self.words.get(i).copied().unwrap_or(0)
    }
    /// # Safety
    /// Caller must guarantee i < self.words.len(). Restored indexes pad
    /// words with 16 trailing zeros; encoder indexes allocate full chunks.
    /// All call sites pass indices bounded by n_bytes/8 + 16.
    pub unsafe fn word_unchecked(&self, i: usize) -> u64 {
        if let Some(m) = &self.mapped {
            if i >= self.mapped_n_words {
                return 0;
            }
            // SAFETY: in-range index into the mapping (see word()).
            return unsafe {
                (m.as_ptr().add(self.mapped_data_start + i * 8) as *const u64).read_unaligned()
            };
        }
        unsafe { *self.words.get_unchecked(i) }
    }
    pub fn last_blk(&self) -> usize {
        if self.ssize == 0 {
            0
        } else {
            ((self.n_bytes >> 3) as usize) & !(self.ssize - 1)
        }
    }
    pub fn get_stail(&self, shead: usize) -> usize {
        let chunk_off = if RLD_LSIZE == 0 { 0 } else { shead % RLD_LSIZE };
        if chunk_off + self.ssize == RLD_LSIZE {
            shead + self.ssize - 2
        } else {
            shead + self.ssize - 1
        }
    }
    #[inline(always)]
    fn hdr_entry(&self, idx: usize, j: usize) -> u64 {
        let t = (unsafe { self.word_unchecked(idx) } >> 62) as usize;
        match t {
            0 => (unsafe { self.word_unchecked(idx + j / 4) } >> ((j % 4) * 16)) & 0xffff,
            1 => (unsafe { self.word_unchecked(idx + j / 2) } >> ((j % 2) * 32)) & 0xffffffff,
            _ => unsafe { self.word_unchecked(idx + j) },
        }
    }
}

// ---------------- encoder ----------------

pub struct RldEnc {
    pub e: Rld,
    shead: usize,
    p: usize,
    stail: usize,
    r: i64,
    c: i32,
    l: i64,
    finished: bool,
}

impl RldEnc {
    pub fn new(asize: usize, sbits: i32) -> RldEnc {
        let ssize = 1usize << sbits;
        let mut e = Rld::default();
        e.asize = asize;
        e.asize1 = asize + 1;
        e.ssize = ssize;
        e.sbits = sbits;
        e.abits = ilog2_u64(asize as u64) + 1;
        e.offset0 = [
            (e.asize1 * 16).div_ceil(64) as i32,
            (e.asize1 * 32).div_ceil(64) as i32,
            e.asize1 as i32,
        ];
        e.n_chunks = 1;
        e.words = vec![0u64; RLD_LSIZE];
        e.cnt = vec![0u64; asize + 1];
        e.mcnt = vec![0u64; asize + 1];
        let mut enc = RldEnc {
            e,
            shead: 0,
            p: 0,
            stail: 0,
            r: 64,
            c: -1,
            l: 0,
            finished: false,
        };
        enc.itr_init(0);
        enc
    }

    fn itr_init(&mut self, k: usize) {
        self.shead = k;
        self.stail = self.e.get_stail(self.shead);
        let t = (self.e.word(self.shead) >> 62) as usize;
        self.p = self.shead + self.e.offset0[t.min(2)] as usize;
        self.r = 64;
        self.c = -1;
        self.l = 0;
    }

    fn enc_next_block(&mut self) {
        if self.stail % RLD_LSIZE + 2 == RLD_LSIZE {
            self.e.n_chunks += 1;
            let need = self.e.n_chunks * RLD_LSIZE;
            if self.e.words.len() < need {
                self.e.words.resize(need, 0);
            }
            self.shead = (self.e.n_chunks - 1) * RLD_LSIZE;
        } else {
            self.shead += self.e.ssize;
        }
        let delta0 = self.e.cnt[0].wrapping_sub(self.e.mcnt[0]);

        let typ: u64 = if delta0 < 0x4000 {
            for i in 0..=self.e.asize {
                let v = (self.e.cnt[i].wrapping_sub(self.e.mcnt[i]) & 0xffff) << ((i % 4) * 16);
                self.e.words[self.shead + i / 4] |= v;
            }
            0
        } else if delta0 < 0x40000000 {
            for i in 0..=self.e.asize {
                let v = (self.e.cnt[i].wrapping_sub(self.e.mcnt[i]) & 0xffffffff) << ((i % 2) * 32);
                self.e.words[self.shead + i / 2] |= v;
            }
            1
        } else {
            for i in 0..=self.e.asize {
                self.e.words[self.shead + i] = self.e.cnt[i].wrapping_sub(self.e.mcnt[i]);
            }
            2
        };
        self.e.words[self.shead] |= typ << 62;
        self.p = self.shead + self.e.offset0[typ as usize] as usize;
        self.stail = self.e.get_stail(self.shead);
        self.r = 64;
        for i in 0..=self.e.asize {
            self.e.mcnt[i] = self.e.cnt[i];
        }
    }

    fn enc1(&mut self, l: i64, c: u8) {
        let (code, w0) = delta_enc1(l as u64);
        let mut x = (code << self.e.abits) | c as u64;
        let mut w = w0 + self.e.abits;
        if (w as i64) >= self.r && self.p == self.stail {
            self.enc_next_block();
            // x/w unchanged by block switch (C recomputes nothing; rld_enc1's x stays)
            let (code2, w02) = delta_enc1(l as u64);
            x = (code2 << self.e.abits) | c as u64;
            w = w02 + self.e.abits;
        }
        if (w as i64) > self.r {
            w -= self.r as i32;
            self.e.words[self.p] |= x.wrapping_shr((w & 63) as u32);
            self.p += 1;
            self.r = 64 - w as i64;
            self.e.words[self.p] = x.wrapping_shl((self.r & 63) as u32);
        } else {
            self.r -= w as i64;
            self.e.words[self.p] |= x.wrapping_shl((self.r & 63) as u32);
        }
        self.e.cnt[0] += l as u64;
        self.e.cnt[(c + 1) as usize] += l as u64;
    }

    pub fn enc(&mut self, l: i64, c: u8) {
        if l == 0 {
            return;
        }
        if self.c != c as i32 {
            if self.l > 0 {
                let (pl, pc) = (self.l, self.c as u8);
                self.enc1(pl, pc);
            }
            self.l = l;
            self.c = c as i32;
        } else {
            self.l += l;
        }
    }

    pub fn finish(&mut self) {
        if self.finished {
            return;
        }
        self.finished = true;
        if self.l > 0 {
            let (pl, pc) = (self.l, self.c as u8);
            self.enc1(pl, pc);
        }
        self.enc_next_block();
        self.e.n_bytes = (self.p as u64) * 8;
        // convert cnt to cumulative acc
        self.e.cnt[0] = 0;
        for i in 1..=self.e.asize {
            self.e.cnt[i] += self.e.cnt[i - 1];
        }
        self.rank_index();
    }

    fn rank_index(&mut self) {
        let e = &mut self.e;
        let ssize = e.ssize as u64;
        let n_blks = e.n_bytes * 8 / 64 / ssize + 1;
        let last = e.last_blk() as u64;
        e.ibits = ilog2_u64(e.mcnt[0] / n_blks) + 4;
        let ibits = e.ibits;
        e.n_frames = ((e.mcnt[0] + ((1u64 << (ibits & 63)) - 1)) >> (ibits & 63)) + 1;
        e.frame = vec![0u64; (e.n_frames as usize) * e.asize1];
        if e.asize1 == 0 {
            return;
        }
        e.frame[0] = 0;
        let mut cnt = vec![0u64; e.asize];
        let mut i = ssize;
        let mut k: u64 = 1;
        while i <= last {
            let idx = i as usize;
            let t = (e.word(idx) >> 62) as usize;
            for j in 1..=e.asize {
                let v = e.hdr_entry(idx, j);
                cnt[j - 1] += if t == 1 { v & 0x3fffffff } else { v };
            }
            let sum: u64 = cnt.iter().sum();
            while sum >= (k.wrapping_shl((ibits & 63) as u32)) {
                k += 1;
            }
            if k < e.n_frames {
                let x = (k as usize) * e.asize1;
                e.frame[x] = i;
                for j in 0..e.asize {
                    e.frame[x + j + 1] = cnt[j];
                }
            }
            i += ssize;
        }
        debug_assert!(k >= e.n_frames.saturating_sub(1));
        for kk in 1..e.n_frames as usize {
            let x = kk * e.asize1;
            if e.frame[x] == 0 {
                for j in 0..e.asize1 {
                    e.frame[x + j] = e.frame[x - e.asize1 + j];
                }
            }
        }
    }

    pub fn into_rld(mut self) -> Rld {
        self.finish();
        std::mem::take(&mut self.e)
    }
}

// ---------------- decoder ----------------

pub struct Dec<'a> {
    pub e: &'a Rld,
    pub shead: usize,
    pub p: usize,
    pub stail: usize,
    pub r: i64,
}

impl<'a> Dec<'a> {
    pub fn new(e: &'a Rld) -> Dec<'a> {
        let mut d = Dec {
            e,
            shead: 0,
            p: 0,
            stail: 0,
            r: 64,
        };
        d.shead = 0;
        d.stail = e.get_stail(0);
        let t = (unsafe { e.word_unchecked(0) } >> 62) as usize;
        d.p = e.offset0[t.min(2)] as usize;
        d
    }

    fn dec0(&mut self) -> (i64, i32) {
        let e = self.e;
        let r = self.r;
        let mut x: u64 = unsafe { e.word_unchecked(self.p) }.wrapping_shl(((64 - r) & 63) as u32);
        if self.p != self.stail && r != 64 {
            x |= unsafe { e.word_unchecked(self.p + 1) }.wrapping_shr((r & 63) as u32);
        }
        if r == 64 {
            x = unsafe { e.word_unchecked(self.p) };
        }
        let (mut y, mut w): (i64, i64) = if x >> 63 == 0 {
            let ww =
                (0x333333335555779bu64.wrapping_shr((((x >> 59) << 2) & 63) as u32) & 0xf) as i64;
            if ww == 0xb && (x >> 58) == 0 {
                return (0, 0);
            }
            let l = (x.wrapping_shr(((64 - ww) & 63) as u32) as i64).wrapping_sub(1);
            let yy = (x
                .wrapping_shl((ww & 63) as u32)
                .wrapping_shr(((64 - l) & 63) as u32) as i64)
                | (1i64.wrapping_shl((l & 63) as u32));
            (yy, ww + l)
        } else {
            (1, 1)
        };
        let c = (x
            .wrapping_shl((w & 63) as u32)
            .wrapping_shr(((64 - e.abits) & 63) as u32)) as i32;
        w += e.abits as i64;
        if self.r > w {
            self.r -= w;
        } else {
            self.p += 1;
            self.r = 64 + self.r - w;
        }
        let _ = &mut y;
        (y, c)
    }

    #[inline(always)]
    fn dec0_fast(&mut self) -> (i64, i32) {
        // DNA fast path (asize=6, abits=3), no boundary check (C rld_dec0_fast_dna)
        let e = self.e;
        let x: u64 = if self.r == 64 {
            unsafe { e.word_unchecked(self.p) }
        } else {
            unsafe { e.word_unchecked(self.p) }.wrapping_shl(((64 - self.r) & 63) as u32)
                | unsafe { e.word_unchecked(self.p + 1) }.wrapping_shr((self.r & 63) as u32)
        };
        if x >> 63 == 0 {
            let w0 =
                (0x333333335555779bu64.wrapping_shr((((x >> 59) << 2) & 63) as u32) & 0xf) as i64;
            let l = (x.wrapping_shr(((64 - w0) & 63) as u32) as i64).wrapping_sub(1);
            let y = (x
                .wrapping_shl((w0 & 63) as u32)
                .wrapping_shr(((64 - l) & 63) as u32) as i64)
                | (1i64.wrapping_shl((l & 63) as u32));
            let mut w = w0 + l;
            let c = (x.wrapping_shl((w & 63) as u32).wrapping_shr(3)) as i32; // >>61 on high bits: x<<w>>61
            let cc = ((x.wrapping_shl((w & 63) as u32)) >> 61) as i32;
            let _ = c;
            w += 3;
            self.r -= w;
            if self.r <= 0 {
                self.p += 1;
                self.r += 64;
            }
            (y, cc)
        } else {
            let c = ((x.wrapping_shl(1)) >> 61) as i32;
            self.r -= 4;
            if self.r <= 0 {
                self.p += 1;
                self.r += 64;
            }
            (1, c)
        }
    }

    /// rld_dec: next run, or (-1, c) at end.
    pub fn dec(&mut self) -> (i64, i32) {
        let (l, c) = self.dec0();
        if l == 0 || c > self.e.asize as i32 {
            self.shead += self.e.ssize;
            if self.shead == self.e.last_blk() {
                return (-1, c);
            }
            self.stail = self.e.get_stail(self.shead);
            let t = (unsafe { self.e.word_unchecked(self.shead) } >> 62) as usize;
            self.p = self.shead + self.e.offset0[t.min(2)] as usize;
            self.r = 64;
            return self.dec0();
        }
        (l, c)
    }
}

impl Rld {
    /// rld_locate_blk: fills cnt_out (occ before located block), sets state,
    /// *start = symbol index of located block start; returns located block end.
    #[inline(always)]
    fn locate_blk(&self, k: u64, cnt_out: &mut [u64], st: &mut Dec) -> (u64, u64) {
        let ibits = self.ibits.max(0) as u32;
        let base = ((k >> ibits) as usize) * self.asize1;
        let frame_ok = base + 1 + self.asize <= self.frame.len();
        // SAFETY: frame_ok guards the get_unchecked reads below.
        let frame_at = |idx: usize| -> u64 {
            if frame_ok {
                unsafe { *self.frame.get_unchecked(idx) }
            } else {
                self.frame.get(idx).copied().unwrap_or(0)
            }
        };
        let mut q = frame_at(base) as usize;
        let mut sum: u64 = 0;
        for j in 0..self.asize {
            cnt_out[j] = frame_at(base + 1 + j);
            sum += cnt_out[j];
        }
        let mut p_block = q;
        let cval;
        loop {
            q += self.ssize;
            // SAFETY: in-range index into the encoded words (same invariant
            // as the word_unchecked uses elsewhere in this file).
            let w0 = unsafe { self.word_unchecked(q) };
            let t = (w0 >> 62) as usize;
            let c = match t {
                0 => w0 & 0xffff,
                1 => w0 & 0xffffffff,
                _ => w0 & 0x3fffffffffffffff,
            };
            if sum + c > k {
                cval = c;
                break;
            }
            for j in 1..=self.asize {
                let v = match t {
                    0 => (unsafe { self.word_unchecked(q + j / 4) } >> ((j % 4) * 16)) & 0xffff,
                    1 => (unsafe { self.word_unchecked(q + j / 2) } >> ((j % 2) * 32)) & 0xffffffff,
                    _ => unsafe { self.word_unchecked(q + j) },
                };
                cnt_out[j - 1] += if t == 1 { v & 0x3fffffff } else { v };
            }
            sum += c;
            p_block = q;
        }
        st.shead = p_block;
        st.stail = self.get_stail(p_block);
        let t = (unsafe { self.word_unchecked(p_block) } >> 62) as usize;
        st.p = p_block + self.offset0[t.min(2)] as usize;
        st.r = 64;
        (cval + sum, sum)
    }

    #[inline(always)]
    fn dec_one(&self, st: &mut Dec) -> (i64, i32) {
        if self.asize == 6 && self.abits == 3 {
            st.dec0_fast()
        } else {
            st.dec0()
        }
    }

    /// rank1a: ok[c] = |i<k : B[i]=c| (u64 out, length asize); returns B[k] or -1.
    /// Frame locate + in-stream block-header skipping (as in C rld_rank1a);
    /// no auxiliary per-block index is kept in RAM.
    pub fn rank1a(&self, k: u64, ok: &mut [u64]) -> i32 {
        self.rank1a_locate(k, ok)
    }

    pub fn rank2a(&self, k: u64, l_in: u64, ok: &mut [u64], ol: &mut [u64]) {
        self.rank2a_locate(k, l_in, ok, ol)
    }

    #[allow(clippy::manual_memcpy)] // manual occ copy avoids memcpy PLT in hot rank loops
    pub fn rank1a_locate(&self, k: u64, ok: &mut [u64]) -> i32 {
        if k >= self.cnt[self.asize] {
            for i in 0..self.asize {
                ok[i] = self.mcnt[1 + i];
            }
            return -1;
        }
        let mut st = Dec {
            e: self,
            shead: 0,
            p: 0,
            stail: 0,
            r: 64,
        };
        let (_y, mut z) = self.locate_blk(k, ok, &mut st);
        let mut a: i32;
        loop {
            let (l, c) = self.dec_one(&mut st);
            a = c;
            if z + (l as u64) > k {
                break;
            }
            z += l as u64;
            if (a as usize) < self.asize {
                ok[a as usize] += l as u64;
            }
        }
        if a >= 0 && (a as usize) < self.asize {
            ok[a as usize] = ok[a as usize].wrapping_add(k.wrapping_sub(z));
        }
        a
    }

    #[allow(clippy::manual_memcpy)] // see rank1a_locate
    pub fn rank2a_locate(&self, k: u64, l_in: u64, ok: &mut [u64], ol: &mut [u64]) {
        if k == 0 {
            for a in 0..self.asize {
                ok[a] = 0;
            }
            self.rank1a_locate(l_in, ol);
            return;
        }
        let mut st = Dec {
            e: self,
            shead: 0,
            p: 0,
            stail: 0,
            r: 64,
        };
        let (y, mut z) = self.locate_blk(k - 1, ok, &mut st);
        let mut a: i32;
        let mut len: i64;
        loop {
            let (ln, c) = self.dec_one(&mut st);
            len = ln;
            a = c;
            if z + (len as u64) >= k {
                break;
            }
            z += len as u64;
            if (a as usize) < self.asize {
                ok[a as usize] += len as u64;
            }
        }
        if y > l_in {
            for i in 0..self.asize {
                ol[i] = ok[i];
            }
            if (a as usize) < self.asize {
                ok[a as usize] = ok[a as usize].wrapping_add(k.wrapping_sub(z));
            }
            if z + (len as u64) < l_in {
                z += len as u64;
                if (a as usize) < self.asize {
                    ol[a as usize] += len as u64;
                }
                loop {
                    let (ln, c) = self.dec_one(&mut st);
                    len = ln;
                    a = c;
                    if z + (len as u64) >= l_in {
                        break;
                    }
                    z += len as u64;
                    if (a as usize) < self.asize {
                        ol[a as usize] += len as u64;
                    }
                }
            }
            if (a as usize) < self.asize {
                ol[a as usize] = ol[a as usize].wrapping_add(l_in.wrapping_sub(z));
            }
        } else {
            if (a as usize) < self.asize {
                ok[a as usize] = ok[a as usize].wrapping_add(k.wrapping_sub(z));
            }
            self.rank1a_locate(l_in, ol);
        }
    }

    /// Stream the dump to a writer (ADR-070: no whole-file Vec).
    pub fn dump_to(&self, out: &mut dyn std::io::Write) -> std::io::Result<()> {
        out.write_all(b"RLD\x03")?;
        let a: u32 = ((self.asize as u32) << 16) | (self.sbits as u32);
        out.write_all(&a.to_le_bytes())?;
        out.write_all(&0u64.to_le_bytes())?;
        out.write_all(&self.n_bytes.to_le_bytes())?;
        out.write_all(&self.n_frames.to_le_bytes())?;
        for i in 1..=self.asize {
            out.write_all(&self.mcnt[i].to_le_bytes())?;
        }
        let nw = (self.n_bytes / 8) as usize;
        let mut buf = [0u8; 8192 * 8];
        let mut bi = 0usize;
        for i in 0..nw {
            buf[bi * 8..bi * 8 + 8].copy_from_slice(&self.word(i).to_le_bytes());
            bi += 1;
            if bi == 8192 {
                out.write_all(&buf)?;
                bi = 0;
            }
        }
        if bi > 0 {
            out.write_all(&buf[..bi * 8])?;
        }
        let mut bi = 0usize;
        for &fr in &self.frame {
            buf[bi * 8..bi * 8 + 8].copy_from_slice(&fr.to_le_bytes());
            bi += 1;
            if bi == 8192 {
                out.write_all(&buf)?;
                bi = 0;
            }
        }
        if bi > 0 {
            out.write_all(&buf[..bi * 8])?;
        }
        Ok(())
    }

    pub fn dump_bytes(&self) -> Vec<u8> {
        // Reserve exact size: avoids doubling-reallocation transients
        // (old buffer + new buffer coexisting for huge indexes).
        let cap = 32usize
            .saturating_add(self.asize.saturating_mul(8))
            .saturating_add(self.n_bytes as usize)
            .saturating_add(self.frame.len().saturating_mul(8));
        let mut out = Vec::with_capacity(cap);
        out.extend_from_slice(b"RLD\x03");
        let a: u32 = ((self.asize as u32) << 16) | (self.sbits as u32);
        out.extend_from_slice(&a.to_le_bytes());
        out.extend_from_slice(&0u64.to_le_bytes());
        out.extend_from_slice(&self.n_bytes.to_le_bytes());
        out.extend_from_slice(&self.n_frames.to_le_bytes());
        for i in 1..=self.asize {
            out.extend_from_slice(&self.mcnt[i].to_le_bytes());
        }
        let nw = (self.n_bytes / 8) as usize;
        for i in 0..nw {
            out.extend_from_slice(&self.word(i).to_le_bytes());
        }
        for &f in &self.frame {
            out.extend_from_slice(&f.to_le_bytes());
        }
        out
    }

    pub fn restore(data: &[u8]) -> Option<Rld> {
        if data.len() < 4 || &data[..4] != b"RLD\x03" {
            return None;
        }
        let rd32 = |pos: usize| -> u32 {
            let mut b = [0u8; 4];
            if pos + 4 <= data.len() {
                b.copy_from_slice(&data[pos..pos + 4]);
            }
            u32::from_le_bytes(b)
        };
        let rd64 = |pos: usize| -> u64 {
            let mut b = [0u8; 8];
            if pos + 8 <= data.len() {
                b.copy_from_slice(&data[pos..pos + 8]);
            }
            u64::from_le_bytes(b)
        };
        let x = rd32(4);
        let asize = (x >> 16) as usize;
        let sbits = (x & 0xffff) as i32;
        if !(0..31).contains(&sbits) || asize == 0 {
            return None;
        }
        let n_bytes = rd64(16);
        let n_frames = rd64(24);
        let mut e = Rld::default();
        e.asize = asize;
        e.asize1 = asize + 1;
        e.sbits = sbits;
        e.ssize = 1usize << sbits;
        e.abits = ilog2_u64(asize as u64) + 1;
        e.offset0 = [
            (e.asize1 * 16).div_ceil(64) as i32,
            (e.asize1 * 32).div_ceil(64) as i32,
            e.asize1 as i32,
        ];
        e.n_bytes = n_bytes;
        e.n_frames = n_frames;
        e.mcnt = vec![0u64; asize + 1];
        for i in 1..=asize {
            e.mcnt[i] = rd64(32 + (i - 1) * 8);
        }
        e.cnt = vec![0u64; asize + 1];
        for i in 0..=asize {
            e.cnt[i] = e.mcnt[i];
        }
        for i in 1..=asize {
            e.cnt[i] += e.cnt[i - 1];
        }
        e.mcnt[0] = e.cnt[asize];
        let n_words = (n_bytes / 8) as usize;
        let data_start = 32 + asize * 8;
        let avail_words = data.len().saturating_sub(data_start) / 8;
        let take = n_words.min(avail_words);
        e.words = vec![0u64; n_words];
        if cfg!(target_endian = "little") && take > 0 {
            // SAFETY: dst has take*8 initialized bytes capacity; src is the
            // file's data section of exactly take words.
            unsafe {
                std::ptr::copy_nonoverlapping(
                    data.as_ptr().add(data_start),
                    e.words.as_mut_ptr() as *mut u8,
                    take * 8,
                );
            }
        } else {
            for i in 0..take {
                e.words[i] = rd64(data_start + i * 8);
            }
        }
        e.n_chunks = if n_words == 0 {
            1
        } else {
            n_words.div_ceil(RLD_LSIZE)
        };
        // NOTE: C pads chunks to RLD_LSIZE calloc'd words; we keep only the
        // file's words (word() reads as 0 beyond), saving up to 64MB RSS.
        e.words.resize(n_words + 16, 0);
        let fstart = data_start + n_words * 8;
        let nf = (n_frames as usize).saturating_mul(asize + 1);
        e.frame = vec![0u64; nf];
        let favail = data.len().saturating_sub(fstart) / 8;
        for i in 0..nf.min(favail) {
            e.frame[i] = rd64(fstart + i * 8);
        }
        let n_blks = n_bytes * 8 / 64 / (e.ssize as u64) + 1;
        e.ibits = ilog2_u64(e.mcnt[0] / n_blks) + 4;
        Some(e)
    }

    /// Owned restore straight from a file: header, then words and frames
    /// are read directly into their final Vec<u64> allocations (no
    /// whole-file byte buffer, so peak RSS ~= retained index size, not
    /// ~2x it). Returns None for non-RLD files (BRE/FMR/stdin handled by
    /// the slice-based restore_auto path in the caller).
    pub fn restore_file(path: &[u8]) -> Option<Rld> {
        if cfg!(not(target_endian = "little")) || path == b"-" {
            return None;
        }
        use std::os::unix::ffi::OsStrExt;
        use std::os::unix::fs::FileExt;
        let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
        let file = std::fs::File::open(p).ok()?;
        let file_len = file.metadata().ok()?.len() as usize;
        if file_len < 32 {
            return None;
        }
        let read_upto = |file: &std::fs::File, buf: &mut [u8], mut off: u64| {
            let mut done = 0usize;
            while done < buf.len() {
                match file.read_at(&mut buf[done..], off) {
                    Ok(0) => break,
                    Ok(n) => {
                        done += n;
                        off += n as u64;
                    }
                    Err(ref e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                    Err(_) => break,
                }
            }
            done
        };
        let mut hdr = [0u8; 32];
        if read_upto(&file, &mut hdr, 0) < 4 || &hdr[0..4] != b"RLD\x03" {
            return None;
        }
        let rd32 = |o: usize, buf: &[u8]| -> u32 {
            let mut b = [0u8; 4];
            if o + 4 <= buf.len() {
                b.copy_from_slice(&buf[o..o + 4]);
            }
            u32::from_le_bytes(b)
        };
        let rd64 = |o: usize, buf: &[u8]| -> u64 {
            let mut b = [0u8; 8];
            if o + 8 <= buf.len() {
                b.copy_from_slice(&buf[o..o + 8]);
            }
            u64::from_le_bytes(b)
        };
        let x = rd32(4, &hdr);
        let asize = (x >> 16) as usize;
        let sbits = (x & 0xffff) as i32;
        if !(0..31).contains(&sbits) || asize == 0 {
            return None;
        }
        let n_bytes = rd64(16, &hdr);
        let n_frames = rd64(24, &hdr);
        let data_start = 32usize.saturating_add(asize.saturating_mul(8));
        let mut mcnt_bytes = vec![0u8; asize * 8];
        read_upto(&file, &mut mcnt_bytes, 32);
        let mut e = Rld::default();
        e.asize = asize;
        e.asize1 = asize + 1;
        e.sbits = sbits;
        e.ssize = 1usize << sbits;
        e.abits = ilog2_u64(asize as u64) + 1;
        e.offset0 = [
            (e.asize1 * 16).div_ceil(64) as i32,
            (e.asize1 * 32).div_ceil(64) as i32,
            e.asize1 as i32,
        ];
        e.n_bytes = n_bytes;
        e.n_frames = n_frames;
        e.mcnt = vec![0u64; asize + 1];
        for i in 1..=asize {
            e.mcnt[i] = rd64((i - 1) * 8, &mcnt_bytes);
        }
        e.cnt = vec![0u64; asize + 1];
        for i in 0..=asize {
            e.cnt[i] = e.mcnt[i];
        }
        for i in 1..=asize {
            e.cnt[i] += e.cnt[i - 1];
        }
        e.mcnt[0] = e.cnt[asize];
        let n_words = (n_bytes / 8) as usize;
        e.words = vec![0u64; n_words];
        let avail = file_len.saturating_sub(data_start) / 8;
        let take = n_words.min(avail);
        if take > 0 {
            // SAFETY: words has take*8 initialized bytes; read fills the
            // first take*8 bytes from the file's data section.
            let dst = unsafe {
                std::slice::from_raw_parts_mut(e.words.as_mut_ptr() as *mut u8, take * 8)
            };
            read_upto(&file, dst, data_start as u64);
        }
        e.n_chunks = if n_words == 0 {
            1
        } else {
            n_words.div_ceil(RLD_LSIZE)
        };
        e.words.resize(n_words + 16, 0);
        let fstart = data_start.saturating_add(n_words.saturating_mul(8));
        let nf = (n_frames as usize).saturating_mul(asize + 1);
        e.frame = vec![0u64; nf];
        let favail = file_len.saturating_sub(fstart) / 8;
        let ftake = nf.min(favail);
        if ftake > 0 {
            // SAFETY: frame has ftake*8 initialized bytes.
            let dst = unsafe {
                std::slice::from_raw_parts_mut(e.frame.as_mut_ptr() as *mut u8, ftake * 8)
            };
            read_upto(&file, dst, fstart as u64);
        }
        let n_blks = n_bytes * 8 / 64 / (e.ssize as u64) + 1;
        e.ibits = ilog2_u64(e.mcnt[0] / n_blks) + 4;
        Some(e)
    }

    /// mmap-backed restore of an FMD file (equivalent of C rld_restore_mmap,
    /// but validated): returns None (caller falls back to owned read) unless
    /// the file is exactly a well-formed RLD file. Prefaults the whole
    /// mapping (MAP_POPULATE) when the file fits in half of MemAvailable.
    pub fn restore_mmap_file(path: &[u8]) -> Option<Rld> {
        if cfg!(not(target_endian = "little")) || path == b"-" {
            return None;
        }
        use std::os::unix::ffi::OsStrExt;
        let p = std::path::Path::new(std::ffi::OsStr::from_bytes(path));
        let file = std::fs::File::open(p).ok()?;
        let file_len = file.metadata().ok()?.len() as usize;
        if file_len < 32 {
            return None;
        }
        let avail = crate::log::mem_available_bytes();
        let populate = avail > 0 && (file_len as u64) <= avail / 2;
        let mut opts = memmap2::MmapOptions::new();
        if populate {
            opts.populate();
        }
        let map = unsafe { opts.map(&file) }.ok()?;
        if map.len() != file_len || &map[0..4] != b"RLD\x03" {
            return None;
        }
        let rd32 = |o: usize| -> Option<u32> {
            Some(u32::from_le_bytes(map.get(o..o + 4)?.try_into().ok()?))
        };
        let rd64 = |o: usize| -> Option<u64> {
            Some(u64::from_le_bytes(map.get(o..o + 8)?.try_into().ok()?))
        };
        let x = rd32(4)?;
        let asize = (x >> 16) as usize;
        let sbits = (x & 0xffff) as i32;
        if asize == 0 || asize > 1024 || !(0..31).contains(&sbits) {
            return None;
        }
        let n_bytes = rd64(16)?;
        let n_frames = rd64(24)?;
        if n_bytes % 8 != 0 {
            return None;
        }
        let header_size = (4 + asize) * 8;
        let expected: u128 = (header_size as u128)
            + n_bytes as u128
            + 8u128 * n_frames as u128 * (asize as u128 + 1);
        if expected != file_len as u128 {
            return None;
        }
        let mut e = Rld::default();
        e.asize = asize;
        e.asize1 = asize + 1;
        e.sbits = sbits;
        e.ssize = 1usize << sbits;
        e.abits = ilog2_u64(asize as u64) + 1;
        e.offset0 = [
            (e.asize1 * 16).div_ceil(64) as i32,
            (e.asize1 * 32).div_ceil(64) as i32,
            e.asize1 as i32,
        ];
        e.n_bytes = n_bytes;
        e.n_frames = n_frames;
        e.mcnt = vec![0u64; asize + 1];
        for i in 1..=asize {
            e.mcnt[i] = rd64(32 + (i - 1) * 8)?;
        }
        e.cnt = vec![0u64; asize + 1];
        for i in 0..=asize {
            e.cnt[i] = e.mcnt[i];
        }
        for i in 1..=asize {
            e.cnt[i] += e.cnt[i - 1];
        }
        e.mcnt[0] = e.cnt[asize];
        let n_words = (n_bytes / 8) as usize;
        e.n_chunks = if n_words == 0 {
            1
        } else {
            n_words.div_ceil(RLD_LSIZE)
        };
        let nf = (n_frames as usize).checked_mul(asize + 1)?;
        e.frame = vec![0u64; nf];
        let frame_off = header_size + n_bytes as usize;
        if nf > 0 {
            // SAFETY: LE target (checked above); frame bytes are exactly
            // nf*8 bytes at frame_off within the validated mapping.
            unsafe {
                std::ptr::copy_nonoverlapping(
                    map.as_ptr().add(frame_off),
                    e.frame.as_mut_ptr() as *mut u8,
                    nf * 8,
                );
            }
        }
        e.mapped_data_start = header_size;
        e.mapped_n_words = n_words;
        e.mapped = Some(map);
        let n_blks = n_bytes * 8 / 64 / (e.ssize as u64) + 1;
        e.ibits = ilog2_u64(e.mcnt[0] / n_blks) + 4;
        Some(e)
    }

    pub fn restore_auto(data: &[u8]) -> Option<Rld> {
        if data.len() >= 4 && &data[..4] == b"BRE\x01" {
            let mut reader = crate::bre::BreReader::open_no_magic(data, 4)?;
            let asize = reader.asize as usize;
            if asize == 0 || asize > 100000 {
                return None;
            }
            let mut enc = RldEnc::new(asize, 3);
            loop {
                let (l, c) = reader.read();
                if l <= 0 {
                    break;
                }
                enc.enc(l, c as u8);
            }
            Some(enc.into_rld())
        } else {
            Rld::restore(data)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dec_roundtrip_multiblock() {
        let mut seed: u64 = 0x999;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let bwt: Vec<u8> = (0..20000).map(|_| (rnd() % 6) as u8).collect();
        let e = {
            let mut enc = RldEnc::new(6, 3);
            let mut i0 = 0usize;
            for i in 1..=bwt.len() {
                if i == bwt.len() || bwt[i0] != bwt[i] {
                    enc.enc((i - i0) as i64, bwt[i0]);
                    i0 = i;
                }
            }
            enc.into_rld()
        };
        // expected runs
        let mut expect_runs: Vec<(u8, i64)> = Vec::new();
        let mut i0 = 0usize;
        for i in 1..=bwt.len() {
            if i == bwt.len() || bwt[i0] != bwt[i] {
                expect_runs.push((bwt[i0], (i - i0) as i64));
                i0 = i;
            }
        }
        let mut d = Dec::new(&e);
        let mut got: Vec<(u8, i64)> = Vec::new();
        loop {
            let (l, c) = d.dec();
            if l <= 0 {
                break;
            }
            got.push((c as u8, l));
        }
        assert_eq!(got[..5], expect_runs[..5]);
        assert_eq!(got, expect_runs);
        // rank spot checks vs brute
        for k in [0u64, 1, 100, 5000, 19999] {
            let mut ok = [0u64; 6];
            let sym = e.rank1a(k, &mut ok);
            let mut exp = [0u64; 6];
            for &x in &bwt[..k as usize] {
                exp[x as usize] += 1;
            }
            assert_eq!(sym as usize, bwt[k as usize] as usize);
            assert_eq!(ok, exp, "k={}", k);
        }
    }
}
