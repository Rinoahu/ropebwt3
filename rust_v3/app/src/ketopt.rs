//! Literal port of ketopt.h (getopt_long clone with argv permutation).

pub const KO_NO_ARGUMENT: i32 = 0;
pub const KO_REQUIRED_ARGUMENT: i32 = 1;

#[derive(Clone)]
pub struct LongOpt {
    pub name: &'static str,
    pub has_arg: i32,
    pub val: i32,
}

pub struct Ketopt {
    pub ind: usize,
    pub opt: i32,
    pub arg: Option<Vec<u8>>,
    pub longidx: i64,
    i: usize,
    pos: usize,
    n_args: usize,
}

impl Ketopt {
    pub fn new() -> Self {
        Ketopt {
            ind: 1,
            opt: 0,
            arg: None,
            longidx: -1,
            i: 1,
            pos: 0,
            n_args: 0,
        }
    }
}

fn byte_at(argv: &[Vec<u8>], idx: usize, pos: usize) -> u8 {
    argv.get(idx).and_then(|a| a.get(pos)).copied().unwrap_or(0)
}

fn ketopt_permute(argv: &mut [Vec<u8>], j: usize, n: usize) {
    let p = argv[j].clone();
    let mut k = 0usize;
    while k < n {
        argv[j - k] = argv[j - k - 1].clone();
        k += 1;
    }
    argv[j - k] = p;
}

impl Ketopt {
    /// Returns option code like C (byte value, '?'=63, ':'=58, longopt val), or -1 when done.
    pub fn next(&mut self, argv: &mut [Vec<u8>], ostr: &[u8], longopts: Option<&[LongOpt]>) -> i32 {
        let argc = argv.len();
        let mut opt: i32;
        if true {
            // permute = 1 at all call sites
            while self.i < argc
                && (byte_at(argv, self.i, 0) != b'-' || byte_at(argv, self.i, 1) == 0)
            {
                self.i += 1;
                self.n_args += 1;
            }
        }
        self.arg = None;
        self.longidx = -1;
        let i0 = self.i;
        if self.i >= argc || byte_at(argv, self.i, 0) != b'-' || byte_at(argv, self.i, 1) == 0 {
            self.ind = self.i - self.n_args;
            return -1;
        }
        if byte_at(argv, self.i, 0) == b'-' && byte_at(argv, self.i, 1) == b'-' {
            if byte_at(argv, self.i, 2) == 0 {
                // bare "--"
                ketopt_permute(argv, self.i, self.n_args);
                self.i += 1;
                self.ind = self.i - self.n_args;
                return -1;
            }
            self.opt = 0;
            opt = '?' as i32;
            self.pos = usize::MAX; // -1 sentinel
            if let Some(longopts) = longopts {
                let mut j = 2usize;
                while byte_at(argv, self.i, j) != 0 && byte_at(argv, self.i, j) != b'=' {
                    j += 1;
                }
                let typed = &argv[self.i][2..j];
                let (mut n_exact, mut n_partial) = (0i32, 0i32);
                let (mut o_exact, mut o_partial): (Option<usize>, Option<usize>) = (None, None);
                for (k2, o) in longopts.iter().enumerate() {
                    if o.name.as_bytes().starts_with(typed) {
                        if o.name.len() == typed.len() {
                            n_exact += 1;
                            o_exact = Some(k2);
                        } else {
                            n_partial += 1;
                            o_partial = Some(k2);
                        }
                    }
                }
                if n_exact > 1 || (n_exact == 0 && n_partial > 1) {
                    self.i += 1;
                    return '?' as i32;
                }
                let oidx = if n_exact == 1 {
                    o_exact
                } else if n_partial == 1 {
                    o_partial
                } else {
                    None
                };
                if let Some(k2) = oidx {
                    let o = &longopts[k2];
                    self.opt = o.val;
                    opt = o.val;
                    self.longidx = k2 as i64;
                    if byte_at(argv, self.i, j) == b'=' {
                        self.arg = Some(argv[self.i][j + 1..].to_vec());
                    }
                    if o.has_arg == 1 && byte_at(argv, self.i, j) == 0 {
                        if self.i < argc - 1 {
                            self.i += 1;
                            self.arg = Some(argv[self.i].clone());
                        } else {
                            opt = ':' as i32;
                        }
                    }
                }
            }
        } else {
            // short option
            if self.pos == 0 {
                self.pos = 1;
            }
            opt = byte_at(argv, self.i, self.pos) as i32;
            self.opt = opt;
            self.pos += 1;
            let p = ostr.iter().position(|&b| b as i32 == opt);
            match p {
                None => {
                    opt = '?' as i32;
                }
                Some(pi) => {
                    if ostr.get(pi + 1).copied().unwrap_or(0) == b':' {
                        if byte_at(argv, self.i, self.pos) == 0 {
                            if self.i < argc - 1 {
                                self.i += 1;
                                self.arg = Some(argv[self.i].clone());
                            } else {
                                opt = ':' as i32;
                            }
                        } else {
                            self.arg = Some(argv[self.i][self.pos..].to_vec());
                        }
                        self.pos = usize::MAX; // -1
                    }
                }
            }
        }
        if self.pos == usize::MAX || byte_at(argv, self.i, self.pos) == 0 {
            self.i += 1;
            self.pos = 0;
            if self.n_args > 0 {
                let mut j = i0;
                while j < self.i {
                    ketopt_permute(argv, j, self.n_args);
                    j += 1;
                }
            }
        }
        self.ind = self.i - self.n_args;
        opt
    }

    pub fn arg_bytes(&self) -> &[u8] {
        self.arg.as_deref().unwrap_or(&[])
    }
}
