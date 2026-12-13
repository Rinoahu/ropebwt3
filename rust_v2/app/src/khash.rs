//! Emulation of khashl-km.h (r26) exactly where bucket indices are observable
//! (sw candset). Open addressing, linear probing, h2b = hash*2654435769 >> (32-bits),
//! 75% load factor, cuckoo-kick resize, clear keeps stale keys invisible via used flags.

pub type Khint = u32;

pub fn kh_hash_uint64(mut x: u64) -> Khint {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^= x >> 31;
    x as Khint
}

#[allow(dead_code)]
pub fn kh_hash_uint32(mut x: Khint) -> Khint {
    x ^= x >> 16;
    x = x.wrapping_mul(0x85ebca6b);
    x ^= x >> 13;
    x = x.wrapping_mul(0xc2b2ae35);
    x ^= x >> 16;
    x
}

fn h2b(hash: Khint, bits: u32) -> Khint {
    if bits >= 32 {
        hash.wrapping_mul(2654435769)
    } else {
        hash.wrapping_mul(2654435769) >> (32 - bits)
    }
}

fn kh_max_count(cap: u32) -> u32 {
    (cap >> 1) + (cap >> 2)
}

pub struct Khash<K, V> {
    pub bits: u32,
    pub count: u32,
    entries: Vec<(K, V)>, // sized to capacity when allocated (C keys array)
    used: Vec<bool>,
    hash_fn: fn(&K) -> Khint,
    eq_fn: fn(&K, &K) -> bool,
}

impl<K: Clone + Default, V: Clone + Default> Khash<K, V> {
    pub fn new(hash_fn: fn(&K) -> Khint, eq_fn: fn(&K, &K) -> bool) -> Self {
        Khash {
            bits: 0,
            count: 0,
            entries: Vec::new(),
            used: Vec::new(),
            hash_fn,
            eq_fn,
        }
    }

    pub fn capacity(&self) -> u32 {
        if self.entries.is_empty() {
            0
        } else {
            1u32 << self.bits
        }
    }

    pub fn size(&self) -> u32 {
        self.count
    }

    /// khashl resize with cuckoo-kick rehash, ported literally.
    pub fn resize(&mut self, new_n_buckets_req: u32) {
        let mut j: u32 = 0;
        let mut x = new_n_buckets_req;
        loop {
            x >>= 1;
            if x == 0 {
                break;
            }
            j += 1;
        }
        if new_n_buckets_req & (new_n_buckets_req.wrapping_sub(1)) != 0 {
            j += 1;
        }
        let new_bits = if j > 2 { j } else { 2 };
        let new_n = 1u32 << new_bits;
        if self.count > kh_max_count(new_n) {
            return;
        }
        let n_old = self.capacity();
        let mut new_used = vec![false; new_n as usize];
        let work_len = std::cmp::max(new_n, n_old) as usize;
        let mut work: Vec<(K, V)> = self.entries.clone();
        work.resize(work_len, (K::default(), V::default()));
        let mut old_used = self.used.clone();
        let new_mask = new_n - 1;
        let hf = self.hash_fn;
        for jj in 0..n_old as usize {
            if jj >= old_used.len() || !old_used[jj] {
                continue;
            }
            let mut key = work[jj].clone();
            old_used[jj] = false;
            loop {
                let mut i = h2b(hf(&key.0), new_bits) as usize;
                while new_used[i] {
                    i = (i + 1) & new_mask as usize;
                }
                new_used[i] = true;
                if (i as u32) < n_old && old_used[i] {
                    let tmp = work[i].clone();
                    work[i] = std::mem::replace(&mut key, tmp);
                    old_used[i] = false;
                } else {
                    work[i] = key;
                    break;
                }
            }
        }
        work.truncate(new_n as usize);
        self.entries = work;
        self.used = new_used;
        self.bits = new_bits;
    }

    pub fn clear(&mut self) {
        if !self.entries.is_empty() {
            for u in self.used.iter_mut() {
                *u = false;
            }
            self.count = 0;
        }
    }

    fn getp_core(&self, key: &K, hash: Khint) -> Option<usize> {
        if self.entries.is_empty() {
            return None;
        }
        let n_buckets = self.capacity();
        let mask = n_buckets - 1;
        let mut i = h2b(hash, self.bits);
        let last = i;
        loop {
            if !self.used[i as usize] {
                return None;
            }
            if (self.eq_fn)(&self.entries[i as usize].0, key) {
                return Some(i as usize);
            }
            i = i.wrapping_add(1) & mask;
            if i == last {
                return None;
            }
        }
    }

    pub fn get(&self, key: &K) -> Option<usize> {
        self.getp_core(key, (self.hash_fn)(key))
    }

    /// Returns (bucket_index, absent). Entry is cloned only when absent.
    pub fn put_entry(&mut self, key: &K, val: &V) -> (usize, bool) {
        let mut n_buckets = self.capacity();
        if self.count >= kh_max_count(n_buckets) {
            self.resize(n_buckets.wrapping_add(1));
            n_buckets = self.capacity();
        }
        let mask = n_buckets - 1;
        let hash = (self.hash_fn)(key);
        let mut i = h2b(hash, self.bits);
        let last = i;
        loop {
            if !self.used[i as usize] {
                break;
            }
            if (self.eq_fn)(&self.entries[i as usize].0, key) {
                break;
            }
            i = i.wrapping_add(1) & mask;
            if i == last {
                break;
            }
        }
        if !self.used[i as usize] {
            self.entries[i as usize] = (key.clone(), val.clone());
            self.used[i as usize] = true;
            self.count += 1;
            (i as usize, true)
        } else {
            (i as usize, false)
        }
    }

    pub fn key_at(&self, idx: usize) -> &K {
        &self.entries[idx].0
    }
    pub fn entry_mut(&mut self, idx: usize) -> &mut (K, V) {
        &mut self.entries[idx]
    }

    pub fn for_each_used(&self, mut f: impl FnMut(usize)) {
        for i in 0..self.entries.len() {
            if self.used[i] {
                f(i);
            }
        }
    }
}
