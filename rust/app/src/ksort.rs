//! Literal ports of the ksort.h macro templates used by ropebwt3
//! (heapdown/heapup/heapsort/ksmall), parameterized by the same lt relations.

pub fn heapdown<T: Clone, F: Fn(&T, &T) -> bool>(mut i: usize, n: usize, l: &mut [T], lt: &F) {
    let tmp = l[i].clone();
    let mut k = i;
    loop {
        k = (k << 1) + 1;
        if k >= n {
            break;
        }
        if k != n - 1 && lt(&l[k], &l[k + 1]) {
            k += 1;
        }
        if lt(&l[k], &tmp) {
            break;
        }
        l[i] = l[k].clone();
        i = k;
    }
    l[i] = tmp;
}

pub fn heapup<T: Clone, F: Fn(&T, &T) -> bool>(n: usize, l: &mut [T], lt: &F) {
    let mut k = n - 1;
    let tmp = l[k].clone();
    while k > 0 {
        let i = (k - 1) >> 1;
        if lt(&tmp, &l[i]) {
            break;
        }
        l[k] = l[i].clone();
        k = i;
    }
    l[k] = tmp;
}

pub fn heapsort<T: Clone, F: Fn(&T, &T) -> bool>(l: &mut [T], lt: &F) {
    if l.is_empty() {
        return;
    }
    let mut i = l.len() - 1;
    while i > 0 {
        l.swap(0, i);
        heapdown(0, i, l, lt);
        i -= 1;
    }
}

/// ks_ksmall: quickselect (median-of-3) returning arr[kk] after partitioning.
/// lt relation defines the order. Ported with signed indices.
pub fn ksmall<T: Clone, F: Fn(&T, &T) -> bool>(arr: &mut [T], kk: usize, lt: &F) -> T {
    let mut low: i64 = 0;
    let mut high: i64 = arr.len() as i64 - 1;
    let k = kk as i64;
    loop {
        if high <= low {
            return arr[k as usize].clone();
        }
        if high == low + 1 {
            if lt(&arr[high as usize], &arr[low as usize]) {
                arr.swap(low as usize, high as usize);
            }
            return arr[k as usize].clone();
        }
        let mut mid = low + (high - low) / 2;
        if lt(&arr[high as usize], &arr[mid as usize]) {
            arr.swap(mid as usize, high as usize);
        }
        if lt(&arr[high as usize], &arr[low as usize]) {
            arr.swap(low as usize, high as usize);
        }
        if lt(&arr[low as usize], &arr[mid as usize]) {
            arr.swap(mid as usize, low as usize);
        }
        arr.swap(mid as usize, (low + 1) as usize);
        let mut ll = low + 1;
        let mut hh = high;
        loop {
            loop {
                ll += 1;
                if !lt(&arr[ll as usize], &arr[low as usize]) {
                    break;
                }
            }
            loop {
                hh -= 1;
                if !lt(&arr[low as usize], &arr[hh as usize]) {
                    break;
                }
            }
            if hh < ll {
                break;
            }
            arr.swap(ll as usize, hh as usize);
        }
        arr.swap(low as usize, hh as usize);
        if hh <= k {
            low = ll;
        }
        if hh >= k {
            high = hh - 1;
        }
        let _ = &mut mid;
    }
}
