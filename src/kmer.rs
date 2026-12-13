//! 2-bit k-mer encoding, canonical rolling k-mers, minimizers, complexity filter.

pub const fn build_enc() -> [u8; 256] {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
}
pub static ENC: [u8; 256] = build_enc();

#[inline]
pub fn mask(k: usize) -> u64 {
    if k >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    }
}

/// splitmix64 finalizer: used for table slots and minimizer order.
#[inline]
pub fn mix(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^= x >> 31;
    x
}

/// Call `f(start_pos, canonical_kmer)` for every valid k-mer (k <= 31).
#[inline]
pub fn for_each_canonical<F: FnMut(usize, u64)>(seq: &[u8], k: usize, mut f: F) {
    let m = mask(k);
    let shift = 2 * (k - 1) as u64;
    let mut fw = 0u64;
    let mut rc = 0u64;
    let mut l = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        let c = ENC[b as usize];
        if c > 3 {
            l = 0;
            fw = 0;
            rc = 0;
            continue;
        }
        let c = c as u64;
        fw = ((fw << 2) | c) & m;
        rc = (rc >> 2) | ((3 - c) << shift);
        l += 1;
        if l >= k {
            f(i + 1 - k, fw.min(rc));
        }
    }
}

/// Homopolymer-rich or short-period (1-4 nt) repeats: never used as read k-mers.
#[inline]
pub fn low_complexity(x: u64, k: usize) -> bool {
    let even = 0x5555_5555_5555_5555u64 & mask(k);
    let lo = x & even;
    let hi = (x >> 1) & even;
    let a = (!hi & !lo & even).count_ones();
    let c = (!hi & lo).count_ones();
    let g = (hi & !lo).count_ones();
    let t = (hi & lo).count_ones();
    let mx = a.max(c).max(g).max(t) as usize;
    if mx * 4 > 3 * k {
        return true;
    }
    for p in 1..=4usize {
        if (x >> (2 * p)) == (x & mask(k - p)) {
            return true;
        }
    }
    false
}

/// Distinct canonical (w,k)-minimizers of `seq`, low-complexity k-mers excluded.
pub fn minimizers(seq: &[u8], k: usize, w: usize, hashes: &mut Vec<(u64, u64)>, out: &mut Vec<u64>) {
    out.clear();
    if seq.len() < k {
        return;
    }
    let n = seq.len() + 1 - k;
    hashes.clear();
    hashes.resize(n, (u64::MAX, 0));
    for_each_canonical(seq, k, |p, x| {
        if !low_complexity(x, k) {
            hashes[p] = (mix(x), x);
        }
    });
    let win = w.min(n);
    for s in 0..=(n - win) {
        let mut best = (u64::MAX, 0u64);
        for h in &hashes[s..s + win] {
            if h.0 < best.0 {
                best = *h;
            }
        }
        if best.0 != u64::MAX && out.last() != Some(&best.1) {
            out.push(best.1);
        }
    }
    out.sort_unstable();
    out.dedup();
}

/// Encode a barcode (exact, ACGT only) to u64; None if it contains other bases.
pub fn encode_barcode(s: &[u8]) -> Option<u64> {
    let mut v = 0u64;
    for &b in s {
        let c = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => return None,
        };
        v = (v << 2) | c;
    }
    Some(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => x,
            })
            .collect()
    }

    #[test]
    fn canonical_strand_independent() {
        let s = b"ACGTTGCAAGGCTTAGCCATGCATGACCGATTACAGGT";
        let mut a = vec![];
        let mut b = vec![];
        for_each_canonical(s, 15, |_, x| a.push(x));
        for_each_canonical(&revcomp(s), 15, |_, x| b.push(x));
        b.reverse();
        assert_eq!(a, b);
    }

    #[test]
    fn low_complexity_filter() {
        let k = 25;
        let enc = |s: &[u8]| {
            let mut v = vec![];
            for_each_canonical(s, k, |_, x| v.push(x));
            v[0]
        };
        assert!(low_complexity(enc(b"AAAAAAAAAAAAAAAAAAAAAAAAA"), k));
        assert!(low_complexity(enc(b"ACACACACACACACACACACACACA"), k));
        assert!(low_complexity(enc(b"AGCAGCAGCAGCAGCAGCAGCAGCA"), k));
        assert!(!low_complexity(enc(b"ACGTTGCAAGGCTTAGCCATGCATG"), k));
    }
}
