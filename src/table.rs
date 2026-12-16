//! Lock-free open-addressing k-mer set. The slot index is the k-mer id.

use crate::kmer::mix;
use std::sync::atomic::{AtomicU16, AtomicU64, AtomicU8, AtomicUsize, Ordering::Relaxed};

pub struct KmerTable {
    keys: Vec<AtomicU64>,
    mask: usize,
    count: AtomicUsize,
    limit: usize,
}

pub fn zeroed_atomic_u64(n: usize) -> Vec<AtomicU64> {
    let mut v = std::mem::ManuallyDrop::new(vec![0u64; n]);
    // SAFETY: AtomicU64 has the same size and alignment as u64.
    unsafe { Vec::from_raw_parts(v.as_mut_ptr() as *mut AtomicU64, v.len(), v.capacity()) }
}

pub fn zeroed_atomic_u16(n: usize) -> Vec<AtomicU16> {
    let mut v = std::mem::ManuallyDrop::new(vec![0u16; n]);
    // SAFETY: AtomicU16 has the same size and alignment as u16.
    unsafe { Vec::from_raw_parts(v.as_mut_ptr() as *mut AtomicU16, v.len(), v.capacity()) }
}

/// View a byte slice as atomics (same layout).
pub fn as_atomic_u8(s: &mut [u8]) -> &[AtomicU8] {
    // SAFETY: AtomicU8 has the same size and alignment as u8; exclusive borrow held.
    unsafe { &*(s as *mut [u8] as *const [AtomicU8]) }
}

impl KmerTable {
    /// `expected` = estimated number of distinct k-mers.
    pub fn with_expected(expected: usize) -> Self {
        let cap = (expected.saturating_mul(2)).max(1 << 16).next_power_of_two();
        KmerTable {
            keys: zeroed_atomic_u64(cap),
            mask: cap - 1,
            count: AtomicUsize::new(0),
            limit: cap / 10 * 9,
        }
    }

    pub fn capacity(&self) -> usize {
        self.keys.len()
    }

    pub fn len(&self) -> usize {
        self.count.load(Relaxed)
    }

    /// Insert (k <= 31 so key+1 never overflows into 0). Returns slot id.
    #[inline]
    pub fn insert(&self, kmer: u64) -> u32 {
        let key = kmer + 1;
        let mut idx = mix(kmer) as usize & self.mask;
        loop {
            let cur = self.keys[idx].load(Relaxed);
            if cur == key {
                return idx as u32;
            }
            if cur == 0 {
                match self.keys[idx].compare_exchange(0, key, Relaxed, Relaxed) {
                    Ok(_) => {
                        if self.count.fetch_add(1, Relaxed) >= self.limit {
                            crate::log::fatal(&format!(
                                "k-mer table overflow: more than {} distinct k-mers in a table sized for an estimate of about {}",
                                self.limit,
                                self.keys.len() / 2
                            ));
                        }
                        return idx as u32;
                    }
                    Err(v) if v == key => return idx as u32,
                    Err(_) => {}
                }
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    pub fn get(&self, kmer: u64) -> Option<u32> {
        let key = kmer + 1;
        let mut idx = mix(kmer) as usize & self.mask;
        loop {
            let cur = self.keys[idx].load(Relaxed);
            if cur == key {
                return Some(idx as u32);
            }
            if cur == 0 {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Distinct-count estimator: keeps k-mers whose hash falls in 1/64 of the space.
pub const SAMPLE_SHIFT: u32 = 6;
#[inline]
pub fn sampled(kmer: u64) -> bool {
    (mix(kmer ^ 0x9e37_79b9_7f4a_7c15) >> (64 - SAMPLE_SHIFT)) == 0
}
