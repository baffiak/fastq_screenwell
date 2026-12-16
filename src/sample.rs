//! Single pass over R1+R2: exact barcode demultiplexing in memory, per-well
//! sampling of R2 reads and rRNA classification.
//!
//! Every read gets a random key (hash of the seed and its position in the file).
//! A well's sample is the N reads with the smallest keys (bottom-N), which is a
//! uniform random sample of the well; with N = all, every read is kept.
//!
//!   R1 reader + R2 reader -> main (barcode, key, candidate test)
//!     -> checkers (any number, shared queue: rRNA / informative check)
//!     -> collector (one thread: owns the per-well samples)
//!
//! With the rRNA filter, every assigned read is checked for rRNA (exact counts)
//! and only non-rRNA reads are sampled. Without it, rRNA is counted afterwards
//! on the screened reads.

use crate::io::FastqReader;
use crate::kmer::{encode_barcode, for_each_canonical, low_complexity, mix};
use crate::screen::{RrnaSet, MAX_GROUPS};
use anyhow::{bail, Result};
use crossbeam_channel::{bounded, Receiver, Sender};
use rustc_hash::FxHashMap;
use std::collections::BinaryHeap;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::Arc;
use std::time::{Duration, Instant};

const BATCH: usize = 1 << 16;
const CAND_BATCH: usize = 4096;
const RRNA_STRIDE: usize = 3;
const STORE_CHUNK: usize = 256 << 20;

/// Reads stored in large chunks (no per-read allocation).
pub struct ReadStore {
    chunks: Vec<Vec<u8>>,
    idx: Vec<(u32, u32, u32)>, // chunk, start, len
    pub well: Vec<u32>,
}

impl ReadStore {
    pub fn new() -> Self {
        Self { chunks: Vec::new(), idx: Vec::new(), well: Vec::new() }
    }

    pub fn push(&mut self, w: u32, s: &[u8]) {
        if self.chunks.last().is_none_or(|c| c.len() + s.len() > c.capacity()) {
            self.chunks.push(Vec::with_capacity(STORE_CHUNK.max(s.len())));
        }
        let ci = self.chunks.len() - 1;
        let c = &mut self.chunks[ci];
        let st = c.len();
        c.extend_from_slice(s);
        self.idx.push((ci as u32, st as u32, s.len() as u32));
        self.well.push(w);
    }

    pub fn len(&self) -> usize {
        self.idx.len()
    }

    #[inline]
    pub fn get(&self, i: usize) -> &[u8] {
        let (c, s, l) = self.idx[i];
        &self.chunks[c as usize][s as usize..(s + l) as usize]
    }

    /// Free the sequences; the well of each read is kept.
    pub fn drop_sequences(&mut self) {
        self.chunks = Vec::new();
        self.idx = Vec::new();
    }
}

#[derive(Clone, Copy)]
pub enum Verdict {
    Keep,
    Rrna(u8),
    Uninformative,
}

/// rRNA rule: every 3rd non-low-complexity k-mer is looked up; a read is rRNA
/// when one group alone has >= 2 hits and >= 20% of the checked k-mers. The
/// group is the one with the most hits (ties: the first group). A read without
/// any non-low-complexity k-mer (or shorter than k) is uninformative.
pub fn judge(seq: &[u8], k: usize, rrna: Option<&RrnaSet>) -> Verdict {
    let mut informative = false;
    let mut checked = 0u32;
    let mut hits = [0u32; MAX_GROUPS];
    for_each_canonical(seq, k, |p, x| {
        if low_complexity(x, k) {
            return;
        }
        informative = true;
        if let Some(t) = rrna {
            if p % RRNA_STRIDE == 0 {
                checked += 1;
                let mut m = t.lookup(x);
                while m != 0 {
                    hits[m.trailing_zeros() as usize] += 1;
                    m &= m - 1;
                }
            }
        }
    });
    if !informative {
        return Verdict::Uninformative;
    }
    let mut best = 0;
    for g in 1..MAX_GROUPS {
        if hits[g] > hits[best] {
            best = g;
        }
    }
    if hits[best] >= 2 && hits[best] * 5 >= checked {
        return Verdict::Rrna(best as u8);
    }
    Verdict::Keep
}

/// Per-well rRNA counts: `basis` = reads the % is calculated from.
pub struct RrnaCounts {
    pub basis: Vec<u64>,
    pub groups: Vec<Vec<u64>>, // [well][group]
}

impl RrnaCounts {
    pub fn new(nwells: usize, ngroups: usize) -> Self {
        Self { basis: vec![0; nwells], groups: vec![vec![0; ngroups]; nwells] }
    }

    fn add(&mut self, o: &RrnaCounts) {
        for w in 0..self.basis.len() {
            self.basis[w] += o.basis[w];
            for g in 0..self.groups[w].len() {
                self.groups[w][g] += o.groups[w][g];
            }
        }
    }

    pub fn total(&self, w: usize) -> u64 {
        self.groups[w].iter().sum()
    }
}

pub struct SampleResult {
    pub reads: ReadStore,
    pub assigned: Vec<u64>,
    pub total_pairs: u64,
    pub unmatched: u64,
    /// Set when the rRNA filter is on and an rRNA set is given.
    pub rrna: Option<RrnaCounts>,
    pub rejected_uninformative: u64,
    pub timing: Vec<String>,
}

pub struct SampleParams<'a> {
    pub r1: &'a Path,
    pub r2: &'a Path,
    pub barcodes: &'a [u64],
    pub cb_len: usize,
    /// Reads per well; None = all reads.
    pub n: Option<usize>,
    /// Remove rRNA reads before sampling (needs `rrna`).
    pub filter: bool,
    pub k: usize,
    pub seed: u64,
    pub workers: usize,
    pub rrna: Option<Arc<RrnaSet>>,
}

struct SeqBatch {
    data: Vec<u8>,
    ends: Vec<u32>,
}

struct CandBatch {
    data: Vec<u8>,
    items: Vec<(u32, u64, u32, u32)>, // well, key, start, end
}

impl CandBatch {
    fn new() -> Self {
        Self { data: Vec::with_capacity(CAND_BATCH * 160), items: Vec::with_capacity(CAND_BATCH) }
    }
}

struct ResBatch {
    data: Vec<u8>,
    items: Vec<(u32, u64, u32, u32)>, // well, key, start, end (non-rRNA reads to keep)
}

impl ResBatch {
    fn new() -> Self {
        Self { data: Vec::with_capacity(CAND_BATCH * 160), items: Vec::with_capacity(CAND_BATCH) }
    }
}

#[derive(Default, Clone, Copy)]
struct T {
    busy: Duration,
    wait_in: Duration,
    wait_out: Duration,
}

impl T {
    fn add(&mut self, o: &T) {
        self.busy += o.busy;
        self.wait_in += o.wait_in;
        self.wait_out += o.wait_out;
    }
}

fn secs(d: Duration) -> f64 {
    d.as_secs_f64()
}

pub fn sample(p: SampleParams) -> Result<SampleResult> {
    let t_phase = Instant::now();
    let nwells = p.barcodes.len();
    let mut bc_map: FxHashMap<u64, u32> = FxHashMap::default();
    for (i, &b) in p.barcodes.iter().enumerate() {
        if bc_map.insert(b, i as u32).is_some() {
            bail!("duplicate barcode in samples sheet");
        }
    }
    let check_rrna = p.filter && p.rrna.is_some();
    let keep_all = p.n.is_none();
    let n = p.n.unwrap_or(usize::MAX);
    // every read goes to the checkers when all are kept or all are checked for rRNA
    let all_cand = keep_all || check_rrna;
    let thr_n: Arc<Vec<AtomicU64>> = Arc::new((0..nwells).map(|_| AtomicU64::new(u64::MAX)).collect());

    // --- reader threads
    let (tx1, rx1): (Sender<Vec<u64>>, Receiver<Vec<u64>>) = bounded(8);
    let (tx2, rx2): (Sender<SeqBatch>, Receiver<SeqBatch>) = bounded(8);
    let cb_len = p.cb_len;
    let mut r1 = FastqReader::new(p.r1)?;
    let mut r2 = FastqReader::new(p.r2)?;
    let (io1, io2) = (r1.io.clone(), r2.io.clone());
    let h1 = std::thread::spawn(move || -> Result<(u64, T)> {
        let mut t = T::default();
        let mut seq = Vec::new();
        let mut b = Vec::with_capacity(BATCH);
        let mut s0 = Instant::now();
        while r1.next(&mut seq)? {
            let code = if seq.len() >= cb_len { encode_barcode(&seq[..cb_len]).unwrap_or(u64::MAX) } else { u64::MAX };
            b.push(code);
            if b.len() == BATCH {
                t.busy += s0.elapsed();
                let s = Instant::now();
                if tx1.send(std::mem::replace(&mut b, Vec::with_capacity(BATCH))).is_err() {
                    return Ok((r1.n, t));
                }
                t.wait_out += s.elapsed();
                s0 = Instant::now();
            }
        }
        t.busy += s0.elapsed();
        if !b.is_empty() {
            let _ = tx1.send(b);
        }
        Ok((r1.n, t))
    });
    let h2 = std::thread::spawn(move || -> Result<(u64, T)> {
        let mut t = T::default();
        let mut seq = Vec::new();
        let new = || SeqBatch { data: Vec::with_capacity(BATCH * 160), ends: Vec::with_capacity(BATCH) };
        let mut b = new();
        let mut s0 = Instant::now();
        while r2.next(&mut seq)? {
            b.data.extend_from_slice(&seq);
            b.ends.push(b.data.len() as u32);
            if b.ends.len() == BATCH {
                t.busy += s0.elapsed();
                let s = Instant::now();
                if tx2.send(std::mem::replace(&mut b, new())).is_err() {
                    return Ok((r2.n, t));
                }
                t.wait_out += s.elapsed();
                s0 = Instant::now();
            }
        }
        t.busy += s0.elapsed();
        if !b.ends.is_empty() {
            let _ = tx2.send(b);
        }
        Ok((r2.n, t))
    });

    // --- collector (owns the samples)
    let nw = p.workers.max(1);
    let (rtx, rrx): (Sender<ResBatch>, Receiver<ResBatch>) = bounded(4 * nw);
    let thr_n_c = thr_n.clone();
    let hc = std::thread::spawn(move || {
        let mut t = T::default();
        let mut store = ReadStore::new();
        let mut heaps: Vec<BinaryHeap<(u64, Box<[u8]>)>> = (0..nwells).map(|_| BinaryHeap::new()).collect();
        let mut s = Instant::now();
        for b in rrx {
            t.wait_in += s.elapsed();
            let s0 = Instant::now();
            for &(w, key, st, en) in &b.items {
                let seq = &b.data[st as usize..en as usize];
                if keep_all {
                    store.push(w, seq);
                    continue;
                }
                let wi = w as usize;
                let h = &mut heaps[wi];
                if h.len() >= n && key >= h.peek().unwrap().0 {
                    continue;
                }
                h.push((key, seq.into()));
                if h.len() > n {
                    h.pop();
                }
                if h.len() >= n {
                    thr_n_c[wi].store(h.peek().unwrap().0, Relaxed);
                }
            }
            t.busy += s0.elapsed();
            s = Instant::now();
        }
        t.wait_in += s.elapsed();
        (store, heaps, t)
    });

    // --- checkers (shared queue)
    let (ctx, crx): (Sender<CandBatch>, Receiver<CandBatch>) = bounded(4 * nw);
    let mut chandles = Vec::with_capacity(nw);
    for _ in 0..nw {
        let crx = crx.clone();
        let rtx = rtx.clone();
        let rrna = p.rrna.clone();
        let thr_n = thr_n.clone();
        let k = p.k;
        chandles.push(std::thread::spawn(move || {
            let mut t = T::default();
            let mut uninf = 0u64;
            let mut counts = if check_rrna { Some(RrnaCounts::new(nwells, rrna.as_ref().unwrap().names.len())) } else { None };
            let rset = if check_rrna { rrna.as_deref() } else { None };
            let mut s = Instant::now();
            for b in crx {
                t.wait_in += s.elapsed();
                let s0 = Instant::now();
                let mut out = ResBatch::new();
                for &(w, key, st, en) in &b.items {
                    let wi = w as usize;
                    let seq = &b.data[st as usize..en as usize];
                    let v = judge(seq, k, rset);
                    if let Some(c) = counts.as_mut() {
                        c.basis[wi] += 1;
                        if let Verdict::Rrna(g) = v {
                            c.groups[wi][g as usize] += 1;
                        }
                    }
                    match v {
                        Verdict::Uninformative => uninf += 1,
                        Verdict::Rrna(_) => {}
                        Verdict::Keep => {
                            if keep_all || key < thr_n[wi].load(Relaxed) {
                                let os = out.data.len() as u32;
                                out.data.extend_from_slice(seq);
                                out.items.push((w, key, os, out.data.len() as u32));
                            }
                        }
                    }
                }
                t.busy += s0.elapsed();
                let s1 = Instant::now();
                if !out.items.is_empty() {
                    rtx.send(out).ok();
                }
                t.wait_out += s1.elapsed();
                s = Instant::now();
            }
            t.wait_in += s.elapsed();
            (uninf, counts, t)
        }));
    }
    drop(crx);
    drop(rtx);

    // --- main loop: barcode lookup + key + candidate test
    let mut tm = T::default();
    let mut wait1 = Duration::ZERO;
    let mut assigned = vec![0u64; nwells];
    let mut unmatched = 0u64;
    let mut total = 0u64;
    let mut cand = CandBatch::new();
    loop {
        let s = Instant::now();
        let b1 = rx1.recv().ok();
        wait1 += s.elapsed();
        let s = Instant::now();
        let b2 = rx2.recv().ok();
        tm.wait_in += s.elapsed();
        let (b1, b2) = match (b1, b2) {
            (Some(a), Some(b)) => (a, b),
            _ => break, // end, or count mismatch reported below
        };
        if b1.len() != b2.ends.len() {
            break;
        }
        let s0 = Instant::now();
        let mut start = 0u32;
        for (i, &code) in b1.iter().enumerate() {
            let end = b2.ends[i];
            let idx = total;
            total += 1;
            let s = start;
            start = end;
            let Some(&w) = bc_map.get(&code) else {
                unmatched += 1;
                continue;
            };
            let wi = w as usize;
            assigned[wi] += 1;
            let key = mix(p.seed ^ idx.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            if !all_cand && key >= thr_n[wi].load(Relaxed) {
                continue;
            }
            let cs = cand.data.len() as u32;
            cand.data.extend_from_slice(&b2.data[s as usize..end as usize]);
            cand.items.push((w, key, cs, cand.data.len() as u32));
            if cand.items.len() >= CAND_BATCH {
                let full = std::mem::replace(&mut cand, CandBatch::new());
                let s1 = Instant::now();
                ctx.send(full).ok();
                tm.wait_out += s1.elapsed();
            }
        }
        tm.busy += s0.elapsed();
    }
    if !cand.items.is_empty() {
        ctx.send(cand).ok();
    }
    drop(ctx);
    drop(rx1);
    drop(rx2);
    let (n1, t1) = h1.join().expect("R1 reader panicked")?;
    let (n2, t2) = h2.join().expect("R2 reader panicked")?;
    if n1 != n2 || n1 != total {
        bail!("R1 and R2 differ in record count (R1 {}, R2 {})", n1, n2);
    }
    let mut tc = T::default();
    let mut rej_u = 0u64;
    let mut counts = if check_rrna { Some(RrnaCounts::new(nwells, p.rrna.as_ref().unwrap().names.len())) } else { None };
    for h in chandles {
        let (u, c, t) = h.join().expect("checker panicked");
        rej_u += u;
        tc.add(&t);
        if let (Some(all), Some(c)) = (counts.as_mut(), c) {
            all.add(&c);
        }
    }
    let (mut store, heaps, tcol) = hc.join().expect("collector panicked");
    let t_end = t_phase.elapsed();
    for (w, heap) in heaps.into_iter().enumerate() {
        for (_, s) in heap.into_vec() {
            store.push(w as u32, &s);
        }
    }

    let mb = |b: u64| b as f64 / 1e6;
    let el = secs(t_end);
    let timing = vec![
        format!("phase A: {:.1}s, {:.2}M read pairs/s, {} checkers", el, total as f64 / el.max(1e-9) / 1e6, nw),
        format!("  R1 reader: busy {:.1}s (disk read {:.1}s, {:.0} MB), waiting to hand over {:.1}s",
            secs(t1.busy), io1.nanos.load(Relaxed) as f64 / 1e9, mb(io1.bytes.load(Relaxed)), secs(t1.wait_out)),
        format!("  R2 reader: busy {:.1}s (disk read {:.1}s, {:.0} MB), waiting to hand over {:.1}s",
            secs(t2.busy), io2.nanos.load(Relaxed) as f64 / 1e9, mb(io2.bytes.load(Relaxed)), secs(t2.wait_out)),
        format!("  main: busy {:.1}s, waiting for R1 {:.1}s, for R2 {:.1}s, for checkers {:.1}s",
            secs(tm.busy), secs(wait1), secs(tm.wait_in), secs(tm.wait_out)),
        format!("  checkers (sum of {}): busy {:.1}s, waiting for input {:.1}s, for collector {:.1}s",
            nw, secs(tc.busy), secs(tc.wait_in), secs(tc.wait_out)),
        format!("  collector: busy {:.1}s, waiting {:.1}s", secs(tcol.busy), secs(tcol.wait_in)),
    ];
    Ok(SampleResult {
        reads: store,
        assigned,
        total_pairs: total,
        unmatched,
        rrna: counts,
        rejected_uninformative: rej_u,
        timing,
    })
}

/// rRNA counts on the stored reads (no rRNA filter): basis = screened reads.
pub fn count_rrna(store: &ReadStore, nwells: usize, k: usize, rrna: &RrnaSet) -> RrnaCounts {
    use rayon::prelude::*;
    const CH: usize = 1 << 16;
    let n = store.len();
    let ng = rrna.names.len();
    (0..n.div_ceil(CH))
        .into_par_iter()
        .map(|c| {
            let mut rc = RrnaCounts::new(nwells, ng);
            for i in c * CH..((c + 1) * CH).min(n) {
                let w = store.well[i] as usize;
                rc.basis[w] += 1;
                if let Verdict::Rrna(g) = judge(store.get(i), k, Some(rrna)) {
                    rc.groups[w][g as usize] += 1;
                }
            }
            rc
        })
        .reduce(
            || RrnaCounts::new(nwells, ng),
            |mut a, b| {
                a.add(&b);
                a
            },
        )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn store_roundtrip() {
        let mut s = ReadStore::new();
        s.push(3, b"ACGT");
        s.push(1, b"");
        s.push(2, b"TTTTGGGG");
        assert_eq!(s.len(), 3);
        assert_eq!(s.get(0), b"ACGT");
        assert_eq!(s.get(1), b"");
        assert_eq!(s.get(2), b"TTTTGGGG");
        assert_eq!(s.well, vec![3, 1, 2]);
    }
}
