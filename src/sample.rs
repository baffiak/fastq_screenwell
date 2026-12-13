//! Single pass over R1+R2: exact barcode demultiplexing in memory and per-well
//! uniform random sampling of N informative, non-rRNA R2 reads.
//!
//! Sampling is bottom-N by a random key per read. A read whose key is not
//! below the well's current N-th smallest key can never be in the sample, so
//! it is discarded without any further work. Only the remaining candidates
//! (~N * (1 + ln(reads_in_well / N)) per well) are checked for rRNA, in worker
//! threads that own disjoint sets of wells. The result is an exact uniform
//! random sample of the non-rRNA reads of each well.

use crate::io::FastqReader;
use crate::kmer::{encode_barcode, for_each_canonical, low_complexity, mix};
use crate::table::KmerTable;
use anyhow::{bail, Result};
use crossbeam_channel::{bounded, Receiver, Sender};
use rustc_hash::FxHashMap;
use std::collections::BinaryHeap;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::Arc;

const BATCH: usize = 1 << 16;
const CAND_BATCH: usize = 4096;
const RRNA_STRIDE: usize = 3;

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
        Self { data: Vec::with_capacity(CAND_BATCH * 128), items: Vec::with_capacity(CAND_BATCH) }
    }
}

pub struct SampleResult {
    pub reads: Vec<Vec<Box<[u8]>>>, // per well
    pub assigned: Vec<u64>,
    pub total_pairs: u64,
    pub unmatched: u64,
    pub rejected_rrna: u64,
    pub rejected_uninformative: u64,
}

pub struct SampleParams<'a> {
    pub r1: &'a Path,
    pub r2: &'a Path,
    pub barcodes: &'a [u64],
    pub cb_len: usize,
    pub n: usize,
    pub k: usize,
    pub seed: u64,
    pub workers: usize,
    pub rrna: Option<Arc<KmerTable>>,
}

enum Verdict {
    Keep,
    Rrna,
    Uninformative,
}

fn judge(seq: &[u8], k: usize, rrna: Option<&KmerTable>) -> Verdict {
    let mut informative = false;
    let mut checked = 0u32;
    let mut hits = 0u32;
    for_each_canonical(seq, k, |p, x| {
        if low_complexity(x, k) {
            return;
        }
        informative = true;
        if let Some(t) = rrna {
            if p % RRNA_STRIDE == 0 {
                checked += 1;
                if t.get(x).is_some() {
                    hits += 1;
                }
            }
        }
    });
    if !informative {
        return Verdict::Uninformative;
    }
    if hits >= 2 && hits * 5 >= checked {
        return Verdict::Rrna;
    }
    Verdict::Keep
}

pub fn sample(p: SampleParams) -> Result<SampleResult> {
    let nwells = p.barcodes.len();
    let mut bc_map: FxHashMap<u64, u32> = FxHashMap::default();
    for (i, &b) in p.barcodes.iter().enumerate() {
        if bc_map.insert(b, i as u32).is_some() {
            bail!("duplicate barcode in samples sheet");
        }
    }
    let thresholds: Arc<Vec<AtomicU64>> = Arc::new((0..nwells).map(|_| AtomicU64::new(u64::MAX)).collect());

    // --- reader threads
    let (tx1, rx1): (Sender<Vec<u64>>, Receiver<Vec<u64>>) = bounded(8);
    let (tx2, rx2): (Sender<SeqBatch>, Receiver<SeqBatch>) = bounded(8);
    let cb_len = p.cb_len;
    let r1p = p.r1.to_path_buf();
    let r2p = p.r2.to_path_buf();
    let h1 = std::thread::spawn(move || -> Result<u64> {
        let mut r = FastqReader::new(&r1p)?;
        let mut seq = Vec::new();
        let mut b = Vec::with_capacity(BATCH);
        while r.next(&mut seq)? {
            let code = if seq.len() >= cb_len { encode_barcode(&seq[..cb_len]).unwrap_or(u64::MAX) } else { u64::MAX };
            b.push(code);
            if b.len() == BATCH {
                if tx1.send(std::mem::replace(&mut b, Vec::with_capacity(BATCH))).is_err() {
                    return Ok(r.n);
                }
            }
        }
        if !b.is_empty() {
            let _ = tx1.send(b);
        }
        Ok(r.n)
    });
    let h2 = std::thread::spawn(move || -> Result<u64> {
        let mut r = FastqReader::new(&r2p)?;
        let mut seq = Vec::new();
        let mut b = SeqBatch { data: Vec::with_capacity(BATCH * 128), ends: Vec::with_capacity(BATCH) };
        while r.next(&mut seq)? {
            b.data.extend_from_slice(&seq);
            b.ends.push(b.data.len() as u32);
            if b.ends.len() == BATCH {
                let nb = SeqBatch { data: Vec::with_capacity(BATCH * 128), ends: Vec::with_capacity(BATCH) };
                if tx2.send(std::mem::replace(&mut b, nb)).is_err() {
                    return Ok(r.n);
                }
            }
        }
        if !b.ends.is_empty() {
            let _ = tx2.send(b);
        }
        Ok(r.n)
    });

    // --- sampling workers (each owns wells with well % workers == id)
    let nw = p.workers.max(1);
    let mut wtx = Vec::with_capacity(nw);
    let mut whandles = Vec::with_capacity(nw);
    for id in 0..nw {
        let (tx, rx): (Sender<CandBatch>, Receiver<CandBatch>) = bounded(16);
        wtx.push(tx);
        let thr = thresholds.clone();
        let rrna = p.rrna.clone();
        let (n, k) = (p.n, p.k);
        whandles.push(std::thread::spawn(move || {
            let mut heaps: Vec<BinaryHeap<(u64, Box<[u8]>)>> = (0..nwells).map(|_| BinaryHeap::new()).collect();
            let (mut rej_r, mut rej_u) = (0u64, 0u64);
            for b in rx {
                for &(w, key, s, e) in &b.items {
                    let w = w as usize;
                    debug_assert_eq!(w % nw, id);
                    let h = &mut heaps[w];
                    if h.len() >= n && key >= h.peek().unwrap().0 {
                        continue;
                    }
                    let seq = &b.data[s as usize..e as usize];
                    match judge(seq, k, rrna.as_deref()) {
                        Verdict::Rrna => {
                            rej_r += 1;
                            continue;
                        }
                        Verdict::Uninformative => {
                            rej_u += 1;
                            continue;
                        }
                        Verdict::Keep => {}
                    }
                    h.push((key, seq.into()));
                    if h.len() > n {
                        h.pop();
                    }
                    if h.len() >= n {
                        thr[w].store(h.peek().unwrap().0, Relaxed);
                    }
                }
            }
            (heaps, rej_r, rej_u)
        }));
    }

    // --- main loop: barcode lookup + key + threshold test
    let mut assigned = vec![0u64; nwells];
    let mut unmatched = 0u64;
    let mut total = 0u64;
    let mut cand: Vec<CandBatch> = (0..nw).map(|_| CandBatch::new()).collect();
    loop {
        let b1 = rx1.recv().ok();
        let b2 = rx2.recv().ok();
        let (b1, b2) = match (b1, b2) {
            (None, None) => break,
            (Some(a), Some(b)) => (a, b),
            _ => break, // count mismatch reported below
        };
        if b1.len() != b2.ends.len() {
            break;
        }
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
            assigned[w as usize] += 1;
            let key = mix(p.seed ^ idx.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            if key >= thresholds[w as usize].load(Relaxed) {
                continue;
            }
            let wi = w as usize % nw;
            let c = &mut cand[wi];
            let cs = c.data.len() as u32;
            c.data.extend_from_slice(&b2.data[s as usize..end as usize]);
            c.items.push((w, key, cs, c.data.len() as u32));
            if c.items.len() >= CAND_BATCH {
                let full = std::mem::replace(c, CandBatch::new());
                wtx[wi].send(full).ok();
            }
        }
    }
    for (wi, c) in cand.into_iter().enumerate() {
        if !c.items.is_empty() {
            wtx[wi].send(c).ok();
        }
    }
    drop(wtx);
    drop(rx1);
    drop(rx2);
    let n1 = h1.join().expect("R1 reader panicked")?;
    let n2 = h2.join().expect("R2 reader panicked")?;
    if n1 != n2 || n1 != total {
        bail!("R1 and R2 differ in record count (R1 {}, R2 {})", n1, n2);
    }

    let mut reads: Vec<Vec<Box<[u8]>>> = (0..nwells).map(|_| Vec::new()).collect();
    let (mut rej_r, mut rej_u) = (0u64, 0u64);
    for h in whandles {
        let (heaps, r, u) = h.join().expect("sampling worker panicked");
        rej_r += r;
        rej_u += u;
        for (w, heap) in heaps.into_iter().enumerate() {
            if !heap.is_empty() {
                reads[w] = heap.into_iter().map(|(_, s)| s).collect();
            }
        }
    }
    Ok(SampleResult {
        reads,
        assigned,
        total_pairs: total,
        unmatched,
        rejected_rrna: rej_r,
        rejected_uninformative: rej_u,
    })
}
