//! Query-driven screening.
//!
//! The sampled reads (all wells pooled) are reduced to canonical minimizers and
//! stored in one hash table. Each genome FASTA is then streamed once and every
//! genome k-mer is looked up in that table: there is no genome index to build
//! or load, and a genome costs one sequential read of its FASTA. Per read and
//! genome the matched minimizers decide hit / no hit, and k-mers occurring more
//! than once in the genome mark multi-copy (multiple-hit) reads.

use crate::io::stream_fasta_pieces;
use crate::kmer::{for_each_canonical, minimizers};
use crate::table::{as_atomic_u8, sampled, KmerTable, SAMPLE_SHIFT};
use anyhow::Result;
use crossbeam_channel::bounded;
use rayon::prelude::*;
use rustc_hash::FxHashSet;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU8, Ordering::Relaxed};

const PIECE: usize = 1 << 20;
const PIECES_PER_BATCH: usize = 64;
const READ_CHUNK: usize = 4096;

pub struct ReadSet {
    pub well: Vec<u32>,
    pub offs: Vec<usize>, // len = reads + 1
    pub ids: Vec<u32>,
    pub table: KmerTable,
}

fn estimate(sampled_kmers: impl Iterator<Item = Vec<u64>>) -> usize {
    let mut set: FxHashSet<u64> = FxHashSet::default();
    for v in sampled_kmers {
        set.extend(v);
    }
    // distinct estimate with headroom for sampling noise
    ((set.len() << SAMPLE_SHIFT) as f64 * 1.15) as usize + (1 << 20)
}

pub fn build_readset(per_well: &[Vec<Box<[u8]>>], k: usize, w: usize) -> ReadSet {
    let mut seqs: Vec<&[u8]> = Vec::new();
    let mut well: Vec<u32> = Vec::new();
    for (wi, rs) in per_well.iter().enumerate() {
        for r in rs {
            seqs.push(r);
            well.push(wi as u32);
        }
    }
    // pass 1: minimizer counts + distinct estimate
    let res: Vec<(Vec<u32>, Vec<u64>)> = seqs
        .par_chunks(READ_CHUNK)
        .map(|chunk| {
            let (mut h, mut m) = (Vec::new(), Vec::new());
            let mut counts = Vec::with_capacity(chunk.len());
            let mut samp = Vec::new();
            for s in chunk {
                minimizers(s, k, w, &mut h, &mut m);
                counts.push(m.len() as u32);
                samp.extend(m.iter().copied().filter(|&x| sampled(x)));
            }
            (counts, samp)
        })
        .collect();
    let mut offs = Vec::with_capacity(seqs.len() + 1);
    offs.push(0usize);
    let mut samples = Vec::with_capacity(res.len());
    for (c, s) in res {
        for x in c {
            offs.push(offs.last().unwrap() + x as usize);
        }
        samples.push(s);
    }
    let table = KmerTable::with_expected(estimate(samples.into_iter()));
    // pass 2: insert, store slot ids
    let mut ids = vec![0u32; *offs.last().unwrap()];
    let mut slices: Vec<&mut [u32]> = Vec::new();
    let mut rest: &mut [u32] = &mut ids;
    for ci in 0..seqs.len().div_ceil(READ_CHUNK) {
        let a = ci * READ_CHUNK;
        let b = ((ci + 1) * READ_CHUNK).min(seqs.len());
        let (head, tail) = rest.split_at_mut(offs[b] - offs[a]);
        slices.push(head);
        rest = tail;
    }
    seqs.par_chunks(READ_CHUNK).zip(slices.into_par_iter()).for_each(|(chunk, out)| {
        let (mut h, mut m) = (Vec::new(), Vec::new());
        let mut o = 0;
        for s in chunk {
            minimizers(s, k, w, &mut h, &mut m);
            for &x in &m {
                out[o] = table.insert(x);
                o += 1;
            }
        }
    });
    ReadSet { well, offs, ids, table }
}

/// Stream FASTA files as batches of pieces through a reader thread; `f` is run
/// on each batch (in parallel by the caller).
fn for_fasta_batches<F: FnMut(&[Vec<u8>])>(paths: &[PathBuf], k: usize, mut f: F) -> Result<u64> {
    let (tx, rx) = bounded::<Vec<Vec<u8>>>(3);
    let paths = paths.to_vec();
    let h = std::thread::spawn(move || -> Result<u64> {
        let mut total = 0;
        let mut batch = Vec::with_capacity(PIECES_PER_BATCH);
        for p in &paths {
            total += stream_fasta_pieces(p, k, PIECE, |piece| {
                batch.push(piece);
                if batch.len() == PIECES_PER_BATCH {
                    let _ = tx.send(std::mem::replace(&mut batch, Vec::with_capacity(PIECES_PER_BATCH)));
                }
                Ok(())
            })?;
        }
        if !batch.is_empty() {
            let _ = tx.send(batch);
        }
        Ok(total)
    });
    for b in rx {
        f(&b);
    }
    h.join().expect("FASTA reader panicked")
}

/// k-mer set of FASTA files (rRNA database).
pub fn build_fasta_set(paths: &[PathBuf], k: usize) -> Result<KmerTable> {
    let mut samples = Vec::new();
    for_fasta_batches(paths, k, |b| {
        let s: Vec<u64> = b
            .par_iter()
            .flat_map_iter(|piece| {
                let mut v = Vec::new();
                for_each_canonical(piece, k, |_, x| {
                    if sampled(x) {
                        v.push(x)
                    }
                });
                v
            })
            .collect();
        samples.push(s);
    })?;
    let table = KmerTable::with_expected(estimate(samples.into_iter()));
    for_fasta_batches(paths, k, |b| {
        b.par_iter().for_each(|piece| {
            for_each_canonical(piece, k, |_, x| {
                table.insert(x);
            })
        });
    })?;
    Ok(table)
}

/// Mark read minimizers present in a genome (counter saturates at >= 2).
pub fn scan_genome(fasta: &Path, k: usize, table: &KmerTable, counters: &[AtomicU8]) -> Result<u64> {
    for_fasta_batches(&[fasta.to_path_buf()], k, |b| {
        b.par_iter().for_each(|piece| {
            for_each_canonical(piece, k, |_, x| {
                if let Some(id) = table.get(x) {
                    let c = &counters[id as usize];
                    if c.load(Relaxed) < 2 {
                        c.fetch_add(1, Relaxed);
                    }
                }
            })
        });
    })
}

/// Per-read status for one genome: 0 = no hit, 1 = one hit, 2 = multiple hits.
pub fn classify(rs: &ReadSet, counters: &[u8], min_frac: f64) -> Vec<u8> {
    (0..rs.well.len())
        .into_par_iter()
        .map(|i| {
            let ids = &rs.ids[rs.offs[i]..rs.offs[i + 1]];
            let m = ids.len();
            if m == 0 {
                return 0;
            }
            let (mut c, mut multi) = (0usize, 0usize);
            for &id in ids {
                let v = counters[id as usize];
                if v >= 1 {
                    c += 1;
                    if v >= 2 {
                        multi += 1;
                    }
                }
            }
            let need = ((min_frac * m as f64).ceil() as usize).max(m.min(2));
            if c >= need {
                if multi * 2 > c {
                    2
                } else {
                    1
                }
            } else {
                0
            }
        })
        .collect()
}

pub fn screen_genome(rs: &ReadSet, fasta: &Path, k: usize, min_frac: f64, counters: &mut Vec<u8>) -> Result<(Vec<u8>, u64)> {
    counters.clear();
    counters.resize(rs.table.capacity(), 0);
    let bases = scan_genome(fasta, k, &rs.table, as_atomic_u8(counters))?;
    Ok((classify(rs, counters, min_frac), bases))
}
