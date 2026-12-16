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
use crate::sample::ReadStore;
use crate::table::{as_atomic_u8, sampled, zeroed_atomic_u16, KmerTable, SAMPLE_SHIFT};
use anyhow::{bail, Result};
use crossbeam_channel::bounded;
use rayon::prelude::*;
use rustc_hash::FxHashSet;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU16, AtomicU8, Ordering::Relaxed};

const PIECE: usize = 1 << 20;
const PIECES_PER_BATCH: usize = 64;
const READ_CHUNK: usize = 4096;
pub const MAX_GROUPS: usize = 16;

pub struct ReadSet {
    pub offs: Vec<usize>, // len = reads + 1
    pub ids: Vec<u32>,
    pub table: KmerTable,
}

impl ReadSet {
    pub fn reads(&self) -> usize {
        self.offs.len() - 1
    }
}

fn estimate(sampled_kmers: impl Iterator<Item = Vec<u64>>) -> usize {
    let mut set: FxHashSet<u64> = FxHashSet::default();
    for v in sampled_kmers {
        set.extend(v);
    }
    // distinct estimate with headroom for sampling noise
    ((set.len() << SAMPLE_SHIFT) as f64 * 1.15) as usize + (1 << 20)
}

pub fn build_readset(store: &ReadStore, k: usize, w: usize) -> ReadSet {
    let n = store.len();
    let nchunks = n.div_ceil(READ_CHUNK);
    let range = |c: usize| c * READ_CHUNK..((c + 1) * READ_CHUNK).min(n);
    // pass 1: minimizer counts + distinct estimate
    let res: Vec<(Vec<u32>, Vec<u64>)> = (0..nchunks)
        .into_par_iter()
        .map(|c| {
            let (mut h, mut m) = (Vec::new(), Vec::new());
            let mut counts = Vec::with_capacity(READ_CHUNK);
            let mut samp = Vec::new();
            for i in range(c) {
                minimizers(store.get(i), k, w, &mut h, &mut m);
                counts.push(m.len() as u32);
                samp.extend(m.iter().copied().filter(|&x| sampled(x)));
            }
            (counts, samp)
        })
        .collect();
    let mut offs = Vec::with_capacity(n + 1);
    offs.push(0usize);
    let mut samples = Vec::with_capacity(res.len());
    for (c, s) in res {
        for x in c {
            offs.push(offs.last().unwrap() + x as usize);
        }
        samples.push(s);
    }
    let table = KmerTable::with_expected(estimate(samples.into_iter()));
    if table.capacity() > (1usize << 32) {
        crate::log::fatal(&format!(
            "read minimizer table needs {} slots; slot ids are 32-bit (max {})",
            table.capacity(),
            1u64 << 32
        ));
    }
    // pass 2: insert, store slot ids
    let mut ids = vec![0u32; *offs.last().unwrap()];
    let mut slices: Vec<&mut [u32]> = Vec::with_capacity(nchunks);
    let mut rest: &mut [u32] = &mut ids;
    for c in 0..nchunks {
        let r = range(c);
        let (head, tail) = rest.split_at_mut(offs[r.end] - offs[r.start]);
        slices.push(head);
        rest = tail;
    }
    slices.into_par_iter().enumerate().for_each(|(c, out)| {
        let (mut h, mut m) = (Vec::new(), Vec::new());
        let mut o = 0;
        for i in range(c) {
            minimizers(store.get(i), k, w, &mut h, &mut m);
            for &x in &m {
                out[o] = table.insert(x);
                o += 1;
            }
        }
    });
    ReadSet { offs, ids, table }
}

/// Stream FASTA files as batches of (group, piece) through a reader thread; `f`
/// is run on each batch (in parallel by the caller).
fn for_fasta_batches<F: FnMut(&[(u16, Vec<u8>)])>(paths: &[(PathBuf, u16)], k: usize, mut f: F) -> Result<u64> {
    let (tx, rx) = bounded::<Vec<(u16, Vec<u8>)>>(3);
    let paths = paths.to_vec();
    let h = std::thread::spawn(move || -> Result<u64> {
        let mut total = 0;
        let mut batch = Vec::with_capacity(PIECES_PER_BATCH);
        for (p, g) in &paths {
            total += stream_fasta_pieces(p, k, PIECE, |piece| {
                batch.push((*g, piece));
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

/// rRNA k-mer set. Each k-mer stores a bitmask of every group it occurs in.
pub struct RrnaSet {
    pub table: KmerTable,
    groups: Vec<AtomicU16>,
    pub names: Vec<String>,
    pub files: Vec<usize>, // files per group
}

impl RrnaSet {
    /// Group bitmask of a k-mer (0 = not in the set).
    #[inline]
    pub fn lookup(&self, kmer: u64) -> u16 {
        match self.table.get(kmer) {
            Some(id) => self.groups[id as usize].load(Relaxed),
            None => 0,
        }
    }
}

/// Group of an rRNA FASTA: every `mtDNA_*` file is "mtDNA"; other files are
/// named after the file, without `silva-`/`rfam-`, `-database` and `-idNN`
/// (silva-euk-18s-id95.fasta -> euk-18s).
pub fn group_name(path: &Path) -> String {
    let f = path.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    if f.starts_with("mtDNA_") {
        return "mtDNA".into();
    }
    let mut s = f.as_str();
    s = s.strip_suffix(".gz").unwrap_or(s);
    for ext in [".fasta", ".fa", ".fna", ".fas"] {
        if let Some(x) = s.strip_suffix(ext) {
            s = x;
            break;
        }
    }
    for pre in ["silva-", "rfam-"] {
        if let Some(x) = s.strip_prefix(pre) {
            s = x;
            break;
        }
    }
    let mut name = s.replace("-database", "");
    if let Some(pos) = name.rfind("-id") {
        let tail = &name[pos + 3..];
        if !tail.is_empty() && tail.bytes().all(|b| b.is_ascii_digit()) {
            name.truncate(pos);
        }
    }
    name
}

/// rRNA k-mer set with groups (group order = first appearance in `paths`).
pub fn build_rrna_set(paths: &[PathBuf], k: usize) -> Result<RrnaSet> {
    let mut names: Vec<String> = Vec::new();
    let mut files: Vec<usize> = Vec::new();
    let mut tagged = Vec::with_capacity(paths.len());
    for p in paths {
        let g = group_name(p);
        let gi = match names.iter().position(|n| *n == g) {
            Some(i) => i,
            None => {
                names.push(g);
                files.push(0);
                names.len() - 1
            }
        };
        files[gi] += 1;
        tagged.push((p.clone(), gi as u16));
    }
    if names.len() > MAX_GROUPS {
        bail!("{} rRNA groups ({}); at most {} are supported", names.len(), names.join(", "), MAX_GROUPS);
    }
    let mut samples = Vec::new();
    for_fasta_batches(&tagged, k, |b| {
        let s: Vec<u64> = b
            .par_iter()
            .flat_map_iter(|(_, piece)| {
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
    let groups = zeroed_atomic_u16(table.capacity());
    for_fasta_batches(&tagged, k, |b| {
        b.par_iter().for_each(|(g, piece)| {
            let bit = 1u16 << g;
            for_each_canonical(piece, k, |_, x| {
                let id = table.insert(x) as usize;
                if groups[id].load(Relaxed) & bit == 0 {
                    groups[id].fetch_or(bit, Relaxed);
                }
            })
        });
    })?;
    Ok(RrnaSet { table, groups, names, files })
}

/// Mark read minimizers present in a genome (counter saturates at >= 2).
pub fn scan_genome(fasta: &Path, k: usize, table: &KmerTable, counters: &[AtomicU8]) -> Result<u64> {
    for_fasta_batches(&[(fasta.to_path_buf(), 0)], k, |b| {
        b.par_iter().for_each(|(_, piece)| {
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
    (0..rs.reads())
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
