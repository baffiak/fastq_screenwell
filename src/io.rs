//! FASTQ / FASTA readers (plain or gzip), sample sheet and genome config parsing.

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::Arc;
use std::time::Instant;

const BUF: usize = 4 << 20;

/// Bytes read from disk and time spent in the read calls (disk / page cache),
/// as opposed to decompression and parsing.
#[derive(Default)]
pub struct IoStats {
    pub bytes: AtomicU64,
    pub nanos: AtomicU64,
}

struct TimedFile {
    f: File,
    st: Arc<IoStats>,
}

impl Read for TimedFile {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let t = Instant::now();
        let n = self.f.read(buf)?;
        self.st.nanos.fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
        self.st.bytes.fetch_add(n as u64, Relaxed);
        Ok(n)
    }
}

pub fn open_any_with(path: &Path, buf: usize) -> Result<(Box<dyn BufRead + Send>, Arc<IoStats>)> {
    let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);
    let st = Arc::new(IoStats::default());
    let f = TimedFile { f: File::open(path)?, st: st.clone() };
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok((Box::new(BufReader::with_capacity(buf, MultiGzDecoder::new(BufReader::with_capacity(buf, f)))), st))
    } else {
        Ok((Box::new(BufReader::with_capacity(buf, f)), st))
    }
}

pub fn open_any(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    Ok(open_any_with(path, BUF)?.0)
}

/// 4-line FASTQ reader; `next` fills `seq` and returns false at EOF.
/// Blank lines between records are skipped. Line 1 must start with '@' and
/// line 3 with '+'; the quality line is not checked (it may be empty).
pub struct FastqReader {
    r: Box<dyn BufRead + Send>,
    line: Vec<u8>,
    pub path: PathBuf,
    pub n: u64,
    pub io: Arc<IoStats>,
}

impl FastqReader {
    pub fn new(path: &Path) -> Result<Self> {
        Self::with_buf(path, BUF)
    }

    pub fn with_buf(path: &Path, buf: usize) -> Result<Self> {
        let (r, io) = open_any_with(path, buf)?;
        Ok(Self { r, line: Vec::with_capacity(512), path: path.to_path_buf(), n: 0, io })
    }

    #[inline]
    fn read_line(&mut self) -> Result<usize> {
        self.line.clear();
        Ok(self.r.read_until(b'\n', &mut self.line)?)
    }

    pub fn next(&mut self, seq: &mut Vec<u8>) -> Result<bool> {
        loop {
            if self.read_line()? == 0 {
                return Ok(false);
            }
            if !self.line.iter().all(|&b| matches!(b, b'\n' | b'\r' | b' ' | b'\t')) {
                break;
            }
        }
        if self.line[0] != b'@' {
            bail!("{}: record {} does not start with '@'", self.path.display(), self.n + 1);
        }
        if self.read_line()? == 0 {
            bail!("{}: truncated record {}", self.path.display(), self.n + 1);
        }
        seq.clear();
        let mut s = &self.line[..];
        while let Some((&last, rest)) = s.split_last() {
            if last == b'\n' || last == b'\r' {
                s = rest;
            } else {
                break;
            }
        }
        seq.extend_from_slice(s);
        if self.read_line()? == 0 {
            bail!("{}: truncated record {}", self.path.display(), self.n + 1);
        }
        if self.line[0] != b'+' {
            bail!("{}: record {}: third line does not start with '+'", self.path.display(), self.n + 1);
        }
        self.read_line()?; // quality: not checked, may be empty or missing at EOF
        self.n += 1;
        Ok(true)
    }
}

/// Stream a genome as overlapping pieces (piece_len + k-1 overlap) per contig.
/// `path` is a FASTA (plain/gzip) or a bwa index `.pac` file.
pub fn stream_fasta_pieces<F: FnMut(Vec<u8>) -> Result<()>>(
    path: &Path,
    k: usize,
    piece_len: usize,
    mut emit: F,
) -> Result<u64> {
    if path.extension().is_some_and(|e| e == "pac") {
        return stream_bwa_pieces(path, k, piece_len, emit);
    }
    let mut r = open_any(path)?;
    let mut line = Vec::with_capacity(1024);
    let mut cur: Vec<u8> = Vec::with_capacity(piece_len + 1024);
    let mut total = 0u64;
    loop {
        line.clear();
        let n = r.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        if line[0] == b'>' {
            if cur.len() >= k {
                emit(std::mem::replace(&mut cur, Vec::with_capacity(piece_len + 1024)))?;
            } else {
                cur.clear();
            }
            continue;
        }
        let mut s = &line[..];
        while let Some((&last, rest)) = s.split_last() {
            if last == b'\n' || last == b'\r' || last == b' ' {
                s = rest;
            } else {
                break;
            }
        }
        total += s.len() as u64;
        cur.extend_from_slice(s);
        if cur.len() >= piece_len {
            let tail = cur[cur.len() + 1 - k..].to_vec();
            let mut next = Vec::with_capacity(piece_len + 1024);
            next.extend_from_slice(&tail);
            emit(std::mem::replace(&mut cur, next))?;
        }
    }
    if cur.len() >= k {
        emit(cur)?;
    }
    Ok(total)
}

fn parse_nums(line: &str, what: &Path) -> Result<Vec<i64>> {
    line.split_whitespace()
        .map(|t| t.parse::<i64>().with_context(|| format!("bad number '{}' in {}", t, what.display())))
        .collect()
}

/// Decode a bwa index (.pac 2-bit sequence, .ann contigs, .amb N runs).
fn stream_bwa_pieces<F: FnMut(Vec<u8>) -> Result<()>>(
    pac_path: &Path,
    k: usize,
    piece_len: usize,
    mut emit: F,
) -> Result<u64> {
    let ann_path = pac_path.with_extension("ann");
    let amb_path = pac_path.with_extension("amb");
    let ann = std::fs::read_to_string(&ann_path).with_context(|| format!("cannot read {}", ann_path.display()))?;
    let amb = std::fs::read_to_string(&amb_path).with_context(|| format!("cannot read {}", amb_path.display()))?;
    let mut al = ann.lines();
    let head = parse_nums(al.next().unwrap_or(""), &ann_path)?;
    if head.len() < 2 {
        bail!("bad header in {}", ann_path.display());
    }
    let (l_pac, n_seqs) = (head[0] as u64, head[1] as usize);
    let mut contigs = Vec::with_capacity(n_seqs);
    for _ in 0..n_seqs {
        al.next(); // gi name anno
        let v = parse_nums(al.next().unwrap_or(""), &ann_path)?;
        if v.len() < 2 {
            bail!("truncated {}", ann_path.display());
        }
        contigs.push((v[0] as u64, v[1] as u64));
    }
    let mut ml = amb.lines();
    let mh = parse_nums(ml.next().unwrap_or(""), &amb_path)?;
    let n_holes = *mh.get(2).unwrap_or(&0) as usize;
    let mut holes = Vec::with_capacity(n_holes);
    for _ in 0..n_holes {
        let t: Vec<&str> = ml.next().unwrap_or("").split_whitespace().collect();
        if t.len() < 2 {
            bail!("truncated {}", amb_path.display());
        }
        holes.push((t[0].parse::<u64>()?, t[1].parse::<u64>()?));
    }
    holes.sort_unstable();
    let pac = std::fs::read(pac_path).with_context(|| format!("cannot read {}", pac_path.display()))?;
    if (pac.len() as u64) * 4 < l_pac {
        bail!("{} shorter than {} bases declared in {}", pac_path.display(), l_pac, ann_path.display());
    }
    const B: [u8; 4] = *b"ACGT";
    let mut hi = 0usize;
    for &(off, len) in &contigs {
        let end = off + len;
        let mut a = off;
        while a < end {
            let b = (a + piece_len as u64).min(end);
            let ext = (b + k as u64 - 1).min(end); // overlap into next piece
            let mut piece: Vec<u8> = (a..ext).map(|l| B[((pac[(l >> 2) as usize] >> ((!l & 3) << 1)) & 3) as usize]).collect();
            while hi < holes.len() && holes[hi].0 + holes[hi].1 <= a {
                hi += 1;
            }
            let mut h = hi;
            while h < holes.len() && holes[h].0 < ext {
                let (hs, hl) = holes[h];
                for l in hs.max(a)..(hs + hl).min(ext) {
                    piece[(l - a) as usize] = b'N';
                }
                h += 1;
            }
            if piece.len() >= k {
                emit(piece)?;
            }
            a = b;
        }
    }
    Ok(l_pac)
}

pub struct Well {
    pub name: String,
    pub barcode: String,
}

/// Samples sheet: comma / semicolon / tab delimited, latin-1 tolerated.
pub fn read_samples(path: &Path, id_col: &str, idx_col: &str) -> Result<Vec<Well>> {
    let bytes = std::fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    let text: String = bytes.iter().map(|&b| b as char).collect(); // latin-1
    let first = text.lines().next().unwrap_or("");
    let delim = if first.contains(',') {
        b','
    } else if first.contains(';') {
        b';'
    } else if first.contains('\t') {
        b'\t'
    } else {
        bail!("unknown delimiter in {}", path.display());
    };
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(delim)
        .flexible(true)
        .trim(csv::Trim::All)
        .from_reader(text.as_bytes());
    let headers: Vec<String> = rdr.headers()?.iter().map(|s| s.trim_start_matches('\u{feff}').to_string()).collect();
    let find = |c: &str| headers.iter().position(|h| h == c);
    let (Some(ci), Some(bi)) = (find(id_col), find(idx_col)) else {
        bail!("columns '{}' and '{}' required in {}; available: {:?}", id_col, idx_col, path.display(), headers);
    };
    let mut out = vec![];
    for rec in rdr.records() {
        let rec = rec?;
        let name = rec.get(ci).unwrap_or("").to_string();
        let bc = rec.get(bi).unwrap_or("").to_uppercase();
        if name.is_empty() && bc.is_empty() {
            continue;
        }
        if name.is_empty() || bc.is_empty() {
            bail!("empty sample ID or barcode in {}: {:?}", path.display(), rec);
        }
        out.push(Well { name, barcode: bc });
    }
    if out.is_empty() {
        bail!("no samples in {}", path.display());
    }
    Ok(out)
}

pub struct Genome {
    pub name: String,
    pub fasta: PathBuf,
}

/// Genome list. Accepts fastq_screen conf lines (`DATABASE <name> <path>`) or
/// two-column `<name> <path>` lines. The path is a bwa index prefix (sequence read
/// from prefix.pac/.ann/.amb) or a FASTA (path itself, or path + .fa/.fasta/.fna[.gz]).
pub fn read_genomes(path: &Path) -> Result<Vec<Genome>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    let base = path.parent().unwrap_or(Path::new("."));
    let mut out: Vec<Genome> = vec![];
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let t: Vec<&str> = line.split_whitespace().collect();
        let (name, p) = if t[0] == "DATABASE" {
            if t.len() < 3 {
                bail!("bad DATABASE line in {}: {}", path.display(), line);
            }
            (t[1], t[2])
        } else if t.len() == 2 {
            (t[0], t[1])
        } else {
            continue; // other fastq_screen directives (BWA, THREADS, ...)
        };
        let p0 = if Path::new(p).is_absolute() { PathBuf::from(p) } else { base.join(p) };
        let pac = PathBuf::from(format!("{}.pac", p0.display()));
        if pac.is_file() {
            if out.iter().any(|g| g.name == name) {
                bail!("duplicate genome name '{}' in {}", name, path.display());
            }
            out.push(Genome { name: name.to_string(), fasta: pac });
            continue;
        }
        let mut cands = vec![p0.clone()];
        for ext in [".fa", ".fasta", ".fna", ".fa.gz", ".fasta.gz", ".fna.gz"] {
            cands.push(PathBuf::from(format!("{}{}", p0.display(), ext)));
        }
        let Some(fa) = cands.iter().find(|c| c.is_file()) else {
            bail!("genome '{}': no bwa index ({}) or FASTA found; tried {:?}", name, pac.display(), cands);
        };
        if out.iter().any(|g| g.name == name) {
            bail!("duplicate genome name '{}' in {}", name, path.display());
        }
        out.push(Genome { name: name.to_string(), fasta: fa.clone() });
    }
    if out.is_empty() {
        bail!("no genomes in {}", path.display());
    }
    Ok(out)
}
