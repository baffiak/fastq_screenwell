mod io;
mod kmer;
mod report;
mod sample;
mod screen;
mod table;

use anyhow::{bail, Context, Result};
use clap::Parser;
use std::fs::OpenOptions;
use std::io::Write;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

/// Per-well contamination screen for pooled BRB-seq / DRUG-seq data.
///
/// One pass over R1+R2 demultiplexes by exact R1 barcode match and draws a
/// uniform random sample of N non-rRNA cDNA (R2) reads per well. All sampled
/// reads are screened together against every genome; each genome FASTA is
/// streamed once (no aligner index is built or loaded).
#[derive(Parser)]
#[command(version)]
struct Args {
    /// R1 FASTQ(.gz): cell barcode at the 5' end
    #[arg(long = "R1")]
    r1: PathBuf,
    /// R2 FASTQ(.gz): cDNA read (screened)
    #[arg(long = "R2")]
    r2: PathBuf,
    /// Samples sheet (comma, semicolon or tab delimited)
    #[arg(long)]
    samples: PathBuf,
    /// fastq_screen conf (DATABASE name path) or "name path" lines.
    /// path = bwa index prefix (as in fastq_screen) or a FASTA
    #[arg(long)]
    conf: PathBuf,
    /// rRNA FASTA(s), e.g. SortMeRNA database; reads matching it are excluded before sampling
    #[arg(long, num_args = 1..)]
    rrna: Vec<PathBuf>,
    /// Sample ID column
    #[arg(long = "sampleID", default_value = "SampleID")]
    sample_id: String,
    /// Barcode column
    #[arg(long, default_value = "Index")]
    index: String,
    /// Reads sampled per well
    #[arg(long, default_value_t = 100_000)]
    subset: usize,
    #[arg(long, default_value_t = 8)]
    threads: usize,
    /// Output directory
    #[arg(long, default_value = "qc/fastq_screen")]
    outdir: PathBuf,
    /// k-mer length (15-31)
    #[arg(long, default_value_t = 25)]
    kmer: usize,
    /// Minimizer window (k-mers)
    #[arg(long, default_value_t = 8)]
    window: usize,
    /// Fraction of a read's minimizers that must be found in a genome to call a hit
    #[arg(long, default_value_t = 0.3)]
    min_frac: f64,
    /// Random seed for sampling
    #[arg(long, default_value_t = 42)]
    seed: u64,
}

struct Log {
    f: std::fs::File,
    t0: Instant,
}

impl Log {
    fn msg(&mut self, m: &str) {
        let line = format!("[{:>8.1}s] {}", self.t0.elapsed().as_secs_f64(), m);
        eprintln!("{line}");
        let _ = writeln!(self.f, "{line}");
    }
}

fn main() -> Result<()> {
    let a = Args::parse();
    if !(15..=31).contains(&a.kmer) {
        bail!("--kmer must be 15-31");
    }
    if a.window == 0 || a.subset == 0 {
        bail!("--window and --subset must be > 0");
    }
    for p in [&a.r1, &a.r2, &a.samples, &a.conf].into_iter().chain(a.rrna.iter()) {
        if !p.is_file() {
            bail!("file not found: {}", p.display());
        }
    }
    let threads = a.threads.max(1);
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global()?;
    std::fs::create_dir_all(&a.outdir).with_context(|| format!("cannot create {}", a.outdir.display()))?;
    let t0 = Instant::now();
    let mut log = Log {
        f: OpenOptions::new().create(true).write(true).truncate(true).open(a.outdir.join("fastq_screenwell.log"))?,
        t0,
    };
    log.msg(&format!("fastq_screenwell {}  args: {}", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ")));

    // --- inputs
    let wells = io::read_samples(&a.samples, &a.sample_id, &a.index)?;
    let cb_len = wells[0].barcode.len();
    if wells.iter().any(|w| w.barcode.len() != cb_len) {
        bail!("barcodes in {} have different lengths", a.samples.display());
    }
    let mut codes = Vec::with_capacity(wells.len());
    for w in &wells {
        codes.push(kmer::encode_barcode(w.barcode.as_bytes()).with_context(|| format!("barcode '{}' ({}) is not ACGT", w.barcode, w.name))?);
    }
    let genomes = io::read_genomes(&a.conf)?;
    log.msg(&format!("{} wells, barcode length {}; {} genomes: {}", wells.len(), cb_len, genomes.len(),
        genomes.iter().map(|g| format!("{}={}", g.name, g.fasta.display())).collect::<Vec<_>>().join(", ")));

    // --- rRNA k-mer set
    let rrna = if a.rrna.is_empty() {
        log.msg("no --rrna given: rRNA reads are not excluded");
        None
    } else {
        let t = screen::build_fasta_set(&a.rrna, a.kmer)?;
        log.msg(&format!("rRNA k-mer set: {} distinct {}-mers", t.len(), a.kmer));
        Some(Arc::new(t))
    };

    // --- demultiplex + sample
    let workers = threads.saturating_sub(3).max(1);
    let s = sample::sample(sample::SampleParams {
        r1: &a.r1,
        r2: &a.r2,
        barcodes: &codes,
        cb_len,
        n: a.subset,
        k: a.kmer,
        seed: a.seed,
        workers,
        rrna,
    })?;
    let assigned_total: u64 = s.assigned.iter().sum();
    let sampled_total: usize = s.reads.iter().map(|r| r.len()).sum();
    log.msg(&format!(
        "{} read pairs; {} assigned to wells ({:.1}%), {} unmatched; sampled {} reads; rejected candidates: {} rRNA, {} low-complexity/short",
        s.total_pairs, assigned_total, assigned_total as f64 * 100.0 / s.total_pairs.max(1) as f64, s.unmatched,
        sampled_total, s.rejected_rrna, s.rejected_uninformative
    ));

    // --- read minimizer table
    let rs = screen::build_readset(&s.reads, a.kmer, a.window);
    log.msg(&format!("read minimizer table: {} distinct minimizers ({} slots)", rs.table.len(), rs.table.capacity()));
    drop(s.reads);

    // --- genomes
    let mut counters = Vec::new();
    let mut status = Vec::with_capacity(genomes.len());
    for g in &genomes {
        let tg = Instant::now();
        let (st, bases) = screen::screen_genome(&rs, &g.fasta, a.kmer, a.min_frac, &mut counters)?;
        let hit = st.iter().filter(|&&x| x > 0).count();
        log.msg(&format!("{}: {} bp scanned in {:.1}s; {:.2}% of sampled reads hit", g.name, bases, tg.elapsed().as_secs_f64(),
            hit as f64 * 100.0 / st.len().max(1) as f64));
        status.push(st);
    }

    // --- outputs
    let res = report::Results::new(
        wells.iter().map(|w| w.name.clone()).collect(),
        wells.iter().map(|w| w.barcode.clone()).collect(),
        s.assigned.clone(),
        genomes.iter().map(|g| g.name.clone()).collect(),
        &rs.well,
        &status,
    );
    let tsv = a.outdir.join("fastq_screenwell.tsv");
    std::fs::write(&tsv, res.tsv())?;
    let summary = vec![
        ("R1".into(), a.r1.display().to_string()),
        ("R2".into(), a.r2.display().to_string()),
        ("Samples".into(), format!("{} ({} wells)", a.samples.display(), wells.len())),
        ("Read pairs".into(), format!("{} total, {} assigned ({:.1}%, exact barcode match)", s.total_pairs, assigned_total,
            assigned_total as f64 * 100.0 / s.total_pairs.max(1) as f64)),
        ("Sampling".into(), format!("{} random reads per well{}; {} reads screened",
            a.subset, if a.rrna.is_empty() { "" } else { ", rRNA excluded" }, sampled_total)),
        ("rRNA database".into(), if a.rrna.is_empty() { "none".into() } else { a.rrna.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(", ") }),
        ("Genomes".into(), genomes.iter().map(|g| g.name.clone()).collect::<Vec<_>>().join(", ")),
        ("Hit rule".into(), format!("k={} minimizers (w={}); hit if >= {:.0}% of a read's minimizers are in the genome; multiple hits if most matched k-mers are multi-copy", a.kmer, a.window, a.min_frac * 100.0)),
        ("Run time".into(), format!("{:.1} s", t0.elapsed().as_secs_f64())),
    ];
    let html = a.outdir.join("fastq_screenwell_report.html");
    std::fs::write(&html, report::html(&res, &summary, a.subset))?;
    log.msg(&format!("wrote {} and {}", tsv.display(), html.display()));
    Ok(())
}
