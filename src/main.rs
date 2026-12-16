mod io;
mod kmer;
mod log;
mod report;
mod sample;
mod screen;
mod table;

use anyhow::{bail, Context, Result};
use clap::Parser;
use std::fs::OpenOptions;
use std::io::IsTerminal;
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
    /// Reads screened per well; -1 = all reads
    #[arg(long, default_value_t = 100_000, allow_negative_numbers = true)]
    subset: i64,
    /// Do not remove rRNA reads before screening (rRNA is counted on the screened reads)
    #[arg(long = "no-rrna-filter")]
    no_rrna_filter: bool,
    /// --subset -1: continue after the memory prediction without asking
    #[arg(long)]
    yes: bool,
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

fn main() {
    if let Err(e) = run() {
        log::fatal(&format!("{e:#}"));
    }
}

/// Memory prediction (GB) for each stage, from the first reads of R2 and its size.
struct MemPlan {
    rrna: f64,
    phase_a: f64,
    table: f64,
    genomes: f64,
}

fn predict_memory(a: &Args, n: Option<usize>, nwells: usize, ngenomes: usize, rrna_gb: f64) -> Result<MemPlan> {
    const PROBE: u64 = 200_000;
    let mut r = io::FastqReader::with_buf(&a.r2, 64 << 10)?;
    let mut seq = Vec::new();
    let (mut h, mut m) = (Vec::new(), Vec::new());
    let (mut bases, mut mins) = (0u64, 0u64);
    let mut distinct = rustc_hash::FxHashSet::default();
    let mut d_quarter = 0usize;
    while r.n < PROBE && r.next(&mut seq)? {
        bases += seq.len() as u64;
        kmer::minimizers(&seq, a.kmer, a.window, &mut h, &mut m);
        mins += m.len() as u64;
        distinct.extend(m.iter().copied());
        if r.n == PROBE / 4 {
            d_quarter = distinct.len();
        }
    }
    let probed = r.n.max(1);
    let at_eof = r.n < PROBE;
    let size = std::fs::metadata(&a.r2)?.len();
    let used = r.io.bytes.load(std::sync::atomic::Ordering::Relaxed).max(1);
    let n_file = if at_eof { probed as f64 } else { size as f64 * probed as f64 / used as f64 };
    let len = bases as f64 / probed as f64;
    let mpr = mins as f64 / probed as f64;
    // reads kept for screening (upper bound: every read of the file)
    let reads = match n {
        None => n_file,
        Some(n) => (n as f64 * nwells as f64).min(n_file),
    };
    // distinct minimizers grow as reads^b; b from the probe (1/4 vs all of it)
    let d = distinct.len().max(1) as f64;
    let b = if at_eof || d_quarter == 0 { 1.0 } else { ((d / d_quarter as f64).ln() / 4f64.ln()).clamp(0.3, 1.0) };
    let distinct_est = d * (reads / probed as f64).powf(b);
    let slots = ((distinct_est * 1.15 + (1u64 << 20) as f64) * 2.0).max(65536.0) as u64;
    let slots = slots.next_power_of_two() as f64;
    let gb = |x: f64| x / 1e9;
    let seqs = gb(match n {
        None => reads * (len + 16.0),                // read store
        Some(_) => reads * (len + 40.0 + len + 16.0), // per-read heap entries + read store
    });
    let ids = gb(reads * (mpr * 4.0 + 8.0));
    let table = gb(slots * 8.0);
    let counters = gb(slots);
    let status = gb(reads * ngenomes as f64);
    let plan = MemPlan {
        rrna: rrna_gb,
        phase_a: rrna_gb + seqs,
        table: rrna_gb + seqs + ids + table,
        genomes: rrna_gb + ids + table + counters + status,
    };
    log::msg(&format!(
        "memory prediction (first {} reads of R2 + file size): ~{:.0} reads in R2, {:.0} bp/read, {:.1} minimizers/read; {:.0} reads screened, ~{:.0} distinct minimizers (growth exponent {:.2}), {:.0} table slots",
        probed, n_file, len, mpr, reads, distinct_est, b, slots
    ));
    log::msg(&format!(
        "  predicted peak: rRNA set {:.1} GB; FASTQ pass {:.1} GB; minimizer table {:.1} GB; genome scans {:.1} GB",
        plan.rrna, plan.phase_a, plan.table, plan.genomes
    ));
    if slots > (1u64 << 32) as f64 {
        log::msg("  the predicted minimizer table exceeds the 32-bit slot ids; the run stops if the real table is that large");
    }
    Ok(plan)
}

fn confirm(a: &Args) -> Result<()> {
    if a.yes {
        log::msg("  --yes given: continuing");
        return Ok(());
    }
    if !std::io::stdin().is_terminal() {
        bail!("--subset -1: not confirmed (no terminal to ask); run with --yes to continue without asking");
    }
    eprint!("Continue? [y/N] ");
    let mut ans = String::new();
    std::io::stdin().read_line(&mut ans)?;
    if !matches!(ans.trim(), "y" | "Y" | "yes") {
        bail!("stopped by user after the memory prediction");
    }
    log::msg("  confirmed: continuing");
    Ok(())
}

fn pct(x: u64, n: u64) -> f64 {
    if n == 0 {
        0.0
    } else {
        x as f64 * 100.0 / n as f64
    }
}

fn run() -> Result<()> {
    let a = Args::parse();
    if !(15..=31).contains(&a.kmer) {
        bail!("--kmer must be 15-31");
    }
    if a.window == 0 {
        bail!("--window must be > 0");
    }
    let n: Option<usize> = match a.subset {
        -1 => None,
        x if x > 0 => Some(x as usize),
        _ => bail!("--subset must be > 0, or -1 for all reads"),
    };
    for p in [&a.r1, &a.r2, &a.samples, &a.conf].into_iter().chain(a.rrna.iter()) {
        if !p.is_file() {
            bail!("file not found: {}", p.display());
        }
    }
    let threads = a.threads.max(1);
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global()?;
    std::fs::create_dir_all(&a.outdir).with_context(|| format!("cannot create {}", a.outdir.display()))?;
    let t0 = Instant::now();
    log::init(
        OpenOptions::new().create(true).write(true).truncate(true).open(a.outdir.join("fastq_screenwell.log"))?,
        t0,
    );
    log::msg(&format!("fastq_screenwell {}  args: {}", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ")));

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
    log::msg(&format!("{} wells, barcode length {}; {} genomes: {}", wells.len(), cb_len, genomes.len(),
        genomes.iter().map(|g| format!("{}={}", g.name, g.fasta.display())).collect::<Vec<_>>().join(", ")));
    log::reset_peak();

    // --- rRNA k-mer set
    let rrna = if a.rrna.is_empty() {
        log::msg("no --rrna given: no rRNA counts, rRNA reads are not excluded");
        None
    } else {
        let t = screen::build_rrna_set(&a.rrna, a.kmer)?;
        log::msg(&format!("rRNA k-mer set: {} distinct {}-mers; groups: {}", t.table.len(), a.kmer,
            t.names.iter().zip(&t.files).map(|(n, f)| format!("{n} ({f} file{})", if *f > 1 { "s" } else { "" })).collect::<Vec<_>>().join(", ")));
        Some(Arc::new(t))
    };
    let rrna_gb = rrna.as_ref().map(|t| t.table.capacity() as f64 * 10.0 / 1e9).unwrap_or(0.0);
    log::mem("after rRNA set", rrna_gb);
    let plan = predict_memory(&a, n, wells.len(), genomes.len(), rrna_gb)?;
    if n.is_none() {
        confirm(&a)?;
    }
    let filter = !a.no_rrna_filter;

    // --- demultiplex + sample (R1, R2, main and collector threads + checkers)
    let workers = threads.saturating_sub(4).max(1);
    let mut s = sample::sample(sample::SampleParams {
        r1: &a.r1,
        r2: &a.r2,
        barcodes: &codes,
        cb_len,
        n,
        filter,
        k: a.kmer,
        seed: a.seed,
        workers,
        rrna: rrna.clone(),
    })?;
    let assigned_total: u64 = s.assigned.iter().sum();
    let screened_total = s.reads.len();
    log::msg(&format!(
        "{} read pairs; {} assigned to wells ({:.1}%), {} unmatched; {} reads kept for screening; {} low-complexity/short reads excluded",
        s.total_pairs, assigned_total, pct(assigned_total, s.total_pairs), s.unmatched, screened_total, s.rejected_uninformative
    ));
    for t in &s.timing {
        log::msg(t);
    }
    log::mem("FASTQ pass", plan.phase_a);

    // --- rRNA counts after sampling (no rRNA filter)
    if let (Some(t), None) = (&rrna, &s.rrna) {
        let tr = Instant::now();
        s.rrna = Some(sample::count_rrna(&s.reads, wells.len(), a.kmer, t));
        log::msg(&format!("rRNA counted on the screened reads in {:.1}s", tr.elapsed().as_secs_f64()));
    }
    if let (Some(t), Some(c)) = (&rrna, &s.rrna) {
        // pooled: each well's rRNA fraction weighted by its assigned reads
        let mut g = vec![0f64; t.names.len()];
        for (w, gw) in c.groups.iter().enumerate() {
            if c.basis[w] > 0 {
                for (i, x) in gw.iter().enumerate() {
                    g[i] += *x as f64 / c.basis[w] as f64 * s.assigned[w] as f64;
                }
            }
        }
        let at = assigned_total.max(1) as f64;
        let all: f64 = g.iter().sum();
        log::msg(&format!("rRNA (all wells, each well weighted by its assigned reads): {:.2}%; {}; {} reads tested",
            all * 100.0 / at,
            t.names.iter().zip(&g).map(|(n, x)| format!("{n} {:.2}%", x * 100.0 / at)).collect::<Vec<_>>().join(", "),
            c.basis.iter().sum::<u64>()));
    }

    // --- read minimizer table
    let rs = screen::build_readset(&s.reads, a.kmer, a.window);
    log::msg(&format!("read minimizer table: {} distinct minimizers ({} slots)", rs.table.len(), rs.table.capacity()));
    log::mem("minimizer table", plan.table);
    s.reads.drop_sequences();
    let read_well = std::mem::take(&mut s.reads.well);

    // --- genomes
    let mut counters = Vec::new();
    let mut status = Vec::with_capacity(genomes.len());
    for g in &genomes {
        let tg = Instant::now();
        let (st, bases) = screen::screen_genome(&rs, &g.fasta, a.kmer, a.min_frac, &mut counters)?;
        let hit = st.iter().filter(|&&x| x > 0).count();
        log::msg(&format!("{}: {} bp scanned in {:.1}s; {:.2}% of screened reads hit", g.name, bases, tg.elapsed().as_secs_f64(),
            hit as f64 * 100.0 / st.len().max(1) as f64));
        status.push(st);
    }
    log::mem("genome scans", plan.genomes);

    // --- outputs
    let groups = rrna.as_ref().map(|t| t.names.clone()).unwrap_or_default();
    let res = report::Results::new(
        wells.iter().map(|w| w.name.clone()).collect(),
        wells.iter().map(|w| w.barcode.clone()).collect(),
        s.assigned.clone(),
        genomes.iter().map(|g| g.name.clone()).collect(),
        &read_well,
        &status,
        groups,
        s.rrna.take(),
    );
    let tsv = a.outdir.join("fastq_screenwell.tsv");
    std::fs::write(&tsv, res.tsv())?;
    let reads_txt = match n {
        Some(x) => format!("{x} random reads per well"),
        None => "all reads".into(),
    };
    let mode_txt = if filter && rrna.is_some() {
        format!("every read checked for rRNA; {reads_txt}, rRNA reads removed, screened")
    } else {
        format!("{reads_txt} screened, rRNA not removed")
    };
    let summary = vec![
        ("R1".into(), a.r1.display().to_string()),
        ("R2".into(), a.r2.display().to_string()),
        ("Samples".into(), format!("{} ({} wells)", a.samples.display(), wells.len())),
        ("Read pairs".into(), format!("{} total, {} assigned ({:.1}%, exact barcode match)", s.total_pairs, assigned_total, pct(assigned_total, s.total_pairs))),
        ("Sampling".into(), mode_txt),
        ("Screened".into(), format!("{} reads", screened_total)),
        ("rRNA database".into(), if a.rrna.is_empty() { "none".into() } else { a.rrna.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(", ") }),
        ("rRNA rule".into(), format!("every 3rd {}-mer looked up; rRNA if one group alone has >= 20% of them; group = most hits", a.kmer)),
        ("Genomes".into(), genomes.iter().map(|g| g.name.clone()).collect::<Vec<_>>().join(", ")),
        ("Hit rule".into(), format!("k={} minimizers (w={}); hit if >= {:.0}% of a read's minimizers are in the genome; multiple hits if most matched k-mers are multi-copy", a.kmer, a.window, a.min_frac * 100.0)),
        ("Run time".into(), format!("{:.1} s", t0.elapsed().as_secs_f64())),
    ];
    let low = n.unwrap_or(0);
    let html = a.outdir.join("fastq_screenwell_report.html");
    std::fs::write(&html, report::html(&res, &summary, low))?;
    log::msg(&format!("wrote {} and {}", tsv.display(), html.display()));
    Ok(())
}

