# fastq_screenwell

**Per-well contamination screen for pooled BRB-seq / DRUG-seq.** A reworked
[FastQ Screen](https://www.bioinformatics.babraham.ac.uk/projects/fastq_screen/) for plate-based
3′ RNA-seq where all wells share one R1/R2 pair. One Rust binary does the demultiplexing,
rRNA removal, subsampling and screening, and writes one table and one HTML report for the whole pool.

## What it is

FastQ Screen answers a simple question: which genomes do my reads come from? On a pooled BRB-seq
run the old route was a Python wrapper that split R2 into one FASTQ per well (exact R1 barcode
match), then called `fastq_screen --aligner bwa` once per well. Each call subsampled 100,000 reads
and aligned them against every genome in the conf. With 384 or 600 wells that means hundreds of
bwa runs, and each one loads every genome index again. Loading a human index takes minutes;
aligning 100k reads takes seconds.

fastq_screenwell keeps the question, the input conf and the output categories, and changes how
the answer is computed.

Kept from FastQ Screen:

- The **conf file.** `DATABASE <name> <path>` lines are read as they are; other directives
  (`BWA`, `THREADS`, ...) are ignored. `path` is the bwa index prefix. The genome sequence is read
  from the index's `.pac` / `.ann` / `.amb` files, so no extra FASTA is needed. A plain FASTA path
  also works.
- **Random subsampling** to 100,000 reads (`--subset`), now per well.
- The **hit categories**: unmapped, one hit / one genome, multiple hits / one genome, one hit /
  multiple genomes, multiple hits / multiple genomes, and hit no genomes.
- The **pooled bar chart** of those categories per genome.

The read layout is fixed: **R1** starts with the cell barcode (its length is taken from the
samples sheet), **R2** is cDNA and is the read that gets screened. FASTQ records are 4 lines; line 1 must start
with `@` and line 3 with `+`; blank lines between records are skipped.

## What is different

### No per-well files

R1 and R2 are read once, together. The barcode is the first N bases of R1, matched exactly
(0 mismatches) in a hash map. Nothing is written per well. With 600 wells you get one table and
one report, not 600 FASTQs and 1,800 screen files.

### Subsampling and rRNA in the same pass

Each read gets a random key (a hash of the seed and the read's position in the file), and each
well keeps the N reads with the smallest keys (bottom-N sampling, a uniform random sample over the
whole file). Reads made only of homopolymer or short-repeat k-mers, or shorter than k, never enter
the sample.

**rRNA groups.** Every `mtDNA_*` file given to `--rrna` is one group, `mtDNA`. Every other file is
its own group, named after the file without `silva-`/`rfam-`, `-database` and `-idNN`
(`silva-euk-18s-id95.fasta` → `euk-18s`). Each rRNA k-mer stores every group it occurs in. Every
3rd k-mer of a read is looked up; a read is rRNA when one group alone has at least 20% of the
looked-up k-mers (and at least 2). The read goes to the group with the most hits; on a tie, to the
group whose file comes first in `--rrna`. At most 16 groups.

**Modes (`--mode`).**

| Mode | rRNA % per well | Screened against the genomes |
|---|---|---|
| `estimate` (default) | from the smallest-key reads of the well: enough of them to hold `--subset` non-rRNA **and** `--rrna-floor` rRNA reads, or all reads of the well | `--subset` random non-rRNA reads |
| `all-rrna` | every assigned read is checked | `--subset` random non-rRNA reads |
| `subset` | on the screened reads | `--subset` random reads, no rRNA filter |
| `full` | on the screened reads | every assigned read, no rRNA filter |

In `estimate`, the reads the rRNA % is calculated from are selected by key only, like the screened
sample, so they are spread evenly over the whole file. `full` first prints a memory estimate and
asks before continuing (`--yes` skips the question; without a terminal and without `--yes` it
stops).

### Screening without an aligner

This is the main change, and it is not alignment.

All sampled reads from all wells are reduced to canonical k-mer minimizers (k = 25, window 8) and stored in one hash table. Then each genome is streamed once from disk,
and every genome k-mer is looked up in that table. There is no index to build or load, and adding
or removing a genome means editing the conf, not building a barnyard reference. On 4 threads,
500 Mb of sequence is scanned in about 3 s.

A read hits a genome when at least 30% (`--min-frac`) of its minimizers occur in it. "Multiple
hits" means most of the matched k-mers occur more than once in that genome, which is the closest
k-mer equivalent of a multi-mapping read. Percentages are close to FastQ Screen but not identical.
They differ most between closely related genomes (human vs. mouse), because 25-mers are stricter
than a bwa alignment with mismatches. If you need numbers you can compare to old runs, screen one
pool with both tools first.

## Install

```bash
git clone https://github.com/baffiak/fastq_screenwell.git
cd fastq_screenwell
cargo build --release
```

The binary is `target/release/fastq_screenwell`. The only build requirement is the Rust
toolchain (tested with rust 1.97.0). Nothing else is called at run time.

## Usage

```bash
fastq_screenwell --R1 <R1.fastq.gz> --R2 <R2.fastq.gz> --samples <samples sheet> \
  --conf <fastq_screen.conf> --rrna <rRNA FASTA files...>
```

Required:

- **`--R1`**, **`--R2`**: the pooled FASTQ pair, plain or gzip.
- **`--samples`**: samples sheet, comma, semicolon or tab delimited.
- **`--conf`**: FastQ Screen conf, or two-column `<name> <path>` lines.

Optional:

- **`--rrna`**: one or more rRNA FASTA files. Without it, rRNA is not removed.
- **`--sampleID`** (`SampleID`), **`--index`** (`Index`): column names in the samples sheet.
- **`--mode`** (`estimate`): `estimate`, `all-rrna`, `subset` or `full` (see above).
- **`--subset`** (`100000`): reads per well.
- **`--rrna-floor`** (`20000`): `estimate` mode: minimum rRNA reads per well in the rRNA %.
- **`--yes`**: `full` mode: continue after the memory estimate without asking.
- **`--threads`** (`8`).
- **`--outdir`** (`qc/fastq_screen`).
- **`--min-frac`** (`0.3`), **`--kmer`** (`25`), **`--window`** (`8`): hit rule. Change these
  only if you know why.
- **`--seed`** (`42`): sampling seed. The same seed and input give the same sample.

## Outputs (in `--outdir`)

- `fastq_screenwell.tsv`: long table, one row per well × genome, with counts and percentages for
  every category, assigned and screened read counts, and the barcode. At the end of each row:
  `hit_unique` / `pct_hit_unique` (reads that hit only this genome), `hit_total` / `pct_hit_total`
  (all reads that hit this genome), and with `--rrna`: `rrna_reads_tested`, `rrna_total`,
  `pct_rrna_total` and `pct_rrna_<group>` for each group (the same values on every genome row of a
  well).
- `fastq_screenwell_report.html`: a single file with no external dependencies. It has the run
  summary, the pooled FastQ Screen-style chart, per-sample charts and a per-well heatmap with
  three views: **Unique** (reads that hit only that genome; scale 0 to the highest value in the
  view), **Total** (all reads that hit that genome; scale 0–100) and **rRNA** (% per rRNA group;
  0–100). The rRNA % column is shown in every view. Hover a cell for the full breakdown.
- `fastq_screenwell.log`: timings and counts, including how long each stage of the FASTQ pass was
  busy or waiting (R1/R2 readers with time spent reading from disk, main thread, checkers,
  collector). Errors that stop the run are written here too.

## References

- Wingett SW, Andrews S. **FastQ Screen: A tool for multi-genome mapping and quality control.**
  *F1000Research* 2018;7:1338. https://doi.org/10.12688/f1000research.15931.2
