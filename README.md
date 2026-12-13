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
samples sheet), **R2** is cDNA and is the read that gets screened.

## What is different

### No per-well files

R1 and R2 are read once, together. The barcode is the first N bases of R1, matched exactly
(0 mismatches) in a hash map. Nothing is written per well. With 600 wells you get one table and
one report, not 600 FASTQs and 1,800 screen files.

### Subsampling and rRNA removal in the same pass

Each read gets a random key, and each well keeps the N reads with the smallest keys (bottom-N
sampling, a uniform random sample). Once a well holds N reads, any read with a larger key is
dropped at the cost of one comparison. Only reads that could still enter the sample are checked
for rRNA, against a k-mer set built from the `--rrna` FASTA files (all SortMeRNA reference files
can be given at once). A read counts as rRNA when at least 20% of its sampled k-mers are in that
set. rRNA reads, and reads made only of homopolymer or short-repeat k-mers (poly-A tails), never
enter the sample. Each well therefore ends up with N non-rRNA reads, assuming it has that many.

### Screening without an aligner

This is the main change, and it is not alignment.

All sampled reads from all wells are reduced to canonical k-mer minimizers (k = 25, window 8;
Roberts *et al.* 2004) and stored in one hash table. Then each genome is streamed once from disk,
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
- **`--subset`** (`100000`): reads per well.
- **`--threads`** (`8`).
- **`--outdir`** (`qc/fastq_screen`).
- **`--min-frac`** (`0.3`), **`--kmer`** (`25`), **`--window`** (`8`): hit rule. Change these
  only if you know why.
- **`--seed`** (`42`): sampling seed. The same seed and input give the same sample.

## Outputs (in `--outdir`)

- `fastq_screenwell.tsv`: long table, one row per well × genome, with counts and percentages for
  every category, assigned and screened read counts, and the barcode. Made to be read by other
  scripts.
- `fastq_screenwell_report.html`: a single file with no external dependencies. It has the run
  summary, the pooled FastQ Screen-style chart, and a per-well heatmap. Click a column header to
  sort by it, which is how you find the three bad wells out of 600. Hover a cell for the full
  breakdown.
- `fastq_screenwell.log`: timings and counts.

## References

Main resources used to build this and thanks to them:
- Wingett SW, Andrews S. **FastQ Screen: A tool for multi-genome mapping and quality control.**
  *F1000Research* 2018;7:1338. https://doi.org/10.12688/f1000research.15931.2
- Kopylova E, Noé L, Touzet H. **SortMeRNA: fast and accurate filtering of ribosomal RNAs in
  metatranscriptomic data.** *Bioinformatics* 2012;28(24):3211–3217.
  https://doi.org/10.1093/bioinformatics/bts611
- Li H, Durbin R. **Fast and accurate short read alignment with Burrows–Wheeler transform.**
  *Bioinformatics* 2009;25(14):1754–1760. https://doi.org/10.1093/bioinformatics/btp324

Additional resources used as inspiration.
- Roberts M, Hayes W, Hunt BR, Mount SM, Yorke JA. **Reducing storage requirements for
  biological sequence comparison.** *Bioinformatics* 2004;20(18):3363–3369.
  https://doi.org/10.1093/bioinformatics/bth408
- Wood DE, Lu J, Langmead B. **Improved metagenomic analysis with Kraken 2.** *Genome Biology*
  2019;20:257. https://doi.org/10.1186/s13059-019-1891-0
- Alpern D, Gardeux V, Russeil J, *et al.* **BRB-seq: ultra-affordable high-throughput
  transcriptomics enabled by bulk RNA barcoding and sequencing.** *Genome Biology* 2019;20:71.
  https://doi.org/10.1186/s13059-019-1671-x
- Ye C, Ho DJ, Neri M, *et al.* **DRUG-seq for miniaturized high-throughput transcriptome
  profiling in drug discovery.** *Nature Communications* 2018;9:4307.
  https://doi.org/10.1038/s41467-018-06500-x
