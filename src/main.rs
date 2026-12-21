use anyhow::{Context, Result};
use clap::Parser;
use rayon::prelude::*;
use seqsniff::{decide::Thresholds, ena, output, probe, Input, Options, RemoteSource};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

/// What is this sequencing library, really?
///
/// Reads the first few thousand reads of each run and reports whether it is shotgun,
/// amplicon (with target and region), mixed, metatranscriptome or low-information, and
/// whether the archive's library_strategy agrees.
#[derive(Parser, Debug)]
#[command(version, about, long_about)]
struct Cli {
    /// Run, sample or study accessions (SRR/ERR/DRR, SRS/ERS, SRP/ERP/DRP, PRJNA/PRJEB/PRJDB,
    /// SAMN/SAMEA) or local files (.fastq[.gz], .fq[.gz], .sra).
    #[arg(required_unless_present = "meta")]
    inputs: Vec<String>,
    /// Probe every run in this TSV (columns named as in ENA's filereport, e.g.
    /// run_accession, library_strategy, read_count) instead of asking ENA for metadata.
    #[arg(long)]
    meta: Option<PathBuf>,
    /// Where remote reads come from.
    #[arg(long, value_enum, default_value_t = RemoteSource::Ena)]
    source: RemoteSource,
    /// Reads to sample per run.
    #[arg(short = 'n', long, default_value_t = seqsniff::reads::DEFAULT_READS)]
    reads: usize,
    /// Reads to re-sample when a verdict is near a threshold (p_stable below
    /// confidence.min_p_stable); 0 turns this off.
    #[arg(long, default_value_t = seqsniff::reads::ADAPTIVE_READS)]
    adaptive_reads: usize,
    /// Don't decide a second slice from inside the run (--source sra only; E020).
    #[arg(long)]
    no_middle: bool,
    /// Bytes to fetch from the start of each remote FASTQ.
    #[arg(long, default_value_t = seqsniff::reads::DEFAULT_BYTES)]
    bytes: usize,
    /// Concurrent remote requests (be polite: ENA refuses connections above ~8).
    #[arg(short = 'j', long, default_value_t = 4)]
    jobs: usize,
    /// Output format.
    #[arg(long, value_enum, default_value_t = Format::Tsv)]
    format: Format,
    /// Write per-run results here instead of stdout.
    #[arg(short, long)]
    out: Option<PathBuf>,
    /// Write per-study counts by verdict here.
    #[arg(long)]
    rollup: Option<PathBuf>,
    /// Write a keep-list of shotgun runs (ncbi_accession, biosample) here.
    #[arg(long)]
    keep: Option<PathBuf>,
    /// Thresholds file (default: the built-in thresholds.toml).
    #[arg(long)]
    config: Option<PathBuf>,
}

#[derive(Debug, Clone, Copy, clap::ValueEnum)]
enum Format {
    Tsv,
    Json,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let thresholds = match &cli.config {
        Some(p) => toml::from_str::<Thresholds>(&std::fs::read_to_string(p)?)
            .with_context(|| format!("reading {}", p.display()))?,
        None => Thresholds::default(),
    };
    let opts = Options {
        reads: cli.reads,
        bytes: cli.bytes,
        adaptive_reads: cli.adaptive_reads,
        check_middle: !cli.no_middle,
        source: cli.source,
        thresholds,
    };
    let client = seqsniff::reads::client()?;

    let mut inputs = Vec::new();
    if let Some(p) = &cli.meta {
        let text =
            std::fs::read_to_string(p).with_context(|| format!("reading {}", p.display()))?;
        inputs.extend(
            ena::read_meta_tsv(&text)?
                .into_iter()
                .map(|m| Input::Remote(Box::new(m))),
        );
    }
    for x in &cli.inputs {
        let path = PathBuf::from(x);
        if path.exists() {
            let is_sra = x.ends_with(".sra") || x.ends_with(".sralite");
            inputs.push(if is_sra {
                Input::Sra(path)
            } else {
                Input::Fastq(path)
            });
        } else if ena::is_accession(x) {
            let runs = ena::filereport(&client, x)?;
            if runs.is_empty() {
                eprintln!("seqsniff: no runs found in ENA for {x}");
            }
            inputs.extend(runs.into_iter().map(|m| Input::Remote(Box::new(m))));
        } else {
            anyhow::bail!("{x}: not a file and not an accession");
        }
    }

    let remote_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cli.jobs.max(1))
        .build()?;
    let done = std::sync::atomic::AtomicUsize::new(0);
    let total = inputs.len();
    let records: Vec<_> = remote_pool.install(|| {
        inputs
            .par_iter()
            .map(|i| {
                let r = probe(i, &opts, &client);
                let k = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
                if total >= 20 && (k % 50 == 0 || k == total) {
                    eprintln!("seqsniff: {k}/{total} runs");
                }
                r
            })
            .collect()
    });

    let mut w: Box<dyn Write> = match &cli.out {
        Some(p) => Box::new(BufWriter::new(std::fs::File::create(p)?)),
        None => Box::new(BufWriter::new(std::io::stdout().lock())),
    };
    match cli.format {
        Format::Tsv => {
            writeln!(w, "{}", output::header().join("\t"))?;
            for r in &records {
                output::write_tsv_row(&mut w, r)?;
            }
        }
        Format::Json => {
            for r in &records {
                writeln!(w, "{}", output::to_json(r))?;
            }
        }
    }
    w.flush()?;
    if let Some(p) = &cli.rollup {
        std::fs::write(p, output::rollup(&records))?;
    }
    if let Some(p) = &cli.keep {
        std::fs::write(p, output::keep_list(&records))?;
    }
    let failed = records.iter().filter(|r| r.error.is_some()).count();
    if failed > 0 {
        eprintln!(
            "seqsniff: {failed} of {} runs could not be read (see the error column)",
            records.len()
        );
    }
    Ok(())
}
