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
#[command(
    version,
    about,
    long_about,
    args_conflicts_with_subcommands = true,
    subcommand_negates_reqs = true
)]
struct Cli {
    #[command(subcommand)]
    command: Option<Cmd>,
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
    /// Write per-study counts by verdict here (superseded by `seqsniff crosscheck
    /// --studies`, which adds group checks).
    #[arg(long)]
    rollup: Option<PathBuf>,
    /// Write every sample taken from each run here, with its features: the head, the deeper
    /// head near a threshold, and the slice from inside the run. Verdicts and tiers can be
    /// recalculated from this file without the reads.
    #[arg(long)]
    slices: Option<PathBuf>,
    /// Write a keep-list of shotgun runs (ncbi_accession, biosample) here.
    #[arg(long)]
    keep: Option<PathBuf>,
    /// Thresholds file (default: the built-in thresholds.toml).
    #[arg(long)]
    config: Option<PathBuf>,
}

#[derive(clap::Subcommand, Debug)]
enum Cmd {
    /// Check runs against their siblings: group the runs of per-run TSV output by study,
    /// instrument, layout and library source, and flag runs that disagree with a
    /// confident group (at least 5 voting runs, 80% agreement). Reads no sequence data and
    /// never changes a verdict.
    Crosscheck {
        /// Per-run TSV files written by `seqsniff` (several are concatenated).
        #[arg(required = true)]
        tables: Vec<PathBuf>,
        /// Write per-run results (group summary and group_flag) here instead of stdout.
        #[arg(short, long)]
        out: Option<PathBuf>,
        /// Write one row per group here.
        #[arg(long)]
        groups: Option<PathBuf>,
        /// Write one row per study here (verdict counts, flags, design).
        #[arg(long)]
        studies: Option<PathBuf>,
    },
}

fn crosscheck(
    tables: &[PathBuf],
    out: &Option<PathBuf>,
    groups: &Option<PathBuf>,
    studies: &Option<PathBuf>,
) -> Result<()> {
    use seqsniff::crosscheck as cc;
    let mut rows = Vec::new();
    for t in tables {
        let text =
            std::fs::read_to_string(t).with_context(|| format!("reading {}", t.display()))?;
        rows.extend(cc::read_tsv(&text));
    }
    let gs = cc::groups(&rows);
    let runs = cc::runs_tsv(&rows, &gs);
    match out {
        Some(p) => std::fs::write(p, &runs)?,
        None => print!("{runs}"),
    }
    if let Some(p) = groups {
        std::fs::write(p, cc::groups_tsv(&gs))?;
    }
    if let Some(p) = studies {
        std::fs::write(p, cc::studies_tsv(&rows, &gs))?;
    }
    // group_flag is the last column, so a flagged run's line doesn't end in a tab.
    let flagged = runs.lines().skip(1).filter(|l| !l.ends_with('\t')).count();
    eprintln!(
        "seqsniff crosscheck: {} runs, {} groups ({} confident), {flagged} runs flagged",
        rows.len(),
        gs.len(),
        gs.values().filter(|g| g.confident()).count()
    );
    Ok(())
}

#[derive(Debug, Clone, Copy, clap::ValueEnum)]
enum Format {
    Tsv,
    Json,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    if let Some(Cmd::Crosscheck {
        tables,
        out,
        groups,
        studies,
    }) = &cli.command
    {
        return crosscheck(tables, out, groups, studies);
    }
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
    if let Some(p) = &cli.slices {
        std::fs::write(p, output::slices_tsv(&records))?;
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
