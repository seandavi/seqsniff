//! seqsniff: what is this sequencing library, really?
//!
//! Reads a few thousand reads per run and says whether the library is shotgun,
//! amplicon (and its target), mixed, metatranscriptome or low-information, and whether
//! the archive's label agrees. The library API is the seam for the CLI and for future
//! Python bindings: [`probe`] turns an [`Input`] into a [`Record`].

pub mod decide;
pub mod ena;
pub mod output;
pub mod reads;
pub mod rrna;
pub mod signals;
pub mod targets;

use anyhow::Result;
use decide::{Thresholds, Verdict};
use ena::RunMeta;
use reads::Read;
use signals::Features;
use std::path::PathBuf;

/// Where a run's reads come from.
#[derive(Debug, Clone)]
pub enum Input {
    /// A run described by ENA metadata; reads fetched remotely.
    Remote(Box<RunMeta>),
    /// A local FASTQ (optionally gzipped).
    Fastq(PathBuf),
    /// A local `.sra` file, read with `fastq-dump`.
    Sra(PathBuf),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum RemoteSource {
    /// HTTP range request for the start of ENA's FASTQ.
    Ena,
    /// NCBI via `fastq-dump` (sra-tools on PATH).
    Sra,
}

#[derive(Debug, Clone)]
pub struct Options {
    pub reads: usize,
    pub bytes: usize,
    pub source: RemoteSource,
    pub thresholds: Thresholds,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reads: reads::DEFAULT_READS,
            bytes: reads::DEFAULT_BYTES,
            source: RemoteSource::Ena,
            thresholds: Thresholds::default(),
        }
    }
}

/// One run's result.
#[derive(Debug, Clone)]
pub struct Record {
    pub run: String,
    pub meta: Option<RunMeta>,
    pub verdict: Option<Verdict>,
    pub label_flag: String,
    pub features: Features,
    pub error: Option<String>,
}

/// Features and verdict for reads already in hand.
pub fn classify(reads: &[Read], t: &Thresholds, read_count: Option<u64>) -> (Features, Verdict) {
    let f = signals::features(reads);
    let v = decide::decide(&f, t, read_count);
    (f, v)
}

fn fetch(input: &Input, opts: &Options, client: &reqwest::blocking::Client) -> Result<Vec<Read>> {
    match input {
        Input::Fastq(p) => reads::local_fastq(p, opts.reads),
        Input::Sra(p) => reads::fastq_dump(&p.to_string_lossy(), opts.reads, 1),
        Input::Remote(m) => match opts.source {
            RemoteSource::Sra => reads::fastq_dump(&m.run_accession, opts.reads, 1),
            RemoteSource::Ena => {
                let url = m.first_fastq().ok_or_else(|| {
                    anyhow::anyhow!("no fastq_ftp in ENA for {}", m.run_accession)
                })?;
                reads::ena_head(client, url, opts.reads, opts.bytes)
            }
        },
    }
}

/// Probe one input. Errors are recorded in the result, never raised.
pub fn probe(input: &Input, opts: &Options, client: &reqwest::blocking::Client) -> Record {
    let (run, meta) = match input {
        Input::Remote(m) => (m.run_accession.clone(), Some((**m).clone())),
        Input::Fastq(p) | Input::Sra(p) => (p.to_string_lossy().into_owned(), None),
    };
    match fetch(input, opts, client) {
        Ok(rs) => {
            let rc = meta.as_ref().and_then(|m| m.read_count());
            let (features, v) = classify(&rs, &opts.thresholds, rc);
            let label_flag = meta
                .as_ref()
                .map(|m| decide::label_check(v.verdict, &m.library_strategy))
                .unwrap_or_default();
            Record {
                run,
                meta,
                verdict: Some(v),
                label_flag,
                features,
                error: None,
            }
        }
        Err(e) => Record {
            run,
            meta,
            verdict: None,
            label_flag: String::new(),
            features: Features::new(),
            error: Some(format!("{e:#}")),
        },
    }
}
