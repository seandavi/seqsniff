//! seqsniff: what is this sequencing library, really?
//!
//! Reads a few thousand reads per run and says whether the library is shotgun,
//! amplicon (and its target), mixed, metatranscriptome or low-information, and whether
//! the archive's label agrees. The library API is the seam for the CLI and for future
//! Python bindings: [`probe`] turns an [`Input`] into a [`Record`].

pub mod confidence;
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
    /// Reads to re-sample when `p_stable` is below `confidence.min_p_stable` (#60); 0 or
    /// at most `reads` turns adaptive depth off.
    pub adaptive_reads: usize,
    pub source: RemoteSource,
    pub thresholds: Thresholds,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reads: reads::DEFAULT_READS,
            bytes: reads::DEFAULT_BYTES,
            adaptive_reads: reads::ADAPTIVE_READS,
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
    pub layout_flag: String,
    pub control_flag: String,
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

/// Share of adjacent read pairs (1st/2nd, 3rd/4th, ...) that share a spot name: about 1 for
/// an interleaved paired FASTQ, 0 otherwise.
pub fn interleaved_frac(reads: &[Read]) -> f64 {
    let stem = |r: &Read| {
        let id = r.name.split_whitespace().next().unwrap_or("");
        id.trim_end_matches("/1").trim_end_matches("/2").to_string()
    };
    let pairs = reads.len() / 2;
    if pairs == 0 {
        return 0.0;
    }
    let same = (0..pairs)
        .filter(|&i| stem(&reads[2 * i]) == stem(&reads[2 * i + 1]))
        .count();
    same as f64 / pairs as f64
}

/// Probe one input. Errors are recorded in the result, never raised.
pub fn probe(input: &Input, opts: &Options, client: &reqwest::blocking::Client) -> Record {
    let (run, meta) = match input {
        Input::Remote(m) => (m.run_accession.clone(), Some((**m).clone())),
        Input::Fastq(p) | Input::Sra(p) => (p.to_string_lossy().into_owned(), None),
    };
    let rc = meta.as_ref().and_then(|m| m.read_count());
    let first = fetch(input, opts, client).map(|rs| {
        let (f, v) = classify(&rs, &opts.thresholds, rc);
        (rs, f, v)
    });
    // Adaptive depth (#60): a verdict near a threshold gets a deeper sample (the same run
    // head, more reads) and is decided again. If the deeper fetch fails, the first stands.
    let first = match first {
        Ok((_, _, ref v))
            if opts.adaptive_reads > opts.reads
                && v.p_stable < opts.thresholds.confidence.min_p_stable =>
        {
            let deeper = Options {
                reads: opts.adaptive_reads,
                bytes: opts.bytes * opts.adaptive_reads.div_ceil(opts.reads.max(1)),
                ..opts.clone()
            };
            match fetch(input, &deeper, client) {
                Ok(rs) => {
                    let (f, v) = classify(&rs, &opts.thresholds, rc);
                    Ok((rs, f, v))
                }
                Err(_) => first,
            }
        }
        other => other,
    };
    match first {
        Ok((rs, features, v)) => {
            let label_flag = meta
                .as_ref()
                .map(|m| decide::label_check(v.verdict, &m.library_strategy))
                .unwrap_or_default();
            let control_flag = decide::control_check(&features);
            let ilv = interleaved_frac(&rs);
            let mut features = features;
            features.insert(
                "interleaved_frac".into(),
                serde_json::json!(signals::rnd(ilv, 3)),
            );
            let len = features
                .get("read_len_median")
                .and_then(|x| x.as_f64())
                .unwrap_or(0.0);
            let layout_flag = meta
                .as_ref()
                .map(|m| {
                    let files = m.fastq_ftp.split(';').filter(|s| !s.is_empty()).count();
                    let bps = match (m.base_count.parse::<f64>(), m.read_count.parse::<f64>()) {
                        (Ok(b), Ok(r)) if r > 0.0 => Some(b / r),
                        _ => None,
                    };
                    decide::layout_check(
                        &m.library_layout,
                        &m.instrument_platform,
                        files,
                        bps,
                        len,
                        ilv,
                    )
                })
                .unwrap_or_default();
            Record {
                run,
                meta,
                verdict: Some(v),
                label_flag,
                layout_flag,
                control_flag,
                features,
                error: None,
            }
        }
        Err(e) => Record {
            run,
            meta,
            verdict: None,
            label_flag: String::new(),
            layout_flag: String::new(),
            control_flag: String::new(),
            features: Features::new(),
            error: Some(format!("{e:#}")),
        },
    }
}
