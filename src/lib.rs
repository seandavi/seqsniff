//! seqsniff: what is this sequencing library, really?
//!
//! Reads a few thousand reads per run and says whether the library is shotgun,
//! amplicon (and its target), mixed, metatranscriptome or low-information, and whether
//! the archive's label agrees. The library API is the seam for the CLI and for future
//! Python bindings: [`probe`] turns an [`Input`] into a [`Record`].

pub mod confidence;
pub mod crosscheck;
pub mod decide;
pub mod ena;
pub mod output;
pub mod priming;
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
    /// NCBI, with `vdb-dump` (sra-tools on PATH; SOLiD runs with `fastq-dump`).
    Sra,
}

#[derive(Debug, Clone)]
pub struct Options {
    pub reads: usize,
    pub bytes: usize,
    /// Reads to re-sample when `p_stable` is below `confidence.min_p_stable` (#60); 0 or
    /// at most `reads` turns adaptive depth off.
    pub adaptive_reads: usize,
    /// Decide a second slice from inside the run and flag disagreement (E020). Only with
    /// `--source sra`: ENA's gzip can't be read from the middle.
    pub check_middle: bool,
    pub source: RemoteSource,
    pub thresholds: Thresholds,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reads: reads::DEFAULT_READS,
            bytes: reads::DEFAULT_BYTES,
            adaptive_reads: reads::ADAPTIVE_READS,
            check_middle: true,
            source: RemoteSource::Ena,
            thresholds: Thresholds::default(),
        }
    }
}

/// One sample of reads from a run, decided on its own. A run has up to three: `head`,
/// `head_deep` (the head again with `adaptive_reads`, near a threshold) and `middle`.
#[derive(Debug, Clone)]
pub struct Slice {
    pub name: &'static str,
    /// First spot read, counting from 1.
    pub start: usize,
    pub verdict: Option<Verdict>,
    pub features: Features,
    pub error: Option<String>,
}

impl Slice {
    fn new(
        name: &'static str,
        start: usize,
        reads: Result<Vec<Read>>,
        t: &Thresholds,
        rc: Option<u64>,
    ) -> Self {
        let (features, verdict, error) = match reads {
            Ok(rs) => {
                let (mut f, v) = classify(&rs, t, rc);
                let ilv = signals::rnd(interleaved_frac(&rs), 3);
                f.insert("interleaved_frac".into(), serde_json::json!(ilv));
                (f, Some(v), None)
            }
            Err(e) => (Features::new(), None, Some(format!("{e:#}"))),
        };
        Slice {
            name,
            start,
            verdict,
            features,
            error,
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
    /// Confidence tier (#60, E021): unlike-training, conflicting, near-threshold or clear.
    pub confidence: String,
    /// Verdict on a slice from a quarter of the way into the run (E020); empty if not
    /// checked (ENA, local files, short runs, --no-middle).
    pub middle_verdict: String,
    pub features: Features,
    pub error: Option<String>,
    /// Every sample taken, so any verdict or tier can be recalculated (`--slices`). The
    /// fields above come from the last head sample that could be read.
    pub slices: Vec<Slice>,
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
            RemoteSource::Sra if !color_space(m) => {
                let one = reads::vdb_slices(&m.run_accession, opts.reads, &[1])?;
                Ok(one.into_iter().next().unwrap_or_default())
            }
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

/// SOLiD runs are stored in color space, which `fastq-dump` prints as such and `vdb-dump`
/// converts to bases. The benchmark's SOLiD runs were read as `fastq-dump` gives them.
fn color_space(m: &RunMeta) -> bool {
    m.instrument_platform == "ABI_SOLID"
}

/// Where to read a second slice of a remote NCBI run (E020): a quarter of the way in. Not half:
/// ENA's read_count counts both mates for some runs, so half of it can be the last spot. None
/// when not applicable.
fn middle_start(opts: &Options, rc: Option<u64>) -> Option<usize> {
    let n = rc? as usize;
    (opts.check_middle && opts.source == RemoteSource::Sra && n >= 2 * opts.reads).then_some(n / 4)
}

/// The head of a run, and its second slice where there is one to read.
fn head_and_middle(
    input: &Input,
    opts: &Options,
    client: &reqwest::blocking::Client,
    rc: Option<u64>,
) -> (Slice, Option<Slice>) {
    let slice = |name, start, reads| Slice::new(name, start, reads, &opts.thresholds, rc);
    let Input::Remote(m) = input else {
        return (slice("head", 1, fetch(input, opts, client)), None);
    };
    let run = &m.run_accession;
    match middle_start(opts, rc) {
        // One call reads both.
        Some(at) if !color_space(m) => match reads::vdb_slices(run, opts.reads, &[1, at]) {
            Ok(mut both) => {
                let second = both.pop().unwrap_or_default();
                let first = both.pop().unwrap_or_default();
                let middle = slice("middle", at, Ok(second));
                (slice("head", 1, Ok(first)), Some(middle))
            }
            Err(e) => (slice("head", 1, Err(e)), None),
        },
        at => {
            let head = slice("head", 1, fetch(input, opts, client));
            let middle = at
                .filter(|_| head.verdict.is_some())
                .map(|at| slice("middle", at, reads::fastq_dump(run, opts.reads, at)));
            (head, middle)
        }
    }
}

/// Probe one input. Errors are recorded in the result, never raised.
pub fn probe(input: &Input, opts: &Options, client: &reqwest::blocking::Client) -> Record {
    let (run, meta) = match input {
        Input::Remote(m) => (m.run_accession.clone(), Some((**m).clone())),
        Input::Fastq(p) | Input::Sra(p) => (p.to_string_lossy().into_owned(), None),
    };
    let rc = meta.as_ref().and_then(|m| m.read_count());
    let t = &opts.thresholds;
    let (head, middle) = head_and_middle(input, opts, client, rc);
    let mut slices = vec![head];
    // Adaptive depth (#60): a verdict near a threshold gets a deeper sample (the same run
    // head, more reads) and is decided again. If the deeper fetch fails, the first stands.
    if slices[0]
        .verdict
        .as_ref()
        .is_some_and(|v| v.p_stable < t.confidence.min_p_stable)
        && opts.adaptive_reads > opts.reads
    {
        let deeper = Options {
            reads: opts.adaptive_reads,
            bytes: opts.bytes * opts.adaptive_reads.div_ceil(opts.reads.max(1)),
            ..opts.clone()
        };
        let reads = fetch(input, &deeper, client);
        slices.push(Slice::new("head_deep", 1, reads, t, rc));
    }
    let head = slices
        .iter()
        .rfind(|s| s.verdict.is_some())
        .unwrap_or(&slices[0])
        .clone();
    let Some(v) = head.verdict else {
        return Record {
            run,
            meta,
            verdict: None,
            label_flag: String::new(),
            layout_flag: String::new(),
            control_flag: String::new(),
            confidence: String::new(),
            middle_verdict: String::new(),
            features: Features::new(),
            error: head.error,
            slices,
        };
    };
    let features = head.features;
    let num = |k: &str| features.get(k).and_then(|x| x.as_f64()).unwrap_or(0.0);
    let (len, ilv) = (num("read_len_median"), num("interleaved_frac"));
    let label_flag = meta
        .as_ref()
        .map(|m| decide::label_check(v.verdict, &m.library_strategy))
        .unwrap_or_default();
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
    slices.extend(middle);
    let middle_verdict = slices
        .iter()
        .find(|s| s.name == "middle")
        .and_then(|s| s.verdict.as_ref())
        .map_or(String::new(), |v| v.verdict.to_string());
    let c = &t.confidence;
    let platform = meta.as_ref().map_or("", |m| m.instrument_platform.as_str());
    let unlike = (!platform.is_empty() && !c.train_platforms.iter().any(|p| p == platform))
        || len < c.train_read_len.0 as f64
        || len > c.train_read_len.1 as f64;
    let confidence = if unlike {
        "unlike-training"
    } else if !middle_verdict.is_empty() && middle_verdict != v.verdict {
        "conflicting"
    } else if v.p_stable < c.min_p_stable {
        "near-threshold"
    } else {
        "clear"
    };
    Record {
        run,
        meta,
        label_flag,
        layout_flag,
        control_flag: decide::control_check(&features),
        confidence: confidence.into(),
        middle_verdict,
        features,
        error: None,
        verdict: Some(v),
        slices,
    }
}
