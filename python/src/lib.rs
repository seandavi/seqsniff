//! Python bindings: thin wrappers over the seqsniff library. Results cross the boundary as
//! JSON and are decoded by `seqsniff/__init__.py`, so the Python side gets plain dicts.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use seqsniff::{decide, ena, output, reads::Read, Input, Options, RemoteSource};
use std::path::PathBuf;

fn to_reads(seqs: Vec<String>, quals: Option<Vec<String>>) -> PyResult<Vec<Read>> {
    let quals = match quals {
        Some(q) if q.len() != seqs.len() => {
            return Err(PyValueError::new_err("seqs and quals differ in length"))
        }
        Some(q) => q,
        None => seqs.iter().map(|s| "I".repeat(s.len())).collect(),
    };
    Ok(seqs
        .into_iter()
        .zip(quals)
        .enumerate()
        .map(|(i, (seq, qual))| Read {
            name: i.to_string(),
            seq,
            qual,
        })
        .collect())
}

fn thresholds(config: Option<String>) -> PyResult<decide::Thresholds> {
    match config {
        None => Ok(decide::Thresholds::default()),
        Some(text) => toml::from_str(&text).map_err(|e| PyValueError::new_err(e.to_string())),
    }
}

/// Features for a list of read sequences (and optional quality strings), as JSON.
#[pyfunction]
#[pyo3(signature = (seqs, quals=None))]
fn features_json(seqs: Vec<String>, quals: Option<Vec<String>>) -> PyResult<String> {
    let reads = to_reads(seqs, quals)?;
    Ok(serde_json::Value::Object(seqsniff::signals::features(&reads)).to_string())
}

/// Features and verdict for a list of reads, as JSON.
#[pyfunction]
#[pyo3(signature = (seqs, quals=None, read_count=None, config=None))]
fn classify_json(
    seqs: Vec<String>,
    quals: Option<Vec<String>>,
    read_count: Option<u64>,
    config: Option<String>,
) -> PyResult<String> {
    let reads = to_reads(seqs, quals)?;
    let (f, v) = seqsniff::classify(&reads, &thresholds(config)?, read_count);
    Ok(serde_json::json!({"verdict": v, "features": f}).to_string())
}

/// Probe accessions or files exactly as the CLI does; one JSON object per run.
#[pyfunction]
#[pyo3(signature = (inputs, source="ena", reads=3000, config=None))]
fn probe_json(
    py: Python<'_>,
    inputs: Vec<String>,
    source: &str,
    reads: usize,
    config: Option<String>,
) -> PyResult<Vec<String>> {
    let source = match source {
        "ena" => RemoteSource::Ena,
        "sra" => RemoteSource::Sra,
        s => {
            return Err(PyValueError::new_err(format!(
                "source must be 'ena' or 'sra', not {s:?}"
            )))
        }
    };
    let opts = Options {
        reads,
        source,
        thresholds: thresholds(config)?,
        ..Options::default()
    };
    py.allow_threads(|| -> Result<Vec<String>, String> {
        let client = seqsniff::reads::client().map_err(|e| e.to_string())?;
        let mut out = Vec::new();
        for x in &inputs {
            let p = PathBuf::from(x);
            let ins: Vec<Input> = if p.exists() {
                if x.ends_with(".sra") {
                    vec![Input::Sra(p)]
                } else {
                    vec![Input::Fastq(p)]
                }
            } else if ena::is_accession(x) {
                ena::filereport(&client, x)
                    .map_err(|e| e.to_string())?
                    .into_iter()
                    .map(|m| Input::Remote(Box::new(m)))
                    .collect()
            } else {
                return Err(format!("{x}: not a file and not an accession"));
            };
            for i in &ins {
                out.push(output::to_json(&seqsniff::probe(i, &opts, &client)).to_string());
            }
        }
        Ok(out)
    })
    .map_err(PyValueError::new_err)
}

#[pymodule]
fn _seqsniff(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(features_json, m)?)?;
    m.add_function(wrap_pyfunction!(classify_json, m)?)?;
    m.add_function(wrap_pyfunction!(probe_json, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
