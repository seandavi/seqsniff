//! ENA metadata: expand run, sample and study accessions into runs with their labels.

use anyhow::{bail, Result};
use serde::{Deserialize, Serialize};

pub const FIELDS: &[&str] = &[
    "run_accession",
    "study_accession",
    "sample_accession",
    "library_strategy",
    "library_selection",
    "library_source",
    "instrument_platform",
    "instrument_model",
    "library_layout",
    "scientific_name",
    "sample_alias",
    "read_count",
    "base_count",
    "fastq_ftp",
];

/// One run as ENA's `filereport` describes it. Missing fields are empty strings.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct RunMeta {
    pub run_accession: String,
    pub study_accession: String,
    pub sample_accession: String,
    pub library_strategy: String,
    pub library_selection: String,
    pub library_source: String,
    pub instrument_platform: String,
    pub instrument_model: String,
    pub library_layout: String,
    pub scientific_name: String,
    pub sample_alias: String,
    pub read_count: String,
    pub base_count: String,
    pub fastq_ftp: String,
}

impl RunMeta {
    pub fn read_count(&self) -> Option<u64> {
        self.read_count.parse().ok()
    }
    /// The first FASTQ (read 1 for paired runs).
    pub fn first_fastq(&self) -> Option<&str> {
        self.fastq_ftp.split(';').next().filter(|s| !s.is_empty())
    }
}

/// Whether `s` looks like an INSDC run, sample, experiment or study accession.
pub fn is_accession(s: &str) -> bool {
    let p: String = s.chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    let rest = &s[p.len()..];
    !rest.is_empty()
        && rest.chars().all(|c| c.is_ascii_digit())
        && matches!(
            p.as_str(),
            "SRR"
                | "ERR"
                | "DRR"
                | "SRX"
                | "ERX"
                | "DRX"
                | "SRS"
                | "ERS"
                | "DRS"
                | "SRP"
                | "ERP"
                | "DRP"
                | "PRJNA"
                | "PRJEB"
                | "PRJDB"
                | "SAMN"
                | "SAMEA"
                | "SAMD"
        )
}

pub fn filereport(client: &reqwest::blocking::Client, accession: &str) -> Result<Vec<RunMeta>> {
    let url = format!(
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession={accession}&result=read_run&fields={}&format=json",
        FIELDS.join(",")
    );
    let mut last = None;
    for attempt in 0..5u32 {
        match client.get(&url).send() {
            Ok(r) if r.status().is_success() => {
                let text = r.text()?;
                if text.trim().is_empty() {
                    return Ok(vec![]);
                }
                return Ok(serde_json::from_str(&text)?);
            }
            Ok(r) if r.status().as_u16() == 204 => return Ok(vec![]),
            Ok(r) => last = Some(format!("HTTP {}", r.status())),
            Err(e) => last = Some(e.to_string()),
        }
        std::thread::sleep(std::time::Duration::from_secs(1 << attempt));
    }
    bail!(
        "ENA filereport for {accession}: {}",
        last.unwrap_or_default()
    )
}

/// Runs from a TSV whose header uses `filereport` field names, e.g. an export of a
/// catalog, so bulk jobs skip one ENA request per run. Unknown columns are ignored and
/// missing ones left empty; rows without a `run_accession` are skipped.
pub fn read_meta_tsv(text: &str) -> Result<Vec<RunMeta>> {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    if !header.contains(&"run_accession") {
        bail!("metadata TSV has no run_accession column");
    }
    let mut out = Vec::new();
    for line in lines.filter(|l| !l.trim().is_empty()) {
        let row: serde_json::Map<String, serde_json::Value> = header
            .iter()
            .zip(line.split('\t'))
            .filter(|(k, _)| FIELDS.contains(k))
            .map(|(k, v)| (k.to_string(), v.trim().into()))
            .collect();
        let m: RunMeta = serde_json::from_value(row.into())?;
        if !m.run_accession.is_empty() {
            out.push(m);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn meta_tsv() {
        let t =
            "extra\trun_accession\tlibrary_strategy\tread_count\nx\tSRR1\tWGS\t5000\ny\t\tWGS\t1\n";
        let m = read_meta_tsv(t).unwrap();
        assert_eq!(m.len(), 1);
        assert_eq!(m[0].run_accession, "SRR1");
        assert_eq!(m[0].library_strategy, "WGS");
        assert_eq!(m[0].read_count(), Some(5000));
        assert_eq!(m[0].fastq_ftp, "");
        assert!(read_meta_tsv("a\tb\n1\t2\n").is_err());
    }

    #[test]
    fn accessions() {
        for a in [
            "SRR13536361",
            "ERR123",
            "PRJNA385350",
            "PRJEB11419",
            "SRP001",
        ] {
            assert!(is_accession(a), "{a}");
        }
        for a in ["reads.fastq.gz", "SRR", "PRJNA12x", "foo"] {
            assert!(!is_accession(a), "{a}");
        }
    }
}
