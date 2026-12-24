//! Read sources: ENA HTTP range requests, local FASTQ(.gz), and `fastq-dump`.
//!
//! Every source returns at most `n` complete records. The parsing rules mirror
//! `calibration/src/seqsniff_cal/reads.py` so features match the calibration exactly.

use anyhow::{anyhow, bail, Context, Result};
use flate2::read::MultiGzDecoder;
use std::collections::HashSet;
use std::io::Read as _;
use std::path::Path;
use std::process::Command;
use std::time::Duration;

pub const DEFAULT_READS: usize = 3000;
/// Reads re-sampled when a verdict is near a threshold (#60; E012: depth only matters there).
pub const ADAPTIVE_READS: usize = 10_000;
pub const DEFAULT_BYTES: usize = 1_500_000;
pub const USER_AGENT: &str = concat!(
    "seqsniff/",
    env!("CARGO_PKG_VERSION"),
    " (+https://github.com/seandavi/seqsniff)"
);

#[derive(Debug, Clone, PartialEq)]
pub struct Read {
    pub name: String,
    pub seq: String,
    pub qual: String,
}

/// Up to `n` complete 4-line records. A truncated or malformed record ends parsing.
pub fn parse_fastq<'a, I: IntoIterator<Item = &'a str>>(lines: I, n: usize) -> Vec<Read> {
    let mut out = Vec::new();
    let mut it = lines.into_iter();
    while out.len() < n {
        let (Some(h), Some(s), Some(_), Some(q)) = (it.next(), it.next(), it.next(), it.next())
        else {
            break;
        };
        let (h, s, q) = (trim_eol(h), trim_eol(s), trim_eol(q));
        if !h.starts_with('@') || s.len() != q.len() {
            break;
        }
        out.push(Read {
            name: h[1..].to_string(),
            seq: s.to_string(),
            qual: q.to_string(),
        });
    }
    out
}

fn trim_eol(s: &str) -> &str {
    s.trim_end_matches(['\r', '\n'])
}

/// Decompress as much of a (possibly truncated, possibly multi-member) gzip as possible.
pub fn gunzip_partial(raw: &[u8]) -> String {
    let mut out = Vec::new();
    let mut dec = MultiGzDecoder::new(raw);
    let mut buf = [0u8; 65536];
    loop {
        match dec.read(&mut buf) {
            Ok(0) => break,
            Ok(k) => out.extend_from_slice(&buf[..k]),
            Err(_) => break, // truncated stream: keep what decoded
        }
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// Lines of `text` except the last, which may be partial.
fn complete_lines(text: &str) -> Vec<&str> {
    let mut v: Vec<&str> = text.split('\n').collect();
    v.pop();
    v
}

/// Reads from a byte prefix of a gzipped FASTQ.
pub fn reads_from_gz_prefix(raw: &[u8], n: usize) -> Result<Vec<Read>> {
    if !raw.starts_with(&[0x1f, 0x8b]) {
        let head = String::from_utf8_lossy(&raw[..raw.len().min(40)]).into_owned();
        bail!("not gzip: {head:?}");
    }
    let text = gunzip_partial(raw);
    Ok(parse_fastq(complete_lines(&text), n))
}

/// HTTP client with a descriptive User-Agent.
pub fn client() -> Result<reqwest::blocking::Client> {
    Ok(reqwest::blocking::Client::builder()
        .user_agent(USER_AGENT)
        .timeout(Duration::from_secs(120))
        .build()?)
}

fn backoff(attempt: u32) {
    // 1, 2, 4, ... up to 60 s, with jitter from the clock.
    let base = 2u64.saturating_pow(attempt).min(60) as f64;
    let jitter = 0.5
        + (std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH))
            .map(|d| d.subsec_nanos() as f64 / 1e9)
            .unwrap_or(0.5);
    std::thread::sleep(Duration::from_secs_f64(base * jitter));
}

/// The first `nbytes` of `url`. Refused, reset or throttled requests (403, 429, 5xx) are
/// retried with backoff; a body cut short is resumed from the last byte received.
pub fn range_get(client: &reqwest::blocking::Client, url: &str, nbytes: usize) -> Result<Vec<u8>> {
    let mut buf: Vec<u8> = Vec::with_capacity(nbytes);
    let tries = 6;
    for attempt in 0..tries {
        let range = format!("bytes={}-{}", buf.len(), nbytes - 1);
        match client.get(url).header("Range", range).send() {
            Ok(resp) => {
                let status = resp.status().as_u16();
                if [403, 429, 500, 502, 503, 504].contains(&status) {
                    if attempt + 1 == tries {
                        bail!("{url}: HTTP {status}");
                    }
                    backoff(attempt);
                    continue;
                }
                if !resp.status().is_success() {
                    bail!("{url}: HTTP {status}");
                }
                let mut resp = resp;
                let mut chunk = [0u8; 65536];
                loop {
                    match resp.read(&mut chunk) {
                        Ok(0) => return Ok(buf),
                        Ok(k) => {
                            buf.extend_from_slice(&chunk[..k]);
                            if buf.len() >= nbytes {
                                buf.truncate(nbytes);
                                return Ok(buf);
                            }
                        }
                        Err(_) => break, // cut short: resume from buf.len()
                    }
                }
            }
            Err(e) => {
                if attempt + 1 == tries {
                    return Err(e).context(format!("{url}: request failed"));
                }
                backoff(attempt);
            }
        }
    }
    bail!(
        "{url}: body cut short {tries} times ({} bytes kept)",
        buf.len()
    )
}

/// First reads of an ENA FASTQ (an entry of `fastq_ftp`), via one range request.
pub fn ena_head(
    client: &reqwest::blocking::Client,
    fastq_ftp: &str,
    n: usize,
    nbytes: usize,
) -> Result<Vec<Read>> {
    let url = if fastq_ftp.contains("://") {
        fastq_ftp.to_string()
    } else {
        format!("https://{fastq_ftp}")
    };
    reads_from_gz_prefix(&range_get(client, &url, nbytes)?, n)
}

/// First `n` reads of a local FASTQ, gzipped or not.
pub fn local_fastq(path: &Path, n: usize) -> Result<Vec<Read>> {
    let mut raw = Vec::new();
    std::fs::File::open(path)
        .with_context(|| format!("opening {}", path.display()))?
        .read_to_end(&mut raw)?;
    let text = if raw.starts_with(&[0x1f, 0x8b]) {
        gunzip_partial(&raw)
    } else {
        String::from_utf8_lossy(&raw).into_owned()
    };
    Ok(parse_fastq(text.split('\n'), n))
}

/// Read 1 of `n` spots from spot `start`, via sra-tools `fastq-dump` on PATH. Works on
/// local `.sra` files and on accessions (NCBI serves only the blobs it needs).
pub fn fastq_dump(acc_or_path: &str, n: usize, start: usize) -> Result<Vec<Read>> {
    let (from, to) = (start.to_string(), (start + n - 1).to_string());
    let args = [
        "-N",
        &from,
        "-X",
        &to,
        "-Z",
        "--split-spot",
        "--readids",
        "--skip-technical",
        acc_or_path,
    ];
    let text = sra_tool("fastq-dump", &args)?;
    Ok(first_read_per_spot(parse_fastq(text.lines(), 4 * n), n))
}

/// Whether a `fastq-dump` error won't go away on retry: the run isn't at NCBI (e.g. ENA-only)
/// or is access-controlled (dbGaP). These fail in seconds, and retrying them with backoff
/// only holds a slot.
fn is_permanent(stderr: &str) -> bool {
    stderr.contains("item not found") || stderr.contains("Access denied")
}

/// `n` spots from each of `starts` in one NCBI run, as one list of reads per start: the first
/// biological read of each spot, as [`fastq_dump`] gives.
///
/// `vdb-dump` fetches only the columns it is asked for. `fastq-dump` always opens the read
/// names too, and in recent loads (sharq, e.g. most new DNBSEQ and ENA runs) that downloads a
/// name index for the whole run: 540 MB for 3,000 reads of ERR13721236, against 0.7 MB here.
/// One call also covers both the head and the slice from inside the run.
pub fn vdb_slices(run: &str, n: usize, starts: &[usize]) -> Result<Vec<Vec<Read>>> {
    let ranges: Vec<String> = starts
        .iter()
        .map(|s| format!("{s}-{}", s + n - 1))
        .collect();
    let args = [
        "--row_id_on",
        "-R",
        &ranges.join(","),
        "-C",
        "READ,(INSDC:quality:text:phred_33)QUALITY,READ_START,READ_LEN,READ_TYPE",
        "-f",
        "tab",
        run,
    ];
    let text = sra_tool("vdb-dump", &args)?;
    let mut out = vec![Vec::new(); starts.len()];
    for line in text.lines() {
        let (row, read) = parse_vdb_row(run, line)
            .ok_or_else(|| anyhow!("vdb-dump: unexpected row for {run}: {line:.80}"))?;
        // Ranges can overlap in a small run, and vdb-dump then prints a row once.
        for (slice, &start) in out.iter_mut().zip(starts) {
            if (start..start + n).contains(&row) {
                slice.extend(read.clone());
            }
        }
    }
    Ok(out)
}

/// One `vdb-dump` row: its spot number, and its first biological read (None if it has none).
fn parse_vdb_row(run: &str, line: &str) -> Option<(usize, Option<Read>)> {
    let c: Vec<&str> = line.split('\t').collect();
    let [row, seq, qual, start, len, kind] = c[..] else {
        return None;
    };
    let row = row.parse().ok()?;
    let numbers =
        |s: &str| -> Option<Vec<usize>> { s.split(',').map(|x| x.trim().parse().ok()).collect() };
    let (start, len) = (numbers(start)?, numbers(len)?);
    let first = start
        .into_iter()
        .zip(len)
        .zip(kind.split(','))
        .find(|((_, l), k)| *l > 0 && k.contains("BIOLOGICAL"));
    let Some(((s, l), _)) = first else {
        return Some((row, None));
    };
    let read = Read {
        name: format!("{run}.{row}.1"),
        seq: seq.get(s..s + l)?.to_string(),
        qual: qual.get(s..s + l)?.to_string(),
    };
    Some((row, Some(read)))
}

/// Run an sra-tools program and return its output, retrying with backoff unless the error is
/// permanent.
fn sra_tool(tool: &str, args: &[&str]) -> Result<String> {
    let mut last = String::new();
    for attempt in 0..4 {
        match Command::new(tool).args(args).output() {
            Ok(o) if o.status.success() => {
                return Ok(String::from_utf8_lossy(&o.stdout).into_owned())
            }
            Ok(o) => last = String::from_utf8_lossy(&o.stderr).trim().to_string(),
            Err(e) => bail!("{tool} is not available: {e}"),
        }
        if is_permanent(&last) {
            break;
        }
        if attempt < 3 {
            std::thread::sleep(Duration::from_secs(5 << attempt));
        }
    }
    let tail: String = last.chars().rev().take(200).collect();
    bail!("{tool} failed: {}", tail.chars().rev().collect::<String>())
}

/// Keep the first biological read of each spot (read 1; for 454, the read after the
/// technical reads that `--skip-technical` drops).
fn first_read_per_spot(reads: Vec<Read>, n: usize) -> Vec<Read> {
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for r in reads {
        let id = r.name.split_whitespace().next().unwrap_or("");
        let spot = id
            .rsplit_once('.')
            .map(|(a, _)| a)
            .unwrap_or(id)
            .to_string();
        if seen.insert(spot) {
            out.push(r);
            if out.len() == n {
                break;
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    #[test]
    fn permanent_fastq_dump_errors() {
        assert!(is_permanent(
            "err: item not found while constructing within virtual database module"
        ));
        assert!(is_permanent(
            "failed to resolve accession 'SRR1' - Access denied - please request permission"
        ));
        assert!(!is_permanent(
            "err: timeout exhausted while reading file within network system module"
        ));
        assert!(!is_permanent(""));
    }

    fn fq(seqs: &[&str]) -> String {
        seqs.iter()
            .enumerate()
            .map(|(i, s)| format!("@r{i}\n{s}\n+\n{}\n", "I".repeat(s.len())))
            .collect()
    }

    fn gz(s: &str) -> Vec<u8> {
        let mut e = GzEncoder::new(Vec::new(), Compression::default());
        e.write_all(s.as_bytes()).unwrap();
        e.finish().unwrap()
    }

    #[test]
    fn truncated_gzip_keeps_complete_records() {
        let raw = gz(&fq(&["ACGTACGTAC"; 500]));
        let reads = reads_from_gz_prefix(&raw[..raw.len() / 2], 3000).unwrap();
        assert!(reads
            .iter()
            .all(|r| r.seq.len() == 10 && r.qual.len() == 10));
    }

    #[test]
    fn multimember_gzip() {
        let mut raw = gz(&fq(&["AAAA"]));
        raw.extend(gz(&fq(&["CCCC"])));
        let seqs: Vec<_> = reads_from_gz_prefix(&raw, 10)
            .unwrap()
            .into_iter()
            .map(|r| r.seq)
            .collect();
        // The final record has no line after it, so it is kept only if the text ends in "\n".
        assert_eq!(seqs, vec!["AAAA", "CCCC"]);
    }

    #[test]
    fn first_read_per_spot_skips_mates() {
        let mk = |n: &str| Read {
            name: n.into(),
            seq: "A".into(),
            qual: "I".into(),
        };
        let r = first_read_per_spot(vec![mk("S.1.1 x"), mk("S.1.2 x"), mk("S.2.4 y")], 10);
        assert_eq!(
            r.iter().map(|x| x.name.as_str()).collect::<Vec<_>>(),
            ["S.1.1 x", "S.2.4 y"]
        );
    }

    #[test]
    fn vdb_rows() {
        let bio = "SRA_READ_TYPE_BIOLOGICAL";
        let tech = "SRA_READ_TYPE_TECHNICAL";
        // 454: the key is technical, so the read starts after it.
        let line =
            format!("7\tTCAGACGT\tIIIIABCD\t0, 4\t4, 4\t{tech}, {bio}|SRA_READ_TYPE_FORWARD");
        let (row, read) = parse_vdb_row("S", &line).unwrap();
        let read = read.unwrap();
        assert_eq!((row, read.name.as_str()), (7, "S.7.1"));
        assert_eq!((read.seq.as_str(), read.qual.as_str()), ("ACGT", "ABCD"));
        // An empty first mate is passed over; a spot with no biological read gives none.
        let line = format!("8\tACGT\tIIII\t0, 0\t0, 4\t{bio}, {bio}");
        assert_eq!(parse_vdb_row("S", &line).unwrap().1.unwrap().seq, "ACGT");
        let line = format!("9\tACGT\tIIII\t0\t4\t{tech}");
        assert!(parse_vdb_row("S", &line).unwrap().1.is_none());
        assert!(parse_vdb_row("S", "garbage").is_none());
    }
}
