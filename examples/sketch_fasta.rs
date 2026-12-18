//! Build a FracMinHash sketch of a (gzipped) FASTA: sorted unique hashes of canonical
//! 21-mers with `splitmix64(kmer) < 2^64 / scale`, as little-endian u64.
//! Used for the human sketch (calibration E009):
//!   cargo run --release --example sketch_fasta -- GENOME.fna.gz 2000 out.u64

use flate2::read::MultiGzDecoder;
use seqsniff::rrna::{canonical_kmers, splitmix64};
use std::io::{BufRead, BufReader, Write};

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let (path, scale, out) = (&args[1], args[2].parse::<u64>()?, &args[3]);
    let limit = u64::MAX / scale + 1;
    let reader: Box<dyn BufRead> = if path.ends_with(".gz") {
        Box::new(BufReader::new(MultiGzDecoder::new(std::fs::File::open(
            path,
        )?)))
    } else {
        Box::new(BufReader::new(std::fs::File::open(path)?))
    };
    let mut hashes: Vec<u64> = Vec::new();
    let mut seq: Vec<u8> = Vec::new();
    let flush = |seq: &mut Vec<u8>, hashes: &mut Vec<u64>| {
        hashes.extend(
            canonical_kmers(seq)
                .into_iter()
                .map(splitmix64)
                .filter(|&h| h < limit),
        );
        seq.clear();
    };
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('>') {
            flush(&mut seq, &mut hashes);
        } else {
            seq.extend(line.trim().bytes());
            if seq.len() > 50_000_000 {
                // keep the last 20 bases so k-mers spanning the chunk boundary survive
                let tail = seq[seq.len() - 20..].to_vec();
                flush(&mut seq, &mut hashes);
                seq.extend(tail);
            }
        }
    }
    flush(&mut seq, &mut hashes);
    hashes.sort_unstable();
    hashes.dedup();
    let mut w = std::io::BufWriter::new(std::fs::File::create(out)?);
    for h in &hashes {
        w.write_all(&h.to_le_bytes())?;
    }
    eprintln!("{} hashes", hashes.len());
    Ok(())
}
