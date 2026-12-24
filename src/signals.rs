//! Run-level features from a list of reads. A port of `v1_features` in
//! `calibration/src/seqsniff_cal/signals.py`; names and definitions are identical, and
//! the benchmark checks the two agree.

use crate::reads::Read;
use crate::{priming, rrna, targets};
use regex::Regex;
use serde_json::{json, Map, Value};
use std::collections::{HashMap, HashSet};
use std::sync::OnceLock;

/// (name, IUPAC sequence 5'->3' as synthesized, target gene). Order matters: ties for the
/// best primer go to the first listed, as in the calibration.
pub const PRIMERS: &[(&str, &str, &str)] = &[
    ("27F", "AGAGTTTGATYMTGGCTCAG", "16S"),
    ("338R", "GCTGCCTCCCGTAGGAGT", "16S"),
    ("534R", "ATTACCGCGGCTGCTGG", "16S"),
    ("341F", "CCTACGGGNGGCWGCAG", "16S"),
    ("357F", "CCTACGGGAGGCAGCAG", "16S"),
    ("515F", "GTGYCAGCMGCCGCGGTAA", "16S"),
    ("785R", "GACTACHVGGGTATCTAATCC", "16S"),
    ("806R", "GGACTACNVGGGTWTCTAAT", "16S"),
    ("926R", "CCGTCAATTCMTTTRAGT", "16S"),
    ("1391R", "GACGGGCGGTGTGTRCA", "16S"),
    ("1492R", "GGTTACCTTGTTACGACTT", "16S"),
    ("ITS1F", "CTTGGTCATTTAGAGGAAGTAA", "ITS"),
    ("ITS1", "TCCGTAGGTGAACCTGCGG", "ITS"),
    ("ITS2", "GCTGCGTTCTTCATCGATGC", "ITS"),
    ("ITS3", "GCATCGATGAAGAACGCAGC", "ITS"),
    ("fITS7", "GTGARTCATCGAATCTTTG", "ITS"),
    ("ITS4", "TCCTCCGCTTATTGATATGC", "ITS"),
    ("TAReukF", "CCAGCASCYGCGGTAATTCC", "18S"),
    ("TAReukR", "ACTTTCGTTCTTGATYRA", "18S"),
    ("1391F", "GTACACACCGCCCGTC", "18S"),
    ("EukBr", "TGATCCTTCTGCAGGTTCACCTAC", "18S"),
];
pub const PRIMER_WINDOW: usize = 70;
pub const ADAPTER_CORES: [&str; 3] = ["CTGTCTCTTATAC", "GATCGGAAGAGC", "GAGCACACGTCT"];
pub const ANCHOR_TAG_MIN: f64 = 0.01;
/// The anchor tag only counts for runs whose median read length is in this band (E016):
/// long reads (ONT, PacBio) start with platform adapters and barcodes, and in very short
/// reads (SOLiD, cfDNA) a non-repeat 12-mer can sit in 10-20% of reads without any
/// amplicon. Long-read amplicons are still caught by primers and the SSU sketch.
pub const ANCHOR_READ_LEN: (usize, usize) = (60, 1000);
/// A shared start is a primer only if the sequence after it stays shared (E023): in
/// amplicons the 12-mer 20 bases past the anchor still recurs (>= 0.16 in the benchmark),
/// while library leaders (ONT adapters/barcodes) are followed by random sequence (<= 0.005).
pub const ANCHOR_DOWNSTREAM_GAP: usize = 20;
pub const ANCHOR_DOWNSTREAM_MIN: f64 = 0.05;
/// Fewer anchor reads with room downstream than this: the check isn't applied.
pub const ANCHOR_DOWNSTREAM_MIN_READS: usize = 10;
pub const MIN_INSERT: usize = 30;
pub const DIMER_INSERT: usize = 15;
pub const RRNA_PREFIX: usize = 300;

pub type Features = Map<String, Value>;

fn iupac(c: char) -> &'static str {
    match c {
        'A' => "A",
        'C' => "C",
        'G' => "G",
        'T' => "T",
        'R' => "[AG]",
        'Y' => "[CT]",
        'S' => "[CG]",
        'W' => "[AT]",
        'K' => "[GT]",
        'M' => "[AC]",
        'B' => "[CGT]",
        'D' => "[AGT]",
        'H' => "[ACT]",
        'V' => "[ACG]",
        _ => "[ACGT]",
    }
}

fn primer_res() -> &'static [Regex] {
    static R: OnceLock<Vec<Regex>> = OnceLock::new();
    R.get_or_init(|| {
        PRIMERS
            .iter()
            .map(|(_, s, _)| Regex::new(&s.chars().map(iupac).collect::<String>()).unwrap())
            .collect()
    })
}

fn adapter_re() -> &'static Regex {
    static R: OnceLock<Regex> = OnceLock::new();
    R.get_or_init(|| Regex::new(&ADAPTER_CORES.join("|")).unwrap())
}

/// Start of the first adapter core in `seq`.
pub fn adapter_position(seq: &str) -> Option<usize> {
    let m = adapter_re().find(seq)?;
    // A TruSeq mid-core hit sits 7 bases into the adapter (AGATCGGAAGAGCACACGTCT...).
    Some(if m.as_str() == ADAPTER_CORES[2] {
        m.start().saturating_sub(7)
    } else {
        m.start()
    })
}

/// Round half away from zero at `d` decimals (ties are vanishingly rare in practice).
pub fn rnd(x: f64, d: i32) -> f64 {
    let p = 10f64.powi(d);
    (x * p).round() / p
}

fn mean(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / xs.len() as f64
}

fn pstdev(xs: &[f64]) -> f64 {
    let m = mean(xs);
    (xs.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / xs.len() as f64).sqrt()
}

pub fn is_tandem(kmer: &str, max_period: usize) -> bool {
    let b = kmer.as_bytes();
    (1..=max_period).any(|p| (0..b.len().saturating_sub(p)).all(|i| b[i] == b[i + p]))
}

fn low_complexity(s: &str) -> bool {
    let b = s.as_bytes();
    if b.len() < 3 {
        return false;
    }
    let n = b.len() - 2;
    let distinct: HashSet<&[u8]> = b.windows(3).collect();
    (distinct.len() as f64) < 0.2 * n.min(64) as f64
}

/// All v1 features for one run.
/// The first `n` bases (reads are ASCII; a stray multi-byte character keeps the whole read).
fn prefix(s: &str, n: usize) -> &str {
    s.get(..n).unwrap_or(s)
}

/// Read cycles counted one by one in [`start_counts`]; later ones are pooled.
pub const START_CYCLES: usize = 30;

/// Base counts by read cycle, as `A,C,G,T` groups joined by `;`: cycles 1-30, then cycles
/// 31-300 pooled. How a library was made (random-hexamer priming, Tn5, enzymatic
/// fragmentation) shows in the first dozen cycles against the later ones (E030). Raw counts,
/// so any score can be worked out later without the reads. Other bases aren't counted.
fn start_counts<'a>(inserts: impl Iterator<Item = &'a str>) -> priming::Counts {
    let mut c = [[0u64; 4]; START_CYCLES + 1];
    for s in inserts {
        for (i, b) in s.bytes().take(RRNA_PREFIX).enumerate() {
            if let Some(j) = b"ACGT".iter().position(|&x| x == b) {
                c[i.min(START_CYCLES)][j] += 1;
            }
        }
    }
    c
}

fn format_counts(c: &priming::Counts) -> String {
    let group = |g: &[u64; 4]| g.map(|x| x.to_string()).join(",");
    c.iter().map(group).collect::<Vec<_>>().join(";")
}

pub fn features(reads: &[Read]) -> Features {
    let mut f = Features::new();
    let n = reads.len();
    f.insert("reads_sampled".into(), json!(n));
    if n == 0 {
        f.insert("informative_reads".into(), json!(0));
        return f;
    }
    let raw: Vec<String> = reads.iter().map(|r| r.seq.to_ascii_uppercase()).collect();
    let mut raw_lens: Vec<usize> = raw.iter().map(|s| s.len()).collect();
    raw_lens.sort_unstable();
    f.insert("read_len_median".into(), json!(raw_lens[n / 2]));
    let lf: Vec<f64> = raw_lens.iter().map(|&x| x as f64).collect();
    f.insert(
        "read_len_cv".into(),
        json!(rnd(pstdev(&lf) / mean(&lf).max(1.0), 3)),
    );

    let ad: Vec<Option<usize>> = raw.iter().map(|s| adapter_position(s)).collect();
    let nf = n as f64;
    f.insert(
        "adapter_frac".into(),
        json!(rnd(ad.iter().flatten().count() as f64 / nf, 3)),
    );
    let dimers = ad.iter().flatten().filter(|&&p| p < DIMER_INSERT).count();
    f.insert("dimer_frac".into(), json!(rnd(dimers as f64 / nf, 3)));
    let seqs: Vec<&str> = raw
        .iter()
        .zip(&ad)
        .map(|(s, p)| match p {
            Some(p) => &s[..*p],
            None => s.as_str(),
        })
        .filter(|s| s.len() >= MIN_INSERT)
        .collect();
    let m = seqs.len();
    f.insert("informative_reads".into(), json!(m));
    f.insert("informative_frac".into(), json!(rnd(m as f64 / nf, 3)));
    let g20 = "G".repeat(20);
    f.insert(
        "polyg_frac".into(),
        json!(rnd(
            raw.iter().filter(|s| s.contains(&g20)).count() as f64 / nf,
            3
        )),
    );
    let nbases: usize = raw
        .iter()
        .map(|s| s.bytes().filter(|&b| b == b'N').count())
        .sum();
    let total: usize = raw_lens.iter().sum();
    f.insert(
        "n_base_frac".into(),
        json!(rnd(nbases as f64 / total.max(1) as f64, 4)),
    );
    f.insert(
        "low_complexity_frac".into(),
        json!(rnd(
            raw.iter().filter(|s| low_complexity(s)).count() as f64 / nf,
            3
        )),
    );
    let quals: HashSet<char> = reads
        .iter()
        .take(500)
        .flat_map(|r| r.qual.chars())
        .collect();
    f.insert("qual_alphabet".into(), json!(quals.len()));
    if m == 0 {
        return f;
    }
    // The two priming measures count different inserts (E030): all of 40+ bases, and distinct ones.
    let long: Vec<&str> = seqs.iter().copied().filter(|s| s.len() >= 40).collect();
    let starts = start_counts(long.iter().copied());
    let distinct: HashSet<&str> = seqs.iter().map(|s| prefix(s, RRNA_PREFIX)).collect();
    let starts_distinct = start_counts(distinct.into_iter());
    f.insert(
        "start_gc_delta".into(),
        json!(rnd(priming::gc_delta(&starts_distinct), 4)),
    );
    f.insert(
        "hexamer_score".into(),
        json!(rnd(priming::hexamer_score(&starts, long.len()), 3)),
    );
    f.insert("start_counts".into(), json!(format_counts(&starts)));
    f.insert(
        "start_counts_distinct".into(),
        json!(format_counts(&starts_distinct)),
    );
    let mf = m as f64;
    let mut lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    lens.sort_unstable();
    f.insert("insert_len_median".into(), json!(lens[m / 2]));

    // Read-start diversity.
    let mut pre: HashMap<&str, usize> = HashMap::new();
    for s in &seqs {
        *pre.entry(&s[..s.len().min(20)]).or_default() += 1;
    }
    let mut pc: Vec<usize> = pre.values().copied().collect();
    pc.sort_unstable_by(|a, b| b.cmp(a));
    f.insert(
        "top10_prefix_frac".into(),
        json!(rnd(pc.iter().take(10).sum::<usize>() as f64 / mf, 3)),
    );
    f.insert("uniq20_frac".into(), json!(rnd(pre.len() as f64 / mf, 3)));

    // Primers in the first PRIMER_WINDOW bases.
    let hits: Vec<Vec<Option<usize>>> = primer_res()
        .iter()
        .map(|re| {
            seqs.iter()
                .map(|s| re.find(&s[..s.len().min(PRIMER_WINDOW)]).map(|x| x.start()))
                .collect()
        })
        .collect();
    let counts: Vec<usize> = hits.iter().map(|h| h.iter().flatten().count()).collect();
    let mut best = 0;
    for (i, &c) in counts.iter().enumerate() {
        if c > counts[best] {
            best = i;
        }
    }
    let best_name = if counts[best] > 0 {
        PRIMERS[best].0
    } else {
        ""
    };
    f.insert("primer_best".into(), json!(best_name));
    f.insert(
        "primer_best_frac".into(),
        json!(rnd(counts[best] as f64 / mf, 3)),
    );
    let mut offs: Vec<f64> = hits[best].iter().flatten().map(|&o| o as f64).collect();
    offs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = if offs.is_empty() {
        -1.0
    } else if offs.len() % 2 == 1 {
        offs[offs.len() / 2]
    } else {
        (offs[offs.len() / 2 - 1] + offs[offs.len() / 2]) / 2.0
    };
    f.insert("primer_best_offset".into(), json!(med));
    let any_hit = |i: usize, tgt: Option<&str>| {
        hits.iter()
            .zip(PRIMERS)
            .any(|(h, p)| h[i].is_some() && tgt.is_none_or(|t| t == p.2))
    };
    f.insert(
        "primer_any_frac".into(),
        json!(rnd(
            (0..m).filter(|&i| any_hit(i, None)).count() as f64 / mf,
            3
        )),
    );
    for tgt in ["16S", "ITS", "18S"] {
        let c = (0..m).filter(|&i| any_hit(i, Some(tgt))).count();
        f.insert(format!("primer_{tgt}_frac"), json!(rnd(c as f64 / mf, 3)));
    }

    // Primer-free anchor: most common 12-mer in read starts, once per read.
    let mut anchor: HashMap<&str, usize> = HashMap::new();
    for s in &seqs {
        let w = &s[..s.len().min(PRIMER_WINDOW)];
        let ks: HashSet<&str> = (0..(w.len() + 1).saturating_sub(12))
            .map(|i| &w[i..i + 12])
            .filter(|k| !k.contains('N'))
            .collect();
        for k in ks {
            *anchor.entry(k).or_default() += 1;
        }
    }
    let (a_kmer, a_cnt) = anchor
        .iter()
        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(k, c)| (k.to_string(), *c))
        .unwrap_or_default();
    let anchor_frac = rnd(a_cnt as f64 / mf, 3);
    f.insert("anchor_frac".into(), json!(anchor_frac));
    f.insert("anchor_kmer".into(), json!(a_kmer));

    // 16S starts: region, strand balance, and per-read amplicon tags.
    let starts: Vec<Option<(char, i64)>> = seqs
        .iter()
        .map(|s| targets::read_start(s.as_bytes()))
        .collect();
    let reg = targets::region(&starts);
    f.insert("ecoli_mapped_frac".into(), json!(rnd(reg.mapped_frac, 3)));
    if let Some((st, pos)) = reg.start {
        f.insert("ecoli_start".into(), json!(format!("{st}{pos}")));
        f.insert("ecoli_start_frac".into(), json!(rnd(reg.start_frac, 3)));
        f.insert("region_16s".into(), json!(reg.region));
    }
    f.insert(
        "primer_target".into(),
        json!(targets::primer_target(best_name)),
    );
    let near_start = |x: &Option<(char, i64)>| match (x, reg.start) {
        (Some((s, p)), Some((bs, bp))) => *s == bs && (p - bp).abs() <= 5,
        _ => false,
    };
    let scattered: Vec<char> = starts
        .iter()
        .filter(|x| x.is_some() && !near_start(x))
        .map(|x| x.unwrap().0)
        .collect();
    f.insert("rrna_mapped_reads".into(), json!(scattered.len()));
    let plus = if scattered.is_empty() {
        -1.0
    } else {
        rnd(
            scattered.iter().filter(|&&c| c == '+').count() as f64 / scattered.len() as f64,
            3,
        )
    };
    f.insert("rrna_plus_frac".into(), json!(plus));
    let mut tagged: Vec<bool> = (0..m).map(|i| any_hit(i, None)).collect();
    if reg.start.is_some() && rnd(reg.start_frac, 3) >= 0.01 {
        for (t, x) in tagged.iter_mut().zip(&starts) {
            *t = *t || near_start(x);
        }
    }

    // Whole-read redundancy.
    let uniq: HashSet<&str> = seqs.iter().copied().collect();
    f.insert(
        "dup_read_frac".into(),
        json!(rnd(1.0 - uniq.len() as f64 / mf, 3)),
    );
    let mut km: HashMap<&str, usize> = HashMap::new();
    for s in &uniq {
        let ks: HashSet<&str> = (0..(s.len() + 1).saturating_sub(21))
            .map(|i| &s[i..i + 21])
            .collect();
        for k in ks {
            *km.entry(k).or_default() += 1;
        }
    }
    let tot: usize = km.values().sum();
    let shared: usize = km.values().filter(|&&c| c > 1).sum();
    f.insert(
        "kmer_shared_frac".into(),
        json!(if tot > 0 {
            rnd(shared as f64 / tot as f64, 3)
        } else {
            0.0
        }),
    );

    // Composition and per-cycle entropy over the first 30 cycles.
    let gc: Vec<f64> = seqs
        .iter()
        .map(|s| s.bytes().filter(|&b| b == b'G' || b == b'C').count() as f64 / s.len() as f64)
        .collect();
    f.insert("gc_mean".into(), json!(rnd(mean(&gc), 3)));
    f.insert("gc_sd".into(), json!(rnd(pstdev(&gc), 3)));
    let ent: Vec<f64> = (0..30)
        .map(|i| {
            let mut col: HashMap<u8, usize> = HashMap::new();
            for s in &seqs {
                if let Some(&b) = s.as_bytes().get(i) {
                    *col.entry(b).or_default() += 1;
                }
            }
            let t: usize = col.values().sum();
            if t == 0 {
                return 0.0;
            }
            -col.values()
                .map(|&c| c as f64 / t as f64 * (c as f64 / t as f64).log2())
                .sum::<f64>()
        })
        .collect();
    f.insert("start_entropy".into(), json!(rnd(mean(&ent), 3)));

    // rRNA (SSU, LSU-only) over the first RRNA_PREFIX bases of each read.
    let ssu: Vec<bool> = seqs
        .iter()
        .map(|s| rrna::is_rrna(&s.as_bytes()[..s.len().min(RRNA_PREFIX)], rrna::ssu()))
        .collect();
    let lsu_flags: Vec<bool> = seqs
        .iter()
        .map(|s| rrna::is_rrna(&s.as_bytes()[..s.len().min(RRNA_PREFIX)], rrna::lsu()))
        .collect();
    let lsu = lsu_flags.iter().filter(|&&x| x).count();
    // Bacterial small RNAs (tmRNA, 6S, RNase P, SRP; E018): single-copy genes, but among
    // the most abundant transcripts, and kept through rRNA depletion. rRNA reads don't
    // count: some Rfam RNase P sequences share k-mers with SSU rRNA.
    let srna = seqs
        .iter()
        .zip(ssu.iter().zip(&lsu_flags))
        .filter(|(s, (a, b))| {
            !**a && !**b && rrna::is_rrna(&s.as_bytes()[..s.len().min(RRNA_PREFIX)], rrna::srna())
        })
        .count();
    f.insert("srna_frac".into(), json!(rnd(srna as f64 / mf, 4)));
    let ssu_frac = rnd(ssu.iter().filter(|&&x| x).count() as f64 / mf, 3);
    f.insert("rrna_ssu_frac".into(), json!(ssu_frac));
    f.insert("rrna_lsu_frac".into(), json!(rnd(lsu as f64 / mf, 3)));
    for (t, g) in tagged.iter_mut().zip(&ssu) {
        *t = *t || *g;
    }
    for (name, set) in [
        ("phix_frac", rrna::controls::phix()),
        ("syndna_frac", rrna::controls::syndna()),
    ] {
        let c = seqs
            .iter()
            .filter(|s| rrna::controls::is_control(&s.as_bytes()[..s.len().min(RRNA_PREFIX)], set))
            .count();
        f.insert(name.into(), json!(rnd(c as f64 / mf, 3)));
    }
    let tandem = is_tandem(&a_kmer, 6);
    f.insert("anchor_tandem".into(), json!(tandem as u8));
    let len_ok = (ANCHOR_READ_LEN.0..=ANCHOR_READ_LEN.1).contains(&raw_lens[n / 2]);
    let mut down: HashMap<&str, usize> = HashMap::new();
    if !a_kmer.is_empty() {
        for s in &seqs {
            let w = &s[..s.len().min(PRIMER_WINDOW)];
            if let Some(i) = w.find(a_kmer.as_str()) {
                let j = i + 12 + ANCHOR_DOWNSTREAM_GAP;
                if s.len() >= j + 12 {
                    *down.entry(&s[j..j + 12]).or_default() += 1;
                }
            }
        }
    }
    let nd: usize = down.values().sum();
    let down_frac = if nd >= ANCHOR_DOWNSTREAM_MIN_READS {
        rnd(*down.values().max().unwrap() as f64 / nd as f64, 3)
    } else {
        -1.0
    };
    f.insert("anchor_downstream_frac".into(), json!(down_frac));
    let shared_after = nd < ANCHOR_DOWNSTREAM_MIN_READS || down_frac >= ANCHOR_DOWNSTREAM_MIN;
    if anchor_frac >= ANCHOR_TAG_MIN && !tandem && len_ok && shared_after {
        for (t, s) in tagged.iter_mut().zip(&seqs) {
            *t = *t || s[..s.len().min(PRIMER_WINDOW)].contains(a_kmer.as_str());
        }
    }
    f.insert(
        "amplicon_read_frac".into(),
        json!(rnd(tagged.iter().filter(|&&t| t).count() as f64 / mf, 3)),
    );

    // Best guess at the marker.
    let pt = targets::primer_target(best_name);
    let target = if !pt.is_empty() && rnd(counts[best] as f64 / mf, 3) >= 0.05 {
        pt.to_string()
    } else if !reg.region.is_empty() && rnd(reg.start_frac, 3) >= 0.05 {
        let region = if reg.region.contains("full-length") && raw_lens[n / 2] > 1200 {
            "full-length".to_string()
        } else {
            reg.region.clone()
        };
        format!("16S {region}")
    } else if ssu_frac >= 0.5 {
        "16S".to_string()
    } else {
        String::new()
    };
    f.insert("target_call".into(), json!(target));
    f
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(seq: &str) -> Read {
        Read {
            name: "r".into(),
            seq: seq.into(),
            qual: "I".repeat(seq.len()),
        }
    }

    #[test]
    fn adapters() {
        let truseq = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
        assert_eq!(
            adapter_position(&format!("{}{truseq}", "ACGT".repeat(10))),
            Some(41)
        );
        assert_eq!(
            adapter_position(&format!("{}{}", &truseq[3..], "ACGT".repeat(5))),
            Some(0)
        );
        assert_eq!(adapter_position("ACGTACGTACGT"), None);
    }

    #[test]
    fn amplicon_vs_shotgun() {
        let mut x: u64 = 7;
        let mut rand_seq = |len: usize| -> String {
            (0..len)
                .map(|_| {
                    x = x
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 62) as usize] as char
                })
                .collect()
        };
        let amp: Vec<Read> = (0..500)
            .map(|_| read(&format!("GTGCCAGCAGCCGCGGTAA{}", rand_seq(131))))
            .collect();
        let shot: Vec<Read> = (0..500).map(|_| read(&rand_seq(150))).collect();
        let fa = features(&amp);
        let fs = features(&shot);
        assert_eq!(fa["primer_best"], "515F");
        assert_eq!(fa["amplicon_read_frac"], 1.0);
        assert!(fs["amplicon_read_frac"].as_f64().unwrap() < 0.05);
        assert_eq!(fs["uniq20_frac"], 1.0);
    }

    #[test]
    fn tandem() {
        assert!(is_tandem("TCCATTCCATTC", 6) && is_tandem("AAAAAAAAAAAA", 6) && is_tandem("", 6));
        assert!(!is_tandem("GTGCCAGCAGCC", 6));
    }

    #[test]
    fn start_counts_by_cycle() {
        let long = format!("{}{}", "AN", "C".repeat(400));
        let c = format_counts(&start_counts(["ACGT", long.as_str()].into_iter()));
        let g: Vec<&str> = c.split(';').collect();
        assert_eq!(g.len(), 31);
        // Cycle 1: two A. Cycle 2: C, and an N that isn't counted. Cycle 3: G and C.
        assert_eq!(g[..4], ["2,0,0,0", "0,1,0,0", "0,1,1,0", "0,1,0,1"]);
        assert_eq!(g[30], "0,270,0,0"); // cycles 31-300, nothing beyond
    }
}
