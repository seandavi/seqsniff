//! The v1 decision rule and the archive label check (calibration E005).

use crate::signals::Features;
use serde::{Deserialize, Serialize};

pub const DEFAULT_THRESHOLDS: &str = include_str!("../thresholds.toml");

#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Thresholds {
    pub low_info: LowInfo,
    pub amplicon: Amplicon,
    pub mixed: Mixed,
    pub metatranscriptome: Rna,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct LowInfo {
    pub min_reads: u64,
    pub min_sampled: u64,
    pub min_informative_frac: f64,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Amplicon {
    pub min_amplicon_frac: f64,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Mixed {
    pub min_amplicon_frac: f64,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Rna {
    pub min_lsu_frac: f64,
    pub min_mapped_reads: u64,
    pub max_strand_balance: f64,
    /// Small-RNA share at or above which an otherwise-shotgun run is RNA (E018). Older
    /// config files without it get the shipped value.
    #[serde(default = "default_min_srna_frac")]
    pub min_srna_frac: f64,
}

fn default_min_srna_frac() -> f64 {
    0.01
}

impl Default for Thresholds {
    fn default() -> Self {
        toml::from_str(DEFAULT_THRESHOLDS).expect("embedded thresholds.toml parses")
    }
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct Verdict {
    pub verdict: &'static str,
    pub reason: String,
    pub target: String,
    pub amplicon_frac: f64,
}

fn num(f: &Features, k: &str, default: f64) -> f64 {
    f.get(k).and_then(|v| v.as_f64()).unwrap_or(default)
}

fn pct(x: f64, decimals: usize) -> String {
    format!("{:.*}%", decimals, x * 100.0)
}

/// Rules in order: low-info, metatranscriptome by LSU, amplicon, metatranscriptome by
/// strand, mixed, metatranscriptome by small RNAs, shotgun. The first that matches gives the verdict and the reason.
pub fn decide(f: &Features, t: &Thresholds, read_count: Option<u64>) -> Verdict {
    let amp = num(f, "amplicon_read_frac", 0.0);
    let v = |verdict, reason: String, target: &str| Verdict {
        verdict,
        reason,
        target: target.to_string(),
        amplicon_frac: amp,
    };
    if let Some(rc) = read_count.filter(|&rc| rc < t.low_info.min_reads) {
        return v(
            "low-info",
            format!("near-empty: {rc} reads in the archive"),
            "",
        );
    }
    let sampled = num(f, "reads_sampled", 0.0);
    if sampled < t.low_info.min_sampled as f64 {
        return v("low-info", format!("only {sampled} reads"), "");
    }
    let informative = num(f, "informative_frac", 1.0);
    if informative < t.low_info.min_informative_frac {
        return v(
            "low-info",
            format!(
                "{} of reads are adapter dimers or have no insert",
                pct(1.0 - informative, 0)
            ),
            "",
        );
    }
    let target = f
        .get("target_call")
        .and_then(|x| x.as_str())
        .unwrap_or("")
        .to_string();
    let lsu = num(f, "rrna_lsu_frac", 0.0);
    if lsu >= t.metatranscriptome.min_lsu_frac {
        return v(
            "metatranscriptome",
            format!("{} LSU rRNA reads", pct(lsu, 1)),
            "",
        );
    }
    if amp >= t.amplicon.min_amplicon_frac {
        return v(
            "amplicon",
            format!("{} of reads look amplicon-derived", pct(amp, 0)),
            &target,
        );
    }
    let mapped = num(f, "rrna_mapped_reads", 0.0);
    let plus = num(f, "rrna_plus_frac", -1.0);
    if mapped >= t.metatranscriptome.min_mapped_reads as f64
        && (plus - 0.5).abs() * 2.0 >= 1.0 - t.metatranscriptome.max_strand_balance
    {
        return v(
            "metatranscriptome",
            format!(
                "rRNA reads on one strand ({} plus): a stranded RNA library",
                pct(plus, 0)
            ),
            "",
        );
    }
    if amp >= t.mixed.min_amplicon_frac {
        return v(
            "mixed",
            format!(
                "random read starts, but {} of reads look amplicon-derived",
                pct(amp, 0)
            ),
            &target,
        );
    }
    // Small RNAs (E018): unstranded, rRNA-depleted RNA libraries have little LSU and
    // balanced strands, but keep tmRNA/6S/RNase P reads, which DNA almost never has.
    let srna = num(f, "srna_frac", 0.0);
    if srna >= t.metatranscriptome.min_srna_frac {
        return v(
            "metatranscriptome",
            format!(
                "{} small-RNA reads (tmRNA, 6S, RNase P, SRP): an RNA library",
                pct(srna, 1)
            ),
            "",
        );
    }
    v(
        "shotgun",
        format!("random read starts; {} amplicon-like reads", pct(amp, 1)),
        "",
    )
}

/// What an archive `library_strategy` claims, as a verdict; `None` makes no claim.
pub fn label_claim(strategy: &str) -> Option<&'static str> {
    match strategy {
        "WGS" | "WGA" => Some("shotgun"),
        "AMPLICON" => Some("amplicon"),
        "RNA-Seq" => Some("metatranscriptome"),
        _ => None,
    }
}

/// Empty when the label agrees or makes no claim; otherwise `label=X verdict=Y`.
pub fn label_check(verdict: &str, strategy: &str) -> String {
    match label_claim(strategy) {
        Some(claim) if verdict != "low-info" && verdict != claim => {
            format!("label={strategy} verdict={verdict}")
        }
        _ => String::new(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn base() -> Features {
        let v = json!({"reads_sampled": 3000, "informative_frac": 1.0, "amplicon_read_frac": 0.003,
            "rrna_lsu_frac": 0.003, "rrna_mapped_reads": 30, "rrna_plus_frac": 0.5, "target_call": ""});
        v.as_object().unwrap().clone()
    }

    fn with(k: &str, x: serde_json::Value) -> Features {
        let mut f = base();
        f.insert(k.into(), x);
        f
    }

    #[test]
    fn rule_order() {
        let t = Thresholds::default();
        assert_eq!(decide(&base(), &t, None).verdict, "shotgun");
        assert_eq!(
            decide(&with("amplicon_read_frac", json!(0.98)), &t, None).verdict,
            "amplicon"
        );
        assert_eq!(
            decide(&with("amplicon_read_frac", json!(0.3)), &t, None).verdict,
            "mixed"
        );
        let mut f = with("amplicon_read_frac", json!(0.5));
        f.insert("rrna_lsu_frac".into(), json!(0.3));
        assert_eq!(decide(&f, &t, None).verdict, "metatranscriptome");
        assert_eq!(
            decide(&with("rrna_plus_frac", json!(0.01)), &t, None).verdict,
            "metatranscriptome"
        );
        assert_eq!(
            decide(&with("informative_frac", json!(0.2)), &t, None).verdict,
            "low-info"
        );
        assert_eq!(decide(&base(), &t, Some(40)).verdict, "low-info");
    }

    #[test]
    fn labels() {
        assert_eq!(label_check("amplicon", "WGS"), "label=WGS verdict=amplicon");
        assert_eq!(label_check("shotgun", "WGS"), "");
        assert_eq!(label_check("amplicon", "OTHER"), "");
    }
}

/// Layout and platform checks against the archive labels (issue #21). Empty when nothing
/// disagrees; otherwise `;`-separated flags.
///
/// - PAIRED with a single FASTQ that isn't interleaved, and about one read's worth of bases
///   per spot: only one mate was deposited.
/// - SINGLE with two or more FASTQ files.
/// - Long reads (median over 1,000 bases) on a short-read platform, or short reads (median
///   under 200) labeled PacBio/ONT.
pub fn layout_check(
    layout: &str,
    platform: &str,
    fastq_files: usize,
    bases_per_spot: Option<f64>,
    read_len_median: f64,
    interleaved_frac: f64,
) -> String {
    let mut flags = Vec::new();
    if layout == "PAIRED" && fastq_files == 1 && interleaved_frac < 0.5 {
        let one_mate = bases_per_spot.is_none_or(|b| b < 1.5 * read_len_median);
        if one_mate {
            flags.push("label=PAIRED reads=single (one FASTQ, one read per spot)".to_string());
        }
    }
    if layout == "SINGLE" && fastq_files >= 2 {
        flags.push(format!("label=SINGLE files={fastq_files}"));
    }
    let short_platform = matches!(
        platform,
        "ILLUMINA" | "BGISEQ" | "DNBSEQ" | "ION_TORRENT" | "LS454"
    );
    if short_platform && read_len_median > 1000.0 {
        flags.push(format!(
            "platform={platform} reads=long ({read_len_median:.0} bp)"
        ));
    }
    if matches!(platform, "PACBIO_SMRT" | "OXFORD_NANOPORE") && read_len_median < 200.0 {
        flags.push(format!(
            "platform={platform} reads=short ({read_len_median:.0} bp)"
        ));
    }
    flags.join("; ")
}

#[cfg(test)]
mod layout_tests {
    use super::layout_check;

    #[test]
    fn layout_flags() {
        // SRR15674185: PAIRED, one file holding only mate 2, 100 bases per spot.
        assert!(layout_check("PAIRED", "BGISEQ", 1, Some(100.0), 100.0, 0.0)
            .starts_with("label=PAIRED"));
        assert_eq!(
            layout_check("PAIRED", "ILLUMINA", 2, Some(300.0), 150.0, 0.0),
            ""
        );
        assert_eq!(
            layout_check("PAIRED", "ILLUMINA", 1, Some(300.0), 150.0, 1.0),
            ""
        ); // interleaved
        assert_eq!(
            layout_check("SINGLE", "ILLUMINA", 2, None, 150.0, 0.0),
            "label=SINGLE files=2"
        );
        assert!(layout_check("SINGLE", "ILLUMINA", 1, None, 1500.0, 0.0).contains("reads=long"));
        assert_eq!(
            layout_check("SINGLE", "PACBIO_SMRT", 1, None, 1450.0, 0.0),
            ""
        );
    }
}

/// Known controls (issue #20): `mostly PhiX` / `mostly synDNA` when at least half the reads
/// are control reads; otherwise the spike-in share when it is at least 1%.
pub fn control_check(f: &Features) -> String {
    let phix = num(f, "phix_frac", 0.0);
    let syn = num(f, "syndna_frac", 0.0);
    let mut flags = Vec::new();
    for (name, x) in [("PhiX", phix), ("synDNA", syn)] {
        if x >= 0.5 {
            flags.push(format!("mostly {name} ({})", pct(x, 0)));
        } else if x >= 0.01 {
            flags.push(format!("{name} spike-in {}", pct(x, 1)));
        }
    }
    flags.join("; ")
}
