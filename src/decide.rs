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
/// strand, mixed, shotgun. The first that matches gives the verdict and the reason.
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
