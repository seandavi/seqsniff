//! Output: per-run TSV or JSON lines, the per-study rollup, and the keep-list.

use crate::Record;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::io::Write;

/// Feature columns, in output order.
pub const FEATURE_COLUMNS: &[&str] = &[
    "reads_sampled",
    "informative_reads",
    "informative_frac",
    "read_len_median",
    "read_len_cv",
    "insert_len_median",
    "adapter_frac",
    "dimer_frac",
    "polyg_frac",
    "n_base_frac",
    "low_complexity_frac",
    "qual_alphabet",
    "top10_prefix_frac",
    "uniq20_frac",
    "primer_best",
    "primer_best_frac",
    "primer_best_offset",
    "primer_any_frac",
    "primer_16S_frac",
    "primer_ITS_frac",
    "primer_18S_frac",
    "anchor_kmer",
    "anchor_frac",
    "anchor_tandem",
    "anchor_downstream_frac",
    "ecoli_mapped_frac",
    "ecoli_start",
    "ecoli_start_frac",
    "region_16s",
    "primer_target",
    "target_call",
    "rrna_ssu_frac",
    "rrna_lsu_frac",
    "srna_frac",
    "rrna_mapped_reads",
    "rrna_plus_frac",
    "amplicon_read_frac",
    "dup_read_frac",
    "kmer_shared_frac",
    "gc_mean",
    "gc_sd",
    "start_entropy",
    "interleaved_frac",
    "phix_frac",
    "syndna_frac",
    "start_gc_delta",
    "hexamer_score",
];

/// Extra columns of `--slices` only: raw base counts by read cycle (`signals::start_counts`),
/// over inserts of 40+ bases, and over distinct inserts of 30+ bases.
pub const SLICE_COLUMNS: &[&str] = &["start_counts", "start_counts_distinct"];

pub const META_COLUMNS: &[&str] = &[
    "study_accession",
    "sample_accession",
    "library_strategy",
    "library_selection",
    "library_source",
    "instrument_platform",
    "instrument_model",
    "library_layout",
    "scientific_name",
    "read_count",
];

pub const CORE_COLUMNS: &[&str] = &[
    "verdict",
    "target",
    "amplicon_frac",
    "p_stable",
    "confidence",
    "middle_verdict",
    "reason",
    "label_flag",
    "layout_flag",
    "control_flag",
    "error",
];

fn cell(v: Option<&Value>) -> String {
    match v {
        None | Some(Value::Null) => String::new(),
        Some(Value::String(s)) => s.clone(),
        Some(x) => x.to_string(),
    }
}

/// One record as a JSON object with every column.
pub fn to_json(r: &Record) -> Value {
    let mut o = serde_json::Map::new();
    o.insert("run_accession".into(), json!(r.run));
    let meta = r.meta.as_ref().map(|m| serde_json::to_value(m).unwrap());
    for c in META_COLUMNS {
        o.insert(
            (*c).into(),
            meta.as_ref()
                .and_then(|m| m.get(*c))
                .cloned()
                .unwrap_or(json!("")),
        );
    }
    let v = r.verdict.as_ref();
    o.insert("verdict".into(), json!(v.map(|v| v.verdict).unwrap_or("")));
    o.insert(
        "target".into(),
        json!(v.map(|v| v.target.as_str()).unwrap_or("")),
    );
    o.insert(
        "amplicon_frac".into(),
        v.map(|v| json!(v.amplicon_frac)).unwrap_or(Value::Null),
    );
    o.insert(
        "p_stable".into(),
        v.map(|v| json!(v.p_stable)).unwrap_or(Value::Null),
    );
    o.insert(
        "reason".into(),
        json!(v.map(|v| v.reason.as_str()).unwrap_or("")),
    );
    o.insert("confidence".into(), json!(r.confidence));
    o.insert("middle_verdict".into(), json!(r.middle_verdict));
    o.insert("label_flag".into(), json!(r.label_flag));
    o.insert("layout_flag".into(), json!(r.layout_flag));
    o.insert("control_flag".into(), json!(r.control_flag));
    o.insert("error".into(), json!(r.error.clone().unwrap_or_default()));
    for c in FEATURE_COLUMNS {
        o.insert(
            (*c).into(),
            r.features.get(*c).cloned().unwrap_or(Value::Null),
        );
    }
    Value::Object(o)
}

pub fn header() -> Vec<&'static str> {
    let mut h = vec!["run_accession"];
    h.extend(META_COLUMNS);
    h.extend(CORE_COLUMNS);
    h.extend(FEATURE_COLUMNS);
    h
}

pub fn write_tsv_row<W: Write>(w: &mut W, r: &Record) -> std::io::Result<()> {
    let j = to_json(r);
    let row: Vec<String> = header()
        .iter()
        .map(|c| cell(j.get(*c)).replace(['\t', '\n'], " "))
        .collect();
    writeln!(w, "{}", row.join("\t"))
}

/// Every sample taken from every run, one row each: which slice, its own verdict, and all
/// its features. Enough to recalculate verdicts, `p_stable` and tiers without the reads.
pub fn slices_tsv(records: &[Record]) -> String {
    let mut s = format!(
        "run_accession\tslice\tstart_spot\tverdict\tp_stable\terror\t{}\t{}\n",
        FEATURE_COLUMNS.join("\t"),
        SLICE_COLUMNS.join("\t")
    );
    for r in records {
        for x in &r.slices {
            let (verdict, p) = x
                .verdict
                .as_ref()
                .map_or(("", String::new()), |v| (v.verdict, v.p_stable.to_string()));
            let mut row = vec![
                r.run.clone(),
                x.name.into(),
                x.start.to_string(),
                verdict.into(),
                p,
                x.error.clone().unwrap_or_default(),
            ];
            let columns = FEATURE_COLUMNS.iter().chain(SLICE_COLUMNS);
            row.extend(columns.map(|c| cell(x.features.get(*c))));
            let row: Vec<String> = row.iter().map(|c| c.replace(['\t', '\n'], " ")).collect();
            s += &row.join("\t");
            s.push('\n');
        }
    }
    s
}

/// Per-study counts by verdict.
pub fn rollup(records: &[Record]) -> String {
    let verdicts = [
        "shotgun",
        "amplicon",
        "mixed",
        "metatranscriptome",
        "low-info",
        "error",
    ];
    let mut by: BTreeMap<String, BTreeMap<&str, usize>> = BTreeMap::new();
    for r in records {
        let study = r
            .meta
            .as_ref()
            .map(|m| m.study_accession.clone())
            .unwrap_or_else(|| "local".into());
        let v = r.verdict.as_ref().map(|v| v.verdict).unwrap_or("error");
        *by.entry(study).or_default().entry(v).or_default() += 1;
    }
    let mut s = format!(
        "study_accession\truns\t{}\tlabel_flags\n",
        verdicts.join("\t")
    );
    for (study, c) in &by {
        let flags = records
            .iter()
            .filter(|r| {
                r.meta.as_ref().is_some_and(|m| &m.study_accession == study)
                    && !r.label_flag.is_empty()
            })
            .count();
        let total: usize = c.values().sum();
        let cols: Vec<String> = verdicts
            .iter()
            .map(|v| c.get(v).copied().unwrap_or(0).to_string())
            .collect();
        s += &format!("{study}\t{total}\t{}\t{flags}\n", cols.join("\t"));
    }
    s
}

/// Shotgun runs to keep, grouped by BioSample: `ncbi_accession` (run) and `biosample`,
/// the input `nf-client add-samples` takes.
pub fn keep_list(records: &[Record]) -> String {
    let mut rows: Vec<(String, String)> = records
        .iter()
        .filter(|r| r.verdict.as_ref().is_some_and(|v| v.verdict == "shotgun"))
        .map(|r| {
            (
                r.meta
                    .as_ref()
                    .map(|m| m.sample_accession.clone())
                    .unwrap_or_default(),
                r.run.clone(),
            )
        })
        .collect();
    rows.sort();
    let mut s = String::from("ncbi_accession\tbiosample\n");
    for (bs, run) in rows {
        s += &format!("{run}\t{bs}\n");
    }
    s
}
