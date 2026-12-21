//! The benchmark as an integration test (issue #13): the decision rule, applied to the
//! committed benchmark features, must reproduce the committed verdicts exactly.
//! The fixture is the latest scoring experiment's verdicts (E023: the current rule on all
//! 1,330 runs, batch 2 included; E021 has the rule before it on the same runs; E018, E016
//! and E015 earlier rules on the first 968; E005 the original 628-run calibration). Update it deliberately when the
//! rule, the thresholds or the benchmark change.

use seqsniff::decide::{decide, Thresholds};
use seqsniff::output::FEATURE_COLUMNS;
use serde_json::{json, Value};
use std::collections::HashMap;

fn read_tsv(path: &str) -> Vec<HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut lines = text.lines();
    let header: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(String::from)
        .collect();
    lines
        .map(|l| {
            header
                .iter()
                .cloned()
                .zip(l.split('\t').map(String::from))
                .collect()
        })
        .collect()
}

#[test]
fn benchmark_verdicts_are_stable() {
    let feats = read_tsv("benchmark/features.tsv");
    let expected: HashMap<String, String> =
        read_tsv("calibration/experiments/e023_ont_anchor/after/verdicts.tsv")
            .into_iter()
            .map(|r| (r["run_accession"].clone(), r["verdict"].clone()))
            .collect();
    let t = Thresholds::default();
    let mut changed = Vec::new();
    for row in &feats {
        let mut f = serde_json::Map::new();
        for c in FEATURE_COLUMNS {
            if let Some(v) = row.get(*c).filter(|v| !v.is_empty()) {
                let val = v
                    .parse::<f64>()
                    .map(|x| json!(x))
                    .unwrap_or(Value::String(v.clone()));
                f.insert((*c).to_string(), val);
            }
        }
        let rc = row.get("ena_read_count").and_then(|x| x.parse().ok());
        let got = decide(&f, &t, rc).verdict;
        let run = &row["run_accession"];
        if expected.get(run).map(String::as_str) != Some(got) {
            changed.push(format!(
                "{run}: expected {:?}, got {got}",
                expected.get(run)
            ));
        }
    }
    assert_eq!(feats.len(), expected.len(), "fixture sizes differ");
    assert!(
        changed.is_empty(),
        "{} verdicts changed:\n{}",
        changed.len(),
        changed.join("\n")
    );
}
