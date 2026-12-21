//! Cross-sample checks over per-run output (#60, step 4): `seqsniff crosscheck`.
//!
//! A run's verdict depends only on its own reads. This layer reads per-run TSV (from
//! `seqsniff`, any version that has the metadata and `verdict` columns), groups runs that
//! should share a library prep, and flags runs that disagree with a confident group. It
//! never fetches reads and never changes a verdict.

use std::collections::{BTreeMap, HashMap};

/// A group: runs of one study on one instrument, with one layout and library source.
pub const GROUP_KEY: [&str; 4] = [
    "study_accession",
    "instrument_model",
    "library_layout",
    "library_source",
];
/// A group majority counts once at least this many runs vote...
pub const MIN_GROUP_RUNS: usize = 5;
/// ...and at least this share of them agree. Both fixed before measuring (E022).
pub const MIN_AGREEMENT: f64 = 0.8;
/// Verdicts that say nothing about the library type: they neither vote nor get flagged.
const NO_VOTE: [&str; 2] = ["low-info", ""];

pub type Row = HashMap<String, String>;

/// Rows of a per-run TSV, keyed by header name.
pub fn read_tsv(text: &str) -> Vec<Row> {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            header
                .iter()
                .map(|h| h.to_string())
                .zip(l.split('\t').map(unquote))
                .collect()
        })
        .collect()
}

/// A cell as text: tables rewritten by CSV tools (e.g. polars) quote values, and write
/// empty strings as `""`.
fn unquote(c: &str) -> String {
    c.strip_prefix('"')
        .and_then(|x| x.strip_suffix('"'))
        .unwrap_or(c)
        .to_string()
}

fn get<'a>(r: &'a Row, k: &str) -> &'a str {
    r.get(k).map(String::as_str).unwrap_or("")
}

fn votes(r: &Row) -> bool {
    get(r, "error").is_empty() && !NO_VOTE.contains(&get(r, "verdict"))
}

/// One group's summary.
pub struct Group {
    pub key: Vec<String>,
    pub runs: usize,
    pub voting: usize,
    pub majority: String,
    pub agreement: f64,
    pub verdicts: BTreeMap<String, usize>,
    pub tiers: BTreeMap<String, usize>,
}

impl Group {
    pub fn confident(&self) -> bool {
        self.voting >= MIN_GROUP_RUNS && self.agreement >= MIN_AGREEMENT
    }
}

fn key(r: &Row) -> Vec<String> {
    GROUP_KEY.iter().map(|k| get(r, k).to_string()).collect()
}

pub fn groups(rows: &[Row]) -> BTreeMap<Vec<String>, Group> {
    let mut out: BTreeMap<Vec<String>, Group> = BTreeMap::new();
    for r in rows {
        let g = out.entry(key(r)).or_insert_with(|| Group {
            key: key(r),
            runs: 0,
            voting: 0,
            majority: String::new(),
            agreement: 0.0,
            verdicts: BTreeMap::new(),
            tiers: BTreeMap::new(),
        });
        g.runs += 1;
        let v = if get(r, "error").is_empty() {
            get(r, "verdict")
        } else {
            "error"
        };
        *g.verdicts.entry(v.to_string()).or_default() += 1;
        if let Some(t) = r.get("confidence").filter(|t| !t.is_empty()) {
            *g.tiers.entry(t.clone()).or_default() += 1;
        }
        if votes(r) {
            g.voting += 1;
        }
    }
    for g in out.values_mut() {
        // Majority among voting verdicts; ties go to the alphabetically first verdict.
        let best = g
            .verdicts
            .iter()
            .filter(|(v, _)| !NO_VOTE.contains(&v.as_str()) && v.as_str() != "error")
            .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)));
        if let Some((v, &n)) = best {
            g.majority = v.clone();
            g.agreement = n as f64 / g.voting.max(1) as f64;
        }
    }
    out
}

/// Per-run flag: why this run disagrees with its confident group, or "".
pub fn group_flag(r: &Row, g: &Group) -> String {
    let v = get(r, "verdict");
    if !votes(r) || !g.confident() || v == g.majority {
        return String::new();
    }
    let agree = g.verdicts.get(&g.majority).copied().unwrap_or(0);
    format!(
        "{v} among {agree} of {} siblings called {} (same study, instrument, layout, source)",
        g.voting, g.majority
    )
}

/// Per-run TSV: the run, its group's summary and its flag.
pub fn runs_tsv(rows: &[Row], gs: &BTreeMap<Vec<String>, Group>) -> String {
    let mut s = String::from(
        "run_accession\tstudy_accession\tverdict\tconfidence\tgroup_runs\tgroup_majority\tgroup_agreement\tgroup_flag\n",
    );
    for r in rows {
        let g = &gs[&key(r)];
        s += &format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\n",
            get(r, "run_accession"),
            get(r, "study_accession"),
            if get(r, "error").is_empty() {
                get(r, "verdict")
            } else {
                "error"
            },
            get(r, "confidence"),
            g.runs,
            g.majority,
            g.agreement,
            group_flag(r, g)
        );
    }
    s
}

/// Per-group TSV.
pub fn groups_tsv(gs: &BTreeMap<Vec<String>, Group>) -> String {
    let mut s = format!(
        "{}\truns\tvoting\tmajority\tagreement\tconfident\tverdicts\ttiers\n",
        GROUP_KEY.join("\t")
    );
    let fmt = |m: &BTreeMap<String, usize>| {
        m.iter()
            .map(|(k, v)| format!("{k}:{v}"))
            .collect::<Vec<_>>()
            .join(",")
    };
    for g in gs.values() {
        s += &format!(
            "{}\t{}\t{}\t{}\t{:.3}\t{}\t{}\t{}\n",
            g.key.join("\t"),
            g.runs,
            g.voting,
            g.majority,
            g.agreement,
            g.confident(),
            fmt(&g.verdicts),
            fmt(&g.tiers)
        );
    }
    s
}

/// Per-study TSV: run counts by verdict, label flags, group flags, and what the groups
/// say about the study's design.
pub fn studies_tsv(rows: &[Row], gs: &BTreeMap<Vec<String>, Group>) -> String {
    const VERDICTS: [&str; 6] = [
        "shotgun",
        "amplicon",
        "mixed",
        "metatranscriptome",
        "low-info",
        "error",
    ];
    struct S {
        runs: usize,
        by: BTreeMap<String, usize>,
        label_flags: usize,
        group_flags: usize,
        majorities: BTreeMap<String, usize>,
    }
    let mut st: BTreeMap<String, S> = BTreeMap::new();
    for r in rows {
        let e = st
            .entry(get(r, "study_accession").to_string())
            .or_insert_with(|| S {
                runs: 0,
                by: BTreeMap::new(),
                label_flags: 0,
                group_flags: 0,
                majorities: BTreeMap::new(),
            });
        e.runs += 1;
        let v = if get(r, "error").is_empty() {
            get(r, "verdict")
        } else {
            "error"
        };
        *e.by.entry(v.to_string()).or_default() += 1;
        e.label_flags += usize::from(!get(r, "label_flag").is_empty());
        e.group_flags += usize::from(!group_flag(r, &gs[&key(r)]).is_empty());
    }
    for g in gs.values().filter(|g| g.confident()) {
        if let Some(e) = st.get_mut(&g.key[0]) {
            *e.majorities.entry(g.majority.clone()).or_default() += g.runs;
        }
    }
    let mut s = format!(
        "study_accession\truns\t{}\tlabel_flags\tgroup_flags\tdesign\n",
        VERDICTS.join("\t")
    );
    for (study, e) in &st {
        // Confident groups with different majorities: a study with several assays (e.g.
        // 16S plus shotgun), not a contradiction.
        let design = match e.majorities.len() {
            0 => "unclear".to_string(),
            1 => e.majorities.keys().next().unwrap().clone(),
            _ => format!(
                "mixed design: {}",
                e.majorities.keys().cloned().collect::<Vec<_>>().join(" + ")
            ),
        };
        let counts: Vec<String> = VERDICTS
            .iter()
            .map(|v| e.by.get(*v).copied().unwrap_or(0).to_string())
            .collect();
        s += &format!(
            "{study}\t{}\t{}\t{}\t{}\t{design}\n",
            e.runs,
            counts.join("\t"),
            e.label_flags,
            e.group_flags
        );
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(run: &str, inst: &str, verdict: &str) -> Row {
        [
            ("run_accession", run),
            ("study_accession", "PRJ1"),
            ("instrument_model", inst),
            ("library_layout", "PAIRED"),
            ("library_source", "METAGENOMIC"),
            ("verdict", verdict),
            ("confidence", "clear"),
            ("error", ""),
            ("label_flag", ""),
        ]
        .iter()
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .collect()
    }

    #[test]
    fn flags_the_odd_run_in_a_confident_group_only() {
        let mut rows: Vec<Row> = (0..9)
            .map(|i| row(&format!("R{i}"), "NovaSeq", "shotgun"))
            .collect();
        rows.push(row("ODD", "NovaSeq", "metatranscriptome"));
        rows.push(row("EMPTY", "NovaSeq", "low-info"));
        // A small group on another instrument: too few runs to be confident.
        rows.extend((0..3).map(|i| row(&format!("M{i}"), "MiSeq", "amplicon")));
        rows.push(row("M3", "MiSeq", "shotgun"));
        let gs = groups(&rows);
        let nova = &gs[&key(&rows[0])];
        assert_eq!(nova.majority, "shotgun");
        assert_eq!(nova.voting, 10);
        assert!(nova.confident());
        assert!(group_flag(&rows[9], nova).starts_with("metatranscriptome among 9 of 10"));
        assert_eq!(group_flag(&rows[10], nova), ""); // low-info never flagged
        assert_eq!(group_flag(&rows[0], nova), "");
        let mi = &gs[&key(&rows[11])];
        assert!(!mi.confident());
        assert_eq!(group_flag(&rows[14], mi), "");
        let st = studies_tsv(&rows, &gs);
        assert!(st.lines().nth(1).unwrap().ends_with("\t1\tshotgun"), "{st}");
    }

    #[test]
    fn quoted_cells_are_read_as_text() {
        let rows = read_tsv("verdict\terror\n\"shotgun\"\t\"\"\n");
        assert_eq!(get(&rows[0], "verdict"), "shotgun");
        assert_eq!(get(&rows[0], "error"), "");
    }

    #[test]
    fn two_confident_groups_with_different_majorities_are_a_mixed_design() {
        let mut rows: Vec<Row> = (0..6)
            .map(|i| row(&format!("S{i}"), "NovaSeq", "shotgun"))
            .collect();
        rows.extend((0..6).map(|i| row(&format!("A{i}"), "MiSeq", "amplicon")));
        let st = studies_tsv(&rows, &groups(&rows));
        assert!(st.contains("mixed design: amplicon + shotgun"), "{st}");
    }
}
