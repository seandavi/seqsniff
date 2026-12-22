"""E025: Clean held-out evaluation of seqsniff on batch 3 (501 runs, 27 studies).

Batch 3 was picked and labeled after E023/E024; no design decision or threshold tuning has
seen any run from it. This provides the clean, unbiased held-out estimate of the tool's
current accuracy for the preprint.

Tiers (first match wins):
  unlike-training  platform not in the train split, or median read length outside the
                   train split's range
  conflicting      the verdict on a slice from inside the run (3,000 reads from a
                   quarter of the way in) differs from the head's
  near-threshold   p_stable < 0.95
  clear            everything else
"""

import concurrent.futures as cf
import os
import random
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import decide, load_thresholds
from seqsniff_cal.reads import fastq_dump
from seqsniff_cal.signals import v1_features

HERE = Path(__file__).parent
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
feat = pl.read_csv(
    HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None
)
T = load_thresholds()
N = 3000


def origin(verified: str) -> str:
    if "batch 3" in verified:
        return "batch3"
    if "batch 2" in verified:
        return "batch2"
    if "E013" in verified:
        return "e013"
    return "v1"


def middle(row: dict) -> dict:
    rc = int(row["ena_read_count"] or 0)
    if rc < 2 * N:
        return {"run_accession": row["run_accession"]}
    try:
        f = v1_features(fastq_dump(row["run_accession"], N, rc // 4))
    except Exception:  # noqa: BLE001
        return {"run_accession": row["run_accession"]}
    return {"run_accession": row["run_accession"], **{f"mid_{k}": v for k, v in f.items()}}


prev1 = pl.read_csv(
    HERE / "../e020_head_middle/middle.tsv", separator="\t", infer_schema_length=None
)
prev2 = pl.read_csv(HERE / "../e021_tiers/middle.tsv", separator="\t", infer_schema_length=None)
prev = pl.concat([prev1.drop("mid_start", strict=False), prev2], how="diagonal_relaxed").unique(
    "run_accession"
)

out = HERE / "middle.tsv"
if not out.exists():
    todo = feat.join(prev.select("run_accession"), on="run_accession", how="anti")
    print(f"Fetching middle for {todo.height} runs...")
    with cf.ThreadPoolExecutor(32) as ex:
        rows = list(ex.map(middle, todo.select("run_accession", "ena_read_count").to_dicts()))
    pl.DataFrame(rows, infer_schema_length=None).write_csv(out, separator="\t")

mid = pl.concat(
    [prev, pl.read_csv(out, separator="\t", infer_schema_length=None)],
    how="diagonal_relaxed",
).unique("run_accession")

d = feat.join(mid, on="run_accession", how="left").with_columns(
    origin=pl.col("verified").fill_null("").map_elements(origin, return_dtype=pl.String)
)

train = d.filter(pl.col("split") == "train")
platforms = set(train["ena_instrument_platform"])
lo, hi = int(train["read_len_median"].min()), int(train["read_len_median"].max())

rows = []
for r in d.to_dicts():
    rc = r.get("ena_read_count")
    rc = int(rc) if rc not in (None, "") else None
    head = decide(r, T, rc)
    m = {k[4:]: v for k, v in r.items() if k.startswith("mid_")}
    mv = decide(m, T, rc)["verdict"] if m.get("reads_sampled") not in (None, "") else None
    if r["ena_instrument_platform"] not in platforms or not lo <= int(r["read_len_median"]) <= hi:
        tier = "unlike-training"
    elif mv is not None and mv != head["verdict"]:
        tier = "conflicting"
    elif head["p_stable"] < 0.95:
        tier = "near-threshold"
    else:
        tier = "clear"
    rows.append(
        {
            "run_accession": r["run_accession"],
            "study_accession": r["study_accession"],
            "origin": r["origin"],
            "split": r["split"],
            "assay": r["assay"],
            "verdict": head["verdict"],
            "reason": head["reason"],
            "p_stable": head["p_stable"],
            "mid_verdict": mv,
            "tier": tier,
            "platform": r["ena_instrument_platform"],
            "read_len_median": r["read_len_median"],
            "strategy": r.get("ena_library_strategy", ""),
            "amplicon_read_frac": r.get("amplicon_read_frac", 0.0),
            "rrna_lsu_frac": r.get("rrna_lsu_frac", 0.0),
            "rrna_plus_frac": r.get("rrna_plus_frac", 0.0),
        }
    )

x = pl.DataFrame(rows).with_columns(
    error=pl.col("verdict") != pl.col("assay"),
    ok=pl.col("verdict") == pl.col("assay"),
)
x.write_csv(HERE / "runs.tsv", separator="\t")
x.select(
    "run_accession",
    "study_accession",
    "origin",
    "split",
    "assay",
    "verdict",
    "reason",
    "platform",
    "strategy",
    "amplicon_read_frac",
    "rrna_lsu_frac",
    "rrna_plus_frac",
    "ok",
).write_csv(HERE / "verdicts.tsv", separator="\t")


def by_tier(df: pl.DataFrame) -> pl.DataFrame:
    n = df.height
    if n == 0:
        return pl.DataFrame()
    return (
        df.group_by("tier")
        .agg(
            runs=pl.len(),
            studies=pl.col("study_accession").n_unique(),
            errors=pl.col("error").sum(),
            error_rate=pl.col("error").mean().round(3),
        )
        .with_columns(coverage=(pl.col("runs") / n).round(3))
    )


sets = [
    ("batch3", "heldout"),
    ("batch2", "heldout"),
    ("e013", "heldout"),
    ("v1", "heldout"),
    ("e013", "train"),
    ("v1", "train"),
]
tiers = pl.concat(
    [
        by_tier(x.filter((pl.col("origin") == o) & (pl.col("split") == s)))
        .with_columns(set=pl.lit(f"{o}/{s}"))
        .filter(pl.col("runs") > 0)
        for o, s in sets
    ]
)
order = {"clear": 0, "near-threshold": 1, "conflicting": 2, "unlike-training": 3}
tiers = tiers.with_columns(o=pl.col("tier").replace_strict(order)).sort("set", "o").drop("o")
tiers.write_csv(HERE / "tiers.tsv", separator="\t")

with pl.Config(tbl_rows=60, tbl_width_chars=200):
    print(f"train platforms: {sorted(platforms)}; train read length {lo}-{hi}")
    print(tiers)
    b = x.filter(pl.col("origin") == "batch3")
    print("batch3 middle compared:", int(b["mid_verdict"].is_not_null().sum()), "of", b.height)
    print(
        b.group_by("assay").agg(
            pl.len(), pl.col("ok").sum(), (pl.col("ok").mean().round(3)).alias("acc")
        )
    )
    print(
        b.filter(pl.col("error"))
        .group_by("tier", "study_accession", "assay", "verdict")
        .len()
        .sort("tier", "len")
    )

# Study-level bootstrap on batch 3 (2,000 resamples of batch-3 studies)
b = x.filter(pl.col("origin") == "batch3")
by_study = {s: g for s, g in b.group_by("study_accession")}
studies = list(by_study)
rng, stats = random.Random(21), []
for _ in range(2000):
    s = pl.concat([by_study[rng.choice(studies)] for _ in studies])
    c = s.filter(pl.col("tier") == "clear")
    stats.append(
        (1 - s["error"].mean(), c["error"].mean() if c.height else 0.0, c.height / s.height)
    )
ci = pl.DataFrame(stats, schema=["accuracy", "clear_error", "clear_coverage"], orient="row")
boot = pl.DataFrame(
    {
        "stat": ["accuracy", "clear_error", "clear_coverage"],
        "point": [
            round(1 - float(b["error"].mean()), 3),
            round(float(b.filter(pl.col("tier") == "clear")["error"].mean()), 3),
            round(b.filter(pl.col("tier") == "clear").height / b.height, 3),
        ],
        "lo95": [round(float(ci[c].quantile(0.025)), 3) for c in ci.columns],
        "hi95": [round(float(ci[c].quantile(0.975)), 3) for c in ci.columns],
    }
)
boot.write_csv(HERE / "batch3_bootstrap.tsv", separator="\t")
print(boot)
