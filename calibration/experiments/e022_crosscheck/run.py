"""E022: does `seqsniff crosscheck` catch errors the per-run tiers call `clear`? (#60)

Builds a per-run table for every benchmark run: E021's verdict and confidence tier, plus
the archive metadata the groups use (study, instrument, layout, library source). Runs the
real `seqsniff crosscheck` on it and asks how many group flags mark errors, overall and on
the clean held-out batch (batch 2). The group rule (>= 5 voting runs, >= 80% agreement)
was fixed before this ran.
Benchmark groups hold at most a few rules' worth of runs (12 per rule), so they're smaller
than real studies; the corpus run (E013) is the real-scale test.
Usage (from calibration/): uv run python experiments/e022_crosscheck/run.py SEQSNIFF_BIN
Writes table.tsv (input), crosscheck_runs.tsv, crosscheck_groups.tsv, crosscheck_studies.tsv, summary.tsv.
"""

import subprocess
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
BIN = sys.argv[1]
e021 = pl.read_csv(HERE / "../e021_tiers/runs.tsv", separator="\t", infer_schema_length=None)
lab = pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t", infer_schema_length=None)
t = (
    e021.select(
        "run_accession",
        "origin",
        "split",
        "assay",
        "verdict",
        "confidence" if "confidence" in e021.columns else pl.col("tier").alias("confidence"),
    )
    .join(
        lab.select(
            "run_accession",
            "study_accession",
            pl.col("ena_instrument_model").alias("instrument_model"),
            pl.col("ena_library_layout").alias("library_layout"),
            pl.col("ena_library_source").alias("library_source"),
        ),
        on="run_accession",
    )
    .with_columns(error=pl.lit(""), label_flag=pl.lit(""))
)
t.write_csv(HERE / "table.tsv", separator="\t", quote_style="never")  # as seqsniff writes it
subprocess.run(
    [
        BIN,
        "crosscheck",
        str(HERE / "table.tsv"),
        "-o",
        str(HERE / "crosscheck_runs.tsv"),
        "--groups",
        str(HERE / "crosscheck_groups.tsv"),
        "--studies",
        str(HERE / "crosscheck_studies.tsv"),
    ],
    check=True,
)
cc = pl.read_csv(HERE / "crosscheck_runs.tsv", separator="\t", infer_schema_length=None).select(
    "run_accession", "group_flag"
)
d = t.join(cc, on="run_accession").with_columns(
    wrong=pl.col("verdict") != pl.col("assay"), flagged=pl.col("group_flag").fill_null("") != ""
)
rows = []
for name, x in [("all", d), ("batch2", d.filter(pl.col("origin") == "batch2"))]:
    clear = x.filter(pl.col("confidence") == "clear")
    rows.append(
        {
            "set": name,
            "runs": x.height,
            "errors": int(x["wrong"].sum()),
            "flagged": int(x["flagged"].sum()),
            "flagged_wrong": int((x["flagged"] & x["wrong"]).sum()),
            "clear_errors": int(clear["wrong"].sum()),
            "clear_errors_flagged": int((clear["flagged"] & clear["wrong"]).sum()),
        }
    )
s = pl.DataFrame(rows)
s.write_csv(HERE / "summary.tsv", separator="\t")
with pl.Config(tbl_width_chars=200, tbl_rows=40):
    print(s)
    print(
        d.filter(pl.col("flagged"))
        .group_by("origin", "study_accession", "assay", "verdict", "wrong")
        .len()
        .sort("origin", "len", descending=[False, True])
    )
