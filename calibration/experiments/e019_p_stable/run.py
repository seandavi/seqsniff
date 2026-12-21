"""E019: does p_stable say when a verdict would change with more reads, and does
adaptive depth (re-sampling at 10k when p_stable < 0.95) pay off? (#60)

Runs the Rust CLI on the cached 10k-read heads of every benchmark run three ways:
`-n 3000 --adaptive-reads 0` (v1 depth), `-n 3000` (adaptive, the default), and
`-n 10000 --adaptive-reads 0` (everything at 10k). The first 3,000 reads of a 10k head
are the 3k sample (same run head). Local files carry no archive read count, so the
benchmark's near-empty rule (< 1,000 archive reads -> low-info) is applied afterwards,
identically for all three.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e019_p_stable/run.py SEQSNIFF_BIN
Writes runs.tsv (per-run verdicts and p_stable), calibration.tsv and summary.tsv.
"""

import os
import subprocess
import sys
import time
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
BIN = sys.argv[1]
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
lab = pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t", infer_schema_length=None)
files = [str(CACHE / f"{r}.sra1.10000.fq.gz") for r in lab["run_accession"]]
ARMS = {"k3": ["-n", "3000", "--adaptive-reads", "0"], "adaptive": ["-n", "3000"],
        "k10": ["-n", "10000", "--adaptive-reads", "0"]}
out, secs = {}, {}
for arm, args in ARMS.items():
    p = HERE / f"cli_{arm}.tsv"
    t0 = time.monotonic()
    if not p.exists():
        subprocess.run([BIN, *files, *args, "-j", "32", "-o", str(p)], check=True, stderr=subprocess.DEVNULL)
    secs[arm] = round(time.monotonic() - t0, 1)
    d = pl.read_csv(p, separator="\t", infer_schema_length=None).with_columns(
        pl.col("run_accession").str.extract(r"/([^/]+)\.sra1\.10000\.fq\.gz$").alias("run_accession"))
    out[arm] = d.select("run_accession", pl.col("verdict").alias(f"{arm}_verdict"),
                        pl.col("p_stable").alias(f"{arm}_p"), pl.col("reads_sampled").alias(f"{arm}_reads"))
d = lab.select("run_accession", "study_accession", "split", "assay", "ena_read_count", "verified")
for arm in ARMS:
    d = d.join(out[arm], on="run_accession")
near_empty = pl.col("ena_read_count").cast(pl.Int64, strict=False).fill_null(10**9) < 1000
d = d.with_columns(*[pl.when(near_empty).then(pl.lit("low-info")).otherwise(pl.col(f"{a}_verdict"))
                     .alias(f"{a}_verdict") for a in ARMS],
                   origin=pl.when(pl.col("verified").str.contains("E013")).then(pl.lit("e013")).otherwise(pl.lit("v1")))
d.drop("verified").write_csv(HERE / "runs.tsv", separator="\t")

# 1. Does p_stable at 3k predict whether the 10k verdict is the same?
cal = (d.with_columns(bin=pl.col("k3_p").cut([0.5, 0.8, 0.95, 0.99], left_closed=True))
       .group_by("bin").agg(runs=pl.len(), mean_p=pl.col("k3_p").mean().round(3),
                            same_at_10k=(pl.col("k3_verdict") == pl.col("k10_verdict")).mean().round(3),
                            error_rate_3k=(pl.col("k3_verdict") != pl.col("assay")).mean().round(3))
       .sort("bin"))
cal.write_csv(HERE / "calibration.tsv", separator="\t")
# 2. Accuracy and cost of each arm.
rows = []
for arm in ARMS:
    for split in ["train", "heldout", "all"]:
        x = d if split == "all" else d.filter(pl.col("split") == split)
        rows.append({"arm": arm, "split": split, "runs": x.height,
                     "correct": int((x[f"{arm}_verdict"] == x["assay"]).sum()),
                     "accuracy": round(float((x[f"{arm}_verdict"] == x["assay"]).mean()), 4),
                     "runs_at_10k": int((x[f"{arm}_reads"] > 3000).sum()),
                     "p_below_0.95": int((x[f"{arm}_p"] < 0.95).sum()), "cli_seconds": secs[arm]})
s = pl.DataFrame(rows)
s.write_csv(HERE / "summary.tsv", separator="\t")
with pl.Config(tbl_rows=40, tbl_width_chars=200):
    print(cal)
    print(s)
    ch = d.filter(pl.col("k3_verdict") != pl.col("adaptive_verdict")).select(
        "run_accession", "study_accession", "split", "assay", "k3_verdict", "k3_p", "adaptive_verdict", "adaptive_p")
    print(ch)
