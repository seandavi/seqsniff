"""E012: do verdicts change with the number of reads sampled, and what does depth cost?

Runs the Rust CLI on every benchmark run from NCBI (`--source sra -j 64`) at each read
depth, with the benchmark's ENA metadata passed via --meta, and records wall and CPU
time. Compares verdicts with the truth and with the 3,000-read default.
Usage (from calibration/): uv run python experiments/e012_read_depth/run.py SEQSNIFF_BIN [N ...]
Needs fastq-dump on PATH. Outputs: verdicts_<n>.tsv (CLI output), summary.tsv, changes.tsv, timing.tsv.
"""

import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
BIN = sys.argv[1]
DEPTHS = [int(x) for x in sys.argv[2:]] or [3000, 10000, 30000, 100000]
JOBS = 64

labels = pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t", infer_schema_length=None)
meta = Path(os.environ.get("TMPDIR", "/tmp")) / "e012_meta.tsv"
labels.select("run_accession", "study_accession", pl.col("^ena_.*$").name.map(lambda c: c[4:])).write_csv(
    meta, separator="\t")

timing = []
for n in DEPTHS:
    out = HERE / f"verdicts_{n}.tsv"
    if not out.exists():
        r0, t0 = resource.getrusage(resource.RUSAGE_CHILDREN), time.monotonic()
        subprocess.run([BIN, "--meta", str(meta), "--source", "sra", "-j", str(JOBS), "-n", str(n),
                        "-o", str(out)], check=True)
        r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = (r1.ru_utime + r1.ru_stime) - (r0.ru_utime + r0.ru_stime)
        timing.append(dict(reads=n, wall_s=round(time.monotonic() - t0, 1), cpu_s=round(cpu, 1)))
        print(timing[-1], flush=True)
if timing:  # keep the times of earlier invocations when only some depths were rerun
    old = pl.read_csv(HERE / "timing.tsv", separator="\t") if (HERE / "timing.tsv").exists() else None
    t = pl.DataFrame(timing)
    t = pl.concat([old.filter(~pl.col("reads").is_in(t["reads"])), t]) if old is not None else t
    t.sort("reads").write_csv(HERE / "timing.tsv", separator="\t")
timing_df = pl.read_csv(HERE / "timing.tsv", separator="\t")

truth = labels.select("run_accession", "assay", "split")
cols = ["run_accession", "verdict", "target", "amplicon_frac", "error"]
v = {n: pl.read_csv(HERE / f"verdicts_{n}.tsv", separator="\t", infer_schema_length=None).select(cols)
     for n in DEPTHS}
base = v[DEPTHS[0]].select("run_accession", pl.col("verdict").alias("v0"), pl.col("target").alias("t0"),
                           pl.col("amplicon_frac").alias("f0"))
rows, changes = [], []
for n in DEPTHS:
    j = truth.join(v[n], on="run_accession").join(base, on="run_accession")
    ok = j.filter(pl.col("error").fill_null("") == "")
    held = ok.filter(pl.col("split") == "heldout")
    rows.append(dict(
        reads=n, runs=j.height, errors=j.height - ok.height,
        correct=int((ok["verdict"] == ok["assay"]).sum()),
        heldout_correct=int((held["verdict"] == held["assay"]).sum()), heldout=held.height,
        verdict_changed_vs_3k=int((ok["verdict"] != ok["v0"]).sum()),
        target_changed_vs_3k=int((ok["target"].fill_null("") != ok["t0"].fill_null("")).sum()),
        amplicon_frac_p95_abs_delta=round(float((ok["amplicon_frac"] - ok["f0"]).abs().quantile(0.95)), 4),
    ))
    changes.append(ok.filter((pl.col("verdict") != pl.col("v0")) | (pl.col("target").fill_null("") != pl.col("t0").fill_null("")))
                   .with_columns(reads=pl.lit(n)))
summary = pl.DataFrame(rows).join(timing_df, on="reads", how="left").with_columns(
    runs_per_min=(pl.col("runs") / pl.col("wall_s") * 60).round(0),
    cpu_s_per_run=(pl.col("cpu_s") / pl.col("runs")).round(2))
summary.write_csv(HERE / "summary.tsv", separator="\t")
pl.concat(changes).select("reads", "run_accession", "split", "assay", "v0", "verdict", "t0", "target", "f0",
                          "amplicon_frac").write_csv(HERE / "changes.tsv", separator="\t")
with pl.Config(tbl_width_chars=250, tbl_cols=20):
    print(summary)
