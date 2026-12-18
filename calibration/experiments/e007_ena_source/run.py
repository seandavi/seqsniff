"""E007: the Rust CLI on every benchmark run, reading from ENA.

Compares the verdicts from ENA range reads (CLI defaults) with the benchmark fixture,
whose features came from NCBI via fastq-dump (E005), and tabulates layout flags.
Input: the CLI's TSV for every run in benchmark/labels.tsv (`just bench-remote`).
Usage (from calibration/): uv run python experiments/e007_ena_source/run.py REMOTE.tsv
"""

import shutil
import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
src = Path(sys.argv[1])
shutil.copy(src, HERE / "remote.tsv")
got = pl.read_csv(HERE / "remote.tsv", separator="\t", infer_schema_length=None)
want = pl.read_csv(HERE / "../e005_decision/verdicts.tsv", separator="\t", infer_schema_length=None)
j = want.select("run_accession", "study_accession", "split", "assay", pl.col("verdict").alias("ncbi")).join(
    got.select("run_accession", pl.col("verdict").alias("ena"), "error", "layout_flag",
               "library_layout", "instrument_platform", "read_len_median", "interleaved_frac"),
    on="run_accession", how="left")
ok = j.filter(pl.col("error").fill_null("") == "")
lines = [f"{j.height} runs; {j.height - ok.height} could not be read from ENA.",
         f"Verdict agreement (ENA vs NCBI head): {int((ok['ena'] == ok['ncbi']).sum())}/{ok.height}.",
         f"Correct vs truth from ENA: {int((ok['ena'] == ok['assay']).sum())}/{ok.height}."]
dis = ok.filter(pl.col("ena") != pl.col("ncbi"))
err = j.filter(pl.col("error").fill_null("") != "").group_by(
    pl.col("error").str.slice(0, 60)).len().sort("len", descending=True)
flags = ok.filter(pl.col("layout_flag").fill_null("") != "").group_by(
    "study_accession", "layout_flag").len().sort("study_accession")
(HERE / "summary.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
with pl.Config(tbl_rows=60, tbl_width_chars=220, fmt_str_lengths=70):
    print(dis.select("run_accession", "study_accession", "assay", "ncbi", "ena"))
    print(err)
    print(flags)
dis.write_csv(HERE / "disagreements.tsv", separator="\t")
flags.write_csv(HERE / "layout_flags.tsv", separator="\t")
