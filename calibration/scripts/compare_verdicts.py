"""Compare verdicts from a fresh remote run (seqsniff TSV) with the benchmark fixture."""

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parents[1]
want = pl.read_csv(
    HERE / "experiments/e005_decision/verdicts.tsv", separator="\t", infer_schema_length=None
)
got = pl.read_csv(sys.argv[1], separator="\t", infer_schema_length=None)
j = want.select("run_accession", "assay", pl.col("verdict").alias("fixture")).join(
    got.select("run_accession", pl.col("verdict").alias("remote"), "error"),
    on="run_accession",
    how="left",
)
err = j.filter(pl.col("error").fill_null("") != "")
diff = j.filter((pl.col("error").fill_null("") == "") & (pl.col("fixture") != pl.col("remote")))
print(f"{j.height} runs; {err.height} could not be fetched; {diff.height} verdicts differ")
with pl.Config(tbl_rows=100):
    print(diff)
sys.exit(1 if diff.height else 0)
