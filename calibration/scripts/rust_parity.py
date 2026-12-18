"""Compare Rust feature output (local-file mode on cached reads) with benchmark/features.tsv.
Exits non-zero if any feature differs by more than 0.0015 on more than 1% of runs.
anchor_kmer may differ on ties: the Python Counter's tie order is arbitrary."""

import sys
from pathlib import Path

import polars as pl

BENCH = Path(__file__).resolve().parents[2] / "benchmark"
py = pl.read_csv(BENCH / "features.tsv", separator="\t", infer_schema_length=None)
rs = pl.read_csv(sys.argv[1], separator="\t", infer_schema_length=None).with_columns(
    pl.col("run_accession").str.extract(r"/([^/]+)\.sra1").alias("run_accession")
)
skip = {
    "run_accession",
    "anchor_kmer",
    "target",
    "error",
    "reason",
    "label_flag",
    "verdict",
    "amplicon_frac",
}
cols = [
    c
    for c in rs.columns
    if c in py.columns
    and c not in skip
    and not c.startswith("ena_")
    and c not in ("study_accession", "sample_accession", "library_strategy")
]
j = py.join(rs, on="run_accession", suffix="_rs")
bad = 0
for c in cols:
    a, b = j[c], j[c + "_rs"]
    if a.dtype == pl.String or b.dtype == pl.String:
        n = int((a.cast(pl.String).fill_null("") != b.cast(pl.String).fill_null("")).sum())
    else:
        n = int(((a.cast(pl.Float64) - b.cast(pl.Float64)).abs() > 0.0015).sum())
    flag = n > 0.01 * j.height
    bad += flag
    print(f"{c:22s} {n:4d} differing{'  <-- too many' if flag else ''}")
print(f"{j.height} runs compared")
sys.exit(1 if bad else 0)
