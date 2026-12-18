"""Bindings vs the calibration on the benchmark's cached reads (not run in CI: needs the
cache). Usage: SEQSNIFF_CACHE=... python tests/parity_cache.py OUT.tsv"""

import os
import sys
from pathlib import Path

import polars as pl

import seqsniff

bench = Path(__file__).resolve().parents[2] / "benchmark" / "features.tsv"
runs = pl.read_csv(bench, separator="\t", infer_schema_length=None)["run_accession"]
cache = os.environ["SEQSNIFF_CACHE"]
rows = []
for r in runs:
    (rec,) = seqsniff.probe([f"{cache}/{r}.sra1.3000.fq.gz"])
    rows.append(rec)
pl.DataFrame(rows, infer_schema_length=None).write_csv(sys.argv[1], separator="\t")
