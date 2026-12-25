"""E033: join the settled labels (labels.tsv) to the calls, once.  score.py RUN_DIR"""

import sys
from math import sqrt
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent


def wilson(k: int, n: int, z: float = 1.96) -> str:
    if not n:
        return "none"
    p, c = k / n, z * z / n
    m, w = (p + c / 2) / (1 + c), z * sqrt(p * (1 - p) / n + c / n / 4) / (1 + c)
    return f"{k}/{n} = {p:.2f} (95% CI {max(0, m - w):.2f}-{m + w:.2f})"


key = pl.read_csv(Path(sys.argv[1]) / "key.tsv", separator="\t", infer_schema_length=0)
lab = pl.read_csv(HERE / "labels.tsv", separator="\t", infer_schema_length=0)
d = lab.join(key.drop("study_accession"), on="run_accession", how="left", validate="1:1")
assert d["verdict"].null_count() == 0 and d.height == key.height
kind = (pl.when(pl.col("reason_right").str.contains("LSU")).then(pl.lit("LSU"))
        .when(pl.col("reason_right").str.contains("strand")).then(pl.lit("strand"))
        .when(pl.col("reason_right").str.contains("small-RNA")).then(pl.lit("small RNA"))
        .when(pl.col("reason_right").str.contains("priming")).then(pl.lit("priming")))
d = d.with_columns(signal=kind)
for v in ("metatranscriptome", "shotgun"):
    x = d.filter(pl.col("verdict") == v)
    known = x.filter(pl.col("label") != "unclear")
    rna = (known["label"] == "rna").sum()
    print(f"called {v}: {x.height}", x.group_by("label").len().sort("len", descending=True).rows())
    print("  labeled rna, of known:", wilson(rna, known.height), "| if every unclear is wrong:", wilson(rna, x.height))
    if v == "metatranscriptome":
        for (s,), g in known.group_by("signal", maintain_order=True):
            print(f"  by {s}:", wilson((g["label"] == "rna").sum(), g.height))
d.write_csv(HERE / "scored.tsv", separator="\t")
