"""E033: pick 60 RNA-called runs and 20 shotgun-called controls, shuffled. The calls go to
key.tsv, outside git, until every label is settled; picked.tsv has none.

  pick.py RUN_DIR      needs RUN_DIR/calls.tsv (seqsniff on frame.meta.tsv) and RUN_DIR/pmc_counts.tsv
"""

import hashlib
import sys
from pathlib import Path

import polars as pl

HERE, D = Path(__file__).parent, Path(sys.argv[1])


def h(salt: str, s: str) -> str:
    return hashlib.md5(f"{salt}{s}".encode()).hexdigest()


calls = pl.read_csv(D / "calls.tsv", separator="\t", infer_schema_length=0)
paper = pl.read_csv(D / "pmc_counts.tsv", separator="\t").filter(pl.col("papers") >= 1)["accession"]
ok = calls.filter(pl.col("error").fill_null("") == "")
print(ok.group_by("verdict").len().sort("len", descending=True), "errors:", calls.height - ok.height)
ok = ok.filter(pl.col("study_accession").is_in(paper.to_list()))
parts = []
for verdict, n in (("metatranscriptome", 60), ("shotgun", 20)):
    d = ok.filter(pl.col("verdict") == verdict)
    ids = sorted(d["study_accession"], key=lambda s: h("e033", s))[:n]
    print(verdict, "eligible", d.height, "picked", len(ids))
    parts.append(d.filter(pl.col("study_accession").is_in(ids)))
p = pl.concat(parts)
p.write_csv(D / "key.tsv", separator="\t")
p = p.with_columns(o=pl.col("study_accession").map_elements(lambda s: h("shuffle", s), pl.String)).sort("o")
p.select("study_accession", "run_accession").write_csv(HERE / "picked.tsv", separator="\t")
