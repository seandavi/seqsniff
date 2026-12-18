"""E004: is the amplicon target/region call consistent with the Methods?
Reads benchmark/features.tsv (v1 features) and tabulates `target_call` against `target`.
Usage (from calibration/): uv run python experiments/e004_targets/run.py"""

from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
d = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None)
a = d.filter((pl.col("assay") == "amplicon") & (pl.col("target") != "")).with_columns(
    call=pl.col("target_call").fill_null(""))


def verdict(target: str, call: str) -> str:
    gene, _, region = target.partition(" ")
    if not call:
        return "no call"
    cgene, _, cregion = call.partition(" ")
    if gene.startswith("ITS") or gene.startswith("18S"):
        return "consistent" if call == gene or call == target else "wrong"
    if cgene != "16S":
        return "wrong"
    if not cregion:
        return "gene only"
    return "consistent" if region in cregion.split("|") else "wrong"


a = a.with_columns(result=pl.struct("target", "call").map_elements(
    lambda r: verdict(r["target"], r["call"]), return_dtype=pl.String))
t = a.group_by("target", "call", "result").len().sort("target", "result")
t.write_csv(HERE / "calls.tsv", separator="\t")
s = a.group_by("result").len().sort("result")
with pl.Config(tbl_rows=50, fmt_str_lengths=40):
    print(t)
    print(s)
