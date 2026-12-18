"""E008: known controls (PhiX, synDNA) on the benchmark (issue #20).

Tabulates `phix_frac` and `syndna_frac` (v1 features on the first 3,000 reads): by
sample type in PRJNA870099 (the synDNA study), and in every other study by split. The
synDNA k-mer set was filtered against train-split runs of other studies, so the
held-out split measures false positives.
Usage (from calibration/): uv run python experiments/e008_controls/run.py
"""

from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
d = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None)
syn = d.filter(pl.col("study_accession") == "PRJNA870099").with_columns(
    kind=pl.when(pl.col("ena_sample_alias").str.starts_with("Pool")).then(pl.lit("synDNA pool only"))
    .when(pl.col("ena_sample_alias").str.starts_with("Mock")).then(pl.lit("mock community + synDNA"))
    .otherwise(pl.lit("saliva + synDNA")),
    derivation=pl.col("run_accession").is_in(["SRR21104547", "SRR21104544", "SRR21104540"]))
t1 = syn.group_by("kind", "derivation").agg(
    pl.len().alias("runs"), pl.col("syndna_frac").min().alias("min"), pl.col("syndna_frac").median().alias("median"),
    pl.col("syndna_frac").max().alias("max"), pl.col("phix_frac").max().alias("phix_max")).sort("kind", "derivation")
other = d.filter(pl.col("study_accession") != "PRJNA870099")
t2 = other.group_by("split").agg(
    pl.len().alias("runs"), (pl.col("syndna_frac") >= 0.01).sum().alias("syndna_ge_1pct"),
    pl.col("syndna_frac").max().alias("syndna_max"), (pl.col("phix_frac") >= 0.01).sum().alias("phix_ge_1pct"),
    pl.col("phix_frac").max().alias("phix_max")).sort("split")
t3 = other.filter((pl.col("phix_frac") >= 0.01) | (pl.col("syndna_frac") >= 0.01)).group_by("split", "assay").agg(
    pl.len().alias("runs"), pl.col("phix_frac").median().alias("phix_med"), pl.col("syndna_frac").median().alias("syndna_med"))
t1.write_csv(HERE / "syndna_study.tsv", separator="\t")
t2.write_csv(HERE / "other_studies.tsv", separator="\t")
with pl.Config(tbl_rows=40, tbl_width_chars=200):
    print(t1, t2, t3, sep="\n")
    print(other.filter((pl.col("split") == "heldout") & (pl.col("syndna_frac") >= 0.005)).select(
        "study_accession", "run_accession", "assay", "syndna_frac", "phix_frac", "ena_read_count"))
