"""E041: the sampling frame, from E038's final tables. frame.py CORPUS_DIR RUN_DIR   (needs duckdb and pyarrow)

Then ../e027_vertebrates/pmc_counts.py on frame.parquet, in cdsci-lake.
"""

import sys
from pathlib import Path

import duckdb
import polars as pl

C, OUT = sys.argv[1] + "/", sys.argv[2]
Path(OUT).mkdir(exist_ok=True)
d = (
    pl.scan_parquet(C + "rest-v0.3.2/verdicts.parquet")
    .filter((pl.col("error").fill_null("") == "") & (pl.col("verdict") != "low-info"))
    .select(
        "run_accession",
        "study_accession",
        "library_strategy",
        "library_source",
        "instrument_platform",
        "verdict",
        "target",
        "reason",
        "uniq20_frac",
    )
    .join(
        pl.scan_parquet(C + "rest-v0.3.2/todo.parquet").select("run_accession", "grp"),
        on="run_accession",
        how="left",
    )
    .collect()
)
hit = (pl.col("uniq20_frac") < 0.22) & (
    (pl.col("verdict") == "mixed") | pl.col("reason").str.ends_with("LSU rRNA reads")
)
L, V = pl.col("library_strategy"), pl.col("verdict")
rna = (L == "RNA-Seq") | pl.col("library_source").is_in(["METATRANSCRIPTOMIC", "TRANSCRIPTOMIC"])
amp = L == "AMPLICON"
is16 = pl.col("target").fill_null("").str.starts_with("16S")
d = d.with_columns(
    stratum=pl.when(hit & rna)
    .then(pl.lit("changed_rna_label"))
    .when(hit & (V == "mixed"))
    .then(pl.lit("changed_mixed"))
    .when(hit)
    .then(pl.lit("changed_lsu"))
    .when(amp & (V == "metatranscriptome"))
    .then(pl.lit("amp_called_rna"))
    .when(amp & (V == "mixed"))
    .then(pl.lit("amp_called_mixed"))
    .when(amp & (V == "shotgun"))
    .then(pl.lit("amp_called_shotgun"))
    .when((V == "amplicon") & rna)
    .then(pl.lit("rna_called_amp"))
    .when((V == "amplicon") & L.is_in(["WGS", "WGA"]))
    .then(pl.lit("wgs_called_amp"))
    .when((V == "amplicon") & is16)
    .then(pl.lit("amp_16s"))
    .when(V == "amplicon")
    .then(pl.lit("amp_other"))
    .when(rna & (V == "metatranscriptome"))
    .then(pl.lit("rna_called_rna"))
    .when(V == "metatranscriptome")
    .then(pl.lit("dna_called_rna"))
    .when(rna & (V == "shotgun"))
    .then(pl.lit("rna_called_shotgun"))
    .when(V == "shotgun")
    .then(pl.lit("shotgun"))
    .otherwise(pl.lit("other_mixed"))
)
con = duckdb.connect()
con.execute("load httpfs; set secret_directory='/data/davsean/tmp/nosecrets'")
x = con.execute(
    "select accession study_accession, any_value(bioproject) bioproject from 'https://omicidx.cancerdatasci.org/data/latest/sra_accessions.parquet' where type='STUDY' group by 1"
).to_arrow_table()
x = pl.from_arrow(x)
d = d.join(x, on="study_accession", how="left").filter(pl.col("bioproject").is_not_null())
d.write_parquet(OUT + "/frame.parquet")

print(
    d.group_by("stratum")
    .agg(runs=pl.len(), studies=pl.col("bioproject").n_unique())
    .sort("runs", descending=True)
    .rows()
)
