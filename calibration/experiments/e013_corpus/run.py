"""E013: seqsniff over the Microbiome Repo catalog: verdicts vs archive labels and PARTIE.

Reads the merged corpus table (`corpus_run.py collect`), the catalog's runs (for its
`nucleic_acid` call) and PARTIE's published calls, and writes small summary tables here.
Disagreements are counted, not judged: none of these sources is ground truth.
Usage (from calibration/):
  uv run python experiments/e013_corpus/run.py CORPUS_DIR CATALOG_RUNS.parquet PARTIE_TYPES.tsv [OUTDIR]
"""

import sys
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
corpus, catalog_runs, partie_tsv = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
OUT = Path(sys.argv[4]) if len(sys.argv) > 4 else HERE  # a rerun (E026) must not overwrite E013's tables

v = pl.read_parquet(corpus / "verdicts.parquet")
runs = pl.read_parquet(corpus / "runs.parquet").select("run_accession", "gut")
cat = pl.read_parquet(catalog_runs).select("run_accession", "nucleic_acid")
partie = pl.read_csv(partie_tsv, separator="\t").rename({"RUN ID": "run_accession", "PARTIE_Annotation": "partie"})
bench = pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t", infer_schema_length=None)
d = (v.join(runs, on="run_accession", how="left").join(cat, on="run_accession", how="left")
     .join(partie, on="run_accession", how="left")
     .with_columns(verdict=pl.when(pl.col("error").fill_null("") != "").then(pl.lit("error"))
                   .otherwise(pl.col("verdict")),
                   in_benchmark=pl.col("run_accession").is_in(bench["run_accession"].implode())))


def tab(df: pl.DataFrame, rows: str, name: str) -> pl.DataFrame:
    t = (df.group_by(rows, "verdict").len().pivot(on="verdict", index=rows, values="len")
         .fill_null(0).with_columns(runs=pl.sum_horizontal(pl.exclude(rows))).sort("runs", descending=True))
    t.write_csv(OUT / f"{name}.tsv", separator="\t")
    return t


# 1. Verdicts by archive label, by body site (gut first in the run) and by platform.
tab(d, "library_strategy", "by_strategy")
tab(d.with_columns(site=pl.when(pl.col("gut")).then(pl.lit("gut")).otherwise(pl.lit("other"))), "site", "by_site")
tab(d, "instrument_platform", "by_platform")
tab(d, "nucleic_acid", "by_catalog_nucleic_acid")

# 2. Label flags (verdict contradicts library_strategy), runs and studies.
flagged = d.filter(pl.col("label_flag").fill_null("") != "")
flags = flagged.group_by("label_flag").agg(runs=pl.len(), studies=pl.col("study_accession").n_unique()).sort(
    "runs", descending=True)
flags.write_csv(OUT / "label_flags.tsv", separator="\t")
# Studies where most runs are flagged: likely study-level mislabels, not single odd runs.
per_study = (d.filter(pl.col("verdict") != "error").group_by("study_accession")
             .agg(runs=pl.len(), flagged=(pl.col("label_flag").fill_null("") != "").sum(),
                  top_flag=pl.col("label_flag").filter(pl.col("label_flag").fill_null("") != "").mode().first(),
                  strategy=pl.col("library_strategy").mode().first())
             .with_columns(flagged_frac=(pl.col("flagged") / pl.col("runs")).round(3))
             .filter(pl.col("flagged") > 0).sort("flagged", descending=True))
per_study.write_csv(OUT / "flagged_studies.tsv", separator="\t")

# 3. PARTIE (2020 calls) vs seqsniff vs the archive on PARTIE's own two-way task.
two_way = {"amplicon": "AMPLICON", "shotgun": "WGS", "metatranscriptome": "WGS"}
p = (d.filter(pl.col("partie").is_not_null())
     .with_columns(seqsniff2=pl.col("verdict").replace_strict(two_way, default="other"),
                   archive2=pl.when(pl.col("library_strategy") == "AMPLICON").then(pl.lit("AMPLICON"))
                   .when(pl.col("library_strategy").is_in(["WGS", "RNA-Seq", "WGA"])).then(pl.lit("WGS"))
                   .otherwise(pl.lit("no claim"))))
three = p.group_by("archive2", "partie", "seqsniff2", "verdict").len().sort("len", descending=True)
three.write_csv(OUT / "partie_three_way.tsv", separator="\t")
both = p.filter(pl.col("partie").is_in(["AMPLICON", "WGS"]) & (pl.col("seqsniff2") != "other"))

# 4. Errors left after the ENA retry.
errs = d.filter(pl.col("verdict") == "error").group_by(
    pl.col("error").str.replace_all(r"https?://\S+", "URL").str.replace_all(r"[SED]RR\d+", "RUN")
    .str.replace(r"^.*? err: ", "").str.slice(0, 100)
).agg(runs=pl.len(), studies=pl.col("study_accession").n_unique()).sort("runs", descending=True)
errs.write_csv(OUT / "errors.tsv", separator="\t")

n = d.height
ok = d.filter(pl.col("verdict") != "error")
vc = dict(ok.group_by("verdict").len().iter_rows())
lines = [
    f"# {OUT.resolve().name.split('_')[0].upper()} summary ({n:,} runs, {d['study_accession'].n_unique():,} studies)",
    "",
    f"- Probed: {ok.height:,}; errors left: {n - ok.height:,} ({(n - ok.height) / n:.1%}).",
    "- Verdicts: " + ", ".join(f"{k} {c:,} ({c / ok.height:.1%})" for k, c in sorted(vc.items(), key=lambda x: -x[1])),
    f"- Label flags: {flagged.height:,} runs ({flagged.height / ok.height:.1%}) in "
    f"{flagged['study_accession'].n_unique():,} studies; "
    f"{per_study.filter(pl.col('flagged_frac') >= 0.5).height:,} studies have half or more of their runs flagged.",
    f"- PARTIE overlap: {p.height:,} runs ({p['study_accession'].n_unique():,} studies). On runs both call "
    f"AMPLICON or WGS ({both.height:,}), they agree on {int((both['partie'] == both['seqsniff2']).sum()):,} "
    f"({(both['partie'] == both['seqsniff2']).mean():.1%}).",
    f"- Benchmark runs in the corpus: {int(d['in_benchmark'].sum()):,}.",
]
(OUT / "summary.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
