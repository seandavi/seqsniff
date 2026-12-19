"""E013: pick a balanced candidate set from the corpus to cache reads for and label.

Each stratum is a question we want the benchmark to answer (see README). Runs are
capped per study within each stratum, so a few big studies can't dominate, and chosen
in a fixed hash order, so reruns pick the same runs. A run can be in several strata.
Usage (from calibration/):
  uv run python experiments/e013_corpus/select.py CORPUS_DIR CATALOG_RUNS.parquet PARTIE_TYPES.tsv
Writes candidates.tsv here.
"""

import sys
import zlib
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
corpus, catalog_runs, partie_tsv = Path(sys.argv[1]), sys.argv[2], sys.argv[3]

v = pl.read_parquet(corpus / "verdicts.parquet").filter(pl.col("error").fill_null("") == "")
cat = pl.read_parquet(catalog_runs).select("run_accession", "nucleic_acid")
partie = pl.read_csv(partie_tsv, separator="\t").rename({"RUN ID": "run_accession", "PARTIE_Annotation": "partie"})
d = (v.join(cat, on="run_accession", how="left").join(partie, on="run_accession", how="left")
     .with_columns(h=pl.col("run_accession").map_elements(lambda s: zlib.crc32(s.encode()), return_dtype=pl.Int64)))

rna_label = (pl.col("nucleic_acid") == "rna") | pl.col("library_source").is_in(["METATRANSCRIPTOMIC", "TRANSCRIPTOMIC"])
lsu = pl.col("rrna_lsu_frac")
# (name, filter, cap per study). Why each one is here: README, "Candidate set".
STRATA = [
    ("rna_label", rna_label, 30),
    ("rna_label_called_dna", rna_label & pl.col("verdict").is_in(["shotgun", "amplicon", "mixed"]), 30),
    ("dna_label_called_rna", ~rna_label.fill_null(False) & (pl.col("verdict") == "metatranscriptome"), 30),
    ("lsu_borderline", lsu.is_between(0.01, 0.04, closed="left") & pl.col("verdict").is_in(["shotgun", "metatranscriptome"]), 20),
    ("label_flag", pl.col("label_flag").fill_null("") != "", 30),
    ("mixed", pl.col("verdict") == "mixed", 20),
    ("low_info", pl.col("verdict") == "low-info", 10),
    ("partie_amplicon_seqsniff_wgs", (pl.col("partie") == "AMPLICON") & pl.col("verdict").is_in(["shotgun", "metatranscriptome"]), 20),
    ("partie_wgs_seqsniff_amplicon", (pl.col("partie") == "WGS") & (pl.col("verdict") == "amplicon"), 20),
    ("partie_other", pl.col("partie") == "OTHER", 10),
    ("genomic_source", pl.col("library_source") == "GENOMIC", 20),
    ("background_shotgun", (pl.col("verdict") == "shotgun") & (pl.col("label_flag").fill_null("") == ""), 3),
]
BACKGROUND_STUDIES = 1500  # random studies for the background: about 4,500 ordinary runs

picks = []
for name, flt, cap in STRATA:
    s = d.filter(flt.fill_null(False))
    if name == "background_shotgun":
        studies = (s.select("study_accession").unique()
                   .with_columns(h=pl.col("study_accession").map_elements(lambda x: zlib.crc32(x.encode()), return_dtype=pl.Int64))
                   .sort("h").head(BACKGROUND_STUDIES)["study_accession"])
        s = s.filter(pl.col("study_accession").is_in(studies.implode()))
    s = s.sort("h").group_by("study_accession", maintain_order=True).head(cap)
    picks.append(s.select("run_accession", stratum=pl.lit(name)))
    print(f"{name}: {s.height:,} runs from {s['study_accession'].n_unique():,} studies", flush=True)

strata = pl.concat(picks).group_by("run_accession").agg(pl.col("stratum").unique().sort().str.join(";"))
out = (strata.join(d, on="run_accession")
       .select("run_accession", "study_accession", "stratum", "verdict", "label_flag", "partie", "library_strategy",
               "library_source", "nucleic_acid", "instrument_platform", "instrument_model", "source",
               "rrna_lsu_frac", "rrna_plus_frac", "amplicon_frac")
       .sort("study_accession", "run_accession"))
out.write_csv(HERE / "candidates.tsv", separator="\t")
print(f"{out.height:,} candidate runs from {out['study_accession'].n_unique():,} studies")
