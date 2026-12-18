"""E010: seqsniff vs PARTIE vs the archive label on the benchmark.

PARTIE (Torres et al. 2017) publishes its calls for ~2.4 M SRA runs
(SRA_Metagenome_Types.tsv, SRA snapshot of 2020-09-25). We fetch that file at a pinned
commit, keep the benchmark runs it covers, and score three classifiers:
- the archive's `library_strategy` (WGS/AMPLICON/RNA-Seq claims; anything else is no claim);
- PARTIE's published call (WGS, AMPLICON, OTHER, NO DATA);
- seqsniff's verdict (E005).
The common task is PARTIE's: amplicon vs WGS (shotgun + metatranscriptome) on runs whose
truth is one of those. Mixed and low-info runs are reported separately.
Usage (from calibration/): uv run python experiments/e010_partie/run.py
"""

import io
import urllib.request
from pathlib import Path

import polars as pl

from seqsniff_cal.reads import USER_AGENT

HERE = Path(__file__).parent
COMMIT = "5186aafe058decf4424c96b0b0a1740ee39fa675"
URL = f"https://raw.githubusercontent.com/linsalrob/partie/{COMMIT}/SRA_Metagenome_Types.tsv"

req = urllib.request.Request(URL, headers={"User-Agent": USER_AGENT})
partie = pl.read_csv(io.BytesIO(urllib.request.urlopen(req, timeout=300).read()), separator="\t",
                     new_columns=["run_accession", "partie"])
v = pl.read_csv(HERE / "../e005_decision/verdicts.tsv", separator="\t", infer_schema_length=None)
j = v.join(partie, on="run_accession", how="inner")
j.select("run_accession", "study_accession", "split", "assay", "ena_library_strategy", "verdict", "partie") \
    .sort("run_accession").write_csv(HERE / "calls.tsv", separator="\t")

two = j.filter(pl.col("assay").is_in(["amplicon", "shotgun", "metatranscriptome"])).with_columns(
    truth=pl.when(pl.col("assay") == "amplicon").then(pl.lit("AMPLICON")).otherwise(pl.lit("WGS")),
    seqsniff=pl.col("verdict").replace({"amplicon": "AMPLICON", "shotgun": "WGS", "metatranscriptome": "WGS"}),
    archive=pl.col("ena_library_strategy").replace_strict(
        {"AMPLICON": "AMPLICON", "WGS": "WGS", "RNA-Seq": "WGS"}, default="no claim"),
)
rows = []
for split in ("heldout", "train", "all"):
    s = two if split == "all" else two.filter(pl.col("split") == split)
    for tool in ("archive", "partie", "seqsniff"):
        rows.append({"split": split, "classifier": tool, "runs": s.height,
                     "studies": s["study_accession"].n_unique(),
                     "correct": int((s[tool] == s["truth"]).sum()),
                     "amplicon_recall": round(float(((s[tool] == "AMPLICON") & (s["truth"] == "AMPLICON")).sum()
                                               / max(1, (s["truth"] == "AMPLICON").sum())), 3),
                     "wgs_recall": round(float(((s[tool] == "WGS") & (s["truth"] == "WGS")).sum()
                                          / max(1, (s["truth"] == "WGS").sum())), 3)})
summ = pl.DataFrame(rows).with_columns(accuracy=(pl.col("correct") / pl.col("runs")).round(3))
summ.write_csv(HERE / "summary.tsv", separator="\t")
conf = two.group_by("split", "assay", "partie").len().sort("split", "assay", "partie")
conf.write_csv(HERE / "partie_confusion.tsv", separator="\t")
other = j.filter(pl.col("assay").is_in(["mixed", "low-info"])).group_by("assay", "partie", "verdict").len() \
    .sort("assay", "partie")
other.write_csv(HERE / "mixed_lowinfo.tsv", separator="\t")
with pl.Config(tbl_rows=60, tbl_width_chars=200):
    print(f"{j.height} of {v.height} benchmark runs have a PARTIE call")
    print(summ, conf, other, sep="\n")
