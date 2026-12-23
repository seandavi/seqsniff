"""E027: how often is the archive label wrong among the batch 4 picks, and does the score
depend on doubtful labels? Reads runs.tsv (run.py) and the benchmark's rules. Prints only."""

from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
x = pl.read_csv(HERE / "runs.tsv", separator="\t", infer_schema_length=None)
p = pl.concat([pl.read_csv(f, separator="\t") for f in sorted(HERE.glob("picked_studies*.tsv"))])
rules = pl.read_csv(HERE / "../../../benchmark/rules.tsv", separator="\t").filter(pl.col("verified").str.contains("E027 batch 4"))
conflict = rules.filter(pl.col("verified").str.contains("metadata conflict"))["study"].to_list()
medium = rules.filter(pl.col("verified").str.contains("(medium)", literal=True))["study"].to_list()
pl.Config.set_tbl_rows(60)
for name, d in [("all", x), ("without Methods/metadata conflicts", x.filter(~pl.col("study_accession").is_in(conflict))),
                ("high-confidence labels only", x.filter(~pl.col("study_accession").is_in(medium)))]:
    print(name, d.height, "runs", d["study_accession"].n_unique(), "studies", round(d["ok"].mean(), 3),
          dict(d.group_by("assay").agg(pl.col("ok").mean().round(3)).sort("assay").iter_rows()))
b = x.group_by("assay").agg(pl.col("ok").mean())
print("flags:", x.filter("flag").group_by("strategy", "verdict", "mislabeled").agg(runs=pl.len(), studies=pl.col("study_accession").n_unique()).sort("runs", descending=True))
s = x.filter(pl.col("assay") != "low-info").group_by("study_accession", "strategy").agg(assay=pl.col("assay").first(), bad=pl.col("mislabeled").any())
print("labeled studies by archive strategy:", s.group_by("strategy", "assay").len().sort("strategy", "len"))
j = p.join(s, left_on="study", right_on="study_accession", how="left")
print("picks by stratum: labelable, mislabeled:", j.group_by("label").agg(picked=pl.col("study").n_unique(), labeled=pl.col("study").filter(pl.col("bad").is_not_null()).n_unique(), mislabeled=pl.col("study").filter(pl.col("bad")).n_unique()).sort("label"))
