"""E040: what the picked check (gate, uniq20_frac < 0.22) would change in the surveys. Usage: survey.py CORPUS_DIR"""

import sys
from pathlib import Path

import polars as pl
from run import apply, base, lost

C, HERE, CUT = Path(sys.argv[1]), Path(__file__).resolve().parent, 0.22
cols = ["run_accession", "study_accession", "library_strategy", "library_source", "verdict", "reason", "label_flag", "error", "uniq20_frac"]
parts = []
for s in ("olm-2026-12-23-v0.2.1", "vertebrates-v0.2.1", "vertebrates-amplicon-v0.2.1", "rest-v0.3.2"):
    assert (C / s / "finished-0.3.2").exists(), s
    p = pl.scan_parquet(C / s / "verdicts.parquet").select(cols)
    if s.startswith("rest"):
        p = p.join(pl.scan_parquet(C / s / "todo.parquet").select("run_accession", "grp"), on="run_accession", how="left")
    else:
        p = p.with_columns(grp=pl.lit("human and vertebrate"))
    parts.append(p)
d = pl.concat(parts).collect()
assert d["run_accession"].n_unique() == d.height
o = d.filter(pl.col("error").fill_null("") == "")
print("runs", d.height, "with a verdict", o.height)
claim = {"WGS": "shotgun", "WGA": "shotgun", "AMPLICON": "amplicon", "RNA-Seq": "metatranscriptome"}
o = o.with_columns(rule=pl.col("verdict"), claim=pl.col("library_strategy").replace_strict(claim, default=None))


def flags(v: str) -> pl.Expr:
    return (pl.col("claim").is_not_null() & (pl.col(v) != "low-info") & (pl.col(v) != pl.col("claim"))).sum()


assert o.select(flags("rule")).item() == (o["label_flag"].fill_null("") != "").sum()
rows = []
for u in (0.0, 0.15, CUT, 0.3, 0.44):
    x = o.with_columns(new=apply(o, "gate", (pl.col("uniq20_frac") < u).fill_null(False)))
    rows.append(dict(cutoff=u, changed=int((x["new"] != x["rule"]).sum()), disagree=x.select(flags("new")).item(),
                     disagree_pct=round(x.select(flags("new")).item() / x.height * 100, 2)))
    if u == CUT:
        ch = x.filter(pl.col("new") != pl.col("rule"))
        t = ch.group_by("library_strategy", "rule").agg(n=pl.len(), studies=pl.col("study_accession").n_unique()).sort("n", descending=True)
        t.write_csv(HERE / "survey_changes.tsv", separator="\t")
        print(t.head(10).rows())
        print("changed, RNA source or label:", ch.filter(pl.col("library_source").is_in(["METATRANSCRIPTOMIC", "TRANSCRIPTOMIC"]) | (pl.col("library_strategy") == "RNA-Seq")).height)
        print("verdicts", x.group_by("new").len().sort("len", descending=True).rows())
        print("by group", x.group_by("grp").agg(pl.len(), old=flags("rule"), new=flags("new")).with_columns(old_pct=pl.col("old") / pl.col("len") * 100, new_pct=pl.col("new") / pl.col("len") * 100).rows())
pl.DataFrame(rows).write_csv(HERE / "survey_cutoffs.tsv", separator="\t")
print(pl.DataFrame(rows))
b = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None)
v = [base(r) for r in b.to_dicts()]
b = b.with_columns(rule=pl.Series([x[0] for x in v]), reason=pl.Series([x[1] for x in v]))
print("correct benchmark verdicts lost by cutoff:", {u: lost(b, apply(b, "gate", (pl.col("uniq20_frac") < u).fill_null(False))) for u in (0.15, 0.2, CUT, 0.25, 0.3, 0.35, 0.44)})
r = b.filter(pl.col("assay") == "metatranscriptome")
print("true RNA with uniq20 below the cutoff:", r.filter(pl.col("uniq20_frac") < CUT).select("study_accession", "uniq20_frac", "rule").rows(), "of", r.height)
