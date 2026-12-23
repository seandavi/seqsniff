# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1", "numpy", "scikit-learn>=1.5"]
# ///
"""E029: a random forest on seqsniff's own features, against the decision rule.

Trained on every benchmark run labeled before batch 3 (the runs that also informed the rule),
tested on batches 3 and 4, which neither has seen. Default settings, no tuning; archive
labels are never features. Run from the repo root: uv run calibration/experiments/e029_random_forest/run.py
"""

import random
import re
from pathlib import Path

import numpy as np
import polars as pl
from sklearn.ensemble import RandomForestClassifier

HERE = Path(__file__).parent
ROOT = HERE.parents[2]
EXP = HERE.parent
TEXT = {"primer_best", "ecoli_start", "anchor_kmer", "region_16s", "primer_target", "target_call"}

f = pl.read_csv(ROOT / "benchmark/features.tsv", separator="\t", infer_schema_length=None)
rule = pl.concat([
    pl.read_csv(EXP / "e025_batch3/verdicts.tsv", separator="\t", infer_schema_length=None).select("run_accession", "verdict"),
    pl.read_csv(EXP / "e027_vertebrates/runs.tsv", separator="\t", infer_schema_length=None).select("run_accession", "verdict")])
ver = pl.col("verified").fill_null("")
f = f.join(rule, on="run_accession").with_columns(
    set=pl.when(ver.str.contains("E027 batch 4")).then(pl.lit("batch4"))
    .when(ver.str.contains("batch 3")).then(pl.lit("batch3")).otherwise(pl.lit("train")))
# Exactly the tool's feature columns (benchmark tables also hold fetch times and errors),
# plus the archive's read count, which the rule uses too.
src = (ROOT / "src/output.rs").read_text()
tool = re.findall(r'"(\w+)"', src.split("FEATURE_COLUMNS: &[&str] = &[")[1].split("];")[0])
cols = [c for c in tool if c in f.columns and c not in TEXT] + ["ena_read_count"]
assert all(f[c].dtype.is_numeric() for c in cols), [c for c in cols if not f[c].dtype.is_numeric()]
X = f.select(pl.col(cols).cast(pl.Float64, strict=False).fill_null(-1)).to_numpy()
y, group, part = f["assay"].to_numpy(), f["study_accession"].to_numpy(), f["set"].to_numpy()
tr = part == "train"
# Weight by study within class, so a study with many runs doesn't dominate.
key = [f"{g}|{a}" for g, a in zip(group, y, strict=True)]
n = {k: key.count(k) for k in set(key)}
per_class = {a: len({k for k in key if k.endswith("|" + a)}) for a in set(y)}
w = np.array([1 / n[k] / per_class[a] for k, a in zip(key, y, strict=True)])
print(f"{len(cols)} features; train {tr.sum()} runs, {len(set(group[tr]))} studies")
rows = []
preds = []
for seed in range(10):
    m = RandomForestClassifier(500, random_state=seed, n_jobs=8).fit(X[tr], y[tr], sample_weight=w[tr])
    preds.append(m.predict(X))
    if seed == 0:
        imp = sorted(zip(cols, m.feature_importances_, strict=True), key=lambda t: -t[1])
rf = preds[0]


def ci(diff: np.ndarray, g: np.ndarray) -> tuple[float, float]:
    """95% interval of a mean over runs, resampling studies."""
    rng = random.Random(29)
    ids = sorted(set(g))
    by = {s: diff[g == s] for s in ids}
    v = [np.concatenate([by[rng.choice(ids)] for _ in ids]).mean() for _ in range(2000)]
    return tuple(np.quantile(v, [0.025, 0.975]).round(3))


for s in ("batch3", "batch4"):
    k = part == s
    r_ok, f_ok = (f["verdict"].to_numpy() == y)[k], (rf == y)[k]
    seeds = [float((p == y)[k].mean()) for p in preds]
    for a in ("all", *sorted(set(y[k]))):
        q = np.ones(k.sum(), bool) if a == "all" else y[k] == a
        rows.append(dict(set=s, assay=a, runs=int(q.sum()), rule=round(float(r_ok[q].mean()), 3), forest=round(float(f_ok[q].mean()), 3)))
    lo, hi = ci(f_ok.astype(float) - r_ok.astype(float), group[k])
    print(f"{s}: forest - rule = {f_ok.mean() - r_ok.mean():+.3f} (95% CI {lo:+.3f} to {hi:+.3f}); forest over 10 seeds {min(seeds):.3f}-{max(seeds):.3f}; "
          f"both wrong {int((~r_ok & ~f_ok).sum())}, only rule wrong {int((~r_ok & f_ok).sum())}, only forest wrong {int((r_ok & ~f_ok).sum())}")
t = pl.DataFrame(rows)
t.write_csv(HERE / "scores.tsv", separator="\t")
f.select("run_accession", "study_accession", "set", "assay", rule="verdict").with_columns(forest=pl.Series(rf)).filter(
    pl.col("set") != "train").write_csv(HERE / "runs.tsv", separator="\t")
pl.DataFrame(imp, schema=["feature", "importance"], orient="row").with_columns(pl.col("importance").round(4)).write_csv(HERE / "importance.tsv", separator="\t")
with pl.Config(tbl_rows=40):
    print(t)
    print(imp[:10])
    d = f.with_columns(forest=pl.Series(rf)).filter((pl.col("set") != "train") & ((pl.col("forest") == pl.col("assay")) != (pl.col("verdict") == pl.col("assay"))))
    print(d.group_by("set", "study_accession", "assay", "verdict", "forest").len().sort("len", descending=True))
