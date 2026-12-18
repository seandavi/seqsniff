"""E005: the v1 decision rule on the benchmark.

1. Grid-search the main thresholds on the train split (minimizing errors) and print the
   best and the chosen values (thresholds.toml is set by hand from this).
2. Apply thresholds.toml to every run; write verdicts.tsv, confusion tables, per-class
   precision/recall, and the label check, for train and held-out.
Usage (from calibration/): uv run python experiments/e005_decision/run.py
"""

import copy
import itertools
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import LABEL_CLAIMS, decide, label_check, load_thresholds

HERE = Path(__file__).parent
BENCH = HERE / "../../../benchmark"
CLASSES = ["shotgun", "amplicon", "mixed", "metatranscriptome", "low-info"]

feat = pl.read_csv(BENCH / "features.tsv", separator="\t", infer_schema_length=None)
rows = feat.to_dicts()
T = load_thresholds()


def run(t: dict) -> list[dict]:
    out = []
    for r in rows:
        rc = r.get("ena_read_count")
        d = decide(r, t, int(rc) if rc not in (None, "") else None)
        out.append({"run_accession": r["run_accession"], "study_accession": r["study_accession"],
                    "split": r["split"], "assay": r["assay"], "target": r["target"] or "",
                    "ena_library_strategy": r["ena_library_strategy"],
                    "platform": r["ena_instrument_platform"], **d,
                    "label_flag": label_check(str(d["verdict"]), r["ena_library_strategy"])})
    return out


def errors(t: dict, split: str = "train") -> int:
    return sum(v["verdict"] != v["assay"] for v in run(t) if v["split"] == split)


# 1. Grid search on train.
grid = {"amp": [0.4, 0.5, 0.6, 0.7, 0.8], "mix": [0.04, 0.06, 0.08, 0.1, 0.15],
        "lsu": [0.01, 0.015, 0.02, 0.03, 0.05]}
res = []
for amp, mix, lsu in itertools.product(*grid.values()):
    t = copy.deepcopy(T)
    t["amplicon"]["min_amplicon_frac"], t["mixed"]["min_amplicon_frac"] = amp, mix
    t["metatranscriptome"]["min_lsu_frac"] = lsu
    res.append({"amp": amp, "mix": mix, "lsu": lsu, "train_errors": errors(t)})
g = pl.DataFrame(res).sort("train_errors", "amp", "mix", "lsu")
g.write_csv(HERE / "grid_train.tsv", separator="\t")
print("best train settings:\n", g.head(8))

# 2. Chosen thresholds.
v = pl.DataFrame(run(T))
v.write_csv(HERE / "verdicts.tsv", separator="\t")
lines = []
for split in ("train", "heldout"):
    s = v.filter(pl.col("split") == split)
    conf = s.group_by("assay", "verdict").len().pivot(on="verdict", index="assay", values="len").fill_null(0)
    lines.append(f"## {split}: {s.height} runs, {int((s['verdict'] == s['assay']).sum())} correct\n")
    cols = [c for c in CLASSES if c in conf.columns]
    lines.append("| truth \\ verdict | " + " | ".join(cols) + " |")
    lines.append("|---|" + "---|" * len(cols))
    for c in CLASSES:
        r = conf.filter(pl.col("assay") == c)
        if r.height:
            lines.append(f"| {c} | " + " | ".join(str(r[x][0]) for x in cols) + " |")
    lines.append("\n| class | runs | precision | recall |\n|---|---|---|---|")
    for c in CLASSES:
        tp = s.filter((pl.col("assay") == c) & (pl.col("verdict") == c)).height
        npred, ntrue = s.filter(pl.col("verdict") == c).height, s.filter(pl.col("assay") == c).height
        if ntrue or npred:
            p = f"{tp / npred:.3f}" if npred else "–"
            rr = f"{tp / ntrue:.3f}" if ntrue else "–"
            lines.append(f"| {c} | {ntrue} | {p} | {rr} |")
    # Label check: archive claims that disagree with the truth should be flagged.
    s2 = s.with_columns(claim=pl.col("ena_library_strategy").replace_strict(LABEL_CLAIMS, default=None))
    claimed = s2.filter(pl.col("claim").is_not_null() & (pl.col("assay") != "low-info"))
    mis = claimed.filter(pl.col("claim") != pl.col("assay"))
    ok = claimed.filter(pl.col("claim") == pl.col("assay"))
    lines.append(f"\nLabel check: {mis.filter(pl.col('label_flag') != '').height}/{mis.height} known mislabels "
                 f"flagged; {ok.filter(pl.col('label_flag') != '').height}/{ok.height} correct labels flagged.\n")
(HERE / "scores.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
err = v.filter(pl.col("verdict") != pl.col("assay")).select(
    "split", "study_accession", "run_accession", "assay", "target", "verdict", "reason", "platform")
err.write_csv(HERE / "errors.tsv", separator="\t")
with pl.Config(tbl_rows=100, tbl_width_chars=220, fmt_str_lengths=60):
    print(err.sort("split", "study_accession"))
