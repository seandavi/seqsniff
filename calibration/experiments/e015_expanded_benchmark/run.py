"""E015: the v1 rule (thresholds.toml as shipped) on the expanded benchmark.

Scores every run, separately for the original 628 runs (`v1`) and the runs added from the
corpus (`e013`), by split. Nothing is tuned here; that comes after (see README).
Usage (from calibration/): uv run python experiments/e015_expanded_benchmark/run.py [OUTDIR]
Writes verdicts.tsv, scores.tsv, confusion.tsv and errors.tsv to OUTDIR (default: here),
so later experiments can score the current rule without overwriting E015's record.
"""

import sys
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import decide, load_thresholds

BENCH = Path(__file__).parent / "../../../benchmark"
HERE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
HERE.mkdir(parents=True, exist_ok=True)
feat = pl.read_csv(BENCH / "features.tsv", separator="\t", infer_schema_length=None)
T = load_thresholds()

rows = []
for r in feat.to_dicts():
    rc = r.get("ena_read_count")
    d = decide(r, T, int(rc) if rc not in (None, "") else None)
    rows.append({"run_accession": r["run_accession"], "study_accession": r["study_accession"],
                 "origin": "e013" if "E013" in (r["verified"] or "") else "v1", "split": r["split"],
                 "assay": r["assay"], "verdict": d["verdict"], "reason": d["reason"],
                 "platform": r["ena_instrument_platform"], "strategy": r["ena_library_strategy"],
                 "amplicon_read_frac": r["amplicon_read_frac"], "rrna_lsu_frac": r["rrna_lsu_frac"],
                 "rrna_plus_frac": r["rrna_plus_frac"]})
v = pl.DataFrame(rows).with_columns(ok=pl.col("verdict") == pl.col("assay"))
v.write_csv(HERE / "verdicts.tsv", separator="\t")

scores = (v.group_by("origin", "split").agg(runs=pl.len(), studies=pl.col("study_accession").n_unique(),
                                            correct=pl.col("ok").sum())
          .with_columns(accuracy=(pl.col("correct") / pl.col("runs")).round(3)).sort("origin", "split"))
scores.write_csv(HERE / "scores.tsv", separator="\t")
conf = v.group_by("origin", "assay", "verdict").len().sort("origin", "assay", "verdict")
conf.write_csv(HERE / "confusion.tsv", separator="\t")
err = v.filter(~pl.col("ok")).sort("origin", "study_accession", "run_accession")
err.write_csv(HERE / "errors.tsv", separator="\t")
with pl.Config(tbl_rows=80, tbl_width_chars=220, fmt_str_lengths=60):
    print(scores)
    print(err.group_by("origin", "study_accession", "split", "assay", "verdict").agg(
        pl.len(), pl.col("reason").first(), pl.col("rrna_lsu_frac").median().alias("lsu_med")).sort("len", descending=True))
